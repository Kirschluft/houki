//! selscan's iHS rules (v3.2.0, stats/ihs.cpp:470-768): EHH cutoff,
//! per-allele freeze, joint termination, gap scaling, max-extend, --max-gap,
//! and the truncation flag for a sequence end or a gap over --max-gap. With
//! --alt each allele's EHH is its squared group frequencies (`Norm`), and a
//! core also stops once every haplotype is distinct (:750), where binomial
//! EHH reaches 0 and --alt's 1/n.

use super::nsl::{Nsl, NslParams};
use super::steps::Track;
use super::sums::{Curve, Exact, Stepwise};
use super::{
    Binomial, Extent, Gaps, Homozygosity, Integrator, LazyIntegrator, LengthOf, Norm, Now, Reach,
    StepsOf, decayed_pairs, with_distance, with_homozygosity,
};
use crate::families::choose2;
use crate::incremental::{Alleles, NONE};
use crate::panel::Panel;
use crate::scan::{Half, Locus, Statistic, halves, pair_halves, trace_halves};
use crate::schedule::Teams;

/// selscan's --max-extend default, in bp. This caps how far a decay curve may
/// extend from its core. It is a selscan convention, not a biological one --
/// real sweeps can carry EHH well past 1 Mb -- so it is configurable here and
/// 0 means unlimited. Keep it at the default only when matching selscan.
pub const DEFAULT_MAX_EXTEND_BP: u64 = 1_000_000;
/// selscan's --gap-scale default, in bp.
pub const DEFAULT_GAP_SCALE_BP: f64 = 20_000.0;

/// Scan parameters. `max_extend_bp` in bp, `UNLIMITED` for no limit.
/// The max-extend test is selscan's, in integer bp: a curve stops at the
/// first site whose distance from the core is at least `max_extend_bp`.
#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub cutoff: f64,
    pub max_extend_bp: u64,
    /// `--gap-scale` and `--max-gap` (the latter tested after the cutoff).
    pub gaps: Gaps,
    /// `--alt`: EHH from squared group frequencies (`Norm`).
    pub alt: bool,
}

/// What a step from one site to the next adds to iHH's integral: the one
/// place where a genetic map changes iHS. How far a curve may reach (the
/// max-extend stop, and with it chunk overlaps and region flanks) is always
/// measured on the physical `Panel::pos`, as selscan measures it in bp
/// with or without a map (stats/ihs.cpp:754).
pub trait Distance: Copy {
    /// Whether steps are counted in sites (nSL and its relatives).
    const SITES: bool = false;
    /// What a core remembers of the site it extended to last, so that the
    /// next step reads only the new site (the scan's innermost loop).
    type At: Copy;
    /// Site `site`, as `step` needs it.
    fn at(self, p: &Panel, site: usize) -> Self::At;
    /// The step from `prev` to `cur`, scaled over long gaps by `gaps`.
    fn step(self, prev: Self::At, cur: Self::At, gaps: &Gaps) -> f64;
    /// How curves over these steps are summed by the lazy integrators.
    type Curve: Curve;
    /// The step from `prev` to `cur` (`point`s) as they sum it, and how many
    /// of its unit are one of `step`'s.
    fn length(
        self,
        prev: (Self::At, u64),
        cur: (Self::At, u64),
        gaps: &Gaps,
    ) -> <<Self::Curve as Curve>::Track as Track>::Length;
    const UNIT: u64 = 1;
    /// Site `site` as a lazy integrator's step needs it: `at`, and the
    /// position in bp for `--max-gap` (`Gaps::crosses`).
    #[inline]
    fn point(self, p: &Panel, site: usize) -> (Self::At, u64) {
        (self.at(p, site), p.pos[site])
    }
}

/// No map (selscan's --pmap): the step is the physical distance in Mb.
#[derive(Clone, Copy, Debug, Default)]
pub struct Physical;

impl Distance for Physical {
    type At = f64;

    #[inline]
    fn at(self, p: &Panel, site: usize) -> f64 {
        p.coord[site]
    }

    #[inline]
    fn step(self, prev: f64, cur: f64, gaps: &Gaps) -> f64 {
        gaps.physical(prev, cur)
    }

    type Curve = Exact;
    /// Bp in Mb.
    const UNIT: u64 = 1_000_000;

    #[inline]
    fn length(self, prev: (f64, u64), cur: (f64, u64), gaps: &Gaps) -> u128 {
        gaps.physical_length(prev.1, cur.1)
    }
}

/// A genetic map (`--map`): the step is the genetic distance from
/// `Panel::genetic`, scaled over long physical gaps (`Gaps::genetic`).
/// Without a map (`with_distance`), the physical positions are the map.
#[derive(Clone, Copy, Debug, Default)]
pub struct Genetic;

impl Distance for Genetic {
    /// (physical Mb, genetic) of the site.
    type At = (f64, f64);

    #[inline]
    fn at(self, p: &Panel, site: usize) -> (f64, f64) {
        let g = p.genetic.as_deref().unwrap_or(&p.coord);
        (p.coord[site], g[site])
    }

    #[inline]
    fn step(self, prev: (f64, f64), cur: (f64, f64), gaps: &Gaps) -> f64 {
        gaps.genetic(prev, cur)
    }

    type Curve = Stepwise;

    #[inline]
    fn length(self, prev: ((f64, f64), u64), cur: ((f64, f64), u64), gaps: &Gaps) -> f64 {
        self.step(prev.0, cur.0, gaps)
    }
}

/// Per-core accumulators for one direction; `A` is what the distance model
/// keeps of the last site (`Distance::At`).
pub struct Core<A = f64> {
    pub ihh1: f64,
    pub ihh0: f64,
    ehh1_prev: f64,
    ehh0_prev: f64,
    /// The site extended to last, for the next step's length, and its
    /// position in bp for --max-gap.
    prev: A,
    prev_bp: u64,
    /// The max-extend cap's base (`Extent`).
    base: u64,
    /// selscan terminates on the JOINT condition -- both alleles below the
    /// cutoff -- and keeps accumulating both until then
    /// (stats/ihs.cpp:614-618).
    /// A per-allele stop integrates too little and does not reproduce it.
    done: bool,
    /// Hit the end of the chromosome before EHH decayed below the cutoff.
    pub truncated: bool,
}

/// iHH1 and iHH0 of every core: class = allele at the core. `D` is what a
/// step between sites measures (`Physical` without a map), `H` how EHH is
/// formed from pairs (`--alt`: `Squared`).
pub struct Ihs<D: Distance = Physical, H: Homozygosity = Binomial> {
    pub params: Params,
    /// The max-extend test from the parameters, built once per scan.
    pub extent: Extent,
    pub distance: D,
    pub hom: H,
}

impl Ihs {
    /// iHS on physical distance, as selscan's --pmap.
    pub fn new(params: Params) -> Ihs {
        Ihs {
            params,
            extent: Extent::new(params.max_extend_bp),
            distance: Physical,
            hom: Binomial,
        }
    }
}

impl<D: Distance, H: Homozygosity> Integrator for Ihs<D, H> {
    type Core = Core<D::At>;

    #[inline]
    fn begin(&self, p: &Panel, site: usize) -> Core<D::At> {
        Core {
            ihh1: 0.0,
            ihh0: 0.0,
            ehh1_prev: 1.0,
            ehh0_prev: 1.0,
            prev: self.distance.at(p, site),
            prev_bp: p.pos[site],
            base: self.extent.base(p.pos[site]),
            done: false,
            truncated: true,
        }
    }

    #[inline]
    fn class(&self, p: &Panel, core_site: usize, hap: usize) -> usize {
        p.allele(core_site, hap) as usize
    }

    #[inline]
    fn extend(
        &self,
        p: &Panel,
        core: &mut Core<D::At>,
        core_site: usize,
        site: usize,
        pairs: [u64; 2],
    ) {
        let Params { cutoff, gaps, .. } = self.params;
        // A gap over --max-gap on the way: the core is not reported.
        if gaps.crosses(core.prev_bp, p.pos[site]) {
            core.done = true;
            core.truncated = true;
            return;
        }
        let [s0, s1] = pairs;
        let n1 = p.n1[core_site] as u64;
        let n0 = p.m as u64 - n1;
        // Pair counts are below 2^53, so the conversions are exact and EHH
        // is the same quotient as when the sums were kept in f64.
        let ehh1 = Norm::new::<H>(n1).ehh::<H>(s1);
        let ehh0 = Norm::new::<H>(n0).ehh::<H>(s0);

        let here = self.distance.at(p, site);
        let dist = self.distance.step(core.prev, here, &gaps);
        // Each allele accumulates only while its OWN previous EHH is above
        // the cutoff, and `prev` is advanced only inside that guard -- so a
        // decayed allele freezes for good. Termination, by contrast, is
        // joint. (stats/ihs.cpp:723-733 vs :614-618.)
        if core.ehh1_prev > cutoff {
            core.ihh1 += 0.5 * (core.ehh1_prev + ehh1) * dist;
            core.ehh1_prev = ehh1;
        }
        if core.ehh0_prev > cutoff {
            core.ihh0 += 0.5 * (core.ehh0_prev + ehh0) * dist;
            core.ehh0_prev = ehh0;
        }
        core.prev = here;
        core.prev_bp = p.pos[site];

        // Every haplotype distinct (:750), as `change`.
        let distinct = H::SQUARED && s0 == 0 && s1 == 0;
        if (ehh1 <= cutoff && ehh0 <= cutoff) || distinct {
            core.done = true;
            core.truncated = false;
        } else if self.extent.reached(p.pos[site], core.base) {
            // selscan caps each decay curve at --max-extend (default 1 Mb)
            // and still reports the locus (stats/ihs.cpp:754-757).
            core.done = true;
            core.truncated = false;
        }
    }

    #[inline]
    fn done(&self, core: &Core<D::At>) -> bool {
        core.done
    }

    /// The max-extend stop is the only bound on a decay curve.
    fn reach(&self) -> u64 {
        self.params.max_extend_bp
    }
}

impl<D: Distance, H: Homozygosity> Ihs<D, H> {
    /// What an eager core integrated. A core the range ended on before it
    /// was done is reported with --trunc-ok (a gap over --max-gap would have
    /// ended it already, truncated), as `LazyIntegrator::finish`.
    pub fn eager_half(&self, core: &Core<D::At>) -> Half {
        let truncated = if core.done {
            core.truncated
        } else {
            !self.params.gaps.trunc_ok()
        };
        (core.ihh1, core.ihh0, truncated)
    }
}

/// A core integrated lazily; index 0 is allele 0.
pub struct LazyCore<C> {
    curves: [C; 2],
    /// Each allele's EHH from its pairs (`Norm`); binomial, an allele of
    /// fewer than two copies has none (EHH 0 after the core).
    norm: [Norm; 2],
    /// The pairs at which each allele's EHH is at or below the cutoff
    /// (`decayed_pairs`).
    decayed: [i64; 2],
    /// The max-extend cap's base (`Extent`).
    base: u64,
    /// The core's own step, and the step integrated through (a chunk's steps
    /// fit in 32 bits).
    first: u32,
    last: u32,
    /// Whether each allele's curve goes on: above the cutoff so far.
    open: [bool; 2],
    done: bool,
    truncated: bool,
}

impl<D: Distance, H: Homozygosity> Ihs<D, H> {
    /// The core stops at `now`, after integrating it: reported, unless its
    /// curve crossed a gap over --max-gap on the way (or it is `at_end` of
    /// the range: `Gaps::cut`).
    #[inline]
    fn stop_at(&self, core: &mut LazyCore<D::Curve>, now: &Now<Self>, at_end: bool) {
        for k in 0..2 {
            if core.open[k] {
                self.end(core, k, now);
            }
        }
        core.done = true;
        let gaps = &self.params.gaps;
        core.truncated = gaps.cut(now.steps, core.first as usize, now.step, at_end);
    }

    /// Allele `k`'s curve ends at `now`.
    #[inline]
    fn end(&self, core: &mut LazyCore<D::Curve>, k: usize, now: &Now<Self>) {
        let end = now.end(core.first, k, now.pairs[k]);
        core.curves[k].end::<H>(&now.steps.along, core.norm[k], end);
        core.open[k] = false;
    }

    /// Integrate the constant EHH since the last change through step `to`;
    /// an allele already below the cutoff stays frozen.
    #[inline(always)]
    fn run(&self, core: &mut LazyCore<D::Curve>, to: usize, steps: &StepsOf<Self>) {
        for (curve, open) in core.curves.iter_mut().zip(core.open) {
            if open {
                curve.run(&steps.along, core.last as usize, to);
            }
        }
        core.last = to as u32;
    }
}

impl<D: Distance, H: Homozygosity> LazyIntegrator for Ihs<D, H> {
    type Core = LazyCore<D::Curve>;
    type Half = Half;
    type Rule = Alleles;
    type Curve = D::Curve;
    /// What the distance needs, and the position in bp for --max-gap.
    type At = (D::At, u64);
    const UNIT: u64 = D::UNIT;

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> (D::At, u64) {
        self.distance.point(p, site)
    }

    #[inline]
    fn length(&self, prev: (D::At, u64), here: (D::At, u64)) -> LengthOf<Self> {
        self.distance.length(prev, here, &self.params.gaps)
    }

    #[inline]
    fn barrier(&self, prev: (D::At, u64), here: (D::At, u64)) -> bool {
        self.params.gaps.crosses(prev.1, here.1)
    }

    #[inline]
    fn done(&self, core: &Self::Core) -> bool {
        core.done
    }

    /// EHH is 1 at the core, above any cutoff.
    fn begin(&self, p: &Panel, site: usize, step: usize) -> Self::Core {
        let n1 = p.n1[site] as u64;
        let copies = [p.m as u64 - n1, n1];
        let norm = copies.map(Norm::new::<H>);
        LazyCore {
            curves: [D::Curve::new(1.0); 2],
            norm,
            decayed: [0, 1].map(|k| {
                if norm[k].defined() {
                    decayed_pairs::<H>(copies[k], self.params.cutoff)
                } else {
                    choose2(copies[k]) as i64
                }
            }),
            base: self.extent.base(p.pos[site]),
            first: step as u32,
            last: step as u32,
            open: [true; 2],
            done: false,
            truncated: true,
        }
    }

    /// The steps since the last change, then this step's trapezoid and the
    /// same stops as `extend`.
    #[inline(always)]
    fn change(&self, p: &Panel, core: &mut Self::Core, site: usize, now: &Now<Self>) {
        self.run(core, now.step - 1, now.steps);
        for k in 0..2 {
            if core.open[k] {
                let (norm, pairs) = (core.norm[k], now.pairs[k]);
                core.curves[k].change(&now.steps.along, now.step, || norm.ehh::<H>(pairs));
                if pairs as i64 <= core.decayed[k] {
                    self.end(core, k, now);
                }
            }
        }
        core.last = now.step as u32;
        // Every haplotype distinct (:750): binomial EHH is 0 then, below the
        // cutoff; squared it is 1/n and needs the test.
        let distinct = H::SQUARED && now.pairs == [0, 0];
        if core.open == [false; 2] || distinct || self.extent.reached(p.pos[site], core.base) {
            self.stop_at(core, now, false);
        }
    }

    /// Where a curve falls to the cutoff; squared, also where the last pair
    /// goes.
    #[inline]
    fn until(&self, core: &Self::Core, pairs: [u64; 2]) -> [u64; 2] {
        [0, 1].map(|k| {
            let last_pair = (H::SQUARED && pairs[k] > 0) as i64;
            if core.open[k] {
                (core.decayed[k] + 1).max(last_pair) as u64
            } else if last_pair > 0 {
                1
            } else {
                NONE
            }
        })
    }

    /// Whether panel `site` is past the core's max-extend reach.
    #[inline]
    fn reached(&self, p: &Panel, core: &Self::Core, _step: usize, site: usize) -> bool {
        self.extent.reached(p.pos[site], core.base)
    }

    /// Max-extend reached with no change there: integrate through it and
    /// stop, as `extend` does.
    fn stop(&self, core: &mut Self::Core, now: &Now<Self>) {
        self.run(core, now.step, now.steps);
        self.stop_at(core, now, false);
    }

    /// The range ended before the core was done: integrate through it;
    /// reported only with --trunc-ok.
    fn finish(&self, core: &mut Self::Core, now: &Now<Self>) {
        self.run(core, now.step, now.steps);
        self.stop_at(core, now, true);
    }

    #[inline]
    fn result(&self, core: &Self::Core) -> Half {
        let [ihh0, ihh1] = core.curves.each_ref().map(|c| c.integral());
        (ihh1, ihh0, core.truncated)
    }
}

/// iHS: its parameters are the statistic; one compiled scan for each
/// distance. The trace build integrates eagerly (`scan::trace_halves`).
impl Statistic for Params {
    type Out = Locus;
    type Half = Half;
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    const TEAMS_FOR_MANY_GROUPS: bool = true;
    fn grouped(&self) -> bool {
        true
    }

    fn reach(&self) -> Reach {
        Reach::bp(self.max_extend_bp)
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<Half> {
        let params = *self;
        with_homozygosity!(params.alt, |hom| {
            with_distance!(p, |distance| {
                let ihs = Ihs {
                    params,
                    extent: Extent::new(params.max_extend_bp),
                    distance,
                    hom,
                };
                if crate::trace::ENABLED {
                    trace_halves(p, order, ncores, &ihs)
                } else {
                    halves(p, order, ncores, &ihs)
                }
            })
        })
    }
}

/// iHS and nSL in one pass: one PBWT and one engine per direction feed both
/// integrators, as their class (the core's allele) and so their pair counts
/// are the same. A core stays in the engine until both are done with it.
#[derive(Clone, Copy, Debug)]
pub struct IhsNsl {
    pub ihs: Params,
    pub nsl: NslParams,
}

impl Statistic for IhsNsl {
    type Out = (Locus, Locus);
    type Half = (Half, Half);
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    const TEAMS_FOR_MANY_GROUPS: bool = true;
    fn grouped(&self) -> bool {
        true
    }

    fn reach(&self) -> Reach {
        self.ihs.reach().union(self.nsl.reach())
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<(Half, Half)> {
        // The trace describes one engine's walk per statistic.
        if crate::trace::ENABLED {
            let ihs = self.ihs.side(p, order, ncores);
            return ihs
                .into_iter()
                .zip(self.nsl.side(p, order, ncores))
                .collect();
        }
        debug_assert_eq!(self.ihs.alt, self.nsl.alt);
        let params = self.ihs;
        with_homozygosity!(params.alt, |hom| {
            let nsl = Nsl {
                params: self.nsl,
                hom,
            };
            with_distance!(p, |distance| {
                pair_halves(
                    p,
                    order,
                    ncores,
                    &Ihs {
                        params,
                        extent: Extent::new(params.max_extend_bp),
                        distance,
                        hom,
                    },
                    &nsl,
                )
            })
        })
    }
}

#[cfg(test)]
mod tests {
    //! selscan's rules, on panels small enough to integrate by hand; the
    //! scan against brute force on random panels.

    use super::*;
    use crate::integrate::UNLIMITED;
    use crate::testutil::{
        HAND, as_by_hand, brute_ihs, close, every_path_follows_the_map, identical, ihs_params,
        many_threads, map_panels, on_a_map, over_groups, panel, random_panel,
    };

    #[test]
    fn lazy_core_stays_small() {
        // One per core in flight; 88 bytes before it was packed, 64 before
        // --max-gap added the core's first step.
        assert_eq!(std::mem::size_of::<LazyCore<Exact>>(), 72);
    }

    #[test]
    fn hand_computed_ihh() {
        let p = panel(&HAND);
        let r = ihs_params(UNLIMITED).scan_range(&p, 0, 5, 2, 3)[0];
        // Right: site 3 keeps the derived pair (EHH1 = 1) and splits the
        // ancestral one (EHH0 = 0); site 4 splits the derived pair, and both
        // alleles are then below the cutoff. Trapezoids over 1 Mb steps.
        assert!(close(r.ihh1_right, 1.0 + 0.5));
        assert!(close(r.ihh0_right, 0.5));
        // Left: site 1 keeps both pairs; site 0 splits only the derived one, so
        // EHH0 is still 1 when the sequence ends.
        assert!(close(r.ihh1_left, 1.0 + 0.5));
        assert!(close(r.ihh0_left, 1.0 + 1.0));
        assert!(r.truncated);
        assert!(close(r.ihs(), (3.0f64 / 2.5).log10()));
    }

    #[test]
    fn max_extend_stops_the_curve() {
        let p = panel(&HAND);
        let r = ihs_params(1_000_000).scan_range(&p, 0, 5, 2, 3)[0];
        // Each direction integrates exactly one 1 Mb step, then stops.
        assert!(close(r.ihh1_right, 1.0));
        assert!(close(r.ihh0_right, 0.5));
        assert!(close(r.ihh1_left, 1.0));
        assert!(close(r.ihh0_left, 1.0));
        assert!(!r.truncated);
    }

    #[test]
    fn gap_scaling_caps_each_step() {
        // Every step is 1 Mb; a 0.5 Mb gap scale halves each trapezoid.
        let p = panel(&HAND);
        let prm = Params {
            gaps: Gaps::new(500_000.0, None),
            alt: false,
            ..ihs_params(UNLIMITED)
        };
        let r = prm.scan_range(&p, 0, 5, 2, 3)[0];
        assert!(close(r.ihh1_right, 0.75));
        assert!(close(r.ihh0_right, 0.25));
        assert!(close(r.ihh1_left, 0.75));
        assert!(close(r.ihh0_left, 1.0));
    }

    #[test]
    fn single_derived_copy_has_zero_ehh() {
        // n1 = 1: EHH1 is 0 from the first step, so iHH1 is a single half
        // trapezoid from 1 down to 0.
        let rows: [&[u8]; 3] = [&[0, 0, 1, 1], &[1, 0, 0, 0], &[0, 0, 1, 1]];
        let r = ihs_params(UNLIMITED).scan_range(&panel(&rows), 0, 3, 1, 2)[0];
        assert!(close(r.ihh1_right, 0.5));
        assert!(close(r.ihh1_left, 0.5));
    }

    #[test]
    fn scan_matches_brute_force() {
        scan_equals_brute_force();
    }

    #[test]
    fn grouped_scan_matches_brute_force() {
        // The trace build integrates eagerly, without groups.
        if !crate::trace::ENABLED {
            over_groups(scan_equals_brute_force);
        }
    }

    fn scan_equals_brute_force() {
        // 70 haplotypes crosses a u64 word boundary in the bitset.
        for (seed, m) in [(1, 8), (2, 12), (3, 30), (4, 70)] {
            let p = random_panel(seed, m, 60);
            // Site gaps are up to 50 kb, so a 20 kb gap scale engages often,
            // and so does a 40 kb --max-gap.
            // The last two with --trunc-ok.
            for ((max_extend_bp, gap_scale_bp, max_gap_bp, trunc), alt) in [
                (UNLIMITED, f64::INFINITY, None, false),
                (300_000, 20_000.0, None, false),
                (300_000, 20_000.0, Some(40_000), false),
                (UNLIMITED, f64::INFINITY, None, true),
                (300_000, 20_000.0, Some(40_000), true),
            ]
            .into_iter()
            .flat_map(|r| [(r, false), (r, true)])
            {
                let prm = Params {
                    gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                    alt,
                    ..ihs_params(max_extend_bp)
                };
                let got = prm.scan_range(&p, 0, p.nsites(), 0, p.nsites());
                let want = brute_ihs(&p, &prm);
                for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                    let ok = as_by_hand(g, w, &prm.gaps);
                    assert!(
                        ok,
                        "seed {seed}, m {m}, max_extend {max_extend_bp}, trunc {trunc}, alt {alt}, site {s}"
                    );
                }
            }
        }
    }

    /// iHS along a map, alone and with nSL (for nSL's part,
    /// `sums::tests::sites_and_a_map_in_one_pass_match_brute_force`).
    #[test]
    fn ihs_along_a_map_matches_brute_force() {
        let _serial = many_threads();
        let mut written = 0;
        for &(seed, m, nsites) in map_panels() {
            let p = on_a_map(random_panel(seed, m, nsites));
            for (bp, scale, max_gap, trunc) in [
                (UNLIMITED, f64::INFINITY, None, true),
                (300_000, 20_000.0, None, false),
                (2_000_000, 20_000.0, Some(48_000), false),
            ] {
                for alt in [false, true] {
                    let gaps = Gaps::new(scale, max_gap).with_trunc_ok(trunc);
                    let ihs = Params {
                        gaps,
                        alt,
                        ..ihs_params(bp)
                    };
                    let nsl = NslParams {
                        max_extend_sites: Some(20),
                        gaps,
                        alt,
                    };
                    let what = format!("m {m}, reach {bp}, scale {scale}, alt {alt}");
                    let want = brute_ihs(&p, &ihs);
                    let want = (&want[..], &gaps);
                    let both = IhsNsl { ihs, nsl };
                    written += every_path_follows_the_map(&p, &ihs, want, |l| *l, &what);
                    every_path_follows_the_map(&p, &both, want, |l| l.0, &what);
                }
            }
        }
        assert!(written > 500, "{written}");
    }

    #[test]
    fn ihs_and_nsl_scanned_together_equal_each_alone() {
        for (seed, m) in [(5, 10), (6, 40), (7, 70)] {
            let mut p = random_panel(seed, m, 300);
            for genetic in [false, true] {
                p.genetic = genetic.then(|| {
                    let mut g = 0.0;
                    (0..p.nsites())
                        .map(|i| {
                            g += 0.01 + 0.03 * ((i * 7919) % 13) as f64;
                            g
                        })
                        .collect()
                });
                let both = IhsNsl {
                    ihs: Params {
                        gaps: Gaps::new(20_000.0, None),
                        alt: false,
                        ..ihs_params(400_000)
                    },
                    nsl: NslParams {
                        max_extend_sites: Some(30),
                        gaps: Gaps::new(20_000.0, Some(40_000)),
                        alt: false,
                    },
                };
                let n = p.nsites();
                for (lo, hi, rs, re) in [(0, n, 0, n), (0, n, n / 3, 2 * n / 3)] {
                    let pair = both.scan_range(&p, lo, hi, rs, re);
                    let ihs = both.ihs.scan_range(&p, lo, hi, rs, re);
                    let nsl = both.nsl.scan_range(&p, lo, hi, rs, re);
                    for (i, ((a, b), (x, y))) in pair.iter().zip(ihs.iter().zip(&nsl)).enumerate() {
                        assert!(identical(a, x), "iHS: seed {seed}, map {genetic}, core {i}");
                        assert!(identical(b, y), "nSL: seed {seed}, map {genetic}, core {i}");
                    }
                }
            }
        }
    }
}
