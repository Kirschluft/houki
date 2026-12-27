//! selscan's XP-EHH rules (v3.2.0, the phased loop `calc_ehh_unidirection`,
//! stats/xpihh.cpp:354-590, and `calc_xpihh`, :708-757).
//!
//! The panel holds two populations (`Panel::split`): the first is the one
//! studied (selscan's query, `--pop`), the second the reference
//! (`--ref-pop`). For each, the EHH of the site, not of one allele: the pairs
//! of its haplotypes that agree from the core on, over all its pairs, so at
//! the core itself the pairs within its alleles. Each population's EHH is
//! integrated, without a freeze, as iHS's is (distance as `Distance`, gap
//! scaling as selscan's); the pooled EHH of both decides when to stop.
//!
//! In order, from the core outwards (selscan's loop):
//! - pooled EHH at or below the cutoff: stop, the locus is written (tested
//!   at the top of the loop, so after the last site integrated);
//! - the sequence end: the locus is not written (unless --trunc-ok);
//! - a gap of more than `max_gap_bp` before the next site: the locus is not
//!   written (`--max-gap`);
//! - integrate the site; physical distance from the core at or beyond
//!   the reach (`XpParams::extend`): stop, written.
//!
//! A locus is also not written when either iHH is 0 (`Locus::reported`), as
//! selscan skips it. XP-EHH is log10(iHH1 / iHH2) with 1 the first
//! population: above 0, longer haplotypes in the population studied.
//!
//! XP-nSL (selscan --xpnsl, the same loop's `CALC_XPNSL` branches) is this
//! integrator with nSL's step: one site, scaled by min(1, gap_scale / gap)
//! (`SiteSteps`), and its curves end `--max-extend-nsl` sites out
//! (`Reach::Sites`) instead of by distance; the pooled stop and --max-gap
//! are the same.
//!
//! Unphased XP-EHH and XP-nSL (selscan 3.2.0 --unphased,
//! `calc_ehh_unidirection_unphased`, stats/xpihh.cpp:74-349, and
//! `calc_xpihh`, :708-757) are the same loop over individuals
//! (`Individuals`): haplotypes 2i and 2i+1 are individual i, its genotype
//! their alleles' sum. A population's EHH is the pairs of its individuals
//! whose genotypes agree from the core on, over all its pairs, so at the
//! core the pairs within its three genotypes (:135-162, `assign_groups` in
//! xpihh.h:75-159 groups by genotype, and each step splits the groups by
//! genotypes 1 and 2, :242-304). A core is not scored when every individual
//! of both populations has one genotype (:716-724).
//!
//! In either, a population whose samples are all distinct is no longer
//! integrated (:329-336; phased the same through `totgc != nhaps`): its
//! binomial EHH is 0 then, its --alt EHH (squared group frequencies,
//! `Norm`) 1/n.
//!
//! With --wagh (selscan 3.2.0, phased :413-416; unphased :125-128, which
//! its command line refuses), each population's EHH is over the pairs within
//! its core alleles instead of all its pairs, so it starts at 1 (Wagh et al.
//! 2012). The pooled EHH, the stop, stays over all pairs (:483, "TODO:
//! should i do for WAGH as well?"). selscan's --alt takes precedence over
//! it; houki refuses the two together.

use super::ihs::Distance;
use super::sums::{Curve, Exact, sites_fit};
use super::{
    Gaps, Homozygosity, LazyIntegrator, LengthOf, Limit, Norm, Now, Reach, StepsOf, decayed_pairs,
    with_distance, with_homozygosity,
};
use crate::families::choose2;
use crate::incremental::{GenotypePops, Pops, Rule};
use crate::panel::Panel;
use crate::scan::{Half, Locus, Statistic, halves, pair_halves};
use crate::schedule::Teams;

/// selscan's --max-gap default, in bp.
pub const DEFAULT_MAX_GAP_BP: u64 = 200_000;

/// XP-EHH and XP-nSL scan parameters.
#[derive(Clone, Copy, Debug)]
pub struct XpParams {
    /// Stop once the pooled EHH is at or below this.
    pub cutoff: f64,
    /// How far a curve may extend: `Reach::Bp` in bp (XP-EHH's
    /// --max-extend), `Reach::Sites` (XP-nSL's --max-extend-nsl), or
    /// `Reach::Unbounded`.
    pub extend: Reach,
    /// XP-nSL: steps of one site (`SiteSteps`); XP-EHH otherwise, by the
    /// panel's distance. Not read off `extend`: XP-nSL may be unbounded.
    pub nsl: bool,
    /// `--gap-scale` and `--max-gap`.
    pub gaps: Gaps,
    /// Individuals' genotypes (`--unphased`) instead of haplotypes.
    pub unphased: bool,
    /// `--alt`: EHH from squared group frequencies (`Norm`).
    pub alt: bool,
    /// `--wagh`: each population's EHH over the pairs within its core
    /// alleles (binomial only).
    pub wagh: bool,
}

/// Evaluate `$body` with `$s` bound to the samples `$params` compares:
/// `Haplotypes`, or `Genotypes` for `--unphased`, each compiled apart.
macro_rules! with_samples {
    ($params:expr, |$s:ident| $body:expr) => {
        if $params.unphased {
            let $s = Genotypes;
            $body
        } else {
            let $s = Haplotypes;
            $body
        }
    };
}

/// XP-EHH and XP-nSL: the panel's two populations (`Panel::split`).
/// XP-nSL steps by sites; XP-EHH by the panel's distance, one compiled scan
/// for each, as iHS.
impl Statistic for XpParams {
    type Out = Locus;
    type Half = Half;
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    fn grouped(&self) -> bool {
        !self.unphased
    }

    fn reach(&self) -> Reach {
        self.extend
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<Half> {
        let params = *self;
        with_homozygosity!(params.alt, |hom| {
            with_samples!(params, |samples| {
                if params.sites() {
                    let xpnsl = XpEhh::new(p, params, SiteSteps, samples, hom);
                    return halves(p, order, ncores, &xpnsl);
                }
                with_distance!(p, |distance| {
                    halves(
                        p,
                        order,
                        ncores,
                        &XpEhh::new(p, params, distance, samples, hom),
                    )
                })
            })
        })
    }
}

/// XP-EHH and XP-nSL in one pass, as `IhsNsl`: both count pairs within each
/// population (`IncrementalPops`), on the same sites.
#[derive(Clone, Copy, Debug)]
pub struct XpJoint {
    pub xpehh: XpParams,
    pub xpnsl: XpParams,
}

impl Statistic for XpJoint {
    type Out = (Locus, Locus);
    type Half = (Half, Half);
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    fn grouped(&self) -> bool {
        !self.xpehh.unphased
    }

    fn reach(&self) -> Reach {
        self.xpehh.reach().union(self.xpnsl.reach())
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<(Half, Half)> {
        debug_assert_eq!(self.xpehh.unphased, self.xpnsl.unphased);
        debug_assert_eq!(self.xpehh.alt, self.xpnsl.alt);
        debug_assert_eq!(self.xpehh.wagh, self.xpnsl.wagh);
        debug_assert!(!self.xpehh.nsl && self.xpnsl.nsl);
        let params = self.xpehh;
        with_homozygosity!(params.alt, |hom| {
            with_samples!(params, |samples| {
                let xpnsl = XpEhh::new(p, self.xpnsl, SiteSteps, samples, hom);
                with_distance!(p, |distance| {
                    let xpehh = XpEhh::new(p, params, distance, samples, hom);
                    pair_halves(p, order, ncores, &xpehh, &xpnsl)
                })
            })
        })
    }
}

impl XpParams {
    /// XP-nSL: steps of one site.
    pub fn sites(&self) -> bool {
        self.nsl
    }
}

/// XP-nSL's distance: a step is one site, scaled over long gaps
/// (`Gaps::site_length`, as nSL's); no map.
#[derive(Clone, Copy, Debug)]
pub struct SiteSteps;

impl Distance for SiteSteps {
    const SITES: bool = true;
    type At = u64;

    #[inline]
    fn at(self, p: &Panel, site: usize) -> u64 {
        p.pos[site]
    }

    #[inline]
    fn step(self, prev: u64, cur: u64, gaps: &Gaps) -> f64 {
        gaps.site(prev, cur)
    }

    type Curve = Exact;

    #[inline]
    fn length(self, prev: (u64, u64), cur: (u64, u64), gaps: &Gaps) -> u128 {
        gaps.site_length(prev.0, cur.0)
    }
}

/// What an XP scan compares within each population: haplotypes by allele,
/// or individuals by genotype (`--unphased`).
pub trait Samples: Copy {
    /// The engine's rule, which counts the pairs that agree: [first, second,
    /// pooled].
    type Rule: Rule<Sums = [u64; 3], Until = [u64; 3]>;
    /// At core `site`: the pairs that agree there, and the samples, [first,
    /// second, pooled].
    fn core(p: &Panel, site: usize) -> ([u64; 3], [u64; 3]);
    /// The samples of both populations.
    fn pooled(p: &Panel) -> u64;
}

/// Phased data: haplotypes `0..split` and the rest.
#[derive(Clone, Copy, Debug)]
pub struct Haplotypes;

impl Samples for Haplotypes {
    type Rule = Pops;
    fn pooled(p: &Panel) -> u64 {
        p.m as u64
    }
    fn core(p: &Panel, site: usize) -> ([u64; 3], [u64; 3]) {
        let split = p
            .split
            .expect("XP-EHH reads two populations (Panel::split)");
        let (m, n1) = (p.m as u64, p.n1[site] as u64);
        let (na, nb) = (split as u64, m - split as u64);
        let n1a = p.ones_below(site, split) as u64;
        let within = |n: u64, ones: u64| choose2(n - ones) + choose2(ones);
        (
            [within(na, n1a), within(nb, n1 - n1a), within(m, n1)],
            [na, nb, m],
        )
    }
}

/// Unphased data: individuals (haplotypes 2i, 2i+1) `0..split / 2` and the
/// rest, by genotype.
#[derive(Clone, Copy, Debug)]
pub struct Genotypes;

impl Samples for Genotypes {
    type Rule = GenotypePops;
    fn pooled(p: &Panel) -> u64 {
        (p.m / 2) as u64
    }
    /// By popcount, as the engine's column counts (a loop over the
    /// individuals would run on a team's leader alone).
    fn core(p: &Panel, site: usize) -> ([u64; 3], [u64; 3]) {
        let split = p
            .split
            .expect("XP-EHH reads two populations (Panel::split)");
        // Individuals of each genotype among `n` of them, with `ones`
        // alleles 1 and `het` heterozygotes.
        let genotypes = |n: u64, ones: u64, het: u64| {
            let two = (ones - het) / 2;
            [n - het - two, het, two]
        };
        let (ones, het) = (p.n1[site] as u64, p.hets(site) as u64);
        let (ones_a, het_a) = (
            p.ones_below(site, split) as u64,
            p.hets_below(site, split) as u64,
        );
        let (na, nb) = ((split / 2) as u64, ((p.m - split) / 2) as u64);
        let a = genotypes(na, ones_a, het_a);
        let b = genotypes(nb, ones - ones_a, het - het_a);
        let pooled = genotypes(na + nb, ones, het);
        let within = |c: [u64; 3]| c.iter().map(|&x| choose2(x)).sum::<u64>();
        ([within(a), within(b), within(pooled)], [na, nb, na + nb])
    }
}

/// XP-EHH's integrator; `D` is what a step measures, as for iHS, and `S`
/// what is compared, `H` how EHH is formed from pairs (`--alt`: `Squared`).
pub struct XpEhh<D: Distance, S: Samples, H: Homozygosity> {
    pub params: XpParams,
    /// The max-extend test from the parameters, built once per scan.
    limit: Limit<D>,
    /// The most pooled pairs that agree at a stop (`decayed_pairs`).
    decayed: i64,
    pub distance: D,
    pub samples: S,
    pub hom: H,
}

impl<D: Distance, S: Samples, H: Homozygosity> XpEhh<D, S, H> {
    pub fn new(p: &Panel, params: XpParams, distance: D, samples: S, hom: H) -> XpEhh<D, S, H> {
        let fit = !D::SITES || sites_fit(p);
        assert!(fit, "too many haplotypes and sites for XP-nSL's sums");
        XpEhh {
            params,
            limit: Limit::new(params.extend),
            decayed: decayed_pairs::<H>(S::pooled(p), params.cutoff),
            distance,
            samples,
            hom,
        }
    }
}

/// One core in one direction; index 0 is the first population, 1 the
/// second.
pub struct XpCore<C> {
    curves: [C; 2],
    /// EHH from pairs (`Norm`) of each population.
    norm: [Norm; 2],
    /// Whether each population's curve goes on: until the core stops, and
    /// with --alt only while some pair of it agrees. One whose samples are
    /// all distinct is no longer integrated (xpihh.cpp:329-336 and the
    /// phased loop's `totgc != nhaps`); binomial its EHH is 0 then, and the
    /// integral the same.
    open: [bool; 2],
    /// The max-extend cap's base (`Limit`).
    base: u64,
    first: u32,
    last: u32,
    done: bool,
    /// The range ended before a stop (without --trunc-ok), or a gap over
    /// --max-gap was crossed.
    truncated: bool,
}

impl<D: Distance, S: Samples, H: Homozygosity> XpEhh<D, S, H> {
    /// The constant stretch since the last change through step `to`.
    #[inline(always)]
    fn run(&self, core: &mut XpCore<D::Curve>, to: usize, steps: &StepsOf<Self>) {
        for (curve, open) in core.curves.iter_mut().zip(core.open) {
            if open {
                curve.run(&steps.along, core.last as usize, to);
            }
        }
        core.last = to as u32;
    }

    /// Population `k`'s curve ends at `now`. One of fewer than two samples
    /// (binomial) has none, and the locus is not written.
    #[inline]
    fn end(&self, core: &mut XpCore<D::Curve>, k: usize, now: &Now<Self>) {
        if core.norm[k].defined() {
            let end = now.end(core.first, k, now.pairs[k]);
            core.curves[k].end::<H>(&now.steps.along, core.norm[k], end);
        }
        core.open[k] = false;
    }

    /// Whether the core's curve has reached its end at `step` (panel `site`).
    #[inline]
    fn out_of_reach(&self, p: &Panel, core: &XpCore<D::Curve>, step: usize, site: usize) -> bool {
        self.limit.reached(p, step, site, core.base)
    }

    /// The core stops at `now`, after integrating it: written, unless it
    /// crossed a gap over --max-gap on the way (or it is `at_end` of the
    /// range).
    #[inline]
    fn stop_at(&self, core: &mut XpCore<D::Curve>, now: &Now<Self>, at_end: bool) {
        for k in 0..2 {
            if core.open[k] {
                self.end(core, k, now);
            }
        }
        core.done = true;
        let gaps = &self.params.gaps;
        core.truncated = gaps.cut(now.steps, core.first as usize, now.step, at_end);
    }
}

impl<D: Distance, S: Samples, H: Homozygosity> LazyIntegrator for XpEhh<D, S, H> {
    type Core = XpCore<D::Curve>;
    type Half = Half;
    type Rule = S::Rule;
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

    fn begin(&self, p: &Panel, site: usize, step: usize) -> Self::Core {
        let (agree, samples) = S::core(p, site);
        let mut norm = [samples[0], samples[1]].map(Norm::new::<H>);
        // --wagh: over the pairs within the core's alleles. A population
        // with none (every allele once) keeps its EHH 0 either way; selscan
        // never integrates it (totgc == nhaps).
        if self.params.wagh {
            debug_assert!(!H::SQUARED, "--wagh is binomial");
            for (norm, &agree) in norm.iter_mut().zip(&agree) {
                if agree > 0 {
                    *norm = Norm::pairs(agree);
                }
            }
        }
        // selscan tests the pooled EHH before the first site too; then both
        // iHH stay 0 and the locus is not written. So is a core where every
        // sample of both populations agrees (no variation).
        let done = agree[2] as i64 <= self.decayed || agree[2] == choose2(samples[2]);
        XpCore {
            curves: [0, 1].map(|k| D::Curve::new(norm[k].ratio::<H>(agree[k]))),
            norm,
            open: [0, 1].map(|k| !H::SQUARED || agree[k] > 0),
            base: self.limit.base(p, step, site),
            first: step as u32,
            last: step as u32,
            done,
            truncated: !done,
        }
    }

    /// New pair counts: the constant stretch before them, then this step's
    /// trapezoid for each population, then the stops.
    #[inline(always)]
    fn change(&self, p: &Panel, core: &mut Self::Core, site: usize, now: &Now<Self>) {
        self.run(core, now.step - 1, now.steps);
        for k in 0..2 {
            if core.open[k] {
                let (norm, pairs) = (core.norm[k], now.pairs[k]);
                core.curves[k].change(&now.steps.along, now.step, || norm.ratio::<H>(pairs));
                if H::SQUARED && pairs == 0 {
                    self.end(core, k, now);
                }
            }
        }
        core.last = now.step as u32;
        if now.pairs[2] as i64 <= self.decayed || self.out_of_reach(p, core, now.step, site) {
            self.stop_at(core, now, false);
        }
    }

    /// Where the pooled EHH falls to the cutoff, and with --alt also where a
    /// population's last pair goes.
    #[inline]
    fn until(&self, core: &Self::Core, _pairs: [u64; 3]) -> [u64; 3] {
        let [a, b] = core.open.map(|open| (H::SQUARED && open) as u64);
        [a, b, (self.decayed + 1) as u64]
    }

    #[inline]
    fn reached(&self, p: &Panel, core: &Self::Core, step: usize, site: usize) -> bool {
        self.out_of_reach(p, core, step, site)
    }

    fn stop(&self, core: &mut Self::Core, now: &Now<Self>) {
        self.run(core, now.step, now.steps);
        self.stop_at(core, now, false);
    }

    fn finish(&self, core: &mut Self::Core, now: &Now<Self>) {
        self.run(core, now.step, now.steps);
        self.stop_at(core, now, true);
    }

    #[inline]
    fn result(&self, core: &Self::Core) -> Half {
        let [first, second] = core.curves.each_ref().map(|c| c.integral());
        (first, second, core.truncated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{
        as_by_hand, brute_xpehh, every_path_follows_the_map, many_threads, map_panels, on_a_map,
        over_groups, random_panel,
    };

    #[test]
    fn xpehh_scan_matches_brute_force() {
        scan_equals_brute_force();
    }

    /// XP-EHH along a map, phased and unphased, alone and with XP-nSL (for
    /// XP-nSL's part,
    /// `sums::tests::sites_and_a_map_in_one_pass_match_brute_force`).
    #[test]
    fn xpehh_along_a_map_matches_brute_force() {
        let _serial = many_threads();
        let mut written = 0;
        for (&(seed, m, nsites), unphased) in
            map_panels().iter().flat_map(|x| [(x, false), (x, true)])
        {
            let mut p = on_a_map(random_panel(seed, m, nsites));
            p.split = Some(m / 4 * 2);
            for (bp, scale, max_gap, trunc) in [
                (Reach::Unbounded, f64::INFINITY, None, true),
                (Reach::Bp(300_000), 20_000.0, None, false),
                (Reach::Bp(2_000_000), 20_000.0, Some(48_000), false),
            ] {
                for (alt, wagh) in [(false, false), (true, false), (false, true)] {
                    let gaps = Gaps::new(scale, max_gap).with_trunc_ok(trunc);
                    let xp = |extend, nsl| XpParams {
                        cutoff: 0.05,
                        extend,
                        nsl,
                        gaps,
                        alt,
                        wagh,
                        unphased,
                    };
                    let (xpehh, xpnsl) = (xp(bp, false), xp(Reach::Sites(20), true));
                    let what = format!(
                        "m {m}, unphased {unphased}, {bp:?}, scale {scale}, alt {alt}, wagh {wagh}"
                    );
                    let want = brute_xpehh(&p, &xpehh);
                    let want = (&want[..], &gaps);
                    let both = XpJoint { xpehh, xpnsl };
                    written += every_path_follows_the_map(&p, &xpehh, want, |l| *l, &what);
                    every_path_follows_the_map(&p, &both, want, |l| l.0, &what);
                }
            }
        }
        assert!(written > 500, "{written}");
    }

    #[test]
    fn grouped_xpehh_scan_matches_brute_force() {
        over_groups(scan_equals_brute_force);
    }

    fn scan_equals_brute_force() {
        // Gaps are up to 50 kb: a 20 kb gap scale shortens many steps and a
        // 48 kb --max-gap cuts some extensions (4% of steps are longer).
        for ((seed, m), unphased) in [(1, 8), (2, 12), (3, 30), (4, 70)]
            .into_iter()
            .flat_map(|x| [(x, false), (x, true)])
        {
            let mut p = random_panel(seed, m, 80);
            // Unphased: populations of at least two whole individuals.
            let (edge, half) = if unphased { (4, m / 4 * 2) } else { (2, m / 2) };
            for split in [edge, half, m - edge] {
                p.split = Some(split);
                // XP-EHH by Mb, XP-nSL by sites.
                // The last two with --trunc-ok.
                // XP-nSL unbounded too (--max-extend-nsl 0).
                for ((extend, nsl, gap_scale_bp, max_gap_bp, trunc), alt, wagh) in [
                    (Reach::Unbounded, false, f64::INFINITY, None, false),
                    (Reach::Bp(300_000), false, 20_000.0, None, false),
                    (Reach::Bp(2_000_000), false, 20_000.0, Some(48_000), false),
                    (Reach::Sites(5), true, f64::INFINITY, None, false),
                    (Reach::Sites(20), true, 20_000.0, Some(48_000), false),
                    (Reach::Unbounded, true, 20_000.0, Some(48_000), false),
                    (Reach::Unbounded, false, f64::INFINITY, None, true),
                    (Reach::Bp(2_000_000), false, 20_000.0, Some(48_000), true),
                ]
                .into_iter()
                .flat_map(|r| [(r, false, false), (r, true, false), (r, false, true)])
                {
                    let prm = XpParams {
                        cutoff: 0.05,
                        extend,
                        nsl,
                        gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                        alt,
                        wagh,
                        unphased,
                    };
                    let n = p.nsites();
                    let got = prm.scan_range(&p, 0, n, 0, n);
                    let want = brute_xpehh(&p, &prm);
                    for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                        let ok = as_by_hand(g, w, &prm.gaps);
                        assert!(
                            ok,
                            "seed {seed}, m {m}, unphased {unphased}, split {split}, extend {extend:?}, \
                             trunc {trunc}, alt {alt}, wagh {wagh}, \
                             max_gap {max_gap_bp:?}, site {s}: {:?} vs {:?}",
                            (
                                g.ihh1_left,
                                g.ihh1_right,
                                g.ihh0_left,
                                g.ihh0_right,
                                g.truncated
                            ),
                            (
                                w.ihh1_left,
                                w.ihh1_right,
                                w.ihh0_left,
                                w.ihh0_right,
                                w.truncated
                            )
                        );
                    }
                    assert!(got.iter().any(|l| !l.truncated));
                }
            }
        }
    }
}
