//! Rsb (Tang et al. 2007) by rehh 3.2.3's rules: `calc_ehhs` (src/calc_ehhs.c),
//! `integrate` (src/integrate.c), as `scan_hh` calls them (src/CALL_SCAN_HH.c,
//! R/scan_hh.R) with its defaults, and `ines2rsb` (R/ines2rsb.R).
//!
//! The panel holds two populations (`Panel::split`), as for XP-EHH. For each
//! population and core, nEHHS at a site is the share of the pairs within the
//! core's alleles that also agree from the core to that site: the EHHS of the
//! site, sum n_h (n_h - 1) / (n (n - 1.0)) over the groups identical that far
//! (src/homozygosity.c:20-22, called at calc_ehhs.c:30), divided by the same
//! sum over the core's alleles (calc_ehhs.c:61-62). Two divisions in that
//! order, as rehh, so a value at the cutoff compares as it does there. It is 1
//! at the core (:117). This is the curve of XP-EHH's `--wagh`, counted by the
//! same engine (`IncrementalPops`).
//!
//! From the core outwards, each population on its own:
//! - nEHHS at or below the cutoff (limehhs, 0.05): the curve is 0 there and
//!   the population's walk ends (calc_ehhs.c:71-78). rehh's stop when every
//!   haplotype is distinct (limhomohaplo 2, :25-28) is the same stop, at
//!   nEHHS 0;
//! - a step to a site above the cutoff adds dx ((y0 + y1) / 2 - lb), and the
//!   step to the stop adds dx (y0 - lb)^2 / (2 y0), the area above lb under
//!   the line from y0 down to 0 (integrate.c:30-32 and :56-58), with lb, the
//!   floor of the area, the cutoff (`lower_ehhs_y_bound`, R/scan_hh.R:94);
//! - a step across a gap over `--max-gap` drops the locus (integrate.c:18-24,
//!   tested before the step, so the last step counts too); `--gap-scale`
//!   caps a step (:25-27). rehh has neither by default (R/scan_hh.R:122-131).
//! - a curve that reaches the sequence end above the cutoff drops the locus
//!   (integrate.c:8-10, `discard_integration_at_border`), unless
//!   `--trunc-ok`.
//!
//! A population where no core allele occurs twice has no curve and INES 0
//! (calc_ehhs.c:113-116, integrate.c:12-14). INES is the sum of both sides
//! (CALL_SCAN_HH.c:116-117). The core goes on until both populations have
//! stopped. Two rules are houki's: a step is the panel's distance (Mb, or the
//! map), not bp, which scales INES and leaves Rsb as it is; and a reach
//! (`Reach`, as XP-EHH's --max-extend) may end both curves early, after the
//! site that reaches it, and the locus is written.
//!
//! Rsb is ln(INES1 / INES2), 1 the first population (R/ines2rsb.R:258-259),
//! and missing where either INES is 0 (:262). Its standardisation by the
//! median and SD of all loci (:268-270) is done in `post`.
//!
//! Unphased (`--unphased`), the samples are individuals (haplotypes 2i and
//! 2i+1), compared by genotype as unphased XP-EHH compares them (selscan
//! 3.2.0 stats/xpihh.cpp:74-349, `Genotypes`): nEHHS is the share of the
//! pairs of individuals within the core's genotypes whose genotypes also
//! agree from the core to that site, and EHHS sum g (g - 1) / (n (n - 1.0))
//! over the groups of individuals. This is houki's rule, not rehh's (whose
//! unphased EHHS is the share of the individuals homozygous at the core that
//! stay homozygous, calc_ehhs.c and haplotypes.c:108-124). The rest is as
//! phased; a core where every individual of both populations has one
//! genotype is not scored, as unphased XP's (:716-724).

use super::ihs::Distance;
use super::xpehh::{Genotypes, Haplotypes, Samples, SiteSteps, XpEhh, XpParams};
use super::{Binomial, Gaps, LazyIntegrator, Limit, Reach, Steps, with_distance};
use crate::families::choose2;
use crate::panel::Panel;
use crate::scan::{Half, Locus, Statistic, halves, pair_halves, triple_halves};
use crate::schedule::Teams;

/// The cutoff and the floor of the area, rehh's `limehhs` and
/// `lower_ehhs_y_bound` defaults.
pub const DEFAULT_RSB_CUTOFF: f64 = 0.05;

/// Rsb scan parameters.
#[derive(Clone, Copy, Debug)]
pub struct RsbParams {
    /// A population's curve stops once its nEHHS is at or below this, which
    /// is also the floor of the area.
    pub cutoff: f64,
    /// How far a curve may extend (`Reach::Bp`, or `Reach::Unbounded` as
    /// rehh).
    pub extend: Reach,
    /// `--gap-scale`, `--max-gap` and `--trunc-ok`.
    pub gaps: Gaps,
    /// Individuals' genotypes (`--unphased`) instead of haplotypes.
    pub unphased: bool,
}

/// Evaluate `$body` with `$s` bound to the samples `$unphased` selects
/// (`Haplotypes` or `Genotypes`), each compiled apart.
macro_rules! with_samples {
    ($unphased:expr, |$s:ident| $body:expr) => {
        if $unphased {
            let $s = Genotypes;
            $body
        } else {
            let $s = Haplotypes;
            $body
        }
    };
}

/// Rsb: the panel's two populations, each core's INES in both. Steps by the
/// panel's distance, one compiled scan for each and for haplotypes or
/// genotypes, as XP-EHH.
impl Statistic for RsbParams {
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
        with_samples!(self.unphased, |samples| with_distance!(p, |distance| {
            halves(p, order, ncores, &Rsb::new(*self, distance, samples))
        }))
    }
}

/// XP-EHH or XP-nSL and Rsb in one pass, as `XpJoint`: the same engine
/// (`IncrementalPops`, or `IncrementalGenoPops` unphased) on the same sites.
/// Rsb does not take --alt, so XP here is binomial.
#[derive(Clone, Copy, Debug)]
pub struct XpRsb {
    pub xp: XpParams,
    pub rsb: RsbParams,
}

impl Statistic for XpRsb {
    type Out = (Locus, Locus);
    type Half = (Half, Half);
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    fn grouped(&self) -> bool {
        !self.rsb.unphased
    }

    fn reach(&self) -> Reach {
        self.xp.reach().union(self.rsb.extend)
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<(Half, Half)> {
        debug_assert!(!self.xp.alt);
        debug_assert_eq!(self.xp.unphased, self.rsb.unphased);
        with_samples!(self.rsb.unphased, |samples| with_distance!(p, |distance| {
            let rsb = Rsb::new(self.rsb, distance, samples);
            if self.xp.sites() {
                let xpnsl = XpEhh::new(p, self.xp, SiteSteps, samples, Binomial);
                pair_halves(p, order, ncores, &xpnsl, &rsb)
            } else {
                let xpehh = XpEhh::new(p, self.xp, distance, samples, Binomial);
                pair_halves(p, order, ncores, &xpehh, &rsb)
            }
        }))
    }
}

/// XP-EHH, XP-nSL and Rsb in one pass (`XpJoint` and `XpRsb`).
#[derive(Clone, Copy, Debug)]
pub struct XpJointRsb {
    pub xpehh: XpParams,
    pub xpnsl: XpParams,
    pub rsb: RsbParams,
}

impl Statistic for XpJointRsb {
    type Out = (Locus, Locus, Locus);
    type Half = (Half, Half, Half);
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    fn grouped(&self) -> bool {
        !self.rsb.unphased
    }

    fn reach(&self) -> Reach {
        self.xpehh
            .reach()
            .union(self.xpnsl.reach())
            .union(self.rsb.extend)
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<(Half, Half, Half)> {
        debug_assert!(!self.xpehh.alt && !self.xpnsl.alt);
        debug_assert_eq!(self.xpehh.unphased, self.rsb.unphased);
        debug_assert_eq!(self.xpnsl.unphased, self.rsb.unphased);
        debug_assert!(!self.xpehh.nsl && self.xpnsl.nsl);
        with_samples!(self.rsb.unphased, |samples| {
            let xpnsl = XpEhh::new(p, self.xpnsl, SiteSteps, samples, Binomial);
            with_distance!(p, |distance| {
                let xpehh = XpEhh::new(p, self.xpehh, distance, samples, Binomial);
                let rsb = Rsb::new(self.rsb, distance, samples);
                triple_halves(p, order, ncores, &xpehh, &xpnsl, &rsb)
            })
        })
    }
}

/// Rsb's integrator; `D` is what a step measures, `S` what is compared.
pub struct Rsb<D: Distance, S: Samples> {
    params: RsbParams,
    /// The max-extend test from the parameters, built once per scan.
    limit: Limit<D>,
    distance: D,
    /// Only its type is read.
    _samples: S,
}

impl<D: Distance, S: Samples> Rsb<D, S> {
    pub fn new(params: RsbParams, distance: D, samples: S) -> Rsb<D, S> {
        Rsb {
            params,
            limit: Limit::new(params.extend),
            distance,
            _samples: samples,
        }
    }
}

/// One population's curve of one core in one direction.
#[derive(Clone, Copy, Debug)]
struct Curve {
    /// INES so far.
    ines: f64,
    /// nEHHS since the last change.
    y: f64,
    /// n (n - 1.0), EHHS's denominator (homozygosity.c:22).
    pairs_norm: f64,
    /// The homozygosity of the core's alleles (calc_ehhs.c:62).
    focal: f64,
    /// Still above the cutoff.
    open: bool,
}

impl Curve {
    /// The curve of a population of `n` samples, `within` pairs of them
    /// sharing the core's allele (genotype, unphased); none (INES 0) without such a pair
    /// (calc_ehhs.c:113-116).
    fn new(n: u64, within: u64) -> Curve {
        let pairs_norm = n as f64 * (n as f64 - 1.0);
        Curve {
            ines: 0.0,
            y: 1.0,
            pairs_norm,
            focal: Curve::homozygosity(pairs_norm, within),
            open: within > 0,
        }
    }

    /// sum g (g - 1) / (n (n - 1.0)) of groups with `pairs` pairs in all
    /// (homozygosity.c:20-22): 2 pairs, divided as rehh divides.
    #[inline]
    fn homozygosity(pairs_norm: f64, pairs: u64) -> f64 {
        // Below 2^63, and a signed conversion is one instruction.
        (2 * pairs) as i64 as f64 / pairs_norm
    }

    /// The constant stretch of `span` up to the step before a change, or
    /// through a stop.
    #[inline]
    fn run(&mut self, span: f64, floor: f64) {
        if self.open {
            self.ines += (self.y - floor) * span;
        }
    }

    /// A step of `dist` to a site where `pairs` pairs agree: the trapezoid
    /// above the floor, or the triangle down to 0 at a stop
    /// (integrate.c:30-32, calc_ehhs.c:61-78).
    #[inline]
    fn step(&mut self, pairs: u64, dist: f64, cutoff: f64) {
        if !self.open {
            return;
        }
        let y = Curve::homozygosity(self.pairs_norm, pairs) / self.focal;
        let (y0, floor) = (self.y, cutoff);
        if y <= cutoff {
            self.ines += dist * (y0 - floor) * (y0 - floor) / (2.0 * y0);
            self.open = false;
        } else {
            self.ines += dist * ((y0 + y) / 2.0 - floor);
            self.y = y;
        }
    }
}

/// One core in one direction: both populations' curves.
pub struct RsbCore {
    curves: [Curve; 2],
    /// The max-extend cap's base (`Limit`).
    base: u64,
    first: u32,
    last: u32,
    done: bool,
    /// A curve reached the range's end above the cutoff (without
    /// --trunc-ok), or a gap over --max-gap was crossed.
    truncated: bool,
}

impl<D: Distance, S: Samples> Rsb<D, S> {
    #[inline]
    fn run_to(&self, core: &mut RsbCore, b: usize, steps: &Steps) {
        let span = steps.span(core.last as usize, b);
        for c in &mut core.curves {
            c.run(span, self.params.cutoff);
        }
        core.last = b as u32;
    }

    #[inline]
    fn out_of_reach(&self, p: &Panel, core: &RsbCore, step: usize, site: usize) -> bool {
        self.limit.reached(p, step, site, core.base)
    }

    /// Both curves end at `step`: written, unless one crossed a gap over
    /// --max-gap on the way (the later stop's support covers the other's).
    #[inline]
    fn stop_at(&self, core: &mut RsbCore, step: usize, steps: &Steps) {
        core.done = true;
        core.truncated = self
            .params
            .gaps
            .cut(steps, core.first as usize, step, false);
    }
}

impl<D: Distance, S: Samples> LazyIntegrator for Rsb<D, S> {
    type Core = RsbCore;
    type Half = Half;
    type Pairs = [u64; 3];
    type Engine = S::Engine;
    /// What the distance needs, and the position in bp for --max-gap.
    type At = (D::At, u64);

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> (D::At, u64) {
        self.distance.point(p, site)
    }

    #[inline]
    fn step(&self, prev: (D::At, u64), here: (D::At, u64)) -> f64 {
        self.distance.step(prev.0, here.0, &self.params.gaps)
    }

    const BARRIERS: bool = true;

    #[inline]
    fn barrier(&self, prev: (D::At, u64), here: (D::At, u64)) -> bool {
        self.params.gaps.crosses(prev.1, here.1)
    }

    #[inline]
    fn done(&self, core: &RsbCore) -> bool {
        core.done
    }

    fn begin(&self, p: &Panel, site: usize, step: usize) -> RsbCore {
        let (within, n) = S::core(p, site);
        let mut curves = [Curve::new(n[0], within[0]), Curve::new(n[1], within[1])];
        // Unphased, a core where every individual has one genotype is not
        // scored (xpihh.cpp:716-724): no curve, INES 0. Phased, such a site
        // is monomorphic and not read.
        if self.params.unphased && within[2] == choose2(n[2]) {
            curves.iter_mut().for_each(|c| c.open = false);
        }
        RsbCore {
            done: !curves.iter().any(|c| c.open),
            curves,
            base: self.limit.base(p, step, site),
            first: step as u32,
            last: step as u32,
            truncated: false,
        }
    }

    #[inline(always)]
    fn change(
        &self,
        p: &Panel,
        core: &mut RsbCore,
        step: usize,
        site: usize,
        [sa, sb, _]: [u64; 3],
        steps: &Steps,
    ) {
        self.run_to(core, step - 1, steps);
        let dist = steps.step(step);
        core.curves[0].step(sa, dist, self.params.cutoff);
        core.curves[1].step(sb, dist, self.params.cutoff);
        core.last = step as u32;
        if !core.curves.iter().any(|c| c.open) || self.out_of_reach(p, core, step, site) {
            self.stop_at(core, step, steps);
        }
    }

    #[inline]
    fn reached(&self, p: &Panel, core: &RsbCore, step: usize, site: usize) -> bool {
        self.out_of_reach(p, core, step, site)
    }

    fn stop(&self, core: &mut RsbCore, step: usize, steps: &Steps) {
        self.run_to(core, step, steps);
        self.stop_at(core, step, steps);
    }

    fn finish(&self, core: &mut RsbCore, step: usize, steps: &Steps) {
        self.run_to(core, step, steps);
        core.truncated = self.params.gaps.cut(steps, core.first as usize, step, true);
    }

    #[inline]
    fn result(&self, core: &RsbCore) -> Half {
        (core.curves[0].ines, core.curves[1].ines, core.truncated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{brute_rsb, close, over_groups, panel, random_panel};

    #[test]
    fn brute_force_matches_a_hand_count() {
        // Haplotypes a0-a3 and b0-b3, one site per Mb, core at site 2. In
        // the first population (core alleles 0011) every haplotype is
        // distinct one site out: nEHHS 0, each side (1 - 0.05)^2 / 2. In the
        // second (0001) one pair of three is left one site out (1/3), none
        // two sites out: each side (1 + 1/3) / 2 - 0.05, then
        // (1/3 - 0.05)^2 / (2/3).
        let p = {
            let mut p = panel(&[
                &[0, 0, 0, 0, 0, 1, 0, 0],
                &[0, 1, 0, 1, 0, 0, 1, 0],
                &[0, 0, 1, 1, 0, 0, 0, 1],
                &[0, 1, 0, 1, 0, 0, 1, 0],
                &[0, 0, 0, 0, 0, 1, 0, 0],
            ]);
            p.split = Some(4);
            p
        };
        let prm = RsbParams {
            cutoff: DEFAULT_RSB_CUTOFF,
            extend: Reach::Unbounded,
            gaps: Gaps::off(),
            unphased: false,
        };
        let l = brute_rsb(&p, &prm)[2];
        let a = 0.95 * 0.95 / 2.0;
        let b = (1.0 + 1.0 / 3.0) / 2.0 - 0.05 + (1.0 / 3.0 - 0.05f64).powi(2) * 1.5;
        assert!(!l.truncated);
        for (got, want) in [
            (l.ihh1_left, a),
            (l.ihh1_right, a),
            (l.ihh0_left, b),
            (l.ihh0_right, b),
        ] {
            assert!(close(got, want), "{got} vs {want}");
        }
    }

    /// `p` with every ninth site heterozygous in every individual, where
    /// unphased Rsb writes nothing.
    fn with_het_sites(p: &Panel) -> Panel {
        let rows: Vec<Vec<u8>> = (0..p.nsites())
            .map(|s| {
                (0..p.m)
                    .map(|h| {
                        if s % 9 == 4 {
                            (h % 2) as u8
                        } else {
                            p.allele(s, h)
                        }
                    })
                    .collect()
            })
            .collect();
        let refs: Vec<&[u8]> = rows.iter().map(|r| r.as_slice()).collect();
        crate::testutil::panel_at(&p.pos, &refs)
    }

    #[test]
    fn rsb_scan_matches_brute_force() {
        scan_equals_brute_force();
    }

    #[test]
    fn grouped_rsb_scan_matches_brute_force() {
        over_groups(scan_equals_brute_force);
    }

    fn scan_equals_brute_force() {
        // Gaps up to 50 kb, so a 20 kb scale shortens many steps and a
        // 48 kb --max-gap drops some loci; populations of 2 haplotypes (or
        // individuals) have cores without a curve.
        let mut one_genotype = 0;
        for ((seed, m), unphased) in [(1, 8), (2, 12), (3, 30), (4, 70)]
            .into_iter()
            .flat_map(|x| [(x, false), (x, true)])
        {
            let mut p = random_panel(seed, m, 80);
            if unphased {
                p = with_het_sites(&p);
                one_genotype += (0..p.nsites())
                    .filter(|&s| p.hets(s) as usize == p.m / 2)
                    .count();
            }
            // Unphased: populations of whole individuals.
            let (edge, half) = if unphased { (4, m / 4 * 2) } else { (2, m / 2) };
            for split in [edge, half, m - edge] {
                p.split = Some(split);
                for (extend, gap_scale_bp, max_gap_bp, trunc) in [
                    (Reach::Unbounded, f64::INFINITY, None, false),
                    (Reach::Bp(300_000), 20_000.0, None, false),
                    (Reach::Bp(2_000_000), 20_000.0, Some(48_000), false),
                    (Reach::Unbounded, f64::INFINITY, None, true),
                    (Reach::Bp(2_000_000), 20_000.0, Some(48_000), true),
                ] {
                    let prm = RsbParams {
                        cutoff: DEFAULT_RSB_CUTOFF,
                        extend,
                        gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                        unphased,
                    };
                    let n = p.nsites();
                    let got = prm.scan_range(&p, 0, n, 0, n);
                    let want = brute_rsb(&p, &prm);
                    for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                        // A truncated locus may stop elsewhere (the brute
                        // force at the gap); only written values matter.
                        let ok = g.truncated == w.truncated
                            && (g.truncated
                                || close(g.ihh1_left, w.ihh1_left)
                                    && close(g.ihh1_right, w.ihh1_right)
                                    && close(g.ihh0_left, w.ihh0_left)
                                    && close(g.ihh0_right, w.ihh0_right));
                        assert!(
                            ok,
                            "seed {seed}, m {m}, unphased {unphased}, split {split}, {extend:?}, trunc {trunc}, \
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
                    assert!(got.iter().any(|l| l.reported()));
                }
            }
        }
        // Cores where every individual is heterozygous are tested.
        assert!(one_genotype > 0);
    }

    #[test]
    fn joint_scans_equal_each_statistic_alone() {
        joint_scans_equal_single_ones();
    }

    #[test]
    fn grouped_joint_scans_equal_each_statistic_alone() {
        over_groups(joint_scans_equal_single_ones);
    }

    fn joint_scans_equal_single_ones() {
        // XP-EHH, XP-nSL and Rsb in one scan, in any pair or all three: each
        // the same bits as its own scan, with reaches, gaps, --trunc-ok and
        // --wagh that differ between them.
        let bits = |l: &Locus| {
            [l.ihh1_left, l.ihh1_right, l.ihh0_left, l.ihh0_right]
                .map(|x| (x.to_bits(), l.truncated))
        };
        // Loci written by each statistic, so the comparison is not vacuous.
        let mut written = [0; 3];
        for ((seed, m), unphased) in [(1, 8), (2, 12), (3, 30), (4, 70)]
            .into_iter()
            .flat_map(|x| [(x, false), (x, true)])
        {
            let mut p = random_panel(seed, m, 80);
            let (edge, half) = if unphased { (4, m / 4 * 2) } else { (2, m / 2) };
            for split in [edge, half, m - edge] {
                p.split = Some(split);
                // --wagh is refused with --unphased, but the integrator has it.
                for (trunc, wagh) in [(false, false), (true, false), (false, true)] {
                    let gaps = |max_gap| Gaps::new(20_000.0, max_gap).with_trunc_ok(trunc);
                    let xp = |extend, nsl, max_gap| XpParams {
                        cutoff: 0.05,
                        extend,
                        nsl,
                        gaps: gaps(max_gap),
                        unphased,
                        alt: false,
                        wagh,
                    };
                    let xpehh = xp(Reach::Bp(300_000), false, Some(48_000));
                    let xpnsl = xp(Reach::Sites(20), true, None);
                    let rsb = RsbParams {
                        cutoff: DEFAULT_RSB_CUTOFF,
                        extend: Reach::Bp(2_000_000),
                        gaps: gaps(None),
                        unphased,
                    };
                    let n = p.nsites();
                    let alone = [
                        xpehh.scan_range(&p, 0, n, 0, n),
                        xpnsl.scan_range(&p, 0, n, 0, n),
                        rsb.scan_range(&p, 0, n, 0, n),
                    ];
                    let what =
                        format!("seed {seed}, m {m}, {unphased} split {split}, {trunc} {wagh}");
                    let all = XpJointRsb { xpehh, xpnsl, rsb }.scan_range(&p, 0, n, 0, n);
                    for (s, g) in all.iter().enumerate() {
                        for (i, l) in [g.0, g.1, g.2].iter().enumerate() {
                            assert_eq!(bits(l), bits(&alone[i][s]), "{what}, all, {i}, site {s}");
                        }
                    }
                    for (i, xp) in [(0, xpehh), (1, xpnsl)] {
                        let got = XpRsb { xp, rsb }.scan_range(&p, 0, n, 0, n);
                        for (s, g) in got.iter().enumerate() {
                            assert_eq!(bits(&g.0), bits(&alone[i][s]), "{what}, {i}, site {s}");
                            assert_eq!(bits(&g.1), bits(&alone[2][s]), "{what}, Rsb, site {s}");
                        }
                    }
                    for (w, a) in written.iter_mut().zip(&alone) {
                        *w += a.iter().filter(|l| l.reported()).count();
                    }
                }
            }
        }
        assert!(written.iter().all(|&w| w > 100), "{written:?}");
    }
}
