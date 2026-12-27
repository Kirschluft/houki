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
use super::steps::{Axis, Lengths};
use super::sums::{Curve, End, Latest, Stepwise};
use super::wide::Wide;
use super::xpehh::{Genotypes, Haplotypes, Samples, SiteSteps, XpEhh, XpParams};
use super::{Binomial, Gaps, LazyIntegrator, LengthOf, Limit, Now, Reach, StepsOf, with_distance};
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
    floor: Floor,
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
            floor: Floor::new(params.cutoff),
            limit: Limit::new(params.extend),
            distance,
            _samples: samples,
        }
    }
}

/// The floor of the area as a fraction, `num` / 2^`twos`: every cutoff is
/// one. Below 2^-107 it is taken to 2^-160, so that the areas fit (`Wide`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Floor {
    value: f64,
    num: u64,
    twos: u32,
}

impl Floor {
    /// `cutoff` is at least 0 and below 1.
    fn new(cutoff: f64) -> Floor {
        let bits = cutoff.to_bits();
        let exponent = (bits >> 52) as u32;
        let implied = if exponent > 0 { 1 << 52 } else { 0 };
        let (mut num, mut twos) = (bits & ((1 << 52) - 1) | implied, 1075 - exponent.max(1));
        if twos > 160 {
            num = num.checked_shr(twos - 160).unwrap_or(0);
            twos = 160;
        }
        // In lowest terms (0 is 0 / 1).
        let even = num.trailing_zeros().min(twos);
        Floor {
            value: cutoff,
            num: num.checked_shr(even).unwrap_or(0),
            twos: if num == 0 { 0 } else { twos - even },
        }
    }
}

/// One population at a core.
#[derive(Clone, Copy, Debug)]
struct Population {
    /// The pairs that share the core's allele (genotype, unphased).
    within: u64,
    /// n (n - 1.0), EHHS's denominator (homozygosity.c:22).
    pairs_norm: f64,
    /// The homozygosity of the core's alleles (calc_ehhs.c:62).
    focal: f64,
}

impl Population {
    /// `n` samples, `within` pairs of them sharing the core's allele.
    fn new(n: u64, within: u64) -> Population {
        let pairs_norm = n as f64 * (n as f64 - 1.0);
        Population {
            within,
            pairs_norm,
            focal: Population::homozygosity(pairs_norm, within as i64),
        }
    }

    /// sum g (g - 1) / (n (n - 1.0)) of groups with `pairs` pairs in all
    /// (homozygosity.c:20-22): 2 pairs, divided as rehh divides.
    #[inline]
    fn homozygosity(pairs_norm: f64, pairs: i64) -> f64 {
        // Below 2^63, and a signed conversion is one instruction.
        (2 * pairs) as f64 / pairs_norm
    }

    /// nEHHS where `pairs` agree (calc_ehhs.c:30 and :61-62).
    #[inline]
    fn ehhs(&self, pairs: i64) -> f64 {
        Population::homozygosity(self.pairs_norm, pairs) / self.focal
    }

    /// The most pairs whose nEHHS is at or below `cutoff`: `ehhs` rises with
    /// them, from 0.
    fn decayed(&self, cutoff: f64) -> u64 {
        let all = self.within as i64;
        let mut most = ((cutoff * all as f64) as i64).min(all);
        while most > 0 && self.ehhs(most) > cutoff {
            most -= 1;
        }
        while most < all && self.ehhs(most + 1) <= cutoff {
            most += 1;
        }
        most as u64
    }
}

/// How the area above the floor under a population's curve is summed.
pub trait Above: Curve {
    /// The pairs do not change at the steps after `from` up to `to`.
    fn stretch(&mut self, along: &Self::Track, from: usize, to: usize, floor: f64);
    /// They change at `step`, nEHHS being `y()`, above the floor: the
    /// trapezoid (integrate.c:30-32).
    fn slope(&mut self, along: &Self::Track, step: usize, floor: f64, y: impl FnOnce() -> f64);
    /// The curve ends there, with `within` pairs at its core. If it `fell` to
    /// the floor at that step, that step adds the triangle from the curve's
    /// height before it down to 0, above the floor.
    fn close(&mut self, along: &Self::Track, within: u64, floor: &Floor, end: End, fell: bool);
}

impl Above for Stepwise {
    #[inline(always)]
    fn stretch(&mut self, along: &Lengths, from: usize, to: usize, floor: f64) {
        self.sum += (self.ehh - floor) * along.span(from, to);
    }

    #[inline(always)]
    fn slope(&mut self, along: &Lengths, step: usize, floor: f64, y: impl FnOnce() -> f64) {
        let y = y();
        self.sum += along.step(step) * ((self.ehh + y) / 2.0 - floor);
        self.ehh = y;
    }

    fn close(&mut self, along: &Lengths, _within: u64, floor: &Floor, end: End, fell: bool) {
        if fell {
            let (y0, floor) = (self.ehh, floor.value);
            self.sum += along.step(end.step) * (y0 - floor) * (y0 - floor) / (2.0 * y0);
        }
    }
}

impl Above for Latest {
    #[inline(always)]
    fn stretch(&mut self, _along: &Axis, _from: usize, _to: usize, _floor: f64) {}
    #[inline(always)]
    fn slope(&mut self, _along: &Axis, _step: usize, _floor: f64, _y: impl FnOnce() -> f64) {}

    fn close(&mut self, along: &Axis, within: u64, floor: &Floor, end: End, fell: bool) {
        self.0 = above(along, within, floor, end, fell);
    }
}

/// The area above the floor, the nearest `f64` to its fraction.
///
/// Up to step T with P pairs, by trapezoids, with A twice the integral over
/// pairs (`Axis::integral`), n = `within`, L the length and f / 2^s the
/// floor, it is A / (2 n) - L f / 2^s. A curve that fell at a step of length
/// d, from Q pairs, adds d (Q / n - f / 2^s)^2 n / (2 Q). Over 2 n Q 2^2s:
///
/// > A Q 2^2s - L f n Q 2^(s+1) + d (Q 2^s - f n)^2
///
/// Each term is below 2^505: A below 2^128 (`sums::fits`), n and Q below
/// 2^49, L and d below 2^84, s at most 160 and f below 2^53.
fn above(along: &Axis, within: u64, floor: &Floor, end: End, fell: bool) -> f64 {
    let &Floor { num, twos, .. } = floor;
    // The step up to which it is trapezoids, and the pairs and the engine's
    // sum there.
    let (to, pairs, area) = if fell {
        let twice_mid = along.x(end.step - 1) + along.x(end.step);
        let latest = (end.lost as u128).wrapping_mul(twice_mid);
        let area = end.area.wrapping_sub(latest);
        (end.step - 1, end.pairs + end.lost, area)
    } else {
        (end.step, end.pairs, end.area)
    };
    let area = area.wrapping_add((2 * pairs as u128).wrapping_mul(along.x(to)));
    let length = Wide::new(along.x(to) - along.x(end.first));
    let below = length.times(num).times(within).shifted(twos + 1);
    if !fell {
        // The same without the triangle, over 2 n 2^2s.
        let above = Wide::new(area).shifted(2 * twos).minus(below);
        return along.over_wide(above, [2 * within, 1], 2 * twos);
    }
    let height = Wide::new(pairs as u128)
        .shifted(twos)
        .minus(Wide::new(num as u128 * within as u128));
    let triangle = height.squared().times_wide(along.x(end.step) - along.x(to));
    let above = Wide::new(area)
        .times(pairs)
        .shifted(2 * twos)
        .plus(triangle)
        .minus(below.times(pairs));
    along.over_wide(above, [2 * within, pairs], 2 * twos)
}

/// One core in one direction: both populations' curves.
pub struct RsbCore<C> {
    curves: [C; 2],
    populations: [Population; 2],
    /// The pairs at which each curve is at or below the cutoff.
    decayed: [u64; 2],
    /// The max-extend cap's base (`Limit`).
    base: u64,
    first: u32,
    last: u32,
    /// Still above the cutoff.
    open: [bool; 2],
    done: bool,
    /// A curve reached the range's end above the cutoff (without
    /// --trunc-ok), or a gap over --max-gap was crossed.
    truncated: bool,
}

/// What Rsb sums its curves by, for the steps of `D`.
type By<D> = <<D as Distance>::Curve as Curve>::Latest;

impl<D: Distance, S: Samples> Rsb<D, S>
where
    By<D>: Above,
{
    #[inline(always)]
    fn run(&self, core: &mut RsbCore<By<D>>, to: usize, steps: &StepsOf<Self>) {
        for (curve, open) in core.curves.iter_mut().zip(core.open) {
            if open {
                curve.stretch(&steps.along, core.last as usize, to, self.floor.value);
            }
        }
        core.last = to as u32;
    }

    /// Population `k`'s curve ends at `now`, where it `fell` to the cutoff or
    /// not.
    fn end(&self, core: &mut RsbCore<By<D>>, k: usize, now: &Now<Self>, fell: bool) {
        let end = now.end(core.first, k, now.pairs[k]);
        let within = core.populations[k].within;
        core.curves[k].close(&now.steps.along, within, &self.floor, end, fell);
        core.open[k] = false;
    }

    #[inline]
    fn out_of_reach(&self, p: &Panel, core: &RsbCore<By<D>>, step: usize, site: usize) -> bool {
        self.limit.reached(p, step, site, core.base)
    }

    /// Both curves end at `now`: written, unless one crossed a gap over
    /// --max-gap on the way (the later stop's support covers the other's),
    /// or it is `at_end` of the range.
    #[inline]
    fn stop_at(&self, core: &mut RsbCore<By<D>>, now: &Now<Self>, at_end: bool) {
        for k in 0..2 {
            if core.open[k] {
                self.end(core, k, now, false);
            }
        }
        core.done = true;
        let gaps = &self.params.gaps;
        core.truncated = gaps.cut(now.steps, core.first as usize, now.step, at_end);
    }
}

impl<D: Distance, S: Samples> LazyIntegrator for Rsb<D, S>
where
    By<D>: Above,
{
    type Core = RsbCore<By<D>>;
    type Half = Half;
    type Rule = S::Rule;
    type Curve = By<D>;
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

    /// A population without a pair of samples that share the core's allele
    /// has no curve (calc_ehhs.c:113-116): INES 0.
    fn begin(&self, p: &Panel, site: usize, step: usize) -> Self::Core {
        let (within, n) = S::core(p, site);
        let populations = [0, 1].map(|k| Population::new(n[k], within[k]));
        // Unphased, a core where every individual has one genotype is not
        // scored (xpihh.cpp:716-724): no curve, INES 0. Phased, such a site
        // is monomorphic and not read.
        let scored = !self.params.unphased || within[2] != choose2(n[2]);
        let open = populations.map(|k| scored && k.within > 0);
        RsbCore {
            curves: [Curve::new(1.0); 2],
            decayed: [0, 1].map(|k| {
                if open[k] {
                    populations[k].decayed(self.params.cutoff)
                } else {
                    0
                }
            }),
            populations,
            base: self.limit.base(p, step, site),
            first: step as u32,
            last: step as u32,
            open,
            done: open == [false; 2],
            truncated: false,
        }
    }

    #[inline(always)]
    fn change(&self, p: &Panel, core: &mut Self::Core, site: usize, now: &Now<Self>) {
        self.run(core, now.step - 1, now.steps);
        for k in 0..2 {
            let pairs = now.pairs[k];
            if core.open[k] && pairs <= core.decayed[k] {
                self.end(core, k, now, true);
            } else if core.open[k] {
                let y = || core.populations[k].ehhs(pairs as i64);
                core.curves[k].slope(&now.steps.along, now.step, self.floor.value, y);
            }
        }
        core.last = now.step as u32;
        if core.open == [false; 2] || self.out_of_reach(p, core, now.step, site) {
            self.stop_at(core, now, false);
        }
    }

    /// Where a curve falls to the cutoff.
    #[inline]
    fn until(&self, core: &Self::Core, _pairs: [u64; 3]) -> [u64; 3] {
        let [a, b] = [0, 1].map(|k| if core.open[k] { core.decayed[k] + 1 } else { 0 });
        [a, b, 0]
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
    use crate::integrate::steps::Track;
    use crate::testutil::{
        Frac, as_by_hand, brute_rsb, brute_xpehh, close, every_path_follows_the_map, many_threads,
        map_panels, on_a_map, over_groups, panel, random_panel,
    };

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
        let l = brute_rsb::<f64>(&p, &prm)[2];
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

    /// Rsb along a map, phased and unphased, alone and in one pass with
    /// XP-EHH and XP-nSL (for XP-nSL's part,
    /// `sums::tests::sites_and_a_map_in_one_pass_match_brute_force`).
    #[test]
    fn rsb_along_a_map_matches_brute_force() {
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
                let gaps = Gaps::new(scale, max_gap).with_trunc_ok(trunc);
                let xp = |extend, nsl| XpParams {
                    cutoff: 0.05,
                    extend,
                    nsl,
                    gaps,
                    unphased,
                    alt: false,
                    wagh: false,
                };
                let (xpehh, xpnsl) = (xp(bp, false), xp(Reach::Sites(20), true));
                let ehh = brute_xpehh(&p, &xpehh);
                let ehh = (&ehh[..], &gaps);
                for cutoff in [DEFAULT_RSB_CUTOFF, 0.0, 0.625] {
                    let rsb = RsbParams {
                        cutoff,
                        extend: bp,
                        gaps,
                        unphased,
                    };
                    let what = format!(
                        "m {m}, unphased {unphased}, {bp:?}, scale {scale}, cutoff {cutoff}"
                    );
                    let want = brute_rsb::<f64>(&p, &rsb);
                    let want = (&want[..], &gaps);
                    written += every_path_follows_the_map(&p, &rsb, want, |l| *l, &what);
                    let two = XpRsb { xp: xpehh, rsb };
                    every_path_follows_the_map(&p, &two, ehh, |l| l.0, &what);
                    every_path_follows_the_map(&p, &two, want, |l| l.1, &what);
                    let all = XpJointRsb { xpehh, xpnsl, rsb };
                    every_path_follows_the_map(&p, &all, ehh, |l| l.0, &what);
                    every_path_follows_the_map(&p, &all, want, |l| l.2, &what);
                }
            }
        }
        assert!(written > 500, "{written}");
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
                    let prm = |cutoff| RsbParams {
                        cutoff,
                        extend,
                        gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                        unphased,
                    };
                    let n = p.nsites();
                    let what = format!(
                        "seed {seed}, m {m}, unphased {unphased}, split {split}, {extend:?}, \
                         trunc {trunc}, max_gap {max_gap_bp:?}"
                    );
                    // To the bit, at cutoffs whose areas are fractions of
                    // 128 bits: 1/16, 0 (the last pair) and 5/8.
                    for cutoff in [0.0625, 0.0, 0.625] {
                        let prm = prm(cutoff);
                        let got = prm.scan_range(&p, 0, n, 0, n);
                        let want = brute_rsb::<Frac>(&p, &prm);
                        for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                            let ok = as_by_hand(g, w, &prm.gaps);
                            assert!(ok, "{what}, cutoff {cutoff}, site {s}: {g:?} vs {w:?}");
                        }
                    }
                    let prm = prm(DEFAULT_RSB_CUTOFF);
                    let got = prm.scan_range(&p, 0, n, 0, n);
                    let want = brute_rsb::<f64>(&p, &prm);
                    for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                        // A truncated locus may stop elsewhere (the brute
                        // force at the gap); only written values matter.
                        let ok = g.truncated == w.truncated
                            && (g.truncated
                                || close(g.ihh1_left, w.ihh1_left)
                                    && close(g.ihh1_right, w.ihh1_right)
                                    && close(g.ihh0_left, w.ihh0_left)
                                    && close(g.ihh0_right, w.ihh0_right));
                        assert!(ok, "{what}, site {s}: {g:?} vs {w:?}");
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

    #[test]
    fn a_floor_is_the_cutoff_as_a_fraction() {
        for cutoff in [0.0, 0.05, 0.0625, 0.625, 0.999, 1.0 / 3.0, 1e-9, 1e-30] {
            let Floor { num, twos, .. } = Floor::new(cutoff);
            assert!(twos <= 160 && num < 1 << 53);
            assert_eq!(num as f64 * 0.5f64.powi(twos as i32), cutoff, "{cutoff}");
        }
        let small = |x| (Floor::new(x).num, Floor::new(x).twos);
        assert_eq!(small(0.0625), (1, 4));
        assert_eq!(small(0.0), (0, 0));
        // 3 2^-161, rounded down to a multiple of 2^-160; and next to nothing.
        assert_eq!(small(3.0 * 0.5f64.powi(161)), (1, 160));
        assert_eq!(small(f64::from_bits(1)), (0, 0));
    }

    /// The area above the floor at the largest numbers it can meet
    /// (`above`'s bounds), which `Wide` must hold.
    #[test]
    fn the_largest_areas_fit() {
        let mut along = Axis::new(3, 1_000_000);
        let long = 1u128 << 83;
        for length in [None, Some(long), Some(long)] {
            along.push(length);
        }
        let within = (1u64 << 43) - 1;
        let floor = Floor::new(1.5 * 0.5f64.powi(107));
        let end = |step, pairs, lost, area: u128| End {
            first: 0,
            step,
            pairs,
            area,
            lost,
        };
        // Every pair agrees through the first step and none after the second:
        // the area of a rectangle and half of one, in Mb.
        let one = long as f64 / 2f64.powi(52) / 1e6;
        let area = (within as u128).wrapping_mul(3 * long);
        let got = above(&along, within, &floor, end(2, 0, within, area), true);
        assert!((got / (1.5 * one) - 1.0).abs() < 1e-15, "{got}");
        let got = above(&along, within, &floor, end(2, within, 0, 0), false);
        assert!((got / (2.0 * one) - 1.0).abs() < 1e-15, "{got}");
    }
}
