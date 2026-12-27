//! Per-core accumulation and termination: what a statistic does with the
//! pair counts the family descent produces. One scan drives any integrator.

pub mod ihh12;
pub mod ihs;
pub mod nsl;
pub mod rsb;
pub mod steps;
pub mod sums;
pub mod unphased;
mod wide;
pub mod xpehh;

pub use steps::Steps;

use crate::families::choose2;
use crate::incremental::{Areas, Rule};
use crate::panel::{MB, Panel};
use crate::team::Split;
use steps::{Track, Whole};
use sums::{Curve, End, ONE};

/// selscan's gap rules (v3.2.0, stats/ihs.cpp:645-669), the same for every
/// statistic: `--gap-scale` makes a step across a long gap count for less,
/// and a core whose curve crosses a gap over `--max-gap` is not reported.
/// What a step measures (`ihs::Distance`) picks which formula applies. With
/// them the rule at the sequence end, the last gap: a curve that reaches it
/// before a stop is not reported either, unless `--trunc-ok` (:248-261, and
/// the same test in every kernel).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gaps {
    /// `--gap-scale` in bp; infinite turns the scaling off.
    scale_bp: f64,
    /// The same in Mb, divided once (every step reads it).
    scale_mb: f64,
    /// The same in bp as `sums::Exact` counts them, rounded down to that
    /// unit.
    scale: u128,
    /// `--max-gap` in bp; None turns it off.
    max_gap: Option<u64>,
    /// `--trunc-ok`: a curve that reaches the sequence end is integrated
    /// that far and reported.
    trunc_ok: bool,
}

impl Gaps {
    /// Scale `scale_bp` (infinite: off) and largest gap `max_gap` (None:
    /// off), both in bp.
    pub fn new(scale_bp: f64, max_gap: Option<u64>) -> Gaps {
        Gaps {
            scale_bp,
            scale_mb: scale_bp / MB,
            // By a power of two, so exact; infinite is the largest.
            scale: (scale_bp * ONE as f64) as u128,
            max_gap,
            trunc_ok: false,
        }
    }

    /// The same, with `--trunc-ok` on or off.
    pub fn with_trunc_ok(self, on: bool) -> Gaps {
        Gaps {
            trunc_ok: on,
            ..self
        }
    }

    /// `--trunc-ok`.
    pub fn trunc_ok(&self) -> bool {
        self.trunc_ok
    }

    /// Whether a curve from step `first` that ended at `step` is not
    /// reported: it crossed a gap over --max-gap, or it reached the
    /// sequence end (`at_end`, before any stop) without --trunc-ok.
    #[inline]
    pub fn cut<T: Track>(&self, steps: &Steps<T>, first: usize, step: usize, at_end: bool) -> bool {
        (at_end && !self.trunc_ok) || (self.max_gap.is_some() && steps.barrier_in(first, step))
    }

    /// Neither rule.
    pub fn off() -> Gaps {
        Gaps::new(f64::INFINITY, None)
    }

    /// `--gap-scale` in bp.
    pub fn scale_bp(&self) -> f64 {
        self.scale_bp
    }

    /// `--max-gap` in bp, if set.
    pub fn max_gap(&self) -> Option<u64> {
        self.max_gap
    }

    /// A physical step from `prev` to `cur` (Mb): a gap of g counts as
    /// min(g, scale), which is selscan's min(1, scale / g) times g (:650-652).
    #[inline]
    pub fn physical(&self, prev: f64, cur: f64) -> f64 {
        (cur - prev).abs().min(self.scale_mb)
    }

    /// A genetic step from `(x0, g0)` to `(x1, g1)` (physical Mb, map
    /// position): the map distance, times min(1, scale / physical gap)
    /// (:645-652).
    #[inline]
    pub fn genetic(&self, (x0, g0): (f64, f64), (x1, g1): (f64, f64)) -> f64 {
        (g1 - g0).abs() * (self.scale_mb / (x1 - x0).abs()).min(1.0)
    }

    /// A step of one site from `prev` to `cur` (bp, nSL and XP-nSL):
    /// min(1, scale / gap), bp divided by bp as selscan divides them
    /// (:646-652).
    #[inline]
    pub fn site(&self, prev: u64, cur: u64) -> f64 {
        (self.scale_bp / prev.abs_diff(cur) as f64).min(1.0)
    }

    /// `physical` in bp, as `sums::Exact` counts them.
    #[inline]
    pub fn physical_length(&self, prev: u64, cur: u64) -> u128 {
        (prev.abs_diff(cur) as u128 * ONE).min(self.scale)
    }

    /// `site`, as `sums::Exact` counts sites, to the nearest of its unit.
    #[inline]
    pub fn site_length(&self, prev: u64, cur: u64) -> u128 {
        let gap = prev.abs_diff(cur) as u128;
        if gap * ONE <= self.scale {
            ONE
        } else {
            (self.scale + gap / 2) / gap
        }
    }

    /// Whether the step from `prev` to `cur` (bp) crosses a gap over
    /// `--max-gap` (:662-669).
    #[inline]
    pub fn crosses(&self, prev: u64, cur: u64) -> bool {
        self.max_gap.is_some_and(|g| prev.abs_diff(cur) > g)
    }
}

/// How a class's EHH is formed from the pairs of its members that agree
/// (selscan 3.2.0 `twice_num_pair_or_square`, stats/selscan-stats.h:261-269),
/// chosen at compile time so that the default scan is the plain quotient.
/// `Binomial`: P / C(n, 2), defined for n >= 2. `Squared` (`--alt`): the
/// squared frequencies of the class's haplotype groups, Σg² / n². A split
/// changes Σg² by what it changes 2P (-2k(g - k) both), so Σg² = 2P + n and
/// the engines' pair counts serve both; defined for n >= 1, and a class whose
/// members are all distinct keeps EHH 1/n (binomial: 0).
pub trait Homozygosity: Copy + Default {
    /// `--alt`: what the rules that only squared EHH needs test.
    const SQUARED: bool;
}

/// EHH as the share of pairs that agree, selscan's default.
#[derive(Clone, Copy, Debug, Default)]
pub struct Binomial;

/// EHH as the squared group frequencies, selscan's `--alt`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Squared;

impl Homozygosity for Binomial {
    const SQUARED: bool = false;
}

impl Homozygosity for Squared {
    const SQUARED: bool = true;
}

/// A class's EHH normaliser: C(n, 2) (`Binomial`, 0 below two members), or
/// n² (`Squared`; n is then its exact square root). One `f64` per class, as
/// the denominator alone was.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Norm(f64);

impl Norm {
    /// A class of `n`.
    #[inline]
    pub fn new<H: Homozygosity>(n: u64) -> Norm {
        Norm(if H::SQUARED {
            n as f64 * n as f64
        } else if n >= 2 {
            choose2(n) as f64
        } else {
            0.0
        })
    }

    /// A binomial normaliser of `pairs` pairs rather than all of a class's:
    /// XP's --wagh, the pairs within the core's alleles.
    #[inline]
    pub fn pairs(pairs: u64) -> Norm {
        Norm(pairs as f64)
    }

    /// Whether the class has an EHH: selscan's normaliser is not 0.
    #[inline]
    pub fn defined(&self) -> bool {
        self.0 > 0.0
    }

    /// The EHH of the class when `pairs` of its pairs agree; 0 where it has
    /// none (iHS, nSL).
    #[inline]
    pub fn ehh<H: Homozygosity>(&self, pairs: u64) -> f64 {
        if self.0 > 0.0 {
            self.ratio::<H>(pairs)
        } else {
            0.0
        }
    }

    /// The EHH of the class as a whole number of parts: with P pairs that
    /// agree, (2 P + more) / den. None where it has no EHH. The normaliser is
    /// whole, and exact below 2^53.
    pub fn whole<H: Homozygosity>(&self) -> Option<Whole> {
        self.defined().then(|| {
            if H::SQUARED {
                Whole {
                    den: self.0 as u64,
                    more: self.0.sqrt() as u64,
                }
            } else {
                Whole {
                    den: 2 * self.0 as u64,
                    more: 0,
                }
            }
        })
    }

    /// The same without the test, NaN where the class has no EHH: for the
    /// integrators that never read it there (or, binomial, P / C(n, 2)
    /// exactly as they divided before).
    #[inline]
    pub fn ratio<H: Homozygosity>(&self, pairs: u64) -> f64 {
        let pairs = pairs as f64;
        if H::SQUARED {
            (2.0 * pairs + self.0.sqrt()) / self.0
        } else {
            pairs / self.0
        }
    }
}

/// The largest count of pairs whose EHH among `n` samples is at or below
/// `cutoff`, -1 if none: EHH rises with the pairs, so `pairs as i64 <=`
/// this decides as the quotient does, without it. None where they have no
/// EHH.
pub fn decayed_pairs<H: Homozygosity>(n: u64, cutoff: f64) -> i64 {
    let norm = Norm::new::<H>(n);
    let all = choose2(n) as i64;
    if !norm.defined() {
        return -1;
    }
    // `Norm::ratio`, the pairs converted as signed: one instruction.
    let root = if H::SQUARED { norm.0.sqrt() } else { 0.0 };
    let below = |pairs: i64| {
        let pairs = pairs as f64;
        let parts = if H::SQUARED {
            2.0 * pairs + root
        } else {
            pairs
        };
        parts / norm.0 <= cutoff
    };
    // Near the count sought but for the quotients' rounding.
    let near = if H::SQUARED {
        0.5 * (cutoff * norm.0 - root)
    } else {
        cutoff * norm.0
    };
    let mut most = (near as i64).clamp(-1, all);
    while most >= 0 && !below(most) {
        most -= 1;
    }
    while most < all && below(most + 1) {
        most += 1;
    }
    most
}

/// Evaluate `$body` with `$h` bound to the homozygosity `$alt` asks for:
/// `Binomial`, or `Squared` for `--alt`, each arm compiled apart (as
/// `with_distance!`).
macro_rules! with_homozygosity {
    ($alt:expr, |$h:ident| $body:expr) => {
        if $alt {
            let $h = $crate::integrate::Squared;
            $body
        } else {
            let $h = $crate::integrate::Binomial;
            $body
        }
    };
}
pub(crate) use with_homozygosity;

/// Evaluate `$body` with `$d` bound to the panel's step length
/// (`ihs::Distance`): `Physical`, or `Genetic` on a panel with a map (and on
/// one whose integrals in bp `sums::Exact` cannot hold). Each
/// arm compiles `$body` for its own distance, which a closure cannot (it is
/// not generic): `with_distance!(p, |distance| halves(p, order, n, &Ihs {
/// params, distance }))`.
macro_rules! with_distance {
    ($p:expr, |$d:ident| $body:expr) => {
        if $p.genetic.is_none() && $crate::integrate::sums::fits(&$p) {
            let $d = $crate::integrate::ihs::Physical;
            $body
        } else {
            let $d = $crate::integrate::ihs::Genetic;
            $body
        }
    };
}
pub(crate) use with_distance;

/// A statistic integrated along each core's extension. The scan calls
/// `begin` once per core, then `extend` at each later site until `done`.
///
/// The panel is passed in rather than held: `class` runs once per family, and
/// reaching the panel through the integrator there cost 7% on dense (the
/// bitset pointer is no longer hoisted out of the family loop).
pub trait Integrator {
    /// Accumulator for one core in one direction.
    type Core;
    /// A fresh accumulator for the core at panel site `site`.
    fn begin(&self, p: &Panel, site: usize) -> Self::Core;
    /// Class of haplotype `hap` for the core at `core_site`: 0 or 1. It must
    /// be shared by every family, so it can depend only on the core's allele
    /// (iHS, nSL) or on something fixed per haplotype.
    fn class(&self, p: &Panel, core_site: usize, hap: usize) -> usize;
    /// Extend the core at `core_site` to panel site `site`; `pairs[k]` is the
    /// number of class-k pairs that agree from the core through `site`.
    fn extend(
        &self,
        p: &Panel,
        core: &mut Self::Core,
        core_site: usize,
        site: usize,
        pairs: [u64; 2],
    );
    /// The core needs no more sites.
    fn done(&self, core: &Self::Core) -> bool;
    /// How far, in bp, an extension can reach from its core (`UNLIMITED`
    /// for no bound); the trace tells a max-extend stop by it. Chunk
    /// planning takes a `Reach` from the statistic (`scan::Statistic`).
    fn reach(&self) -> u64;
}

/// A max-extend in bp that never stops a curve (--max-extend 0).
pub const UNLIMITED: u64 = u64::MAX;

/// selscan's max-extend test, |pos - pos0| >= bp in whole bp, as one
/// subtraction and one compare on the scan's hot path: a core keeps
/// `base = pos0 - (bp - 1)`, and `pos - base` (wrapping) lies in
/// `0..=2 (bp - 1)` exactly when pos is within bp - 1 of pos0 on either
/// side. A limit of 0 acts as 1, the same for every site but the core's
/// own; `UNLIMITED` never stops.
#[derive(Clone, Copy, Debug)]
pub struct Extent {
    /// bp - 1, and twice it.
    half: u64,
    span: u64,
}

impl Extent {
    #[inline(always)]
    pub fn new(bp: u64) -> Extent {
        let half = bp.max(1) - 1;
        Extent {
            half,
            span: half.saturating_mul(2),
        }
    }

    /// The `base` of a core at `pos0`.
    #[inline(always)]
    pub fn base(self, pos0: u64) -> u64 {
        pos0.wrapping_sub(self.half)
    }

    /// Whether `pos` is at least the limit from the core of `base`.
    #[inline(always)]
    pub fn reached(self, pos: u64, base: u64) -> bool {
        pos.wrapping_sub(base) > self.span
    }
}

/// How far an extension can reach from its core. A chunk that scans this far
/// past each edge gives the same results as a whole-panel scan.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Reach {
    /// In bp of physical position (iHS's --max-extend): a curve stops at
    /// the first site at least this far from its core.
    Bp(u64),
    /// In sites of the panel (nSL's --max-extend-nsl).
    Sites(usize),
    /// Both, for statistics scanned together: whichever reaches further.
    Both(u64, usize),
    /// No bound: the panel cannot be chunked, so it runs on one thread.
    Unbounded,
}

impl Reach {
    /// `Bp(bp)`, or `Unbounded` for `UNLIMITED`.
    pub fn bp(bp: u64) -> Reach {
        if bp == UNLIMITED {
            Reach::Unbounded
        } else {
            Reach::Bp(bp)
        }
    }

    /// The `Extent` of a reach in bp (`Bp`, `Both`); `UNLIMITED` otherwise.
    pub fn extent(self) -> Extent {
        match self {
            Reach::Bp(bp) | Reach::Both(bp, _) => Extent::new(bp),
            _ => Extent::new(UNLIMITED),
        }
    }

    pub fn is_bounded(self) -> bool {
        self != Reach::Unbounded
    }

    /// The reach of two statistics scanned together: every site either reaches.
    pub fn union(self, other: Reach) -> Reach {
        use Reach::*;
        let parts = |r: Reach| match r {
            Bp(bp) => (Some(bp), None),
            Sites(k) => (None, Some(k)),
            Both(mb, k) => (Some(mb), Some(k)),
            Unbounded => (None, None),
        };
        if self == Unbounded || other == Unbounded {
            return Unbounded;
        }
        let ((m1, k1), (m2, k2)) = (parts(self), parts(other));
        let bp = match (m1, m2) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };
        let k = match (k1, k2) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };
        match (bp, k) {
            (Some(bp), Some(k)) => Both(bp, k),
            (Some(bp), None) => Bp(bp),
            (None, Some(k)) => Sites(k),
            (None, None) => Unbounded,
        }
    }
}

/// The stop of a curve at its reach as one test: in sites where `D` steps
/// by them, else in bp.
#[derive(Clone, Copy, Debug)]
pub struct Limit<D>(Extent, std::marker::PhantomData<D>);

impl<D: ihs::Distance> Limit<D> {
    pub fn new(reach: Reach) -> Limit<D> {
        let extent = match reach {
            Reach::Sites(k) => {
                assert!(D::SITES, "a reach in sites for steps of a distance");
                Extent::new(k as u64)
            }
            Reach::Bp(_) | Reach::Both(..) => {
                assert!(!D::SITES, "a reach in bp for steps of a site");
                reach.extent()
            }
            Reach::Unbounded => reach.extent(),
        };
        Limit(extent, std::marker::PhantomData)
    }

    /// Panel `site`, scan step `step`, on the reach's scale.
    #[inline(always)]
    fn point(p: &Panel, step: usize, site: usize) -> u64 {
        if D::SITES { step as u64 } else { p.pos[site] }
    }

    /// The `Extent::base` of a core there.
    #[inline(always)]
    pub fn base(self, p: &Panel, step: usize, site: usize) -> u64 {
        self.0.base(Self::point(p, step, site))
    }

    /// Whether the curve of the core with `base` has reached its end there.
    #[inline(always)]
    pub fn reached(self, p: &Panel, step: usize, site: usize, base: u64) -> bool {
        self.0.reached(Self::point(p, step, site), base)
    }
}

/// The pairs an integrator reads of a core (`Split::Sums`).
pub type Pairs<L> = <<L as LazyIntegrator>::Rule as Split>::Sums;
/// The engine's sums of its curves.
pub type SumsOf<L> = <<L as LazyIntegrator>::Curve as Curve>::Areas<<L as LazyIntegrator>::Rule>;
/// Its steps, and the length of one.
pub type StepsOf<L> = Steps<<<L as LazyIntegrator>::Curve as Curve>::Track>;
pub type LengthOf<L> = <<<L as LazyIntegrator>::Curve as Curve>::Track as Track>::Length;

/// A core at a step the integrator is called for.
pub struct Now<'a, L: LazyIntegrator + ?Sized> {
    pub step: usize,
    /// The pairs that agree from the core through the step.
    pub pairs: Pairs<L>,
    /// The engine's sums, with the splits of the step.
    pub sums: SumsOf<L>,
    pub steps: &'a StepsOf<L>,
}

impl<L: LazyIntegrator> Now<'_, L> {
    /// The end here of the engine's curve `k`, `pairs` being its pairs, of
    /// the core of step `first`.
    #[inline]
    pub fn end(&self, first: u32, k: usize, pairs: u64) -> End {
        End {
            first: first as usize,
            step: self.step,
            pairs,
            area: self.sums.sum(k),
            lost: self.sums.lost(k),
        }
    }
}

/// A statistic integrated lazily (docs/algorithm.md): a core's EHH is
/// constant between the steps where its pair counts change, so the scan
/// calls for a core at its first step, where its pairs change (`Stepwise`
/// curves) or fall below what it waits for (`Exact` ones, which the engine
/// sums), where `reached` says it must stop, and at the end of the range.
/// The scan (`scan::drive`) owns the order of calls; an integrator owns its
/// rules: what a step measures, when a core stops, what it accumulates.
pub trait LazyIntegrator {
    /// Accumulator for one core in one direction.
    type Core;
    /// What a locus needs of a core in one direction (`scan::Join`).
    type Half: Copy + Send;
    /// The engine's rule, which counts the pairs a core's EHH is computed
    /// from: [allele 0, allele 1] for iHS and nSL.
    type Rule: Rule;
    /// How the curves are summed.
    type Curve: Curve;
    /// What a step's length needs of a site (as `Distance::At`).
    type At: Copy;
    /// Lengths to one of the integral's unit.
    const UNIT: u64 = 1;
    /// Site `site`, as `length` needs it.
    fn at(&self, p: &Panel, site: usize) -> Self::At;
    /// The length of the step from `prev` to `here`, the same for every core.
    fn length(&self, prev: Self::At, here: Self::At) -> LengthOf<Self>;
    /// Whether the step from `prev` to `here` is a barrier: a core that
    /// extends across one is not reported (--max-gap).
    fn barrier(&self, prev: Self::At, here: Self::At) -> bool;
    /// A fresh core at panel site `site`, which is scan step `step`.
    fn begin(&self, p: &Panel, site: usize, step: usize) -> Self::Core;
    /// The core needs no more sites.
    fn done(&self, core: &Self::Core) -> bool;
    /// The core at `now` (panel `site`), its first step or one where its
    /// pairs changed.
    fn change(&self, p: &Panel, core: &mut Self::Core, site: usize, now: &Now<Self>);
    /// When a core that has `pairs` and is not done must be seen next
    /// (`Rule::Until`).
    fn until(&self, _core: &Self::Core, _pairs: Pairs<Self>) -> <Self::Rule as Rule>::Until {
        Self::Rule::NEVER
    }
    /// Whether the core must stop at `step` (panel `site`) whatever its pair
    /// counts. Cores reach it in scan order.
    fn reached(&self, p: &Panel, core: &Self::Core, step: usize, site: usize) -> bool;
    /// Stop at `now`, which brought no change: integrate through it.
    fn stop(&self, core: &mut Self::Core, now: &Now<Self>);
    /// The range ended at `now` before the core was done.
    fn finish(&self, core: &mut Self::Core, now: &Now<Self>);
    /// What the core integrated, where truncated means the range ended
    /// before a stop rule ended the core: (allele 1, allele 0, truncated)
    /// for iHS and nSL (`scan::Half`).
    fn result(&self, core: &Self::Core) -> Self::Half;
}

#[cfg(test)]
mod tests {
    use super::{
        Binomial, Extent, Homozygosity, Limit, Norm, Reach, Squared, UNLIMITED, decayed_pairs,
    };
    use super::{ihs::Physical, xpehh::SiteSteps};
    use crate::families::choose2;

    #[test]
    fn a_count_of_pairs_stops_where_the_quotient_does() {
        fn check<H: Homozygosity>(n: u64, cutoff: f64) {
            let (norm, most) = (Norm::new::<H>(n), decayed_pairs::<H>(n, cutoff));
            for pairs in 0..=choose2(n) {
                let want = norm.ratio::<H>(pairs) <= cutoff;
                assert_eq!(pairs as i64 <= most, want, "{pairs} of {n}, {cutoff}");
            }
        }
        for n in 0..45 {
            // Quotients themselves among the cutoffs: 0.05 is 39 of 780.
            for cutoff in [0.0, 1e-9, 0.05, 0.1, 1.0 / 3.0, 0.5, 0.999, 1.0, 2.0] {
                check::<Binomial>(n, cutoff);
                check::<Squared>(n, cutoff);
            }
        }
    }

    #[test]
    fn a_limit_is_the_reach_in_bp_or_in_sites() {
        let rows: [&[u8]; 6] = [&[0, 1]; 6];
        let pos = [10, 11, 30, 60, 61, 500];
        let p = crate::testutil::panel_at(&pos, &rows);
        for core in 0..6 {
            for step in core + 1..6 {
                let reached = |reach: Reach| {
                    let limit = Limit::<Physical>::new(reach);
                    limit.reached(&p, step, step, limit.base(&p, core, core))
                };
                let reached_in_sites = |reach: Reach| {
                    let limit = Limit::<SiteSteps>::new(reach);
                    limit.reached(&p, step, step, limit.base(&p, core, core))
                };
                for k in 1..60 {
                    let far = pos[step] - pos[core] >= k;
                    assert_eq!(reached(Reach::Bp(k)), far);
                    assert_eq!(reached(Reach::Both(k, 1)), far);
                    let k = k as usize;
                    assert_eq!(reached_in_sites(Reach::Sites(k)), step - core >= k);
                }
                assert!(!reached(Reach::Unbounded) && !reached_in_sites(Reach::Unbounded));
            }
        }
    }

    #[test]
    fn extent_is_the_distance_in_bp() {
        // Every core and site position and limit in a small range, cores
        // nearer 0 than the limit among them; the core's own site aside
        // (distance 0, never a stop: a step is always a new site).
        for bp in 1..40u64 {
            let e = Extent::new(bp);
            for pos0 in 0..60u64 {
                for pos in (0..120u64).filter(|&x| x != pos0) {
                    assert_eq!(e.reached(pos, e.base(pos0)), pos.abs_diff(pos0) >= bp);
                }
            }
        }
        let far = Extent::new(UNLIMITED);
        for (pos0, pos) in [(0, u64::MAX), (u64::MAX, 0), (5, 3_000_000_000)] {
            assert!(!far.reached(pos, far.base(pos0)));
        }
    }
}
