//! How a curve's integral is summed (docs/algorithm.md).
//!
//! `Exact`: by parts, in integers. Twice the integral of a class's EHH from
//! its core at step c to step T, times the pairs its EHH is over, is
//!
//! ```text
//! sum over the steps k of (P[k-1] + P[k]) (X[k] - X[k-1])
//!   = 2 P[T] X[T] - 2 P[c] X[c] + sum over the splits of lost (X[k-1] + X[k])
//! ```
//!
//! with P the pairs that agree and X the position along the scan. What a
//! split adds is the same for every core that has the family, so the engine
//! adds it where it subtracts the pairs (`incremental::Areas`), and the
//! integrator reads the sum where the curve ends.
//!
//! X counts 2^-`FRACTION` of a bp or of a site. Steps in bp are whole, so
//! the sum is the integral itself; a step that `--gap-scale` shortens to a
//! part of a site is rounded to that unit, once, for every core alike. The
//! one other rounding is the quotient's (`ratio`), to the nearest `f64`. So
//! an integral does not depend on the order of the splits, on where a scan
//! began, or on what is scanned with it.
//!
//! Sums are taken modulo 2^128, so only the result has to fit: at most
//! n (n - 1) times the curve's length, below 2^76 bp or sites. `fits` is
//! asked once a panel.
//!
//! `Stepwise`: in floating point, a stretch of constant EHH at a time, for
//! steps along a genetic map (`--map`), which are no multiples of any unit.

use super::steps::{Axis, Lengths, Track};
use super::{Homozygosity, Norm};
use crate::incremental::{self, Area, Areas, At, Rule};
use crate::panel::Panel;

/// Binary digits of a length after the point.
pub const FRACTION: u32 = 52;

/// A length of 1 (bp or site).
pub const ONE: u128 = 1 << FRACTION;

/// Whether every integral over steps in bp of panel `p` fits its sum: twice
/// all pairs times the panel's length, below 2^(128 - `FRACTION`), and the
/// divisor of `Axis::integral` its 64 bits. A panel that fails (2,000,000
/// haplotypes over more than 10^10 bp) is scanned stepwise.
pub fn fits(p: &Panel) -> bool {
    let span = p.pos.last().zip(p.pos.first()).map_or(0, |(b, a)| b - a);
    p.m <= 1 << 25 && twice_pairs(p.m).checked_mul(span as u128) < Some(1 << (128 - FRACTION))
}

/// The same for steps in sites, which only a panel of terabytes fails.
pub fn sites_fit(p: &Panel) -> bool {
    twice_pairs(p.m).checked_mul(p.nsites() as u128) < Some(1 << (128 - FRACTION))
}

fn twice_pairs(m: usize) -> u128 {
    m as u128 * (m as u128).saturating_sub(1)
}

/// `num` / (`den` 2^`shift`), rounded to the nearest `f64` (ties to even).
///
/// With `num` shifted to 126 bits and `den` to 64, the quotient has 62 or 63
/// bits (and takes one division of the processor). Whatever is left of
/// `num`, by the shift or by the division, is recorded in the quotient's
/// last bit, far below the 53 bits an `f64` keeps: the conversion then rounds
/// as it would the exact quotient. The scaling is by a power of two.
pub fn ratio(num: u128, den: u64, shift: u32) -> f64 {
    if num == 0 {
        return 0.0;
    }
    let (up, den_up) = (num.leading_zeros() as i32 - 2, den.leading_zeros());
    let (top, cut) = if up >= 0 {
        (num << up, false)
    } else {
        (num >> -up, num << (128 + up) != 0)
    };
    let den = (den << den_up) as u128;
    let quotient = (top / den) as u64;
    let rest = cut || quotient as u128 * den != top;
    let scale = den_up as i32 - up - shift as i32;
    (quotient | rest as u64) as i64 as f64 * power_of_two(scale)
}

/// 2^`e`, for the exponents of normal numbers.
pub(super) fn power_of_two(e: i32) -> f64 {
    debug_assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// Where a curve ends: its core's step, the step, the class's pairs that
/// agree there, and what the engine keeps for it.
#[derive(Clone, Copy, Debug)]
pub struct End {
    pub first: usize,
    pub step: usize,
    pub pairs: u64,
    pub area: u128,
    /// The pairs lost at that step (0 unless `Curve::Latest` sums).
    pub lost: u64,
}

/// One curve's integral, by one of the two ways to sum it.
pub trait Curve: Copy {
    /// The steps' lengths along a scan.
    type Track: Track;
    /// What the engine sums for the curves of a core.
    type Areas<R: Rule>: Areas<R>;
    /// The same way to sum, for an integral whose last step is not a
    /// trapezoid and so needs the pairs before it (Rsb).
    type Latest: Curve<Track = Self::Track>;
    /// What those need of the last step.
    fn at<R: Rule>(along: &Self::Track) -> <Self::Areas<R> as Areas<R>>::At;
    /// A curve whose EHH at the core is `ehh`.
    fn new(ehh: f64) -> Self;
    /// The pairs do not change at the steps after `from` up to `to`.
    fn run(&mut self, along: &Self::Track, from: usize, to: usize);
    /// They change at `step`, where the EHH is `ehh()`.
    fn change(&mut self, along: &Self::Track, step: usize, ehh: impl FnOnce() -> f64);
    /// The curve ends, integrated through `end.step`; its EHH is over `norm`.
    fn end<H: Homozygosity>(&mut self, along: &Self::Track, norm: Norm, end: End);
    /// The integral, once the curve has ended.
    fn integral(&self) -> f64;
}

/// Summed by the engine; holds the integral from the curve's end on.
#[derive(Clone, Copy, Debug)]
pub struct Exact(f64);

impl Curve for Exact {
    type Track = Axis;
    type Areas<R: Rule> = Area<R::Sum>;
    type Latest = Latest;

    #[inline(always)]
    fn at<R: Rule>(along: &Axis) -> At {
        along.at()
    }
    #[inline(always)]
    fn new(_ehh: f64) -> Exact {
        Exact(0.0)
    }
    #[inline(always)]
    fn run(&mut self, _along: &Axis, _from: usize, _to: usize) {}
    #[inline(always)]
    fn change(&mut self, _along: &Axis, _step: usize, _ehh: impl FnOnce() -> f64) {}
    #[inline]
    fn end<H: Homozygosity>(&mut self, along: &Axis, norm: Norm, end: End) {
        self.0 = along.integral(norm.whole::<H>(), end);
    }
    #[inline]
    fn integral(&self) -> f64 {
        self.0
    }
}

/// As `Exact`, the engine keeping also what a core lost at its latest split
/// (`incremental::Latest`). The integrator works the integral out.
#[derive(Clone, Copy, Debug)]
pub struct Latest(pub f64);

impl Curve for Latest {
    type Track = Axis;
    type Areas<R: Rule> = incremental::Latest<R::Sum>;
    type Latest = Latest;

    #[inline(always)]
    fn at<R: Rule>(along: &Axis) -> At {
        along.at()
    }
    fn new(_ehh: f64) -> Latest {
        Latest(0.0)
    }
    fn run(&mut self, _along: &Axis, _from: usize, _to: usize) {}
    fn change(&mut self, _along: &Axis, _step: usize, _ehh: impl FnOnce() -> f64) {}
    fn end<H: Homozygosity>(&mut self, _along: &Axis, _norm: Norm, _end: End) {}
    fn integral(&self) -> f64 {
        self.0
    }
}

/// Summed here, in floating point.
#[derive(Clone, Copy, Debug)]
pub struct Stepwise {
    pub(super) sum: f64,
    /// EHH since the last change.
    pub(super) ehh: f64,
}

impl Curve for Stepwise {
    type Track = Lengths;
    type Areas<R: Rule> = ();
    type Latest = Stepwise;

    #[inline(always)]
    fn at<R: Rule>(_along: &Lengths) {}
    #[inline(always)]
    fn new(ehh: f64) -> Stepwise {
        Stepwise { sum: 0.0, ehh }
    }
    /// Between changes every trapezoid is 0.5 (e + e) step = e step exactly,
    /// so the sum is e times the span.
    #[inline(always)]
    fn run(&mut self, along: &Lengths, from: usize, to: usize) {
        self.sum += self.ehh * along.span(from, to);
    }
    #[inline(always)]
    fn change(&mut self, along: &Lengths, step: usize, ehh: impl FnOnce() -> f64) {
        let ehh = ehh();
        self.sum += 0.5 * (self.ehh + ehh) * along.step(step);
        self.ehh = ehh;
    }
    #[inline(always)]
    fn end<H: Homozygosity>(&mut self, _along: &Lengths, _norm: Norm, _end: End) {}
    #[inline]
    fn integral(&self) -> f64 {
        self.sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::incremental::Grouping;
    use crate::integrate::ihs::{IhsNsl, Params};
    use crate::integrate::nsl::NslParams;
    use crate::integrate::rsb::{RsbParams, XpJointRsb, XpRsb};
    use crate::integrate::unphased::{UnphasedParams, genotype_counts};
    use crate::integrate::xpehh::{XpJoint, XpParams};
    use crate::integrate::{Gaps, Reach, UNLIMITED};
    use crate::scan::{Locus, Statistic};
    use crate::testutil::{
        Frac, Rng, as_by_hand, brute_ihs, brute_nsl, brute_rsb, brute_unphased, brute_xpehh,
        every_path, every_path_follows_the_map, many_threads, on_a_map, random_panel,
    };

    /// Whether `x` is the `f64` nearest to `num` / (`den` 2^`shift`), of two
    /// as near the even one: |x - q| against the distances of its
    /// neighbours, in integers.
    fn is_nearest(x: f64, num: u128, den: u64, shift: u32) -> bool {
        // x = mantissa 2^e; q lies between the midpoints to its neighbours,
        // (2 mantissa -+ 1) 2^(e - 1) (the lower one at a power of two is
        // nearer, 4 mantissa - 1 quarters).
        let bits = x.to_bits();
        let e = (bits >> 52) as i32 - 1075;
        let mantissa = (bits & ((1 << 52) - 1)) | 1 << 52;
        let quarter = if mantissa == 1 << 52 { 1 } else { 2 };
        let (low, high) = (4 * mantissa as u128 - quarter, 4 * mantissa as u128 + 2);
        // low 2^(e-2) <= num / (den 2^shift) <= high 2^(e-2), cross-multiplied
        // with every power of two on the side where it is positive.
        let up = e - 2 + shift as i32;
        let cmp = |edge: u128| {
            let (hi, lo) = wide_mul(edge, den as u128);
            compare_shifted((hi, lo), up, num)
        };
        let even = mantissa.is_multiple_of(2);
        let (l, h) = (cmp(low), cmp(high));
        (l.is_lt() || l.is_eq() && even) && (h.is_gt() || h.is_eq() && even)
    }

    /// a b in 256 bits.
    fn wide_mul(a: u128, b: u128) -> (u128, u128) {
        let mask = u64::MAX as u128;
        let (a1, a0, b1, b0) = (a >> 64, a & mask, b >> 64, b & mask);
        let (ll, lh, hl, hh) = (a0 * b0, a0 * b1, a1 * b0, a1 * b1);
        let mid = (ll >> 64) + (lh & mask) + (hl & mask);
        (
            hh + (lh >> 64) + (hl >> 64) + (mid >> 64),
            (mid << 64) | (ll & mask),
        )
    }

    /// `x` 2^`up` against `y`, exactly, for `x` below 2^128.
    fn compare_shifted((hi, lo): (u128, u128), up: i32, y: u128) -> std::cmp::Ordering {
        assert_eq!(hi, 0);
        if up >= 0 {
            let big = up as u32 > lo.leading_zeros();
            if big {
                std::cmp::Ordering::Greater
            } else {
                (lo << up).cmp(&y)
            }
        } else {
            let down = (-up) as u32;
            let whole = if down >= 128 { 0 } else { lo >> down };
            let rest = if down >= 128 {
                lo != 0
            } else {
                lo & ((1 << down) - 1) != 0
            };
            whole.cmp(&y).then(if rest {
                std::cmp::Ordering::Greater
            } else {
                std::cmp::Ordering::Equal
            })
        }
    }

    #[test]
    fn a_ratio_is_the_nearest_float() {
        let mut rng = Rng(3);
        // Every size of either number, ties and exact quotients among them.
        for _ in 0..200_000 {
            let wide = (rng.next() as u128) << 64 | rng.next() as u128;
            let num = (wide >> (rng.next() % 128)).max(1);
            let den = (rng.next() >> (rng.next() % 64)).max(1);
            let shift = (rng.next() % 60) as u32;
            let x = ratio(num, den, shift);
            assert!(
                is_nearest(x, num, den, shift),
                "{num} / {den} 2^{shift}: {x:e}"
            );
        }
        for k in 0..64 {
            // A mantissa of 53 bits and a half: to the even neighbour, and
            // off it by the smallest remainder.
            let odd = (1u128 << 54) + 2 * k + 1;
            for (num, den) in [(odd, 1), (odd * 3, 3), (odd * 3 + 1, 3), (odd * 3 - 1, 3)] {
                assert!(is_nearest(ratio(num, den, 0), num, den, 0), "{num} / {den}");
            }
        }
        assert_eq!(ratio(0, 7, 3), 0.0);
        assert_eq!(ratio(1, 4, 0), 0.25);
        assert_eq!(ratio(u128::MAX, u64::MAX, 0), 2f64.powi(64));
        assert_eq!(ratio(3, 1, FRACTION), 3.0 / ONE as f64);
    }

    /// What the panels of `every_path_gives_the_exact_integrals` must have
    /// met, or they prove nothing: curves stopped by the cutoff or the reach,
    /// those cut at an end or by a gap, alleles of one copy.
    #[derive(Debug, Default)]
    struct Met {
        written: usize,
        cut: usize,
        single: usize,
    }

    impl Met {
        fn see(&mut self, p: &Panel, want: &[Locus]) {
            let cut = want.iter().filter(|l| l.truncated).count();
            self.cut += cut;
            self.written += want.len() - cut;
            let single = |&&n: &&u32| n == 1 || n == p.m as u32 - 1;
            self.single += p.n1.iter().filter(single).count();
        }
    }

    /// iHS, nSL and both in one pass: the nearest `f64` to each integral, in
    /// fractions by definition, whichever way the panel is scanned.
    #[test]
    fn every_path_gives_the_exact_integrals() {
        if crate::trace::ENABLED {
            return; // integrates step by step
        }
        let _serial = many_threads();
        let mut met = Met::default();
        for (seed, m, nsites) in [(1, 2, 60), (2, 10, 90), (3, 34, 150), (4, 70, 150)] {
            let p = random_panel(seed, m, nsites);
            // Gaps of up to 50 kb: --gap-scale shortens many, --max-gap cuts
            // some curves. Reaches that few curves and that most come to.
            for (bp, sites, scale, max_gap, cutoff, trunc) in [
                (UNLIMITED, None, f64::INFINITY, None, 0.05, false),
                (400_000, Some(12), 20_000.0, None, 0.05, false),
                (900_000, Some(30), 7_001.0, Some(45_000), 0.2, false),
                (UNLIMITED, None, 20_000.0, Some(49_000), 0.0, true),
            ] {
                for alt in [false, true] {
                    let gaps = Gaps::new(scale, max_gap).with_trunc_ok(trunc);
                    let ihs = Params {
                        cutoff,
                        max_extend_bp: bp,
                        gaps,
                        alt,
                    };
                    let nsl = NslParams {
                        max_extend_sites: sites,
                        gaps,
                        alt,
                    };
                    let want = [brute_ihs(&p, &ihs), brute_nsl(&p, &nsl)];
                    want.iter().for_each(|w| met.see(&p, w));
                    let what = format!("m {m}, reach {bp} {sites:?}, scale {scale}, alt {alt}");
                    let check = |got: &Locus, i: usize, s: usize, path: &str| {
                        let want = &want[i][s];
                        let same = as_by_hand(got, want, &gaps);
                        assert!(same, "{what}, {path}, {i}, site {s}: {got:?}, not {want:?}");
                    };
                    let one = |i| {
                        move |got: &[Locus], path: &str| {
                            got.iter()
                                .enumerate()
                                .for_each(|(s, g)| check(g, i, s, path))
                        }
                    };
                    every_path(&p, &ihs, one(0));
                    every_path(&p, &nsl, one(1));
                    every_path(&p, &IhsNsl { ihs, nsl }, |got, path| {
                        for (s, (a, b)) in got.iter().enumerate() {
                            check(a, 0, s, path);
                            check(b, 1, s, path);
                        }
                    });
                }
            }
        }
        assert!(
            met.written > 2000 && met.cut > 2000 && met.single > 100,
            "{met:?}"
        );
    }

    /// XP-EHH, XP-nSL and Rsb, phased and unphased, alone and in one pass:
    /// as `every_path_gives_the_exact_integrals`. Rsb's floor is 1/16, whose
    /// areas are fractions of 128 bits.
    #[test]
    fn every_path_gives_the_exact_integrals_of_two_populations() {
        let _serial = many_threads();
        let mut met = Met::default();
        for ((seed, m, nsites), unphased) in [(5, 12, 90), (6, 60, 130)]
            .into_iter()
            .flat_map(|p| [(p, false), (p, true)])
        {
            let mut p = random_panel(seed, m, nsites);
            for split in [4, m / 4 * 2] {
                p.split = Some(split);
                for (bp, sites, scale, max_gap, trunc) in [
                    (Reach::Unbounded, 90, 20_000.0, Some(49_000), true),
                    (Reach::Bp(400_000), 12, 7_001.0, None, false),
                ] {
                    let gaps = Gaps::new(scale, max_gap).with_trunc_ok(trunc);
                    for (alt, wagh) in [(false, false), (true, false), (false, true)] {
                        let xp = |extend, nsl| XpParams {
                            cutoff: 0.05,
                            extend,
                            nsl,
                            gaps,
                            unphased,
                            alt,
                            wagh,
                        };
                        let (xpehh, xpnsl) = (xp(bp, false), xp(Reach::Sites(sites), true));
                        let rsb = RsbParams {
                            cutoff: 0.0625,
                            extend: bp,
                            gaps,
                            unphased,
                        };
                        let want = [
                            brute_xpehh(&p, &xpehh),
                            brute_xpehh(&p, &xpnsl),
                            brute_rsb::<Frac>(&p, &rsb),
                        ];
                        want.iter().for_each(|w| met.see(&p, w));
                        let what = format!(
                            "m {m}, unphased {unphased}, split {split}, {bp:?}, alt {alt}, \
                             wagh {wagh}"
                        );
                        let check = |got: [&Locus; 3], which: &[usize], s: usize, path: &str| {
                            for &i in which {
                                let (got, want) = (got[i], &want[i][s]);
                                let same = as_by_hand(got, want, &gaps);
                                assert!(same, "{what}, {path}, {i}, site {s}: {got:?} {want:?}");
                            }
                        };
                        let one = |i: usize| {
                            move |got: &[Locus], path: &str| {
                                let each = got.iter().enumerate();
                                each.for_each(|(s, g)| check([g; 3], &[i], s, path))
                            }
                        };
                        every_path(&p, &xpehh, one(0));
                        every_path(&p, &xpnsl, one(1));
                        every_path(&p, &XpJoint { xpehh, xpnsl }, |got, path| {
                            for (s, (a, b)) in got.iter().enumerate() {
                                check([a, b, b], &[0, 1], s, path);
                            }
                        });
                        if alt {
                            continue; // Rsb has no --alt
                        }
                        every_path(&p, &rsb, one(2));
                        every_path(&p, &XpRsb { xp: xpnsl, rsb }, |got, path| {
                            for (s, (b, c)) in got.iter().enumerate() {
                                check([b, b, c], &[1, 2], s, path);
                            }
                        });
                        every_path(&p, &XpJointRsb { xpehh, xpnsl, rsb }, |got, path| {
                            for (s, (a, b, c)) in got.iter().enumerate() {
                                check([a, b, c], &[0, 1, 2], s, path);
                            }
                        });
                    }
                }
            }
        }
        assert!(met.written > 5000 && met.cut > 2000, "{met:?}");
    }

    /// Unphased iHS and nSL, as `every_path_gives_the_exact_integrals`: the
    /// sums of both sides, each side to the bit.
    #[test]
    fn every_path_gives_the_exact_unphased_integrals() {
        let _serial = many_threads();
        let (mut written, mut small) = (0, 0);
        for (seed, m, nsites) in [(7, 8, 80), (8, 24, 120), (9, 70, 150)] {
            let p = random_panel(seed, m, nsites);
            for (nsl, extend, scale, max_gap, cutoff, trunc) in [
                (false, Reach::Unbounded, 20_000.0, None, 0.05, true),
                (false, Reach::Bp(400_000), 7_001.0, Some(49_000), 0.2, false),
                (false, Reach::Bp(900_000), f64::INFINITY, None, 0.0, false),
                (true, Reach::Sites(12), 20_000.0, None, 0.05, false),
                (true, Reach::Sites(70), 7_001.0, Some(49_000), 0.05, true),
            ] {
                for alt in [false, true] {
                    let prm = UnphasedParams {
                        cutoff,
                        nsl,
                        extend,
                        gaps: Gaps::new(scale, max_gap).with_trunc_ok(trunc),
                        maf: 0.0,
                        alt,
                    };
                    let want = brute_unphased(&p, &prm);
                    written += want.iter().filter(|l| !l.truncated).count();
                    let classes = (0..p.nsites()).map(|s| genotype_counts(&p, s));
                    small += classes.filter(|g| g[0] < 2 || g[2] < 2).count();
                    every_path(&p, &prm, |got, path| {
                        for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                            // Not written: what it holds is no one's.
                            let same = g.truncated && w.truncated || as_by_hand(g, w, &prm.gaps);
                            assert!(same, "{prm:?}, m {m}, {path}, site {s}: {g:?} {w:?}");
                        }
                    });
                }
            }
        }
        assert!(written > 1000 && small > 500, "{written} {small}");
    }

    /// nSL and XP-nSL along a map, which they do not read, in one pass with
    /// the statistics that do: curves summed exactly beside curves summed
    /// step by step.
    #[test]
    #[ignore = "a team does not sum the exact curves of such a pass"]
    fn sites_and_a_map_in_one_pass_match_brute_force() {
        let _serial = many_threads();
        let gaps = Gaps::new(20_000.0, Some(48_000)).with_trunc_ok(true);
        let mut p = on_a_map(random_panel(1, 12, 100));
        let nsl = NslParams {
            max_extend_sites: Some(20),
            gaps,
            alt: false,
        };
        let ihs = Params {
            gaps,
            ..crate::testutil::ihs_params(300_000)
        };
        let want = brute_nsl(&p, &nsl);
        let want = (&want[..], &gaps);
        every_path_follows_the_map(&p, &nsl, want, |l| *l, "nSL");
        every_path_follows_the_map(&p, &IhsNsl { ihs, nsl }, want, |l| l.1, "iHS and nSL");
        p.split = Some(6);
        for unphased in [false, true] {
            let xp = |extend, nsl| XpParams {
                cutoff: 0.05,
                extend,
                nsl,
                gaps,
                unphased,
                alt: false,
                wagh: false,
            };
            let bp = Reach::Bp(300_000);
            let (xpehh, xpnsl) = (xp(bp, false), xp(Reach::Sites(20), true));
            let rsb = RsbParams {
                cutoff: 0.05,
                extend: bp,
                gaps,
                unphased,
            };
            let want = brute_xpehh(&p, &xpnsl);
            let want = (&want[..], &gaps);
            let xp = XpJoint { xpehh, xpnsl };
            every_path_follows_the_map(&p, &xpnsl, want, |l| *l, "XP-nSL");
            every_path_follows_the_map(&p, &xp, want, |l| l.1, "XP-EHH and XP-nSL");
            let xp = XpRsb { xp: xpnsl, rsb };
            every_path_follows_the_map(&p, &xp, want, |l| l.0, "XP-nSL and Rsb");
            let all = XpJointRsb { xpehh, xpnsl, rsb };
            every_path_follows_the_map(&p, &all, want, |l| l.1, "all three");
        }
    }

    /// The largest sums: 2,000,000 haplotypes that never part, over the
    /// longest panel that `fits`, and one bp more, which is summed stepwise.
    #[test]
    fn integrals_at_the_bound_are_exact() {
        let m = 2_000_000usize;
        let longest = ((1u128 << (128 - FRACTION)) - 1) / twice_pairs(m);
        assert!(longest > 10_000_000_000, "{longest} bp");
        // A trace build integrates step by step, and so is only near it.
        let whole = !crate::trace::ENABLED;
        for (span, fitting) in [(longest as u64, true), (longest as u64 + 1, false)] {
            let exact = fitting && whole;
            // Two carriers, the same at every site.
            let mut p = Panel::empty("1", m);
            let mut row = vec![0; m.div_ceil(64)];
            row[0] = 3;
            for pos in [5, 5 + span / 3, 5 + span] {
                p.push(pos, 2, &row);
            }
            assert_eq!(fits(&p), fitting);
            let gaps = Gaps::off().with_trunc_ok(true);
            let prm = Params {
                gaps,
                ..crate::testutil::ihs_params(UNLIMITED)
            };
            let want = |bp: u64| ratio(bp as u128, 1_000_000, 0);
            for l in [
                prm.scan_range(&p, 0, 3, 0, 3),
                Grouping::OFF.with(|| prm.scan_range(&p, 0, 3, 0, 3)),
            ] {
                for (l, left) in l.iter().zip([0, span / 3, span]) {
                    let (left, right) = (want(left), want(span - left));
                    for (got, want) in [
                        (l.ihh1_left, left),
                        (l.ihh0_left, left),
                        (l.ihh1_right, right),
                        (l.ihh0_right, right),
                    ] {
                        let near = (got - want).abs() <= 1e-15 * want;
                        assert!(if exact { got == want } else { near }, "{got} {want}");
                    }
                }
            }
            // As many steps in sites as the panel has fit with room to spare.
            assert!(sites_fit(&p));
            let nsl = NslParams {
                max_extend_sites: None,
                gaps,
                alt: false,
            };
            let l = nsl.scan_range(&p, 0, 3, 0, 3)[1];
            assert_eq!([l.ihh1_left, l.ihh0_right], [1.0, 1.0]);
        }
    }
}
