//! The steps' lengths along one scan direction, shared by every core: a
//! step's length does not depend on the core (each core moves from the
//! previous site to this one, frozen or not).

use super::sums::{End, FRACTION, ratio};
use super::wide::Wide;
use crate::incremental::At;

/// The steps of one direction: their lengths, as the curves are summed
/// (`sums::Curve::Track`), and the barriers among them (--max-gap).
pub struct Steps<T> {
    pub along: T,
    /// A running count.
    barriers: Vec<u32>,
}

impl<T: Track> Steps<T> {
    /// For `n` steps, whose lengths are `unit` to one of the output.
    pub fn new(n: usize, unit: u64) -> Steps<T> {
        Steps {
            along: T::new(n, unit),
            barriers: Vec::with_capacity(n),
        }
    }

    /// The next step: its length, and whether it is a barrier (None for step
    /// 0, which has no step before it).
    pub fn push(&mut self, step: Option<(T::Length, bool)>) {
        let before = self.barriers.last().copied().unwrap_or(0);
        self.barriers
            .push(before + step.is_some_and(|(_, barrier)| barrier) as u32);
        self.along.push(step.map(|(length, _)| length));
    }

    /// Whether any of steps `a+1 ..= b` is a barrier.
    #[inline]
    pub fn barrier_in(&self, a: usize, b: usize) -> bool {
        a < b && self.barriers[b] != self.barriers[a]
    }
}

/// The lengths of the steps so far.
pub trait Track {
    type Length: Copy;
    fn new(n: usize, unit: u64) -> Self;
    /// The next step's length (None for step 0).
    fn push(&mut self, length: Option<Self::Length>);
}

/// Positions along the scan, in 2^-`FRACTION` of a bp or of a site
/// (`sums::Exact`).
pub struct Axis {
    x: Vec<u128>,
    /// Bp or sites to one of the output, as an odd number times a power of
    /// two.
    odd: u64,
    shift: u32,
}

impl Track for Axis {
    type Length = u128;

    fn new(n: usize, unit: u64) -> Axis {
        let twos = unit.trailing_zeros();
        Axis {
            x: Vec::with_capacity(n),
            odd: unit >> twos,
            shift: FRACTION + twos,
        }
    }

    fn push(&mut self, length: Option<u128>) {
        let before = self.x.last().copied().unwrap_or(0);
        self.x.push(before + length.unwrap_or(0));
    }
}

/// How twice an integral over pairs gives that of an EHH (`Norm::whole`):
/// (it + `more` x the curve's length) / `den`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Whole {
    pub den: u64,
    pub more: u64,
}

impl Axis {
    /// What the engine needs of the last step.
    #[inline(always)]
    pub fn at(&self) -> At {
        let here = self.x.last().copied().unwrap_or(0);
        let before = match self.x.len() {
            0 | 1 => 0,
            n => self.x[n - 2],
        };
        At {
            here,
            twice_mid: before + here,
        }
    }

    /// The integral of a curve (`sums::Exact`). Without an EHH (`whole`
    /// None: a class with no pairs) it falls from 1 at the core to 0 at the
    /// first step, half of that step.
    pub fn integral(&self, whole: Option<Whole>, end: End) -> f64 {
        let (first, x) = (self.x[end.first], self.x[end.step]);
        if end.step == end.first {
            return 0.0;
        }
        let Some(Whole { den, more }) = whole else {
            return self.over(self.x[end.first + 1] - first, 2);
        };
        let twice = end
            .area
            .wrapping_add((2 * end.pairs as u128).wrapping_mul(x))
            .wrapping_add(more as u128 * (x - first));
        self.over(twice, den)
    }

    /// The position at step `k`.
    pub fn x(&self, k: usize) -> u128 {
        self.x[k]
    }

    /// `wide` / (`den[0]` `den[1]` 2^`shift`) in the output's unit.
    pub fn over_wide(&self, wide: Wide, den: [u64; 2], shift: u32) -> f64 {
        wide.ratio([den[0] * self.odd, den[1]], shift + self.shift)
    }

    /// `sum` / `den` in the output's unit.
    pub fn over(&self, sum: u128, den: u64) -> f64 {
        ratio(sum, den * self.odd, self.shift)
    }
}

/// Lengths in floating point, and their prefix sums (`sums::Stepwise`).
/// `step(k)` is the step from step k-1 to k exactly as given; the prefix is
/// a double-double, so a span of a few steps late on a long chromosome loses
/// nothing to cancellation.
pub struct Lengths {
    dist: Vec<f64>,
    hi: Vec<f64>,
    lo: Vec<f64>,
}

impl Track for Lengths {
    type Length = f64;

    /// Lengths are in the output's unit.
    fn new(n: usize, _unit: u64) -> Lengths {
        Lengths {
            dist: Vec::with_capacity(n),
            hi: Vec::with_capacity(n),
            lo: Vec::with_capacity(n),
        }
    }

    fn push(&mut self, length: Option<f64>) {
        let d = length.unwrap_or(0.0);
        let (h, l) = match (self.hi.last(), self.lo.last()) {
            (Some(&h), Some(&l)) => (h, l),
            _ => (0.0, 0.0),
        };
        let (s, e) = two_sum(h, d);
        let (s, e) = fast_two_sum(s, e + l);
        self.dist.push(d);
        self.hi.push(s);
        self.lo.push(e);
    }
}

impl Lengths {
    /// The length of step `k`.
    #[inline]
    pub fn step(&self, k: usize) -> f64 {
        self.dist[k]
    }

    /// Total length of steps `a+1 ..= b`.
    #[inline]
    pub fn span(&self, a: usize, b: usize) -> f64 {
        if a >= b {
            return 0.0;
        }
        let (s, e) = two_sum(self.hi[b], -self.hi[a]);
        s + (e + (self.lo[b] - self.lo[a]))
    }
}

/// a + b = s + e exactly (Knuth).
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

/// a + b = s + e exactly, for |a| >= |b|.
#[inline]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}
