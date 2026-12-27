//! What an engine keeps of its cores: the pairs that agree, the sums of
//! their curves' integrals, and which cores still take splits. `Engine` and
//! `Grouped` find a step's splits over haplotypes or over groups of them;
//! `Kept::take_splits` applies them for both.

use super::classes::Classes;
use super::cores::{self, Changed, Live};
use super::{Rule, walk};
use crate::counters;
use std::ops::Range;

/// What the integrals' sums need of a step (`integrate::sums`): the position
/// X there, and X there plus X at the step before.
#[derive(Clone, Copy, Debug, Default)]
pub struct At {
    pub here: u128,
    pub twice_mid: u128,
}

/// What an engine sums for the statistics it feeds, beside a core's pairs:
/// nothing (`()`, for curves summed stepwise), a rule's sums along one
/// statistic's steps (`Area`), or those of two statistics (a pair).
pub trait Areas<R: Rule>: Copy {
    /// Whether some statistic must see a core wherever its pairs change, and
    /// not only where they fall below what it asked for (`Rule::Until`).
    const EVERY: bool;
    /// Whether there is anything to sum. A pair of a statistic summed
    /// stepwise and one summed here has `EVERY` and sums both.
    const SUMS: bool;
    /// What the sums need of a step.
    type At: Copy + Default;
    /// What a split adds, the same for every core that has the family.
    type Terms: Copy;
    /// The sums of a core that opens with `state`.
    fn open(state: &R::State, at: Self::At) -> Self;
    fn terms(lost: R::Lost, at: Self::At) -> Self::Terms;
    /// A family of class `class` split.
    fn add(&mut self, class: usize, terms: Self::Terms);
    /// The sum of curve `k` (of one statistic).
    fn sum(&self, _k: usize) -> u128 {
        0
    }
    /// Whether some statistic must know what a core's curves lost at the
    /// step it is read at (`Latest`).
    const LATEST: bool = false;
    /// `lost` is what the core's splits of the step took, of a rule with one
    /// class. Told before the core is read, if `LATEST`.
    fn remember(&mut self, _lost: impl Iterator<Item = R::Lost> + Clone) {}
    /// What curve `k` lost at the step (`Latest` only).
    fn lost(&self, _k: usize) -> u64 {
        0
    }
}

impl<R: Rule> Areas<R> for () {
    const EVERY: bool = true;
    const SUMS: bool = false;
    type At = ();
    type Terms = ();
    #[inline(always)]
    fn open(_state: &R::State, _at: ()) {}
    #[inline(always)]
    fn terms(_lost: R::Lost, _at: ()) {}
    #[inline(always)]
    fn add(&mut self, _class: usize, _terms: ()) {}
}

/// Rule `R`'s sums along one statistic's steps, modulo 2^128: for each
/// curve, -2 P X at the core plus lost x (X[k-1] + X[k]) of every split.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Area<S>(S);

impl<R: Rule> Areas<R> for Area<R::Sum> {
    const EVERY: bool = false;
    const SUMS: bool = true;
    type At = At;
    type Terms = R::Terms;
    #[inline(always)]
    fn open(state: &R::State, at: At) -> Area<R::Sum> {
        Area(R::open_sum(state, at.here))
    }
    #[inline(always)]
    fn terms(lost: R::Lost, at: At) -> R::Terms {
        R::terms(lost, at.twice_mid)
    }
    #[inline(always)]
    fn add(&mut self, class: usize, terms: R::Terms) {
        R::add(&mut self.0, class, terms);
    }
    #[inline(always)]
    fn sum(&self, k: usize) -> u128 {
        self.0.as_ref()[k]
    }
}

/// `Area`, and the pairs each curve lost at the step the core is read at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Latest<S> {
    area: Area<S>,
    lost: S,
}

impl<R: Rule> Areas<R> for Latest<R::Sum> {
    const EVERY: bool = false;
    const SUMS: bool = true;
    type At = At;
    type Terms = R::Terms;
    fn open(state: &R::State, at: At) -> Latest<R::Sum> {
        Latest {
            area: Areas::<R>::open(state, at),
            lost: R::ZERO,
        }
    }
    #[inline(always)]
    fn terms(lost: R::Lost, at: At) -> R::Terms {
        <Area<R::Sum> as Areas<R>>::terms(lost, at)
    }
    #[inline(always)]
    fn add(&mut self, class: usize, terms: R::Terms) {
        Areas::<R>::add(&mut self.area, class, terms);
    }
    fn sum(&self, k: usize) -> u128 {
        Areas::<R>::sum(&self.area, k)
    }
    const LATEST: bool = true;
    fn remember(&mut self, lost: impl Iterator<Item = R::Lost> + Clone) {
        self.lost = R::ZERO;
        lost.for_each(|lost| R::add(&mut self.lost, 0, R::terms(lost, 1)));
    }
    fn lost(&self, k: usize) -> u64 {
        self.lost.as_ref()[k] as u64
    }
}

impl<R: Rule, A: Areas<R>, B: Areas<R>> Areas<R> for (A, B) {
    const EVERY: bool = A::EVERY || B::EVERY;
    const SUMS: bool = A::SUMS || B::SUMS;
    type At = (A::At, B::At);
    type Terms = (A::Terms, B::Terms);
    #[inline(always)]
    fn open(state: &R::State, at: Self::At) -> (A, B) {
        (A::open(state, at.0), B::open(state, at.1))
    }
    #[inline(always)]
    fn terms(lost: R::Lost, at: Self::At) -> Self::Terms {
        (A::terms(lost, at.0), B::terms(lost, at.1))
    }
    #[inline(always)]
    fn add(&mut self, class: usize, terms: Self::Terms) {
        self.0.add(class, terms.0);
        self.1.add(class, terms.1);
    }
    const LATEST: bool = A::LATEST || B::LATEST;
    fn remember(&mut self, lost: impl Iterator<Item = R::Lost> + Clone) {
        self.0.remember(lost.clone());
        self.1.remember(lost);
    }
}

/// -2 P X: a curve's sum at a core at position `x` where `pairs` agree.
#[inline(always)]
pub fn opened(pairs: u64, x: u128) -> u128 {
    (2 * pairs as u128).wrapping_mul(x).wrapping_neg()
}

/// What a split that loses `lost` pairs adds to a curve's sum.
#[inline(always)]
pub fn term(lost: u64, twice_mid: u128) -> u128 {
    (lost as u128).wrapping_mul(twice_mid)
}

/// In `Rule::Until`: the class's pairs matter to no statistic any more.
pub const NONE: u64 = u64::MAX;

/// The `Until` of a core that two statistics share: the first of the two to
/// come, as pairs only fall.
#[inline(always)]
pub fn sooner<U: AsMut<[u64]> + AsRef<[u64]>>(mut a: U, b: U) -> U {
    for (a, &b) in a.as_mut().iter_mut().zip(b.as_ref()) {
        // `NONE` + 1 is 0, and gives way to any other.
        *a = a.wrapping_add(1).max(b.wrapping_add(1)).wrapping_sub(1);
    }
    a
}

/// One core.
pub struct Core<R: Rule, A> {
    pub state: R::State,
    /// The integrators are called once a class has fewer pairs than this.
    pub until: R::Until,
    pub areas: A,
}

// Not derived, which would ask it of the rule.
impl<R: Rule, A: Copy> Clone for Core<R, A> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<R: Rule, A: Copy> Copy for Core<R, A> {}

impl<R: Rule, A: Areas<R>> Core<R, A> {
    pub fn open(state: R::State, at: A::At) -> Core<R, A> {
        Core {
            areas: A::open(&state, at),
            state,
            until: R::NEVER,
        }
    }

    /// A family of class `class` splits. Whether the integrators are to be
    /// called.
    #[inline(always)]
    pub fn split(&mut self, class: usize, lost: R::Lost, terms: A::Terms) -> bool {
        R::apply(&mut self.state, class, lost);
        self.areas.add(class, terms);
        !A::EVERY && R::below(&self.state, &self.until, class)
    }
}

/// The cores of one engine, by core step.
pub(crate) struct Kept<R: Rule, A: Areas<R>> {
    /// By word of 64 cores, the last one filled up with copies: a ring as
    /// long as the longest curves and not as the scan, `cores[w & mask]`
    /// holding word `w` of those from word `first` on (the cores before it
    /// are done).
    cores: Vec<[Core<R, A>; 64]>,
    mask: usize,
    first: usize,
    opened: usize,
    /// By class (`Rule::CLASSES`), the cores whose splits are still taken.
    live: [Live; 2],
    /// The classes of the sequences, or of the groups of them, at the cores.
    pub classes: Classes,
    /// Cores the integrators are to be called for after the current step: as
    /// bits while the splits are taken, then listed once each.
    hit: Changed,
    pub changed: Vec<u32>,
    pub at: A::At,
    /// The runs of cores that lost pairs at the current step, and what
    /// (`Areas::LATEST` only).
    runs: Vec<(Range<usize>, R::Lost)>,
    /// Cores whose pairs changed at the current step, and the splits applied
    /// to them (counters only).
    counted: Changed,
    splits: u64,
}

impl<R: Rule, A: Areas<R>> Kept<R, A> {
    pub fn new() -> Kept<R, A> {
        Kept {
            cores: Vec::new(),
            mask: 0,
            first: 0,
            opened: 0,
            live: Default::default(),
            classes: Classes::default(),
            hit: Changed::default(),
            changed: Vec::new(),
            at: A::At::default(),
            runs: Vec::new(),
            counted: Changed::default(),
            splits: 0,
        }
    }

    /// Core `lo` is the oldest in use.
    #[inline(always)]
    pub fn leave(&mut self, lo: usize) {
        self.classes.leave(lo);
        self.first = self.first.max(lo / 64);
    }

    /// A new core.
    pub fn open(&mut self, state: R::State) {
        let c = self.opened;
        self.opened += 1;
        for live in &mut self.live[..R::CLASSES] {
            live.open(c);
        }
        self.hit.open(c);
        if counters::ENABLED {
            self.counted.open(c);
        }
        let core = Core::open(state, self.at);
        if c.is_multiple_of(64) {
            self.room(c / 64, core);
        }
        *self.core(c) = core;
    }

    /// Room in the ring for word `w` of cores beside those of `first` on, by
    /// doubling it and moving them; `filler` fills what no core has.
    #[cold]
    fn room(&mut self, w: usize, filler: Core<R, A>) {
        let words = (w + 1 - self.first).next_power_of_two();
        if words <= self.cores.len() {
            return;
        }
        let mut ring = vec![[filler; 64]; words];
        for v in self.first..w {
            ring[v & (words - 1)] = self.cores[v & self.mask];
        }
        (self.cores, self.mask) = (ring, words - 1);
    }

    #[inline(always)]
    pub fn core(&mut self, c: usize) -> &mut Core<R, A> {
        debug_assert!(c < self.opened && c / 64 >= self.first, "core {c} is gone");
        &mut self.cores[(c / 64) & self.mask][c % 64]
    }

    /// What the integrators read of core `c`: its pairs, with `d` the
    /// committed divergence column, and the sums of its curves.
    #[inline(always)]
    pub fn read(&mut self, c: usize, d: &[u32]) -> (R::Sums, A) {
        let (core, areas) = self.taken(c);
        (R::read_state(&mut core.state, c, d), areas)
    }

    /// Core `c` and its sums, with the pairs it lost at the step where
    /// some statistic needs them (`Areas::LATEST`, Rsb's last step).
    #[inline(always)]
    fn taken(&mut self, c: usize) -> (&mut Core<R, A>, A) {
        debug_assert!(c < self.opened && c / 64 >= self.first, "core {c} is gone");
        let runs = &self.runs;
        let core = &mut self.cores[(c / 64) & self.mask][c % 64];
        let mut areas = core.areas;
        if A::LATEST {
            let mine = runs.iter().filter(|(cores, _)| cores.contains(&c));
            areas.remember(mine.map(|&(_, lost)| lost));
        }
        (core, areas)
    }

    /// `read` of a scan over groups, whose sizes are `weight(i)`.
    #[inline(always)]
    pub fn read_groups(
        &mut self,
        c: usize,
        d: &[u32],
        weight: impl Fn(usize) -> u32,
    ) -> (R::Sums, A)
    where
        R: super::GroupRule,
    {
        let (core, areas) = self.taken(c);
        (R::read_groups(&mut core.state, c, d, weight), areas)
    }

    #[inline(always)]
    pub fn retire(&mut self, c: usize) {
        for live in &mut self.live[..R::CLASSES] {
            live.retire(c);
        }
    }

    /// Call for core `c` again once its pairs are below `until`; a class
    /// that is `NONE` takes no more splits.
    #[inline(always)]
    pub fn until(&mut self, c: usize, mut until: R::Until) {
        if R::CLASSES > 1 {
            for (live, until) in self.live.iter_mut().zip(until.as_mut()) {
                if *until == NONE {
                    live.retire(c);
                    *until = 0;
                }
            }
        }
        self.core(c).until = until;
    }

    pub fn is_live(&self, c: usize) -> bool {
        self.live[..R::CLASSES].iter().any(|l| l.contains(c))
    }

    /// Every split of the live cores in `lo ..= top` at a step whose change
    /// boundaries in the previous order `(a, d)` are `changes`, with their
    /// `links`: `lost(left, right)` is what the family `[left, right)`
    /// loses. Lists the cores to call the integrators for.
    #[inline(always)]
    pub fn take_splits(
        &mut self,
        (a, d): (&[u32], &[u32]),
        (changes, links): (&[u32], &[u32]),
        (lo, top): (usize, usize),
        lost: impl Fn(usize, usize) -> R::Lost,
    ) {
        let Kept {
            cores,
            mask,
            live,
            classes,
            hit,
            changed,
            at,
            runs,
            counted,
            splits,
            ..
        } = self;
        let live = live.each_ref().map(|l| l.words());
        let words = |seq: usize, w: usize| R::words(classes, w, seq);
        let mut links = links.iter();
        // Forced inline: left to LLVM, these closures became a call per
        // split (one thread +2-5% cycles, 2026-11-20).
        walk::for_each_segment(
            d,
            changes,
            #[inline(always)]
            |i, w| R::members(|| words(a[i] as usize, w), |k| live[k][w]),
            (lo, top),
            #[inline(always)]
            |_, _| links.next().map_or(0, |&l| l as usize),
            #[inline(always)]
            |left, right, from, to| {
                let lost = lost(left, right);
                let terms = A::terms(lost, *at);
                let seq = a[left] as usize;
                if A::LATEST {
                    runs.push((from..to, lost));
                }
                cores::words(
                    |_| !0,
                    from,
                    to,
                    #[inline(always)]
                    |w, range| {
                        let words = words(seq, w);
                        let mut bits = R::members(|| words, |k| live[k][w]) & range;
                        if A::EVERY {
                            hit.add(w, bits);
                        }
                        if counters::ENABLED {
                            counted.add(w, bits);
                            *splits += bits.count_ones() as u64;
                        }
                        let cores = &mut cores[w & *mask];
                        let mut below = 0;
                        while bits != 0 {
                            let t = bits.trailing_zeros();
                            bits &= bits - 1;
                            let class = R::class_at(words, t);
                            if cores[t as usize].split(class, lost, terms) {
                                below |= 1 << t;
                            }
                        }
                        if !A::EVERY && below != 0 {
                            hit.add(w, below);
                        }
                    },
                );
            },
        );
        hit.drain(lo, top, changed);
    }

    /// A step begins: nothing has changed at it yet.
    #[inline(always)]
    pub fn begin(&mut self) {
        self.changed.clear();
        self.runs.clear();
    }

    /// Report the work of the step (counters only): the splits taken, and
    /// the cores they changed, `newest` among them if it is given, whose
    /// first step counts as a change.
    pub fn count(&mut self, newest: Option<usize>) {
        if counters::ENABLED && self.opened > 0 {
            if let Some(c) = newest {
                self.counted.add(c / 64, 1 << (c % 64));
            }
            let mut cores = Vec::new();
            self.counted.drain(0, self.opened - 1, &mut cores);
            counters::core_sites(cores.len() as u64, std::mem::take(&mut self.splits));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_sooner_of_two_is_the_larger_count() {
        assert_eq!(sooner([5, NONE, 0], [3, 7, NONE]), [5, 7, 0]);
        assert_eq!(sooner([0, NONE], [2, NONE]), [2, NONE]);
    }
}
