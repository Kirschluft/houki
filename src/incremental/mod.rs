//! Incremental pair counts (docs/algorithm.md): each core keeps its
//! pair sums, and each step subtracts what the splits lose, instead of walking
//! every family again. Checked against brute force in
//! prototype/incremental_proto.py and against `FamilyWalk` in the tests.
//!
//! Before the PBWT update at step k, (a, d) is the previous column. A family
//! of core c is a run of `a` whose internal boundaries have d <= c. It splits
//! at k iff it contains a change boundary i, where the new symbol differs
//! between a[i-1] and a[i], and then loses the pairs between its parts
//! (prefix counts of the new symbols over `a`). Boundary i is inside a family
//! of every core c >= d[i]; two consecutive change boundaries share one once c
//! reaches the largest d between them, both included. So each boundary owns
//! the cores from d[i] up to that link minus one, and every split is counted
//! once; for an owned (boundary, core) the family's ends move outward as c
//! grows (`walk`).
//!
//! Per step: O(m) for the column and the prefix counts, plus one update per
//! split. A core sees at most m - 2 splits over its whole extension (it starts
//! with two families and can never have more than m). The sums are integers,
//! so they equal the family walk's exactly.
//!
//! One engine, `Engine<R>`, does the bookkeeping for every statistic; what
//! differs is the `Rule`: the symbols sorted, the state a core keeps and what
//! a split takes from it. Each rule is also a `team::Split`, so a team of
//! threads applies the same arithmetic:
//!
//! | Rule | Engine alias | Statistics | A core keeps |
//! |---|---|---|---|
//! | `Alleles` | `Incremental` | iHS, nSL | pairs by the core's allele |
//! | `Pops` | `IncrementalPops` | XP-EHH, XP-nSL | pairs within each population and pooled |
//! | `LargestFamilies` | `IncrementalTop` | iHH12 | pairs, and its largest families |
//! | `Genotypes` | `IncrementalGeno` | unphased iHS, nSL | pairs by the core's genotype |
//! | `GenotypePops` | `IncrementalGenoPops` | unphased XP-EHH, XP-nSL | pairs of individuals within each population and pooled |

mod alleles;
mod geno;
mod geno_pops;
mod pops;
mod top;
mod walk;

pub use alleles::Alleles;
pub use geno::Genotypes;
pub use geno_pops::GenotypePops;
pub use pops::Pops;
pub use top::{LargestFamilies, PairsTop};
pub(crate) use walk::{BIG, big_maxima, reach_left_big, reach_right_big};

use crate::counters;
use crate::engine::LazyEngine;
use crate::panel::Panel;
use crate::pbwt::{Alphabet, Pbwt, PrefixOut};
use crate::scan::Members;
use crate::team::{Prefix, Split, Totals};
use std::sync::atomic::{AtomicU64, Ordering};

/// iHS and nSL's engine.
pub type Incremental = Engine<Alleles>;
/// XP-EHH and XP-nSL's engine.
pub type IncrementalPops = Engine<Pops>;
/// iHH12's engine.
pub type IncrementalTop = Engine<LargestFamilies>;
/// Unphased iHS and nSL's engine.
pub type IncrementalGeno = Engine<Genotypes>;
/// Unphased XP-EHH and XP-nSL's engine.
pub type IncrementalGenoPops = Engine<GenotypePops>;

/// What one incremental engine counts, on one thread. The team side, and
/// the alphabet, are its `Split`.
pub trait Rule: Split {
    /// What a core keeps between steps.
    type State: Copy;
    /// A new core, from the counts of its own column: the pairs that agree
    /// there.
    fn state(t: Totals) -> Self::State;
    /// The family `[left, right)` of the previous order splits: take its
    /// lost pairs from `state`. `class()` is its class (`Split::class`),
    /// computed only by the rules that call it.
    fn take(
        state: &mut Self::State,
        class: impl FnOnce() -> usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    );
    /// What an integrator reads of core `c`, with `d` the committed
    /// divergence column (iHH12 recounts a core from it).
    fn read_state(state: &mut Self::State, c: usize, d: &[u32]) -> Self::Sums;
}

/// The incremental engine of rule `R`: the PBWT columns, each core's state,
/// and which cores changed at the last step.
pub struct Engine<R: Rule> {
    columns: Columns<R::Alphabet>,
    /// Change boundaries of the current step.
    changes: Vec<u32>,
    /// Each core's state, by core step.
    states: Vec<R::State>,
    /// Splits applied to each core at the current step (counters only).
    splits: Vec<u32>,
    /// Cores whose state changed at the current step, each once, and per
    /// core the step (plus one) it last changed at, to keep them unique.
    changed: Vec<u32>,
    stamp: Vec<u32>,
    /// The core `PairEngine::descend_to` moved to (the eager scan).
    cur: usize,
}

impl<R: Rule> Engine<R> {
    fn with(columns: Columns<R::Alphabet>) -> Engine<R> {
        Engine {
            columns,
            changes: Vec::new(),
            states: Vec::new(),
            splits: Vec::new(),
            changed: Vec::new(),
            stamp: Vec::new(),
            cur: 0,
        }
    }

    /// Advance to `step`: sequence `s` has symbol `symbol(s)`, `counts[v]`
    /// have symbol v, and `class(c, s)` is the class of a family starting
    /// with `s` for the core of step `c`. Cores before `lo` are retired;
    /// steps from `ncores` on open none.
    #[inline(always)]
    fn advance_with(
        &mut self,
        step: usize,
        lo: usize,
        ncores: usize,
        symbol: impl Fn(usize) -> u8,
        counts: [usize; 3],
        class: impl Fn(usize, usize) -> usize,
    ) {
        self.changed.clear();
        self.columns
            .prepare(step, symbol, counts, &mut self.changes);
        // Cores that can lose pairs at this step: lo ..= top.
        let top = step.min(ncores).wrapping_sub(1);
        if step > 0 && lo <= top {
            self.take_splits(step, lo, top, class);
        }
        let totals = self.columns.totals();
        self.columns.commit();
        if step < ncores {
            self.open(totals);
        }
    }

    /// Every split of the cores `lo ..= top` at `step`, taken from their
    /// states; the cores that changed listed once each.
    #[inline(always)]
    fn take_splits(
        &mut self,
        step: usize,
        lo: usize,
        top: usize,
        class: impl Fn(usize, usize) -> usize,
    ) {
        let Engine {
            columns,
            changes,
            states,
            splits,
            changed,
            stamp,
            ..
        } = self;
        let (a, d, pre) = (&columns.pbwt.a, &columns.pbwt.d, columns.prefix());
        let mark = step as u32 + 1;
        // Forced inline: left to LLVM, this closure became a call per
        // split (one thread +2-5% cycles, 2026-11-20).
        walk::for_each_split(
            d,
            d.len(),
            changes,
            lo,
            top,
            #[inline(always)]
            |c, left, right| {
                R::take(
                    &mut states[c],
                    || class(c, a[left] as usize),
                    left,
                    right,
                    &pre,
                );
                if stamp[c] != mark {
                    stamp[c] = mark;
                    changed.push(c as u32);
                }
                if counters::ENABLED {
                    splits[c] += 1;
                }
            },
        );
    }

    /// A new core with the counts `totals` of its own column.
    fn open(&mut self, totals: Totals) {
        self.states.push(R::state(totals));
        if counters::ENABLED {
            self.splits.push(0);
        }
        self.stamp.push(0);
    }

    /// The splits applied to core `c` at the last step (counters only).
    #[inline(always)]
    fn visited(&mut self, c: usize) -> u64 {
        if counters::ENABLED {
            std::mem::take(&mut self.splits[c]) as u64
        } else {
            0
        }
    }
}

impl<R: Rule> LazyEngine for Engine<R> {
    type Sums = R::Sums;

    fn for_panel(p: &Panel) -> Engine<R> {
        Engine::with(Columns::new(p))
    }

    #[inline(always)]
    fn advance(&mut self, p: &Panel, order: &[usize], step: usize, lo: usize, ncores: usize) {
        let site = order[step];
        let row = p.row(site);
        self.advance_with(
            step,
            lo,
            ncores,
            |s| R::Alphabet::symbol(row, s),
            R::Alphabet::counts(p, site),
            |c, s| R::class(p, order[c], s),
        );
    }

    /// Core steps whose state changed at the last `advance`, each once, in
    /// no particular order. A core's EHH changes only at these steps.
    #[inline(always)]
    fn changed(&self) -> &[u32] {
        &self.changed
    }

    /// What the integrators read of the core of step `c`, and the splits
    /// applied to it at the last step (counted only in a counters build).
    #[inline(always)]
    fn sums(&mut self, c: usize) -> (R::Sums, u64) {
        let visited = self.visited(c);
        let d = &self.columns.pbwt.d;
        (R::read_state(&mut self.states[c], c, d), visited)
    }

    fn drive_team<M: Members<Engine = Self, Pairs = Self::Sums>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
        k: usize,
    ) {
        crate::team::drive_team::<R, M>(p, order, ncores, members, k)
    }
}

/// One thread's PBWT pass over alphabet `A`: the column, and over the
/// previous order (kept until `commit`) the prefix counts the splits read
/// (`Prefix`, `seqs + 1` each, empty where the alphabet keeps none) and the
/// count of each symbol.
pub struct Columns<A: Alphabet> {
    alphabet: A,
    pbwt: Pbwt,
    ones: Vec<u32>,
    twos: Vec<u32>,
    first: Vec<u32>,
    first_ones: Vec<u32>,
    first_twos: Vec<u32>,
    counts: [usize; 3],
}

impl<A: Alphabet> Columns<A> {
    /// The columns before step 0 for the sequences of `p`.
    pub fn new(p: &Panel) -> Columns<A> {
        Columns::sized(A::of(p), A::seqs(p))
    }

    /// For `n` sequences of alphabet `alphabet`.
    fn sized(alphabet: A, n: usize) -> Columns<A> {
        let counts = |kept: bool| vec![0u32; if kept { n + 1 } else { 0 }];
        Columns {
            alphabet,
            pbwt: Pbwt::new(n),
            ones: counts(true),
            twos: counts(A::SYMBOLS == 3),
            first: counts(A::FIRST),
            first_ones: counts(A::FIRST),
            first_twos: counts(A::FIRST_TWOS),
            counts: [0; 3],
        }
    }

    /// Partition into the new order for step `step`, where sequence `s` has
    /// symbol `symbol(s)` and `counts[v]` have symbol v; record `changes`.
    #[inline(always)]
    fn prepare(
        &mut self,
        step: usize,
        symbol: impl Fn(usize) -> u8,
        counts: [usize; 3],
        changes: &mut Vec<u32>,
    ) {
        self.counts = counts;
        let Columns {
            alphabet,
            pbwt,
            ones,
            twos,
            first,
            first_ones,
            first_twos,
            ..
        } = self;
        // Positions 1..=n: entry 0 stays 0.
        let pre = PrefixOut {
            ones: tail(ones),
            twos: tail(twos),
            first: tail(first),
            first_ones: tail(first_ones),
            first_twos: tail(first_twos),
        };
        pbwt.prepare_in(*alphabet, step, symbol, counts, pre, changes);
    }

    /// The prefix counts of the step being prepared.
    #[inline(always)]
    fn prefix(&self) -> Prefix<'_> {
        Prefix {
            ones: &self.ones,
            twos: &self.twos,
            first: &self.first,
            first_ones: &self.first_ones,
            first_twos: &self.first_twos,
        }
    }

    /// The column's counts (after `prepare`).
    fn totals(&self) -> Totals {
        let n = self.pbwt.a.len();
        let last = |v: &Vec<u32>| v.last().map_or(0, |&x| x as usize);
        Totals {
            n,
            ones: self.counts[1],
            twos: self.counts[2],
            first: last(&self.first),
            first_ones: last(&self.first_ones),
            first_twos: last(&self.first_twos),
        }
    }

    /// The new column replaces the previous one.
    fn commit(&mut self) {
        self.pbwt.commit();
    }
}

/// `v` without its first entry (none if it is empty).
fn tail(v: &mut [u32]) -> &mut [u32] {
    v.split_first_mut().map_or(&mut [], |(_, rest)| rest)
}

/// A core's pair sums on a team, as atomics: each thread subtracts its
/// gathered splits once per step (`Split::flush`), in any order.
pub struct AtomicSums<const N: usize>([AtomicU64; N]);

impl<const N: usize> AtomicSums<N> {
    pub fn new() -> AtomicSums<N> {
        AtomicSums(std::array::from_fn(|_| AtomicU64::new(0)))
    }

    pub fn store(&self, sums: [u64; N]) {
        for (x, v) in self.0.iter().zip(sums) {
            x.store(v, Ordering::Relaxed);
        }
    }

    pub fn subtract(&self, lost: [u64; N]) {
        for (x, v) in self.0.iter().zip(lost) {
            if v > 0 {
                x.fetch_sub(v, Ordering::Relaxed);
            }
        }
    }

    pub fn load(&self) -> [u64; N] {
        self.0.each_ref().map(|x| x.load(Ordering::Relaxed))
    }
}

impl<const N: usize> Default for AtomicSums<N> {
    fn default() -> Self {
        AtomicSums::new()
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use crate::panel::Panel;

    /// The test columns `x` (site-major alleles) as a panel, one site per
    /// column, and the order of a rightward scan over all of them.
    pub(crate) fn panel_of(x: &[Vec<u8>]) -> (Panel, Vec<usize>) {
        let rows: Vec<&[u8]> = x.iter().map(|c| c.as_slice()).collect();
        let p = crate::testutil::panel(&rows);
        assert_eq!(p.nsites(), x.len(), "the parser kept every column");
        (p, (0..x.len()).collect())
    }
}
