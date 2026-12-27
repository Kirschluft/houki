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
//! split of a live core: a core its statistics are done with is retired and
//! takes no more. A family's ends and its loss are found once for the run
//! of cores that share it (`walk::for_each_segment`). A core sees at most m - 2 splits over its whole extension (it starts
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
//!
//! On wide panels `Alleles` has an equal that is not an `Engine`: `Grouped`
//! runs the same step over groups of haplotypes in place of haplotypes.

mod alleles;
pub(crate) mod cores;
mod geno;
mod geno_pops;
mod grouped;
mod pops;
mod top;
mod walk;

pub use alleles::Alleles;
pub use geno::Genotypes;
pub use geno_pops::GenotypePops;
pub(crate) use grouped::Grouped;
pub use grouped::{GroupedUse, Grouping};
pub use pops::Pops;
pub use top::{LargestFamilies, PairsTop};
pub(crate) use walk::{BIG, big_maxima, reach_left_big, reach_right_big};

use cores::{Changed, Live};

use crate::counters;
use crate::engine::LazyEngine;
use crate::panel::Panel;
#[cfg(test)]
use crate::pbwt::link;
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
    /// A family of the core splits, losing `lost` (`Split::lost`): take it
    /// from `state`. `class()` is the family's class (`Split::class`),
    /// computed only by the rules that call it.
    fn apply(state: &mut Self::State, class: impl FnOnce() -> usize, lost: Self::Lost);
    /// What an integrator reads of core `c`, with `d` the committed
    /// divergence column (iHH12 recounts a core from it).
    fn read_state(state: &mut Self::State, c: usize, d: &[u32]) -> Self::Sums;
    /// `LazyEngine::drive_alone` of `Engine<Self>`.
    fn drive_alone<M: Members<Engine = Engine<Self>, Pairs = Self::Sums>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        crate::scan::drive(p, order, ncores, members)
    }
}

/// The incremental engine of rule `R`: the PBWT columns, each core's state,
/// and which cores changed at the last step.
pub struct Engine<R: Rule> {
    columns: Columns<R::Alphabet>,
    /// Change boundaries of the current step, and their links.
    changes: Vec<u32>,
    links: Vec<u32>,
    /// Each core's state, by core step.
    states: Vec<R::State>,
    /// Splits applied to each core at the current step (counters only).
    splits: Vec<u32>,
    /// The cores not retired, which splits are applied to.
    live: Live,
    /// Cores whose state changed at the current step: as bits while the
    /// splits are taken, then listed once each.
    hit: Changed,
    changed: Vec<u32>,
    /// The core `PairEngine::descend_to` moved to (the eager scan).
    cur: usize,
}

impl<R: Rule> Engine<R> {
    fn with(columns: Columns<R::Alphabet>) -> Engine<R> {
        Engine {
            columns,
            changes: Vec::new(),
            links: Vec::new(),
            states: Vec::new(),
            splits: Vec::new(),
            live: Live::default(),
            hit: Changed::default(),
            changed: Vec::new(),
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
        self.columns
            .prepare(step, symbol, counts, &mut self.changes);
        self.columns.pbwt.list_links::<R::Alphabet>(
            step,
            &self.columns.ones[1..],
            &self.changes,
            &mut self.links,
        );
        self.finish(step, lo, ncores, class);
    }

    /// `advance_with`, once the column is prepared.
    #[inline(always)]
    fn finish(
        &mut self,
        step: usize,
        lo: usize,
        ncores: usize,
        class: impl Fn(usize, usize) -> usize,
    ) {
        self.changed.clear();
        // Cores that can lose pairs at this step: lo ..= top.
        let top = step.min(ncores).wrapping_sub(1);
        if step > 0 && lo <= top {
            self.take_splits(lo, top, class);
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
    fn take_splits(&mut self, lo: usize, top: usize, class: impl Fn(usize, usize) -> usize) {
        let Engine {
            columns,
            changes,
            links,
            states,
            splits,
            live,
            hit,
            changed,
            ..
        } = self;
        let (a, d, pre) = (
            columns.pbwt.order(),
            columns.pbwt.divergences(),
            columns.prefix(),
        );
        let mut links = links.iter();
        let live = live.words();
        // Forced inline: left to LLVM, these closures became a call per
        // split (one thread +2-5% cycles, 2026-11-20).
        walk::for_each_segment(
            d,
            d.len(),
            changes,
            live,
            lo,
            top,
            #[inline(always)]
            |_, _| links.next().map_or(0, |&l| l as usize),
            #[inline(always)]
            |left, right, from, to| {
                let lost = R::lost(left, right, &pre);
                let seq = a[left] as usize;
                cores::words(
                    |w| live[w],
                    from,
                    to,
                    #[inline(always)]
                    |w, mut bits| {
                        hit.add(w, bits);
                        while bits != 0 {
                            let c = w * 64 + bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            R::apply(&mut states[c], || class(c, seq), lost);
                            if counters::ENABLED {
                                splits[c] += 1;
                            }
                        }
                    },
                );
            },
        );
        hit.drain(lo, top, changed);
    }

    /// A new core with the counts `totals` of its own column.
    fn open(&mut self, totals: Totals) {
        let c = self.states.len();
        self.live.open(c);
        self.hit.open(c);
        self.states.push(R::state(totals));
        if counters::ENABLED {
            self.splits.push(0);
        }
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
        let counts = R::Alphabet::counts(p, site);
        self.columns
            .prepare_row(step, row, counts, &mut self.changes, &mut self.links);
        self.finish(step, lo, ncores, |c, s| R::class(p, order[c], s));
    }

    /// Core steps whose state changed at the last `advance`, each once, in
    /// no particular order. A core's EHH changes only at these steps.
    #[inline(always)]
    fn changed(&self) -> &[u32] {
        &self.changed
    }

    #[inline(always)]
    fn retire(&mut self, c: usize) {
        self.live.retire(c);
    }

    /// What the integrators read of the core of step `c`, and the splits
    /// applied to it at the last step (counted only in a counters build).
    #[inline(always)]
    fn sums(&mut self, c: usize) -> (R::Sums, u64) {
        debug_assert!(self.live.contains(c), "core {c} is retired");
        let visited = self.visited(c);
        let d = self.columns.pbwt.divergences();
        (R::read_state(&mut self.states[c], c, d), visited)
    }

    fn drive_alone<M: Members<Engine = Self, Pairs = Self::Sums>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        R::drive_alone(p, order, ncores, members)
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
        let (alphabet, pbwt, pre) = self.parts();
        pbwt.prepare_in(alphabet, step, symbol, counts, pre, changes);
    }

    /// `prepare` from a panel's row, with the boundaries' links.
    #[inline(always)]
    fn prepare_row(
        &mut self,
        step: usize,
        row: &[u64],
        counts: [usize; 3],
        changes: &mut Vec<u32>,
        links: &mut Vec<u32>,
    ) {
        self.counts = counts;
        let (alphabet, pbwt, pre) = self.parts();
        pbwt.prepare_row(alphabet, step, row, counts, pre, changes, links);
    }

    /// What a pass takes: of the prefix counts positions 1..=n, since
    /// entry 0 stays 0.
    #[inline(always)]
    fn parts(&mut self) -> (A, &mut Pbwt, PrefixOut<'_>) {
        let pre = PrefixOut {
            ones: tail(&mut self.ones),
            twos: tail(&mut self.twos),
            first: tail(&mut self.first),
            first_ones: tail(&mut self.first_ones),
            first_twos: tail(&mut self.first_twos),
        };
        (self.alphabet, &mut self.pbwt, pre)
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
        let n = self.pbwt.order().len();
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
    use super::*;
    use crate::testutil::{Rng, columns};
    use std::fmt::Debug;

    /// The test columns `x` (site-major alleles) as a panel, one site per
    /// column, and the order of a rightward scan over all of them.
    pub(crate) fn panel_of(x: &[Vec<u8>]) -> (Panel, Vec<usize>) {
        let rows: Vec<&[u8]> = x.iter().map(|c| c.as_slice()).collect();
        let p = crate::testutil::panel(&rows);
        assert_eq!(p.nsites(), x.len(), "the parser kept every column");
        (p, (0..x.len()).collect())
    }

    /// (sequences, sites, cores, how far `lo` trails): cores and windows
    /// that are not multiples of 64, windows that slide across words, and
    /// one of more than 4096 cores (a second summary word of `Changed`).
    const SHAPES: [(usize, usize, usize, usize); 8] = [
        (2, 80, 80, 80),
        (12, 200, 200, 7),
        (40, 300, 300, 300),
        (70, 300, 299, 90),
        (130, 200, 65, 200),
        (66, 200, 1, 3),
        (200, 400, 400, 129),
        (8, 4500, 4500, 4500),
    ];

    fn both_populations(x: &[Vec<u8>]) -> (Panel, Vec<usize>) {
        let (mut p, order) = panel_of(x);
        // Whole individuals, for the unphased rules.
        p.split = Some((x[0].len() / 4 * 2).max(2));
        (p, order)
    }

    /// Cores to retire before the next step: a few at random, and now and
    /// then a long run of them.
    fn retirements(rng: &mut Rng, live: &mut [bool], mut retire: impl FnMut(usize)) {
        let opened = live.len();
        if opened == 0 {
            return;
        }
        let from = rng.next() as usize % opened;
        let len = if rng.next().is_multiple_of(40) {
            150
        } else {
            (rng.next() % 3) as usize
        };
        for (c, on) in live.iter_mut().enumerate().skip(from).take(len) {
            if std::mem::take(on) {
                retire(c);
            }
        }
    }

    /// `for_each_segment` applies to the live cores what the per-core walk
    /// (`for_each_split`) does, in the same order: each core's split, its
    /// family's class and its loss.
    fn segments_equal_the_split_walk<R: Rule>() {
        for (seed, (m, nsites, ncores, lag)) in SHAPES.into_iter().enumerate() {
            let x = columns(seed as u64 + 20, m, nsites);
            let (p, order) = both_populations(&x);
            let mut col: Columns<R::Alphabet> = Columns::new(&p);
            let mut changes = Vec::new();
            let mut marks = Live::default();
            let mut live = Vec::new();
            let mut rng = Rng(seed as u64 + 1);
            for step in 0..nsites {
                let site = order[step];
                let row = p.row(site);
                let counts = R::Alphabet::counts(&p, site);
                col.prepare(step, |s| R::Alphabet::symbol(row, s), counts, &mut changes);
                let lo = step.saturating_sub(lag);
                let top = step.min(ncores).wrapping_sub(1);
                if step > 0 && lo <= top {
                    let (a, d, pre) = (col.pbwt.order(), col.pbwt.divergences(), col.prefix());
                    let next_d = col.pbwt.next_d();
                    let link =
                        |before, i| link::<R::Alphabet>(d, next_d, &pre.ones[1..], before, i);
                    let split = |c: usize, left: usize, right: usize| {
                        let class = R::class(&p, order[c], a[left] as usize);
                        (c, class, R::lost(left, right, &pre))
                    };
                    let mut want = Vec::new();
                    walk::for_each_split(d, d.len(), &changes, lo, top, link, |c, l, r| {
                        if live[c] {
                            want.push(split(c, l, r));
                        }
                    });
                    let mut got = Vec::new();
                    let (words, len) = (marks.words(), d.len());
                    walk::for_each_segment(
                        d,
                        len,
                        &changes,
                        words,
                        lo,
                        top,
                        link,
                        |l, r, c, to| {
                            cores::words(
                                |w| words[w],
                                c,
                                to,
                                |w, mut bits| {
                                    while bits != 0 {
                                        let c = w * 64 + bits.trailing_zeros() as usize;
                                        bits &= bits - 1;
                                        got.push(split(c, l, r));
                                    }
                                },
                            );
                        },
                    );
                    assert_eq!(got, want, "m {m}, step {step}, lo {lo}, ncores {ncores}");
                }
                col.commit();
                if step < ncores {
                    marks.open(step);
                    live.push(true);
                }
                retirements(&mut rng, &mut live, |c| marks.retire(c));
            }
        }
    }

    #[test]
    fn segment_walk_equals_split_walk() {
        segments_equal_the_split_walk::<Alleles>();
        segments_equal_the_split_walk::<Pops>();
        segments_equal_the_split_walk::<Genotypes>();
        segments_equal_the_split_walk::<GenotypePops>();
        segments_equal_the_split_walk::<LargestFamilies>();
    }

    /// Retiring cores changes nothing for the others: their sums, and which
    /// of them are listed as changed, equal those of an engine that retires
    /// none.
    fn retiring_leaves_the_live_cores<E: LazyEngine>()
    where
        E::Sums: PartialEq + Debug,
    {
        for (seed, (m, nsites, ncores, lag)) in SHAPES.into_iter().enumerate() {
            let x = columns(seed as u64 + 40, m, nsites);
            let (p, order) = both_populations(&x);
            let (mut all, mut some) = (E::for_panel(&p), E::for_panel(&p));
            let mut live = Vec::new();
            let mut rng = Rng(seed as u64 + 1);
            for step in 0..nsites {
                let lo = step.saturating_sub(lag);
                all.advance(&p, &order, step, lo, ncores);
                some.advance(&p, &order, step, lo, ncores);
                let sorted = |v: &mut Vec<u32>| v.sort_unstable();
                let mut want: Vec<u32> = all.changed().to_vec();
                want.retain(|&c| live[c as usize]);
                sorted(&mut want);
                let mut got = some.changed().to_vec();
                sorted(&mut got);
                assert_eq!(got, want, "m {m}, step {step}, lo {lo}");
                if step < ncores {
                    live.push(true);
                }
                // Every changed core, and now and then every live one.
                let whole = step % 61 == 0;
                for c in got
                    .iter()
                    .map(|&c| c as usize)
                    .chain((lo..live.len()).filter(|_| whole))
                {
                    if live[c] {
                        assert_eq!(
                            some.sums(c).0,
                            all.sums(c).0,
                            "m {m}, step {step}, core {c}"
                        );
                    }
                }
                retirements(&mut rng, &mut live, |c| some.retire(c));
            }
        }
    }

    #[test]
    fn retired_cores_leave_the_others_unchanged() {
        retiring_leaves_the_live_cores::<Incremental>();
        retiring_leaves_the_live_cores::<IncrementalPops>();
        retiring_leaves_the_live_cores::<IncrementalGeno>();
        retiring_leaves_the_live_cores::<IncrementalGenoPops>();
        retiring_leaves_the_live_cores::<IncrementalTop>();
    }
}
