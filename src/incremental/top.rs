//! iHH12: pairs over all haplotypes, and each core's largest families.

use super::{Areas, Core, GroupRule, Rule, one_class};
use crate::families::choose2;
use crate::panel::Panel;
use crate::scan::{Members, drive_by_width};
use crate::team::{Prefix, Split, Totals};
use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicBool, Ordering};

/// The pairs that agree over all of a core's haplotypes, and the sizes of
/// its two largest families (for iHH12, whose EHH12 joins them). Each split
/// of a family of n into z and o takes z x o pairs and updates the core's
/// `Top`.
pub struct LargestFamilies;

impl Rule for LargestFamilies {
    /// The pairs that agree, and the largest families.
    type State = (u64, Top);

    fn state(t: Totals) -> (u64, Top) {
        let (n1, n0) = (t.ones as u32, (t.n - t.ones) as u32);
        (choose2(n0 as u64) + choose2(n1 as u64), Top::new(n0, n1))
    }

    #[inline(always)]
    fn apply(state: &mut (u64, Top), _class: usize, (n, z, o): (u32, u32, u32)) {
        state.0 -= z as u64 * o as u64;
        state.1.split(n, z, o);
    }

    /// A stale core is recounted from the column first.
    #[inline(always)]
    fn read_state(state: &mut (u64, Top), c: usize, d: &[u32]) -> PairsTop {
        if state.1.stale() {
            state.1 = Top::recount(family_sizes(d, c));
        }
        PairsTop {
            pairs: state.0,
            top: state.1.top(),
        }
    }

    type Sum = [u128; 0];
    type Terms = ();
    const ZERO: [u128; 0] = [0; 0];
    fn open_sum(_state: &Self::State, _x: u128) -> [u128; 0] {
        []
    }
    fn terms(_lost: Self::Lost, _twice_mid: u128) {}
    fn add(_sum: &mut [u128; 0], _class: usize, _terms: ()) {}
    type Until = [u64; 0];
    const NEVER: [u64; 0] = [];
    fn below(_state: &Self::State, _until: &[u64; 0], _class: usize) -> bool {
        false
    }
    fn follow<A: Areas<Self>>(_core: &mut Core<Self, A>, _sums: Self::Sums, _at: A::At) -> bool {
        false
    }

    one_class!();

    /// Over groups of haplotypes where the panel is wide enough.
    fn drive_alone<M: Members<Rule = LargestFamilies>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        drive_by_width(p, order, ncores, members)
    }
}

impl GroupRule for LargestFamilies {
    #[inline(always)]
    fn lost_of([z, o]: [u32; 2], _first: [u32; 2]) -> (u32, u32, u32) {
        (z + o, z, o)
    }

    #[inline(always)]
    fn read_groups(
        state: &mut (u64, Top),
        c: usize,
        d: &[u32],
        weight: impl Fn(usize) -> u32,
    ) -> PairsTop {
        if state.1.stale() {
            state.1 = Top::recount_groups(c, d, weight);
        }
        PairsTop {
            pairs: state.0,
            top: state.1.top(),
        }
    }
}

/// On a team, a core's state sits behind its lock (`TopCore`), and a stale
/// core is recounted by the whole team (`pass`).
impl Split for LargestFamilies {
    type Sums = PairsTop;
    type Core = TopCore;
    type Local = ();
    type Part = TopPart;
    type Alphabet = crate::pbwt::Haplotypes;
    type Lost = (u32, u32, u32);

    /// The family's size, and the sizes of its parts with the new allele 0
    /// and 1.
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> (u32, u32, u32) {
        let o = pre.ones[right] - pre.ones[left];
        let n = (right - left) as u32;
        (n, n - o, o)
    }

    fn needs_pass(core: &TopCore) -> bool {
        // SAFETY: between steps (see `TopCore`).
        unsafe { (*core.cell.get()).1.stale() }
    }

    fn pass(c: usize, d: &[u32], lo: usize, hi: usize) -> TopPart {
        let boundary = |i: &usize| d[*i] as usize > c;
        let from = lo.max(1);
        let Some(first) = (from..hi).find(boundary) else {
            return TopPart::default();
        };
        let last = (first..hi).rev().find(boundary).unwrap();
        let mut start = first;
        let inner = (first + 1..=last).filter(boundary).map(move |i| {
            let n = (i - start) as u32;
            start = i;
            n
        });
        TopPart {
            has: true,
            first: first as u32,
            last: last as u32,
            top: Top::recount(inner),
        }
    }

    fn finish_pass(core: &TopCore, n: usize, parts: &[TopPart]) {
        // SAFETY: between steps (see `TopCore`).
        unsafe { (*core.cell.get()).1 = merge_parts(n, parts) };
    }

    fn core() -> TopCore {
        TopCore {
            lock: AtomicBool::new(false),
            cell: UnsafeCell::new((0, Top::new(0, 0))),
        }
    }

    fn open(core: &TopCore, t: Totals) {
        // SAFETY: between steps (see `TopCore`).
        unsafe { *core.cell.get() = LargestFamilies::state(t) };
    }

    #[inline(always)]
    fn split(core: &TopCore, _local: &mut (), class: usize, lost: (u32, u32, u32)) {
        while core
            .lock
            .compare_exchange_weak(false, true, Ordering::Acquire, Ordering::Relaxed)
            .is_err()
        {
            std::hint::spin_loop();
        }
        // SAFETY: the lock is held.
        LargestFamilies::apply(unsafe { &mut *core.cell.get() }, class, lost);
        core.lock.store(false, Ordering::Release);
    }

    fn flush(_core: &TopCore, _local: ()) {}

    fn read(core: &TopCore, c: usize, d: &[u32]) -> PairsTop {
        // SAFETY: between steps (see `TopCore`).
        LargestFamilies::read_state(unsafe { &mut *core.cell.get() }, c, d)
    }
}

/// What `LargestFamilies` gives a core: its pairs that agree, over all its
/// families, and its two largest families' sizes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PairsTop {
    pub pairs: u64,
    pub top: [u32; 2],
}

/// How many of a core's largest families `Top` holds.
const HELD: usize = 8;

/// What a core knows of its family sizes, for the two largest: `HELD` sizes,
/// descending (0 where there are fewer), and `bound`, which no family
/// outside them exceeds. Sizes only shrink, so a split of a family below the
/// bound cannot change the two largest and is passed over with one
/// comparison. Families of one size are interchangeable: a split of a family
/// of the bound's size may be of one that is not held, and then its parts
/// are not either. So the sizes held from the bound up are exact, those
/// below it may be out of date, and the two largest are known while the
/// second one held is not below the bound; else the core is stale until
/// `recount` reads its families off the PBWT column.
#[derive(Clone, Copy, Debug, Default)]
pub struct Top {
    size: [u32; HELD],
    bound: u32,
}

impl Top {
    /// The families of a new core: its two alleles' haplotypes.
    fn new(n0: u32, n1: u32) -> Top {
        let mut size = [0; HELD];
        (size[0], size[1]) = (n0.max(n1), n0.min(n1));
        Top { size, bound: 0 }
    }

    /// A family of `n` split into `z` and `o` (z + o = n, both positive).
    #[inline(always)]
    fn split(&mut self, n: u32, z: u32, o: u32) {
        if n < self.bound {
            return;
        }
        self.replace(n, z.max(o), z.min(o));
    }

    /// The family of `n`, not below the bound, became `large` and `small`.
    /// The larger part takes its place and moves down past the sizes above
    /// it; the smaller one is held if it exceeds the bound.
    #[inline(always)]
    fn replace(&mut self, n: u32, large: u32, small: u32) {
        let size = &mut self.size;
        let mut i = 0;
        while size[i] > n {
            i += 1;
            if i == HELD {
                return;
            }
        }
        if size[i] != n {
            return;
        }
        while i + 1 < HELD && size[i + 1] > large {
            size[i] = size[i + 1];
            i += 1;
        }
        size[i] = large;
        if small > self.bound {
            self.hold(small);
        }
    }

    /// Hold `x`, above the bound, in place of the smallest size held, or
    /// not if it is no larger; the one left out is the bound if it exceeds
    /// it.
    #[inline(always)]
    fn hold(&mut self, x: u32) {
        let size = &mut self.size;
        let last = size[HELD - 1];
        self.bound = self.bound.max(last.min(x));
        if x <= last {
            return;
        }
        let mut i = HELD - 1;
        while i > 0 && size[i - 1] < x {
            size[i] = size[i - 1];
            i -= 1;
        }
        size[i] = x;
    }

    /// Whether the two largest are not known (see `Top`).
    #[inline(always)]
    fn stale(&self) -> bool {
        self.size[1] < self.bound
    }

    /// The two largest sizes (0 where there are fewer families).
    #[inline(always)]
    fn top(&self) -> [u32; 2] {
        [self.size[0], self.size[1]]
    }

    /// `recount` of core `c` from groups of haplotypes in order.
    #[inline(never)]
    fn recount_groups(c: usize, d: &[u32], weight: impl Fn(usize) -> u32) -> Top {
        let mut t = Top::default();
        let mut size = 0;
        for i in 0..=d.len() {
            if i == d.len() || d[i] as usize > c {
                if size > t.bound {
                    t.hold(size);
                }
                size = 0;
            }
            if i < d.len() {
                size += weight(i);
            }
        }
        t
    }

    /// Know the families again, from their sizes: the largest `HELD`, and
    /// the size of the next one as the bound.
    fn recount(sizes: impl Iterator<Item = u32>) -> Top {
        let mut t = Top::default();
        for n in sizes {
            if n > t.bound {
                t.hold(n);
            }
        }
        t
    }
}

/// The family sizes of core `c` in the column with divergence `d`: runs of
/// the prefix order that no boundary with d > c breaks.
fn family_sizes(d: &[u32], c: usize) -> impl Iterator<Item = u32> + '_ {
    let m = d.len();
    let mut start = 0;
    (1..=m)
        .filter(move |&i| i == m || d[i] as usize > c)
        .map(move |i| {
            let n = (i - start) as u32;
            start = i;
            n
        })
}

/// A core of `LargestFamilies` on a team: its pairs and largest families,
/// behind a lock, as `Top` is not a sum. Within a step every split of a
/// core is of a different family, each as it was before the step, so they
/// can be applied in any order: `Top` stays exact or marks itself stale, and
/// `read` recounts a stale core, so the sums equal the one-thread engine's.
pub struct TopCore {
    lock: AtomicBool,
    cell: UnsafeCell<(u64, Top)>,
}

// SAFETY: `cell` is touched only while holding `lock` (`split`), or by the
// team's leader between steps, when no split runs (`open`, `read`).
unsafe impl Sync for TopCore {}

/// One team member's part of recounting a core's families (`Split::pass`):
/// its block's first and last family boundary (`has`: any), and the
/// families wholly inside the block, as `Top::recount` keeps them.
#[derive(Clone, Copy, Debug, Default)]
pub struct TopPart {
    has: bool,
    first: u32,
    last: u32,
    top: Top,
}

/// `Top::recount` of a whole column from its blocks' parts, in order, for a
/// column of `n`. The families crossing block edges are joined from the
/// boundaries; the rest come from each block's `Top`, and no family it does
/// not hold exceeds its bound. A block's bound above 0 is the size of its
/// family after the `HELD` largest, so it never exceeds the column's.
fn merge_parts(n: usize, parts: &[TopPart]) -> Top {
    let mut t = Top::default();
    let mut prev = 0usize;
    let mut add = |x: u32| {
        if x > t.bound {
            t.hold(x);
        }
    };
    let mut bound = 0;
    for p in parts {
        if p.has {
            add((p.first as usize - prev) as u32);
            prev = p.last as usize;
        }
        p.top.size.iter().for_each(|&x| add(x));
        bound = bound.max(p.top.bound);
    }
    add((n - prev) as u32);
    t.bound = t.bound.max(bound);
    t
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::LazyEngine;
    use crate::incremental::IncrementalTop;
    use crate::testutil::columns;

    #[test]
    fn split_recount_equals_whole_recount() {
        // Columns of families with few distinct sizes (ties at the floor),
        // cut into blocks of every shape, empty ones included.
        let mut rng = crate::testutil::Rng(11);
        for trial in 0..400 {
            let n = 1 + (rng.next() % 300) as usize;
            let c = 50usize;
            let d: Vec<u32> = (0..n)
                .map(|_| {
                    if rng.next().is_multiple_of(1 + trial % 9) {
                        60
                    } else {
                        (rng.next() % 50) as u32
                    }
                })
                .collect();
            let want = Top::recount(family_sizes(&d, c));
            for k in [1, 2, 3, 7, 16] {
                let mut cuts: Vec<usize> = (0..k - 1)
                    .map(|_| (rng.next() as usize) % (n + 1))
                    .collect();
                cuts.push(0);
                cuts.push(n);
                cuts.sort_unstable();
                let parts: Vec<TopPart> = cuts
                    .windows(2)
                    .map(|w| <LargestFamilies as Split>::pass(c, &d, w[0], w[1]))
                    .collect();
                let got = merge_parts(n, &parts);
                assert_eq!(
                    (got.size, got.bound, got.stale()),
                    (want.size, want.bound, false),
                    "trial {trial}, n {n}, cuts {cuts:?}"
                );
            }
        }
    }

    /// Every family size from core `c` through step `k`, largest first.
    fn brute_sizes(x: &[Vec<u8>], c: usize, k: usize) -> Vec<u32> {
        let mut groups: std::collections::HashMap<Vec<u8>, u32> = Default::default();
        for h in 0..x[0].len() {
            let key: Vec<u8> = x[c..=k].iter().map(|col| col[h]).collect();
            *groups.entry(key).or_default() += 1;
        }
        let mut sizes: Vec<u32> = groups.into_values().collect();
        sizes.sort_unstable_by(|a, b| b.cmp(a));
        sizes
    }

    /// Pooled pairs and the two largest families, by definition.
    fn brute_top(x: &[Vec<u8>], c: usize, k: usize) -> PairsTop {
        let m = x[0].len();
        let mut groups: std::collections::HashMap<Vec<u8>, u32> = Default::default();
        for h in 0..m {
            let key: Vec<u8> = x[c..=k].iter().map(|col| col[h]).collect();
            *groups.entry(key).or_default() += 1;
        }
        let mut sizes: Vec<u32> = groups.into_values().collect();
        sizes.sort_unstable_by(|a, b| b.cmp(a));
        sizes.resize(sizes.len().max(2), 0);
        PairsTop {
            pairs: sizes.iter().map(|&n| choose2(n as u64)).sum(),
            top: [sizes[0], sizes[1]],
        }
    }

    #[test]
    fn largest_families_equal_brute_force() {
        for (seed, m) in [(1, 2), (2, 6), (3, 40), (4, 70), (5, 130)] {
            let x = columns(seed, m, 40);
            let (p, order) = crate::incremental::tests::panel_of(&x);
            for (ncores, lag) in [(40, 40), (40, 6), (15, 40)] {
                let mut e = IncrementalTop::for_panel(&p);
                for k in 0..x.len() {
                    let lo = k.saturating_sub(lag);
                    e.advance(&p, &order, k, lo, ncores);
                    for c in lo..(k + 1).min(ncores) {
                        assert_eq!(
                            e.sums(c).0,
                            brute_top(&x, c, k),
                            "m {m}, step {k}, core {c}"
                        );
                        let mut got: Vec<u32> =
                            family_sizes(e.columns.pbwt.divergences(), c).collect();
                        got.sort_unstable_by(|a, b| b.cmp(a));
                        assert_eq!(got, brute_sizes(&x, c, k), "m {m}, step {k}, core {c}");
                        let recounted =
                            Top::recount(family_sizes(e.columns.pbwt.divergences(), c)).top();
                        assert_eq!(recounted, brute_top(&x, c, k).top, "recount, core {c}");
                    }
                }
            }
        }
    }

    #[test]
    fn top_follows_any_sequence_of_splits() {
        // Families split at random, as the engine reports them; recounted
        // from the true sizes when stale, as `sums` does from the column.
        let mut rng = crate::testutil::Rng(7);
        let (mut recounts, mut evictions) = (0, 0);
        for m in [2u32, 3, 7, 20, 64, 200, 1000] {
            for _ in 0..50 {
                let n1 = (rng.next() % (m as u64 + 1)) as u32;
                let mut sizes: Vec<u32> = [m - n1, n1].into_iter().filter(|&n| n > 0).collect();
                let mut t = Top::new(m - n1, n1);
                loop {
                    if t.stale() {
                        t = Top::recount(sizes.iter().copied());
                        recounts += 1;
                    }
                    let mut want = sizes.clone();
                    want.sort_unstable_by(|a, b| b.cmp(a));
                    want.resize(want.len().max(2), 0);
                    assert_eq!(t.top(), [want[0], want[1]], "m {m}, sizes {sizes:?}, {t:?}");
                    let big: Vec<usize> = (0..sizes.len()).filter(|&i| sizes[i] > 1).collect();
                    if big.is_empty() {
                        break;
                    }
                    // Mostly the largest families split, as mutations hit
                    // haplotypes; sometimes any.
                    let i = if rng.next().is_multiple_of(2) {
                        *big.iter().max_by_key(|&&i| sizes[i]).unwrap()
                    } else {
                        big[(rng.next() % big.len() as u64) as usize]
                    };
                    let n = sizes[i];
                    let z = 1 + (rng.next() % (n as u64 - 1)) as u32;
                    sizes[i] = z;
                    sizes.push(n - z);
                    let bound = t.bound;
                    t.split(n, z, n - z);
                    evictions += (t.bound > bound) as usize;
                }
            }
        }
        assert!(
            recounts > 100 && evictions > 100,
            "{recounts} recounts, {evictions} evictions"
        );
    }
}
