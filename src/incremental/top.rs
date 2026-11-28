//! iHH12: pairs over all haplotypes, and each core's largest families.

use super::Rule;
use crate::families::choose2;
use crate::team::{Prefix, Split, Totals};
use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicBool, Ordering};

/// The pairs that agree over all of a core's haplotypes, and the sizes of
/// its two largest families (for iHH12, whose EHH12 joins them). Each split
/// of a family of n into z and o takes z x o pairs and updates the core's
/// `Top`.
pub struct LargestFamilies;

impl LargestFamilies {
    /// A split of `[left, right)`: its size, and the sizes of its parts
    /// with the new allele 0 and 1.
    #[inline(always)]
    fn parts(left: usize, right: usize, pre: &Prefix) -> (u32, u32, u32) {
        let o = pre.ones[right] - pre.ones[left];
        let n = (right - left) as u32;
        (n, n - o, o)
    }
}

impl Rule for LargestFamilies {
    /// The pairs that agree, and the largest families.
    type State = (u64, Top);

    fn state(t: Totals) -> (u64, Top) {
        let (n1, n0) = (t.ones as u32, (t.n - t.ones) as u32);
        (choose2(n0 as u64) + choose2(n1 as u64), Top::new(n0, n1))
    }

    #[inline(always)]
    fn take(
        state: &mut (u64, Top),
        _class: impl FnOnce() -> usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    ) {
        let (n, z, o) = LargestFamilies::parts(left, right, pre);
        state.0 -= z as u64 * o as u64;
        state.1.split(n, z, o);
    }

    /// A stale core is recounted from the column first.
    #[inline(always)]
    fn read_state(state: &mut (u64, Top), c: usize, d: &[u32]) -> PairsTop {
        if state.1.stale {
            state.1 = Top::recount(family_sizes(d, c));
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

    fn needs_pass(core: &TopCore) -> bool {
        // SAFETY: between steps (see `TopCore`).
        unsafe { (*core.cell.get()).1.stale }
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
    fn split(
        core: &TopCore,
        _local: &mut (),
        class: usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    ) {
        while core
            .lock
            .compare_exchange_weak(false, true, Ordering::Acquire, Ordering::Relaxed)
            .is_err()
        {
            std::hint::spin_loop();
        }
        // SAFETY: the lock is held.
        LargestFamilies::take(unsafe { &mut *core.cell.get() }, || class, left, right, pre);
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

/// How many of a core's largest families `Top` keeps exactly.
const TRACKED: usize = 6;

/// What a core knows of its family sizes, for the two largest: the sizes of
/// its largest families above `floor` (descending, at most `TRACKED`), how
/// many families are exactly `floor`, and that every other one is smaller.
/// Sizes only shrink, so a split of a family below the floor cannot change
/// the two largest and is passed over with one comparison; a split of a
/// tracked family touches a few entries. When fewer than two families are
/// known (a floor above 0 and fewer than two at or above it), the core is
/// stale until `recount` reads its families off the PBWT column. Exact, in
/// a fixed few bytes per core.
#[derive(Clone, Copy, Debug, Default)]
pub struct Top {
    size: [u32; TRACKED],
    len: u8,
    stale: bool,
    floor: u32,
    at_floor: u32,
}

impl Top {
    /// The families of a new core: its two alleles' haplotypes.
    fn new(n0: u32, n1: u32) -> Top {
        let mut t = Top {
            size: [0; TRACKED],
            len: 0,
            stale: false,
            floor: 0,
            at_floor: 0,
        };
        for n in [n0.max(n1), n0.min(n1)] {
            if n > 0 {
                t.size[t.len as usize] = n;
                t.len += 1;
            }
        }
        t
    }

    /// A family of `n` split into `z` and `o` (z + o = n, both positive).
    #[inline(always)]
    fn split(&mut self, n: u32, z: u32, o: u32) {
        if n < self.floor || self.stale {
            return;
        }
        self.remove(n);
        self.add(z);
        self.add(o);
        if self.floor > 0 && self.len as u32 + self.at_floor < 2 {
            self.stale = true;
        }
    }

    #[inline]
    fn remove(&mut self, n: u32) {
        if n == self.floor {
            self.at_floor -= 1;
            return;
        }
        let len = self.len as usize;
        let i = self.size[..len]
            .iter()
            .position(|&x| x == n)
            .expect("a split family above the floor is tracked");
        self.size.copy_within(i + 1..len, i);
        self.len -= 1;
    }

    /// A family of `x`: passed over below the floor, counted at it, held
    /// above it. The checks are inlined into every split; the insertion is
    /// one call (left to LLVM, a heuristic flip outlined the checks too:
    /// iHH12 one thread +5% cycles, 2026-11-20).
    #[inline(always)]
    fn add(&mut self, x: u32) {
        if x < self.floor {
            return;
        }
        if x == self.floor {
            self.at_floor += 1;
            return;
        }
        self.hold(x);
    }

    /// `add` of a family above the floor.
    #[inline(never)]
    fn hold(&mut self, x: u32) {
        let len = self.len as usize;
        let i = self.size[..len].iter().position(|&y| y < x).unwrap_or(len);
        if len < TRACKED {
            self.size.copy_within(i..len, i + 1);
            self.size[i] = x;
            self.len += 1;
            return;
        }
        // Full: the smallest size held (x among them) becomes the floor, and
        // every family of it is counted there instead.
        let smallest = self.size[TRACKED - 1].min(x);
        if x > smallest {
            self.size.copy_within(i..TRACKED - 1, i + 1);
            self.size[i] = x;
        }
        let keep = self
            .size
            .iter()
            .position(|&y| y == smallest)
            .unwrap_or(TRACKED);
        // One family of the floor's size is no longer held: `x` itself, or
        // the entry `x` pushed out.
        self.at_floor = (TRACKED - keep) as u32 + 1;
        self.len = keep as u8;
        self.floor = smallest;
    }

    /// The two largest sizes (0 where there are fewer families).
    #[inline]
    fn top(&self) -> [u32; 2] {
        let len = self.len as usize;
        let below = if self.at_floor > 0 { self.floor } else { 0 };
        match len {
            0 => [below, if self.at_floor > 1 { self.floor } else { 0 }],
            1 => [self.size[0], below],
            _ => [self.size[0], self.size[1]],
        }
    }

    /// Know the families again, from their sizes: the largest `TRACKED`
    /// above the size of the next one, which is the floor.
    fn recount(sizes: impl Iterator<Item = u32> + Clone) -> Top {
        // The TRACKED + 1 largest, descending.
        let mut best = [0u32; TRACKED + 1];
        for n in sizes.clone() {
            if n > best[TRACKED] {
                let i = best.iter().position(|&y| y < n).unwrap();
                best.copy_within(i..TRACKED, i + 1);
                best[i] = n;
            }
        }
        let floor = best[TRACKED];
        let len = best.iter().position(|&y| y <= floor).unwrap_or(TRACKED);
        let at_floor = if floor > 0 {
            sizes.filter(|&n| n == floor).count() as u32
        } else {
            0
        };
        let mut size = [0; TRACKED];
        size[..len].copy_from_slice(&best[..len]);
        Top {
            size,
            len: len as u8,
            stale: false,
            floor,
            at_floor,
        }
    }
}

/// The family sizes of core `c` in the column with divergence `d`: runs of
/// the prefix order that no boundary with d > c breaks.
fn family_sizes(d: &[u32], c: usize) -> impl Iterator<Item = u32> + Clone + '_ {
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
/// boundaries; the rest come from each block's `Top`, which holds every
/// family above its floor and counts those at it. A block's floor never
/// exceeds the column's (a block floor above 0 means `TRACKED + 1` families
/// at or above it), so these give the column's largest families and the
/// count at its floor exactly.
fn merge_parts(n: usize, parts: &[TopPart]) -> Top {
    let mut cand: Vec<(u32, u32)> = Vec::with_capacity(parts.len() * (TRACKED + 2) + 1);
    let mut prev = 0usize;
    for p in parts {
        if p.has {
            cand.push(((p.first as usize - prev) as u32, 1));
            prev = p.last as usize;
        }
        let t = &p.top;
        cand.extend(t.size[..t.len as usize].iter().map(|&x| (x, 1)));
        if t.at_floor > 0 {
            cand.push((t.floor, t.at_floor));
        }
    }
    cand.push(((n - prev) as u32, 1));
    cand.sort_unstable_by_key(|x| std::cmp::Reverse(x.0));
    let mut floor = 0;
    let mut seen = 0usize;
    for &(v, k) in &cand {
        seen += k as usize;
        if seen > TRACKED {
            floor = v;
            break;
        }
    }
    let mut size = [0; TRACKED];
    let mut len = 0;
    for &(v, k) in cand.iter().filter(|x| x.0 > floor) {
        for _ in 0..k {
            size[len] = v;
            len += 1;
        }
    }
    let at_floor = if floor > 0 {
        cand.iter().filter(|x| x.0 == floor).map(|x| x.1).sum()
    } else {
        0
    };
    Top {
        size,
        len: len as u8,
        stale: false,
        floor,
        at_floor,
    }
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
                    (got.size, got.len, got.floor, got.at_floor, got.stale),
                    (want.size, want.len, want.floor, want.at_floor, want.stale),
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
                        let mut got: Vec<u32> = family_sizes(&e.columns.pbwt.d, c).collect();
                        got.sort_unstable_by(|a, b| b.cmp(a));
                        assert_eq!(got, brute_sizes(&x, c, k), "m {m}, step {k}, core {c}");
                        let recounted = Top::recount(family_sizes(&e.columns.pbwt.d, c)).top();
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
                    if t.stale {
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
                    let floor = t.floor;
                    t.split(n, z, n - z);
                    evictions += (t.floor > floor) as usize;
                }
            }
        }
        assert!(
            recounts > 100 && evictions > 100,
            "{recounts} recounts, {evictions} evictions"
        );
    }
}
