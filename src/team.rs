//! The haplotype split: one direction's lazy scan on a team of `k` threads,
//! each owning a block of the PBWT order. Every incremental engine
//! (src/incremental/) runs on it through `Split`, its rules for a new core
//! and for one split; `scan::drive` stays the one-thread loop.
//!
//! Per step, between barriers:
//! 1. each thread looks up the new symbol (allele, or genotype over
//!    individuals) of its block's sequences (kept in `y`), counts each
//!    symbol, finds its change boundaries, and summarises the divergence
//!    carry: per symbol, the largest `d` after the block's last of it (the
//!    whole block's if it has none);
//! 2. from the blocks before it (O(k)), each thread knows where each symbol
//!    of its block goes and the carries entering it, and writes its part of
//!    the new column and of the prefix counts: Durbin's partition, split as
//!    a stable radix pass;
//! 3. each thread applies the splits of its change boundaries
//!    (`for_each_split`'s rule, with the boundary before its first one found
//!    in earlier blocks) to the cores' state, through `Split::split`: atomic
//!    integer subtractions in any order, or (iHH12's largest families) a
//!    per-core lock, so the results equal the one-thread engine's.
//!
//! The leader then commits the column and integrates the changed cores on
//! its own, as `drive` does.

use crate::counters;
use crate::incremental::{Areas, Core, NONE, Rule, cores};
use crate::incremental::{BIG, big_maxima, reach_left_big, reach_right_big};
use crate::panel::Panel;
#[cfg(target_arch = "x86_64")]
use crate::pass;
use crate::pbwt::{
    Alphabet, Bucket, Counts, PrefixOut, Summary, count_first, link, place, summarise,
};
use crate::scan::Members;
use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, AtomicUsize, Ordering};

thread_local! {
    static SIZE: std::cell::Cell<usize> = const { std::cell::Cell::new(1) };
}

/// Threads in the team of the scan running on this thread: 1 unless the
/// scheduler set more (`with_size`).
pub fn size() -> usize {
    SIZE.with(|s| s.get())
}

/// Run `f` with a team of `k` threads for this thread's scans.
pub fn with_size<T>(k: usize, f: impl FnOnce() -> T) -> T {
    let before = SIZE.with(|s| s.replace(k.max(1)));
    let out = f();
    SIZE.with(|s| s.set(before));
    out
}

/// Prefix counts over the previous order, as an engine's one-thread pass
/// records them, `seqs + 1` each: of symbol 1 (`ones`) and of symbol 2
/// (`twos`, genotypes only); and over the new order those of the first
/// population (`first`, XP only). Empty where the engine has none.
pub struct Prefix<'a> {
    pub ones: &'a [u32],
    pub twos: &'a [u32],
    pub first: &'a [u32],
    /// Where each symbol's sequences start in the new order.
    pub starts: [usize; 3],
}

impl Prefix<'_> {
    /// `starts` of a column with `counts[v]` sequences of symbol v.
    #[inline(always)]
    pub fn starts(counts: [usize; 3]) -> [usize; 3] {
        [0, counts[0], counts[0] + counts[1]]
    }

    /// The first population's sequences among those of symbol `v` from the
    /// `from`-th to before the `to`-th in the order.
    #[inline(always)]
    pub fn first_of(&self, v: usize, from: usize, to: usize) -> u64 {
        let first = &self.first[self.starts[v]..];
        (first[to] - first[from]) as u64
    }
}

/// A column's counts: sequences, of symbols 1 and 2, of the first
/// population and of its ones and twos.
#[derive(Clone, Copy, Debug, Default)]
pub struct Totals {
    pub n: usize,
    pub ones: usize,
    pub twos: usize,
    pub first: usize,
    pub first_ones: usize,
    pub first_twos: usize,
}

impl Totals {
    /// Of a column with `counts[v]` sequences of symbol v and the prefix
    /// counts `pre`.
    #[inline(always)]
    pub fn of<A: Alphabet>(counts: [usize; 3], pre: &Prefix) -> Totals {
        let first = |v: usize| {
            if A::FIRST && v < A::SYMBOLS {
                pre.first_of(v, 0, counts[v]) as usize
            } else {
                0
            }
        };
        let (zeros, ones, twos) = (first(0), first(1), first(2));
        Totals {
            n: counts.iter().sum(),
            ones: counts[1],
            twos: counts[2],
            first: zeros + ones + twos,
            first_ones: ones,
            first_twos: twos,
        }
    }
}

/// What a team needs of an incremental engine: its alphabet, the prefix
/// counts its splits read, and each core's state, which the splits of any
/// team member update at once.
pub trait Split: Sized {
    /// What `read` gives a core's statistics (the engine's
    /// `LazyEngine::Sums`).
    type Sums: Copy;
    /// A core's state, shared by the team (atomics, or a lock).
    type Core: Sync;
    /// What one thread gathers of a step's splits of a core before it
    /// touches the shared state once (`flush`): the pairs to subtract, or
    /// nothing where splits go to the core at once.
    type Local: Copy + Default;
    /// What the PBWT sorts, and the prefix counts the splits read.
    type Alphabet: Alphabet;
    /// The state of a core not yet opened.
    fn core() -> Self::Core;
    /// Open a core with the counts of its own column: the pairs that agree
    /// there.
    fn open(core: &Self::Core, t: Totals);
    /// The class of a family that starts with sequence `seq`, for the core
    /// at panel site `core_site`: what its pairs are counted by (the core's
    /// allele, or genotype); 0 where the engine has one class.
    #[inline(always)]
    fn class(_p: &Panel, _core_site: usize, _seq: usize) -> usize {
        0
    }
    /// What a split takes from a core: the same for every core whose family
    /// it is.
    type Lost: Copy + PartialEq + std::fmt::Debug;
    /// What the split of the family `[left, right)` of the previous order
    /// takes.
    fn lost(left: usize, right: usize, pre: &Prefix) -> Self::Lost;
    /// A family of class `class` splits, losing `lost`: into this thread's
    /// `local`, or into `core`.
    fn split(core: &Self::Core, local: &mut Self::Local, class: usize, lost: Self::Lost);
    /// This thread's splits of `core` at the step are done: apply `local`.
    fn flush(core: &Self::Core, local: Self::Local);
    /// Core `c`'s sums, read by the leader between steps (no split runs),
    /// with `d` the committed divergence column.
    fn read(core: &Self::Core, c: usize, d: &[u32]) -> Self::Sums;
    /// What one member finds over its block of the committed column for a
    /// core that needs the whole column before `read` (iHH12's stale
    /// largest families): `()` for the engines without such cores.
    type Part: Copy + Default + Send;
    /// Whether core `c` needs a pass over the column before `read`.
    fn needs_pass(_core: &Self::Core) -> bool {
        false
    }
    /// One member's part of core `c`'s pass: `d[lo..hi]` of the committed
    /// column (`d` whole).
    fn pass(_c: usize, _d: &[u32], _lo: usize, _hi: usize) -> Self::Part {
        Self::Part::default()
    }
    /// The parts of every block, in order, of a column of `n`: the core is
    /// ready for `read`.
    fn finish_pass(_core: &Self::Core, _n: usize, _parts: &[Self::Part]) {}
}

/// Spins before a waiting thread starts yielding its CPU. A step at 1M
/// haplotypes is ~2 ms of one thread's work, so a team member waits
/// microseconds at a barrier; a member descheduled for longer should not
/// keep its CPU busy meanwhile.
const SPINS: u32 = 1 << 14;

/// `SPINS`, except in the unit tests: their teams of up to 64 threads, three
/// at once, oversubscribe a small machine, where every waiter spinning in
/// turn makes a test run for hours. They yield at once unless
/// `HOUKI_TEST_SPIN` is set (`make test-spin` sets it).
#[inline]
fn spins() -> u32 {
    #[cfg(not(test))]
    {
        SPINS
    }
    #[cfg(test)]
    {
        static SPIN: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        if *SPIN.get_or_init(|| std::env::var_os("HOUKI_TEST_SPIN").is_some()) {
            SPINS
        } else {
            0
        }
    }
}

/// A barrier that spins, then yields. `wait` returns false once `abort` has
/// been called (the leader unwinding), so no thread waits forever.
struct SpinBarrier {
    n: usize,
    count: AtomicUsize,
    generation: AtomicUsize,
    aborted: AtomicBool,
}

impl SpinBarrier {
    fn new(n: usize) -> SpinBarrier {
        SpinBarrier {
            n,
            count: AtomicUsize::new(0),
            generation: AtomicUsize::new(0),
            aborted: AtomicBool::new(false),
        }
    }

    fn wait(&self) -> bool {
        let generation = self.generation.load(Ordering::Acquire);
        if self.count.fetch_add(1, Ordering::AcqRel) + 1 == self.n {
            self.count.store(0, Ordering::Relaxed);
            self.generation.fetch_add(1, Ordering::Release);
            return !self.aborted.load(Ordering::Relaxed);
        }
        let limit = spins();
        let mut spins = 0u32;
        while self.generation.load(Ordering::Acquire) == generation {
            if self.aborted.load(Ordering::Relaxed) {
                return false;
            }
            if spins < limit {
                spins += 1;
                std::hint::spin_loop();
            } else {
                std::thread::yield_now();
            }
        }
        !self.aborted.load(Ordering::Relaxed)
    }

    fn abort(&self) {
        self.aborted.store(true, Ordering::Relaxed);
    }
}

/// What the leader asks of the team for one step.
#[derive(Clone, Copy, Default)]
struct Cmd {
    step: usize,
    site: usize,
    /// Cores `lo ..= top` can lose pairs; none if `!splits`.
    lo: usize,
    top: usize,
    splits: bool,
    /// A pass for the cores in `Shared::pass` instead of a step.
    pass: bool,
    quit: bool,
}

/// The columns, as raw pointers into storage the leader owns (`Storage`).
/// The barriers order the phases; within one, every thread writes only its
/// own part and reads only what no one writes in it. Each method below
/// states which phase it belongs to.
#[derive(Clone, Copy)]
struct Cols {
    /// Sequences sorted: the length of `a`, `d`, `na`, `nd` and `y`.
    n: usize,
    a: *mut u32,
    d: *mut u32,
    na: *mut u32,
    nd: *mut u32,
    /// `Prefix`'s counts, `n + 1` each where the engine has them.
    ones: *mut u32,
    twos: *mut u32,
    first: *mut u32,
    /// The new symbol at each position of the previous order.
    y: *mut u8,
    /// The walks' block maxima of `d` (`big_maxima`), `n / BIG`, from
    /// phase 1.
    big: *mut u32,
}

impl Cols {
    /// The previous column, `a` and `d`.
    fn prev(&self) -> (&[u32], &[u32]) {
        // SAFETY: written by no one from the start barrier until the
        // leader's commit, after the step's last barrier.
        unsafe {
            (
                std::slice::from_raw_parts(self.a, self.n),
                std::slice::from_raw_parts(self.d, self.n),
            )
        }
    }

    /// Phase 1: block `[b0, b1)`'s new symbols, to write.
    #[allow(clippy::mut_from_ref)]
    fn y_mut(&self, b0: usize, b1: usize) -> &mut [u8] {
        assert!(b0 <= b1 && b1 <= self.n);
        // SAFETY: in phase 1 block t's part of `y` is thread t's alone.
        unsafe { std::slice::from_raw_parts_mut(self.y.add(b0), b1 - b0) }
    }

    /// Phase 2: block `[b0, b1)`'s new symbols, to read.
    fn y(&self, b0: usize, b1: usize) -> &[u8] {
        assert!(b0 <= b1 && b1 <= self.n);
        // SAFETY: `y` is only read after phase 1.
        unsafe { std::slice::from_raw_parts(self.y.add(b0), b1 - b0) }
    }

    /// Phase 1: block maxima `lo..hi` of `big`, to write.
    #[allow(clippy::mut_from_ref)]
    fn big_mut(&self, lo: usize, hi: usize) -> &mut [u32] {
        assert!(lo <= hi && hi <= self.n / BIG);
        // SAFETY: in phase 1 a block's own maxima (whole blocks of `BIG`,
        // `Shared::block`) are its thread's alone.
        unsafe { std::slice::from_raw_parts_mut(self.big.add(lo), hi - lo) }
    }

    /// Phase 3: every block maximum of `big`.
    fn big(&self) -> &[u32] {
        // SAFETY: `big` is only read after phase 1.
        unsafe { std::slice::from_raw_parts(self.big, self.n / BIG) }
    }

    /// Phase 2: entries `[at, at + len)` of the new column, to write.
    fn bucket(&self, at: usize, len: usize) -> Bucket<'_> {
        assert!(at + len <= self.n);
        // SAFETY: a block's entries of symbol v go after the v's of the
        // earlier blocks, `len` of them, which no other block writes.
        unsafe {
            Bucket {
                a: std::slice::from_raw_parts_mut(self.na.add(at), len),
                d: std::slice::from_raw_parts_mut(self.nd.add(at), len),
            }
        }
    }

    /// Phase 2: where a block's entries go, `len[v]` of symbol v from
    /// `at[v]` on (`bucket`, for all three).
    #[cfg(target_arch = "x86_64")]
    fn targets(&self, at: [usize; 3], len: [usize; 3]) -> pass::To {
        assert!((0..3).all(|v| at[v] + len[v] <= self.n));
        pass::To {
            a: self.na,
            d: self.nd,
            at,
        }
    }

    /// Phase 2: block `[b0, b1)`'s prefix counts, entries `b0 + 1 ..= b1`
    /// of each the engine keeps over the previous order (`twos`: that of
    /// symbol 2), with their first entries set to 0 by thread 0 (`head`).
    fn prefix_mut(&self, b0: usize, b1: usize, twos: bool, head: bool) -> PrefixOut<'_> {
        assert!(b0 <= b1 && b1 <= self.n);
        let part = |x: *mut u32, kept: bool| -> &mut [u32] {
            if !kept {
                return &mut [];
            }
            // SAFETY: entries `b0 + 1 ..= b1` are block t's alone in phase
            // 2, and entry 0 is thread 0's (leading blocks can be empty, so
            // `b0 == 0` does not single it out).
            unsafe {
                if head {
                    *x = 0;
                }
                std::slice::from_raw_parts_mut(x.add(b0 + 1), b1 - b0)
            }
        };
        PrefixOut {
            ones: part(self.ones, true),
            twos: part(self.twos, twos),
        }
    }

    /// Phase 2: the first population's counts of entries `[at, at + len)` of
    /// the new order, to write, the first entry of all set to 0 by thread 0
    /// (`head`).
    #[allow(clippy::mut_from_ref)]
    fn first_mut(&self, at: usize, len: usize, head: bool) -> &mut [u32] {
        assert!(at + len <= self.n);
        // SAFETY: as `bucket`, one entry further on; entry 0 is thread 0's.
        unsafe {
            if head {
                *self.first = 0;
            }
            std::slice::from_raw_parts_mut(self.first.add(at + 1), len)
        }
    }

    /// Phase 3: the new column's `d`, complete since phase 2.
    fn next_d(&self) -> &[u32] {
        // SAFETY: phase 2's writes to it ended at the barrier.
        unsafe { std::slice::from_raw_parts(self.nd, self.n) }
    }

    /// Phase 3: the prefix counts the engine keeps, whole, of a column with
    /// `counts[v]` sequences of symbol v.
    fn prefix<A: Alphabet>(&self, counts: [usize; 3]) -> Prefix<'_> {
        let whole = |x: *mut u32, kept: bool| -> &[u32] {
            if !kept {
                return &[];
            }
            // SAFETY: complete after phase 2, and only read from then on.
            unsafe { std::slice::from_raw_parts(x as *const u32, self.n + 1) }
        };
        Prefix {
            ones: whole(self.ones, true),
            twos: whole(self.twos, A::SYMBOLS == 3),
            first: whole(self.first, A::FIRST),
            starts: Prefix::starts(counts),
        }
    }
}

/// A cell of one thread (`Shared::summary` and the like) or of the leader
/// (`Shared::cmd`, `Shared::pass`), to write.
#[allow(clippy::mut_from_ref)]
fn own<T>(cell: &UnsafeCell<T>) -> &mut T {
    // SAFETY: a cell of thread t is written only by thread t within a
    // phase, and read by others only after the barrier that ends it; the
    // leader's are written only while the helpers wait at the start
    // barrier (`Shared`'s Sync).
    unsafe { &mut *cell.get() }
}

/// A cell of one thread or of the leader, to read (`own`'s rule).
fn peek<T>(cell: &UnsafeCell<T>) -> &T {
    // SAFETY: as `own`: no one writes it while it is read.
    unsafe { &*cell.get() }
}

struct Shared<'a, E: Split> {
    p: &'a Panel,
    order: &'a [usize],
    /// Sequences sorted.
    n: usize,
    k: usize,
    alphabet: E::Alphabet,
    barrier: SpinBarrier,
    cmd: UnsafeCell<Cmd>,
    cols: UnsafeCell<Cols>,
    summary: Vec<UnsafeCell<Summary>>,
    changes: Vec<UnsafeCell<Vec<u32>>>,
    /// Per thread, its block's symbols, from phase 1 for phase 2, on a CPU
    /// that has the AVX2 pass (else `Cols::y` holds them).
    #[cfg(target_arch = "x86_64")]
    symbols: Vec<UnsafeCell<Option<pass::Symbols>>>,
    changed: Vec<UnsafeCell<Vec<u32>>>,
    /// Per thread, its splits of the step by core, and the step (plus one)
    /// it last touched each core at: rings indexed by core modulo their
    /// length, a power of two no smaller than the live cores (`lo ..=
    /// top`). Every `Local` is back to its default after a step's flush,
    /// so a ring grows between steps without copying.
    local: Vec<UnsafeCell<Ring<E::Local>>>,
    /// The cores of the current pass (`Split::pass`), and per thread its
    /// parts of them.
    pass: UnsafeCell<Vec<u32>>,
    parts: Vec<UnsafeCell<Vec<E::Part>>>,
    cores: Vec<E::Core>,
    /// The cores not retired (`cores::Live`'s words): the leader sets a
    /// core's bit when it opens it and clears it when it finds it done,
    /// both between steps.
    live: Vec<AtomicU64>,
    stamp: Vec<AtomicU32>,
    /// Splits applied to each core at the current step (counters only).
    splits: Vec<AtomicU32>,
}

/// One thread's ring of `Local`s and stamps (`Shared::local`).
struct Ring<L> {
    local: Vec<L>,
    seen: Vec<u32>,
}

// SAFETY: the cells are written only as `own` and the methods of `Cols`
// state: each thread writes its own cells and its own part of the columns
// within a phase, the leader writes `cmd`, `cols` and `pass` only while the
// others wait at the start barrier, and every phase ends at a barrier. The
// cores are `Sync` themselves.
unsafe impl<E: Split> Sync for Shared<'_, E> {}

/// One step as a team member sees it: the leader's command, the columns,
/// the previous column and the member's block.
struct Step<'c> {
    cmd: Cmd,
    cols: &'c Cols,
    a: &'c [u32],
    d: &'c [u32],
    b0: usize,
    b1: usize,
}

impl<E: Split> Shared<'_, E> {
    /// Thread t's block of the order: whole blocks of `BIG` entries, so
    /// that each thread computes its own entries of `big` (the last block
    /// takes the rest).
    fn block(&self, t: usize) -> (usize, usize) {
        let edge = |u: usize| {
            if u == self.k {
                self.n
            } else {
                (u * self.n / self.k) / BIG * BIG
            }
        };
        (edge(t), edge(t + 1))
    }

    /// The column's counts, from the summaries of phase 1.
    fn totals(&self) -> Totals {
        let mut t = Totals {
            n: self.n,
            ..Totals::default()
        };
        for cell in &self.summary {
            let s = peek(cell);
            t.ones += s.count[1];
            t.twos += s.count[2];
            t.first += s.first.iter().sum::<usize>();
            t.first_ones += s.first[1];
            t.first_twos += s.first[2];
        }
        t
    }

    /// Thread `t`'s parts of a pass over the committed column; false if
    /// the team was aborted.
    fn pass(&self, t: usize) -> bool {
        let (_, d) = peek(&self.cols).prev();
        let (b0, b1) = self.block(t);
        let parts = own(&self.parts[t]);
        parts.clear();
        for &core in peek(&self.pass) {
            parts.push(E::pass(core as usize, d, b0, b1));
        }
        self.barrier.wait()
    }

    /// Phases 1-3 of a step for thread `t`; false if the team was aborted.
    fn phases(&self, t: usize) -> bool {
        let cols = peek(&self.cols);
        let (a, d) = cols.prev();
        let (b0, b1) = self.block(t);
        let s = Step {
            cmd: *peek(&self.cmd),
            cols,
            a,
            d,
            b0,
            b1,
        };
        self.phase1_count(t, &s);
        if !self.barrier.wait() {
            return false;
        }
        self.phase2_place(t, &s);
        if !self.barrier.wait() {
            return false;
        }
        if s.cmd.splits {
            self.phase3_split(t, &s);
        } else {
            own(&self.changed[t]).clear();
        }
        self.barrier.wait()
    }

    /// Phase 1: the block's symbols, counts, change boundaries and carries
    /// (its summary), and its entries of the walks' block maxima.
    // Not inlined, as the other two phases: inlined into `phases`, the
    // three hot loops share one register allocation and spill (iHS+nSL
    // +1.7% instructions, H12 +9% scan at 22 threads).
    #[inline(never)]
    fn phase1_count(&self, t: usize, s: &Step) {
        let (a, d, b0, b1) = (s.a, s.d, s.b0, s.b1);
        let row = self.p.row(s.cmd.site);
        let symbol = |q: u32| E::Alphabet::symbol(row, q as usize);
        let changes = own(&self.changes[t]);
        big_maxima(
            &d[b0..b1],
            s.cols.big_mut(b0 / BIG, (b0 + (b1 - b0) / BIG * BIG) / BIG),
        );
        let prev = if b0 == 0 {
            a.first().map_or(0, |&q| symbol(q))
        } else {
            symbol(a[b0 - 1])
        };
        #[cfg(target_arch = "x86_64")]
        if let Some(y) = own(&self.symbols[t]) {
            let (a, d) = (&a[b0..b1], &d[b0..b1]);
            // SAFETY: `a` holds sequences of the panel (`Storage::a`), and
            // the row has a symbol for each.
            *own(&self.summary[t]) =
                unsafe { pass::count_block(self.alphabet, row, a, d, prev, b0, y, changes) };
            return;
        }
        changes.clear();
        *own(&self.summary[t]) = summarise(
            self.alphabet,
            &a[b0..b1],
            &d[b0..b1],
            symbol,
            s.cols.y_mut(b0, b1),
            prev,
            b0,
            changes,
        );
    }

    /// Phase 2: the block's part of the new column and of the prefix
    /// counts, from the summaries of the blocks before it.
    #[inline(never)]
    fn phase2_place(&self, t: usize, s: &Step) {
        let (b0, b1) = (s.b0, s.b1);
        // Per symbol: entries in earlier blocks, in all blocks, and the
        // carry entering this one.
        let (mut before, mut total) = ([0usize; 3], [0usize; 3]);
        // The first population's, by symbol, likewise.
        let (mut first, mut first_total) = ([0usize; 3], [0usize; 3]);
        let mut carry = [s.cmd.step as u32 + 1; 3];
        for (u, cell) in self.summary.iter().enumerate() {
            let sum = peek(cell);
            for (x, y) in total.iter_mut().zip(sum.count) {
                *x += y;
            }
            for (x, y) in first_total.iter_mut().zip(sum.first) {
                *x += y;
            }
            if u >= t {
                continue;
            }
            for v in 0..E::Alphabet::SYMBOLS {
                before[v] += sum.count[v];
                carry[v] = if sum.count[v] > 0 {
                    sum.tail[v]
                } else {
                    carry[v].max(sum.tail[v])
                };
            }
            for (x, y) in first.iter_mut().zip(sum.first) {
                *x += y;
            }
        }
        let mine = peek(&self.summary[t]).count;
        let at = |v: usize| total[..v].iter().sum::<usize>() + before[v];
        let start = Counts {
            ones: before[1] as u32,
            twos: before[2] as u32,
        };
        let twos = E::Alphabet::SYMBOLS == 3;
        let pre = s.cols.prefix_mut(b0, b1, twos, t == 0);
        let (a, d) = (&s.a[b0..b1], &s.d[b0..b1]);
        let place_all = || {
            #[cfg(target_arch = "x86_64")]
            if let Some(y) = peek(&self.symbols[t]) {
                let changes = peek(&self.changes[t]);
                let to = s.cols.targets([at(0), at(1), at(2)], mine);
                // SAFETY: `y`, `changes` and `mine`, the block's entries of
                // each symbol, are phase 1's. The new column has room for
                // them (`Cols::targets`), at places no other block writes
                // (`Cols::bucket`).
                unsafe {
                    pass::place_block::<E::Alphabet>(a, d, y, changes, b0, carry, to, start, pre)
                };
                return;
            }
            let y = s.cols.y(b0, b1);
            place::<E::Alphabet>(
                a,
                d,
                |j, _| y[j],
                |_, _| {},
                carry,
                [0, 1, 2].map(|v| s.cols.bucket(at(v), mine[v])),
                start,
                pre,
            );
        };
        place_all();
        if E::Alphabet::FIRST {
            for v in 0..E::Alphabet::SYMBOLS {
                let start = (first_total[..v].iter().sum::<usize>() + first[v]) as u32;
                let order = s.cols.bucket(at(v), mine[v]).a;
                let out = s.cols.first_mut(at(v), mine[v], t == 0 && v == 0);
                #[cfg(target_arch = "x86_64")]
                if let Some(cpu) = peek(&self.symbols[t]) {
                    let split = self.alphabet.split();
                    // SAFETY: having `Symbols` proves that the CPU runs it.
                    unsafe { pass::count_first(split, order, start, out, cpu) };
                    continue;
                }
                count_first(self.alphabet, order, start, out);
            }
        }
    }

    /// Phase 3: the splits of the block's change boundaries, gathered per
    /// core and flushed once; `changed[t]` keeps the cores no other thread
    /// listed at this step.
    ///
    /// Which boundary owns which cores, and where a run of cores of one
    /// family ends, is the rule of the one-thread
    /// `incremental::walk::for_each_segment`, repeated here; keep the two
    /// alike (its doc lists what they share). Here alone: `before` for the
    /// block's first boundary is the last boundary of an earlier thread;
    /// the walks use the block maxima `big` (the longest walk is the
    /// step's critical path); each live core's split goes to the core's slot
    /// `core & mask` of this thread's ring, marked `seen` once per step,
    /// and `changed.retain` flushes each slot once and keeps the cores
    /// whose `stamp` no other thread set first. The tests
    /// `teams_equal_one_thread` and
    /// `every_engine_on_teams_equals_one_thread` fail if the two disagree.
    #[inline(never)]
    fn phase3_split(&self, t: usize, s: &Step) {
        let (a, d, n) = (s.a, s.d, self.n);
        let mut counts = [0usize; 3];
        for cell in &self.summary {
            for (x, y) in counts.iter_mut().zip(peek(cell).count) {
                *x += y;
            }
        }
        let pre = s.cols.prefix::<E::Alphabet>(counts);
        let next_d = s.cols.next_d();
        let big = s.cols.big();
        let changed = own(&self.changed[t]);
        changed.clear();
        let ring = own(&self.local[t]);
        let (lo, top) = (s.cmd.lo, s.cmd.top);
        let window = (top - lo + 1).next_power_of_two();
        if ring.local.len() < window {
            ring.local = vec![E::Local::default(); window];
            ring.seen = vec![0; window];
        }
        // Written by the leader between steps only.
        let live = |w: usize| self.live[w].load(Ordering::Relaxed);
        let mask = ring.local.len() - 1;
        // The last change boundary before this block's first (read by
        // `link` with three symbols only).
        let mut before = (0..t)
            .rev()
            .find_map(|u| peek(&self.changes[u]).last())
            .map(|&i| i as usize);
        let mark = s.cmd.step as u32 + 1;
        for &i in peek(&self.changes[t]) {
            let i = i as usize;
            let end = (top + 1).min(link::<E::Alphabet>(d, next_d, &pre.ones[1..], before, i));
            before = Some(i);
            let mut c = cores::next(live, lo.max(d[i] as usize), end);
            let (mut left, mut right) = (i - 1, i + 1);
            while c < end {
                left = reach_left_big(d, big, left, c as u32);
                right = reach_right_big(d, big, right, n, c as u32);
                let mut stop = end.min(d[left] as usize);
                if right < n {
                    stop = stop.min(d[right] as usize);
                }
                let lost = E::lost(left, right, &pre);
                let seq = a[left] as usize;
                cores::words(live, c, stop, |w, mut bits| {
                    while bits != 0 {
                        let core = w * 64 + bits.trailing_zeros() as usize;
                        bits &= bits - 1;
                        let r = core & mask;
                        if ring.seen[r] != mark {
                            ring.seen[r] = mark;
                            changed.push(core as u32);
                        }
                        let class = E::class(self.p, self.order[core], seq);
                        E::split(&self.cores[core], &mut ring.local[r], class, lost);
                        if counters::ENABLED {
                            self.splits[core].fetch_add(1, Ordering::Relaxed);
                        }
                    }
                });
                c = cores::next(live, stop, end);
            }
        }
        // Hand each touched core its splits; keep the cores no other
        // thread has listed at this step.
        changed.retain(|&core| {
            let core = core as usize;
            let local = std::mem::take(&mut ring.local[core & mask]);
            E::flush(&self.cores[core], local);
            self.stamp[core].swap(mark, Ordering::Relaxed) != mark
        });
    }

    /// The leader's step `cmd` (helpers at the start barrier): every
    /// member's phases, then the commit; the committed divergence column.
    fn lead(&self, cmd: Cmd) -> &[u32] {
        *own(&self.cmd) = cmd;
        if !self.barrier.wait() || !self.phases(0) {
            panic!("a thread of the scan's team panicked");
        }
        // Commit: the new column replaces the previous one.
        let c = own(&self.cols);
        std::mem::swap(&mut c.a, &mut c.na);
        std::mem::swap(&mut c.d, &mut c.nd);
        c.prev().1
    }

    /// Core `c` takes no more splits (between steps).
    fn retire(&self, c: usize) {
        self.live[c / 64].fetch_and(!(1 << (c % 64)), Ordering::Relaxed);
    }

    /// The helpers leave (they wait at the start barrier).
    fn quit(&self) {
        own(&self.cmd).quit = true;
        self.barrier.wait();
    }
}

/// Aborts the team if a member unwinds, so no other waits for it forever.
struct AbortOnUnwind<'a>(&'a SpinBarrier);

impl Drop for AbortOnUnwind<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.abort();
        }
    }
}

/// `scan::drive` on a team of `k` threads: the calling thread leads and
/// integrates, `k - 1` helpers join each step's partition and splits. The
/// classes of a core's sequences are the engine's own (`Split::split`),
/// which every member of its statistics shares.
pub fn drive_team<M: Members>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    members: &mut M,
    k: usize,
) {
    let (n, nsites) = (<M::Rule as Split>::Alphabet::seqs(p), order.len());
    let ncores = ncores.min(nsites);
    let k = k.clamp(1, n.max(1));
    let mut store = Storage::new::<M::Rule>(n);
    let sh = Shared::<M::Rule>::new(p, order, n, k, ncores, &mut store);
    let sh = &sh;
    std::thread::scope(|scope| {
        sh.spawn_helpers(scope);
        let _abort = AbortOnUnwind(&sh.barrier);
        let mut changed: Vec<u32> = Vec::new();
        let mut cores: Vec<Core<M::Rule, M::Areas>> = Vec::new();
        let mut stopped = Vec::new();
        let (mut lo, mut last) = (0usize, 0usize);
        for (step, &site) in order.iter().enumerate() {
            while lo < ncores && lo < step && members.done(lo) {
                lo += 1;
            }
            if lo == ncores {
                break; // every core is done; the rest is overlap
            }
            last = step;
            members.site(p, site);
            let top = step.min(ncores).wrapping_sub(1);
            let committed = sh.lead(Cmd {
                step,
                site,
                lo,
                top,
                splits: step > 0 && lo <= top,
                pass: false,
                quit: false,
            });
            changed.clear();
            for cell in &sh.changed {
                changed.extend_from_slice(peek(cell).as_slice());
            }
            if step < ncores {
                let totals = sh.totals();
                debug_assert_eq!(
                    [
                        totals.n - totals.ones - totals.twos,
                        totals.ones,
                        totals.twos
                    ],
                    <M::Rule as Split>::Alphabet::counts(p, site)
                );
                M::Rule::open(&sh.cores[step], totals);
                cores.push(Core::open(M::Rule::state(totals), members.at()));
                members.open(p, site, step);
                if !members.done(step) {
                    sh.live[step / 64].fetch_or(1 << (step % 64), Ordering::Relaxed);
                }
            }
            counters::pbwt_update();
            integrate_changed(sh, members, &mut cores, (step, site), &changed, committed);
            members.after(
                p,
                step,
                site,
                &mut |c| read(sh, &cores, c, committed),
                &mut stopped,
            );
            for c in stopped.drain(..) {
                if members.done(c as usize) {
                    sh.retire(c as usize);
                }
            }
        }
        sh.quit();
        let committed = peek(&sh.cols).prev().1;
        members.finish(lo, last, &mut |c| read(sh, &cores, c, committed));
    });
    // The storage outlives every pointer into it.
    drop(store);
}

/// What the members read of core `c` between steps: its pairs, from the
/// column's divergences `d` where they need them, and the sums the leader
/// keeps in `cores`.
fn read<R: Rule, A: Areas<R>>(
    sh: &Shared<R>,
    cores: &[Core<R, A>],
    c: usize,
    d: &[u32],
) -> (R::Sums, A) {
    counters::core_read();
    (R::read(&sh.cores[c], c, d), cores[c].areas)
}

/// The leader integrates, as `drive` does, the cores whose pairs changed
/// at `step` (`changed`) and the newest core, whose first step counts as a
/// change; those that need the whole column (`Split::needs_pass`) get a
/// pass over `committed` on the team first. The sums of the integrals are
/// the leader's alone: it takes a core's splits of the step together, from
/// its pairs before and after.
fn integrate_changed<M: Members>(
    sh: &Shared<M::Rule>,
    members: &mut M,
    cores: &mut [Core<M::Rule, M::Areas>],
    (step, site): (usize, usize),
    changed: &[u32],
    committed: &[u32],
) {
    let (p, n, ncores) = (sh.p, sh.n, sh.cores.len());
    let newest = step.wrapping_sub(1);
    let first = step > 0 && newest < ncores && !members.done(newest);
    let list = own(&sh.pass);
    list.clear();
    let reads = changed
        .iter()
        .map(|&c| c as usize)
        .filter(|&c| c != newest)
        .chain(first.then_some(newest));
    list.extend(
        reads
            .clone()
            .filter(|&c| M::Rule::needs_pass(&sh.cores[c]))
            .map(|c| c as u32),
    );
    let list = peek(&sh.pass);
    if !list.is_empty() {
        sh.run_pass(|j, parts| M::Rule::finish_pass(&sh.cores[list[j] as usize], n, parts));
    }

    let at = members.at();
    for c in reads {
        if counters::ENABLED {
            counters::core_sites(1, sh.splits[c].swap(0, Ordering::Relaxed) as u64);
        }
        let core = &mut cores[c];
        // The splits of the step go into the core's sums wherever a member
        // has sums, also in a pass with a member that is summed stepwise
        // and sees every change (iHS along a map beside nSL): only the
        // skipping of a core is for passes without such a member.
        if !M::Areas::EVERY || M::Areas::SUMS {
            let pairs = M::Rule::read(&sh.cores[c], c, committed);
            let below = M::Rule::follow(core, pairs, at);
            if !M::Areas::EVERY && !below && c != newest {
                continue;
            }
        }
        let sums = read(sh, cores, c, committed);
        members.change(p, c, step, site, sums);
        if members.done(c) {
            sh.retire(c);
        } else {
            cores[c].until = never_none(members.until(c, sums.0));
        }
    }
}

/// `until`, with the classes that matter no more (`incremental::NONE`)
/// waited for no more: a team goes on taking their splits.
fn never_none<U: AsMut<[u64]>>(mut until: U) -> U {
    for u in until.as_mut() {
        if *u == NONE {
            *u = 0;
        }
    }
    until
}

/// The column storage a team works in, owned by the leader; `Shared` holds
/// raw pointers into it (`Cols`).
struct Storage {
    /// Every entry of `a` and `na` is a sequence, below their length, at all
    /// times: `pass::count_block` reads a row by them unchecked. `new` makes
    /// them so, and phase 2 only moves entries of one to the other.
    a: Vec<u32>,
    d: Vec<u32>,
    na: Vec<u32>,
    nd: Vec<u32>,
    ones: Vec<u32>,
    twos: Vec<u32>,
    first: Vec<u32>,
    y: Vec<u8>,
    big: Vec<u32>,
}

impl Storage {
    /// The columns before step 0 for `n` sequences, with the prefix counts
    /// engine `E` reads.
    fn new<E: Split>(n: usize) -> Storage {
        let counts = |has: bool| vec![0u32; if has { n + 1 } else { 0 }];
        Storage {
            a: (0..n as u32).collect(),
            d: vec![0; n],
            na: vec![0; n],
            nd: vec![0; n],
            ones: counts(true),
            twos: counts(E::Alphabet::SYMBOLS == 3),
            first: counts(E::Alphabet::FIRST),
            y: vec![0; n],
            big: vec![0; n / BIG],
        }
    }

    fn cols(&mut self) -> Cols {
        Cols {
            n: self.a.len(),
            a: self.a.as_mut_ptr(),
            d: self.d.as_mut_ptr(),
            na: self.na.as_mut_ptr(),
            nd: self.nd.as_mut_ptr(),
            ones: self.ones.as_mut_ptr(),
            twos: self.twos.as_mut_ptr(),
            first: self.first.as_mut_ptr(),
            y: self.y.as_mut_ptr(),
            big: self.big.as_mut_ptr(),
        }
    }
}

impl<'a, E: Split> Shared<'a, E> {
    /// A team of `k` over `n` sequences of `p` along `order`, for `ncores`
    /// cores, working in `store`.
    fn new(
        p: &'a Panel,
        order: &'a [usize],
        n: usize,
        k: usize,
        ncores: usize,
        store: &mut Storage,
    ) -> Shared<'a, E> {
        Shared {
            p,
            order,
            n,
            k,
            alphabet: E::Alphabet::of(p),
            barrier: SpinBarrier::new(k),
            cmd: UnsafeCell::new(Cmd::default()),
            cols: UnsafeCell::new(store.cols()),
            summary: (0..k)
                .map(|_| UnsafeCell::new(Summary::default()))
                .collect(),
            changes: (0..k).map(|_| UnsafeCell::new(Vec::new())).collect(),
            #[cfg(target_arch = "x86_64")]
            symbols: (0..k)
                .map(|_| UnsafeCell::new(pass::Symbols::detect()))
                .collect(),
            changed: (0..k).map(|_| UnsafeCell::new(Vec::new())).collect(),
            local: (0..k)
                .map(|_| {
                    UnsafeCell::new(Ring {
                        local: Vec::new(),
                        seen: Vec::new(),
                    })
                })
                .collect(),
            pass: UnsafeCell::new(Vec::new()),
            parts: (0..k).map(|_| UnsafeCell::new(Vec::new())).collect(),
            cores: (0..ncores).map(|_| E::core()).collect(),
            live: (0..ncores.div_ceil(64))
                .map(|_| AtomicU64::new(0))
                .collect(),
            stamp: (0..ncores).map(|_| AtomicU32::new(0)).collect(),
            splits: if counters::ENABLED {
                (0..ncores).map(|_| AtomicU32::new(0)).collect()
            } else {
                Vec::new()
            },
        }
    }

    /// The `k - 1` helpers: each does what the leader asks at the start
    /// barrier, a step's phases or a pass, until it says quit.
    fn spawn_helpers<'s>(&'s self, scope: &'s std::thread::Scope<'s, '_>)
    where
        E::Part: Send,
    {
        for t in 1..self.k {
            scope.spawn(move || {
                let _abort = AbortOnUnwind(&self.barrier);
                while self.barrier.wait() {
                    let cmd = *peek(&self.cmd);
                    if cmd.quit
                        || !(if cmd.pass {
                            self.pass(t)
                        } else {
                            self.phases(t)
                        })
                    {
                        return;
                    }
                }
            });
        }
    }

    /// The leader's pass for the cores now in `self.pass` (helpers at the
    /// start barrier): every member's parts, then `found(j, parts)` for
    /// each, the parts in block order.
    fn run_pass(&self, mut found: impl FnMut(usize, &[E::Part])) {
        own(&self.cmd).pass = true;
        if !self.barrier.wait() || !self.pass(0) {
            panic!("a thread of the scan's team panicked");
        }
        let list = peek(&self.pass);
        let mut parts = Vec::with_capacity(self.k);
        for j in 0..list.len() {
            parts.clear();
            parts.extend(self.parts.iter().map(|cell| peek(cell)[j]));
            found(j, &parts);
        }
        own(&self.cmd).pass = false;
    }
}

/// The PBWT over the sites `order` on a team of `k` threads, with no cores:
/// after the update at each `(step, threshold)` of `at` (steps ascending),
/// every member's `Split::pass` over its block of the column for that
/// threshold, handed in block order to `found(j, parts)`, `j` the entry of
/// `at`. H12's windows (src/garud.rs).
pub fn columns<E: Split>(
    p: &Panel,
    order: &[usize],
    k: usize,
    at: &[(usize, usize)],
    mut found: impl FnMut(usize, &[E::Part]),
) where
    E::Part: Send,
{
    let n = E::Alphabet::seqs(p);
    let k = k.clamp(1, n.max(1));
    let mut store = Storage::new::<E>(n);
    let sh = Shared::<E>::new(p, order, n, k, 0, &mut store);
    let sh = &sh;
    std::thread::scope(|scope| {
        sh.spawn_helpers(scope);
        let _abort = AbortOnUnwind(&sh.barrier);
        let mut next = 0;
        for (step, &site) in order.iter().enumerate() {
            if next == at.len() {
                break;
            }
            sh.lead(Cmd {
                step,
                site,
                ..Cmd::default()
            });
            let start = next;
            while next < at.len() && at[next].0 == step {
                next += 1;
            }
            if next > start {
                let list = own(&sh.pass);
                list.clear();
                list.extend(at[start..next].iter().map(|&(_, c)| c as u32));
                sh.run_pass(|j, parts| found(start + j, parts));
            }
        }
        sh.quit();
    });
    drop(store);
}

#[cfg(test)]
mod tests {
    use crate::integrate::ihh12::Ihh12Params;
    use crate::integrate::ihs::Params;
    use crate::integrate::nsl::NslParams;
    use crate::integrate::rsb::{RsbParams, XpJointRsb, XpRsb};
    use crate::integrate::unphased::UnphasedParams;
    use crate::integrate::xpehh::XpParams;

    use crate::integrate::ihs::IhsNsl;
    use crate::integrate::xpehh::XpJoint;
    use crate::integrate::{Gaps, Reach};
    use crate::panel::Panel;
    use crate::scan::{Locus, Statistic};
    use crate::schedule::{Schedule, plan_panels, scan_panels};
    use crate::testutil::{identical, ihs_params, portable, random_panel};
    use std::sync::atomic::AtomicUsize;

    /// The sizes of the teams the tests start. Fewer in debug, where `make
    /// check` runs them a second time and teams of 64 took most of it: a
    /// pair, and two sizes that divide only some of the panels' haplotypes,
    /// the last larger than the narrow panels have.
    const TEAMS: &[usize] = if cfg!(debug_assertions) {
        &[2, 5, 13]
    } else {
        &[2, 3, 5, 8, 13, 64]
    };

    #[test]
    fn teams_equal_one_thread() {
        let _serial = crate::testutil::many_threads();
        // Teams that do not divide the haplotypes, teams larger than them,
        // blocks with only one allele (small m); whole ranges and chunks
        // through the queue, every statistic of the engine.
        let both = IhsNsl {
            ihs: Params {
                gaps: Gaps::new(20_000.0, None),
                alt: false,
                ..ihs_params(400_000)
            },
            nsl: NslParams {
                max_extend_sites: Some(30),
                gaps: Gaps::new(20_000.0, Some(40_000)),
                alt: false,
            },
        };
        for (seed, m, nsites) in [(1, 40, 200), (2, 6, 120), (3, 102, 300), (4, 2, 60)] {
            let p = random_panel(seed, m, nsites);
            let n = p.nsites();
            let alone = both.scan_range(&p, 0, n, 0, n);
            let ihs = both.ihs.scan_range(&p, 0, n, 0, n);
            let nsl = both.nsl.scan_range(&p, 0, n, 0, n);
            for k in [1, 3] {
                let got = portable(|| super::with_size(k, || both.scan_range(&p, 0, n, 0, n)));
                assert!(
                    got.iter()
                        .zip(&alone)
                        .all(|(g, w)| identical(&g.0, &w.0) && identical(&g.1, &w.1)),
                    "seed {seed}, m {m}, team {k}, portable"
                );
            }
            for &k in TEAMS {
                let what = format!("seed {seed}, m {m}, team {k}");
                let got = super::with_size(k, || both.scan_range(&p, 0, n, 0, n));
                for (s, (g, w)) in got.iter().zip(&alone).enumerate() {
                    assert!(
                        identical(&g.0, &w.0) && identical(&g.1, &w.1),
                        "{what}, site {s}"
                    );
                }
                let got = super::with_size(k, || both.ihs.scan_range(&p, 0, n, 0, n));
                assert!(
                    got.iter().zip(&ihs).all(|(g, w)| identical(g, w)),
                    "{what}: iHS"
                );
                let got = super::with_size(k, || both.nsl.scan_range(&p, 0, n, 0, n));
                assert!(
                    got.iter().zip(&nsl).all(|(g, w)| identical(g, w)),
                    "{what}: nSL"
                );
                let panels = std::slice::from_ref(&p);
                let schedule = Schedule::fixed(plan_panels(panels, 3, both.reach()), 3, 3 * k);
                let got = scan_panels(panels, &schedule, &both, &AtomicUsize::new(0), None);
                for (s, (g, w)) in got[0].iter().zip(&alone).enumerate() {
                    assert!(
                        identical(&g.0, &w.0) && identical(&g.1, &w.1),
                        "{what}, chunked, site {s}"
                    );
                }
            }
        }
    }

    /// `stat` on teams equals it on one thread, whole and chunked, and so
    /// it does with the portable pass (`testutil::portable`).
    fn same_on_teams<S: Statistic>(
        p: &Panel,
        stat: &S,
        what: &str,
        eq: impl Fn(&S::Out, &S::Out) -> bool,
    ) {
        let n = p.nsites();
        let alone = stat.scan_range(p, 0, n, 0, n);
        for k in [1, 3] {
            let got = portable(|| super::with_size(k, || stat.scan_range(p, 0, n, 0, n)));
            for (s, (g, w)) in got.iter().zip(&alone).enumerate() {
                assert!(eq(g, w), "{what}, portable, team {k}, site {s}");
            }
        }
        for &k in TEAMS {
            let got = super::with_size(k, || stat.scan_range(p, 0, n, 0, n));
            for (s, (g, w)) in got.iter().zip(&alone).enumerate() {
                assert!(eq(g, w), "{what}, team {k}, site {s}");
            }
            let panels = std::slice::from_ref(p);
            let schedule = Schedule::fixed(plan_panels(panels, 3, stat.reach()), 3, 3 * k);
            let got = scan_panels(panels, &schedule, stat, &AtomicUsize::new(0), None);
            for (s, (g, w)) in got[0].iter().zip(&alone).enumerate() {
                assert!(eq(g, w), "{what}, team {k}, chunked, site {s}");
            }
        }
    }

    #[test]
    fn every_engine_on_teams_equals_one_thread() {
        let _serial = crate::testutil::many_threads();
        // XP-EHH, XP-nSL, both and Rsb (`IncrementalPops`), iHH12
        // (`IncrementalTop`: its largest families, with families beyond
        // `HELD` and stale cores at these sizes), unphased iHS and nSL
        // (`IncrementalGeno`, three symbols over individuals), unphased XP
        // and Rsb (`IncrementalGenoPops`).
        let xp = |extend, max_gap_bp, unphased| XpParams {
            cutoff: 0.05,
            extend,
            nsl: matches!(extend, Reach::Sites(_)),
            gaps: Gaps::new(20_000.0, max_gap_bp),
            alt: false,
            wagh: false,
            unphased,
        };
        let joint = XpJoint {
            xpehh: xp(Reach::Bp(2_000_000), Some(48_000), false),
            xpnsl: xp(Reach::Sites(20), None, false),
        };
        let unphased_joint = XpJoint {
            xpehh: xp(Reach::Bp(2_000_000), Some(48_000), true),
            xpnsl: xp(Reach::Sites(20), None, true),
        };
        let rsb = RsbParams {
            cutoff: 0.05,
            extend: Reach::Bp(2_000_000),
            gaps: Gaps::new(20_000.0, Some(48_000)),
            unphased: false,
        };
        let ihh12 = Ihh12Params {
            cutoff: 0.05,
            max_extend_bp: 2_000_000,
            gaps: Gaps::new(20_000.0, Some(48_000)),
            alt: false,
        };
        let unphased = |nsl, extend| UnphasedParams {
            cutoff: 0.05,
            nsl,
            extend,
            gaps: Gaps::new(20_000.0, Some(48_000)),
            alt: false,
            maf: 0.0,
        };
        // Bit for bit (an EHH without pairs is NaN in some integrators).
        let bits = |l: &Locus| {
            [l.ihh1_left, l.ihh1_right, l.ihh0_left, l.ihh0_right]
                .map(|x| (x.to_bits(), l.truncated))
        };
        let identical = |g: &Locus, w: &Locus| bits(g) == bits(w);
        let pair =
            |g: &(Locus, Locus), w: &(Locus, Locus)| identical(&g.0, &w.0) && identical(&g.1, &w.1);
        let triple = |g: &(Locus, Locus, Locus), w: &(Locus, Locus, Locus)| {
            identical(&g.0, &w.0) && identical(&g.1, &w.1) && identical(&g.2, &w.2)
        };
        let with_rsb = XpJointRsb {
            xpehh: joint.xpehh,
            xpnsl: joint.xpnsl,
            rsb,
        };
        for (seed, m, nsites) in [
            (1, 40, 200),
            (2, 6, 120),
            (3, 102, 300),
            (4, 4, 60),
            (5, 260, 150),
        ] {
            let mut p = random_panel(seed, m, nsites);
            let what = |s: &str| format!("seed {seed}, m {m}, {s}");
            same_on_teams(&p, &ihh12, &what("iHH12"), identical);
            same_on_teams(
                &p,
                &unphased(false, Reach::Bp(2_000_000)),
                &what("unphased iHS"),
                identical,
            );
            same_on_teams(
                &p,
                &unphased(true, Reach::Sites(20)),
                &what("unphased nSL"),
                identical,
            );
            for split in [1, m / 2, m - 1] {
                p.split = Some(split);
                let what = |s: &str| format!("seed {seed}, m {m}, split {split}, {s}");
                same_on_teams(&p, &joint.xpehh, &what("XP-EHH"), identical);
                same_on_teams(&p, &joint.xpnsl, &what("XP-nSL"), identical);
                same_on_teams(&p, &joint, &what("XP joint"), pair);
                same_on_teams(&p, &rsb, &what("Rsb"), identical);
                for xp in [joint.xpehh, joint.xpnsl] {
                    let pair_rsb = XpRsb { xp, rsb };
                    same_on_teams(&p, &pair_rsb, &what("XP and Rsb"), pair);
                }
                same_on_teams(&p, &with_rsb, &what("XP joint and Rsb"), triple);
            }
            // Unphased XP: populations of whole individuals.
            for split in [2, m / 4 * 2, m - 2] {
                p.split = Some(split);
                let what = |s: &str| format!("seed {seed}, m {m}, split {split}, {s}");
                let u = &unphased_joint;
                same_on_teams(&p, &u.xpehh, &what("unphased XP-EHH"), identical);
                same_on_teams(&p, &u.xpnsl, &what("unphased XP-nSL"), identical);
                same_on_teams(&p, u, &what("unphased XP joint"), pair);
                let rsb = RsbParams {
                    unphased: true,
                    ..rsb
                };
                same_on_teams(&p, &rsb, &what("unphased Rsb"), identical);
                for xp in [u.xpehh, u.xpnsl] {
                    let pair_rsb = XpRsb { xp, rsb };
                    same_on_teams(&p, &pair_rsb, &what("unphased XP and Rsb"), pair);
                }
                let all = XpJointRsb {
                    xpehh: u.xpehh,
                    xpnsl: u.xpnsl,
                    rsb,
                };
                same_on_teams(&p, &all, &what("unphased XP joint and Rsb"), triple);
            }
        }
    }
}
