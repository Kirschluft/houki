//! The PBWT column update (Durbin 2014, Algorithm 2) over an `Alphabet`:
//! haplotypes by allele, with or without two populations, or individuals
//! by genotype. One pass over the previous order writes the new column and
//! the prefix counts the incremental engines read (src/incremental/); a
//! team of threads runs the same pass block by block (src/team.rs: phase 1
//! `summarise`, phase 2 `place`). On x86-64 with AVX2 both take the pass of
//! src/pass.rs in its place, which gives the same.

use crate::panel::{Panel, row_allele};
#[cfg(target_arch = "x86_64")]
use crate::pass::{self, Pass, Symbols, pass};

/// What a PBWT pass sorts and counts.
pub trait Alphabet: Copy + Send + Sync {
    /// 2 (alleles of haplotypes) or 3 (genotypes of individuals).
    const SYMBOLS: usize;
    /// Whether the first population is counted along the order (XP).
    const FIRST: bool;
    /// The alphabet of panel `p`.
    fn of(p: &Panel) -> Self;
    /// The sequences sorted: haplotypes or individuals.
    fn seqs(p: &Panel) -> usize;
    /// Sequence `s`'s symbol in panel row `row`.
    fn symbol(row: &[u64], s: usize) -> u8;
    /// The sequences with each symbol at `site`.
    fn counts(p: &Panel, site: usize) -> [usize; 3];
    /// Whether sequence `s` is of the first population (`FIRST` only).
    #[inline(always)]
    fn first(self, s: u32) -> bool {
        s < self.split()
    }
    /// The first population's sequences: those below this (0: not kept).
    #[inline(always)]
    fn split(self) -> u32 {
        0
    }
}

/// Haplotypes by allele: iHS, nSL, iHH12, H12.
#[derive(Clone, Copy, Debug)]
pub struct Haplotypes;

impl Alphabet for Haplotypes {
    const SYMBOLS: usize = 2;
    const FIRST: bool = false;
    fn of(_p: &Panel) -> Haplotypes {
        Haplotypes
    }
    fn seqs(p: &Panel) -> usize {
        p.m
    }
    #[inline(always)]
    fn symbol(row: &[u64], s: usize) -> u8 {
        row_allele(row, s)
    }
    #[inline(always)]
    fn counts(p: &Panel, site: usize) -> [usize; 3] {
        let n1 = p.n1[site] as usize;
        [p.m - n1, n1, 0]
    }
}

/// Haplotypes by allele, with the prefix counts of the first population
/// (haplotypes below `Panel::split`): XP-EHH, XP-nSL.
#[derive(Clone, Copy, Debug)]
pub struct TwoPops {
    pub split: u32,
}

impl Alphabet for TwoPops {
    const SYMBOLS: usize = 2;
    const FIRST: bool = true;
    fn of(p: &Panel) -> TwoPops {
        let split = p
            .split
            .expect("XP-EHH reads two populations (Panel::split)");
        TwoPops {
            split: split as u32,
        }
    }
    fn seqs(p: &Panel) -> usize {
        p.m
    }
    #[inline(always)]
    fn symbol(row: &[u64], s: usize) -> u8 {
        row_allele(row, s)
    }
    #[inline(always)]
    fn counts(p: &Panel, site: usize) -> [usize; 3] {
        Haplotypes::counts(p, site)
    }
    #[inline(always)]
    fn split(self) -> u32 {
        self.split
    }
}

/// Individuals by genotype, haplotypes 2i and 2i + 1 being individual i's,
/// with the prefix counts of the first population (individuals below half
/// of `Panel::split`): unphased XP-EHH, XP-nSL.
#[derive(Clone, Copy, Debug)]
pub struct IndividualPops {
    pub split: u32,
}

impl Alphabet for IndividualPops {
    const SYMBOLS: usize = 3;
    const FIRST: bool = true;
    fn of(p: &Panel) -> IndividualPops {
        let split = p
            .split
            .expect("XP-EHH reads two populations (Panel::split)");
        debug_assert!(split.is_multiple_of(2), "individuals: two haplotypes each");
        IndividualPops {
            split: (split / 2) as u32,
        }
    }
    fn seqs(p: &Panel) -> usize {
        Individuals::seqs(p)
    }
    #[inline(always)]
    fn symbol(row: &[u64], i: usize) -> u8 {
        Individuals::symbol(row, i)
    }
    #[inline(always)]
    fn counts(p: &Panel, site: usize) -> [usize; 3] {
        Individuals::counts(p, site)
    }
    #[inline(always)]
    fn split(self) -> u32 {
        self.split
    }
}

/// Individuals by genotype, haplotypes 2i and 2i + 1 being individual i's:
/// unphased iHS and nSL.
#[derive(Clone, Copy, Debug)]
pub struct Individuals;

impl Alphabet for Individuals {
    const SYMBOLS: usize = 3;
    const FIRST: bool = false;
    fn of(p: &Panel) -> Individuals {
        debug_assert!(p.m.is_multiple_of(2), "individuals: two haplotypes each");
        Individuals
    }
    fn seqs(p: &Panel) -> usize {
        p.m / 2
    }
    /// The sum of the individual's two alleles.
    #[inline(always)]
    fn symbol(row: &[u64], i: usize) -> u8 {
        row_allele(row, 2 * i) + row_allele(row, 2 * i + 1)
    }
    /// From the column's ones and heterozygotes, by popcount.
    #[inline(always)]
    fn counts(p: &Panel, site: usize) -> [usize; 3] {
        let hets = p.hets(site) as usize;
        let twos = (p.n1[site] as usize - hets) / 2;
        [p.m / 2 - hets - twos, hets, twos]
    }
}

/// Prefix counts over the previous order: of symbol 1 and of symbol 2.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub ones: u32,
    pub twos: u32,
}

/// Where a block's prefix counts go, one entry per position: the counts
/// over the positions before it and the block's up to it. `twos` is empty
/// for haplotypes.
pub struct PrefixOut<'a> {
    pub ones: &'a mut [u32],
    pub twos: &'a mut [u32],
}

impl PrefixOut<'_> {
    pub fn none() -> PrefixOut<'static> {
        PrefixOut {
            ones: &mut [],
            twos: &mut [],
        }
    }
}

/// The first population's prefix counts along `a`, from `start`: `out[j]`
/// counts `a[..=j]`'s sequences of it. The engines keep them over the new
/// order, where each symbol's sequences are together and in the order they
/// had: those of symbol v among the previous order's first i are a stretch
/// there, whose ends the prefix counts of the symbols give
/// (`team::Prefix::first_of`). So one count serves every symbol, and the
/// pass (`place`) does not know the populations.
#[inline(always)]
pub(crate) fn count_first<A: Alphabet>(alphabet: A, a: &[u32], start: u32, out: &mut [u32]) {
    assert_eq!(a.len(), out.len());
    let mut first = start;
    for (&s, o) in a.iter().zip(out) {
        first += alphabet.first(s) as u32;
        *o = first;
    }
}

/// Where the sequences of one symbol go in the new column, in order.
pub struct Bucket<'a> {
    pub a: &'a mut [u32],
    pub d: &'a mut [u32],
}

/// One block `a`, `d` of the previous order into its entries of the new
/// column (Durbin 2014, Algorithm 2): a sequence of symbol v goes to the
/// next entry of `out[v]`, with the largest d since the last sequence of v
/// (`carry[v]` before the block). Records the prefix counts, from `start`,
/// into `pre`, and gives each position and its symbol to `seen`. Returns
/// how many went to each bucket.
///
/// The symbols' carries and positions are scalars, not arrays indexed by
/// the symbol: arrays stay on the stack, each entry waiting for the last
/// one's stores (perf, 2026-11-19: a third of unphased teams' samples).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn place<A: Alphabet>(
    a: &[u32],
    d: &[u32],
    symbol: impl Fn(usize, u32) -> u8,
    mut seen: impl FnMut(usize, u8),
    carry: [u32; 3],
    out: [Bucket<'_>; 3],
    start: Counts,
    pre: PrefixOut<'_>,
) -> [usize; 3] {
    let n = a.len();
    assert!(d.len() == n && pre.ones.len() == n);
    assert!(A::SYMBOLS == 2 || pre.twos.len() == n);
    let [b0, b1, b2] = out;
    let [mut p0, mut p1, mut p2] = carry;
    let (mut k0, mut k1, mut k2) = (0usize, 0usize, 0usize);
    for j in 0..n {
        let (seq, dk) = (a[j], d[j]);
        p0 = p0.max(dk);
        p1 = p1.max(dk);
        if A::SYMBOLS == 3 {
            p2 = p2.max(dk);
        }
        let v = symbol(j, seq);
        debug_assert!((v as usize) < A::SYMBOLS);
        if v == 0 {
            b0.a[k0] = seq;
            b0.d[k0] = p0;
            k0 += 1;
            p0 = 0;
        } else if A::SYMBOLS == 2 || v == 1 {
            b1.a[k1] = seq;
            b1.d[k1] = p1;
            k1 += 1;
            p1 = 0;
        } else {
            b2.a[k2] = seq;
            b2.d[k2] = p2;
            k2 += 1;
            p2 = 0;
        }
        pre.ones[j] = start.ones + k1 as u32;
        if A::SYMBOLS == 3 {
            pre.twos[j] = start.twos + k2 as u32;
        }
        seen(j, v);
    }
    [k0, k1, k2]
}

/// The link of change boundary `i`, a position of the previous order whose
/// symbol differs from that of the one before it: the largest `d` after the
/// boundary before it, `b`, up to `i` (`before`; None at the step's first,
/// which has no link: more than any core step). `d` is the previous column,
/// `next_d` the new one and `ones` the prefix counts of `place`, from
/// position 1 on.
///
/// With two symbols the link is the new `d` of the entry at `i`, so `d` is
/// not read again: `b - 1` has the symbol of `i` and `b .. i` the other one,
/// so the carry `place` wrote there was reset at `b - 1`. At the step's
/// first boundary it is `place`'s start, `step + 1`. With three symbols
/// that carry can be older than `b`, and `d[b ..= i]` is read.
#[inline(always)]
pub(crate) fn link<A: Alphabet>(
    d: &[u32],
    next_d: &[u32],
    ones: &[u32],
    before: Option<usize>,
    i: usize,
) -> usize {
    if A::SYMBOLS == 2 {
        // Symbol 0's sequences come first, in order, then symbol 1's.
        // `ones[i - 1]` counts the positions before i, which is not 0.
        let n = d.len();
        let k = ones[i - 1] as usize;
        let at = if ones[i] > ones[i - 1] {
            n - ones[n - 1] as usize + k
        } else {
            i - k
        };
        next_d[at] as usize
    } else {
        match before {
            None => usize::MAX,
            Some(b) => d[b..=i].iter().copied().max().unwrap() as usize,
        }
    }
}

/// What phase 1 of a team's pass finds over one block (`summarise`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Summary {
    /// Entries of each symbol.
    pub count: [usize; 3],
    /// Largest `d` after the block's last entry of each symbol, or over the
    /// whole block if it has none: the carry it passes on.
    pub tail: [u32; 3],
    /// Entries of the first population by symbol (`FIRST`).
    pub first: [usize; 3],
}

/// Phase 1 of a team's pass over the block `a`, `d` of the previous order,
/// which starts at position `b0` after a position of symbol `prev`: each
/// position's symbol into `y`, the change boundaries into `changes`, and
/// the block's `Summary`. Scalars, as in `place`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn summarise<A: Alphabet>(
    alphabet: A,
    a: &[u32],
    d: &[u32],
    symbol: impl Fn(u32) -> u8,
    y: &mut [u8],
    mut prev: u8,
    b0: usize,
    changes: &mut Vec<u32>,
) -> Summary {
    let n = a.len();
    assert!(d.len() == n && y.len() == n);
    let (mut t0, mut t1, mut t2) = (0u32, 0u32, 0u32);
    let (mut n0, mut n1, mut n2) = (0usize, 0usize, 0usize);
    let (mut f0, mut f1, mut f2) = (0usize, 0usize, 0usize);
    for j in 0..n {
        let (seq, dk) = (a[j], d[j]);
        let v = symbol(seq);
        y[j] = v;
        t0 = t0.max(dk);
        t1 = t1.max(dk);
        if A::SYMBOLS == 3 {
            t2 = t2.max(dk);
        }
        if v == 0 {
            (t0, n0) = (0, n0 + 1);
        } else if A::SYMBOLS == 2 || v == 1 {
            (t1, n1) = (0, n1 + 1);
        } else {
            (t2, n2) = (0, n2 + 1);
        }
        if A::FIRST {
            let mine = alphabet.first(seq) as usize;
            f0 += mine & (v == 0) as usize;
            f1 += mine & (v == 1) as usize;
            if A::SYMBOLS == 3 {
                f2 += mine & (v == 2) as usize;
            }
        }
        if v != prev {
            changes.push((b0 + j) as u32);
        }
        prev = v;
    }
    Summary {
        count: [n0, n1, n2],
        tail: [t0, t1, t2],
        first: [f0, f1, f2],
    }
}

/// The one-thread pass: the whole previous order `(a, d)` into the new
/// column `(na, nd)`, `counts[v]` sequences of symbol v ordered by symbol;
/// over the previous order the prefix counts (into `pre`, positions 1..=n
/// of the engines' arrays) and the change boundaries, the positions whose
/// symbol differs from the one before. Kept out of line: inlined into a
/// scan driver, its state spilled to the stack.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn partition<A: Alphabet>(
    step: usize,
    symbol: impl Fn(usize) -> u8,
    counts: [usize; 3],
    a: &[u32],
    d: &[u32],
    na: &mut [u32],
    nd: &mut [u32],
    pre: PrefixOut<'_>,
    changes: &mut Vec<u32>,
) {
    let (na0, na) = na.split_at_mut(counts[0]);
    let (na1, na2) = na.split_at_mut(counts[1]);
    let (nd0, nd) = nd.split_at_mut(counts[0]);
    let (nd1, nd2) = nd.split_at_mut(counts[1]);
    changes.clear();
    let mut prev = a.first().map_or(0, |&s| symbol(s as usize));
    let start = step as u32 + 1;
    let placed = place::<A>(
        a,
        d,
        |_, s| symbol(s as usize),
        |j, v| {
            if v != prev {
                changes.push(j as u32);
            }
            prev = v;
        },
        [start; 3],
        [
            Bucket { a: na0, d: nd0 },
            Bucket { a: na1, d: nd1 },
            Bucket { a: na2, d: nd2 },
        ],
        Counts::default(),
        pre,
    );
    assert_eq!(
        placed, counts,
        "the column's sequences of each symbol were given as {counts:?}"
    );
}

/// Prefix and divergence arrays of the current column. After the update to
/// step `k`, `a` lists the sequences sorted by their symbols at steps
/// `k, k-1, ..., 0` (ties in the previous order), and `d[i]` is the first
/// step from which `a[i-1]` and `a[i]` agree up to `k`: `k + 1` if they
/// differ at `k` itself.
///
/// The next column is written straight into `next_a` / `next_d`, each
/// symbol's sequences from where the ones before it end, and `commit`
/// swaps the buffers: no copy-back. The caller passes the column's count of
/// each symbol.
pub struct Pbwt {
    /// The order. Every entry of `a` and `next_a` is below their length at
    /// all times: `pass::pass` reads a row by them unchecked. So they are
    /// private, `with_column` checks what it is given, and a pass only moves
    /// entries of one to the other.
    a: Vec<u32>,
    d: Vec<u32>,
    next_a: Vec<u32>,
    next_d: Vec<u32>,
    /// `update`'s prefix counts and change boundaries, which it discards.
    scratch_ones: Vec<u32>,
    scratch_changes: Vec<u32>,
    /// What the AVX2 pass works in, on a CPU that has it.
    #[cfg(target_arch = "x86_64")]
    symbols: Option<Symbols>,
}

impl Pbwt {
    /// State before step 0, for `m` sequences.
    pub fn new(m: usize) -> Pbwt {
        Pbwt::with_column((0..m as u32).collect(), vec![0; m])
    }

    /// The state with the order `a` and the divergences `d`.
    pub fn with_column(a: Vec<u32>, d: Vec<u32>) -> Pbwt {
        let m = a.len();
        assert!(d.len() == m && a.iter().all(|&s| (s as usize) < m));
        Pbwt {
            a,
            d,
            next_a: vec![0; m],
            next_d: vec![0; m],
            scratch_ones: Vec::new(),
            scratch_changes: Vec::new(),
            #[cfg(target_arch = "x86_64")]
            symbols: Symbols::detect(),
        }
    }

    /// The sequences in the column's order.
    #[inline(always)]
    pub fn order(&self) -> &[u32] {
        &self.a
    }

    /// The column's divergences, by place in the order.
    #[inline(always)]
    pub fn divergences(&self) -> &[u32] {
        &self.d
    }

    /// Advance haplotypes to column `step`; `allele(hap)` is hap's allele
    /// there, and `n1` the number of haplotypes with allele 1.
    #[inline]
    pub fn update(&mut self, step: usize, allele: impl Fn(usize) -> u8, n1: usize) {
        let mut ones = std::mem::take(&mut self.scratch_ones);
        let mut changes = std::mem::take(&mut self.scratch_changes);
        ones.resize(self.a.len() + 1, 0);
        self.prepare(step, allele, n1, &mut ones, &mut changes);
        self.commit();
        self.scratch_ones = ones;
        self.scratch_changes = changes;
    }

    /// The first half of `update`, for haplotypes: partition into the new
    /// order, recording over the previous order the prefix counts of the new
    /// allele (`ones`, m + 1 of them) and the positions where it differs
    /// from the one before (`changes`). `a` and `d` keep the previous column
    /// until `commit`.
    #[inline]
    pub fn prepare(
        &mut self,
        step: usize,
        allele: impl Fn(usize) -> u8,
        n1: usize,
        ones: &mut [u32],
        changes: &mut Vec<u32>,
    ) {
        let m = self.a.len();
        let n0 = m.checked_sub(n1).expect("more ones than haplotypes");
        ones[0] = 0;
        let pre = PrefixOut {
            ones: &mut ones[1..=m],
            ..PrefixOut::none()
        };
        self.prepare_in::<Haplotypes>(step, allele, [n0, n1, 0], pre, changes);
    }

    /// `prepare` over alphabet `A`, `counts[v]` sequences having
    /// symbol v; the prefix counts go to `pre` (positions 1..=n).
    #[inline]
    pub fn prepare_in<A: Alphabet>(
        &mut self,
        step: usize,
        symbol: impl Fn(usize) -> u8,
        counts: [usize; 3],
        pre: PrefixOut<'_>,
        changes: &mut Vec<u32>,
    ) {
        let Pbwt {
            a,
            d,
            next_a,
            next_d,
            ..
        } = self;
        partition::<A>(step, symbol, counts, a, d, next_a, next_d, pre, changes);
    }

    /// `prepare_in` from the packed row of a panel, with the links of the
    /// change boundaries (`list_links`).
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn prepare_row<A: Alphabet>(
        &mut self,
        step: usize,
        row: &[u64],
        counts: [usize; 3],
        pre: PrefixOut<'_>,
        changes: &mut Vec<u32>,
        links: &mut Vec<u32>,
    ) {
        #[cfg(target_arch = "x86_64")]
        if let Some(y) = &mut self.symbols {
            let p = Pass {
                a: &self.a,
                d: &self.d,
                na: &mut self.next_a,
                nd: &mut self.next_d,
                y,
                changes,
                links,
            };
            // SAFETY: the entries of `a` are below its length.
            unsafe { pass::<A, true>(step, row, counts, pre, p) };
            return;
        }
        let ones = &mut *pre.ones;
        let pre = PrefixOut { ones, ..pre };
        self.prepare_in::<A>(step, |s| A::symbol(row, s), counts, pre, changes);
        self.list_links::<A>(step, ones, changes, links);
    }

    /// `link` of every boundary of the column being prepared, `ones` being
    /// `prepare_in`'s counts; at the first one, `step + 1`, which is above
    /// every core.
    pub fn list_links<A: Alphabet>(
        &self,
        step: usize,
        ones: &[u32],
        changes: &[u32],
        links: &mut Vec<u32>,
    ) {
        let (d, next_d) = (&self.d[..], &self.next_d[..]);
        links.clear();
        let mut before = None;
        links.extend(changes.iter().map(|&i| {
            let i = i as usize;
            let l = link::<A>(d, next_d, ones, before, i).min(step + 1);
            before = Some(i);
            l as u32
        }));
    }

    /// `update` from the packed row of a panel.
    pub fn update_row(&mut self, step: usize, row: &[u64], n1: usize) {
        #[cfg(target_arch = "x86_64")]
        if let Some(y) = &mut self.symbols {
            let m = self.a.len();
            let n0 = m.checked_sub(n1).expect("more ones than haplotypes");
            let p = Pass {
                a: &self.a,
                d: &self.d,
                na: &mut self.next_a,
                nd: &mut self.next_d,
                y,
                changes: &mut self.scratch_changes,
                links: &mut Vec::new(),
            };
            let none = PrefixOut::none();
            // SAFETY: the entries of `a` are below its length.
            unsafe { pass::<Haplotypes, false>(step, row, [n0, n1, 0], none, p) };
            self.commit();
            return;
        }
        self.update(step, |h| row_allele(row, h), n1);
    }

    /// `count_first` over the new order, between `prepare` and `commit`.
    #[inline(always)]
    pub fn count_first<A: Alphabet>(&self, alphabet: A, out: &mut [u32]) {
        #[cfg(target_arch = "x86_64")]
        if let Some(cpu) = &self.symbols {
            // SAFETY: having `Symbols` proves that the CPU runs it.
            unsafe { pass::count_first(alphabet.split(), &self.next_a, 0, out, cpu) };
            return;
        }
        count_first(alphabet, &self.next_a, 0, out);
    }

    /// The new column's `d`, between `prepare` and `commit`.
    #[cfg(test)]
    #[inline(always)]
    pub(crate) fn next_d(&self) -> &[u32] {
        &self.next_d
    }

    /// The second half: the new column replaces the previous one.
    #[inline]
    pub fn commit(&mut self) {
        std::mem::swap(&mut self.a, &mut self.next_a);
        std::mem::swap(&mut self.d, &mut self.next_d);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{Counted, columns, counts_of, packed_row, portable};

    #[test]
    fn prepare_and_commit_equal_update() {
        for (seed, m) in [(4, 2), (5, 9), (6, 70)] {
            let x = columns(seed, m, 40);
            let (mut one, mut two) = (Pbwt::new(m), Pbwt::new(m));
            let (mut ones, mut changes) = (vec![0u32; m + 1], Vec::new());
            for (k, col) in x.iter().enumerate() {
                let before = two.a.clone();
                two.prepare(
                    k,
                    |h| col[h],
                    col.iter().filter(|&&v| v == 1).count(),
                    &mut ones,
                    &mut changes,
                );
                // Over the previous order: prefix counts and change points.
                let y: Vec<u8> = before.iter().map(|&h| col[h as usize]).collect();
                for i in 0..m {
                    assert_eq!(ones[i + 1] - ones[i], y[i] as u32);
                }
                let want: Vec<u32> = (1..m as u32)
                    .filter(|&i| y[i as usize - 1] != y[i as usize])
                    .collect();
                assert_eq!(changes, want, "step {k}, m {m}");
                assert_eq!(ones[m] as usize, y.iter().filter(|&&v| v == 1).count());
                two.commit();
                one.update(k, |h| col[h], col.iter().filter(|&&v| v == 1).count());
                assert_eq!((&two.a, &two.d), (&one.a, &one.d), "step {k}, m {m}");
            }
        }
    }

    /// Steps from packed rows (`prepare_row` and `update_row`, on a CPU with
    /// AVX2 the pass of src/pass.rs) equal those from single symbols, over
    /// scans of every alphabet and of every width up to 140.
    #[test]
    fn rows_give_what_their_symbols_give() {
        fn check<A: Alphabet>(x: &[Vec<u8>], n: usize) {
            let (mut one, mut two) = (Pbwt::new(n), Pbwt::new(n));
            let (mut alone_one, mut alone_two) = (Pbwt::new(n), Pbwt::new(n));
            let (mut v, mut w) = (Counted::new::<A>(n), Counted::new::<A>(n));
            let (mut c, mut e, mut l, mut k) = (vec![], vec![], vec![], vec![]);
            for (step, col) in x.iter().enumerate() {
                let counts = counts_of(col);
                one.prepare_in::<A>(step, |s| col[s], counts, v.out(0..n), &mut c);
                one.list_links::<A>(step, &v.ones, &c, &mut l);
                let row = packed_row(col, A::SYMBOLS);
                two.prepare_row::<A>(step, &row, counts, w.out(0..n), &mut e, &mut k);
                assert_eq!((&c, &v), (&e, &w), "step {step}, n {n}");
                assert_eq!(l, k, "links, step {step}, n {n}");
                one.commit();
                two.commit();
                assert_eq!((&one.a, &one.d), (&two.a, &two.d), "step {step}, n {n}");
                if A::SYMBOLS == 2 {
                    alone_one.update(step, |s| col[s], counts[1]);
                    alone_two.update_row(step, &row, counts[1]);
                    for p in [&alone_one, &alone_two] {
                        assert_eq!((&p.a, &p.d), (&one.a, &one.d), "step {step}, n {n}");
                    }
                }
            }
        }
        for (seed, n) in (1..=140)
            .map(|n| (n as u64, n))
            .chain([(1, 700), (2, 1001)])
        {
            let h = columns(seed, 2 * n, 30);
            let mut alleles: Vec<Vec<u8>> = h.iter().map(|col| col[..n].to_vec()).collect();
            let mut genotypes: Vec<Vec<u8>> = h
                .iter()
                .map(|col| (0..n).map(|i| col[2 * i] + col[2 * i + 1]).collect())
                .collect();
            for x in [&mut alleles, &mut genotypes] {
                // Repeated and constant columns too.
                let more: Vec<Vec<u8>> = x.iter().step_by(3).cloned().collect();
                x.extend(more);
                x.extend([vec![0; n], vec![1; n]]);
                x.extend(h.iter().map(|col| col[..n].to_vec()));
            }
            check::<Haplotypes>(&alleles, n);
            check::<Individuals>(&genotypes, n);
        }
    }

    // The AVX2 pass writes unchecked, so its own check of the counts has to
    // catch this. The portable pass may stop at a bucket's end before its.
    #[test]
    fn a_wrong_count_for_a_row_is_caught() {
        let run = || Pbwt::new(3).update_row(0, &[0b010], 2);
        let panic = std::panic::catch_unwind(run).expect_err("the count was taken");
        #[cfg(target_arch = "x86_64")]
        if crate::pass::Symbols::detect().is_some() {
            // The portable pass's `assert_eq` puts its own words first.
            let said = panic.downcast_ref::<String>().unwrap();
            let own = "the column's sequences of each symbol were given as";
            assert!(said.starts_with(own), "{said}");
        }
        #[cfg(not(target_arch = "x86_64"))]
        drop(panic);
    }

    #[test]
    #[should_panic]
    fn a_wrong_count_for_a_row_is_caught_by_the_portable_pass() {
        portable(|| Pbwt::new(3).update_row(0, &[0b010], 2));
    }

    #[test]
    #[should_panic]
    fn an_order_beyond_the_sequences_is_refused() {
        Pbwt::with_column(vec![0, 3, 1], vec![0; 3]);
    }

    #[test]
    fn links_equal_the_slice_maxima() {
        fn check<A: Alphabet>(x: &[Vec<u8>], n: usize) {
            let mut pb = Pbwt::new(n);
            let (mut ones, mut twos, mut changes) = (vec![0; n + 1], vec![0; n + 1], Vec::new());
            for (step, col) in x.iter().enumerate() {
                let mut counts = [0; 3];
                for &v in col {
                    counts[v as usize] += 1;
                }
                let pre = PrefixOut {
                    ones: &mut ones[1..],
                    twos: if A::SYMBOLS == 3 {
                        &mut twos[1..]
                    } else {
                        &mut []
                    },
                };
                pb.prepare_in::<A>(step, |s| col[s], counts, pre, &mut changes);
                let mut before = None;
                for &i in &changes {
                    let i = i as usize;
                    let got = link::<A>(&pb.d, pb.next_d(), &ones[1..], before, i);
                    match before {
                        // The first boundary links to every core: cores
                        // are at most `step`.
                        None => assert!(got > step, "step {step}, n {n}, i {i}: {got}"),
                        Some(b) => {
                            let want = *pb.d[b..=i].iter().max().unwrap() as usize;
                            assert_eq!(got, want, "step {step}, n {n}, i {i}");
                        }
                    }
                    before = Some(i);
                }
                pb.commit();
            }
        }
        // Columns repeated in places, so that whole runs have d = 0 (link 0).
        for (seed, n) in [(1, 2), (2, 9), (3, 35), (4, 70), (5, 200)] {
            let h = columns(seed, 2 * n, 40);
            let alleles: Vec<Vec<u8>> = h.iter().map(|col| col[..n].to_vec()).collect();
            let genotypes: Vec<Vec<u8>> = h
                .iter()
                .map(|col| (0..n).map(|i| col[2 * i] + col[2 * i + 1]).collect())
                .collect();
            for x in [alleles, genotypes] {
                let repeated: Vec<Vec<u8>> =
                    x.iter().flat_map(|c| [c.clone(), c.clone()]).collect();
                for x in [x, repeated] {
                    if x.iter().flatten().all(|&v| v < 2) {
                        check::<Haplotypes>(&x, n);
                    }
                    check::<Individuals>(&x, n);
                }
            }
        }
    }

    #[test]
    #[should_panic]
    fn a_wrong_count_of_ones_is_caught() {
        let mut pb = Pbwt::new(3);
        pb.update(0, |h| (h == 1) as u8, 2);
    }

    #[test]
    fn ternary_update_matches_sorting_by_reversed_prefix() {
        // Genotypes: the sum of two binary columns' neighbouring entries.
        for (seed, n) in [(1, 1), (2, 5), (3, 35), (4, 70)] {
            let h = columns(seed, 2 * n, 40);
            let x: Vec<Vec<u8>> = h
                .iter()
                .map(|col| (0..n).map(|i| col[2 * i] + col[2 * i + 1]).collect())
                .collect();
            let mut pb = Pbwt::new(n);
            let (mut ones, mut twos, mut changes) = (vec![0; n + 1], vec![0; n + 1], Vec::new());
            for k in 0..x.len() {
                let before = pb.a.clone();
                let mut counts = [0; 3];
                for &g in &x[k] {
                    counts[g as usize] += 1;
                }
                let pre = PrefixOut {
                    ones: &mut ones[1..],
                    twos: &mut twos[1..],
                };
                pb.prepare_in::<Individuals>(k, |i| x[k][i], counts, pre, &mut changes);
                let y: Vec<u8> = before.iter().map(|&i| x[k][i as usize]).collect();
                for i in 0..n {
                    assert_eq!(ones[i + 1] - ones[i], (y[i] == 1) as u32);
                    assert_eq!(twos[i + 1] - twos[i], (y[i] == 2) as u32);
                }
                let want: Vec<u32> = (1..n as u32)
                    .filter(|&i| y[i as usize - 1] != y[i as usize])
                    .collect();
                assert_eq!(changes, want);
                pb.commit();
                let key = |i: usize| (0..=k).rev().map(|j| x[j][i]).collect::<Vec<u8>>();
                let mut want: Vec<u32> = (0..n as u32).collect();
                want.sort_by_key(|&i| key(i as usize));
                assert_eq!(pb.a, want, "step {k}, n {n}");
                for i in 1..n {
                    let (p, q) = (pb.a[i - 1] as usize, pb.a[i] as usize);
                    let mut from = k + 1;
                    while from > 0 && x[from - 1][p] == x[from - 1][q] {
                        from -= 1;
                    }
                    assert_eq!(pb.d[i] as usize, from, "step {k}, n {n}, i {i}");
                }
            }
        }
    }

    #[test]
    fn update_matches_sorting_by_reversed_prefix() {
        for (seed, m) in [(1, 2), (2, 9), (3, 70)] {
            let x = columns(seed, m, 40);
            let mut pb = Pbwt::new(m);
            for k in 0..x.len() {
                pb.update(k, |h| x[k][h], x[k].iter().filter(|&&v| v == 1).count());
                // Alleles at k, k-1, ..., 0; a stable sort keeps index order
                // among equal prefixes, as the PBWT does.
                let key = |h: usize| (0..=k).rev().map(|j| x[j][h]).collect::<Vec<u8>>();
                let mut want: Vec<u32> = (0..m as u32).collect();
                want.sort_by_key(|&h| key(h as usize));
                assert_eq!(pb.a, want, "a at step {k}, m = {m}");
                for i in 1..m {
                    let (h, g) = (pb.a[i - 1] as usize, pb.a[i] as usize);
                    let first = (0..=k + 1)
                        .rev()
                        .take_while(|&j| j == k + 1 || x[j][h] == x[j][g])
                        .last()
                        .unwrap();
                    assert_eq!(pb.d[i] as usize, first, "d[{i}] at step {k}, m = {m}");
                }
            }
        }
    }
}
