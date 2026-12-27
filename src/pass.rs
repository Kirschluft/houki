//! The PBWT pass with AVX2, eight sequences at a time, from a packed row:
//! what `pbwt::place` and `pbwt::summarise` compute, for one thread
//! (`pass`) and for a team's block (`count_block`, `place_block`). In
//! three parts:
//!
//! 1. `read` gathers the symbols of the sequences in their sorted order into
//!    bit masks, writes the prefix counts from a table of the 256 masks of
//!    eight, and lists the change boundaries, the bits of `y ^ (y << 1)`;
//! 2. `split` moves the order and the divergences to their symbol's part of
//!    the new column, eight at a time, those of one block that go to one
//!    symbol packed together by a table;
//! 3. `join` corrects the divergences, which change only where a run of one
//!    symbol starts: there the new one is the largest since the symbol's
//!    last sequence. With two symbols that is also the boundary's link, and
//!    with three it comes with it, so the links are listed beside the
//!    boundaries.
//!
//! Every write outside a vector's lanes in use is masked off: a team's
//! blocks meet inside a vector.

use crate::pbwt::{Alphabet, Counts, PrefixOut, Summary};
use std::arch::x86_64::*;

/// By mask of eight: the lanes set and then the others, both in order (`pack`), and the
/// number of them up to each lane (`upto`).
struct Tables {
    pack: [[u8; 8]; 256],
    upto: [[u8; 8]; 256],
}

static TABLES: Tables = {
    let mut t = Tables {
        pack: [[0; 8]; 256],
        upto: [[0; 8]; 256],
    };
    let mut m = 0;
    while m < 256 {
        let (mut k, mut i) = (0, 0);
        while i < 8 {
            if m >> i & 1 == 1 {
                t.pack[m][k] = i as u8;
                k += 1;
            }
            t.upto[m][i] = k as u8;
            i += 1;
        }
        i = 0;
        while i < 8 {
            if m >> i & 1 == 0 {
                t.pack[m][k] = i as u8;
                k += 1;
            }
            i += 1;
        }
        m += 1;
    }
    t
};

/// `FIRST[8 - n ..]`: the first n lanes; `FIRST[16 - n ..]`: the last n.
static FIRST: [i32; 24] = {
    let mut t = [0; 24];
    let mut i = 0;
    while i < 8 {
        t[i] = -1;
        t[16 + i] = -1;
        i += 1;
    }
    t
};

#[cfg(test)]
thread_local! {
    static PORTABLE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run `f` with the portable pass in the scans this thread starts.
#[cfg(test)]
pub fn portable<T>(f: impl FnOnce() -> T) -> T {
    let before = PORTABLE.replace(true);
    let out = f();
    PORTABLE.set(before);
    out
}

/// The symbols in sorted order, a bit each. Every function here takes one,
/// and only `detect` makes one: having it proves that the CPU runs them.
pub struct Symbols {
    ones: Vec<u64>,
    twos: Vec<u64>,
    /// Those of the first population (`count_block` only).
    first: Vec<u64>,
}

impl Symbols {
    /// None if this CPU lacks a feature that the module uses.
    pub fn detect() -> Option<Symbols> {
        #[cfg(test)]
        if PORTABLE.get() {
            return None;
        }
        let has = is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("popcnt")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("bmi2")
            && is_x86_feature_detected!("lzcnt");
        has.then(|| Symbols {
            ones: Vec::new(),
            twos: Vec::new(),
            first: Vec::new(),
        })
    }

    /// Room for `n` symbols of alphabet `A`.
    #[inline(always)]
    fn size<A: Alphabet>(&mut self, n: usize, first: bool) {
        let words = n.div_ceil(64);
        self.ones.resize(words, 0);
        self.twos.resize(if A::SYMBOLS == 3 { words } else { 0 }, 0);
        self.first.resize(if first { words } else { 0 }, 0);
    }
}

/// The previous column, the new one, and what a pass lists: the change
/// boundaries, and with `SPLITS` their links.
pub struct Pass<'a> {
    pub a: &'a [u32],
    pub d: &'a [u32],
    pub na: &'a mut [u32],
    pub nd: &'a mut [u32],
    pub y: &'a mut Symbols,
    pub changes: &'a mut Vec<u32>,
    pub links: &'a mut Vec<u32>,
}

/// The pass of `step` over the sequences of `row`, `counts[v]` of symbol v.
/// With `SPLITS` it gives what the splits read: the prefix counts (into
/// `pre`) and the links.
///
/// # Safety
/// Every entry of `p.a` is below `p.a.len()`.
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
pub unsafe fn pass<A: Alphabet, const SPLITS: bool>(
    step: usize,
    row: &[u64],
    counts: [usize; 3],
    pre: PrefixOut<'_>,
    p: Pass<'_>,
) {
    let n = p.a.len();
    assert!(p.d.len() == n && p.na.len() == n && p.nd.len() == n);
    assert!(n < 1 << 30 && row.len() * 64 >= n * (A::SYMBOLS - 1));
    assert!(counts.iter().sum::<usize>() == n);
    if SPLITS {
        assert_sized::<A>(&pre, n);
    }
    p.y.size::<A>(n, false);
    if SPLITS {
        p.links.clear();
        p.links.reserve(n);
    }
    // SAFETY: `a`'s entries are the caller's word, and `row` has a symbol
    // for each number below n.
    let found = unsafe { read::<A, SPLITS, false>(0, row, p.a, None, pre, p.y, p.changes) };
    assert!(
        found == [counts[1], counts[2]],
        "the column's sequences of each symbol were given as {counts:?}"
    );
    if n == 0 {
        return;
    }
    let to = To {
        a: p.na.as_mut_ptr(),
        d: p.nd.as_mut_ptr(),
        at: [0, counts[0], counts[0] + counts[1]],
    };
    let carry = [step as u32 + 1; 3];
    // SAFETY: `y` has `counts[v]` of symbol v (just compared), so the three
    // parts fill the new column's n entries; `changes` are `y`'s, fewer than
    // n, and `links` has room for as many.
    unsafe {
        split::<A>(p.a, p.d, p.y, to);
        join::<A, SPLITS>(p.d, p.y, to, carry, p.changes, 0, p.links);
    }
}

/// Every count that alphabet `A` keeps has `n` entries.
#[inline(always)]
fn assert_sized<A: Alphabet>(pre: &PrefixOut<'_>, n: usize) {
    assert!(pre.ones.len() == n);
    assert!(A::SYMBOLS == 2 || pre.twos.len() == n);
}

/// Phase 1 of a team's pass (`pbwt::summarise`) over the block `a`, `d`
/// that starts at position `b0` after a position of symbol `prev`: its
/// symbols into `y`, its change boundaries into `changes`.
///
/// # Safety
/// `row` has a symbol for every entry of `a`.
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2,lzcnt")]
#[allow(clippy::too_many_arguments)]
pub unsafe fn count_block<A: Alphabet>(
    alphabet: A,
    row: &[u64],
    a: &[u32],
    d: &[u32],
    prev: u8,
    b0: usize,
    y: &mut Symbols,
    changes: &mut Vec<u32>,
) -> Summary {
    let n = a.len();
    assert!(d.len() == n && n < 1 << 30);
    y.size::<A>(n, A::FIRST);
    let none = PrefixOut::none();
    // SAFETY: the caller's word.
    let [n1, n2] =
        unsafe { read::<A, false, true>(alphabet.split(), row, a, Some(prev), none, y, changes) };
    for i in changes.iter_mut() {
        *i += b0 as u32;
    }
    let mut out = Summary {
        count: [n - n1 - n2, n1, n2],
        ..Summary::default()
    };
    if A::FIRST {
        for (w, &f) in y.first.iter().enumerate() {
            let two = if A::SYMBOLS == 3 { y.twos[w] } else { 0 };
            for (n, of) in out
                .first
                .iter_mut()
                .zip([!(y.ones[w] | two), y.ones[w], two])
            {
                *n += (f & of).count_ones() as usize;
            }
        }
    }
    for (v, tail) in out.tail.iter_mut().enumerate().take(A::SYMBOLS) {
        // After the last entry of v, or from the start.
        let word = |w: usize| {
            let valid = !0 >> (64 - (n - 64 * w).min(64));
            let two = if A::SYMBOLS == 3 { y.twos[w] } else { 0 };
            valid & [!(y.ones[w] | two), y.ones[w], two][v]
        };
        let from = (0..y.ones.len())
            .rev()
            .find(|&w| word(w) != 0)
            .map_or(0, |w| 64 * w + 64 - word(w).leading_zeros() as usize);
        if from < n {
            // SAFETY: from <= n - 1, the last of `d`.
            *tail = unsafe { largest(d.as_ptr(), from, n - 1) };
        }
    }
    out
}

/// Phase 2 (`pbwt::place`) over the block `a`, `d` from position `b0`, whose
/// symbols and boundaries `count_block` left in `y` and `changes`.
///
/// # Safety
/// `y` and `changes` are as `count_block` left them for this block. The new
/// column has room at `to`, from `to.at[v]` on, for as many entries as the
/// block has of symbol v, and no other thread uses those entries meanwhile.
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
#[allow(clippy::too_many_arguments)]
pub unsafe fn place_block<A: Alphabet>(
    a: &[u32],
    d: &[u32],
    y: &Symbols,
    changes: &[u32],
    b0: usize,
    carry: [u32; 3],
    to: To,
    start: Counts,
    pre: PrefixOut<'_>,
) {
    let n = a.len();
    assert!(d.len() == n && y.ones.len() == n.div_ceil(64));
    assert_sized::<A>(&pre, n);
    if n == 0 {
        return;
    }
    let (y1, y2) = (&y.ones[..], &y.twos[..]);
    prefixes(pre.ones, start.ones, |w| y1[w]);
    if A::SYMBOLS == 3 {
        prefixes(pre.twos, start.twos, |w| y2[w]);
    }
    // The block's first run starts it, whatever is before.
    let changes = match changes {
        [i, rest @ ..] if *i as usize == b0 => rest,
        all => all,
    };
    // SAFETY: the caller's word; without `LINKS` the links are not written.
    unsafe {
        split::<A>(a, d, y, to);
        join::<A, false>(d, y, to, carry, changes, b0, &mut Vec::new());
    }
}

/// `pbwt::count_first` for the sequences below `split`; `_cpu` as the proof
/// that the CPU runs it.
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
pub fn count_first(split: u32, a: &[u32], start: u32, out: &mut [u32], _cpu: &Symbols) {
    let n = a.len();
    assert_eq!(n, out.len());
    let (a, out) = (a.as_ptr(), out.as_mut_ptr());
    let split = _mm256_set1_epi32(split as i32);
    let mut base = _mm256_set1_epi32(start as i32);
    let first = |h: __m256i| _mm256_cmpgt_epi32(split, h);
    let mask = |v: __m256i| _mm256_movemask_ps(_mm256_castsi256_ps(v)) as u8;
    for j in (0..n / 8).map(|b| 8 * b) {
        // SAFETY: j + 8 <= n.
        unsafe { count(out.add(j), &mut base, mask(first(load(a.add(j)))), None) };
    }
    if !n.is_multiple_of(8) {
        let j = n / 8 * 8;
        // SAFETY: the lanes of the mask are the entries from j to n.
        unsafe {
            let some = first_lanes(n % 8);
            let h = _mm256_maskload_epi32(a.add(j).cast(), some);
            let m = mask(_mm256_and_si256(some, first(h)));
            count(out.add(j), &mut base, m, Some(some));
        }
    }
}

/// The running count of the bits of `word`, over the positions of `out`, from
/// `start`.
#[inline]
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
fn prefixes(out: &mut [u32], start: u32, word: impl Fn(usize) -> u64) {
    let mut base = _mm256_set1_epi32(start as i32);
    for (w, out) in out.chunks_mut(64).enumerate() {
        let x = word(w);
        let (size, out) = (out.len(), out.as_mut_ptr());
        for b in 0..size / 8 {
            // SAFETY: entries 8b to 8b + 7 of the chunk.
            unsafe { count(out.add(8 * b), &mut base, (x >> (8 * b)) as u8, None) };
        }
        if !size.is_multiple_of(8) {
            let b = size / 8;
            // SAFETY: from entry 8b on the chunk has size % 8, the lanes of
            // the mask.
            unsafe {
                let some = first_lanes(size % 8);
                count(out.add(8 * b), &mut base, (x >> (8 * b)) as u8, Some(some));
            }
        }
    }
}

/// # Safety
/// The eight entries from `p` on can be read.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn load(p: *const u32) -> __m256i {
    // SAFETY: the caller's word.
    unsafe { _mm256_loadu_si256(p.cast()) }
}

/// # Safety
/// The eight entries from `p` on can be written.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn store(p: *mut u32, v: __m256i) {
    // SAFETY: the caller's word.
    unsafe { _mm256_storeu_si256(p.cast(), v) }
}

/// The first `n` lanes.
///
/// # Safety
/// n <= 8.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn first_lanes(n: usize) -> __m256i {
    debug_assert!(n <= 8);
    // SAFETY: entries 8 - n to 15 - n of 24.
    unsafe { load(FIRST.as_ptr().add(8 - n).cast()) }
}

/// The entry of `table` for mask `m`, a lane each.
#[inline]
#[target_feature(enable = "avx2")]
fn lanes(table: &[[u8; 8]; 256], m: u8) -> __m256i {
    _mm256_cvtepu8_epi32(_mm_cvtsi64_si128(i64::from_le_bytes(table[m as usize])))
}

/// A running count written over the positions: each lane of `base` holds the
/// count so far.
///
/// # Safety
/// The entries from `out` on can be written: eight, or those of `whole`'s
/// lanes.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn count(out: *mut u32, base: &mut __m256i, m: u8, whole: Option<__m256i>) {
    let upto = _mm256_add_epi32(*base, lanes(&TABLES.upto, m));
    *base = _mm256_permutevar8x32_epi32(upto, _mm256_set1_epi32(7));
    // SAFETY: the caller's word.
    unsafe {
        match whole {
            None => store(out, upto),
            Some(some) => _mm256_maskstore_epi32(out.cast(), some, upto),
        }
    }
}

/// Part 1, after a position of symbol `prev` if there is one: the symbols of
/// `a` into `y`, their boundaries into `changes`, with `PREFIX` the counts
/// into `pre` (`assert_sized`), and with `KEEP` the first population, the
/// sequences below `split`, into `y`. Returns the sequences of symbols 1 and 2.
///
/// # Safety
/// `row` has a symbol for every entry of `a`, and with `PREFIX` every count
/// that `A` keeps has as many entries as `a`.
#[inline]
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
unsafe fn read<A: Alphabet, const PREFIX: bool, const KEEP: bool>(
    split: u32,
    row: &[u64],
    a: &[u32],
    prev: Option<u8>,
    pre: PrefixOut<'_>,
    y: &mut Symbols,
    changes: &mut Vec<u32>,
) -> [usize; 2] {
    let n = a.len();
    changes.clear();
    changes.reserve(n + 3);
    let bits: *const i32 = row.as_ptr().cast();
    let split = _mm256_set1_epi32(split as i32);
    let zero = _mm256_setzero_si256();
    let (mut ones, mut twos) = (zero, zero);
    let (o1, o2) = (pre.ones.as_mut_ptr(), pre.twos.as_mut_ptr());
    // Eight positions from j on, or the lanes of `whole`: their symbols'
    // masks, their counts written.
    let mut eight = |j: usize, h: __m256i, whole: Option<__m256i>| -> (u8, u8, u8) {
        // SAFETY: a lane of h is a sequence that `row` has a symbol for, or
        // 0 where `whole` has none, so the gather reads the 32 bits of the
        // row that hold it. The counts have the positions from j on.
        unsafe {
            let valid = match whole {
                None => 0xff,
                Some(some) => _mm256_movemask_ps(_mm256_castsi256_ps(some)) as u8,
            };
            let mask = |v: __m256i| _mm256_movemask_ps(_mm256_castsi256_ps(v)) as u8;
            let (m1, m2);
            if A::SYMBOLS == 2 {
                let w = _mm256_i32gather_epi32::<4>(bits, _mm256_srli_epi32::<5>(h));
                // Bit h % 32 of the word to the lane's top.
                let up = _mm256_andnot_si256(h, _mm256_set1_epi32(31));
                m1 = mask(_mm256_sllv_epi32(w, up)) & valid;
                m2 = 0;
            } else {
                let w = _mm256_i32gather_epi32::<4>(bits, _mm256_srli_epi32::<4>(h));
                // The higher of the two bits to the top, the other below it.
                let up = _mm256_andnot_si256(_mm256_add_epi32(h, h), _mm256_set1_epi32(30));
                let w = _mm256_sllv_epi32(w, up);
                let (x, z) = (mask(w), mask(_mm256_add_epi32(w, w)));
                m1 = (x ^ z) & valid;
                m2 = x & z & valid;
            }
            let mine = if A::FIRST && KEEP {
                mask(_mm256_cmpgt_epi32(split, h)) & valid
            } else {
                0
            };
            if PREFIX {
                count(o1.add(j), &mut ones, m1, whole);
                if A::SYMBOLS == 3 {
                    count(o2.add(j), &mut twos, m2, whole);
                }
            }
            (m1, m2, mine)
        }
    };
    let (mut n1, mut n2) = (0, 0);
    // The symbol before a word's first, as its top bit; position 0 is no
    // change.
    let (mut p1, mut p2) = (0u64, 0u64);
    let out = changes.as_mut_ptr();
    let mut k = 0;
    for w in 0..n.div_ceil(64) {
        let (mut y1, mut y2, mut yf) = (0u64, 0u64, 0u64);
        let from = w * 64;
        let size = (n - from).min(64);
        for b in 0..size / 8 {
            let j = from + 8 * b;
            // SAFETY: j + 8 <= n.
            let (m1, m2, mine) = eight(j, unsafe { load(a.as_ptr().add(j)) }, None);
            y1 |= (m1 as u64) << (8 * b);
            y2 |= (m2 as u64) << (8 * b);
            yf |= (mine as u64) << (8 * b);
        }
        if !size.is_multiple_of(8) {
            let b = size / 8;
            let j = from + 8 * b;
            // SAFETY: the lanes of the mask are the entries from j to n.
            let (m1, m2, mine) = unsafe {
                let some = first_lanes(size % 8);
                let h = _mm256_maskload_epi32(a.as_ptr().add(j).cast(), some);
                eight(j, h, Some(some))
            };
            y1 |= (m1 as u64) << (8 * b);
            y2 |= (m2 as u64) << (8 * b);
            yf |= (mine as u64) << (8 * b);
        }
        y.ones[w] = y1;
        if KEEP && A::FIRST {
            y.first[w] = yf;
        }
        n1 += y1.count_ones() as usize;
        if w == 0 {
            (p1, p2) = match prev {
                None => (y1 << 63, y2 << 63),
                Some(v) => (((v == 1) as u64) << 63, ((v == 2) as u64) << 63),
            };
        }
        let mut ch = y1 ^ (y1 << 1 | p1 >> 63);
        p1 = y1;
        if A::SYMBOLS == 3 {
            y.twos[w] = y2;
            n2 += y2.count_ones() as usize;
            ch |= y2 ^ (y2 << 1 | p2 >> 63);
            p2 = y2;
        }
        if size < 64 {
            ch &= (1 << size) - 1;
        }
        // Four at a time, written before it is known that there are so many:
        // how often a loop of one would go round is hard to predict.
        let end = k + ch.count_ones() as usize;
        while k < end {
            for i in 0..4 {
                // SAFETY: k + i < end + 3 <= n + 3, the capacity.
                unsafe { *out.add(k + i) = from as u32 + ch.trailing_zeros() };
                ch &= ch.wrapping_sub(1);
            }
            k += 4;
        }
        k = end;
    }
    // SAFETY: the first k are written, and k <= n.
    unsafe { changes.set_len(k) };
    [n1, n2]
}

/// The new column, and where in it the first sequence of each symbol goes.
#[derive(Clone, Copy)]
pub struct To {
    pub a: *mut u32,
    pub d: *mut u32,
    pub at: [usize; 3],
}

/// Part 2: the block `a`, `d` of symbols `y` into the new column, the
/// divergences as they were.
///
/// # Safety
/// The new column has room at `to`, from `to.at[v]` on, for the block's
/// entries of symbol v.
#[inline]
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
unsafe fn split<A: Alphabet>(a: &[u32], d: &[u32], y: &Symbols, to: To) {
    let n = a.len();
    let (a, d) = (a.as_ptr(), d.as_ptr());
    let (na, nd) = (to.a, to.d);
    let [mut k0, mut k1, mut k2] = to.at;
    // SAFETY: reads are of entries below n, or masked to them. A write to
    // symbol v's part is as long as the symbols of v it moves, or masked to
    // as many lanes, so it stays within the part (the caller's word).
    // Pointers of masked accesses may lie outside, so they are `wrapping`.
    unsafe {
        let part = |va: __m256i, vd: __m256i, m: u8, k: &mut usize| {
            let size = m.count_ones() as usize;
            let (order, some) = (lanes(&TABLES.pack, m), first_lanes(size));
            let (va, vd) = (
                _mm256_permutevar8x32_epi32(va, order),
                _mm256_permutevar8x32_epi32(vd, order),
            );
            _mm256_maskstore_epi32(na.add(*k).cast(), some, va);
            _mm256_maskstore_epi32(nd.add(*k).cast(), some, vd);
            *k += size;
        };
        // Two symbols, of which m's lanes and the others are packed by one
        // shuffle, m's first; the first `size` lanes move.
        let both =
            |va: __m256i, vd: __m256i, m: u8, size: usize, k0: &mut usize, k1: &mut usize| {
                let ones = m.count_ones() as usize;
                let (order, some) = (lanes(&TABLES.pack, m), first_lanes(ones));
                let rest = _mm256_andnot_si256(some, first_lanes(size));
                let (va, vd) = (
                    _mm256_permutevar8x32_epi32(va, order),
                    _mm256_permutevar8x32_epi32(vd, order),
                );
                _mm256_maskstore_epi32(na.add(*k1).cast(), some, va);
                _mm256_maskstore_epi32(nd.add(*k1).cast(), some, vd);
                // Lane `ones` goes to k0.
                let at = k0.wrapping_sub(ones);
                _mm256_maskstore_epi32(na.wrapping_add(at).cast(), rest, va);
                _mm256_maskstore_epi32(nd.wrapping_add(at).cast(), rest, vd);
                *k1 += ones;
                *k0 = at.wrapping_add(size);
            };
        for w in 0..n.div_ceil(64) {
            let from = w * 64;
            let size = (n - from).min(64);
            let y1 = y.ones[w];
            let y2 = if A::SYMBOLS == 3 { y.twos[w] } else { 0 };
            if size == 64 {
                // A word of one symbol.
                let k = if y1 | y2 == 0 {
                    Some(&mut k0)
                } else if y1 == !0 {
                    Some(&mut k1)
                } else if A::SYMBOLS == 3 && y2 == !0 {
                    Some(&mut k2)
                } else {
                    None
                };
                if let Some(k) = k {
                    for b in 0..8 {
                        store(na.add(*k + 8 * b), load(a.add(from + 8 * b)));
                        store(nd.add(*k + 8 * b), load(d.add(from + 8 * b)));
                    }
                    *k += 64;
                    continue;
                }
            }
            for b in 0..size / 8 {
                let j = from + 8 * b;
                let (m1, m2) = ((y1 >> (8 * b)) as u8, (y2 >> (8 * b)) as u8);
                let (va, vd) = (load(a.add(j)), load(d.add(j)));
                if A::SYMBOLS == 2 {
                    both(va, vd, m1, 8, &mut k0, &mut k1);
                } else {
                    part(va, vd, !(m1 | m2), &mut k0);
                    part(va, vd, m1, &mut k1);
                    part(va, vd, m2, &mut k2);
                }
            }
            let rest = size % 8;
            if rest > 0 {
                let b = size / 8;
                let j = from + 8 * b;
                let (m1, m2) = ((y1 >> (8 * b)) as u8, (y2 >> (8 * b)) as u8);
                let some = first_lanes(rest);
                let va = _mm256_maskload_epi32(a.add(j).cast(), some);
                let vd = _mm256_maskload_epi32(d.add(j).cast(), some);
                if A::SYMBOLS == 2 {
                    both(va, vd, m1, rest, &mut k0, &mut k1);
                } else {
                    part(va, vd, !(m1 | m2) & ((1 << rest) - 1), &mut k0);
                    part(va, vd, m1, &mut k1);
                    part(va, vd, m2, &mut k2);
                }
            }
        }
    }
}

/// The largest of `d[b ..= i]`.
///
/// # Safety
/// b <= i, and those entries can be read.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn largest(d: *const u32, b: usize, i: usize) -> u32 {
    debug_assert!(b <= i);
    // SAFETY: the loop's loads end at j + 8 <= i, and the others are masked
    // to entries from b on. `FIRST` is read at 8 + n, n <= 8, of 24.
    unsafe {
        // The last sixteen, or as many as there are (how many is hard to
        // predict, so without a branch); the ones before by eights.
        let len = i + 1 - b;
        let last = |n: usize, end: usize| {
            let some = load(FIRST.as_ptr().add(8 + n).cast());
            _mm256_maskload_epi32(d.wrapping_add(end).wrapping_sub(8).cast(), some)
        };
        let mut max = _mm256_max_epu32(
            last(len.min(8), i + 1),
            last(len.saturating_sub(8).min(8), i.wrapping_sub(7)),
        );
        let mut j = b;
        while j + 16 <= i {
            max = _mm256_max_epu32(max, load(d.add(j)));
            j += 8;
        }
        let max = _mm_max_epu32(
            _mm256_castsi256_si128(max),
            _mm256_extracti128_si256::<1>(max),
        );
        let max = _mm_max_epu32(max, _mm_shuffle_epi32::<0b01_00_11_10>(max));
        let max = _mm_max_epu32(max, _mm_shuffle_epi32::<0b10_11_00_01>(max));
        _mm_cvtsi128_si32(max) as u32
    }
}

/// Part 3, over a block from position `b0` on, which starts a run whatever
/// is before it, with the largest divergence since the last sequence of each
/// symbol in `carry`; the links into `links` with `LINKS`.
///
/// # Safety
/// As `split`, for the block that `y` holds, which is not empty. `changes`
/// are the boundaries within it (after `b0`), ascending, and with `LINKS`
/// `links` has capacity for as many.
#[inline]
#[target_feature(enable = "avx2,popcnt,bmi1,bmi2")]
unsafe fn join<A: Alphabet, const LINKS: bool>(
    d: &[u32],
    y: &Symbols,
    to: To,
    mut carry: [u32; 3],
    changes: &[u32],
    b0: usize,
    links: &mut Vec<u32>,
) {
    let d = d.as_ptr();
    let link = links.as_mut_ptr();
    let (nd, mut at) = (to.d, to.at);
    // SAFETY: a run is within the block, so its divergences can be read, and
    // it starts where the runs of its symbol before it end in the new
    // column, within the symbol's part.
    unsafe {
        if A::SYMBOLS == 2 {
            // Where the next run of this symbol and of the other starts.
            let v = (y.ones[0] & 1) as usize;
            let (mut mine, mut other) = (at[v], at[1 - v]);
            *nd.add(mine) = carry[v].max(*d);
            let mut b = 0;
            for (r, &i) in changes.iter().enumerate() {
                let i = i as usize - b0;
                let mut max = largest(d, b, i);
                if r == 0 {
                    max = max.max(carry[1 - v]);
                }
                *nd.add(other) = max;
                if LINKS {
                    *link.add(r) = max;
                }
                (mine, other) = (other, mine + (i - b));
                b = i;
            }
        } else {
            let symbol = |i: usize| {
                let one = y.ones[i / 64] >> (i % 64) & 1;
                let two = y.twos[i / 64] >> (i % 64) & 1;
                (one + 2 * two) as usize
            };
            let mut v = symbol(0);
            *nd.add(at[v]) = carry[v].max(*d);
            let mut b = 0;
            for (r, &i) in changes.iter().enumerate() {
                let i = i as usize - b0;
                let max = largest(d, b, i);
                at[v] += i - b;
                carry = carry.map(|c| c.max(max));
                if LINKS {
                    // Of the first, above every core: nothing is before it.
                    *link.add(r) = if r == 0 { carry[v] } else { max };
                }
                // Its last sequence is just before i; d[i] is in the next
                // run's largest.
                carry[v] = 0;
                v = symbol(i);
                *nd.add(at[v]) = carry[v];
                b = i;
            }
        }
        if LINKS {
            links.set_len(changes.len());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pbwt::{Bucket, Haplotypes, IndividualPops, Individuals, TwoPops};
    use crate::pbwt::{Pbwt, place, summarise};
    use crate::testutil::{Counted, Rng, counts_of, packed_row};

    /// Beside every buffer that a pass writes: a write there is an error.
    const PAD: usize = 9;
    const GUARD: u32 = 0xdead_beef;

    /// `n` symbols below `symbols` in sorted order: alone or in runs of up to
    /// `run`, symbol 0 taking `zeros` of 8 runs.
    fn in_order(rng: &mut Rng, n: usize, symbols: u64, run: u64, zeros: u64) -> Vec<u8> {
        let mut y = Vec::new();
        while y.len() < n {
            let v = if rng.next() % 8 < zeros {
                0
            } else {
                rng.next() % symbols
            };
            let len = 1 + rng.next() % run;
            y.extend((0..len).map(|_| v as u8));
        }
        y.truncate(n);
        y
    }

    /// The column that `place` makes of a whole order, and what goes with it.
    struct Want {
        a: Vec<u32>,
        d: Vec<u32>,
        pre: Counted,
        changes: Vec<u32>,
        links: Vec<u32>,
    }

    fn want<A: Alphabet>(a: &[u32], d: &[u32], col: &[u8], step: usize) -> Want {
        let n = a.len();
        let mut pb = Pbwt::with_column(a.to_vec(), d.to_vec());
        let mut pre = Counted::new::<A>(n);
        let (mut changes, mut links) = (vec![], vec![]);
        pb.prepare_in::<A>(
            step,
            |s| col[s],
            counts_of(col),
            pre.out(0..n),
            &mut changes,
        );
        pb.list_links::<A>(step, &pre.ones, &changes, &mut links);
        pb.commit();
        Want {
            a: pb.order().to_vec(),
            d: pb.divergences().to_vec(),
            pre,
            changes,
            links,
        }
    }

    /// `pass` with and without what the splits read, against `place`.
    fn check_pass<A: Alphabet>(a: &[u32], d: &[u32], col: &[u8], step: usize) {
        let n = a.len();
        let want = want::<A>(a, d, col, step);
        let row = packed_row(col, A::SYMBOLS);
        let mut y = Symbols::detect().expect("checked by the test");
        let (mut changes, mut links) = (vec![], vec![]);
        for splits in [true, false] {
            let (mut na, mut nd) = (vec![GUARD; n + 2 * PAD], vec![GUARD; n + 2 * PAD]);
            let mut pre = Counted::new::<A>(n + 2 * PAD);
            let p = Pass {
                a,
                d,
                na: &mut na[PAD..PAD + n],
                nd: &mut nd[PAD..PAD + n],
                y: &mut y,
                changes: &mut changes,
                links: &mut links,
            };
            let counts = counts_of(col);
            // SAFETY: `a` is a permutation.
            unsafe {
                if splits {
                    let out = pre.out(PAD..PAD + n);
                    pass::<A, true>(step, &row, counts, out, p);
                } else {
                    pass::<A, false>(step, &row, counts, PrefixOut::none(), p);
                }
            }
            let what = format!("n {n}, splits {splits}, {col:?}");
            assert_eq!(na[PAD..PAD + n], want.a, "order, {what}");
            assert_eq!(nd[PAD..PAD + n], want.d, "divergences, {what}");
            assert_eq!(changes, want.changes, "{what}");
            for v in [&na, &nd] {
                let beside = v[..PAD].iter().chain(&v[PAD + n..]);
                assert!(beside.into_iter().all(|&x| x == GUARD), "{what}");
            }
            let mut padded = Counted::new::<A>(n + 2 * PAD);
            if splits {
                assert_eq!(links, want.links, "{what}");
                let mut whole = want.pre.clone();
                copy(padded.out(PAD..PAD + n), whole.out(0..n));
            }
            assert_eq!(pre, padded, "prefix counts, {what}");
        }
    }

    fn copy(to: PrefixOut<'_>, from: PrefixOut<'_>) {
        to.ones.copy_from_slice(from.ones);
        to.twos.copy_from_slice(from.twos);
    }

    /// The blocks between `cuts` as a team takes them: `count_block` against
    /// `summarise`, then `place_block` in the order `last_first` says, so
    /// that a write past either end of a block's places destroys a
    /// neighbour's, against `place` over the whole.
    fn check_blocks<A: Alphabet>(
        alphabet: A,
        (a, d, col, step): (&[u32], &[u32], &[u8], usize),
        cuts: &[usize],
        last_first: bool,
    ) {
        let n = a.len();
        let want = want::<A>(a, d, col, step);
        let row = packed_row(col, A::SYMBOLS);
        let what = format!("n {n}, cuts {cuts:?}, last first {last_first}, {col:?}");
        let blocks: Vec<(usize, usize)> = cuts.windows(2).map(|w| (w[0], w[1])).collect();
        let mut counted = Vec::new();
        for &(b0, b1) in &blocks {
            let prev = a.get(b0.saturating_sub(1)).map_or(0, |&s| col[s as usize]);
            let mut y = Symbols::detect().expect("checked by the test");
            // Of an earlier step.
            let mut changes = vec![7; 3];
            // SAFETY: `row` has every sequence.
            let got = unsafe {
                count_block(
                    alphabet,
                    &row,
                    &a[b0..b1],
                    &d[b0..b1],
                    prev,
                    b0,
                    &mut y,
                    &mut changes,
                )
            };
            let mut listed = vec![];
            let expected = summarise(
                alphabet,
                &a[b0..b1],
                &d[b0..b1],
                |s| col[s as usize],
                &mut vec![0; b1 - b0],
                prev,
                b0,
                &mut listed,
            );
            assert_eq!(got, expected, "block {b0}..{b1}, {what}");
            assert_eq!(changes, listed, "block {b0}..{b1}, {what}");
            counted.push((got, y, changes));
        }
        let total = counts_of(col);
        // Per block: the first place of each symbol, the counts and the
        // carries before it (`Shared::phase2_place`).
        let mut at = [0, total[0], total[0] + total[1]];
        let (mut start, mut carry) = (Counts::default(), [step as u32 + 1; 3]);
        let mut placed = Vec::new();
        for (s, _, _) in &counted {
            placed.push((at, start, carry));
            for v in 0..A::SYMBOLS {
                at[v] += s.count[v];
                carry[v] = match s.count[v] {
                    0 => carry[v].max(s.tail[v]),
                    _ => s.tail[v],
                };
            }
            start.ones += s.count[1] as u32;
            start.twos += s.count[2] as u32;
        }
        let (mut na, mut nd) = (vec![GUARD; n + 2 * PAD], vec![GUARD; n + 2 * PAD]);
        let mut pre = Counted::new::<A>(n);
        let mut order: Vec<usize> = (0..blocks.len()).collect();
        if last_first {
            order.reverse();
        }
        for t in order {
            let ((b0, b1), (_, y, changes)) = (blocks[t], &counted[t]);
            let (at, start, carry) = placed[t];
            let to = To {
                a: na[PAD..].as_mut_ptr(),
                d: nd[PAD..].as_mut_ptr(),
                at,
            };
            let (a, d, out) = (&a[b0..b1], &d[b0..b1], pre.out(b0..b1));
            // SAFETY: `y` and `changes` are the block's, and its places
            // follow those of the blocks before it.
            unsafe { place_block::<A>(a, d, y, changes, b0, carry, to, start, out) };
        }
        assert_eq!(na[PAD..PAD + n], want.a, "order, {what}");
        assert_eq!(nd[PAD..PAD + n], want.d, "divergences, {what}");
        assert_eq!(pre, want.pre, "prefix counts, {what}");
        for v in [&na, &nd] {
            let beside = v[..PAD].iter().chain(&v[PAD + n..]);
            assert!(beside.into_iter().all(|&x| x == GUARD), "{what}");
        }
        // `place` itself, block by block, as the portable team runs it.
        for (t, &(b0, b1)) in blocks.iter().enumerate() {
            let (at, start, carry) = placed[t];
            let mine = counted[t].0.count;
            let mut parts = [0, 1, 2].map(|v| (vec![0; mine[v]], vec![0; mine[v]]));
            let [p0, p1, p2] = &mut parts;
            let mut out = Counted::new::<A>(b1 - b0);
            place::<A>(
                &a[b0..b1],
                &d[b0..b1],
                |_, s| col[s as usize],
                |_, _| {},
                carry,
                [p0, p1, p2].map(|(a, d)| Bucket { a, d }),
                start,
                out.out(0..b1 - b0),
            );
            for (v, (a, d)) in parts.iter().enumerate() {
                assert_eq!(want.a[at[v]..at[v] + mine[v]], a[..], "{what}");
                assert_eq!(want.d[at[v]..at[v] + mine[v]], d[..], "{what}");
            }
        }
    }

    /// Orders, divergences and columns at random, for every alphabet: widths
    /// around every multiple of 8 and 64 up to three words, and wider.
    fn each_case(mut check: impl FnMut(&mut Rng, &[u32], &[u32], [&[u8]; 2], usize)) {
        let mut rng = Rng(11);
        for n in (0..=200).chain([255, 256, 257, 640, 1003]) {
            for (run, zeros) in [(1, 0), (1, 7), (12, 2), (300, 4), (2000, 0)] {
                let step = 1 + (rng.next() % 50) as usize;
                let mut a: Vec<u32> = (0..n as u32).collect();
                for i in (1..n).rev() {
                    a.swap(i, (rng.next() % (i as u64 + 1)) as usize);
                }
                let d: Vec<u32> = (0..n)
                    .map(|_| (rng.next() % (step as u64 + 1)) as u32)
                    .collect();
                let col = [2, 3].map(|symbols| {
                    let y = in_order(&mut rng, n, symbols, run, zeros);
                    let mut col = vec![0; n];
                    for (&s, v) in a.iter().zip(y) {
                        col[s as usize] = v;
                    }
                    col
                });
                check(&mut rng, &a, &d, [&col[0], &col[1]], step);
            }
        }
    }

    #[test]
    fn a_pass_equals_the_portable_one() {
        if Symbols::detect().is_none() {
            return;
        }
        each_case(|_, a, d, [alleles, genotypes], step| {
            check_pass::<Haplotypes>(a, d, alleles, step);
            check_pass::<Individuals>(a, d, genotypes, step);
        });
    }

    #[test]
    fn counts_of_the_first_population_equal_the_portable_ones() {
        let Some(cpu) = Symbols::detect() else {
            return;
        };
        each_case(|rng, a, _, _, step| {
            let n = a.len();
            // Any number of them, none and all among them.
            for split in [0, n as u32, (rng.next() % (n as u64 + 1)) as u32] {
                let start = step as u32;
                let (mut got, mut want) = (vec![GUARD; n + 2 * PAD], vec![GUARD; n + 2 * PAD]);
                let part = PAD..PAD + n;
                // SAFETY: `detect` found the CPU's features.
                unsafe { count_first(split, a, start, &mut got[part.clone()], &cpu) };
                crate::pbwt::count_first(TwoPops { split }, a, start, &mut want[part]);
                assert_eq!(got, want, "split {split}, {a:?}");
            }
        });
    }

    #[test]
    fn blocks_equal_the_portable_ones() {
        if Symbols::detect().is_none() {
            return;
        }
        each_case(|rng, a, d, [alleles, genotypes], step| {
            let n = a.len();
            let split = (rng.next() % (n as u64 + 1)) as u32;
            // Blocks of any length, some empty.
            let mut cuts: Vec<usize> = (0..rng.next() % 6)
                .map(|_| (rng.next() % (n as u64 + 1)) as usize)
                .chain([0, n])
                .collect();
            cuts.sort_unstable();
            for last_first in [false, true] {
                let (x, g) = ((a, d, alleles, step), (a, d, genotypes, step));
                check_blocks(Haplotypes, x, &cuts, last_first);
                check_blocks(TwoPops { split }, x, &cuts, last_first);
                check_blocks(Individuals, g, &cuts, last_first);
                check_blocks(IndividualPops { split }, g, &cuts, last_first);
            }
        });
    }
}
