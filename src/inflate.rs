//! A DEFLATE decoder (RFC 1951) for the blocks of BGZF files that hold tables:
//! short raw streams whose text comes mostly from long matches, many of them
//! at distance 4.
//!
//! It is built like libdeflate's: a 64-bit bit buffer refilled by whole bytes,
//! tables whose entries hold all that a symbol needs, and copies in chunks that
//! may run past a match's end. There is no window, since the text so far is all
//! in the output. Every index is masked or checked; a stream that is not valid
//! gives an error or a wrong text, which the CRC32 beside it shows.
//!
//! `textio` uses it for every BGZF block and checks the CRC32 and length
//! behind it; flate2 has the last word on a block that fails. The one
//! `unsafe`, which the attribute below holds to, calls the symbol loop as
//! compiled for processors that have AVX2 and BMI2 (`Bmi2`).
#![deny(unsafe_code)]

pub(crate) mod table;

/// `inflate` overwrites fewer than this many bytes after the text, if `out` has
/// them.
pub const MARGIN: usize = 128;

/// Why a stream was refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The input ends inside the stream.
    Truncated,
    /// Block type 3.
    BlockType,
    /// A stored block's length and its complement disagree.
    StoredLength,
    /// The code lengths of a dynamic block are not a usable code.
    CodeLengths,
    /// A code without a symbol, a symbol that DEFLATE reserves, a match that
    /// starts before the text, or a text that does not fit into the output.
    Data,
}

const LITLEN_BITS: u32 = 10;
const LITLEN_PRIMARY: usize = 1 << LITLEN_BITS;
/// Primary table and sub-tables. 288 symbols of at most 15 bits need at most
/// 1,334 entries. With a power of two, a mask replaces the bounds check.
const LITLEN_SIZE: usize = 2048;
const DIST_BITS: u32 = 8;
const DIST_PRIMARY: usize = 1 << DIST_BITS;
/// As above: 32 symbols need at most 402 entries.
const DIST_SIZE: usize = 512;
const PRE_BITS: u32 = 7;
const PRE_SIZE: usize = 1 << PRE_BITS;
/// 286 and 30 code lengths, and a repeat of 138 that starts at the last.
const LENS_SIZE: usize = 286 + 30 + 138;

// Table entries. The low six bits are always the number of bits to drop.
//
//   literal     31: 1             16-23: the byte                0-5: code
//     and one more, 24: 1          8-15: the second               0-5: both codes
//     either of them `\n` or below, 25: 1
//   length      16-24: base       8-11: code length   0-5: code + extra bits
//   distance    16-30: base       8-11: code length   0-5: code + extra bits
//   sub-table   15,14: 1  16-27: its start  8-11: its bits  0-5: primary bits
//   end         15,13: 1                                    0-5: code length
//   unusable    15: 1
const LITERAL: u32 = 1 << 31;
const PAIR: u32 = 1 << 24;
const LOW: u32 = 1 << 25;
const SPECIAL: u32 = 1 << 15;
const SUBTABLE: u32 = 1 << 14;
const END: u32 = 1 << 13;

const LEN_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];
const LEN_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];

/// Per symbol: its entry without the code length.
const LITLEN_SYMBOLS: [u32; 288] = {
    let mut t = [SPECIAL; 288];
    let mut i = 0;
    while i < 256 {
        t[i] = LITERAL | (i as u32) << 16 | if i <= b'\n' as usize { LOW } else { 0 };
        i += 1;
    }
    t[256] = SPECIAL | END;
    i = 0;
    while i < 29 {
        t[257 + i] = (LEN_BASE[i] as u32) << 16 | LEN_EXTRA[i] as u32;
        i += 1;
    }
    t
};
const DIST_SYMBOLS: [u32; 32] = {
    let mut t = [SPECIAL; 32];
    let mut i = 0;
    while i < 30 {
        let extra = if i < 4 { 0 } else { i as u32 / 2 - 1 };
        t[i] = (DIST_BASE[i] as u32) << 16 | extra;
        i += 1;
    }
    t
};
const PRE_SYMBOLS: [u32; 19] = {
    let mut t = [0; 19];
    let mut i = 0;
    while i < 19 {
        t[i] = (i as u32) << 16;
        i += 1;
    }
    t
};
/// The order in which a dynamic header gives the code lengths' own lengths.
const PRE_ORDER: [u8; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

/// `Bits::rest` holds this much input before each iteration of a loop. Three
/// refills read at most 22 bytes. That a refill moves on by at most 7 bytes is
/// not known to the compiler, only that it is at most 31: with room for three of
/// those it needs no bounds check.
const IN_ROOM: usize = 104;
/// The last bytes of the input, then zeros: a whole iteration for as long as
/// the bit buffer may still hold input.
const TAIL: usize = TAIL_DATA + 8 + IN_ROOM;
const TAIL_DATA: usize = IN_ROOM;
/// Room for the chunks of the longest match. Closer to the end of the output,
/// matches are copied by bytes.
const COPY: usize = 320;

/// The decoding tables, kept between streams only to save initialising them.
pub struct Inflater {
    litlen: [u32; LITLEN_SIZE],
    dist: [u32; DIST_SIZE],
    lens: [u8; LENS_SIZE],
    #[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
    bmi2: Option<Bmi2>,
}

/// The processor has what `Inflater::symbols_bmi2` is compiled for: only
/// `detect` makes one, after asking it.
#[derive(Clone, Copy)]
struct Bmi2(());

impl Bmi2 {
    fn detect() -> Option<Bmi2> {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("bmi2")
            && is_x86_feature_detected!("lzcnt")
            && is_x86_feature_detected!("popcnt")
        {
            return Some(Bmi2(()));
        }
        None
    }
}

impl Default for Inflater {
    fn default() -> Self {
        Self::new()
    }
}

/// The bit buffer. `buf` holds the input's next bits, lowest first, of which
/// `63 - used` are counted. Those above are not junk but the bits that the
/// next refill brings again. `rest` starts at the first byte not counted.
#[derive(Clone, Copy)]
struct Bits<'a> {
    rest: &'a [u8],
    buf: u64,
    used: u8,
    /// The input's length, and its last bytes with zeros after them. `rest`
    /// changes over to those near the end.
    len: usize,
    tail: &'a [u8; TAIL],
    on_tail: bool,
}

impl<'a> Bits<'a> {
    /// The bits from byte `at` of `input` on.
    fn at(input: &'a [u8], tail: &'a [u8; TAIL], at: usize) -> Self {
        Bits {
            rest: &input[at..],
            buf: 0,
            used: 63,
            len: input.len(),
            tail,
            on_tail: false,
        }
    }

    /// At least 56 bits. `rest` must have room for a refill.
    #[inline(always)]
    fn refill(&mut self) {
        let w: [u8; 8] = *self.rest.first_chunk().unwrap();
        self.buf |= u64::from_le_bytes(w).wrapping_shl(!self.used as u32);
        self.rest = &self.rest[(self.used >> 3) as usize..];
        self.used &= 7;
    }

    #[inline(always)]
    fn drop(&mut self, n: u32) {
        self.buf = self.buf.wrapping_shr(n);
        self.used = self.used.wrapping_add(n as u8);
    }

    /// Make sure that `rest` has room for a loop iteration.
    fn reserve(&mut self) -> Result<(), Error> {
        if self.rest.len() >= IN_ROOM {
            return Ok(());
        }
        if self.on_tail {
            return Err(Error::Truncated);
        }
        let data = self.len.min(TAIL_DATA);
        self.rest = &self.tail[data - self.rest.len()..];
        self.on_tail = true;
        Ok(())
    }

    /// The first byte of the input of which no bit has been taken.
    fn byte(&self) -> usize {
        let end = if self.on_tail {
            self.len.saturating_sub(TAIL_DATA) + TAIL
        } else {
            self.len
        };
        end - self.rest.len() - (63 - self.used as usize) / 8
    }
}

impl Inflater {
    pub fn new() -> Self {
        Inflater {
            litlen: [0; LITLEN_SIZE],
            dist: [0; DIST_SIZE],
            lens: [0; LENS_SIZE],
            bmi2: Bmi2::detect(),
        }
    }

    /// As on a processor without AVX2 or BMI2, for tests.
    pub fn portable() -> Self {
        Inflater {
            bmi2: None,
            ..Self::new()
        }
    }

    /// Inflate the raw DEFLATE stream at the front of `input` into the front of
    /// `out`, and return the text's length, which the caller compares with the
    /// one it expects. What follows the stream in `input` is ignored. `out` may
    /// be longer than the text: what is left in the `MARGIN` bytes after it is
    /// unspecified.
    pub fn inflate(&mut self, input: &[u8], out: &mut [u8]) -> Result<usize, Error> {
        let mut tail = [0u8; TAIL];
        let tail_start = input.len().saturating_sub(TAIL_DATA);
        tail[..input.len() - tail_start].copy_from_slice(&input[tail_start..]);
        let mut b = Bits::at(input, &tail, 0);
        let mut op = 0;
        loop {
            b.reserve()?;
            b.refill();
            let last = b.buf & 1 != 0;
            let kind = b.buf >> 1 & 3;
            b.drop(3);
            match kind {
                0 => {
                    let at = b.byte();
                    let head = input.get(at..at + 4).ok_or(Error::Truncated)?;
                    let len = u16::from_le_bytes([head[0], head[1]]);
                    if len != !u16::from_le_bytes([head[2], head[3]]) {
                        return Err(Error::StoredLength);
                    }
                    let (at, len) = (at + 4, len as usize);
                    let text = input.get(at..at + len).ok_or(Error::Truncated)?;
                    out.get_mut(op..op + len)
                        .ok_or(Error::Data)?
                        .copy_from_slice(text);
                    op += len;
                    b = Bits::at(input, &tail, at + len);
                }
                1 | 2 => {
                    if kind == 1 {
                        self.fixed_tables();
                    } else {
                        self.dynamic_tables(&mut b)?;
                    }
                    while !self.symbols(&mut b, out, &mut op)? {
                        b.reserve()?;
                    }
                }
                _ => return Err(Error::BlockType),
            }
            // Zeros after the input's end may have been taken for data.
            if b.byte() > input.len() {
                return Err(Error::Truncated);
            }
            if last {
                return Ok(op);
            }
        }
    }

    fn fixed_tables(&mut self) {
        self.lens[..144].fill(8);
        self.lens[144..256].fill(9);
        self.lens[256..280].fill(7);
        self.lens[280..288].fill(8);
        self.lens[288..320].fill(5);
        let ok = build(
            &mut self.litlen,
            LITLEN_BITS,
            &self.lens[..288],
            &LITLEN_SYMBOLS,
        ) && build(
            &mut self.dist,
            DIST_BITS,
            &self.lens[288..320],
            &DIST_SYMBOLS,
        );
        debug_assert!(ok);
    }

    /// Read a dynamic block's header and build its tables.
    fn dynamic_tables(&mut self, b: &mut Bits) -> Result<(), Error> {
        b.reserve()?;
        b.refill();
        let hlit = 257 + (b.buf & 31) as usize;
        let hdist = 1 + (b.buf >> 5 & 31) as usize;
        let hclen = 4 + (b.buf >> 10 & 15) as usize;
        b.drop(14);
        if hlit > 286 || hdist > 30 {
            return Err(Error::CodeLengths);
        }
        let mut pre_lens = [0u8; 19];
        for (i, &s) in PRE_ORDER[..hclen].iter().enumerate() {
            // Two refills use 14 of the bytes reserved.
            if i % 16 == 0 {
                b.refill();
            }
            pre_lens[s as usize] = (b.buf & 7) as u8;
            b.drop(3);
        }
        let mut pre = [0u32; PRE_SIZE];
        if pre_lens.iter().map(|&l| (128u32 >> l) & 127).sum::<u32>() != 128
            || !build(&mut pre, PRE_BITS, &pre_lens, &PRE_SYMBOLS)
        {
            return Err(Error::CodeLengths);
        }

        let total = hlit + hdist;
        let mut n = 0;
        while n < total {
            // 14 bits for a symbol and its extra bits.
            if b.used > 63 - 14 {
                b.reserve()?;
                b.refill();
            }
            let e = pre[b.buf as usize & (PRE_SIZE - 1)];
            b.drop(e);
            let sym = (e >> 16) as u8;
            if sym < 16 {
                self.lens[n] = sym;
                n += 1;
                continue;
            }
            // The array has room for the longest repeat after the last length.
            match sym {
                16 => {
                    let Some(prev) = n.checked_sub(1) else {
                        return Err(Error::CodeLengths);
                    };
                    let prev = self.lens[prev];
                    self.lens[n..n + 6].fill(prev);
                    n += 3 + (b.buf & 3) as usize;
                    b.drop(2);
                }
                17 => {
                    self.lens[n..n + 10].fill(0);
                    n += 3 + (b.buf & 7) as usize;
                    b.drop(3);
                }
                _ => {
                    self.lens[n..n + 138].fill(0);
                    n += 11 + (b.buf & 127) as usize;
                    b.drop(7);
                }
            }
        }
        if n != total || self.lens[256] == 0 {
            return Err(Error::CodeLengths);
        }
        if build(
            &mut self.litlen,
            LITLEN_BITS,
            &self.lens[..hlit],
            &LITLEN_SYMBOLS,
        ) && build(
            &mut self.dist,
            DIST_BITS,
            &self.lens[hlit..total],
            &DIST_SYMBOLS,
        ) {
            if b.rest.len() >= PAIRS_FROM {
                pair(self.litlen.first_chunk_mut().unwrap());
            }
            Ok(())
        } else {
            Err(Error::CodeLengths)
        }
    }

    /// The entry for the next literal or length.
    #[inline(always)]
    fn next(&self, b: &Bits) -> u32 {
        self.litlen[b.buf as usize & (LITLEN_PRIMARY - 1)]
    }

    /// Decode a block's symbols from `bits` into `out[*at..]`. True at the
    /// block's end, false if `bits` has to `reserve` before it goes on.
    #[inline(never)]
    fn symbols(&self, bits: &mut Bits, out: &mut [u8], at: &mut usize) -> Result<bool, Error> {
        #[cfg(target_arch = "x86_64")]
        if let Some(Bmi2(())) = self.bmi2 {
            // SAFETY: there is a `Bmi2` only where the processor has the
            // features that the function enables.
            #[allow(unsafe_code)]
            return unsafe { self.symbols_bmi2(bits, out, at) };
        }
        self.symbols_any(bits, out, at)
    }

    /// `symbols_any`, whose shifts then take one instruction and whose copies
    /// 32 bytes at a time.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
    fn symbols_bmi2(&self, b: &mut Bits, out: &mut [u8], at: &mut usize) -> Result<bool, Error> {
        self.symbols_any(b, out, at)
    }

    #[inline(always)]
    fn symbols_any(&self, bits: &mut Bits, out: &mut [u8], at: &mut usize) -> Result<bool, Error> {
        if bits.rest.len() < IN_ROOM {
            return Ok(false);
        }
        let mut b = *bits;
        let mut op = *at;
        // Literal `e`, or the two of it, goes to the output.
        macro_rules! literal {
            ($e:expr) => {
                b.drop($e);
                // Two bytes, of which the second may not count.
                let two = [($e >> 16) as u8, ($e >> 8) as u8];
                let n = 1 + ($e / PAIR & 1) as usize;
                if let Some(o) = out.get_mut(op..op + 2) {
                    o.copy_from_slice(&two);
                } else if n == 1 && op < out.len() {
                    out[op] = two[0];
                } else {
                    return bad();
                }
                op += n;
            };
        }
        b.refill();
        // The next symbol is looked up as soon as its bits are there, which is
        // before the copy of the match in front of it.
        let mut next = self.next(&b);
        let end = loop {
            if b.rest.len() < IN_ROOM {
                break false;
            }
            let mut e = next;
            // The 56 bits of a refill are enough for three entries of literals,
            // or for two and a length (at most 10, 10 and 20 bits).
            if e & LITERAL != 0 {
                literal!(e);
                e = self.next(&b);
                if e & LITERAL != 0 {
                    literal!(e);
                    e = self.next(&b);
                    if e & LITERAL != 0 {
                        literal!(e);
                        b.refill();
                        next = self.next(&b);
                        continue;
                    }
                }
            }
            if e & SPECIAL != 0 {
                if e & SUBTABLE != 0 {
                    b.drop(e);
                    e = self.litlen[sub_entry(b.buf, e) & (LITLEN_SIZE - 1)];
                    if e & LITERAL != 0 {
                        literal!(e);
                        b.refill();
                        next = self.next(&b);
                        continue;
                    }
                }
                if e & END != 0 {
                    b.drop(e);
                    break true;
                }
                if e & SPECIAL != 0 {
                    return bad();
                }
            }
            let len = (e >> 16) as usize + extra(b.buf, e);
            b.drop(e);

            // A distance takes at most 28 bits.
            if b.used > 63 - 28 {
                b.refill();
            }
            let mut e = self.dist[b.buf as usize & (DIST_PRIMARY - 1)];
            if e & SPECIAL != 0 {
                if e & SUBTABLE == 0 {
                    return bad();
                }
                b.drop(e);
                e = self.dist[sub_entry(b.buf, e) & (DIST_SIZE - 1)];
                if e & SPECIAL != 0 {
                    return bad();
                }
            }
            let dist = (e >> 16) as usize + extra(b.buf, e);
            b.drop(e);
            b.refill();
            next = self.next(&b);

            let Some(from) = op.checked_sub(dist) else {
                return bad();
            };
            let Some((done, rest)) = out.split_at_mut_checked(op) else {
                return bad();
            };
            let Some(to) = rest.first_chunk_mut::<COPY>() else {
                if !copy_end(out, op, dist, len) {
                    return bad();
                }
                op += len;
                continue;
            };
            let text = &done[from..];
            // From here on, more than the match may be written. Each kind of
            // copy starts with what does for most matches, without asking for
            // the length: a branch that is hard to predict costs more.
            if dist >= 64 {
                *to.first_chunk_mut::<64>().unwrap() = *text.first_chunk().unwrap();
                if len > 64 {
                    if let Some(text) = text.first_chunk::<COPY>() {
                        copy_range::<64, 192>(to, text);
                        if len > 192 {
                            copy_range::<192, COPY>(to, text);
                        }
                    } else {
                        copy_near(out, op, dist, len, 64);
                    }
                }
            } else if dist == 4 {
                let p = u32::from_ne_bytes(*text.first_chunk().unwrap());
                let p = [p; 16].map(u32::to_ne_bytes);
                let mut left = len;
                for t in to.as_chunks_mut::<64>().0 {
                    t.copy_from_slice(p.as_flattened());
                    if left <= 64 {
                        break;
                    }
                    left -= 64;
                }
            } else if dist >= 32 {
                *to.first_chunk_mut::<32>().unwrap() = *text.first_chunk().unwrap();
                if len > 32 {
                    copy_near(out, op, dist, len, 32);
                }
            } else if dist >= 16 {
                *to.first_chunk_mut::<16>().unwrap() = *text.first_chunk().unwrap();
                if len > 16 {
                    copy_pattern::<16>(out, op, dist, len);
                }
            } else if dist >= 8 {
                *to.first_chunk_mut::<8>().unwrap() = *text.first_chunk().unwrap();
                if len > 8 {
                    copy_pattern::<8>(out, op, dist, len);
                }
            } else {
                // Its first eight bytes, in steps of a multiple of `dist`.
                let w: [u8; 8] = *out[from..].first_chunk().unwrap();
                let w = u64::from_le_bytes(w).wrapping_shl(64 - 8 * dist as u32);
                let w = w
                    .wrapping_shr(64 - 8 * dist as u32)
                    .wrapping_mul(REPEAT[dist & 7]);
                let to: &mut [u8; COPY] = out[op..].first_chunk_mut().unwrap();
                let mut i = 0;
                while i < len {
                    *to[i..].first_chunk_mut().unwrap() = w.to_le_bytes();
                    i += STEP[dist & 7] as usize;
                }
            }
            op += len;
        };
        *bits = b;
        *at = op;
        Ok(end)
    }
}

/// The error of the symbol loop, out of its way: knowing the value, the
/// compiler would load it in the loop, before each branch that may need it.
#[cold]
#[inline(never)]
fn bad() -> Result<bool, Error> {
    std::hint::black_box(Err(Error::Data))
}

/// The extra bits of a length or distance: those of `buf` between the code's
/// length and the entry's total.
#[inline(always)]
fn extra(buf: u64, e: u32) -> usize {
    ((buf & !(u64::MAX.wrapping_shl(e))).wrapping_shr(e >> 8)) as usize
}

/// Where in the table the entry is for the bits after a sub-table pointer `e`.
#[inline(always)]
fn sub_entry(buf: u64, e: u32) -> usize {
    (e >> 16) as usize + (buf as usize & ((1 << (e >> 8 & 15)) - 1))
}

/// Fill `table` for the code with these lengths per symbol. False if the code
/// is over-subscribed or incomplete. As in zlib, no code at all and a single
/// code of one bit pass, and what they leave open is an unusable entry.
#[inline(never)]
fn build<const N: usize>(
    table: &mut [u32; N],
    primary_bits: u32,
    lens: &[u8],
    symbols: &[u32],
) -> bool {
    let mut count = [0u16; 16];
    for &l in lens {
        count[l as usize & 15] += 1;
    }
    let mut start = [0u16; 16];
    let mut left = 1i32;
    let mut max = 0;
    for l in 1..16 {
        left = left * 2 - count[l] as i32;
        if left < 0 {
            return false;
        }
        if count[l] != 0 {
            max = l as u32;
        }
        start[l] = start[l - 1] + count[l - 1];
    }
    let primary = 1usize << primary_bits;
    if left > 0 {
        if max > 1 {
            return false;
        }
        table[..primary].fill(SPECIAL | 1);
        if let Some(s) = lens.iter().position(|&l| l == 1) {
            for e in table[..primary].iter_mut().step_by(2) {
                *e = symbols[s] + 0x101;
            }
        }
        return true;
    }

    // Symbols by code length; those without a code come first.
    let mut sorted = [0u16; 288];
    for (s, &l) in lens.iter().enumerate() {
        let at = &mut start[l as usize & 15];
        sorted[*at as usize] = s as u16;
        *at += 1;
    }
    let mut coded = sorted[count[0] as usize..lens.len()].iter();

    // Codes in ascending order, their bits reversed. The table is complete for
    // the bits seen so far and doubles with each further bit.
    let mut code = 0usize;
    let mut size = 1usize;
    for l in 1..=primary_bits.min(max) {
        double(table, size);
        size *= 2;
        for &s in coded.by_ref().take(count[l as usize] as usize) {
            table[code & (N - 1)] = symbols[s as usize] + l * 0x101;
            code = next_code(code, l);
        }
    }
    while size < primary {
        double(table, size);
        size *= 2;
    }
    if max <= primary_bits {
        return true;
    }

    // Longer codes, a sub-table for each start of `primary_bits` bits.
    let mut end = primary;
    let mut prefix = usize::MAX;
    let mut sub_start = 0;
    for l in primary_bits + 1..=max {
        for left in (1..=count[l as usize]).rev() {
            let Some(&s) = coded.next() else { return false };
            if code & (primary - 1) != prefix {
                prefix = code & (primary - 1);
                sub_start = end;
                // As many bits as complete the sub-table.
                let mut sub_bits = l - primary_bits;
                let mut used = left as usize;
                while used < 1 << sub_bits && primary_bits + sub_bits < max {
                    sub_bits += 1;
                    used = used * 2 + count[(primary_bits + sub_bits) as usize] as usize;
                }
                end = sub_start + (1 << sub_bits);
                if end > N {
                    return false;
                }
                table[prefix] =
                    SPECIAL | SUBTABLE | (sub_start as u32) << 16 | sub_bits << 8 | primary_bits;
            }
            let e = symbols[s as usize] + (l - primary_bits) * 0x101;
            let mut i = sub_start + (code >> primary_bits);
            while i < end {
                table[i & (N - 1)] = e;
                i += 1 << (l - primary_bits);
            }
            code = next_code(code, l);
        }
    }
    true
}

/// The least input left for which `pair` is worth its time: it stands for the
/// number of literals in a block, which is not known. In tests, short streams
/// have pairs too.
const PAIRS_FROM: usize = if cfg!(test) { 64 } else { 4096 };

/// Where the bits of a literal's entry hold a whole second literal after it,
/// have the entry give both.
#[inline(never)]
fn pair(table: &mut [u32; LITLEN_PRIMARY]) {
    // The highest first: an entry is read, by those of higher index, before
    // it is changed.
    for i in (0..LITLEN_PRIMARY).rev() {
        let e = table[i];
        if e & LITERAL == 0 {
            continue;
        }
        let e2 = table[i >> (e & 15)];
        let bits = (e & 63) + (e2 & 63);
        if e2 & LITERAL != 0 && bits <= LITLEN_BITS {
            let low = (e | e2) & LOW;
            table[i] = LITERAL | PAIR | low | e & 0xFF_0000 | (e2 >> 8) & 0xFF00 | bits;
        }
    }
}

/// The code after `code` of `l` bits, both with their bits reversed: carry from
/// the highest bit down. The last code is followed by itself.
#[inline(always)]
fn next_code(code: usize, l: u32) -> usize {
    let zeros = !code & ((1 << l) - 1);
    if zeros == 0 {
        return code;
    }
    let bit = 1 << zeros.ilog2();
    code & (bit - 1) | bit
}

/// Repeat the table's first `size` entries after them.
#[inline(always)]
fn double(table: &mut [u32], size: usize) {
    let (a, b) = table.split_at_mut(size);
    if size < 8 {
        for (x, y) in b.iter_mut().zip(a.iter()) {
            *x = *y;
        }
    } else {
        for (x, y) in b
            .as_chunks_mut::<8>()
            .0
            .iter_mut()
            .zip(a.as_chunks::<8>().0)
        {
            *x = *y;
        }
    }
}

/// Bytes `A..B` of a match, multiples of 16.
#[inline(always)]
fn copy_range<const A: usize, const B: usize>(to: &mut [u8; COPY], text: &[u8; COPY]) {
    let to = &mut to.as_chunks_mut::<16>().0[A / 16..B / 16];
    for (t, s) in to.iter_mut().zip(&text.as_chunks::<16>().0[A / 16..B / 16]) {
        *t = *s;
    }
}

/// Copy the rest of a match whose distance is from 32 to `COPY` and whose first
/// `i` bytes are there already.
#[inline(never)]
fn copy_near(out: &mut [u8], op: usize, dist: usize, len: usize, mut i: usize) {
    let from = op - dist;
    {
        // While the source ends before the match starts.
        let (done, rest) = out.split_at_mut(op);
        let to: &mut [u8; COPY] = rest.first_chunk_mut().unwrap();
        while let Some(c) = done[from..].get(i..i + 32) {
            to[i..i + 32].copy_from_slice(c);
            i += 32;
            if i >= len {
                return;
            }
        }
    }
    while i < len {
        let c: [u8; 32] = *out[from + i..].first_chunk().unwrap();
        *out[op + i..].first_chunk_mut().unwrap() = c;
        i += 32;
    }
}

/// Copy a match longer than `W` bytes with a distance from `W` to `2 * W`,
/// whose first `W` bytes are there already. The second `W` complete a pattern
/// of `2 * W` bytes, which is then written at every multiple of `dist`.
#[inline(never)]
fn copy_pattern<const W: usize>(out: &mut [u8], op: usize, dist: usize, len: usize) {
    let a: [u8; W] = *out[op - dist..].first_chunk().unwrap();
    let b: [u8; W] = *out[op - dist + W..].first_chunk().unwrap();
    let to: &mut [u8; COPY] = out[op..].first_chunk_mut().unwrap();
    let mut i = 0;
    while i < len {
        *to[i..].first_chunk_mut().unwrap() = a;
        *to[i + W..].first_chunk_mut().unwrap() = b;
        i += dist;
    }
}

/// Copy a match near the end of `out`, without going past the match's end.
#[cold]
#[inline(never)]
fn copy_end(out: &mut [u8], op: usize, dist: usize, len: usize) -> bool {
    if len > out.len() - op {
        return false;
    }
    for i in op..op + len {
        out[i] = out[i - dist];
    }
    true
}

/// For distances below 8: what multiplies the `dist` bytes into eight, and the
/// largest multiple of `dist` within eight.
const REPEAT: [u64; 8] = [
    0,
    0x0101_0101_0101_0101,
    0x0001_0001_0001_0001,
    0x0001_0000_0100_0001,
    0x0000_0001_0000_0001,
    0x0000_0100_0000_0001,
    0x0001_0000_0000_0001,
    0x0100_0000_0000_0001,
];
const STEP: [u8; 8] = [8, 8, 8, 6, 8, 5, 6, 7];

#[cfg(test)]
mod tests {
    use super::*;
    use std::panic::{AssertUnwindSafe, catch_unwind};
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// Damaged streams per test. `make check` also runs the tests in debug,
    /// where one decode costs many times as much.
    const CORRUPT_SYNTHETIC: usize = if cfg!(debug_assertions) {
        10_000
    } else {
        400_000
    };
    const CORRUPT_BLOCKS: usize = if cfg!(debug_assertions) {
        3_000
    } else {
        120_000
    };

    /// Random streams of which `truncation` tries every prefix, fewer in debug
    /// for the same reason.
    const TRUNCATE_SYNTHETIC: usize = if cfg!(debug_assertions) { 30 } else { 300 };

    /// What `out` holds beforehand, to see what is written past the text.
    const FILL: u8 = 0xA5;

    pub(in crate::inflate) struct Rng(pub(in crate::inflate) u64);

    impl Rng {
        pub(in crate::inflate) fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 16
        }

        pub(in crate::inflate) fn below(&mut self, n: usize) -> usize {
            self.next() as usize % n
        }
    }

    /// Decode with `slack` bytes after a text of `len` bytes, as this processor
    /// does and as any can.
    fn own(data: &[u8], len: usize, slack: usize) -> Result<Vec<u8>, Error> {
        let [text, portable] = [Inflater::new(), Inflater::portable()].map(|mut d| {
            let mut out = vec![FILL; len + slack];
            let n = d.inflate(data, &mut out)?;
            let clean = out.get(n + MARGIN - 1..).unwrap_or(&[]);
            assert!(clean.iter().all(|&b| b == FILL), "written past the margin");
            out.truncate(n);
            Ok(out)
        });
        assert!(text == portable);
        text
    }

    /// flate2's text, if it takes the stream and the text fits into `room`.
    pub(in crate::inflate) fn reference(data: &[u8], room: usize) -> Option<Vec<u8>> {
        let mut out = vec![0; room];
        let mut z = flate2::Decompress::new(false);
        match z.decompress(data, &mut out, flate2::FlushDecompress::Finish) {
            Ok(flate2::Status::StreamEnd) => {
                out.truncate(z.total_out() as usize);
                Some(out)
            }
            _ => None,
        }
    }

    pub(in crate::inflate) fn deflate(text: &[u8], level: u32) -> Vec<u8> {
        let mut out = vec![0; 2 * text.len() + 1000];
        let mut z = flate2::Compress::new(flate2::Compression::new(level), false);
        let status = z
            .compress(text, &mut out, flate2::FlushCompress::Finish)
            .unwrap();
        assert_eq!(status, flate2::Status::StreamEnd);
        out.truncate(z.total_out() as usize);
        out
    }

    /// Rows of `fields` genotypes, `len` bytes in all.
    fn table(rng: &mut Rng, fields: usize, len: usize) -> Vec<u8> {
        let mut text = Vec::new();
        while text.len() < len {
            let ones = [1, 5, 30, 400][rng.below(4)];
            for i in 0..fields {
                let a = if rng.below(1000) < ones { b'1' } else { b'0' };
                let b = if rng.below(1000) < ones { b'1' } else { b'0' };
                text.extend([a, b'|', b, if i + 1 < fields { b'\t' } else { b'\n' }]);
            }
        }
        text.truncate(len);
        text
    }

    fn texts() -> Vec<Vec<u8>> {
        let mut rng = Rng(1);
        let mut texts = vec![vec![], b"x".to_vec(), b"abcabcabcabc".to_vec()];
        for len in [2, 63, 64, 65, 319, 320, 321, 5000, 65536] {
            texts.push((0..len).map(|_| rng.next() as u8).collect());
            texts.push(vec![b'0'; len]);
            // Runs of random periods and lengths.
            let mut runs: Vec<u8> = Vec::new();
            while runs.len() < len {
                let period = 1 + rng.below(40);
                let unit: Vec<u8> = (0..period).map(|_| b'a' + rng.below(20) as u8).collect();
                let n = rng.below(700);
                runs.extend(unit.iter().cycle().take(n));
            }
            runs.truncate(len);
            texts.push(runs);
            for fields in [5, 100, 3000] {
                texts.push(table(&mut rng, fields, len));
            }
        }
        texts
    }

    #[test]
    fn round_trips() {
        let mut n = 0;
        for text in texts() {
            for level in [0, 1, 6, 9] {
                let mut data = deflate(&text, level);
                for slack in [0, 1, 127, 320, 1000] {
                    assert!(own(&data, text.len(), slack).unwrap() == text);
                    n += 1;
                }
                // What follows the stream does not matter.
                data.extend([0xFF; 9]);
                assert!(own(&data, text.len(), 0).unwrap() == text);
                // One byte short.
                if !text.is_empty() {
                    assert!(own(&data, text.len() - 1, 0).is_err());
                }
            }
        }
        println!("{n} round trips");
    }

    #[test]
    fn streams_one_after_another() {
        let mut d = Inflater::new();
        #[cfg(target_arch = "x86_64")]
        assert_eq!(d.bmi2.is_some(), is_x86_feature_detected!("bmi2"));
        for level in [0, 1, 6, 9] {
            let texts = texts();
            let mut out = vec![FILL; texts.iter().map(Vec::len).sum()];
            let mut at = 0;
            for text in &texts {
                let n = d.inflate(&deflate(text, level), &mut out[at..]).unwrap();
                assert_eq!(n, text.len());
                at += n;
            }
            assert!(out == texts.concat());
        }
    }

    // A small encoder, for streams that no compressor writes.

    #[derive(Clone, Copy)]
    pub(in crate::inflate) enum Token {
        Literal(u8),
        Match { len: usize, dist: usize },
    }

    #[derive(Default)]
    pub(in crate::inflate) struct Writer {
        pub(in crate::inflate) out: Vec<u8>,
        bits: usize,
    }

    impl Writer {
        fn put(&mut self, value: usize, n: u32) {
            for i in 0..n {
                if self.bits.is_multiple_of(8) {
                    self.out.push(0);
                }
                *self.out.last_mut().unwrap() |= ((value >> i & 1) as u8) << (self.bits % 8);
                self.bits += 1;
            }
        }

        /// A Huffman code, highest bit first.
        fn code(&mut self, (code, len): (usize, u32)) {
            assert!(len > 0, "symbol without a code");
            for i in (0..len).rev() {
                self.put(code >> i & 1, 1);
            }
        }

        fn stored(&mut self, last: bool, text: &[u8]) {
            self.put(last as usize, 3);
            self.bits = self.out.len() * 8;
            self.put(text.len(), 16);
            self.put(!text.len(), 16);
            self.out.extend(text);
            self.bits = self.out.len() * 8;
        }

        fn tokens(&mut self, tokens: &[Token], litlen: &[u8], dist: &[u8]) {
            let (litlen, dists) = (codes(litlen), codes(dist));
            for &t in tokens {
                match t {
                    Token::Literal(b) => self.code(litlen[b as usize]),
                    Token::Match { len, dist } => {
                        let (s, extra) = symbol(&LITLEN_SYMBOLS[257..286], len);
                        self.code(litlen[257 + s]);
                        self.put(extra.0, extra.1);
                        let (s, extra) = symbol(&DIST_SYMBOLS[..30], dist);
                        self.code(dists[s]);
                        self.put(extra.0, extra.1);
                    }
                }
            }
            self.code(litlen[256]);
        }

        pub(in crate::inflate) fn fixed(&mut self, last: bool, tokens: &[Token]) {
            self.put(last as usize | 2, 3);
            let (litlen, dist) = fixed_lens();
            self.tokens(tokens, &litlen, &dist);
        }

        /// A dynamic block's header. All 19 code length symbols have a code,
        /// and `repeats` says whether 16 to 18 are used.
        fn header(&mut self, last: bool, litlen: &[u8], dist: &[u8], repeats: bool) {
            self.put(last as usize | 4, 3);
            self.put(litlen.len() - 257, 5);
            self.put(dist.len() - 1, 5);
            self.put(15, 4);
            let pre: Vec<u8> = (0..19).map(|s| if s < 13 { 4 } else { 5 }).collect();
            for s in PRE_ORDER {
                self.put(pre[s as usize] as usize, 3);
            }
            let pre = codes(&pre);
            let lens = [litlen, dist].concat();
            let mut i = 0;
            while i < lens.len() {
                let run = lens[i..].iter().take_while(|&&l| l == lens[i]).count();
                if repeats && lens[i] == 0 && run >= 11 {
                    let n = run.min(138);
                    self.code(pre[18]);
                    self.put(n - 11, 7);
                    i += n;
                } else if repeats && lens[i] == 0 && run >= 3 {
                    self.code(pre[17]);
                    self.put(run - 3, 3);
                    i += run;
                } else if repeats && i > 0 && lens[i] == lens[i - 1] && run >= 3 {
                    let n = run.min(6);
                    self.code(pre[16]);
                    self.put(n - 3, 2);
                    i += n;
                } else {
                    self.code(pre[lens[i] as usize]);
                    i += 1;
                }
            }
        }
    }

    fn fixed_lens() -> (Vec<u8>, Vec<u8>) {
        let mut l = vec![8; 144];
        l.resize(256, 9);
        l.resize(280, 7);
        l.resize(288, 8);
        (l, vec![5; 32])
    }

    /// Code and length per symbol (RFC 1951, 3.2.2).
    fn codes(lens: &[u8]) -> Vec<(usize, u32)> {
        let mut out = vec![(0, 0); lens.len()];
        let mut code = 0;
        for l in 1..=15 {
            code <<= 1;
            for (o, _) in out.iter_mut().zip(lens).filter(|x| *x.1 == l) {
                *o = (code, l as u32);
                code += 1;
            }
        }
        out
    }

    /// The last symbol whose base is at most `value`, and its extra bits.
    fn symbol(symbols: &[u32], value: usize) -> (usize, (usize, u32)) {
        let s = symbols
            .iter()
            .rposition(|e| (e >> 16) as usize <= value)
            .unwrap();
        (s, (value - (symbols[s] >> 16) as usize, symbols[s] & 63))
    }

    /// The text of the tokens, a byte at a time.
    fn expand(text: &mut Vec<u8>, tokens: &[Token]) {
        for &t in tokens {
            match t {
                Token::Literal(b) => text.push(b),
                Token::Match { len, dist } => {
                    for _ in 0..len {
                        text.push(text[text.len() - dist]);
                    }
                }
            }
        }
    }

    #[test]
    fn every_length_and_distance() {
        let mut rng = Rng(2);
        let before: Vec<u8> = (0..32768).map(|_| rng.next() as u8).collect();
        let mut n = 0;
        let far = [1023, 1024, 1025, 4097, 8192, 24576, 24577, 32767, 32768];
        for dist in (1..=400).chain(far) {
            for len in 3..=258 {
                let mut w = Writer::default();
                w.stored(false, &before[..dist]);
                let tokens = [Token::Match { len, dist }, Token::Literal(b'x')];
                w.fixed(true, &tokens);
                let mut text = before[..dist].to_vec();
                expand(&mut text, &tokens);
                for slack in [0, 1000] {
                    assert!(
                        own(&w.out, text.len(), slack).unwrap() == text,
                        "{dist} {len}"
                    );
                    n += 1;
                }
            }
            // One byte further than the text goes.
            let mut w = Writer::default();
            w.stored(false, &before[..dist - 1]);
            if dist < 32768 {
                w.fixed(true, &[Token::Match { len: 3, dist }]);
                assert_eq!(own(&w.out, 40000, 0), Err(Error::Data));
            }
        }
        println!("{n} matches");
    }

    /// The code lengths of a random complete code for `n` symbols out of `of`,
    /// `must` among them. Skewed codes reach 15 bits.
    fn random_code(rng: &mut Rng, n: usize, of: usize, must: Option<usize>) -> Vec<u8> {
        let mut leaves = vec![1u8, 1];
        let skew = rng.below(3) == 0;
        while leaves.len() < n {
            let i = if skew && rng.below(4) != 0 {
                leaves.len() - 1
            } else {
                rng.below(leaves.len())
            };
            if leaves[i] < 15 {
                leaves[i] += 1;
                leaves.push(leaves[i]);
            }
        }
        if n == 1 {
            leaves.pop();
        }
        let mut lens = vec![0; of];
        for l in leaves {
            let s = match must {
                Some(s) if lens[s] == 0 => s,
                _ => loop {
                    let s = rng.below(of);
                    if lens[s] == 0 {
                        break s;
                    }
                },
            };
            lens[s] = l;
        }
        lens
    }

    /// A stream of random blocks of all types with random codes, and its text.
    fn random_stream(rng: &mut Rng, limit: usize) -> (Vec<u8>, Vec<u8>) {
        let (mut w, mut text) = (Writer::default(), Vec::new());
        let blocks = 1 + rng.below(4);
        for i in 0..blocks {
            let last = i + 1 == blocks;
            let kind = rng.below(6);
            if kind == 0 {
                let part: Vec<u8> = (0..rng.below(300)).map(|_| rng.next() as u8).collect();
                w.stored(last, &part);
                text.extend(part);
                continue;
            }
            let (litlen, dist) = if kind == 1 {
                fixed_lens()
            } else {
                let of = 257 + rng.below(30);
                let n = 2 + rng.below(of - 1);
                let litlen = random_code(rng, n, of, Some(256));
                let of = 1 + rng.below(30);
                let n = rng.below(of + 1);
                let dist = if n == 0 {
                    vec![0; of]
                } else {
                    random_code(rng, n, of, None)
                };
                let repeats = rng.below(2) == 0;
                w.header(last, &litlen, &dist, repeats);
                (litlen, dist)
            };
            let used = |lens: &[u8], from: usize, to: usize| -> Vec<usize> {
                (from..to.min(lens.len()))
                    .filter(|&s| lens[s] > 0)
                    .collect()
            };
            let literals = used(&litlen, 0, 256);
            let lengths = used(&litlen, 257, 286);
            let dists = used(&dist, 0, 30);
            let mut tokens = Vec::new();
            let mut len = text.len();
            let more = rng.below(400);
            let matches = rng.below(10);
            for _ in 0..more {
                let pick = |rng: &mut Rng, symbols: &[u32], used: &[usize]| {
                    let e = symbols[used[rng.below(used.len())]];
                    (e >> 16) as usize + rng.below(1 << (e & 63))
                };
                let mut token = None;
                if rng.below(10) < matches && !lengths.is_empty() && !dists.is_empty() {
                    let l = pick(rng, &LITLEN_SYMBOLS, &lengths);
                    let d = pick(rng, &DIST_SYMBOLS, &dists);
                    // 258 is written as symbol 285.
                    if d <= len && (l != 258 || litlen.get(285).is_some_and(|&l| l > 0)) {
                        token = Some(Token::Match { len: l, dist: d });
                        len += l;
                    }
                } else if !literals.is_empty() {
                    token = Some(Token::Literal(literals[rng.below(literals.len())] as u8));
                    len += 1;
                }
                if len > limit {
                    break;
                }
                tokens.extend(token);
            }
            expand(&mut text, &tokens);
            if kind == 1 {
                w.fixed(last, &tokens);
            } else {
                w.tokens(&tokens, &litlen, &dist);
            }
        }
        (w.out, text)
    }

    #[test]
    fn random_streams() {
        let mut rng = Rng(3);
        let n = 40_000;
        for _ in 0..n {
            let (data, text) = random_stream(&mut rng, 65536);
            assert!(
                reference(&data, text.len()).unwrap() == text,
                "the test's encoder is wrong"
            );
            assert!(own(&data, text.len(), 0).unwrap() == text);
            let slack = rng.below(700);
            assert!(own(&data, text.len(), slack).unwrap() == text);
        }
        println!("{n} streams");
    }

    #[test]
    fn truncation() {
        let mut rng = Rng(4);
        let mut streams: Vec<(Vec<u8>, usize)> = Vec::new();
        for text in texts().into_iter().filter(|t| t.len() <= 5000) {
            for level in [0, 1, 6, 9] {
                streams.push((deflate(&text, level), text.len()));
            }
        }
        for _ in 0..TRUNCATE_SYNTHETIC {
            let (data, text) = random_stream(&mut rng, 65536);
            streams.push((data, text.len()));
        }
        let mut n = 0;
        for (data, len) in streams {
            for end in 0..data.len() {
                for slack in [0, 400] {
                    assert!(own(&data[..end], len, slack).is_err());
                    n += 1;
                }
            }
        }
        println!("{n} prefixes, all refused");
    }

    #[test]
    fn invalid_streams() {
        let check = |w: Writer, want: Error| {
            for more in [0, 200] {
                let mut data = w.out.clone();
                data.resize(data.len() + more, 0);
                assert_eq!(own(&data, 1000, 0), Err(want));
                assert!(reference(&data, 1000).is_none());
            }
        };
        let block = |f: &dyn Fn(&mut Writer)| {
            let mut w = Writer::default();
            f(&mut w);
            w
        };
        check(block(&|w| w.put(7, 3)), Error::BlockType);
        let mut w = block(&|w| w.stored(true, b"abc"));
        w.out[3] ^= 1;
        check(w, Error::StoredLength);

        // Symbols that DEFLATE reserves, in a fixed block.
        for s in 6..8 {
            check(
                block(&|w| {
                    w.put(3, 3);
                    w.code((0xC0 + s, 8));
                }),
                Error::Data,
            );
        }
        for s in 30..32 {
            let data = block(&|w| {
                w.put(3, 3);
                w.code((0x30 + 65, 8));
                w.code((1, 7));
                w.code((s, 5));
            });
            check(data, Error::Data);
        }
        // A match before the start of the text.
        check(
            block(&|w| w.fixed(true, &[Token::Match { len: 3, dist: 1 }])),
            Error::Data,
        );

        // Dynamic headers. `a` and `end` have one bit each.
        let mut lens = vec![0u8; 257];
        (lens[97], lens[256]) = (1, 1);
        let a = [Token::Literal(b'a')];
        let one = |litlen: &[u8], dist: &[u8], tokens: &[Token]| {
            let mut w = Writer::default();
            w.header(true, litlen, dist, true);
            w.tokens(tokens, litlen, dist);
            w
        };
        // Allowed: no distance code, or a single one.
        assert_eq!(own(&one(&lens, &[0], &a).out, 1, 0).unwrap(), b"a");
        let with = |mut l: Vec<u8>, set: &[(usize, u8)]| {
            for &(s, n) in set {
                l.resize(l.len().max(s + 1), 0);
                l[s] = n;
            }
            l
        };
        let run = with(lens.clone(), &[(256, 2), (257, 2)]);
        let ab = [a[0], Token::Match { len: 3, dist: 1 }];
        assert_eq!(own(&one(&run, &[1], &ab).out, 4, 0).unwrap(), b"aaaa");
        // The other half of a single distance code, and a match without any.
        for (dist, bit) in [(1, 1), (0, 0), (0, 1)] {
            let mut w = Writer::default();
            w.header(true, &run, &[dist], true);
            let c = codes(&run);
            w.code(c[97]);
            w.code(c[257]);
            w.put(bit, 1);
            check(w, Error::Data);
        }
        // Over-subscribed, incomplete, without an end.
        for (l, d) in [
            (with(lens.clone(), &[(98, 1)]), vec![0]),
            (with(lens.clone(), &[(98, 15)]), vec![0]),
            (with(lens.clone(), &[(256, 2)]), vec![0]),
            (with(lens.clone(), &[(256, 0), (98, 1)]), vec![0]),
            (lens.clone(), vec![1, 1, 1]),
            (lens.clone(), vec![1, 2]),
            (lens.clone(), vec![2]),
        ] {
            check(block(&|w| w.header(true, &l, &d, true)), Error::CodeLengths);
        }
        // 287 literal/length codes, 31 distance codes.
        check(
            block(&|w| w.header(true, &with(lens.clone(), &[(286, 0)]), &[0], true)),
            Error::CodeLengths,
        );
        check(
            block(&|w| w.header(true, &lens, &[0; 31], true)),
            Error::CodeLengths,
        );
        // The code lengths' own code: over-subscribed, incomplete, empty.
        for pre in [&[1, 1, 1][..], &[1, 2], &[1], &[0]] {
            let data = block(&|w| {
                w.put(5, 3);
                w.put(0, 14);
                for i in 0..4 {
                    w.put(pre.get(i).copied().unwrap_or(0), 3);
                }
            });
            check(data, Error::CodeLengths);
        }
        // A repeat with nothing before it, and one that goes too far.
        for (first, last) in [(16, 0), (18, 1)] {
            let data = block(&|w| {
                w.put(5, 3);
                w.put(0, 10);
                w.put(15, 4);
                for s in PRE_ORDER {
                    w.put(if s < 13 { 4 } else { 5 }, 3);
                }
                let pre: Vec<u8> = (0..19).map(|s| if s < 13 { 4 } else { 5 }).collect();
                let pre = codes(&pre);
                w.code(pre[first]);
                w.put(127 * last, if last == 1 { 7 } else { 2 });
                w.code(pre[18]);
                w.put(127, 7);
            });
            check(data, Error::CodeLengths);
        }
        // The input ends inside a code: the end's seven bits, of which five
        // are in the first byte.
        assert_eq!(own(&[3], 10, 0), Err(Error::Truncated));
        assert_eq!(own(&[3, 0], 10, 0), Ok(vec![]));
        assert_eq!(own(&[], 10, 0), Err(Error::Truncated));
    }

    /// Damage `data` in one to four places.
    pub(in crate::inflate) fn damage(rng: &mut Rng, data: &mut [u8]) {
        let from = if rng.below(4) == 0 {
            data.len().min(80)
        } else {
            data.len()
        };
        for _ in 0..[1, 1, 1, 2, 4][rng.below(5)] {
            let i = rng.below(from);
            data[i] = if rng.below(2) == 0 {
                data[i] ^ 1 << rng.below(8)
            } else {
                rng.next() as u8
            };
        }
    }

    /// Decode damaged copies of `streams`. `own` must not panic, and must agree
    /// with flate2 on whether the stream is good and on its text.
    fn corrupt(name: &str, streams: &[(Vec<u8>, usize)], n: usize) {
        let counts: [AtomicUsize; 3] = Default::default();
        const THREADS: usize = 12;
        std::thread::scope(|s| {
            for t in 0..THREADS {
                let counts = &counts;
                s.spawn(move || {
                    let mut rng = Rng(100 + t as u64);
                    let mut either = [Inflater::new(), Inflater::portable()];
                    let mut out = vec![0; 65536 + 1024];
                    for i in 0..n.div_ceil(THREADS) {
                        let (good, len) = &streams[rng.below(streams.len())];
                        let mut data = good.clone();
                        damage(&mut rng, &mut data);
                        // Exactly the text's length, or room to go on.
                        let room = if i % 2 == 0 { *len } else { len + 1024 };
                        let d = &mut either[(i % 8 == 0) as usize];
                        let got = catch_unwind(AssertUnwindSafe(|| {
                            d.inflate(&data, &mut out[..room])
                                .map(|n| out[..n].to_vec())
                        }));
                        let want = reference(&data, room);
                        let kind = match (&got, &want) {
                            (Ok(Err(_)), None) => 0,
                            (Ok(Ok(a)), Some(b)) if a == b => 1 + (a.len() == *len) as usize,
                            _ => {
                                let file = std::env::temp_dir().join(format!(
                                    "houki-inflate-failure-{}-{t}-{i}.bin",
                                    std::process::id()
                                ));
                                std::fs::write(&file, &data).unwrap();
                                panic!(
                                    "room {room}: panic or disagreement, see {}",
                                    file.display()
                                );
                            }
                        };
                        counts[kind].fetch_add(1, Ordering::Relaxed);
                    }
                });
            }
        });
        let [err, other, same] = counts.map(|c| c.into_inner());
        println!(
            "{name}: {} damaged streams, {err} refused, {other} of another length, \
             {same} of the same length (each equal to flate2's)",
            err + other + same
        );
    }

    #[test]
    fn corruption_synthetic() {
        let mut rng = Rng(5);
        let mut streams = Vec::new();
        for text in texts().into_iter().filter(|t| !t.is_empty()) {
            for level in [0, 1, 6, 9] {
                streams.push((deflate(&text, level), text.len()));
            }
        }
        for _ in 0..1000 {
            let (data, text) = random_stream(&mut rng, 65536);
            streams.push((data, text.len()));
        }
        corrupt("synthetic", &streams, CORRUPT_SYNTHETIC);
    }

    /// bgzip's blocks of table-like and ordinary text, damaged.
    #[test]
    fn corruption_bgzip_blocks() {
        /// The text bgzip puts into one block.
        const BLOCK: usize = 0xff00;
        let mut rng = Rng(6);
        let words = [
            "the ", "of ", "block ", "text ", "0.5\t", "chr1\t", "PASS\t", ".\n",
        ];
        let mut ordinary = Vec::new();
        while ordinary.len() < 4 * BLOCK {
            ordinary.extend(words[rng.below(words.len())].bytes());
        }
        let mut texts = vec![ordinary];
        for fields in [5, 100, 3000] {
            texts.push(table(&mut rng, fields, 4 * BLOCK));
        }
        let mut streams = Vec::new();
        for text in &texts {
            for level in [1, 6, 9] {
                for block in text.chunks(BLOCK) {
                    streams.push((deflate(block, level), block.len()));
                }
            }
        }
        corrupt("bgzip blocks", &streams, CORRUPT_BLOCKS);
    }
}
