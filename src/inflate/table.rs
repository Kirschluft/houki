//! A BGZF block of a table inflated without its genotypes ever being text.
//!
//! In a clean row every field after the ninth is `a|b` and a tab, so a match
//! that lies within such fields, both ends at the same place of a field, copies
//! whole alleles: two bits a field rather than four bytes. Only the text
//! around the genotypes is written out. The block's CRC32 is still checked:
//! `Folded` gives the CRC32 of the genotypes' text from their bits.
//!
//! Anything else (another genotype, a wrong number of fields, a `\r`, a
//! damaged stream) is not told apart here: `BitTable::inflate` gives up, and the
//! caller reads the block as text, which finds and names what is wrong. When
//! this pays, and what becomes of the alleles, is in `input/blocks.rs`.

use super::{
    Bits, DIST_PRIMARY, DIST_SIZE, END, Error, IN_ROOM, Inflater, LITERAL, LITLEN_SIZE, LOW, PAIR,
    SPECIAL, SUBTABLE, TAIL, TAIL_DATA, extra, sub_entry,
};
use crate::textio::up_to_newline;

/// The most text of a block.
const TEXT: usize = 1 << 16;
/// Bytes of text compared, and written, per step.
const STEP: usize = 32;
/// What a copy may write past its end.
const PAD: usize = 2 * STEP;
/// Parts of rows in a block, at most: a block of more rows is read as text.
const ROWS: usize = 1024;
/// Room for a block's alleles, in bytes: a bit for each two bytes of text, and
/// up to a word more for each part, since each starts one. A power of two, so
/// that a mask replaces the bounds check.
const ALLELES: usize = 1 << 14;
const _: () = assert!(ALLELES >= TEXT / 16 + 8 * ROWS);
/// Text per entry of `BitTable::unit`.
const UNIT: usize = 16;

/// Where a block's text starts in the table.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Place {
    /// In a row's fields before its genotypes, after so many tabs.
    Fields(usize),
    /// So many bytes into a row's genotypes. At `4 * samples - 1`, the line
    /// end is next.
    Genotypes(usize),
}

/// A block's part of one row's genotypes, and the text before it.
#[derive(Clone, Copy, Default, Debug)]
pub struct Part {
    /// Where the text before it starts: that of the line end of the row
    /// before, if it is in this block, and of this row's fields.
    pub text: usize,
    /// Its row's tabs before the genotypes, if all nine are in this block.
    pub tab: [u16; 9],
    /// Where the part starts and ends in the block's text.
    pub start: usize,
    pub end: usize,
    /// The first genotype's place in the block's text; negative if in one before.
    col0: isize,
    /// The row's alleles are the bits of `BitTable::bits` from `8 * word0` on;
    /// those before the block's text would be before the buffer.
    word0: isize,
}

impl Part {
    /// Alleles of the row before this part and up to its end.
    pub fn alleles(&self) -> (usize, usize) {
        let allele = |at: usize| (at as isize - self.col0 + 1) as usize / 2;
        (allele(self.start), allele(self.end))
    }

    /// Bytes of the row's genotypes up to the part's end.
    pub fn read(&self) -> usize {
        (self.end as isize - self.col0) as usize
    }

    /// The bit of `BitTable::bits` for the first allele at or after text `at`.
    #[inline(always)]
    fn bit(&self, at: usize) -> usize {
        (at as isize + self.shift()) as usize >> 1
    }

    #[inline(always)]
    fn shift(&self) -> isize {
        128 * self.word0 - self.col0 + 1
    }
}

pub struct BitTable {
    /// The text outside the genotypes, each byte at its place in the block's
    /// text; 0 where a genotype is.
    text: Box<[u8; TEXT + PAD]>,
    bits: Box<[u8; ALLELES + 32]>,
    /// For each `UNIT` of text, 1 + the last part with genotypes in it. A match
    /// from a part before that one (the fields between are shorter than a unit)
    /// finds no genotypes there, and the block is read as text.
    unit: Box<[u16; TEXT / UNIT]>,
    /// The entries of `unit` in use.
    units: usize,
    parts: Vec<Part>,
    /// The text after the last part starts here.
    rest: usize,
    len: usize,
    end: Place,
    folded: Folded,
}

/// What comes next in the text.
#[derive(Clone, Copy, PartialEq)]
enum Next {
    Genotypes,
    LineEnd,
    Fields,
}

/// The state of `BitTable::symbols` between DEFLATE blocks.
struct Out {
    op: usize,
    next: Next,
    /// The current row's genotypes in this block (`Next::Genotypes`).
    part: Part,
    part_end: usize,
    text: usize,
    tabs: usize,
    tab: [u16; 9],
    /// The first unused word of `bits`.
    word: usize,
    /// Any bit: some genotype was not one.
    err: u8,
    samples: usize,
}

const FIELD: [u8; 4] = *b"0|0\t";
/// The bits of each byte of a field that do not depend on the alleles.
const FIXED: [u8; 4] = [0xFE, 0xFF, 0xFE, 0xFF];

/// Why a loop over symbols ends: it needs more input at hand, the DEFLATE
/// block has ended, or text of another kind follows.
enum Stop {
    Input,
    End,
    Turn,
}

/// An entry `$e` that is not a literal nor a length of the primary table; in
/// a loop that `break`s with a `Stop`.
macro_rules! special {
    ($b:ident, $d:ident, $e:ident, $literal:block) => {
        if $e & SPECIAL != 0 {
            if $e & SUBTABLE != 0 {
                $b.drop($e);
                $e = $d.litlen[sub_entry($b.buf, $e) & (LITLEN_SIZE - 1)];
                if $e & LITERAL != 0 $literal
            }
            if $e & END != 0 {
                $b.drop($e);
                break Stop::End;
            }
            if $e & SPECIAL != 0 {
                return Err(Error::Data);
            }
        }
    };
}

/// The distance and length of a match whose length has the entry `$e`.
macro_rules! matched {
    ($b:ident, $d:ident, $e:ident) => {{
        let len = ($e >> 16) as usize + extra($b.buf, $e);
        $b.drop($e);
        if $b.used > 63 - 28 {
            $b.refill();
        }
        let mut e = $d.dist[$b.buf as usize & (DIST_PRIMARY - 1)];
        if e & SPECIAL != 0 {
            if e & SUBTABLE == 0 {
                return Err(Error::Data);
            }
            $b.drop(e);
            e = $d.dist[sub_entry($b.buf, e) & (DIST_SIZE - 1)];
            if e & SPECIAL != 0 {
                return Err(Error::Data);
            }
        }
        let dist = (e >> 16) as usize + extra($b.buf, e);
        $b.drop(e);
        (dist, len)
    }};
}

impl BitTable {
    pub fn new() -> BitTable {
        BitTable {
            text: vec![0; TEXT + PAD].try_into().unwrap(),
            bits: vec![0; ALLELES + 32].try_into().unwrap(),
            unit: vec![0; TEXT / UNIT].try_into().unwrap(),
            units: 0,
            parts: Vec::new(),
            rest: 0,
            len: 0,
            end: Place::Fields(0),
            folded: Folded::new(),
        }
    }

    /// The length of the text of the block last inflated.
    pub fn len(&self) -> usize {
        self.len
    }

    /// The parts of rows with genotypes in the block last inflated.
    pub fn parts(&self) -> &[Part] {
        &self.parts
    }

    /// The text before a part's genotypes.
    pub fn text(&self, p: &Part) -> &[u8] {
        &self.text[p.text..p.start]
    }

    /// The text after the last genotypes, and where the block's text ends.
    pub fn end(&self) -> (&[u8], Place) {
        (&self.text[self.rest..self.len], self.end)
    }

    /// Write a part's alleles into its row's words, whose bits before the
    /// part's stay and after it are cleared up to the word's end.
    pub fn alleles(&self, p: &Part, row: &mut [u64]) {
        let (from, to) = p.alleles();
        if from == to {
            return;
        }
        let (first, last) = (from / 64, (to - 1) / 64);
        let at = (p.word0 + first as isize) as usize * 8;
        let bytes = &self.bits[at..at + 8 * (last - first + 1)];
        let kept = row[first] & !(u64::MAX << (from % 64));
        for (w, b) in row[first..=last].iter_mut().zip(bytes.as_chunks::<8>().0) {
            *w = u64::from_le_bytes(*b);
        }
        row[first] = row[first] & u64::MAX << (from % 64) | kept;
        row[last] &= u64::MAX >> (63 - (to - 1) % 64);
    }

    /// Inflate the raw DEFLATE stream `input` of a block whose text has `len`
    /// bytes, starts at `at` in a table of `samples` samples, and has this
    /// CRC32. False if the block is not all that, or its rows are not clean:
    /// then nothing is to be read from the table.
    pub fn inflate(
        &mut self,
        d: &mut Inflater,
        input: &[u8],
        at: Place,
        samples: usize,
        len: usize,
        crc: u32,
    ) -> bool {
        // The text of the block before; the rest is 0 already.
        for p in &self.parts {
            self.text[p.text..p.start + PAD].fill(0);
        }
        self.text[self.rest..self.len + PAD].fill(0);
        self.unit[..self.units].fill(0);
        self.units = 0;
        self.parts.clear();
        self.rest = 0;
        self.len = 0;
        if samples == 0 || len > TEXT {
            return false;
        }
        let mut o = Out {
            op: 0,
            next: Next::Fields,
            part: Part::default(),
            part_end: 0,
            text: 0,
            tabs: 0,
            tab: [0; 9],
            word: 0,
            err: 0,
            samples,
        };
        match at {
            Place::Fields(tabs) => o.tabs = tabs,
            Place::Genotypes(q) if q == 4 * samples - 1 => o.next = Next::LineEnd,
            Place::Genotypes(q) => o.begin(q, 0),
        }
        let ok = self.stream(d, input, &mut o);
        self.rest = o.text;
        self.len = o.op;
        if ok.is_err() || o.op != len || o.err != 0 {
            self.text.fill(0);
            self.parts.clear();
            (self.rest, self.len) = (0, 0);
            return false;
        }
        self.end = match o.next {
            Next::Fields => Place::Fields(o.tabs),
            // Usually at the end of the row's genotypes, or `len` is `TEXT`.
            Next::LineEnd => match self.parts.last() {
                Some(p) if p.end == len => Place::Genotypes((len as isize - p.col0) as usize),
                _ => Place::Genotypes(4 * samples - 1),
            },
            Next::Genotypes => {
                self.close(&mut o, true);
                self.rest = o.op;
                Place::Genotypes((o.op as isize - o.part.col0) as usize)
            }
        };
        self.crc() == crc
    }

    fn stream(&mut self, d: &mut Inflater, input: &[u8], o: &mut Out) -> Result<(), Error> {
        let mut tail = [0u8; TAIL];
        let tail_start = input.len().saturating_sub(TAIL_DATA);
        tail[..input.len() - tail_start].copy_from_slice(&input[tail_start..]);
        let mut b = Bits::at(input, &tail, 0);
        loop {
            b.reserve()?;
            b.refill();
            let last = b.buf & 1 != 0;
            let kind = b.buf >> 1 & 3;
            b.drop(3);
            match kind {
                1 => d.fixed_tables(),
                2 => d.dynamic_tables(&mut b)?,
                // Stored text is rare in a table: read it as text.
                _ => return Err(Error::BlockType),
            }
            while !self.symbols(d, &mut b, o)? {
                b.reserve()?;
            }
            if b.byte() > input.len() {
                return Err(Error::Truncated);
            }
            if last {
                return Ok(());
            }
        }
    }

    /// The current part ends at `o.op`: keep it, for the matches to come.
    fn close(&mut self, o: &mut Out, last: bool) {
        let mut p = o.part;
        p.end = o.op;
        o.part = p;
        self.parts.push(p);
        if p.end > p.start && !last {
            let k = self.parts.len() as u16;
            self.units = (p.end - 1) / UNIT + 1;
            self.unit[p.start / UNIT..self.units].fill(k);
        }
        // The words used, with those that hold no bit of the block's text.
        o.word = (p.word0 + p.alleles().1.div_ceil(64) as isize) as usize;
        o.text = o.op;
        o.tabs = 0;
    }

    /// `Inflater::symbols` for a table.
    #[inline(never)]
    fn symbols(&mut self, d: &Inflater, b: &mut Bits, o: &mut Out) -> Result<bool, Error> {
        #[cfg(target_arch = "x86_64")]
        if let Some(super::Bmi2(())) = d.bmi2 {
            // SAFETY: there is a `Bmi2` only where the processor has the
            // features that the function enables.
            #[allow(unsafe_code)]
            return unsafe { self.symbols_bmi2(d, b, o) };
        }
        self.symbols_any(d, b, o, low)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
    fn symbols_bmi2(&mut self, d: &Inflater, b: &mut Bits, o: &mut Out) -> Result<bool, Error> {
        self.symbols_any(d, b, o, |c| low_avx2(c))
    }

    #[inline(always)]
    fn symbols_any(
        &mut self,
        d: &Inflater,
        b: &mut Bits,
        o: &mut Out,
        low: impl Fn(&[u8; STEP]) -> u32,
    ) -> Result<bool, Error> {
        loop {
            let stop = if o.next == Next::Genotypes {
                self.genotypes_loop(d, b, o)?
            } else {
                self.text_loop(d, b, o, &low)?
            };
            match stop {
                Stop::Input => return Ok(false),
                Stop::End => return Ok(true),
                Stop::Turn => {}
            }
        }
    }

    #[inline(always)]
    fn genotypes_loop(
        &mut self,
        d: &Inflater,
        bits: &mut Bits,
        o: &mut Out,
    ) -> Result<Stop, Error> {
        if bits.rest.len() < IN_ROOM {
            return Ok(Stop::Input);
        }
        let mut b = *bits;
        let mut op = o.op;
        b.refill();
        let mut next = d.next(&b);
        let part_end = o.part_end;
        let (col0, shift) = (o.part.col0, o.part.shift());
        let low = col0.max(0) as usize;
        let mut err = 0;
        let stop = loop {
            if b.rest.len() < IN_ROOM {
                break Stop::Input;
            }
            let mut e = next;
            macro_rules! literal {
                ($e:expr) => {
                    b.drop($e);
                    byte!(($e >> 16) as u8, {
                        // The row has ended, not so the pair.
                        if $e & PAIR != 0 {
                            self.byte(o, ($e >> 8) as u8)?;
                            op = o.op;
                        }
                    });
                    if $e & PAIR != 0 {
                        byte!(($e >> 8) as u8, {});
                    }
                };
            }
            macro_rules! byte {
                ($c:expr, $rest:block) => {
                    let c = $c;
                    let k = (op as isize - col0) as usize & 3;
                    err |= (c ^ FIELD[k]) & FIXED[k];
                    // After a separator's place, the next allele's: no bit
                    // there counts yet.
                    put(&mut self.bits, (op as isize + shift) as usize >> 1, (c & 1) as u64);
                    op += 1;
                    if op == part_end {
                        o.op = op;
                        self.close(o, false);
                        o.next = Next::LineEnd;
                        $rest
                        break Stop::Turn;
                    }
                };
            }
            if e & LITERAL != 0 {
                literal!(e);
                e = d.next(&b);
                if e & LITERAL != 0 {
                    literal!(e);
                    b.refill();
                    next = d.next(&b);
                    continue;
                }
            }
            special!(b, d, e, {
                literal!(e);
                b.refill();
                next = d.next(&b);
                continue;
            });
            let (dist, len) = matched!(b, d, e);
            b.refill();
            next = d.next(&b);
            let end = op + len;
            // Most: within the row, from within it, to the same place of a
            // field.
            if end < part_end && op - low >= dist && dist & 3 == 0 {
                let to = (op as isize + shift) as usize >> 1;
                copy(&mut self.bits, to, dist / 2, len / 2 + 1);
                op = end;
                continue;
            }
            let from = check(op, dist, len)?;
            if end < part_end
                && let Some(there) = self.source(from, len, op as isize - col0)
            {
                let from = (from as isize + there) as usize >> 1;
                let to = (op as isize + shift) as usize >> 1;
                copy(&mut self.bits, to, to - from, len / 2 + 1);
                op = end;
                continue;
            }
            o.op = op;
            self.across(o, from, len)?;
            op = o.op;
            if o.next != Next::Genotypes || o.part_end != part_end {
                break Stop::Turn;
            }
        };
        o.err |= err;
        o.op = op;
        *bits = b;
        Ok(stop)
    }

    #[inline(always)]
    fn text_loop(
        &mut self,
        d: &Inflater,
        bits: &mut Bits,
        o: &mut Out,
        low: impl Fn(&[u8; STEP]) -> u32,
    ) -> Result<Stop, Error> {
        if bits.rest.len() < IN_ROOM {
            return Ok(Stop::Input);
        }
        let mut b = *bits;
        let mut op = o.op;
        b.refill();
        let mut next = d.next(&b);
        // The first byte may have to be a line end.
        let mut special = if o.next == Next::LineEnd { !0 } else { LOW };
        let stop = 'text: loop {
            if b.rest.len() < IN_ROOM {
                break Stop::Input;
            }
            let mut e = next;
            macro_rules! literal {
                ($e:expr) => {
                    b.drop($e);
                    let (c, c2) = (($e >> 16) as u8, ($e >> 8) as u8);
                    if $e & special != 0 {
                        o.op = op;
                        self.byte(o, c)?;
                        if $e & PAIR != 0 {
                            self.byte(o, c2)?;
                        }
                        op = o.op;
                        if o.next == Next::Genotypes {
                            break Stop::Turn;
                        }
                        special = if o.next == Next::LineEnd { !0 } else { LOW };
                    } else {
                        let Some(t) = self.text.get_mut(op..).and_then(|t| t.first_chunk_mut()) else {
                            return Err(Error::Data);
                        };
                        *t = [c, c2];
                        op += 1 + ($e / PAIR & 1) as usize;
                    }
                };
            }
            if e & LITERAL != 0 {
                literal!(e);
                e = d.next(&b);
                if e & LITERAL != 0 {
                    literal!(e);
                    e = d.next(&b);
                    if e & LITERAL != 0 {
                        literal!(e);
                        b.refill();
                        next = d.next(&b);
                        continue;
                    }
                }
            }
            special!(b, d, e, {
                literal!(e);
                b.refill();
                next = d.next(&b);
                continue;
            });
            let (dist, mut len) = matched!(b, d, e);
            b.refill();
            next = d.next(&b);
            let mut from = check(op, dist, len)?;
            if special == LOW && dist >= len.min(2 * STEP) {
                loop {
                    let c: [[u8; STEP]; 2] = [
                        *self.text[from..].first_chunk().unwrap(),
                        *self.text[from + STEP..].first_chunk().unwrap(),
                    ];
                    let to: &mut [u8; 2 * STEP] = self.text[op..].first_chunk_mut().unwrap();
                    to[..STEP].copy_from_slice(&c[0]);
                    to[STEP..].copy_from_slice(&c[1]);
                    let m = low(&c[0]) as u64 | (low(&c[1]) as u64) << STEP;
                    let n = m.trailing_zeros() as usize;
                    if n >= len {
                        op += len;
                        continue 'text;
                    }
                    op += n;
                    from += n;
                    len -= n;
                    if n < 2 * STEP {
                        break;
                    }
                }
            }
            o.op = op;
            self.across(o, from, len)?;
            op = o.op;
            match o.next {
                Next::Genotypes => break Stop::Turn,
                Next::LineEnd => special = !0,
                Next::Fields => special = LOW,
            }
        };
        o.op = op;
        *bits = b;
        Ok(stop)
    }

    /// The `Part::shift` of the genotypes that a match of `len` bytes from
    /// `from` lies in, if it does, and starts at the same byte of a field as
    /// `offset`.
    #[inline(always)]
    fn source(&self, from: usize, len: usize, offset: isize) -> Option<isize> {
        let k = self.unit[from / UNIT % (TEXT / UNIT)] as usize;
        let p = self.parts.get(k.wrapping_sub(1))?;
        let within = from >= p.start && from + len <= p.end;
        (within && (from as isize - p.col0 - offset) & 3 == 0).then_some(p.shift())
    }

    /// A match that is not within one kind of text, or not like its source.
    #[inline(never)]
    fn across(&mut self, o: &mut Out, mut from: usize, mut len: usize) -> Result<(), Error> {
        let dist = o.op - from;
        'match_: while len > 0 {
            match o.next {
                Next::Genotypes => {
                    // As much as this row's genotypes and the source's take.
                    let mut n = len.min(o.part_end - o.op);
                    let offset = o.op as isize - o.part.col0;
                    let source = if from as isize >= o.part.col0 {
                        (dist & 3 == 0).then_some(o.part.shift())
                    } else {
                        let k = self.unit[from / UNIT % (TEXT / UNIT)] as usize;
                        let p = self.parts.get(k.wrapping_sub(1));
                        let p = p.filter(|p| from >= p.start && from < p.end);
                        n = n.min(p.map_or(1, |p| p.end - from));
                        p.filter(|p| (from as isize - p.col0 - offset) & 3 == 0)
                            .map(|p| p.shift())
                    };
                    if let Some(shift) = source {
                        let at = (from as isize + shift) as usize >> 1;
                        let to = o.part.bit(o.op);
                        copy(&mut self.bits, to, to - at, n / 2 + 1);
                        o.op += n;
                        if o.op == o.part_end {
                            self.close(o, false);
                            o.next = Next::LineEnd;
                        }
                    } else {
                        n = 1;
                        let c = self.at(o, from);
                        self.byte(o, c)?;
                    }
                    from += n;
                    len -= n;
                }
                Next::Fields if dist >= len.min(STEP) => {
                    let c: [u8; STEP] = *self.text[from..].first_chunk().unwrap();
                    *self.text[o.op..].first_chunk_mut().unwrap() = c;
                    let mut n = len.min(STEP);
                    let mut m = low(&c) & u32::MAX >> (STEP - n);
                    while m != 0 {
                        let i = m.trailing_zeros() as usize;
                        m &= m - 1;
                        if c[i & (STEP - 1)] != b'\t' || o.tabs >= 9 {
                            // The end of the source's text, or a wrong byte.
                            if i == 0 {
                                let c = self.at(o, from);
                                self.byte(o, c)?;
                                from += 1;
                                len -= 1;
                                continue 'match_;
                            }
                            n = i;
                            break;
                        }
                        o.tab[o.tabs] = (o.op + i) as u16;
                        o.tabs += 1;
                        if o.tabs == 9 {
                            n = i + 1;
                            break;
                        }
                    }
                    o.op += n;
                    from += n;
                    len -= n;
                    if o.tabs == 9 {
                        self.genotypes(o)?;
                    }
                }
                Next::LineEnd if self.text[from] == b'\n' => {
                    self.text[o.op] = b'\n';
                    o.op += 1;
                    from += 1;
                    len -= 1;
                    o.next = Next::Fields;
                }
                _ => {
                    let c = self.at(o, from);
                    self.byte(o, c)?;
                    from += 1;
                    len -= 1;
                }
            }
        }
        Ok(())
    }

    /// The byte of the block's text at `at`, before `o.op`.
    fn at(&self, o: &Out, at: usize) -> u8 {
        let p = if o.next == Next::Genotypes && at as isize >= o.part.col0 {
            &o.part
        } else {
            let k = self.unit[at / UNIT] as usize;
            match self.parts.get(k.wrapping_sub(1)) {
                Some(p) if (p.start..p.end).contains(&at) => p,
                _ => return self.text[at],
            }
        };
        let k = (at as isize - p.col0) as usize & 3;
        let bit = p.bit(at);
        FIELD[k]
            | if k & 1 == 0 {
                self.bits[bit / 8] >> (bit % 8) & 1
            } else {
                0
            }
    }

    /// Add one byte of text, whatever comes next.
    fn byte(&mut self, o: &mut Out, c: u8) -> Result<(), Error> {
        if o.op >= TEXT {
            return Err(Error::Data);
        }
        match o.next {
            Next::Genotypes => {
                let k = (o.op as isize - o.part.col0) as usize & 3;
                o.err |= (c ^ FIELD[k]) & FIXED[k];
                put(&mut self.bits, o.part.bit(o.op), (c & 1) as u64);
                o.op += 1;
                if o.op == o.part_end {
                    self.close(o, false);
                    o.next = Next::LineEnd;
                }
                return Ok(());
            }
            Next::LineEnd if c == b'\n' => o.next = Next::Fields,
            Next::Fields if c == b'\t' && o.tabs < 9 => {
                o.tab[o.tabs] = o.op as u16;
                o.tabs += 1;
            }
            Next::Fields if c > b'\n' => {}
            _ => return Err(Error::Data),
        }
        self.text[o.op] = c;
        o.op += 1;
        if o.tabs == 9 {
            self.genotypes(o)?;
        }
        Ok(())
    }

    /// A row's genotypes start.
    #[inline]
    fn genotypes(&mut self, o: &mut Out) -> Result<(), Error> {
        // What a copy wrote past its end.
        self.text[o.op..].first_chunk_mut::<PAD>().unwrap().fill(0);
        let row = &self.text[o.text..];
        let row = if row[0] == b'\n' { &row[1..] } else { row };
        if self.parts.len() + 2 > ROWS || row[0] == b'#' {
            return Err(Error::Data);
        }
        o.begin(0, o.op);
        if o.op == TEXT {
            self.close(o, false);
            o.next = Next::LineEnd;
        }
        Ok(())
    }

    /// The CRC32 of the block's text.
    fn crc(&mut self) -> u32 {
        let mut r = !0u32;
        for p in &self.parts {
            r = Folded::text(r, &mut self.text[p.text..p.start]);
            r = self.folded.genotypes(r, &mut self.bits[..], p);
        }
        !Folded::text(r, &mut self.text[self.rest..self.len])
    }
}

impl Out {
    /// A row's genotypes go on here, `q` bytes into them, at text `at`.
    fn begin(&mut self, q: usize, at: usize) {
        self.part = Part {
            text: self.text,
            tab: self.tab,
            start: at,
            end: at,
            col0: at as isize - q as isize,
            word0: self.word as isize - (q.div_ceil(2) / 64) as isize,
        };
        // At the longest text's end nothing can follow, as if the row ended.
        self.part_end = TEXT.min(at + 4 * self.samples - 1 - q);
        self.next = Next::Genotypes;
    }
}

/// A bit for each byte of `c` that is `\n` or below: a tab, a line end, or the
/// 0 that stands for genotypes.
#[inline(always)]
fn low(c: &[u8; STEP]) -> u32 {
    if !c.iter().fold(false, |any, &b| any | (b <= b'\n')) {
        return 0;
    }
    let words = c.as_chunks::<8>().0.iter().rev();
    words.fold(0, |m, w| {
        let high = up_to_newline(u64::from_le_bytes(*w)) >> 7;
        m << 8 | (high.wrapping_mul(0x0102_0408_1020_4080) >> 56) as u32
    })
}

/// `low` in fewer instructions.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn low_avx2(c: &[u8; STEP]) -> u32 {
    use std::arch::x86_64::*;
    let w = |k: usize| i64::from_le_bytes(c.as_chunks::<8>().0[k]);
    let c = _mm256_set_epi64x(w(3), w(2), w(1), w(0));
    let low = _mm256_cmpeq_epi8(_mm256_min_epu8(c, _mm256_set1_epi8(b'\n' as i8)), c);
    _mm256_movemask_epi8(low) as u32
}

/// Where a match of `len` bytes starts, if both it and its source are within
/// the text.
#[inline(always)]
fn check(op: usize, dist: usize, len: usize) -> Result<usize, Error> {
    if dist > op || op + len > TEXT {
        return Err(Error::Data);
    }
    Ok(op - dist)
}

type AlleleBytes = [u8; ALLELES + 32];

/// Set the bits from `at` on to those of `w`, 57 of them or more; what is
/// beyond the last allele is not read before it is written.
#[inline(always)]
fn put(bits: &mut AlleleBytes, at: usize, w: u64) {
    let to: &mut [u8; 8] = bits[at / 8 % ALLELES..].first_chunk_mut().unwrap();
    let kept = to[0] as u64 & ((1 << (at % 8)) - 1);
    *to = (kept | w << (at % 8)).to_le_bytes();
}

/// 57 bits or more from `at` on.
#[inline(always)]
fn get(bits: &AlleleBytes, at: usize) -> u64 {
    let from: &[u8; 8] = bits[at / 8 % ALLELES..].first_chunk().unwrap();
    u64::from_le_bytes(*from) >> (at % 8)
}

/// Bits written at a time.
const N: usize = 56;

/// By half a distance: what repeats so many pairs of bits over a word, and
/// the most bits up to `N` that are whole repeats.
static REPEAT: [(u64, u64); N / 2] = {
    let mut t = [(0, 0); N / 2];
    let mut k = 1;
    while k < N / 2 {
        let mut i = 0;
        while i < 64 {
            t[k].0 |= 1 << i;
            i += 2 * k;
        }
        t[k].1 = (N - N % (2 * k)) as u64;
        k += 1;
    }
    t
};

/// Copy `n` bits or a few more to `to` from `dist` before, an even distance,
/// as a match does: its source may reach into it.
#[inline(always)]
fn copy(bits: &mut AlleleBytes, to: usize, dist: usize, n: usize) {
    let w = get(bits, to.wrapping_sub(dist) % (8 * ALLELES));
    if dist >= N {
        put(bits, to, w);
        let mut i = N;
        while i < n {
            let w = get(bits, to + i - dist);
            put(bits, to + i, w);
            i += N;
        }
    } else {
        let (times, step) = REPEAT[dist / 2 % (N / 2)];
        let w = (w & ((1 << dist) - 1)).wrapping_mul(times);
        let step = step as usize;
        put(bits, to, w);
        put(bits, to + step, w);
        put(bits, to + 2 * step, w);
        let mut i = 3 * step;
        while i < n {
            put(bits, to + i, w);
            i += step.max(1);
        }
    }
}

const POLY: u32 = 0xEDB8_8320;
const ONE: u32 = 1 << 31;

/// `BYTE[k][v]`: the register after the byte `v` and k bytes of 0.
static BYTE: [[u32; 256]; 8] = {
    let mut t = [[0u32; 256]; 8];
    let mut v = 0;
    while v < 256 {
        let (mut r, mut i) = (v as u32, 0);
        while i < 8 {
            r = times_x(r);
            i += 1;
        }
        t[0][v] = r;
        v += 1;
    }
    let mut k = 1;
    while k < 8 {
        let mut v = 0;
        while v < 256 {
            let r = t[k - 1][v];
            t[k][v] = r >> 8 ^ t[0][r as usize & 255];
            v += 1;
        }
        k += 1;
    }
    t
};

const fn times_x(r: u32) -> u32 {
    r >> 1 ^ (POLY & (r & 1).wrapping_neg())
}

/// The product modulo the CRC's polynomial.
fn times(a: u32, mut b: u32) -> u32 {
    let mut p = 0;
    for i in (0..32).rev() {
        p ^= b & (a >> i & 1).wrapping_neg();
        b = times_x(b);
    }
    p
}

fn power(mut a: u32, mut n: u32) -> u32 {
    let mut p = ONE;
    while n > 0 {
        if n & 1 != 0 {
            p = times(p, a);
        }
        a = times(a, a);
        n >>= 1;
    }
    p
}

/// A linear map of CRC registers, a table for each byte.
type Map = [[u32; 256]; 4];

fn map(m: &Map, r: u32) -> u32 {
    let b = r.to_le_bytes();
    m[0][b[0] as usize] ^ m[1][b[1] as usize] ^ m[2][b[2] as usize] ^ m[3][b[3] as usize]
}

/// The CRC32 of genotype text from the alleles alone.
///
/// CRC registers are polynomials over GF(2) modulo the CRC's, and a text
/// takes a register r to r * x^L + T * x^32 (L its bits, T it as a
/// polynomial). Of k alleles, each with the separator after it, L is 16k and
/// T = S + x^15 * B(x^16), with S the separators' (and the `0` of the
/// alleles) and B the k allele bits as a text of k bits. And over GF(2),
/// B(x^16) = B(x)^16. So the text of k alleles does to r what the k bits do
/// to the register (r * x^465)^(1/16), and what S adds is taken out by
/// counting registers from the one that S alone leaves as it is.
struct Folded {
    /// r to (r * x^465)^(1/16), and back.
    down: Box<Map>,
    up: Box<Map>,
    /// The registers that "0|0\t" and "0\t0|" repeated leave as they are.
    fixed: [u32; 2],
}

impl Folded {
    fn new() -> Folded {
        let map_of = |f: &dyn Fn(u32) -> u32| {
            let image: Vec<u32> = (0..32).map(|i| f(1 << i)).collect();
            let mut m = Box::new([[0u32; 256]; 4]);
            for (k, t) in m.iter_mut().enumerate() {
                for v in 1..256usize {
                    t[v] = t[v & (v - 1)] ^ image[8 * k + v.trailing_zeros() as usize];
                }
            }
            m
        };
        // The order of x is 2^32 - 1, and squaring 32 times changes nothing.
        let square = map_of(&|r| times(r, r));
        let twice = |m: &Map| map_of(&|r| map(m, map(m, r)));
        let to4 = twice(&twice(&square));
        let to8 = twice(&to4);
        let to16 = twice(&to8);
        let shift = power(ONE >> 1, 465);
        let back = power(ONE >> 1, u32::MAX - 465);
        let up = map_of(&|r| times(map(&to4, r), back));
        let down = map_of(&|r| map(&to4, map(&to8, map(&to16, times(r, shift)))));
        // r * x^32 + S * x^32 = r, with S * x^32 what S makes of 0.
        let x32 = power(ONE >> 1, 32);
        let whole = Folded::bytes(0, &FIELD);
        let even = times(whole, power(x32 ^ ONE, u32::MAX - 1));
        let odd = Folded::bytes(even, &FIELD[..2]);
        Folded {
            down,
            up,
            fixed: [even, odd],
        }
    }

    /// The register `r` after `text`.
    fn bytes(mut r: u32, text: &[u8]) -> u32 {
        let (chunks, rest) = text.as_chunks::<8>();
        for c in chunks {
            let w = u64::from_le_bytes(*c) ^ r as u64;
            let b = w.to_le_bytes();
            r = (0..8).fold(0, |r, k| r ^ BYTE[7 - k][b[k] as usize]);
        }
        for &b in rest {
            r = r >> 8 ^ BYTE[0][(r as u8 ^ b) as usize];
        }
        r
    }

    /// `bytes`, faster for a long text. `text` is unchanged.
    fn text(r: u32, text: &mut [u8]) -> u32 {
        if text.len() < 128 {
            return Folded::bytes(r, text);
        }
        // flate2's starts from all ones; the difference goes into the text.
        let differ = |t: &mut [u8]| {
            let t: &mut [u8; 4] = t.first_chunk_mut().unwrap();
            *t = (u32::from_le_bytes(*t) ^ !r).to_le_bytes();
        };
        differ(text);
        let mut crc = flate2::Crc::new();
        crc.update(text);
        differ(text);
        !crc.sum()
    }

    /// The register after the bits `from..to` of `bits`.
    fn bits(mut r: u32, bits: &mut [u8], from: usize, to: usize) -> u32 {
        let some = |r: u32, bits: &[u8], from: usize, n: usize| {
            let v = (r ^ (bits[from / 8] >> (from % 8)) as u32) & ((1 << n) - 1);
            r >> n ^ BYTE[0][(v << (8 - n)) as usize]
        };
        let mut at = from;
        if !at.is_multiple_of(8) {
            let n = (8 - at % 8).min(to - at);
            r = some(r, bits, at, n);
            at += n;
        }
        if at < to {
            r = Folded::text(r, &mut bits[at / 8..to / 8]);
            if !to.is_multiple_of(8) {
                r = some(r, bits, to & !7, to % 8);
            }
        }
        r
    }

    /// The register after the text of a part's genotypes.
    fn genotypes(&self, mut r: u32, bits: &mut [u8], p: &Part) -> u32 {
        if p.start == p.end {
            return r;
        }
        let byte = |r: u32, b: u8| r >> 8 ^ BYTE[0][(r as u8 ^ b) as usize];
        let (first, last) = p.alleles();
        let offset = (p.start as isize - p.col0) as usize;
        if offset % 2 == 1 {
            r = byte(r, FIELD[offset & 3]);
        }
        // The last allele, if the separator after it is not in the text.
        let cut = (p.end as isize - p.col0) as usize % 2;
        let word0 = p.word0 * 64;
        let bit = |allele: usize| (word0 + allele as isize) as usize;
        let whole = last - cut;
        if first < whole {
            r = map(&self.down, r ^ self.fixed[first % 2]);
            r = Folded::bits(r, bits, bit(first), bit(whole));
            r = map(&self.up, r) ^ self.fixed[whole % 2];
        }
        if cut == 1 {
            let at = bit(last - 1);
            r = byte(r, b'0' | bits[at / 8] >> (at % 8) & 1);
        }
        r
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{Rng, Token, Writer, damage, deflate, reference};
    use super::*;

    #[test]
    fn folded_is_the_crc_of_the_text() {
        let mut rng = Rng(5);
        let folded = Folded::new();
        for _ in 0..2000 {
            let q = rng.next() as usize % 300;
            let n = rng.next() as usize % 900;
            let mut bits = vec![0u8; 400];
            bits.fill_with(|| (rng.next() >> 30) as u8);
            let p = Part {
                start: 0,
                end: n,
                col0: -(q as isize),
                ..Part::default()
            };
            let text: Vec<u8> = (q..q + n)
                .map(|i| match i % 4 {
                    1 => b'|',
                    3 => b'\t',
                    _ => b'0' + (bits[i / 16] >> (i / 2 % 8) & 1),
                })
                .collect();
            let r = rng.next() as u32;
            assert_eq!(
                folded.genotypes(r, &mut bits, &p),
                Folded::bytes(r, &text),
                "{q} {n}"
            );
            let mut t = text.clone();
            assert_eq!(Folded::text(r, &mut t), Folded::bytes(r, &text));
            assert_eq!(t, text);
        }
        let mut crc = flate2::Crc::new();
        crc.update(b"0|1\t");
        assert_eq!(!Folded::bytes(!0, b"0|1\t"), crc.sum());
    }

    /// Clean rows of `n` samples, `len` bytes or more, with where the rows and
    /// their genotypes start.
    fn rows(rng: &mut Rng, n: usize, len: usize) -> (Vec<u8>, Vec<(usize, usize)>) {
        let (mut text, mut starts) = (Vec::new(), Vec::new());
        let long = [0, 3, 40, 1500][rng.below(4)];
        while text.len() < len {
            let start = text.len();
            let info = vec![b'i'; rng.below(long + 1)];
            text.extend(format!("chr{}\t{}\t.\tA\t", rng.below(3), rng.below(99999)).bytes());
            // Bytes above ASCII too, and no field at all.
            text.extend([&b"\xC3\x8A\t\t.\t"[..], &info, b"\tGT\t"].concat());
            starts.push((start, text.len()));
            let rare = [2, 30, 1000][rng.below(3)];
            for s in 0..n {
                let [a, b] = [0, 0].map(|_| b'0' + (rng.below(rare) == 0) as u8);
                text.extend([a, b'|', b, if s + 1 < n { b'\t' } else { b'\n' }]);
            }
        }
        (text, starts)
    }

    /// Where in the table the text goes on at byte `at`.
    fn place(starts: &[(usize, usize)], text: &[u8], at: usize) -> Place {
        if at == text.len() && text.ends_with(b"\n") {
            return Place::Fields(0);
        }
        let k = starts.partition_point(|&(row, _)| row <= at);
        let Some(&(row, genotypes)) = k.checked_sub(1).map(|k| &starts[k]) else {
            return Place::Fields(0);
        };
        if at < genotypes {
            Place::Fields(text[row..at].iter().filter(|&&b| b == b'\t').count())
        } else {
            Place::Genotypes(at - genotypes)
        }
    }

    /// The text of the block last inflated, from the parts of it.
    fn text_of(t: &BitTable, n: usize) -> Vec<u8> {
        let mut text = Vec::new();
        // Alleles before a part's stay as they were.
        let old = vec![0x5A5A_5A5A_5A5A_5A5A; n.div_ceil(32)];
        for p in t.parts() {
            text.extend(t.text(p));
            let mut row = old.clone();
            t.alleles(p, &mut row);
            let (from, to) = p.alleles();
            let bit = |row: &[u64], a: usize| row[a / 64] >> (a % 64) & 1;
            assert!((0..from).all(|a| bit(&row, a) == bit(&old, a)));
            let word = |a: usize| a.next_multiple_of(64).min(64 * row.len());
            assert!(from == to || (to..word(to)).all(|a| bit(&row, a) == 0));
            let read = p.read();
            text.extend((read - (p.end - p.start)..read).map(|q| match q % 4 {
                1 => b'|',
                3 => b'\t',
                _ => b'0' + bit(&row, q / 2) as u8,
            }));
        }
        text.extend(t.end().0);
        text
    }

    fn crc32(text: &[u8]) -> u32 {
        let mut crc = flate2::Crc::new();
        crc.update(text);
        crc.sum()
    }

    /// `text` as a stream of matches that no compressor would choose: from
    /// anywhere before, as far as the bytes agree or less.
    fn any_matches(rng: &mut Rng, text: &[u8]) -> Vec<u8> {
        let (mut at, mut tokens) = (0, Vec::new());
        while at < text.len() {
            let mut token = Token::Literal(text[at]);
            for _ in 0..3 {
                let dist = 1 + match rng.below(3) {
                    0 => rng.below(at.max(1)),
                    1 => 4 * rng.below(20) + 3,
                    _ => rng.below(at.clamp(1, 40)),
                };
                if dist <= at.min(32768) {
                    let same = |&i: &usize| text[at + i] == text[at + i - dist];
                    let most = (0..258.min(text.len() - at)).take_while(same).count();
                    if most >= 3 {
                        let len = [most, 3 + rng.below(most - 2)][rng.below(2)];
                        token = Token::Match { len, dist };
                        break;
                    }
                }
            }
            tokens.push(token);
            at += match token {
                Token::Literal(_) => 1,
                Token::Match { len, .. } => len,
            };
        }
        let mut w = Writer::default();
        let cut = rng.below(tokens.len() + 1);
        w.fixed(false, &tokens[..cut]);
        w.fixed(true, &tokens[cut..]);
        w.out
    }

    /// Any stretch of clean rows, however compressed, gives its text back; not
    /// so with another CRC32, length or place.
    #[test]
    fn a_block_is_its_text() {
        let mut rng = Rng(8);
        let mut either = [
            (Inflater::new(), BitTable::new()),
            (Inflater::portable(), BitTable::new()),
        ];
        let trials = if cfg!(debug_assertions) { 6 } else { 60 };
        for n in [1, 2, 5, 12, 31, 32, 33, 64, 100, 700, 5000, 40_000] {
            for trial in 0..trials {
                let (text, starts) = rows(&mut rng, n, 100_000);
                let from = rng.below(text.len());
                let most = [1, 300, 20_000, TEXT][rng.below(4)];
                let to = text.len().min(from + rng.below(most + 1));
                let block = &text[from..to];
                let data = match trial % 4 {
                    0 => any_matches(&mut rng, block),
                    k => deflate(block, [1, 6, 9][k - 1]),
                };
                let at = place(&starts, &text, from);
                // More rows than there are parts for.
                let rows = starts.iter().filter(|s| (from..to).contains(&s.1)).count();
                let what = format!("{n} samples, {from}..{to}, {at:?}");
                for (d, t) in &mut either {
                    let crc = crc32(block);
                    let taken = t.inflate(d, &data, at, n, block.len(), crc);
                    if rows + 2 > ROWS || (n < 4 && !taken) {
                        // Two rows to one entry of `unit` is allowed to fail.
                        continue;
                    }
                    assert!(taken, "{what}");
                    assert!(text_of(t, n) == block, "{what}");
                    assert_eq!(t.end().1, place(&starts, &text, to), "{what}");
                    assert_eq!(t.len(), block.len());
                    assert!(!t.inflate(d, &data, at, n, block.len(), crc ^ 1 << rng.below(32)));
                    assert!(!t.inflate(d, &data, at, n, block.len() + 1, crc));
                    if n > 1 {
                        let other = match at {
                            Place::Fields(k) => Place::Fields((k + 1) % 9),
                            Place::Genotypes(q) => Place::Genotypes((q + 1) % (4 * n)),
                        };
                        let odd = t.inflate(d, &data, other, n, block.len(), crc);
                        assert!(!odd || block.len() < 1500, "{what}");
                    }
                }
            }
        }
    }

    /// What a damaged stream or a text that is not clean gives, if anything,
    /// is what flate2 gives.
    #[test]
    fn a_damaged_block_is_refused_or_its_text() {
        let mut rng = Rng(9);
        let mut d = [Inflater::new(), Inflater::portable()];
        let mut t = BitTable::new();
        let (mut taken, trials) = (0, if cfg!(debug_assertions) { 500 } else { 20_000 });
        for i in 0..trials {
            let n = [12, 45, 300, 5000][rng.below(4)];
            let (mut text, starts) = rows(&mut rng, n, 3000);
            if i % 2 == 0 {
                damage(&mut rng, &mut text);
            }
            let from = rng.below(text.len());
            let block = &text[from..];
            let mut data = match i % 3 {
                0 => any_matches(&mut rng, block),
                _ => deflate(block, 6),
            };
            if i % 2 == 1 {
                damage(&mut rng, &mut data);
            }
            // The CRC32 of what the stream does hold, so that only the rows
            // are in question.
            let Some(text_now) = reference(&data, TEXT) else {
                let at = place(&starts, &text, from);
                assert!(!t.inflate(&mut d[i % 2], &data, at, n, block.len(), crc32(block)));
                continue;
            };
            let at = place(&starts, &text, from);
            let crc = crc32(&text_now);
            if t.inflate(&mut d[i / 2 % 2], &data, at, n, text_now.len(), crc) {
                assert!(text_of(&t, n) == text_now);
                taken += 1;
            }
        }
        assert!(taken > trials / 100 && taken < trials / 2, "{taken}");
    }
}
