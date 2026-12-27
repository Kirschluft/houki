//! Rows read from BGZF blocks as they are inflated: a batch of them on one of
//! several threads, or a whole file on the only one. One block's
//! text is in memory at a time, behind the unread end of the one before, in
//! a window that stays in the cache: at 1M haplotypes a row is 2 MB of text,
//! and a batch inflated whole goes out to memory and comes back.
//!
//! A clean row's genotypes go into its bits 32 fields at a time, so of a row
//! that spans blocks only its bits and the fields before its genotypes are
//! kept. Any other row is read whole, as text, by `RowParser::line`, as rows
//! of plain text are: what is kept, counted and reported comes from there.
//!
//! In a wide table, a block whose rows are all clean is inflated without the
//! text of its genotypes (`BitTable`), and their bits are copied into the
//! rows'. Which rows there are, and what is wrong with one, is not decided
//! there: a block that is not all clean, or damaged, is inflated again as
//! text. Tables and text may take turns at any block's end.

use super::ancestral::Polarity;
use super::filter::Mergers;
use super::pipeline::merge_rows;
use super::vcf::{
    Leading, RowParser, RowSpec, Rows, Start, leading_fields, parse_rows, word, word_err,
};
use crate::inflate::table::{BitTable, Part, Place};
use crate::textio::{BGZF_ROOM, BlockInflater, Blocks, Raw, TextIn, find_newline};
use std::ops::Range;

/// Unread text up to this long is moved to the window's front rather than
/// have the window grow: the rest of a clean row's word, or of the fields
/// before its genotypes.
const SHORT: usize = 1 << 12;

/// The window's length unless a row is read as text.
const WINDOW: usize = 2 * (SHORT + BGZF_ROOM);

/// The fields before a row's genotypes, if longer than this, are not looked
/// for again in each further block: the row is read as text.
const MAX_FIELDS: usize = 1 << 16;

/// Most rows read as text before one is tried as clean again.
const MAX_BACKOFF: u32 = 64;

/// How BGZF blocks are inflated.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Route {
    /// As is faster for the rows seen so far (`Kept::wide`).
    Measured,
    /// As text.
    Text,
    /// As tables, or as text where they are not clean.
    Table,
}

/// What a row costs more in a table than as text, in bytes of genotypes, which
/// cost less there; a byte of the fields before them costs about as much more
/// as one of genotypes costs less. Measured on cuts of a 1000 Genomes panel:
/// the two are even at 480 samples with 44 bytes of fields, and at 680 with
/// 1,104.
const ROW_COST: usize = 2048;

/// A thread's space for reading blocks, reused from batch to batch.
pub(super) struct BlockParser {
    text: Text,
    kept: Kept,
}

/// Blocks inflated one after another.
struct Text {
    inflater: BlockInflater,
    /// Made for the first block to be read as a table.
    table: Option<Box<BitTable>>,
    /// `window[from..to]` is unread.
    window: Vec<u8>,
    from: usize,
    to: usize,
}

/// What is kept of a row between blocks, and of the rows between batches.
#[derive(Default)]
struct Kept {
    /// The row's text so far: the fields before its genotypes (`At::Words`,
    /// `At::Skipped`), or all of it (`At::Text`).
    row: Vec<u8>,
    /// Rows to read as text before one is tried as clean, and how many it
    /// will be after the next that is not: doubled by each such row, halved
    /// by each clean one. A file whose rows are not clean (`GT:DP`, `0/1`) is
    /// read as text but for one row in `MAX_BACKOFF`.
    as_text: u32,
    backoff: u32,
    /// The same for blocks: those to inflate as text before one is tried as a
    /// table.
    blocks_as_text: u32,
    blocks_backoff: u32,
    /// Rows seen, and the bytes of the fields before their genotypes.
    rows: usize,
    fields: usize,
    /// Blocks read as a table.
    #[cfg(test)]
    tables: usize,
}

impl Kept {
    /// A row has so many bytes of fields before its genotypes.
    #[inline]
    fn fields(&mut self, bytes: usize) {
        self.rows += 1;
        self.fields += bytes;
    }

    /// Whether blocks of such rows as were seen, of `samples` samples, are
    /// read faster as tables than as text.
    fn wide(&self, samples: usize) -> bool {
        4 * samples * self.rows > ROW_COST * self.rows + self.fields
    }

    /// A block was tried as a table, and `taken` or not.
    fn table(&mut self, taken: bool) {
        if taken {
            self.blocks_backoff /= 2;
            #[cfg(test)]
            {
                self.tables += 1;
            }
        } else {
            self.blocks_as_text = self.blocks_backoff;
            self.blocks_backoff = (2 * self.blocks_backoff).clamp(1, MAX_BACKOFF);
        }
    }
}

/// A batch's text, but for that of the whole rows in it.
pub(super) struct Parsed {
    /// Its rows; None if it has no line end.
    pub(super) rows: Option<Vec<Rows>>,
    /// Up to and including the first line end, or all of it.
    pub(super) head: Vec<u8>,
    /// After the last line end.
    pub(super) tail: Vec<u8>,
}

impl BlockParser {
    pub(super) fn new() -> BlockParser {
        BlockParser {
            text: Text {
                inflater: BlockInflater::new(),
                table: None,
                window: vec![0; WINDOW],
                from: 0,
                to: 0,
            },
            kept: Kept::default(),
        }
    }

    /// Read a batch. `text` gives buffers for `Parsed`'s `head` and `tail`.
    pub(super) fn parse(
        &mut self,
        blocks: &Blocks,
        spec: &RowSpec,
        text: impl Fn() -> Vec<u8>,
    ) -> std::io::Result<Parsed> {
        let mut rows = Stream::new(spec, &mut self.kept, At::Head, text());
        (self.text.from, self.text.to) = (0, 0);
        for block in blocks.iter() {
            self.text.read(block, &mut rows)?;
        }
        Ok(rows.finish(self.text.unread(), text()))
    }

    /// Read and merge the rest of `fh`, from the start of a row on, those of
    /// `bytes` of text or more at a time, until it ends or `merge` needs no
    /// more. False, with nothing read, if `fh` does not give blocks.
    pub(super) fn parse_all(
        &mut self,
        fh: &mut impl TextIn,
        bytes: usize,
        spec: &RowSpec,
        merge: &mut Mergers,
    ) -> std::io::Result<bool> {
        let mut rows = Stream::new(spec, &mut self.kept, At::Row, Vec::new());
        (self.text.from, self.text.to) = (0, 0);
        let mut read = 0;
        loop {
            read += match fh.next_raw()? {
                Raw::Unsupported => return Ok(false),
                Raw::End => break,
                Raw::Text(text) => self.text.take(text, &mut rows),
                Raw::Block(block) => self.text.read(block, &mut rows)?,
            };
            if read >= bytes {
                read = 0;
                if !merge_rows(merge, rows.take())? {
                    return Ok(true);
                }
            }
        }
        let last = rows.finish(self.text.unread(), Vec::new());
        let more = merge_rows(merge, last.rows.expect("not within a batch's first row"))?;
        // The last row, if it has no line end.
        if more && !last.tail.is_empty() {
            merge_rows(merge, parse_rows(&last.tail, spec)?)?;
        }
        Ok(true)
    }
}

impl Text {
    fn unread(&self) -> &[u8] {
        &self.window[self.from..self.to]
    }

    /// Inflate `block` and read its rows; the length of its text.
    #[inline]
    fn read(&mut self, block: &[u8], rows: &mut Stream) -> std::io::Result<usize> {
        if let Some(len) = self.read_table(block, rows) {
            return Ok(len);
        }
        self.to += rows.as_text(&mut self.window, self.to);
        let left = self.to - self.from;
        let room = if left <= SHORT {
            WINDOW
        } else {
            self.window.len()
        };
        if self.to + BGZF_ROOM > room {
            to_front(&mut self.window, self.from..self.to);
            (self.from, self.to) = (0, left);
        }
        let len = self.inflater.inflate(block, &mut self.window[self.to..])?;
        self.to += len;
        self.from += rows.read(&self.window[self.from..self.to]);
        Ok(len)
    }

    /// As `read`, without the text of the genotypes; None, with nothing read,
    /// if the block is to be read as text.
    fn read_table(&mut self, block: &[u8], rows: &mut Stream) -> Option<usize> {
        if !rows.tries_tables() {
            return None;
        }
        let at = rows.place(&self.window[self.from..self.to])?;
        (self.from, self.to) = (0, 0);
        let table = self.table.get_or_insert_with(|| Box::new(BitTable::new()));
        let samples = rows.rows.samples();
        let taken = self.inflater.inflate_table(block, table, at, samples);
        rows.kept.table(taken);
        if !taken {
            return None;
        }
        rows.table(table);
        Some(table.len())
    }

    /// Read the rows of `text`, inflated elsewhere; its length.
    fn take(&mut self, text: &[u8], rows: &mut Stream) -> usize {
        let to = self.to + text.len();
        if to > self.window.len() {
            self.window.resize(to, 0);
        }
        self.window[self.to..to].copy_from_slice(text);
        self.to = to;
        self.from += rows.read(&self.window[self.from..to]);
        text.len()
    }
}

/// Move the `unread` text to the window's front, in a longer window if that
/// would leave less than half of this one.
fn to_front(window: &mut Vec<u8>, unread: Range<usize>) {
    let need = unread.len() + BGZF_ROOM;
    if 2 * need > window.len() {
        let mut longer = vec![0; 4 * need];
        longer[..unread.len()].copy_from_slice(&window[unread]);
        *window = longer;
    } else {
        window.copy_within(unread, 0);
    }
}

/// Where a batch's text has been read up to.
enum At {
    /// Within the row that the batch before began: it goes to `head`.
    Head,
    /// At the start of a row.
    Row,
    /// Within a clean row's genotypes, at its word `next`, with `ones` 1s
    /// before it. The fields before them are in `Kept::row`.
    Words {
        p: u64,
        pol: Polarity,
        next: usize,
        ones: u32,
    },
    /// At the start of a row to read as text, whose line end is not among the
    /// first `seen` bytes. The row stays unread until it is whole.
    Line { seen: usize },
    /// Within a row that turned out not to be clean: gathered in `Kept::row`.
    Text,
    /// Within a clean row's genotypes, `read` bytes of them, whose alleles are
    /// in the row's words (`Stream::table`). The fields before them are in
    /// `Kept::row`.
    Alleles { p: u64, pol: Polarity, read: usize },
    /// Within the fields before a row's genotypes, all in `Kept::row`, with so
    /// many tabs (`Stream::table`).
    Fields { tabs: usize },
    /// Within a row on a chromosome that is not read, `read` bytes after the
    /// fields before its genotypes.
    Skipped { read: usize },
    /// After a row that cannot be read (`Rows::error`): nothing more is, but
    /// the blocks are still checked.
    Stopped,
}

/// How far reading a row's words got.
enum Words {
    /// To the end of the row, and so many bytes of text.
    End(usize),
    /// So many bytes; the row goes on in the next block.
    More(usize),
    /// The row is not clean.
    Unclean,
}

struct Stream<'s, 'k> {
    rows: RowParser<'s>,
    kept: &'k mut Kept,
    head: Vec<u8>,
    at: At,
    /// Words of a row before its last.
    full: usize,
    /// Bytes of a clean row's last word, its line end (`\n`) included.
    last: usize,
}

impl<'s, 'k> Stream<'s, 'k> {
    /// Read from `at` on, the start of a batch or of a row.
    fn new(spec: &'s RowSpec<'s>, kept: &'k mut Kept, at: At, mut head: Vec<u8>) -> Stream<'s, 'k> {
        head.clear();
        let rows = RowParser::new(spec);
        // A row has a sample, or there is nothing to read (`parse_text_many`).
        let text = 4 * rows.samples();
        let full = (text - 1) / 128;
        Stream {
            rows,
            kept,
            head,
            at,
            full,
            last: text - 128 * full,
        }
    }

    /// Read on through `text`; how much of it was. What was not comes again,
    /// before the text that follows it.
    fn read(&mut self, text: &[u8]) -> usize {
        let mut at = 0;
        while at < text.len() {
            let rest = &text[at..];
            match self.at {
                At::Row => match self.row(rest) {
                    0 => break,
                    n => at += n,
                },
                At::Words { p, pol, next, ones } => {
                    let (mut next, mut ones) = (next, ones);
                    match self.words(rest, &mut next, &mut ones) {
                        Words::End(n) => {
                            self.end_words(p, pol, ones);
                            at += n;
                        }
                        Words::More(n) => {
                            self.at = At::Words { p, pol, next, ones };
                            at += n;
                            break;
                        }
                        Words::Unclean => {
                            self.unclean();
                            fields_of(&self.rows.words()[..next], &mut self.kept.row);
                            self.rows.drop_words();
                            self.at = At::Text;
                        }
                    }
                }
                At::Line { seen } => match self.line(rest, seen) {
                    0 => break,
                    n => at += n,
                },
                At::Head | At::Text | At::Skipped { .. } => at += self.rest_of_line(rest),
                At::Stopped => return text.len(),
                At::Alleles { .. } | At::Fields { .. } => unreachable!("`as_text` ends these"),
            }
        }
        at
    }

    /// Read on to the end of a line of which something was read before.
    fn rest_of_line(&mut self, text: &[u8]) -> usize {
        let end = find_newline(text);
        let line = &text[..end.map_or(text.len(), |i| i + 1)];
        let gathered = matches!(self.at, At::Text);
        if gathered {
            self.kept.row.extend_from_slice(line);
        } else if matches!(self.at, At::Head) {
            self.head.extend_from_slice(line);
        } else if let At::Skipped { read } = &mut self.at {
            *read += line.len();
        }
        if end.is_some() {
            let row = &self.kept.row;
            self.at = if !gathered || self.rows.line(&row[..row.len() - 1]) {
                At::Row
            } else {
                At::Stopped
            };
        }
        line.len()
    }

    /// Read on from the start of a row: how much, and `self.at` says where
    /// that is. 0 if the fields before the genotypes are not all there, or
    /// the row is to be read as text and is not.
    #[inline]
    fn row(&mut self, text: &[u8]) -> usize {
        if self.kept.as_text > 0 || !self.rows.takes_words() || text[0] == b'#' {
            self.kept.as_text = self.kept.as_text.saturating_sub(1);
            return self.line(text, 0);
        }
        let mut fields = [&text[..0]; 9];
        let start = match leading_fields(text, &mut fields) {
            Leading::Whole(start) => start,
            Leading::TextEnds if text.len() < MAX_FIELDS => return 0,
            Leading::TextEnds | Leading::RowEnds => return self.line(text, 0),
        };
        self.kept.fields(start);
        let (p, pol) = match self.rows.start(&fields) {
            Start::Row(p, pol) => (p, pol),
            Start::Skip => {
                self.keep(&text[..start]);
                self.at = At::Skipped { read: 0 };
                return start;
            }
            Start::Unreadable => {
                self.at = At::Stopped;
                return start;
            }
        };
        self.rows.start_words();
        let (mut next, mut ones) = (0, 0);
        match self.words(&text[start..], &mut next, &mut ones) {
            Words::End(n) => {
                self.end_words(p, pol, ones);
                start + n
            }
            Words::More(n) => {
                self.keep(&text[..start]);
                self.at = At::Words { p, pol, next, ones };
                start + n
            }
            Words::Unclean => {
                self.unclean();
                self.rows.drop_words();
                self.line(text, 0)
            }
        }
    }

    /// Read the row at the start of `text` as text: its length, or 0 if it is
    /// not whole. No line end is in the first `seen` bytes.
    fn line(&mut self, text: &[u8], seen: usize) -> usize {
        let Some(i) = find_newline(&text[seen..]) else {
            self.at = At::Line { seen: text.len() };
            return 0;
        };
        self.at = if self.rows.line(&text[..seen + i]) {
            At::Row
        } else {
            At::Stopped
        };
        seen + i + 1
    }

    fn keep(&mut self, text: &[u8]) {
        self.kept.row.clear();
        self.kept.row.extend_from_slice(text);
    }

    /// Fill in the row's words from its word `next` on, as far as `text`,
    /// which starts there, goes. If the row is not clean, `next` stays.
    #[inline]
    fn words(&mut self, text: &[u8], next: &mut usize, ones: &mut u32) -> Words {
        let (chunks, _) = text.as_chunks::<128>();
        let k = chunks.len().min(self.full - *next);
        let words = &mut self.rows.words()[*next..];
        let mut err = 0;
        for (w, c) in words[..k].iter_mut().zip(chunks) {
            let (bits, e) = word_err(c);
            *w = bits;
            err |= e;
            *ones += bits.count_ones();
        }
        if err != 0 {
            return Words::Unclean;
        }
        let (at, rest) = (128 * k, &text[128 * k..]);
        let cr = rest.get(self.last - 1) == Some(&b'\r');
        if *next + k < self.full || rest.len() < self.last + cr as usize {
            // Fewer bytes than the word needs. A line end among them, but as
            // the very last, ends a row that is too short.
            if rest.contains(&b'\n') {
                return Words::Unclean;
            }
            *next += k;
            return Words::More(at);
        }
        if rest[self.last - 1 + cr as usize] != b'\n' {
            return Words::Unclean;
        }
        // Padding supplies the missing last tab, and 0 bits past the last field.
        let mut tail = [*b"0|0\t"; 32];
        let tail = tail.as_flattened_mut();
        tail[..self.last - 1].copy_from_slice(&rest[..self.last - 1]);
        let Some(bits) = (&*tail).try_into().ok().and_then(word) else {
            return Words::Unclean;
        };
        words[k] = bits;
        *ones += bits.count_ones();
        Words::End(at + self.last + cr as usize)
    }

    #[inline]
    fn end_words(&mut self, p: u64, pol: Polarity, ones: u32) {
        self.rows.end_words(p, pol, ones);
        self.kept.backoff /= 2;
        self.at = At::Row;
    }

    /// A row is not clean: read it and the next ones as text.
    fn unclean(&mut self) {
        self.kept.as_text = self.kept.backoff;
        self.kept.backoff = (2 * self.kept.backoff).clamp(1, MAX_BACKOFF);
    }

    /// Whether the next block is tried as a table, which counts it.
    fn tries_tables(&mut self) -> bool {
        let faster = match self.rows.route() {
            Route::Measured => self.kept.wide(self.rows.samples()),
            route => route == Route::Table,
        };
        if !faster || !self.rows.takes_words() {
            return false;
        }
        let wait = self.kept.blocks_as_text;
        self.kept.blocks_as_text = wait.saturating_sub(1);
        wait == 0
    }

    /// Where in the table the next block's text goes on, with `left` unread
    /// before it, which is taken; None if the block is to be read as text.
    fn place(&mut self, left: &[u8]) -> Option<Place> {
        let samples = self.rows.samples();
        match self.at {
            At::Row if self.kept.as_text == 0 && left.first() != Some(&b'#') => {
                self.keep(left);
                let tabs = left.iter().filter(|&&b| b == b'\t').count();
                self.at = At::Fields { tabs };
                Some(Place::Fields(tabs))
            }
            At::Words { p, pol, next, .. } => {
                let read = 128 * next + left.len();
                if left.len() > 128 || read >= 4 * samples {
                    return None;
                }
                if !left.is_empty() {
                    // A word of the text so far, if that is clean.
                    let mut fields = [*b"0|0\t"; 32];
                    fields.as_flattened_mut()[..left.len()].copy_from_slice(left);
                    self.rows.words()[next] = word(fields.as_flattened().try_into().ok()?)?;
                }
                self.at = At::Alleles { p, pol, read };
                Some(Place::Genotypes(read))
            }
            // A comment is not a row, whatever its fields.
            At::Fields { .. } if self.kept.row.first() == Some(&b'#') => None,
            At::Fields { tabs } => Some(Place::Fields(tabs)),
            At::Alleles { read, .. } => Some(Place::Genotypes(read)),
            At::Skipped { read } if read < 4 * samples => Some(Place::Genotypes(read)),
            _ => None,
        }
    }

    /// Go on with text after blocks read as tables: what of the row at hand
    /// is to be read again goes to `window[at..]`, which has nothing unread
    /// then; its length.
    fn as_text(&mut self, window: &mut Vec<u8>, at: usize) -> usize {
        let text = match self.at {
            At::Fields { .. } => {
                self.at = At::Row;
                std::mem::take(&mut self.kept.row)
            }
            At::Alleles { p, pol, read } => {
                let next = read / 128;
                let words = self.rows.words();
                let ones = words[..next].iter().map(|w| w.count_ones()).sum();
                let mut text = Vec::new();
                if read % 128 != 0 {
                    fields_of(&words[next..=next], &mut text);
                    text.truncate(read % 128);
                }
                self.at = At::Words { p, pol, next, ones };
                text
            }
            _ => return 0,
        };
        let end = at + text.len();
        if end > window.len() {
            window.resize(end, 0);
        }
        window[at..end].copy_from_slice(&text);
        text.len()
    }

    /// Read a block's rows from `table`.
    fn table(&mut self, table: &BitTable) {
        // Whether the last part's row has its fields in this block, and so not
        // in `Kept::row`.
        let mut here = false;
        for part in table.parts() {
            let text = table.text(part);
            if !text.is_empty() {
                here = self.start_row(text, part);
            }
            match &mut self.at {
                At::Alleles { read, .. } => {
                    *read = part.read();
                    table.alleles(part, self.rows.words());
                }
                At::Skipped { read } => *read = part.read(),
                _ => return, // `At::Stopped`
            }
        }
        let (text, end) = table.end();
        if let Place::Fields(tabs) = end {
            let text = self.end_row(text);
            if !matches!(self.at, At::Fields { .. }) {
                self.kept.row.clear();
            }
            self.kept.row.extend_from_slice(text);
            self.at = At::Fields { tabs };
        } else if let Some(part) = table.parts().last()
            && here
        {
            // The row goes on: its fields may be needed as text.
            let text = table.text(part);
            self.keep(text.strip_prefix(b"\n").unwrap_or(text));
        }
    }

    /// If `text` starts with the line end of the row at hand, end that row;
    /// what follows.
    fn end_row<'t>(&mut self, text: &'t [u8]) -> &'t [u8] {
        let Some(text) = text.strip_prefix(b"\n") else {
            return text;
        };
        if let At::Alleles { p, pol, .. } = self.at {
            let ones = self.rows.words().iter().map(|w| w.count_ones()).sum();
            self.end_words(p, pol, ones);
        }
        self.at = At::Row;
        text
    }

    /// Start the row whose fields before the genotypes end with `text`, that
    /// before `part`. False if `Kept::row` has its fields.
    fn start_row(&mut self, text: &[u8], part: &Part) -> bool {
        let text = self.end_row(text);
        let mut fields = [&text[..0]; 9];
        let here = !matches!(self.at, At::Fields { .. });
        if here {
            let at = part.start - text.len();
            let mut start = 0;
            for (f, &tab) in fields.iter_mut().zip(&part.tab) {
                *f = &text[start..tab as usize - at];
                start = tab as usize - at + 1;
            }
            self.kept.fields(text.len());
        } else {
            self.kept.row.extend_from_slice(text);
            self.kept.fields(self.kept.row.len());
            for (f, t) in fields.iter_mut().zip(self.kept.row.split(|&b| b == b'\t')) {
                *f = t;
            }
        }
        self.at = match self.rows.start(&fields) {
            Start::Row(p, pol) => {
                self.rows.start_words();
                At::Alleles { p, pol, read: 0 }
            }
            Start::Skip => At::Skipped { read: 0 },
            Start::Unreadable => At::Stopped,
        };
        here
    }

    /// The rows read since the last call, but for one that goes on.
    fn take(&mut self) -> Vec<Rows> {
        let goes_on = matches!(self.at, At::Words { .. } | At::Alleles { .. });
        self.rows.take(goes_on)
    }

    /// The batch ends, with `left` unread.
    fn finish(mut self, left: &[u8], mut tail: Vec<u8>) -> Parsed {
        tail.clear();
        let lines = !matches!(self.at, At::Head);
        match self.at {
            At::Head | At::Row | At::Line { .. } | At::Stopped => {}
            // The fields before the genotypes say that the row is skipped.
            At::Skipped { .. } | At::Fields { .. } | At::Text => {
                tail.extend_from_slice(&self.kept.row)
            }
            At::Alleles { read, .. } => {
                tail.extend_from_slice(&self.kept.row);
                let genotypes = tail.len();
                fields_of(&self.rows.words()[..read.div_ceil(128)], &mut tail);
                tail.truncate(genotypes + read);
                self.rows.drop_words();
            }
            At::Words { next, .. } => {
                tail.extend_from_slice(&self.kept.row);
                fields_of(&self.rows.words()[..next], &mut tail);
                self.rows.drop_words();
            }
        }
        tail.extend_from_slice(left);
        debug_assert!(find_newline(&tail).is_none());
        Parsed {
            rows: lines.then(|| self.rows.finish()),
            head: self.head,
            tail,
        }
    }
}

/// Add the text of the 32 clean fields of each of `words`, tabs included. A
/// clean field has one text, so this is what the words were read from.
fn fields_of(words: &[u64], text: &mut Vec<u8>) {
    text.reserve(128 * words.len());
    for w in words {
        let mut fields = [[0; 4]; 32];
        for (s, field) in fields.iter_mut().enumerate() {
            let alleles = (w >> (2 * s)) as u8;
            *field = [b'0' | alleles & 1, b'|', b'0' | alleles >> 1 & 1, b'\t'];
        }
        text.extend_from_slice(fields.as_flattened());
    }
}

#[cfg(test)]
mod tests {
    use super::super::filter::Merger;
    use super::super::vcf::{parse_routed, parse_vcf_many, read_vcf};
    use super::super::{Populations, Sites, Vcf, VcfFilter};
    use super::*;
    use crate::output::{BGZF_EOF, bgzf};
    use crate::testutil::Rng;
    use crate::textio::{Batches, BlockText, ParallelText, TextIn};
    use std::io::{BufRead, Read};

    /// Everything a parse returns, or its error, to compare two of them.
    fn key(r: std::io::Result<Vec<Vcf>>) -> String {
        let vcf = |v: &Vcf| {
            let panels = v.panels.iter().map(|p| {
                format!(
                    "{} {:?} {:?} {:?} {} {:?} {} {:?}\n",
                    p.chrom, p.pos, p.n1, p.bits, p.first_id, p.score, p.m, p.split
                )
            });
            let panels: String = panels.collect();
            format!("{panels}{} {:?}\n", v.samples_in_file, v.report)
        };
        match r {
            Ok(all) => all.iter().map(vcf).collect(),
            Err(e) => format!("{:?} {e}", e.kind()),
        }
    }

    /// BGZF in batches that stay as small as asked (`set_row_len` ignored).
    struct Fixed(ParallelText);
    impl Read for Fixed {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            self.0.read(buf)
        }
    }
    impl BufRead for Fixed {
        fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
            self.0.fill_buf()
        }
        fn consume(&mut self, n: usize) {
            self.0.consume(n)
        }
    }
    impl TextIn for Fixed {
        fn take_batches(&mut self) -> Option<Batches> {
            self.0.take_batches()
        }
    }

    /// `text` as BGZF, cut into blocks at each of `cuts` (ascending).
    fn bgzip(text: &[u8], cuts: impl IntoIterator<Item = usize>) -> Vec<u8> {
        let mut z = Vec::new();
        let mut from = 0;
        for to in cuts.into_iter().chain([text.len()]) {
            z.extend(bgzf(&text[from..to]));
            from = to;
        }
        z.extend_from_slice(&BGZF_EOF);
        z
    }

    /// Cuts of a text of `len` bytes into blocks of `size` or, with 0, of
    /// random sizes up to `most`.
    fn cuts(rng: &mut Rng, len: usize, size: usize, most: usize) -> Vec<usize> {
        let mut at = 0;
        let next = || {
            at += match size {
                0 => 1 + rng.next() as usize % most,
                k => k,
            };
            (at < len).then_some(at)
        };
        std::iter::from_fn(next).collect()
    }

    /// The batches of `z` with at least `bytes` of text (or one block),
    /// parsed on `threads` workers; on one thread, merged so many at a time.
    /// Blocks inflated as text and as tables must give the same.
    fn by_blocks(z: &[u8], filters: &[VcfFilter], threads: usize, bytes: usize) -> String {
        let [text, tables] = [Route::Text, Route::Table].map(|route| {
            let input = std::io::Cursor::new(z.to_vec());
            if threads == 1 {
                let fh = BlockText::new(input);
                return key(parse_routed(fh, filters, 1, bytes, None, route));
            }
            // Pieces shorter than the input, so that some blocks span two.
            let piece = z.len() / 3 + 1;
            let fh = Fixed(ParallelText::with_piece(input, threads, bytes, piece));
            key(parse_routed(fh, filters, threads, 1 << 18, None, route))
        });
        assert!(text == tables, "as text\n{text}\nas tables\n{tables}");
        tables
    }

    fn by_text(text: &[u8], filters: &[VcfFilter]) -> String {
        key(parse_vcf_many(text, filters, 1, 1 << 18))
    }

    fn header(n: usize) -> String {
        let names: String = (0..n).map(|s| format!("\ts{s}")).collect();
        format!("##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT{names}\n")
    }

    fn below(rng: &mut Rng, k: usize) -> usize {
        (rng.next() >> 20) as usize % k
    }

    /// What may be wrong with a row, or merely unusual.
    const KINDS: [&str; 16] = [
        "missing",
        "unphased",
        "multi-digit",
        "haploid",
        "one subfield",
        "subfields",
        "short",
        "long",
        "cr",
        "trailing tab",
        "no genotypes",
        "few fields",
        "empty line",
        "comment",
        "long info",
        "bad byte",
    ];

    /// A row of `n` samples at `pos`, clean or of a kind of `KINDS`, with its
    /// line end.
    fn row(rng: &mut Rng, chrom: &str, pos: u32, n: usize, kind: Option<&str>) -> Vec<u8> {
        let aa = ["AA=A", "AA=C", ".", "AA=G"][below(rng, 4)];
        let info = match kind {
            Some("long info") => format!("{aa};X={}", "x".repeat(below(rng, 3) * 70_000 + 100)),
            _ => aa.to_string(),
        };
        let start = format!("{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t{info}\tGT");
        // Allele 1 is rare in some rows, so that a site filter drops them.
        let rare = [2, 2, 50][below(rng, 3)];
        let mut gts: Vec<String> = (0..n)
            .map(|_| {
                let a = |rng: &mut Rng| (below(rng, rare) == 0) as u8;
                format!("{}|{}", a(rng), a(rng))
            })
            .collect();
        // At either end of the row, or anywhere.
        let at = [0, n - 1, below(rng, n), below(rng, n)][below(rng, 4)];
        let mut end = "\n";
        match kind {
            Some("missing") => gts[at] = ".|.".into(),
            Some("unphased") => gts[at] = "0/1".into(),
            Some("multi-digit") => gts[at] = "10|1".into(),
            Some("haploid") => gts[at] = "1".into(),
            Some("one subfield") => gts[at] += ":7",
            Some("subfields") => gts.iter_mut().for_each(|g| *g += ":7"),
            Some("short") => gts.truncate(n - 1 - below(rng, n)),
            Some("long") => gts.extend(vec!["0|1".to_string(); 1 + below(rng, 3)]),
            Some("cr") => end = "\r\n",
            Some("trailing tab") => end = "\t\n",
            Some("no genotypes") => gts.clear(),
            Some("few fields") => return format!("{chrom}\t{pos}\t.\tA\n").into(),
            Some("empty line") => return b"\n".to_vec(),
            Some("comment") => return format!("#{start}\t{}\n", gts.join("\t")).into(),
            _ => {}
        }
        let gts: String = gts.iter().flat_map(|g| ["\t", g]).collect();
        let mut row = format!("{start}{gts}{end}").into_bytes();
        if kind == Some("bad byte") {
            // Within the genotypes, whatever it does to the fields.
            let i = start.len() + below(rng, row.len() - start.len() - 1);
            row[i] = [b'\t', b'2', b' ', b'\r', 0xC3, b':'][below(rng, 6)];
        }
        row
    }

    /// The filters that read rows in different ways, for a table of `n`
    /// samples on the chromosomes 1, 2 and X.
    fn filters(n: usize) -> Vec<(&'static str, Vec<VcfFilter>)> {
        let plain = VcfFilter::maf(0.05);
        let pops = |pop: std::ops::Range<usize>| {
            let mut pop: Vec<String> = pop.map(|s| format!("s{s}")).collect();
            pop.reverse();
            Some(Populations {
                pop,
                ..Populations::default()
            })
        };
        let of = |change: &dyn Fn(&mut VcfFilter)| {
            let mut f = plain.clone();
            change(&mut f);
            f
        };
        let mut all = vec![
            ("plain", vec![plain.clone()]),
            ("strict", vec![of(&|f| f.strict = true)]),
            ("ancestral", vec![of(&|f| f.ancestral = true)]),
            ("unphased", vec![of(&|f| f.unphased = true)]),
            (
                "one chromosome",
                vec![of(&|f| f.regions = vec!["2".parse().unwrap()])],
            ),
            (
                "region",
                vec![of(&|f| {
                    f.regions = vec!["2:300-900".parse().unwrap(), "X".parse().unwrap()];
                    f.flank_bp = Some(100);
                })],
            ),
            (
                "two of every sample",
                vec![plain.clone(), of(&|f| f.sites = Sites::Polymorphic)],
            ),
        ];
        if n > 1 {
            all.push((
                "populations",
                vec![
                    of(&|f| f.populations = pops(0..n / 2)),
                    of(&|f| f.populations = pops(n / 3..n)),
                    plain.clone(),
                ],
            ));
        }
        all
    }

    /// `rows` rows of `n` samples on three chromosomes; one row in `every`
    /// is of a random kind of `kinds`.
    fn table(rng: &mut Rng, n: usize, rows: usize, kinds: &[&str], every: usize) -> Vec<u8> {
        let mut text = header(n).into_bytes();
        for chrom in ["1", "2", "X"] {
            let mut pos = 100;
            for _ in 0..rows.div_ceil(3) {
                pos += 10 * (below(rng, 8) != 0) as u32;
                let kind = !kinds.is_empty() && below(rng, every) == 0;
                let kind = kind.then(|| kinds[below(rng, kinds.len())]);
                text.extend(row(rng, chrom, pos, n, kind));
            }
        }
        text
    }

    #[test]
    fn a_block_may_end_at_any_byte_of_a_row() {
        let mut rng = Rng(21);
        // A row shorter than a word, a word and its line end, and longer.
        for (n, kinds) in [(3, &[][..]), (32, &[]), (45, &KINDS[..14])] {
            let text = table(&mut rng, n, 9, kinds, 2);
            let all = filters(n);
            let want: Vec<String> = all.iter().map(|(_, f)| by_text(&text, f)).collect();
            for cut in header(n).len()..text.len() {
                let z = bgzip(&text, [cut]);
                // Both blocks in one batch, and each a batch.
                for (k, bytes) in [1, 1 << 20].into_iter().enumerate() {
                    // The first filter for every other cut, the rest in turn.
                    let f = [0, 1 + cut / 2 % (all.len() - 1)][(cut + k) % 2];
                    let got = by_blocks(&z, &all[f].1, 1 + cut / 3 % 2, bytes);
                    assert!(
                        got == want[f],
                        "{n} samples, {}, cut at {cut}, batches of {bytes}\n{got}\n{}",
                        all[f].0,
                        want[f]
                    );
                }
            }
        }
    }

    /// The header in a block of its own, so that the block cut anywhere is
    /// read as a table, and what is left at its end goes on in another.
    #[test]
    fn a_table_may_end_at_any_byte_of_a_row() {
        let mut rng = Rng(31);
        for (n, kinds) in [(3, &[][..]), (32, &[]), (45, &["comment", "missing", "cr"])] {
            let text = table(&mut rng, n, 6, kinds, 3);
            let all = filters(n);
            let want: Vec<String> = all.iter().map(|(_, f)| by_text(&text, f)).collect();
            let first = header(n).len();
            for cut in first..text.len() {
                let f = [0, 1 + cut / 2 % (all.len() - 1)][cut % 2];
                // Then to the end, or a block or more within the same row.
                let next = [text.len(), cut + 1, cut + 5, cut + 131][cut / 3 % 4];
                let z = bgzip(&text, [first, cut, next.min(text.len())]);
                let got = by_blocks(&z, &all[f].1, 1 + cut / 5 % 2, [1, 1 << 20][cut / 7 % 2]);
                assert!(
                    got == want[f],
                    "{n} samples, {}, cut at {cut} and {next}\n{got}\n{}",
                    all[f].0,
                    want[f]
                );
            }
        }
    }

    /// Blocks read as tables, of how many with rows in them; `z` read on one
    /// thread, or as one batch.
    fn tables(z: &[u8], filter: &VcfFilter, names: &[String], batch: bool) -> (usize, usize) {
        let spec = RowSpec::every_sample(names);
        let mut parser = BlockParser::new();
        let mut fh = BlockText::new(z);
        let mut line = Vec::new();
        while !line.starts_with(b"#CHROM") {
            line.clear();
            fh.read_until(b'\n', &mut line).unwrap();
        }
        if batch {
            let input = std::io::Cursor::new(z.to_vec());
            let mut fh = ParallelText::with_batch(input, 2, 1 << 30);
            for batch in fh.take_batches().unwrap().batches {
                if let crate::textio::Batch::Blocks(blocks) = batch {
                    parser.parse(&blocks, &spec, Vec::new).unwrap();
                }
            }
        } else {
            let m = 2 * names.len();
            let mut merge = Mergers::new(vec![Merger::new(m, None, filter)]);
            assert!(
                parser
                    .parse_all(&mut fh, 1 << 18, &spec, &mut merge)
                    .unwrap()
            );
        }
        let mut blocks = BlockText::new(z);
        let mut n = 0;
        while let Raw::Block(_) = blocks.next_raw().unwrap() {
            n += 1;
        }
        (parser.kept.tables, n)
    }

    /// Where the rows are clean and wide, every block but the first few is
    /// read without the text of its genotypes; where they are narrow, or not
    /// clean, none is, or one now and then.
    #[test]
    fn clean_wide_rows_are_read_as_tables() {
        let mut rng = Rng(32);
        let filter = VcfFilter::maf(0.0);
        // Samples, bytes of INFO, kind of every row, and whether as tables.
        for (n, info, kind, want) in [
            (3000, 0, None, true),
            (700, 0, None, true),
            (700, 1200, None, false),
            (1000, 1200, None, true),
            (300, 0, None, false),
            (49, 0, None, false),
            (3000, 0, Some("unphased"), false),
            (3000, 0, Some("subfields"), false),
        ] {
            let names: Vec<String> = (0..n).map(|s| format!("s{s}")).collect();
            let mut text = header(n).into_bytes();
            let mut pos = 0;
            while text.len() < 40 * 65_280 {
                pos += 1;
                let row = String::from_utf8(row(&mut rng, "1", pos, n, kind)).unwrap();
                let long = format!("\tPASS\tX={};", "x".repeat(info));
                text.extend(row.replacen("\tPASS\t", &long, 1).bytes());
            }
            let z = bgzip(&text, cuts(&mut rng, text.len(), 65_280, 1));
            for batch in [false, true] {
                let (tables, blocks) = tables(&z, &filter, &names, batch);
                let what = format!("{n} samples, {info} bytes, {kind:?}: {tables} of {blocks}");
                // The first block, and the end-of-file block's place in it.
                assert!(blocks > 40, "{what}");
                assert!(
                    if want {
                        tables + 3 >= blocks
                    } else {
                        tables <= 2
                    },
                    "{what}"
                );
            }
        }
    }

    #[test]
    fn random_tables_read_as_text_does() {
        let mut rng = Rng(22);
        for n in [1, 2, 31, 33, 64, 100, 700, 3000] {
            let rows = [150, 45, 15][(n >= 100) as usize + (n >= 700) as usize];
            for (kinds, every) in [(&[][..], 1), (&KINDS[..], 6), (&KINDS[..], 1)] {
                let text = table(&mut rng, n, rows, kinds, every);
                for (what, filters) in filters(n) {
                    let want = by_text(&text, &filters);
                    // Rows longer than several blocks, or many to a block.
                    let some = [61, 4 * n / 3 + 40, 65_000][below(&mut rng, 3)];
                    // Few blocks for a long text, for the test's time.
                    for size in [0, some.max(text.len() / 200)] {
                        let cuts = cuts(&mut rng, text.len(), size, text.len() / 40 + 100);
                        let z = bgzip(&text, cuts);
                        let threads = [1, 2, 3, 8][below(&mut rng, 4)];
                        let bytes = [1, 300, 5000, 1 << 20][below(&mut rng, 4)];
                        let got = by_blocks(&z, &filters, threads, bytes);
                        assert!(
                            got == want,
                            "{n} samples, {what}, one in {every} of {kinds:?}, blocks of {size}, \
                             x{threads}, batches of {bytes}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn each_kind_of_row_reads_as_text_does() {
        let mut rng = Rng(23);
        for n in [5, 200] {
            for kind in KINDS {
                // Among clean rows, and every row.
                for every in [5, 1] {
                    let text = table(&mut rng, n, 18, &[kind], every);
                    for (what, filters) in filters(n) {
                        let want = by_text(&text, &filters);
                        let cuts = cuts(&mut rng, text.len(), 0, text.len() / 20 + 50);
                        let z = bgzip(&text, cuts);
                        let threads = [1, 2, 3, 8][below(&mut rng, 4)];
                        let bytes = [1, 2000, 1 << 20][below(&mut rng, 3)];
                        let got = by_blocks(&z, &filters, threads, bytes);
                        assert!(
                            got == want,
                            "{n} samples, {what}, one in {every} {kind}, x{threads}, \
                             batches of {bytes}\n{got}\n{want}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn an_unreadable_position_and_a_missing_last_line_end() {
        let mut rng = Rng(24);
        for n in [3, 200] {
            let good = table(&mut rng, n, 20, &[], 1);
            let bad = |rng: &mut Rng, chrom: &str| {
                let row = String::from_utf8(row(rng, chrom, 77, n, None)).unwrap();
                row.replacen("\t77\t", "\tx77\t", 1).into_bytes()
            };
            let after = table(&mut rng, n, 4, &[], 1)[header(n).len()..].to_vec();
            let within = [&good[..], &bad(&mut rng, "X"), &after].concat();
            // A new chromosome: beyond what "one chromosome" reads.
            let beyond = [&good[..], &bad(&mut rng, "Y"), &after].concat();
            for (text, cut) in [
                (&good, 1),
                (&good, 0),
                (&within, 0),
                (&beyond, 0),
                (&beyond, 1),
            ] {
                let text = &text[..text.len() - cut];
                for (what, filters) in filters(n) {
                    let want = by_text(text, &filters);
                    for (size, bytes) in [(40, 1), (40, 500), (333, 1 << 20), (65_000, 1)] {
                        let z = bgzip(text, cuts(&mut rng, text.len(), size, 1));
                        for threads in [1, 3] {
                            let got = by_blocks(&z, &filters, threads, bytes);
                            assert!(got == want, "{n} samples, {what}\n{got}\n{want}");
                        }
                    }
                }
            }
        }
    }

    /// A clean row leaves none of its genotypes as text, however it is split
    /// between blocks; and a file without clean rows is read as text but for
    /// a row now and then.
    #[test]
    fn only_rows_that_are_not_clean_are_read_as_text() {
        let mut rng = Rng(25);
        let n = 5000;
        let names: Vec<String> = (0..n).map(|s| format!("s{s}")).collect();
        for (kind, clean) in [(None, true), (Some("cr"), true), (Some("subfields"), false)] {
            let mut text = b"end of a row\n".to_vec();
            for pos in 1..=200 {
                text.extend(row(&mut rng, "1", pos, n, kind));
            }
            let spec = RowSpec::every_sample(&names);
            let mut kept = Kept::default();
            let mut rows = Stream::new(&spec, &mut kept, At::Head, Vec::new());
            let (mut at, mut longest) = (0, 0);
            for end in cuts(&mut rng, text.len(), 0, 60_000)
                .into_iter()
                .chain([text.len()])
            {
                at += rows.read(&text[at..end]);
                assert!(!clean || end - at <= SHORT);
                longest = longest.max(rows.kept.row.len());
            }
            let parsed = rows.finish(&text[at..], Vec::new());
            assert_eq!(parsed.head, b"end of a row\n");
            assert!(parsed.tail.is_empty());
            let rows = parsed.rows.unwrap().remove(0);
            assert_eq!(rows.pos.len(), 200);
            assert!(rows.issue.iter().all(Option::is_none));
            if clean {
                assert!(longest < 100, "{longest}");
                assert_eq!(kept.backoff, 0);
            } else {
                assert_eq!(kept.backoff, MAX_BACKOFF);
            }
        }
    }

    /// A block damaged after its row was read, or cut short, is an error with
    /// the same message as on one thread.
    #[test]
    fn a_damaged_block_is_an_error() {
        let mut rng = Rng(26);
        let text = table(&mut rng, 50, 60, &[], 1);
        let z = bgzip(&text, cuts(&mut rng, text.len(), 997, 1));
        let dir = std::env::temp_dir().join(format!("houki-blocks-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("damaged.vcf.gz");
        for i in 0..40 {
            let mut z = z.clone();
            // Anywhere but in the end-of-file block.
            let at = z.len() * i / 40;
            if at + BGZF_EOF.len() < z.len() {
                z[at] ^= 0x41;
            }
            std::fs::write(&path, &z).unwrap();
            let read = |threads| {
                let r = read_vcf(path.to_str().unwrap(), &VcfFilter::maf(0.0), threads);
                key(r.map(|v| vec![v]))
            };
            let want = read(1);
            for threads in [2, 8] {
                assert_eq!(read(threads), want, "byte {at}, x{threads}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
