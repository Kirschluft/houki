//! Rows read from a batch of BGZF blocks as they are inflated. One block's
//! text is in memory at a time, behind the unread end of the one before, in
//! a window that stays in the cache: at 1M haplotypes a row is 2 MB of text,
//! and a batch inflated whole goes out to memory and comes back.
//!
//! A clean row's genotypes go into its bits 32 fields at a time, so of a row
//! that spans blocks only its bits and the fields before its genotypes are
//! kept. Any other row is read whole, as text, by `RowParser::line`, as rows
//! of plain text are: what is kept, counted and reported comes from there.

use super::ancestral::Polarity;
use super::vcf::{RowParser, RowSpec, Rows, Start, word, word_err};
use crate::textio::{BGZF_ROOM, BlockInflater, Blocks, find_newline};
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

/// A worker's space for reading batches, reused from batch to batch.
pub(super) struct BlockParser {
    inflater: BlockInflater,
    window: Vec<u8>,
    kept: Kept,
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
            inflater: BlockInflater::new(),
            window: vec![0; WINDOW],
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
        let mut rows = Stream::new(spec, &mut self.kept, text());
        // `window[from..to]` is unread.
        let (mut from, mut to) = (0, 0);
        for block in blocks.iter() {
            let left = to - from;
            let room = if left <= SHORT {
                WINDOW
            } else {
                self.window.len()
            };
            if to + BGZF_ROOM > room {
                to_front(&mut self.window, from..to);
                (from, to) = (0, left);
            }
            to += self.inflater.inflate(block, &mut self.window[to..])?;
            from += rows.read(&self.window[from..to]);
        }
        Ok(rows.finish(&self.window[from..to], text()))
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
    /// Within a row on a chromosome that is not read.
    Skipped,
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
    fn new(spec: &'s RowSpec<'s>, kept: &'k mut Kept, mut head: Vec<u8>) -> Stream<'s, 'k> {
        head.clear();
        let rows = RowParser::new(spec);
        // A row has a sample, or there is nothing to read (`parse_text_many`).
        let text = 4 * rows.samples();
        let full = (text - 1) / 128;
        Stream {
            rows,
            kept,
            head,
            at: At::Head,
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
                At::Head | At::Text | At::Skipped => at += self.rest_of_line(rest),
                At::Stopped => return text.len(),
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
        let (mut k, mut start) = (0, 0);
        for (i, &b) in text.iter().enumerate() {
            if b == b'\t' {
                fields[k] = &text[start..i];
                start = i + 1;
                k += 1;
                if k == 9 {
                    break;
                }
            } else if b == b'\n' {
                return self.line(text, 0); // no genotypes
            }
        }
        if k < 9 {
            return if text.len() < MAX_FIELDS {
                0
            } else {
                self.line(text, 0)
            };
        }
        let (p, pol) = match self.rows.start(fields.into_iter()) {
            Start::Row(p, pol, _) => (p, pol),
            Start::Skip => {
                self.keep(&text[..start]);
                self.at = At::Skipped;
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

    /// The batch ends, with `left` unread.
    fn finish(mut self, left: &[u8], mut tail: Vec<u8>) -> Parsed {
        tail.clear();
        let lines = !matches!(self.at, At::Head);
        match self.at {
            At::Head | At::Row | At::Line { .. } | At::Stopped => {}
            // The fields before the genotypes say that the row is skipped.
            At::Skipped | At::Text => tail.extend_from_slice(&self.kept.row),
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
    use super::super::vcf::{parse_text_many, parse_vcf_many, read_vcf};
    use super::super::{Populations, Sites, Vcf, VcfFilter};
    use super::*;
    use crate::output::{BGZF_EOF, bgzf};
    use crate::testutil::Rng;
    use crate::textio::{Batches, Lines, ParallelText, TextIn};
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
        fn next_lines(&mut self, bytes: usize) -> std::io::Result<Lines<'_>> {
            self.0.next_lines(bytes)
        }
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
    /// parsed on `threads` workers.
    fn by_blocks(z: &[u8], filters: &[VcfFilter], threads: usize, bytes: usize) -> String {
        let input = std::io::Cursor::new(z.to_vec());
        // Pieces shorter than the input, so that some blocks span two.
        let piece = z.len() / 3 + 1;
        let fh = Fixed(ParallelText::with_piece(input, threads, bytes, piece));
        key(parse_text_many(fh, filters, threads, 1 << 18, None))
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
                    let got = by_blocks(&z, &all[f].1, 2, bytes);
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
                        let threads = [2, 3, 8][below(&mut rng, 3)];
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
                        let threads = [2, 3, 8][below(&mut rng, 3)];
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
                        let got = by_blocks(&z, &filters, 3, bytes);
                        assert!(got == want, "{n} samples, {what}\n{got}\n{want}");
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
            let mut rows = Stream::new(&spec, &mut kept, Vec::new());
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
