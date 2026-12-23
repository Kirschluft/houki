//! Text and gzip reading, and row parsing on several threads.

use super::ancestral::{Polarity, polarity};
use super::filter::Merger;
use super::index::Index;
use super::pipeline::{self, Source, merge_rows, next_block};
use super::region::Region;
use super::report::{FilterReport, IndexUse, Issue, classify};
use crate::panel::Panel;
use crate::textio::{Copying, TextIn, find_newline, open_input_threads};
use std::io::BufRead;

/// Which sites a statistic reads, besides those the genotype and position
/// checks drop.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Sites {
    /// Sites whose minor allele frequency is below this are dropped (iHS,
    /// nSL; selscan --maf). 0 keeps every site, monomorphic ones included.
    Maf(f64),
    /// Only sites monomorphic in the samples read are dropped (XP-EHH, as
    /// selscan: no MAF filter for XP statistics).
    Polymorphic,
}

impl Default for Sites {
    fn default() -> Sites {
        Sites::Maf(0.0)
    }
}

impl std::fmt::Display for Sites {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Sites::Maf(maf) => write!(f, "below MAF {maf}"),
            Sites::Polymorphic => write!(f, "monomorphic"),
        }
    }
}

/// Which sites to keep, and what to do with bad genotypes.
#[derive(Clone, Debug)]
pub struct VcfFilter {
    /// The site rule: a minimum MAF, or polymorphic sites only.
    pub sites: Sites,
    /// Stop at the first row with bad genotypes (an `InvalidData` error)
    /// instead of skipping it.
    pub strict: bool,
    /// The chromosomes, or stretches of them, to read, at most one per
    /// chromosome; empty reads everything.
    pub regions: Vec<Region>,
    /// Sites this far beyond a region's ends, in bp, are read too, and one
    /// more on each side, so that the region's loci are exact; None reads the
    /// whole chromosome (no bound on how far a curve reaches).
    pub flank_bp: Option<u64>,
    /// Polarise by INFO/AA: swap the alleles where AA is ALT, so that `1` is
    /// derived, and drop sites without a usable AA. Otherwise `1` (ALT) is
    /// taken as derived.
    pub ancestral: bool,
    /// Read only these samples; None reads every sample of the file.
    pub populations: Option<Populations>,
    /// Unphased genotypes (`--unphased`): `a/b` is read as `a|b` is, and
    /// the order of a sample's two alleles carries no meaning.
    pub unphased: bool,
    /// With `regions`, start reading at each region through the index beside
    /// a bgzip-compressed file (`<file>.tbi` or `.csi`), if there is one.
    pub index: bool,
}

/// The samples to read, by name, as one or two populations. The panel holds
/// the haplotypes of `pop` first, in the order listed, then those of
/// `ref_pop` (`Panel::split`). Every filter (genotypes, MAF) looks at these
/// samples only, as on a VCF cut down to them (`bcftools view -S`).
#[derive(Clone, Debug, Default)]
pub struct Populations {
    pub pop: Vec<String>,
    /// A second population, for statistics that compare two; may be empty.
    pub ref_pop: Vec<String>,
}

impl Populations {
    /// Sample names from a file: one per line; blank lines and lines
    /// starting with `#` are skipped, and only the first word of a line is
    /// read (so a `bcftools query -l` or a two-column list works as it is).
    pub fn read_names(path: &str) -> std::io::Result<Vec<String>> {
        let text = std::fs::read_to_string(path)?;
        Ok(text
            .lines()
            .filter_map(|l| l.split_whitespace().next())
            .filter(|w| !w.starts_with('#'))
            .map(String::from)
            .collect())
    }
}

impl VcfFilter {
    /// Skip bad rows; drop sites below `maf`; read everything.
    pub fn maf(maf: f64) -> VcfFilter {
        VcfFilter {
            sites: Sites::Maf(maf),
            strict: false,
            regions: Vec::new(),
            flank_bp: None,
            ancestral: false,
            populations: None,
            unphased: false,
            index: true,
        }
    }
}

/// A parsed VCF: one panel per chromosome, in file order, and what was dropped.
pub struct Vcf {
    pub panels: Vec<Panel>,
    pub report: FilterReport,
    /// Samples in the file's header (all of them, read or not).
    pub samples_in_file: usize,
}

/// Read a VCF file, plain or gzip/bgzip compressed (detected by magic bytes),
/// on `threads` threads: BGZF is cut into batches of blocks and a plain file
/// into byte ranges, and each of `threads` workers inflates or reads a batch
/// and parses its rows (`pipeline::parse`). `-` reads standard input.
///
/// With `filter.regions` and an index beside a bgzip-compressed file
/// (`Index::beside`), reading starts at each region instead of at the file's
/// first row (`read_indexed`); `FilterReport::index` says which happened.
pub fn read_vcf(path: &str, filter: &VcfFilter, threads: usize) -> std::io::Result<Vcf> {
    let mut index = IndexUse::None;
    if filter.index
        && !filter.regions.is_empty()
        && path != "-"
        && crate::textio::file_is_bgzf(path)
    {
        index = match Index::beside(path) {
            None => IndexUse::Missing(path.to_string()),
            Some(file) if older(&file, path) => IndexUse::Stale(file),
            Some(file) => match Index::read(&file) {
                Ok(idx) => {
                    let mut v = read_indexed(path, filter, threads, &idx)?;
                    v.report.index = IndexUse::Used(file);
                    return Ok(v);
                }
                Err(e) => IndexUse::Unreadable(file, e.to_string()),
            },
        };
    }
    let mut v = parse_text(
        open_input_threads(path, threads)?,
        filter,
        threads,
        PARSE_BLOCK,
        None,
    )?;
    v.report.index = index;
    Ok(v)
}

/// Was `index` last written before `vcf` was? (Unknown times: no.)
fn older(index: &str, vcf: &str) -> bool {
    let time = |p: &str| std::fs::metadata(p).and_then(|m| m.modified());
    matches!((time(index), time(vcf)), (Ok(i), Ok(v)) if i < v)
}

/// How far before a region's flank the first read starts, in bp, when the
/// rows from the index's offset for the flank hold no kept site before it;
/// doubled on each further try, down to the chromosome's first row.
const SEEK_BACK: u64 = 1 << 16;

/// `read_vcf` through an index: one read per region, in file order, each
/// starting at the index's offset for the region's flank (or at the
/// chromosome's first row, where the whole chromosome is read) and ending as
/// a read from the file's start does. The panels equal those of a read from
/// the file's start except for `Panel::first_id`, which is 0: the number of
/// kept sites before the flank is not known without reading them. The
/// report counts the rows read. A selected chromosome the index does not
/// have is `FilterReport::missing`, as when the file does not have it.
fn read_indexed(
    path: &str,
    filter: &VcfFilter,
    threads: usize,
    idx: &Index,
) -> std::io::Result<Vcf> {
    // The header, up to and including the #CHROM line.
    let mut head = Vec::new();
    let mut fh = crate::textio::open_input(path)?;
    loop {
        let n = head.len();
        if fh.read_until(b'\n', &mut head)? == 0 || head[n..].starts_with(b"#CHROM") {
            break;
        }
    }
    drop(fh);
    // The header alone: the samples, and a report to add each read to.
    let mut all = parse_text(&head[..], filter, 1, PARSE_BLOCK, None)?;
    let mut regions: Vec<(usize, u64, &Region)> = filter
        .regions
        .iter()
        .filter_map(|r| {
            let tid = idx.tid(&r.chrom)?;
            Some((tid, idx.start(tid)?, r))
        })
        .collect();
    regions.sort_by_key(|r| r.0);
    for (tid, start, region) in regions {
        let one = VcfFilter {
            regions: vec![region.clone()],
            ..filter.clone()
        };
        let lo = match filter.flank_bp {
            Some(f) if !region.is_whole() => region.start.saturating_sub(f),
            _ => 0,
        };
        let (mut ask, mut back) = (lo, SEEK_BACK);
        let v = loop {
            let at = idx.before(tid, ask.max(1)).map_or(start, |v| v.max(start));
            let at = if ask <= 1 { start } else { at };
            let fh = crate::textio::open_at(path, at, head.clone(), threads)?;
            let v = parse_text(fh, &one, threads, PARSE_BLOCK, Some(at != start))?;
            if !v.report.short_seek || at == start {
                break v;
            }
            ask = ask.saturating_sub(back);
            back *= 2;
        };
        all.panels.extend(v.panels);
        all.report.chroms.extend(v.report.chroms);
        for first in v.report.first {
            if !all.report.first.iter().any(|(i, _)| *i == first.0) {
                all.report.first.push(first);
            }
        }
        all.report.stopped_at = v.report.stopped_at.or(all.report.stopped_at);
        all.report.missing.retain(|c| *c != region.chrom);
        all.report.missing.extend(v.report.missing);
    }
    all.report.in_file = idx.names().to_vec();
    Ok(all)
}

/// The input is not a VCF: the error says why.
fn not_a_vcf(why: &str) -> std::io::Error {
    std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!("not a VCF, because {why}"),
    )
}

/// Bytes of VCF text per parsing task. 256 KB loads as fast as 4 MB and keeps
/// the blocks in flight small (mid at 88 threads: 12.7 MiB RSS against 57).
const PARSE_BLOCK: usize = 256 << 10;

/// Parse phased, biallelic VCF text into one panel per chromosome, in file
/// order. Every row at a repeated position is dropped; so are rows with bad
/// genotypes (see `Issue`; under `filter.strict` the first one is an error
/// instead) and sites `filter.sites` drops. Each
/// genotype must be `0|1`-style, and only its GT subfield is read. Positions
/// must be sorted within a chromosome and each chromosome's rows contiguous,
/// and POS must be a number; otherwise the input is rejected as InvalidData.
/// With `filter.regions`, rows of other chromosomes are skipped unparsed, and
/// reading stops once every region and its flank has been read.
pub fn parse_vcf<R: BufRead + Send>(fh: R, filter: &VcfFilter) -> std::io::Result<Vcf> {
    parse_vcf_parallel(fh, filter, 1, PARSE_BLOCK)
}

/// `parse_vcf` with rows parsed on `threads` threads, `block` bytes at a time.
/// Rows are filtered in file order afterwards, so the result is identical.
pub fn parse_vcf_parallel<R: BufRead + Send>(
    fh: R,
    filter: &VcfFilter,
    threads: usize,
    block: usize,
) -> std::io::Result<Vcf> {
    parse_text(Copying(fh), filter, threads, block, None)
}

/// `parse_vcf_parallel` over input that can hand over its text without a
/// copy (`TextIn`): BGZF read in parallel gives its decompressed batches.
/// On one thread, the rows are parsed and merged a block at a time; on
/// more, by `pipeline::parse`, from batches if the input has them
/// (`TextIn::take_batches`) or else from pieces of the stream.
///
/// `seek`: the rows start at an index's offset, within a chromosome (true)
/// or at its first row (`Merger::seek`).
fn parse_text<R: TextIn>(
    mut fh: R,
    filter: &VcfFilter,
    threads: usize,
    block: usize,
    seek: Option<bool>,
) -> std::io::Result<Vcf> {
    let Some(header) = read_header(&mut fh)? else {
        // An empty input has no sites; the run says so.
        return Ok(Merger::new(0, None, filter).into_vcf(0));
    };
    let samples = &header.samples[..];
    if samples.is_empty() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "the VCF has no genotype columns (a sites-only file?), so there is nothing to scan",
        ));
    }
    // A row is about four bytes per sample ("0|1\t"), so at 500k samples it is
    // ~2 MB. Ask the reader for several rows at a time: a piece with no line
    // end in it has to be copied whole to assemble the row, on one thread, and
    // at 1M haplotypes that cost 2.3x in load time and made 22 threads slower
    // than 8. Small panels keep the default,
    // since `set_text_batch` only ever raises it.
    let row_bytes = 4 * samples.len() + 64;
    fh.set_text_batch(4 * row_bytes);
    // The same trap on input the reader cannot batch (plain text, or gzip that
    // cannot be split): grow the piece size, but only if the caller took the
    // default, since the tests pass small sizes on purpose to split rows.
    let block = if block == PARSE_BLOCK {
        block.max(2 * row_bytes)
    } else {
        block
    };
    let select = filter
        .populations
        .as_ref()
        .map(|pops| Selection::new(samples, pops))
        .transpose()?;
    let m = 2 * select.as_ref().map_or(samples.len(), |s| s.cols.len());
    let split = filter.populations.as_ref().map(|p| 2 * p.pop.len());
    let wanted: Vec<String> = filter.regions.iter().map(|r| r.chrom.clone()).collect();
    let mut merge = Merger::new(m, split, filter);
    merge.aa_declared(header.aa_declared);
    if let Some(within) = seek {
        merge.seek(within);
    }
    let spec = &RowSpec {
        samples,
        select: select.as_ref(),
        wanted: &wanted,
        ancestral: filter.ancestral,
        unphased: filter.unphased,
        presettle: merge.presettle(),
    };
    if threads <= 1 {
        let mut text = Vec::new();
        while next_block(&mut fh, block, &mut text)? {
            if !merge_rows(&mut merge, parse_rows(&text, spec)?)? {
                break;
            }
        }
    } else {
        let source = match fh.take_batches() {
            Some(batches) => Source::Batches(batches),
            None => Source::Stream(fh, block),
        };
        pipeline::parse(source, threads, spec, &mut merge)?;
    }
    Ok(merge.into_vcf(samples.len()))
}

/// What a VCF's header says that the rows need.
struct Header {
    /// The sample names of the #CHROM line.
    samples: Vec<String>,
    /// The header declares INFO/AA.
    aa_declared: bool,
}

/// Read the header, up to and including the #CHROM line; None for an empty
/// input.
fn read_header<R: BufRead>(fh: &mut R) -> std::io::Result<Option<Header>> {
    let mut line = Vec::new();
    let mut aa_declared = false;
    let mut header_lines = 0usize;
    loop {
        line.clear();
        if fh.read_until(b'\n', &mut line)? == 0 {
            if header_lines > 0 {
                // Meta lines but no column header: not a VCF, or cut short.
                return Err(not_a_vcf("it has no #CHROM header line"));
            }
            return Ok(None);
        }
        if !line.starts_with(b"#") {
            if line.trim_ascii().is_empty() {
                continue;
            }
            return Err(not_a_vcf("a data row comes before the #CHROM header line"));
        }
        header_lines += 1;
        aa_declared |= line.starts_with(b"##INFO=<ID=AA,");
        if line.starts_with(b"#CHROM") {
            // #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT <samples...>
            let names = line.trim_ascii_end().split(|&b| b == b'\t').skip(9);
            let samples = names
                .map(|n| String::from_utf8_lossy(n).into_owned())
                .collect();
            return Ok(Some(Header {
                samples,
                aa_declared,
            }));
        }
    }
}

/// Which columns of the file are read, and where each goes.
struct Selection {
    /// The column of the k-th sample read.
    cols: Vec<usize>,
    /// For each column, the sample read from it, if any.
    of_col: Vec<Option<u32>>,
}

impl Selection {
    fn new(samples: &[String], pops: &Populations) -> std::io::Result<Selection> {
        let bad = |msg: String| std::io::Error::new(std::io::ErrorKind::InvalidData, msg);
        let mut index = std::collections::HashMap::new();
        for (c, name) in samples.iter().enumerate() {
            // The first column of a name, should the header repeat one.
            index.entry(name.as_str()).or_insert(c);
        }
        let mut of_col = vec![None; samples.len()];
        let mut cols = Vec::new();
        for (list, flag) in [(&pops.pop, "--pop"), (&pops.ref_pop, "--ref-pop")] {
            let missing: Vec<&str> = list
                .iter()
                .filter(|n| !index.contains_key(n.as_str()))
                .map(String::as_str)
                .collect();
            if let Some(first) = missing.first() {
                let (s, are) = if missing.len() == 1 {
                    ("", "is")
                } else {
                    ("s", "are")
                };
                return Err(bad(format!(
                    "{} sample{s} of {flag} {are} not in the VCF's header (first: {first})",
                    missing.len()
                )));
            }
            for name in list {
                let c = index[name.as_str()];
                if of_col[c].is_some() {
                    return Err(bad(format!(
                        "sample {name} is listed twice (--pop, --ref-pop). Give each sample once"
                    )));
                }
                of_col[c] = Some(cols.len() as u32);
                cols.push(c);
            }
        }
        if pops.pop.is_empty() {
            return Err(bad("--pop lists no samples".into()));
        }
        Ok(Selection { cols, of_col })
    }
}

/// Data rows of one block, parsed but not yet filtered.
pub(super) struct Rows {
    /// (CHROM, first row) for each run of rows on one chromosome.
    pub(super) chroms: Vec<(String, usize)>,
    pub(super) pos: Vec<u64>,
    pub(super) ones: Vec<u32>,
    /// Why the row's genotypes are rejected; None if they are not.
    pub(super) issue: Vec<Option<Issue>>,
    /// For each rejected row, in order: which field, and what it holds.
    pub(super) details: Vec<String>,
    pub(super) bits: Vec<u64>,
    /// How each row was polarised; already applied to its bits and ones.
    pub(super) polarity: Vec<Polarity>,
    /// Runs of rows settled here rather than by the merger
    /// (`RowSpec::presettle`), in file order.
    pub(super) settled: Vec<Settled>,
    /// A row that cannot be read at all follows the rows above: the error
    /// is raised only if reading gets that far (`merge_rows`), so that what
    /// lies after the last region read does not depend on how the text was
    /// cut into blocks.
    pub(super) error: Option<String>,
}

/// Rows `start..end` of a block, each without issue, with a polarity, and
/// after the row before it and before the row after it on one chromosome
/// within the block: rows the merger would settle at once
/// (`Merger::settles_at_once`), settled by the worker instead. The `kept`
/// of them that pass the site filter are moved, in order, to
/// `start..start + kept` (pos, ones, bits); the rest of the run is spare.
/// Rows wider than `MOVE_WORDS` are not moved: a run of them ends where a
/// kept row follows a dropped one, so its kept rows are already in place.
pub(super) struct Settled {
    pub(super) start: usize,
    pub(super) end: usize,
    pub(super) kept: usize,
    /// Rows of the run whose alleles were swapped (`Polarity::Flip`).
    pub(super) flipped: u64,
    /// Position of the run's last row.
    pub(super) last_pos: u64,
}

/// What `parse_rows` needs to know besides the text.
pub(super) struct RowSpec<'a> {
    /// Sample names from the header.
    samples: &'a [String],
    /// The samples read, when not all.
    select: Option<&'a Selection>,
    /// Chromosomes to read; empty reads all.
    wanted: &'a [String],
    /// Polarise by INFO/AA.
    ancestral: bool,
    /// Accept `/` as a separator.
    unphased: bool,
    /// Settle the interior rows here (`Settled`), keeping those with this
    /// many minor alleles or more; None leaves every row to the merger.
    /// Only where the merger takes such rows at once: no region, no seek
    /// within a chromosome.
    presettle: Option<u32>,
}

/// Parse the rows of `text`; rows on chromosomes not in `spec.wanted` (unless
/// it is empty) are skipped before their genotypes are read, leaving only
/// their chromosome's run. With `spec.ancestral`, a row whose INFO/AA is its
/// ALT has its alleles swapped, so that `1` is derived.
/// `text.split(|&b| b == b'\n')`, with `find_newline`.
fn lines(text: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut rest = Some(text);
    std::iter::from_fn(move || {
        let r = rest?;
        match find_newline(r) {
            Some(i) => {
                rest = Some(&r[i + 1..]);
                Some(&r[..i])
            }
            None => {
                rest = None;
                Some(r)
            }
        }
    })
}

pub(super) fn parse_rows(text: &[u8], spec: &RowSpec) -> std::io::Result<Rows> {
    let (samples, wanted) = (spec.samples, spec.wanted);
    let m = 2 * spec.select.map_or(samples.len(), |s| s.cols.len());
    let words = m.div_ceil(64);
    let mut rows = Rows {
        chroms: Vec::new(),
        pos: Vec::new(),
        ones: Vec::new(),
        issue: Vec::new(),
        details: Vec::new(),
        bits: Vec::new(),
        polarity: Vec::new(),
        settled: Vec::new(),
        error: None,
    };
    // Whether the current chromosome is skipped.
    let mut skip = false;
    for line in lines(text) {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        // CHROM POS ID REF ALT QUAL FILTER INFO FORMAT, then the genotypes.
        let mut it = line.splitn(10, |&b| b == b'\t');
        let chrom = it.next().unwrap_or_default();
        if rows
            .chroms
            .last()
            .is_none_or(|(c, _)| c.as_bytes() != chrom)
        {
            rows.chroms
                .push((String::from_utf8_lossy(chrom).into_owned(), rows.pos.len()));
            skip = !wanted.is_empty() && !wanted.iter().any(|w| w.as_bytes() == chrom);
        }
        if skip {
            continue;
        }
        let pos = it.next().unwrap_or_default();
        let Some(p) = std::str::from_utf8(pos)
            .ok()
            .and_then(|s| s.parse::<u64>().ok())
        else {
            rows.error = Some(format!(
                "row on {} has POS {:?}, not a position",
                String::from_utf8_lossy(chrom),
                String::from_utf8_lossy(pos)
            ));
            break;
        };
        // ID REF ALT QUAL FILTER INFO FORMAT; REF, ALT and INFO only for AA.
        let (pol, gts) = if spec.ancestral {
            let f: Vec<&[u8]> = it.by_ref().take(7).collect();
            let field = |k: usize| f.get(k).copied().unwrap_or_default();
            (polarity(field(1), field(2), field(5)), it.next())
        } else {
            (Polarity::Unread, it.nth(7))
        };
        let row = rows.bits.len();
        rows.bits.resize(row + words, 0);
        let bits = &mut rows.bits[row..];
        // Unphased, `a/b` is `a|b`: read a copy with the separators made
        // `|`, so that every parser below sees one form.
        let unslashed;
        let gts = match gts {
            Some(g) if spec.unphased && g.contains(&b'/') => {
                unslashed = unslash(g);
                Some(&unslashed[..])
            }
            g => g,
        };
        let clean = match spec.select {
            None => gts.and_then(|g| clean_genotypes(g, samples.len(), bits)),
            Some(sel) => gts.and_then(|g| clean_selected(g, samples.len(), sel, bits)),
        };
        let (mut ones, issue) = match clean {
            Some(ones) => (ones, None),
            None => {
                bits.fill(0);
                genotype_fields(gts, samples, spec.select, bits)
            }
        };
        if pol == Polarity::Flip && issue.is_none() {
            // Swap the alleles: every haplotype's bit, none past the last.
            for w in bits.iter_mut() {
                *w = !*w;
            }
            if !m.is_multiple_of(64) {
                bits[words - 1] &= (1u64 << (m % 64)) - 1;
            }
            ones = m as u32 - ones;
        }
        rows.polarity.push(pol);
        match issue {
            Some((kind, detail)) => {
                rows.issue.push(Some(kind));
                rows.details.push(detail);
            }
            None => rows.issue.push(None),
        }
        rows.pos.push(p);
        rows.ones.push(ones);
    }
    if let Some(min_minor) = spec.presettle {
        rows.presettle(m, min_minor);
    }
    Ok(rows)
}

/// The widest row (u64 words) that `Rows::presettle` moves. Moving a kept
/// row copies it once more than the merger does; for narrow rows that is
/// cheaper than one more run for the merger to take, for wide ones it is
/// not (1M haplotypes, one thread: load +3.3%).
const MOVE_WORDS: usize = 32;

impl Rows {
    /// Whether row `i`, not the first nor the last of its chromosome's run
    /// in the block, is one the merger would settle at once.
    #[inline]
    fn interior(&self, i: usize) -> bool {
        let p = self.pos[i];
        self.issue[i].is_none()
            && self.pos[i - 1] < p
            && p < self.pos[i + 1]
            && !matches!(self.polarity[i], Polarity::Missing | Polarity::Mismatch)
    }

    /// Find the runs of interior rows, decide their site filter, and move
    /// the kept rows of each to its start (`Settled`). A row's position is
    /// read before any row is moved onto it: a run writes only at or below
    /// the row it is at.
    fn presettle(&mut self, m: usize, min_minor: u32) {
        let words = m.div_ceil(64);
        for k in 0..self.chroms.len() {
            let first = self.chroms[k].1;
            let last = self.chroms.get(k + 1).map_or(self.pos.len(), |c| c.1);
            let mut i = first + 1;
            while i + 1 < last {
                if !self.interior(i) {
                    i += 1;
                    continue;
                }
                let (start, mut to, mut flipped) = (i, i, 0);
                while i + 1 < last && self.interior(i) {
                    let ones = self.ones[i];
                    let keep = ones.min(m as u32 - ones) >= min_minor;
                    if keep && to != i && words > MOVE_WORDS {
                        break; // row i starts the next run
                    }
                    flipped += (self.polarity[i] == Polarity::Flip) as u64;
                    if keep {
                        if to != i {
                            self.pos[to] = self.pos[i];
                            self.ones[to] = ones;
                            self.bits
                                .copy_within(i * words..(i + 1) * words, to * words);
                        }
                        to += 1;
                    }
                    i += 1;
                }
                // Row i - 1 was not moved onto (only to < i - 1 was written
                // since it was read), so it still holds the last position.
                let last_pos = self.pos[i - 1];
                self.settled.push(Settled {
                    start,
                    end: i,
                    kept: to - start,
                    flipped,
                    last_pos,
                });
            }
        }
    }
}

/// Genotype fields with each GT separator `/` made `|` (only the byte after
/// a field's first allele: `0/1:...` becomes `0|1:...`, other subfields are
/// left alone).
fn unslash(gts: &[u8]) -> Vec<u8> {
    let mut out = gts.to_vec();
    let mut start = 0;
    for i in 0..=out.len() {
        if i == out.len() || out[i] == b'\t' {
            if i - start >= 2 && out[start + 1] == b'/' {
                out[start + 1] = b'|';
            }
            start = i + 1;
        }
    }
    out
}

/// The common case, four bytes at a time: `n` genotypes, each exactly `a|b`
/// with a and b each 0 or 1, separated by tabs. Sets the bits and returns the
/// number of 1s; None for anything else (other FORMAT subfields, a bad
/// genotype, a wrong field count), and then `bits` may be partly set.
fn clean_genotypes(gts: &[u8], n: usize, bits: &mut [u64]) -> Option<u32> {
    if n == 0 || gts.len() != 4 * n - 1 {
        return None;
    }
    // OR-ing bit 0 of each allele byte maps '0' and '1', and only those, to '1'.
    const CLEAN: u32 = u32::from_le_bytes(*b"1|1\t");
    let (body, last) = gts.split_at(4 * (n - 1));
    let last = [last[0], last[1], last[2], b'\t'];
    let fields = body.as_chunks::<4>().0.iter().chain(std::iter::once(&last));
    let mut word = 0u64;
    for (s, field) in fields.enumerate() {
        let w = u32::from_le_bytes(*field);
        if w | 0x0001_0001 != CLEAN {
            return None;
        }
        // Allele a is bit 0 of byte 0, b bit 0 of byte 2.
        let pair = (w & 1) | (w >> 15 & 2);
        let h = 2 * s;
        word |= (pair as u64) << (h & 63);
        if h & 63 == 62 {
            bits[h >> 6] = word;
            word = 0;
        }
    }
    if !n.is_multiple_of(32) {
        bits[(2 * n - 1) >> 6] = word;
    }
    Some(bits.iter().map(|w| w.count_ones()).sum())
}

/// `clean_genotypes` reading only the selected samples, in selection order:
/// every field is three bytes (so field c is at 4c), and the selected ones
/// are each `a|b` with a and b 0 or 1. A bad genotype of a sample not read
/// does not matter, as on a VCF cut down to the samples read.
fn clean_selected(gts: &[u8], n: usize, sel: &Selection, bits: &mut [u64]) -> Option<u32> {
    if n == 0 || gts.len() != 4 * n - 1 {
        return None;
    }
    // Fields of three bytes each, tab-separated: then column c is at 4c.
    if (1..n).any(|c| gts[4 * c - 1] != b'\t') {
        return None;
    }
    let mut ones = 0;
    for (k, &c) in sel.cols.iter().enumerate() {
        let f = &gts[4 * c..4 * c + 3];
        if f[1] != b'|' || f[0] | 1 != b'1' || f[2] | 1 != b'1' {
            return None;
        }
        for (h, b) in [(2 * k, f[0]), (2 * k + 1, f[2])] {
            let one = (b & 1) as u64;
            bits[h >> 6] |= one << (h & 63);
            ones += one as u32;
        }
    }
    Some(ones)
}

/// Any row, one field at a time: the bits, the number of 1s, and why the row
/// is rejected, if it is (the first bad field of a sample read, or a wrong
/// field count), with the sample and field for the report. With `select`,
/// only the selected samples are read, each to its place in the selection.
fn genotype_fields(
    gts: Option<&[u8]>,
    samples: &[String],
    select: Option<&Selection>,
    bits: &mut [u64],
) -> (u32, Option<(Issue, String)>) {
    let mut n = 0usize;
    let mut ones = 0u32;
    let mut issue = None;
    for gt in gts.into_iter().flat_map(|g| g.split(|&b| b == b'\t')) {
        // "a|b" or "a|b:...", a and b each 0 or 1.
        let ok = gt.len() >= 3
            && gt[1] == b'|'
            && gt[0] | 1 == b'1'
            && gt[2] | 1 == b'1'
            && gt.get(3).is_none_or(|&b| b == b':');
        // Where this column's haplotypes go; None for a sample not read.
        let to = match select {
            None => (n < samples.len()).then_some(n),
            Some(sel) => sel.of_col.get(n).copied().flatten().map(|k| k as usize),
        };
        let read = select.is_none() || to.is_some() || n >= samples.len();
        if ok && let Some(k) = to {
            for (h, b) in [(2 * k, gt[0]), (2 * k + 1, gt[2])] {
                let one = (b & 1) as u64;
                bits[h >> 6] |= one << (h & 63);
                ones += one as u32;
            }
        } else if !ok && read && issue.is_none() {
            // A field past the last sample is reported as a wrong count below.
            let sample = samples.get(n).map_or("", |s| s.as_str());
            let field = String::from_utf8_lossy(gt);
            issue = Some((classify(gt), format!("sample {sample}: {field}")));
        }
        n += 1;
    }
    if n != samples.len() {
        let detail = format!(
            "{n} genotype fields, {} samples in the header",
            samples.len()
        );
        return (ones, Some((Issue::FieldCount, detail)));
    }
    (ones, issue)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::textio::Batches;

    #[test]
    fn lines_split_as_split_does() {
        let long: Vec<u8> = (0..300u32)
            .map(|i| {
                if i % 97 == 5 {
                    b'\n'
                } else {
                    b'a' + (i % 26) as u8
                }
            })
            .collect();
        for text in [
            &b""[..],
            b"\n",
            b"a",
            b"a\n",
            b"\n\nb",
            b"x\ny\n\nz",
            &long[..],
        ] {
            let want: Vec<&[u8]> = text.split(|&b| b == b'\n').collect();
            assert_eq!(super::lines(text).collect::<Vec<_>>(), want);
        }
        for cut in 0..long.len() {
            let want = long[cut..].iter().position(|&b| b == b'\n');
            assert_eq!(super::find_newline(&long[cut..]), want, "from {cut}");
        }
    }
    use crate::testutil::{HAND, HEADER, rows_vcf};

    #[test]
    fn newline_searches_match_byte_loops() {
        // Every length around the chunk size, newlines at every offset, none,
        // and several: the chunked searches must equal position/rposition.
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for len in (0..200).chain([1000, 4096, 4097]) {
            for trial in 0..20 {
                let mut s = vec![b'0'; len];
                let k = if trial == 0 { 0 } else { (next() % 4) as usize };
                for _ in 0..k {
                    if len > 0 {
                        s[(next() % len as u64) as usize] = b'\n';
                    }
                }
                assert_eq!(
                    crate::textio::find_newline(&s),
                    s.iter().position(|&b| b == b'\n'),
                    "len {len}"
                );
                assert_eq!(
                    crate::textio::rfind_newline(&s),
                    s.iter().rposition(|&b| b == b'\n'),
                    "len {len}"
                );
            }
        }
    }

    #[test]
    fn reads_bgzip() {
        use flate2::{Compression, write::GzEncoder};
        use std::io::Write;
        let rows: Vec<&[u8]> = HAND.to_vec();
        let mut text =
            String::from("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n");
        for (i, r) in rows.iter().enumerate() {
            text += &format!(
                "1\t{}\t.\tA\tC\t.\tPASS\t.\tGT\t{}|{}\t{}|{}\n",
                (i + 1) * 1000,
                r[0],
                r[1],
                r[2],
                r[3]
            );
        }
        // Two gzip members, split mid-line, as bgzip blocks may be.
        let (a, b) = text.as_bytes().split_at(text.len() / 2);
        let mut bytes = Vec::new();
        for part in [a, b] {
            let mut e = GzEncoder::new(Vec::new(), Compression::default());
            e.write_all(part).unwrap();
            bytes.extend(e.finish().unwrap());
        }
        let path = std::env::temp_dir().join(format!("houki-test-{}.vcf.gz", std::process::id()));
        std::fs::write(&path, &bytes).unwrap();
        let gz = read_vcf(path.to_str().unwrap(), &VcfFilter::maf(0.0), 1);
        std::fs::remove_file(&path).unwrap();
        let gz = gz.unwrap().panels.remove(0);
        let plain = parse_vcf(text.as_bytes(), &VcfFilter::maf(0.0))
            .unwrap()
            .panels
            .remove(0);
        assert_eq!(gz.nsites(), 5);
        assert_eq!(gz.pos, plain.pos);
        assert_eq!(gz.n1, plain.n1);
        assert_eq!(gz.bits, plain.bits);
    }

    #[test]
    fn an_index_gives_the_panels_of_a_read_from_the_start() {
        use crate::input::IndexUse;
        use crate::testutil::{IndexKind, bgzf_indexed};
        // Three chromosomes. Rows 500 bp apart; every seventh position is
        // repeated (dropped), and on chromosome 2 only every 40th row is
        // polymorphic, so the kept site before a flank lies far back and the
        // first offset tried does not reach it.
        let mut text = String::from(HEADER);
        let mut row = |chrom: &str, pos: u32, poly: bool| {
            let gt = if poly { "1|0\t0|1" } else { "0|0\t0|0" };
            text += &format!("{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t.\tGT\t{gt}\n");
        };
        for chrom in ["1", "2", "X"] {
            for i in 0..2000u32 {
                let pos = 10_000 + i * 500;
                let poly = chrom != "2" || i % 40 == 0;
                row(chrom, pos, poly);
                if i % 7 == 3 {
                    row(chrom, pos, true);
                }
            }
        }
        let dir = std::env::temp_dir().join(format!("houki-index-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut retried = false;
        for (kind, ext) in [(IndexKind::Tbi, "tbi"), (IndexKind::Csi, "csi")] {
            let path = dir.join(format!("{ext}.vcf.gz"));
            let (z, _, index) = bgzf_indexed(text.as_bytes(), 900, kind);
            std::fs::write(&path, &z).unwrap();
            let mut zi = crate::output::bgzf(&index);
            zi.extend_from_slice(&crate::output::BGZF_EOF);
            std::fs::write(format!("{}.{ext}", path.display()), zi).unwrap();
            let path = path.to_str().unwrap();
            let cases: [(&[&str], Option<u64>); 7] = [
                (&["1:400000-450000"], Some(20_000)),
                (&["2:400000-450000"], Some(20_000)),
                (&["X:10000-12000"], Some(1_000)),
                (&["X:990000-"], Some(5_000)),
                (
                    &["2:300000-310000", "1:700000-800000", "X:20000-30000"],
                    Some(0),
                ),
                (&["2"], Some(20_000)),
                (&["1:400000-450000", "3"], None),
            ];
            for (regions, flank_bp) in cases {
                for threads in [1, 4] {
                    let filter = VcfFilter {
                        regions: regions.iter().map(|r| r.parse().unwrap()).collect(),
                        flank_bp,
                        ..VcfFilter::maf(0.05)
                    };
                    let seek = read_vcf(path, &filter, threads).unwrap();
                    let plain = VcfFilter {
                        index: false,
                        ..filter.clone()
                    };
                    let full = read_vcf(path, &plain, threads).unwrap();
                    let what = format!("{ext} {regions:?} {flank_bp:?} x{threads}");
                    assert!(matches!(seek.report.index, IndexUse::Used(_)), "{what}");
                    assert_eq!(full.report.index, IndexUse::None, "{what}");
                    assert_eq!(seek.panels.len(), full.panels.len(), "{what}");
                    for (a, b) in seek.panels.iter().zip(&full.panels) {
                        assert_eq!(a.chrom, b.chrom, "{what}");
                        assert_eq!(a.pos, b.pos, "{what}");
                        assert_eq!(a.n1, b.n1, "{what}");
                        assert_eq!(a.bits, b.bits, "{what}");
                        assert_eq!(a.score, b.score, "{what}");
                        assert_eq!(a.first_id, 0, "{what}");
                        // Fewer rows read, unless the chromosome is read whole.
                        let rows = |v: &Vcf| {
                            let c = v.report.chroms.iter().find(|c| c.chrom == a.chrom);
                            c.unwrap().rows
                        };
                        assert!(rows(&seek) <= rows(&full), "{what}");
                        // The window of the first offset tried starts at
                        // 376,832 (16 kb windows; the flank starts at 380,000).
                        retried |= regions == ["2:400000-450000"] && a.pos[0] < 376_832;
                    }
                    assert_eq!(seek.report.missing, full.report.missing, "{what}");
                    assert_eq!(seek.samples_in_file, 2);
                }
            }
        }
        // Chromosome 2's region: the kept site before the flank (370,000) is
        // before the rows the first offset gives.
        assert!(retried, "no case read again from further back");
        // An index older than the file, or one that cannot be read, is not used.
        let path = dir.join("tbi.vcf.gz");
        let index = format!("{}.tbi", path.display());
        let filter = VcfFilter {
            regions: vec!["1:400000-450000".parse().unwrap()],
            flank_bp: Some(1000),
            ..VcfFilter::maf(0.05)
        };
        std::fs::write(&index, b"not an index").unwrap();
        let v = read_vcf(path.to_str().unwrap(), &filter, 1).unwrap();
        assert!(matches!(v.report.index, IndexUse::Unreadable(..)));
        assert!(v.panels[0].first_id > 0);
        let old = std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(86_400);
        let f = std::fs::File::options().write(true).open(&index).unwrap();
        f.set_modified(old).unwrap();
        let v = read_vcf(path.to_str().unwrap(), &filter, 1).unwrap();
        assert!(matches!(v.report.index, IndexUse::Stale(_)));
        std::fs::remove_file(&index).unwrap();
        let v = read_vcf(path.to_str().unwrap(), &filter, 1).unwrap();
        assert!(matches!(v.report.index, IndexUse::Missing(_)));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    fn pops(pop: &[&str], ref_pop: &[&str]) -> VcfFilter {
        VcfFilter {
            populations: Some(Populations {
                pop: pop.iter().map(|s| s.to_string()).collect(),
                ref_pop: ref_pop.iter().map(|s| s.to_string()).collect(),
            }),
            ..VcfFilter::maf(0.0)
        }
    }

    #[test]
    fn populations_read_the_listed_samples_in_order() {
        // Samples a, b, c; read c then a, as two populations.
        let vcf = "##fileformat=VCFv4.2\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n\
            1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t1|1\t0|1\n\
            1\t200\t.\tA\tC\t.\tPASS\t.\tGT:DP\t0|1:5\t0|0:3\t1|1:9\n\
            1\t300\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t./.\t0|1\n\
            1\t400\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\t.|1\n";
        let v = parse_vcf(vcf.as_bytes(), &pops(&["c"], &["a"])).unwrap();
        assert_eq!(v.samples_in_file, 3);
        let p = &v.panels[0];
        assert_eq!((p.m, p.split), (4, Some(2)));
        // Row 300: b's missing genotype does not matter, as b is not read;
        // row 400: c's does.
        assert_eq!(p.pos, [100, 200, 300]);
        let haps = |s| (0..4).map(|h| p.allele(s, h)).collect::<Vec<_>>();
        assert_eq!(haps(0), [0, 1, 1, 0]); // the fast path
        assert_eq!(haps(1), [1, 1, 0, 1]); // field by field (GT:DP)
        assert_eq!(haps(2), [0, 1, 1, 0]);
        assert_eq!(p.n1, [2, 3, 2]);
        assert_eq!(v.report.chroms[0].bad.iter().sum::<u64>(), 1);
    }

    #[test]
    fn populations_name_what_is_wrong() {
        let vcf =
            format!("##fileformat=VCFv4.2\n{HEADER}1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n");
        let err = |f: VcfFilter| parse_vcf(vcf.as_bytes(), &f).err().unwrap().to_string();
        assert!(
            err(pops(&["a", "x", "y"], &[]))
                .contains("2 samples of --pop are not in the VCF's header (first: x)")
        );
        assert!(err(pops(&["a"], &["z"])).contains("1 sample of --ref-pop is not"));
        assert!(err(pops(&["a", "b"], &["a"])).contains("sample a is listed twice"));
        assert!(err(pops(&[], &["a"])).contains("--pop lists no samples"));
        // A row with a field too few is still caught, read samples or not.
        let short = format!("##fileformat=VCFv4.2\n{HEADER}1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\n");
        let v = parse_vcf(short.as_bytes(), &pops(&["a"], &[])).unwrap();
        assert_eq!(v.panels[0].nsites(), 0);
    }

    #[test]
    fn vcf_parsing_and_maf_filter() {
        let vcf = "##fileformat=VCFv4.2\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
            1\t1500000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t1600000\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t0|0\n\
            1\t1700000\t.\tA\tC\t.\tPASS\t.\tGT\t1|1\n\
            1\t1800000\t.\tA\tC\t.\tPASS\t.\tGT\t1|1\t1|0\n";
        let p = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05))
            .unwrap()
            .panels
            .remove(0);
        // Monomorphic site dropped by MAF, short row dropped as malformed.
        assert_eq!(p.m, 4);
        assert_eq!(p.pos, vec![1_500_000, 1_800_000]);
        assert_eq!(p.coord, vec![1.5, 1.8]);
        assert_eq!(p.n1, vec![2, 3]);
        assert_eq!(
            (0..4).map(|h| p.allele(0, h)).collect::<Vec<_>>(),
            [1, 0, 0, 1]
        );
        assert_eq!(
            (0..4).map(|h| p.allele(1, h)).collect::<Vec<_>>(),
            [1, 1, 1, 0]
        );
        // A stricter threshold drops the 3-of-4 site too.
        assert_eq!(
            parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.3))
                .unwrap()
                .panels[0]
                .nsites(),
            1
        );
    }

    #[test]
    fn parallel_parse_equals_serial_parse() {
        let vcf = format!(
            "##fileformat=VCFv4.2\n{HEADER}\
             1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
             1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
             1\t2000\t.\tA\tAT\t.\tPASS\t.\tGT\t0|1\t0|1\n\
             1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|1\n\
             1\t4000\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t0|0\n\
             1\t5000\t.\tA\tC\t.\tPASS\t.\tGT\t1|1\t1|0\n\
             Z\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\t1|1\n\
             Z\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|0\n\
             Z\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|0\n\
             Z\t3001\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t1|1\n"
        );
        type Key = Vec<(String, Vec<u64>, Vec<f64>, Vec<u32>, Vec<u64>)>;
        let key = |ps: &[Panel]| -> Key {
            ps.iter()
                .map(|p| {
                    let (pos, coord) = (p.pos.clone(), p.coord.clone());
                    (p.chrom.clone(), pos, coord, p.n1.clone(), p.bits.clone())
                })
                .collect()
        };
        let serial = key(&parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05))
            .unwrap()
            .panels);
        assert_eq!(serial.len(), 2);
        // Blocks smaller than a line split rows at every possible place.
        for (threads, block) in [(2, 1), (3, 7), (4, 64), (8, 1 << 20)] {
            let par = parse_vcf_parallel(vcf.as_bytes(), &VcfFilter::maf(0.05), threads, block)
                .unwrap()
                .panels;
            assert_eq!(key(&par), serial, "threads {threads}, block {block}");
        }
        let bad = rows_vcf(&[("1", 1000), ("2", 1000), ("1", 2000)]);
        let err = parse_vcf_parallel(bad.as_bytes(), &VcfFilter::maf(0.05), 4, 16).err();
        assert_eq!(err.map(|e| e.kind()), Some(std::io::ErrorKind::InvalidData));
    }

    /// Rows the workers settle come out as the merger settles them: panels
    /// and every count, on one thread and in blocks cut everywhere, with
    /// duplicates, bad genotypes, missing and mismatched AA, flips, several
    /// chromosomes and every site rule.
    #[test]
    fn presettled_rows_merge_as_the_merger_would() {
        // 70 haplotypes: two words, the last one partial, rows moved; 2,200:
        // 35 words, rows left in place (`MOVE_WORDS`).
        for (n, per_chrom) in [(35, 1500), (1100, 150)] {
            presettled_rows_merge_at(n, per_chrom);
        }
    }

    fn presettled_rows_merge_at(n: usize, per_chrom: usize) {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut rnd = |k: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % k
        };
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
        );
        for s in 0..n {
            vcf += &format!("\ts{s}");
        }
        vcf.push('\n');
        for chrom in ["1", "2", "Z"] {
            let mut pos = 100;
            for _ in 0..per_chrom {
                // One row in 12 repeats the position, a run of them sometimes.
                if rnd(12) != 0 {
                    pos += 1 + rnd(50);
                }
                let aa = ["AA=A", "AA=C", ".", "AA=G", "AA=a"]
                    [[0, 0, 0, 1, 1, 2, 3, 4][rnd(8) as usize]];
                vcf += &format!("{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t{aa}\tGT");
                // Allele 1 at 0-50% (many rows below the MAF, some monomorphic).
                let freq = [0, 1, 2, 5, 10, 30, 50][rnd(7) as usize];
                let bad = rnd(40) == 0;
                for s in 0..n {
                    let a = |r: u64| (r < freq) as u8;
                    let (g0, g1) = (a(rnd(100)), a(rnd(100)));
                    if bad && s == 3 {
                        vcf += "\t2|0";
                    } else {
                        vcf += &format!("\t{g0}|{g1}");
                    }
                }
                vcf.push('\n');
            }
        }
        type Key = (
            Vec<(
                String,
                Vec<u64>,
                Vec<f64>,
                Vec<u32>,
                Vec<u64>,
                usize,
                std::ops::Range<usize>,
            )>,
            String,
        );
        let key = |v: Vcf| -> Key {
            let ps = v.panels.iter().map(|p| {
                let (pos, coord) = (p.pos.clone(), p.coord.clone());
                (
                    p.chrom.clone(),
                    pos,
                    coord,
                    p.n1.clone(),
                    p.bits.clone(),
                    p.first_id,
                    p.score.clone(),
                )
            });
            (ps.collect(), format!("{:?}", v.report))
        };
        let parse = |f: &VcfFilter, threads: usize, block: usize, settle: bool| {
            crate::input::filter::NO_PRESETTLE.set(!settle);
            let v = parse_vcf_parallel(vcf.as_bytes(), f, threads, block).unwrap();
            crate::input::filter::NO_PRESETTLE.set(false);
            key(v)
        };
        let filters = [
            VcfFilter::maf(0.05),
            VcfFilter::maf(0.2),
            VcfFilter::maf(0.0),
            VcfFilter {
                sites: Sites::Polymorphic,
                ..VcfFilter::maf(0.0)
            },
            VcfFilter {
                ancestral: true,
                ..VcfFilter::maf(0.05)
            },
        ];
        let mut settled = 0;
        for f in &filters {
            let want = parse(f, 1, PARSE_BLOCK, false);
            assert!(want.0.iter().map(|p| p.1.len()).sum::<usize>() > per_chrom / 2);
            for (threads, block) in [
                (1, PARSE_BLOCK),
                (1, 300),
                (2, 1),
                (3, 97),
                (4, 1000),
                (5, 1 << 14),
            ] {
                assert_eq!(
                    parse(f, threads, block, true),
                    want,
                    "{f:?} threads {threads} block {block}"
                );
            }
            let spec = RowSpec {
                samples: &(0..n).map(|s| format!("s{s}")).collect::<Vec<_>>(),
                select: None,
                wanted: &[],
                ancestral: f.ancestral,
                unphased: false,
                presettle: Some(crate::panel::min_minor(2 * n, 0.05)),
            };
            settled += parse_rows(vcf.as_bytes(), &spec).unwrap().settled.len();
        }
        // The rows were settled by the workers, not only by the merger.
        assert!(settled > per_chrom / 15, "{settled}");
    }

    #[test]
    fn bgzf_batches_parse_as_text_does() {
        // ParallelText hands its decompressed batches to the parsers without
        // a copy; rows split between batches must come out whole. ~3 MB of
        // text, several batches of 16 blocks.
        let rows: Vec<(&str, u32)> = (1..=60_000).map(|k| ("1", k * 10)).collect();
        let vcf = rows_vcf(&rows);
        let mut z = crate::output::bgzf(vcf.as_bytes());
        z.extend_from_slice(&crate::output::BGZF_EOF);
        let path =
            std::env::temp_dir().join(format!("houki-vcf-bgzf-{}.vcf.gz", std::process::id()));
        std::fs::write(&path, z).unwrap();
        let want = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05))
            .unwrap()
            .panels;
        for threads in [2, 4, 9] {
            let got = read_vcf(path.to_str().unwrap(), &VcfFilter::maf(0.05), threads)
                .unwrap()
                .panels;
            assert_eq!(got.len(), 1);
            assert_eq!(got[0].pos, want[0].pos, "{threads} threads");
            assert_eq!(got[0].bits, want[0].bits, "{threads} threads");
        }
        std::fs::remove_file(path).unwrap();
    }

    /// BGZF whose batches stay as small as asked (`set_text_batch` ignored),
    /// so that rows span several batches.
    struct SmallBatches(crate::textio::ParallelText);
    impl std::io::Read for SmallBatches {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            self.0.read(buf)
        }
    }
    impl BufRead for SmallBatches {
        fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
            self.0.fill_buf()
        }
        fn consume(&mut self, n: usize) {
            self.0.consume(n)
        }
    }
    impl TextIn for SmallBatches {
        fn take_batches(&mut self) -> Option<Batches> {
            self.0.take_batches()
        }
    }

    #[test]
    fn batches_split_rows_anywhere() {
        // Rows narrower than a block, about one, and three blocks wide, in
        // batches of one block: lines inside a batch, split between two, and
        // spanning batches with no line end; genotypes random, so that a
        // misplaced piece changes the bits.
        let mut seed = 11u64;
        let mut bit = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) & 1
        };
        for samples in [5, 3000, 16_000, 40_000] {
            let mut vcf = String::from(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
            );
            for k in 0..samples {
                vcf += &format!("\ts{k}");
            }
            vcf.push('\n');
            for r in 1..=40 {
                vcf += &format!("1\t{}\t.\tA\tT\t.\tPASS\t.\tGT", r * 100);
                for _ in 0..samples {
                    vcf += &format!("\t{}|{}", bit(), bit());
                }
                vcf.push('\n');
            }
            let mut z = crate::output::bgzf(vcf.as_bytes());
            z.extend_from_slice(&crate::output::BGZF_EOF);
            let want = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.0))
                .unwrap()
                .panels;
            // The same text as a plain file, read in ranges by the workers.
            let plain = std::env::temp_dir()
                .join(format!("houki-plain-{}-{samples}.vcf", std::process::id()));
            std::fs::write(&plain, vcf.as_bytes()).unwrap();
            for threads in [2, 5] {
                // Tiny ranges split every field; on wide rows, ranges of
                // a few rows or less (a row of 40k samples is 160 kB).
                let sizes: &[usize] = if samples <= 3000 {
                    &[1, 7, 4096]
                } else {
                    &[4093, 65_537, 1 << 20]
                };
                for &bytes in sizes {
                    let file = std::fs::File::open(&plain).unwrap();
                    let fh = SmallBatches(
                        crate::textio::ParallelText::plain_with_batch(file, threads, bytes)
                            .unwrap(),
                    );
                    let got = parse_text(fh, &VcfFilter::maf(0.0), threads, PARSE_BLOCK, None)
                        .unwrap()
                        .panels;
                    let what = format!("plain, {samples} samples, {threads} threads, {bytes} B");
                    assert_eq!(got.len(), 1, "{what}");
                    assert_eq!(got[0].pos, want[0].pos, "{what}");
                    assert_eq!(got[0].bits, want[0].bits, "{what}");
                }
            }
            std::fs::remove_file(&plain).unwrap();
            for threads in [2, 5] {
                let fh = SmallBatches(crate::textio::ParallelText::with_batch(
                    std::io::Cursor::new(z.clone()),
                    threads,
                    1,
                ));
                let got = parse_text(fh, &VcfFilter::maf(0.0), threads, PARSE_BLOCK, None)
                    .unwrap()
                    .panels;
                assert_eq!(got.len(), 1, "{samples} samples");
                assert_eq!(
                    got[0].pos, want[0].pos,
                    "{samples} samples, {threads} threads"
                );
                assert_eq!(
                    got[0].bits, want[0].bits,
                    "{samples} samples, {threads} threads"
                );
            }
        }
    }

    #[test]
    fn fast_path_equals_field_by_field() {
        // Sample counts around the 32-sample (64-bit) word boundaries.
        let mut seed = 7u64;
        for n in [1usize, 2, 31, 32, 33, 63, 64, 65, 100] {
            let samples: Vec<String> = (0..n).map(|i| format!("s{i}")).collect();
            let fields: Vec<String> = (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    format!("{}|{}", seed >> 62 & 1, seed >> 63)
                })
                .collect();
            let gts = fields.join("\t");
            let words = (2 * n).div_ceil(64);
            let (mut fast, mut slow) = (vec![0; words], vec![0; words]);
            let ones = clean_genotypes(gts.as_bytes(), n, &mut fast);
            let (slow_ones, issue) =
                genotype_fields(Some(gts.as_bytes()), &samples, None, &mut slow);
            assert_eq!((ones, &fast), (Some(slow_ones), &slow), "n {n}");
            assert!(issue.is_none());
            // One bad field, or one too many or too few, leaves the fast path.
            let bad = gts.replacen('|', "/", 1);
            assert_eq!(clean_genotypes(bad.as_bytes(), n, &mut fast), None);
            let more = format!("{gts}\t0|1");
            assert_eq!(clean_genotypes(more.as_bytes(), n, &mut fast), None);
            let mut wider = vec![0; (2 * n + 2).div_ceil(64)];
            assert!(clean_genotypes(more.as_bytes(), n + 1, &mut wider).is_some());
        }
    }

    #[test]
    fn an_early_error_stops_the_parallel_parse() {
        // Many more blocks than the channels hold, and an error in the
        // first: the reader and parsers must stop instead of blocking on full
        // channels (this hung before).
        let mut vcf = format!("{HEADER}1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0/1\n");
        for i in 2..20_000 {
            vcf += &format!("1\t{i}\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n");
        }
        let strict = VcfFilter {
            strict: true,
            ..VcfFilter::maf(0.05)
        };
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let r = parse_vcf_parallel(vcf.as_bytes(), &strict, 4, 64);
            tx.send(r.err().map(|e| e.kind())).unwrap();
        });
        let got = rx.recv_timeout(std::time::Duration::from_secs(20));
        assert_eq!(got, Ok(Some(std::io::ErrorKind::InvalidData)));
    }

    #[test]
    fn an_unreadable_row_counts_only_if_reading_reaches_it() {
        // Found by fuzzing: a POS that is not a number failed its whole
        // block, so whether a bad row after the last region was an error
        // depended on where the blocks were cut.
        let row = |c: &str, p: &str| format!("{c}\t{p}\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n");
        let good: String = (1..=30).map(|i| row("1", &(10 * i).to_string())).collect();
        let after = format!("{HEADER}{good}{}{}", row("2", "5"), row("2", "x7"));
        let inside = format!("{HEADER}{}{}{good}", row("1", "5"), row("1", "x7"));
        let region = VcfFilter {
            regions: vec!["1".parse().unwrap()],
            ..VcfFilter::maf(0.0)
        };
        for (threads, block) in [(1, PARSE_BLOCK), (1, 64), (3, 64), (3, 4096)] {
            let read =
                |text: &str, f: &VcfFilter| parse_vcf_parallel(text.as_bytes(), f, threads, block);
            let v = read(&after, &region).expect("the bad row is after the region");
            assert_eq!(
                v.panels[0].pos.len(),
                30,
                "{threads} threads, block {block}"
            );
            for (text, f) in [(&after, &VcfFilter::maf(0.0)), (&inside, &region)] {
                let e = read(text, f).err().expect("the bad row is read");
                assert!(e.to_string().contains("POS \"x7\""), "{e}");
            }
        }
    }
}
