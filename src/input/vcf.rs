//! Reading a VCF: the filters of a read, the entry points (whole file, or
//! regions through an index), the header and the samples chosen, and the
//! parsing of rows into `Rows`, on several threads.

use super::ancestral::{Polarity, polarity};
use super::blocks::{BlockParser, Route};
use super::filter::{Merger, Mergers};
use super::index::Index;
use super::pipeline::{self, Source, merge_rows, next_block};
use super::region::Region;
use super::report::{FilterReport, IndexUse, Issue, classify};
use crate::panel::Panel;
use crate::textio::{BlockText, Copying, TextIn, find_newline, open_input_threads, up_to_newline};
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
    /// What a message calls the list `pop`, where it did not come from
    /// --pop: "population CEU of --pops".
    pub named: Option<String>,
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
/// on `threads` threads, at most one per physical core
/// (`cores::load_threads`): BGZF is cut into batches of blocks and a plain
/// file into byte ranges, and each of the workers inflates or reads a batch
/// and parses its rows (`pipeline::parse`). `-` reads standard input.
///
/// With `filter.regions` and an index beside a bgzip-compressed file
/// (`Index::beside`), reading starts at each region instead of at the file's
/// first row (`read_indexed`); `FilterReport::index` says which happened.
pub fn read_vcf(path: &str, filter: &VcfFilter, threads: usize) -> std::io::Result<Vcf> {
    read_vcf_many(path, std::slice::from_ref(filter), threads).map(only)
}

/// One parse of the file for several filters: for each, the `Vcf` that
/// `read_vcf` with that filter returns. The filters may differ in
/// `populations`, `sites` and `flank_bp` only (`agree`).
///
/// Through an index, one read per region serves every filter, so it starts
/// where the filter that needs the earliest rows needs it to. Each `Vcf`'s
/// panels are still those of its filter alone, but its report counts the rows
/// this read gave it, which may be more (and `FilterReport::first` may name
/// one of those; under `strict`, one of them may be the error).
pub fn read_vcf_many(
    path: &str,
    filters: &[VcfFilter],
    threads: usize,
) -> std::io::Result<Vec<Vcf>> {
    agree(filters)?;
    if filters.is_empty() {
        return Ok(Vec::new());
    }
    let threads = crate::cores::load_threads(threads);
    let mut index = IndexUse::None;
    // The filters agree on `index` and `regions`.
    let first = &filters[0];
    if first.index && !first.regions.is_empty() && path != "-" && crate::textio::file_is_bgzf(path)
    {
        index = match Index::beside(path) {
            None => IndexUse::Missing(path.to_string()),
            Some(file) if older(&file, path) => IndexUse::Stale(file),
            Some(file) => match Index::read(&file) {
                Ok(idx) => {
                    let mut all = read_indexed(path, filters, threads, &idx)?;
                    for v in &mut all {
                        v.report.index = IndexUse::Used(file.clone());
                    }
                    return Ok(all);
                }
                Err(e) => IndexUse::Unreadable(file, e.to_string()),
            },
        };
    }
    let mut all = parse_text_many(
        open_input_threads(path, threads)?,
        filters,
        threads,
        PARSE_BLOCK,
        None,
    )?;
    for v in &mut all {
        v.report.index = index.clone();
    }
    Ok(all)
}

/// The one result of a parse for one filter.
fn only(mut all: Vec<Vcf>) -> Vcf {
    all.pop().expect("one Vcf per filter")
}

/// One parse serves several filters only if they read the same rows the same
/// way: the same `strict`, `regions`, `ancestral`, `unphased` and `index`.
fn agree(filters: &[VcfFilter]) -> std::io::Result<()> {
    // Every field is named, so that a new one has to be put on one side:
    // read the same way by all, or a filter's own.
    fn shared(filter: &VcfFilter) -> (bool, &[Region], bool, bool, bool) {
        let VcfFilter {
            sites: _,
            strict,
            regions,
            flank_bp: _,
            ancestral,
            populations: _,
            unphased,
            index,
        } = filter;
        (*strict, regions, *ancestral, *unphased, *index)
    }
    if filters.windows(2).all(|w| shared(&w[0]) == shared(&w[1])) {
        return Ok(());
    }
    Err(std::io::Error::new(
        std::io::ErrorKind::InvalidInput,
        "the filters of one parse differ in more than populations, sites and flank",
    ))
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

/// `read_vcf_many` through an index: one read per region, in file order, each
/// starting at the index's offset for the earliest flank of the region among
/// the filters (or at the chromosome's first row, where one of them reads the
/// whole chromosome) and ending as a read from the file's start does. If the
/// rows read hold no kept site before some filter's flank, the region is read
/// again from further back, for every filter. The panels equal those of a
/// read from the file's start except for `Panel::first_id`, which is 0: the
/// number of kept sites before the flank is not known without reading them.
/// The report counts the rows read. A selected chromosome the index does not
/// have is `FilterReport::missing`, as when the file does not have it.
fn read_indexed(
    path: &str,
    filters: &[VcfFilter],
    threads: usize,
    idx: &Index,
) -> std::io::Result<Vec<Vcf>> {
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
    // The header alone: the samples, and reports to add each read to.
    let mut all = parse_text_many(&head[..], filters, 1, PARSE_BLOCK, None)?;
    let mut regions: Vec<(usize, u64, &Region)> = filters[0]
        .regions
        .iter()
        .filter_map(|r| {
            let tid = idx.tid(&r.chrom)?;
            Some((tid, idx.start(tid)?, r))
        })
        .collect();
    regions.sort_by_key(|r| r.0);
    for (tid, start, region) in regions {
        let these: Vec<VcfFilter> = filters
            .iter()
            .map(|f| VcfFilter {
                regions: vec![region.clone()],
                ..f.clone()
            })
            .collect();
        let lo = filters
            .iter()
            .map(|f| match f.flank_bp {
                Some(f) if !region.is_whole() => region.start.saturating_sub(f),
                _ => 0,
            })
            .min()
            .unwrap_or(0);
        let (mut ask, mut back) = (lo, SEEK_BACK);
        let read = loop {
            let at = idx.before(tid, ask.max(1)).map_or(start, |v| v.max(start));
            let at = if ask <= 1 { start } else { at };
            let fh = crate::textio::open_at(path, at, head.clone(), threads)?;
            let read = parse_text_many(fh, &these, threads, PARSE_BLOCK, Some(at != start))?;
            if !read.iter().any(|v| v.report.short_seek) || at == start {
                break read;
            }
            ask = ask.saturating_sub(back);
            back *= 2;
        };
        for (all, v) in all.iter_mut().zip(read) {
            all.panels.extend(v.panels);
            all.report.chroms.extend(v.report.chroms);
            for first in v.report.first {
                if !all.report.first.iter().any(|(i, _)| *i == first.0) {
                    all.report.first.push(first);
                }
            }
            all.report.stopped_at = v.report.stopped_at.or(all.report.stopped_at.take());
            all.report.missing.retain(|c| *c != region.chrom);
            all.report.missing.extend(v.report.missing);
        }
    }
    for v in &mut all {
        v.report.in_file = idx.names().to_vec();
    }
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

/// `parse_vcf_parallel` for several filters in one parse, as `read_vcf_many`.
pub fn parse_vcf_many<R: BufRead + Send>(
    fh: R,
    filters: &[VcfFilter],
    threads: usize,
    block: usize,
) -> std::io::Result<Vec<Vcf>> {
    parse_text_many(Copying(fh), filters, threads, block, None)
}

/// `parse_text_many` for one filter.
fn parse_text<R: TextIn>(
    fh: R,
    filter: &VcfFilter,
    threads: usize,
    block: usize,
    seek: Option<bool>,
) -> std::io::Result<Vcf> {
    let filters = std::slice::from_ref(filter);
    parse_text_many(fh, filters, threads, block, seek).map(only)
}

/// `parse_vcf_many` over input that can hand over its text without a
/// copy (`TextIn`): BGZF read in parallel gives its decompressed batches.
/// On one thread, the rows are parsed and merged some at a time, of BGZF as
/// its blocks are inflated (`BlockParser::parse_all`); on more, by
/// `pipeline::parse`, from batches if the input has them
/// (`TextIn::take_batches`) or else from pieces of the stream.
///
/// `seek`: the rows start at an index's offset, within a chromosome (true)
/// or at its first row (`Merger::seek`).
pub(super) fn parse_text_many<R: TextIn>(
    fh: R,
    filters: &[VcfFilter],
    threads: usize,
    block: usize,
    seek: Option<bool>,
) -> std::io::Result<Vec<Vcf>> {
    parse_routed(fh, filters, threads, block, seek, Route::Measured)
}

/// `parse_vcf_many` over BGZF, on one thread, with its blocks inflated as
/// `route` says; for the fuzz target `blocks`.
#[doc(hidden)]
pub fn parse_bgzf(
    z: &[u8],
    filters: &[VcfFilter],
    block: usize,
    route: Route,
) -> std::io::Result<Vec<Vcf>> {
    parse_routed(BlockText::new(z), filters, 1, block, None, route)
}

/// `parse_text_many`, with BGZF blocks inflated as `route` says.
pub(super) fn parse_routed<R: TextIn>(
    mut fh: R,
    filters: &[VcfFilter],
    threads: usize,
    block: usize,
    seek: Option<bool>,
    route: Route,
) -> std::io::Result<Vec<Vcf>> {
    agree(filters)?;
    let Some(first) = filters.first() else {
        return Ok(Vec::new());
    };
    let Some(header) = read_header(&mut fh)? else {
        // An empty input has no sites; the run says so.
        let none = |f| Merger::new(0, None, f).into_vcf(0);
        return Ok(filters.iter().map(none).collect());
    };
    let samples = &header.samples[..];
    if samples.is_empty() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "the VCF has no genotype columns (a sites-only file?), so there is nothing to scan",
        ));
    }
    // A row is about four bytes per sample ("0|1\t"), so at 500k samples it is
    // ~2 MB. Have the reader batch several rows at a time: a piece with no line
    // end in it has to be copied whole to assemble the row, on one thread, and
    // at 1M haplotypes that cost 2.3x in load time and made 22 threads slower
    // than 8. Small panels keep the default,
    // since `set_row_len` only ever raises it.
    let row_bytes = 4 * samples.len() + 64;
    fh.set_row_len(row_bytes);
    // The same trap on input the reader cannot batch (plain text, or gzip that
    // cannot be split): grow the piece size, but only if the caller took the
    // default, since the tests pass small sizes on purpose to split rows.
    let block = if block == PARSE_BLOCK {
        block.max(2 * row_bytes)
    } else {
        block
    };
    let selects = filters
        .iter()
        .map(|f| {
            let pops = f.populations.as_ref();
            pops.map(|p| Selection::new(samples, p)).transpose()
        })
        .collect::<std::io::Result<Vec<_>>>()?;
    let wanted: Vec<String> = first.regions.iter().map(|r| r.chrom.clone()).collect();
    let mut mergers = Vec::with_capacity(filters.len());
    let mut targets = Vec::with_capacity(filters.len());
    for (filter, select) in filters.iter().zip(&selects) {
        let m = 2 * select.as_ref().map_or(samples.len(), |s| s.cols.len());
        let split = filter.populations.as_ref().map(|p| 2 * p.pop.len());
        let mut merge = Merger::new(m, split, filter);
        merge.aa_declared(header.aa_declared);
        if let Some(within) = seek {
            merge.seek(within);
        }
        targets.push(Target {
            select: select.as_ref(),
            m,
            presettle: merge.presettle(),
        });
        mergers.push(merge);
    }
    let mut merge = Mergers::new(mergers);
    let spec = &RowSpec {
        route,
        ..RowSpec::new(samples, targets, &wanted, first.ancestral, first.unphased)
    };
    if threads <= 1 {
        if !BlockParser::new().parse_all(&mut fh, block, spec, &mut merge)? {
            let mut text = Vec::new();
            while next_block(&mut fh, block, &mut text)?
                && merge_rows(&mut merge, parse_rows(&text, spec)?)?
            {}
        }
    } else {
        let source = match fh.take_batches() {
            Some(batches) => Source::Batches(batches),
            None => Source::Stream(fh, block),
        };
        pipeline::parse(source, threads, spec, &mut merge)?;
    }
    let each = merge.each.into_iter();
    Ok(each.map(|m| m.into_vcf(samples.len())).collect())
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
    /// `cols` as runs of consecutive columns, for `gather`.
    runs: Vec<Run>,
}

/// Samples read one after another from columns side by side: the samples
/// `place..place + len` are the columns `col..col + len`.
struct Run {
    col: usize,
    place: usize,
    len: usize,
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
        let pop = pops.named.as_deref().unwrap_or("--pop");
        for (list, flag) in [(&pops.pop, pop), (&pops.ref_pop, "--ref-pop")] {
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
            return Err(bad(format!("{pop} lists no samples")));
        }
        let mut runs: Vec<Run> = Vec::new();
        for (place, &col) in cols.iter().enumerate() {
            match runs.last_mut() {
                Some(r) if r.col + r.len == col => r.len += 1,
                _ => runs.push(Run { col, place, len: 1 }),
            }
        }
        Ok(Selection { cols, of_col, runs })
    }
}

/// Data rows of one block, parsed for one target but not yet filtered.
#[derive(Default)]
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
    /// The sets of samples to parse each row for.
    targets: Vec<Target<'a>>,
    /// Chromosomes to read; empty reads all.
    wanted: &'a [String],
    /// Polarise by INFO/AA.
    ancestral: bool,
    /// Accept `/` as a separator.
    unphased: bool,
    /// Some target reads a selection.
    selected: bool,
    /// Who reads each column, for `genotype_fields_once`; empty with one
    /// target.
    readers: Readers,
    /// How BGZF blocks are inflated.
    pub(super) route: Route,
}

impl<'a> RowSpec<'a> {
    fn new(
        samples: &'a [String],
        targets: Vec<Target<'a>>,
        wanted: &'a [String],
        ancestral: bool,
        unphased: bool,
    ) -> RowSpec<'a> {
        let selected = targets.iter().any(|t| t.select.is_some());
        let readers = Readers::new(samples.len(), &targets);
        RowSpec {
            samples,
            targets,
            wanted,
            ancestral,
            unphased,
            selected,
            readers,
            route: Route::Measured,
        }
    }
}

#[cfg(test)]
impl<'a> RowSpec<'a> {
    /// Every row and sample, for one target; every row left to the merger.
    pub(super) fn every_sample(samples: &'a [String]) -> RowSpec<'a> {
        let target = Target {
            select: None,
            m: 2 * samples.len(),
            presettle: None,
        };
        RowSpec::new(samples, vec![target], &[], false, false)
    }
}

/// For each column of the file, the targets that read it, each with the
/// sample's place among those it reads.
#[derive(Default)]
struct Readers {
    /// Column `c`'s readers are `all[start[c]..start[c + 1]]`.
    start: Vec<usize>,
    /// (target, place), in target order within a column.
    all: Vec<(u32, u32)>,
}

impl Readers {
    fn new(columns: usize, targets: &[Target]) -> Readers {
        let mut readers = Readers::default();
        if targets.len() < 2 {
            return readers;
        }
        for c in 0..columns {
            readers.start.push(readers.all.len());
            for (t, target) in targets.iter().enumerate() {
                let place = match target.select {
                    None => Some(c as u32),
                    Some(sel) => sel.of_col[c],
                };
                readers.all.extend(place.map(|k| (t as u32, k)));
            }
        }
        readers.start.push(readers.all.len());
        readers
    }

    fn of(&self, c: usize) -> &[(u32, u32)] {
        &self.all[self.start[c]..self.start[c + 1]]
    }
}

/// What `genotype_fields_once` has found of a row for one target.
#[derive(Default)]
struct Found {
    /// The target is one the walk is for.
    wanted: bool,
    /// Where the row's words start in the target's `Rows::bits`.
    row: usize,
    ones: u32,
    issue: Option<(Issue, String)>,
}

/// What one target reads of a row.
struct Target<'a> {
    /// The samples read, when not all.
    select: Option<&'a Selection>,
    /// Haplotypes read.
    m: usize,
    /// Settle the interior rows here (`Settled`), keeping those with this
    /// many minor alleles or more; None leaves every row to the merger.
    /// Only where the merger takes such rows at once: no region, no seek
    /// within a chromosome.
    presettle: Option<u32>,
}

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

/// Parse the rows of `text`, giving one `Rows` per target of `spec`, each
/// with the same lines; rows on chromosomes not in `spec.wanted` (unless it
/// is empty) are skipped before their genotypes are read, leaving only their
/// chromosome's run. With `spec.ancestral`, a row whose INFO/AA is its ALT
/// has its alleles swapped, so that `1` is derived.
pub(super) fn parse_rows(text: &[u8], spec: &RowSpec) -> std::io::Result<Vec<Rows>> {
    let mut rows = RowParser::new(spec);
    for line in lines(text) {
        if !rows.line(line) {
            break;
        }
    }
    Ok(rows.finish())
}

/// Reads rows one after another into one `Rows` per target: whole lines
/// (`line`), or clean rows whose words the caller reads (`start`, then
/// `words` and `end_words`; `input/blocks.rs`).
pub(super) struct RowParser<'s> {
    spec: &'s RowSpec<'s>,
    out: Vec<Rows>,
    /// Whether the current chromosome is skipped.
    skip: bool,
    /// With a selection, the row's alleles, packed once for every target.
    packed: Packed,
    /// The targets whose row is not clean, and what a walk finds for them.
    pending: Vec<usize>,
    found: Vec<Found>,
}

/// What a row's fields before its genotypes say.
pub(super) enum Start {
    /// Its position and its polarity.
    Row(u64, Polarity),
    /// Its chromosome is not read.
    Skip,
    /// Its POS is not a number: no row after it is read (`Rows::error`).
    Unreadable,
}

impl<'s> RowParser<'s> {
    pub(super) fn new(spec: &'s RowSpec<'s>) -> RowParser<'s> {
        RowParser {
            spec,
            out: spec.targets.iter().map(|_| Rows::default()).collect(),
            skip: false,
            packed: Packed::default(),
            pending: Vec::new(),
            found: Vec::new(),
        }
    }

    /// The row's `fields` before its genotypes: CHROM POS ID REF ALT QUAL
    /// FILTER INFO FORMAT, empty where it has none.
    #[inline(always)]
    pub(super) fn start(&mut self, fields: &[&[u8]; 9]) -> Start {
        let &[chrom, pos, _, r, alt, _, _, info, _] = fields;
        let (out, wanted) = (&mut self.out, self.spec.wanted);
        if out[0]
            .chroms
            .last()
            .is_none_or(|(c, _)| c.as_bytes() != chrom)
        {
            let name = String::from_utf8_lossy(chrom);
            for rows in out.iter_mut() {
                rows.chroms.push((name.to_string(), rows.pos.len()));
            }
            self.skip = !wanted.is_empty() && !wanted.iter().any(|w| w.as_bytes() == chrom);
        }
        if self.skip {
            return Start::Skip;
        }
        let Some(p) = std::str::from_utf8(pos)
            .ok()
            .and_then(|s| s.parse::<u64>().ok())
        else {
            let error = format!(
                "row on {} has POS {:?}, not a position",
                String::from_utf8_lossy(chrom),
                String::from_utf8_lossy(pos)
            );
            for rows in out {
                rows.error = Some(error.clone());
            }
            return Start::Unreadable;
        };
        let pol = if self.spec.ancestral {
            polarity(r, alt, info)
        } else {
            Polarity::Unread
        };
        Start::Row(p, pol)
    }

    /// Read a line, without its line end; false if no more rows are read.
    #[inline(always)]
    pub(super) fn line(&mut self, line: &[u8]) -> bool {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'#' {
            return true;
        }
        let mut fields = [&line[..0]; 9];
        let gts = match leading_fields(line, &mut fields) {
            Leading::Whole(at) => Some(&line[at..]),
            _ => {
                let some = line.split(|&b| b == b'\t');
                fields.iter_mut().zip(some).for_each(|(f, t)| *f = t);
                None
            }
        };
        let (p, pol) = match self.start(&fields) {
            Start::Row(p, pol) => (p, pol),
            Start::Skip => return true,
            Start::Unreadable => return false,
        };
        let (spec, out) = (self.spec, &mut self.out);
        let samples = spec.samples;
        let (packed, pending, found) = (&mut self.packed, &mut self.pending, &mut self.found);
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
        // A selection reads its fields at fixed places: whether the row has
        // them there is checked, and every column read, once for all targets.
        let fixed = spec.selected && gts.is_some_and(|g| pack_row(g, samples.len(), packed));
        let row = fixed.then_some(&*packed);
        pending.clear();
        for (t, (rows, target)) in out.iter_mut().zip(&spec.targets).enumerate() {
            match rows.clean(target, samples.len(), spec.selected, row, gts) {
                Some(ones) => rows.add(target.m, p, pol, ones, None),
                None => pending.push(t),
            }
        }
        match pending[..] {
            [] => {}
            [t] => {
                let (rows, target) = (&mut out[t], &spec.targets[t]);
                let bits = rows.last_row(target.m);
                bits.fill(0);
                let (ones, issue) = genotype_fields(gts, samples, target.select, bits);
                rows.add(target.m, p, pol, ones, issue);
            }
            _ => {
                found.resize_with(spec.targets.len(), Found::default);
                found.iter_mut().for_each(|f| f.wanted = false);
                for &t in &*pending {
                    let m = spec.targets[t].m;
                    out[t].last_row(m).fill(0);
                    found[t] = Found {
                        wanted: true,
                        row: out[t].bits.len() - m.div_ceil(64),
                        ones: 0,
                        issue: None,
                    };
                }
                genotype_fields_once(gts, samples, &spec.readers, out, found);
                for &t in &*pending {
                    let (ones, issue) = (found[t].ones, found[t].issue.take());
                    out[t].add(spec.targets[t].m, p, pol, ones, issue);
                }
            }
        }
        true
    }

    /// Sample columns of a row.
    pub(super) fn samples(&self) -> usize {
        self.spec.samples.len()
    }

    pub(super) fn route(&self) -> Route {
        self.spec.route
    }

    /// Whether `start_words` can take a row for the targets: they read
    /// selections, or there is one.
    pub(super) fn takes_words(&self) -> bool {
        self.spec.selected || self.spec.targets.len() == 1
    }

    /// Make room for the words (`word_err`) of the row just started, every
    /// sample's, 32 to a word.
    pub(super) fn start_words(&mut self) {
        let words = self.samples().div_ceil(32);
        if self.spec.selected {
            self.packed.bad.clear();
            self.packed.words.resize(words, 0);
        } else {
            let bits = &mut self.out[0].bits;
            bits.resize(bits.len() + words, 0);
        }
    }

    /// The words of the row started by `start_words`.
    #[inline]
    pub(super) fn words(&mut self) -> &mut [u64] {
        if self.spec.selected {
            &mut self.packed.words
        } else {
            self.out[0].last_row(self.spec.targets[0].m)
        }
    }

    /// The row's words are filled in, `ones` 1s in them: add the row.
    #[inline]
    pub(super) fn end_words(&mut self, p: u64, pol: Polarity, ones: u32) {
        if !self.spec.selected {
            self.out[0].add(self.spec.targets[0].m, p, pol, ones, None);
            return;
        }
        let n = self.samples();
        for (rows, target) in self.out.iter_mut().zip(&self.spec.targets) {
            let ones = rows
                .clean(target, n, true, Some(&self.packed), None)
                .expect("no bad column");
            rows.add(target.m, p, pol, ones, None);
        }
    }

    /// Take back `start_words`: the row is not clean, or not whole.
    pub(super) fn drop_words(&mut self) {
        if !self.spec.selected {
            let rows = &mut self.out[0];
            let row = rows.bits.len() - self.spec.targets[0].m.div_ceil(64);
            rows.bits.truncate(row);
        }
    }

    /// The rows read, those settled that can be (`Target::presettle`).
    pub(super) fn finish(mut self) -> Vec<Rows> {
        self.settle();
        self.out
    }

    fn settle(&mut self) {
        for (rows, target) in self.out.iter_mut().zip(&self.spec.targets) {
            if let Some(min_minor) = target.presettle {
                rows.presettle(target.m, min_minor);
            }
        }
    }

    /// As `finish`, and go on reading. With `goes_on`, a row has been started
    /// (`start_words`) and not ended: it will be the first of those to come.
    pub(super) fn take(&mut self, goes_on: bool) -> Vec<Rows> {
        let mut next = Vec::with_capacity(self.out.len());
        for (rows, target) in self.out.iter_mut().zip(&self.spec.targets) {
            let mut new = Rows::default();
            if goes_on {
                if !self.spec.selected {
                    let row = rows.bits.len() - target.m.div_ceil(64);
                    new.bits.reserve(rows.bits.len());
                    new.bits.extend_from_slice(&rows.bits[row..]);
                    rows.bits.truncate(row);
                }
                if let Some((chrom, first)) = rows.chroms.last() {
                    new.chroms.push((chrom.clone(), 0));
                    if *first == rows.pos.len() {
                        rows.chroms.pop();
                    }
                }
            }
            next.push(new);
        }
        self.settle();
        std::mem::replace(&mut self.out, next)
    }
}

/// What `leading_fields` finds.
#[derive(Debug, PartialEq)]
pub(super) enum Leading {
    /// All nine, and where the genotypes start.
    Whole(usize),
    /// The row ends before the ninth tab.
    RowEnds,
    /// The text does.
    TextEnds,
}

/// The nine tab-separated fields before a row's genotypes, at the front of
/// `text`.
#[inline]
pub(super) fn leading_fields<'t>(text: &'t [u8], fields: &mut [&'t [u8]; 9]) -> Leading {
    let (mut k, mut start) = (0, 0);
    // The byte `b` at `i`, if that settles it.
    let mut take = |i: usize, b: u8| {
        if b == b'\n' {
            return Some(Leading::RowEnds);
        }
        if b == b'\t' {
            fields[k] = &text[start..i];
            start = i + 1;
            k += 1;
        }
        (k == 9).then_some(Leading::Whole(start))
    };
    // INFO is long: most chunks have neither a tab nor a line end.
    let (chunks, rest) = text.as_chunks::<32>();
    for (c, chunk) in chunks.iter().enumerate() {
        if !chunk.iter().fold(false, |any, &b| any | (b <= b'\n')) {
            continue;
        }
        for (w, word) in chunk.as_chunks::<8>().0.iter().enumerate() {
            let mut m = up_to_newline(u64::from_le_bytes(*word));
            while m != 0 {
                let i = 32 * c + 8 * w + m.trailing_zeros() as usize / 8;
                m &= m - 1;
                if let Some(found) = take(i, text[i]) {
                    return found;
                }
            }
        }
    }
    let at = text.len() - rest.len();
    let mut rest = rest.iter().enumerate();
    rest.find_map(|(i, &b)| take(at + i, b))
        .unwrap_or(Leading::TextEnds)
}

/// The widest row (u64 words) that `Rows::presettle` moves. Moving a kept
/// row copies it once more than the merger does; for narrow rows that is
/// cheaper than one more run for the merger to take, for wide ones it is
/// not (1M haplotypes, one thread: load +3.3%).
const MOVE_WORDS: usize = 32;

impl Rows {
    /// Make room for a row's bits for `target` and fill them if its samples'
    /// genotypes are clean, giving the number of 1s. With `selected` (some
    /// target reads a selection), they come from `packed`, the row if
    /// `pack_row` could read it; otherwise from the text `gts`. On None,
    /// `last_row` may be partly set.
    /// Always inline, as `add`: called per row from three places, they are
    /// otherwise left out of line, about 40 instructions a row.
    #[inline(always)]
    fn clean(
        &mut self,
        target: &Target,
        samples: usize,
        selected: bool,
        packed: Option<&Packed>,
        gts: Option<&[u8]>,
    ) -> Option<u32> {
        let row = self.bits.len();
        self.bits.resize(row + target.m.div_ceil(64), 0);
        let bits = &mut self.bits[row..];
        if !selected {
            return gts.and_then(|g| clean_genotypes(g, samples, bits));
        }
        let packed = packed?;
        match target.select {
            None => packed.bad.is_empty().then(|| {
                bits.copy_from_slice(&packed.words);
                count_ones(bits)
            }),
            Some(sel) => packed
                .bad
                .iter()
                .all(|&c| sel.of_col[c].is_none())
                .then(|| gather(&packed.words, sel, bits)),
        }
    }

    /// The words of the row `clean` made room for, `m` haplotypes.
    #[inline]
    fn last_row(&mut self, m: usize) -> &mut [u64] {
        let row = self.bits.len() - m.div_ceil(64);
        &mut self.bits[row..]
    }

    /// Finish the row at `p`, whose bits are in `last_row`.
    #[inline(always)]
    fn add(
        &mut self,
        m: usize,
        p: u64,
        pol: Polarity,
        mut ones: u32,
        issue: Option<(Issue, String)>,
    ) {
        if pol == Polarity::Flip && issue.is_none() {
            // Swap the alleles: every haplotype's bit, none past the last.
            let bits = self.last_row(m);
            for w in bits.iter_mut() {
                *w = !*w;
            }
            if !m.is_multiple_of(64) {
                bits[m / 64] &= (1u64 << (m % 64)) - 1;
            }
            ones = m as u32 - ones;
        }
        self.polarity.push(pol);
        match issue {
            Some((kind, detail)) => {
                self.issue.push(Some(kind));
                self.details.push(detail);
            }
            None => self.issue.push(None),
        }
        self.pos.push(p);
        self.ones.push(ones);
    }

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

/// The allele bits of 32 genotype fields (128 bytes), each `[01]|[01]\t`:
/// bit 2s is the first allele of field s, bit 2s + 1 its second; and an error
/// word, 0 if the text is such. Otherwise the bits of each field that is not
/// are unspecified, those of the others still right.
///
/// XOR with the pattern leaves 0 in every byte that matches it, except bit 0
/// of an allele byte, which is the allele; any other byte leaves a bit
/// outside `ONE`, so one test covers all 128 bytes. Within 32 bytes, allele i
/// (0..4) of the j-th 8-byte word (0..4) is gathered at bit 16i + 4j, and the
/// multiplication by `GATHER` moves it to bit 48 + 4j + i. No two partial
/// products meet below bit 64, so nothing carries.
#[inline(always)]
pub(super) fn word_err(c: &[u8; 128]) -> (u64, u64) {
    const PATTERN: u64 = u64::from_le_bytes(*b"0|0\t0|0\t");
    const ONE: u64 = 0x0001_0001_0001_0001; // bit 0 of each allele byte
    const GATHER: u64 = 1 << 48 | 1 << 33 | 1 << 18 | 1 << 3;
    let (mut err, mut out) = (0u64, 0u64);
    for (q, quarter) in c.as_chunks::<32>().0.iter().enumerate() {
        let mut alleles = 0u64;
        for (j, f) in quarter.as_chunks::<8>().0.iter().enumerate() {
            let e = u64::from_le_bytes(*f) ^ PATTERN;
            err |= e;
            alleles |= (e & ONE) << (4 * j);
        }
        out |= (alleles.wrapping_mul(GATHER) >> 48) << (16 * q);
    }
    (out, err & !ONE)
}

/// `word_err`, None for any other text.
#[inline(always)]
pub(super) fn word(c: &[u8; 128]) -> Option<u64> {
    let (bits, err) = word_err(c);
    (err == 0).then_some(bits)
}

/// The common case, 32 fields at a time: `n` genotypes, each exactly `a|b`
/// with a and b each 0 or 1, separated by tabs. Sets the bits and returns the
/// number of 1s; None for anything else (other FORMAT subfields, a bad
/// genotype, a wrong field count), and then `bits` may be partly set.
fn clean_genotypes(gts: &[u8], n: usize, bits: &mut [u64]) -> Option<u32> {
    if n == 0 || gts.len() != 4 * n - 1 {
        return None;
    }
    // The text ends without a tab, so `rest` is never empty.
    let (chunks, rest) = gts.as_chunks::<128>();
    let (full, last) = bits[..=chunks.len()].split_at_mut(chunks.len());
    let mut ones = 0;
    for (w, c) in full.iter_mut().zip(chunks) {
        *w = word(c)?;
        ones += w.count_ones();
    }
    // Padding supplies the missing last tab, and 0 bits past the last field.
    let mut tail = [*b"0|0\t"; 32];
    tail.as_flattened_mut()[..rest.len()].copy_from_slice(rest);
    last[0] = word(tail.as_flattened().try_into().ok()?)?;
    Some(ones + last[0].count_ones())
}

/// `clean_genotypes` one field at a time, the reference of its tests.
#[cfg(test)]
fn clean_genotypes_by_field(gts: &[u8], n: usize, bits: &mut [u64]) -> Option<u32> {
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

/// A row's genotypes as `pack_row` reads them.
#[derive(Default)]
struct Packed {
    /// Every column's allele bits, as `word_err` gives them.
    words: Vec<u64>,
    /// The columns that are not `[01]|[01]`, ascending; their bits are
    /// unspecified.
    bad: Vec<usize>,
}

/// Read every column of `gts` into `row`, if `gts` is `n` fields of three
/// bytes each, tab-separated, with no tab within a field: then column c is at
/// 4c. False for any other text, and then `row` holds nothing of use.
fn pack_row(gts: &[u8], n: usize, row: &mut Packed) -> bool {
    row.bad.clear();
    if n == 0 || gts.len() != 4 * n - 1 {
        return false;
    }
    // As in `clean_genotypes`: `rest` is never empty, so a word each for the
    // chunks and one for it.
    let (chunks, rest) = gts.as_chunks::<128>();
    row.words.resize(chunks.len() + 1, 0);
    let (full, last) = row.words.split_at_mut(chunks.len());
    for (i, (w, c)) in full.iter_mut().zip(chunks).enumerate() {
        let (bits, err) = word_err(c);
        *w = bits;
        if err != 0 && !bad_columns(c, 32 * i, n, &mut row.bad) {
            return false;
        }
    }
    let mut tail = [*b"0|0\t"; 32];
    tail.as_flattened_mut()[..rest.len()].copy_from_slice(rest);
    let Ok(tail) = <&[u8; 128]>::try_from(tail.as_flattened()) else {
        return false;
    };
    let (bits, err) = word_err(tail);
    last[0] = bits;
    err == 0 || bad_columns(tail, 32 * chunks.len(), n, &mut row.bad)
}

/// A chunk that `word_err` faults, one field at a time: `first` is the column
/// of its first field. False if a tab is missing after a field or lies within
/// one; else lists the columns (below `n`) that are not genotypes.
#[cold]
#[inline(never)]
fn bad_columns(c: &[u8; 128], first: usize, n: usize, bad: &mut Vec<usize>) -> bool {
    for (col, f) in (first..n).zip(c.as_chunks::<4>().0) {
        // The padding of the last chunk gives the row's last field its tab.
        if f[3] != b'\t' || f[..3].contains(&b'\t') {
            return false;
        }
        if f[1] != b'|' || f[0] | 1 != b'1' || f[2] | 1 != b'1' {
            bad.push(col);
        }
    }
    true
}

/// The number of 1s of a row's words.
#[inline]
fn count_ones(bits: &[u64]) -> u32 {
    bits.iter().map(|w| w.count_ones()).sum()
}

/// Copy the selected samples' alleles from a row's packed `words` into `bits`
/// (zeroed), in selection order, giving the number of 1s.
#[inline]
fn gather(words: &[u64], sel: &Selection, bits: &mut [u64]) -> u32 {
    for run in &sel.runs {
        let (mut from, mut to, mut left) = (2 * run.col, 2 * run.place, 2 * run.len);
        while left != 0 {
            // As many bits as the destination word still takes.
            let take = left.min(64 - to % 64);
            let (i, shift) = (from / 64, from % 64);
            let mut v = words[i] >> shift;
            if shift + take > 64 {
                v |= words[i + 1] << (64 - shift);
            }
            bits[to / 64] |= (v & (u64::MAX >> (64 - take))) << (to % 64);
            from += take;
            to += take;
            left -= take;
        }
    }
    count_ones(bits)
}

/// The reference of `pack_row`'s tests: whether `gts` is `n` fields of three
/// bytes each, tab-separated: then column c is at 4c.
#[cfg(test)]
fn fixed_fields(gts: &[u8], n: usize) -> bool {
    n != 0 && gts.len() == 4 * n - 1 && (1..n).all(|c| gts[4 * c - 1] == b'\t')
}

/// The reference of `gather`'s tests: `clean_genotypes` reading only the
/// selected samples, in selection order, from a row that passed
/// `fixed_fields`: the selected fields are each `a|b`
/// with a and b 0 or 1. A bad genotype of a sample not read does not matter,
/// as on a VCF cut down to the samples read.
#[cfg(test)]
fn clean_selected(gts: &[u8], sel: &Selection, bits: &mut [u64]) -> Option<u32> {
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
        let ok = is_genotype(gt);
        // Where this column's haplotypes go; None for a sample not read.
        let to = match select {
            None => (n < samples.len()).then_some(n),
            Some(sel) => sel.of_col.get(n).copied().flatten().map(|k| k as usize),
        };
        let read = select.is_none() || to.is_some() || n >= samples.len();
        if ok && let Some(k) = to {
            ones += set_alleles(bits, k, gt);
        } else if !ok && read && issue.is_none() {
            // A field past the last sample is reported as a wrong count below.
            let sample = samples.get(n).map_or("", |s| s.as_str());
            issue = Some(bad_field(sample, gt));
        }
        n += 1;
    }
    if n != samples.len() {
        return (ones, Some(wrong_count(n, samples.len())));
    }
    (ones, issue)
}

/// `genotype_fields` for several targets in one walk over the row's fields:
/// for each target wanted by `found`, the same bits (into its row of `out`,
/// zeroed), number of 1s and issue.
fn genotype_fields_once(
    gts: Option<&[u8]>,
    samples: &[String],
    readers: &Readers,
    out: &mut [Rows],
    found: &mut [Found],
) {
    let mut n = 0usize;
    for gt in gts.into_iter().flat_map(|g| g.split(|&b| b == b'\t')) {
        // Fields past the last sample only make the count wrong.
        if let Some(sample) = samples.get(n) {
            let ok = is_genotype(gt);
            for &(t, k) in readers.of(n) {
                let f = &mut found[t as usize];
                if !f.wanted {
                    continue;
                }
                if ok {
                    let bits = &mut out[t as usize].bits[f.row..];
                    f.ones += set_alleles(bits, k as usize, gt);
                } else if f.issue.is_none() {
                    f.issue = Some(bad_field(sample, gt));
                }
            }
        }
        n += 1;
    }
    if n != samples.len() {
        for f in found.iter_mut().filter(|f| f.wanted) {
            f.issue = Some(wrong_count(n, samples.len()));
        }
    }
}

/// "a|b" or "a|b:...", a and b each 0 or 1.
#[inline]
fn is_genotype(gt: &[u8]) -> bool {
    gt.len() >= 3
        && gt[1] == b'|'
        && gt[0] | 1 == b'1'
        && gt[2] | 1 == b'1'
        && gt.get(3).is_none_or(|&b| b == b':')
}

/// Set the haplotypes of the `k`-th sample read from its field `gt`
/// (`is_genotype`), giving the number of 1s.
#[inline]
fn set_alleles(bits: &mut [u64], k: usize, gt: &[u8]) -> u32 {
    let mut ones = 0;
    for (h, b) in [(2 * k, gt[0]), (2 * k + 1, gt[2])] {
        let one = (b & 1) as u64;
        bits[h >> 6] |= one << (h & 63);
        ones += one as u32;
    }
    ones
}

/// The issue of a row with the field `gt`, not a genotype, for `sample`.
fn bad_field(sample: &str, gt: &[u8]) -> (Issue, String) {
    let field = String::from_utf8_lossy(gt);
    (classify(gt), format!("sample {sample}: {field}"))
}

/// The issue of a row with `n` genotype fields where the header has `samples`.
fn wrong_count(n: usize, samples: usize) -> (Issue, String) {
    let detail = format!("{n} genotype fields, {samples} samples in the header");
    (Issue::FieldCount, detail)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::filter::{SHORTCUT, Shortcut};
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
    use crate::testutil::{HAND, HEADER, Rng, rows_vcf};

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
    fn leading_fields_match_a_byte_loop() {
        let by_bytes = |text: &[u8]| {
            let row = text.split(|&b| b == b'\n').next().unwrap();
            let fields: Vec<Vec<u8>> = row.split(|&b| b == b'\t').map(<[u8]>::to_vec).collect();
            let start: usize = fields.iter().take(9).map(|f| f.len() + 1).sum();
            match fields.len() {
                10.. => (Leading::Whole(start), fields[..9].to_vec()),
                _ if row.len() < text.len() => (Leading::RowEnds, vec![]),
                _ => (Leading::TextEnds, vec![]),
            }
        };
        let mut rng = Rng(12);
        for len in (0..200).chain([1000, 4097]) {
            for trial in 0..40 {
                // Bytes around those looked for, and above ASCII.
                let any = [0, 8, 11, 12, b'\r', b'0', 0x7F, 0x80, 0x89, 0x8A, 0xFF];
                let mut text: Vec<u8> = (0..len)
                    .map(|_| any[rng.next() as usize % any.len()])
                    .collect();
                for b in [b'\t'; 14].iter().take(trial % 15).chain([&b'\n'; 3]) {
                    let at = rng.next() as usize % (len + 1);
                    // The line ends in some, and past the ninth tab.
                    if at < len && (*b == b'\t' || trial % 3 == 0) {
                        text[at] = *b;
                    }
                }
                let mut fields = [&text[..0]; 9];
                let found = leading_fields(&text, &mut fields);
                let (want, want_fields) = by_bytes(&text);
                assert_eq!(found, want, "{text:?}");
                if let Leading::Whole(_) = found {
                    assert_eq!(fields.to_vec(), want_fields, "{text:?}");
                }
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

    #[test]
    fn an_index_serves_several_filters_in_one_read() {
        use crate::input::IndexUse;
        use crate::testutil::{IndexKind, bgzf_indexed};
        // As above, with a third sample that is polymorphic at every row: on
        // chromosome 2 a filter reading a and b finds a kept site only every
        // 40th row, one reading c finds one at once.
        let mut text =
            String::from("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n");
        let mut row = |chrom: &str, pos: u32, poly: bool| {
            let gt = if poly { "1|0\t0|1" } else { "0|0\t0|0" };
            text += &format!("{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t.\tGT\t{gt}\t1|0\n");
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
        let dir = std::env::temp_dir().join(format!("houki-index-many-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("many.vcf.gz");
        let (z, _, index) = bgzf_indexed(text.as_bytes(), 900, IndexKind::Tbi);
        std::fs::write(&path, &z).unwrap();
        let mut zi = crate::output::bgzf(&index);
        zi.extend_from_slice(&crate::output::BGZF_EOF);
        std::fs::write(format!("{}.tbi", path.display()), zi).unwrap();
        let path = path.to_str().unwrap();
        let regions: [&[&str]; 6] = [
            &["1:400000-450000"],
            &["2:400000-450000"],
            &["X:10000-12000"],
            &["2:300000-310000", "1:700000-800000", "X:20000-30000"],
            &["2"],
            &["1:400000-450000", "3"],
        ];
        // The third filter's flank: bounded, or the whole chromosome.
        for third in [Some(0), None] {
            for regions in regions {
                let of = |sites, pop: &[&str], flank_bp| VcfFilter {
                    sites,
                    flank_bp,
                    regions: regions.iter().map(|r| r.parse().unwrap()).collect(),
                    ..pops(pop, &[])
                };
                let filters = [
                    of(Sites::Maf(0.05), &["a", "b"], Some(20_000)),
                    of(Sites::Polymorphic, &["c"], Some(1_000)),
                    of(Sites::Maf(0.0), &["c", "a"], third),
                ];
                for threads in [1, 4] {
                    let many = read_vcf_many(path, &filters, threads).unwrap();
                    assert_eq!(many.len(), filters.len());
                    for (t, (got, f)) in many.iter().zip(&filters).enumerate() {
                        let what = format!("{regions:?} {third:?} target {t} x{threads}");
                        let alone = read_vcf(path, f, threads).unwrap();
                        let plain = VcfFilter {
                            index: false,
                            ..f.clone()
                        };
                        let full = read_vcf(path, &plain, threads).unwrap();
                        assert!(matches!(got.report.index, IndexUse::Used(_)), "{what}");
                        let (mut a, mut b) = (key(got), key(&alone));
                        // The reports may count different rows.
                        a.2.clear();
                        b.2.clear();
                        assert_eq!(a, b, "{what}");
                        assert_eq!(got.panels.len(), full.panels.len(), "{what}");
                        for (p, q) in got.panels.iter().zip(&full.panels) {
                            assert_eq!(p.chrom, q.chrom, "{what}");
                            assert_eq!(p.pos, q.pos, "{what}");
                            assert_eq!(p.n1, q.n1, "{what}");
                            assert_eq!(p.bits, q.bits, "{what}");
                            assert_eq!(p.score, q.score, "{what}");
                            assert_eq!(p.first_id, 0, "{what}");
                        }
                        assert_eq!(got.report.missing, alone.report.missing, "{what}");
                        assert_eq!(got.report.in_file, alone.report.in_file, "{what}");
                        let rows = |v: &Vcf| v.report.total().rows;
                        assert!(rows(got) >= rows(&alone), "{what}");
                    }
                    // Only the filter of a and b has to read further back
                    // than the first offset (376,832), and the read it forces
                    // gives the filter of c more rows than it needs alone.
                    if regions == ["2:400000-450000"] && third.is_some() {
                        let sparse = read_vcf(path, &filters[0], threads).unwrap();
                        let dense = read_vcf(path, &filters[1], threads).unwrap();
                        assert!(sparse.panels[0].pos[0] < 376_832);
                        assert!(dense.panels[0].pos[0] >= 376_832);
                        assert!(many[1].report.total().rows > dense.report.total().rows);
                    }
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    fn pops(pop: &[&str], ref_pop: &[&str]) -> VcfFilter {
        VcfFilter {
            populations: Some(Populations {
                pop: pop.iter().map(|s| s.to_string()).collect(),
                ref_pop: ref_pop.iter().map(|s| s.to_string()).collect(),
                named: None,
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

    /// Rows the workers or the merger settle at once come out as they do one
    /// by one: panels and every count, on one thread and in blocks cut
    /// everywhere, with duplicates, bad genotypes, missing and mismatched
    /// AA, flips, several chromosomes and every site rule.
    #[test]
    fn presettled_rows_merge_as_row_by_row() {
        // 70 haplotypes: two words, the last one partial, rows moved; 2,200:
        // 35 words, rows left in place (`MOVE_WORDS`).
        for (n, per_chrom) in [(35, 1500), (1100, 150)] {
            presettled_rows_merge_at(n, per_chrom);
        }
    }

    /// Rows of `n` samples on three chromosomes, `per_chrom` each: repeated
    /// positions, bad genotypes (in sample s3), AA values of every kind, and
    /// allele 1 at frequencies from none to half.
    fn random_rows(n: usize, per_chrom: usize) -> String {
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
        vcf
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
            (usize, Option<usize>),
        )>,
        usize,
        String,
    );

    /// Everything a parse returns, to compare two of them.
    fn key(v: &Vcf) -> Key {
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
                (p.m, p.split),
            )
        });
        (ps.collect(), v.samples_in_file, format!("{:?}", v.report))
    }

    fn presettled_rows_merge_at(n: usize, per_chrom: usize) {
        let vcf = random_rows(n, per_chrom);
        let parse = |f: &VcfFilter, threads: usize, block: usize, by: Shortcut| {
            key(&parse_by(by, &vcf, f, (threads, block), None).unwrap())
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
            let want = parse(f, 1, PARSE_BLOCK, Shortcut::None);
            assert!(want.0.iter().map(|p| p.1.len()).sum::<usize>() > per_chrom / 2);
            for (by, threads, block) in [
                (Shortcut::Merger, 1, PARSE_BLOCK),
                (Shortcut::Merger, 3, 1000),
                (Shortcut::Workers, 1, PARSE_BLOCK),
                (Shortcut::Workers, 1, 300),
                (Shortcut::Workers, 2, 1),
                (Shortcut::Workers, 3, 97),
                (Shortcut::Workers, 4, 1000),
                (Shortcut::Workers, 5, 1 << 14),
            ] {
                assert_eq!(
                    parse(f, threads, block, by),
                    want,
                    "{f:?} {by:?} threads {threads} block {block}"
                );
            }
            let names: Vec<String> = (0..n).map(|s| format!("s{s}")).collect();
            let target = Target {
                select: None,
                m: 2 * n,
                presettle: Some(crate::panel::min_minor(2 * n, 0.05)),
            };
            let spec = RowSpec::new(&names, vec![target], &[], f.ancestral, false);
            settled += parse_rows(vcf.as_bytes(), &spec).unwrap()[0].settled.len();
        }
        // The rows were settled by the workers, not only by the merger.
        assert!(settled > per_chrom / 15, "{settled}");
    }

    /// Parse `text` with `by` settling what it may.
    fn parse_by(
        by: Shortcut,
        text: &str,
        f: &VcfFilter,
        (threads, block): (usize, usize),
        seek: Option<bool>,
    ) -> std::io::Result<Vcf> {
        SHORTCUT.set(by);
        let v = parse_text(Copying(text.as_bytes()), f, threads, block, seek);
        SHORTCUT.set(Shortcut::Workers);
        v
    }

    /// As `presettled_rows_merge_as_row_by_row`, for what else sends a row
    /// through every check: each kind of bad genotype, --strict, positions
    /// out of order, a panel without a site yet, a region and a start within
    /// a chromosome; and with a selection of samples and unphased genotypes.
    #[test]
    fn every_filter_settles_rows_as_row_by_row() {
        // Every ninth row has one flaw of six in sample s5's field, and the
        // first four of each chromosome have no allele 1.
        let n = 20;
        let flaws = ["\t.|1", "\t0/1", "\t1", "\t2|0", "\t0|1|1", ""];
        let mut of_chrom = 0;
        let mut chrom = String::new();
        let mut lines: Vec<String> = Vec::new();
        for (r, line) in random_rows(n, 400).lines().enumerate() {
            let mut fields: Vec<&str> = line.split('\t').collect();
            if line.starts_with('#') {
                lines.push(line.to_string());
                continue;
            }
            of_chrom = if chrom == fields[0] { of_chrom + 1 } else { 0 };
            chrom = fields[0].to_string();
            if of_chrom < 4 {
                fields[9..].fill("0|0");
            }
            let s5 = format!("\t{}", fields[14]);
            let s5 = if r % 9 == 0 { flaws[r / 9 % 6] } else { &s5 };
            let (before, after) = (fields[..14].join("\t"), fields[15..].join("\t"));
            lines.push(format!("{before}{s5}\t{after}"));
        }
        let vcf = lines.join("\n") + "\n";
        // The same with two neighbours of the second chromosome swapped.
        let header = lines.iter().filter(|l| l.starts_with('#')).count();
        let position = |l: &String| l.split('\t').nth(1).unwrap().parse::<u64>().unwrap();
        let mut at = header + 600;
        while position(&lines[at]) == position(&lines[at + 1]) {
            at += 1;
        }
        lines.swap(at, at + 1);
        let unsorted = lines.join("\n") + "\n";

        let maf = VcfFilter::maf(0.05);
        let middle = VcfFilter {
            regions: vec!["2:5000-8000".parse().unwrap()],
            flank_bp: Some(500),
            ..maf.clone()
        };
        let cases = [
            ("plain", &vcf, maf.clone(), None),
            ("a high MAF", &vcf, VcfFilter::maf(0.4), None),
            ("unsorted", &unsorted, maf.clone(), None),
            (
                "strict",
                &vcf,
                VcfFilter {
                    strict: true,
                    ..maf.clone()
                },
                None,
            ),
            (
                "unphased",
                &vcf,
                VcfFilter {
                    unphased: true,
                    ancestral: true,
                    ..maf.clone()
                },
                None,
            ),
            (
                "populations",
                &vcf,
                VcfFilter {
                    sites: Sites::Polymorphic,
                    ..pops(&["s11", "s2", "s7"], &["s5", "s0"])
                },
                None,
            ),
            ("a region", &vcf, middle.clone(), None),
            ("a start at a chromosome", &vcf, maf.clone(), Some(false)),
            ("a start within one", &vcf, maf, Some(true)),
            ("a region, from within", &vcf, middle, Some(true)),
        ];
        let mut seen = Vec::new();
        for (name, text, f, seek) in &cases {
            let read = |by, how| match parse_by(by, text, f, how, *seek) {
                Ok(v) => Ok(key(&v)),
                Err(e) => Err(e.to_string()),
            };
            let v = parse_by(Shortcut::None, text, f, (1, PARSE_BLOCK), *seek);
            assert_eq!(v.is_err(), ["unsorted", "strict"].contains(name), "{name}");
            seen.extend(v.iter().flat_map(|v| v.report.first.iter().map(|x| x.0)));
            let want = read(Shortcut::None, (1, PARSE_BLOCK));
            for by in [Shortcut::Merger, Shortcut::Workers] {
                for how in [(1, PARSE_BLOCK), (1, 300), (3, 97), (4, 5000)] {
                    assert_eq!(read(by, how), want, "{name}, {by:?}, {how:?}");
                }
            }
        }
        for issue in Issue::ALL {
            assert!(seen.contains(&issue), "{issue:?}");
        }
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

    #[test]
    fn bgzf_on_one_thread_parses_as_text_does() {
        // One thread: rows wider than a block, and blocks asked for smaller
        // than a row, so that rows are split between blocks and calls.
        for samples in [5, 3000, 40_000] {
            let mut vcf = String::from(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
            );
            for k in 0..samples {
                vcf += &format!("\ts{k}");
            }
            vcf.push('\n');
            for r in 1..=40 {
                vcf += &format!("1\t{}\t.\tA\tT\t.\tPASS\t.\tGT", r * 100);
                for k in 0..samples {
                    vcf += &format!("\t{}|{}", (k * 7 + r) % 3 % 2, (k + r * r) % 5 % 2);
                }
                vcf.push('\n');
            }
            let mut z = crate::output::bgzf(vcf.as_bytes());
            z.extend_from_slice(&crate::output::BGZF_EOF);
            let want = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.0))
                .unwrap()
                .panels;
            for block in [1, 1000, 100_000, PARSE_BLOCK] {
                let fh = crate::textio::BlockText::new(std::io::Cursor::new(z.clone()));
                let got = parse_text(fh, &VcfFilter::maf(0.0), 1, block, None)
                    .unwrap()
                    .panels;
                let what = format!("{samples} samples, block {block}");
                assert_eq!(got.len(), 1, "{what}");
                assert_eq!(got[0].pos, want[0].pos, "{what}");
                assert_eq!(got[0].bits, want[0].bits, "{what}");
            }
        }
    }

    /// BGZF whose batches stay as small as asked (`set_row_len` ignored),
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

    /// `n` clean genotype fields, random alleles, tab-separated.
    fn random_fields(rng: &mut Rng, n: usize) -> Vec<u8> {
        let mut gts = Vec::with_capacity(4 * n);
        for _ in 0..n {
            let r = rng.next();
            gts.extend([
                b'0' + (r >> 63) as u8,
                b'|',
                b'0' + (r >> 62 & 1) as u8,
                b'\t',
            ]);
        }
        gts.pop();
        gts
    }

    /// `clean_genotypes` and the reference on `gts` as a row of `n` samples:
    /// both None, or both the same bits and number of 1s. A word past the
    /// row's own stays untouched.
    fn assert_as_by_field(gts: &[u8], n: usize) -> Option<u32> {
        const GUARD: u64 = 0xA5A5_A5A5_A5A5_A5A5;
        let words = n.div_ceil(32);
        let (mut fast, mut slow) = (vec![0; words + 1], vec![0; words]);
        fast[words] = GUARD;
        let got = clean_genotypes(gts, n, &mut fast);
        let want = clean_genotypes_by_field(gts, n, &mut slow);
        let text = || String::from_utf8_lossy(gts).into_owned();
        assert_eq!(got, want, "n {n}: {:?}", text());
        if want.is_some() {
            assert_eq!(fast[..words], slow, "n {n}: {:?}", text());
        }
        assert_eq!(fast[words], GUARD, "n {n}");
        got
    }

    #[test]
    fn word_equals_field_by_field_on_every_allele_pattern() {
        let mut rng = Rng(11);
        for pattern in 0..1u32 << 16 {
            for quarter in 0..4 {
                let mut gts = random_fields(&mut rng, 32);
                gts.push(b'\t');
                for k in 0..16 {
                    gts[32 * quarter + 4 * (k / 2) + 2 * (k % 2)] = b'0' + (pattern >> k & 1) as u8;
                }
                let mut want = [0];
                let ones = clean_genotypes_by_field(&gts[..127], 32, &mut want);
                let got = word(gts.as_slice().try_into().unwrap());
                assert_eq!(got, Some(want[0]), "pattern {pattern}, quarter {quarter}");
                assert_eq!(got.map(u64::count_ones), ones);
            }
        }
    }

    #[test]
    fn no_other_byte_passes_the_word_kernel() {
        // Two full chunks and a tail as long as a chunk but for its last tab.
        let n = 96;
        let gts = random_fields(&mut Rng(12), n);
        for chunk in 0..3 {
            // The first and last field, and one in each quarter.
            for field in [0, 3, 12, 19, 28, 31] {
                for at in 0..4 {
                    let i = 4 * (32 * chunk + field) + at;
                    if i == gts.len() {
                        continue; // the last field has no tab
                    }
                    for byte in 0..=u8::MAX {
                        let mut row = gts.clone();
                        row[i] = byte;
                        let passes = match at {
                            0 | 2 => byte == b'0' || byte == b'1',
                            1 => byte == b'|',
                            _ => byte == b'\t',
                        };
                        let got = assert_as_by_field(&row, n);
                        assert_eq!(got.is_some(), passes, "byte {byte} at {i}");
                    }
                }
            }
        }
    }

    #[test]
    fn random_rows_of_any_width_equal_field_by_field() {
        let mut rng = Rng(13);
        for n in 1..=300 {
            let gts = random_fields(&mut rng, n);
            assert!(assert_as_by_field(&gts, n).is_some(), "n {n}");
            let len = gts.len();
            for byte in [b'.', b'/', b'2', b':', b'\n', b'\r', b' ', b'\t', 0xC3] {
                let anywhere = (rng.next() % len as u64) as usize;
                // In the first field and in the last.
                let first = (rng.next() % 3) as usize;
                let last = len - 1 - (rng.next() % 3) as usize;
                for i in [anywhere, first, last] {
                    if gts[i] != byte {
                        let mut row = gts.clone();
                        row[i] = byte;
                        assert_eq!(assert_as_by_field(&row, n), None, "n {n}, {byte} at {i}");
                    }
                }
            }
        }
    }

    #[test]
    fn wrong_lengths_leave_the_fast_path() {
        let mut rng = Rng(14);
        for n in [1, 2, 31, 32, 33, 64, 65] {
            let long = random_fields(&mut rng, n + 1);
            for len in [4 * n - 2, 4 * n, 4 * n + 3] {
                assert_eq!(assert_as_by_field(&long[..len], n), None, "n {n}, {len}");
            }
            let mut trailing = long[..4 * n - 1].to_vec();
            trailing.push(b'\t');
            assert_eq!(assert_as_by_field(&trailing, n), None, "n {n}");
            assert_eq!(assert_as_by_field(b"", n), None, "n {n}");
        }
        assert_eq!(clean_genotypes(b"", 0, &mut []), None);
        assert_eq!(clean_genotypes(b"0|1", 0, &mut []), None);
        assert_eq!(clean_genotypes_by_field(b"", 0, &mut []), None);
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

    #[test]
    fn one_parse_of_several_sample_sets_equals_a_parse_of_each() {
        let vcf = random_rows(14, 600);
        // Some genotypes unphased, for the `--unphased` case.
        let slashed: String = vcf
            .split('|')
            .enumerate()
            .map(|(i, part)| match i {
                0 => part.to_string(),
                _ if i % 7 == 0 => format!("/{part}"),
                _ => format!("|{part}"),
            })
            .collect();
        let of = |sites, pop: &[&str], ref_pop: &[&str]| VcfFilter {
            sites,
            ..pops(pop, ref_pop)
        };
        let base = [
            of(
                Sites::Maf(0.05),
                &["s11", "s2", "s7", "s0", "s5", "s9"],
                &[],
            ),
            of(Sites::Maf(0.0), &["s1", "s2", "s3", "s4", "s5"], &[]),
            of(Sites::Polymorphic, &["s13", "s3"], &["s8", "s2", "s12"]),
        ];
        let with = |change: &dyn Fn(usize, &mut VcfFilter)| {
            let mut filters = base.clone();
            for (t, f) in filters.iter_mut().enumerate() {
                change(t, f);
            }
            filters
        };
        let cases = [
            ("plain", &vcf, with(&|_, _| {})),
            ("ancestral", &vcf, with(&|_, f| f.ancestral = true)),
            (
                "region",
                &vcf,
                with(&|t, f| {
                    f.regions = vec!["2:5000-8000".parse().unwrap()];
                    f.flank_bp = Some(if t == 0 { 500 } else { 50 });
                }),
            ),
            ("unphased", &slashed, with(&|_, f| f.unphased = true)),
        ];
        for (name, text, filters) in &cases {
            let want: Vec<Key> = filters
                .iter()
                .map(|f| key(&parse_vcf(text.as_bytes(), f).unwrap()))
                .collect();
            assert!(want.iter().all(|w| !w.0.is_empty()), "{name}");
            if *name == "region" {
                // The targets stop at different rows.
                let stops: Vec<_> = filters
                    .iter()
                    .map(|f| parse_vcf(text.as_bytes(), f).unwrap().report.stopped_at)
                    .collect();
                assert!(stops.iter().any(|s| *s != stops[0]), "{stops:?}");
            }
            for threads in [1, 2, 5] {
                for block in [64, 4096, PARSE_BLOCK] {
                    let got = parse_vcf_many(text.as_bytes(), filters, threads, block).unwrap();
                    assert_eq!(got.len(), filters.len());
                    for (t, (v, f)) in got.iter().zip(filters).enumerate() {
                        let alone = parse_vcf_parallel(text.as_bytes(), f, threads, block).unwrap();
                        let what = format!("{name}, target {t}, x{threads}, block {block}");
                        assert_eq!(key(v), key(&alone), "{what}");
                        assert_eq!(key(v), want[t], "{what}");
                    }
                }
            }
        }
    }

    #[test]
    fn strict_reports_the_first_bad_row_of_any_target() {
        // Target 1's bad genotype (row 5) comes before target 0's (row 40).
        let mut vcf =
            String::from("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0\ts1\ts2\ts3\n");
        for i in 1..=60 {
            let a = if i == 40 { ".|0" } else { "1|0" };
            let c = if i == 5 { "0/1" } else { "0|1" };
            vcf += &format!(
                "1\t{}\t.\tA\tC\t.\tPASS\t.\tGT\t{a}\t0|1\t{c}\t1|0\n",
                i * 100
            );
        }
        let strict = |pop: &[&str]| VcfFilter {
            strict: true,
            ..pops(pop, &[])
        };
        let filters = [strict(&["s0", "s1"]), strict(&["s2", "s3"])];
        let want = parse_vcf(vcf.as_bytes(), &filters[1])
            .err()
            .unwrap()
            .to_string();
        assert!(want.starts_with("1:500, sample s2: 0/1"), "{want}");
        for threads in [1, 2, 5] {
            for block in [64, 4096, PARSE_BLOCK] {
                let e = parse_vcf_many(vcf.as_bytes(), &filters, threads, block)
                    .err()
                    .unwrap();
                assert_eq!(e.to_string(), want, "x{threads}, block {block}");
            }
        }
    }

    #[test]
    fn one_parse_needs_filters_that_agree() {
        let vcf = rows_vcf(&[("1", 1000)]);
        let strict = VcfFilter {
            strict: true,
            ..VcfFilter::maf(0.0)
        };
        let filters = [VcfFilter::maf(0.0), strict];
        let e = parse_vcf_many(vcf.as_bytes(), &filters, 1, PARSE_BLOCK)
            .err()
            .unwrap();
        assert_eq!(e.kind(), std::io::ErrorKind::InvalidInput);
        let e = read_vcf_many("no such file", &filters, 1).err().unwrap();
        assert_eq!(e.kind(), std::io::ErrorKind::InvalidInput);
        // No filter, no result; an empty input, an empty Vcf for each.
        assert!(read_vcf_many("no such file", &[], 1).unwrap().is_empty());
        let none = parse_vcf_many(vcf.as_bytes(), &[], 2, PARSE_BLOCK).unwrap();
        assert!(none.is_empty());
        let filters = [VcfFilter::maf(0.0), VcfFilter::maf(0.05)];
        let empty = parse_vcf_many(&b""[..], &filters, 2, PARSE_BLOCK).unwrap();
        assert_eq!(empty.len(), 2);
        assert!(
            empty
                .iter()
                .all(|v| v.panels.is_empty() && v.samples_in_file == 0)
        );
    }

    /// One walk over a row's fields for several targets gives each what
    /// `genotype_fields` gives it alone (a single target takes that path),
    /// and so do clean rows: plain and `GT:DP` rows, bad genotypes in
    /// columns some targets read, wrong field counts, `/` with and without
    /// `--unphased`, flipped alleles, targets that overlap and a target
    /// reading every sample.
    #[test]
    fn one_walk_reads_a_row_as_a_walk_per_target_does() {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut rnd = |k: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % k
        };
        for n in [5usize, 33, 70] {
            let names: Vec<String> = (0..n).map(|s| format!("s{s}")).collect();
            let select = |cols: Vec<usize>| {
                let pop = cols.iter().map(|&c| names[c].clone()).collect();
                let pops = Populations {
                    pop,
                    ref_pop: Vec::new(),
                    named: None,
                };
                Selection::new(&names, &pops).unwrap()
            };
            let selections = [
                None,
                Some(select((0..n).step_by(2).collect())),
                Some(select((0..n / 2 + 1).rev().collect())),
                Some(select(vec![2])),
            ];
            let targets = |which: &[usize]| -> Vec<Target> {
                which
                    .iter()
                    .map(|&t| {
                        let select = selections[t].as_ref();
                        let m = 2 * select.map_or(n, |s| s.cols.len());
                        Target {
                            select,
                            m,
                            presettle: None,
                        }
                    })
                    .collect()
            };
            let mut text = String::new();
            for row in 1..=600u32 {
                let with_dp = rnd(3) == 0;
                let mut fields: Vec<String> = (0..n)
                    .map(|_| {
                        let dp = if with_dp { ":7" } else { "" };
                        format!("{}|{}{dp}", rnd(2), rnd(2))
                    })
                    .collect();
                for _ in 0..[0, 0, 1, 1, 2, 4][rnd(6) as usize] {
                    let c = rnd(n as u64) as usize;
                    let bad = [".|0", "0/1", "1", "2|0", "0|1|1", "", "./."];
                    fields[c] = bad[rnd(7) as usize].to_string();
                }
                match rnd(12) {
                    0 => fields.truncate(rnd(n as u64) as usize),
                    1 => fields.push("1|0".to_string()),
                    2 => fields.extend([".".to_string(), "1|1".to_string()]),
                    _ => {}
                }
                let aa = ["AA=A", "AA=C", "."][rnd(3) as usize];
                text += &format!("1\t{row}\t.\tA\tC\t.\tPASS\t{aa}\tGT");
                for f in &fields {
                    text.push('\t');
                    text += f;
                }
                text.push('\n');
            }
            for (ancestral, unphased) in [(false, false), (false, true), (true, false)] {
                for which in [&[0, 1, 2, 3][..], &[1, 2], &[3, 0], &[2, 2]] {
                    let spec = RowSpec::new(&names, targets(which), &[], ancestral, unphased);
                    let got = parse_rows(text.as_bytes(), &spec).unwrap();
                    for (rows, &t) in got.iter().zip(which) {
                        let spec = RowSpec::new(&names, targets(&[t]), &[], ancestral, unphased);
                        let want = parse_rows(text.as_bytes(), &spec).unwrap().remove(0);
                        let what = format!("n {n}, {which:?} target {t}, {unphased}");
                        assert_eq!(rows.pos, want.pos, "{what}");
                        assert_eq!(rows.ones, want.ones, "{what}");
                        assert_eq!(rows.bits, want.bits, "{what}");
                        assert_eq!(rows.issue, want.issue, "{what}");
                        assert_eq!(rows.details, want.details, "{what}");
                        assert!(rows.polarity == want.polarity, "{what}");
                    }
                }
            }
            // The rows hold what they are meant to: for the target of one
            // sample, rows that only others reject.
            let spec = RowSpec::new(&names, targets(&[0, 3]), &[], false, false);
            let got = parse_rows(text.as_bytes(), &spec).unwrap();
            let bad = |r: &Rows, kind| r.issue.iter().filter(|i| **i == Some(kind)).count();
            for kind in [Issue::Missing, Issue::Unphased, Issue::FieldCount] {
                assert!(bad(&got[0], kind) > 0, "{kind:?}");
            }
            assert!(bad(&got[1], Issue::Missing) < bad(&got[0], Issue::Missing));
        }
    }

    /// A selection of the columns `pop` then `ref_pop` of `n`.
    fn select(n: usize, pop: &[usize], ref_pop: &[usize]) -> Selection {
        let names: Vec<String> = (0..n).map(|s| format!("s{s}")).collect();
        let listed = |cols: &[usize]| cols.iter().map(|&c| names[c].clone()).collect();
        let pops = Populations {
            pop: listed(pop),
            ref_pop: listed(ref_pop),
            named: None,
        };
        Selection::new(&names, &pops).unwrap()
    }

    /// What `Rows::clean` reads of `gts`, `n` sample columns, for a target of
    /// `sel` among targets with a selection: the number of 1s and the bits,
    /// or None, pending.
    fn read_packed(
        gts: &[u8],
        n: usize,
        sel: Option<&Selection>,
        packed: &mut Packed,
    ) -> Option<(u32, Vec<u64>)> {
        let target = Target {
            select: sel,
            m: 2 * sel.map_or(n, |s| s.cols.len()),
            presettle: None,
        };
        let row = pack_row(gts, n, packed).then_some(&*packed);
        let mut rows = Rows::default();
        let ones = rows.clean(&target, n, true, row, Some(gts))?;
        Some((ones, rows.bits))
    }

    /// `read_packed` by `fixed_fields` and `clean_selected`.
    fn read_by_field(gts: &[u8], n: usize, sel: &Selection) -> Option<(u32, Vec<u64>)> {
        let mut bits = vec![0; sel.cols.len().div_ceil(32)];
        let fixed = fixed_fields(gts, n);
        let ones = fixed.then(|| clean_selected(gts, sel, &mut bits))??;
        Some((ones, bits))
    }

    #[test]
    fn gathered_bits_equal_reading_the_selected_fields() {
        let mut rng = Rng(15);
        // Reused from row to row, as in `parse_rows`.
        let mut packed = Packed::default();
        let (mut read, mut pending) = (0, 0);
        for n in 1..=300usize {
            let mut gts = random_fields(&mut rng, n);
            let below = |rng: &mut Rng, k: usize| (rng.next() % k as u64) as usize;
            // Some rows with a few fields that are not genotypes.
            for _ in 0..[0, 0, 1, 3][below(&mut rng, 4)] {
                let c = below(&mut rng, n);
                let bad = [b".|.", b"0/1", b"2|0", b"0|."][below(&mut rng, 4)];
                gts[4 * c..4 * c + 3].copy_from_slice(bad);
            }
            let mut permuted: Vec<usize> = (0..n).collect();
            for k in (1..n).rev() {
                permuted.swap(k, below(&mut rng, k + 1));
            }
            let start = below(&mut rng, n);
            let end = start + 1 + below(&mut rng, n - start);
            let range: Vec<usize> = (start..end).collect();
            let mut reversed = range.clone();
            reversed.reverse();
            let step = 2 + below(&mut rng, 5);
            let scattered: Vec<usize> = (start..n).step_by(step).collect();
            let some = 1 + below(&mut rng, n);
            let (pop, ref_pop) = permuted[..some].split_at(1 + below(&mut rng, some));
            // Ranges from either side of the 32-column (64-bit) words.
            let across: Vec<usize> = (31.min(n - 1)..n.min(97)).collect();
            let before: Vec<usize> = (0..31.min(n - 1)).collect();
            let mut lists = vec![
                select(n, &range, &[]),
                select(n, &reversed, &[]),
                select(n, &scattered, &[]),
                select(n, &[start], &[]),
                select(n, pop, ref_pop),
                select(n, &permuted, &[]),
                select(n, &across, &before),
            ];
            lists.push(select(n, &(0..n).collect::<Vec<_>>(), &[]));
            for (i, sel) in lists.iter().enumerate() {
                let got = read_packed(&gts, n, Some(sel), &mut packed);
                assert_eq!(got, read_by_field(&gts, n, sel), "n {n}, list {i}");
                match got {
                    Some(_) => read += 1,
                    None => pending += 1,
                }
            }
        }
        assert!(read > 1000 && pending > 300, "{read} {pending}");
    }

    #[test]
    fn a_bad_field_leaves_pending_only_the_targets_that_read_it() {
        let mut rng = Rng(16);
        let mut packed = Packed::default();
        let n = 80;
        let clean = random_fields(&mut rng, n);
        let lists = [
            select(n, &[0, 1, 2], &[]),
            select(n, &(20..60).collect::<Vec<_>>(), &[]),
            select(n, &[79, 40, 3], &[]),
        ];
        let want: Vec<_> = lists
            .iter()
            .map(|sel| read_by_field(&clean, n, sel))
            .collect();
        for c in 0..n {
            for bad in [b".|.", b"0/1", b"2|0"] {
                let mut gts = clean.clone();
                gts[4 * c..4 * c + 3].copy_from_slice(bad);
                for (sel, want) in lists.iter().zip(&want) {
                    let got = read_packed(&gts, n, Some(sel), &mut packed);
                    let reads = sel.of_col[c].is_some();
                    assert_eq!(got.as_ref(), want.as_ref().filter(|_| !reads), "column {c}");
                }
                // A target of every column reads it.
                assert_eq!(read_packed(&gts, n, None, &mut packed), None);
            }
        }
        let mut slow = vec![0; n.div_ceil(32)];
        let ones = clean_genotypes_by_field(&clean, n, &mut slow).unwrap();
        assert_eq!(
            read_packed(&clean, n, None, &mut packed),
            Some((ones, slow))
        );
        // A subfield shifts the text: no field is at its place.
        let shifted = [b"0|1:".as_slice(), &clean[3..]].concat();
        assert!(!pack_row(&shifted, n, &mut packed));
    }

    #[test]
    fn packed_bad_columns_equal_a_byte_wise_check() {
        let mut rng = Rng(17);
        let mut packed = Packed::default();
        // Full chunks only but for the tail, a short tail and a long one.
        for n in [1, 31, 32, 33, 64, 69, 96, 100] {
            let clean = random_fields(&mut rng, n);
            for c in [0, 1, 15, 31, 32, 63, 64, n - 1] {
                if c >= n {
                    continue;
                }
                for at in 0..3 {
                    for byte in [b'.', b'/', b'2', b':', b'|', b'0', b' ', 0xC3] {
                        let mut gts = clean.clone();
                        gts[4 * c + at] = byte;
                        // And a second bad column, the last.
                        for second in [false, true] {
                            if second {
                                gts[4 * (n - 1)] = b'.';
                            }
                            let want: Vec<usize> = (0..n)
                                .filter(|&c| !is_genotype(&gts[4 * c..4 * c + 3]))
                                .collect();
                            assert!(pack_row(&gts, n, &mut packed));
                            assert_eq!(packed.bad, want, "n {n}, {byte} at {c}:{at}");
                        }
                    }
                    let mut gts = clean.clone();
                    gts[4 * c + at] = b'\t';
                    assert!(!pack_row(&gts, n, &mut packed), "n {n}, tab at {c}:{at}");
                }
                if c + 1 < n {
                    let mut gts = clean.clone();
                    gts[4 * c + 3] = b'0';
                    assert!(!pack_row(&gts, n, &mut packed), "n {n}, no tab after {c}");
                }
            }
            assert!(!pack_row(&clean[1..], n, &mut packed));
        }
        assert!(!pack_row(b"", 0, &mut packed));
    }

    #[test]
    fn a_tab_within_an_unread_column_is_a_wrong_field_count() {
        // Sample b's three bytes are two fields: the row has four where the
        // header has three samples, whichever samples are read.
        let vcf = "##fileformat=VCFv4.2\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n\
            1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0\t1\t0|1\n";
        for pop in [&["a"][..], &["c", "a"], &["b"]] {
            let strict = VcfFilter {
                strict: true,
                ..pops(pop, &[])
            };
            let e = parse_vcf(vcf.as_bytes(), &strict).err().expect("rejected");
            let want = "4 genotype fields, 3 samples";
            assert!(e.to_string().contains(want), "{pop:?}: {e}");
        }
    }
}
