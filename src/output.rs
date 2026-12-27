//! Row formatting and the ordered parallel writer.

use crate::fixed6::fixed6;
use crate::garud::GarudWindow;
use crate::panel::Panel;
use crate::post::norm::{Bins, NormFormat, NormMethod};
use crate::runlog::Report;
use crate::scan::{Ihh, Loci, Locus};
use crate::textio::{Table, is_special};
use std::io::Write;

/// Which columns the iHS and nSL outputs have.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IhsLayout {
    /// selscan's --ihs-detail: the seven columns of `Plain`, then iHH of
    /// each allele on each side.
    Detail,
    /// selscan's --ihs: chr, id, pos, freq, ihh1, ihh0, ihs.
    Plain,
}

/// The header of the H12 output: each window's first and last site, its
/// distinct haplotypes, then the statistics (Garud et al. 2015).
pub const GARUD_HEADER: &str = "chr\tstart\tend\thaplotypes\th1\th12\th123\th2_h1";

/// The H12 output: the header, then each panel's windows in order.
pub fn format_garud_rows(panels: &[Panel], all: &[Vec<GarudWindow>], threads: usize) -> String {
    // Pieces of `PIECE` windows, formatted on up to `threads` threads and
    // joined in order (on one thread, ~0.1 s of the chicken genome's 0.55 s
    // at 44 threads).
    let pieces: Vec<(&Panel, &[GarudWindow])> = panels
        .iter()
        .zip(all)
        .flat_map(|(p, wins)| wins.chunks(PIECE).map(move |c| (p, c)))
        .collect();
    let format = |(p, wins): (&Panel, &[GarudWindow])| {
        let mut s = Vec::with_capacity(64 * wins.len());
        for w in wins {
            // Writing into a Vec cannot fail.
            write!(
                s,
                "{}\t{}\t{}\t{}",
                p.chrom, p.pos[w.first], p.pos[w.last], w.haplotypes
            )
            .unwrap();
            for x in [w.h1, w.h12, w.h123, w.h2_h1] {
                s.push(b'\t');
                fixed6(&mut s, x);
            }
            s.push(b'\n');
        }
        String::from_utf8(s).expect("a chromosome name and numbers")
    };
    let texts: Vec<String> = if threads <= 1 || pieces.len() <= 1 {
        pieces.iter().map(|&x| format(x)).collect()
    } else {
        let next = std::sync::atomic::AtomicUsize::new(0);
        let slots: Vec<std::sync::Mutex<String>> =
            pieces.iter().map(|_| Default::default()).collect();
        std::thread::scope(|sc| {
            for _ in 0..threads.min(pieces.len()) {
                sc.spawn(|| {
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&piece) = pieces.get(i) else { break };
                        *slots[i].lock().unwrap() = format(piece);
                    }
                });
            }
        });
        slots.into_iter().map(|m| m.into_inner().unwrap()).collect()
    };
    let mut s = String::with_capacity(
        GARUD_HEADER.len() + 1 + texts.iter().map(String::len).sum::<usize>(),
    );
    s.push_str(GARUD_HEADER);
    s.push('\n');
    for t in texts {
        s.push_str(&t);
    }
    s
}

/// Rows formatted (and, for BGZF, compressed) per piece; pieces count from a
/// chromosome's first scored site, so the bytes do not depend on threads.
pub const PIECE: usize = 1 << 12;

/// The output file of each statistic in `stats`, in order. `out` is a prefix:
/// statistic `s` is written to `<out>.<s>.out`, as selscan does, or
/// `<out>.<s>.out.gz` with `gzip`. A name that already ends in `.out` or
/// `.out.gz` is used as given while one statistic runs, so `--out
/// panel.ihs.out` keeps working; with several it is an error. An existing
/// special file such as `/dev/null` takes every statistic's output. Whether
/// a named file is compressed follows its name (see `is_gzip_name`).
pub fn output_paths(out: &str, stats: &[&str], gzip: bool) -> Result<Vec<String>, String> {
    if gzip && out.ends_with(".out") {
        return Err(format!(
            "--out {out} names a plain file, but --gzip was given. Name it {out}.gz"
        ));
    }
    if is_special(out) {
        return Ok(vec![out.to_string(); stats.len()]);
    }
    // A prefix without a name gives hidden files, .ihs.out in the directory.
    if out.is_empty() || out.ends_with(['/', std::path::MAIN_SEPARATOR]) {
        return Err(format!(
            "--out {out:?} has no file name. Give a prefix, e.g. --out {out}houki"
        ));
    }
    if out.ends_with(".out") || out.ends_with(".out.gz") {
        return match stats {
            [_] => Ok(vec![out.to_string()]),
            _ => Err(format!(
                "--out {out} names one file, but {} statistics were requested. \
                 Give a prefix, e.g. --out {}",
                stats.len(),
                out.trim_end_matches(".gz").trim_end_matches(".out")
            )),
        };
    }
    let ext = if gzip { "out.gz" } else { "out" };
    Ok(stats.iter().map(|s| format!("{out}.{s}.{ext}")).collect())
}

/// The normalised output of `out_file`, as selscan names it:
/// `<file>.<bins>bins.norm`, with `.gz` after it when `out_file` is
/// compressed (`x.ihs.out.gz` -> `x.ihs.out.100bins.norm.gz`). A special file
/// such as `/dev/null` takes the normalised output too.
pub fn norm_path(out_file: &str, bins: usize) -> String {
    norm_path_named(out_file, &format!("{bins}bins.norm"))
}

/// The normalised XP-EHH output, as selscan norm --xpehh names it:
/// `<file>.norm` (one bin, so no count in the name).
pub fn xp_norm_path(out_file: &str) -> String {
    norm_path_named(out_file, "norm")
}

/// The iHH12 output normalised with `--density-norm`:
/// `<file>.density.norm`, so that it is not taken for selscan's `.norm`.
pub fn density_norm_path(out_file: &str) -> String {
    norm_path_named(out_file, "density.norm")
}

fn norm_path_named(out_file: &str, suffix: &str) -> String {
    if is_special(out_file) {
        return out_file.to_string();
    }
    match out_file.strip_suffix(".gz") {
        Some(stem) => format!("{stem}.{suffix}.gz"),
        None => format!("{out_file}.{suffix}"),
    }
}

/// Whether output named `path` is written compressed: a `.gz` name, or a
/// special file when `--gzip` was given.
pub fn is_gzip_name(path: &str, gzip: bool) -> bool {
    path.ends_with(".gz") || gzip
}

/// Most bytes of text per BGZF block, as htslib (BGZF_BLOCK_SIZE).
const BGZF_BLOCK: usize = 0xff00;

/// The empty block that ends a BGZF file, so readers can tell it is whole.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// `text` as BGZF blocks (the format of bgzip: gzip members of at most 64 KB
/// with their size in a `BC` extra field), so `zcat` reads the output and
/// `tabix` can index it. Each block stands alone, so pieces of a file can
/// be compressed in parallel and concatenated; end the file with `BGZF_EOF`.
pub fn bgzf(text: &[u8]) -> Vec<u8> {
    use flate2::{Compression, write::DeflateEncoder};
    let mut out = Vec::with_capacity(text.len() / 3 + 64);
    for chunk in text.chunks(BGZF_BLOCK) {
        let mut e = DeflateEncoder::new(Vec::new(), Compression::new(6));
        e.write_all(chunk).unwrap();
        let mut data = e.finish().unwrap();
        // A block must fit in 64 KB; text that does not compress is stored.
        if data.len() + 26 > 1 << 16 {
            let mut e = DeflateEncoder::new(Vec::new(), Compression::none());
            e.write_all(chunk).unwrap();
            data = e.finish().unwrap();
        }
        let mut crc = flate2::Crc::new();
        crc.update(chunk);
        let bsize = (data.len() + 25) as u16; // the block's size, less one
        out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0]);
        out.extend_from_slice(&[0x42, 0x43, 0x02, 0]);
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&data);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(chunk.len() as u32).to_le_bytes());
    }
    out
}

/// How floats are written into outputs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FloatFormat {
    /// Six decimals, as std's `{:.6}`: houki's format since it began
    /// (written by `fixed6`).
    Fixed6,
}

/// Rows of tab-separated cells in a buffer: integers through itoa (the same
/// digits as `{}`, 17% faster on real rows), floats in a `FloatFormat`.
pub struct Cells {
    out: Vec<u8>,
    ints: itoa::Buffer,
    floats: FloatFormat,
    /// No tab before the next cell.
    line_start: bool,
}

impl Cells {
    pub fn new(capacity: usize, floats: FloatFormat) -> Cells {
        Cells {
            out: Vec::with_capacity(capacity),
            ints: itoa::Buffer::new(),
            floats,
            line_start: true,
        }
    }

    fn sep(&mut self) {
        if !self.line_start {
            self.out.push(b'\t');
        }
        self.line_start = false;
    }

    pub fn text(&mut self, s: &str) -> &mut Cells {
        self.sep();
        self.out.extend_from_slice(s.as_bytes());
        self
    }

    pub fn int<I: itoa::Integer>(&mut self, n: I) -> &mut Cells {
        self.sep();
        self.out.extend_from_slice(self.ints.format(n).as_bytes());
        self
    }

    pub fn float(&mut self, x: f64) -> &mut Cells {
        self.sep();
        // A negative zero is written as zero: `-0.0 + 0.0` is `0.0`, and
        // every other value is left as it is.
        let x = x + 0.0;
        match self.floats {
            FloatFormat::Fixed6 => fixed6(&mut self.out, x),
        }
        self
    }

    pub fn end_row(&mut self) {
        self.out.push(b'\n');
        self.line_start = true;
    }

    pub fn into_bytes(self) -> Vec<u8> {
        self.out
    }
}

/// Write the rows of every panel to `w`, in panel order, and return how many
/// rows were written. `lens[k]` is the number of results for panel `k`, and
/// `format(k, lo, hi)` returns the text of results `lo..hi` of panel `k` and
/// how many rows it holds.
///
/// Rows are formatted in parallel, a window of slices at a time, and written
/// in order; while this thread writes one window, the workers format the
/// next, so formatting and writing overlap (genome at 44 threads: the write
/// itself is ~0.4 s of one thread copying 1 GB). Two windows bound the text
/// held in memory.
pub fn write_ordered<W, F>(
    w: &mut W,
    lens: &[usize],
    threads: usize,
    format: F,
) -> std::io::Result<usize>
where
    W: Write,
    F: Fn(usize, usize, usize) -> (Vec<u8>, usize) + Sync,
{
    ordered_windows(w, lens, threads, false, format)
}

/// `write_ordered` on at most `threads` threads, this one among them: it
/// writes a window and then formats slices of the next with the others.
pub fn write_ordered_within<W, F>(
    w: &mut W,
    lens: &[usize],
    threads: usize,
    format: F,
) -> std::io::Result<usize>
where
    W: Write,
    F: Fn(usize, usize, usize) -> (Vec<u8>, usize) + Sync,
{
    ordered_windows(w, lens, threads.max(1), true, format)
}

/// Both of the above: `threads` workers beside this thread, or with
/// `within` one fewer and this thread as a worker between its writes.
fn ordered_windows<W, F>(
    w: &mut W,
    lens: &[usize],
    threads: usize,
    within: bool,
    format: F,
) -> std::io::Result<usize>
where
    W: Write,
    F: Fn(usize, usize, usize) -> (Vec<u8>, usize) + Sync,
{
    let pieces: Vec<(usize, usize, usize)> = lens
        .iter()
        .enumerate()
        .flat_map(|(k, &len)| {
            (0..len)
                .step_by(PIECE)
                .map(move |s| (k, s, (s + PIECE).min(len)))
        })
        .collect();
    let mut written = 0usize;
    // Text of the window formatted last, written while the next is formatted.
    let mut ready: Vec<(Vec<u8>, usize)> = Vec::new();
    let mut put = |w: &mut W, ready: Vec<(Vec<u8>, usize)>| -> std::io::Result<()> {
        for (bytes, rows) in ready {
            w.write_all(&bytes)?;
            written += rows;
        }
        Ok(())
    };
    for window in pieces.chunks(2 * threads) {
        let next = std::sync::atomic::AtomicUsize::new(0);
        let bufs: Vec<std::sync::Mutex<(Vec<u8>, usize)>> =
            window.iter().map(|_| Default::default()).collect();
        let work = || {
            loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= window.len() {
                    break;
                }
                let (k, lo, hi) = window[i];
                *bufs[i].lock().unwrap() = format(k, lo, hi);
            }
        };
        let wrote = std::thread::scope(|sc| {
            for _ in 0..(threads - within as usize).min(window.len()) {
                sc.spawn(work);
            }
            let wrote = put(w, std::mem::take(&mut ready));
            if within {
                work();
            }
            wrote
        });
        wrote?;
        ready = bufs.into_iter().map(|b| b.into_inner().unwrap()).collect();
    }
    put(w, ready)?;
    Ok(written)
}

/// Bytes for several files, written in sequence order whatever order they
/// arrive in. Workers `push` a chunk's bytes,
/// one part per file, under its sequence number; one thread `run`s the
/// writes; `pace` holds a worker back while more than `cap` bytes wait.
/// Chunks are taken in sequence order, so the chunk the writer waits for is
/// always already being scanned, and a worker held back never blocks it.
///
/// The writer runs until `close`. Hold a `CloseOnDrop` while chunks are
/// produced, so that it is closed when a producer panics too: otherwise the
/// writer, and whoever waits for it, would wait for ever.
pub struct Ordered {
    state: std::sync::Mutex<Waiting>,
    /// The writer waits here for the next chunk.
    arrived: std::sync::Condvar,
    /// Workers wait here for the buffer to drain.
    drained: std::sync::Condvar,
    cap: usize,
}

/// Closes an `Ordered` when dropped, on unwinding too.
pub struct CloseOnDrop<'a>(pub &'a Ordered);

impl Drop for CloseOnDrop<'_> {
    fn drop(&mut self) {
        self.0.close();
    }
}

#[derive(Default)]
struct Waiting {
    /// By sequence number: the first file, and a part for it and each of
    /// those after it.
    pending: std::collections::BTreeMap<usize, (usize, Vec<Vec<u8>>)>,
    bytes: usize,
    peak: usize,
    closed: bool,
    failed: bool,
}

impl Ordered {
    pub fn new(cap: usize) -> Ordered {
        Ordered {
            state: Default::default(),
            arrived: Default::default(),
            drained: Default::default(),
            cap,
        }
    }

    /// Chunk `seq`'s bytes, one part per file from file `first` on.
    pub fn push(&self, seq: usize, first: usize, parts: Vec<Vec<u8>>) {
        let n: usize = parts.iter().map(Vec::len).sum();
        let mut st = self.state.lock().unwrap();
        st.bytes += n;
        st.peak = st.peak.max(st.bytes);
        st.pending.insert(seq, (first, parts));
        self.arrived.notify_one();
    }

    /// Wait while more than the cap is buffered; false once writing failed.
    pub fn pace(&self) -> bool {
        let mut st = self.state.lock().unwrap();
        while st.bytes > self.cap && !st.failed {
            st = self.drained.wait(st).unwrap();
        }
        !st.failed
    }

    /// No more chunks will come. Also after a worker panicked with the
    /// state locked: the writer must still be told.
    pub fn close(&self) {
        self.state
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .closed = true;
        self.arrived.notify_all();
    }

    /// Write chunk 0, 1, 2, ... to `files` as each can be, until closed.
    /// Returns the most bytes that waited at once.
    pub fn run<W: Write>(&self, files: &mut [W]) -> std::io::Result<usize> {
        let mut next = 0usize;
        loop {
            let parts = {
                let mut st = self.state.lock().unwrap();
                loop {
                    if let Some(p) = st.pending.remove(&next) {
                        break Some(p);
                    }
                    if st.closed {
                        break None;
                    }
                    st = self.arrived.wait(st).unwrap();
                }
            };
            let Some((first, parts)) = parts else {
                return Ok(self.state.lock().unwrap().peak);
            };
            let n: usize = parts.iter().map(Vec::len).sum();
            for (f, b) in files[first..].iter_mut().zip(&parts) {
                if let Err(e) = f.write_all(b) {
                    self.state.lock().unwrap().failed = true;
                    self.drained.notify_all();
                    return Err(e);
                }
            }
            self.state.lock().unwrap().bytes -= n;
            self.drained.notify_all();
            next += 1;
        }
    }
}

/// What a statistic writes, one impl per family (iHS and nSL, XP-EHH and
/// XP-nSL, iHH12, unphased iHS and nSL; `Stat::output` picks one): which
/// loci, the columns of a row, and what normalisation keeps and
/// standardises. Rows are formatted from the kept values (`Ihh`), so a
/// plain row and its normalised row have the same columns.
pub trait Output: Sync {
    /// Its name in file names and in the score column ("ihs", "xpnsl").
    fn name(&self) -> &'static str;
    /// The plain layout's columns.
    fn plain_header(&self) -> String;
    /// The detail layout's extra columns, each after a tab.
    fn detail_header(&self) -> &'static str;
    /// Whether a locus is written: both iHH positive (a log ratio) and not
    /// cut short.
    fn written(&self, l: &Locus) -> bool {
        l.reported()
    }
    /// What normalisation keeps of a written locus: the two values of its
    /// plain columns before the score.
    fn kept(&self, l: &Locus) -> Ihh {
        Ihh {
            ihh1: l.ihh1(),
            ihh0: l.ihh0(),
        }
    }
    /// The score of a kept locus: log10(ihh1 / ihh0).
    fn score(&self, k: Ihh) -> f64 {
        (k.ihh1 / k.ihh0).log10()
    }
    /// The plain columns of site `s`, from its kept values and their
    /// `score`; the row stays open.
    fn columns(&self, c: &mut Cells, p: &Panel, s: usize, k: Ihh, score: f64);
    /// The detail layout's extra columns: iHH of each side of each allele.
    fn detail(&self, c: &mut Cells, l: &Locus) {
        c.float(l.ihh1_left)
            .float(l.ihh1_right)
            .float(l.ihh0_left)
            .float(l.ihh0_right);
    }
    /// Bytes a row takes, about (buffer sizes).
    fn row_bytes(&self) -> usize {
        120
    }

    /// The header of its output.
    fn header(&self, layout: IhsLayout) -> String {
        match layout {
            IhsLayout::Detail => self.plain_header() + self.detail_header(),
            IhsLayout::Plain => self.plain_header(),
        }
    }
    /// How its normalised output is laid out and marked.
    fn norm(&self) -> NormFormat {
        NormFormat::of(self.name())
    }
}

/// iHS ("ihs") and nSL ("nsl"): chr, id, pos, freq, ihh1, ihh0 and the
/// score; the iHH columns keep their names in nSL's output, as selscan's.
pub struct IhsOutput(&'static str);
pub const IHS: IhsOutput = IhsOutput("ihs");
pub const NSL: IhsOutput = IhsOutput("nsl");

impl Output for IhsOutput {
    fn name(&self) -> &'static str {
        self.0
    }
    fn plain_header(&self) -> String {
        format!("chr\tid\tpos\tfreq\tihh1\tihh0\t{}", self.0)
    }
    fn detail_header(&self) -> &'static str {
        "\tihh1_left\tihh1_right\tihh0_left\tihh0_right"
    }
    fn columns(&self, c: &mut Cells, p: &Panel, s: usize, k: Ihh, score: f64) {
        freq_columns(c, p, s, k, score);
    }
}

/// chr, id, pos, freq, `k`'s two values and `score`; the row stays open.
fn freq_columns(c: &mut Cells, p: &Panel, s: usize, k: Ihh, score: f64) {
    c.text(&p.chrom)
        .int(p.first_id + s)
        .int(p.pos[s])
        .float(p.n1[s] as f64 / p.m as f64)
        .float(k.ihh1)
        .float(k.ihh0)
        .float(score);
}

/// XP-EHH and XP-nSL, as selscan's: chr, id, pos, gpos, p1, ihh1, p2, ihh2,
/// xpehh (sL1, sL2, xpnsl for XP-nSL: mean shared length in sites), 1 the
/// population studied and 2 the reference. gpos is the site's position in
/// the distance's units (Mb, or cM with a map), p1 and p2 the frequency of
/// allele 1 in each population, ihh1 and ihh2 a `Locus`'s allele 1 and
/// allele 0 sides.
pub struct XpOutput {
    name: &'static str,
    /// The iHH columns' stem: "ihh" or "sL".
    value: &'static str,
    detail: &'static str,
}
pub const XPEHH: XpOutput = XpOutput {
    name: "xpehh",
    value: "ihh",
    detail: "\tihh1_left\tihh1_right\tihh2_left\tihh2_right",
};
pub const XPNSL: XpOutput = XpOutput {
    name: "xpnsl",
    value: "sL",
    detail: "\tsL1_left\tsL1_right\tsL2_left\tsL2_right",
};

impl Output for XpOutput {
    fn name(&self) -> &'static str {
        self.name
    }
    fn plain_header(&self) -> String {
        let (v, name) = (self.value, self.name);
        format!("chr\tid\tpos\tgpos\tp1\t{v}1\tp2\t{v}2\t{name}")
    }
    fn detail_header(&self) -> &'static str {
        self.detail
    }
    fn columns(&self, c: &mut Cells, p: &Panel, s: usize, k: Ihh, score: f64) {
        let split = p.split.expect("XP-EHH reads two populations");
        let ones_a = p.ones_below(s, split);
        let gpos = p.genetic.as_ref().map_or(p.coord[s], |g| g[s]);
        c.text(&p.chrom)
            .int(p.first_id + s)
            .int(p.pos[s])
            .float(gpos)
            .float(ones_a as f64 / split as f64)
            .float(k.ihh1)
            .float((p.n1[s] - ones_a) as f64 / (p.m - split) as f64)
            .float(k.ihh0)
            .float(score);
    }
    fn row_bytes(&self) -> usize {
        130
    }
}

/// Rsb: chr, id, pos, p1, p2, ines1, ines2, rsb, 1 the population studied
/// and 2 the reference; p1 and p2 the frequency of allele 1 in each, ines1
/// and ines2 a `Locus`'s allele 1 and allele 0 sides, and rsb = ln(ines1 /
/// ines2), as rehh's `ines2rsb`. Written where both INES are positive (rehh
/// leaves the others NA) and the locus is not cut short.
pub struct RsbOutput;
pub const RSB: RsbOutput = RsbOutput;

impl Output for RsbOutput {
    fn name(&self) -> &'static str {
        "rsb"
    }
    fn plain_header(&self) -> String {
        "chr\tid\tpos\tp1\tp2\tines1\tines2\trsb".into()
    }
    fn detail_header(&self) -> &'static str {
        "\tines1_left\tines1_right\tines2_left\tines2_right"
    }
    fn score(&self, k: Ihh) -> f64 {
        (k.ihh1 / k.ihh0).ln()
    }
    fn columns(&self, c: &mut Cells, p: &Panel, s: usize, k: Ihh, score: f64) {
        let split = p.split.expect("Rsb reads two populations");
        let ones_a = p.ones_below(s, split);
        c.text(&p.chrom)
            .int(p.first_id + s)
            .int(p.pos[s])
            .float(ones_a as f64 / split as f64)
            .float((p.n1[s] - ones_a) as f64 / (p.m - split) as f64)
            .float(k.ihh1)
            .float(k.ihh0)
            .float(score);
    }
}

/// iHH12, as selscan --ihh12: chr, id, pos, freq (of allele 1), ihh12;
/// detail adds its left and right parts. Every locus not cut short is
/// written, iHH12 0 included.
pub struct Ihh12Output;
pub const IHH12: Ihh12Output = Ihh12Output;

impl Output for Ihh12Output {
    fn name(&self) -> &'static str {
        "ihh12"
    }
    fn plain_header(&self) -> String {
        "chr\tid\tpos\tfreq\tihh12".into()
    }
    fn detail_header(&self) -> &'static str {
        "\tihh12_left\tihh12_right"
    }
    fn written(&self, l: &Locus) -> bool {
        !l.truncated
    }
    fn score(&self, k: Ihh) -> f64 {
        k.ihh1
    }
    fn columns(&self, c: &mut Cells, p: &Panel, s: usize, k: Ihh, _score: f64) {
        c.text(&p.chrom)
            .int(p.first_id + s)
            .int(p.pos[s])
            .float(p.n1[s] as f64 / p.m as f64)
            .float(k.ihh1);
    }
    fn detail(&self, c: &mut Cells, l: &Locus) {
        c.float(l.ihh1_left).float(l.ihh1_right);
    }
    fn row_bytes(&self) -> usize {
        80
    }
}

/// Unphased iHS ("ihs") or nSL ("nsl"), as selscan writes them
/// (`Locus::unphased`): the columns of iHS, whose ihh1 and ihh0 hold
/// log10(iHH / ciHH) of the homozygous-derived and -ancestral classes, and
/// the score; detail adds those four integrals, iHH and ciHH of genotypes 2
/// and 0 (selscan has no detail layout for unphased data). A locus is
/// written when not cut short and none of its integrals is 0.
pub struct UnphasedOutput(&'static str);
pub const UNPHASED_IHS: UnphasedOutput = UnphasedOutput("ihs");
pub const UNPHASED_NSL: UnphasedOutput = UnphasedOutput("nsl");

impl Output for UnphasedOutput {
    fn name(&self) -> &'static str {
        self.0
    }
    fn plain_header(&self) -> String {
        IhsOutput(self.0).plain_header()
    }
    fn detail_header(&self) -> &'static str {
        "\thom2_ihh\thom2_cihh\thom0_ihh\thom0_cihh"
    }
    fn written(&self, l: &Locus) -> bool {
        l.unphased_scores().is_some()
    }
    fn kept(&self, l: &Locus) -> Ihh {
        let (ihh1, ihh0) = l.unphased_scores().expect("written");
        Ihh { ihh1, ihh0 }
    }
    fn score(&self, k: Ihh) -> f64 {
        Locus::unphased_score((k.ihh1, k.ihh0))
    }
    fn columns(&self, c: &mut Cells, p: &Panel, s: usize, k: Ihh, score: f64) {
        freq_columns(c, p, s, k, score);
    }
}

/// The output of a statistic named `stat` in a file (`houki norm`): the
/// phased one, whose plain columns unphased data share.
pub fn output_named(stat: &str) -> Option<&'static dyn Output> {
    Some(match stat {
        "ihs" => &IHS,
        "nsl" => &NSL,
        "xpehh" => &XPEHH,
        "xpnsl" => &XPNSL,
        "rsb" => &RSB,
        "ihh12" => &IHH12,
        _ => return None,
    })
}

/// Rows for sites `lo..hi` of one chromosome, and how many there are: each
/// locus `o` writes at a core (`Panel::is_core`), in layout `layout`.
pub fn format_rows<R: Loci + ?Sized>(
    o: &dyn Output,
    p: &Panel,
    results: &R,
    lo: usize,
    hi: usize,
    layout: IhsLayout,
) -> (Vec<u8>, usize) {
    let mut c = Cells::new((hi - lo) * o.row_bytes(), FloatFormat::Fixed6);
    let mut rows = 0;
    for s in lo..hi {
        let l = results.locus(s);
        if !o.written(&l) || !p.is_core(s) {
            continue;
        }
        let k = o.kept(&l);
        o.columns(&mut c, p, s, k, o.score(k));
        if layout == IhsLayout::Detail {
            o.detail(&mut c, &l);
        }
        c.end_row();
        rows += 1;
    }
    (c.into_bytes(), rows)
}

/// Column names of a normalised output, as `selscan norm`'s: the plain
/// columns, `norm_<stat>`, `crit`.
pub fn norm_header(o: &dyn Output, method: NormMethod) -> String {
    format!(
        "{}\tnorm_{}\tcrit{}",
        o.plain_header(),
        o.name(),
        method.extra_header()
    )
}

/// Rows `lo..hi` of the normalised output, from what normalisation kept
/// (`kept[s]`, `Ihh::NONE` where nothing was written), as selscan norm
/// writes them: the plain columns, the normalised score, and crit
/// (`NormFormat::crit`). The score is binned by frequency where `o.norm()`
/// says so, otherwise in the one genome-wide bin; as in selscan, a locus in
/// a bin of fewer than `MIN_PER_BIN` is left out. With `density`
/// (`--density-norm`, iHH12), the score standardised is
/// `density[s - p.score.start]`. Each normalised score written goes to
/// `seen` too.
#[allow(clippy::too_many_arguments)]
pub fn format_norm_rows(
    o: &dyn Output,
    p: &Panel,
    kept: &[Ihh],
    lo: usize,
    hi: usize,
    bins: &Bins,
    cutoffs: (f64, f64),
    density: Option<&[f64]>,
    mut seen: impl FnMut(f64),
) -> (Vec<u8>, usize) {
    let format = o.norm();
    let mut c = Cells::new((hi - lo) * o.row_bytes(), FloatFormat::Fixed6);
    let mut rows = 0;
    for s in lo..hi {
        let k = kept[s];
        if !k.written() {
            continue;
        }
        let freq = if format.by_freq {
            p.n1[s] as f64 / p.m as f64
        } else {
            0.0
        };
        let score = o.score(k);
        let x = density.map_or(score, |y| y[s - p.score.start]);
        let Some((z, true)) = bins.normalise(freq, x) else {
            continue;
        };
        seen(z);
        o.columns(&mut c, p, s, k, score);
        c.float(z).int(format.crit(z, cutoffs));
        let (lp, adj) = bins.p_columns(z);
        for v in [lp, adj].into_iter().flatten() {
            c.float(v);
        }
        c.end_row();
        rows += 1;
    }
    (c.into_bytes(), rows)
}

/// Why scored sites were not written, per chromosome: the counts of the
/// output filter (`Locus::reported`).
pub struct Unwritten {
    /// (chrom, scored sites, written, at a sequence end, zero iHH).
    pub chroms: Vec<(String, usize, usize, usize, usize)>,
    /// Put before the summary ("nsl: "), when a run has several statistics.
    pub label: String,
    /// A locus that crossed a gap over --max-gap is counted with those at a
    /// sequence end (XP-EHH).
    pub gaps: bool,
}

impl Unwritten {
    pub fn count<R: Loci>(panels: &[Panel], all: &[R]) -> Unwritten {
        let chroms = panels
            .iter()
            .zip(all)
            .map(|(p, res)| {
                let res = || {
                    p.score
                        .clone()
                        .filter(|&s| p.is_core(s))
                        .map(|s| res.locus(s))
                };
                let end = res().filter(|r| r.truncated).count();
                let zero = res().filter(|r| !r.truncated && !r.reported()).count();
                let n = p.cores();
                (p.chrom.clone(), n, n - end - zero, end, zero)
            })
            .collect();
        Unwritten {
            chroms,
            label: String::new(),
            gaps: false,
        }
    }

    /// The same, its summary led by `label`.
    pub fn named(mut self, label: &str) -> Unwritten {
        self.label = label.to_string();
        self
    }
}

impl Unwritten {
    /// Loci not written, over every chromosome: (at a sequence end or past
    /// --max-gap, zero iHH).
    pub fn totals(&self) -> (usize, usize) {
        (
            self.chroms.iter().map(|c| c.3).sum(),
            self.chroms.iter().map(|c| c.4).sum(),
        )
    }
}

impl Report for Unwritten {
    fn detail(&self) -> Option<(String, Table)> {
        let mut t = Table::new(&["chrom", "sites", "written", "at_sequence_end", "zero_ihh"]);
        for (chrom, sites, wrote, end, zero) in &self.chroms {
            let counts = [sites, wrote, end, zero].map(|n| n.to_string());
            t.row(std::iter::once(chrom.clone()).chain(counts));
        }
        let title = format!(
            "{}sites not written, per chromosome (at_sequence_end: EHH had not \
             decayed when a sequence end was reached)",
            self.label
        );
        Some((title, t))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A score of negative zero (unphased iHS where both integrals are 0)
    /// has no sign in the output; other values keep theirs.
    #[test]
    fn a_negative_zero_is_written_without_its_sign() {
        let mut cells = Cells::new(64, FloatFormat::Fixed6);
        cells.float(-0.0).float(0.0).float(-1.5).float(2.25);
        cells.end_row();
        assert_eq!(
            cells.into_bytes(),
            b"0.000000\t0.000000\t-1.500000\t2.250000\n"
        );
    }

    /// Workers take chunks in order, finish them in a scrambled order (each
    /// sleeps a different time), and push them; with a cap of one chunk most
    /// of them are held back. The files still come out in sequence order.
    #[test]
    fn ordered_writes_in_sequence_whatever_the_arrival_order() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let n = 200;
        let part = |t: usize, f: usize| format!("{f}:{t};").into_bytes();
        for cap in [0, 16, usize::MAX] {
            let ordered = Ordered::new(cap);
            let next = AtomicUsize::new(0);
            let mut files = vec![Vec::new(), Vec::new()];
            let peak = std::thread::scope(|sc| {
                let writer = sc.spawn(|| ordered.run(&mut files));
                std::thread::scope(|workers| {
                    for _ in 0..8 {
                        workers.spawn(|| {
                            while ordered.pace() {
                                let t = next.fetch_add(1, Ordering::Relaxed);
                                if t >= n {
                                    break;
                                }
                                let us = (t * 7919 % 13) as u64 * 50;
                                std::thread::sleep(std::time::Duration::from_micros(us));
                                ordered.push(t, 0, vec![part(t, 0), part(t, 1)]);
                            }
                        });
                    }
                });
                ordered.close();
                writer.join().unwrap().unwrap()
            });
            for (f, got) in files.iter().enumerate() {
                let want: Vec<u8> = (0..n).flat_map(|t| part(t, f)).collect();
                assert_eq!(got, &want, "cap {cap}, file {f}");
            }
            assert!(peak > 0);
        }
    }

    /// A file that cannot be written stops the writer, and `pace` tells the
    /// workers to stop.
    #[test]
    fn ordered_stops_when_a_write_fails() {
        struct Full;
        impl Write for Full {
            fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
                Err(std::io::Error::other("disk full"))
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let ordered = Ordered::new(0);
        let mut files = [Full];
        std::thread::scope(|sc| {
            let writer = sc.spawn(|| ordered.run(&mut files));
            ordered.push(0, 0, vec![b"x".to_vec()]);
            let e = writer.join().unwrap().unwrap_err();
            assert!(e.to_string().contains("disk full"));
        });
        assert!(!ordered.pace());
    }

    #[test]
    fn output_names_follow_the_prefix_rule() {
        let one = |out: &str| output_paths(out, &["ihs"], false).unwrap();
        assert_eq!(one("panel"), ["panel.ihs.out"]);
        assert_eq!(one("runs/panel"), ["runs/panel.ihs.out"]);
        // A file name, as before the prefix existed, is used as given.
        assert_eq!(one("panel.ihs.out"), ["panel.ihs.out"]);
        assert_eq!(one("x.t4.houki.out"), ["x.t4.houki.out"]);
        // So is an existing special file.
        #[cfg(unix)]
        assert_eq!(one("/dev/null"), ["/dev/null"]);
        // Anything else is a prefix, even with a dot in it.
        assert_eq!(one("out.ihs"), ["out.ihs.ihs.out"]);
        // Several statistics need a prefix.
        assert_eq!(
            output_paths("panel", &["ihs", "nsl"], false).unwrap(),
            ["panel.ihs.out", "panel.nsl.out"]
        );
        assert!(output_paths("panel.ihs.out", &["ihs", "nsl"], false).is_err());
        #[cfg(unix)]
        assert_eq!(
            output_paths("/dev/null", &["ihs", "nsl"], false).unwrap(),
            ["/dev/null", "/dev/null"]
        );
    }

    #[test]
    fn gzip_names() {
        let gz = |out: &str| output_paths(out, &["ihs"], true);
        assert_eq!(gz("panel").unwrap(), ["panel.ihs.out.gz"]);
        assert_eq!(gz("panel.ihs.out.gz").unwrap(), ["panel.ihs.out.gz"]);
        // A .out.gz name is compressed without --gzip; a .out name with it
        // is a contradiction.
        let plain = output_paths("panel.ihs.out.gz", &["ihs"], false).unwrap();
        assert!(is_gzip_name(&plain[0], false));
        assert!(gz("panel.ihs.out").is_err());
        assert!(!is_gzip_name("panel.ihs.out", false));
        assert!(is_gzip_name("/dev/null", true));
    }

    /// The BGZF blocks of `data`: (BSIZE + 1 from the header, block length).
    fn blocks(data: &[u8]) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        let mut at = 0;
        while at < data.len() {
            let b = &data[at..];
            assert_eq!(&b[..4], [0x1f, 0x8b, 8, 4], "gzip with FEXTRA at {at}");
            assert_eq!(&b[10..14], [6, 0, b'B', b'C'], "BC field at {at}");
            let bsize = u16::from_le_bytes([b[16], b[17]]) as usize + 1;
            out.push((bsize, bsize.min(b.len())));
            at += bsize;
        }
        assert_eq!(at, data.len(), "blocks end where the data ends");
        out
    }

    #[test]
    fn bgzf_round_trips_in_blocks() {
        use flate2::read::MultiGzDecoder;
        use std::io::Read;
        let mut rng = 1u64;
        let mut noise = || {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (rng >> 56) as u8
        };
        let text: Vec<u8> = (0..200_000).map(|i| b"0123456789\t\n"[i % 12]).collect();
        let random: Vec<u8> = (0..150_000).map(|_| noise()).collect();
        for data in [&b""[..], b"chr\tid\n", &text, &random] {
            let z = bgzf(data);
            let n = blocks(&z).len();
            assert_eq!(n, data.len().div_ceil(BGZF_BLOCK), "{} bytes", data.len());
            // Pieces concatenate, and the EOF block ends them.
            let file = [z.clone(), z, BGZF_EOF.to_vec()].concat();
            blocks(&file);
            let mut back = Vec::new();
            MultiGzDecoder::new(&file[..])
                .read_to_end(&mut back)
                .unwrap();
            assert_eq!(back, [data, data].concat());
        }
        // The EOF block is itself one empty BGZF block.
        assert_eq!(blocks(&BGZF_EOF), [(28, 28)]);
    }

    #[test]
    fn rows_are_written_in_order_at_any_thread_count() {
        // Several pieces per panel, an empty panel, and a format that drops
        // rows, so both the order and the row count are exercised.
        let lens = [3 * PIECE + 17, 0, PIECE, 5];
        let format = |k: usize, lo: usize, hi: usize| {
            let mut out = Vec::new();
            let mut rows = 0;
            for s in (lo..hi).filter(|s| s % 3 != 0) {
                writeln!(out, "{k}\t{s}").unwrap();
                rows += 1;
            }
            (out, rows)
        };
        let mut want = Vec::new();
        let mut want_rows = 0;
        for (k, &len) in lens.iter().enumerate() {
            let (bytes, rows) = format(k, 0, len);
            want.extend_from_slice(&bytes);
            want_rows += rows;
        }
        for threads in [1, 2, 7] {
            let mut got = Vec::new();
            let rows = write_ordered(&mut got, &lens, threads, format).unwrap();
            assert_eq!(rows, want_rows);
            assert!(got == want, "{threads} threads");
            got.clear();
            let rows = write_ordered_within(&mut got, &lens, threads, format).unwrap();
            assert_eq!(rows, want_rows);
            assert!(got == want, "within {threads} threads");
        }
    }
}
