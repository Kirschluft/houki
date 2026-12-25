//! Window summaries of normalised iHS, as `selscan norm --bp-win` (v3.2.0,
//! `analyzeIHSBPWindows`), with signed fractions, sliding windows and more
//! statistics per window.

use super::norm::quantile;
use crate::output::{Cells, FloatFormat};
use crate::textio::Table;
use std::collections::VecDeque;

/// How windows are laid and ranked.
#[derive(Clone, Copy, Debug)]
pub struct WindowSpec {
    /// Window length in bp (selscan `--winsize`, 100000).
    pub size: u64,
    /// Distance between window starts; `size` tiles as selscan does,
    /// smaller overlaps.
    pub step: u64,
    /// The first window starts at 1 + offset (selscan `--win-offset`).
    pub offset: u64,
    /// Windows with fewer loci are written but not ranked (`--min-snps`, 10).
    pub min_snps: usize,
    /// SNP-count quantile bins windows are ranked within (`--qbins`, 10).
    pub qbins: usize,
    /// A locus is extreme at |norm_ihs| >= this (`--win-crit`); None takes
    /// the normalisation's own cutoffs (`--crit-val`, `--crit-percent`).
    pub crit: Option<f64>,
}

impl WindowSpec {
    /// (lower, upper): a locus is positive at or above `upper`, negative at
    /// or below `lower`, extreme if either.
    pub fn cutoffs(&self, norm_cutoffs: (f64, f64)) -> (f64, f64) {
        self.crit.map_or(norm_cutoffs, |x| (-x, x))
    }
}

/// One window and what its loci add up to.
#[derive(Clone, Debug)]
pub struct Window {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub n: usize,
    pub n_extreme: usize,
    pub n_pos: usize,
    pub n_neg: usize,
    sum: f64,
    sum_sq: f64,
    sum_abs: f64,
    pub min: f64,
    pub max: f64,
    /// The locus with the largest |norm_ihs|, and that value.
    pub peak_pos: u64,
    pub peak_abs: f64,
    /// The locus with the value `max`, for the report on a one-sided score.
    max_pos: u64,
    /// Percentile rank (1, 5, 100; -1 unranked) of the extreme, positive and
    /// negative fractions, filled by `rank`.
    pub perc: [i32; 3],
}

impl Window {
    fn new(chrom: &str, start: u64, size: u64) -> Window {
        Window {
            chrom: chrom.to_string(),
            start,
            end: start + size - 1,
            n: 0,
            n_extreme: 0,
            n_pos: 0,
            n_neg: 0,
            sum: 0.0,
            sum_sq: 0.0,
            sum_abs: 0.0,
            min: f64::INFINITY,
            max: f64::NEG_INFINITY,
            peak_pos: 0,
            peak_abs: f64::NEG_INFINITY,
            max_pos: 0,
            perc: [-1; 3],
        }
    }

    fn add(&mut self, pos: u64, z: f64, (lower, upper): (f64, f64)) {
        self.n += 1;
        let (pos_ext, neg_ext) = (z >= upper, z <= lower);
        self.n_extreme += (pos_ext || neg_ext) as usize;
        self.n_pos += pos_ext as usize;
        self.n_neg += neg_ext as usize;
        self.sum += z;
        self.sum_sq += z * z;
        self.sum_abs += z.abs();
        self.min = self.min.min(z);
        // The first locus wins a tie, as selscan's strict `>`.
        if z > self.max {
            self.max = z;
            self.max_pos = pos;
        }
        if z.abs() > self.peak_abs {
            self.peak_abs = z.abs();
            self.peak_pos = pos;
        }
    }

    /// The fractions of extreme, positive and negative loci; None when empty.
    pub fn fractions(&self) -> Option<[f64; 3]> {
        let n = self.n as f64;
        (self.n > 0).then(|| {
            [
                self.n_extreme as f64 / n,
                self.n_pos as f64 / n,
                self.n_neg as f64 / n,
            ]
        })
    }

    pub fn mean(&self) -> f64 {
        self.sum / self.n as f64
    }

    /// Sample standard deviation; NaN with fewer than two loci.
    pub fn sd(&self) -> f64 {
        let n = self.n as f64;
        ((self.sum_sq - self.sum * self.sum / n) / (n - 1.0))
            .max(0.0)
            .sqrt()
    }

    pub fn mean_abs(&self) -> f64 {
        self.sum_abs / self.n as f64
    }
}

/// Builds windows from loci given in order (chromosome by chromosome, by
/// position within each). Every window from the first start on a chromosome
/// up to the last one holding its last locus is made, empty ones included,
/// as selscan writes them; selscan leaves out each file's last window, this
/// does not.
pub struct WindowMaker {
    spec: WindowSpec,
    cutoffs: (f64, f64),
    chrom: Option<String>,
    open: VecDeque<Window>,
    next_start: u64,
    done: Vec<Window>,
}

impl WindowMaker {
    /// `cutoffs` as `WindowSpec::cutoffs` gives them.
    pub fn new(spec: WindowSpec, cutoffs: (f64, f64)) -> WindowMaker {
        WindowMaker {
            spec,
            cutoffs,
            chrom: None,
            open: VecDeque::new(),
            next_start: 0,
            done: Vec::new(),
        }
    }

    /// Start a chromosome. With `from`, windows begin at the first one of the
    /// chromosome's grid that reaches it (a region's start); otherwise at
    /// 1 + offset.
    pub fn chromosome(&mut self, chrom: &str, from: Option<u64>) {
        self.close_all();
        let s = &self.spec;
        let first = 1 + s.offset;
        // The first k with first + k * step + size - 1 >= from.
        let k = match from {
            Some(f) if f > first + s.size - 1 => (f - first - s.size + 1).div_ceil(s.step),
            _ => 0,
        };
        self.next_start = first + k * s.step;
        self.chrom = Some(chrom.to_string());
    }

    /// Add a locus of the current chromosome, at or after the last one.
    pub fn push(&mut self, pos: u64, z: f64) {
        let chrom = self.chrom.as_deref().expect("chromosome() first");
        while self.next_start <= pos {
            self.open
                .push_back(Window::new(chrom, self.next_start, self.spec.size));
            self.next_start += self.spec.step;
        }
        while self.open.front().is_some_and(|w| w.end < pos) {
            self.done.push(self.open.pop_front().unwrap());
        }
        for w in &mut self.open {
            w.add(pos, z, self.cutoffs);
        }
    }

    fn close_all(&mut self) {
        self.done.extend(self.open.drain(..));
    }

    /// Every window, not yet ranked (see `rank`: windows of several files
    /// are ranked together).
    pub fn finish(mut self) -> Vec<Window> {
        self.close_all();
        self.done
    }
}

/// selscan's ranking (v3.2.0, `windowQuantiles`, `windowPercentile`):
/// windows with at least `min_snps` loci are put in `qbins` bins by
/// quantiles of their locus count, across all chromosomes, each in the first
/// bin whose bound it does not exceed; a window whose fraction exceeds its
/// bin's 99th percentile is ranked 1, the 95th 5, others 100 (strictly
/// above, so a window tied at a percentile of 0 is not ranked 1); windows
/// with fewer loci -1. Each of the three fractions is ranked on its own, in
/// the same bins.
///
/// Returns the thresholds, one line per bin, for the log.
pub fn rank<'a>(windows: impl IntoIterator<Item = &'a mut Window>, spec: &WindowSpec) -> Table {
    let mut windows: Vec<&mut Window> = windows.into_iter().collect();
    let ranked: Vec<usize> = (0..windows.len())
        .filter(|&i| windows[i].n >= spec.min_snps && windows[i].n > 0)
        .collect();
    let mut table = Table::new(&[
        "n_snps_upto",
        "extreme_99",
        "extreme_95",
        "pos_99",
        "pos_95",
        "neg_99",
        "neg_95",
    ]);
    if ranked.is_empty() {
        return table;
    }
    let mut counts: Vec<f64> = ranked.iter().map(|&i| windows[i].n as f64).collect();
    counts.sort_by(f64::total_cmp);
    let bounds: Vec<f64> = (0..spec.qbins)
        .map(|b| quantile(&counts, (b + 1) as f64 / spec.qbins as f64))
        .collect();
    let bin_of = |n: usize| {
        bounds
            .iter()
            .position(|&q| n as f64 <= q)
            .unwrap_or(spec.qbins - 1)
    };
    let mut tops_all = Vec::new();
    for k in 0..3 {
        // The fraction's 99th and 95th percentiles in each bin.
        let mut by_bin: Vec<Vec<f64>> = vec![Vec::new(); spec.qbins];
        for &i in &ranked {
            by_bin[bin_of(windows[i].n)].push(windows[i].fractions().unwrap()[k]);
        }
        let tops: Vec<(f64, f64)> = by_bin
            .iter_mut()
            .map(|f| {
                f.sort_by(f64::total_cmp);
                (quantile(f, 0.99), quantile(f, 0.95))
            })
            .collect();
        tops_all.push(tops.clone());
        for &i in &ranked {
            let (top1, top5) = tops[bin_of(windows[i].n)];
            let f = windows[i].fractions().unwrap()[k];
            windows[i].perc[k] = if f > top1 {
                1
            } else if f > top5 {
                5
            } else {
                100
            };
        }
    }
    for (b, bound) in bounds.iter().enumerate() {
        let tops = tops_all.iter().flat_map(|t| [t[b].0, t[b].1]);
        table.row(std::iter::once(*bound).chain(tops));
    }
    table
}

/// The ratio `sparse_excess` must reach for the run to hint at
/// `--density-norm`. On a chicken genome iHH12 gives 5.3 at the defaults
/// and 1.2 with `--density-norm` (100 kb windows).
pub const SPARSE_HINT: f64 = 2.0;

/// How much more often a locus is extreme in the sparsest tenth of the
/// ranked windows (by locus count) than in the rest: the two rates of
/// extreme loci, divided. None with fewer than 100 ranked windows or no
/// extreme locus outside the sparse ones. A score inflated where markers
/// are sparse (iHH12) shows a large ratio.
pub fn sparse_excess(windows: &[Window]) -> Option<f64> {
    let ranked: Vec<&Window> = windows.iter().filter(|w| w.perc[0] >= 0).collect();
    if ranked.len() < 100 {
        return None;
    }
    let mut counts: Vec<f64> = ranked.iter().map(|w| w.n as f64).collect();
    counts.sort_by(f64::total_cmp);
    let bound = quantile(&counts, 0.1);
    let (mut sparse, mut rest) = ((0usize, 0usize), (0usize, 0usize));
    for w in ranked {
        let side = if w.n as f64 <= bound {
            &mut sparse
        } else {
            &mut rest
        };
        side.0 += w.n_extreme;
        side.1 += w.n;
    }
    if sparse.1 == 0 || rest.0 == 0 {
        return None;
    }
    Some((sparse.0 as f64 / sparse.1 as f64) / (rest.0 as f64 / rest.1 as f64))
}

/// What the windows of a run, or of `houki norm`'s files, came to: counts
/// for the Results table, the most extreme window, and the ranking
/// thresholds for the log.
pub struct WindowsReport {
    /// Windows made.
    pub n: usize,
    /// Windows with enough loci to rank.
    pub ranked: usize,
    /// Windows in the top 1%: by |norm| (or by norm, one-sided), by the
    /// positive and by the negative share.
    pub top: [usize; 3],
    /// "100 kb windows" or "100 kb windows every 50 kb".
    pub what: String,
    /// The window with the largest share of extreme loci, as a line.
    pub best: Option<String>,
    ranking: Table,
}

impl WindowsReport {
    /// `windows` ranked by `rank`, which gave `ranking`.
    /// `stat` names the score ("ihs", "nsl").
    pub fn new<'a>(
        windows: impl Iterator<Item = &'a Window> + Clone,
        spec: &WindowSpec,
        ranking: Table,
        stat: &str,
    ) -> WindowsReport {
        let n = windows.clone().count();
        let ranked = windows.clone().filter(|w| w.perc[0] >= 0).count();
        let top = |k: usize| windows.clone().filter(|w| w.perc[k] == 1).count();
        // iHH12 is extreme only above: its peak is its highest score.
        let one_sided = super::norm::is_one_sided(stat);
        let peak = |w: &Window| {
            if one_sided {
                (w.max, w.max_pos)
            } else {
                (w.peak_abs, w.peak_pos)
            }
        };
        let best = windows.clone().filter(|w| w.perc[0] >= 0).max_by(|a, b| {
            let (fa, fb) = (a.fractions().unwrap()[0], b.fractions().unwrap()[0]);
            fa.total_cmp(&fb).then(peak(a).0.total_cmp(&peak(b).0))
        });
        let step = if spec.step == spec.size {
            String::new()
        } else {
            let (x, unit) = length(spec.step);
            format!(" every {x} {unit}")
        };
        let t = crate::runlog::thousands;
        let best = best.map(|w| {
            let (peak, pos) = peak(w);
            let word = if one_sided {
                "above the cutoff"
            } else {
                "beyond the cutoffs"
            };
            format!(
                "{}:{}-{}, {} of {} loci {word}, peak {peak:.2} at {}",
                w.chrom,
                t(w.start),
                t(w.end),
                w.n_extreme,
                w.n,
                t(pos)
            )
        });
        let (size, unit) = length(spec.size);
        WindowsReport {
            n,
            ranked,
            top: [top(0), top(1), top(2)],
            what: format!(
                "{size} {unit} windows{step}, ranked with at least {} loci",
                spec.min_snps
            ),
            best,
            ranking,
        }
    }
}

impl crate::runlog::Report for WindowsReport {
    fn detail(&self) -> Option<(String, Table)> {
        let title = "window ranking (thresholds per locus-count bin)";
        Some((title.into(), self.ranking.clone()))
    }
}

/// Column names: selscan's seven, then houki's.
pub const WINDOW_HEADER: &str = "chr\tstart\tend\tn_snps\tfrac_extreme\tperc\tscore";
pub const WINDOW_DETAIL: &str = "\tn_extreme\tfrac_pos\tperc_pos\tfrac_neg\tperc_neg\tmean_norm\
     \tsd_norm\tmean_abs_norm\tmin_norm\tmax_norm\tpeak_pos";

/// One window as a line. selscan's columns: an empty window has fraction -1,
/// and a window with fewer than `min_snps` loci perc -1 and score NA. With
/// `detail`, houki's columns follow (NA where a window has no loci, sd NA
/// below two).
pub fn format_window(w: &Window, detail: bool) -> String {
    let mut c = Cells::new(160, FloatFormat::Fixed6);
    write_window(&mut c, w, detail, false);
    String::from_utf8(c.into_bytes()).expect("cells are UTF-8")
}

/// One window's cells, as `format_window` describes; the row stays open.
/// The score is the largest |norm|, or with `top` (iHH12, whose loci are
/// extreme only above, as selscan's) the largest norm. `peak_pos` is the
/// position of the locus with that score.
fn write_window(c: &mut Cells, w: &Window, detail: bool, top: bool) {
    let f = w.fractions();
    // Fraction k, or -1 for an empty window; a float only when there are
    // loci, or the NA marker.
    let frac = |c: &mut Cells, k: usize| {
        match f {
            Some(f) => c.float(f[k]),
            None => c.text("-1"),
        };
    };
    let float_or_na = |c: &mut Cells, ok: bool, x: f64| {
        if ok {
            c.float(x);
        } else {
            c.text("NA");
        }
    };
    c.text(&w.chrom).int(w.start).int(w.end).int(w.n);
    frac(c, 0);
    c.int(w.perc[0]);
    float_or_na(c, w.perc[0] >= 0, if top { w.max } else { w.peak_abs });
    if detail {
        let some = w.n > 0;
        c.int(w.n_extreme);
        frac(c, 1);
        c.int(w.perc[1]);
        frac(c, 2);
        c.int(w.perc[2]);
        float_or_na(c, some, w.mean());
        float_or_na(c, w.n >= 2, w.sd());
        float_or_na(c, some, w.mean_abs());
        float_or_na(c, some, w.min);
        float_or_na(c, some, w.max);
        // The peak is the locus the score column reports.
        if some {
            c.int(if top { w.max_pos } else { w.peak_pos });
        } else {
            c.text("NA");
        }
    }
}

/// selscan norm --xpehh --bp-win's columns: the fraction above the top
/// cutoff and below the bottom one, each ranked, and the highest and lowest
/// normalised score.
pub const XP_WINDOW_HEADER: &str = "chr\tstart\tend\tn_snps\tfrac_top\tfrac_bottom\tperc_top\tperc_bottom\ttop_score\tbottom_score";
pub const XP_WINDOW_DETAIL: &str = "\tn_top\tn_bottom\tmean_norm\tsd_norm\tmean_abs_norm\tpeak_pos";

/// One XP-EHH window as a line: as selscan, a window with too few loci to
/// rank has fractions and ranks -1 and no scores (NA).
fn write_xp_window(c: &mut Cells, w: &Window, detail: bool) {
    let ranked = w.perc[1] >= 0;
    c.text(&w.chrom).int(w.start).int(w.end).int(w.n);
    match (ranked, w.fractions()) {
        (true, Some(f)) => {
            c.float(f[1]).float(f[2]).int(w.perc[1]).int(w.perc[2]);
            c.float(w.max).float(w.min);
        }
        _ => {
            c.text("-1")
                .text("-1")
                .text("-1")
                .text("-1")
                .text("NA")
                .text("NA");
        }
    }
    if detail {
        let some = w.n > 0;
        c.int(w.n_pos).int(w.n_neg);
        let float_or_na = |c: &mut Cells, ok: bool, x: f64| {
            if ok {
                c.float(x);
            } else {
                c.text("NA");
            }
        };
        float_or_na(c, some, w.mean());
        float_or_na(c, w.n >= 2, w.sd());
        float_or_na(c, some, w.mean_abs());
        if some {
            c.int(w.peak_pos);
        } else {
            c.text("NA");
        }
    }
}

/// Write the windows of statistic `stat` to `path`, with a header; BGZF for
/// a `.gz` name. XP-EHH, XP-nSL and Rsb have selscan's XP columns.
pub fn write_windows(
    path: &str,
    windows: &[Window],
    detail: bool,
    stat: &str,
) -> std::io::Result<()> {
    use crate::textio::{Encoding, OutFile};
    let (xp, top) = (
        super::norm::is_two_populations(stat),
        super::norm::is_one_sided(stat),
    );
    let (header, more) = if xp {
        (XP_WINDOW_HEADER, XP_WINDOW_DETAIL)
    } else {
        (WINDOW_HEADER, WINDOW_DETAIL)
    };
    let mut text = String::from(header);
    if detail {
        text += more;
    }
    text.push('\n');
    let mut c = Cells::new(windows.len() * 160, FloatFormat::Fixed6);
    for w in windows {
        if xp {
            write_xp_window(&mut c, w, detail);
        } else {
            write_window(&mut c, w, detail, top);
        }
        c.end_row();
    }
    text += std::str::from_utf8(&c.into_bytes()).expect("cells are UTF-8");
    let encoding = if path.ends_with(".gz") {
        Encoding::Bgzf
    } else {
        Encoding::Plain
    };
    let mut f = OutFile::create(path, encoding)?;
    f.text(&text)?;
    f.finish()
}

/// The windows file of a normalised output, as selscan names it:
/// `<norm file>.<size/1000>kb.windows`; with overlapping windows
/// `<...>.<size/1000>kb.<step/1000>kbstep.windows`. A length that is not
/// whole kb is given in bp (`.500bp.`, `.1500bp.`), since it would
/// otherwise read `0kb` or lose its remainder. `.gz` stays last. A special
/// file such as `/dev/null` takes the windows too.
pub fn windows_path(norm_file: &str, spec: &WindowSpec) -> String {
    if crate::textio::is_special(norm_file) {
        return norm_file.to_string();
    }
    let (stem, gz) = match norm_file.strip_suffix(".gz") {
        Some(stem) => (stem, ".gz"),
        None => (norm_file, ""),
    };
    let step = if spec.step == spec.size {
        String::new()
    } else {
        let (x, unit) = length(spec.step);
        format!(".{x}{unit}step")
    };
    let (size, unit) = length(spec.size);
    format!("{stem}.{size}{unit}{step}.windows{gz}")
}

/// A window length's number and unit: kb when it is whole kb, else bp.
fn length(bp: u64) -> (u64, &'static str) {
    if bp.is_multiple_of(1000) {
        (bp / 1000, "kb")
    } else {
        (bp, "bp")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(size: u64, step: u64) -> WindowSpec {
        WindowSpec {
            size,
            step,
            offset: 0,
            min_snps: 2,
            qbins: 2,
            crit: Some(2.0),
        }
    }

    fn made(spec: WindowSpec, loci: &[(&str, u64, f64)]) -> Vec<Window> {
        let mut m = WindowMaker::new(spec, spec.cutoffs((-9.0, 9.0)));
        let mut chrom = "";
        for &(c, pos, z) in loci {
            if c != chrom {
                m.chromosome(c, None);
                chrom = c;
            }
            m.push(pos, z);
        }
        let mut w = m.finish();
        rank(&mut w, &spec);
        w
    }

    #[test]
    fn tiles_from_one_and_keeps_the_last_window() {
        // 100 bp windows: [1,100] [101,200] [201,300]; the empty one between
        // is written, and so is the last (selscan drops it).
        let w = made(
            spec(100, 100),
            &[("1", 50, 3.0), ("1", 60, -1.0), ("1", 250, -2.5)],
        );
        let got: Vec<(u64, u64, usize)> = w.iter().map(|w| (w.start, w.end, w.n)).collect();
        assert_eq!(got, [(1, 100, 2), (101, 200, 0), (201, 300, 1)]);
        let a = &w[0];
        assert_eq!((a.n_extreme, a.n_pos, a.n_neg, a.peak_pos), (1, 1, 0, 50));
        assert_eq!(
            (a.mean(), a.min, a.max, a.mean_abs()),
            (1.0, -1.0, 3.0, 2.0)
        );
        assert_eq!(a.sd(), 8f64.sqrt());
        assert_eq!(w[1].fractions(), None);
    }

    #[test]
    fn the_peak_position_is_the_locus_of_the_score() {
        // A window whose lowest score is larger in size than its highest:
        // two-sided, score and peak are the lowest; one-sided (iHH12), both
        // are the highest.
        let w = made(
            spec(100, 100),
            &[("1", 50, 1.0), ("1", 60, -3.0), ("1", 70, 1.0)],
        );
        let line = |top: bool| {
            let mut c = Cells::new(160, FloatFormat::Fixed6);
            write_window(&mut c, &w[0], true, top);
            String::from_utf8(c.into_bytes()).unwrap()
        };
        let cells = |s: &str| -> (String, String) {
            let f: Vec<&str> = s.trim_end().split('\t').collect();
            (f[6].to_string(), f[f.len() - 1].to_string())
        };
        assert_eq!(cells(&line(false)), ("3.000000".into(), "60".into()));
        assert_eq!(cells(&line(true)), ("1.000000".into(), "50".into()));
    }

    #[test]
    fn sliding_windows_and_chromosomes() {
        // 100 bp every 50: a locus at 120 is in [51,150] and [101,200].
        let w = made(spec(100, 50), &[("1", 120, 1.0), ("2", 10, 1.0)]);
        let got: Vec<(&str, u64, usize)> =
            w.iter().map(|w| (w.chrom.as_str(), w.start, w.n)).collect();
        assert_eq!(got, [("1", 1, 0), ("1", 51, 1), ("1", 101, 1), ("2", 1, 1)]);
        // A region starting at 1000: from the first window reaching it,
        // [901, 1000].
        let mut m = WindowMaker::new(spec(100, 50), (-2.0, 2.0));
        m.chromosome("1", Some(1000));
        m.push(1010, 0.0);
        let w = m.finish();
        assert_eq!(
            w.iter().map(|w| w.start).collect::<Vec<_>>(),
            [901, 951, 1001]
        );
    }

    #[test]
    fn sparse_excess_compares_extreme_rates() {
        // 20 windows of 2 loci, one extreme each (rate 1/2), and 180 of 10
        // loci, one extreme each (1/10): the sparse tenth is 5 times as
        // extreme. Fewer than 100 ranked windows give no ratio.
        let mut loci = Vec::new();
        for k in 0..200u64 {
            let n = if k < 20 { 2 } else { 10 };
            for j in 0..n {
                loci.push(("1", k * 100 + 1 + j, if j == 0 { 3.0 } else { 0.0 }));
            }
        }
        let w = made(spec(100, 100), &loci);
        let x = sparse_excess(&w).unwrap();
        assert!((x - 5.0).abs() < 1e-12, "{x}");
        assert_eq!(sparse_excess(&w[..99]), None);
    }

    #[test]
    fn ranks_within_snp_count_bins() {
        // Ten windows of 2 loci and ten of 4: two bins by count. In each, the
        // one window with an extreme locus ranks 1, the rest 100.
        let mut loci = Vec::new();
        for k in 0..20u64 {
            let n = if k < 10 { 2 } else { 4 };
            for j in 0..n {
                let z = if j == 0 && (k == 3 || k == 15) {
                    3.0
                } else {
                    0.0
                };
                loci.push(("1", k * 100 + 1 + j, z));
            }
        }
        let w = made(spec(100, 100), &loci);
        let perc: Vec<i32> = w.iter().map(|w| w.perc[0]).collect();
        let mut want = vec![100; 20];
        want[3] = 1;
        want[15] = 1;
        assert_eq!(perc, want);
        // Negative fractions are all 0: the 99th percentile is 0, and no
        // window exceeds it (selscan 3.1.0; 3.0.1 ranked all of them 1).
        assert!(w.iter().all(|w| w.perc[2] == 100));
        // Below min_snps: unranked, score NA.
        let few = made(spec(100, 100), &[("1", 5, 3.0)]);
        assert_eq!(few[0].perc, [-1; 3]);
        assert!(format_window(&few[0], false).ends_with("\t-1\tNA"));
    }

    #[test]
    fn the_best_window_of_a_one_sided_score_is_its_highest() {
        // No locus is extreme, so the peaks decide: -1.8 is the largest in
        // absolute value, 0.9 the highest. The second window's largest
        // absolute value is at another locus than its highest score.
        let s = spec(100, 100);
        let w = made(
            s,
            &[
                ("1", 10, -1.8),
                ("1", 20, 0.1),
                ("1", 110, -1.0),
                ("1", 150, 0.9),
            ],
        );
        let best = |stat| {
            WindowsReport::new(w.iter(), &s, Table::new(&["n"]), stat)
                .best
                .unwrap()
        };
        assert_eq!(
            best("ihh12"),
            "1:101-200, 0 of 2 loci above the cutoff, peak 0.90 at 150"
        );
        assert_eq!(
            best("ihs"),
            "1:1-100, 0 of 2 loci beyond the cutoffs, peak 1.80 at 10"
        );
    }

    #[test]
    fn lengths_in_the_report() {
        for (size, step, want) in [
            (100_000, 100_000, "100 kb windows"),
            (100_000, 50_000, "100 kb windows every 50 kb"),
            (500, 500, "500 bp windows"),
            (1500, 1000, "1500 bp windows every 1 kb"),
        ] {
            let s = spec(size, step);
            let r = WindowsReport::new([].iter(), &s, Table::new(&["n"]), "ihs");
            assert_eq!(r.what, format!("{want}, ranked with at least 2 loci"));
        }
    }

    #[test]
    fn names() {
        let s = spec(100_000, 100_000);
        assert_eq!(
            windows_path("p.ihs.out.100bins.norm", &s),
            "p.ihs.out.100bins.norm.100kb.windows"
        );
        let s = spec(100_000, 50_000);
        assert_eq!(
            windows_path("p.ihs.out.100bins.norm.gz", &s),
            "p.ihs.out.100bins.norm.100kb.50kbstep.windows.gz"
        );
        #[cfg(unix)]
        assert_eq!(windows_path("/dev/null", &s), "/dev/null");
        // Not whole kb: in bp, so that 500 is not 0kb and 1500 not 1kb.
        assert_eq!(
            windows_path("p.norm", &spec(500, 500)),
            "p.norm.500bp.windows"
        );
        assert_eq!(
            windows_path("p.norm", &spec(1500, 1000)),
            "p.norm.1500bp.1kbstep.windows"
        );
    }
}
