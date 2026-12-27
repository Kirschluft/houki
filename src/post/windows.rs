//! Window summaries of normalised scores, as `selscan norm --bp-win`
//! (v3.2.0, `analyzeIHSBPWindows`), with signed fractions, sliding windows
//! and more statistics per window. A statistic's windows follow its `Class`,
//! and their order its `Measure` (`--win-rank`).

use super::norm::quantile;
use crate::fixed6::millionths;
use crate::output::{Cells, FloatFormat};
use crate::textio::Table;
use std::collections::VecDeque;

/// What a window is ranked by (`--win-rank`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Measure {
    /// The share of its loci that are extreme (selscan's, the default).
    #[default]
    Share,
    /// The mean of its scores (of their sizes, for a two-tailed statistic).
    Mean,
    /// Its largest score (its largest size, for a two-tailed statistic).
    Top,
}

impl Measure {
    /// The option's value.
    pub fn name(self) -> &'static str {
        match self {
            Measure::Share => "share",
            Measure::Mean => "mean",
            Measure::Top => "top",
        }
    }

    /// For people, after "ranked with at least 10 loci": nothing for the
    /// share, which is what a ranking is understood to be.
    fn describe(self) -> &'static str {
        match self {
            Measure::Share => "",
            Measure::Mean => ", by their mean score",
            Measure::Top => ", by their largest score",
        }
    }
}

/// How a statistic's windows are ranked: by which tail or tails.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class {
    /// One population, extreme in both tails (iHS, nSL, unphased).
    TwoTailed,
    /// Extreme above only (iHH12).
    OneSided,
    /// One population against another, each tail ranked apart (XP-EHH,
    /// XP-nSL, Rsb).
    TwoPopulations,
}

impl Class {
    /// The class of statistic `stat` ("ihs", "ihh12", "xpehh", ...).
    pub fn of(stat: &str) -> Class {
        if super::norm::is_one_sided(stat) {
            Class::OneSided
        } else if super::norm::is_two_populations(stat) {
            Class::TwoPopulations
        } else {
            Class::TwoTailed
        }
    }
}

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
    /// What a window is ranked by (`--win-rank`, share).
    pub rank: Measure,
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
    /// The locus with the largest |norm_ihs|, and that value. Loci whose
    /// scores print alike (six decimals) are one score, and the first of
    /// them, in position order, is the peak.
    pub peak_pos: u64,
    pub peak_abs: f64,
    /// `peak_abs` as printed, in millionths (`fixed6::millionths`).
    peak_printed: i128,
    /// The locus with the value `max`, for the report on a one-sided score:
    /// the first of the loci whose scores print as `max` does.
    max_pos: u64,
    /// `max` as printed.
    max_printed: i128,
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
            peak_printed: i128::MIN,
            max_pos: 0,
            max_printed: i128::MIN,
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
        // The first locus wins a tie, as selscan's strict `>`, and a tie is
        // two scores that print alike: the .norm file and the windows file
        // show six decimals, and the peak is the locus a reader finds there.
        // A score more than a millionth below the largest cannot tie it.
        if z > self.max - 1e-6 {
            let printed = millionths(z);
            if printed > self.max_printed {
                self.max_printed = printed;
                self.max_pos = pos;
            }
            self.max = self.max.max(z);
        }
        let size = z.abs();
        if size > self.peak_abs - 1e-6 {
            let printed = millionths(size);
            if printed > self.peak_printed {
                self.peak_printed = printed;
                self.peak_pos = pos;
            }
            self.peak_abs = self.peak_abs.max(size);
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

    /// What rank column `k` (0 extreme, 1 positive, 2 negative; for the XP
    /// statistics 1 is the top tail and 2 the bottom one) ranks the window
    /// by under `rank`: a share (`fractions`), the mean of the scores, or
    /// the largest. The negative tail is ranked by the negative of the mean
    /// or of the smallest score, so that larger is more extreme in every
    /// column. Column 0 of a two-tailed statistic takes sizes. NaN for a
    /// window without loci.
    pub fn measure(&self, rank: Measure, class: Class, k: usize) -> f64 {
        if self.n == 0 {
            return f64::NAN;
        }
        match rank {
            Measure::Share => self.fractions().unwrap()[k],
            Measure::Mean => match (k, class) {
                (0, Class::OneSided) | (1, _) => self.mean(),
                (0, _) => self.mean_abs(),
                _ => -self.mean(),
            },
            Measure::Top => match (k, class) {
                (0, Class::OneSided) | (1, _) => self.max,
                (0, _) => self.peak_abs,
                _ => -self.min,
            },
        }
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

/// What `rank` found: the thresholds for the log, and two counts for the
/// report.
pub struct Ranking {
    /// One line per bin: its bound and each column's 99th and 95th
    /// percentile.
    pub table: Table,
    /// Ranked windows whose measure equals their bin's 99th percentile, where
    /// that is above zero: the strict `>` leaves them out of the top 1%.
    pub tied_at_cutoff: usize,
    /// Windows with enough loci whose measure is not a finite number, which
    /// are left unranked.
    pub not_finite: usize,
}

/// selscan's ranking (v3.2.0, `windowQuantiles`, `windowPercentile`):
/// windows with at least `min_snps` loci are put in `qbins` bins by
/// quantiles of their locus count, across all chromosomes, each in the first
/// bin whose bound it does not exceed; a window whose measure exceeds its
/// bin's 99th percentile is ranked 1, the 95th 5, others 100 (strictly
/// above, so a window tied at a percentile of 0 is not ranked 1); windows
/// with fewer loci -1. The measure is the share of extreme loci, or with
/// `spec.rank` the mean or the largest score (`Window::measure`); each of
/// the three columns is ranked on its own, in the same bins. `stat` names
/// the statistic whose windows these are.
pub fn rank<'a>(
    windows: impl IntoIterator<Item = &'a mut Window>,
    spec: &WindowSpec,
    stat: &str,
) -> Ranking {
    let class = Class::of(stat);
    let mut windows: Vec<&mut Window> = windows.into_iter().collect();
    let mut not_finite = 0;
    let mut measures: Vec<[f64; 3]> = Vec::with_capacity(windows.len());
    let mut ranked: Vec<usize> = Vec::new();
    for (i, w) in windows.iter().enumerate() {
        let m = [0, 1, 2].map(|k| w.measure(spec.rank, class, k));
        if w.n >= spec.min_snps && w.n > 0 {
            if m.iter().all(|x| x.is_finite()) {
                ranked.push(i);
            } else {
                not_finite += 1;
            }
        }
        measures.push(m);
    }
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
        return Ranking {
            table,
            tied_at_cutoff: 0,
            not_finite,
        };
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
    let mut tied_at_cutoff = 0;
    #[allow(clippy::needless_range_loop)] // k picks a column of every row
    for k in 0..3 {
        // The measure's 99th and 95th percentiles in each bin.
        let mut by_bin: Vec<Vec<f64>> = vec![Vec::new(); spec.qbins];
        for &i in &ranked {
            by_bin[bin_of(windows[i].n)].push(measures[i][k]);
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
            let f = measures[i][k];
            windows[i].perc[k] = if f > top1 {
                1
            } else if f > top5 {
                5
            } else {
                100
            };
            // A cutoff of zero is not a tie worth a hint: where fewer than
            // 1% of a group's windows hold an extreme locus, every window
            // with one is still ranked 1.
            if k == 0 && f == top1 && top1 > 0.0 {
                tied_at_cutoff += 1;
            }
        }
    }
    for (b, bound) in bounds.iter().enumerate() {
        let tops = tops_all.iter().flat_map(|t| [t[b].0, t[b].1]);
        table.row(std::iter::once(*bound).chain(tops));
    }
    Ranking {
        table,
        tied_at_cutoff,
        not_finite,
    }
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
    /// The window with the largest measure (by default the share of extreme
    /// loci), as a line.
    pub best: Option<String>,
    /// Ranked windows whose measure equals their locus-count group's 99th
    /// percentile: with a share that saturates, whole groups tie there and
    /// the top 1% is short. The hint fires above `TIED_HINT` of the ranked
    /// windows.
    pub tied_at_cutoff: usize,
    /// What the windows are ranked by.
    pub rank: Measure,
    ranking: Table,
    not_finite: usize,
}

/// The share of ranked windows that must tie at the cutoff for the run to
/// hint at `--win-rank mean` (iHH12). On the chicken genome and on 1000
/// Genomes chromosome 15 iHH12 gives 12% and 13% at the defaults, and no
/// other statistic more than 0 (docs/research.md, Table 132).
pub const TIED_HINT: f64 = 0.05;

impl WindowsReport {
    /// `windows` ranked by `rank`, which gave `ranking`.
    /// `stat` names the score ("ihs", "nsl").
    pub fn new<'a>(
        windows: impl Iterator<Item = &'a Window> + Clone,
        spec: &WindowSpec,
        ranking: Ranking,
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
        let class = Class::of(stat);
        let best = windows.clone().filter(|w| w.perc[0] >= 0).max_by(|a, b| {
            let (fa, fb) = (
                a.measure(spec.rank, class, 0),
                b.measure(spec.rank, class, 0),
            );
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
                "{size} {unit} windows{step}, ranked with at least {} loci{}",
                spec.min_snps,
                spec.rank.describe()
            ),
            best,
            tied_at_cutoff: ranking.tied_at_cutoff,
            rank: spec.rank,
            ranking: ranking.table,
            not_finite: ranking.not_finite,
        }
    }

    /// The hint for iHH12 windows ranked by their share (`--win-rank
    /// share`): when whole groups of windows tie at the top-1% cutoff, few
    /// windows are ranked 1. None with another measure, or fewer than
    /// `qbins` x 100 ranked windows, or fewer than `TIED_HINT` of them tied.
    pub fn tied_hint(&self, qbins: usize) -> Option<String> {
        let t = crate::runlog::thousands;
        let tied = self.tied_at_cutoff as f64 >= TIED_HINT * self.ranked as f64;
        (self.rank == Measure::Share && self.ranked >= qbins * 100 && tied).then(|| {
            format!(
                "{} of {} ranked iHH12 windows share their locus-count group's top-1% \
                 cutoff, so only {} are ranked 1 where 1% of them is {}.\n\
                 docs/setup.md recommends ranking iHH12 windows by their mean score \
                 (--win-rank mean, or --recommended).",
                t(self.tied_at_cutoff as u64),
                t(self.ranked as u64),
                t(self.top[0] as u64),
                t((self.ranked as f64 / 100.0).round() as u64),
            )
        })
    }
}

impl crate::runlog::Report for WindowsReport {
    fn warnings(&self) -> Vec<String> {
        if self.not_finite == 0 {
            return Vec::new();
        }
        let s = if self.not_finite == 1 { "" } else { "s" };
        vec![format!(
            "{} window{s} had a ranking measure that is not a finite number and {} left \
             unranked.",
            crate::runlog::thousands(self.not_finite as u64),
            if self.not_finite == 1 { "was" } else { "were" },
        )]
    }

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
            rank: Measure::Share,
        }
    }

    fn ranking() -> Ranking {
        Ranking {
            table: Table::new(&["n"]),
            tied_at_cutoff: 0,
            not_finite: 0,
        }
    }

    fn made(spec: WindowSpec, loci: &[(&str, u64, f64)]) -> Vec<Window> {
        made_as(spec, "ihs", loci)
    }

    /// Windows of statistic `stat`, ranked as `spec` says.
    fn made_as(spec: WindowSpec, stat: &str, loci: &[(&str, u64, f64)]) -> Vec<Window> {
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
        rank(&mut w, &spec, stat);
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

    /// The peak of the first window of `loci` (two-tailed), and the locus of
    /// its largest score (one-sided), as the windows file writes them.
    fn peaks(loci: &[(&str, u64, f64)]) -> (u64, u64) {
        let w = made(spec(100, 100), loci);
        let at = |top: bool| {
            let mut c = Cells::new(160, FloatFormat::Fixed6);
            write_window(&mut c, &w[0], true, top);
            let s = String::from_utf8(c.into_bytes()).unwrap();
            s.trim_end().rsplit('\t').next().unwrap().parse().unwrap()
        };
        (at(false), at(true))
    }

    #[test]
    fn the_peak_is_the_first_locus_of_equal_printed_score() {
        // Two scores that differ below the sixth decimal print alike, so the
        // first locus is the peak, though the second is larger unrounded.
        assert_eq!(
            peaks(&[("1", 10, 2.0000001), ("1", 20, 2.0000004)]),
            (10, 10)
        );
        // A difference that reaches the sixth decimal decides: 2.0000004
        // prints 2.000000 and 2.0000006 prints 2.000001.
        assert_eq!(
            peaks(&[("1", 10, 2.0000004), ("1", 20, 2.0000006)]),
            (20, 20)
        );
        // Equal scores: the first. Two-tailed, the sign does not matter.
        assert_eq!(peaks(&[("1", 10, 3.0), ("1", 20, 3.0)]), (10, 10));
        assert_eq!(peaks(&[("1", 10, -3.0), ("1", 20, 3.0)]), (10, 20));
        assert_eq!(peaks(&[("1", 10, 3.0), ("1", 20, -3.0000004)]), (10, 10));
        // Printing rounds: 2.9999996 prints 3.000000.
        assert_eq!(peaks(&[("1", 10, 2.9999996), ("1", 20, 3.0)]), (10, 10));
        assert_eq!(
            peaks(&[("1", 10, 2.9999996), ("1", 20, -3.0000004)]),
            (10, 10)
        );
        // One-sided, the highest score and not the largest size: -5 is
        // larger, and the highest of 1.0000001 and 1.0000004 is the first.
        assert_eq!(
            peaks(&[("1", 5, -5.0), ("1", 10, 1.0000001), ("1", 20, 1.0000004)]),
            (5, 10)
        );
        // Below a millionth of a tie the larger one wins even when it is
        // later and lower scores come first.
        assert_eq!(
            peaks(&[("1", 10, 1.0), ("1", 20, 1.5), ("1", 30, 1.5000002)]),
            (20, 20)
        );
        // A score that prints as zero is a zero, with either sign.
        assert_eq!(
            peaks(&[("1", 10, -0.0000004), ("1", 20, 0.0000003)]),
            (10, 10)
        );
        // The score printed is the largest, unrounded.
        let w = made(
            spec(100, 100),
            &[("1", 10, 2.0000001), ("1", 20, 2.0000004)],
        );
        let line = format_window(&w[0], false);
        assert!(line.ends_with("\t2.000000"), "{line}");
        assert_eq!(w[0].peak_abs, 2.0000004);
    }

    #[test]
    fn the_peak_is_the_first_of_the_printed_maximum_on_random_loci() {
        // Scores on a grid of 0.3 millionths, so that many print alike and
        // many differ by one in the last digit, against the peak read off the
        // printed text: the first locus whose |score| (the score, for the
        // highest) prints the largest.
        let mut r = lcg(11);
        for round in 0..300 {
            let n = 1 + (r() * 12.0) as u64;
            let loci: Vec<(String, u64, f64)> = (0..n)
                .map(|j| {
                    let g = (r() * 40.0).floor() - 20.0;
                    ("1".to_string(), 10 + j * 5, 1.0 + g * 3e-7)
                })
                .chain((round % 3 == 0).then(|| ("1".to_string(), 90, -1.0 - 1e-7)))
                .collect();
            let l = refs(&loci);
            let printed = |z: f64| format!("{z:.6}").replace('.', "").parse::<i64>().unwrap();
            let first_max = |f: &dyn Fn(f64) -> i64| {
                let best = loci.iter().map(|l| f(l.2)).max().unwrap();
                loci.iter().find(|l| f(l.2) == best).unwrap().1
            };
            let want = (first_max(&|z| printed(z.abs())), first_max(&|z| printed(z)));
            assert_eq!(peaks(&l), want, "{loci:?}");
        }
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

    /// `rank` before measures: the share of each column, quantile bins by
    /// locus count, strictly above the percentile. Kept here to check that
    /// `--win-rank share` is that code, not a rewrite of it.
    fn share_rank_of_the_old_code(windows: &mut [Window], spec: &WindowSpec) {
        let ranked: Vec<usize> = (0..windows.len())
            .filter(|&i| windows[i].n >= spec.min_snps && windows[i].n > 0)
            .collect();
        if ranked.is_empty() {
            return;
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
        for k in 0..3 {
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
    }

    /// A deterministic stream of numbers in [0, 1).
    fn lcg(seed: u64) -> impl FnMut() -> f64 {
        let mut x = seed;
        move || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (x >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Loci of `n_windows` 100 bp windows on `chroms` chromosomes: each
    /// window holds 0 to 12 loci, scores from a skewed distribution with
    /// many ties (multiples of a quarter).
    fn random_loci(seed: u64, n_windows: u64, chroms: u64) -> Vec<(String, u64, f64)> {
        let mut r = lcg(seed);
        let mut loci = Vec::new();
        for c in 0..chroms {
            for k in 0..n_windows {
                let n = (r() * 13.0) as u64;
                for j in 0..n {
                    let z = ((r() + r() + r() - 1.5) * 2.5 * 4.0).round() / 4.0;
                    loci.push((format!("{}", c + 1), k * 100 + 1 + j, z));
                }
            }
        }
        loci
    }

    fn refs(loci: &[(String, u64, f64)]) -> Vec<(&str, u64, f64)> {
        loci.iter().map(|(c, p, z)| (c.as_str(), *p, *z)).collect()
    }

    #[test]
    fn a_share_ranks_as_the_code_before_measures() {
        for seed in 0..5 {
            let loci = random_loci(seed, 1500, 2);
            for stat in ["ihs", "ihh12", "xpehh"] {
                let s = WindowSpec {
                    min_snps: 3,
                    qbins: 5,
                    ..spec(100, 100)
                };
                let new = made_as(s, stat, &refs(&loci));
                let mut old = made_as(s, stat, &refs(&loci));
                for w in &mut old {
                    w.perc = [-1; 3];
                }
                share_rank_of_the_old_code(&mut old, &s);
                let perc = |w: &[Window]| w.iter().map(|w| w.perc).collect::<Vec<_>>();
                assert_eq!(perc(&new), perc(&old), "seed {seed} {stat}");
                assert!(new.iter().any(|w| w.perc[0] == 1), "{seed} {stat}");
            }
        }
    }

    #[test]
    fn each_measure_ranks_the_window_with_the_largest_of_it() {
        // Twenty windows in two groups of locus count: ten of 4 loci, ten of
        // 8. In each group, window 1 has every locus at 2.0 (the largest
        // share), window 2 one locus at 4.0 and the rest at 1.9 (the largest
        // mean), window 3 one locus at 9.0 and the rest at 0 (the largest
        // score); the others sit at 0.1. Each measure puts its own window
        // first.
        let mut loci = Vec::new();
        for k in 0..20u64 {
            let n = if k < 10 { 4 } else { 8 };
            for j in 0..n {
                let z = match (k % 10, j) {
                    (1, _) => 2.0,
                    (2, 0) => 4.0,
                    (2, _) => 1.9,
                    (3, 0) => 9.0,
                    (3, _) => 0.0,
                    _ => 0.1,
                };
                loci.push(("1", k * 100 + 1 + j, z));
            }
        }
        for (rank, which) in [(Measure::Share, 1), (Measure::Mean, 2), (Measure::Top, 3)] {
            let s = WindowSpec {
                rank,
                ..spec(100, 100)
            };
            let w = made(s, &loci);
            let first: Vec<usize> = (0..20).filter(|&k| w[k].perc[0] == 1).collect();
            assert_eq!(first, [which, 10 + which], "{rank:?}");
            // Every window of the file is ranked, in one of the three ranks.
            assert!(w.iter().all(|w| [1, 5, 100].contains(&w.perc[0])));
        }
    }

    #[test]
    fn measures_by_class() {
        // Lowest score larger in size than the highest: -3, 1, 1.
        let loci = [("1", 10u64, 1.0), ("1", 20, -3.0), ("1", 30, 1.0)];
        let s = spec(100, 100);
        let w = made(s, &loci);
        let m = |class, rank, k| w[0].measure(rank, class, k);
        // Two-tailed: sizes in column 0, signed values in the others.
        assert_eq!(m(Class::TwoTailed, Measure::Mean, 0), 5.0 / 3.0);
        assert_eq!(m(Class::TwoTailed, Measure::Top, 0), 3.0);
        assert_eq!(m(Class::TwoTailed, Measure::Mean, 1), -1.0 / 3.0);
        assert_eq!(m(Class::TwoTailed, Measure::Mean, 2), 1.0 / 3.0);
        assert_eq!(m(Class::TwoTailed, Measure::Top, 1), 1.0);
        assert_eq!(m(Class::TwoTailed, Measure::Top, 2), 3.0);
        // One-sided: the signed mean and the highest score, in column 0 too.
        assert_eq!(m(Class::OneSided, Measure::Mean, 0), -1.0 / 3.0);
        assert_eq!(m(Class::OneSided, Measure::Top, 0), 1.0);
        // Two populations: the tails apart, and sizes for the extreme column.
        assert_eq!(m(Class::TwoPopulations, Measure::Top, 1), 1.0);
        assert_eq!(m(Class::TwoPopulations, Measure::Top, 2), 3.0);
        assert_eq!(m(Class::TwoPopulations, Measure::Mean, 2), 1.0 / 3.0);
        assert_eq!(m(Class::TwoPopulations, Measure::Top, 0), 3.0);
        // A share is the window's fractions.
        assert_eq!(m(Class::TwoTailed, Measure::Share, 0), 1.0 / 3.0);
        // No loci, no measure.
        let empty = made(s, &[("1", 250, 1.0)]);
        assert!(empty[0].measure(Measure::Top, Class::TwoTailed, 0).is_nan());
        assert!(
            empty[0]
                .measure(Measure::Share, Class::OneSided, 0)
                .is_nan()
        );
    }

    #[test]
    fn xp_tails_rank_apart_and_a_window_can_top_both() {
        // Twenty windows of 4 loci. Window 4 is extreme in both tails (one
        // locus at +7 and one at -7, mean 0); window 7 only above (mean 3);
        // window 11 only below. Under the mean, the one extreme in both
        // tails ranks in neither; under the largest score, in both.
        let mut loci = Vec::new();
        for k in 0..20u64 {
            let zs = match k {
                4 => [7.0, -7.0, 0.0, 0.0],
                7 => [3.0, 3.0, 3.0, 3.0],
                11 => [-3.0, -3.0, -3.0, -3.0],
                _ => [0.1, -0.1, 0.1, -0.1],
            };
            for (j, z) in zs.into_iter().enumerate() {
                loci.push(("1", k * 100 + 1 + j as u64, z));
            }
        }
        let by = |rank| {
            let s = WindowSpec {
                rank,
                min_snps: 2,
                ..spec(100, 100)
            };
            let w = made_as(s, "xpehh", &loci);
            let top: Vec<usize> = (0..20).filter(|&k| w[k].perc[1] == 1).collect();
            let bottom: Vec<usize> = (0..20).filter(|&k| w[k].perc[2] == 1).collect();
            (top, bottom)
        };
        assert_eq!(by(Measure::Mean), (vec![7], vec![11]));
        assert_eq!(by(Measure::Top), (vec![4], vec![4]));
        // The share counts loci beyond the cutoffs of the maker (-9, 9
        // here, --win-crit 2): windows 4, 7 and 11 are the extreme ones.
        let (top, bottom) = by(Measure::Share);
        assert_eq!((top, bottom), (vec![7], vec![11]));
    }

    #[test]
    fn ties_under_a_share_are_counted_and_a_set_of_them_ranks_none() {
        // Every ranked window has every locus extreme: share 1.00 in all.
        let mut loci = Vec::new();
        for k in 0..30u64 {
            for j in 0..3 {
                loci.push(("1", k * 100 + 1 + j, 3.0));
            }
        }
        let s = spec(100, 100);
        let mut w = made(s, &loci);
        let ranking = rank(&mut w, &s, "ihs");
        assert_eq!(ranking.tied_at_cutoff, 30);
        assert!(w.iter().all(|w| w.perc[0] == 100));
        let r = WindowsReport::new(w.iter(), &s, ranking, "ihs");
        assert_eq!((r.ranked, r.top[0], r.tied_at_cutoff), (30, 0, 30));
        // The same windows ranked by their largest score tie as well (every
        // score is 3), and the count follows.
        let t = WindowSpec {
            rank: Measure::Top,
            ..s
        };
        let mut w = made(t, &loci);
        assert_eq!(rank(&mut w, &t, "ihs").tied_at_cutoff, 30);
        // With distinct scores no window ties at the cutoff, and the top one
        // is ranked 1.
        for (i, l) in loci.iter_mut().enumerate() {
            l.2 = 3.0 + i as f64 / 1000.0;
        }
        let mut w = made(t, &loci);
        let ranking = rank(&mut w, &t, "ihs");
        assert_eq!(ranking.tied_at_cutoff, 0);
        assert_eq!(w.iter().filter(|w| w.perc[0] == 1).count(), 1);
        // No extreme locus anywhere: every share is 0 and so is the cutoff.
        // That is no tie to report, since a window with an extreme locus
        // would be ranked 1.
        for l in loci.iter_mut() {
            l.2 = 0.5;
        }
        let mut w = made(s, &loci);
        assert_eq!(rank(&mut w, &s, "ihs").tied_at_cutoff, 0);
    }

    #[test]
    fn the_hint_needs_enough_windows_and_a_share() {
        let s = WindowSpec {
            qbins: 2,
            min_snps: 2,
            ..spec(100, 100)
        };
        // Windows of 100 loci. Tied: every locus beyond the cutoff. Not
        // tied: window k has k / 3 of them, so the shares run from 0 to 0.99
        // and the 99th percentile falls between two of them.
        let ranked = |rank: Measure, windows: u64, tied: bool| {
            let mut loci = Vec::new();
            for k in 0..windows {
                for j in 0..100 {
                    let z = if tied || j < k / 3 { 3.0 } else { 0.0 };
                    loci.push(("1", k * 100 + 1 + j, z));
                }
            }
            let s = WindowSpec { rank, ..s };
            let mut w = made_as(s, "ihh12", &loci);
            let ranking = rank_of(&mut w, &s);
            WindowsReport::new(w.iter(), &s, ranking, "ihh12").tied_hint(s.qbins)
        };
        fn rank_of(w: &mut [Window], s: &WindowSpec) -> Ranking {
            rank(w.iter_mut(), s, "ihh12")
        }
        let hint = ranked(Measure::Share, 300, true).expect("fires");
        assert!(
            hint.starts_with(
                "300 of 300 ranked iHH12 windows share their locus-count group's top-1% \
                 cutoff, so only 0 are ranked 1 where 1% of them is 3."
            ),
            "{hint}"
        );
        assert!(
            hint.contains("(--win-rank mean, or --recommended)"),
            "{hint}"
        );
        // Fewer than qbins x 100 ranked windows, another measure, no ties.
        assert!(ranked(Measure::Share, 150, true).is_none());
        assert!(ranked(Measure::Top, 300, true).is_none());
        assert!(ranked(Measure::Mean, 300, true).is_none());
        assert!(ranked(Measure::Share, 300, false).is_none());
    }

    #[test]
    fn windows_without_enough_loci_are_not_in_any_quantile() {
        // Windows of 0, 1 and 2 loci under --min-snps 3 are unranked under
        // every measure, whatever their scores, and the ranked ones'
        // thresholds do not see them: the same ranks as without them.
        let mut with = Vec::new();
        let mut without = Vec::new();
        for k in 0..40u64 {
            let n = 3 + k % 3;
            for j in 0..n {
                let z = ((k * 7 + j * 3) % 11) as f64 / 2.0;
                with.push(("1", k * 200 + 1 + j, z));
                without.push(("1", k * 200 + 1 + j, z));
            }
            // A thin, very extreme window between.
            with.push(("1", k * 200 + 101, 50.0));
            if k % 4 == 0 {
                with.push(("1", k * 200 + 102, 50.0));
            }
        }
        for rank in [Measure::Share, Measure::Mean, Measure::Top] {
            let s = WindowSpec {
                min_snps: 3,
                rank,
                ..spec(100, 100)
            };
            let a = made(s, &with);
            let b = made(s, &without);
            // Windows 2k (the full ones) and 2k+1 (the thin ones).
            let full: Vec<[i32; 3]> = a.iter().step_by(2).map(|w| w.perc).collect();
            let alone: Vec<[i32; 3]> = b.iter().step_by(2).map(|w| w.perc).collect();
            assert_eq!(full, alone, "{rank:?}");
            for w in a.iter().skip(1).step_by(2) {
                assert_eq!(w.perc, [-1; 3], "{rank:?}");
                assert!(format_window(w, false).ends_with("\t-1\tNA"), "{rank:?}");
            }
        }
        // An empty window and a window of one locus, as ever.
        let one = made(spec(100, 100), &[("1", 150, 9.0)]);
        assert_eq!(one[1].perc, [-1; 3]);
        assert_eq!(one[1].fractions().map(|f| f[0]), Some(1.0));
        assert_eq!(format_window(&one[0], false), "1\t1\t100\t0\t-1\t-1\tNA");
    }

    #[test]
    fn a_window_of_scores_all_zero_is_ranked_and_never_first() {
        let mut loci = Vec::new();
        for k in 0..20u64 {
            for j in 0..3 {
                loci.push(("1", k * 100 + 1 + j, 0.0));
            }
        }
        for rank in [Measure::Share, Measure::Mean, Measure::Top] {
            let s = WindowSpec {
                rank,
                ..spec(100, 100)
            };
            let w = made(s, &loci);
            assert!(w.iter().all(|w| w.perc == [100; 3]), "{rank:?}");
        }
    }

    #[test]
    fn a_window_whose_measure_is_not_finite_is_unranked_and_counted() {
        // An infinite score (which houki norm leaves out of the file, so
        // only a bug could pass one on) gives an infinite mean and, with
        // its opposite, a mean that is NaN. The window is not ranked, is in
        // no quantile and is counted for the report.
        let mut loci = Vec::new();
        for k in 0..30u64 {
            for j in 0..3 {
                let z = match (k, j) {
                    (4, 0) => f64::INFINITY,
                    (9, 0) => f64::INFINITY,
                    (9, 1) => f64::NEG_INFINITY,
                    _ => 0.5 + (k * 3 + j) as f64 / 100.0,
                };
                loci.push(("1", k * 100 + 1 + j, z));
            }
        }
        for (rank, flagged) in [
            (Measure::Mean, [4, 9].as_slice()),
            (Measure::Top, [4, 9].as_slice()),
            (Measure::Share, [].as_slice()),
        ] {
            let s = WindowSpec {
                rank,
                ..spec(100, 100)
            };
            let mut w = made(s, &loci);
            let ranking = rank_of(&mut w, &s);
            assert_eq!(ranking.not_finite, flagged.len(), "{rank:?}");
            for &k in flagged {
                assert_eq!(w[k as usize].perc, [-1; 3], "{rank:?} window {k}");
            }
            let others = w
                .iter()
                .enumerate()
                .filter(|(k, _)| !flagged.contains(&(*k as u64)));
            assert!(others.into_iter().all(|(_, w)| w.perc[0] > 0), "{rank:?}");
            let report = WindowsReport::new(w.iter(), &s, ranking, "ihs");
            let warnings = crate::runlog::Report::warnings(&report);
            assert_eq!(warnings.len(), (!flagged.is_empty()) as usize, "{rank:?}");
            assert_eq!(report.ranked, 30 - flagged.len(), "{rank:?}");
        }
        fn rank_of(w: &mut [Window], s: &WindowSpec) -> Ranking {
            rank(w.iter_mut(), s, "ihs")
        }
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
            WindowsReport::new(w.iter(), &s, ranking(), stat)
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
            let r = WindowsReport::new([].iter(), &s, ranking(), "ihs");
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
