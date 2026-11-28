//! Allele-frequency normalisation of iHS, as `selscan norm --ihs` (v3.1.0,
//! `norm.cpp`: `freqBin`, `getMeanVarBins`, `critCutoffs`).

use crate::textio::Table;

/// Frequency bins with the mean and variance of the scores in each.
#[derive(Clone, Debug)]
pub struct Bins {
    /// Upper edge of each bin, `(b + 1) / bins`, for the log; bin `b` is
    /// [b / bins, (b + 1) / bins) (`bin`).
    pub threshold: Vec<f64>,
    /// Bins per unit of frequency (`bins`, or 1 / width); 0 for one bin
    /// holding every locus.
    per: f64,
    pub n: Vec<usize>,
    pub mean: Vec<f64>,
    pub variance: Vec<f64>,
}

/// What the sign of the scores of `stats` ("ihs", "nsl") and their
/// normalised values means, said wherever they are written: the column
/// headers cannot carry it, since selscan norm accepts only its own header
/// line.
/// XP-EHH and XP-nSL: two populations, normalised genome-wide.
/// iHH12: one bin, and only its top tail is extreme (selscan norm --ihh12).
pub fn is_one_sided(stat: &str) -> bool {
    stat == "ihh12"
}

pub fn is_xp(stat: &str) -> bool {
    stat == "xpehh" || stat == "xpnsl"
}

pub fn sign_note(stats: &[&str]) -> String {
    let name = |s: &str| match s {
        "ihs" => "iHS",
        "nsl" => "nSL",
        "xpehh" => "XP-EHH",
        _ => "XP-nSL",
    };
    let and = |v: Vec<&str>| match v.split_last() {
        Some((last, [])) => last.to_string(),
        Some((last, rest)) => format!("{} and {last}", rest.join(", ")),
        None => String::new(),
    };
    let mut seen: Vec<&str> = Vec::new();
    for s in stats {
        if !seen.contains(s) {
            seen.push(s);
        }
    }
    let one: Vec<&str> = seen
        .iter()
        .filter(|s| !is_xp(s) && !matches!(**s, "h12" | "ihh12"))
        .map(|s| name(s))
        .collect();
    let xp: Vec<&str> = seen.iter().filter(|s| is_xp(s)).map(|s| name(s)).collect();
    let mut note = Vec::new();
    if !one.is_empty() {
        note.push(format!(
            "sign: {} above 0 {} the derived allele (1) has the longer haplotypes; \
             rehh and Voight et al. (2006) use the opposite sign",
            and(one.clone()),
            if one.len() == 1 { "means" } else { "mean" }
        ));
    }
    if !xp.is_empty() {
        note.push(format!(
            "sign: {} above 0 {} longer haplotypes in --pop than in --ref-pop",
            and(xp.clone()),
            if xp.len() == 1 { "means" } else { "mean" }
        ));
    }
    note.join("\n")
}

/// Loci in a bin with fewer are not written, as in selscan.
pub const MIN_PER_BIN: usize = 20;

/// iHH12 standardised with the local marker density (`--density-norm`; not
/// in selscan). iHH12 grows where markers are sparse: with fewer sites the
/// haplotypes are told apart later, so EHH12 decays more slowly in bp. In
/// simulation and on the chicken genome iHH12 falls about as the square
/// root of the density (docs/research.md, 3.13), so the score standardised
/// over every locus is iHH12 x sqrt(density).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DensitySpec {
    /// Loci are counted within this many bp on each side of a locus.
    pub half_window: u64,
}

impl DensitySpec {
    pub const DEFAULT_HALF_WINDOW: u64 = 500_000;

    /// The score to standardise for each locus of one chromosome, `pos`
    /// ascending: score x sqrt(density), the density the loci within
    /// `half_window` bp of the locus (itself included) per bp of that
    /// window between the chromosome's first and last locus, so that a
    /// chromosome end does not count as sparse.
    pub fn scores(self, pos: &[u64], score: &[f64]) -> Vec<f64> {
        let w = self.half_window;
        let (Some(&first), Some(&last)) = (pos.first(), pos.last()) else {
            return Vec::new();
        };
        let (mut lo, mut hi) = (0, 0);
        pos.iter()
            .zip(score)
            .map(|(&p, &x)| {
                while pos[lo].saturating_add(w) < p {
                    lo += 1;
                }
                while hi < pos.len() && pos[hi] <= p.saturating_add(w) {
                    hi += 1;
                }
                let span = p.saturating_add(w).min(last) - p.saturating_sub(w).max(first);
                x * ((hi - lo) as f64 / span.max(1) as f64).sqrt()
            })
            .collect()
    }
}

/// How [0, 1] is divided into frequency bins.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BinSpec {
    /// This many bins of equal width (selscan `--bins`, default 100).
    Count(usize),
    /// Bins this wide, the last one ending at or past 1 (rehh's `freqbin`).
    Width(f64),
    /// One bin holding every locus, whatever its frequency: XP-EHH and
    /// iHH12, which selscan norm --xpehh and --ihh12 standardise genome-wide
    /// (v3.1.0 closes its bin at 1, so p1 = 1 is in it too).
    Single,
}

impl BinSpec {
    /// The width of a bin and how many there are.
    pub fn step_and_count(self) -> (f64, usize) {
        match self {
            BinSpec::Count(n) => ((1.0 - 0.0) / n as f64, n),
            // 1/w can land a hair above an integer (1/0.025); do not let that
            // add an empty bin.
            BinSpec::Width(w) => (w, (1.0 / w - 1e-9).ceil() as usize),
            // An edge at infinity: every finite frequency is below it.
            BinSpec::Single => (f64::INFINITY, 1),
        }
    }
}

/// Where a statistic's output keeps what normalisation reads and writes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormFormat {
    /// The score's column (0-based).
    pub score_col: usize,
    /// The plain columns, copied into the .norm before norm_<stat> and crit.
    pub plain_cols: usize,
    /// The frequency column bins the score (iHS, nSL); otherwise one bin
    /// (XP-EHH, iHH12: `BinSpec::Single`).
    pub by_freq: bool,
    /// What crit marks.
    pub crit: CritKind,
}

/// What a normalised output's crit column marks, as selscan's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CritKind {
    /// 1 at or beyond either cutoff (iHS, nSL).
    Either,
    /// 1 at or above the top cutoff, -1 at or below the bottom one (XP).
    Signed,
    /// 1 at or above the top cutoff (iHH12); the bottom one is not used.
    Upper,
}

impl NormFormat {
    /// iHS and nSL: chr id pos freq ihh1 ihh0 score; XP-EHH: chr id pos gpos
    /// p1 ihh1 p2 ihh2 xpehh; iHH12: chr id pos freq ihh12.
    pub fn of(stat: &str) -> NormFormat {
        if is_xp(stat) {
            NormFormat {
                score_col: 8,
                plain_cols: 9,
                by_freq: false,
                crit: CritKind::Signed,
            }
        } else if is_one_sided(stat) {
            NormFormat {
                score_col: 4,
                plain_cols: 5,
                by_freq: false,
                crit: CritKind::Upper,
            }
        } else {
            NormFormat {
                score_col: 6,
                plain_cols: 7,
                by_freq: true,
                crit: CritKind::Either,
            }
        }
    }

    /// The cutoffs as used: for `Upper`, no bottom one, so that extreme
    /// counts and windows see the top tail alone.
    pub fn cutoffs(self, (lower, upper): (f64, f64)) -> (f64, f64) {
        match self.crit {
            CritKind::Upper => (f64::NEG_INFINITY, upper),
            _ => (lower, upper),
        }
    }

    /// The crit column of normalised score `z`.
    pub fn crit(self, z: f64, (lower, upper): (f64, f64)) -> i8 {
        match (self.crit, z >= upper, z <= lower) {
            (CritKind::Signed, true, _) => 1,
            (CritKind::Signed, _, true) => -1,
            (CritKind::Either, true, _) | (CritKind::Either, _, true) => 1,
            (CritKind::Upper, true, _) => 1,
            _ => 0,
        }
    }
}

impl Bins {
    /// Bin the (freq, score) pairs by frequency, in the order given (selscan
    /// sums in file order), and take each bin's mean and sample variance.
    pub fn new(loci: impl IntoIterator<Item = (f64, f64)>, spec: BinSpec) -> Bins {
        let mut sums = BinSums::new(spec);
        for (f, x) in loci {
            sums.add(f, x);
        }
        sums.finish()
    }

    /// The bin of a frequency, as selscan 3.1.0's `freqBin`: bin b is
    /// [b / bins, (b + 1) / bins), found as floor(freq * bins + 1e-6 * bins)
    /// (the tolerance, in frequency, covers a frequency printed on an edge),
    /// clamped to the bins. A frequency of 1 or more, a fixed derived
    /// allele, has no bin; NaN neither. One bin holds every locus.
    pub fn bin(&self, freq: f64) -> Option<usize> {
        if freq.is_nan() {
            return None;
        }
        if self.per == 0.0 {
            return Some(0);
        }
        if freq >= 1.0 {
            return None;
        }
        let b = (freq * self.per + 1e-6 * self.per).floor().max(0.0) as usize;
        Some(b.min(self.threshold.len() - 1))
    }

    /// The normalised score, and whether its bin is large enough to be
    /// written; None outside every bin.
    pub fn normalise(&self, freq: f64, score: f64) -> Option<(f64, bool)> {
        let b = self.bin(freq)?;
        let z = (score - self.mean[b]) / self.variance[b].sqrt();
        Some((z, self.n[b] >= MIN_PER_BIN))
    }

    /// Bin edges, counts, means and variances, one bin per line, as selscan
    /// logs them.
    pub fn table(&self) -> Table {
        let mut t = Table::new(&["bin", "num", "mean", "variance"]);
        for b in 0..self.threshold.len() {
            t.row([
                self.threshold[b].to_string(),
                self.n[b].to_string(),
                self.mean[b].to_string(),
                self.variance[b].to_string(),
            ]);
        }
        t
    }
}

/// Bins being filled one locus at a time, for input that is read rather
/// than held (`houki norm` over many files).
pub struct BinSums(Bins);

impl BinSums {
    pub fn new(spec: BinSpec) -> BinSums {
        let (step, bins) = spec.step_and_count();
        let threshold: Vec<f64> = (0..bins).map(|b| 0.0 + (b + 1) as f64 * step).collect();
        let per = match spec {
            BinSpec::Count(n) => n as f64,
            BinSpec::Width(w) => 1.0 / w,
            BinSpec::Single => 0.0,
        };
        BinSums(Bins {
            threshold,
            per,
            n: vec![0; bins],
            mean: vec![0.0; bins],
            variance: vec![0.0; bins],
        })
    }

    /// Sums of x and x^2 first, then mean and variance, as selscan.
    pub fn add(&mut self, freq: f64, score: f64) {
        let b = &mut self.0;
        if let Some(k) = b.bin(freq) {
            b.n[k] += 1;
            b.mean[k] += score;
            b.variance[k] += score * score;
        }
    }

    pub fn finish(self) -> Bins {
        let mut b = self.0;
        for k in 0..b.n.len() {
            let n = b.n[k] as f64;
            b.variance[k] = (b.variance[k] - b.mean[k] * b.mean[k] / n) / (n - 1.0);
            b.mean[k] /= n;
        }
        b
    }
}

/// How extreme a normalised score must be to be marked (the `crit` column).
#[derive(Clone, Copy, Debug)]
pub enum Crit {
    /// |score| >= this (selscan `--crit-val`, default 2).
    Value(f64),
    /// The two tails holding this fraction of all normalised scores
    /// (selscan `--crit-percent`).
    Percent(f64),
}

impl Crit {
    /// (lower, upper) cutoffs; a score at or beyond either is marked.
    /// `normalised` holds every normalised score, also those in bins too
    /// small to be written; as selscan 3.1.0 (`critCutoffs`), the quantiles
    /// are over the finite ones (a bin of one locus gives NaN). One-tailed
    /// (iHH12): the top `p` are marked, and there is no lower cutoff;
    /// otherwise `p / 2` in each tail.
    pub fn cutoffs(self, normalised: &mut Vec<f64>, one_tailed: bool) -> (f64, f64) {
        match self {
            Crit::Value(v) => (-v, v),
            Crit::Percent(p) => {
                normalised.retain(|z| z.is_finite());
                normalised.sort_by(f64::total_cmp);
                if one_tailed {
                    (f64::NEG_INFINITY, quantile(normalised, 1.0 - p))
                } else {
                    (
                        quantile(normalised, p / 2.0),
                        quantile(normalised, 1.0 - p / 2.0),
                    )
                }
            }
        }
    }
}

/// The option that sets it: `--crit-val X` or `--crit-percent P`.
impl std::fmt::Display for Crit {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Crit::Value(v) => write!(f, "--crit-val {v}"),
            Crit::Percent(p) => write!(f, "--crit-percent {p}"),
        }
    }
}

/// What a normalisation came to, in a run or in `houki norm`.
pub struct NormReport<'a> {
    /// The statistic, for people: "iHS", "nSL (unphased)".
    pub source: String,
    pub bins: &'a Bins,
    pub crit: Crit,
    pub cutoffs: (f64, f64),
    /// Loci written (in bins of at least MIN_PER_BIN).
    pub written: usize,
    /// Written loci at or beyond a cutoff.
    pub extreme: usize,
    /// Rows read but in no bin: selscan's missing score, or a freq of 1.
    pub unbinned: usize,
    /// With `--density-norm`: its window.
    pub density: Option<DensitySpec>,
}

impl NormReport<'_> {
    /// Loci normalised, written or not.
    pub fn total(&self) -> usize {
        self.bins.n.iter().sum()
    }

    /// The cutoffs a locus is counted extreme at: "|z| ≥ 2", "z ≥ 2" (iHH12,
    /// one-sided), or both values with --crit-percent.
    pub fn extreme_rule(&self) -> String {
        let (lower, upper) = self.cutoffs;
        match self.crit {
            Crit::Value(v) if lower == f64::NEG_INFINITY => format!("z ≥ {v} ({})", self.crit),
            Crit::Value(v) => format!("|z| ≥ {v} ({})", self.crit),
            Crit::Percent(_) if lower == f64::NEG_INFINITY => {
                format!("z ≥ {upper:.4} ({})", self.crit)
            }
            Crit::Percent(_) => format!("z ≤ {lower:.4} or ≥ {upper:.4} ({})", self.crit),
        }
    }

    /// How the loci were binned: "100 frequency bins" or "one bin".
    pub fn binning(&self) -> String {
        if self.bins.threshold == [f64::INFINITY] {
            "one genome-wide bin".to_string()
        } else {
            format!("{} frequency bins", self.bins.n.len())
        }
    }
}

impl crate::runlog::Report for NormReport<'_> {
    /// Many loci in bins too small to write; rows in no bin.
    fn hints(&self) -> Vec<String> {
        let mut h = Vec::new();
        let total = self.total();
        let left = total - self.written;
        if 100 * left > total {
            h.push(format!(
                "{}: {} of {} loci not normalised: their frequency bins hold fewer than \
                 {MIN_PER_BIN} loci",
                self.source,
                crate::runlog::thousands(left as u64),
                crate::runlog::thousands(total as u64),
            ));
        }
        if self.unbinned > 0 {
            h.push(format!(
                "{}: {} rows had selscan's missing score (-9999) or a freq outside every bin",
                self.source,
                crate::runlog::thousands(self.unbinned as u64)
            ));
        }
        h
    }

    fn detail(&self) -> Option<(String, Table)> {
        Some(("normalisation bins".into(), self.bins.table()))
    }
}

/// GSL's `gsl_stats_quantile_from_sorted_data`: linear interpolation
/// between the order statistics at `f * (n - 1)`.
pub fn quantile(sorted: &[f64], f: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    let index = f * (n - 1) as f64;
    let lhs = index as usize;
    let delta = index - lhs as f64;
    if lhs >= n - 1 {
        sorted[n - 1]
    } else {
        (1.0 - delta) * sorted[lhs] + delta * sorted[lhs + 1]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_match_selscan() {
        // Four bins: [0, .25), [.25, .5), [.5, .75), [.75, 1).
        let freq = [0.1, 0.2, 0.3, 0.3, 0.3, 0.6];
        let score = [1.0, 3.0, -1.0, 0.0, 1.0, 5.0];
        let b = Bins::new(freq.into_iter().zip(score), BinSpec::Count(4));
        assert_eq!(b.threshold, [0.25, 0.5, 0.75, 1.0]);
        assert_eq!(b.n, [2, 3, 1, 0]);
        assert_eq!(b.mean[..2], [2.0, 0.0]);
        assert_eq!(b.variance[..2], [2.0, 1.0]);
        // One locus: variance 0/0; none: mean 0/0. Both NaN, as in selscan,
        // and never written (fewer than MIN_PER_BIN).
        assert!(b.variance[2].is_nan() && b.mean[3].is_nan());
        let (z, written) = b.normalise(0.2, 3.0).unwrap();
        assert_eq!((z, written), (1.0 / 2f64.sqrt(), false));
        assert_eq!(b.bin(1.0), None);
        // A freq on an edge goes to the bin above it.
        assert_eq!(b.bin(0.25), Some(1));
        // One bin holds every locus, frequency 1 too.
        let one = Bins::new([(1.0, 2.0), (0.5, 4.0)], BinSpec::Single);
        assert_eq!((one.bin(1.0), one.n[0]), (Some(0), 2));
    }

    #[test]
    fn bins_are_left_closed_on_decimal_edges() {
        // selscan 3.0.1 compared with (b + 1) * step, which lands above some
        // decimal edges (0.35 at 100 bins: 35 * 0.01 = 0.35000000000000003),
        // so a frequency on such an edge went to the bin below. Every k / 100
        // is in bin k now, and every k / 20 in bin k at 20 bins.
        let b = Bins::new([], BinSpec::Count(100));
        assert_eq!(b.bin(0.35), Some(35));
        for k in 0..100 {
            assert_eq!(b.bin(k as f64 / 100.0), Some(k), "freq {k}/100");
            assert_eq!(b.bin(k as f64 / 100.0 - 2e-6), Some(k.max(1) - 1));
        }
        let b20 = Bins::new([], BinSpec::Count(20));
        for k in 0..20 {
            assert_eq!(b20.bin(k as f64 / 20.0), Some(k));
        }
        // A frequency up to 1e-6 below an edge (six printed decimals) counts
        // as on it.
        assert_eq!(b.bin(0.069998), Some(6));
        assert_eq!(b.bin(0.069999), Some(7));
        for f in [1.0, 1.5, f64::NAN, f64::INFINITY] {
            assert_eq!(b.bin(f), None, "freq {f}");
        }
        assert_eq!(b.bin(-0.1), Some(0));
    }

    #[test]
    fn density_scores_equal_the_brute_force() {
        use crate::testutil::{Rng, brute_density_scores};
        let mut rng = Rng(11);
        for half in [0, 1, 7, 50, 10_000] {
            for n in [1, 2, 3, 40, 300] {
                // Clustered positions, some repeated, and some scores of 0.
                let mut pos: Vec<u64> = (0..n).map(|_| 5 + rng.next() % 400).collect();
                pos.sort_unstable();
                let score: Vec<f64> = (0..n).map(|_| (rng.next() % 50) as f64 / 7.0).collect();
                let got = DensitySpec { half_window: half }.scores(&pos, &score);
                assert_eq!(got, brute_density_scores(&pos, &score, half));
            }
        }
        assert!(DensitySpec { half_window: 5 }.scores(&[], &[]).is_empty());
        // Positions at the top of u64 (found by fuzzing: p + w overflowed).
        let top = DensitySpec { half_window: 5 }.scores(&[u64::MAX - 1, u64::MAX], &[1.0; 2]);
        assert_eq!(top, [2f64.sqrt(); 2]);
        // Evenly spaced loci have one density, ends included: 21 loci in
        // 20,000 bp inside, 11 in 10,000 bp at the first locus.
        let pos: Vec<u64> = (0..100).map(|i| 1000 * i).collect();
        let y = DensitySpec {
            half_window: 10_000,
        }
        .scores(&pos, &[2.0; 100]);
        assert_eq!(y[50], 2.0 * (21.0f64 / 20_000.0).sqrt());
        assert_eq!(y[0], 2.0 * (11.0f64 / 10_000.0).sqrt());
    }

    #[test]
    fn bin_widths() {
        // rehh's default width gives 40 bins, not 41 (1/0.025 is a hair
        // above 40 in floating point); a width that does not divide 1 adds a
        // last bin that reaches past it.
        assert_eq!(BinSpec::Width(0.025).step_and_count(), (0.025, 40));
        assert_eq!(BinSpec::Width(0.3).step_and_count(), (0.3, 4));
        assert_eq!(BinSpec::Count(100).step_and_count(), (0.01, 100));
        let b = Bins::new([(0.95, 1.0)], BinSpec::Width(0.3));
        assert_eq!(b.n, [0, 0, 0, 1]);
    }

    #[test]
    fn quantiles_match_gsl() {
        let s = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(quantile(&s, 0.0), 1.0);
        assert_eq!(quantile(&s, 1.0), 5.0);
        assert_eq!(quantile(&s, 0.5), 3.0);
        assert_eq!(quantile(&s, 0.1), 1.4); // index 0.4
        assert_eq!(quantile(&s, 0.975), 4.9); // index 3.9
        let mut v = vec![3.0, -2.0, 0.5, 1.0, -1.0];
        assert_eq!(Crit::Percent(0.5).cutoffs(&mut v, false), (-1.0, 1.0));
        assert_eq!(Crit::Value(2.0).cutoffs(&mut v, false), (-2.0, 2.0));
        // NaN (a bin of one locus) is left out of the quantiles.
        let mut w = vec![3.0, f64::NAN, -2.0, 0.5, 1.0, f64::NAN, -1.0];
        assert_eq!(Crit::Percent(0.5).cutoffs(&mut w, false), (-1.0, 1.0));
        // One-tailed: the top p, no lower cutoff.
        let mut u = vec![3.0, -2.0, 0.5, 1.0, -1.0];
        assert_eq!(
            Crit::Percent(0.5).cutoffs(&mut u, true),
            (f64::NEG_INFINITY, 0.5)
        );
    }
}
