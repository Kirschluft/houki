//! Normalisation of the scores: iHS and nSL in bins of allele frequency, as
//! `selscan norm --ihs` (v3.2.0, `norm.cpp`: `freqBin`, `getMeanVarBins`,
//! `critCutoffs`), and XP-EHH, XP-nSL, Rsb and iHH12 in one bin. What a
//! statistic's file looks like and how it is normalised is `NormFormat`.

use super::pvalue::{Adjust, Adjusted, Tail};
use crate::runlog::{and, was_not};
use crate::textio::Table;
use std::collections::HashMap;
use std::sync::Arc;

/// Where the scores of a bin are centred.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Center {
    /// Their mean (selscan, the default).
    #[default]
    Mean,
    /// Their median: the middle score, or the mean of the two middle ones.
    Median,
}

/// What the centred scores of a bin are divided by.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Scale {
    /// Their sample standard deviation (selscan, the default).
    #[default]
    Sd,
    /// Their median absolute deviation from the median, times 1.4826 (R's
    /// `mad`), which equals the SD of a normal distribution.
    Mad,
}

impl Center {
    pub fn name(self) -> &'static str {
        match self {
            Center::Mean => "mean",
            Center::Median => "median",
        }
    }
}

impl Scale {
    pub fn name(self) -> &'static str {
        match self {
            Scale::Sd => "sd",
            Scale::Mad => "mad",
        }
    }
}

/// R's `mad` constant: 1 / Φ⁻¹(3/4), rounded as R rounds it.
pub const MAD_CONSTANT: f64 = 1.4826;

/// How scores are standardised, and what is written beside them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct NormMethod {
    pub center: Center,
    pub scale: Scale,
    /// Write logp, −log10 of the p-value of the normalised score.
    pub p_value: Option<Tail>,
    /// Write logp_adj, the p-value adjusted for the number of loci written.
    pub adjust: Option<Adjust>,
}

impl NormMethod {
    /// Whether each bin's scores must be held (median or MAD); selscan's
    /// mean and SD come from running sums.
    fn holds_scores(self) -> bool {
        self.center == Center::Median || self.scale == Scale::Mad
    }

    /// The columns after crit: "\tlogp", "\tlogp\tlogp_adj" or none.
    pub fn extra_header(self) -> &'static str {
        match (self.p_value, self.adjust) {
            (Some(_), Some(_)) => "\tlogp\tlogp_adj",
            (Some(_), None) => "\tlogp",
            _ => "",
        }
    }

    /// For people: "mean and SD", "median and MAD, two-sided p-values
    /// adjusted by BH".
    pub fn describe(self) -> String {
        let mut s = format!(
            "{} and {}",
            self.center.name(),
            self.scale.name().to_uppercase()
        );
        if let Some(t) = self.p_value {
            s += &format!(", {} p-values", t.name());
            if let Some(a) = self.adjust {
                s += &format!(
                    " adjusted by {}",
                    match a {
                        Adjust::Bonferroni => "Bonferroni",
                        Adjust::Bh => "BH",
                    }
                );
            }
        }
        s
    }
}

/// The median of `v`, sorted in place; NaN when empty.
fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// Frequency bins with the mean and variance of the scores in each, and the
/// centre and scale each bin's scores are standardised by.
#[derive(Clone, Debug)]
pub struct Bins {
    /// Upper edge of each bin, `(b + 1) / bins`, for the log; bin `b` is
    /// [b / bins, (b + 1) / bins) (`bin`).
    pub threshold: Vec<f64>,
    /// Bins per unit of frequency (`bins`, or 1 / width); 0 for one bin
    /// holding every locus.
    per: f64,
    /// Equal-count bins: the lower edge of each bin but the first.
    edges: Option<Vec<f64>>,
    pub n: Vec<usize>,
    pub mean: Vec<f64>,
    pub variance: Vec<f64>,
    /// What each bin's scores are centred on and divided by
    /// (`NormMethod`): its mean and SD by default.
    pub center: Vec<f64>,
    pub scale: Vec<f64>,
    pub method: NormMethod,
    /// With --p-adjust, once every written score is known (`adjust`);
    /// shared by every group's bins.
    adjusted: Option<Arc<Adjusted>>,
}

/// iHH12: one bin, and only its top tail is extreme (selscan norm --ihh12).
pub fn is_one_sided(stat: &str) -> bool {
    stat == "ihh12"
}

/// XP-EHH and XP-nSL: two populations, normalised genome-wide.
pub fn is_xp(stat: &str) -> bool {
    stat == "xpehh" || stat == "xpnsl"
}

/// XP-EHH, XP-nSL and Rsb: one population against another, normalised
/// genome-wide, extreme in both tails (XP windows).
pub fn is_two_populations(stat: &str) -> bool {
    is_xp(stat) || stat == "rsb"
}

/// What the sign of the scores of `stats` ("ihs", "nsl", "xpehh", "xpnsl",
/// "rsb") and their normalised values means, said wherever they are
/// written: the column headers cannot carry it, since selscan norm accepts
/// only its own header line.
pub fn sign_note(stats: &[&str]) -> String {
    let name = |s: &str| match s {
        "ihs" => "iHS",
        "nsl" => "nSL",
        "xpehh" => "XP-EHH",
        "rsb" => "Rsb",
        _ => "XP-nSL",
    };
    // Rsb's sign is rehh's: ln(INES of --pop / INES of --ref-pop).
    let two = is_two_populations;
    let mut seen: Vec<&str> = Vec::new();
    for s in stats {
        if !seen.contains(s) {
            seen.push(s);
        }
    }
    let one: Vec<&str> = seen
        .iter()
        .filter(|s| !two(s) && !matches!(**s, "h12" | "ihh12"))
        .map(|s| name(s))
        .collect();
    let xp: Vec<&str> = seen.iter().filter(|s| two(s)).map(|s| name(s)).collect();
    let mut note = Vec::new();
    if !one.is_empty() {
        note.push(format!(
            "sign: {} above 0 {} the derived allele (1) has the longer haplotypes. \
             rehh and Voight et al. (2006) use the opposite sign",
            and(&one),
            if one.len() == 1 { "means" } else { "mean" }
        ));
    }
    if !xp.is_empty() {
        note.push(format!(
            "sign: {} above 0 {} longer haplotypes in --pop than in --ref-pop",
            and(&xp),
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
    /// At most this many bins holding about as many loci each: edges at
    /// quantiles of the loci's frequencies, never between loci of one
    /// frequency (`FreqHistogram::edges`).
    Quantile(usize),
    /// One bin holding every locus, whatever its frequency: XP-EHH and
    /// iHH12, which selscan norm --xpehh and --ihh12 standardise genome-wide
    /// (v3.2.0 closes its bin at 1, so p1 = 1 is in it too).
    Single,
}

impl BinSpec {
    /// The width of a bin and how many there are.
    pub fn step_and_count(self) -> (f64, usize) {
        match self {
            BinSpec::Count(n) => ((1.0 - 0.0) / n as f64, n),
            // Edges from the data: no width.
            BinSpec::Quantile(n) => (f64::NAN, n),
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
    /// p1 ihh1 p2 ihh2 xpehh; Rsb: chr id pos p1 p2 ines1 ines2 rsb; iHH12:
    /// chr id pos freq ihh12.
    pub fn of(stat: &str) -> NormFormat {
        if stat == "rsb" {
            NormFormat {
                score_col: 7,
                plain_cols: 8,
                by_freq: false,
                crit: CritKind::Signed,
            }
        } else if is_xp(stat) {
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
        Bins::with(loci, spec, NormMethod::default())
    }

    /// The same, standardised by `method`.
    pub fn with(
        loci: impl IntoIterator<Item = (f64, f64)>,
        spec: BinSpec,
        method: NormMethod,
    ) -> Bins {
        let loci: Vec<(f64, f64)> = loci.into_iter().collect();
        let mut sums = match spec {
            BinSpec::Quantile(n) => {
                let mut h = FreqHistogram::default();
                for &(f, _) in &loci {
                    h.add(f);
                }
                BinSums::with_edges(h.edges(n), method)
            }
            _ => BinSums::with(spec, method),
        };
        for (f, x) in loci {
            sums.add(f, x);
        }
        sums.finish()
    }

    /// The bin of a frequency, as selscan 3.2.0's `freqBin`: bin b is
    /// [b / bins, (b + 1) / bins), found as floor(freq * bins + 1e-6 * bins)
    /// (the tolerance, in frequency, covers a frequency printed on an edge),
    /// clamped to the bins. A frequency of 1 or more, a fixed derived
    /// allele, has no bin; NaN neither. One bin holds every locus.
    /// Equal-count bins: bin b holds the frequencies from its lower edge
    /// up to the next bin's.
    pub fn bin(&self, freq: f64) -> Option<usize> {
        if freq.is_nan() {
            return None;
        }
        if let Some(edges) = &self.edges {
            return (freq < 1.0).then(|| edges.partition_point(|&e| e <= freq));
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
    /// written; None outside every bin, and in a bin without spread
    /// (`flat`), where the score would be NaN or infinite.
    pub fn normalise(&self, freq: f64, score: f64) -> Option<(f64, bool)> {
        let b = self.bin(freq)?;
        if self.is_flat(b) {
            return None;
        }
        let z = (score - self.center[b]) / self.scale[b];
        Some((z, self.n[b] >= MIN_PER_BIN))
    }

    /// Whether bin `b` is large enough to write but has no spread to divide
    /// by: every score the same, or with the MAD at least half of them.
    fn is_flat(&self, b: usize) -> bool {
        self.n[b] >= MIN_PER_BIN && !(self.scale[b] > 0.0 && self.scale[b].is_finite())
    }

    /// Loci in bins without spread, which are not written.
    pub fn flat(&self) -> usize {
        (0..self.n.len())
            .filter(|&b| self.is_flat(b))
            .map(|b| self.n[b])
            .sum()
    }

    /// With --p-value and --p-adjust: build the adjustment from the
    /// normalised scores of every locus written.
    pub fn adjust(&mut self, written: impl Iterator<Item = f64>) {
        if let (Some(tail), Some(a)) = (self.method.p_value, self.method.adjust) {
            self.adjusted = Some(Arc::new(a.table(written.map(|z| tail.log_p(z)).collect())));
        }
    }

    /// Whether `adjust` needs the written scores.
    pub fn adjusts(&self) -> bool {
        self.method.p_value.is_some() && self.method.adjust.is_some()
    }

    /// The columns after crit for normalised score `z`: logp and logp_adj,
    /// as the method asks for (`NormMethod::extra_header`).
    pub fn p_columns(&self, z: f64) -> (Option<f64>, Option<f64>) {
        let Some(tail) = self.method.p_value else {
            return (None, None);
        };
        let lp = tail.log_p(z);
        let adj = self.method.adjust.map(|_| {
            self.adjusted
                .as_ref()
                .expect("Bins::adjust before writing")
                .get(lp)
        });
        (Some(lp), adj)
    }

    /// Bin edges, counts, means and variances, one bin per line, as selscan
    /// logs them; then the centre and scale when they are not those.
    pub fn table(&self) -> Table {
        let mut t = Table::new(&self.head());
        for row in self.rows() {
            t.row(row);
        }
        t
    }

    /// The columns of `table`.
    fn head(&self) -> Vec<&'static str> {
        let m = self.method;
        let mut head = vec!["bin", "num", "mean", "variance"];
        if self.own_method() {
            head.extend([m.center.name(), m.scale.name()]);
        }
        head
    }

    fn own_method(&self) -> bool {
        self.method.center != Center::Mean || self.method.scale != Scale::Sd
    }

    /// The rows of `table`.
    fn rows(&self) -> Vec<Vec<String>> {
        let own = self.own_method();
        let mut rows = Vec::new();
        for b in 0..self.threshold.len() {
            let mut row = vec![
                self.threshold[b].to_string(),
                self.n[b].to_string(),
                self.mean[b].to_string(),
                self.variance[b].to_string(),
            ];
            if own {
                row.extend([self.center[b].to_string(), self.scale[b].to_string()]);
            }
            rows.push(row);
        }
        rows
    }

    /// Loci in bins too small to be written.
    pub fn unwritten(&self) -> usize {
        self.n.iter().filter(|&&n| n < MIN_PER_BIN).sum()
    }
}

/// Bins being filled one locus at a time, for input that is read rather
/// than held (`houki norm` over many files). Median and MAD hold each bin's
/// scores.
pub struct BinSums(Bins, Option<Vec<Vec<f64>>>);

impl BinSums {
    pub fn new(spec: BinSpec) -> BinSums {
        BinSums::with(spec, NormMethod::default())
    }

    /// Bins of a fixed width; equal-count ones need their edges
    /// (`with_edges`).
    pub fn with(spec: BinSpec, method: NormMethod) -> BinSums {
        let (step, bins) = spec.step_and_count();
        let threshold: Vec<f64> = (0..bins).map(|b| 0.0 + (b + 1) as f64 * step).collect();
        let per = match spec {
            BinSpec::Count(n) => n as f64,
            BinSpec::Width(w) => 1.0 / w,
            BinSpec::Single => 0.0,
            BinSpec::Quantile(_) => panic!("equal-count bins are made with_edges"),
        };
        BinSums::make(threshold, per, None, method)
    }

    /// Equal-count bins with these lower edges (`FreqHistogram::edges`).
    pub fn with_edges(edges: Vec<f64>, method: NormMethod) -> BinSums {
        // The upper edge of each bin, for the log: the next one's lower
        // edge, and 1 for the last.
        let threshold: Vec<f64> = edges.iter().copied().chain([1.0]).collect();
        BinSums::make(threshold, f64::NAN, Some(edges), method)
    }

    fn make(threshold: Vec<f64>, per: f64, edges: Option<Vec<f64>>, method: NormMethod) -> BinSums {
        let bins = threshold.len();
        BinSums(
            Bins {
                threshold,
                per,
                edges,
                n: vec![0; bins],
                mean: vec![0.0; bins],
                variance: vec![0.0; bins],
                center: Vec::new(),
                scale: Vec::new(),
                method,
                adjusted: None,
            },
            method.holds_scores().then(|| vec![Vec::new(); bins]),
        )
    }

    /// Sums of x and x^2 first, then mean and variance, as selscan.
    pub fn add(&mut self, freq: f64, score: f64) {
        let b = &mut self.0;
        if let Some(k) = b.bin(freq) {
            b.n[k] += 1;
            b.mean[k] += score;
            b.variance[k] += score * score;
            if let Some(held) = &mut self.1 {
                held[k].push(score);
            }
        }
    }

    pub fn finish(self) -> Bins {
        let (mut b, mut held) = (self.0, self.1);
        for k in 0..b.n.len() {
            let n = b.n[k] as f64;
            b.variance[k] = (b.variance[k] - b.mean[k] * b.mean[k] / n) / (n - 1.0);
            b.mean[k] /= n;
        }
        let mut medians = Vec::new();
        if let Some(held) = &mut held {
            medians = held.iter_mut().map(|v| median(v)).collect();
        }
        b.center = match b.method.center {
            Center::Mean => b.mean.clone(),
            Center::Median => medians.clone(),
        };
        b.scale = match b.method.scale {
            Scale::Sd => b.variance.iter().map(|v| v.sqrt()).collect(),
            Scale::Mad => {
                let held = held.as_mut().expect("MAD holds the scores");
                held.iter_mut()
                    .zip(&medians)
                    .map(|(v, &m)| {
                        let mut dev: Vec<f64> = v.iter().map(|x| (x - m).abs()).collect();
                        MAD_CONSTANT * median(&mut dev)
                    })
                    .collect()
            }
        };
        b
    }
}

/// Which loci share a set of bins: every locus (selscan), each chromosome
/// alone, or chromosomes pooled into the groups of a file.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Grouping {
    #[default]
    Genome,
    /// `--norm-by chrom`.
    Chrom,
    /// `--norm-groups FILE`: chromosome to group.
    Groups {
        file: String,
        of: HashMap<String, String>,
    },
}

/// The group of chromosomes a `--norm-groups` file does not list.
pub const UNLISTED: &str = "(unlisted)";

impl Grouping {
    /// The group chromosome `chrom` is normalised in.
    fn key<'a>(&'a self, chrom: &'a str) -> &'a str {
        match self {
            Grouping::Genome => "genome",
            Grouping::Chrom => chrom,
            Grouping::Groups { of, .. } => of.get(chrom).map_or(UNLISTED, |g| g.as_str()),
        }
    }

    /// Read a groups file: two columns, chromosome and group, separated by
    /// tabs or spaces; empty lines and lines starting with # are passed
    /// over. An error names the file and the line.
    pub fn read(file: &str) -> Result<Grouping, String> {
        let text = std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?;
        Grouping::parse(file, &text)
    }

    fn parse(file: &str, text: &str) -> Result<Grouping, String> {
        let mut of = HashMap::new();
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let at = |msg: String| format!("{file}, line {}: {msg}", i + 1);
            let f: Vec<&str> = line.split_whitespace().collect();
            let [chrom, group] = f[..] else {
                let s = if f.len() == 1 { "" } else { "s" };
                return Err(at(format!(
                    "{} column{s} instead of two (chromosome and group)",
                    f.len()
                )));
            };
            if let Some(old) = of.insert(chrom.to_string(), group.to_string())
                && old != group
            {
                return Err(at(format!("{chrom} is in group {old} and in {group}")));
            }
        }
        if of.is_empty() {
            return Err(format!("{file}: no chromosome listed"));
        }
        Ok(Grouping::Groups {
            file: file.to_string(),
            of,
        })
    }

    /// For people: "", " per chromosome", " in the groups of FILE".
    fn describe(&self) -> String {
        match self {
            Grouping::Genome => String::new(),
            Grouping::Chrom => " per chromosome".into(),
            Grouping::Groups { file, .. } => format!(" in the groups of {file}"),
        }
    }
}

/// How many loci have each frequency, for equal-count bins. Keyed by the
/// frequency itself: a scan's n1 / m, or the value an output prints, so
/// that edges never fall between loci of one frequency.
#[derive(Default)]
pub struct FreqHistogram(HashMap<u64, usize>);

impl FreqHistogram {
    /// Count a locus; one of no bin (NaN, a frequency of 1 or more) is
    /// passed over.
    pub fn add(&mut self, freq: f64) {
        if freq < 1.0 {
            // +0 for -0, so that the two are one value.
            *self.0.entry((freq + 0.0).to_bits()).or_default() += 1;
        }
    }

    /// The lower edges of bins 2.. of at most `n` bins holding about as
    /// many loci each. Bin k should end where the loci so far reach k / n
    /// of all. Frequencies are taken upward; when that point falls within
    /// a frequency's loci, the edge goes before or after them, whichever
    /// is nearer (after on a tie). A frequency holding more than a bin's
    /// share takes several such points, so there are fewer bins.
    pub fn edges(&self, n: usize) -> Vec<f64> {
        let mut freqs: Vec<(f64, usize)> = self
            .0
            .iter()
            .map(|(&b, &c)| (f64::from_bits(b), c))
            .collect();
        freqs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total: usize = freqs.iter().map(|f| f.1).sum();
        let (mut edges, mut before, mut k) = (Vec::<f64>::new(), 0, 1);
        for (i, &(_, c)) in freqs.iter().enumerate() {
            // Bin k's end, k * total / n, is within this frequency's loci;
            // compared times n, in integers.
            while k < n && (before + c) * n >= k * total {
                let (short, over) = (k * total - before * n, (before + c) * n - k * total);
                let edge = if short < over && i > 0 {
                    Some(freqs[i].0)
                } else {
                    freqs.get(i + 1).map(|f| f.0)
                };
                if let Some(e) = edge
                    && edges.last() != Some(&e)
                {
                    edges.push(e);
                }
                k += 1;
            }
            before += c;
        }
        edges
    }
}

/// One group's bins: frequencies counted first for equal-count bins, then
/// the scores summed.
enum GroupState {
    Counting(FreqHistogram),
    Summing(BinSums),
}

/// Bins per group of chromosomes (`Grouping`), filled one locus at a time.
/// With equal-count bins, every locus's frequency comes first
/// (`count_freq`), then every locus (`add`); each group has its own edges.
/// Groups appear as their first chromosome does; the genome's one group is
/// there from the start, so that it exists even with no loci.
pub struct GroupSums {
    grouping: Grouping,
    spec: BinSpec,
    method: NormMethod,
    groups: Vec<(String, GroupState)>,
    by_key: HashMap<String, usize>,
    unlisted: Vec<String>,
    /// The last chromosome and its group: rows come chromosome by
    /// chromosome.
    last: Option<(String, usize)>,
}

impl GroupSums {
    pub fn new(grouping: Grouping, spec: BinSpec, method: NormMethod) -> GroupSums {
        let mut g = GroupSums {
            grouping,
            spec,
            method,
            groups: Vec::new(),
            by_key: HashMap::new(),
            unlisted: Vec::new(),
            last: None,
        };
        if g.grouping == Grouping::Genome {
            g.group("");
        }
        g
    }

    /// The group of chromosome `chrom`, made if new.
    fn group(&mut self, chrom: &str) -> usize {
        if self.grouping == Grouping::Genome && !self.groups.is_empty() {
            return 0;
        }
        if let Some((c, k)) = &self.last
            && c == chrom
        {
            return *k;
        }
        let key = self.grouping.key(chrom);
        let k = match self.by_key.get(key) {
            Some(&k) => k,
            None => {
                let k = self.groups.len();
                let state = match self.spec {
                    BinSpec::Quantile(_) => GroupState::Counting(FreqHistogram::default()),
                    spec => GroupState::Summing(BinSums::with(spec, self.method)),
                };
                self.groups.push((key.to_string(), state));
                self.by_key.insert(key.to_string(), k);
                k
            }
        };
        if key == UNLISTED
            && matches!(self.grouping, Grouping::Groups { .. })
            && !self.unlisted.iter().any(|c| c == chrom)
        {
            self.unlisted.push(chrom.to_string());
        }
        self.last = Some((chrom.to_string(), k));
        k
    }

    /// Whether the bins need every locus's frequency first (`count_freq`).
    pub fn wants_freqs(&self) -> bool {
        matches!(self.spec, BinSpec::Quantile(_))
    }

    /// Count the frequency of a locus of chromosome `chrom`, before any
    /// `add`.
    pub fn count_freq(&mut self, chrom: &str, freq: f64) {
        let k = self.group(chrom);
        match &mut self.groups[k].1 {
            GroupState::Counting(h) => h.add(freq),
            GroupState::Summing(_) => panic!("count_freq after add"),
        }
    }

    /// Sum a locus of chromosome `chrom` into its group's bins.
    pub fn add(&mut self, chrom: &str, freq: f64, score: f64) {
        let k = self.group(chrom);
        let state = &mut self.groups[k].1;
        if let GroupState::Counting(h) = state {
            let BinSpec::Quantile(n) = self.spec else {
                unreachable!("only equal-count bins count first")
            };
            *state = GroupState::Summing(BinSums::with_edges(h.edges(n), self.method));
        }
        let GroupState::Summing(sums) = state else {
            unreachable!()
        };
        sums.add(freq, score);
    }

    pub fn finish(self) -> GroupedBins {
        let (spec, method) = (self.spec, self.method);
        let groups: Vec<(String, Bins)> = self
            .groups
            .into_iter()
            .map(|(name, s)| {
                let sums = match s {
                    GroupState::Summing(sums) => sums,
                    // A group whose loci were counted but never added.
                    GroupState::Counting(h) => {
                        let BinSpec::Quantile(n) = spec else {
                            unreachable!()
                        };
                        BinSums::with_edges(h.edges(n), method)
                    }
                };
                (name, sums.finish())
            })
            .collect();
        GroupedBins {
            grouping: self.grouping,
            groups,
            by_key: self.by_key,
            unlisted: self.unlisted,
            method: self.method,
        }
    }
}

/// The bins of every group, each group's loci standardised by its own.
/// The cutoffs of --crit-percent, the windows' ranks and --p-adjust's
/// number of tests stay over every locus.
pub struct GroupedBins {
    pub grouping: Grouping,
    /// In the order their first loci came.
    pub groups: Vec<(String, Bins)>,
    by_key: HashMap<String, usize>,
    /// Chromosomes with loci that the groups file does not list.
    pub unlisted: Vec<String>,
    pub method: NormMethod,
}

impl GroupedBins {
    /// The bins chromosome `chrom` is standardised by; None if it had no
    /// loci.
    pub fn of(&self, chrom: &str) -> Option<&Bins> {
        if self.grouping == Grouping::Genome {
            return self.groups.first().map(|(_, b)| b);
        }
        self.by_key
            .get(self.grouping.key(chrom))
            .map(|&k| &self.groups[k].1)
    }

    /// `Bins::normalise` in chromosome `chrom`'s group.
    pub fn normalise(&self, chrom: &str, freq: f64, score: f64) -> Option<(f64, bool)> {
        self.of(chrom)?.normalise(freq, score)
    }

    /// Whether `adjust` needs the written scores.
    pub fn adjusts(&self) -> bool {
        self.method.p_value.is_some() && self.method.adjust.is_some()
    }

    /// With --p-value and --p-adjust: one adjustment over the normalised
    /// scores of every locus written, in every group.
    pub fn adjust(&mut self, written: impl Iterator<Item = f64>) {
        if let (Some(tail), Some(a)) = (self.method.p_value, self.method.adjust) {
            let table = Arc::new(a.table(written.map(|z| tail.log_p(z)).collect()));
            for (_, b) in &mut self.groups {
                b.adjusted = Some(table.clone());
            }
        }
    }

    /// Loci normalised, written or not.
    pub fn total(&self) -> usize {
        self.groups
            .iter()
            .map(|(_, b)| b.n.iter().sum::<usize>())
            .sum()
    }

    /// The bins of `Bins::table`, with the group first when there are
    /// groups.
    pub fn table(&self) -> Table {
        if self.grouping == Grouping::Genome {
            return self.groups[0].1.table();
        }
        let first = self.groups.first().map(|(_, b)| b);
        let mut head = vec![match self.grouping {
            Grouping::Chrom => "chr",
            _ => "group",
        }];
        head.extend(first.map(|b| b.head()).unwrap_or_default());
        let mut t = Table::new(&head);
        for (name, b) in &self.groups {
            for row in b.rows() {
                t.row(std::iter::once(name.clone()).chain(row));
            }
        }
        t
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
    /// small to be written; as selscan 3.2.0 (`critCutoffs`), the quantiles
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

/// The distances from 0 at which the report counts the normalised scores,
/// to hold them against a standard normal's tails.
pub const TAIL_LEVELS: [f64; 3] = [2.0, 3.0, 4.0];
/// With p-values, the report says so when the scores beyond the last of
/// TAIL_LEVELS are this many times a standard normal's share. The medians
/// over simulated neutral sets are 0.4 to 7 for iHS and nSL, 0.1 to 11 for
/// XP-EHH and XP-nSL, 0.1 to 17 for Rsb, 5 to 49 for unphased iHS and nSL
/// at the default --maf and 53 to 231 for iHH12 (research.md 3.44).
pub const TAIL_HINT: f64 = 10.0;
/// And at least this many loci lie there.
pub const TAIL_MIN_LOCI: usize = 20;

/// Count, sum and sum of squares of the normalised scores written on one
/// chromosome, and how many lie in each tail.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Moments {
    pub n: usize,
    sum: f64,
    sum_sq: f64,
    /// Scores at or above each of TAIL_LEVELS, then at or below its
    /// negative.
    tails: [[usize; 3]; 2],
}

impl Moments {
    pub fn add(&mut self, z: f64) {
        self.n += 1;
        self.sum += z;
        self.sum_sq += z * z;
        let far = z.abs();
        if far >= TAIL_LEVELS[0] {
            let side = &mut self.tails[(z < 0.0) as usize];
            for (count, level) in side.iter_mut().zip(TAIL_LEVELS) {
                *count += (far >= level) as usize;
            }
        }
    }

    pub fn merge(&mut self, o: Moments) {
        self.n += o.n;
        self.sum += o.sum;
        self.sum_sq += o.sum_sq;
        for (side, other) in self.tails.iter_mut().zip(o.tails) {
            for (count, more) in side.iter_mut().zip(other) {
                *count += more;
            }
        }
    }

    /// The sample SD.
    pub fn sd(&self) -> f64 {
        let n = self.n as f64;
        ((self.sum_sq - self.sum * self.sum / n) / (n - 1.0)).sqrt()
    }
}

/// A chromosome needs this many written loci to count towards the spread of
/// scales.
pub const SPREAD_MIN_LOCI: usize = 1000;
/// And the spread needs this many such chromosomes.
pub const SPREAD_MIN_CHROMS: usize = 3;
/// The report suggests --norm-by chrom or --norm-groups at a spread of
/// scales from this. Set on real data: chicken iHS 0.060 and XP-EHH 0.083
/// under one genome-wide set of bins; human YRI chromosomes 13-22, iHS
/// 0.031 and nSL 0.035 (research.md 3.28).
pub const SPREAD_HINT: f64 = 0.05;

/// The normalised scores' moments per chromosome, so that the report can
/// tell when one scale does not fit every chromosome.
#[derive(Clone, Debug, Default)]
pub struct ChromScales {
    chroms: Vec<(String, Moments)>,
    index: HashMap<String, usize>,
}

/// How far the chromosomes' scales spread.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spread {
    /// Chromosomes counted (with at least SPREAD_MIN_LOCI written loci).
    pub chroms: usize,
    /// The smallest and largest SD of their normalised scores.
    pub lo: f64,
    pub hi: f64,
    /// The mean of |SD - 1| over them, weighted by their loci.
    pub deviation: f64,
}

impl ChromScales {
    /// Add `m` to chromosome `chrom`'s moments.
    pub fn push(&mut self, chrom: &str, m: Moments) {
        match self.index.get(chrom) {
            Some(&k) => self.chroms[k].1.merge(m),
            None => {
                self.index.insert(chrom.to_string(), self.chroms.len());
                self.chroms.push((chrom.to_string(), m));
            }
        }
    }

    pub fn merge(&mut self, o: &ChromScales) {
        for (c, m) in &o.chroms {
            self.push(c, *m);
        }
    }

    /// The written scores of every chromosome, and of them the scores in
    /// the tail a p-value of `tail` counts, at each of TAIL_LEVELS.
    pub fn tails(&self, tail: Tail) -> (usize, [usize; 3]) {
        let mut all = Moments::default();
        for (_, m) in &self.chroms {
            all.merge(*m);
        }
        let [above, below] = all.tails;
        let counts = match tail {
            Tail::Both => [0, 1, 2].map(|k| above[k] + below[k]),
            Tail::Right => above,
            Tail::Left => below,
        };
        (all.n, counts)
    }

    /// The spread over the chromosomes with enough loci; None with fewer
    /// than SPREAD_MIN_CHROMS of them.
    pub fn spread(&self) -> Option<Spread> {
        let big: Vec<&Moments> = self
            .chroms
            .iter()
            .map(|(_, m)| m)
            .filter(|m| m.n >= SPREAD_MIN_LOCI)
            .collect();
        if big.len() < SPREAD_MIN_CHROMS {
            return None;
        }
        let loci: usize = big.iter().map(|m| m.n).sum();
        let sds: Vec<f64> = big.iter().map(|m| m.sd()).collect();
        let deviation = big
            .iter()
            .zip(&sds)
            .map(|(m, sd)| m.n as f64 * (sd - 1.0).abs())
            .sum::<f64>()
            / loci as f64;
        Some(Spread {
            chroms: big.len(),
            lo: sds.iter().copied().fold(f64::INFINITY, f64::min),
            hi: sds.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            deviation,
        })
    }
}

/// What a normalisation came to, in a run or in `houki norm`.
pub struct NormReport<'a> {
    /// The statistic, for people: "iHS", "nSL (unphased)".
    pub source: String,
    pub bins: &'a GroupedBins,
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
    /// The written scores' moments per chromosome.
    pub scales: ChromScales,
}

impl NormReport<'_> {
    /// Loci normalised, written or not.
    pub fn total(&self) -> usize {
        self.bins.total()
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

    /// By what the scores were standardised when not selscan's mean and SD:
    /// ", by median and MAD", to follow `binning`.
    pub fn method(&self) -> String {
        if self.bins.method == NormMethod::default() {
            return String::new();
        }
        format!(", by {}", self.bins.method.describe())
    }

    /// How the loci were binned: "100 frequency bins" or "one bin".
    pub fn binning(&self) -> String {
        let one = self
            .bins
            .groups
            .first()
            .is_some_and(|(_, b)| b.threshold == [f64::INFINITY]);
        let groups = self.bins.groups.len();
        // Equal-count bins: as many as the group that has the most.
        let equal = self.bins.groups.iter().any(|(_, b)| b.edges.is_some());
        let most = self.bins.groups.iter().map(|(_, b)| b.n.len()).max();
        let freq_bins = match (equal, most) {
            (true, Some(n)) => format!("{n} equal-count frequency bins"),
            (_, n) => format!("{} frequency bins", n.unwrap_or(0)),
        };
        let mut s = match (&self.bins.grouping, one) {
            (Grouping::Genome, true) => "one genome-wide bin".to_string(),
            (Grouping::Genome, false) => freq_bins,
            (g, true) => format!("one bin{}", g.describe()),
            (g, false) => format!("{freq_bins}{}", g.describe()),
        };
        if self.bins.grouping != Grouping::Genome {
            let w = if groups == 1 { "group" } else { "groups" };
            s += &format!(" ({groups} {w})");
        }
        s
    }

    /// With p-values of `tail`: the scores in that tail against a standard
    /// normal's share, when they are many times as frequent.
    fn tail_hint(&self, tail: Tail) -> Option<String> {
        let (n, counts) = self.scales.tails(tail);
        let ratios = [0, 1, 2].map(|k| counts[k] as f64 / n as f64 / tail.share(TAIL_LEVELS[k]));
        if counts[2] < TAIL_MIN_LOCI || ratios[2] < TAIL_HINT {
            return None;
        }
        let beyond = |level: f64| match tail {
            Tail::Both => format!("|z| ≥ {level}"),
            Tail::Right => format!("z ≥ {level}"),
            Tail::Left => format!("z ≤ −{level}"),
        };
        let times = |x: f64| {
            if x < 10.0 {
                format!("{x:.1}")
            } else {
                crate::runlog::thousands(x.round() as u64)
            }
        };
        let columns = if self.bins.method.adjust.is_some() {
            "logp and logp_adj assume"
        } else {
            "logp assumes"
        };
        Some(format!(
            "{} of {} {} loci have {}, {} times the share of a standard normal ({} times \
             at {} and {} at {}).\n\
             {columns} that normal, so read the p-values as a ranking, not as \
             probabilities.",
            crate::runlog::thousands(counts[2] as u64),
            crate::runlog::thousands(n as u64),
            self.source,
            beyond(TAIL_LEVELS[2]),
            times(ratios[2]),
            times(ratios[0]),
            TAIL_LEVELS[0],
            times(ratios[1]),
            TAIL_LEVELS[1],
        ))
    }
}

impl crate::runlog::Report for NormReport<'_> {
    /// Chromosomes a groups file does not list.
    fn warnings(&self) -> Vec<String> {
        let (Grouping::Groups { file, .. }, Some(first)) =
            (&self.bins.grouping, self.bins.unlisted.first())
        else {
            return Vec::new();
        };
        let n = self.bins.unlisted.len();
        let (are, their, together) = if n == 1 {
            (" is", "its", "")
        } else {
            ("s are", "their", " together")
        };
        vec![format!(
            "{n} chromosome{are} not in {file} (first: {first}), so {their} {} scores were \
             normalised{together} as group {UNLISTED}.",
            self.source,
        )]
    }

    /// Many loci in bins too small to write, and in which groups; rows in
    /// no bin.
    fn hints(&self) -> Vec<String> {
        let mut h = Vec::new();
        let total = self.total();
        let flat: usize = self.bins.groups.iter().map(|(_, b)| b.flat()).sum();
        if flat > 0 {
            h.push(format!(
                "{} {} loci {}, because the scores of their bin have no spread{}.",
                crate::runlog::thousands(flat as u64),
                self.source,
                was_not(flat, "normalised"),
                if self.bins.method.scale == Scale::Mad {
                    " (a MAD of 0: at least half of them are the same)"
                } else {
                    " (they are all the same)"
                },
            ));
        }
        let left = total - self.written - flat;
        if 100 * left > total {
            let mut line = format!(
                "{} of {} {} loci {}, because {} fewer than {MIN_PER_BIN} loci",
                crate::runlog::thousands(left as u64),
                crate::runlog::thousands(total as u64),
                self.source,
                was_not(left, "normalised"),
                if left == 1 {
                    "its frequency bin holds"
                } else {
                    "their frequency bins hold"
                },
            );
            let mut remedy = "";
            if self.bins.grouping != Grouping::Genome {
                let small: Vec<&str> = self
                    .bins
                    .groups
                    .iter()
                    .filter(|(_, b)| 100 * b.unwritten() > b.n.iter().sum::<usize>())
                    .map(|(name, _)| name.as_str())
                    .collect();
                if let Some(first) = small.first() {
                    line += &format!(
                        ", in {} of {} groups (first: {first})",
                        small.len(),
                        self.bins.groups.len()
                    );
                    remedy = "\nPool small chromosomes with --norm-groups.";
                }
            }
            h.push(format!("{line}.{remedy}"));
        }
        if self.unbinned > 0 {
            h.push(format!(
                "{} {} row{} had a missing score (-9999) or a freq outside every bin.",
                crate::runlog::thousands(self.unbinned as u64),
                self.source,
                if self.unbinned == 1 { "" } else { "s" }
            ));
        }
        // One genome-wide scale that fits some chromosomes much worse than
        // others puts their loci in the extremes more or less often.
        if self.bins.grouping == Grouping::Genome
            && let Some(sp) = self.scales.spread()
            && sp.deviation >= SPREAD_HINT
        {
            h.push(format!(
                "The SD of normalised {} scores differs between chromosomes \
                 ({:.2} to {:.2} over {} chromosomes, {:.3} from 1 on average), so some \
                 are extreme more often.\n\
                 --norm-by chrom or --norm-groups standardise them apart (usage.md, \
                 Normalisation).",
                self.source, sp.lo, sp.hi, sp.chroms, sp.deviation
            ));
        }
        if let Some(tail) = self.bins.method.p_value {
            if let Some(line) = self.tail_hint(tail) {
                h.push(line);
            } else if self.cutoffs.0 == f64::NEG_INFINITY {
                // One-sided means iHH12: a skewed score, extreme only at
                // the top.
                h.push(format!(
                    "{} scores are skewed and only the top tail is extreme, so \
                     normal p-values are approximate.",
                    self.source
                ));
            }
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
    fn tails_count_scores_from_each_level_on_each_side() {
        // A score at a level counts there, and the two sides apart. Two
        // chromosomes add up.
        let mut scales = ChromScales::default();
        for (chrom, scores) in [
            ("1", &[2.0, -2.0, 3.5, 1.99][..]),
            ("2", &[-4.0, 4.0, -1.99, 0.0]),
        ] {
            let mut m = Moments::default();
            for &z in scores {
                m.add(z);
            }
            scales.push(chrom, m);
        }
        assert_eq!(scales.tails(Tail::Right), (8, [3, 2, 1]));
        assert_eq!(scales.tails(Tail::Left), (8, [2, 1, 1]));
        assert_eq!(scales.tails(Tail::Both), (8, [5, 3, 2]));
        // Merged into one chromosome, the same.
        let mut one = ChromScales::default();
        for (_, m) in &scales.chroms {
            one.push("all", *m);
        }
        assert_eq!(one.tails(Tail::Both), (8, [5, 3, 2]));
    }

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
    fn median_and_mad_as_r() {
        // R: median(c(1, 3, 0, 1, 5, -1)) = 1; mad(...) = 1.4826 * median(
        // |x - 1|) = 1.4826 * median(0, 2, 1, 0, 4, 2) = 1.4826 * 1.5.
        let score = [1.0, 3.0, 0.0, 1.0, 5.0, -1.0];
        let loci = || score.iter().map(|&x| (0.5, x));
        let method = |center, scale| NormMethod {
            center,
            scale,
            ..NormMethod::default()
        };
        let b = Bins::with(loci(), BinSpec::Single, method(Center::Median, Scale::Mad));
        assert_eq!((b.center[0], b.scale[0]), (1.0, MAD_CONSTANT * 1.5));
        let (z, _) = b.normalise(0.5, 4.0).unwrap();
        assert_eq!(z, 3.0 / (MAD_CONSTANT * 1.5));
        // Odd count; the mean and SD stay beside them for the log.
        let b = Bins::with(
            loci().take(5),
            BinSpec::Single,
            method(Center::Median, Scale::Sd),
        );
        assert_eq!(b.center[0], 1.0);
        assert_eq!(b.scale[0], b.variance[0].sqrt());
        assert_eq!(b.mean[0], 2.0);
        // Mean and MAD; the default is selscan's, bit for bit.
        let b = Bins::with(loci(), BinSpec::Single, method(Center::Mean, Scale::Mad));
        assert_eq!((b.center[0], b.scale[0]), (b.mean[0], MAD_CONSTANT * 1.5));
        let d = Bins::new(loci(), BinSpec::Single);
        let (z, _) = d.normalise(0.5, 4.0).unwrap();
        assert_eq!(z, (4.0 - d.mean[0]) / d.variance[0].sqrt());
        assert_eq!(
            d.table().to_string().lines().next(),
            Some("bin\tnum\tmean\tvariance")
        );
        // Per frequency bin, an empty bin has none.
        let b = Bins::with(
            [(0.1, 1.0), (0.1, 2.0), (0.6, 7.0)],
            BinSpec::Count(4),
            method(Center::Median, Scale::Mad),
        );
        assert_eq!((b.center[0], b.center[2], b.scale[2]), (1.5, 7.0, 0.0));
        assert!(b.center[1].is_nan() && b.center[3].is_nan());
    }

    #[test]
    fn p_columns_follow_the_method() {
        let loci: Vec<(f64, f64)> = (0..50).map(|i| (0.5, i as f64)).collect();
        let none = Bins::new(loci.clone(), BinSpec::Single);
        assert_eq!(none.p_columns(1.0), (None, None));
        assert_eq!(NormMethod::default().extra_header(), "");
        let method = NormMethod {
            p_value: Some(Tail::Right),
            adjust: Some(Adjust::Bonferroni),
            ..NormMethod::default()
        };
        assert_eq!(method.extra_header(), "\tlogp\tlogp_adj");
        let mut b = Bins::with(loci.clone(), BinSpec::Single, method);
        assert!(b.adjusts());
        let zs: Vec<f64> = loci
            .iter()
            .map(|&(f, x)| b.normalise(f, x).unwrap().0)
            .collect();
        b.adjust(zs.iter().copied());
        let (lp, adj) = b.p_columns(zs[49]);
        let lp = lp.unwrap();
        assert_eq!(lp, Tail::Right.log_p(zs[49]));
        assert!((adj.unwrap() - (lp - 50f64.log10()).max(0.0)).abs() < 1e-15);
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

    #[test]
    fn equal_count_bins() {
        // Evenly spread frequencies, each held by as many loci: the same
        // bins as equal width.
        let m = 40;
        let freq = |j: usize| (j as f64 + 0.5) / m as f64;
        let loci: Vec<(f64, f64)> = (0..m)
            .flat_map(|j| (0..3).map(move |r| (freq(j), (j + r) as f64)))
            .collect();
        let even = Bins::new(loci.clone(), BinSpec::Count(8));
        let equal = Bins::new(loci.clone(), BinSpec::Quantile(8));
        assert_eq!(equal.n, [15; 8]);
        for j in 0..m {
            assert_eq!(equal.bin(freq(j)), even.bin(freq(j)), "{}", freq(j));
        }
        assert_eq!(
            (equal.mean.clone(), equal.variance.clone()),
            (even.mean, even.variance)
        );
        // A frequency held by many loci stays in one bin: 0.5 holds half the
        // loci, so the bins around it merge and there are fewer.
        let mut h = FreqHistogram::default();
        for (f, c) in [(0.1, 10), (0.2, 10), (0.5, 60), (0.7, 10), (0.9, 10)] {
            for _ in 0..c {
                h.add(f);
            }
        }
        // Five bins of 20: 0.1-0.2, then 0.5 alone (60), then 0.7-0.9.
        assert_eq!(h.edges(5), [0.5, 0.7]);
        assert_eq!(h.edges(10), [0.2, 0.5, 0.7, 0.9]);
        assert_eq!(h.edges(1), Vec::<f64>::new());
        // Fixed derived alleles and NaN have no bin; -0 is 0.
        h.add(1.0);
        h.add(f64::NAN);
        h.add(-0.0);
        h.add(0.0);
        assert_eq!(h.edges(2), [0.5]);
        let b = Bins::new([(0.0, 1.0), (-0.0, 2.0), (0.4, 0.0)], BinSpec::Quantile(2));
        assert_eq!(
            (b.n.clone(), b.threshold.clone()),
            (vec![2, 1], vec![0.4, 1.0])
        );
        assert_eq!(
            (b.bin(0.39), b.bin(0.4), b.bin(0.99), b.bin(1.0)),
            (Some(0), Some(1), Some(1), None)
        );
        // Per group, each with its own edges.
        let mut g = GroupSums::new(Grouping::Chrom, BinSpec::Quantile(2), NormMethod::default());
        assert!(g.wants_freqs());
        let rows = [("a", 0.1), ("a", 0.2), ("b", 0.6), ("b", 0.8)];
        for (c, f) in rows {
            g.count_freq(c, f);
        }
        for (c, f) in rows {
            g.add(c, f, f);
        }
        let g = g.finish();
        assert_eq!(g.of("a").unwrap().threshold, [0.2, 1.0]);
        assert_eq!(g.of("b").unwrap().threshold, [0.8, 1.0]);
    }
}
