//! `houki norm`: normalise the output files of one statistic jointly, as
//! `selscan norm --ihs` (`--nsl`, ...) `--files ...`, so that runs split
//! over machines (one chromosome each, say) share one set of bins.

use super::norm::{
    BinSpec, ChromScales, Crit, CritKind, DensitySpec, GroupSums, GroupedBins, Grouping, Moments,
    NormFormat, NormMethod,
};
#[cfg(test)]
use super::windows::Measure;
use super::windows::{Window, WindowMaker, WindowSpec};
use crate::fixed6::fixed6;
use crate::output::{density_norm_path, norm_header, norm_path, xp_norm_path};
use crate::settings::scan_regions;
use crate::textio::{Encoding, OutFile, open_input};
use std::io::{BufRead, Write};

/// The columns every output of statistic `stat` starts with; houki's and
/// selscan's detail layout add four more, which are passed over.
fn plain_header(stat: &str) -> String {
    output(stat).plain_header()
}

/// The output of statistic `stat`, one `houki norm` reads.
fn output(stat: &str) -> &'static dyn crate::output::Output {
    crate::output::output_named(stat).expect("houki norm reads ihs, nsl, xpehh, xpnsl, rsb, ihh12")
}

/// selscan's marker for a missing score; such rows are skipped, as selscan
/// does.
const MISSING: f64 = -9999.0;

/// An I/O error with the file it came from.
fn named(path: &str) -> impl Fn(std::io::Error) -> std::io::Error + '_ {
    move |e| std::io::Error::new(e.kind(), format!("{path}: {e}"))
}

fn bad(path: &str, line: usize, msg: impl std::fmt::Display) -> std::io::Error {
    std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!("{path}, line {line}: {msg}"),
    )
}

/// The rows of one input: all of them, and those left out because their
/// score or frequency is not a finite number.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct RowCount {
    pub rows: usize,
    pub not_finite: usize,
    /// The line of the first row left out.
    pub first_not_finite: usize,
}

/// Call `f(line_number, line, freq, score)` for each row of an output of
/// statistic `stat`, in order, checking the header and that each row has the
/// plain columns. Rows whose score is selscan's missing marker are passed
/// over, and so are rows whose score or frequency is `inf` or `nan`, which
/// would turn their whole bin's mean into one: they are counted. A file
/// that is already normalised is refused. Returns the rows read.
fn for_each_row(
    path: &str,
    stat: &str,
    mut f: impl FnMut(usize, &str, f64, f64),
) -> std::io::Result<RowCount> {
    let mut lines = open_input(path).map_err(named(path))?.lines();
    let header = lines
        .next()
        .transpose()
        .map_err(named(path))?
        .unwrap_or_default();
    let want = plain_header(stat);
    if !header.starts_with(&want) {
        return Err(bad(
            path,
            1,
            format!("header {header:?} is not an {stat} output's ({want:?}...)"),
        ));
    }
    if header.split('\t').any(|c| c.starts_with("norm_")) {
        return Err(bad(
            path,
            1,
            "this file is already normalised (a norm_ column). Give the scan's outputs, \
             and mind a pattern such as *.out* that also matches .norm files",
        ));
    }
    let format = NormFormat::of(stat);
    let mut count = RowCount::default();
    for (i, line) in lines.enumerate() {
        let line = line.map_err(named(path))?;
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.splitn(format.plain_cols + 1, '\t').collect();
        if fields.len() < format.plain_cols {
            let n = format.plain_cols;
            return Err(bad(path, i + 2, format!("fewer than {n} columns")));
        }
        let num = |s: &str| {
            s.parse::<f64>()
                .map_err(|_| bad(path, i + 2, format!("{s:?} is not a number")))
        };
        // XP-EHH and iHH12 are binned genome-wide (BinSpec::Single).
        let freq = if format.by_freq { num(fields[3])? } else { 0.0 };
        let score = num(fields[format.score_col])?;
        count.rows += 1;
        if !(score.is_finite() && freq.is_finite()) {
            if count.not_finite == 0 {
                count.first_not_finite = i + 2;
            }
            count.not_finite += 1;
        } else if score != MISSING {
            f(i + 2, &line, freq, score);
        }
    }
    Ok(count)
}

/// `--density-norm`'s score of each row `for_each_row` passes on, in order:
/// the density is counted over those rows, chromosome by chromosome (a
/// chromosome split over files is taken as whole in each).
fn density_scores(path: &str, stat: &str, spec: DensitySpec) -> std::io::Result<Vec<f64>> {
    let mut out = Vec::new();
    let (mut chrom, mut pos, mut score) = (String::new(), Vec::new(), Vec::new());
    let mut err = None;
    for_each_row(path, stat, |number, line, _, x| {
        let mut fields = line.split('\t');
        let (c, p) = (fields.next().unwrap_or(""), fields.nth(1).unwrap_or(""));
        if c != chrom {
            out.extend(spec.scores(&pos, &score));
            pos.clear();
            score.clear();
            chrom = c.to_string();
        }
        let problem = match p.parse::<u64>() {
            Ok(p) if pos.last().is_some_and(|&last| p < last) => {
                Some("positions do not ascend within the chromosome".to_string())
            }
            Ok(p) => {
                pos.push(p);
                score.push(x);
                None
            }
            Err(_) => Some(format!("position {p:?} is not a number")),
        };
        if let (Some(msg), None) = (problem, &err) {
            err = Some(bad(path, number, msg));
        }
    })?;
    if let Some(e) = err {
        return Err(e);
    }
    out.extend(spec.scores(&pos, &score));
    Ok(out)
}

/// `for_each_row`, with the score replaced by `density`'s (one per row
/// passed on) when given.
fn for_each_scored(
    path: &str,
    stat: &str,
    density: Option<&[f64]>,
    mut f: impl FnMut(usize, &str, f64, f64),
) -> std::io::Result<RowCount> {
    let mut i = 0;
    for_each_row(path, stat, |number, line, freq, x| {
        i += 1;
        f(number, line, freq, density.map_or(x, |y| y[i - 1]));
    })
}

/// A file's result, filled by whichever thread wrote it: the file, and how
/// many of its written rows are extreme.
type Slot = std::sync::Mutex<Option<std::io::Result<(FileNorm, usize)>>>;

/// What one input became.
pub struct FileNorm {
    pub input: String,
    pub output: String,
    pub rows: usize,
    /// Rows left out because their score or frequency is not a finite
    /// number, and the line of the first.
    pub not_finite: usize,
    pub first_not_finite: usize,
    pub written: usize,
    /// Its windows, unranked (rank all files' together), when asked for.
    pub windows: Vec<Window>,
    /// Its written scores' moments per chromosome.
    pub scales: ChromScales,
}

/// The chromosome of an output row: its first column.
fn chrom_of(line: &str) -> &str {
    line.split('\t').next().unwrap_or("")
}

/// The result of a joint normalisation.
pub struct Normalised {
    pub bins: GroupedBins,
    pub cutoffs: (f64, f64),
    pub files: Vec<FileNorm>,
    /// Written rows at or beyond a cutoff, over all files.
    pub extreme: usize,
    /// The written scores' moments per chromosome, over all files.
    pub scales: ChromScales,
}

/// Normalise the outputs `paths` of statistic `stat` jointly: one set of bins from every
/// row of every file, in the order given (as selscan sums them), then each
/// file written as `<file>.<bins>bins.norm` (`.gz` and BGZF for a `.gz`
/// input), up to `threads` files at a time. The plain columns are
/// copied as they are. With `windows`, each file's written loci are also
/// gathered into windows, returned unranked: for that each chromosome's rows
/// must be together and sorted by position, and a file where they are not is
/// an error. With `density` (iHH12), the
/// score standardised is `DensitySpec::scores`' and the files are named
/// `<file>.density.norm`. `method` sets the centre and scale and the
/// p-value columns; median and MAD hold every score. `grouping` sets
/// which chromosomes share bins.
#[allow(clippy::too_many_arguments)]
pub fn normalise_files(
    paths: &[String],
    stat: &str,
    spec: BinSpec,
    crit: Crit,
    windows: Option<WindowSpec>,
    density: Option<DensitySpec>,
    method: NormMethod,
    grouping: Grouping,
    threads: usize,
) -> std::io::Result<Normalised> {
    // With --density-norm, one read more: every file's scores, kept.
    let scores: Option<Vec<Vec<f64>>> = density
        .map(|d| paths.iter().map(|p| density_scores(p, stat, d)).collect())
        .transpose()?;
    let scores_of = |k: usize| scores.as_ref().map(|s| s[k].as_slice());
    // Pass 1 sums the bins, in file and row order, as selscan does.
    let mut sums = GroupSums::new(grouping, spec, method);
    // Equal-count bins: every frequency first, one more read.
    if sums.wants_freqs() {
        for (k, path) in paths.iter().enumerate() {
            for_each_scored(path, stat, scores_of(k), |_, line, f, _| {
                sums.count_freq(chrom_of(line), f)
            })?;
        }
    }
    for (k, path) in paths.iter().enumerate() {
        for_each_scored(path, stat, scores_of(k), |_, line, f, x| {
            sums.add(chrom_of(line), f, x)
        })?;
    }
    let mut bins = sums.finish();
    // --p-adjust is over every written score: one more read.
    if bins.adjusts() {
        let mut written = Vec::new();
        for (k, path) in paths.iter().enumerate() {
            for_each_scored(path, stat, scores_of(k), |_, line, f, x| {
                if let Some((z, true)) = bins.normalise(chrom_of(line), f, x) {
                    written.push(z);
                }
            })?;
        }
        bins.adjust(written.into_iter());
    }
    // --crit-percent needs every normalised score for its quantiles: one
    // more read.
    let one_tailed = NormFormat::of(stat).crit == CritKind::Upper;
    let cutoffs = NormFormat::of(stat).cutoffs(match crit {
        Crit::Value(_) => crit.cutoffs(&mut Vec::new(), one_tailed),
        Crit::Percent(_) => {
            let mut z = Vec::new();
            for (k, path) in paths.iter().enumerate() {
                for_each_scored(path, stat, scores_of(k), |_, line, f, x| {
                    z.extend(bins.normalise(chrom_of(line), f, x).map(|(z, _)| z))
                })?;
            }
            crit.cutoffs(&mut z, one_tailed)
        }
    });

    // Pass 2 writes each file; files are independent.
    // Named by the bins asked for, which equal-count bins may not all use.
    let nbins = spec.step_and_count().1;
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: Vec<Slot> = paths.iter().map(|_| std::sync::Mutex::new(None)).collect();
    std::thread::scope(|sc| {
        for _ in 0..threads.clamp(1, paths.len().max(1)) {
            sc.spawn(|| {
                loop {
                    let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(path) = paths.get(k) else { break };
                    let out = if density.is_some() {
                        density_norm_path(path)
                    } else if !NormFormat::of(stat).by_freq {
                        xp_norm_path(path)
                    } else {
                        norm_path(path, nbins)
                    };
                    let r = write_one(path, stat, &out, &bins, cutoffs, windows, scores_of(k));
                    *results[k].lock().unwrap() = Some(r);
                }
            });
        }
    });
    let mut files = Vec::new();
    let mut extreme = 0;
    let mut scales = ChromScales::default();
    for r in results {
        let (file, e) = r.into_inner().unwrap().unwrap()?;
        scales.merge(&file.scales);
        files.push(file);
        extreme += e;
    }
    Ok(Normalised {
        bins,
        cutoffs,
        files,
        extreme,
        scales,
    })
}

/// Write one normalised file; also returns how many written rows are
/// extreme.
fn write_one(
    path: &str,
    stat: &str,
    out: &str,
    bins: &GroupedBins,
    (lower, upper): (f64, f64),
    windows: Option<WindowSpec>,
    density: Option<&[f64]>,
) -> std::io::Result<(FileNorm, usize)> {
    let format = NormFormat::of(stat);
    let mut maker = windows.map(|w| WindowMaker::new(w, format.cutoffs(w.cutoffs((lower, upper)))));
    // For the windows: the current chromosome (none before the first row,
    // which may name an empty one), the chromosomes seen and the last
    // position of the current one. A locus before the last one would be counted in windows
    // that do not hold it.
    let mut chrom: Option<String> = None;
    let mut seen = std::collections::HashSet::new();
    let mut last_pos = 0u64;
    // A scan of a region started that chromosome's windows at the region.
    let regions = match windows {
        Some(_) => scan_regions(path, stat),
        None => Vec::new(),
    };
    let encoding = if out.ends_with(".gz") {
        Encoding::Bgzf
    } else {
        Encoding::Plain
    };
    let mut w = OutFile::create(out, encoding).map_err(named(out))?;
    w.text(&format!("{}\n", norm_header(output(stat), bins.method)))
        .map_err(named(out))?;
    let mut text = Vec::new();
    let (mut written, mut extreme) = (0, 0);
    // Moments of the chromosome being read; pushed when it changes.
    let mut scales = ChromScales::default();
    let (mut scale_chrom, mut moments) = (String::new(), Moments::default());
    let mut err = None;
    let count = for_each_scored(path, stat, density, |number, line, f, x| {
        let Some(group) = bins.of(chrom_of(line)) else {
            return;
        };
        let Some((z, true)) = group.normalise(f, x) else {
            return;
        };
        // The plain columns, as they are: up to the last one's tab.
        let plain = line
            .match_indices('\t')
            .nth(format.plain_cols - 1)
            .map_or(line, |(k, _)| &line[..k]);
        if let Some(m) = &mut maker {
            let mut fields = plain.split('\t');
            let (c, pos) = (fields.next().unwrap_or(""), fields.nth(1).unwrap_or(""));
            if chrom.as_deref() != Some(c) {
                if !seen.insert(c.to_string()) && err.is_none() {
                    let chrom = chrom.as_deref().unwrap_or_default();
                    err = Some(bad(
                        path,
                        number,
                        format!(
                            "chromosome {c} comes a second time, after {chrom}. Windows need \
                             each chromosome's rows together and sorted by position: sort the \
                             file, or pass --no-windows"
                        ),
                    ));
                }
                let from = regions.iter().find(|r| r.chrom == c && !r.is_whole());
                m.chromosome(c, from.map(|r| r.start));
                chrom = Some(c.to_string());
                last_pos = 0;
            }
            match pos.parse::<u64>() {
                Ok(pos) if pos < last_pos => {
                    if err.is_none() {
                        err = Some(bad(
                            path,
                            number,
                            format!(
                                "position {pos} follows {last_pos} on chromosome {c}. Windows \
                                 need each chromosome's rows sorted by position: sort the \
                                 file, or pass --no-windows"
                            ),
                        ));
                    }
                }
                Ok(pos) if err.is_none() => {
                    last_pos = pos;
                    m.push(pos, z)
                }
                Ok(_) => {}
                Err(_) if err.is_none() => {
                    err = Some(bad(
                        path,
                        number,
                        format!("position {pos:?} is not a number"),
                    ))
                }
                Err(_) => {}
            }
        }
        let crit = format.crit(z, (lower, upper));
        text.extend_from_slice(plain.as_bytes());
        text.push(b'\t');
        fixed6(&mut text, z);
        let _ = write!(text, "\t{crit}");
        let (lp, adj) = group.p_columns(z);
        for v in [lp, adj].into_iter().flatten() {
            text.push(b'\t');
            fixed6(&mut text, v);
        }
        text.push(b'\n');
        written += 1;
        extreme += (crit != 0) as usize;
        let c = chrom_of(line);
        if c != scale_chrom {
            if moments.n > 0 {
                scales.push(&scale_chrom, std::mem::take(&mut moments));
            }
            scale_chrom = c.to_string();
        }
        moments.add(z);
        if text.len() >= 1 << 20 && err.is_none() {
            err = w
                .write_all(&encoding.encode(std::mem::take(&mut text)))
                .map_err(named(out))
                .err();
        }
    })?;
    if let Some(e) = err {
        return Err(e);
    }
    w.write_all(&encoding.encode(text)).map_err(named(out))?;
    w.finish().map_err(named(out))?;
    if moments.n > 0 {
        scales.push(&scale_chrom, moments);
    }
    let file = FileNorm {
        input: path.to_string(),
        output: out.to_string(),
        rows: count.rows,
        not_finite: count.not_finite,
        first_not_finite: count.first_not_finite,
        written,
        windows: maker.map_or(Vec::new(), WindowMaker::finish),
        scales,
    };
    Ok((file, extreme))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::post::norm::Bins;

    fn tmp(name: &str) -> String {
        let d = std::env::temp_dir().join(format!("houki-files-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d.join(name).to_str().unwrap().to_string()
    }

    /// An iHS output with `n` rows at freq 0.3, scores 0, 1, ..., n-1.
    fn ihs_file(name: &str, chrom: &str, n: usize, extra: &str) -> String {
        let mut s = String::from("chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n");
        for i in 0..n {
            s += &format!(
                "{chrom}\t{i}\t{}\t0.300000\t1\t1\t{i}.000000\n",
                1000 * (i + 1)
            );
        }
        s += extra;
        let path = tmp(name);
        std::fs::write(&path, s).unwrap();
        path
    }

    #[test]
    fn files_share_one_set_of_bins() {
        // 30 rows in one file and 10 in another, all in one bin: scores
        // 0..29 and 0..9 normalised together, not each file on its own.
        let a = ihs_file("a.ihs.out", "1", 30, "1\t99\t99000\t0.3\t1\t1\t-9999\n");
        let b = ihs_file("b.ihs.out", "2", 10, "");
        let done = normalise_files(
            &[a.clone(), b.clone()],
            "ihs",
            BinSpec::Count(10),
            Crit::Value(2.0),
            None,
            None,
            NormMethod::default(),
            Grouping::Genome,
            2,
        )
        .unwrap();
        let all: Vec<f64> = (0..30).chain(0..10).map(|i| i as f64).collect();
        let want = Bins::new(all.iter().map(|&x| (0.3, x)), BinSpec::Count(10));
        let got = &done.bins.groups[0].1;
        // 0.3 is in bin 3, [0.3, 0.4) (selscan 3.0.1 put it in bin 2: its
        // upper edge 3 * 0.1 is 0.30000000000000004).
        assert_eq!(got.n, want.n);
        assert_eq!(got.n[3], 40);
        assert_eq!(
            (got.mean[3], got.variance[3]),
            (want.mean[3], want.variance[3])
        );
        // The missing score (-9999) is read but neither binned nor written.
        assert_eq!((done.files[0].rows, done.files[0].written), (31, 30));
        assert_eq!(done.files[1].output, format!("{b}.10bins.norm"));
        let text = std::fs::read_to_string(&done.files[1].output).unwrap();
        let first = text.lines().nth(1).unwrap();
        let z = (0.0 - want.mean[3]) / want.variance[3].sqrt();
        assert_eq!(
            first,
            format!("2\t0\t1000\t0.300000\t1\t1\t0.000000\t{z:.6}\t0")
        );
    }

    fn norm(
        paths: &[String],
        windows: Option<WindowSpec>,
        method: NormMethod,
    ) -> std::io::Result<Normalised> {
        normalise_files(
            paths,
            "ihs",
            BinSpec::Count(10),
            Crit::Value(2.0),
            windows,
            None,
            method,
            Grouping::Genome,
            2,
        )
    }

    fn windows() -> WindowSpec {
        WindowSpec {
            size: 10_000,
            step: 10_000,
            offset: 0,
            min_snps: 2,
            qbins: 2,
            crit: None,
            rank: Measure::Share,
        }
    }

    #[test]
    fn scores_that_are_not_finite_are_left_out_and_counted() {
        // One inf and one nan among 30 rows of one bin. They would turn the
        // bin's mean and SD, and with them every row's score, into NaN.
        let extra = "1\t90\t90000\t0.3\t1\t1\tinf\n1\t91\t91000\t0.3\t1\t1\tNaN\n";
        let with = ihs_file("inf.ihs.out", "1", 30, extra);
        let plain = ihs_file("noinf.ihs.out", "1", 30, "");
        let a = norm(std::slice::from_ref(&with), None, NormMethod::default()).unwrap();
        let b = norm(std::slice::from_ref(&plain), None, NormMethod::default()).unwrap();
        let f = &a.files[0];
        assert_eq!((f.rows, f.written, f.not_finite), (32, 30, 2));
        assert_eq!(f.first_not_finite, 32, "the header is line 1");
        assert_eq!(b.files[0].not_finite, 0);
        let rows = |n: &Normalised| std::fs::read_to_string(&n.files[0].output).unwrap();
        assert_eq!(rows(&a), rows(&b));
        assert!(!rows(&a).contains("NaN"));
    }

    #[test]
    fn a_bin_without_spread_is_not_written() {
        // 25 equal scores: SD 0. 25 scores of which 20 are equal: MAD 0.
        let mut flat = String::from("chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n");
        for i in 0..25 {
            flat += &format!("1\t{i}\t{}\t0.300000\t1\t1\t0.500000\n", 1000 * (i + 1));
            let x = if i < 20 { 1.0 } else { i as f64 };
            flat += &format!("1\t{i}\t{}\t0.700000\t1\t1\t{x:.6}\n", 1000 * (i + 1) + 1);
        }
        let path = tmp("flat.ihs.out");
        std::fs::write(&path, flat).unwrap();
        let sd = norm(std::slice::from_ref(&path), None, NormMethod::default()).unwrap();
        assert_eq!((sd.files[0].rows, sd.files[0].written), (50, 25));
        assert_eq!(sd.bins.groups[0].1.flat(), 25);
        let mad = NormMethod {
            scale: crate::post::norm::Scale::Mad,
            ..NormMethod::default()
        };
        let mad = norm(std::slice::from_ref(&path), None, mad).unwrap();
        assert_eq!(mad.files[0].written, 0);
        assert_eq!(mad.bins.groups[0].1.flat(), 50);
        for n in [&sd, &mad] {
            let text = std::fs::read_to_string(&n.files[0].output).unwrap();
            assert!(!text.contains("NaN") && !text.contains("inf"), "{text}");
        }
    }

    #[test]
    fn a_normalised_file_is_refused_before_anything_is_written() {
        let a = ihs_file("twice.ihs.out", "1", 30, "");
        let done = norm(std::slice::from_ref(&a), None, NormMethod::default()).unwrap();
        let out = done.files[0].output.clone();
        let before = std::fs::read(&out).unwrap();
        // As a pattern like twice.ihs.out* gives them: the scan's output and
        // its .norm, which is also the file the first would be written to.
        let e = norm(&[a, out.clone()], None, NormMethod::default())
            .err()
            .unwrap();
        assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
        assert!(e.to_string().contains("already normalised"), "{e}");
        assert!(e.to_string().starts_with(&out), "{e}");
        assert_eq!(std::fs::read(&out).unwrap(), before);
    }

    #[test]
    fn windows_refuse_rows_out_of_order() {
        let head = "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n";
        let row =
            |c: &str, pos: u64| format!("{c}\t0\t{pos}\t0.300000\t1\t1\t{}.000000\n", pos % 7);
        let file = |name: &str, order: &[(&str, u64)]| {
            let path = tmp(name);
            let rows: String = order.iter().map(|&(c, p)| row(c, p)).collect();
            std::fs::write(&path, format!("{head}{rows}")).unwrap();
            path
        };
        let sorted: Vec<(&str, u64)> = (1..=30).map(|i| ("1", 1000 * i)).collect();
        let mut shuffled = sorted.clone();
        shuffled.swap(3, 20);
        let mut split = sorted.clone();
        split.insert(10, ("2", 500));
        let ok = file("sorted.ihs.out", &sorted);
        let n = norm(
            std::slice::from_ref(&ok),
            Some(windows()),
            NormMethod::default(),
        )
        .unwrap();
        assert_eq!(n.files[0].windows.iter().map(|w| w.n).sum::<usize>(), 30);
        for (name, order, line, what) in [
            (
                "shuffled.ihs.out",
                &shuffled,
                "line 6",
                "position 5000 follows 21000",
            ),
            (
                "split.ihs.out",
                &split,
                "line 13",
                "chromosome 1 comes a second time",
            ),
        ] {
            let path = file(name, order);
            let e = norm(
                std::slice::from_ref(&path),
                Some(windows()),
                NormMethod::default(),
            )
            .err()
            .unwrap();
            assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
            assert!(
                e.to_string().contains(line) && e.to_string().contains(what),
                "{e}"
            );
            // Without windows the order does not matter: the same bins.
            let free = norm(std::slice::from_ref(&path), None, NormMethod::default()).unwrap();
            assert_eq!(free.files[0].written, order.len());
        }
    }

    /// Found by fuzzing: the first row's chromosome was compared with an
    /// empty name, so a file that begins with one started no chromosome and
    /// the windows panicked.
    #[test]
    fn windows_take_an_empty_chromosome_name() {
        let path = ihs_file("nameless.ihs.out", "", 30, "");
        let n = norm(
            std::slice::from_ref(&path),
            Some(windows()),
            NormMethod::default(),
        )
        .unwrap();
        assert_eq!(n.files[0].windows.iter().map(|w| w.n).sum::<usize>(), 30);
        assert!(n.files[0].windows.iter().all(|w| w.chrom.is_empty()));
    }

    #[test]
    fn gzip_in_gzip_out_and_bad_input() {
        use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
        use std::io::Read;
        let plain = std::fs::read(ihs_file("c.ihs.out", "1", 25, "")).unwrap();
        let gz = tmp("c.ihs.out.gz");
        let mut e = GzEncoder::new(Vec::new(), Compression::default());
        e.write_all(&plain).unwrap();
        std::fs::write(&gz, e.finish().unwrap()).unwrap();
        let done = normalise_files(
            std::slice::from_ref(&gz),
            "ihs",
            BinSpec::Count(10),
            Crit::Value(2.0),
            None,
            None,
            NormMethod::default(),
            Grouping::Genome,
            1,
        )
        .unwrap();
        assert_eq!(done.files[0].output, tmp("c.ihs.out.10bins.norm.gz"));
        let mut text = String::new();
        let bytes = std::fs::read(&done.files[0].output).unwrap();
        MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut text)
            .unwrap();
        assert_eq!(text.lines().count(), 26);
        // Not an iHS output, or a short row: InvalidData naming file and line.
        let bad = tmp("bad.txt");
        std::fs::write(&bad, "pos\tihs\n1\t2\n").unwrap();
        let short = tmp("short.ihs.out");
        std::fs::write(
            &short,
            "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n1\t0\t5\t0.5\n",
        )
        .unwrap();
        for (path, line) in [(bad, "line 1"), (short, "line 2")] {
            let e = normalise_files(
                &[path],
                "ihs",
                BinSpec::Count(10),
                Crit::Value(2.0),
                None,
                None,
                NormMethod::default(),
                Grouping::Genome,
                1,
            )
            .err()
            .unwrap();
            assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
            assert!(e.to_string().contains(line), "{e}");
        }
    }
}
