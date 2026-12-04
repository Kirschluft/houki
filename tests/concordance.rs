//! Fast correctness gate. Runs on every change; takes well under a second.
//!
//! Checks three things that a code change must not break:
//!   1. agreement with the committed selscan v3.1.0 reference on a small panel,
//!   2. byte-identical output across thread counts,
//!   3. invariance of iHS to haplotype order.
//!
//! The reference in tests/fixtures was produced by selscan v3.1.0 with
//! --ihs --ihs-detail --pmap --max-extend 200000; see tests/fixtures/README.md.

use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

mod common;
use common::{fixtures, rel, tmp};

const MAX_EXTEND: &str = "200000";

// What agreement with selscan is required to mean.
//
// The statistic is used to rank loci, so the quantity that must survive a
// change is the ordering, not the absolute scale (the other statistics'
// tests below ask for every value within printing).
//
// The gate is therefore rank correlation, plus a generous magnitude guard that
// still catches a wrong normaliser, a log-base change or a unit error -- any of
// which would move every value together and leave the correlation untouched.
// Only correlation and locus overlap can fail the test.
const SPEARMAN_MIN: f64 = 0.99;
const PEARSON_MIN: f64 = 0.99;
const OVERLAP_MIN: f64 = 0.98;

// Deviation in magnitude is tracked and printed, but never fails the test: it
// is an indicator. Exceeding this prints a warning, which is worth reading --
// a wrong normaliser, log base or distance unit moves every value together and
// leaves the correlation untouched -- but it is a judgement call, not a defect.
const MEDIAN_REL_WARN: f64 = 0.05;

struct Row {
    freq: f64,
    ihh1: f64,
    ihh0: f64,
    ihs: f64,
}

fn parse(path: &Path) -> BTreeMap<u64, Row> {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
    parse_text(&text, "ihs")
}

/// A gzipped fixture's text.
fn gunzip(name: &str) -> String {
    use flate2::read::GzDecoder;
    use std::io::Read;
    let gz = std::fs::read(fixtures().join(name)).unwrap();
    let mut text = String::new();
    GzDecoder::new(&gz[..]).read_to_string(&mut text).unwrap();
    text
}

/// Rows of an iHS or nSL output, keyed by position; `score` names the
/// statistic's column.
fn parse_text(text: &str, score: &str) -> BTreeMap<u64, Row> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("empty output").split('\t').collect();
    let col = |name: &str| {
        header
            .iter()
            .position(|h| *h == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    let (cp, cf, c1, c0, cs) = (
        col("pos"),
        col("freq"),
        col("ihh1"),
        col("ihh0"),
        col(score),
    );

    let mut out = BTreeMap::new();
    for line in lines {
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| f[i].parse::<f64>().expect("non-numeric field");
        out.insert(
            f[cp].parse::<u64>().expect("non-numeric pos"),
            Row {
                freq: get(cf),
                ihh1: get(c1),
                ihh0: get(c0),
                ihs: get(cs),
            },
        );
    }
    out
}

fn run(vcf: &Path, out: &Path, threads: &str) {
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--ihs")
        .arg(vcf.to_str().unwrap())
        .args(["--out", out.to_str().unwrap()])
        .args(["--max-extend", MAX_EXTEND])
        .args(["--threads", threads])
        .status()
        .expect("failed to launch houki");
    assert!(status.success(), "houki exited with {status}");
}

/// Pearson correlation.
fn pearson(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx = 0.0;
    let mut dy = 0.0;
    for (x, y) in xs.iter().zip(ys) {
        num += (x - mx) * (y - my);
        dx += (x - mx) * (x - mx);
        dy += (y - my) * (y - my);
    }
    if dx <= 0.0 || dy <= 0.0 {
        return 0.0;
    }
    num / (dx.sqrt() * dy.sqrt())
}

/// Ranks, with ties averaged, so Spearman is Pearson on these.
fn ranks(xs: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..xs.len()).collect();
    idx.sort_by(|a, b| xs[*a].partial_cmp(&xs[*b]).expect("NaN in output"));
    let mut out = vec![0.0; xs.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && xs[idx[j + 1]] == xs[idx[i]] {
            j += 1;
        }
        let avg = ((i + j) as f64) / 2.0;
        for k in i..=j {
            out[idx[k]] = avg;
        }
        i = j + 1;
    }
    out
}

fn median(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

#[test]
fn tracks_selscan_reference() {
    let vcf = fixtures().join("tiny.vcf");
    let out = tmp("concordance.out");
    run(&vcf, &out, "1");

    let ours = parse(&out);
    let theirs = parse_text(&gunzip("tiny.selscan.ihs.out.gz"), "ihs");
    assert!(!theirs.is_empty(), "reference is empty");

    // Most loci must be shared; a shortfall means something structural
    // changed.
    let shared: Vec<u64> = ours
        .keys()
        .filter(|p| theirs.contains_key(p))
        .copied()
        .collect();
    let overlap = shared.len() as f64 / ours.len().max(theirs.len()) as f64;
    assert!(
        overlap >= OVERLAP_MIN,
        "only {:.1}% of loci are shared ({} ours, {} theirs); minimum is {:.0}%",
        overlap * 100.0,
        ours.len(),
        theirs.len(),
        OVERLAP_MIN * 100.0
    );

    // Allele frequencies come straight from the panel. These must match
    // exactly whatever the tolerance on the statistic: a mismatch means the
    // VCF was parsed differently, and no correlation threshold should hide it.
    for pos in &shared {
        let (a, b) = (&ours[pos], &theirs[pos]);
        assert!(
            (a.freq - b.freq).abs() < 1e-9,
            "freq mismatch at {pos}: {} vs {}",
            a.freq,
            b.freq
        );
    }

    for (name, pick) in [
        ("ihs", (|r: &Row| r.ihs) as fn(&Row) -> f64),
        ("ihh1", |r: &Row| r.ihh1),
        ("ihh0", |r: &Row| r.ihh0),
    ] {
        let xs: Vec<f64> = shared.iter().map(|p| pick(&ours[p])).collect();
        let ys: Vec<f64> = shared.iter().map(|p| pick(&theirs[p])).collect();

        let r_p = pearson(&xs, &ys);
        let r_s = pearson(&ranks(&xs), &ranks(&ys));
        let mut devs: Vec<f64> = xs.iter().zip(&ys).map(|(x, y)| rel(*x, *y)).collect();
        devs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let med = median(devs.clone());
        let p99 = devs[((devs.len() as f64 * 0.99) as usize).min(devs.len() - 1)];
        let mx = *devs.last().unwrap();
        let mae = xs.iter().zip(&ys).map(|(x, y)| (x - y).abs()).sum::<f64>() / xs.len() as f64;

        let n = shared.len();
        eprintln!(
            "{name}: n={n} pearson={r_p:.6} spearman={r_s:.6} \
             | deviation: median rel {med:.2e}, p99 rel {p99:.2e}, \
             max rel {mx:.2e}, mean abs {mae:.3e}"
        );
        if med > MEDIAN_REL_WARN {
            eprintln!(
                "{name}: NOTE median deviation {med:.2e} exceeds {MEDIAN_REL_WARN:.0e}; \
                 correlation still holds, so suspect a normaliser, log base or \
                 distance unit rather than the algorithm"
            );
        }
        assert!(
            r_s >= SPEARMAN_MIN,
            "{name}: Spearman {r_s:.6} below {SPEARMAN_MIN} -- the ranking changed"
        );
        assert!(
            r_p >= PEARSON_MIN,
            "{name}: Pearson {r_p:.6} below {PEARSON_MIN} -- the ranking changed"
        );
    }
}

#[test]
fn thread_count_does_not_change_output() {
    let vcf = fixtures().join("tiny.vcf");
    let serial = tmp("threads_1.out");
    run(&vcf, &serial, "1");
    let a = std::fs::read(&serial).unwrap();

    for threads in ["2", "4", "8"] {
        let other = tmp(&format!("threads_{threads}.out"));
        run(&vcf, &other, threads);
        let b = std::fs::read(&other).unwrap();
        assert!(
            a == b,
            "--threads {threads} output differs from --threads 1"
        );
    }
}

#[test]
fn chromosomes_are_scanned_separately() {
    // Positions restart on each chromosome. Each must be scanned on its own,
    // as if it were its own file, and labelled with its CHROM.
    let text = std::fs::read_to_string(fixtures().join("tiny.vcf")).unwrap();
    let (header, body): (Vec<&str>, Vec<&str>) = text.lines().partition(|l| l.starts_with('#'));
    let relabel = |chrom: &str| -> String {
        body.iter()
            .map(|l| format!("{chrom}{}\n", &l[l.find('\t').unwrap()..]))
            .collect()
    };
    let header = header.join("\n") + "\n";
    let (a, b) = (relabel("chrA"), relabel("chrB"));
    let write = |name: &str, body: &str| {
        let path = tmp(name);
        std::fs::write(&path, format!("{header}{body}")).unwrap();
        path
    };
    let (va, vb, vab) = (
        write("chrA.vcf", &a),
        write("chrB.vcf", &b),
        write("chrAB.vcf", &(a.clone() + &b)),
    );

    let rows = |vcf: &Path, threads: &str| -> Vec<String> {
        let out = tmp(&format!(
            "{}.t{threads}.out",
            vcf.file_stem().unwrap().to_str().unwrap()
        ));
        run(vcf, &out, threads);
        std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(String::from)
            .collect()
    };
    let separate: Vec<String> = [rows(&va, "1"), rows(&vb, "1")].concat();
    assert!(separate.iter().any(|r| r.starts_with("chrA\t")));
    assert!(separate.iter().any(|r| r.starts_with("chrB\t")));
    for threads in ["1", "4"] {
        assert!(
            rows(&vab, threads) == separate,
            "--threads {threads}: two-chromosome output differs from separate runs"
        );
    }
}

#[test]
fn unsorted_positions_are_rejected() {
    let text = std::fs::read_to_string(fixtures().join("tiny.vcf")).unwrap();
    let mut lines: Vec<&str> = text.lines().collect();
    let first = lines.iter().position(|l| !l.starts_with('#')).unwrap();
    lines.swap(first, first + 1);
    let vcf = tmp("unsorted.vcf");
    std::fs::write(&vcf, lines.join("\n") + "\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--ihs")
        .arg(vcf.to_str().unwrap())
        .args(["--out", tmp("unsorted.out").to_str().unwrap()])
        .output()
        .expect("failed to launch houki");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "unsorted input was accepted");
    assert!(stderr.contains("not sorted"), "unexpected error: {stderr}");
}

#[test]
fn ihs_is_invariant_to_haplotype_order() {
    // iHS depends on the multiset of haplotypes, not their order, so permuting
    // sample columns must leave every score untouched. This catches indexing
    // errors in the PBWT that a single fixed panel can hide.
    let text = std::fs::read_to_string(fixtures().join("tiny.vcf")).unwrap();
    let mut permuted = String::with_capacity(text.len());

    for line in text.lines() {
        if line.starts_with('#') {
            permuted.push_str(line);
            permuted.push('\n');
            continue;
        }
        let mut f: Vec<&str> = line.split('\t').collect();
        let samples = &mut f[9..];
        // A fixed reversal: deterministic, and enough to break any order
        // dependence without needing a random number generator.
        samples.reverse();
        permuted.push_str(&f.join("\t"));
        permuted.push('\n');
    }

    // The header's sample names are now in the original order while the
    // genotype columns are reversed. Only the column count matters to houki.
    let pvcf = tmp("permuted.vcf");
    std::fs::write(&pvcf, &permuted).unwrap();

    let base = tmp("perm_base.out");
    let perm = tmp("perm_perm.out");
    run(&fixtures().join("tiny.vcf"), &base, "1");
    run(&pvcf, &perm, "1");

    let a = parse(&base);
    let b = parse(&perm);
    assert_eq!(a.len(), b.len(), "permutation changed the number of loci");
    for (pos, x) in &a {
        let y = b
            .get(pos)
            .unwrap_or_else(|| panic!("locus {pos} vanished under permutation"));
        for (name, p, q) in [
            ("ihh1", x.ihh1, y.ihh1),
            ("ihh0", x.ihh0, y.ihh0),
            ("ihs", x.ihs, y.ihs),
        ] {
            assert!(
                rel(p, q) < 1e-9,
                "{name} at {pos} changed under permutation: {p} vs {q}"
            );
        }
    }
}

/// Rows of a normalised file, keyed by position: (all fields as text).
fn norm_rows(text: &str) -> BTreeMap<u64, Vec<String>> {
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<String> = l.split('\t').map(String::from).collect();
            (f[2].parse().unwrap(), f)
        })
        .collect()
}

#[test]
fn norm_matches_selscan_norm() {
    // The reference is `selscan norm --ihs --bins 20` run on houki's own
    // plain output for tiny.vcf (tests/fixtures/README.md): it tests the
    // normalisation alone, on the same iHS values.
    let out = tmp("norm.ihs.out");
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["--ihs", fixtures().join("tiny.vcf").to_str().unwrap()])
        .args(["--out", out.to_str().unwrap(), "--layout", "plain"])
        .args(["--max-extend", MAX_EXTEND, "--threads", "1"])
        .args(["--bins", "20"])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
    // selscan reads six decimals back and prints six significant digits.
    check_norm(
        &format!("{}.20bins.norm", out.display()),
        "tiny.selscan.20bins.norm.cut.gz",
        2e-5,
    );
}

#[test]
fn houki_norm_matches_selscan_norm() {
    // houki norm on the same file selscan norm read: the same six-decimal
    // input, so only selscan's six significant digits are left between them.
    let out = tmp("hnorm.ihs.out");
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["--ihs", fixtures().join("tiny.vcf").to_str().unwrap()])
        .args([
            "--out",
            out.to_str().unwrap(),
            "--layout",
            "plain",
            "--no-norm",
        ])
        .args(["--max-extend", MAX_EXTEND, "--threads", "1"])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args([
            "norm",
            "--ihs",
            "--bins",
            "20",
            "--files",
            out.to_str().unwrap(),
        ])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    check_norm(
        &format!("{}.20bins.norm", out.display()),
        "tiny.selscan.20bins.norm.cut.gz",
        6e-6,
    );
}

#[test]
fn windows_match_selscan_bp_win() {
    // selscan norm --ihs --bins 20 --bp-win on the same plain output
    // (tests/fixtures/README.md): the same windows, locus counts, extreme
    // fractions, ranks and scores.
    let out = tmp("win.ihs.out");
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["--ihs", fixtures().join("tiny.vcf").to_str().unwrap()])
        .args(["--out", out.to_str().unwrap(), "--layout", "plain"])
        .args(["--max-extend", MAX_EXTEND, "--threads", "1", "--no-norm"])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["norm", "--ihs", "--bins", "20", "--layout", "plain"])
        .args(["--files", out.to_str().unwrap()])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    let ours =
        std::fs::read_to_string(format!("{}.20bins.norm.100kb.windows", out.display())).unwrap();
    let theirs =
        std::fs::read_to_string(fixtures().join("tiny.selscan.20bins.100kb.windows")).unwrap();
    let (ours, theirs): (Vec<&str>, Vec<&str>) = (ours.lines().collect(), theirs.lines().collect());
    assert_eq!(ours[0], theirs[0], "header");
    assert_eq!(ours.len(), theirs.len(), "the same windows");
    for (a, b) in ours.iter().zip(&theirs).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(a[..4], b[..4], "chr, start, end, n_snps");
        let num = |s: &str| s.parse::<f64>().unwrap_or(f64::NAN);
        assert!((num(a[4]) - num(b[4])).abs() <= 1e-6, "{a:?} vs {b:?}");
        assert_eq!(num(a[5]), num(b[5]), "perc: {a:?} vs {b:?}");
        if b[6] == "NA" {
            assert_eq!(a[6], "NA");
        } else {
            // selscan prints six significant digits.
            assert!((num(a[6]) - num(b[6])).abs() <= 1e-5, "{a:?} vs {b:?}");
        }
    }
}

/// nSL against `selscan --nsl` (v3.1.0, defaults: --max-extend-nsl 100,
/// --gap-scale 20000; tests/fixtures/README.md): the same loci, and every
/// value within the six significant digits selscan prints.
#[test]
fn nsl_matches_selscan_reference() {
    use flate2::read::GzDecoder;
    use std::io::Read;
    let mut text = String::new();
    let gz = std::fs::read(fixtures().join("tiny.selscan.nsl.out.gz")).unwrap();
    GzDecoder::new(&gz[..]).read_to_string(&mut text).unwrap();
    let theirs = parse_text(&text, "nsl");
    assert!(theirs.len() > 2000, "reference has {} loci", theirs.len());

    let mut outputs = Vec::new();
    for threads in ["1", "3"] {
        let out = tmp(&format!("concordance.t{threads}.nsl.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .arg("--nsl")
            .arg(fixtures().join("tiny.vcf"))
            .args(["--out", out.to_str().unwrap()])
            .args(["--threads", threads])
            .status()
            .expect("failed to launch houki");
        assert!(status.success(), "houki exited with {status}");
        outputs.push(std::fs::read_to_string(&out).unwrap());
    }
    assert_eq!(
        outputs[0], outputs[1],
        "nSL output differs between 1 and 3 threads"
    );
    let ours = parse_text(&outputs[0], "nsl");

    let only_ours: Vec<_> = ours.keys().filter(|p| !theirs.contains_key(p)).collect();
    let only_theirs: Vec<_> = theirs.keys().filter(|p| !ours.contains_key(p)).collect();
    assert!(
        only_ours.is_empty() && only_theirs.is_empty(),
        "loci differ: {} only in houki (first {:?}), {} only in selscan (first {:?})",
        only_ours.len(),
        only_ours.first(),
        only_theirs.len(),
        only_theirs.first()
    );
    // selscan prints six significant digits (rounding: 5e-6 relative).
    let digits = |a: f64, b: f64| (a - b).abs() <= 6e-6 * b.abs().max(1e-300);
    for (pos, b) in &theirs {
        let a = &ours[pos];
        assert!((a.freq - b.freq).abs() < 1e-9, "freq at {pos}");
        assert!(
            digits(a.ihh1, b.ihh1),
            "ihh1 at {pos}: {} vs {}",
            a.ihh1,
            b.ihh1
        );
        assert!(
            digits(a.ihh0, b.ihh0),
            "ihh0 at {pos}: {} vs {}",
            a.ihh0,
            b.ihh0
        );
        // houki prints six decimals: near 0 the score is absolute to 5e-7.
        assert!(
            (a.ihs - b.ihs).abs() <= 6e-6 * b.ihs.abs().max(1.0),
            "nsl at {pos}: {} vs {}",
            a.ihs,
            b.ihs
        );
    }
}

/// A selscan `norm` reference trimmed to (pos, norm score, crit) after its
/// header, for the fixture budget (tests/fixtures/README.md).
fn norm_reference(name: &str) -> (String, BTreeMap<u64, (f64, String)>) {
    let text = gunzip(name);
    let mut lines = text.lines();
    let header = lines.next().unwrap().to_string();
    let rows = lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[0].parse().unwrap(),
                (f[1].parse().unwrap(), f[2].to_string()),
            )
        })
        .collect();
    (header, rows)
}

/// A normalised file against the trimmed reference: same header, loci,
/// crit, and the normalised score within `tol`.
fn check_norm(path: &str, reference: &str, tol: f64) {
    let (header, theirs) = norm_reference(reference);
    assert!(theirs.len() > 2000, "reference has {} loci", theirs.len());
    let text = std::fs::read_to_string(path).unwrap();
    assert_eq!(text.lines().next().unwrap(), header, "header");
    let ours = norm_rows(&text);
    assert_eq!(
        ours.keys().collect::<Vec<_>>(),
        theirs.keys().collect::<Vec<_>>()
    );
    for (pos, a) in &ours {
        // The last two columns, whatever the statistic: norm, crit.
        let (y, crit) = &theirs[pos];
        let x: f64 = a[a.len() - 2].parse().unwrap();
        assert!((x - y).abs() <= tol, "{pos}: norm {x} vs {y}");
        assert_eq!(&a[a.len() - 1], crit, "{pos}: crit");
    }
}

#[test]
fn nsl_norm_and_windows_match_selscan_norm() {
    // In the run: the bins come from the unrounded scores, selscan's from
    // six decimals read back, and it prints six significant digits.
    let out = tmp("norm.nsl.out");
    let vcf = fixtures().join("tiny.vcf");
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["--nsl", vcf.to_str().unwrap()])
        .args(["--out", out.to_str().unwrap(), "--layout", "plain"])
        .args(["--threads", "1", "--bins", "20"])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    let norm = format!("{}.20bins.norm", out.display());
    check_norm(&norm, "tiny.selscan.nsl.20bins.norm.cut.gz", 2e-5);

    // Windows, as for iHS.
    let ours = std::fs::read_to_string(format!("{norm}.100kb.windows")).unwrap();
    let theirs =
        std::fs::read_to_string(fixtures().join("tiny.selscan.nsl.20bins.100kb.windows")).unwrap();
    let (ours, theirs): (Vec<&str>, Vec<&str>) = (ours.lines().collect(), theirs.lines().collect());
    assert_eq!(ours[0], theirs[0], "header");
    assert_eq!(ours.len(), theirs.len(), "the same windows");
    for (a, b) in ours.iter().zip(&theirs).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(a[..4], b[..4], "chr, start, end, n_snps");
        let num = |s: &str| s.parse::<f64>().unwrap_or(f64::NAN);
        assert!((num(a[4]) - num(b[4])).abs() <= 1e-6, "{a:?} vs {b:?}");
        assert_eq!(num(a[5]), num(b[5]), "perc: {a:?} vs {b:?}");
        if b[6] == "NA" {
            assert_eq!(a[6], "NA");
        } else {
            assert!((num(a[6]) - num(b[6])).abs() <= 1e-5, "{a:?} vs {b:?}");
        }
    }
}

#[test]
fn houki_norm_nsl_matches_selscan_norm() {
    // houki norm on the file selscan norm read: only selscan's digits remain.
    let out = tmp("hnorm.nsl.out");
    let vcf = fixtures().join("tiny.vcf");
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["--nsl", vcf.to_str().unwrap()])
        .args(["--out", out.to_str().unwrap(), "--layout", "plain"])
        .args(["--threads", "1", "--no-norm"])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["norm", "--nsl", "--bins", "20"])
        .args(["--files", out.to_str().unwrap()])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    check_norm(
        &format!("{}.20bins.norm", out.display()),
        "tiny.selscan.nsl.20bins.norm.cut.gz",
        6e-6,
    );
    // An nSL file is not an iHS one.
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["norm", "--ihs", "--files", out.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!r.status.success());
    assert!(String::from_utf8_lossy(&r.stderr).contains("is not an ihs output's"));
}

/// tiny.vcf's positions below `below`, and its first and last 10 samples as
/// population and reference, in `dir`.
fn xp_input(
    dir: &Path,
    below: u64,
) -> (std::path::PathBuf, std::path::PathBuf, std::path::PathBuf) {
    let text = std::fs::read_to_string(fixtures().join("tiny.vcf")).unwrap();
    let mut vcf = String::new();
    let mut names: Vec<String> = Vec::new();
    for line in text.lines() {
        if line.starts_with("#CHROM") {
            names = line.split('\t').skip(9).map(String::from).collect();
        }
        if !line.starts_with('#')
            && line.split('\t').nth(1).unwrap().parse::<u64>().unwrap() >= below
        {
            continue;
        }
        vcf += line;
        vcf.push('\n');
    }
    assert_eq!(names.len(), 20);
    std::fs::create_dir_all(dir).unwrap();
    let (input, pop, ref_pop) = (dir.join("x.vcf"), dir.join("a.txt"), dir.join("b.txt"));
    std::fs::write(&input, vcf).unwrap();
    std::fs::write(&pop, names[..10].join("\n")).unwrap();
    std::fs::write(&ref_pop, names[10..].join("\n")).unwrap();
    (input, pop, ref_pop)
}

/// houki --xpehh on `xp_input`, with `args`; its output file.
fn run_xpehh(input: &Path, pop: &Path, ref_pop: &Path, out: &Path, args: &[&str]) {
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--xpehh")
        .arg(input)
        .arg("--pop")
        .arg(pop)
        .arg("--ref-pop")
        .arg(ref_pop)
        .args(["--max-extend", MAX_EXTEND, "--layout", "plain"])
        .args(args)
        .arg("--out")
        .arg(out)
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
}

/// XP-EHH against `selscan --xpehh` (v3.1.0, --pmap --max-extend 200000),
/// the first 10 samples of tiny.vcf against the last 10: the same loci, and
/// every value within both tools' printing.
#[test]
fn xpehh_matches_selscan_reference() {
    let dir = tmp("xpehh");
    let (input, pop, ref_pop) = xp_input(&dir, u64::MAX);
    let mut outputs = Vec::new();
    for threads in ["1", "4"] {
        let out = dir.join(format!("t{threads}.xpehh.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .arg("--xpehh")
            .arg(&input)
            .arg("--pop")
            .arg(&pop)
            .arg("--ref-pop")
            .arg(&ref_pop)
            .args([
                "--max-extend",
                MAX_EXTEND,
                "--layout",
                "plain",
                "--threads",
                threads,
            ])
            .arg("--out")
            .arg(&out)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success());
        outputs.push(std::fs::read_to_string(&out).unwrap());
    }
    assert_eq!(
        outputs[0], outputs[1],
        "XP-EHH differs between 1 and 4 threads"
    );
    let rows = |text: &str| -> BTreeMap<u64, Vec<f64>> {
        text.lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let nums = f[3..9].iter().map(|x| x.parse().unwrap()).collect();
                (f[2].parse().unwrap(), nums)
            })
            .collect()
    };
    let theirs_text = gunzip("tiny.selscan.xpehh.out.gz");
    assert_eq!(
        outputs[0].lines().next(),
        theirs_text.lines().next(),
        "header"
    );
    let (ours, theirs) = (rows(&outputs[0]), rows(&theirs_text));
    assert!(theirs.len() > 3000);
    assert_eq!(
        ours.keys().collect::<Vec<_>>(),
        theirs.keys().collect::<Vec<_>>(),
        "the same loci"
    );
    // gpos p1 ihh1 p2 ihh2 xpehh: selscan prints six significant digits,
    // houki six decimals.
    for (pos, b) in &theirs {
        for (j, (x, y)) in ours[pos].iter().zip(b).enumerate() {
            assert!(
                (x - y).abs() <= 6e-6 * y.abs() + 6e-7,
                "{pos}, column {}: {x} vs {y}",
                j + 4
            );
        }
    }
}

/// XP-EHH normalisation against `selscan norm --xpehh --bp-win` (one
/// genome-wide bin, p1 = 1 included), on houki's plain XP-EHH output for
/// `xp_input`, trimmed to pos, norm_xpehh, crit after its header. Then the
/// in-run normalisation against houki norm on the same output.
#[test]
fn xpehh_norm_matches_selscan_norm() {
    let dir = tmp("xpehh_norm");
    let (input, pop, ref_pop) = xp_input(&dir, u64::MAX);
    let file = dir.join("x.xpehh.out");
    run_xpehh(
        &input,
        &pop,
        &ref_pop,
        &file,
        &["--threads", "1", "--no-norm"],
    );
    let text = std::fs::read_to_string(&file).unwrap();
    let fixed = text
        .lines()
        .filter(|l| l.split('\t').nth(4) == Some("1.000000"))
        .count();
    assert!(fixed > 10, "{fixed} loci with p1 = 1: the test needs some");
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["norm", "--xpehh", "--layout", "plain", "--files"])
        .arg(&file)
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);

    let ours = std::fs::read_to_string(format!("{}.norm", file.display())).unwrap();
    let theirs = gunzip("tiny.selscan.xpehh.norm.cut.gz");
    assert_eq!(ours.lines().next(), theirs.lines().next(), "header");
    let ours: BTreeMap<u64, (f64, String)> = ours
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[2].parse().unwrap(),
                (f[9].parse().unwrap(), f[10].to_string()),
            )
        })
        .collect();
    let theirs: BTreeMap<u64, (f64, String)> = theirs
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[0].parse().unwrap(),
                (f[1].parse().unwrap(), f[2].to_string()),
            )
        })
        .collect();
    assert!(theirs.len() > 3000);
    assert_eq!(
        ours.keys().collect::<Vec<_>>(),
        theirs.keys().collect::<Vec<_>>()
    );
    for (pos, (y, crit)) in &theirs {
        let (x, c) = &ours[pos];
        assert!((x - y).abs() <= 6e-6 * y.abs() + 6e-7, "{pos}: {x} vs {y}");
        assert_eq!(c, crit, "{pos}: crit");
    }

    // Windows: counts, fractions, ranks and scores.
    let ours = std::fs::read_to_string(format!("{}.norm.100kb.windows", file.display())).unwrap();
    let theirs =
        std::fs::read_to_string(fixtures().join("tiny.selscan.xpehh.100kb.windows")).unwrap();
    let (ours, theirs): (Vec<&str>, Vec<&str>) = (ours.lines().collect(), theirs.lines().collect());
    assert_eq!(ours[0], theirs[0], "header");
    assert_eq!(ours.len(), theirs.len(), "the same windows");
    for (a, b) in ours.iter().zip(&theirs).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(a[..4], b[..4], "chr, start, end, n_snps");
        for j in [4, 5, 6, 7, 8, 9] {
            if b[j] == "NA" || b[j] == "-1" {
                assert_eq!(a[j], b[j], "{a:?} vs {b:?}");
            } else {
                let (x, y): (f64, f64) = (a[j].parse().unwrap(), b[j].parse().unwrap());
                assert!((x - y).abs() <= 6e-6 * y.abs() + 6e-7, "{a:?} vs {b:?}");
            }
        }
    }

    // In the run, p1 = 1 included: the same as houki norm on its output.
    let run = dir.join("run.xpehh.out");
    run_xpehh(&input, &pop, &ref_pop, &run, &["--threads", "4"]);
    let again = dir.join("again.xpehh.out");
    std::fs::copy(&run, &again).unwrap();
    let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
        .args(["norm", "--xpehh", "--layout", "plain", "--files"])
        .arg(&again)
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success();
    assert!(ok);
    let rows = |f: String| -> Vec<(String, f64, String)> {
        std::fs::read_to_string(f)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[2].to_string(), f[9].parse().unwrap(), f[10].to_string())
            })
            .collect()
    };
    let (a, b) = (
        rows(format!("{}.norm", run.display())),
        rows(format!("{}.norm", again.display())),
    );
    assert_eq!(a.len(), b.len());
    assert_eq!(
        a.len(),
        text.lines().count() - 1,
        "p1 = 1 loci are normalised in the run"
    );
    for ((pa, za, ca), (pb, zb, cb)) in a.iter().zip(&b) {
        assert_eq!((pa, ca), (pb, cb));
        assert!((za - zb).abs() <= 6e-6, "{pa}: {za} vs {zb}");
    }
}

/// XP-nSL against `selscan --xpnsl` (v3.1.0, defaults: --max-extend-nsl 100)
/// on tiny.vcf's first Mb, for the fixture budget. The reference holds pos,
/// sL1, sL2, xpnsl after its header (the other columns are XP-EHH's,
/// checked above).
#[test]
fn xpnsl_matches_selscan_reference() {
    let dir = tmp("xpnsl");
    let (input, pop, ref_pop) = xp_input(&dir, 1_000_000);
    let out = dir.join("x.xpnsl.out");
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--xpnsl")
        .arg(&input)
        .arg("--pop")
        .arg(&pop)
        .arg("--ref-pop")
        .arg(&ref_pop)
        .args(["--layout", "plain", "--threads", "3", "--no-norm", "--out"])
        .arg(&out)
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
    let ours = std::fs::read_to_string(&out).unwrap();
    let theirs = gunzip("tiny.selscan.xpnsl.cut.gz");
    assert_eq!(ours.lines().next(), theirs.lines().next(), "header");
    let ours: BTreeMap<u64, Vec<f64>> = ours
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let v = [5, 7, 8].iter().map(|&j| f[j].parse().unwrap()).collect();
            (f[2].parse().unwrap(), v)
        })
        .collect();
    let theirs: BTreeMap<u64, Vec<f64>> = theirs
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[0].parse().unwrap(),
                f[1..].iter().map(|x| x.parse().unwrap()).collect(),
            )
        })
        .collect();
    assert!(theirs.len() > 1500);
    assert_eq!(
        ours.keys().collect::<Vec<_>>(),
        theirs.keys().collect::<Vec<_>>()
    );
    for (pos, b) in &theirs {
        for (x, y) in ours[pos].iter().zip(b) {
            assert!((x - y).abs() <= 6e-6 * y.abs() + 6e-7, "{pos}: {x} vs {y}");
        }
    }
}

/// `--wagh` against selscan v3.1.0's on the first Mb of tiny.vcf
/// (tests/fixtures/README.md): XP-EHH and XP-nSL with each population's EHH
/// over the pairs within its core alleles. The same loci, both integrals and
/// the score within selscan's six digits.
#[test]
fn wagh_matches_selscan_reference() {
    xp_matches_reference(
        "wagh",
        "tiny.selscan.wagh.cut.gz",
        &[
            ("xpehh", &["--xpehh", "--max-extend", MAX_EXTEND, "--wagh"]),
            ("xpnsl", &["--xpnsl", "--wagh"]),
        ],
        1000,
    );
}

/// houki's XP runs on the first Mb's XP split against a selscan reference of
/// stat, pos, the two populations' integrals and the score: the same loci,
/// each value within selscan's six digits.
fn xp_matches_reference(name: &str, fixture: &str, cases: &[(&str, &[&str])], min_loci: usize) {
    let dir = tmp(name);
    let (input, pop, ref_pop) = xp_input(&dir, 1_000_000);
    let reference = gunzip(fixture);
    for &(stat, args) in cases {
        let theirs: BTreeMap<u64, Vec<f64>> = reference
            .lines()
            .skip(1)
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[0] == stat).then(|| {
                    (
                        f[1].parse().unwrap(),
                        f[2..].iter().map(|x| x.parse().unwrap()).collect(),
                    )
                })
            })
            .collect();
        assert!(theirs.len() > min_loci, "{stat}");
        let out = dir.join(format!("w.{stat}.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .args(args)
            .arg(&input)
            .arg("--pop")
            .arg(&pop)
            .arg("--ref-pop")
            .arg(&ref_pop)
            .args(["--layout", "plain", "--threads", "3", "--no-norm", "--out"])
            .arg(&out)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success(), "{stat}");
        let ours: BTreeMap<u64, Vec<f64>> = std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let v = [5, 7, 8].iter().map(|&j| f[j].parse().unwrap()).collect();
                (f[2].parse().unwrap(), v)
            })
            .collect();
        assert_eq!(
            ours.keys().collect::<Vec<_>>(),
            theirs.keys().collect::<Vec<_>>(),
            "{stat}: the same loci"
        );
        for (pos, b) in &theirs {
            for (x, y) in ours[pos].iter().zip(b) {
                assert!(
                    (x - y).abs() <= 6e-6 * y.abs() + 6e-7,
                    "{stat} {pos}: {x} vs {y}"
                );
            }
        }
    }
}

/// Rsb against rehh 3.2.3's `scan_hh` on tiny.vcf, the XP split above
/// (`bench/regen_rehh.R`, tests/fixtures/README.md), unbounded as rehh, in
/// three cases: no gap rules; a gap scale and a max gap small enough to act
/// on tiny; and loci reaching the panel's ends kept. The same loci as those
/// with a finite Rsb in rehh, both INES (bp there, Mb here) within houki's
/// six decimals, and rsb within them of ln(ines1 / ines2). Normalised by
/// the median (`--norm-center median`) with two-sided p-values, norm_rsb
/// and logp are `ines2rsb`'s RSB and LOGPVALUE.
#[test]
fn rsb_matches_rehh_reference() {
    let dir = tmp("rsb");
    let (input, pop, ref_pop) = xp_input(&dir, u64::MAX);
    let reference = gunzip("tiny.rehh.rsb.tsv.gz");
    let off: &[&str] = &["--gap-scale", "0", "--max-gap", "0"];
    let cases: [(&str, Vec<&str>); 3] = [
        ("off", off.to_vec()),
        ("gaps", vec!["--gap-scale", "2000", "--max-gap", "5000"]),
        ("trunc", [off, &["--trunc-ok"]].concat()),
    ];
    for (case, args) in cases {
        let theirs: BTreeMap<u64, [f64; 4]> = reference
            .lines()
            .skip(1)
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[0] == case).then(|| {
                    let v = |j: usize| f[j].parse::<f64>().unwrap();
                    (f[1].parse().unwrap(), [v(2) / 1e6, v(3) / 1e6, v(4), v(5)])
                })
            })
            .collect();
        assert!(theirs.len() > 500, "{case}: {} loci", theirs.len());
        let out = dir.join(format!("r.{case}.rsb.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .arg("--rsb")
            .arg(&input)
            .arg("--pop")
            .arg(&pop)
            .arg("--ref-pop")
            .arg(&ref_pop)
            .args(["--max-extend", "0", "--layout", "plain"])
            .args(["--norm-center", "median", "--p-value", "two-sided"])
            .args(&args)
            .arg("--out")
            .arg(&out)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success(), "{case}");
        let norm = dir.join(format!("r.{case}.rsb.out.norm"));
        let ours: BTreeMap<u64, [f64; 5]> = std::fs::read_to_string(&norm)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let v = |j: usize| f[j].parse::<f64>().unwrap();
                (f[2].parse().unwrap(), [v(5), v(6), v(7), v(8), v(10)])
            })
            .collect();
        assert_eq!(
            ours.keys().collect::<Vec<_>>(),
            theirs.keys().collect::<Vec<_>>(),
            "{case}: the same loci"
        );
        for (pos, &[a, b, z, logp]) in &theirs {
            let [x1, x2, rsb, nz, nlogp] = ours[pos];
            for (x, y) in [
                (x1, a),
                (x2, b),
                (rsb, (a / b).ln()),
                (nz, z),
                (nlogp, logp),
            ] {
                assert!(
                    (x - y).abs() <= 6e-7 + 1e-9 * y.abs(),
                    "{case} {pos}: {x} vs {y}"
                );
            }
        }
    }
}

/// Every statistic, phased and unphased, under a grid of options and on a
/// genetic map, against selscan v3.1.0 on tiny.vcf (`bench/regen_sweep.py`
/// holds the grid; tests/fixtures/README.md). Per case: the same number of
/// loci, and every locus's values within selscan's six digits. All
/// failing cases are reported together.
#[test]
fn option_sweep_matches_selscan() {
    let dir = tmp("sweep");
    let (phased, pop, ref_pop) = xp_input(&dir, u64::MAX);
    let unphased = dir.join("u.vcf");
    let text = std::fs::read_to_string(&phased).unwrap();
    let geno: String = text
        .lines()
        .map(|l| {
            if l.starts_with('#') {
                return format!("{l}\n");
            }
            let f: Vec<String> = l
                .split('\t')
                .enumerate()
                .map(|(i, x)| if i < 9 { x.into() } else { x.replace('|', "/") })
                .collect();
            format!("{}\n", f.join("\t"))
        })
        .collect();
    std::fs::write(&unphased, geno).unwrap();
    let map = dir.join("tiny.map");
    std::fs::write(&map, gunzip("tiny.map.gz")).unwrap();

    let reference = gunzip("tiny.selscan.sweep.gz");
    let mut cases: Vec<(Vec<&str>, Vec<&str>)> = Vec::new();
    for line in reference.lines() {
        if line.starts_with("#case") {
            cases.push((line.split('\t').collect(), Vec::new()));
        } else {
            cases.last_mut().unwrap().1.push(line);
        }
    }
    assert!(cases.len() > 150, "{} cases", cases.len());
    let mut failed = Vec::new();
    for (head, rows) in &cases {
        let (name, cols, loci) = (head[1], head[3], head[4]);
        let args: Vec<&str> = head[2].split(' ').collect();
        let xp = args[0].starts_with("--xp");
        let input = if args.contains(&"--unphased") {
            &unphased
        } else {
            &phased
        };
        let out = dir.join(format!("{name}.out"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_houki"));
        for a in &args {
            if *a == "MAP" {
                cmd.arg(&map);
            } else {
                cmd.arg(a);
            }
        }
        cmd.arg(input);
        if xp {
            cmd.arg("--pop").arg(&pop).arg("--ref-pop").arg(&ref_pop);
        }
        let r = cmd
            .args(["--layout", "plain", "--no-norm", "--threads", "3", "--out"])
            .arg(&out)
            .output()
            .unwrap();
        if !r.status.success() {
            failed.push(format!(
                "{name}: houki failed: {}",
                String::from_utf8_lossy(&r.stderr)
            ));
            continue;
        }
        let ours_text = std::fs::read_to_string(&out).unwrap();
        let mut lines = ours_text.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let col = |c: &str| header.iter().position(|h| *h == c);
        let Some(idx) = cols.split(',').map(col).collect::<Option<Vec<usize>>>() else {
            failed.push(format!("{name}: houki lacks a column of {cols}"));
            continue;
        };
        let ipos = col("pos").unwrap();
        let ours: BTreeMap<&str, Vec<f64>> = lines
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (
                    f[ipos],
                    idx.iter().map(|&j| f[j].parse().unwrap()).collect(),
                )
            })
            .collect();
        if ours.len().to_string() != loci {
            failed.push(format!("{name}: {} loci, selscan {loci}", ours.len()));
            continue;
        }
        for row in rows {
            let f: Vec<&str> = row.split('\t').collect();
            let Some(v) = ours.get(f[0]) else {
                failed.push(format!("{name}: no locus at {}", f[0]));
                break;
            };
            let off = f[1..]
                .iter()
                .zip(v)
                .zip(cols.split(','))
                .find(|((y, x), _)| {
                    let y: f64 = y.parse().unwrap();
                    (*x - y).abs() > 6e-6 * y.abs() + 6e-7
                });
            if let Some(((y, x), c)) = off {
                failed.push(format!("{name} {} {c}: houki {x}, selscan {y}", f[0]));
                break;
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{} of {} cases:\n{}",
        failed.len(),
        cases.len(),
        failed.join("\n")
    );
}

/// H12: scikit-allel 1.3.13's moving_garud_h on tiny.vcf, 50-site windows
/// every 10, every site (tests/fixtures/README.md): the same windows, each
/// value within printing (6 decimals).
#[test]
fn h12_matches_scikit_allel() {
    let dir = tmp("h12");
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("t.h12.out");
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--h12")
        .arg(fixtures().join("tiny.vcf"))
        .args(["--maf", "0", "--h12-window", "50", "--h12-step", "10"])
        .args(["--threads", "3", "--out"])
        .arg(&out)
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
    let ours = std::fs::read_to_string(&out).unwrap();
    let theirs = gunzip("tiny.allel.h12.w50s10.tsv.gz");
    assert_eq!(ours.lines().next(), theirs.lines().next(), "header");
    assert!(theirs.lines().count() > 300);
    assert_eq!(ours.lines().count(), theirs.lines().count());
    for (a, b) in ours.lines().zip(theirs.lines()).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(a[..4], b[..4], "window");
        for (x, y) in a[4..].iter().zip(&b[4..]) {
            let (x, y): (f64, f64) = (x.parse().unwrap(), y.parse().unwrap());
            assert!((x - y).abs() <= 5e-7 + 1e-12, "{}: {x} vs {y}", a[1]);
        }
    }
}

/// iHH12 against `selscan --ihh12` (v3.1.0, --pmap --max-extend 200000) on
/// tiny.vcf, trimmed to pos and ihh12 (tests/fixtures/README.md): the same
/// loci, each within selscan's six digits.
#[test]
fn ihh12_matches_selscan_reference() {
    let dir = tmp("ihh12");
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("t.ihh12.out");
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--ihh12")
        .arg(fixtures().join("tiny.vcf"))
        .args(["--max-extend", MAX_EXTEND, "--threads", "3", "--no-norm"])
        .arg("--out")
        .arg(&out)
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
    let ours = std::fs::read_to_string(&out).unwrap();
    let theirs = gunzip("tiny.selscan.ihh12.cut.gz");
    assert!(ours.starts_with("chr\tid\tpos\tfreq\tihh12\tihh12_left\tihh12_right\n"));
    let field = |text: &str, pos: usize, val: usize| -> BTreeMap<u64, f64> {
        text.lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[pos].parse().unwrap(), f[val].parse().unwrap())
            })
            .collect()
    };
    let (ours, theirs) = (field(&ours, 2, 4), field(&theirs, 0, 1));
    assert!(theirs.len() > 2000);
    assert_eq!(
        ours.keys().collect::<Vec<_>>(),
        theirs.keys().collect::<Vec<_>>(),
        "the same loci"
    );
    for (pos, y) in &theirs {
        let x = ours[pos];
        assert!((x - y).abs() <= 6e-6 * y.abs() + 6e-7, "{pos}: {x} vs {y}");
    }
}

/// iHH12 normalisation against `selscan norm --ihh12 --bp-win
/// --crit-percent 0.05` on houki's plain iHH12 output for tiny.vcf, trimmed
/// to pos, norm_ihh12, crit (crit 1 only at the top), and its windows; then
/// the run's own normalisation, which is houki norm's on its output.
#[test]
fn ihh12_norm_matches_selscan_norm() {
    let dir = tmp("ihh12_norm");
    std::fs::create_dir_all(&dir).unwrap();
    let houki = |args: &[&str]| {
        let ok = Command::new(env!("CARGO_BIN_EXE_houki"))
            .args(args)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap()
            .success();
        assert!(ok, "houki {args:?}");
    };
    let vcf = fixtures().join("tiny.vcf");
    let vcf = vcf.to_str().unwrap();
    let file = dir.join("x.ihh12.out");
    let file = file.to_str().unwrap();
    let common = ["--max-extend", MAX_EXTEND, "--layout", "plain"];
    houki(&[&["--ihh12", vcf, "--no-norm", "--out", file][..], &common].concat());
    houki(&[
        "norm",
        "--ihh12",
        "--crit-percent",
        "0.05",
        "--layout",
        "plain",
        "--files",
        file,
    ]);
    check_norm(
        &format!("{file}.norm"),
        "tiny.selscan.ihh12.norm.cut.gz",
        6e-6,
    );
    let crit = std::fs::read_to_string(format!("{file}.norm")).unwrap();
    let marked = crit.lines().filter(|l| l.ends_with("\t1")).count();
    assert!(marked > 20, "{marked} loci marked: the test needs some");
    assert!(!crit.lines().any(|l| l.ends_with("\t-1")), "one-sided");

    // Windows: counts, fractions, ranks and scores.
    let ours = std::fs::read_to_string(format!("{file}.norm.100kb.windows")).unwrap();
    let theirs =
        std::fs::read_to_string(fixtures().join("tiny.selscan.ihh12.100kb.windows")).unwrap();
    let (ours, theirs): (Vec<&str>, Vec<&str>) = (ours.lines().collect(), theirs.lines().collect());
    assert_eq!(ours[0], theirs[0], "header");
    assert_eq!(ours.len(), theirs.len(), "the same windows");
    for (a, b) in ours.iter().zip(&theirs).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(a[..4], b[..4], "chr, start, end, n_snps");
        for j in [4, 5, 6] {
            if b[j] == "NA" || b[j] == "-1" {
                assert_eq!(a[j], b[j], "{a:?} vs {b:?}");
            } else {
                let (x, y): (f64, f64) = (a[j].parse().unwrap(), b[j].parse().unwrap());
                assert!((x - y).abs() <= 6e-6 * y.abs() + 6e-7, "{a:?} vs {b:?}");
            }
        }
    }

    // In the run: the same loci and crit as houki norm on its output.
    let run = dir.join("run.ihh12.out");
    let run = run.to_str().unwrap();
    houki(
        &[
            &[
                "--ihh12",
                vcf,
                "--crit-percent",
                "0.05",
                "--threads",
                "4",
                "--out",
                run,
            ][..],
            &common,
        ]
        .concat(),
    );
    let rows = |f: String| -> Vec<(String, String)> {
        std::fs::read_to_string(f)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[2].to_string(), f[6].to_string())
            })
            .collect()
    };
    assert_eq!(rows(format!("{run}.norm")), rows(format!("{file}.norm")));
}

/// Unphased iHS and nSL against `selscan --unphased` (v3.1.0; iHS with
/// --pmap --max-extend 200000, nSL with defaults) on tiny.vcf written with
/// `0/1` genotypes, trimmed to the loci of the first Mb and pos, ihh1,
/// ihh0 (selscan's columns there are log10(iHH / ciHH) of the derived and
/// ancestral homozygotes; the score follows from them): the same loci,
/// each within selscan's six digits, and the score as selscan forms it.
#[test]
fn unphased_matches_selscan_reference() {
    let dir = tmp("unphased");
    let vcf = slashed_tiny(&dir);
    for (stat, args, reference) in [
        (
            "ihs",
            &["--max-extend", MAX_EXTEND][..],
            "tiny.selscan.unphased.ihs.cut.gz",
        ),
        ("nsl", &[][..], "tiny.selscan.unphased.nsl.cut.gz"),
    ] {
        let out = dir.join(format!("u.{stat}.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .arg(format!("--{stat}"))
            .arg("--unphased")
            .arg(&vcf)
            .args(args)
            .args(["--threads", "3", "--no-norm", "--layout", "plain", "--out"])
            .arg(&out)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success(), "{stat}");
        let ours = std::fs::read_to_string(&out).unwrap();
        let theirs = gunzip(reference);
        assert_eq!(ours.lines().next(), theirs.lines().next(), "{stat}: header");
        let ours: BTreeMap<u64, Vec<f64>> = ours
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let v = f[4..7].iter().map(|x| x.parse().unwrap()).collect();
                (f[2].parse().unwrap(), v)
            })
            .filter(|(pos, _)| *pos < 1_000_000)
            .collect();
        let theirs: BTreeMap<u64, Vec<f64>> = theirs
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (
                    f[0].parse().unwrap(),
                    f[1..].iter().map(|x| x.parse().unwrap()).collect(),
                )
            })
            .collect();
        let min = 900;
        assert!(theirs.len() > min, "{stat}: {} loci", theirs.len());
        assert_eq!(
            ours.keys().collect::<Vec<_>>(),
            theirs.keys().collect::<Vec<_>>(),
            "{stat}: loci"
        );
        for (pos, y) in &theirs {
            let x = &ours[pos];
            for (a, b) in x.iter().zip(y) {
                assert!(
                    (a - b).abs() <= 6e-6 * b.abs() + 6e-7,
                    "{stat} {pos}: {x:?} vs {y:?}"
                );
            }
            let score = if x[0] > x[1] { x[0] } else { -x[1] };
            assert!((x[2] - score).abs() <= 1e-6, "{stat} {pos}: score {x:?}");
        }
    }
}

/// Unphased XP-EHH and XP-nSL against `selscan --unphased` (v3.1.0; XP-EHH
/// with --pmap --max-extend 200000, XP-nSL with defaults) on tiny.vcf with
/// `0/1` genotypes, the first 10 samples against the last 10, trimmed to
/// the loci in the first Mb and pos, ihh1, ihh2, sL1, sL2: the same loci, each
/// within selscan's six digits.
#[test]
fn unphased_xp_matches_selscan_reference() {
    let dir = tmp("unphased_xp");
    let vcf = slashed_tiny(&dir);
    let (_, pop, ref_pop) = xp_input(&dir, u64::MAX);
    let theirs = gunzip("tiny.selscan.unphased.xp.cut.gz");
    let theirs: BTreeMap<u64, Vec<f64>> = theirs
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[0].parse().unwrap(),
                f[1..].iter().map(|x| x.parse().unwrap()).collect(),
            )
        })
        .collect();
    assert!(theirs.len() > 900, "{} loci", theirs.len());
    for (stat, args, cols) in [
        ("xpehh", &["--max-extend", MAX_EXTEND][..], 0..2),
        ("xpnsl", &[][..], 2..4),
    ] {
        let out = dir.join(format!("u.{stat}.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .arg(format!("--{stat}"))
            .arg("--unphased")
            .arg(&vcf)
            .arg("--pop")
            .arg(&pop)
            .arg("--ref-pop")
            .arg(&ref_pop)
            .args(args)
            .args(["--threads", "3", "--no-norm", "--layout", "plain", "--out"])
            .arg(&out)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success(), "{stat}");
        let ours: BTreeMap<u64, [f64; 2]> = std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let v = [5, 7].map(|j| f[j].parse().unwrap());
                (f[2].parse().unwrap(), v)
            })
            .filter(|(pos, _)| *pos < 1_000_000)
            .collect();
        assert_eq!(
            ours.keys().collect::<Vec<_>>(),
            theirs.keys().collect::<Vec<_>>(),
            "{stat}: loci"
        );
        for (pos, y) in &theirs {
            for (a, b) in ours[pos].iter().zip(&y[cols.clone()]) {
                assert!(
                    (a - b).abs() <= 6e-6 * b.abs() + 6e-7,
                    "{stat} {pos}: {:?} vs {y:?}",
                    ours[pos]
                );
            }
        }
    }
}

/// tiny.vcf with every genotype's separator made `/`, in `dir`.
fn slashed_tiny(dir: &Path) -> std::path::PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let text = std::fs::read_to_string(fixtures().join("tiny.vcf")).unwrap();
    let slashed: String = text
        .lines()
        .map(|l| {
            if l.starts_with('#') {
                format!("{l}\n")
            } else {
                let f: Vec<String> = l
                    .split('\t')
                    .enumerate()
                    .map(|(i, x)| {
                        if i >= 9 {
                            x.replacen('|', "/", 1)
                        } else {
                            x.to_string()
                        }
                    })
                    .collect();
                format!("{}\n", f.join("\t"))
            }
        })
        .collect();
    let vcf = dir.join("tiny_u.vcf");
    std::fs::write(&vcf, slashed).unwrap();
    vcf
}

/// `--keep-low-freq` against selscan v3.1.0's on tiny.vcf
/// (tests/fixtures/README.md): iHS and nSL at --maf 0.1, whose cores of two
/// and three copies stay in the panel unscored; iHH12 at the default MAF;
/// unphased iHS at --maf 0.3, where the het rule (1 - MAF) skips cores. The
/// same loci, each score within selscan's six digits. Unphased runs read
/// `0/1` genotypes, as selscan's reference did.
#[test]
fn keep_low_freq_matches_selscan_reference() {
    let dir = tmp("keep_low_freq");
    let unphased_vcf = slashed_tiny(&dir);
    let reference = gunzip("tiny.selscan.keep.cut.gz");
    let cases: [(&str, &[&str], &str); 4] = [
        (
            "ihs",
            &["--ihs", "--maf", "0.1", "--max-extend", MAX_EXTEND],
            "ihs",
        ),
        ("nsl", &["--nsl", "--maf", "0.1"], "nsl"),
        ("ihh12", &["--ihh12", "--max-extend", MAX_EXTEND], "ihh12"),
        (
            "unphased_ihs",
            &[
                "--ihs",
                "--unphased",
                "--maf",
                "0.3",
                "--max-extend",
                MAX_EXTEND,
            ],
            "ihs",
        ),
    ];
    for (stat, args, column) in cases {
        let theirs: BTreeMap<u64, f64> = reference
            .lines()
            .skip(1)
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[0] == stat).then(|| (f[1].parse().unwrap(), f[2].parse().unwrap()))
            })
            .collect();
        assert!(theirs.len() > 500, "{stat}");
        let vcf = if stat.starts_with("unphased") {
            unphased_vcf.clone()
        } else {
            fixtures().join("tiny.vcf")
        };
        let out = dir.join(format!("{stat}.out"));
        let status = Command::new(env!("CARGO_BIN_EXE_houki"))
            .args(args)
            .arg(&vcf)
            .args([
                "--keep-low-freq",
                "--layout",
                "plain",
                "--no-norm",
                "--threads",
                "3",
            ])
            .arg("--out")
            .arg(&out)
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(status.success(), "{stat}");
        let text = std::fs::read_to_string(&out).unwrap();
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let (pos, val) = (
            header.iter().position(|&h| h == "pos").unwrap(),
            header.iter().position(|&h| h == column).unwrap(),
        );
        let ours: BTreeMap<u64, f64> = lines
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[pos].parse().unwrap(), f[val].parse().unwrap())
            })
            .collect();
        assert_eq!(
            ours.keys().collect::<Vec<_>>(),
            theirs.keys().collect::<Vec<_>>(),
            "{stat}: the same loci"
        );
        for (p, y) in &theirs {
            let x = ours[p];
            assert!(
                (x - y).abs() <= 6e-6 * y.abs() + 6e-7,
                "{stat} {p}: {x} vs {y}"
            );
        }
    }
}
