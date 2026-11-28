//! Work trace (`--features trace`).
//!
//! The trace is for finding structure in the scan's work, so a wrong
//! histogram would point the search the wrong way. These check it against
//! what is known independently: the counters' totals, one extension per core
//! and direction, the split bound, and that tracing changes no output.
//!
//! Each case runs the binary in its own process, as tests/counters.rs does:
//! the trace is process-global.

use std::process::Command;

mod common;
use common::{fixtures, tmp};

/// Run houki on a fixture, under a prefix named by `tag`, with `--timing`; return stderr and the output
/// prefix. The trace is `<prefix>.ihs.trace.tsv`, beside `<prefix>.ihs.out`,
/// and exists only in a trace build.
fn run(tag: &str, fixture: &str, threads: &str) -> (String, String) {
    // Tests run in parallel; each passes its own tag, so no two share files.
    let out = tmp(&format!("trace_{tag}_{fixture}.t{threads}"));
    let _ = std::fs::remove_file(format!("{}.ihs.trace.tsv", out.display()));
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--ihs")
        .arg(fixtures().join(fixture).to_str().unwrap())
        .args(["--out", out.to_str().unwrap()])
        .args(["--max-extend", "200000", "--no-norm", "--timing"])
        .args(["--threads", threads])
        .output()
        .expect("failed to launch houki");
    assert!(r.status.success(), "houki exited with {}", r.status);
    let stderr = String::from_utf8_lossy(&r.stderr).into_owned();
    (stderr, out.to_str().unwrap().to_string())
}

#[cfg(not(feature = "trace"))]
#[test]
fn no_trace_unless_the_feature_is_on() {
    let (stderr, out) = run("absent", "tiny.vcf", "1");
    let path = format!("{out}.ihs.trace.tsv");
    assert!(
        !std::path::Path::new(&path).exists(),
        "default build wrote {path}"
    );
    assert!(
        !stderr.contains("work trace"),
        "default build mentions a trace:\n{stderr}"
    );
}

#[cfg(feature = "trace")]
mod on {
    use super::*;
    use std::collections::HashMap;

    /// The trace's moments section: quantity -> (n, sum, max), and the stops.
    struct Moments {
        hist: HashMap<String, (u64, u64, u64)>,
        stops: HashMap<String, u64>,
    }

    /// The moments of the trace a run with output prefix `out` wrote.
    fn moments(out: &str) -> Moments {
        let path = format!("{out}.ihs.trace.tsv");
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut sections = text.split("\n\n");
        let _buckets = sections.next().unwrap();
        let hist = sections
            .next()
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let n = |i: usize| f[i].parse::<u64>().unwrap();
                (f[0].to_string(), (n(1), n(2), n(3)))
            })
            .collect();
        let stops = sections
            .next()
            .unwrap()
            .lines()
            .skip(1)
            .filter(|l| !l.is_empty())
            .map(|l| {
                let (k, v) = l.split_once('\t').unwrap();
                (k.to_string(), v.parse().unwrap())
            })
            .collect();
        Moments { hist, stops }
    }

    fn counter(stderr: &str, name: &str) -> u64 {
        let line = stderr
            .lines()
            .find(|l| l.starts_with("COUNTERS "))
            .unwrap_or_else(|| panic!("no COUNTERS line in:\n{stderr}"));
        line.split_whitespace()
            .find_map(|f| f.strip_prefix(&format!("{name}=")))
            .unwrap_or_else(|| panic!("no counter {name}"))
            .parse()
            .unwrap()
    }

    /// Loci scanned and haplotypes, from houki's load report.
    fn panel_size(stderr: &str) -> (u64, u64) {
        // "  loci kept   2,735  on 1 chromosome, 40 haplotypes"
        let line = stderr
            .lines()
            .find(|l| l.trim_start().starts_with("loci kept"))
            .unwrap_or_else(|| panic!("no load report in:\n{stderr}"));
        let words: Vec<&str> = line.split_whitespace().collect();
        let num = |w: &str| w.replace(',', "").parse::<u64>().unwrap();
        let at = |w: &str| words.iter().position(|x| *x == w).unwrap();
        (num(words[2]), num(words[at("haplotypes") - 1]))
    }

    #[test]
    fn trace_agrees_with_the_counters() {
        for fixture in ["tiny.vcf", "twochrom.vcf"] {
            let (stderr, path) = run("counters", fixture, "1");
            let m = moments(&path);
            let evals = counter(&stderr, "core_site_evals");
            let walked = m.hist["families_walked"];
            assert_eq!(walked.0, evals, "{fixture}: one walk per evaluation");
            assert_eq!(walked.1, counter(&stderr, "families_walked"), "{fixture}");
            // Every evaluation extends one core by one site.
            assert_eq!(m.hist["ext_sites"].1, evals, "{fixture}");
        }
    }

    #[test]
    fn every_core_ends_once_per_direction() {
        for fixture in ["tiny.vcf", "twochrom.vcf"] {
            for threads in ["1", "4"] {
                let (stderr, path) = run("once", fixture, threads);
                let m = moments(&path);
                let (loci, _) = panel_size(&stderr);
                assert_eq!(m.hist["ext_sites"].0, 2 * loci, "{fixture} t{threads}");
                let stops: u64 = m.stops.values().sum();
                assert_eq!(stops, 2 * loci, "{fixture} t{threads}");
                let by_freq: u64 = (0..10)
                    .map(|i| m.hist[&format!("ext_sites_freq{i}")].0)
                    .sum();
                assert_eq!(by_freq, 2 * loci, "{fixture} t{threads}");
            }
        }
    }

    #[test]
    fn splits_obey_the_bound() {
        // A core starts with two families and can never have more than m, and
        // pair counts change only where a family splits.
        let (stderr, path) = run("bound", "tiny.vcf", "1");
        let m = moments(&path);
        let (_, haps) = panel_size(&stderr);
        assert!(
            m.hist["splits"].2 <= haps - 2,
            "a core split more than m - 2 times"
        );
        assert!(m.hist["changed_sites"].1 <= m.hist["splits"].1);
        assert!(m.hist["changed_sites"].1 > 0);
    }

    #[test]
    fn per_core_quantities_do_not_depend_on_threads() {
        // Chunking rescans overlap, which changes the per-site histograms, but
        // each core's extension is the same however the panel is cut.
        let a = moments(&run("threads", "tiny.vcf", "1").1);
        let b = moments(&run("threads", "tiny.vcf", "4").1);
        for q in [
            "families_walked",
            "ext_sites",
            "ext_kb",
            "splits",
            "changed_sites",
        ] {
            assert_eq!(a.hist[q], b.hist[q], "{q}");
        }
        assert_eq!(a.stops, b.stops);
    }

    #[test]
    fn tracing_changes_no_output() {
        // The trace build integrates eagerly with the family walk; the golden
        // comes from lazy integration, which differs only in rounding: a
        // printed field moves by one unit of the last decimal at a decimal
        // tie, never more, and the loci are the same.
        let (_, out) = run("output", "tiny.vcf", "4");
        let file = format!("{out}.ihs.out");
        let got = std::fs::read_to_string(&file).unwrap_or_else(|e| panic!("{file}: {e}"));
        let want = std::fs::read_to_string(fixtures().join("tiny.golden.ihs.out")).unwrap();
        let (got, want): (Vec<&str>, Vec<&str>) = (got.lines().collect(), want.lines().collect());
        assert_eq!(got.len(), want.len(), "different loci");
        assert_eq!(got[0], want[0]);
        for (g, w) in got[1..].iter().zip(&want[1..]) {
            for (a, b) in g.split('\t').zip(w.split('\t')) {
                let (x, y): (f64, f64) = (a.parse().unwrap(), b.parse().unwrap());
                assert!((x - y).abs() <= 1.5e-6, "{a} vs {b} in\n{g}\n{w}");
            }
        }
        // And tracing itself changes nothing: same output at 1 thread.
        let (_, one) = run("output1", "tiny.vcf", "1");
        let one = std::fs::read_to_string(format!("{one}.ihs.out")).unwrap();
        assert_eq!(one.lines().collect::<Vec<_>>(), got);
    }
}
