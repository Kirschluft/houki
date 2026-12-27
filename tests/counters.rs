//! Work counters (`--features counters`).
//!
//! The counters exist to answer questions the clock cannot: how much of the
//! scan is redundant overlap, and whether the families that actually split are
//! few enough against the families walked to be worth an incremental engine. A wrong counter would send that decision
//! the wrong way, so the invariants are checked here.
//!
//! Counts are process-global, so each case runs the binary in its own process
//! rather than calling the library: no test can see another's counts.

use std::process::Command;

mod common;
use common::{fixtures, tmp};

const MAX_EXTEND: &str = "200000";

/// Run houki on a fixture and return its stderr.
fn run(fixture: &str, threads: &str, extra: &[&str]) -> String {
    let out = tmp(&format!("counters_{fixture}.t{threads}.out"));
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--ihs")
        .arg(fixtures().join(fixture).to_str().unwrap())
        .args(["--out", out.to_str().unwrap()])
        .args(["--max-extend", MAX_EXTEND])
        .args(["--threads", threads])
        .args(extra)
        .output()
        .expect("failed to launch houki");
    assert!(r.status.success(), "houki exited with {}", r.status);
    String::from_utf8_lossy(&r.stderr).into_owned()
}

/// `key=value` fields of a prefixed line, as houki writes TIMING and COUNTERS.
/// Values stay text: TIMING's are seconds, COUNTERS' are counts.
fn fields(stderr: &str, prefix: &str) -> Option<Vec<(String, String)>> {
    let line = stderr
        .lines()
        .find(|l| l.starts_with(&format!("{prefix} ")))?;
    Some(
        line[prefix.len() + 1..]
            .split_whitespace()
            .map(|f| {
                let (k, v) = f.split_once('=').expect("field is not key=value");
                (k.to_string(), v.to_string())
            })
            .collect(),
    )
}

#[cfg(feature = "counters")]
fn counters(stderr: &str) -> Vec<(String, u64)> {
    fields(stderr, "COUNTERS")
        .unwrap_or_else(|| panic!("no COUNTERS line in:\n{stderr}"))
        .into_iter()
        .map(|(k, v)| {
            let n = v
                .parse()
                .unwrap_or_else(|e| panic!("counter {k} is not an integer: {v:?}: {e}"));
            (k, n)
        })
        .collect()
}

#[cfg(feature = "counters")]
fn count(stderr: &str, name: &str) -> u64 {
    counters(stderr)
        .into_iter()
        .find(|(k, _)| k == name)
        .unwrap_or_else(|| panic!("no counter {name} in:\n{stderr}"))
        .1
}

/// Sites left after the MAF filter, from houki's own report, so the bounds
/// below are checked against the panel actually scanned.
#[cfg(feature = "counters")]
fn sites_scanned(stderr: &str) -> u64 {
    // "  loci kept   2,735  on 1 chromosome, 40 haplotypes"
    let line = stderr
        .lines()
        .find(|l| l.trim_start().starts_with("loci kept"))
        .unwrap_or_else(|| panic!("no load report in:\n{stderr}"));
    line.split_whitespace()
        .nth(2)
        .unwrap()
        .replace(',', "")
        .parse()
        .unwrap_or_else(|e| panic!("cannot read site count from {line:?}: {e}"))
}

#[cfg(not(feature = "counters"))]
#[test]
fn counters_are_absent_unless_the_feature_is_on() {
    // The default build must not mention them: the counters are a measuring
    // tool, and their cost is only acceptable because they are not compiled in.
    let stderr = run("tiny.vcf", "1", &["--timing"]);
    assert!(
        !stderr.contains("COUNTERS"),
        "default build reported counters:\n{stderr}"
    );
    assert!(
        fields(&stderr, "TIMING").is_some(),
        "--timing printed nothing:\n{stderr}"
    );
}

#[cfg(feature = "counters")]
mod on {
    use super::*;

    const NAMES: [&str; 4] = [
        "pbwt_updates",
        "core_site_evals",
        "families_walked",
        "core_reads",
    ];

    #[test]
    fn every_counter_is_reported_and_positive() {
        let stderr = run("tiny.vcf", "1", &["--timing"]);
        let got = counters(&stderr);
        let names: Vec<&str> = got.iter().map(|(k, _)| k.as_str()).collect();
        assert_eq!(names, NAMES, "counter set changed");
        for (name, value) in &got {
            assert!(*value > 0, "{name} is zero; it counts nothing");
        }
    }

    #[test]
    fn counters_need_timing() {
        // They ride along with --timing rather than being always-on output, so
        // that a counters build still produces a comparable run.
        let stderr = run("tiny.vcf", "1", &[]);
        assert!(
            !stderr.contains("COUNTERS"),
            "counters printed without --timing:\n{stderr}"
        );
    }

    #[test]
    fn counts_are_deterministic() {
        // Two identical runs must agree, or no measurement built on them means
        // anything.
        let a = counters(&run("tiny.vcf", "1", &["--timing"]));
        let b = counters(&run("tiny.vcf", "1", &["--timing"]));
        assert_eq!(a, b, "counts moved between identical runs");
    }

    #[test]
    fn one_thread_updates_the_pbwt_at_most_twice_per_site() {
        // One chunk, one pass per direction, at most one column update per
        // site per pass. Exceeding this would mean sites are being revisited
        // within a pass.
        let stderr = run("tiny.vcf", "1", &["--timing"]);
        let sites = sites_scanned(&stderr);
        let updates = count(&stderr, "pbwt_updates");
        assert!(
            updates <= 2 * sites,
            "{updates} PBWT updates over {sites} sites: more than two passes"
        );
        assert!(
            updates > sites,
            "{updates} PBWT updates over {sites} sites: a direction did almost nothing"
        );
    }

    #[test]
    fn chunking_costs_redundant_pbwt_updates() {
        // This is the quantity the counters were added to expose: overlap
        // sites are scanned once per chunk that needs them, so more threads
        // means more total work for the same output. If this ever stops
        // holding, the chunk planner has changed and the recorded
        // redundancy figures no longer describe it.
        let one = count(&run("tiny.vcf", "1", &["--timing"]), "pbwt_updates");
        let four = count(&run("tiny.vcf", "4", &["--timing"]), "pbwt_updates");
        assert!(
            four > one,
            "4 threads did {four} updates, 1 thread {one}: overlap is not counted"
        );
    }

    #[test]
    fn threads_change_only_the_pbwt_work() {
        // A property of the chunk design rather than an accident of it: each
        // reported core belongs to exactly one chunk, and overlap sites get no
        // core work, so the EHH work is the same at any thread count and only
        // the PBWT columns are recomputed. That is also why output is
        // byte-identical across thread counts, so if this ever breaks, expect
        // tests/golden.rs to break with it -- but this says which half moved.
        let one = counters(&run("tiny.vcf", "1", &["--timing"]));
        let four = counters(&run("tiny.vcf", "4", &["--timing"]));
        let get = |c: &[(String, u64)], k: &str| {
            c.iter().find(|(n, _)| n == k).expect("missing counter").1
        };
        for name in ["core_site_evals", "families_walked", "core_reads"] {
            assert_eq!(
                get(&one, name),
                get(&four, name),
                "{name} differs between 1 and 4 threads: threading changed the EHH work"
            );
        }
        assert!(
            get(&four, "pbwt_updates") > get(&one, "pbwt_updates"),
            "4 threads did no extra PBWT work: overlap is not being counted"
        );
    }

    // A trace build keeps the family walk (src/scan/eager.rs), which is over it.
    #[cfg(not(feature = "trace"))]
    #[test]
    fn families_visited_obey_the_split_bound() {
        // The incremental engine (src/incremental.rs) visits only families
        // that split. A core starts with two families and never has more than
        // m, so it sees at most m - 2 splits per direction: 40 haplotypes on
        // tiny. (The family walk visited 7.7M on tiny, over the bound.)
        let stderr = run("tiny.vcf", "1", &["--timing"]);
        let loci = sites_scanned(&stderr);
        let families = count(&stderr, "families_walked");
        assert!(families > 0, "no splits on tiny");
        assert!(
            families <= 2 * loci * (40 - 2),
            "{families} family visits over {loci} loci: above the split bound"
        );
    }

    #[test]
    fn multi_chromosome_counts_cover_every_chromosome() {
        // Chromosomes are scanned separately, so the reported counts must be
        // the total across them, not the last one's.
        let two = count(&run("twochrom.vcf", "1", &["--timing"]), "pbwt_updates");
        let one = count(&run("tiny.vcf", "1", &["--timing"]), "pbwt_updates");
        assert!(two > 0, "no updates on the two-chromosome fixture");
        // twochrom is a 1-in-10 subsample of tiny on each of two chromosomes,
        // so it must be far smaller -- a guard that this is really the
        // subsampled panel and not tiny counted twice.
        assert!(
            two < one,
            "twochrom did {two} updates, tiny {one}: the panels look wrong"
        );
    }
}
