//! Golden outputs: houki's own output on committed fixtures, pinned value by
//! value.
//!
//! The concordance gate (tests/concordance.rs) compares against selscan with a
//! rank correlation, so it passes through changes that move every value
//! together. This gate is the opposite: it accepts no change at all beyond
//! 1e-12 relative, on every column of every row. A step that is meant to
//! change the output updates the goldens in the same commit and explains the
//! diff.
//!
//! The goldens are houki's output, not a reference implementation's. They say
//! "this did not change", never "this is right" -- that is what concordance.rs
//! is for.
//!
//! Regenerate with `bench/golden.sh commit`; the parameters below and the
//! ones in that script are the same, and nothing else may produce a golden.

use std::path::Path;
use std::process::Command;

mod common;
use common::{fixtures, rel, tmp};

/// Accepted relative deviation per field. Not zero: thread counts may sum
/// floating-point values in a different order. Byte-identity is checked
/// separately, at phase ends, by `make golden-exact`.
const TOL: f64 = 1e-12;

/// A `--features trace` build integrates eagerly with the family walk
/// (src/scan/eager.rs); the goldens come from lazy integration, which agrees to
/// ~1e-14 but can move a printed field by one unit of its last decimal where
/// the value sits on a decimal tie. Only there is that unit allowed.
const TRACE_UNIT: f64 = 1.5e-6;
/// The fixtures that have a golden, with the arguments it was produced with.
///
/// `--max-extend 200000` because the default 1 Mb exceeds the panel length and
/// nearly every locus would hit an edge (tests/fixtures/README.md).
const CASES: &[(&str, &str, &[&str])] = &[
    (
        "tiny.vcf",
        "tiny.golden.ihs.out",
        &["--max-extend", "200000"],
    ),
    (
        "twochrom.vcf",
        "twochrom.golden.ihs.out",
        &["--max-extend", "200000"],
    ),
];

/// Thread counts the goldens must be reproduced at. One thread is the
/// reference path; four exercise chunking, the shared queue and the ordered
/// writer, which is where a scan bug shows up as a changed value.
const THREADS: &[&str] = &["1", "4"];

struct Table {
    header: String,
    /// One row per locus: the (chr, id, pos) key as written, then every
    /// numeric field.
    rows: Vec<(String, Vec<f64>)>,
}

fn parse(path: &Path) -> Table {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
    let mut lines = text.lines();
    let header = lines.next().expect("empty output").to_string();
    let rows = lines
        .filter(|l| !l.is_empty())
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            assert!(f.len() > 3, "short row in {}: {line}", path.display());
            let key = f[..3].join("\t");
            let vals = f[3..]
                .iter()
                .map(|v| {
                    v.parse::<f64>()
                        .unwrap_or_else(|e| panic!("non-numeric field {v:?}: {e}"))
                })
                .collect();
            (key, vals)
        })
        .collect();
    Table { header, rows }
}

fn run(vcf: &Path, out: &Path, threads: &str, extra: &[&str]) {
    let status = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--ihs")
        .arg(vcf.to_str().unwrap())
        .args(["--out", out.to_str().unwrap()])
        .args(["--threads", threads])
        .args(extra)
        .status()
        .expect("failed to launch houki");
    assert!(status.success(), "houki exited with {status}");
}

/// Compare one run against its golden, naming the first field that moved.
fn compare(golden: &Table, ours: &Table, what: &str) {
    assert_eq!(
        ours.header, golden.header,
        "{what}: header changed\n  golden: {}\n  ours:   {}",
        golden.header, ours.header
    );
    assert_eq!(
        ours.rows.len(),
        golden.rows.len(),
        "{what}: {} loci, golden has {}",
        ours.rows.len(),
        golden.rows.len()
    );

    let names: Vec<&str> = golden.header.split('\t').skip(3).collect();
    for (i, ((gk, gv), (ok, ov))) in golden.rows.iter().zip(&ours.rows).enumerate() {
        assert_eq!(
            ok, gk,
            "{what}: row {i} is a different locus: {ok:?}, golden has {gk:?}"
        );
        assert_eq!(
            ov.len(),
            gv.len(),
            "{what}: row {i} ({gk}) has {} fields, golden has {}",
            ov.len(),
            gv.len()
        );
        for (j, (g, o)) in gv.iter().zip(ov).enumerate() {
            let d = rel(*g, *o);
            // One unit of the sixth decimal is what a change of rounding
            // moves. It fails here like any other change, and the message
            // names the gate that tells the two apart.
            let hint = if (g - o).abs() <= TRACE_UNIT {
                "\nOne unit of the last decimal: if only the rounding changed, \
                 `make golden-units` says so (docs/testing.md, \"A change of rounding\")."
            } else {
                ""
            };
            assert!(
                d <= TOL || (cfg!(feature = "trace") && (g - o).abs() <= TRACE_UNIT),
                "{what}: {} at {gk} moved by {d:.3e} (> {TOL:.0e}): golden {g}, ours {o}{hint}",
                names.get(j).copied().unwrap_or("field"),
            );
        }
    }
}

#[test]
fn output_matches_the_goldens() {
    for (vcf, gold, extra) in CASES {
        let golden = parse(&fixtures().join(gold));
        assert!(!golden.rows.is_empty(), "{gold} has no rows");
        for threads in THREADS {
            let out = tmp(&format!("golden_{vcf}.t{threads}.out"));
            run(&fixtures().join(vcf), &out, threads, extra);
            compare(
                &golden,
                &parse(&out),
                &format!("{vcf} at {threads} threads"),
            );
        }
    }
}

/// The two-chromosome fixture exists to pin the input handling: duplicate
/// positions are dropped, and each chromosome is scanned on its own. A
/// regenerated fixture that lost either property would still match its golden
/// while testing nothing, so check the fixture itself.
#[test]
fn twochrom_fixture_has_duplicates_on_two_chromosomes() {
    let text = std::fs::read_to_string(fixtures().join("twochrom.vcf")).unwrap();
    let rows: Vec<(&str, u64)> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let mut f = l.split('\t');
            let chrom = f.next().expect("no CHROM");
            let pos = f.next().expect("no POS").parse().expect("non-numeric POS");
            (chrom, pos)
        })
        .collect();

    let mut chroms: Vec<&str> = rows.iter().map(|(c, _)| *c).collect();
    chroms.dedup();
    assert_eq!(
        chroms.len(),
        2,
        "expected two chromosome runs, found {chroms:?}"
    );

    for chrom in &chroms {
        let pos: Vec<u64> = rows
            .iter()
            .filter(|(c, _)| c == chrom)
            .map(|(_, p)| *p)
            .collect();
        assert!(
            pos.windows(2).all(|w| w[0] <= w[1]),
            "{chrom}: positions are not sorted"
        );
        let dups = pos.windows(2).filter(|w| w[0] == w[1]).count();
        assert!(dups > 0, "{chrom}: no duplicate positions");
    }

    // Positions must restart on the second chromosome: that is what made the
    // whole-genome panel unsorted before the fix.
    let first = |chrom: &str| rows.iter().find(|(c, _)| *c == chrom).unwrap().1;
    let last = |chrom: &str| rows.iter().rfind(|(c, _)| *c == chrom).unwrap().1;
    assert!(
        first(chroms[1]) < last(chroms[0]),
        "{} starts at {}, after {} ends at {}: positions do not restart",
        chroms[1],
        first(chroms[1]),
        chroms[0],
        last(chroms[0])
    );
}

/// The windows of `tests/fixtures/winrank.ihh12.out.gz`, ranked by each
/// `--win-rank` measure: half of its windows tie at a share of 1.00, so the
/// share ranks none, the mean and the largest score rank their own. Written
/// by `bench/golden.sh commit` (`houki norm --ihh12 --win-crit 0.25 --qbins 2`).
#[test]
fn windows_ranked_by_each_measure_match_the_goldens() {
    for threads in THREADS {
        for measure in ["share", "mean", "top"] {
            let d = tmp(&format!("golden_winrank_{measure}_t{threads}"));
            let _ = std::fs::remove_dir_all(&d);
            std::fs::create_dir_all(&d).unwrap();
            let input = d.join("winrank.ihh12.out.gz");
            std::fs::copy(fixtures().join("winrank.ihh12.out.gz"), &input).unwrap();
            let status = Command::new(env!("CARGO_BIN_EXE_houki"))
                .args(["norm", "--ihh12", "--files", input.to_str().unwrap()])
                .args(["--win-crit", "0.25", "--qbins", "2", "--win-rank", measure])
                .args(["--threads", threads])
                .status()
                .expect("failed to launch houki");
            assert!(status.success(), "houki norm exited with {status}");
            let ours = {
                use std::io::Read;
                let bytes =
                    std::fs::read(d.join("winrank.ihh12.out.norm.100kb.windows.gz")).unwrap();
                let mut text = String::new();
                flate2::read::MultiGzDecoder::new(&bytes[..])
                    .read_to_string(&mut text)
                    .unwrap();
                text
            };
            let golden =
                std::fs::read_to_string(fixtures().join(format!("winrank.{measure}.windows")))
                    .unwrap();
            let (g, o): (Vec<&str>, Vec<&str>) = (golden.lines().collect(), ours.lines().collect());
            assert_eq!(o.len(), g.len(), "{measure} at {threads} threads: windows");
            for (i, (gl, ol)) in g.iter().zip(&o).enumerate() {
                let (gf, of): (Vec<&str>, Vec<&str>) =
                    (gl.split('\t').collect(), ol.split('\t').collect());
                assert_eq!(of.len(), gf.len(), "{measure} line {i}");
                for (j, (a, b)) in gf.iter().zip(&of).enumerate() {
                    match (a.parse::<f64>(), b.parse::<f64>()) {
                        (Ok(x), Ok(y)) => assert!(
                            rel(x, y) <= TOL,
                            "{measure} at {threads} threads, line {i} field {j}: {a} against {b}"
                        ),
                        _ => assert_eq!(a, b, "{measure} line {i} field {j}"),
                    }
                }
            }
        }
    }
}
