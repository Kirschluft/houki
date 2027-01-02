//! The command line: statistic flags, output names and the invocations that
//! must keep working. What the numbers are is the job of tests/golden.rs.

use houki::settings::Value;
use std::path::{Path, PathBuf};
use std::process::Command;

/// `text` with every run of whitespace as one space: the report aligns its
/// columns, so tests compare words, not widths.
fn squash(text: &str) -> String {
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/tiny.vcf")
}

/// A fresh, empty directory for one test.
fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("cli_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Run houki in `cwd` with `args`, returning its exit code and stderr.
/// Where a test sends output it does not read: the null device on Unix,
/// a prefix in the test's directory elsewhere.
const DISCARD: &str = if cfg!(unix) { "/dev/null" } else { "discard" };

fn run(cwd: &Path, args: &[&str]) -> (Option<i32>, String) {
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .current_dir(cwd)
        .args(args)
        .output()
        .unwrap();
    (
        r.status.code(),
        String::from_utf8_lossy(&r.stderr).into_owned(),
    )
}

/// Run houki in `cwd` on the fixture with `args`; panic unless it succeeds.
fn houki(cwd: &Path, args: &[&str]) {
    let vcf = fixture();
    let mut all = vec![vcf.to_str().unwrap()];
    all.extend_from_slice(args);
    let (code, err) = run(cwd, &all);
    assert_eq!(code, Some(0), "houki {args:?}: {err}");
}

fn files(d: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(d)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        // A --features trace build also writes its work trace.
        .filter(|f| !(cfg!(feature = "trace") && f.ends_with(".trace.tsv")))
        .collect();
    v.sort();
    v
}

#[test]
fn no_statistic_prints_help_and_computes_nothing() {
    let d = dir("nostat");
    let vcf = fixture();
    for args in [&[vcf.to_str().unwrap()][..], &[]] {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(2), "{args:?}");
        assert!(err.contains("--ihs"), "help lists the statistics: {err}");
        assert!(err.contains("--nsl"), "help lists the statistics: {err}");
        assert!(err.contains("--xpehh"), "help lists the statistics: {err}");
        assert!(err.contains("EHH options:"), "full help: {err}");
    }
    assert!(files(&d).is_empty());
}

/// The line on how the loci are spaced names only the bounds the run's
/// statistics use.
#[test]
fn spacing_line_names_the_bounds_in_use() {
    let d = dir("spacing");
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    // The Input section's rows from "spacing" on.
    let rows = |args: &[&str]| -> Option<String> {
        let mut all = vec![vcf, "--no-norm", "--out", "x"];
        all.extend_from_slice(args);
        let (code, stderr) = run(&d, &all);
        assert_eq!(code, Some(0), "{stderr}");
        let from = stderr.find("  spacing ")?;
        let rest = &stderr[from..];
        Some(rest[..rest.find("\n\n").unwrap_or(rest.len())].to_string())
    };
    let ihs = rows(&["--ihs"]).unwrap();
    assert!(ihs.contains("gaps over 20 kb"), "{ihs}");
    assert!(ihs.contains("(--gap-scale)"), "{ihs}");
    // iHS honours --max-gap too (selscan 3.2.0); only nSL has a site limit.
    assert!(ihs.contains("(--max-gap)"), "{ihs}");
    assert!(!ihs.contains("--max-extend-nsl"), "{ihs}");
    let both = rows(&["--ihh12", "--nsl", "--max-extend-nsl", "50"]).unwrap();
    assert!(both.contains("gaps over 200 kb"), "{both}");
    assert!(both.contains("(--max-gap)"), "{both}");
    assert!(
        both.contains("nSL reach") && both.contains("--max-extend-nsl 50 sites at this spacing"),
        "{both}"
    );
    assert_eq!(rows(&["--ihs", "--gap-scale", "0", "--max-gap", "0"]), None);
    assert_eq!(rows(&["--h12"]), None);
}

/// The fixture, each position `pos` moved to `to(pos)`, as `d`/`name`.
fn moved(d: &Path, name: &str, to: impl Fn(u64) -> u64) -> String {
    let text = std::fs::read_to_string(fixture()).unwrap();
    let mut out = String::new();
    for line in text.lines() {
        if line.starts_with('#') {
            out.push_str(line);
        } else {
            let mut cols = line.splitn(3, '\t');
            let chrom = cols.next().unwrap();
            let pos: u64 = cols.next().unwrap().parse().unwrap();
            let rest = cols.next().unwrap();
            out.push_str(&format!("{chrom}\t{}\t{rest}", to(pos)));
        }
        out.push('\n');
    }
    // Contig lengths would no longer hold.
    let out: String = out
        .lines()
        .filter(|l| !l.starts_with("##contig"))
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(d.join(name), out).unwrap();
    name.to_string()
}

/// On loci sparse for --max-gap the gap hint names 20 mean gaps, also where
/// the gaps are past those `spacing` counts one by one, and for nSL and
/// unphased nSL alone adds a word on a site limit above 100.
#[test]
fn the_gap_hint_of_sparse_loci_names_a_longer_max_gap() {
    let d = dir("sparsehint");
    let sentence = "nSL's default of 100 sites keeps more loci than 200.";
    for times in [50, 200] {
        let vcf = moved(&d, &format!("spread{times}.vcf"), |pos| pos * times);
        let said = |args: &[&str]| -> String {
            let mut all = vec![vcf.as_str(), "--no-norm", "--out", "x"];
            all.extend_from_slice(args);
            let (code, err) = run(&d, &all);
            assert_eq!(code, Some(0), "{err}");
            println!("{err}");
            squash(&err)
        };
        let both = said(&["--ihs", "--nsl", "--recommended"]);
        assert_eq!(
            both.matches("apart on average, so such gaps are common.")
                .count(),
            2,
            "{both}"
        );
        assert!(!both.contains("--max-gap 0 integrates"), "{both}");
        assert_eq!(both.matches(sentence).count(), 1, "nSL only: {both}");
        let unphased = said(&["--nsl", "--unphased", "--max-extend-nsl", "200"]);
        assert!(unphased.contains(sentence), "{unphased}");
        let default = said(&["--nsl"]);
        assert!(!default.contains("site limit"), "{default}");
        let pops = xp_lists(&d);
        let xp = said(&[&["--xpnsl", "--max-extend-nsl", "200"][..], &pops].concat());
        assert!(xp.contains("so such gaps are common."), "{xp}");
        assert!(!xp.contains("site limit"), "{xp}");
        // The suggested value is an option the command line takes.
        let longer = both
            .split_once("so such gaps are common. --max-gap ")
            .and_then(|(_, after)| after.split(' ').next())
            .unwrap();
        assert!(longer.parse::<u64>().unwrap() > 200_000, "{both}");
        said(&["--ihs", "--max-gap", longer]);
    }
}

/// A gap over --max-gap ends every curve that reaches it, and those loci are
/// not written: where that costs more than a hundredth of them, the run says
/// so under Check.
#[test]
fn many_loci_lost_to_a_long_gap_are_hinted_at() {
    let d = dir("gaphint");
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    let said = |args: &[&str]| -> String {
        let mut all = vec![vcf, "--no-norm", "--out", "x"];
        all.extend_from_slice(args);
        let (code, err) = run(&d, &all);
        assert_eq!(code, Some(0), "{err}");
        squash(&err)
    };
    // The fixture's 2 Mb hold no gap of 200 kb, so the default rule costs
    // nothing and the run stays quiet about it. Its curves reach the ends of
    // the short panel instead, which is most of what it does not write: that
    // is a sequence end, not a gap, and the two are counted apart.
    let plain = said(&["--ihs"]);
    assert!(!plain.contains("next to a gap over --max-gap"), "{plain}");
    assert!(plain.contains("not written"), "{plain}");
    let wrote = |f: &str| std::fs::read_to_string(d.join(f)).unwrap().lines().count();
    let all = wrote("x.ihs.out");
    // At 5 kb many of its gaps are barriers: the loci around them are lost.
    let tight = said(&["--ihs", "--max-gap", "5000"]);
    assert!(wrote("x.ihs.out") < all / 2, "a 5 kb --max-gap drops loci");
    let count = tight
        .split_once(" of 2,735 iHS loci next to a gap")
        .and_then(|(before, _)| before.split(' ').next_back())
        .map(|n| n.replace(',', "").parse::<usize>().unwrap());
    assert!(
        count.is_some_and(|n| n > 2_735 / 100),
        "over a hundredth of the 2,735 scored loci: {tight}"
    );
    // 20 mean gaps are longer than 5 kb.
    assert!(
        tight.contains("--max-gap 15000 (20 times that)") && !tight.contains("--max-gap 0 "),
        "{tight}"
    );
    // A single hole of 300 kb leaves the loci dense for the default bound.
    let hole = moved(&d, "hole.vcf", |pos| {
        pos + if pos > 1_000_000 { 300_000 } else { 0 }
    });
    let (code, err) = run(&d, &[&hole, "--ihs", "--no-norm", "--out", "h"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err).contains("--max-gap 0 integrates across them instead."),
        "{err}"
    );
    // Every statistic that honours --max-gap is counted on its own, and one
    // that does not (H12 writes windows) is not.
    let both = said(&["--ihs", "--ihh12", "--h12", "--max-gap", "5000"]);
    assert_eq!(
        both.matches("next to a gap over --max-gap 5 kb were not written")
            .count(),
        2,
        "iHS and iHH12, not H12: {both}"
    );
    assert!(
        both.contains("2,653 of 2,735 iHS loci") && both.contains("2,735 of 2,735 iHH12 loci"),
        "{both}"
    );
    // With the rule off nothing is lost to it, whatever the gaps.
    let off = said(&["--ihs", "--max-gap", "0"]);
    assert!(!off.contains("next to a gap over --max-gap"), "{off}");
    assert_eq!(wrote("x.ihs.out"), all, "the rule off writes every locus");
}

#[test]
fn default_prefix_is_houki() {
    let d = dir("default");
    houki(&d, &["--ihs"]);
    assert_eq!(
        files(&d),
        [
            "houki.ihs.out",
            "houki.ihs.out.100bins.norm",
            "houki.ihs.out.100bins.norm.100kb.windows",
            "houki.log",
            "houki.settings.json"
        ]
    );
}

#[test]
fn out_is_a_prefix_unless_it_names_a_file() {
    let d = dir("prefix");
    houki(&d, &["--ihs", "--no-norm", "--out", "panel"]);
    houki(&d, &["--ihs", "--no-norm", "--out", "named.ihs.out"]);
    houki(&d, &["--ihs", "--no-norm", "--out", "x.t4.houki.out"]);
    // The log takes the prefix, or the file name with .log for .out, and the
    // settings record follows the log.
    assert_eq!(
        files(&d),
        [
            "named.ihs.log",
            "named.ihs.out",
            "named.ihs.settings.json",
            "panel.ihs.out",
            "panel.log",
            "panel.settings.json",
            "x.t4.houki.log",
            "x.t4.houki.out",
            "x.t4.houki.settings.json"
        ]
    );
    let a = std::fs::read(d.join("panel.ihs.out")).unwrap();
    assert_eq!(a, std::fs::read(d.join("named.ihs.out")).unwrap());
    assert_eq!(a, std::fs::read(d.join("x.t4.houki.out")).unwrap());
}

#[cfg(unix)]
#[test]
fn out_can_be_dev_null() {
    let d = dir("devnull");
    houki(&d, &["--ihs", "--out", "/dev/null"]);
    assert!(files(&d).is_empty());
}

#[test]
fn help_separates_shared_and_ihs_options() {
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .arg("--help")
        .output()
        .unwrap();
    let help = String::from_utf8(r.stdout).unwrap();
    let ehh = help.find("EHH options:").expect("an EHH options section");
    // Where each option is defined, not where another's text mentions it.
    for shared in [
        "<VCF>",
        "--out <PREFIX>",
        "--maf <MAF>",
        "--pop <FILE>",
        "--ref-pop <FILE>",
        "--threads <N>",
    ] {
        assert!(help.find(shared).unwrap() < ehh, "{shared} is shared");
    }
    for own in [
        "--cutoff <CUTOFF>",
        "--max-extend <BP>",
        "--gap-scale <BP>",
        "--max-extend-nsl <SITES>",
        "--max-gap <BP>",
    ] {
        assert!(
            help.find(own).unwrap() > ehh,
            "{own} belongs to the EHH options"
        );
    }
}

#[test]
fn population_options_are_checked_by_the_parser() {
    // Each rule as clap states it: exit 2, naming what is missing or wrong.
    let d = dir("pop_rules");
    std::fs::write(d.join("a.txt"), "tsk_0\ntsk_1\n").unwrap();
    std::fs::write(d.join("b.txt"), "tsk_2\ntsk_3\n").unwrap();
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    let xp = ["--xpehh", "--pop", "a.txt", "--ref-pop", "b.txt"];
    for (args, says) in [
        (&["--xpehh"][..], "--pop <FILE>"),
        (&["--xpehh", "--pop", "a.txt"], "--ref-pop <FILE>"),
        (&["--ihs", "--ref-pop", "b.txt"], "--xpehh"),
        (&[&xp[..], &["--maf", "0.1"]].concat(), "--ihs"),
        (&["--h12", "--max-gap", "1000"], "--ihs"),
        (&["--ihs", "--max-extend-nsl", "50"], "--nsl"),
        (&["--ihs", "--maf", "0.7"], "0.7 is not between 0 and 0.5"),
        (&["--ihs", "--threads", "0"], "--threads"),
        (&["--ihs", "--h12-window", "50"], "--h12"),
        (&["--h12", "--h12-step", "0"], "--h12-step"),
        (&["--unphased", "--h12"], "--h12"),
        (&["--unphased", "--ihs", "--ihh12"], "--ihh12"),
        (&["--h12", "--trunc-ok"], "--ihs"),
        (&["--ihs", "--wagh"], "--xpehh"),
        (&[&xp[..], &["--wagh", "--alt"]].concat(), "--alt"),
        (&[&xp[..], &["--wagh", "--unphased"]].concat(), "--unphased"),
        (&["--rsb", "--pop", "a.txt"], "--ref-pop <FILE>"),
        (
            &["--rsb", "--pop", "a.txt", "--ref-pop", "b.txt", "--alt"],
            "--alt",
        ),
    ] {
        let (code, err) = run(&d, &[&[vcf][..], args].concat());
        assert_eq!(code, Some(2), "{args:?}: {err}");
        assert!(err.contains(says), "{args:?} should name {says}: {err}");
    }
    // Defaults do not count: --max-extend-nsl and --max-gap have defaults,
    // and --ihs alone runs.
    houki(&d, &["--ihs", "--out", DISCARD]);
    // --max-gap is iHH12's too, which needs no population.
    houki(&d, &["--ihh12", "--max-gap", "1000", "--out", DISCARD]);
    // A sample in both populations is caught when the samples are matched.
    let (code, err) = run(
        &d,
        &[vcf, "--xpehh", "--pop", "a.txt", "--ref-pop", "a.txt"],
    );
    assert_eq!(code, Some(1));
    assert!(err.contains("sample tsk_0 is listed twice"), "{err}");
}

#[test]
fn ihs_and_xpehh_in_one_run_match_separate_runs() {
    // iHS on --pop alone, XP-EHH on --pop against --ref-pop: two reads in one
    // run, each as on its own.
    let d = dir("ihs_xpehh");
    let a: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let b: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), a).unwrap();
    std::fs::write(d.join("b.txt"), b).unwrap();
    let pops = ["--pop", "a.txt", "--ref-pop", "b.txt"];
    for threads in ["1", "4"] {
        let t = ["--threads", threads];
        houki(
            &d,
            &[&["--ihs", "--xpehh", "--out", "both"][..], &pops, &t].concat(),
        );
        houki(
            &d,
            &[&["--ihs", "--pop", "a.txt", "--out", "ihs"][..], &t].concat(),
        );
        houki(&d, &[&["--xpehh", "--out", "xp"][..], &pops, &t].concat());
        let read = |f: &str| std::fs::read(d.join(f)).unwrap();
        assert!(read("both.ihs.out") == read("ihs.ihs.out"), "{threads}");
        assert!(read("both.xpehh.out") == read("xp.xpehh.out"), "{threads}");
    }
    let xp = std::fs::read_to_string(d.join("xp.xpehh.out")).unwrap();
    assert!(xp.starts_with("chr\tid\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh\tihh1_left"));
    let vcf = fixture();
    let args = [
        &[vcf.to_str().unwrap(), "--xpehh", "--out", "x2"][..],
        &pops,
    ]
    .concat();
    let (code, err) = run(&d, &args);
    assert_eq!(code, Some(0));
    assert!(
        err.contains("XP-EHH above 0 means longer haplotypes in --pop"),
        "{err}"
    );
    assert!(
        squash(&err).contains("samples 20 of 20 read (--pop 10, --ref-pop 10)"),
        "{err}"
    );
}

#[test]
fn ihs_and_nsl_in_one_run_match_separate_runs() {
    let d = dir("ihs_nsl");
    for threads in ["1", "4"] {
        let t = ["--threads", threads];
        houki(&d, &[&["--ihs", "--nsl", "--out", "both"][..], &t].concat());
        let apart = ["--ihs", "--nsl", "--separate-passes", "--out", "apart"];
        houki(&d, &[&apart[..], &t].concat());
        houki(&d, &[&["--ihs", "--out", "ihs"][..], &t].concat());
        houki(&d, &[&["--nsl", "--out", "nsl"][..], &t].concat());
        let read = |f: &str| std::fs::read(d.join(f)).unwrap();
        assert_eq!(
            read("both.ihs.out"),
            read("ihs.ihs.out"),
            "{threads} threads"
        );
        assert_eq!(
            read("both.nsl.out"),
            read("nsl.nsl.out"),
            "{threads} threads"
        );
        assert_eq!(
            read("both.ihs.out.100bins.norm"),
            read("ihs.ihs.out.100bins.norm")
        );
        for f in ["ihs.out", "nsl.out", "ihs.out.100bins.norm"] {
            let one = read(&format!("both.{f}"));
            assert_eq!(read(&format!("apart.{f}")), one, "{f}, {threads} threads");
        }
    }
    let nsl = std::fs::read_to_string(d.join("nsl.nsl.out")).unwrap();
    assert!(nsl.starts_with("chr\tid\tpos\tfreq\tihh1\tihh0\tnsl\tihh1_left"));
    // nSL is normalised as iHS is, with its own names, one pass or two.
    for f in ["both", "apart", "nsl"] {
        let norm = std::fs::read_to_string(d.join(format!("{f}.nsl.out.100bins.norm"))).unwrap();
        assert!(norm.starts_with("chr\tid\tpos\tfreq\tihh1\tihh0\tnsl\tnorm_nsl\tcrit\n"));
        assert!(
            d.join(format!("{f}.nsl.out.100bins.norm.100kb.windows"))
                .exists()
        );
    }
    assert_eq!(
        std::fs::read(d.join("both.nsl.out.100bins.norm")).unwrap(),
        std::fs::read(d.join("nsl.nsl.out.100bins.norm")).unwrap()
    );
    let (code, err) = run(
        &d,
        &[fixture().to_str().unwrap(), "--ihs", "--nsl", "--out", "n2"],
    );
    assert_eq!(code, Some(0));
    assert!(
        err.contains("Sign: iHS and nSL above 0 mean the derived allele (1)"),
        "{err}"
    );
    assert!(
        err.lines()
            .any(|l| l.starts_with("    nSL ") && l.contains("loci beyond")),
        "the nSL windows say so: {err}"
    );
    // Both to one special file.
    #[cfg(unix)]
    houki(&d, &["--ihs", "--nsl", "--out", "/dev/null"]);
    // But a named file holds one statistic.
    let (code, err) = run(
        &d,
        &[
            fixture().to_str().unwrap(),
            "--ihs",
            "--nsl",
            "--out",
            "x.out",
        ],
    );
    assert_eq!(code, Some(2), "{err}");
}

#[test]
fn pop_reads_as_a_vcf_cut_down_to_its_samples() {
    // Seven of tiny.vcf's 20 samples, listed out of file order, against the
    // VCF cut to those columns (as bcftools view -S would): the same output.
    let d = dir("pop");
    let text = std::fs::read_to_string(fixture()).unwrap();
    let header = text.lines().find(|l| l.starts_with("#CHROM")).unwrap();
    let names: Vec<&str> = header.split('\t').skip(9).collect();
    let pick = [12, 1, 6, 18, 3, 10, 15];
    let list: String = pick.iter().map(|&i| format!("{}\n", names[i])).collect();
    std::fs::write(d.join("pick.txt"), format!("# seven\n{list}\n")).unwrap();
    let keep: Vec<usize> = (0..9)
        .chain((0..names.len()).filter(|i| pick.contains(i)).map(|i| i + 9))
        .collect();
    let cut: String = text
        .lines()
        .filter(|l| !l.starts_with("##"))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            keep.iter().map(|&i| f[i]).collect::<Vec<_>>().join("\t") + "\n"
        })
        .collect();
    std::fs::write(d.join("cut.vcf"), cut).unwrap();
    for threads in ["1", "4"] {
        houki(
            &d,
            &[
                "--ihs",
                "--nsl",
                "--pop",
                "pick.txt",
                "--threads",
                threads,
                "--out",
                "a",
            ],
        );
        let (code, err) = run(
            &d,
            &[
                "--ihs",
                "--nsl",
                "cut.vcf",
                "--threads",
                threads,
                "--out",
                "b",
            ],
        );
        assert_eq!(code, Some(0), "{err}");
        for f in [
            "ihs.out",
            "nsl.out",
            "ihs.out.100bins.norm",
            "nsl.out.100bins.norm",
        ] {
            let read = |p: &str| std::fs::read(d.join(format!("{p}.{f}"))).unwrap();
            assert!(read("a") == read("b"), "{f} at {threads} threads");
        }
    }
    let (code, err) = run(
        &d,
        &[fixture().to_str().unwrap(), "--ihs", "--pop", "pick.txt"],
    );
    assert_eq!(code, Some(0));
    assert!(
        squash(&err).contains("samples 7 of 20 read (--pop)"),
        "{err}"
    );
    std::fs::write(d.join("bad.txt"), "nobody\n").unwrap();
    let (code, err) = run(
        &d,
        &[fixture().to_str().unwrap(), "--ihs", "--pop", "bad.txt"],
    );
    assert_eq!(code, Some(1));
    assert!(
        err.contains("1 sample of --pop is not in the VCF's header (first: nobody)"),
        "{err}"
    );
}

#[test]
fn output_is_the_same_at_any_thread_count() {
    // Rows are written as chunks finish, in order. tiny.vcf has fewer sites
    // than one output piece, so at many threads every chunk adds a fragment
    // to the same piece: the joining must give the same bytes, BGZF too.
    let d = dir("threads_same");
    let mut first: Option<Vec<Vec<u8>>> = None;
    for threads in ["1", "3", "8", "16"] {
        let out = format!("t{threads}");
        houki(
            &d,
            &[
                "--ihs",
                "--nsl",
                "--gzip",
                "--threads",
                threads,
                "--out",
                &out,
            ],
        );
        let plain = format!("p{threads}");
        houki(&d, &["--ihs", "--threads", threads, "--out", &plain]);
        let read = |f: String| std::fs::read(d.join(f)).unwrap();
        let got = vec![
            read(format!("{out}.ihs.out.gz")),
            read(format!("{out}.nsl.out.gz")),
            read(format!("{out}.ihs.out.100bins.norm.gz")),
            read(format!("{plain}.ihs.out")),
        ];
        match &first {
            None => first = Some(got),
            Some(want) => assert!(&got == want, "{threads} threads differ from 1"),
        }
    }
}

#[test]
fn statistics_normalised_at_once_give_the_files_and_log_of_one_thread() {
    // The statistics of a pass are normalised at once where there are
    // threads for it: two (iHS and nSL), four (with XP-EHH and XP-nSL, two
    // passes) and five (the XP pass holds three). Files, and the log but for
    // times, memory and the plan, are those of one thread.
    let vcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/tiny.vcf");
    let vcf = vcf.to_str().unwrap();
    let samples = |r: std::ops::Range<usize>| r.map(|i| format!("tsk_{i}\n")).collect::<String>();
    let two = ["--ihs", "--nsl"];
    let four = ["--ihs", "--nsl", "--xpehh", "--xpnsl"];
    let five = ["--ihs", "--nsl", "--xpehh", "--xpnsl", "--rsb"];
    for stats in [&two[..], &four, &five] {
        let mut first = None;
        for threads in ["1", "2", "8"] {
            let d = dir(&format!("norm_at_once_{}_{threads}", stats.len()));
            std::fs::write(d.join("a.txt"), samples(0..10)).unwrap();
            std::fs::write(d.join("b.txt"), samples(10..20)).unwrap();
            let mut args = vec![vcf, "--gzip", "--out", "o", "--threads", threads];
            args.extend_from_slice(stats);
            args.extend(["--pop", "a.txt"]);
            if stats.len() > 2 {
                args.extend(["--ref-pop", "b.txt"]);
            }
            let (code, err) = run(&d, &args);
            assert_eq!(code, Some(0), "{err}");
            let got: Vec<(String, Vec<u8>)> = files(&d)
                .into_iter()
                .map(|f| {
                    let bytes = std::fs::read(d.join(&f)).unwrap();
                    if f.ends_with(".log") || f.ends_with(".json") {
                        let text = String::from_utf8(bytes).unwrap();
                        (f, untimed(&text).into_bytes())
                    } else {
                        (f, bytes)
                    }
                })
                .collect();
            let normalised = got.iter().filter(|(f, _)| f.ends_with(".norm.gz")).count();
            assert_eq!(normalised, stats.len());
            match &first {
                None => first = Some(got),
                Some(want) => {
                    let names = |v: &[(String, Vec<u8>)]| -> Vec<String> {
                        v.iter().map(|(f, _)| f.clone()).collect()
                    };
                    assert_eq!(names(&got), names(want));
                    for ((f, a), (_, b)) in got.iter().zip(want) {
                        assert!(a == b, "{f}: {threads} threads differ from 1");
                    }
                }
            }
        }
    }
}

/// A log or settings record without the lines that hold a time, the memory
/// used, the thread count or how the scan was cut into chunks.
fn untimed(text: &str) -> String {
    const VARY: [&str; 9] = [
        "timings",
        "norm stages",
        "threads",
        "chunk",
        "waiting at once",
        "started",
        "finished",
        "peak memory",
        "command",
    ];
    text.lines()
        .filter(|l| !VARY.iter().any(|v| l.contains(v)))
        .filter(|l| {
            let first = l.split_whitespace().next();
            !matches!(first, Some("load" | "scan" | "normalise" | "total"))
        })
        .map(|l| format!("{l}\n"))
        .collect()
}

#[test]
fn a_region_gives_exactly_the_whole_runs_nsl_loci() {
    // nSL's reach is in sites, so a region reads its whole chromosome; the
    // region's loci are those of the whole run.
    let d = dir("region_nsl");
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let vcf = fixtures.join("tiny.vcf");
    let vcf = vcf.to_str().unwrap();
    let (code, err) = run(&d, &["--nsl", vcf, "--out", "all"]);
    assert_eq!(code, Some(0), "{err}");
    for (region, lo, hi) in [
        ("1:600000-900000", 600_000, 900_000),
        ("1:1,900,000-", 1_900_000, u64::MAX),
    ] {
        let want = rows_in(&d.join("all.nsl.out"), "1", lo, hi);
        assert!(want.len() > 10, "{region}: too few loci to test");
        for threads in ["1", "4"] {
            let args = [
                "--nsl",
                vcf,
                "--region",
                region,
                "--threads",
                threads,
                "--out",
                "part",
            ];
            let (code, err) = run(&d, &args);
            assert_eq!(code, Some(0), "{err}");
            let got = std::fs::read_to_string(d.join("part.nsl.out")).unwrap();
            let got: Vec<&str> = got.lines().collect();
            assert_eq!(got, want, "{region} at {threads} threads");
        }
    }
}

#[test]
fn bad_genotypes_are_reported_or_stop_the_run_under_strict() {
    let d = dir("strict");
    let vcf = d.join("bad.vcf");
    std::fs::write(
        &vcf,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
         1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
         1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0/1\n\
         1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\t1|0\n",
    )
    .unwrap();
    let vcf = vcf.to_str().unwrap();
    let (code, err) = run(&d, &["--ihs", vcf]);
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err).contains("rows read 3 duplicate position 0 dropped bad genotype 1 dropped"),
        "{err}"
    );
    assert!(
        squash(&err).contains("unphased genotype 1 first at 1:2000, sample b: 0/1"),
        "{err}"
    );
    let (code, err) = run(&d, &["--ihs", "--strict", vcf, "--out", "strict"]);
    assert_eq!(code, Some(1), "{err}");
    assert!(
        err.contains("1:2000, sample b: 0/1: unphased genotype"),
        "{err}"
    );
    // No output, but a log that says why.
    assert_eq!(
        files(&d)
            .iter()
            .filter(|f| f.starts_with("strict"))
            .collect::<Vec<_>>(),
        ["strict.log"]
    );
    let log = std::fs::read_to_string(d.join("strict.log")).unwrap();
    assert!(
        log.contains("error: ") && log.contains("unphased genotype"),
        "{log}"
    );
    // Clean input says so.
    let (code, err) = run(&d, &["--ihs", fixture().to_str().unwrap()]);
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.lines()
            .any(|l| l.contains("bad genotype") && l.contains(" 0  dropped")),
        "{err}"
    );
}

#[test]
fn threads_default_to_the_physical_cores() {
    // The physical cores where Linux reports them, else half the logical
    // CPUs (src/cores.rs); a CI runner's vCPUs are each a core of their own.
    let d = dir("threads");
    let vcf = fixture();
    let cores = houki::cores::Cores::detect().default_threads();
    let (code, err) = run(&d, &["--ihs", vcf.to_str().unwrap()]);
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err).contains(&format!("threads {cores} (default")),
        "{err}"
    );
    let (code, err) = run(&d, &["--ihs", vcf.to_str().unwrap(), "--threads", "1"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(squash(&err).contains("threads 1 Input"), "{err}");
    // The same output either way.
    houki(&d, &["--ihs", "--out", "all"]);
    houki(&d, &["--ihs", "--out", "one", "--threads", "1"]);
    let read = |f: &str| std::fs::read(d.join(f)).unwrap();
    assert_eq!(read("all.ihs.out"), read("one.ihs.out"));
}

#[test]
fn the_log_records_the_run() {
    let d = dir("log");
    houki(
        &d,
        &["--ihs", "--out", "run", "--threads", "2", "--maf", "0.1"],
    );
    let log = std::fs::read_to_string(d.join("run.log")).unwrap();
    for want in [
        concat!("houki ", env!("CARGO_PKG_VERSION")),
        "command: ",
        "--maf 0.1",
        "started: ",
        "parameters (as JSON in run.settings.json):\n",
        " maf 0.1, ",
        " threads 2, ",
        " cutoff 0.05, ",
        "chrom\trows\tduplicate\tfield_count",
        "\ntotal\t",
        "chrom\tsites\twritten\tat_sequence_end\tzero_ihh\n",
        "timings: load ",
        "Time and memory\n",
        "finished: ",
    ] {
        assert!(log.contains(want), "no {want:?} in the log:\n{log}");
    }
    // Every stderr line is in the log too.
    let vcf = fixture();
    let (_, err) = run(&d, &["--ihs", vcf.to_str().unwrap(), "--out", "again"]);
    let log = std::fs::read_to_string(d.join("again.log")).unwrap();
    for line in err.lines() {
        // Times and memory differ between runs; compare the label only.
        let stem = if line.contains(" s ") || line.ends_with(" s") || line.contains("MiB") {
            line.split_whitespace().next().unwrap_or("")
        } else {
            line
        };
        assert!(log.contains(stem), "stderr {line:?} not in the log:\n{log}");
    }
}

/// A settings record, read with the library's own reader.
fn record(path: &Path) -> Value {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    Value::parse(&text).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// A list of strings out of a record.
fn strings(v: Option<&Value>) -> Vec<String> {
    let list = v.and_then(Value::as_list).expect("a list");
    list.iter()
        .map(|x| x.as_str().expect("a string").to_string())
        .collect()
}

#[test]
fn a_scan_writes_its_settings_as_data() {
    let d = dir("settings");
    houki(
        &d,
        &[
            "--ihs",
            "--nsl",
            "--ihh12",
            "--h12",
            "--recommended",
            "--maf",
            "0.01",
            "--winsize",
            "50000",
            "--threads",
            "2",
            "--out",
            "a",
        ],
    );
    let r = record(&d.join("a.settings.json"));
    assert_eq!(r.get("format"), Some(&Value::Num(1.0)));
    assert_eq!(r.get("command").and_then(Value::as_str), Some("scan"));
    assert_eq!(r.at(&["run", "threads"]), Some(&Value::Num(2.0)));
    let at = |stat: &str, path: &[&str]| {
        let full = [&["statistics", stat], path].concat();
        r.at(&full)
            .cloned()
            .unwrap_or_else(|| panic!("no {full:?}"))
    };
    // Each statistic has its own values, --recommended applied.
    assert_eq!(at("ihs", &["scan", "cutoff"]), Value::Num(0.1));
    assert_eq!(at("ihh12", &["scan", "cutoff"]), Value::Num(0.05));
    assert_eq!(at("nsl", &["scan", "max_extend_nsl"]), Value::Num(200.0));
    assert_eq!(at("h12", &["scan", "h12_window"]), Value::Num(400.0));
    for stat in ["ihs", "nsl", "ihh12", "h12"] {
        assert_eq!(at(stat, &["scan", "maf"]), Value::Num(0.01), "{stat}");
        // The scoring options as they were given, to repeat the scan.
        assert_eq!(
            strings(Some(&at(stat, &["scan_args"]))),
            ["--maf", "0.01", "--recommended"],
            "{stat}"
        );
    }
    // Only what a statistic reads: nSL has no cutoff and no distance.
    assert!(r.at(&["statistics", "nsl", "scan", "cutoff"]).is_none());
    assert!(r.at(&["statistics", "nsl", "scan", "distance"]).is_none());
    assert_eq!(at("ihs", &["scan", "distance"]).as_str(), Some("physical"));
    // The normalisation and the windows, defaults included.
    assert_eq!(at("ihs", &["norm", "bins"]), Value::Num(100.0));
    assert_eq!(at("ihs", &["norm", "density_norm"]), Value::Bool(false));
    assert_eq!(at("ihh12", &["norm", "bins"]), Value::Null);
    assert_eq!(at("ihh12", &["norm", "density_norm"]), Value::Bool(true));
    assert_eq!(at("ihh12", &["windows", "winsize"]), Value::Num(50000.0));
    assert_eq!(at("ihh12", &["windows", "min_snps"]), Value::Num(10.0));
    assert_eq!(at("h12", &["norm"]), Value::Null);
    assert_eq!(at("h12", &["windows"]), Value::Null);
    // Every file the record names was written.
    for stat in ["ihs", "nsl", "ihh12", "h12"] {
        let files = at(stat, &["files"]);
        for (kind, v) in [
            ("out", true),
            ("norm", stat != "h12"),
            ("windows", stat != "h12"),
        ] {
            let name = files.as_list().unwrap()[0].get(kind).unwrap();
            match (v, name.as_str()) {
                (true, Some(f)) => assert!(d.join(f).exists(), "{stat} {kind}: {f}"),
                (false, None) => {}
                other => panic!("{stat} {kind}: {other:?}"),
            }
        }
    }
    // Without normalisation there is none to record, and a run whose output
    // goes nowhere leaves no record.
    houki(&d, &["--ihs", "--no-norm", "--out", "raw"]);
    let raw = record(&d.join("raw.settings.json"));
    for part in ["norm", "windows", "norm_args"] {
        assert_eq!(
            raw.at(&["statistics", "ihs", part]),
            Some(&Value::Null),
            "{part}"
        );
    }
    let before = files(&d).len();
    houki(&d, &["--ihs", "--out", DISCARD]);
    if cfg!(unix) {
        assert_eq!(files(&d).len(), before);
    }
}

#[test]
fn norm_args_repeat_a_scans_normalisation_with_houki_norm() {
    let d = dir("settings_repeat");
    let options = [
        "--bin-width",
        "0.05",
        "--crit-percent",
        "0.02",
        "--norm-center",
        "median",
        "--norm-scale",
        "mad",
        "--density-norm",
        "--density-window",
        "200000",
        "--winsize",
        "50000",
        "--win-step",
        "25000",
        "--min-snps",
        "5",
        "--win-crit",
        "2.5",
        "--p-value",
        "two-sided",
    ];
    let stats = ["--ihs", "--nsl", "--ihh12"];
    houki(&d, &[&stats[..], &["--out", "own"], &options[..]].concat());
    houki(&d, &[&stats[..], &["--out", "raw", "--no-norm"]].concat());
    let own = record(&d.join("own.settings.json"));
    for stat in ["ihs", "nsl", "ihh12"] {
        let entry = own.at(&["statistics", stat]).unwrap();
        let args = strings(entry.get("norm_args"));
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let flag = format!("--{stat}");
        let file = format!("raw.{stat}.out");
        let (code, err) = run(
            &d,
            &[
                &["norm", flag.as_str(), "--files", file.as_str()],
                &args[..],
            ]
            .concat(),
        );
        assert_eq!(code, Some(0), "houki norm {args:?}: {err}");
        // houki norm then records the settings the scan recorded ...
        let named = entry.at(&["files"]).unwrap().as_list().unwrap()[0]
            .get("norm")
            .and_then(Value::as_str)
            .unwrap()
            .replacen("own.", "raw.", 1);
        let again = record(&d.join(format!("{named}.settings.json")));
        for part in ["norm", "windows", "norm_args"] {
            assert_eq!(
                again.at(&["statistics", stat, part]),
                entry.get(part),
                "{stat} {part}"
            );
        }
        // ... and writes the scores the scan wrote. houki norm reads the six
        // decimals of the output where the scan has every digit, so the
        // normalised scores agree to about those decimals, not to the last.
        let files = &entry.at(&["files"]).unwrap().as_list().unwrap()[0];
        let name = |kind: &str| files.get(kind).and_then(Value::as_str).unwrap().to_string();
        let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
        let (a, b) = (
            read(&name("norm")),
            read(&name("norm").replacen("own.", "raw.", 1)),
        );
        assert_eq!(a.lines().count(), b.lines().count(), "{stat}");
        assert_eq!(a.lines().next(), b.lines().next(), "{stat}");
        let col = a
            .lines()
            .next()
            .unwrap()
            .split('\t')
            .position(|c| c == format!("norm_{stat}"))
            .unwrap();
        for (x, y) in a.lines().zip(b.lines()).skip(1) {
            let score = |l: &str| l.split('\t').nth(col).unwrap().parse::<f64>().unwrap();
            assert!((score(x) - score(y)).abs() < 1e-3, "{stat}:\n{x}\n{y}");
        }
        let (a, b) = (
            read(&name("windows")),
            read(&name("windows").replacen("own.", "raw.", 1)),
        );
        assert_eq!(a.lines().count(), b.lines().count(), "{stat} windows");
        assert_eq!(a.lines().next(), b.lines().next(), "{stat} windows");
    }
}

#[test]
fn houki_norm_carries_the_scans_settings_and_checks_them() {
    let d = dir("settings_carry");
    houki(&d, &["--ihs", "--no-norm", "--cutoff", "0.1", "--out", "a"]);
    houki(&d, &["--ihs", "--no-norm", "--cutoff", "0.1", "--out", "b"]);
    let norm = |files: &[&str]| run(&d, &[&["norm", "--ihs", "--files"], files].concat());
    let (code, err) = norm(&["a.ihs.out", "b.ihs.out"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("not measured alike"), "{err}");
    // The record lies beside the first normalised file and holds the scan's
    // settings beside its own.
    let scan = record(&d.join("a.settings.json"));
    let both = record(&d.join("a.ihs.out.100bins.norm.settings.json"));
    assert_eq!(both.get("command").and_then(Value::as_str), Some("norm"));
    for part in ["scan", "scan_args"] {
        assert_eq!(
            both.at(&["statistics", "ihs", part]),
            scan.at(&["statistics", "ihs", part]),
            "{part}"
        );
    }
    assert_eq!(
        both.at(&["statistics", "ihs", "scan", "cutoff"]),
        Some(&Value::Num(0.1))
    );
    assert_eq!(
        both.at(&["statistics", "ihs", "norm", "bins"]),
        Some(&Value::Num(100.0))
    );
    let listed = both
        .at(&["statistics", "ihs", "files"])
        .unwrap()
        .as_list()
        .unwrap();
    assert_eq!(listed.len(), 2);
    assert_eq!(
        listed[1].get("norm").and_then(Value::as_str),
        Some("b.ihs.out.100bins.norm")
    );
    // Inputs that were scanned differently are named, with the setting.
    houki(&d, &["--ihs", "--no-norm", "--maf", "0.1", "--out", "c"]);
    let (code, err) = norm(&["a.ihs.out", "c.ihs.out"]);
    assert_eq!(code, Some(0), "{err}");
    let said = squash(&err);
    assert!(
        said.contains("a.ihs.out was scanned with maf 0.05 and c.ihs.out with maf 0.1"),
        "{err}"
    );
    // An input without a record, as another program's or an older houki's:
    // the scan's settings are unknown. The report names it, and the inputs
    // that have a record are compared all the same.
    std::fs::remove_file(d.join("b.settings.json")).unwrap();
    let (code, err) = norm(&["a.ihs.out", "b.ihs.out"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("scanned with"), "{err}");
    let unchecked = "b.ihs.out has no settings record beside it, so its settings and samples \
                     were not compared with the other files'.";
    assert!(squash(&err).contains(unchecked), "{err}");
    let unknown = record(&d.join("a.ihs.out.100bins.norm.settings.json"));
    assert_eq!(
        unknown.at(&["statistics", "ihs", "scan"]),
        Some(&Value::Null)
    );
    for files in [
        ["a.ihs.out", "b.ihs.out", "c.ihs.out"],
        ["b.ihs.out", "a.ihs.out", "c.ihs.out"],
    ] {
        let (code, err) = norm(&files);
        assert_eq!(code, Some(0), "{err}");
        let said = squash(&err);
        assert!(said.contains(unchecked), "{err}");
        assert!(
            said.contains("a.ihs.out was scanned with maf 0.05 and c.ihs.out with maf 0.1"),
            "{err}"
        );
    }
    // No input has a record: nothing to compare, and nothing is said.
    let bare = dir("settings_carry_bare");
    for f in ["a.ihs.out", "b.ihs.out", "c.ihs.out"] {
        std::fs::copy(d.join(f), bare.join(f)).unwrap();
    }
    let all = ["a.ihs.out", "b.ihs.out", "c.ihs.out"];
    let (code, err) = run(&bare, &[&["norm", "--ihs", "--files"], &all[..]].concat());
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("settings record"), "{err}");
    // Two without one, of three.
    std::fs::copy(d.join("a.settings.json"), bare.join("a.settings.json")).unwrap();
    let (code, err) = run(&bare, &[&["norm", "--ihs", "--files"], &all[..]].concat());
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err).contains(
            "b.ihs.out and c.ihs.out have no settings record beside them, so their settings and \
             samples were not compared with the other files'."
        ),
        "{err}"
    );
    // A record that names another file is not this file's.
    std::fs::copy(d.join("a.settings.json"), d.join("b.settings.json")).unwrap();
    norm(&["b.ihs.out"]);
    let other = record(&d.join("b.ihs.out.100bins.norm.settings.json"));
    assert_eq!(other.at(&["statistics", "ihs", "scan"]), Some(&Value::Null));
}

/// A scan of a region starts its windows at the region; houki norm on its
/// scores does too, from the settings record. Without a record the windows
/// start where the chromosome's grid does.
#[test]
fn houki_norm_starts_a_regions_windows_where_the_scan_did() {
    let d = dir("settings_region");
    let region = ["--region", "1:1000000-1300000"];
    let options = ["--winsize", "20000", "--min-snps", "5", "--bins", "10"];
    houki(
        &d,
        &[&["--ihs", "--out", "s"], &region[..], &options[..]].concat(),
    );
    let scan = record(&d.join("s.settings.json"));
    let entry = scan.at(&["statistics", "ihs"]).unwrap();
    let args = strings(entry.get("norm_args"));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let files = &entry.at(&["files"]).unwrap().as_list().unwrap()[0];
    let windows = files.get("windows").and_then(Value::as_str).unwrap();
    let read = |f: &Path| std::fs::read_to_string(f).unwrap();
    let scanned = read(&d.join(windows));
    assert!(scanned.lines().count() > 10, "{scanned}");
    let norm = |cwd: &Path| {
        let call = ["norm", "--ihs", "--files", "s.ihs.out"];
        let (code, err) = run(cwd, &[&call[..], &args[..]].concat());
        assert_eq!(code, Some(0), "houki norm {args:?}: {err}");
        read(&cwd.join(windows))
    };
    std::fs::remove_file(d.join(windows)).unwrap();
    // The same windows. houki norm reads the six decimals of the output where
    // the scan has every digit, so a float may differ in its last decimal.
    let again = norm(&d);
    assert_eq!(again.lines().count(), scanned.lines().count(), "{again}");
    for (x, y) in scanned.lines().zip(again.lines()) {
        assert_eq!(x.split('\t').count(), y.split('\t').count(), "{x}\n{y}");
        for (a, b) in x.split('\t').zip(y.split('\t')) {
            let close = match (a.parse::<f64>(), b.parse::<f64>()) {
                (Ok(a), Ok(b)) => (a - b).abs() < 1e-5,
                _ => false,
            };
            assert!(a == b || close, "{x}\n{y}");
        }
    }

    // The same scores without their record: from position 1.
    let alone = dir("settings_region_alone");
    std::fs::copy(d.join("s.ihs.out"), alone.join("s.ihs.out")).unwrap();
    let all = norm(&alone);
    let start = |text: &str| {
        text.lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .nth(1)
            .map(str::to_string)
    };
    assert_eq!(start(&all).as_deref(), Some("1"), "{all}");
    assert_eq!(start(&scanned).as_deref(), Some("980001"), "{scanned}");
    assert!(all.lines().count() > scanned.lines().count(), "{all}");
}

#[test]
fn the_vcf_is_a_required_positional_argument() {
    let d = dir("positional");
    let (code, err) = run(&d, &["--ihs"]);
    assert_eq!(code, Some(2), "{err}");
    assert!(err.contains("<VCF>"), "{err}");
    let vcf = fixture();
    let (code, err) = run(&d, &["--ihs", "--vcf", vcf.to_str().unwrap()]);
    assert_eq!(code, Some(2), "--vcf is not an option: {err}");
    // Short help is one line per option; the long help has the detail.
    let (_, short) = run_stdout(&d, &["-h"]);
    let (_, long) = run_stdout(&d, &["--help"]);
    assert!(short.contains("Output prefix [default: houki]"), "{short}");
    assert!(!short.contains("special file"), "{short}");
    assert!(long.contains("special file"), "{long}");
}

/// Run houki in `cwd` with `args`, returning its exit code and stdout.
fn run_stdout(cwd: &Path, args: &[&str]) -> (Option<i32>, String) {
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .current_dir(cwd)
        .args(args)
        .output()
        .unwrap();
    (
        r.status.code(),
        String::from_utf8_lossy(&r.stdout).into_owned(),
    )
}

/// The data rows of an output file whose chrom is `chrom` and position is
/// in `lo..=hi`, with the header.
fn rows_in(path: &Path, chrom: &str, lo: u64, hi: u64) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let mut out = vec![lines.next().unwrap().to_string()];
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        let pos: u64 = f[2].parse().unwrap();
        if f[0] == chrom && (lo..=hi).contains(&pos) {
            out.push(line.to_string());
        }
    }
    out
}

#[test]
fn a_region_gives_exactly_the_whole_runs_loci() {
    // Every locus in the region, id included, as in a run over everything:
    // the flank read around the region is what a chunk boundary reads.
    let d = dir("region");
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    for (vcf, region, chrom, lo, hi) in [
        ("tiny.vcf", "1:600000-900000", "1", 600_000, 900_000),
        ("tiny.vcf", "1:150000-400000", "1", 150_000, 400_000),
        ("tiny.vcf", "1:1,800,000-", "1", 1_800_000, u64::MAX),
        (
            "twochrom.vcf",
            "chrB:200000-400000",
            "chrB",
            200_000,
            400_000,
        ),
    ] {
        let vcf = fixtures.join(vcf);
        let vcf = vcf.to_str().unwrap();
        let common = ["--ihs", vcf, "--max-extend", "200000"];
        let (code, err) = run(&d, &[&common[..], &["--out", "all"]].concat());
        assert_eq!(code, Some(0), "{err}");
        let want = rows_in(&d.join("all.ihs.out"), chrom, lo, hi);
        assert!(want.len() > 10, "{region}: too few loci to test");
        for threads in ["1", "4"] {
            let args = ["--region", region, "--threads", threads, "--out", "part"];
            let (code, err) = run(&d, &[&common[..], &args].concat());
            assert_eq!(code, Some(0), "{err}");
            let got = std::fs::read_to_string(d.join("part.ihs.out")).unwrap();
            let got: Vec<&str> = got.lines().collect();
            assert_eq!(got, want, "{region} at {threads} threads");
        }
    }
}

#[test]
fn chrom_selects_and_names_what_is_missing() {
    let d = dir("chrom");
    let vcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/twochrom.vcf");
    let vcf = vcf.to_str().unwrap();
    let (code, err) = run(&d, &["--ihs", vcf, "--out", "all"]);
    assert_eq!(code, Some(0), "{err}");
    let (code, err) = run(&d, &["--ihs", vcf, "--chrom", "chrA", "--out", "a"]);
    assert_eq!(code, Some(0), "{err}");
    let a = std::fs::read_to_string(d.join("a.ihs.out")).unwrap();
    assert_eq!(
        a.lines().collect::<Vec<_>>(),
        rows_in(&d.join("all.ihs.out"), "chrA", 0, u64::MAX)
    );
    assert!(
        err.contains("stopped at") && err.contains("the start of chrB, past everything selected"),
        "{err}"
    );
    // A name the file does not have: say what it has.
    let (code, err) = run(&d, &["--ihs", vcf, "--chrom", "chrA,A", "--out", "b"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.contains("! not in the VCF: A.")
            && err.contains("It has 2 chromosomes, named chrA, chrB."),
        "{err}"
    );
    // One region per chromosome.
    let (code, _) = run(
        &d,
        &["--ihs", vcf, "--chrom", "chrA", "--region", "chrA:1-5"],
    );
    assert_eq!(code, Some(2));
}

#[test]
fn dash_reads_standard_input() {
    use std::io::Write;
    use std::process::Stdio;
    let d = dir("stdin");
    houki(&d, &["--ihs", "--out", "file"]);
    let mut child = Command::new(env!("CARGO_BIN_EXE_houki"))
        .current_dir(&d)
        .args(["--ihs", "-", "--out", "piped"])
        .stdin(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    let text = std::fs::read(fixture()).unwrap();
    child.stdin.take().unwrap().write_all(&text).unwrap();
    assert!(child.wait().unwrap().success());
    let read = |f: &str| std::fs::read(d.join(f)).unwrap();
    assert_eq!(read("file.ihs.out"), read("piped.ihs.out"));
}

#[test]
fn gzip_and_plain_layout() {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;
    let d = dir("gzip");
    houki(&d, &["--ihs", "--out", "p"]);
    houki(&d, &["--ihs", "--out", "g", "--gzip"]);
    houki(&d, &["--ihs", "--out", "named.ihs.out.gz"]);
    houki(&d, &["--ihs", "--out", "plain", "--layout", "plain"]);
    let plain = std::fs::read_to_string(d.join("p.ihs.out")).unwrap();
    for gz in ["g.ihs.out.gz", "named.ihs.out.gz"] {
        let mut text = String::new();
        let bytes = std::fs::read(d.join(gz)).unwrap();
        MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut text)
            .unwrap();
        assert_eq!(text, plain, "{gz}");
    }
    for log in ["g.log", "named.ihs.log"] {
        assert!(d.join(log).exists(), "{log}");
    }
    // plain is the first seven columns of detail.
    let seven: Vec<String> = plain
        .lines()
        .map(|l| l.split('\t').take(7).collect::<Vec<_>>().join("\t"))
        .collect();
    let got = std::fs::read_to_string(d.join("plain.ihs.out")).unwrap();
    assert_eq!(got.lines().collect::<Vec<_>>(), seven);
    assert_eq!(seven[0], "chr\tid\tpos\tfreq\tihh1\tihh0\tihs");
    // --gzip with a plain file name is a contradiction.
    let vcf = fixture();
    let (code, _) = run(
        &d,
        &[
            "--ihs",
            vcf.to_str().unwrap(),
            "--gzip",
            "--out",
            "x.ihs.out",
        ],
    );
    assert_eq!(code, Some(2));
}

#[test]
fn ancestral_flips_exactly_the_sites_whose_aa_is_alt() {
    // Swapping a site's alleles changes no haplotype match, so no EHH curve
    // changes: a flipped core's row is its own row with the alleles swapped
    // (freq 1 - freq, ihh1 and ihh0 exchanged, iHS negated), every other row
    // is unchanged.
    let d = dir("ancestral");
    let text = std::fs::read_to_string(fixture()).unwrap();
    let (mut vcf, mut flipped) = (String::new(), std::collections::HashSet::new());
    let mut n = 0;
    for line in text.lines() {
        if line.starts_with('#') {
            if line.starts_with("#CHROM") {
                vcf += "##INFO=<ID=AA,Number=1,Type=String,Description=\"Ancestral allele\">\n";
            }
            vcf += line;
        } else {
            n += 1;
            let mut f: Vec<&str> = line.split('\t').collect();
            let aa = if n % 3 == 0 { f[4] } else { f[3] };
            if n % 3 == 0 {
                flipped.insert(f[1].to_string());
            }
            let info = format!("AA={aa}");
            f[7] = &info;
            vcf += &f.join("\t");
        }
        vcf.push('\n');
    }
    std::fs::write(d.join("aa.vcf"), &vcf).unwrap();
    houki(&d, &["--ihs", "--out", "base"]);
    let (code, err) = run(&d, &["--ihs", "aa.vcf", "--ancestral", "--out", "pol"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.lines()
            .any(|l| l.starts_with("  polarised") && l.contains("flipped by INFO/AA")),
        "{err}"
    );
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let (base, pol) = (read("base.ihs.out"), read("pol.ihs.out"));
    assert_eq!(base.lines().count(), pol.lines().count());
    let mut swapped = 0;
    for (a, b) in base.lines().zip(pol.lines()).skip(1) {
        let r: Vec<&str> = a.split('\t').collect();
        let want = if flipped.contains(r[2]) {
            swapped += 1;
            let freq = format!("{:.6}", 1.0 - r[3].parse::<f64>().unwrap());
            let ihs = format!("{:.6}", -r[6].parse::<f64>().unwrap());
            let row = [
                r[0], r[1], r[2], &freq, r[5], r[4], &ihs, r[9], r[10], r[7], r[8],
            ];
            row.join("\t")
        } else {
            a.to_string()
        };
        assert_eq!(b, want);
    }
    assert!(swapped > 100, "{swapped} flipped loci");
    // The header declares AA: without --ancestral, a hint says so.
    let (_, err) = run(&d, &["--ihs", "aa.vcf", "--out", DISCARD]);
    assert!(
        squash(&err).contains("· the VCF has ancestral alleles (INFO/AA) but they are not used"),
        "{err}"
    );
    // No AA at all: every site skipped, and a warning.
    let vcf = fixture();
    let (_, err) = run(
        &d,
        &[
            "--ihs",
            vcf.to_str().unwrap(),
            "--ancestral",
            "--out",
            "none",
        ],
    );
    assert!(err.contains("! --ancestral skipped"), "{err}");
    assert!(err.contains("does not declare INFO/AA"), "{err}");
}

#[test]
fn centre_scale_and_p_values_in_a_scan_and_in_houki_norm() {
    // Median, MAD, logp and logp_adj for every statistic: the columns after
    // crit, the same rows from a scan and from houki norm on its output
    // (which reads scores rounded to six decimals), and the default
    // untouched by --p-adjust's requirement.
    let d = dir("norm_method");
    let opts = [
        "--norm-center",
        "median",
        "--norm-scale",
        "mad",
        "--p-value",
        "two-sided",
        "--p-adjust",
        "bh",
    ];
    houki(
        &d,
        &[&["--ihs", "--bins", "20", "--out", "s"][..], &opts].concat(),
    );
    std::fs::copy(d.join("s.ihs.out"), d.join("c.ihs.out")).unwrap();
    let args = [
        &["norm", "--ihs", "--bins", "20"][..],
        &opts,
        &["--files", "c.ihs.out"],
    ];
    let (code, err) = run(&d, &args.concat());
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.contains("by median and MAD, two-sided p-values"),
        "{err}"
    );
    let scan = std::fs::read_to_string(d.join("s.ihs.out.20bins.norm")).unwrap();
    let again = std::fs::read_to_string(d.join("c.ihs.out.20bins.norm")).unwrap();
    let head = "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\tnorm_ihs\tcrit\tlogp\tlogp_adj\n";
    assert!(scan.starts_with(head) && again.starts_with(head));
    assert_eq!(scan.lines().count(), again.lines().count());
    assert!(scan.lines().count() > 1000);
    for (a, b) in scan.lines().zip(again.lines()).skip(1) {
        let (fa, fb): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(fa[..7], fb[..7], "{a} vs {b}");
        for c in 7..11 {
            let (x, y): (f64, f64) = (fa[c].parse().unwrap(), fb[c].parse().unwrap());
            // The rounding of the score moves z by up to about 1e-5 |z|,
            // and logp by a few times that far out.
            assert!(
                (x - y).abs() < 1e-4 * (1.0 + x.abs()),
                "column {c}: {a} vs {b}"
            );
        }
        // BH never lowers a p-value.
        let (lp, adj): (f64, f64) = (fa[9].parse().unwrap(), fa[10].parse().unwrap());
        assert!(adj <= lp + 1e-6 && adj >= 0.0, "{a}");
    }
    // Bonferroni, one tail, on a two-population statistic.
    let pops: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let refs: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), pops).unwrap();
    std::fs::write(d.join("b.txt"), refs).unwrap();
    let xp = [
        "--xpehh",
        "--pop",
        "a.txt",
        "--ref-pop",
        "b.txt",
        "--out",
        "x",
    ];
    let more = ["--p-value", "right", "--p-adjust", "bonferroni"];
    houki(&d, &[&xp[..], &more].concat());
    let norm = std::fs::read_to_string(d.join("x.xpehh.out.norm")).unwrap();
    let m = (norm.lines().count() - 1) as f64;
    for l in norm.lines().skip(1) {
        let f: Vec<f64> = l.split('\t').skip(9).map(|x| x.parse().unwrap()).collect();
        assert_eq!(f[1] as i8 as f64, f[1]);
        assert!((f[3] - (f[2] - m.log10()).max(0.0)).abs() < 2e-6, "{l}");
    }
    // --p-adjust needs --p-value; a bad name is refused.
    for args in [
        &["--ihs", "--p-adjust", "bh"][..],
        &["--ihs", "--norm-center", "mode"],
    ] {
        let (code, err) = run(&d, &[&[fixture().to_str().unwrap()][..], args].concat());
        assert_eq!(code, Some(2), "{args:?}: {err}");
    }
}

#[test]
fn ihh12_p_values_come_with_a_hint() {
    // Normal p-values of a skewed one-sided score: a hint on stderr and in
    // the log, from a scan and from houki norm, and none without --p-value.
    let d = dir("ihh12_p");
    let hint = "iHH12 scores are skewed and only the top tail is extreme, so normal \
                p-values are approximate";
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    let (code, err) = run(&d, &[vcf, "--ihh12", "--p-value", "right", "--out", "p"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(squash(&err).contains(hint), "{err}");
    let log = std::fs::read_to_string(d.join("p.log")).unwrap();
    assert!(squash(&log).contains(hint), "{log}");
    let (code, err) = run(&d, &[vcf, "--ihh12", "--out", "q"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("normal p-values"), "{err}");
    let (code, err) = run(
        &d,
        &[
            "norm",
            "--ihh12",
            "--p-value",
            "right",
            "--files",
            "q.ihh12.out",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(squash(&err).contains(hint), "{err}");
    // No hint for a two-sided statistic.
    let (code, err) = run(&d, &[vcf, "--ihs", "--p-value", "two-sided", "--out", "i"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("normal p-values"), "{err}");
}

#[test]
fn p_values_come_with_the_tails_when_they_are_heavy() {
    // With p-values, scores beyond 4 that are at least ten times as many as
    // a standard normal has, and at least 20: a hint on stderr and in the
    // log with the count, in the tail the p-value counts. None without
    // --p-value, with too few such loci, or with a smaller excess.
    let d = dir("tails");
    // `bulk` scores spread evenly with SD about 1, then `far` of ±8 in turn.
    let write = |name: &str, bulk: usize, far: usize| {
        let mut text = String::from("chr\tid\tpos\tp1\tp2\tines1\tines2\trsb\n");
        for i in 0..bulk + far {
            let x = if i < bulk {
                ((i * 7919 % bulk) as f64 / (bulk - 1) as f64 - 0.5) * 3.46
            } else if (i - bulk).is_multiple_of(2) {
                8.0
            } else {
                -8.0
            };
            text += &format!("1\t{i}\t{}\t0.5\t0.5\t1\t1\t{x:.6}\n", 1000 + i * 10);
        }
        std::fs::write(d.join(name), text).unwrap();
    };
    write("heavy.rsb.out", 10_000, 40);
    write("few.rsb.out", 10_000, 10);
    write("mild.rsb.out", 40_000, 20);
    let norm = |args: &[&str]| {
        let (code, err) = run(&d, &[&["norm", "--rsb", "--files"][..], args].concat());
        assert_eq!(code, Some(0), "{args:?}: {err}");
        squash(&err)
    };
    // 40 / 10,040 against 2 P(Z ≥ 4) = 6.33e-5 is 63 times.
    let err = norm(&["heavy.rsb.out", "--p-value", "two-sided"]);
    let hint = "40 of 10,040 Rsb loci have |z| ≥ 4, 63 times the share of a standard normal";
    assert!(err.contains(hint), "{err}");
    assert!(err.contains("logp assumes that normal"), "{err}");
    let log = std::fs::read_to_string(d.join("heavy.rsb.out.norm.log")).unwrap();
    assert!(squash(&log).contains(hint), "{log}");
    let err = norm(&[
        "heavy.rsb.out",
        "--p-value",
        "two-sided",
        "--p-adjust",
        "bh",
    ]);
    assert!(
        err.contains("logp and logp_adj assume that normal"),
        "{err}"
    );
    // One tail holds half of them, against half the share.
    let err = norm(&["heavy.rsb.out", "--p-value", "right"]);
    assert!(
        err.contains("20 of 10,040 Rsb loci have z ≥ 4, 63 times"),
        "{err}"
    );
    let err = norm(&["heavy.rsb.out", "--p-value", "left"]);
    assert!(
        err.contains("20 of 10,040 Rsb loci have z ≤ −4, 63 times"),
        "{err}"
    );
    for args in [
        &["heavy.rsb.out"][..],
        &["few.rsb.out", "--p-value", "two-sided"],
        &["mild.rsb.out", "--p-value", "two-sided"],
    ] {
        assert!(!norm(args).contains("standard normal"), "{args:?}");
    }
    // iHH12: the measured tail replaces the hint at its skew.
    let mut text = String::from("chr\tid\tpos\tfreq\tihh12\tihh12_left\tihh12_right\n");
    for i in 0..10_040 {
        let x = if i < 10_000 {
            1.0 + (i * 7919 % 10_000) as f64 / 9999.0
        } else {
            8.0
        };
        text += &format!("1\t{i}\t{}\t0.5\t{x:.6}\t0\t0\n", 1000 + i * 10);
    }
    std::fs::write(d.join("heavy.ihh12.out"), text).unwrap();
    let (code, err) = run(
        &d,
        &[
            "norm",
            "--ihh12",
            "--p-value",
            "right",
            "--files",
            "heavy.ihh12.out",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    let err = squash(&err);
    assert!(err.contains("40 of 10,040 iHH12 loci have z ≥ 4"), "{err}");
    assert!(!err.contains("scores are skewed"), "{err}");
}

#[test]
fn houki_norm_names_a_file_it_cannot_read() {
    let d = dir("norm_missing");
    let (code, err) = run(&d, &["norm", "--ihs", "--files", "nowhere.ihs.out"]);
    assert_eq!(code, Some(1), "{err}");
    assert!(err.contains("nowhere.ihs.out: "), "{err}");
}

#[test]
fn houki_norm_checks_its_files_before_it_writes() {
    // A file given twice would count every locus twice, and --log on an
    // input would replace it with the log: both are usage errors, and the
    // input is as it was.
    let d = dir("norm_inputs");
    houki(&d, &["--ihs", "--no-norm", "--out", "a", "--threads", "2"]);
    let before = std::fs::read(d.join("a.ihs.out")).unwrap();
    for (args, what) in [
        (
            vec!["--files", "a.ihs.out", "a.ihs.out"],
            "a.ihs.out is given twice",
        ),
        (
            vec!["--files", "a.ihs.out", "./a.ihs.out"],
            "a.ihs.out and ./a.ihs.out are the same file",
        ),
        (
            vec!["--files", "a.ihs.out", "--log", "a.ihs.out"],
            "the log a.ihs.out is the input a.ihs.out",
        ),
    ] {
        let mut all = vec!["norm", "--ihs"];
        all.extend(args);
        let (code, err) = run(&d, &all);
        assert_eq!(code, Some(2), "{all:?}: {err}");
        assert!(err.contains(what), "{all:?}: {err}");
        assert_eq!(std::fs::read(d.join("a.ihs.out")).unwrap(), before);
    }
    // The output and its .norm together, as a.ihs.out* gives them: refused,
    // and the .norm of the first run is untouched.
    let (code, err) = run(&d, &["norm", "--ihs", "--files", "a.ihs.out"]);
    assert_eq!(code, Some(0), "{err}");
    let norm = std::fs::read(d.join("a.ihs.out.100bins.norm")).unwrap();
    let both = ["a.ihs.out", "a.ihs.out.100bins.norm"];
    let (code, err) = run(&d, &[&["norm", "--ihs", "--files"][..], &both[..]].concat());
    assert_eq!(code, Some(1), "{err}");
    assert!(
        err.contains("a.ihs.out.100bins.norm, line 1: this file is already normalised"),
        "{err}"
    );
    assert_eq!(
        std::fs::read(d.join("a.ihs.out.100bins.norm")).unwrap(),
        norm
    );
}

#[test]
fn norm_files_and_options() {
    // Normalised by default; --bins or --bin-width name the file; --no-norm
    // writes none.
    let d = dir("norm");
    houki(&d, &["--ihs", "--out", "p", "--bins", "10"]);
    houki(&d, &["--ihs", "--out", "g", "--gzip"]);
    houki(&d, &["--ihs", "--out", "w", "--bin-width", "0.025"]);
    houki(&d, &["--ihs", "--out", "n", "--no-norm"]);
    let f = files(&d);
    for want in [
        "p.ihs.out.10bins.norm",
        "g.ihs.out.100bins.norm.gz",
        "w.ihs.out.40bins.norm",
    ] {
        assert!(f.iter().any(|x| x == want), "{want} in {f:?}");
    }
    assert!(
        !f.iter().any(|x| x.starts_with("n.") && x.contains("norm")),
        "{f:?}"
    );
    let text = std::fs::read_to_string(d.join("p.ihs.out.10bins.norm")).unwrap();
    assert!(text.starts_with("chr\tid\tpos\tfreq\tihh1\tihh0\tihs\tnorm_ihs\tcrit\n"));
    let log = std::fs::read_to_string(d.join("p.log")).unwrap();
    assert!(
        log.contains("normalisation bins:\nbin\tnum\tmean\tvariance\n"),
        "{log}"
    );
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    for bad in [
        &["--crit-percent", "1.5"][..],
        &["--bins", "0"],
        &["--bin-width", "0"],
        &["--bins", "10", "--bin-width", "0.1"],
    ] {
        let (code, _) = run(&d, &[&["--ihs", vcf][..], bad].concat());
        assert_eq!(code, Some(2), "{bad:?}");
    }
}

#[test]
fn the_sign_convention_is_stated() {
    let d = dir("sign");
    for extra in [&[][..], &["--no-norm"]] {
        let vcf = fixture();
        let (code, err) = run(&d, &[&["--ihs", vcf.to_str().unwrap()][..], extra].concat());
        assert_eq!(code, Some(0), "{err}");
        assert!(
            err.contains("Sign: iHS above 0 means the derived allele (1)"),
            "{err}"
        );
    }
    let log = std::fs::read_to_string(d.join("houki.log")).unwrap();
    let words = log.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(words.contains("rehh and Voight et al. (2006) use the opposite sign"));
}

#[test]
fn notes_that_differ_name_their_statistics() {
    // A note under Results says a value once where every statistic shares it,
    // and else each value with the statistics that have it.
    let d = dir("notes");
    let vcf = fixture();
    let said = |args: &[&str]| {
        let (code, err) = run(&d, &[&[vcf.to_str().unwrap()][..], args].concat());
        assert_eq!(code, Some(0), "{args:?}: {err}");
        squash(&err)
    };
    let same = said(&["--ihs", "--nsl"]);
    assert!(
        same.contains("normalised: 100 frequency bins. Loci in bins of fewer than 20 are left out")
            && same.contains("extreme: |z| ≥ 2 (--crit-val 2) top 1%"),
        "{same}"
    );
    let two = said(&["--ihs", "--nsl", "--ihh12"]);
    for want in [
        "normalised: 100 frequency bins for iHS and nSL, and one genome-wide bin for iHH12. \
         Loci in bins of fewer than 20 are left out",
        "extreme: |z| ≥ 2 (--crit-val 2) for iHS and nSL, and z ≥ 2 (--crit-val 2) for iHH12",
    ] {
        assert!(two.contains(want), "no {want:?} in {two}");
    }
    // The method is the run's, so it is said once, after the bins.
    let by = said(&["--ihs", "--ihh12", "--norm-center", "median"]);
    assert!(
        by.contains("for iHS, and one genome-wide bin for iHH12, by median and SD. Loci in"),
        "{by}"
    );
    // Each statistic's own quantiles: three values.
    let three = said(&["--ihs", "--nsl", "--ihh12", "--crit-percent", "0.1"]);
    assert!(
        three.contains("(--crit-percent 0.1) for iHS, z ≤ ")
            && three.contains("(--crit-percent 0.1) for nSL, and z ≥ ")
            && three.contains("(--crit-percent 0.1) for iHH12"),
        "{three}"
    );
}

#[test]
fn spread_of_scales_comes_with_a_hint() {
    // One genome-wide scale that fits one chromosome badly: a hint naming
    // --norm-by chrom and --norm-groups, on stderr and in the log; none once
    // chromosomes are normalised apart, and none with fewer than three
    // chromosomes of 1,000 loci.
    let d = dir("spread");
    let write = |name: &str, scales: &[(&str, f64)]| {
        let mut text = String::from("chr\tid\tpos\tp1\tp2\tines1\tines2\trsb\n");
        for (c, scale) in scales {
            for i in 0..1200 {
                // A spread of values with mean about 0 and SD about 1.
                let x = ((i * 7919 % 1200) as f64 / 1199.0 - 0.5) * 3.46 * scale;
                text += &format!("{c}\t{i}\t{}\t0.5\t0.5\t1\t1\t{x:.6}\n", 1000 + i * 10);
            }
        }
        std::fs::write(d.join(name), text).unwrap();
    };
    write("uneven.rsb.out", &[("1", 1.0), ("2", 1.0), ("3", 2.0)]);
    write("even.rsb.out", &[("1", 1.0), ("2", 1.0), ("3", 1.0)]);
    write("two.rsb.out", &[("1", 1.0), ("3", 2.0)]);
    let hint = "The SD of normalised Rsb scores differs between chromosomes";
    let norm = |args: &[&str]| {
        let (code, err) = run(&d, &[&["norm", "--rsb", "--files"][..], args].concat());
        assert_eq!(code, Some(0), "{args:?}: {err}");
        squash(&err)
    };
    let err = norm(&["uneven.rsb.out"]);
    assert!(
        err.contains(hint) && err.contains("--norm-by chrom or --norm-groups"),
        "{err}"
    );
    assert!(err.contains("over 3 chromosomes"), "{err}");
    let log = std::fs::read_to_string(d.join("uneven.rsb.out.norm.log")).unwrap();
    assert!(squash(&log).contains(hint), "{log}");
    for args in [
        &["uneven.rsb.out", "--norm-by", "chrom"][..],
        &["even.rsb.out"],
        &["two.rsb.out"],
    ] {
        assert!(!norm(args).contains(hint), "{args:?}");
    }
}

#[test]
fn norm_by_chromosome_and_by_groups() {
    // --norm-by chrom: each chromosome normalised as a run on it alone, bit
    // for bit, in a scan and in houki norm; --p-adjust still counts every
    // locus. One group for all = the default; an unlisted chromosome is its
    // own group, with a warning; a bad groups file is refused by name.
    let d = dir("normby");
    let vcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/twochrom.vcf");
    let vcf = vcf.to_str().unwrap();
    let common = ["--ihs", vcf, "--max-extend", "200000", "--bins", "5"];
    let ok = |args: &[&str]| {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(0), "{args:?}: {err}");
        err
    };
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let body = |f: &str| read(f).split_once('\n').unwrap().1.to_string();
    let p = ["--p-value", "two-sided", "--p-adjust", "bonferroni"];
    for (chrom, out) in [("chrA", "a"), ("chrB", "b")] {
        ok(&[&common[..], &["--chrom", chrom, "--out", out]].concat());
    }
    let err = ok(&[&common[..], &["--norm-by", "chrom", "--out", "c"], &p].concat());
    assert!(
        squash(&err).contains("5 frequency bins per chromosome (2 groups)"),
        "{err}"
    );
    let log = read("c.log");
    assert!(
        log.contains("chr\tbin\tnum") && log.contains("\nchrB\t0.2\t"),
        "{log}"
    );
    let alone = body("a.ihs.out.5bins.norm") + &body("b.ihs.out.5bins.norm");
    let by_chrom = body("c.ihs.out.5bins.norm");
    assert!(alone.lines().count() > 200);
    assert_eq!(alone.lines().count(), by_chrom.lines().count());
    let m = (by_chrom.lines().count() as f64).log10();
    for (a, c) in alone.lines().zip(by_chrom.lines()) {
        let c: Vec<&str> = c.split('\t').collect();
        assert_eq!(a, c[..9].join("\t"));
        let (lp, adj): (f64, f64) = (c[9].parse().unwrap(), c[10].parse().unwrap());
        assert!((adj - (lp - m).max(0.0)).abs() < 2e-6, "{c:?}");
    }
    // houki norm per chromosome on the unnormalised output: the same rows
    // and crit, the scores to the six decimals the file holds.
    ok(&[&common[..], &["--no-norm", "--out", "w"]].concat());
    let err = ok(&[
        "norm",
        "--ihs",
        "--bins",
        "5",
        "--norm-by",
        "chrom",
        "--files",
        "w.ihs.out",
    ]);
    assert!(squash(&err).contains("per chromosome (2 groups)"), "{err}");
    let again = body("w.ihs.out.5bins.norm");
    assert_eq!(again.lines().count(), by_chrom.lines().count());
    for (a, c) in again.lines().zip(by_chrom.lines()) {
        let (a, c): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), c.split('\t').collect());
        assert_eq!((&a[..7], a[8]), (&c[..7], c[8]));
        let (x, y): (f64, f64) = (a[7].parse().unwrap(), c[7].parse().unwrap());
        assert!((x - y).abs() <= 1e-5, "{a:?} vs {c:?}");
    }
    // One group holding both chromosomes: the default, bit for bit.
    std::fs::write(
        d.join("one.txt"),
        "# chromosome group\nchrA all\nchrB\tall\n",
    )
    .unwrap();
    ok(&[&common[..], &["--out", "g"]].concat());
    let err = ok(&[&common[..], &["--norm-groups", "one.txt", "--out", "h"]].concat());
    assert!(
        squash(&err).contains("in the groups of one.txt (1 group)"),
        "{err}"
    );
    assert_eq!(body("g.ihs.out.5bins.norm"), body("h.ihs.out.5bins.norm"));
    // chrB unlisted: a group of its own, so the same as per chromosome.
    std::fs::write(d.join("a_only.txt"), "chrA macro\n").unwrap();
    let err = ok(&[&common[..], &["--norm-groups", "a_only.txt", "--out", "u"]].concat());
    assert!(
        squash(&err).contains("! 1 chromosome is not in a_only.txt (first: chrB), so its iHS scores were normalised as group (unlisted)."),
        "{err}"
    );
    assert_eq!(
        body("u.ihs.out.5bins.norm"),
        alone
            .lines()
            .map(|l| l.to_string() + "\n")
            .collect::<String>()
    );
    // Bad groups files, named; --norm-groups with --norm-by is refused.
    std::fs::write(d.join("three.txt"), "chrA a\nchrB b c\n").unwrap();
    std::fs::write(d.join("twice.txt"), "chrA a\nchrA b\n").unwrap();
    std::fs::write(d.join("bare.txt"), "chrA\n").unwrap();
    std::fs::write(d.join("empty.txt"), "# nothing\n").unwrap();
    for (file, want) in [
        ("three.txt", "three.txt, line 2: 3 columns"),
        ("bare.txt", "bare.txt, line 1: 1 column instead of two"),
        (
            "twice.txt",
            "twice.txt, line 2: chrA is in group a and in b",
        ),
        ("empty.txt", "empty.txt: no chromosome listed"),
        ("nowhere.txt", "nowhere.txt: "),
    ] {
        let (code, err) = run(&d, &[&common[..], &["--norm-groups", file]].concat());
        assert_eq!(code, Some(2), "{file}: {err}");
        assert!(err.contains(want), "{file}: {err}");
        let (code, err) = run(
            &d,
            &[
                "norm",
                "--ihs",
                "--norm-groups",
                file,
                "--files",
                "w.ihs.out",
            ],
        );
        assert_eq!(code, Some(2), "{file}: {err}");
        assert!(err.contains(want), "{file}: {err}");
    }
    let (code, err) = run(
        &d,
        &[
            &common[..],
            &["--norm-groups", "one.txt", "--norm-by", "chrom"],
        ]
        .concat(),
    );
    assert_eq!(code, Some(2), "{err}");
}

#[test]
fn equal_count_bins_in_a_scan_and_in_houki_norm() {
    // --bin-mode count: the file keeps its name; the bins hold about as
    // many loci each; houki norm on the output gives the same rows and
    // crit, also per chromosome. --bin-width cannot be combined with it.
    let d = dir("bincount");
    let vcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/twochrom.vcf");
    let vcf = vcf.to_str().unwrap();
    let common = ["--ihs", vcf, "--max-extend", "200000", "--bins", "5"];
    let ok = |args: &[&str]| {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(0), "{args:?}: {err}");
        err
    };
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    // The loci per bin, from the log's bins table.
    let counts = |log: &str, col: usize| -> Vec<usize> {
        let table = read(log)
            .split("normalisation bins:\n")
            .nth(1)
            .unwrap()
            .to_string();
        table
            .lines()
            .skip(1)
            .take_while(|l| !l.is_empty())
            .map(|l| l.split('\t').nth(col).unwrap().parse().unwrap())
            .collect()
    };
    let spread = |n: &[usize]| n.iter().max().unwrap() - n.iter().min().unwrap();
    ok(&[&common[..], &["--out", "w"]].concat());
    let width = counts("w.log", 1);
    for (out, by) in [("q", "genome"), ("c", "chrom")] {
        let opts = ["--bin-mode", "count", "--norm-by", by];
        let err = ok(&[&common[..], &opts, &["--out", out]].concat());
        assert!(
            squash(&err).contains("5 equal-count frequency bins"),
            "{err}"
        );
        if by == "genome" {
            // More even than equal width, though freqs are a few values.
            let n = counts("q.log", 1);
            assert_eq!(n.iter().sum::<usize>(), width.iter().sum::<usize>());
            assert!(spread(&n) * 4 < spread(&width), "{n:?} vs {width:?}");
        }
        ok(&[&common[..], &["--no-norm", "--out", &format!("{out}w")]].concat());
        let file = format!("{out}w.ihs.out");
        ok(&[
            &["norm", "--ihs", "--bins", "5"][..],
            &opts,
            &["--files", &file],
        ]
        .concat());
        let scan = read(&format!("{out}.ihs.out.5bins.norm"));
        let again = read(&format!("{file}.5bins.norm"));
        assert_eq!(scan.lines().count(), again.lines().count());
        assert!(scan.lines().count() > 300);
        for (a, b) in scan.lines().zip(again.lines()).skip(1) {
            let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
            assert_eq!((&a[..7], a[8]), (&b[..7], b[8]));
            let (x, y): (f64, f64) = (a[7].parse().unwrap(), b[7].parse().unwrap());
            assert!((x - y).abs() <= 1e-5, "{a:?} vs {b:?}");
        }
    }
    let (code, err) = run(
        &d,
        &[&common[..], &["--bin-mode", "count", "--bin-width", "0.1"]].concat(),
    );
    assert_eq!(code, Some(2), "{err}");
}

#[test]
fn split_runs_normalised_together_match_one_run() {
    // Runs split by chromosome, then houki norm over all of them, give the
    // rows and crit of one run over everything; norm_ihs differs only by the
    // six decimals the files hold.
    let d = dir("splitnorm");
    let vcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/twochrom.vcf");
    let vcf = vcf.to_str().unwrap();
    let common = ["--ihs", vcf, "--max-extend", "200000", "--bins", "5"];
    for (chrom, out) in [("chrA", "a"), ("chrB", "b")] {
        let args = ["--chrom", chrom, "--no-norm", "--out", out];
        let (code, err) = run(&d, &[&common[..], &args].concat());
        assert_eq!(code, Some(0), "{err}");
    }
    let (code, err) = run(&d, &[&common[..], &["--out", "whole"]].concat());
    assert_eq!(code, Some(0), "{err}");
    let (code, err) = run(
        &d,
        &[
            "norm",
            "--ihs",
            "--files",
            "a.ihs.out",
            "b.ihs.out",
            "--bins",
            "5",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(squash(&err).contains("files 2 iHS outputs"), "{err}");
    assert!(d.join("a.ihs.out.5bins.norm.log").exists());
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let b = read("b.ihs.out.5bins.norm");
    let joint = read("a.ihs.out.5bins.norm") + b.split_once('\n').unwrap().1;
    let whole = read("whole.ihs.out.5bins.norm");
    assert_eq!(joint.lines().count(), whole.lines().count());
    assert!(whole.lines().count() > 300);
    for (a, b) in joint.lines().zip(whole.lines()).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!((&a[..7], a[8]), (&b[..7], b[8]));
        let (x, y): (f64, f64) = (a[7].parse().unwrap(), b[7].parse().unwrap());
        assert!((x - y).abs() <= 1e-5, "{a:?} vs {b:?}");
    }
    // The statistic is named, as in selscan norm.
    let (code, _) = run(&d, &["norm", "--files", "a.ihs.out"]);
    assert_eq!(code, Some(2));
}

#[test]
fn windows_by_default_and_their_options() {
    let d = dir("windows");
    houki(&d, &["--ihs", "--out", "w"]);
    houki(
        &d,
        &[
            "--ihs",
            "--out",
            "s",
            "--win-step",
            "50000",
            "--layout",
            "plain",
        ],
    );
    houki(&d, &["--ihs", "--out", "c", "--win-crit", "1"]);
    houki(&d, &["--ihs", "--out", "n", "--no-windows"]);
    let f = files(&d);
    for want in [
        "w.ihs.out.100bins.norm.100kb.windows",
        "s.ihs.out.100bins.norm.100kb.50kbstep.windows",
        "c.ihs.out.100bins.norm.100kb.windows",
    ] {
        assert!(f.iter().any(|x| x == want), "{want} in {f:?}");
    }
    assert!(
        !f.iter()
            .any(|x| x.starts_with("n.") && x.ends_with("windows")),
        "{f:?}"
    );
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let detail = read("w.ihs.out.100bins.norm.100kb.windows");
    let header: Vec<&str> = detail.lines().next().unwrap().split('\t').collect();
    assert_eq!(header.len(), 18);
    assert_eq!(
        header[..7],
        [
            "chr",
            "start",
            "end",
            "n_snps",
            "frac_extreme",
            "perc",
            "score"
        ]
    );
    let plain = read("s.ihs.out.100bins.norm.100kb.50kbstep.windows");
    assert_eq!(plain.lines().next().unwrap().split('\t').count(), 7);
    // 100 kb windows every 50 kb over 2 Mb: about twice as many.
    let (n_tiled, n_sliding) = (detail.lines().count(), plain.lines().count());
    assert!(
        n_sliding >= 2 * n_tiled - 3,
        "{n_tiled} tiled, {n_sliding} sliding"
    );
    // A lower --win-crit marks more loci in the same windows.
    let extreme = |text: &str| -> usize {
        text.lines()
            .skip(1)
            .map(|l| l.split('\t').nth(7).unwrap().parse::<usize>().unwrap())
            .sum()
    };
    assert!(extreme(&read("c.ihs.out.100bins.norm.100kb.windows")) > extreme(&detail));
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    for bad in [
        &["--win-step", "200000"][..],
        &["--winsize", "0"],
        &["--qbins", "0"],
        &["--win-crit", "0"],
    ] {
        let (code, _) = run(&d, &[&["--ihs", vcf][..], bad].concat());
        assert_eq!(code, Some(2), "{bad:?}");
    }
}

/// A selscan-style map for `vcf`: one line per row, cM = `scale` x Mb, or
/// only every `every`th row.
fn map_for(vcf: &Path, scale: f64, every: usize) -> String {
    let text = std::fs::read_to_string(vcf).unwrap();
    let mut map = String::new();
    for (i, line) in text.lines().filter(|l| !l.starts_with('#')).enumerate() {
        if i % every == 0 {
            let f: Vec<&str> = line.split('\t').collect();
            let bp: u64 = f[1].parse().unwrap();
            map += &format!("{}\t{}\t{}\t{bp}\n", f[0], f[2], scale * bp as f64 / 1e6);
        }
    }
    map
}

/// A team of threads against one thread, from the command line, with a map
/// and without: every pass that joins statistics, and each of them alone.
/// With a map a team once left the integrals of the statistic counted in
/// sites unsummed where it shared its pass with one read on the map.
#[test]
fn a_team_writes_what_one_thread_writes_with_a_map_too() {
    let d = dir("team_and_map");
    let a: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let b: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), a).unwrap();
    std::fs::write(d.join("b.txt"), b).unwrap();
    std::fs::write(d.join("m.map"), map_for(&fixture(), 2.0, 3)).unwrap();
    let pops = ["--pop", "a.txt", "--ref-pop", "b.txt"];
    let passes: [(&str, Vec<&str>, &[&str]); 5] = [
        (
            "one",
            vec!["--ihs", "--nsl", "--ihh12"],
            &["ihs", "nsl", "ihh12"],
        ),
        (
            "unphased",
            vec!["--ihs", "--nsl", "--unphased"],
            &["ihs", "nsl"],
        ),
        (
            "two",
            [&["--xpehh", "--xpnsl", "--rsb"][..], &pops].concat(),
            &["xpehh", "xpnsl", "rsb"],
        ),
        (
            "rsb",
            [&["--xpnsl", "--rsb"][..], &pops].concat(),
            &["xpnsl", "rsb"],
        ),
        (
            "two_unphased",
            [&["--xpehh", "--xpnsl", "--rsb", "--unphased"][..], &pops].concat(),
            &["xpehh", "xpnsl", "rsb"],
        ),
    ];
    for map in [&[][..], &["--map", "m.map"][..]] {
        for (name, stats, outs) in &passes {
            for team in ["1", "2", "3"] {
                let out = format!("{name}_{}_{team}", map.len());
                let run = ["--no-norm", "--threads", "3", "--team", team, "--out", &out];
                houki(&d, &[&stats[..], map, &run].concat());
            }
            for team in ["2", "3"] {
                for stat in *outs {
                    let read = |t: &str| {
                        std::fs::read(d.join(format!("{name}_{}_{t}.{stat}.out", map.len())))
                            .unwrap()
                    };
                    assert!(
                        read(team) == read("1"),
                        "{name}, {stat}, team {team}, map {}",
                        !map.is_empty()
                    );
                }
            }
        }
    }
}

#[test]
fn a_genetic_map_scales_the_integral_only() {
    // A map at exactly 2 cM per Mb, gap scaling off: the same loci, the same
    // stops (physical), every iHH twice its physical value.
    let d = dir("map");
    let vcf = fixture();
    std::fs::write(d.join("x2.map"), map_for(&vcf, 2.0, 1)).unwrap();
    let common = [
        "--ihs",
        vcf.to_str().unwrap(),
        "--no-norm",
        "--gap-scale",
        "0",
    ];
    let (code, err) = run(&d, &[&common[..], &["--out", "plain"]].concat());
    assert_eq!(code, Some(0), "{err}");
    let (code, err) = run(
        &d,
        &[&common[..], &["--out", "mapped", "--map", "x2.map"]].concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.contains("at a map position, 0 between positions and 0 beyond the map's ends"),
        "{err}"
    );
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let (plain, mapped) = (read("plain.ihs.out"), read("mapped.ihs.out"));
    assert_eq!(plain.lines().count(), mapped.lines().count());
    for (a, b) in plain.lines().zip(mapped.lines()).skip(1) {
        let (a, b): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(a[..4], b[..4]);
        for k in [4, 5, 7, 8, 9, 10] {
            let (x, y): (f64, f64) = (a[k].parse().unwrap(), b[k].parse().unwrap());
            assert!((2.0 * x - y).abs() <= 2e-6, "column {k}: {x} vs {y}");
        }
    }
    // A sparse map: sites between its positions are placed linearly; a map
    // of another chromosome is an error.
    std::fs::write(d.join("sparse.map"), map_for(&vcf, 2.0, 50)).unwrap();
    let (code, err) = run(
        &d,
        &[&common[..], &["--out", "sparse", "--map", "sparse.map"]].concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains(" 0 between"), "{err}");
    std::fs::write(d.join("other.map"), "2\t.\t0\t100\n2\t.\t1\t200\n").unwrap();
    let (code, err) = run(
        &d,
        &[&common[..], &["--out", "other", "--map", "other.map"]].concat(),
    );
    assert_eq!(code, Some(1), "{err}");
    assert!(err.contains("no positions on chromosome 1"), "{err}");
    let log = read("mapped.log");
    assert!(
        log.contains("genetic map placement, per chromosome:"),
        "{log}"
    );
}

#[test]
fn a_genetic_map_scales_rsb_s_integrals_only() {
    // As for iHS, and Rsb, a ratio of two integrals, stays. Phased and
    // unphased.
    let d = dir("map_rsb");
    let vcf = fixture();
    std::fs::write(d.join("x2.map"), map_for(&vcf, 2.0, 1)).unwrap();
    let pops = xp_lists(&d);
    let common = [
        &[
            vcf.to_str().unwrap(),
            "--rsb",
            "--no-norm",
            "--gap-scale",
            "0",
        ][..],
        &pops,
    ]
    .concat();
    for phase in [&[][..], &["--unphased"]] {
        for (out, map) in [("plain", &[][..]), ("mapped", &["--map", "x2.map"])] {
            let args = [&common[..], phase, map, &["--out", out]].concat();
            let (code, err) = run(&d, &args);
            assert_eq!(code, Some(0), "{args:?}: {err}");
        }
        let (head, plain) = table(&d.join("plain.rsb.out"));
        let (mapped_head, mapped) = table(&d.join("mapped.rsb.out"));
        assert_eq!(head, mapped_head);
        let column = |name: &str| head.iter().position(|h| h == name).unwrap();
        let (ines, rsb) = ([column("ines1"), column("ines2")], column("rsb"));
        assert!(plain.len() > 100, "{phase:?}: {}", plain.len());
        assert_eq!(plain.len(), mapped.len(), "{phase:?}");
        for (a, b) in plain.iter().zip(&mapped) {
            // chr, id, pos, p1, p2.
            assert_eq!(a[..5], b[..5], "{phase:?}");
            let value = |row: &[String], k: usize| row[k].parse::<f64>().unwrap();
            for k in ines {
                let (x, y) = (value(a, k), value(b, k));
                assert!((2.0 * x - y).abs() <= 2e-6, "{phase:?} {a:?}: {x} vs {y}");
            }
            let (x, y) = (value(a, rsb), value(b, rsb));
            assert!((x - y).abs() <= 2e-6, "{phase:?} {a:?}: {x} vs {y}");
        }
    }
}

/// A map of 10 kb bins over 0-2 Mb at 1 cM per Mb, flat between `flat` (in
/// bins), so that those intervals hold no genetic distance at all.
fn flat_map(flat: std::ops::Range<u64>) -> String {
    let (mut map, mut cm) = (String::new(), 0.0);
    for i in 0..=200u64 {
        map += &format!("1\t.\t{cm:.6}\t{}\n", i * 10_000);
        cm += if flat.contains(&i) { 0.0 } else { 0.01 };
    }
    map
}

#[test]
fn the_map_floor_raises_intervals_without_genetic_distance() {
    let d = dir("mapfloor");
    let vcf = fixture();
    let v = vcf.to_str().unwrap();
    std::fs::write(d.join("flat.map"), flat_map(20..40)).unwrap();
    let common = ["--ihs", v, "--no-norm", "--map", "flat.map"];
    // Without the floor the map's rates are not judged: every curve here
    // reaches past the flat bins, so no locus is lost and nothing is said.
    let (code, err) = run(&d, &[&common[..], &["--out", "plain"]].concat());
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("--map-floor"), "{err}");
    // With it: an Input row for what was raised.
    let (code, err) = run(
        &d,
        &[&common[..], &["--out", "floored", "--map-floor", "0.05"]].concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    let said = squash(&err);
    assert!(
        said.contains("raised 20 of 200 intervals, holding 312 sites, to 0.05 of the"),
        "{said}"
    );
    assert!(
        said.contains("chromosome's mean rate (--map-floor)"),
        "{said}"
    );
    let log = std::fs::read_to_string(d.join("floored.log")).unwrap();
    assert!(
        log.contains("chrom\texact\tinterpolated\textrapolated\tintervals\traised"),
        "{log}"
    );
    assert!(log.contains("distance genetic, map-floor 0.05\n"), "{log}");
    // The floor changes the scores, and nothing else does.
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let (plain, floored) = (read("plain.ihs.out"), read("floored.ihs.out"));
    assert_eq!(plain.lines().count(), floored.lines().count());
    assert_ne!(plain, floored);
    // A map that is flat nearly everywhere: curves that end inside the flat
    // part have an iHH of 0 and are not written. The hint says how many and
    // names the option, and with the floor every locus is written again.
    std::fs::write(d.join("dead.map"), flat_map(0..190)).unwrap();
    let dead = ["--ihs", v, "--no-norm", "--map", "dead.map"];
    let (code, err) = run(&d, &[&dead[..], &["--out", "dead"]].concat());
    assert_eq!(code, Some(0), "{err}");
    let said = squash(&err);
    assert!(
        said.contains("iHS loci were not written because an iHH came out 0 on the map."),
        "{said}"
    );
    let (code, err) = run(
        &d,
        &[&dead[..], &["--out", "alive", "--map-floor", "0.05"]].concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("because an iHH came out 0"), "{err}");
    assert!(read("dead.ihs.out").lines().count() < plain.lines().count());
    assert_eq!(read("alive.ihs.out").lines().count(), plain.lines().count());
    // --map-floor needs a map, and a share of the mean rate in (0, 1).
    for bad in [
        &["--ihs", v, "--map-floor", "0.05"][..],
        &["--ihs", v, "--map", "flat.map", "--map-floor", "0"],
        &["--ihs", v, "--map", "flat.map", "--map-floor", "1"],
        &["--ihs", v, "--map", "flat.map", "--map-floor", "-0.1"],
        &["--ihs", v, "--map", "flat.map", "--map-floor", "x"],
    ] {
        let (code, err) = run(&d, bad);
        assert_eq!(code, Some(2), "{bad:?}: {err}");
    }
}

#[test]
fn trace_chunks_lists_every_chunk_and_changes_no_output() {
    // A development option (hidden from --help): one row per direction of
    // each chunk, the chunks' cores covering every scored locus once, and the same output
    // as a run without it.
    let d = dir("chunks");
    let common = [
        "--ihs",
        "--no-norm",
        "--max-extend",
        "200000",
        "--threads",
        "4",
    ];
    houki(&d, &[&common[..], &["--out", "plain"]].concat());
    houki(
        &d,
        &[&common[..], &["--out", "traced", "--trace-chunks", "t.tsv"]].concat(),
    );
    let plain = std::fs::read(d.join("plain.ihs.out")).unwrap();
    assert_eq!(plain, std::fs::read(d.join("traced.ihs.out")).unwrap());

    let table = std::fs::read_to_string(d.join("t.tsv")).unwrap();
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name).unwrap();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert!(rows.len() > 1, "four threads should chunk the fixture");
    let num = |r: &Vec<&str>, name: &str| r[col(name)].parse::<f64>().unwrap();
    let mut ranges: Vec<(u64, u64)> = Vec::new();
    let mut lefts: Vec<(u64, u64)> = Vec::new();
    for r in &rows {
        assert!(num(r, "start") <= num(r, "end"));
        assert!(num(r, "thread") < 4.0);
        assert!(num(r, "sites") >= num(r, "cores"));
        let range = (num(r, "rs") as u64, num(r, "re") as u64);
        match r[col("side")] {
            "right" => ranges.push(range),
            "left" => lefts.push(range),
            other => panic!("side {other}"),
        }
    }
    ranges.sort();
    lefts.sort();
    assert_eq!(ranges, lefts, "every chunk has both directions");
    assert!(
        ranges.windows(2).all(|w| w[0].1 == w[1].0),
        "chunks tile the panel"
    );
    // Without a statistic houki prints its full help on stderr.
    let (code, help) = run(&d, &[fixture().to_str().unwrap()]);
    assert_eq!(code, Some(2));
    assert!(help.contains("--threads"), "not the full help: {help}");
    assert!(
        !help.contains("trace-chunks"),
        "a development option in the help"
    );
}

#[test]
fn xpehh_normalises_genome_wide() {
    // A run writes <file>.norm and its windows (one bin: no bin count in the
    // name), and houki norm --xpehh takes no frequency bins, as selscan.
    let d = dir("xpehh_norm");
    let a: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let b: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), a).unwrap();
    std::fs::write(d.join("b.txt"), b).unwrap();
    houki(
        &d,
        &[
            "--xpehh",
            "--pop",
            "a.txt",
            "--ref-pop",
            "b.txt",
            "--out",
            "x",
        ],
    );
    assert_eq!(
        files(&d),
        [
            "a.txt",
            "b.txt",
            "x.log",
            "x.settings.json",
            "x.xpehh.out",
            "x.xpehh.out.norm",
            "x.xpehh.out.norm.100kb.windows"
        ]
    );
    let norm = std::fs::read_to_string(d.join("x.xpehh.out.norm")).unwrap();
    assert!(norm.starts_with("chr\tid\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh\tnorm_xpehh\tcrit\n"));
    let crit: std::collections::BTreeSet<&str> = norm
        .lines()
        .skip(1)
        .map(|l| l.rsplit('\t').next().unwrap())
        .collect();
    assert!(
        crit.iter().all(|c| ["-1", "0", "1"].contains(c)),
        "{crit:?}"
    );
    let windows = std::fs::read_to_string(d.join("x.xpehh.out.norm.100kb.windows")).unwrap();
    assert!(windows.starts_with("chr\tstart\tend\tn_snps\tfrac_top\tfrac_bottom\tperc_top"));
    for bins in [&["--bins", "20"][..], &["--bin-width", "0.1"]] {
        let args = [&["norm", "--xpehh"][..], bins, &["--files", "x.xpehh.out"]].concat();
        let (code, err) = run(&d, &args);
        assert_eq!(code, Some(2), "{args:?}: {err}");
    }
    let (code, err) = run(&d, &["norm", "--xpehh", "--files", "x.xpehh.out"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("normalised: one genome-wide bin"), "{err}");
}

#[test]
fn xpehh_and_xpnsl_in_one_run_match_separate_runs() {
    // One read, one pass for both (as iHS and nSL), each as on its own.
    let d = dir("xpehh_xpnsl");
    let a: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let b: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), a).unwrap();
    std::fs::write(d.join("b.txt"), b).unwrap();
    let pops = ["--pop", "a.txt", "--ref-pop", "b.txt"];
    for threads in ["1", "4"] {
        let t = ["--threads", threads];
        houki(
            &d,
            &[&["--xpehh", "--xpnsl", "--out", "both"][..], &pops, &t].concat(),
        );
        houki(
            &d,
            &[
                &["--xpehh", "--xpnsl", "--separate-passes", "--out", "apart"][..],
                &pops,
                &t,
            ]
            .concat(),
        );
        houki(&d, &[&["--xpehh", "--out", "e"][..], &pops, &t].concat());
        houki(&d, &[&["--xpnsl", "--out", "n"][..], &pops, &t].concat());
        let read = |f: &str| std::fs::read(d.join(f)).unwrap();
        for (one, alone) in [
            ("both.xpehh.out", "e.xpehh.out"),
            ("both.xpnsl.out", "n.xpnsl.out"),
            ("apart.xpnsl.out", "n.xpnsl.out"),
            ("both.xpnsl.out.norm", "n.xpnsl.out.norm"),
        ] {
            assert!(read(one) == read(alone), "{one}, {threads} threads");
        }
    }
    let xpnsl = std::fs::read_to_string(d.join("n.xpnsl.out")).unwrap();
    assert!(xpnsl.starts_with("chr\tid\tpos\tgpos\tp1\tsL1\tp2\tsL2\txpnsl\tsL1_left"));
    let norm = std::fs::read_to_string(d.join("n.xpnsl.out.norm")).unwrap();
    assert!(norm.starts_with("chr\tid\tpos\tgpos\tp1\tsL1\tp2\tsL2\txpnsl\tnorm_xpnsl\tcrit\n"));
    assert!(d.join("n.xpnsl.out.norm.100kb.windows").exists());
    // --max-extend-nsl and --max-gap belong to XP-nSL too.
    let args = [
        &[
            "--xpnsl",
            "--max-extend-nsl",
            "50",
            "--max-gap",
            "100000",
            "--out",
            "o",
        ][..],
        &pops,
    ]
    .concat();
    houki(&d, &args);
    let vcf = fixture();
    let args = [
        &[vcf.to_str().unwrap(), "--xpehh", "--xpnsl", "--out", "s"][..],
        &pops,
    ]
    .concat();
    let (code, err) = run(&d, &args);
    assert_eq!(code, Some(0));
    assert!(
        err.contains("XP-EHH and XP-nSL above 0 mean longer haplotypes in --pop"),
        "{err}"
    );
    let (code, err) = run(&d, &["norm", "--xpnsl", "--files", "n.xpnsl.out"]);
    assert_eq!(code, Some(0), "{err}");
}

#[test]
fn rsb_runs_beside_xp_as_alone_on_the_xp_sites() {
    // Rsb reads the sites of XP-EHH and XP-nSL (one read) and joins their
    // pass, with either or both, unless --separate-passes: the same rows
    // in every case as alone, at any thread count. rsb is ln(ines1 / ines2) and
    // each INES the sum of its sides. Normalised as XP-EHH: one genome-wide
    // bin, crit in both tails, XP windows, and houki norm --rsb the same.
    let d = dir("rsb");
    let a: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let b: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), a).unwrap();
    std::fs::write(d.join("b.txt"), b).unwrap();
    let pops = ["--pop", "a.txt", "--ref-pop", "b.txt"];
    // Phased (outputs r, xp, ...) and unphased (ur, uxp, ...).
    for (u, phase) in [("", &[][..]), ("u", &["--unphased"][..])] {
        let (r, xp) = (format!("{u}r"), format!("{u}xp"));
        houki(
            &d,
            &[&["--xpehh", "--xpnsl", "--out", &xp][..], &pops, phase].concat(),
        );
        for threads in ["1", "4"] {
            let t = ["--threads", threads];
            houki(
                &d,
                &[&["--rsb", "--out", &r][..], &pops, &t, phase].concat(),
            );
            let read = |f: &str| std::fs::read(d.join(f)).unwrap();
            for (out, with, pass) in [
                (
                    "all",
                    &["--xpehh", "--xpnsl"][..],
                    "XP-EHH + XP-nSL + Rsb in one pass",
                ),
                ("e", &["--xpehh"][..], "XP-EHH + Rsb in one pass"),
                ("n", &["--xpnsl"][..], "XP-nSL + Rsb in one pass"),
                (
                    "apart",
                    &["--xpehh", "--xpnsl", "--separate-passes"][..],
                    "",
                ),
            ] {
                let vcf = fixture();
                let vcf = [vcf.to_str().unwrap()];
                let out = &format!("{u}{out}");
                let args = [&vcf[..], with, &["--rsb", "--out", out], &pops, &t, phase].concat();
                let (code, err) = run(&d, &args);
                assert_eq!(code, Some(0), "{args:?}: {err}");
                // The report names unphased statistics "XP-EHH (unphased)".
                assert!(
                    err.replace(" (unphased)", "").contains(pass),
                    "{args:?}: {err}"
                );
                assert_eq!(pass.is_empty(), !err.contains("in one pass"), "{err}");
                let what = format!("{out}, {threads} threads");
                assert!(
                    read(&format!("{out}.rsb.out")) == read(&format!("{r}.rsb.out")),
                    "{what}"
                );
                assert!(
                    read(&format!("{out}.rsb.out.norm")) == read(&format!("{r}.rsb.out.norm")),
                    "{what}"
                );
                for f in ["xpehh.out", "xpnsl.out", "xpehh.out.norm", "xpnsl.out.norm"] {
                    let one = format!("{out}.{f}");
                    if d.join(&one).exists() {
                        assert!(read(&one) == read(&format!("{xp}.{f}")), "{what}: {f}");
                        std::fs::remove_file(d.join(&one)).unwrap();
                    } else {
                        assert!(out.ends_with('e') || out.ends_with('n'), "{what}: no {f}");
                    }
                }
            }
        }
    }
    // Unphased is its own statistic, not phased Rsb again.
    let rows = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    assert_ne!(rows("r.rsb.out"), rows("ur.rsb.out"));
    assert!(rows("ur.rsb.out").lines().count() > 100);
    let norm = std::fs::read_to_string(d.join("r.rsb.out.norm")).unwrap();
    assert!(norm.starts_with("chr\tid\tpos\tp1\tp2\tines1\tines2\trsb\tnorm_rsb\tcrit\n"));
    let crit: std::collections::BTreeSet<&str> = norm
        .lines()
        .skip(1)
        .map(|l| l.rsplit('\t').next().unwrap())
        .collect();
    assert_eq!(crit, ["-1", "0", "1"].into_iter().collect(), "both tails");
    let windows = std::fs::read_to_string(d.join("r.rsb.out.norm.100kb.windows")).unwrap();
    assert!(windows.starts_with("chr\tstart\tend\tn_snps\tfrac_top\tfrac_bottom\tperc_top"));
    // houki norm --rsb on the scores as written: the same rows, norm_rsb
    // within the rounding of rsb to six decimals.
    std::fs::copy(d.join("r.rsb.out"), d.join("c.rsb.out")).unwrap();
    let (code, err) = run(&d, &["norm", "--rsb", "--files", "c.rsb.out"]);
    assert_eq!(code, Some(0), "{err}");
    let again = std::fs::read_to_string(d.join("c.rsb.out.norm")).unwrap();
    assert_eq!(norm.lines().count(), again.lines().count());
    for (a, b) in norm.lines().zip(again.lines()).skip(1) {
        let (fa, fb): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        assert_eq!(fa[..8], fb[..8], "{a} vs {b}");
        let (za, zb): (f64, f64) = (fa[8].parse().unwrap(), fb[8].parse().unwrap());
        assert!((za - zb).abs() < 1e-4, "{a} vs {b}");
    }
    let (code, err) = run(
        &d,
        &["norm", "--rsb", "--bins", "20", "--files", "c.rsb.out"],
    );
    assert_eq!(code, Some(2), "{err}");
    let rsb = std::fs::read_to_string(d.join("r.rsb.out")).unwrap();
    let mut lines = rsb.lines();
    assert_eq!(
        lines.next().unwrap(),
        "chr\tid\tpos\tp1\tp2\tines1\tines2\trsb\t\
         ines1_left\tines1_right\tines2_left\tines2_right"
    );
    let mut rows = 0;
    for l in lines {
        let f: Vec<f64> = l.split('\t').skip(3).map(|x| x.parse().unwrap()).collect();
        let (ines1, ines2, score) = (f[2], f[3], f[4]);
        assert!(ines1 > 0.0 && ines2 > 0.0, "{l}");
        // Six decimals: each INES within 5e-7, so ln of their ratio within
        // about 5e-7 (1 / ines1 + 1 / ines2).
        let tol = 1e-6 * (1.0 / ines1 + 1.0 / ines2) + 1e-6;
        assert!((score - (ines1 / ines2).ln()).abs() < tol, "{l}");
        assert!((ines1 - f[5] - f[6]).abs() < 2e-6 && (ines2 - f[7] - f[8]).abs() < 2e-6);
        rows += 1;
    }
    assert!(rows > 1000, "{rows}");
    // Unbounded runs too (on one thread), and the sign is stated.
    let vcf = fixture();
    let args = [
        &[
            vcf.to_str().unwrap(),
            "--rsb",
            "--max-extend",
            "0",
            "--out",
            "u",
        ][..],
        &pops,
    ];
    let (code, err) = run(&d, &args.concat());
    assert_eq!(code, Some(0), "{err}");
    assert!(
        err.contains("Rsb above 0 means longer haplotypes in --pop"),
        "{err}"
    );
}

#[test]
fn h12_shares_the_read_of_ihs_and_runs_alone_the_same() {
    // With --ihs, H12 reads the same sites (one read) in a pass of its own:
    // the same windows as alone, and iHS as without it. A region's windows
    // are its own sites' (they start at its first site), --gzip compresses.
    let d = dir("h12");
    houki(&d, &["--ihs", "--h12", "--no-norm", "--out", "both"]);
    houki(&d, &["--h12", "--out", "alone"]);
    houki(&d, &["--ihs", "--no-norm", "--out", "ihs"]);
    assert_eq!(
        files(&d),
        [
            "alone.h12.out",
            "alone.log",
            "alone.settings.json",
            "both.h12.out",
            "both.ihs.out",
            "both.log",
            "both.settings.json",
            "ihs.ihs.out",
            "ihs.log",
            "ihs.settings.json"
        ]
    );
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    assert_eq!(read("both.h12.out"), read("alone.h12.out"));
    assert_eq!(read("both.ihs.out"), read("ihs.ihs.out"));
    let h12 = read("alone.h12.out");
    assert!(h12.starts_with("chr\tstart\tend\thaplotypes\th1\th12\th123\th2_h1\n"));
    // tiny.vcf: 2,735 sites after MAF 0.05, so (2735 - 400) / 50 + 1 windows.
    assert_eq!(h12.lines().count(), 1 + 47);
    let log = read("alone.log");
    assert!(log.contains("47 windows"), "{log}");
    assert!(log.contains("H12: windows of 400 sites, every 50"), "{log}");
    assert!(!log.contains("Sign:"), "H12 has no sign: {log}");

    houki(
        &d,
        &[
            "--h12",
            "--h12-window",
            "20",
            "--h12-step",
            "20",
            "--region",
            "1:500000-700000",
        ],
    );
    let rows: Vec<Vec<u64>> = read("houki.h12.out")
        .lines()
        .skip(1)
        .map(|l| {
            l.split('\t')
                .skip(1)
                .take(2)
                .map(|x| x.parse().unwrap())
                .collect()
        })
        .collect();
    assert!(rows.len() > 5);
    assert!(rows.iter().all(|r| r[0] >= 500_000 && r[1] <= 700_000));
    houki(&d, &["--h12", "--gzip", "--out", "gz"]);
    let gz = std::fs::read(d.join("gz.h12.out.gz")).unwrap();
    let mut text = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&gz[..]), &mut text).unwrap();
    assert_eq!(text, h12);
}

#[test]
fn ihh12_beside_ihs_and_nsl_matches_its_own_run() {
    // iHH12 has a pass of its own on the read iHS and nSL share: its files
    // are those of a run of it alone, at any thread count, and theirs are
    // unchanged. Normalised in one bin, as XP-EHH: <file>.norm.
    let d = dir("ihh12");
    let max = ["--max-extend", "200000"];
    for threads in ["1", "4"] {
        let t = [&["--threads", threads][..], &max].concat();
        houki(
            &d,
            &[&["--ihs", "--nsl", "--ihh12", "--out", "all"][..], &t].concat(),
        );
        houki(&d, &[&["--ihh12", "--out", "one"][..], &t].concat());
        houki(&d, &[&["--ihs", "--nsl", "--out", "two"][..], &t].concat());
        let read = |f: &str| std::fs::read(d.join(f)).unwrap();
        for f in [
            "ihh12.out",
            "ihh12.out.norm",
            "ihh12.out.norm.100kb.windows",
        ] {
            assert_eq!(
                read(&format!("all.{f}")),
                read(&format!("one.{f}")),
                "{f}, {threads}"
            );
        }
        for f in ["ihs.out", "nsl.out.100bins.norm"] {
            assert_eq!(
                read(&format!("all.{f}")),
                read(&format!("two.{f}")),
                "{f}, {threads}"
            );
        }
    }
    let norm = std::fs::read_to_string(d.join("one.ihh12.out.norm")).unwrap();
    assert!(norm.starts_with("chr\tid\tpos\tfreq\tihh12\tnorm_ihh12\tcrit\n"));
    let (code, err) = run(&d, &[fixture().to_str().unwrap(), "--ihh12", "--out", "s"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("Sign:"), "iHH12 has no sign: {err}");
    assert!(err.contains("normalised: one genome-wide bin"), "{err}");
    // houki norm --ihh12: one bin, as selscan, so no --bins.
    let (code, err) = run(
        &d,
        &[
            "norm",
            "--ihh12",
            "--bins",
            "20",
            "--files",
            "one.ihh12.out",
        ],
    );
    assert_eq!(code, Some(2), "{err}");
    let (code, err) = run(&d, &["norm", "--ihh12", "--files", "one.ihh12.out"]);
    assert_eq!(code, Some(0), "{err}");
}

#[test]
fn density_norm_standardises_ihh12_with_the_local_density() {
    // --density-norm: <file>.density.norm instead of <file>.norm, the score
    // iHH12 x sqrt(loci per bp within the window), recomputed here from the
    // plain output by the definition. The printed iHH12 has six decimals,
    // so the recomputed z agrees to about 1e-3, not exactly.
    let d = dir("density_norm");
    let half = 20_000i64;
    let base = ["--max-extend", "200000", "--density-norm"];
    let window = ["--density-window", "20000"];
    for threads in ["1", "4"] {
        let t = [&["--threads", threads][..], &base, &window].concat();
        houki(&d, &[&["--ihh12", "--out", threads][..], &t].concat());
    }
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    assert!(!d.join("1.ihh12.out.norm").exists());
    for f in [
        "ihh12.out.density.norm",
        "ihh12.out.density.norm.100kb.windows",
    ] {
        assert_eq!(read(&format!("1.{f}")), read(&format!("4.{f}")), "{f}");
    }
    let norm = read("1.ihh12.out.density.norm");
    assert!(norm.starts_with("chr\tid\tpos\tfreq\tihh12\tnorm_ihh12\tcrit\n"));
    let rows: Vec<(i64, f64, f64)> = norm
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[2].parse().unwrap(),
                f[4].parse().unwrap(),
                f[5].parse().unwrap(),
            )
        })
        .collect();
    assert_eq!(rows.len(), read("1.ihh12.out").lines().count() - 1);
    let (first, last) = (rows[0].0, rows[rows.len() - 1].0);
    let score: Vec<f64> = rows
        .iter()
        .map(|&(p, x, _)| {
            let count = rows.iter().filter(|r| (r.0 - p).abs() <= half).count();
            let span = (p + half).min(last) - (p - half).max(first);
            x * (count as f64 / span as f64).sqrt()
        })
        .collect();
    let n = score.len() as f64;
    let mean = score.iter().sum::<f64>() / n;
    let sd = (score.iter().map(|y| (y - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    for (y, &(pos, _, z)) in score.iter().zip(&rows) {
        assert!(((y - mean) / sd - z).abs() < 2e-3, "{pos}: {z}");
    }
    // Not the plain normalisation under another name.
    houki(&d, &["--ihh12", "--out", "p", "--max-extend", "200000"]);
    let plain = read("p.ihh12.out.norm");
    assert_eq!(plain.lines().count(), norm.lines().count());
    assert_ne!(plain, norm);
    // houki norm on the plain output writes the same file (to the printed
    // iHH12's precision), and says what it standardised.
    std::fs::copy(d.join("p.ihh12.out"), d.join("q.ihh12.out")).unwrap();
    let (code, err) = run(
        &d,
        &[
            &[
                "norm",
                "--ihh12",
                "--density-norm",
                "--files",
                "q.ihh12.out",
            ][..],
            &window,
        ]
        .concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("iHH12 x sqrt(loci within 20,000 bp"), "{err}");
    let again = read("q.ihh12.out.density.norm");
    assert_eq!(again.lines().count(), norm.lines().count());
    for (a, b) in again.lines().zip(norm.lines()).skip(1) {
        let z = |l: &str| l.split('\t').nth(5).unwrap().parse::<f64>().unwrap();
        assert!((z(a) - z(b)).abs() < 2e-3, "{a} / {b}");
    }
    // Beside iHS, only iHH12 changes.
    houki(
        &d,
        &[&["--ihs", "--ihh12", "--out", "both"][..], &base].concat(),
    );
    houki(&d, &["--ihs", "--out", "ihs", "--max-extend", "200000"]);
    assert_eq!(
        read("both.ihs.out.100bins.norm"),
        read("ihs.ihs.out.100bins.norm")
    );
    assert!(d.join("both.ihh12.out.density.norm").exists());
    // iHH12 only, and the window only with the option.
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    for args in [
        &[vcf, "--ihs", "--density-norm"][..],
        &[vcf, "--ihh12", "--density-window", "5"],
        &["norm", "--ihs", "--density-norm", "--files", "q.ihh12.out"],
    ] {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(2), "{args:?}: {err}");
    }
}

#[test]
fn density_window_goes_with_the_density_norm_of_the_preset() {
    // --recommended turns on iHH12's --density-norm, and --density-window
    // then sets its window as with the option given, in a scan and in houki
    // norm. Where no density normalisation reads it, it is refused.
    let d = dir("density_window_preset");
    let read = |f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    let base = ["--ihh12", "--max-extend", "200000"];
    let window = ["--density-window", "20000"];
    let (given, preset) = (["--density-norm"], ["--recommended"]);
    // The preset at the default window, to show that the window was read.
    for (out, args) in [
        ("given", &[&given[..], &window].concat()),
        ("preset", &[&preset[..], &window].concat()),
        ("wide", &preset.to_vec()),
    ] {
        houki(&d, &[&base[..], args, &["--out", out]].concat());
    }
    let norm = |out: &str| read(&format!("{out}.ihh12.out.density.norm"));
    assert_eq!(norm("given"), norm("preset"));
    assert_ne!(norm("preset"), norm("wide"));
    // houki norm, on copies of one output.
    for (q, args) in [
        ("q1", &[&given[..], &window].concat()),
        ("q2", &[&preset[..], &window].concat()),
        ("q3", &preset.to_vec()),
    ] {
        let file = format!("{q}.ihh12.out");
        std::fs::copy(d.join("given.ihh12.out"), d.join(&file)).unwrap();
        let line = [&["norm", "--ihh12"][..], args, &["--files", &file]].concat();
        let (code, err) = run(&d, &line);
        assert_eq!(code, Some(0), "{line:?}: {err}");
    }
    assert_eq!(norm("q1"), norm("q2"));
    assert_ne!(norm("q2"), norm("q3"));
    // Refused where nothing reads the window: no --density-norm, or the
    // preset without iHH12.
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    for args in [
        &[vcf, "--ihh12", "--density-window", "5"][..],
        &[vcf, "--ihs", "--recommended", "--density-window", "5"],
        &[
            "norm",
            "--ihh12",
            "--density-window",
            "5",
            "--files",
            "q1.ihh12.out",
        ],
        &[
            "norm",
            "--ihs",
            "--recommended",
            "--density-window",
            "5",
            "--files",
            "q1.ihh12.out",
        ],
    ] {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(2), "{args:?}: {err}");
        assert!(
            err.contains("--density-window sets the window"),
            "{args:?}: {err}"
        );
    }
}

#[test]
fn trunc_ok_reports_curves_that_reach_an_end() {
    // Unlimited extension: many iHS curves reach tiny's ends. With
    // --trunc-ok those loci are written as well, the others unchanged; the
    // log says so.
    let d = dir("trunc_ok");
    let common = [
        "--ihs",
        "--max-extend",
        "0",
        "--layout",
        "plain",
        "--no-norm",
    ];
    houki(&d, &[&common[..], &["--out", "plain"]].concat());
    houki(
        &d,
        &[&common[..], &["--trunc-ok", "--out", "trunc"]].concat(),
    );
    let rows = |name: &str| -> std::collections::BTreeMap<String, String> {
        std::fs::read_to_string(d.join(name))
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| (l.split('\t').nth(2).unwrap().to_string(), l.to_string()))
            .collect()
    };
    let (plain, trunc) = (rows("plain.ihs.out"), rows("trunc.ihs.out"));
    assert!(
        trunc.len() > plain.len(),
        "{} vs {}",
        trunc.len(),
        plain.len()
    );
    for (pos, row) in &plain {
        assert_eq!(trunc.get(pos), Some(row), "{pos}");
    }
    let log = std::fs::read_to_string(d.join("trunc.log")).unwrap();
    assert!(log.contains("trunc-ok"), "{log}");
}

#[test]
fn unphased_reads_slashes_and_writes_selscans_columns() {
    // 0/1 genotypes are bad genotypes, skipped and reported, unless
    // --unphased, which reads them as 0|1 and ignores the phase.
    let d = dir("unphased");
    let text = std::fs::read_to_string(fixture()).unwrap();
    let slashed: String = text
        .lines()
        .map(|l| {
            if l.starts_with('#') {
                format!("{l}\n")
            } else {
                format!("{}\n", l.replace('|', "/"))
            }
        })
        .collect();
    std::fs::write(d.join("u.vcf"), slashed).unwrap();
    let (code, err) = run(&d, &["u.vcf", "--ihs", "--out", "phased"]);
    assert_eq!(code, Some(0), "{err}");
    assert!(err.contains("unphased genotype"), "{err}");
    let (code, err) = run(&d, &["u.vcf", "--ihs", "--nsl", "--unphased", "--out", "u"]);
    assert_eq!(code, Some(0), "{err}");
    let ihs = std::fs::read_to_string(d.join("u.ihs.out")).unwrap();
    assert!(ihs.starts_with(
        "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\thom2_ihh\thom2_cihh\thom0_ihh\thom0_cihh\n"
    ));
    assert!(ihs.lines().count() > 2000);
    let norm = std::fs::read_to_string(d.join("u.nsl.out.100bins.norm")).unwrap();
    assert!(norm.starts_with("chr\tid\tpos\tfreq\tihh1\tihh0\tnsl\tnorm_nsl\tcrit\n"));
    let log = std::fs::read_to_string(d.join("u.log")).unwrap();
    assert!(
        squash(&log).contains("ihs scan maf 0.05, keep-low-freq false, unphased true,"),
        "{log}"
    );
    // The phase is not read: the same file with | gives the same output.
    let (code, err) = run(
        &d,
        &[
            fixture().to_str().unwrap(),
            "--ihs",
            "--unphased",
            "--out",
            "p",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    assert_eq!(
        std::fs::read(d.join("p.ihs.out")).unwrap(),
        std::fs::read(d.join("u.ihs.out")).unwrap()
    );
    // The same at any thread count; --max-gap applies.
    for t in ["1", "5"] {
        houki(
            &d,
            &[
                "--ihs",
                "--unphased",
                "--max-gap",
                "1000",
                "--threads",
                t,
                "--out",
                t,
            ],
        );
    }
    assert_eq!(
        std::fs::read(d.join("1.ihs.out")).unwrap(),
        std::fs::read(d.join("5.ihs.out")).unwrap()
    );
    assert_ne!(
        std::fs::read(d.join("1.ihs.out")).unwrap(),
        std::fs::read(d.join("p.ihs.out")).unwrap(),
        "a 1 kb --max-gap drops loci"
    );
}

#[test]
fn unphased_scans_at_the_default_maf_are_told_of_rare_alleles() {
    // 40 haplotypes: the floor is 13 copies, and --maf 0.32 drops below it.
    let d = dir("unphased_maf");
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    let hint = "copies of the minor allele. In a panel of";
    let check = |extra: &[&str]| {
        let (code, err) = run(&d, &[&[vcf, "--out", "a"][..], extra].concat());
        assert_eq!(code, Some(0), "{err}");
        squash(&err)
    };
    // The loci with 2 to 12 copies, of those the default MAF keeps.
    let counts: Vec<u32> = std::fs::read_to_string(vcf)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let ones: u32 = l
                .split('\t')
                .skip(9)
                .map(|g| g.matches('1').count() as u32)
                .sum();
            ones.min(40 - ones)
        })
        .filter(|&c| c >= 2)
        .collect();
    let below = counts.iter().filter(|&&c| c < 13).count();
    let thousands = |n: usize| match n {
        0..1000 => n.to_string(),
        _ => format!("{},{:03}", n / 1000, n % 1000),
    };
    let numbers = format!(
        "{} of {} loci ({:.0}%) have fewer than 13 {hint} 40 haplotypes",
        thousands(below),
        thousands(counts.len()),
        100.0 * below as f64 / counts.len() as f64
    );
    let one = check(&["--unphased", "--ihs"]);
    assert!(one.contains(&format!("! {numbers}")), "{numbers}: {one}");
    assert!(
        one.contains(
            "In a panel of 40 haplotypes iHS (unphased) has a heavy tail of \
             extreme neutral scores at such loci, which lowers its power. \
             --maf 0.32 leaves them out (docs/setup.md)."
        ),
        "{one}"
    );
    // --recommended sets no MAF.
    let both = check(&["--unphased", "--ihs", "--nsl", "--recommended"]);
    assert!(both.contains(&format!("! {numbers}")), "{numbers}: {both}");
    assert!(
        both.contains(
            "iHS (unphased) and nSL (unphased) have a heavy tail of extreme neutral \
             scores at such loci, which lowers their power."
        ),
        "{both}"
    );
    for extra in [
        &["--unphased", "--ihs", "--maf", "0.32"][..],
        &["--unphased", "--ihs", "--maf", "0.05"],
        &["--ihs"],
    ] {
        let err = check(extra);
        assert!(!err.contains(hint), "{extra:?}: {err}");
    }
}

#[test]
fn unphased_scans_of_very_small_panels_are_told_that_no_maf_helps() {
    // 12 haplotypes: the floor is 7 copies, more than a minor allele can have.
    let d = dir("unphased_small");
    let mut vcf =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for i in 0..6 {
        vcf += &format!("\ts{i}");
    }
    vcf.push('\n');
    for site in 0..200 {
        vcf += &format!("1\t{}\t.\tA\tG\t.\tPASS\t.\tGT", 1000 * (site + 1));
        // 2 to 6 copies of the allele, at haplotypes that move from site to site.
        let copies = 2 + site % 5;
        let allele = |h: usize| u8::from((h * 5 + site * 7 + site / 12) % 12 < copies);
        for i in 0..6 {
            vcf += &format!("\t{}/{}", allele(2 * i), allele(2 * i + 1));
        }
        vcf.push('\n');
    }
    std::fs::write(d.join("small.vcf"), vcf).unwrap();
    let check = |extra: &[&str]| {
        let args = [
            &["small.vcf", "--unphased", "--ihs", "--out", "a"][..],
            extra,
        ]
        .concat();
        let (code, err) = run(&d, &args);
        assert_eq!(code, Some(0), "{err}");
        squash(&err)
    };
    let err = check(&[]);
    assert!(
        err.contains(
            "! 200 of 200 loci (100%) have fewer than 7 copies of the minor allele. \
             In a panel of 12 haplotypes iHS (unphased) has a heavy tail of \
             extreme neutral scores at such loci, which lowers its power. \
             No --maf leaves them out in a panel this small (docs/setup.md)."
        ),
        "{err}"
    );
    let err = check(&["--maf", "0.3"]);
    assert!(!err.contains("copies of the minor allele"), "{err}");
}

#[test]
fn inputs_that_cannot_be_scored_are_refused() {
    let d = dir("refused");
    let vcf = fixture();
    let v = vcf.to_str().unwrap();
    let text = std::fs::read_to_string(&vcf).unwrap();
    let names: Vec<&str> = text
        .lines()
        .find(|l| l.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .collect();
    std::fs::write(d.join("one.txt"), format!("{}\n", names[0])).unwrap();
    std::fs::write(d.join("ten.txt"), names[1..11].join("\n") + "\n").unwrap();
    // A VCF of sites alone: no genotype columns.
    let sites: String = text
        .lines()
        .map(|l| {
            if l.starts_with("##") {
                format!("{l}\n")
            } else {
                l.split('\t').take(8).collect::<Vec<_>>().join("\t") + "\n"
            }
        })
        .collect();
    std::fs::write(d.join("sites.vcf"), sites).unwrap();
    // A copy of the VCF that --out names: it must still be the VCF afterwards.
    std::fs::write(d.join("in.out"), &text).unwrap();
    std::fs::write(d.join("in.map"), "1\ta\t0.0\t1\n1\tb\t1.0\t1000000\n").unwrap();
    let xp = ["--pop", "ten.txt", "--ref-pop", "one.txt", "--out", DISCARD];
    let cases: Vec<(Vec<&str>, i32, &str)> = vec![
        // Unphased, a population of one individual has no pair to compare:
        // every score was NaN.
        (
            [
                &["--xpehh", "--xpnsl", "--rsb", "--unphased", v][..],
                &xp[..],
            ]
            .concat(),
            2,
            "--ref-pop lists one sample",
        ),
        (
            vec!["--ihs", "--nsl", "--ihh12", "sites.vcf", "--out", DISCARD],
            1,
            "sites.vcf: the VCF has no genotype columns",
        ),
        (
            vec!["--h12", "--h12-window", "2", "--h12-step", "1", "sites.vcf"],
            1,
            "sites.vcf: the VCF has no genotype columns",
        ),
        (
            vec!["--ihs", "in.out", "--out", "in.out"],
            2,
            "--out would write in.out, which is the input in.out",
        ),
        (
            vec![
                "--ihs",
                v,
                "--map",
                "in.map",
                "--out",
                "in.map.out",
                "--no-norm",
            ],
            0,
            "",
        ),
        (
            vec!["--ihs", v, "--map", "in.log", "--out", "in"],
            1,
            "in.log",
        ),
        (
            [&["--ihs", "--xpehh", "-"][..], &xp[..]].concat(),
            2,
            "standard input can be read once",
        ),
    ];
    for (args, want, phrase) in cases {
        let (code, err) = run(&d, &args);
        assert_eq!(code, Some(want), "{args:?}: {err}");
        assert!(err.contains(phrase), "{args:?}: {err}");
        assert!(!err.contains("panicked"), "{args:?}: {err}");
    }
    assert_eq!(std::fs::read_to_string(d.join("in.out")).unwrap(), text);
    // The phased statistics of one individual against ten are defined.
    let (code, err) = run(&d, &[&["--xpehh", v][..], &xp[..]].concat());
    assert_eq!(code, Some(0), "{err}");
}

#[test]
fn a_run_ends_when_a_worker_panics_and_goes_on_without_stderr() {
    use std::process::Stdio;
    let d = dir("panic");
    let vcf = fixture();
    // A panic in a scan worker (HOUKI_TEST_PANIC makes one): status 101
    // and the message, at any thread count. Left alone, the writer thread
    // waited for chunks that never came and the run did not end.
    for threads in ["1", "3"] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_houki"))
            .current_dir(&d)
            .args([
                "--ihs",
                vcf.to_str().unwrap(),
                "--out",
                "p",
                "--threads",
                threads,
            ])
            .env("HOUKI_TEST_PANIC", "1")
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let t0 = std::time::Instant::now();
        let status = loop {
            if let Some(s) = child.try_wait().unwrap() {
                break s;
            }
            if t0.elapsed().as_secs() > 120 {
                child.kill().unwrap();
                panic!("the run did not end after a worker's panic ({threads} threads)");
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        };
        assert_eq!(status.code(), Some(101), "{threads} threads");
    }
    // Standard error closed: the run completes, and the log has the report.
    let closed = without_stderr(&d, &["--ihs", vcf.to_str().unwrap(), "--out", "q"]);
    assert_eq!(closed, Some(0));
    let log = std::fs::read_to_string(d.join("q.log")).unwrap();
    assert!(
        log.contains("Results") && d.join("q.ihs.out").exists(),
        "{log}"
    );
}

/// The scan by groups of haplotypes (HOUKI_TEST_GROUPED makes it, though a
/// plan may still take teams, from 400,000 haplotypes with few tasks) writes
/// what the plain scan does, whether it keeps its groups or leaves them, and
/// the log says so.
#[test]
fn grouped_scans_write_the_same_files_and_are_logged() {
    let d = dir("grouped");
    let vcf = fixture();
    let scan = |grouping: &str, threads: &str| {
        let r = Command::new(env!("CARGO_BIN_EXE_houki"))
            .current_dir(&d)
            .args(["--ihs", "--nsl", vcf.to_str().unwrap(), "--out", "g"])
            .args(["--threads", threads])
            .env("HOUKI_TEST_GROUPED", grouping)
            .output()
            .unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        let read = |name: &str| std::fs::read_to_string(d.join(name)).unwrap();
        (read("g.ihs.out"), read("g.nsl.out"), read("g.log"))
    };
    let said = "scanned groups of haplotypes, at most";
    let (ihs, nsl, log) = scan("off", "1");
    assert!(ihs.lines().count() > 10 && !log.contains(said), "{log}");
    for (grouping, left) in [("0:0", false), ("0:2", true), ("on", true)] {
        for threads in ["1", "3"] {
            let what = format!("{grouping}, {threads} threads");
            let (a, b, log) = scan(grouping, threads);
            assert!(a == ihs && b == nsl, "{what}");
            assert!(log.contains(said), "{what}: {log}");
            assert_eq!(log.contains("which went on without"), left, "{what}: {log}");
        }
    }
}

/// A small cache (HOUKI_TEST_CACHE) changes what the scan's plan believes,
/// not what the run writes. The plan shows in the report on standard error,
/// on its `scan` line ("N chunks"): on 3 threads the small cache leaves one
/// task at a time, so one chunk instead of several. A value that is no size
/// ends the run before the input is read.
#[test]
fn a_small_test_cache_writes_the_same_files() {
    let d = dir("test_cache");
    let vcf = fixture();
    let scan = |cache: Option<&str>, threads: &str| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_houki"));
        c.current_dir(&d)
            .args(["--ihs", "--nsl", vcf.to_str().unwrap(), "--out", "c"])
            .args(["--threads", threads])
            .env_remove("HOUKI_TEST_CACHE");
        if let Some(cache) = cache {
            c.env("HOUKI_TEST_CACHE", cache);
        }
        let r = c.output().unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        let read = |name: &str| std::fs::read_to_string(d.join(name)).unwrap();
        let report = String::from_utf8(r.stderr).unwrap();
        let one_chunk = report.contains("in one pass, 1 chunk\n");
        (read("c.ihs.out"), read("c.nsl.out"), one_chunk)
    };
    // One core runs one thread, and plans one chunk at any cache.
    let several = houki::cores::Cores::detect().physical != Some(1);
    for threads in ["1", "3"] {
        let (ihs, nsl, one_chunk) = scan(None, threads);
        assert!(ihs.lines().count() > 10);
        let (a, b, small_one_chunk) = scan(Some("1"), threads);
        assert!(a == ihs && b == nsl, "{threads} threads");
        if threads == "3" && several {
            assert!(!one_chunk && small_one_chunk, "{threads} threads");
        }
    }
    // The input does not exist: only the value can be the complaint.
    let r = Command::new(env!("CARGO_BIN_EXE_houki"))
        .current_dir(&d)
        .args(["--ihs", "absent.vcf", "--out", "d"])
        .env("HOUKI_TEST_CACHE", "32MB")
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&r.stderr);
    assert_eq!(r.status.code(), Some(101), "{err}");
    assert!(err.contains("HOUKI_TEST_CACHE"), "{err}");
    assert!(!d.join("d.log").exists());
}

/// Run houki with standard error closed (`2>&-`), where a shell is there
/// to close it; elsewhere with a pipe whose reader has gone.
fn without_stderr(cwd: &Path, args: &[&str]) -> Option<i32> {
    if cfg!(unix) {
        let line = "exec \"$0\" \"$@\" 2>&-";
        Command::new("sh")
            .current_dir(cwd)
            .arg("-c")
            .arg(line)
            .arg(env!("CARGO_BIN_EXE_houki"))
            .args(args)
            .status()
            .unwrap()
            .code()
    } else {
        let mut child = Command::new(env!("CARGO_BIN_EXE_houki"))
            .current_dir(cwd)
            .args(args)
            .stderr(std::process::Stdio::piped())
            .spawn()
            .unwrap();
        drop(child.stderr.take());
        child.wait().unwrap().code()
    }
}

#[test]
fn the_largest_site_reach_gives_the_same_scores_at_any_thread_count() {
    // --max-extend-nsl at the largest number: the chunks' overlap is that
    // many sites and one more, which wrapped to none.
    let d = dir("nsl_reach");
    let names = |r: std::ops::Range<u32>| r.map(|i| format!("tsk_{i}\n")).collect::<String>();
    std::fs::write(d.join("a.txt"), names(0..10)).unwrap();
    std::fs::write(d.join("b.txt"), names(10..20)).unwrap();
    let most = u64::MAX.to_string();
    for (out, threads) in [("one", "1"), ("three", "3")] {
        houki(
            &d,
            &[
                "--nsl",
                "--xpnsl",
                "--trunc-ok",
                "--no-norm",
                "--pop",
                "a.txt",
                "--ref-pop",
                "b.txt",
                "--max-extend-nsl",
                most.as_str(),
                "--threads",
                threads,
                "--out",
                out,
            ],
        );
    }
    for stat in ["nsl", "xpnsl"] {
        let read = |out: &str| std::fs::read(d.join(format!("{out}.{stat}.out"))).unwrap();
        assert!(read("one").len() > 1000);
        assert_eq!(read("one"), read("three"), "{stat}");
    }
}

#[test]
fn the_settings_record_describes_the_files_beside_it() {
    let d = dir("stale");
    let out_of = |r: &Value| {
        r.at(&["statistics", "ihs", "files"])
            .and_then(Value::as_list)
            .map(|f| f[0].get("out").cloned())
    };
    // A second run that scores nothing writes no output: the record must
    // not present the first run's files as written with the new settings.
    houki(&d, &["--ihs", "--out", "a", "--threads", "2"]);
    let first = record(&d.join("a.settings.json"));
    assert_eq!(out_of(&first), Some(Some("a.ihs.out".into())));
    let vcf = fixture();
    let nothing = ["--region", "1:900000000-900000001", "--cutoff", "0.2"];
    let (code, err) = run(
        &d,
        &[
            &["--ihs", vcf.to_str().unwrap(), "--out", "a"][..],
            &nothing[..],
        ]
        .concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err)
            .contains("a.ihs.out was not written. The a.ihs.out on disk is from an earlier run"),
        "{err}"
    );
    let second = record(&d.join("a.settings.json"));
    assert_eq!(out_of(&second), Some(Some(Value::Null)));
    assert!(
        second
            .at(&["statistics", "ihs", "files"])
            .unwrap()
            .as_list()
            .unwrap()[0]
            .get("norm")
            .is_some_and(|v| *v == Value::Null)
    );
    // A second run that fails after writing its scores: the first run's
    // record goes, since it no longer describes a.ihs.out.
    houki(&d, &["--ihs", "--out", "b", "--threads", "2"]);
    std::fs::remove_file(d.join("b.ihs.out.100bins.norm")).unwrap();
    std::fs::create_dir(d.join("b.ihs.out.100bins.norm")).unwrap();
    let (code, err) = run(
        &d,
        &[
            "--ihs",
            vcf.to_str().unwrap(),
            "--out",
            "b",
            "--cutoff",
            "0.2",
        ],
    );
    assert_eq!(code, Some(1), "{err}");
    assert!(err.contains("b.settings.json was removed"), "{err}");
    assert!(!d.join("b.settings.json").exists());
    // A run that fails before it writes anything leaves the earlier run alone.
    let (code, err) = run(&d, &["--ihs", "missing.vcf", "--out", "a"]);
    assert_eq!(code, Some(1), "{err}");
    assert_eq!(record(&d.join("a.settings.json")), second);
}

#[test]
fn unphased_data_read_as_phased_names_the_option() {
    let d = dir("slashes");
    let text = std::fs::read_to_string(fixture()).unwrap();
    let slashed: String = text
        .lines()
        .map(|l| {
            if l.starts_with('#') {
                format!("{l}\n")
            } else {
                l.replace('|', "/") + "\n"
            }
        })
        .collect();
    std::fs::write(d.join("u.vcf"), slashed).unwrap();
    let (code, err) = run(&d, &["--ihs", "u.vcf", "--out", "u"]);
    assert_eq!(code, Some(0), "{err}");
    let err = squash(&err);
    assert!(
        err.contains(
            "rows were dropped because a genotype is unphased (0/1). --unphased reads such data"
        ),
        "{err}"
    );
    // The phased fixture does not get the line.
    let (_, err) = run(&d, &["--ihs", fixture().to_str().unwrap(), "--out", "p"]);
    assert!(!err.contains("--unphased reads"), "{err}");
}

#[test]
fn a_map_error_names_the_file_once() {
    let d = dir("map_errors");
    std::fs::write(d.join("bad.map"), "1 a 0.0 1000\n1 b x 2000\n").unwrap();
    let vcf = fixture();
    for map in ["bad.map", "missing.map"] {
        let (code, err) = run(
            &d,
            &["--ihs", vcf.to_str().unwrap(), "--map", map, "--out", "m"],
        );
        assert_eq!(code, Some(1), "{err}");
        let line = err.lines().find(|l| l.starts_with("error:")).expect(&err);
        assert_eq!(line.matches(map).count(), 1, "{line}");
    }
}

#[test]
fn errors_exit_with_their_documented_status() {
    // docs/usage.md, "Exit status": 0 a run (warnings included), 1 a file
    // that cannot be read or written, 2 a usage error. Every message starts
    // with "error:" or, for a warning, is listed under Check.
    let d = dir("errors");
    std::fs::write(d.join("notvcf.txt"), "not a vcf\n").unwrap();
    std::fs::write(d.join("meta_only.vcf"), "##fileformat=VCFv4.2\n").unwrap();
    std::fs::write(d.join("empty.vcf"), "").unwrap();
    std::fs::write(
        d.join("no_rows.vcf"),
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
    )
    .unwrap();
    let vcf = fixture();
    let v = vcf.to_str().unwrap();
    let cases: &[(&[&str], i32, &str)] = &[
        (
            &["--ihs"],
            2,
            "the following required arguments were not provided",
        ),
        (
            &["--ihs", "--cutoff", "2", v],
            2,
            "is not at least 0 and below 1",
        ),
        (&["--ihs", "--maf", "0.7", v], 2, "is not between 0 and 0.5"),
        (
            &["--xpehh", v],
            2,
            "the following required arguments were not provided",
        ),
        (
            &["--ihs", "--unphased", "--ihh12", v],
            2,
            "cannot be used with",
        ),
        (&["--ihs", "--region", "1:20-10", v], 2, "START <= END"),
        // Numbers out of range: each used to panic, exhaust the memory or
        // switch its option off without a word.
        (
            &["--ihs", "--bins", "0", v],
            2,
            "is not between 1 and 1000000",
        ),
        (
            &["--ihs", "--bins", "100000000000", v],
            2,
            "is not between 1 and 1000000",
        ),
        (
            &["--ihs", "--qbins", "100000000000", v],
            2,
            "is not between 1 and 1000000",
        ),
        (
            &["--ihs", "--bin-width", "1e-20", v],
            2,
            "is not between 0.000001 and 1",
        ),
        (
            &["--ihs", "--crit-val", "nan", v],
            2,
            "is not a number above 0",
        ),
        (&["--ihs", "--crit-val=-1", v], 2, "is not a number above 0"),
        (
            &["--ihs", "--gap-scale", "nan", v],
            2,
            "is not 0 or a positive number",
        ),
        (
            &["--ihs", "--gap-scale=-5", v],
            2,
            "is not 0 or a positive number",
        ),
        (&["--ihs", "--out", "", v], 2, "has no file name"),
        (&["--ihs", "--out", "sub/", v], 2, "has no file name"),
        (&["--ihs", "missing.vcf"], 1, "error: missing.vcf"),
        (
            &["--ihs", "notvcf.txt"],
            1,
            "not a VCF, because a data row comes before the #CHROM header",
        ),
        (
            &["--ihs", "meta_only.vcf"],
            1,
            "not a VCF, because it has no #CHROM header line",
        ),
        (
            &["--ihs", "--pop", "missing.txt", v],
            1,
            "error: --pop missing.txt",
        ),
        (
            &["--ihs", "--map", "missing.map", v],
            1,
            "error: missing.map",
        ),
        (
            &["--ihs", "--out", "no/such/dir/x", v],
            1,
            "error: cannot create the log",
        ),
        (&["--ihs", "empty.vcf"], 0, "no sites to score"),
        (&["--ihs", "no_rows.vcf"], 0, "no sites to score"),
        (
            &["--ihs", "--region", "chr1:abc", v],
            0,
            "unless a range follows",
        ),
    ];
    for (args, want, phrase) in cases {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(*want), "houki {args:?}: {err}");
        assert!(
            err.contains(phrase),
            "houki {args:?}: no {phrase:?} in {err}"
        );
        if *want != 0 {
            assert!(err.contains("error:"), "houki {args:?}: {err}");
        }
    }
}

#[test]
fn recommended_applies_the_setup_table_per_statistic() {
    // --recommended equals the explicit options of docs/setup.md's table,
    // each on its own statistic: iHS --cutoff 0.1 while iHH12 keeps 0.05,
    // nSL --max-extend-nsl 200, iHH12 --density-norm.
    let d = dir("recommended");
    let (code, err) = run(
        &d,
        &[
            fixture().to_str().unwrap(),
            "--ihs",
            "--nsl",
            "--ihh12",
            "--recommended",
            "--out",
            "rec",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    houki(
        &d,
        &[
            "--ihs",
            "--nsl",
            "--cutoff",
            "0.1",
            "--max-extend-nsl",
            "200",
            "--out",
            "ex",
        ],
    );
    houki(&d, &["--ihh12", "--density-norm", "--out", "ex"]);
    let read = |f: &str| std::fs::read(d.join(f)).unwrap();
    for f in [
        "ihs.out",
        "ihs.out.100bins.norm",
        "nsl.out",
        "nsl.out.100bins.norm",
        "ihh12.out",
        "ihh12.out.density.norm",
    ] {
        assert_eq!(read(&format!("rec.{f}")), read(&format!("ex.{f}")), "{f}");
    }
    assert!(!d.join("rec.ihh12.out.norm").exists());
    let applied = "recommended iHS --cutoff 0.1, nSL --max-extend-nsl 200, iHH12 --density-norm";
    assert!(squash(&err).contains(applied), "{err}");
    let log = squash(&std::fs::read_to_string(d.join("rec.log")).unwrap());
    assert!(log.contains("unphased false, cutoff 0.1, "), "{log}");
    assert!(log.contains("unphased false, cutoff 0.05, "), "{log}");
    assert!(log.contains("max-extend-nsl 200, "), "{log}");
    // An option given overrides its entry, for every statistic.
    let (code, err) = run(
        &d,
        &[
            fixture().to_str().unwrap(),
            "--ihs",
            "--recommended",
            "--cutoff",
            "0.05",
            "--out",
            "ov",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    houki(&d, &["--ihs", "--out", "def"]);
    assert_eq!(read("ov.ihs.out"), read("def.ihs.out"));
    assert!(
        squash(&err).contains("recommended nothing for these statistics"),
        "{err}"
    );

    // So does nSL's limit, given at its default.
    houki(
        &d,
        &[
            "--nsl",
            "--recommended",
            "--max-extend-nsl",
            "100",
            "--out",
            "short",
        ],
    );
    let r = record(&d.join("short.settings.json"));
    assert_eq!(
        r.at(&["statistics", "nsl", "scan", "max_extend_nsl"]),
        Some(&Value::Num(100.0))
    );
}

/// The sample names on a VCF's #CHROM line.
fn samples_of(vcf: &str) -> Vec<String> {
    let header = vcf.lines().find(|l| l.starts_with("#CHROM")).unwrap();
    header.split('\t').skip(9).map(String::from).collect()
}

/// Populations A, B and C of 7, 9 and 3 samples, A's out of the VCF's column
/// order, and the --pops file that interleaves their lines.
fn three_populations(samples: &[String]) -> (Vec<(&'static str, Vec<String>)>, String) {
    assert!(samples.len() >= 20);
    let pick = |at: &[usize]| at.iter().map(|&i| samples[i].clone()).collect::<Vec<_>>();
    let pops = vec![
        ("A", pick(&[12, 3, 0, 7, 19, 5, 9])),
        ("B", pick(&[1, 2, 4, 6, 8, 10, 11, 13, 14])),
        ("C", pick(&[15, 16, 17])),
    ];
    let mut file = String::from("# sample population\n\n");
    for i in 0..9 {
        for (name, list) in &pops {
            if let Some(s) = list.get(i) {
                file += &format!("{s}\t{name} a further word\n");
            }
        }
    }
    (pops, file)
}

/// A --pops run of `args` on `vcf` writes, for each population, what a run of
/// it alone with --pop writes.
fn pops_matches_separate_runs(name: &str, vcf: &str, args: &[&str]) -> PathBuf {
    let (pops, file) = three_populations(&samples_of(vcf));
    let pops: Vec<_> = pops.iter().map(|(p, list)| (*p, &list[..])).collect();
    listed_pops_match_separate_runs(name, vcf, args, &file, &pops)
}

/// As `pops_matches_separate_runs`, with the --pops file `file`, comparing the
/// populations `pops` (names and samples) of it.
fn listed_pops_match_separate_runs(
    name: &str,
    vcf: &str,
    args: &[&str],
    file: &str,
    pops: &[(&str, &[String])],
) -> PathBuf {
    let d = dir(name);
    std::fs::write(d.join("in.vcf"), vcf).unwrap();
    std::fs::write(d.join("pops.txt"), file).unwrap();
    let all = [
        &["in.vcf", "--pops", "pops.txt", "--out", "multi"][..],
        args,
    ]
    .concat();
    let (code, err) = run(&d, &all);
    assert_eq!(code, Some(0), "{args:?}: {err}");
    for (p, list) in pops {
        let pop = format!("{p}.txt");
        std::fs::write(d.join(&pop), list.join("\n") + "\n").unwrap();
        let out = format!("sep.{p}");
        let one = [&["in.vcf", "--pop", &pop, "--out", &out][..], args].concat();
        let (code, err) = run(&d, &one);
        assert_eq!(code, Some(0), "{args:?} {p}: {err}");
    }
    let listed = files(&d);
    assert!(listed.contains(&"multi.log".to_string()), "{listed:?}");
    for (p, _) in pops {
        let of = |prefix: &str| -> Vec<String> {
            listed
                .iter()
                .filter_map(|f| f.strip_prefix(&format!("{prefix}.{p}.")))
                .filter(|f| *f != "log")
                .map(String::from)
                .collect()
        };
        let written = of("multi");
        assert_eq!(written, of("sep"), "{args:?} {p}");
        assert!(
            written.iter().any(|f| f.contains(".windows")),
            "{name} {args:?} {p}: {written:?}"
        );
        for f in &written {
            if f == "settings.json" {
                continue;
            }
            let read = |prefix: &str| std::fs::read(d.join(format!("{prefix}.{p}.{f}"))).unwrap();
            assert!(read("multi") == read("sep"), "{args:?} {p} {f} differs");
        }
        let multi = record(&d.join(format!("multi.{p}.settings.json")));
        let sep = record(&d.join(format!("sep.{p}.settings.json")));
        let stats = |r: &Value| match r.get("statistics") {
            Some(Value::Map(m)) => m.clone(),
            _ => panic!("no statistics"),
        };
        let (a, b) = (stats(&multi), stats(&sep));
        assert_eq!(a.len(), b.len());
        for ((stat, x), (other, y)) in a.iter().zip(&b) {
            assert_eq!(stat, other);
            for key in ["scan", "norm", "windows", "norm_args"] {
                assert!(x.get(key).is_some(), "{stat} {key}");
                assert_eq!(x.get(key), y.get(key), "{args:?} {p} {stat} {key}");
            }
        }
        let text = |path: &[&str]| multi.at(path).and_then(Value::as_str);
        assert_eq!(text(&["input", "population"]), Some(*p));
        assert_eq!(text(&["input", "pops"]), Some("pops.txt"));
        assert_eq!(multi.at(&["input", "pop"]), Some(&Value::Null));
        assert!(
            text(&["output", "out"])
                .unwrap()
                .ends_with(&format!("multi.{p}"))
        );
    }
    d
}

#[test]
fn pops_writes_what_a_run_of_each_population_writes() {
    let stats = ["--ihs", "--nsl", "--ihh12", "--h12"];
    let window = ["--h12-window", "50", "--h12-step", "10"];
    for (name, chrom) in [("tiny", "1"), ("twochrom", "chrA")] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/fixtures/{name}.vcf"));
        let vcf = std::fs::read_to_string(path).unwrap();
        let base = [&stats[..], &window].concat();
        for threads in ["1", "4"] {
            for gzip in [&[][..], &["--gzip"]] {
                let args = [&base[..], &["--threads", threads], gzip].concat();
                let case = format!("pops_{name}_{threads}_{}", gzip.len());
                pops_matches_separate_runs(&case, &vcf, &args);
            }
        }
        let keep = [&base[..], &["--keep-low-freq"]].concat();
        pops_matches_separate_runs(&format!("pops_{name}_keep"), &vcf, &keep);
        let span = format!("{chrom}:200000-1200000");
        let region = [&base[..], &["--region", &span]].concat();
        pops_matches_separate_runs(&format!("pops_{name}_region"), &vcf, &region);
        // The same genotypes, unphased: only the data lines have a tab before
        // each of them.
        let unphased: String = vcf
            .lines()
            .map(|l| {
                if l.starts_with('#') {
                    format!("{l}\n")
                } else {
                    format!("{}\n", l.replace('|', "/"))
                }
            })
            .collect();
        let args = ["--unphased", "--ihs", "--nsl"];
        pops_matches_separate_runs(&format!("pops_{name}_unphased"), &unphased, &args);
    }
}

/// A phased VCF of `rows` rows 1 kb apart on chromosome 1, each with its own
/// allele frequency between 0.25 and 0.75, the alleles drawn by xorshift.
fn random_vcf(samples: &[String], rows: usize) -> String {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut below = move |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n
    };
    let mut vcf = String::from("##fileformat=VCFv4.2\n");
    vcf += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    for s in samples {
        vcf += &format!("\t{s}");
    }
    vcf += "\n";
    for row in 1..=rows {
        vcf += &format!("1\t{}\tr{row}\tA\tG\t.\tPASS\t.\tGT", row * 1000);
        let percent = 25 + below(51);
        for _ in samples {
            let [a, b] = [(); 2].map(|()| u8::from(below(100) < percent));
            vcf += &format!("\t{a}|{b}");
        }
        vcf += "\n";
    }
    vcf
}

#[test]
fn pops_beyond_one_batch_write_what_separate_runs_write() {
    // 130 populations of 2 samples, so that the last two are scanned in a
    // second batch (POPULATIONS_AT_ONCE is 128). Compared: the first
    // population, the last of the first batch and both of the second.
    const POPS: usize = 130;
    let samples: Vec<String> = (0..2 * POPS).map(|i| format!("s{i}")).collect();
    let pops: Vec<(String, [String; 2])> = (0..POPS)
        .map(|i| {
            let two = [samples[i].clone(), samples[POPS + i].clone()];
            (format!("P{}", i + 1), two)
        })
        .collect();
    let file: String = pops
        .iter()
        .flat_map(|(p, two)| two.iter().map(move |s| format!("{s}\t{p}\n")))
        .collect();
    let compared: Vec<(&str, &[String])> = [1, 128, 129, 130]
        .map(|n| (pops[n - 1].0.as_str(), &pops[n - 1].1[..]))
        .to_vec();
    let vcf = random_vcf(&samples, 80);
    let args = ["--ihs", "--nsl"];
    let d = listed_pops_match_separate_runs("pops_batches", &vcf, &args, &file, &compared);
    let listed = files(&d);
    for (p, _) in &pops {
        for stat in ["ihs", "nsl"] {
            let f = format!("multi.{p}.{stat}.out");
            assert!(listed.contains(&f), "no {f}");
        }
    }
    for (p, _) in &compared {
        for stat in ["ihs", "nsl"] {
            let (_, rows) = table(&d.join(format!("multi.{p}.{stat}.out")));
            assert!(!rows.is_empty(), "{p} {stat} has no locus");
        }
    }
}

#[test]
fn pops_reads_the_vcf_once_so_from_standard_input_too() {
    // Every population's panels come from one parse of the file: standard
    // input gives the outputs a file gives.
    use std::io::Write;
    use std::process::Stdio;
    let d = dir("pops_stdin");
    let vcf = std::fs::read(fixture()).unwrap();
    let (_, file) = three_populations(&samples_of(&String::from_utf8_lossy(&vcf)));
    std::fs::write(d.join("pops.txt"), file).unwrap();
    let args = ["--ihs", "--nsl", "--pops", "pops.txt", "--threads", "4"];
    houki(&d, &[&args[..], &["--out", "file"]].concat());
    let mut child = Command::new(env!("CARGO_BIN_EXE_houki"))
        .current_dir(&d)
        .args(["-", "--out", "piped"])
        .args(args)
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&vcf).unwrap();
    let out = child.wait_with_output().unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(0), "{err}");
    let listed = files(&d);
    let mut compared = 0;
    for f in listed.iter().filter_map(|f| f.strip_prefix("file.")) {
        if f == "log" || f.ends_with("settings.json") {
            continue;
        }
        let read = |prefix: &str| std::fs::read(d.join(format!("{prefix}.{f}"))).unwrap();
        assert!(read("file") == read("piped"), "{f} differs");
        compared += 1;
    }
    // Three populations, two statistics: output, normalised, windows.
    assert_eq!(compared, 18, "{listed:?}");
}

#[test]
fn pops_names_its_report_lines_and_records() {
    let d = dir("pops_report");
    let vcf = std::fs::read_to_string(fixture()).unwrap();
    let (_, file) = three_populations(&samples_of(&vcf));
    std::fs::write(d.join("pops.txt"), &file).unwrap();
    let args = ["--ihs", "--nsl", "--pops", "pops.txt", "--out", "multi"];
    houki(&d, &args);
    let log = squash(&std::fs::read_to_string(d.join("multi.log")).unwrap());
    for says in [
        "populations A, B, C",
        "populations: A, B, C",
        "as JSON in multi.<POP>.settings.json",
        "Input for A",
        "Input for C",
        "A iHS + nSL",
        "timings (A ihs)",
        "timings (C nsl)",
    ] {
        assert!(log.contains(says), "{says}: {log}");
    }
    assert!(!d.join("multi.settings.json").exists());
    // houki norm finds a population's record beside its output.
    let (code, err) = run(&d, &["norm", "--ihs", "--files", "multi.A.ihs.out"]);
    assert_eq!(code, Some(0), "{err}");
    let scan = |f: &str| {
        record(&d.join(f))
            .at(&["statistics", "ihs", "scan"])
            .cloned()
    };
    assert_eq!(
        scan("multi.A.ihs.out.100bins.norm.settings.json"),
        scan("multi.A.settings.json")
    );
    // --only keeps the named populations, in the file's order.
    let d = dir("pops_only");
    std::fs::write(d.join("pops.txt"), &file).unwrap();
    houki(&d, &[&args[..], &["--only", "B,B"]].concat());
    let listed = files(&d);
    assert!(listed.contains(&"multi.B.settings.json".to_string()));
    assert!(
        listed
            .iter()
            .all(|f| f.starts_with("multi.B.") || f == "multi.log" || f == "pops.txt"),
        "{listed:?}"
    );
    houki(&d, &[&args[..], &["--only", "C", "--only", "A"]].concat());
    let log = std::fs::read_to_string(d.join("multi.log")).unwrap();
    assert!(log.contains("populations: A, C"), "{log}");
    // A run without --pops has no record of populations.
    houki(&d, &["--ihs", "--out", "plain"]);
    let plain = record(&d.join("plain.settings.json"));
    assert!(plain.at(&["input", "pops"]).is_none());
    assert!(plain.at(&["input", "population"]).is_none());
}

#[test]
fn pops_goes_on_past_a_population_it_cannot_score() {
    // tsk_18 made homozygous for the reference everywhere: no site to score.
    let d = dir("pops_unscorable");
    let vcf: String = std::fs::read_to_string(fixture())
        .unwrap()
        .lines()
        .map(|l| {
            if l.starts_with('#') {
                return format!("{l}\n");
            }
            let mut f: Vec<&str> = l.split('\t').collect();
            f[9 + 18] = "0|0";
            format!("{}\n", f.join("\t"))
        })
        .collect();
    std::fs::write(d.join("in.vcf"), &vcf).unwrap();
    let (_, file) = three_populations(&samples_of(&vcf));
    std::fs::write(d.join("pops.txt"), format!("tsk_18 Z\n{file}")).unwrap();
    let args = [
        "in.vcf", "--ihs", "--nsl", "--pops", "pops.txt", "--out", "m",
    ];
    let (code, err) = run(&d, &args);
    assert_eq!(code, Some(0), "{err}");
    assert!(squash(&err).contains("no sites to score"), "{err}");
    let log = std::fs::read_to_string(d.join("m.log")).unwrap();
    assert!(log.contains("timings (A ihs)"), "{log}");
    assert!(!log.contains("timings (Z"), "{log}");
    assert!(d.join("m.C.ihs.out").exists());
    let z = record(&d.join("m.Z.settings.json"));
    let out = z.at(&["statistics", "ihs", "files"]).unwrap().as_list();
    assert_eq!(out.unwrap()[0].get("out"), Some(&Value::Null));

    // A run that fails at a later population removes the records of those it
    // had already written over, and leaves the others.
    std::fs::remove_file(d.join("m.B.ihs.out")).unwrap();
    std::fs::create_dir(d.join("m.B.ihs.out")).unwrap();
    let (code, err) = run(&d, &args);
    assert_eq!(code, Some(1), "{err}");
    assert!(err.contains("m.A.settings.json was removed"), "{err}");
    assert!(!d.join("m.A.settings.json").exists());
    assert!(d.join("m.B.settings.json").exists());
    assert!(d.join("m.C.settings.json").exists());
}

#[test]
fn pops_refuses_what_it_cannot_run() {
    let d = dir("pops_rules");
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    std::fs::write(d.join("pops.txt"), "tsk_0 A\ntsk_1 A\ntsk_2 B\ntsk_3 B\n").unwrap();
    std::fs::write(d.join("a.txt"), "tsk_0\ntsk_1\n").unwrap();
    let pops = ["--pops", "pops.txt"];
    for (args, says) in [
        (&["--ihs", "--pop", "a.txt"][..], "--pop <FILE>"),
        (&["--ihs", "--ref-pop", "a.txt"], "--ref-pop <FILE>"),
        (&["--ihs", "--trace-chunks", "t.tsv"], "--trace-chunks"),
        (&["--xpehh"], "--ref-pop"),
        (&["--xpnsl"], "--ref-pop"),
        (&["--rsb"], "--ref-pop"),
        (&["--ihs", "--out", "x.out"], "prefix"),
        (&["--ihs", "--nsl", "--out", "x.out.gz"], "prefix"),
        (&["--ihs", "--only", "D"], "A, B"),
    ] {
        let (code, err) = run(&d, &[&[vcf][..], &pops, args].concat());
        assert_eq!(code, Some(2), "{args:?}: {err}");
        assert!(err.contains(says), "{args:?} should say {says}: {err}");
    }
    let (code, err) = run(&d, &[vcf, "--ihs", "--only", "A"]);
    assert_eq!(code, Some(2), "{err}");
    assert!(err.contains("--pops"), "{err}");
    for (text, says) in [
        ("tsk_0 A\ntsk_1\n", "line 2"),
        ("tsk_0 A\ntsk_0 A\n", "tsk_0 is listed twice"),
        ("tsk_0 A\ntsk_0 B\n", "tsk_0 is listed twice"),
        ("# nothing\n\n", "lists no populations"),
        ("tsk_0 a/b\n", "a/b"),
        ("tsk_0 a\\b\n", "a\\b"),
        ("tsk_0 .a\n", ".a"),
        ("tsk_0 A.gz\n", "A.gz"),
        ("tsk_0 Ab\ntsk_1 aB\n", "Ab and aB"),
    ] {
        std::fs::write(d.join("bad.txt"), text).unwrap();
        let (code, err) = run(&d, &[vcf, "--ihs", "--pops", "bad.txt"]);
        assert_eq!(code, Some(2), "{text:?}: {err}");
        assert!(err.contains(says), "{text:?} should say {says}: {err}");
    }
    let (code, err) = run(&d, &[vcf, "--ihs", "--pops", "missing.txt"]);
    assert_eq!(code, Some(1), "{err}");
    assert!(err.contains("missing.txt"), "{err}");
    assert_eq!(files(&d), ["a.txt", "bad.txt", "pops.txt"]);
    // A sample the VCF does not have is named with its population.
    std::fs::write(d.join("more.txt"), "tsk_0 A\ntsk_1 A\nnobody B\n").unwrap();
    let (code, err) = run(&d, &[vcf, "--ihs", "--pops", "more.txt"]);
    assert_eq!(code, Some(1), "{err}");
    assert!(
        err.contains("1 sample of population B of --pops is not in the VCF's header"),
        "{err}"
    );
}

#[test]
fn houki_norm_warns_of_files_of_different_samples() {
    let d = dir("norm_samples");
    let vcf = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/twochrom.vcf");
    let vcf = std::fs::read_to_string(vcf).unwrap();
    let (_, file) = three_populations(&samples_of(&vcf));
    std::fs::write(d.join("in.vcf"), &vcf).unwrap();
    std::fs::write(d.join("pops.txt"), file).unwrap();
    let base = ["in.vcf", "--ihs", "--pops", "pops.txt"];
    let ok = |args: &[&str]| {
        let (code, err) = run(&d, args);
        assert_eq!(code, Some(0), "{args:?}: {err}");
        squash(&err)
    };
    ok(&[&base[..], &["--out", "multi"]].concat());
    let err = ok(&[
        "norm",
        "--ihs",
        "--files",
        "multi.A.ihs.out",
        "multi.B.ihs.out",
    ]);
    assert!(
        err.contains(
            "multi.A.ihs.out was scanned on population A of pops.txt and \
             multi.B.ihs.out on population B of pops.txt"
        ),
        "{err}"
    );
    assert!(err.contains("They are normalised together anyway"), "{err}");
    // A file without a record hides nothing of the others.
    std::fs::remove_file(d.join("multi.C.settings.json")).unwrap();
    let files = ["multi.C.ihs.out", "multi.A.ihs.out", "multi.B.ihs.out"];
    let err = ok(&[&["norm", "--ihs", "--files"], &files[..]].concat());
    assert!(err.contains("multi.A.ihs.out was scanned on"), "{err}");
    assert!(err.contains("multi.C.ihs.out has no settings"), "{err}");
    // One population, split by chromosome.
    for chrom in ["chrA", "chrB"] {
        let split = ["--only", "A", "--chrom", chrom, "--out", chrom];
        ok(&[&base[..], &split].concat());
    }
    let err = ok(&[
        "norm",
        "--ihs",
        "--files",
        "chrA.A.ihs.out",
        "chrB.A.ihs.out",
    ]);
    assert!(!err.contains("normalised together"), "{err}");
}

#[test]
fn pops_report_has_one_table_per_statistic() {
    let d = dir("pops_tables");
    let vcf = std::fs::read_to_string(fixture()).unwrap();
    let (_, file) = three_populations(&samples_of(&vcf));
    std::fs::write(d.join("in.vcf"), &vcf).unwrap();
    std::fs::write(d.join("pops.txt"), file).unwrap();
    // The region's warning is the same in every population, and the hint on
    // nSL's reach differs with each population's spacing.
    let args = [
        "in.vcf",
        "--ihs",
        "--nsl",
        "--ihh12",
        "--region",
        "1:1-2000000",
        "--pops",
        "pops.txt",
        "--out",
        "m",
    ];
    let (code, err) = run(&d, &args);
    assert_eq!(code, Some(0), "{err}");
    let log = std::fs::read_to_string(d.join("m.log")).unwrap();
    // The lines of a section of stderr, down to the next one.
    let section = |title: &str| -> Vec<String> {
        err.lines()
            .skip_while(|l| *l != title)
            .skip(1)
            .take_while(|l| l.is_empty() || l.starts_with(' '))
            .map(squash)
            .collect()
    };
    let first_words = |lines: &[String]| -> Vec<String> {
        lines
            .iter()
            .filter(|l| !l.is_empty())
            .filter_map(|l| l.split(' ').next())
            .map(String::from)
            .collect()
    };

    assert_eq!(err.lines().filter(|l| *l == "Input").count(), 1, "{err}");
    assert!(!err.contains("Input for"), "{err}");
    let input = section("Input");
    assert_eq!(
        input[0],
        "samples rows read dropped loci kept chromosomes median spacing"
    );
    assert_eq!(first_words(&input[1..]), ["A", "B", "C"], "{err}");
    assert!(input[1].starts_with("A 7 of 20 3,570 "), "{err}");
    for p in ["A", "B", "C"] {
        let at = log.find(&format!("\nInput for {p}\n")).expect(p);
        let block = squash(&log[at..]);
        assert!(block.contains("loci kept"), "{p}: {log}");
    }

    let results = section("Results");
    for stat in ["iHS", "nSL", "iHH12"] {
        let at = results
            .iter()
            .position(|l| l.starts_with(&format!("{stat} scored written")))
            .unwrap_or_else(|| panic!("no table of {stat}: {err}"));
        assert_eq!(first_words(&results[at + 1..at + 4]), ["A", "B", "C"]);
    }
    for note in ["not written:", "normalised:", "extreme:", "top 1% windows:"] {
        let n = results.iter().filter(|l| l.starts_with(note)).count();
        assert_eq!(n, 1, "{note}: {err}");
    }
    // Where the populations of a statistic agree, it is named once.
    let words = results.join(" ");
    assert!(
        words.contains("for iHS and nSL, and one genome-wide bin for iHH12."),
        "{err}"
    );
    assert!(!err.contains("most extreme window"), "{err}");
    let log_words = squash(&log);
    assert!(log_words.contains("most extreme window A iHS 1:"), "{log}");
    assert!(log_words.contains("C iHH12 1:"), "{log}");

    let time = section("Time and memory");
    let scans: Vec<&String> = time.iter().filter(|l| l.starts_with("scan ")).collect();
    assert_eq!(scans.len(), 2, "{err}");
    assert!(
        scans[0].contains("iHS + nSL in one pass, 3 populations, "),
        "{err}"
    );
    assert!(scans[1].contains("iHH12, 3 populations, "), "{err}");
    assert!(log_words.contains("A iHS + nSL in one pass, "), "{log}");

    let check = section("Check");
    let same: Vec<&String> = check
        .iter()
        .filter(|l| l.contains("normalising within"))
        .collect();
    assert_eq!(same.len(), 1, "{err}");
    assert!(same[0].starts_with("! normalising within"), "{err}");
}

/// A windows file as header and rows of fields.
fn table(path: &Path) -> (Vec<String>, Vec<Vec<String>>) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head = lines
        .next()
        .unwrap()
        .split('\t')
        .map(String::from)
        .collect();
    (
        head,
        lines
            .map(|l| l.split('\t').map(String::from).collect())
            .collect(),
    )
}

/// Two populations of the fixture's 40 haplotypes, as sample lists.
fn xp_lists(d: &Path) -> [&'static str; 4] {
    let a: String = (0..10).map(|i| format!("tsk_{i}\n")).collect();
    let b: String = (10..20).map(|i| format!("tsk_{i}\n")).collect();
    std::fs::write(d.join("a.txt"), a).unwrap();
    std::fs::write(d.join("b.txt"), b).unwrap();
    ["--pop", "a.txt", "--ref-pop", "b.txt"]
}

/// The statistics of `--win-rank`'s tests, with their windows file (the
/// norm file's name), the options they need, and their rank columns.
fn rank_cases(
    d: &Path,
) -> Vec<(
    &'static str,
    Vec<&'static str>,
    &'static str,
    [&'static str; 3],
)> {
    let xp = xp_lists(d);
    vec![
        (
            "ihs",
            vec!["--ihs"],
            "ihs.out.100bins.norm",
            ["perc", "perc_pos", "perc_neg"],
        ),
        (
            "ihh12",
            vec!["--ihh12"],
            "ihh12.out.norm",
            ["perc", "perc_pos", "perc_neg"],
        ),
        (
            "xpehh",
            [&["--xpehh"][..], &xp].concat(),
            "xpehh.out.norm",
            ["perc_top", "perc_bottom", "perc_top"],
        ),
        (
            "rsb",
            [&["--rsb"][..], &xp].concat(),
            "rsb.out.norm",
            ["perc_top", "perc_bottom", "perc_top"],
        ),
    ]
}

#[test]
fn win_rank_share_is_the_default_byte_for_byte() {
    let d = dir("winrank_share");
    for layout in ["detail", "plain"] {
        for (stat, args, norm, _) in rank_cases(&d) {
            let base = [&args[..], &["--winsize", "20000", "--layout", layout]].concat();
            houki(&d, &[&base[..], &["--out", "plain"]].concat());
            houki(
                &d,
                &[&base[..], &["--win-rank", "share", "--out", "share"]].concat(),
            );
            let windows = format!("{norm}.20kb.windows");
            for f in [format!("{stat}.out"), norm.to_string(), windows.clone()] {
                let read = |p: &str| std::fs::read(d.join(format!("{p}.{f}"))).unwrap();
                assert!(read("plain") == read("share"), "{stat} {layout} {f}");
            }
            assert!(
                !std::fs::read_to_string(d.join(format!("plain.{windows}")))
                    .unwrap()
                    .is_empty()
            );
        }
    }
}

#[test]
fn win_rank_mean_and_top_change_only_the_perc_columns() {
    let d = dir("winrank_columns");
    for (stat, args, norm, perc) in rank_cases(&d) {
        let base = [&args[..], &["--winsize", "10000", "--qbins", "3"]].concat();
        houki(&d, &[&base[..], &["--out", "share"]].concat());
        let windows = format!("{norm}.10kb.windows");
        let (head, share) = table(&d.join(format!("share.{windows}")));
        let at: Vec<usize> = perc
            .iter()
            .map(|c| head.iter().position(|h| h == c).unwrap())
            .collect();
        let mut differs = false;
        for measure in ["mean", "top"] {
            let out = measure.to_string();
            houki(
                &d,
                &[&base[..], &["--win-rank", measure, "--out", &out]].concat(),
            );
            // The scores, the normalised file and every column but the
            // ranks are what the share's run wrote.
            for f in [format!("{stat}.out"), norm.to_string()] {
                let read = |p: &str| std::fs::read(d.join(format!("{p}.{f}"))).unwrap();
                assert!(read("share") == read(&out), "{stat} {measure} {f}");
            }
            let (h, other) = table(&d.join(format!("{out}.{windows}")));
            assert_eq!(h, head, "{stat} {measure}: the header");
            assert_eq!(other.len(), share.len());
            for (a, b) in share.iter().zip(&other) {
                for (j, (x, y)) in a.iter().zip(b).enumerate() {
                    if at.contains(&j) {
                        differs |= x != y;
                    } else {
                        assert_eq!(x, y, "{stat} {measure}: {} of {a:?}", head[j]);
                    }
                }
            }
        }
        assert!(differs, "{stat}: no rank moved under mean or top");
    }
}

#[test]
fn win_rank_options_are_checked() {
    let d = dir("winrank_usage");
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    for bad in [
        &["--win-rank", "median"][..],
        &["--win-rank", "top", "--no-windows"],
        &["--win-rank"],
    ] {
        let (code, err) = run(&d, &[&["--ihs", vcf][..], bad].concat());
        assert_eq!(code, Some(2), "{bad:?}: {err}");
    }
    // houki norm takes it and refuses it alike.
    houki(&d, &["--ihs", "--no-norm", "--out", "raw"]);
    let (code, err) = run(
        &d,
        &[
            "norm",
            "--ihs",
            "--files",
            "raw.ihs.out",
            "--win-rank",
            "top",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    let (code, _) = run(
        &d,
        &[
            "norm",
            "--ihs",
            "--files",
            "raw.ihs.out",
            "--win-rank",
            "top",
            "--no-windows",
        ],
    );
    assert_eq!(code, Some(2));
    let (code, _) = run(
        &d,
        &["norm", "--ihs", "--files", "raw.ihs.out", "--win-rank", "x"],
    );
    assert_eq!(code, Some(2));
}

#[test]
fn recommended_ranks_windows_per_statistic() {
    // iHH12 and unphased iHS and nSL by their mean, iHS
    // by the share; the explicit options give the same files, and an option
    // given overrides the preset for every statistic.
    let d = dir("winrank_recommended");
    let (code, err) = run(
        &d,
        &[
            fixture().to_str().unwrap(),
            "--ihs",
            "--ihh12",
            "--recommended",
            "--winsize",
            "20000",
            "--out",
            "rec",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err)
            .contains("recommended iHS --cutoff 0.1, iHH12 --density-norm, iHH12 --win-rank mean"),
        "{err}"
    );
    houki(
        &d,
        &[
            "--ihs",
            "--cutoff",
            "0.1",
            "--winsize",
            "20000",
            "--out",
            "ex",
        ],
    );
    houki(
        &d,
        &[
            "--ihh12",
            "--density-norm",
            "--win-rank",
            "mean",
            "--winsize",
            "20000",
            "--out",
            "ex",
        ],
    );
    let read = |f: &str| std::fs::read(d.join(f)).unwrap();
    for f in [
        "ihs.out.100bins.norm.20kb.windows",
        "ihh12.out.density.norm.20kb.windows",
    ] {
        assert!(read(&format!("rec.{f}")) == read(&format!("ex.{f}")), "{f}");
    }
    // The measure is in the report and in each statistic's record.
    let log = squash(&std::fs::read_to_string(d.join("rec.log")).unwrap());
    assert!(log.contains("by their mean score"), "{log}");
    let rec = record(&d.join("rec.settings.json"));
    let rank = |r: &Value, stat: &str| {
        r.at(&["statistics", stat, "windows", "win_rank"])
            .and_then(Value::as_str)
            .map(String::from)
    };
    assert_eq!(rank(&rec, "ihs").as_deref(), Some("share"));
    assert_eq!(rank(&rec, "ihh12").as_deref(), Some("mean"));
    let norm_args = |r: &Value, stat: &str| strings(r.at(&["statistics", stat, "norm_args"]));
    assert!(!norm_args(&rec, "ihs").contains(&"--win-rank".to_string()));
    let ihh12 = norm_args(&rec, "ihh12");
    let at = ihh12.iter().position(|a| a == "--win-rank").unwrap();
    assert_eq!(ihh12[at + 1], "mean");

    // Unphased iHS and nSL: the mean. (iHH12 does not run unphased.)
    let (code, err) = run(
        &d,
        &[
            fixture().to_str().unwrap(),
            "--ihs",
            "--nsl",
            "--unphased",
            "--recommended",
            "--winsize",
            "20000",
            "--out",
            "unph",
        ],
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(
        squash(&err)
            .contains("recommended iHS (unphased) --win-rank mean, nSL (unphased) --win-rank mean"),
        "{err}"
    );
    houki(
        &d,
        &[
            "--ihs",
            "--nsl",
            "--unphased",
            "--win-rank",
            "mean",
            "--winsize",
            "20000",
            "--out",
            "unex",
        ],
    );
    for f in [
        "ihs.out.100bins.norm.20kb.windows",
        "nsl.out.100bins.norm.20kb.windows",
    ] {
        assert!(
            read(&format!("unph.{f}")) == read(&format!("unex.{f}")),
            "{f}"
        );
    }
    // Phased iHS and nSL keep the share.
    houki(
        &d,
        &[
            "--ihs",
            "--nsl",
            "--recommended",
            "--winsize",
            "20000",
            "--out",
            "ph",
        ],
    );
    let ph = record(&d.join("ph.settings.json"));
    assert_eq!(rank(&ph, "ihs").as_deref(), Some("share"));
    assert_eq!(rank(&ph, "nsl").as_deref(), Some("share"));

    // An option given overrides the preset, for every statistic.
    for given in ["share", "mean"] {
        let out = format!("g{given}");
        houki(
            &d,
            &[
                "--ihs",
                "--ihh12",
                "--recommended",
                "--win-rank",
                given,
                "--winsize",
                "20000",
                "--out",
                &out,
            ],
        );
        let r = record(&d.join(format!("{out}.settings.json")));
        assert_eq!(rank(&r, "ihs").as_deref(), Some(given));
        assert_eq!(rank(&r, "ihh12").as_deref(), Some(given));
    }
    let share = read("gshare.ihh12.out.density.norm.20kb.windows");
    houki(
        &d,
        &[
            "--ihh12",
            "--density-norm",
            "--winsize",
            "20000",
            "--out",
            "plain",
        ],
    );
    assert!(share == read("plain.ihh12.out.density.norm.20kb.windows"));
    // Without windows or normalisation there is nothing to rank, and the
    // report does not say the preset changed it.
    for extra in ["--no-windows", "--no-norm"] {
        let (code, err) = run(
            &d,
            &[
                fixture().to_str().unwrap(),
                "--ihh12",
                "--recommended",
                extra,
                "--out",
                "none",
            ],
        );
        assert_eq!(code, Some(0), "{err}");
        assert!(!squash(&err).contains("--win-rank"), "{extra}: {err}");
    }
}

#[test]
fn the_record_of_houki_norm_repeats_the_ranking() {
    // houki norm with a run's norm_args reproduces its ranks, for each
    // measure and statistic. houki norm reads the six decimals of the scan's
    // output, so a rank could move where a window ties its cutoff within
    // that rounding: the ranks are compared, as the existing test does for
    // the scores.
    let d = dir("winrank_norm");
    for (stat, args, norm, perc) in rank_cases(&d) {
        for measure in ["share", "mean", "top"] {
            let run_prefix = format!("own_{measure}");
            let raw = format!("raw_{measure}");
            let extra = ["--win-rank", measure, "--winsize", "20000"];
            houki(&d, &[&args[..], &extra, &["--out", &run_prefix]].concat());
            houki(&d, &[&args[..], &["--no-norm", "--out", &raw]].concat());
            let own = record(&d.join(format!("{run_prefix}.settings.json")));
            let entry = own.at(&["statistics", stat]).unwrap();
            assert_eq!(
                entry.at(&["windows", "win_rank"]).and_then(Value::as_str),
                Some(measure)
            );
            let repeat = strings(entry.get("norm_args"));
            assert_eq!(
                repeat.contains(&"--win-rank".to_string()),
                measure != "share"
            );
            let repeat: Vec<&str> = repeat.iter().map(String::as_str).collect();
            let flag = format!("--{stat}");
            let file = format!("{raw}.{stat}.out");
            let (code, err) = run(
                &d,
                &[
                    &["norm", flag.as_str(), "--files", file.as_str()][..],
                    &repeat[..],
                ]
                .concat(),
            );
            assert_eq!(code, Some(0), "houki norm {repeat:?}: {err}");
            let windows = format!("{norm}.20kb.windows");
            let (head, a) = table(&d.join(format!("{run_prefix}.{windows}")));
            let (_, b) = table(&d.join(format!("{raw}.{windows}")));
            let at: Vec<usize> = perc
                .iter()
                .map(|c| head.iter().position(|h| h == c).unwrap())
                .collect();
            assert_eq!(a.len(), b.len(), "{stat} {measure}");
            for (x, y) in a.iter().zip(&b) {
                // Counts and ranks are those of the run.
                for j in [3].into_iter().chain(at.iter().copied()) {
                    assert_eq!(x[j], y[j], "{stat} {measure}: {} of {x:?}", head[j]);
                }
            }
            // The record houki norm writes names the measure as well.
            let again = record(&d.join(format!("{raw}.{norm}.settings.json")));
            assert_eq!(
                again
                    .at(&["statistics", stat, "windows", "win_rank"])
                    .and_then(Value::as_str),
                Some(measure),
                "{stat}"
            );
        }
    }
}

#[test]
fn win_rank_output_does_not_depend_on_the_thread_count() {
    let d = dir("winrank_threads");
    let mut first: Option<Vec<Vec<u8>>> = None;
    for threads in ["1", "3", "8"] {
        let out = format!("t{threads}");
        houki(
            &d,
            &[
                "--ihs",
                "--nsl",
                "--ihh12",
                "--win-rank",
                "mean",
                "--winsize",
                "20000",
                "--threads",
                threads,
                "--out",
                &out,
            ],
        );
        houki(
            &d,
            &[
                "--ihs",
                "--ihh12",
                "--recommended",
                "--winsize",
                "20000",
                "--threads",
                threads,
                "--out",
                &format!("r{threads}"),
            ],
        );
        let read = |f: String| std::fs::read(d.join(f)).unwrap();
        let got = vec![
            read(format!("{out}.ihs.out.100bins.norm.20kb.windows")),
            read(format!("{out}.nsl.out.100bins.norm.20kb.windows")),
            read(format!("{out}.ihh12.out.norm.20kb.windows")),
            read(format!("r{threads}.ihs.out.100bins.norm.20kb.windows")),
            read(format!("r{threads}.ihh12.out.density.norm.20kb.windows")),
        ];
        match &first {
            None => first = Some(got),
            Some(want) => assert!(&got == want, "{threads} threads differ from 1"),
        }
    }
}

#[test]
fn pops_rank_each_population_by_the_measure() {
    let vcf = std::fs::read_to_string(fixture()).unwrap();
    let d = pops_matches_separate_runs(
        "pops_winrank",
        &vcf,
        &["--ihs", "--ihh12", "--recommended", "--winsize", "20000"],
    );
    for p in ["A", "B", "C"] {
        let r = record(&d.join(format!("multi.{p}.settings.json")));
        for (stat, want) in [("ihs", "share"), ("ihh12", "mean")] {
            assert_eq!(
                r.at(&["statistics", stat, "windows", "win_rank"])
                    .and_then(Value::as_str),
                Some(want),
                "{p} {stat}"
            );
        }
    }
    pops_matches_separate_runs(
        "pops_winrank_mean",
        &vcf,
        &["--ihs", "--nsl", "--win-rank", "mean", "--winsize", "20000"],
    );
}

#[test]
fn saturated_ihh12_windows_are_hinted_at() {
    // With a --win-crit nearly every locus reaches, most windows tie at a
    // share of 1, the cutoff itself: with at least --qbins x 100 ranked
    // windows the run says so for iHH12 and for no other statistic, and not
    // with --recommended, an option given, or another measure. A cutoff of 0
    // (a --win-crit no locus reaches) is no tie to report.
    let d = dir("winrank_hint");
    let vcf = fixture();
    let vcf = vcf.to_str().unwrap();
    let base = [
        "--winsize",
        "5000",
        "--min-snps",
        "2",
        "--qbins",
        "1",
        "--win-crit",
        "0.01",
    ];
    let check = |stats: &[&str], extra: &[&str], out: &str| {
        let (code, err) = run(
            &d,
            &[&[vcf][..], stats, &base, extra, &["--out", out]].concat(),
        );
        assert_eq!(code, Some(0), "{err}");
        squash(&err)
    };
    let hint = "ranked iHH12 windows share their locus-count group's top-1% cutoff, so only 0 \
                are ranked 1 where 1% of them is";
    let err = check(&["--ihs", "--nsl", "--ihh12"], &[], "a");
    assert!(err.contains(hint), "{err}");
    assert!(
        err.contains("docs/setup.md recommends ranking iHH12 windows by their mean score (--win-rank mean, or --recommended)."),
        "{err}"
    );
    assert_eq!(
        err.matches("share their locus-count group").count(),
        1,
        "{err}"
    );
    let err = check(&["--ihs", "--nsl"], &[], "b");
    assert!(!err.contains("locus-count group"), "{err}");
    let (code, err) = run(
        &d,
        &[
            &[vcf, "--ihh12"][..],
            &base[..base.len() - 1],
            &["100", "--out", "z"],
        ]
        .concat(),
    );
    assert_eq!(code, Some(0), "{err}");
    assert!(!err.contains("locus-count group"), "{err}");
    for (extra, name) in [
        (&["--recommended"][..], "c"),
        (&["--win-rank", "share"], "d"),
        (&["--win-rank", "mean"], "e"),
        (&["--no-windows"], "f"),
        (&["--no-norm"], "g"),
    ] {
        // --win-crit is a window option, which --no-windows refuses.
        let stats = ["--ihh12"];
        let (code, err) = run(
            &d,
            &[
                &[vcf][..],
                &stats,
                &base[..if extra == ["--no-windows"] {
                    0
                } else {
                    base.len()
                }],
                extra,
                &["--out", name],
            ]
            .concat(),
        );
        assert_eq!(code, Some(0), "{extra:?}: {err}");
        assert!(!err.contains("locus-count group"), "{extra:?}: {err}");
    }
}

/// Check every window's `peak_pos` against the printed `.norm` file: the
/// first locus, in position order, of the window whose score prints largest
/// (its size, or the score itself for iHH12). Returns the windows with loci.
fn check_peaks(norm: &Path, windows: &Path, stat: &str, what: &str) -> usize {
    // (chromosome, position, the printed score in millionths)
    let text = std::fs::read_to_string(norm).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = head
        .iter()
        .position(|h| *h == format!("norm_{stat}"))
        .unwrap();
    let pos_col = head.iter().position(|h| *h == "pos").unwrap();
    let loci: Vec<(&str, u64, i64)> = lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let digits = f[col].replace('.', "");
            (f[0], f[pos_col].parse().unwrap(), digits.parse().unwrap())
        })
        .collect();
    let (head, rows) = table(windows);
    let at = |name: &str| head.iter().position(|h| h == name).unwrap();
    let (n_col, peak_col) = (at("n_snps"), at("peak_pos"));
    let mut checked = 0;
    for r in &rows {
        let (start, end): (u64, u64) = (r[1].parse().unwrap(), r[2].parse().unwrap());
        let inside: Vec<&(&str, u64, i64)> = loci
            .iter()
            .filter(|l| l.0 == r[0] && (start..=end).contains(&l.1))
            .collect();
        assert_eq!(inside.len().to_string(), r[n_col], "{what}: {r:?}");
        if inside.is_empty() {
            assert_eq!(r[peak_col], "NA", "{what}: {r:?}");
            continue;
        }
        let size = |l: &(&str, u64, i64)| if stat == "ihh12" { l.2 } else { l.2.abs() };
        let best = inside.iter().map(|l| size(l)).max().unwrap();
        let first = inside.iter().find(|l| size(l) == best).unwrap();
        assert_eq!(r[peak_col], first.1.to_string(), "{what}: {r:?}");
        checked += 1;
    }
    checked
}

#[test]
fn the_peak_of_a_window_is_found_in_the_printed_norm_file() {
    // A window's peak is the first locus whose printed score is the largest:
    // read back from the .norm file of a run and of houki norm.
    let d = dir("peaks");
    for (stat, args, norm, _) in rank_cases(&d) {
        let base = [&args[..], &["--winsize", "10000"]].concat();
        houki(&d, &[&base[..], &["--out", "run"]].concat());
        let windows = format!("{norm}.10kb.windows");
        let n = check_peaks(
            &d.join(format!("run.{norm}")),
            &d.join(format!("run.{windows}")),
            stat,
            &format!("{stat} in a run"),
        );
        assert!(n > 10, "{stat}: {n} windows");
        // houki norm on the same scores, written without normalisation.
        houki(&d, &[&args[..], &["--no-norm", "--out", "raw"]].concat());
        let flag = format!("--{stat}");
        let file = format!("raw.{stat}.out");
        let (code, err) = run(
            &d,
            &[
                "norm",
                flag.as_str(),
                "--files",
                file.as_str(),
                "--winsize",
                "10000",
            ],
        );
        assert_eq!(code, Some(0), "{err}");
        check_peaks(
            &d.join(format!("raw.{norm}")),
            &d.join(format!("raw.{windows}")),
            stat,
            &format!("{stat} in houki norm"),
        );
    }
    // Scores that differ by less than a printed digit: 3,000 loci whose
    // scores are one millionth apart, and a few very large ones in the first
    // window, so that after standardising hundreds of loci in the others
    // print alike.
    for (stat, header, plain) in [
        ("ihh12", "chr\tid\tpos\tfreq\tihh12", 5),
        ("ihs", "chr\tid\tpos\tfreq\tihh1\tihh0\tihs", 7),
    ] {
        let mut text = format!("{header}\n");
        for j in 0..3000u64 {
            let big = j < 20;
            let x = if big {
                1000.0 + j as f64 / 7.0
            } else {
                5.0 + ((j * 7919) % 3000) as f64 * 1e-6
            };
            let mut f = vec!["1".to_string(), j.to_string(), (1 + j * 20).to_string()];
            f.push("0.3".into());
            f.extend(std::iter::repeat_n("1".to_string(), plain - 5));
            f.push(format!("{x:.6}"));
            text += &(f.join("\t") + "\n");
        }
        let input = format!("close.{stat}.out");
        std::fs::write(d.join(&input), text).unwrap();
        let flag = format!("--{stat}");
        let bins: &[&str] = if stat == "ihs" { &["--bins", "1"] } else { &[] };
        let (code, err) = run(
            &d,
            &[
                &["norm", &flag, "--files", &input, "--winsize", "10000"][..],
                bins,
            ]
            .concat(),
        );
        assert_eq!(code, Some(0), "{err}");
        let norm = if stat == "ihh12" {
            "norm".to_string()
        } else {
            "1bins.norm".to_string()
        };
        let n = check_peaks(
            &d.join(format!("{input}.{norm}")),
            &d.join(format!("{input}.{norm}.10kb.windows")),
            stat,
            &format!("{stat}, scores a millionth apart"),
        );
        assert!(n >= 5, "{stat}: {n} windows");
    }
}

/// The same table twice, but for the last printed digits: `houki norm` reads
/// scores of six decimals, where a whole run normalises them unrounded.
fn assert_same_table(a: &Path, b: &Path) {
    let read = |p: &Path| std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p:?}: {e}"));
    let (x, y) = (read(a), read(b));
    assert!(x.lines().count() > 10, "{a:?} has no rows");
    assert_eq!(x.lines().count(), y.lines().count(), "{a:?} {b:?}");
    for (l, m) in x.lines().zip(y.lines()) {
        let (f, g): (Vec<&str>, Vec<&str>) = (l.split('\t').collect(), m.split('\t').collect());
        assert_eq!(f.len(), g.len(), "{a:?}: {l} and {m}");
        for (u, v) in f.iter().zip(&g) {
            let near = || matches!((u.parse::<f64>(), v.parse::<f64>()), (Ok(u), Ok(v)) if (u - v).abs() < 2e-5);
            assert!(u == v || near(), "{a:?}: {l} and {m}");
        }
    }
}

/// A split run of a --recommended scan, normalised with `houki norm
/// --recommended`, writes what the whole run writes: for iHH12 and unphased
/// iHS and nSL, whose normalisation the preset sets, and for phased iHS,
/// whose it does not.
#[test]
fn houki_norm_recommended_splits_a_run_as_a_whole_one() {
    for (name, stat, unphased, applied, by_hand) in [
        (
            "ihh12",
            "ihh12",
            false,
            "iHH12 --density-norm, iHH12 --win-rank mean",
            &["--density-norm", "--win-rank", "mean"][..],
        ),
        (
            "uihs",
            "ihs",
            true,
            "iHS (unphased) --win-rank mean",
            &["--win-rank", "mean"],
        ),
        (
            "unsl",
            "nsl",
            true,
            "nSL (unphased) --win-rank mean",
            &["--win-rank", "mean"],
        ),
        (
            "ihs",
            "ihs",
            false,
            "nothing for these statistics and options",
            &[],
        ),
    ] {
        let d = dir(&format!("norm_rec_{name}"));
        let (whole, split, hand) = (d.join("whole"), d.join("split"), d.join("hand"));
        for x in [&whole, &split, &hand] {
            std::fs::create_dir_all(x).unwrap();
        }
        let flag = format!("--{stat}");
        let mut scan = vec![flag.as_str(), "--recommended", "--out", "p"];
        if unphased {
            scan.push("--unphased");
        }
        houki(&whole, &scan);
        let raw = format!("p.{stat}.out");
        let norm = |x: &Path, extra: &[&str]| {
            houki(x, &[&scan[..], &["--no-norm"]].concat());
            let args = [&["norm", &flag, "--files", &raw][..], extra].concat();
            let (code, err) = run(x, &args);
            assert_eq!(code, Some(0), "{err}");
            squash(&err)
        };
        let err = norm(&split, &["--recommended"]);
        assert!(
            err.contains(&format!("recommended {applied}")),
            "{name}: {err}"
        );
        assert!(!err.contains("The scan was made with"), "{name}: {err}");
        norm(&hand, by_hand);

        let outputs = |x: &Path| -> Vec<String> {
            files(x)
                .into_iter()
                .filter(|f| f.ends_with(".norm") || f.ends_with(".windows"))
                .collect()
        };
        let written = outputs(&whole);
        assert_eq!(written.len(), 2, "{name}: {written:?}");
        assert_eq!(written, outputs(&split), "{name}");
        for f in &written {
            assert_same_table(&whole.join(f), &split.join(f));
            // The preset and its entries given by hand: the same bytes.
            let read = |x: &Path| std::fs::read(x.join(f)).unwrap();
            assert_eq!(read(&split), read(&hand), "{name} {f}");
        }
        let normed = written.iter().find(|f| f.ends_with(".norm")).unwrap();
        let a = record(&whole.join("p.settings.json"));
        let b = record(&split.join(format!("{normed}.settings.json")));
        for part in ["norm", "windows", "norm_args"] {
            let at = ["statistics", stat, part];
            assert!(a.at(&at).is_some(), "{name} {part}");
            assert_eq!(a.at(&at), b.at(&at), "{name} {part}");
        }
    }
}

#[test]
fn houki_norm_recommended_yields_to_the_options_given() {
    let d = dir("norm_rec_given");
    let scan = ["--ihh12", "--recommended", "--no-norm", "--out", "p"];
    houki(&d, &scan);
    let norm = |extra: &[&str]| {
        let base = ["norm", "--ihh12", "--files", "p.ihh12.out", "--recommended"];
        let (code, err) = run(&d, &[&base[..], extra].concat());
        assert_eq!(code, Some(0), "{extra:?}: {err}");
        squash(&err)
    };
    let err = norm(&["--win-rank", "share"]);
    assert!(err.contains("recommended iHH12 --density-norm "), "{err}");
    let r = record(&d.join("p.ihh12.out.density.norm.settings.json"));
    let at = |part: &str, key: &str| r.at(&["statistics", "ihh12", part, key]).cloned();
    assert_eq!(at("windows", "win_rank"), Some(Value::from("share")));
    assert_ne!(at("norm", "density_norm"), Some(Value::from(false)));

    // Without windows there is nothing to rank.
    for f in files(&d) {
        if f.ends_with(".windows") {
            std::fs::remove_file(d.join(f)).unwrap();
        }
    }
    let err = norm(&["--no-windows"]);
    assert!(err.contains("recommended iHH12 --density-norm "), "{err}");
    assert!(!files(&d).iter().any(|f| f.ends_with(".windows")));
}

#[test]
fn houki_norm_says_when_the_scans_preset_is_missing() {
    let d = dir("norm_rec_hint");
    houki(
        &d,
        &[
            "--ihh12",
            "--ihs",
            "--recommended",
            "--no-norm",
            "--out",
            "p",
        ],
    );
    houki(
        &d,
        &[
            "--ihs",
            "--nsl",
            "--unphased",
            "--recommended",
            "--no-norm",
            "--out",
            "u",
        ],
    );
    houki(&d, &["--ihh12", "--no-norm", "--out", "plain"]);
    let norm = |stat: &str, file: &str, extra: &[&str]| {
        let flag = format!("--{stat}");
        let (code, err) = run(&d, &[&["norm", &flag, "--files", file][..], extra].concat());
        assert_eq!(code, Some(0), "{err}");
        squash(&err)
    };
    let said = "The scan was made with --recommended, which also sets";
    let apply = "houki norm --recommended applies";
    let err = norm("ihh12", "p.ihh12.out", &[]);
    let want = format!(
        "{said} --density-norm and --win-rank mean when iHH12 is normalised. {apply} them."
    );
    assert!(err.contains(&want), "{err}");
    let want = format!("{said} --win-rank mean when iHS (unphased) is normalised. {apply} it.");
    let err = norm("ihs", "u.ihs.out", &[]);
    assert!(err.contains(&want), "{err}");
    let err = norm("nsl", "u.nsl.out", &[]);
    assert!(err.contains("when nSL (unphased) is normalised."), "{err}");
    // What is missing only.
    let err = norm("ihh12", "p.ihh12.out", &["--density-norm"]);
    let want = format!("{said} --win-rank mean when iHH12 is normalised.");
    assert!(err.contains(&want), "{err}");
    let err = norm("ihh12", "p.ihh12.out", &["--no-windows"]);
    let want = format!("{said} --density-norm when iHH12 is normalised.");
    assert!(err.contains(&want), "{err}");

    for (stat, file, extra) in [
        ("ihh12", "p.ihh12.out", &["--recommended"][..]),
        (
            "ihh12",
            "p.ihh12.out",
            &["--density-norm", "--win-rank", "mean"],
        ),
        (
            "ihh12",
            "p.ihh12.out",
            &["--density-norm", "--win-rank", "share"],
        ),
        ("ihs", "p.ihs.out", &[]),
        ("ihs", "u.ihs.out", &["--win-rank", "mean"]),
        ("ihh12", "plain.ihh12.out", &[]),
    ] {
        let err = norm(stat, file, extra);
        assert!(!err.contains(said), "{file} {extra:?}: {err}");
    }

    // Without a record nothing says whether iHS files are of an unphased
    // scan, so the preset cannot set their ranking, and the report says so.
    let unknown = "No settings record says whether these files are of an unphased scan";
    let err = norm("ihs", "u.ihs.out", &["--recommended"]);
    assert!(!err.contains(unknown), "{err}");
    std::fs::remove_file(d.join("u.settings.json")).unwrap();
    let err = norm("ihs", "u.ihs.out", &["--recommended"]);
    assert!(err.contains(unknown), "{err}");
    assert!(
        err.contains("recommended nothing for these statistics"),
        "{err}"
    );
    let err = norm("ihs", "u.ihs.out", &["--recommended", "--win-rank", "mean"]);
    assert!(!err.contains(unknown), "{err}");
}
