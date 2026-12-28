#!/usr/bin/env python3
"""Self-test of the evaluation of the simulated-null script
(prototype/evaluation/simnull_eval.py): that it scans a panel and runs
scripts/simnull.py as a user would, that both stages resume, and that its
report and metrics hold the cutoffs and the real windows above them. Runs in
`make test-eval`, in under a minute.

    python3 -I prototype/evaluation/test_simnull_eval.py [BINARY]
"""

import json
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]

sys.path.insert(0, str(ROOT / "prototype" / "evaluation"))

import simnull_eval as E  # noqa: E402
import test_simnull as T  # noqa: E402


def a_case_of_every_kind_is_declared():
    every = E.cases()
    assert {s["kind"] for s in every.values()} == {"scan", "null"}
    # Every null case that names a real scan names one that is declared.
    for name, spec in every.items():
        if spec["kind"] == "null" and spec.get("real"):
            assert every[spec["real"]]["kind"] == "scan", name
            assert "--stats" in spec["args"], name
    # The two ways into the same human model must differ only in that way.
    a, b = (every[f"human_xp_{k}"]["args"] for k in ("profile", "stdpopsim"))
    assert a[:a.index("--profile")] == b[:b.index("--stdpopsim")]


def every_v3_null_is_paired_with_a_scan_read_as_it_is():
    """A cutoff is comparable only with scores measured the same way, so a null
    that scores its regions on the map belongs with a panel scan that had
    --map, and one that scores in base pairs with a scan that had none. The
    v2_ cases were run before the script could read base pairs and are left as
    they were."""
    every = E.cases()
    for name, spec in every.items():
        if not name.startswith("v3_") or not spec.get("real"):
            continue
        on_map = "--scans-use-map" in spec["args"]
        scan_map = "--map" in every[spec["real"]]["args"]
        assert on_map == scan_map, f"{name} scores {'on the map' if on_map else 'in base pairs'}"
        # --map-floor needs a map: houki refuses it in base pairs.
        if "--map-floor 0.05" in spec["args"]:
            assert on_map, name


def the_stages_run_a_small_case_and_resume(binary):
    """One panel scanned and one null of two short regions, from the module's
    own stages, then the report and the metrics they write."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        T.panel_vcf(vcf, n=20, rows=3000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(T.CONST)
        root = d / "root"
        scan = {"kind": "scan", "vcf": str(vcf), "args": ["--ihs"]}
        null = {"kind": "null", "real": "panel",
                "args": ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                         "--rec", "1e-8", "--stats", "ihs", "--replicates", "2",
                         "--length", "1000000", "--seed", "17"]}
        E.run_one(root, binary, "panel", scan, 2)
        assert (root / "real/panel/panel.ihs.out").exists()
        assert "--ihs" in (root / "real/panel/scan.log").read_text()
        E.run_one(root, binary, "small", null, 2)
        for name in ("cutoffs.tsv", "windows.tsv", "params.json", "seconds.txt", "command.txt"):
            assert (root / "small" / name).exists(), name
        # A second call leaves the output alone.
        before = (root / "small/cutoffs.tsv").stat().st_mtime_ns
        E.run_one(root, binary, "small", null, 2)
        assert (root / "small/cutoffs.tsv").stat().st_mtime_ns == before
        cut = E.read_cutoffs(root / "small/cutoffs.tsv")
        assert cut[("ihs", "locus", "score", 0.01)][0] > 1.5
        wins = E.read_windows(root / "small/windows.tsv")
        for measure in ("extreme_share", "max_score", "mean_score"):
            assert ("ihs", measure) in wins, sorted(wins)
            assert all(0 < p <= 1 for p in wins[("ihs", measure)]), measure
        E.evaluate(root, "a test")
        report = (root / "report.md").read_text()
        assert report.startswith("# a test") and "## small" in report
        assert "1% cutoff" in report and "Real windows" in report
        metrics = (root / "metrics.csv").read_text().splitlines()
        assert metrics[0].startswith("case,statistic") and len(metrics) > 2
        assert any(r.startswith("small,ihs,locus,score,0.01,") for r in metrics)
        shares = (root / "windows.csv").read_text().splitlines()
        assert any(r.startswith("small,ihs,max_score,0.01,") for r in shares)


def the_raw_measures_are_read_per_statistic():
    """The fit table compares the median of each statistic's raw measure on
    both sides, so it has to read the right columns of each output."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        # iHS: the two iHH columns are 4 and 5, so their sum is 3 + 7 = 10.
        (d / "a.ihs.out").write_text(
            "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n"
            "1\t1\t100\t0.5\t3\t7\t0.1\n1\t2\t200\t0.5\t5\t5\t0.0\n")
        assert E.raw_median([str(d / "a.ihs.out")], "ihs") == 10.0
        # H12 is the window value itself, column 5.
        (d / "a.h12.out").write_text(
            "chr\tstart\tend\thaplotypes\th1\th12\th123\th2_h1\n"
            "1\t1\t100\t98\t0.01\t0.25\t0.3\t0.9\n")
        assert E.raw_median([str(d / "a.h12.out")], "h12") == 0.25
        # iHH12 is one column, and an empty list says nothing.
        (d / "a.ihh12.out").write_text(
            "chr\tid\tpos\tfreq\tihh12\n1\t1\t100\t0.5\t0.04\n")
        assert E.raw_median([str(d / "a.ihh12.out")], "ihh12") == 0.04
        assert E.raw_median([], "ihs") is None
    # Every pair the table reports names a case that is declared.
    every = E.cases()
    for _, null, real in E.FIT_PAIRS:
        assert null in every, null
        assert real.split("/")[1] in every, real


def the_moments_are_taken_per_frequency_bin():
    """The spread table standardises a panel on its null's mean and standard
    deviation bin by bin, so a locus has to land in its own bin and a bin
    with too few loci has to say nothing."""
    import numpy as np

    freq = np.array([0.051, 0.055, 0.059, 0.31, 0.999, 1.0])
    x = np.array([1.0, 2.0, 3.0, 7.0, 4.0, 6.0])
    b, mean, sd = E.bin_moments(freq, x, bins=100, least=2)
    assert list(b) == [5, 5, 5, 31, 99, 99]
    assert mean[5] == 2.0 and abs(sd[5] - (2 / 3) ** 0.5) < 1e-12
    assert mean[99] == 5.0 and sd[99] == 1.0
    # One locus is fewer than two, and an empty bin holds none.
    assert np.isnan(mean[31]) and np.isnan(sd[0])


def the_report_names_the_share_of_rows():
    """The script drops whole rows, so params.json carries only missing_rows,
    and such a case reports the share of rows alone. A phasing case scatters
    missing genotypes, and its share is named too, under either spelling: the
    stored cases carry the older key `missing`."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        settings = {"replicates": 2, "length": 1000000, "model": "const", "seed": 17,
                    "error_rate": 0.002, "missing_rows": 0.0787, "thin": True}
        rows_only = "errors 0.002, missing 0.0787 of rows, thinning True, phaser no"
        both = ("errors 0.002, missing 0.0787 of rows and 0.0178 of genotypes, "
                "thinning True, phaser no")
        want = {"now": rows_only, "before": both, "phased": both}
        for name, extra in (("now", {}), ("before", {"missing": 0.0178}),
                            ("phased", {"missing_genotypes": 0.0178})):
            case = d / name
            case.mkdir()
            (case / "cutoffs.tsv").write_text(
                "statistic\tlevel\tmeasure\trate\tcutoff\tse\tn\n"
                "ihs\tlocus\tscore\t0.01\t2.75\t0.22\t1000\n"
                "ihs\tlocus\tscore\t0.001\t3.75\t0.33\t1000\n")
            (case / "params.json").write_text(json.dumps(
                {"settings": {**settings, **extra}}))
        E.evaluate(d, "a test")
        report = (d / "report.md").read_text()
        said, name = {}, None
        for ln in report.splitlines():
            if ln.startswith("## "):
                name = ln[3:]
            elif ln.startswith("errors "):
                said[name] = ln
        assert said == want, said


def a_timed_run_starts_from_a_flushed_disk():
    """A timed case is timed like every other timing script of the
    repository. Nothing is run or timed here."""
    calls: list = []
    real_run, machine = E.subprocess.run, getattr(E, "machine", None)
    flush = machine.flush_disk if machine else None

    def fake_run(cmd, **kw):
        calls.append("run")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    E.subprocess.run = fake_run
    if machine:
        machine.flush_disk = lambda: calls.append("flush")
    try:
        with tempfile.TemporaryDirectory() as d:
            for timed, want in ((True, ["flush", "run"]), (False, ["run"])):
                calls.clear()
                E.null_case(pathlib.Path(d), "houki", f"c{timed}", {"args": []}, 1, timed=timed)
                assert calls == want, (timed, calls)
    finally:
        E.subprocess.run = real_run
        if machine:
            machine.flush_disk = flush


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    tests = [
        a_case_of_every_kind_is_declared,
        every_v3_null_is_paired_with_a_scan_read_as_it_is,
        the_raw_measures_are_read_per_statistic,
        the_moments_are_taken_per_frequency_bin,
        the_report_names_the_share_of_rows,
        a_timed_run_starts_from_a_flushed_disk,
        lambda: the_stages_run_a_small_case_and_resume(binary),
    ]
    for t in tests:
        t()
    print(f"OK: {len(tests)} simnull evaluation tests passed")


if __name__ == "__main__":
    main()
