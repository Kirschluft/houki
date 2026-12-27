#!/usr/bin/env python3
"""Self-test of the simulated-null script (scripts/simnull.py): what it reads
from a VCF, its error and thinning models, the messages it gives, --dry-run,
the parameter round trip, and one small run from end to end. Runs in
`make test-eval`, in under a minute.

    python3 -I prototype/evaluation/test_simnull.py [BINARY]
"""

import importlib.util
import json
import pathlib
import shlex
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "simnull.py"

import numpy as np  # noqa: E402


def load():
    spec = importlib.util.spec_from_file_location("simnull", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S = load()

# A constant size of 10,000, the cheapest model that still gives loci.
CONST = """
time_units: generations
demes:
  - name: A
    epochs:
      - {start_size: 10000}
"""
# Two demes that never meet: msprime cannot finish such a model, which the
# pilot has to catch.
TWO = """
time_units: generations
demes:
  - name: A
    epochs:
      - {start_size: 10000}
  - name: B
    epochs:
      - {start_size: 10000}
"""
SPLIT = """
time_units: generations
demes:
  - name: ANC
    epochs:
      - {start_size: 10000, end_time: 2000}
  - name: A
    ancestors: [ANC]
    epochs:
      - {start_size: 10000}
  - name: B
    ancestors: [ANC]
    epochs:
      - {start_size: 10000}
"""


def panel_vcf(path: pathlib.Path, n: int = 12, rows: int = 2000, missing: float = 0.01,
              gq: tuple = (99, 99, 99, 50, 30, 20), chroms: tuple = ("1",)) -> None:
    """A small phased VCF with GQ and some missing genotypes, `rows` on each
    chromosome."""
    rng = np.random.default_rng(5)
    head = ("##fileformat=VCFv4.2\n"
            + "".join(f"##contig=<ID={c},length=2000000>\n" for c in chroms)
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n"
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(f"s{i}" for i in range(n)))
    lines = []
    for chrom in chroms:
        for k in range(rows):
            cells = []
            for _ in range(n):
                a, b = rng.integers(0, 2, 2)
                q = int(rng.choice(gq))
                cells.append(f".|.:{q}" if rng.random() < missing else f"{a}|{b}:{q}")
            lines.append(f"{chrom}\t{1 + k * 500}\t.\tA\tT\t.\tPASS\t.\tGT:GQ\t"
                         + "\t".join(cells))
    path.write_text(head + "\n" + "\n".join(lines) + "\n")


def run(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True)


def the_vcf_gives_the_panel_its_errors_and_density():
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, missing=0.02, gq=(20, 20, 40, 40))
        facts = S.vcf_facts(str(vcf), None, "1")
        assert facts["samples"] == [f"s{i}" for i in range(12)], facts["samples"]
        # GQ 20 and 40 mean 1% and 0.01% wrong, so the mean is about 0.5%.
        assert abs(facts["gq_error"] - 0.00505) < 5e-4, facts["gq_error"]
        assert abs(facts["missing"] - 0.02) < 0.004, facts["missing"]
        # A row survives 12 genotypes at 2% each with probability 0.98^12, so
        # about 21.5% of the rows hold a missing genotype, and the density of
        # the rows houki keeps is that much lower.
        assert abs(facts["missing_rows"] - (1 - 0.98 ** 12)) < 0.03, facts["missing_rows"]
        # The density of the rows houki keeps is lower by that share. The
        # reading can stop inside a bin, whose counts are left out, so the
        # two agree closely rather than exactly.
        kept = sum(facts["density_complete"]) / sum(facts["density"])
        assert abs(kept - (1 - facts["missing_rows"])) < 0.05, kept
        # 2,000 rows every 500 bp: 20 loci per 10 kb bin, almost all common.
        density = np.array(facts["density"])
        assert len(density) == 99 and density.sum() > 1900, (len(density), density.sum())
        assert density.max() <= 20 and density.min() >= 15, (density.min(), density.max())
        # The stretch the facts come from is reported, not guessed at.
        assert facts["first_bp"] == 1 and facts["last_bp"] == 1 + 1999 * 500, facts
        assert facts["rows_read"] == 2000 and facts["rows_total"] == 0, facts
        # A sample list picks the panel's size; an unknown one is an error.
        (d / "pop.txt").write_text("s0\ns1\n# a comment\ns9\n")
        assert S.pop_size(str(d / "pop.txt"), facts["samples"]) == 3
        (d / "other.txt").write_text("x1\n")
        try:
            S.pop_size(str(d / "other.txt"), facts["samples"])
        except S.Fail as e:
            assert "is in the VCF" in str(e), e
        else:
            raise AssertionError("an unknown sample list should fail")


def the_default_chromosome_is_one_that_has_rows():
    """A VCF cut to one chromosome keeps the whole contig list in its header,
    so the default is read from the rows, not from the header."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=20)
        text = vcf.read_text().replace("##contig=<ID=1,length=2000000>",
                                       "##contig=<ID=0,length=10>\n##contig=<ID=1,length=2000000>")
        vcf.write_text(text)
        assert S.vcf_chroms(str(vcf)) == ["1"], S.vcf_chroms(str(vcf))


def genotype_errors_and_missing_calls_hit_their_rate():
    rng = np.random.default_rng(1)
    a = rng.integers(0, 2, (4000, 50)).astype(np.int8)
    b = rng.integers(0, 2, (4000, 50)).astype(np.int8)
    out_a, out_b = S.inject_errors(a, b, 0.05, 0.02, rng)
    gone = out_a < 0
    assert abs(gone.mean() - 0.02) < 0.004, gone.mean()
    assert np.array_equal(gone, out_b < 0)  # a missing genotype loses both alleles
    before, after = (a + b)[~gone], (out_a + out_b)[~gone]
    changed = (before != after).mean()
    # Two thirds of the wrong genotypes change the dose by one, a third by
    # two, and every wrong genotype differs from the true one.
    assert abs(changed - 0.05 / 0.98) < 0.006, changed
    # Phase is untouched where the genotype is: the same alleles come back.
    kept = (before == after) & (before == 1)
    assert kept.sum() > 1000
    assert np.array_equal(out_a[~gone][kept], a[~gone][kept])
    # With no errors nothing moves at all.
    c, e = S.inject_errors(a, b, 0.0, 0.0, rng)
    assert np.array_equal(c, a) and np.array_equal(e, b)


def a_region_is_drawn_where_the_panel_holds_loci():
    """A chromosome holds sequence with no locus at all, an arm or a
    centromere. A simulated region drawn there would be thinned away to
    nothing, so the stretch of the density is drawn in proportion to the loci
    it holds."""
    rng = np.random.default_rng(1)
    counts = np.r_[np.zeros(500, int), np.full(500, 30)]  # half of it empty
    picks = [S.pick_stretch(counts, 100, rng) for _ in range(500)]
    assert min(picks) >= 400, min(picks)   # no region lies wholly in the hole
    assert max(picks) < len(counts), max(picks)
    # A profile of nothing but holes is an error, not an empty scan.
    try:
        S.pick_stretch(np.zeros(100, int), 10, rng)
    except S.Fail as e:
        assert "no locus at MAF" in str(e), e
    else:
        raise AssertionError("an empty density should be refused")


def thinning_follows_the_panels_density():
    rng = np.random.default_rng(2)
    pos = np.arange(1, 100_001, 10)  # 10,000 rows over 100 kb, 1,000 per bin
    g = rng.integers(0, 2, (len(pos), 40)).astype(np.int8)
    g[::10] = 0
    g[::10, 0] = 1  # every tenth row is rare, and houki drops it by --maf
    density = [3] * 10  # the panel has three common loci per 10 kb
    keep = S.thin_to_density(pos, g, density, rng)
    f = g.mean(axis=1)
    common = (f >= 0.05) & (f <= 0.95)
    per_bin = np.bincount((pos[keep & common] // S.BIN), minlength=10)
    assert (per_bin == 3).all(), per_bin
    assert keep[~common].all()  # rare rows are left to houki
    # An empty density profile keeps everything.
    assert S.thin_to_density(pos, g, [], rng).all()


def sim_density(vcf: pathlib.Path, maf: float) -> np.ndarray:
    """The scored rows per 10 kb of a simulated region's VCF: the rows whose
    alternate allele frequency lies between `maf` and 1 - maf, which are the
    ones houki scores at that --maf."""
    at, keep = [], []
    for line in vcf.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        alleles = [a for cell in f[9:] for a in cell.split(":")[0].replace("|", "/").split("/")]
        called = [a for a in alleles if a != "."]
        if not called:
            continue
        freq = sum(a == "1" for a in called) / len(called)
        at.append(int(f[1]))
        keep.append(maf <= freq <= 1 - maf and len(called) == len(alleles))
    b = np.array(at, dtype=np.int64) // S.BIN
    return np.bincount(b[np.array(keep, dtype=bool)], minlength=int(b.max()) + 1)


def the_thinning_follows_the_scans_own_maf(binary):
    """The --maf of --houki-args decides which rows count as kept, on both
    sides. Scanned at --maf 0.01, houki scores the simulated singletons too,
    so thinning must count the panel's loci and keep the region's rows at
    0.01, or the regions come out denser than the data."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=2000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        out = d / "null"
        r = run(["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                 "--rec", "1e-8", "--stats", "ihs", "--out", str(out), "--houki", binary,
                 "--length", "1000000", "--replicates", "1", "--seed", "17", "--threads", "1",
                 "--thin", "--keep-vcf", "--houki-args", "--maf 0.01"])
        assert r.returncode == 0, r.stderr
        # The panel holds 2,000 rows every 500 bp, all of them common: twenty
        # loci per 10 kb at either threshold.
        panel = np.array(S.vcf_facts(str(vcf), None, "1", maf=0.01)["density"])
        assert abs(np.median(panel) - 20) <= 1, np.median(panel)
        got = sim_density(next((out / "sim").glob("r0000.vcf")), 0.01)
        assert abs(np.median(got) - np.median(panel)) <= 3, (np.median(got), np.median(panel))
        # The run says which threshold it counted at.
        assert "MAF >= 0.01" in r.stderr and "MAF >= 0.05" not in r.stderr, r.stderr


def the_default_maf_changes_nothing(binary):
    """houki's own default is 0.05, so naming it in --houki-args must give the
    same null as leaving it out."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=400, missing=0.01, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--stats", "ihs", "--houki", binary, "--length", "1000000",
                "--replicates", "2", "--seed", "23", "--threads", "2"]
        cuts = []
        for name, extra in (("plain", []), ("named", ["--houki-args", "--maf 0.05"])):
            r = run(base + ["--out", str(d / name)] + extra)
            assert r.returncode == 0, (name, r.stderr)
            cuts.append([ln for ln in (d / name / "cutoffs.tsv").read_text().splitlines()
                         if not ln.startswith("#")])
        assert cuts[0] == cuts[1], "naming the default --maf moved the cutoffs"


def rare_sites_kept_in_the_panel_need_no_thinning(binary):
    """--keep-low-freq leaves the rare sites in the panel, which the density
    this script counts cannot represent: it counts only the scored rows. With
    thinning that is refused; with --no-thin it changes nothing."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=300)
        (d / "const.yaml").write_text(CONST)
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--stats", "ihs", "--out", str(d / "out"), "--houki", binary,
                "--length", "1000000", "--dry-run", "--houki-args=--keep-low-freq"]
        r = run(base + ["--thin"])
        assert r.returncode == 2, r.stdout
        assert "--keep-low-freq" in r.stderr and "--no-thin" in r.stderr, r.stderr
        r = run(base + ["--no-thin"])
        assert r.returncode == 0, r.stderr
        # And a --maf outside houki's own range stops the run.
        for bad in ("--maf 0.7", "--maf=-0.1", "--maf x"):
            r = run(["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                     "--rec", "1e-8", "--stats", "ihs", "--out", str(d / "out"),
                     "--houki", binary, "--dry-run", f"--houki-args={bad}"])
            assert r.returncode == 2, (bad, r.stdout)
            assert "--maf" in r.stderr and "0.5" in r.stderr, (bad, r.stderr)


def windows_without_a_score_are_left_out(binary):
    """houki writes a window with too few loci as not ranked, with NA in
    place of its scores. The XP statistics name that column after the panel,
    so both namings must be recognised."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        one = d / "ihs.windows"
        one.write_text(
            "chr\tstart\tend\tn_snps\tfrac_extreme\tperc\tscore\n"
            "1\t1\t100000\t500\t0.10\t1\t3.5\n"
            "1\t100001\t200000\t0\t-1\t-1\tNA\n")
        w = S.window_values(one, "ihs")
        assert w["n"] == 1 and list(w["max_score"]) == [3.5], w
        assert list(w["extreme_share"]) == [0.10], w
        xp = d / "xpehh.windows"
        xp.write_text(
            "chr\tstart\tend\tn_snps\tfrac_top\tperc_top\ttop_score\tbottom_score\n"
            "1\t1\t100000\t700\t0.02\t1\t2.4\t-1.7\n"
            "1\t100001\t200000\t0\t-1\t-1\tNA\tNA\n")
        w = S.window_values(xp, "xpehh")
        assert w["n"] == 1 and list(w["max_score"]) == [2.4], w


def the_options_of_the_real_scan_are_split(binary):
    scan, norm = S.split_args(binary, "--cutoff 0.05 --unphased --winsize 200000 --qbins 5")
    assert scan == ["--cutoff", "0.05", "--unphased", "--winsize", "200000", "--qbins", "5"]
    assert norm == ["--winsize", "200000", "--qbins", "5"], norm
    for bad, says in (("--pop x.txt", "--pop"), ("--out x", "the script names"),
                      ("--threads 4", "--threads")):
        try:
            S.split_args(binary, bad)
        except S.Fail as e:
            assert says in str(e), (bad, e)
        else:
            raise AssertionError(f"{bad} should not be allowed in --houki-args")
    # A scan takes the bins beside iHH12 and the density beside iHS, and
    # `houki norm` refuses both: each statistic gets only its own.
    _, norm = S.split_args(binary, "--bins 50 --crit-val 3 --density-norm --bin-width=0.02")
    assert S.norm_args(norm, "ihs") == ["--bins", "50", "--crit-val", "3", "--bin-width=0.02"]
    assert S.norm_args(norm, "ihh12") == ["--crit-val", "3", "--density-norm"]
    assert S.norm_args(norm, "xpehh") == ["--crit-val", "3"]
    # A description that starts with an option's name is not that option.
    _, norm = S.split_args(binary, "--density-norm --bins 50")
    assert norm == ["--density-norm", "--bins", "50"], norm


def options_at_their_defaults_are_left_out(binary):
    """What is left of a record's `norm_args` means the same to `houki norm`."""
    def left(args):
        return " ".join(S.without_defaults(args.split(), binary))

    assert left("--bins 100 --crit-val 2 --norm-by genome --win-offset 0") == ""
    assert left("--bins 100 --bin-mode count --crit-percent 0.01 --norm-center median "
                "--norm-scale sd") == "--bin-mode count --crit-percent 0.01 --norm-center median"
    assert left("--bins=100 --bins=50") == "--bins=100 --bins=50"
    assert left("--density-norm --density-window 500000 --no-windows") == (
        "--density-norm --no-windows")
    # The step is the window's length unless it is given.
    assert left("--winsize 100000 --win-step 100000") == ""
    assert left("--winsize 50000 --win-step 50000") == "--winsize 50000"
    assert left("--winsize 50000 --win-step 100000") == "--winsize 50000 --win-step 100000"
    assert left("--winsize 100000 --win-step 50000") == "--win-step 50000"
    # An option the help gives no default for, or does not have, stays.
    assert left("--win-crit 2 --new 3 --qbins 10") == "--win-crit 2 --new 3"


def the_panel_is_read_from_stretches_along_the_chromosome(binary):
    """Coverage, density and missing calls vary along a chromosome, so an
    indexed VCF is read in stretches spread over its rows. Here the first
    tenth of the rows is full of missing calls and low quality and the rest is
    clean, so reading only the start gives the wrong rates."""
    import subprocess as sp

    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        head = ("##fileformat=VCFv4.2\n##contig=<ID=1,length=10000000>\n"
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n"
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(f"s{i}" for i in range(10)))
        rng = np.random.default_rng(7)
        lines = []
        for at in range(1, 10_000_000, 1000):  # one row per kb, ten per bin
            dirty = at < 1_000_000           # the first tenth of the rows
            cells = []
            for _ in range(10):
                if dirty and rng.random() < 0.10:
                    cells.append(".|.:20")
                else:
                    cells.append(f"{rng.integers(0, 2)}|{rng.integers(0, 2)}:"
                                 + ("20" if dirty else "60"))
            lines.append(f"1\t{at}\t.\tA\tT\t.\tPASS\t.\tGT:GQ\t" + "\t".join(cells))
        raw = d / "panel.vcf"
        raw.write_text(head + "\n" + "\n".join(lines) + "\n")
        gz = d / "panel.vcf.gz"
        with open(gz, "wb") as fh:
            sp.run(["bgzip", "-c", str(raw)], stdout=fh, check=True)
        sp.run(["tabix", "-p", "vcf", str(gz)], check=True)
        # A budget of a tenth of the rows: read from the start alone, as an
        # unindexed file is read, it sees nothing but the dirty tenth.
        budget, S.MAX_ROWS = S.MAX_ROWS, 1000
        try:
            start = S.vcf_facts(str(gz), None, "1", stretches=1)
            spread = S.vcf_facts(str(gz), None, "1", stretches=20)
        finally:
            S.MAX_ROWS = budget
        # GQ 20 means 1% wrong, GQ 60 means 0.0001%.
        assert start["stretches"] == 1, start
        assert start["gq_error"] > 0.008, start["gq_error"]
        assert start["missing"] > 0.08, start["missing"]
        assert spread["stretches"] == 20, spread
        assert spread["chrom_length"] == 10_000_000, spread
        # Spread over the rows, nine tenths of the sample is clean.
        assert spread["gq_error"] < 0.003, spread["gq_error"]
        assert spread["missing"] < 0.03, spread["missing"]
        assert spread["missing_se"] > 0, spread["missing_se"]
        # The density holds only the bins that were read: the space between
        # the stretches must not look empty.
        dens = np.array(spread["density"])
        assert len(dens) > 30, len(dens)
        assert (dens == 0).mean() < 0.02, (dens == 0).mean()
        assert abs(np.median(dens) - 10) <= 1, np.median(dens)
        assert spread["last_bp"] > 9_000_000, spread["last_bp"]


def houki_run(binary, *args):
    r = subprocess.run([binary, *args, "--threads", "1"], capture_output=True, text=True)
    assert r.returncode == 0, (args, r.stderr)
    return r


def the_settings_of_both_sides_are_compared_from_their_records(binary):
    """With --scan-output the script compares the settings of your own scan
    with those of the simulated regions, statistic by statistic, from the
    records houki wrote for both. No log is read."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=600, missing=0.0)
        mine, theirs = d / "mine", d / "sim"
        theirs.mkdir()
        # The simulated side, as the script makes it: scans without
        # normalisation, then `houki norm` once per statistic.
        stats = ("--ihs", "--ihh12", "--h12")
        houki_run(binary, str(vcf), *stats, "--no-norm", "--out", str(theirs / "r0000"))
        for st in ("ihs", "ihh12"):
            houki_run(binary, "norm", f"--{st}", "--files", str(theirs / f"r0000.{st}.out"))
        cfg = {"scan_output": str(mine), "stats": ["ihs", "ihh12", "h12"]}
        said: list = []

        def scan(*args, flags=stats):
            shutil.rmtree(mine, ignore_errors=True)
            mine.mkdir()
            houki_run(binary, str(vcf), *flags, "--out", str(mine / "panel"), *args)

        def compare():
            said.clear()
            S.compare_settings(cfg, [str(theirs / "r0000")], said.append)
            return said

        # Read alike: one line, with the count of settings behind it.
        scan()
        compare()
        assert len(said) == 1 and "agree on" in said[0], said
        assert int(said[0].split("agree on ")[1].split()[0]) > 40, said[0]
        # A scoring option that differs is named for every statistic that reads
        # it, with what to give this script.
        scan("--maf", "0.1")
        compare()
        for st in ("ihs", "ihh12", "h12"):
            assert any(f"{st}: your scan has --maf 0.1 and the simulated regions 0.05" in s
                       and '--houki-args "--maf 0.1"' in s for s in said), (st, said)
        assert len(said) == 3, said
        # The bins belong to iHS: iHH12's one bin is not held against them.
        scan("--bins", "50")
        compare()
        assert len(said) == 1 and "ihs: your scan has --bins 50 and the simulated regions 100" \
            in said[0], said
        # The windows and the density, which no log's parameters ever held.
        scan("--winsize", "50000", "--density-norm")
        compare()
        assert any("ihh12: your scan has --density-norm on and the simulated regions off" in s
                   and '--houki-args "--density-norm"' in s for s in said), said
        for st in ("ihs", "ihh12"):
            assert any(f"{st}: your scan has --winsize 50000 and the simulated regions 100000"
                       in s for s in said), (st, said)
        # Each statistic has its own values: --recommended changes iHS's cutoff
        # and leaves iHH12's.
        scan("--recommended")
        compare()
        assert any("ihs: your scan has --cutoff 0.1 and the simulated regions 0.05" in s
                   for s in said), said
        assert not any("ihh12: your scan has --cutoff" in s for s in said), said
        # A statistic you scanned but did not ask this null for is left alone.
        scan("--h12-window", "200")
        compare()
        assert len(said) == 1 and "h12: your scan has --h12-window 200" in said[0], said
        cfg["stats"] = ["ihs", "ihh12"]
        compare()
        assert len(said) == 1 and "agree on" in said[0], said
        # Normalised afterwards with `houki norm`: its record carries the scan's
        # settings, so both parts are still compared.
        cfg["stats"] = ["ihs"]
        scan("--no-norm", "--maf", "0.1", flags=("--ihs",))
        houki_run(binary, "norm", "--ihs", "--files", str(mine / "panel.ihs.out"),
                  "--bins", "50")
        compare()
        assert any("--maf 0.1 and the simulated regions 0.05" in s for s in said), said
        assert any("--bins 50 and the simulated regions 100" in s for s in said), said
        # The output it was normalised from has no record, as another program's:
        # the scan's settings are unknown, which is said, and the rest compared.
        (mine / "panel.settings.json").unlink()
        houki_run(binary, "norm", "--ihs", "--files", str(mine / "panel.ihs.out"),
                  "--bins", "50")
        compare()
        assert any("scan settings of your own file are not known" in s for s in said), said
        assert any("--bins 50 and the simulated regions 100" in s for s in said), said
        assert not any("--maf" in s for s in said), said
        # No record at all, as an older houki leaves: said, and the run goes on.
        for f in mine.glob("*.settings.json"):
            f.unlink()
        compare()
        assert len(said) == 1 and "has no settings record" in said[0], said


def the_scans_record_gives_the_statistics_and_the_options(binary):
    """With --scan-output nothing of your scan is typed twice: its record
    names the statistics and the options, and --houki-args only adds to them."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=3000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        scan = d / "scan"
        scan.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--ihh12", "--recommended", "--maf", "0.01",
                  "--out", str(scan / "panel"))
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--out", str(d / "null"), "--houki", binary,
                "--length", "1000000", "--replicates", "2", "--dry-run"]

        def dry(*args, scan_output=scan):
            return run([*base, "--scan-output", str(scan_output), *args])

        r = dry()
        assert r.returncode == 0, r.stderr
        assert "a neutral null for ihs, ihh12\n" in r.stderr, r.stderr
        assert "houki --maf 0.01 --recommended  [your scan's settings record]" in r.stderr, r.stderr
        assert "It counts the loci at MAF >= 0.01" in r.stderr, r.stderr
        # --stats picks among them, and --houki-args comes after the record's
        # options and replaces the ones it names.
        r = dry("--stats", "ihs", "--houki-args", "--cutoff 0.2")
        assert "a neutral null for ihs\n" in r.stderr, r.stderr
        assert ("houki --maf 0.01 --recommended --cutoff 0.2  [your scan's settings record, "
                "then --houki-args]") in r.stderr, r.stderr
        r = dry("--houki-args", "--maf 0.05")
        assert "houki --recommended --maf 0.05  [" in r.stderr, r.stderr
        # A single flag is an option's value too, which the parser once refused.
        r = dry("--houki-args", "--trunc-ok")
        assert r.returncode == 0 and "--recommended --trunc-ok  [" in r.stderr, r.stderr
        # Statistics scanned with different options cannot share one scan.
        houki_run(binary, str(vcf), "--nsl", "--out", str(scan / "other"))
        r = dry()
        assert r.returncode == 2 and "scanned with different options" in r.stderr, r.stderr
        r = dry("--stats", "nsl")
        assert r.returncode == 0 and "houki's defaults  [your scan's settings record]" \
            in r.stderr, r.stderr
        # A scan on a genetic map: the regions must be read on one too.
        (d / "panel.map").write_text("1 a 0.0 1\n1 b 30.0 30000000\n")
        on_map = d / "on_map"
        on_map.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--map", str(d / "panel.map"), "--map-floor",
                  "0.05", "--out", str(on_map / "panel"))
        r = dry(scan_output=on_map)
        assert r.returncode == 2 and "Give --map FILE in place of --rec" in r.stderr, r.stderr
        # Without a record, as an older houki leaves, the statistics are yours
        # to name.
        for f in scan.glob("*.settings.json"):
            f.unlink()
        r = dry()
        assert r.returncode == 2 and "--stats is missing" in r.stderr, r.stderr
        r = dry("--stats", "ihs", "--houki-args", "--maf 0.01")
        assert r.returncode == 0 and "houki --maf 0.01\n" in r.stderr, r.stderr


def windows_ranked_by_their_mean_are_named(binary):
    """The cutoffs cover a window's share and largest score, not its mean, so
    a statistic whose windows are ranked by mean is named, once, and no other."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=3000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)

        def named(scan, *args):
            r = run(["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                     "--rec", "1e-8", "--out", str(d / "null"), "--houki", binary,
                     "--length", "1000000", "--replicates", "2", "--dry-run",
                     *(["--scan-output", str(scan)] if scan else []), *args])
            assert r.returncode == 0, r.stderr
            said = [s for s in r.stderr.splitlines() if "by their mean" in s]
            assert all(s.startswith("  ! ") for s in said), said
            return [s[4:].split(":")[0] for s in said]

        scan = d / "scan"
        scan.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--ihh12", "--recommended", "--out",
                  str(scan / "panel"))
        assert named(scan) == ["ihh12"]
        assert named(scan, "--houki-args", "--win-rank share") == []
        assert named(scan, "--houki-args", "--win-rank=mean") == ["ihs", "ihh12"]
        # Without a record the options are the ones given here.
        every = "ihs,nsl,ihh12"
        assert named(None, "--stats", every) == []
        assert named(None, "--stats", every, "--houki-args",
                     "--win-rank mean") == ["ihs", "nsl", "ihh12"]
        # The record of an unphased scan with --recommended names the mean for
        # both of its scores.
        unphased = d / "unphased"
        unphased.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--nsl", "--unphased", "--recommended", "--out",
                  str(unphased / "panel"))
        assert len(named(unphased)) == 2


def a_statistic_without_a_null_is_named(binary):
    """A record may name a statistic this script has no null for. It is left
    out, and the run says so."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=3000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        scan = d / "scan"
        scan.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--out", str(scan / "panel"))
        args = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--out", str(d / "null"), "--houki", binary,
                "--length", "1000000", "--replicates", "2", "--dry-run",
                "--scan-output", str(scan)]
        r = run(args)
        assert r.returncode == 0 and "no null for" not in r.stderr, r.stderr
        path = scan / "panel.settings.json"
        rec = json.loads(path.read_text())
        for name in ("newstat", "otherstat"):
            rec["statistics"][name] = rec["statistics"]["ihs"]
        path.write_text(json.dumps(rec))
        r = run(args)
        assert r.returncode == 0, r.stderr
        assert "a neutral null for ihs\n" in r.stderr, r.stderr
        said = [s for s in r.stderr.splitlines() if "no null for" in s]
        assert len(said) == 1 and "newstat and otherstat" in said[0], r.stderr
        del rec["statistics"]["ihs"]
        path.write_text(json.dumps(rec))
        r = run(args)
        assert r.returncode == 2 and "--stats is missing" in r.stderr, r.stderr


def a_run_from_the_record_normalises_as_the_scan_did(binary):
    """The whole way: a scan with --recommended, whose iHH12 is standardised
    with the marker density, and a null made from its record alone. The
    simulated regions are normalised the same way, both sides agree, and a
    second call reuses the regions."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=3000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        scan = d / "scan"
        scan.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--ihh12", "--recommended", "--winsize", "50000",
                  "--out", str(scan / "panel"))
        assert (scan / "panel.ihh12.out.density.norm").exists()
        out = d / "null"
        r = run(["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                 "--rec", "1e-8", "--out", str(out), "--houki", binary, "--length", "1000000",
                 "--replicates", "2", "--seed", "3", "--threads", "2", "--no-thin",
                 "--scan-output", str(scan)])
        assert r.returncode == 0, r.stderr
        assert (out / "sim" / "r0000.ihh12.out.density.norm").exists(), sorted(
            f.name for f in (out / "sim").iterdir())
        assert list((out / "sim").glob("r0000.ihs.out.100bins.norm.50kb.windows"))
        assert "your own scan and the simulated ones agree on" in r.stderr, r.stderr
        assert "  ! ihs: your scan" not in r.stderr and "  ! ihh12: your scan" not in r.stderr
        saved = json.loads((out / "params.json").read_text())["settings"]
        assert saved["stats"] == ["ihs", "ihh12"], saved["stats"]
        assert saved["houki_args"] == "--recommended", saved["houki_args"]
        assert "--density-norm" in saved["norm_args"]["ihh12"], saved["norm_args"]
        # The second call, from the saved settings, simulates nothing.
        r = run(["--params", str(out / "params.json"), "--out", str(out), "--houki", binary,
                 "--scan-output", str(scan)])
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        assert "agree on" in r.stderr, r.stderr
        # Your scan normalised again with other bins and windows: the regions
        # are still reused, they are normalised that way too, and nothing of
        # the earlier normalisation is left to be read by mistake.
        houki_run(binary, str(vcf), "--ihs", "--ihh12", "--recommended", "--bins", "20",
                  "--winsize", "100000", "--out", str(scan / "panel"))
        # The files of the first normalisation are still there, and sort first.
        assert (scan / "panel.ihs.out.100bins.norm").exists()
        r = run(["--params", str(out / "params.json"), "--out", str(out), "--houki", binary,
                 "--scan-output", str(scan)])
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        assert "agree on" in r.stderr, r.stderr
        left = sorted(f.name for f in (out / "sim").glob("r0000.ihs.out.*"))
        assert left and all(".20bins.norm" in f for f in left), left
        assert not list((out / "sim").glob("*.50kb.windows")), left
        # And so does one without the scan's directory: the normalisation is in
        # the saved settings.
        r = run(["--params", str(out / "params.json"), "--out", str(out), "--houki", binary])
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        assert (out / "sim" / "r0000.ihh12.out.density.norm").exists()


def a_second_call_reuses_the_regions(binary):
    """Adding your own scan afterwards must cost no simulation: the same
    --out with the same settings is normalised again, and settings that would
    make other regions stop the run."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=3000, missing=0.01, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        scan = d / "scan"
        scan.mkdir()
        subprocess.run([binary, "--ihs", str(vcf), "--out", str(scan / "panel")],
                       check=True, capture_output=True)
        out = d / "null"
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--stats", "ihs", "--out", str(out), "--houki", binary,
                "--length", "1000000", "--replicates", "2", "--seed", "31", "--threads", "2"]
        r = run(base)
        assert r.returncode == 0, r.stderr
        assert not (out / "windows.tsv").exists()
        before = {p.name: p.stat().st_mtime_ns for p in (out / "sim").iterdir()}
        cut = (out / "cutoffs.tsv").read_text()
        # The same settings again, now with the scan: nothing is simulated.
        r = run(base + ["--scan-output", str(scan)])
        assert r.returncode == 0, r.stderr
        assert "reusing the 2 regions" in r.stderr, r.stderr
        assert "timing" not in r.stderr, "the pilot ran again"
        assert (out / "windows.tsv").exists()
        after = {p.name: p.stat().st_mtime_ns for p in (out / "sim").iterdir()}
        assert set(after) == set(before), (set(after) ^ set(before))
        assert all(after[k] == before[k] for k in before if k.endswith(".DONE")), "regions remade"
        assert (out / "cutoffs.tsv").read_text() == cut, "the cutoffs moved"
        # And from the parameters it wrote, which is the documented way.
        r = run(["--params", str(out / "params.json"), "--out", str(out),
                 "--houki", binary, "--scan-output", str(scan)])
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        assert (out / "cutoffs.tsv").read_text() == cut, "the cutoffs moved"
        # Into another directory, the file repeats the run: the same rows are
        # lost to missing calls, and a share given here still wins.
        lost = json.loads((out / "params.json").read_text())["settings"]["missing_rows"]
        assert lost > 0.1, lost
        again = ["--params", str(out / "params.json"), "--houki", binary, "--threads", "2"]
        r = run(again + ["--out", str(d / "again")])
        assert r.returncode == 0, r.stderr
        assert f"{lost:.2%} of rows  [--params" in r.stderr, r.stderr
        assert (d / "again" / "cutoffs.tsv").read_text() == cut, "the run was not repeated"
        r = run(again + ["--out", str(d / "other"), "--missing", "0.5", "--dry-run"])
        assert r.returncode == 0 and "50.00% of rows  [--missing" in r.stderr, r.stderr
        # A setting that would make other regions stops the run.
        r = run(base[:-6] + ["--seed", "99", "--threads", "2"])
        assert r.returncode == 2, r.stdout
        assert "holds regions simulated with other settings" in r.stderr, r.stderr
        assert "seed: 31 against 99" in r.stderr and "--params" in r.stderr, r.stderr
        # Regions that nothing describes are not trusted either.
        (out / "settings.json").unlink()
        r = run(base)
        assert r.returncode == 2 and "no settings.json" in r.stderr, r.stderr


def there_are_two_help_pages(binary):
    """A short page for -h and for no arguments at all, as houki prints, and
    a long one for --help. Both list every option, from one definition."""
    short, long = run(["-h"]), run(["--help"])
    assert short.returncode == 0 and long.returncode == 0, (short.stderr, long.stderr)
    assert len(long.stdout.splitlines()) > 2 * len(short.stdout.splitlines()), (
        len(short.stdout.splitlines()), len(long.stdout.splitlines()))
    # Every option of the parser appears on both pages.
    names = [o for a in S.parser()._actions for o in a.option_strings if o.startswith("--")]
    assert len(names) > 25, names
    for name in names:
        assert name in short.stdout, (name, "missing from the short page")
        assert name in long.stdout, (name, "missing from the long page")
    # The short page points at the long one and shows one example.
    assert "--help" in short.stdout and "simnull.py --vcf" in short.stdout
    # The long page explains what the short one only names.
    for says in ("cutoffs.tsv holds one row", "jackknife error", "references",
                 "SMCK(1)", "docs/setup.md", "research.md 3.40"):
        assert says in long.stdout, (says, "missing from the long page")
        assert says not in short.stdout, (says, "on the short page")
    # No arguments: the short page, and not a success, as houki does.
    bare = run([])
    assert bare.returncode == 2, bare.returncode
    assert "--help" in bare.stdout and len(bare.stdout.splitlines()) == len(
        short.stdout.splitlines()), bare.stdout[:200]


def the_map_reaches_the_scans_only_when_asked(binary):
    """The simulation always recombines along the map. Whether the scans read
    it is a separate choice: off by default, on with --scans-use-map, and on
    for a params.json from before the choice existed."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        gmap = d / "stretch.map"
        gmap.write_text("".join(f"1\t.\t{i * 0.001:.6f}\t{1 + i * 10000}\n" for i in range(400)))
        (d / "const.yaml").write_text(CONST)
        base = {"demes": str(d / "const.yaml"), "stdpopsim": None, "profile": None,
                "mu": 2.5e-8, "rec": None, "map": str(gmap), "model": "fast", "seed": 2,
                "length": 1_000_000, "thin": False, "mu_factor": 2.0, "error_rate": 0.0,
                "missing": 0.0, "missing_rows": 0.0, "demes_sampled": ["A"],
                "sample_counts": [6], "houki": binary, "stats": ["ihs"],
                "houki_args_list": []}
        pos, a, b, map_text, _ = S.simulate(base, 0)
        assert map_text is not None, "the simulation reads the map"
        prefix = d / "r0000"
        off = S.scan_args({**base, "scans_use_map": False}, prefix, d / "x.vcf", map_text)
        on = S.scan_args({**base, "scans_use_map": True}, prefix, d / "x.vcf", map_text)
        assert "--map" not in off, off
        assert "--map" in on and str(prefix.parent / "r0000.map") in on, on
        # A params.json from before the flag keeps what those runs did.
        saved = {"settings": {"map": str(gmap), "mu": 2.5e-8, "stats": ["ihs"]}}
        (d / "old.json").write_text(json.dumps(saved))
        args = S.parser().parse_args(["--params", str(d / "old.json")])
        assert S.from_params(args, ["--params", str(d / "old.json")]).scans_use_map == "params"
        # And one that names the flag keeps its value.
        saved["settings"]["scans_use_map"] = False
        (d / "new.json").write_text(json.dumps(saved))
        args = S.parser().parse_args(["--params", str(d / "new.json")])
        assert S.from_params(args, ["--params", str(d / "new.json")]).scans_use_map is False


def flat_map(path, flat=(150, 250)) -> None:
    """A map of 400 positions 10 kb apart, with no crossover between the two
    given indices."""
    cm, lines = 0.0, []
    for i in range(400):
        lines.append(f"1\t.\t{cm:.6f}\t{1 + i * 10000}\n")
        if not flat[0] <= i < flat[1]:
            cm += 0.001
    path.write_text("".join(lines))


def scanning_on_the_map_needs_a_map(binary):
    """--scans-use-map scores the regions on the map, so it needs one; and a
    params.json from before the flag still scans on the map."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=200)
        (d / "const.yaml").write_text(CONST)
        gmap = d / "stretch.map"
        flat_map(gmap)
        base = ["--vcf", str(vcf), "--out", str(d / "out"), "--houki", binary, "--dry-run",
                "--stats", "ihs", "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--length", "1000000", "--replicates", "2"]
        r = run(base + ["--rec", "1e-8", "--scans-use-map"])
        assert r.returncode == 2, (r.returncode, r.stderr)
        assert "--map FILE" in r.stderr, r.stderr
        r = run(base + ["--map", str(gmap), "--scans-use-map"])
        assert r.returncode == 0, r.stderr
        # A params.json from before the flag keeps scanning on the map.
        old = d / "old.json"
        old.write_text(json.dumps({"settings": {
            "vcf": str(vcf), "demes": str(d / "const.yaml"), "mu": 2.5e-8, "rec": None,
            "map": str(gmap), "stats": ["ihs"], "length": 1000000, "replicates": 2}}))
        r = run(["--params", str(old), "--out", str(d / "o2"), "--houki", binary, "--dry-run"])
        assert r.returncode == 0, r.stderr
        assert "scans read     the map" in r.stderr, r.stderr


def the_no_crossover_warning_speaks_for_the_scans_only_when_they_read_the_map(binary):
    """A map with a flat stretch warns about the simulation always, and about
    the scans only under --scans-use-map."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=200)
        (d / "const.yaml").write_text(CONST)
        gmap = d / "stretch.map"
        flat_map(gmap)
        base = ["--vcf", str(vcf), "--out", str(d / "out"), "--houki", binary, "--dry-run",
                "--stats", "ihs", "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--length", "1000000", "--replicates", "2", "--map", str(gmap)]
        on = run(base + ["--scans-use-map"])
        off = run(base)
        assert on.returncode == 0 and off.returncode == 0, (on.stderr, off.stderr)
        warn_on = [ln for ln in on.stderr.splitlines() if "no crossover" in ln]
        warn_off = [ln for ln in off.stderr.splitlines() if "no crossover" in ln]
        assert len(warn_on) == 1 and len(warn_off) == 1, (warn_on, warn_off)
        # Only a scan on the map carries the flat stretch into the scores, so
        # only then is the line marked as a warning.
        assert warn_on[0].startswith("  ! "), warn_on[0]
        assert warn_off[0].startswith("  ") and not warn_off[0].startswith("  !"), warn_off[0]
        # What follows for the scans is claimed only when they read the map.
        for says in ("The scans integrate EHH over no genetic distance", "iHS becomes extreme"):
            assert says in warn_on[0], (says, warn_on[0])
            assert says not in warn_off[0], (says, warn_off[0])
        assert "measured in base pairs" in warn_off[0], warn_off[0]
        # The floor belongs to both scans, and needs the map in the scans.
        assert "--map-floor" in warn_on[0] and "both scans" in warn_on[0], warn_on[0]
        assert "--map-floor" in warn_off[0] and "both scans" in warn_off[0], warn_off[0]
        assert "--scans-use-map" in warn_off[0], warn_off[0]


def the_messages_say_what_to_change(binary):
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=200)
        (d / "const.yaml").write_text(CONST)
        (d / "two.yaml").write_text(TWO)
        base = ["--vcf", str(vcf), "--out", str(d / "out"), "--houki", binary, "--dry-run"]
        cases = [
            (["--stats", "ihs", "--rec", "1e-8"], "exactly one demography"),
            (["--stats", "ihs", "--profile", "chicken"], "exactly one of --rec"),
            (["--stats", "ihs", "--demes", str(d / "const.yaml"), "--rec", "1e-8"], "--mu is miss"),
            (["--stats", "ihs", "--demes", str(d / "two.yaml"), "--rec", "1e-8", "--mu", "1e-8"],
             "--deme is missing"),
            (["--stats", "ihs", "--demes", str(d / "two.yaml"), "--rec", "1e-8", "--mu", "1e-8",
              "--deme", "C"], "no deme C"),
            (["--stats", "xpehh", "--demes", str(d / "const.yaml"), "--rec", "1e-8", "--mu",
              "1e-8", "--deme", "A"], "two populations"),
            (["--stats", "nope", "--profile", "chicken", "--rec", "1e-8"], "no statistic nope"),
            (["--profile", "chicken", "--rec", "1e-8"], "--stats is missing"),
            (["--stats", "ihs", "--stdpopsim", "HomSap/NoSuchModel", "--rec", "1e-8"],
             "--stdpopsim list"),
        ]
        for extra, says in cases:
            r = run(base + extra)
            assert r.returncode == 2, (extra, r.returncode, r.stderr)
            assert says in r.stderr, (extra, r.stderr)
        # A model whose demes can never coalesce hangs msprime; the pilot
        # stops instead, with advice.
        r = run(base + ["--stats", "xpehh", "--demes", str(d / "two.yaml"), "--deme", "A,B",
                        "--rec", "1e-8", "--mu", "1e-8", "--pilot-seconds", "5",
                        "--length", "1000000", "--samples", "8,8"])
        assert r.returncode == 2, r.stderr
        assert "did not finish in 5 s" in r.stderr and "common ancestor" in r.stderr, r.stderr
        # Without --out the script says so before anything is simulated.
        r = run(["--vcf", str(vcf), "--stats", "ihs", "--profile", "chicken", "--rec", "1e-8"])
        assert r.returncode == 2 and "--out is missing" in r.stderr, r.stderr


def what_the_command_line_gives_wins_over_the_params_file(binary):
    """--params restores only what was not given: --no-thin, an abbreviated
    option, and the other member of an exclusive group all count as given."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=400)
        (d / "const.yaml").write_text(CONST)
        gmap = d / "m.map"
        flat_map(gmap)
        saved = {"vcf": str(vcf), "demes": str(d / "const.yaml"), "stdpopsim": None,
                 "profile": None, "deme": "A", "mu": 2.5e-8, "rec": 1e-8, "map": None,
                 "replicates": 2, "length": 1000000, "stats": ["ihs"], "thin": True,
                 "scans_use_map": False}
        p = d / "params.json"
        p.write_text(json.dumps({"settings": saved}))
        base = ["--params", str(p), "--out", str(d / "out"), "--houki", binary, "--dry-run"]
        r = run(base + ["--no-thin"])
        assert r.returncode == 0 and "thinning       --no-thin" in r.stderr, r.stderr
        r = run(base + ["--rep", "3"])
        assert r.returncode == 0 and "3 regions" in r.stderr, r.stderr
        r = run(base + ["--map", str(gmap)])
        assert r.returncode == 0, r.stderr
        assert "recombination  the map" in r.stderr, r.stderr
        r = run(base + ["--stdpopsim", "HomSap/OutOfAfrica_3G09", "--deme", "YRI"])
        assert r.returncode == 0, r.stderr
        assert "demography     --stdpopsim HomSap" in r.stderr, r.stderr

        def merged(extra, **more):
            p.write_text(json.dumps({"settings": {**saved, **more}}))
            argv = ["--params", str(p), *extra]
            return S.from_params(S.parser().parse_args(argv), argv)

        a = merged(["--thin"], thin=False)
        assert a.thin is True, a.thin
        a = merged(["--rec=2e-8"], rec=None, map=str(gmap), scans_use_map=True)
        assert (a.rec, a.map, a.scans_use_map) == (2e-8, None, None), a
        a = merged(["--profile", "chicken"])
        assert (a.demes, a.stdpopsim, a.profile, a.deme) == (None, None, "chicken", None), a
        a = merged(["--profile", "chicken", "--deme", "DOM"])
        assert a.deme == "DOM", a
        # A saved rate follows a new model only if the user had given it.
        def with_chosen(chosen, extra):
            p.write_text(json.dumps({"settings": saved, **chosen}))
            argv = ["--params", str(p), *extra]
            return S.from_params(S.parser().parse_args(argv), argv)

        human = ["--profile", "human", "--deme", "YRI"]
        rate = f"mutation rate  {S.PROFILES['human']['mu']:.3g} per site"
        own = {"chosen": {"mu": "--mu"}}
        model = {"chosen": {"mu": "the chicken profile's rate"}}
        assert with_chosen(model, human).mu is None
        r = run(base + human)
        assert r.returncode == 0 and rate in r.stderr, r.stderr
        assert with_chosen(model, []).mu == 2.5e-8
        assert with_chosen(model, human + ["--mu", "3e-8"]).mu == 3e-8
        assert with_chosen(own, human).mu == 2.5e-8
        assert with_chosen({}, human).mu == 2.5e-8
        # A run from a params.json passes on where the rate came from, so
        # that the file it writes says so too.
        with_chosen(model, [])
        r = run(base)
        assert r.returncode == 0, r.stderr
        assert "per generation  [the chicken profile's rate]" in r.stderr, r.stderr
        a = merged(["--houki-args=--unphased"], houki_args="--maf 0.01")
        assert a.houki_args == "--unphased", a
        # A file from before --scans-use-map scanned on its map; with --rec
        # given there is no map to scan on.
        old = {"map": str(gmap), "stats": ["ihs"]}
        p.write_text(json.dumps({"settings": old}))
        argv = ["--params", str(p), "--rec", "1e-8"]
        a = S.from_params(S.parser().parse_args(argv), argv)
        assert a.map is None and a.scans_use_map is None, a


def an_edited_input_file_does_not_reuse_the_old_regions(binary):
    """The settings compare files by their paths, so the files' contents and
    houki's version are recorded and compared too."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=400, missing=0.0, gq=(99,))
        model = d / "const.yaml"
        model.write_text(CONST)
        out = d / "null"
        args = ["--vcf", str(vcf), "--demes", str(model), "--mu", "2.5e-8", "--rec", "1e-8",
                "--stats", "ihs", "--out", str(out), "--houki", binary, "--length", "1000000",
                "--replicates", "2", "--seed", "31", "--threads", "2"]
        r = run(args)
        assert r.returncode == 0, r.stderr
        r = run(args)
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        saved = out / "settings.json"
        first = json.loads(saved.read_text())
        assert set(first["inputs"]) == {"demes", "houki"}, first
        assert json.loads((out / "params.json").read_text())["inputs"] == first["inputs"]
        model.write_text(CONST.replace("10000", "500000"))
        stamp = saved.stat().st_mtime_ns
        for extra in ([], ["--dry-run"]):
            r = run(args + extra)
            assert r.returncode == 2 and "const.yaml" in r.stderr, r.stderr
            assert "has changed since" in r.stderr and "another --out" in r.stderr, r.stderr
        assert saved.stat().st_mtime_ns == stamp, "a refused or dry run writes nothing"
        # A stopped run is not resumed either.
        done = out / "sim" / "r0001.DONE"
        done.unlink()
        r = run(args)
        assert r.returncode == 2 and "const.yaml" in r.stderr and not done.exists(), r.stderr
        done.write_text("")
        model.write_text(CONST)
        r = run(args)
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        # Another houki.
        other = json.loads(saved.read_text())
        now = other["inputs"]["houki"]
        other["inputs"]["houki"] = "houki 0.0.1"
        saved.write_text(json.dumps(other))
        r = run(args)
        assert r.returncode == 2, r.stderr
        assert "houki 0.0.1" in r.stderr and now in r.stderr, r.stderr
        # Regions from before the inputs were recorded are reused, with a note.
        del other["inputs"]
        saved.write_text(json.dumps(other))
        r = run(args)
        assert r.returncode == 0 and "reusing the 2 regions" in r.stderr, r.stderr
        assert "cannot be checked" in r.stderr, r.stderr
        # The map and the sample lists, without a run each.
        files = {k: d / f"{k}.txt" for k in ("map", "pop", "ref_pop")}
        for path in files.values():
            path.write_text("one\n")
        cfg = {k: None for k in S.SAVED}
        cfg.update({k: str(v) for k, v in files.items()}, houki=binary, replicates=1)
        cfg["inputs"] = S.fingerprints(cfg)
        assert set(cfg["inputs"]) == {"map", "pop", "ref_pop", "houki"}, cfg["inputs"]
        kept = d / "kept"
        kept.mkdir()
        (kept / "settings.json").write_text(json.dumps(
            {"settings": S.written_settings(cfg), "inputs": cfg["inputs"]}))
        assert S.reusable(kept, cfg, lambda m: None) is False  # nothing finished yet
        for path in files.values():
            path.write_text("two\n")
        cfg["inputs"] = S.fingerprints(cfg)
        try:
            S.reusable(kept, cfg, lambda m: None)
        except S.Fail as e:
            for path in files.values():
                assert str(path) in str(e), e
        else:
            raise AssertionError("changed files were accepted")


def ordinary_mistakes_get_a_message_and_no_traceback(binary):
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=200)
        (d / "const.yaml").write_text(CONST)
        (d / "plain").write_text("not a program\n")
        (d / "bad.json").write_text("{nope")
        (d / "list.json").write_text("[1]")
        (d / "bad.yaml").write_text("demes: [unclosed\n")
        (d / "model.yaml").write_text("time_units: generations\ndemes: []\nnonsense: 1\n")
        gone = str(d / "gone")
        limit = 2 ** 32 - 10  # the last seed for the default 10 replicates
        good = {"--vcf": str(vcf), "--demes": str(d / "const.yaml"), "--mu": "2.5e-8",
                "--rec": "1e-8", "--stats": "ihs", "--out": str(d / "out"), "--houki": binary,
                "--length": "1000000"}
        cases = [
            ({"--houki": gone}, ["--houki PATH", gone, "not found"]),
            ({"--houki": str(d / "plain")}, ["--houki PATH", "plain"]),
            ({"--vcf": gone}, ["--vcf", gone]),
            ({"--vcf": str(d)}, ["--vcf", str(d)]),
            ({"--params": gone}, ["--params", gone]),
            ({"--params": str(d / "bad.json")}, ["--params", "bad.json"]),
            ({"--params": str(d / "list.json")}, ["--params", "list.json"]),
            ({"--rec": None, "--map": gone}, ["--map", gone]),
            ({"--demes": gone}, ["--demes", gone]),
            ({"--pop": gone}, ["--pop", gone]),
            ({"--ref-pop": gone}, ["--ref-pop", gone]),
            ({"--demes": str(d / "bad.yaml")}, ["--demes", "bad.yaml"]),
            ({"--demes": str(d / "model.yaml")}, ["--demes", "model.yaml", "nonsense"]),
            ({"--samples": "abc"}, ["--samples", "abc"]),
            ({"--samples": "0"}, ["--samples", "0"]),
            ({"--seed": "0"}, ["--seed 0"]),
            ({"--seed": "-3"}, ["--seed -3"]),
            ({"--seed": str(limit + 1)}, ["--seed", f"from 1 to {limit}."]),
            ({"--vcf": str(d / "plain")}, ["--vcf", "plain", "bcftools"]),
            ({"--vcf": str(d / "plain"), "--chrom": "1"}, ["--vcf", "plain", "bcftools"]),
            ({"--length": "0"}, ["--length 0", "at least 1"]),
            ({"--length": "-5"}, ["--length -5", "at least 1"]),
            ({"--length": "nan"}, ["--length nan", "at least 1"]),
            ({"--replicates": "0"}, ["--replicates 0", "at least 1"]),
            ({"--replicates": "-2"}, ["--replicates -2", "at least 1"]),
        ]
        for change, says in cases:
            args = [w for k, v in {**good, **change}.items() if v is not None for w in (k, v)]
            r = run(args + ["--dry-run"])
            assert r.returncode == 2, (change, r.returncode, r.stderr)
            assert "Traceback" not in r.stderr, (change, r.stderr)
            lines = r.stderr.strip().splitlines()
            assert len(lines) == 1 and lines[0].startswith("simnull.py: "), (change, r.stderr)
            for word in says:
                assert word in lines[0], (change, word, r.stderr)


def a_dry_run_prints_the_choices_and_writes_nothing(binary):
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=500)
        out = d / "out"
        r = run(["--vcf", str(vcf), "--profile", "chicken", "--rec", "2.1e-8", "--stats", "ihs",
                 "--out", str(out), "--houki", binary, "--length", "2000000", "--replicates", "3",
                 "--dry-run"])
        assert r.returncode == 0, r.stderr
        for says in ("--profile chicken", "the chicken profile's rate", "estimated time",
                     "the mean 10^(-GQ/10)", "nothing simulated", "fast"):
            assert says in r.stderr, (says, r.stderr)
        assert not out.exists(), "a dry run should write nothing"
        assert "estimated time at least" in r.stderr, r.stderr


def a_small_run_gives_cutoffs_and_repeats_itself(binary):
    """One null end to end: the files, bounds that hold whatever msprime's
    random stream does, and the same numbers again from --params."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=400, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        out = d / "null"
        args = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--stats", "ihs,nsl", "--out", str(out), "--houki", binary,
                "--length", "1000000", "--replicates", "3", "--seed", "11", "--threads", "3"]
        r = run(args)
        assert r.returncode == 0, r.stderr
        assert (out / "cutoffs.tsv").exists() and (out / "params.json").exists()
        assert (out / "simnull.log").exists() and not (out / "windows.tsv").exists()
        assert not list((out / "sim").glob("*.vcf")), "the simulated VCFs should be deleted"
        rows = {}
        for line in (out / "cutoffs.tsv").read_text().splitlines():
            if line.startswith("#") or line.startswith("statistic"):
                continue
            f = line.split("\t")
            rows[(f[0], f[1], f[2], f[3])] = (float(f[4]), float(f[5]), int(f[6]))
        for st in ("ihs", "nsl"):
            one = rows[(st, "locus", "score", "0.01")]
            tenth = rows[(st, "locus", "score", "0.001")]
            # A normal tail would be 2.58 and 3.29; these statistics sit near
            # it (docs/research.md 3.34, 2.48-2.63 and 3.17-3.62).
            assert 2.0 < one[0] < 3.5, (st, one)
            assert one[0] < tenth[0] < 5.5, (st, one, tenth)
            assert one[2] > 1000, (st, one)  # loci behind the cutoff
            assert 0 <= one[1] < 0.5, (st, one)  # the jackknife error
            assert rows[(st, "window", "max_score", "0.01")][0] > one[0]
        # The log says what it chose and warns that 30 Mb would be needed.
        log = (out / "simnull.log").read_text()
        assert "constant" not in log  # no claim the script cannot make
        assert "research.md 3.34" in log and "1% cutoff" in log
        # params.json carries every setting, and a rerun from it repeats the
        # numbers exactly.
        saved = json.loads((out / "params.json").read_text())
        assert saved["settings"]["mu"] == 2.5e-8 and saved["settings"]["seed"] == 11
        assert saved["settings"]["stats"] == ["ihs", "nsl"]
        assert saved["panel"]["samples"] == [f"s{i}" for i in range(20)]
        again = d / "null2"
        r = run(["--params", str(out / "params.json"), "--out", str(again),
                 "--houki", binary, "--threads", "3"])
        assert r.returncode == 0, r.stderr
        first = [ln for ln in (out / "cutoffs.tsv").read_text().splitlines()
                 if not ln.startswith("#")]
        second = [ln for ln in (again / "cutoffs.tsv").read_text().splitlines()
                  if not ln.startswith("#")]
        assert first == second, "the same parameters should give the same cutoffs"
        # A command-line option still wins over the file.
        r = run(["--params", str(out / "params.json"), "--out", str(d / "null3"),
                 "--houki", binary, "--replicates", "1", "--dry-run"])
        assert r.returncode == 0 and "1 regions" in r.stderr, r.stderr


def the_estimate_counts_the_rounds_of_regions(binary):
    """The run takes one region's time per round of --threads regions, not a
    share of the total, and the estimate is measured at the length the run
    uses, since a region costs more per Mb than a short one."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=400)
        (d / "const.yaml").write_text(CONST)
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--stats", "ihs", "--out", str(d / "out"),
                "--houki", binary, "--length", "2000000", "--dry-run"]
        seen = {}
        for reps, threads, rounds in ((10, 1, 10), (10, 4, 3), (3, 8, 1)):
            r = run(base + ["--replicates", str(reps), "--threads", str(threads)])
            assert r.returncode == 0, r.stderr
            says = f"for {reps} regions at {threads} at a time, which is {rounds} after the other"
            assert says in r.stderr, (says, r.stderr)
            line = next(ln for ln in r.stderr.splitlines() if "estimated time" in ln)
            seen[(reps, threads)] = float(line.split("at least ")[1].split(" s")[0])
            # The pilot measures a region of the run's own length.
            assert "one region of 2 Mb, the length of the run's" in r.stderr, r.stderr
        # Ten regions on one thread cost more than on four, and three on
        # eight threads are one round, the cheapest of the three.
        assert seen[(10, 1)] > seen[(10, 4)] >= seen[(3, 8)], seen


def the_fast_model_is_msprimes_smck_and_old_names_still_load(binary):
    """--model fast must reach msprime.SMCK(1), the approximation the chicken
    simulations used, not its legacy SMC' model, and exact its hudson model.
    A params.json written with msprime's names (smck, hudson) still loads."""
    import msprime

    seen = {}
    real = msprime.sim_ancestry

    def spy(*a, **kw):
        seen["model"] = kw.get("model")
        return real(*a, **kw)

    msprime.sim_ancestry = spy
    try:
        with tempfile.TemporaryDirectory() as d:
            d = pathlib.Path(d)
            (d / "const.yaml").write_text(CONST)
            cfg = {"demes": str(d / "const.yaml"), "stdpopsim": None, "profile": None,
                   "mu": 2.5e-8, "rec": 1e-8, "map": None, "model": "fast", "seed": 1,
                   "length": 200_000, "thin": False, "mu_factor": 2.0, "error_rate": 0.0,
                   "missing": 0.0, "demes_sampled": ["A"], "sample_counts": [5]}
            S.simulate(cfg, 0)
            assert isinstance(seen["model"], msprime.SMCK), seen
            assert seen["model"].k == 1, seen
            S.simulate({**cfg, "model": "exact"}, 0)
            assert seen["model"] == "hudson", seen
            # The names of an older params.json map to the new ones.
            for old, new in (("smck", "fast"), ("hudson", "exact")):
                (d / "p.json").write_text(json.dumps({"settings": {"model": old}}))
                args = S.parser().parse_args(["--params", str(d / "p.json")])
                assert S.from_params(args, ["--params", str(d / "p.json")]).model == new, old
    finally:
        msprime.sim_ancestry = real
    # The old names are no longer options.
    r = run(["--model", "smck", "--dry-run"])
    assert r.returncode == 2 and "invalid choice" in r.stderr, r.stderr


def missing_calls_cost_the_rows_the_vcf_loses(binary):
    """houki skips a row that holds a missing genotype, and nothing here
    imputes, so the simulation drops rows: by default the share of rows the
    VCF loses to them, or the share --missing names."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "const.yaml").write_text(CONST)
        cfg = {"demes": str(d / "const.yaml"), "stdpopsim": None, "profile": None,
               "mu": 2.5e-8, "rec": 1e-8, "map": None, "model": "fast", "seed": 4,
               "length": 2_000_000, "thin": False, "mu_factor": 2.0, "error_rate": 0.0,
               "missing": 0.0, "missing_rows": 0.2, "demes_sampled": ["A"],
               "sample_counts": [30]}
        pos, a, b, _, counts = S.simulate(cfg, 0)
        share = counts["lost_to_missing"] / counts["common_rows"]
        assert counts["common_rows"] > 2000 and abs(share - 0.2) < 0.03, counts
        assert (a >= 0).all() and (b >= 0).all(), "dropped rows leave no missing genotype"
        full = S.simulate({**cfg, "missing_rows": 0.0}, 0)
        assert abs(len(pos) / len(full[0]) - 0.8) < 0.03, (len(pos), len(full[0]))
        # While thinning, the density already lacks those rows: none dropped.
        _, _, _, _, counts = S.simulate({**cfg, "thin": True, "density": [10] * 200}, 0)
        assert counts["lost_to_missing"] == 0, counts
        # The run's printed choices: the VCF's share of rows, what --missing
        # names instead, and what the pilot really lost.
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=400, missing=0.01, gq=(99,))
        facts = S.vcf_facts(str(vcf), None, "1")
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--stats", "ihs", "--out", str(d / "out"), "--houki", binary,
                "--length", "1000000", "--dry-run"]
        r = run(base)
        assert r.returncode == 0, r.stderr
        assert f"{facts['missing_rows']:.2%} of rows" in r.stderr, r.stderr
        assert "the pilot lost" in r.stderr and "which houki skips" in r.stderr, r.stderr
        r = run(base + ["--missing", "0.25"])
        assert r.returncode == 0, r.stderr
        assert "missing        25.00% of rows" in r.stderr, r.stderr
        assert "that share of rows is dropped" in r.stderr, r.stderr


def a_run_that_phased_its_own_genotypes_is_refused(binary):
    """The script no longer phases the simulated genotypes. A params.json from
    a run that did says so instead of quietly dropping the step."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "p.json").write_text(json.dumps(
            {"settings": {"phaser": "beagle gt={in} out={out}", "stats": ["ihs"]}}))
        r = run(["--params", str(d / "p.json"), "--out", str(d / "out"), "--houki", binary])
        assert r.returncode == 2, r.stderr
        assert "no longer does" in r.stderr and "beforehand" in r.stderr, r.stderr
    # The option itself is gone.
    r = run(["--phaser", "true", "--dry-run"])
    assert r.returncode == 2 and "unrecognized arguments" in r.stderr, r.stderr


def the_human_profile_is_stdpopsims_out_of_africa(binary):
    """The human profile's text is the model of Gutenkunst et al. (2009) as
    stdpopsim has it, and it samples only a deme it is told."""
    try:
        import stdpopsim
    except ImportError:
        print("note: stdpopsim cannot be imported, the human profile was not compared with it")
    else:
        import demes
        import msprime

        model = stdpopsim.get_species("HomSap").get_demographic_model("OutOfAfrica_3G09")
        graph = demes.loads(S.PROFILES["human"]["demes"])
        graph.assert_close(model.model.to_demes())
        assert S.PROFILES["human"]["mu"] == model.mutation_rate
        # Built from either, msprime draws the same trees at the same seed.
        mine = msprime.Demography.from_demes(graph)
        trees = [msprime.sim_ancestry({"YRI": 5, "CEU": 5}, demography=d, sequence_length=1e5,
                                      recombination_rate=1e-8, random_seed=3)
                 for d in (mine, model.model)]
        assert trees[0].tables.edges == trees[1].tables.edges
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=300)
        base = ["--vcf", str(vcf), "--profile", "human", "--rec", "1e-8", "--stats", "ihs",
                "--out", str(d / "out"), "--houki", binary, "--length", "200000", "--dry-run"]
        r = run(base)
        assert r.returncode == 2, r.stderr
        assert "--deme is missing" in r.stderr and "YRI, CEU, CHB" in r.stderr, r.stderr
        r = run(base + ["--deme", "YRI"])
        assert r.returncode == 0, r.stderr
        for says in ("--profile human", "Gutenkunst", "YRI (12 individuals)",
                     "2.35e-08 per site", "the human profile's rate"):
            assert says in r.stderr, (says, r.stderr)


def two_populations_are_sampled_for_the_xp_statistics(binary):
    """XP-EHH needs two demes; the scans get the sample lists the script
    writes, and the pilot run must find them too."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=15, rows=400, missing=0.0, gq=(99,))
        (d / "two.yaml").write_text(SPLIT)
        out = d / "null"
        r = run(["--vcf", str(vcf), "--demes", str(d / "two.yaml"), "--deme", "A,B",
                 "--mu", "2.5e-8", "--rec", "1e-8", "--stats", "xpehh", "--out", str(out),
                 "--houki", binary, "--length", "1000000", "--replicates", "2", "--threads", "2"])
        assert r.returncode == 0, r.stderr
        assert "A (15 individuals), B (15 individuals)" in r.stderr, r.stderr
        assert (out / "pop1.txt").read_text().split() == [f"A_{i}" for i in range(15)]
        head, rows = S.table(out / "cutoffs.tsv")
        got = {(f[0], f[1], f[2]) for f in rows}
        assert ("xpehh", "locus", "score") in got, got
        assert ("xpehh", "window", "max_score") in got, got


def your_own_windows_get_an_empirical_p(binary):
    """With --scan-output, every window of the user's own scan is placed
    against the null's windows."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=3000, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        scan = d / "scan"
        scan.mkdir()
        subprocess.run([binary, "--ihs", str(vcf), "--out", str(scan / "panel")],
                       check=True, capture_output=True)
        out = d / "null"
        r = run(["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                 "--rec", "1e-8", "--stats", "ihs", "--out", str(out), "--houki", binary,
                 "--length", "1000000", "--replicates", "2", "--seed", "3", "--threads", "2",
                 "--scan-output", str(scan)])
        assert r.returncode == 0, r.stderr
        head, rows = S.table(out / "windows.tsv")
        assert head == ["statistic", "chr", "start", "end", "n_snps", "measure", "value", "p"]
        assert rows, "no windows written"
        ps = [float(r[-1]) for r in rows]
        assert ps and all(0 < p <= 1 for p in ps), ps[:5]
        assert {r[5] for r in rows} == {"extreme_share", "max_score"}
        assert "agree on" in r.stderr or "could not be checked" in r.stderr, r.stderr
        # An empty directory names what is missing.
        r = run(["--params", str(out / "params.json"), "--out", str(d / "n2"), "--houki", binary,
                 "--scan-output", str(d / "nothing"), "--dry-run"])
        assert r.returncode == 2 and "is not a directory" in r.stderr, r.stderr


def a_scan_in_parts_is_read_whole(binary):
    """A scan split by chromosome and normalised together is one scan: every
    part's windows get a p and the fit is judged on all of them. Before, the
    first part stood for the scan and nothing said so."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, n=20, rows=1500, missing=0.0, gq=(99,), chroms=("1", "2"))
        (d / "const.yaml").write_text(CONST)
        scan = d / "scan"
        scan.mkdir()

        def part(chrom, *args, stats=("--ihs", "--h12")):
            houki_run(binary, str(vcf), *stats, "--chrom", chrom, "--out",
                      str(scan / f"chr{chrom}"), *args)

        def read(stat):
            found = S.scan_parts(str(scan), stat)
            return [(n and n.name, w and w.name) for n, w in found["parts"]], found["left_out"]

        # The simulated side of the settings comparison, as the script makes
        # it: a scan without normalisation, then `houki norm`.
        regions = d / "regions"
        regions.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--h12", "--no-norm", "--out",
                  str(regions / "r0000"))
        houki_run(binary, "norm", "--ihs", "--files", str(regions / "r0000.ihs.out"))

        def compare():
            said: list = []
            S.compare_settings({"scan_output": str(scan), "stats": ["ihs", "h12"],
                                "houki": binary}, [str(regions / "r0000")], said.append)
            return said

        # As docs/usage.md splits a run: the parts without normalisation, then
        # `houki norm` over all of them. Its one record names both parts, and
        # H12, which is not normalised, has a record per part.
        part("1", "--no-norm")
        part("2", "--no-norm")
        houki_run(binary, "norm", "--ihs", "--files", str(scan / "chr1.ihs.out"),
                  str(scan / "chr2.ihs.out"))
        both = [(f"chr{c}.ihs.out.100bins.norm", f"chr{c}.ihs.out.100bins.norm.100kb.windows")
                for c in "12"]
        assert read("ihs") == (both, []), read("ihs")
        assert read("h12") == ([(None, "chr1.h12.out"), (None, "chr2.h12.out")], []), read("h12")
        assert S.record_entry(str(scan), "ihs")["norm"]["bins"] == 100
        # One normalisation over both parts is how the regions are normalised.
        said = compare()
        assert len(said) == 1 and "agree on" in said[0], said

        out = d / "null"
        r = run(["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                 "--rec", "1e-8", "--out", str(out), "--houki", binary,
                 "--length", "1000000", "--replicates", "2", "--seed", "3", "--threads", "2",
                 "--scan-output", str(scan)])
        assert r.returncode == 0, r.stderr
        assert "6 files of your own scan, ihs in 2 parts, h12 in 2 parts" in r.stderr, r.stderr
        assert "!" not in r.stderr.split("timing")[0], r.stderr
        head, rows = S.table(out / "windows.tsv")
        for st, files in (("ihs", [scan / w for _, w in both]),
                          ("h12", [scan / "chr1.h12.out", scan / "chr2.h12.out"])):
            mine = [r for r in rows if r[0] == st]
            assert {r[1] for r in mine} == {"1", "2"}, (st, {r[1] for r in mine})
            # Every ranked window of every part, once per measure.
            want = sum(S.window_values(f, st)["n"] for f in files)
            assert len(mine) == want * len({r[5] for r in mine}), (st, len(mine), want)

        # The fit is judged on the loci of every part: the median of both
        # files, not the first one's.
        ihs_norm(scan / both[0][0], 0.001, n=100)
        ihs_norm(scan / both[1][0], 0.05, n=300)
        sim = d / "sim"
        sim.mkdir()
        ihs_norm(sim / "r0000.ihs.out.norm", 0.001)
        said: list = []
        S.compare_fit({"scan_output": str(scan), "stats": ["ihs"]}, [str(sim / "r0000")],
                      said.append)
        assert len(said) == 1 and "0.1 in your panel" in said[0] and "factor of 50" in said[0], said

        # Normalised again with other bins: the latest normalisation is the
        # scan, in both parts, and the earlier one is not a part left out.
        houki_run(binary, "norm", "--ihs", "--files", str(scan / "chr1.ihs.out"),
                  str(scan / "chr2.ihs.out"), "--bins", "50")
        names, left = read("ihs")
        assert [n for n, _ in names] == [f"chr{c}.ihs.out.50bins.norm" for c in "12"], names
        assert left == [], left

        # Each chromosome scanned and normalised by a run of its own, with
        # the same settings: parts of one scan as well.
        shutil.rmtree(scan)
        scan.mkdir()
        part("1")
        part("2")
        assert read("ihs") == (both, []), read("ihs")
        assert len(read("h12")[0]) == 2
        # Then each part is standardised on its own loci, which no setting
        # shows. It is named for the normalised statistic, with the command
        # that normalises the parts together, and that command settles it.
        said = compare()
        assert len(said) == 1 and said[0].startswith(
            "  ! ihs: your scan's 2 parts were normalised in 2 runs"), said
        command = said[0].splitlines()[-1].strip()
        # It names the options that are not houki's defaults, here none, and
        # writes what the command with every option of the record writes.
        files = f"{binary} norm --ihs --files {scan / 'chr1.ihs.out'} {scan / 'chr2.ihs.out'}"
        assert command == files, command

        def written(command):
            for f in scan.glob("*.ihs.out.*"):
                f.unlink()
            r = subprocess.run(shlex.split(command), capture_output=True, text=True)
            assert r.returncode == 0, r.stderr
            return {f.name: f.read_bytes() for f in scan.glob("*.ihs.out.*")
                    if f.suffix != ".log"}

        def same_as_in_full(command, files):
            full = S.record_entry(str(scan), "ihs")["norm_args"]
            assert len(full) > 10, full
            short = written(command)
            # Per part the loci and the windows, and one record of both.
            assert len(short) == 5, sorted(short)
            assert short == written(files + " " + shlex.join(full)), command

        same_as_in_full(command, files)
        assert read("ihs") == (both, []), read("ihs")
        said = compare()
        assert len(said) == 1 and "agree on" in said[0], said
        # Options that are not the defaults are in the command.
        own = ["--bins", "50", "--winsize", "50000", "--p-value", "two-sided"]
        part("1", *own)
        part("2", *own)
        command = compare()[0].splitlines()[-1].strip()
        assert command == f"{files} --bins 50 --p-value two-sided --winsize 50000", command
        same_as_in_full(command, files)
        # Without the outputs the command cannot be written out, and the
        # message says what to do instead.
        part("1")
        part("2")
        (scan / "chr1.ihs.out").unlink()
        said = compare()
        assert len(said) == 1 and "in one `houki norm --ihs --files ...`" in said[0], said
        part("1")

        # A part scored with other settings is not mixed in. It is named
        # before anything is simulated, with what follows from it.
        part("2", "--maf", "0.1")
        names, left = read("ihs")
        assert [n for n, _ in names] == ["chr2.ihs.out.100bins.norm"], names
        assert left == ["chr1.ihs.out"], left
        r = run(["--params", str(out / "params.json"), "--out", str(d / "n2"), "--houki", binary,
                 "--scan-output", str(scan), "--dry-run"])
        assert r.returncode == 0, r.stderr
        for st in ("ihs", "h12"):
            assert (f"! {st}: chr1.{st}.out in --scan-output was scored with other settings"
                    in r.stderr), r.stderr
        assert "in 2 parts" not in r.stderr, r.stderr

        # The same data scanned again under another name is not a part. With
        # the same settings it counts once, by its newest, so no window is
        # written twice.
        shutil.rmtree(scan)
        scan.mkdir()
        part("1")
        part("2")
        houki_run(binary, str(vcf), "--ihs", "--h12", "--chrom", "1", "--out",
                  str(scan / "again"))
        names, left = read("ihs")
        assert [n for n, _ in names] == ["again.ihs.out.100bins.norm",
                                         "chr2.ihs.out.100bins.norm"], names
        assert left == [], left
        assert [w for _, w in read("h12")[0]] == ["again.h12.out", "chr2.h12.out"]
        # With other settings it replaces the earlier scan of that data, which
        # is then not a part left out: the newest scan speaks for chromosome 1,
        # and chromosome 2, scored with the old settings, is what is left out.
        houki_run(binary, str(vcf), "--ihs", "--h12", "--chrom", "1", "--maf", "0.1", "--out",
                  str(scan / "again"))
        names, left = read("ihs")
        assert [n for n, _ in names] == ["again.ihs.out.100bins.norm"], names
        assert left == ["chr2.ihs.out"], left


def ihs_norm(path: pathlib.Path, ihh: float, n: int = 200) -> None:
    """An iHS .norm file whose every locus carries the same iHH."""
    rows = ["\t".join(["1", str(i), str(1000 * i), "0.3", f"{ihh:.6f}", f"{ihh:.6f}",
                       "0.100000", "0.500000", "0"]) for i in range(n)]
    path.write_text("chr\tid\tpos\tfreq\tihh1\tihh0\tihs\tnorm_ihs\tcrit\n"
                    + "".join(r + "\n" for r in rows))


def ihh12_norm(path: pathlib.Path, ihh12: float, n: int = 200) -> None:
    rows = ["\t".join(["1", str(i), str(1000 * i), "0.3", f"{ihh12:.6f}", "0.500000", "0"])
            for i in range(n)]
    path.write_text("chr\tid\tpos\tfreq\tihh12\tnorm_ihh12\tcrit\n"
                    + "".join(r + "\n" for r in rows))


def a_null_whose_haplotypes_do_not_fit_the_panel_is_named(binary):
    """With --scan-output the script compares the median of each statistic's
    raw measure on both sides and warns where the panel's is far above the
    null's, with what that costs the statistic (research.md 3.40)."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        mine, sim = d / "mine", d / "sim"
        mine.mkdir()
        sim.mkdir()
        cfg = {"scan_output": str(mine), "stats": ["ihs", "ihh12"]}
        prefixes = [str(sim / "r0000")]
        # The panel's haplotypes are fifty times the null's, as the chicken
        # panel's are against the village demography's.
        ihs_norm(sim / "r0000.ihs.out.norm", 0.001)
        ihh12_norm(sim / "r0000.ihh12.out.norm", 0.001)
        ihs_norm(mine / "panel.ihs.out.norm", 0.05)
        ihh12_norm(mine / "panel.ihh12.out.norm", 0.05)
        said: list = []
        S.compare_fit(cfg, prefixes, said.append)
        warn = [s for s in said if s.strip().startswith("!")]
        assert len(warn) == 2, said
        ihs, ihh12 = warn
        # Both medians, the ratio and the evidence are named. iHS adds up the
        # iHH of both alleles, iHH12 holds one column.
        assert "0.1" in ihs and "0.002" in ihs, ihs
        assert "0.05" in ihh12 and "0.001" in ihh12, ihh12
        for s in warn:
            assert "50" in s, s
            assert "research.md 3.40" in s, s
            assert "--profile" in s and "--demes" in s and "--stdpopsim" in s, s
            assert "--no-thin" not in s, s
        # What the misfit costs differs by statistic.
        assert "ihs" in ihs and "cancels" in ihs, ihs
        assert "ihh12" in ihh12 and "absolute" in ihh12, ihh12
        # A null and a panel of the same scale say nothing, and neither does
        # a panel whose measures sit below the null's.
        for panel in (0.001, 0.0004):
            ihs_norm(mine / "panel.ihs.out.norm", panel)
            ihh12_norm(mine / "panel.ihh12.out.norm", panel)
            said.clear()
            S.compare_fit(cfg, prefixes, said.append)
            assert not [s for s in said if s.strip().startswith("!")], (panel, said)
        # Without --scan-output there is nothing to compare.
        said.clear()
        S.compare_fit({"stats": ["ihs"]}, prefixes, said.append)
        assert said == [], said
        # A statistic whose output holds no usable rows is skipped, and the
        # other is still checked.
        ihs_norm(mine / "panel.ihs.out.norm", 0.05, n=0)
        ihh12_norm(mine / "panel.ihh12.out.norm", 0.05)
        said.clear()
        S.compare_fit(cfg, prefixes, said.append)
        warn = [s for s in said if s.strip().startswith("!")]
        assert len(warn) == 1 and "ihh12" in warn[0], said


def scan_of(d: pathlib.Path, prefix: str, stats=("ihs",), norm_apart=False, **input) -> None:
    """The files and the settings record of one scan, written by hand: what
    houki writes, as far as the script reads it. With norm_apart the scan did
    not normalise, and `houki norm` wrote a record of its own, which says
    nothing about the samples."""
    scan: dict = {}
    for st in stats:
        out = f"{prefix}.{st}.out"
        norm = f"{out}.100bins.norm"
        ihs_norm(d / norm, 0.001, n=5)
        (d / out).write_text("")
        scan[st] = {"files": [{"out": out, "norm": None if norm_apart else norm}],
                    "scan": {"maf": 0.05}, "norm": {"bins": 100}}
        if norm_apart:
            (d / f"{norm}.settings.json").write_text(json.dumps(
                {"format": 1, "command": "norm", "input": {"files": [out]},
                 "statistics": {st: {"files": [{"out": out, "norm": norm}],
                                     "scan": {"maf": 0.05}, "norm": {"bins": 100}}}}))
    (d / f"{prefix}.settings.json").write_text(json.dumps(
        {"format": 1, "command": "scan", "input": {"vcf": "panel.vcf", **input},
         "statistics": scan}))


def parts_of(d: pathlib.Path, population=None) -> list:
    return [n.name for n, _ in S.scan_parts(str(d), "ihs", population)["parts"]]


def refused(call, *said) -> None:
    try:
        call()
    except S.Fail as e:
        for word in said:
            assert word in str(e), (word, str(e))
    else:
        raise AssertionError(f"no Fail, expected one saying {said}")


def scans_of_several_sample_sets_are_not_pooled():
    """Runs that read different samples are not parts of one scan, whether
    they were given different --pop files or were one --pops run."""
    def names(*prefixes):
        return [f"{p}.ihs.out.100bins.norm" for p in prefixes]

    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        # Two --pop runs: no population to choose by.
        d = tmp / "pop"
        d.mkdir()
        scan_of(d, "a", pop="lists/yri.txt")
        scan_of(d, "b", pop="lists/ceu.txt")
        refused(lambda: S.scan_parts(str(d), "ihs"), "several populations", "yri.txt",
                "ceu.txt", "one directory per run")
        refused(lambda: parts_of(d, "YRI"), "YRI", "one directory per run")

        # A --pops run of three populations.
        for norm_apart in (False, True):
            d = tmp / f"pops{int(norm_apart)}"
            d.mkdir()
            for name in ("YRI", "CEU", "CHB"):
                scan_of(d, f"run.{name}", norm_apart=norm_apart, pop=None, pops="pops.tsv",
                        population=name)
            refused(lambda: S.scan_parts(str(d), "ihs"), "several populations", "YRI", "CEU",
                    "CHB", "--population NAME")
            assert parts_of(d, "CEU") == names("run.CEU"), parts_of(d, "CEU")
            assert S.record_entry(str(d), "ihs", "CEU")["files"][0]["out"] == "run.CEU.ihs.out"
            refused(lambda: parts_of(d, "GBR"), "GBR", "YRI", "CEU", "CHB")

        # One population split by chromosome pools as before, and takes its
        # own name only.
        d = tmp / "split"
        d.mkdir()
        for c in "12":
            scan_of(d, f"chr{c}.YRI", pop=None, pops="pops.tsv", population="YRI",
                    vcf=f"chr{c}.vcf")
        both = names("chr1.YRI", "chr2.YRI")
        assert parts_of(d) == both and parts_of(d, "YRI") == both, parts_of(d)
        refused(lambda: parts_of(d, "CEU"), "CEU", "YRI")
        d = tmp / "plain"
        d.mkdir()
        for c in "12":
            scan_of(d, f"chr{c}", pop="yri.txt", vcf=f"chr{c}.vcf")
        assert parts_of(d) == names("chr1", "chr2"), parts_of(d)
        refused(lambda: parts_of(d, "YRI"), "YRI", "yri.txt")

        # Populations and chromosomes: the chosen population's parts only.
        d = tmp / "both"
        d.mkdir()
        for c in "12":
            for name in ("YRI", "CEU", "CHB"):
                scan_of(d, f"chr{c}.{name}", pop=None, pops="pops.tsv", population=name,
                        vcf=f"chr{c}.vcf")
        assert parts_of(d, "CHB") == names("chr1.CHB", "chr2.CHB"), parts_of(d, "CHB")


def one_population_of_your_scan_is_chosen(binary):
    """--population picks the scans of one population of a --pops run, is
    shown in the summary and comes back with --params."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=600, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        (d / "pops.tsv").write_text("".join(f"s{i} {'AB'[i % 2]}\n" for i in range(12)))
        scan = d / "scan"
        scan.mkdir()
        for name, stat, maf in (("A", "--ihs", "0.1"), ("B", "--nsl", "0.05")):
            houki_run(binary, str(vcf), stat, "--maf", maf, "--out", str(scan / f"run.{name}"))
            path = scan / f"run.{name}.settings.json"
            rec = json.loads(path.read_text())
            rec["input"].update(pops=str(d / "pops.tsv"), population=name)
            path.write_text(json.dumps(rec))
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--houki", binary, "--length", "200000", "--replicates", "1"]
        out = d / "null"
        r = run([*base, "--out", str(out), "--scan-output", str(scan), "--population", "A"])
        assert r.returncode == 0, r.stderr
        # Statistics, options and files are population A's.
        assert "neutral null for ihs\n" in r.stderr, r.stderr
        assert "--maf 0.1" in r.stderr and "population A" in r.stderr, r.stderr
        saved = json.loads((out / "params.json").read_text())["settings"]
        assert saved["population"] == "A", saved
        again = ["--params", str(out / "params.json"), "--out", str(out), "--houki", binary]
        r = run([*again, "--scan-output", str(scan)])
        assert r.returncode == 0 and "population A" in r.stderr, r.stderr
        # Without your scan there is nothing to choose from, and the saved
        # name does not stop the run.
        r = run([*again, "--dry-run"])
        assert r.returncode == 0, r.stderr
        r = run([*base, "--out", str(d / "x"), "--stats", "ihs", "--population", "A"])
        assert r.returncode == 2 and "--scan-output" in r.stderr, r.stderr
        r = run([*base, "--out", str(d / "x"), "--scan-output", str(scan), "--population", "C"])
        assert r.returncode == 2 and "A, B" in r.stderr, r.stderr
        assert "Traceback" not in r.stderr, r.stderr


def the_samples_of_a_population_come_from_the_pops_file(binary):
    """With --population the script needs no --pop file: the population's
    samples are read from --pops, or from the file the scan's record names."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=600, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        lines = ["# sample population", "s7 A", "s0 B", "", "s1 A north", "s2 B",
                 "# s4 A", "s3\tA\tsouth extra"]
        pops = d / "pops.tsv"
        pops.write_text("\n".join(lines) + "\n")
        a = ["s7", "s1", "s3"]

        def scan_dir(name: str, recorded) -> pathlib.Path:
            where = d / name
            where.mkdir()
            (d / "a.txt").write_text("\n".join(a) + "\n")
            houki_run(binary, str(vcf), "--ihs", "--pop", str(d / "a.txt"), "--out",
                      str(where / "run.A"))
            path = where / "run.A.settings.json"
            rec = json.loads(path.read_text())
            rec["input"].update(pop=None, pops=recorded, population="A")
            path.write_text(json.dumps(rec))
            return where

        scan = scan_dir("scan", str(pops))
        lost = scan_dir("lost", str(d / "gone.tsv"))
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--houki", binary, "--length", "200000", "--replicates", "1"]

        def go(out, *args, where=scan):
            return run([*base, "--out", str(d / out), "--scan-output", str(where), *args])

        def listed(out):
            return (d / out / "population.A.txt").read_text().split("\n")[:-1]

        # The record's file, and a dry run that writes nothing.
        r = go("dry", "--population", "A", "--dry-run")
        assert r.returncode == 0, r.stderr
        assert not (d / "dry").exists()
        assert "3 samples of population A" in r.stderr and str(pops) in r.stderr, r.stderr
        r = go("null", "--population", "A")
        assert r.returncode == 0, r.stderr
        assert listed("null") == a, listed("null")
        assert "A (3 individuals)" in r.stderr, r.stderr
        saved = json.loads((d / "null/params.json").read_text())["settings"]
        assert saved["pops"] == str(pops) and saved["pop"] is None, saved

        # --params takes the same samples, with your scan or without it.
        again = ["--params", str(d / "null/params.json"), "--out", str(d / "null"),
                 "--houki", binary]
        for more in (["--scan-output", str(scan)], []):
            r = run([*again, *more])
            assert r.returncode == 0 and "reusing the 1 regions" in r.stderr, r.stderr
            assert "3 samples of population A" in r.stderr, r.stderr
        # A user's own list wins over the saved pops file.
        r = run([*again, "--pop", str(d / "a.txt"), "--dry-run"])
        assert r.returncode == 2 and "other settings" in r.stderr, r.stderr
        assert "--pops" not in r.stderr.split("other settings")[0], r.stderr

        # --pops names another file, and stands for a record's missing one.
        other = d / "other.tsv"
        other.write_text("s5 A\ns4 A\n")
        r = go("other", "--population", "A", "--pops", str(other), where=lost)
        assert r.returncode == 0, r.stderr
        assert listed("other") == ["s5", "s4"], listed("other")

        # The file edited since, or another population's samples: no reuse.
        kept = pops.read_text()
        pops.write_text("s7 A\ns1 A\ns5 A\n")
        r = go("null", "--population", "A")
        assert r.returncode == 2 and "changed" in r.stderr, r.stderr
        pops.write_text(kept)

        def refused(said, *args, where=scan):
            r = go("x", *args, where=where)
            assert r.returncode == 2 and "Traceback" not in r.stderr, r.stderr
            assert len(r.stderr.strip().splitlines()) == 1, r.stderr
            for word in said:
                assert word in r.stderr, (word, r.stderr)

        refused(["gone.tsv", "--pops FILE", "--pop FILE"], "--population", "A", where=lost)
        nameless = scan_dir("nameless", None)
        refused(["--pops FILE", "--pop FILE"], "--population", "A", where=nameless)
        other.write_text("s5 C\ns4 D\n")
        refused(["no population A", "C, D"], "--population", "A", "--pops", str(other))
        other.write_text("# x\ns5 A\n\ns4\n")
        refused([f"{other}", "line 4"], "--population", "A", "--pops", str(other))
        other.write_text("t1 A\n")
        refused(["VCF", "population A"], "--population", "A", "--pops", str(other))
        refused(["--pops", "--population"], "--pops", str(pops))
        refused(["--pops", "--pop "], "--population", "A", "--pops", str(pops), "--pop",
                str(d / "a.txt"))
        refused(["--pops", "no such file"], "--population", "A", "--pops", str(d / "no"))

        # With --pop the user's list wins and no pops file is needed.
        (d / "two.txt").write_text("s8\ns9\n")
        r = go("own", "--population", "A", "--pop", str(d / "two.txt"), where=lost)
        assert r.returncode == 0, r.stderr
        assert "2 samples of --pop" in r.stderr, r.stderr
        assert not (d / "own/population.A.txt").exists()


def a_pops_scan_of_houki_is_read_by_population(binary):
    """What houki --pops writes is what --population reads: a record for each
    population, which names the pops file, and that file's samples."""
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "panel.vcf"
        panel_vcf(vcf, rows=600, missing=0.0, gq=(99,))
        (d / "const.yaml").write_text(CONST)
        a, b = ["s9", "s0", "s4", "s2", "s6", "s11"], ["s1", "s3", "s5", "s7", "s8", "s10"]
        pops = d / "pops.tsv"
        pops.write_text("# sample population\n"
                        + "".join(f"{x}\tA\n{y}\tB extra\n" for x, y in zip(a, b)))
        scan = d / "scan"
        scan.mkdir()
        houki_run(binary, str(vcf), "--ihs", "--maf", "0.1", "--pops", str(pops), "--out",
                  str(scan / "run"))
        for name in ("A", "B"):
            rec = json.loads((scan / f"run.{name}.settings.json").read_text())
            assert rec["input"]["population"] == name and rec["input"]["pop"] is None, rec
            assert rec["input"]["pops"] == str(pops), rec["input"]
        base = ["--vcf", str(vcf), "--demes", str(d / "const.yaml"), "--mu", "2.5e-8",
                "--rec", "1e-8", "--houki", binary, "--length", "200000", "--replicates", "1",
                "--scan-output", str(scan)]
        r = run([*base, "--out", str(d / "x")])
        assert r.returncode == 2 and "several populations: A, B" in r.stderr, r.stderr
        r = run([*base, "--out", str(d / "null"), "--population", "B"])
        assert r.returncode == 0, r.stderr
        assert "6 samples of population B" in r.stderr and "--maf 0.1" in r.stderr, r.stderr
        assert (d / "null/population.B.txt").read_text().split() == b
        # The simulated regions are scanned with the scan's options and not
        # with its populations.
        used = json.loads((d / "null/params.json").read_text())["settings"]
        assert "--pops" not in str(used["houki_args"]), used


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    tests = [
        the_vcf_gives_the_panel_its_errors_and_density,
        the_default_chromosome_is_one_that_has_rows,
        genotype_errors_and_missing_calls_hit_their_rate,
        a_region_is_drawn_where_the_panel_holds_loci,
        thinning_follows_the_panels_density,
        lambda: the_thinning_follows_the_scans_own_maf(binary),
        lambda: the_default_maf_changes_nothing(binary),
        lambda: rare_sites_kept_in_the_panel_need_no_thinning(binary),
        lambda: windows_without_a_score_are_left_out(binary),
        lambda: the_options_of_the_real_scan_are_split(binary),
        lambda: the_panel_is_read_from_stretches_along_the_chromosome(binary),
        lambda: the_settings_of_both_sides_are_compared_from_their_records(binary),
        lambda: the_scans_record_gives_the_statistics_and_the_options(binary),
        lambda: windows_ranked_by_their_mean_are_named(binary),
        lambda: a_statistic_without_a_null_is_named(binary),
        lambda: a_run_from_the_record_normalises_as_the_scan_did(binary),
        lambda: a_second_call_reuses_the_regions(binary),
        lambda: there_are_two_help_pages(binary),
        lambda: the_map_reaches_the_scans_only_when_asked(binary),
        lambda: scanning_on_the_map_needs_a_map(binary),
        lambda: the_no_crossover_warning_speaks_for_the_scans_only_when_they_read_the_map(binary),
        lambda: the_messages_say_what_to_change(binary),
        lambda: what_the_command_line_gives_wins_over_the_params_file(binary),
        lambda: an_edited_input_file_does_not_reuse_the_old_regions(binary),
        lambda: ordinary_mistakes_get_a_message_and_no_traceback(binary),
        lambda: a_dry_run_prints_the_choices_and_writes_nothing(binary),
        lambda: a_small_run_gives_cutoffs_and_repeats_itself(binary),
        lambda: the_estimate_counts_the_rounds_of_regions(binary),
        lambda: the_fast_model_is_msprimes_smck_and_old_names_still_load(binary),
        lambda: missing_calls_cost_the_rows_the_vcf_loses(binary),
        lambda: a_run_that_phased_its_own_genotypes_is_refused(binary),
        lambda: the_human_profile_is_stdpopsims_out_of_africa(binary),
        lambda: two_populations_are_sampled_for_the_xp_statistics(binary),
        lambda: your_own_windows_get_an_empirical_p(binary),
        lambda: options_at_their_defaults_are_left_out(binary),
        lambda: a_scan_in_parts_is_read_whole(binary),
        lambda: a_null_whose_haplotypes_do_not_fit_the_panel_is_named(binary),
        scans_of_several_sample_sets_are_not_pooled,
        lambda: one_population_of_your_scan_is_chosen(binary),
        lambda: the_samples_of_a_population_come_from_the_pops_file(binary),
        lambda: a_pops_scan_of_houki_is_read_by_population(binary),
    ]
    for t in tests:
        t()
    print(f"OK: {len(tests)} simnull tests passed")


if __name__ == "__main__":
    main()
