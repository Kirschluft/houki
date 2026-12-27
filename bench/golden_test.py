#!/usr/bin/env python3
"""Tests of the golden gate itself: bench/golden.sh and bench/goldencmp.py.

    python3 -I bench/golden_test.py

A gate that passes on a broken binary guards nothing, so these run it on
stand-ins for houki (shell scripts that write a fixed output, fail, or write
nothing) and check its exit status. No real binary is run.
"""

from __future__ import annotations

import gzip
import os
import stat
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
HEAD = "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n"
ROWS = "1\t0\t100\t0.5\t0.25\t0.5\t-0.30103\n1\t1\t200\t0.25\t0.5\t0.25\t0.30103\n"

# A stand-in binary: `--help` names the options golden.sh looks for; a run
# does what $MODE says with the file after --out.
FAKE = r"""#!/bin/sh
[ "$1" = --help ] && { echo "--ihs --no-norm"; exit 0; }
out=
while [ $# -gt 0 ]; do [ "$1" = --out ] && out=$2; shift; done
case $MODE in
good) cp "$GOOD" "$out" ;;
crash) exit 101 ;;
silent) : ;;
esac
"""


def golden_sh(d: Path, cmd: str, mode: str, panel: bool = True,
              also: str = "") -> subprocess.CompletedProcess:
    vcf = d / "panel.vcf"
    if panel:
        vcf.write_text("##fileformat=VCFv4.2\n")
    env = {**os.environ, "HOUKI": str(d / "fake"), "MODE": mode, "GOOD": str(d / "good.out"),
           "GOLDEN_DIR": str(d / "golden"), "GOLDEN_SPECS": f"p:{vcf}:1000:1", "ALSO": also}
    return subprocess.run(["bash", str(REPO / "bench/golden.sh"), cmd], env=env,
                          capture_output=True, text=True)


def test_golden_sh() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "fake").write_text(FAKE)
        (d / "fake").chmod((d / "fake").stat().st_mode | stat.S_IXUSR)
        (d / "good.out").write_text(HEAD + ROWS)

        r = golden_sh(d, "exact", "good")
        assert r.returncode == 1 and "nothing was compared" in r.stderr, "no golden yet: fails"
        assert golden_sh(d, "write", "good").returncode == 0
        for cmd in ("exact", "check", "units"):
            r = golden_sh(d, cmd, "good")
            assert r.returncode == 0, (cmd, r.stdout, r.stderr)
        # The work directory now holds a matching output from the passing
        # run. A binary that fails must not be judged by it.
        for mode in ("crash", "silent"):
            for cmd in ("exact", "check", "units"):
                r = golden_sh(d, cmd, mode)
                assert r.returncode == 1 and "FAILED" in r.stderr, (mode, cmd, r.stdout, r.stderr)
                assert "byte-identical" not in r.stdout
        assert golden_sh(d, "write", "crash").returncode == 1
        # A changed output fails both comparisons. One unit of the last
        # decimal is what `units` lets through, and two are not. (The failed
        # write above took the golden away: write it again first.)
        assert golden_sh(d, "write", "good").returncode == 0
        (d / "good.out").write_text(HEAD + ROWS.replace("0.30103\n", "0.30104\n"))
        for cmd, said in (("exact", "BYTES DIFFER"), ("check", "FIELDS MOVED")):
            r = golden_sh(d, cmd, "good")
            assert r.returncode == 1 and said in r.stdout + r.stderr, (cmd, r.stdout, r.stderr)
        # ... in a score's column only when it is named.
        r = golden_sh(d, "units", "good")
        assert r.returncode == 1 and "--also ihs" in r.stdout, (r.stdout, r.stderr)
        r = golden_sh(d, "units", "good", also="ihs")
        assert r.returncode == 0 and "ihs: 2 by one unit" in r.stdout, (r.stdout, r.stderr)
        (d / "good.out").write_text(HEAD + ROWS.replace("0.30103\n", "0.30105\n"))
        r = golden_sh(d, "units", "good", also="ihs")
        assert r.returncode == 1 and "by more than rounding" in r.stdout, (r.stdout, r.stderr)
        # An integral's column needs no naming.
        (d / "good.out").write_text(HEAD + ROWS.replace("\t0.25\t0.5\t-", "\t0.26\t0.5\t-"))
        r = golden_sh(d, "units", "good")
        assert r.returncode == 0 and "ihh1: 1 by one unit" in r.stdout, (r.stdout, r.stderr)
        # An absent panel is skipped, and a run that compared nothing fails.
        (d / "panel.vcf").unlink()
        r = golden_sh(d, "exact", "good", panel=False)
        assert r.returncode == 1 and "nothing was compared" in r.stderr, (r.stdout, r.stderr)


# A stand-in for runs of the sets too: a run whose --out has no .out suffix
# writes PREFIX.<stat>.out for each statistic asked for, with a log and a
# settings record that differ from run to run. $MODE breaks the set runs only.
FAKE_SETS = r"""#!/bin/sh
[ "$1" = --help ] && { echo "--ihs --no-norm $RSB"; exit 0; }
out= stats=
while [ $# -gt 0 ]; do
    case $1 in
    --out) out=$2 ;;
    --ihs | --nsl | --ihh12 | --h12 | --xpehh | --xpnsl | --rsb) stats="$stats ${1#--}" ;;
    esac
    shift
done
case $out in *.out) cp "$GOOD" "$out"; exit 0 ;; esac
echo $$ >"$out.log"
echo $$ >"$out.settings.json"
[ "$MODE" = silent ] && exit 0
for s in $stats; do
    [ "$MODE" = missing ] && [ "$s" = nsl ] && continue
    if [ "$MODE" = changed ] && [ "$s" = nsl ]; then
        sed 's/0\.30103$/0.30104/' "$GOOD" >"$out.$s.out"
    else
        cp "$GOOD" "$out.$s.out"
    fi
done
[ "$MODE" = extra ] && cp "$GOOD" "$out.more.out"
[ "$MODE" = crash ] && exit 101
exit 0
"""


def test_golden_sets() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        fake, golden = d / "fake", d / "golden"
        fake.write_text(FAKE_SETS)
        fake.chmod(fake.stat().st_mode | stat.S_IXUSR)
        (d / "good.out").write_text(HEAD + ROWS)
        columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()
        samples = ["s1", "s2", "s3", "s4", "s5"]
        text = "##fileformat=VCFv4.2\n" + "\t".join(columns + samples) + "\n"
        (d / "panel.vcf").write_text(text)
        (d / "panel.vcf.gz").write_bytes(gzip.compress(text.encode()))

        def run(cmd: str, mode: str = "good", sets: str = "one,unph,xp,uxp",
                vcf: str = "panel.vcf", rsb: str = "--rsb", also: str = "") -> subprocess.CompletedProcess:
            spec = f"p:{d / vcf}:1000:1" + (f":{sets}" if sets else "")
            env = {**os.environ, "HOUKI": str(fake), "MODE": mode, "RSB": rsb, "ALSO": also,
                   "GOOD": str(d / "good.out"), "GOLDEN_DIR": str(golden), "GOLDEN_SPECS": spec}
            return subprocess.run(["bash", str(REPO / "bench/golden.sh"), cmd], env=env,
                                  capture_output=True, text=True)

        # Four fields: iHS only.
        assert run("write", sets="").returncode == 0
        assert sorted(f.name for f in golden.glob("p.*")) == ["p.ihs.out"]
        # A set without a golden is skipped.
        r = run("exact")
        assert r.returncode == 0 and r.stdout.count("skipped") == 4, (r.stdout, r.stderr)

        for vcf in ("panel.vcf.gz", "panel.vcf"):
            r = run("write", vcf=vcf)
            assert r.returncode == 0, (r.stdout, r.stderr)
            assert (golden / ".work/p.pop.A").read_text().split() == samples[:2]
            assert (golden / ".work/p.pop.B").read_text().split() == samples[2:]
        assert sorted(f.name for f in golden.glob("p.one.*")) == [
            "p.one.h12.out", "p.one.ihh12.out", "p.one.ihs.out", "p.one.nsl.out"]
        for cmd in ("exact", "check", "units"):
            r = run(cmd)
            assert r.returncode == 0, (cmd, r.stdout, r.stderr)
            assert "p one: 4 files" in r.stdout and "p uxp: 3 files" in r.stdout, r.stdout
        # A set's file whose score moved by one unit passes `units` alone, once
        # the column is named.
        r = run("units", "changed", sets="one", also="ihs")
        assert r.returncode == 0 and "p one: 4 files within rounding" in r.stdout, (r.stdout, r.stderr)
        assert "p.one.nsl.out" in r.stdout and "by one unit" in r.stdout, r.stdout

        broken = [("missing", "MISSING p.one.nsl.out"), ("extra", "EXTRA p.one.more.out"),
                  ("changed", "p.one.nsl.out"), ("crash", "FAILED"), ("silent", "FAILED")]
        for mode, said in broken:
            for cmd in ("exact", "check", "units"):
                if (mode, cmd) == ("changed", "units"):
                    continue
                r = run(cmd, mode, sets="one")
                assert r.returncode == 1 and said in r.stderr, (mode, cmd, r.stdout, r.stderr)
                assert "p one: 4 files" not in r.stdout, (mode, cmd, r.stdout)
        # A failed write leaves no part of a set behind.
        assert run("write", "crash", sets="one").returncode == 1
        assert not list(golden.glob("p.one.*"))
        # A binary from before the sets runs iHS only.
        r = run("exact", rsb="")
        assert r.returncode == 0 and "sets skipped" in r.stdout, (r.stdout, r.stderr)


def cmp(d: Path, golden: str, current: str) -> int:
    (d / "g.out").write_text(golden)
    (d / "c.out").write_text(current)
    return subprocess.run([sys.executable, "-I", str(REPO / "bench/goldencmp.py"), str(d / "g.out"),
                           str(d / "c.out")], capture_output=True, text=True).returncode


def test_goldencmp() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        base = HEAD + ROWS
        assert cmp(d, base, base) == 0
        assert cmp(d, base, base.replace("0.30103\n", "0.30103000000001\n", 1)) == 0, "within 1e-12"
        assert cmp(d, base, base.replace("0.25\t0.5\t-0.30103", "0.26\t0.5\t-0.30103")) == 1
        assert cmp(d, base, base.replace("-0.30103", "nan")) == 1, "NaN against a number"
        assert cmp(d, base, base.replace("-0.30103", "inf")) == 1
        nan = base.replace("-0.30103", "nan")
        assert cmp(d, nan, nan) == 0, "the same text on both sides"
        assert cmp(d, base, base.replace("\t-0.30103\n", "\n")) == 1, "a row with a field missing"
        assert cmp(d, base, HEAD + ROWS.splitlines(keepends=True)[0]) == 1, "a row missing"
        assert cmp(d, base, base.replace("\t100\t", "\t101\t")) == 1, "another locus"
        assert cmp(d, base, base.replace("ihs\n", "nsl\n")) == 1, "another header"


def units(d: Path, golden: str, current: str, norm: str | None = None,
          name: str = "x.ihs.out", also: str = "", freely: str = "") -> subprocess.CompletedProcess:
    """`goldencmp.py --units` on two texts, as files called `name` in two
    directories, with `norm` as the .norm file beside the current windows."""
    for sub, text in (("g", golden), ("c", current)):
        (d / sub).mkdir(exist_ok=True)
        (d / sub / name).write_text(text)
    norm_file = d / "c" / name.removesuffix(".100kb.windows")
    if norm is not None:
        norm_file.write_text(norm)
    elif name.endswith(".windows"):
        norm_file.unlink(missing_ok=True)
    return subprocess.run([sys.executable, "-I", str(REPO / "bench/goldencmp.py"), "--units",
                           "--also", also, "--freely", freely, str(d / "g" / name),
                           str(d / "c" / name)],
                          capture_output=True, text=True)


def test_units() -> None:
    """What a change of rounding may move, and what it may not."""
    head = "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\tcrit\n"
    rows = ("1\ta\t100\t0.500000\t0.250000\t0.500000\t-0.301030\t0\n"
            "1\tb\t200\t0.250000\t0.500000\t0.250000\t0.000000\t1\n")
    base = head + rows
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        r = units(d, base, base)
        assert r.returncode == 0 and "the same text" in r.stdout, r.stdout
        # An integral, one unit either way: counted by column.
        r = units(d, base, base.replace("\t0.250000\t0.500000\t-", "\t0.250001\t0.499999\t-")
                  .replace("\t0.500000\t0.250000\t0.0", "\t0.500001\t0.250000\t0.0"))
        assert r.returncode == 0, r.stdout
        assert "3 cells moved" in r.stdout and "ihh0: 1 by one unit" in r.stdout, r.stdout
        assert "ihh1: 2 by one unit" in r.stdout, r.stdout
        # A score, or its zero, moves only when its column is named.
        for text in (base.replace("-0.301030", "-0.301031"), base.replace("\t0.000000\t1", "\t-0.000000\t1")):
            r = units(d, base, text)
            assert r.returncode == 1 and "--also ihs" in r.stdout, r.stdout
            r = units(d, base, text, also="ihs")
            assert r.returncode == 0 and ("ihs: 1 by one unit" in r.stdout
                                          or "ihs: 1 in the sign of a zero" in r.stdout), r.stdout
            assert units(d, base, text, also="nsl,crit").returncode == 1
        # A column with an integral's name that holds a negative value holds
        # scores (unphased iHS and nSL), and moves only when it is named.
        scores = base.replace("\t0.250000\t0.500000\t-", "\t0.250000\t-0.500000\t-")
        text = scores.replace("\t0.500000\t0.250000\t0.0", "\t0.500000\t0.250001\t0.0")
        r = units(d, scores, text)
        assert r.returncode == 1 and "--also ihh0" in r.stdout and "holds scores" in r.stdout, r.stdout
        assert units(d, scores, text, also="ihh0").returncode == 0
        # ... while the integral beside it moves freely.
        r = units(d, scores, scores.replace("\t0.500000\t0.250000\t0.0", "\t0.500001\t0.250000\t0.0"))
        assert r.returncode == 0 and "ihh1: 1 by one unit" in r.stdout, r.stdout
        # A named score moves by chance, so in few cells: 3 pass, 4 do not,
        # unless the column is named as one that moves freely.
        def table(bumped: int) -> str:
            """Eight rows, the score of the first `bumped` one unit up."""
            return head + "".join(
                f"1\t{i}\t{i}\t0.500000\t0.250000\t0.500000\t0.3010{10 + 2 * i + (i < bumped)}\t0\n"
                for i in range(8))
        many, three, four = table(0), table(3), table(4)
        assert units(d, many, three, also="ihs").returncode == 0
        r = units(d, many, four, also="ihs")
        assert r.returncode == 1 and "by chance" in r.stdout, r.stdout
        r = units(d, many, four, freely="ihs")
        assert r.returncode == 0 and "ihs: 4 by one unit" in r.stdout, r.stdout
        # The limit is for scores: an integral named beside them moves as before.
        r = units(d, many, many.replace("\t0.250000\t", "\t0.250001\t"), also="ihh1,ihs")
        assert r.returncode == 0 and "ihh1: 8 by one unit" in r.stdout, r.stdout
        # Naming a column does not widen what may happen to it, or to others.
        assert units(d, base, base.replace("-0.301030", "-0.301032"), also="ihs").returncode == 1
        assert units(d, base, base.replace("\t0.000000\t1\n", "\t0.000000\t0\n"), also="ihs").returncode == 1
        # A whole number that moved, as a flag does when a score crosses its cutoff.
        r = units(d, base, base.replace("\t0.000000\t1\n", "\t0.000000\t0\n"))
        assert r.returncode == 1 and "crit at 1 b 200: golden 1, current 0" in r.stdout, r.stdout
        failing = [
            ("two units", base.replace("\t0.250000\t0.500000\t-", "\t0.250002\t0.500000\t-")),
            ("another number of decimals", base.replace("\t0.250000\t0.500000\t-", "\t0.25000\t0.500000\t-")),
            ("a number against text", base.replace("\t0.250000\t0.500000\t-", "\tnan\t0.500000\t-")),
            ("another locus", base.replace("\tb\t200\t", "\tb\t201\t")),
            ("a row missing", head + rows.splitlines(keepends=True)[0]),
            ("a row more", base + rows.splitlines(keepends=True)[1]),
            ("a field missing", base.replace("\t1\n", "\n")),
            ("another header", base.replace("ihs\tcrit", "nsl\tcrit")),
        ]
        for what, text in failing:
            assert units(d, base, text).returncode == 1, what
        nan = base.replace("-0.301030", "nan")
        assert units(d, nan, nan).returncode == 0, "the same text on both sides"

        # A window's peak: another locus passes where both scores print within
        # one unit of each other in size, read from the .norm file of this run.
        whead = "chr\tstart\tend\tn_snps\tscore\tpeak_pos\n"
        wins = "1\t1\t100000\t3\t2.500000\t200\n1\t100001\t200000\t2\t1.000000\t100100\n"
        nhead = "chr\tid\tpos\tfreq\tihs\tnorm_ihs\tcrit\n"
        norm = nhead + "".join(f"1\t.\t{p}\t0.5\t0.1\t{z}\t0\n" for p, z in
                              [(100, "2.500000"), (200, "-2.500000"), (300, "2.499999"),
                               (400, "2.499998"), (100100, "1.000000"), (100200, "0.900000")])
        name = "x.ihs.out.100bins.norm.100kb.windows"
        for to, ok in (("100", True), ("300", True), ("400", False), ("999", False)):
            moved = whead + wins.replace("\t200\n", f"\t{to}\n")
            r = units(d, whead + wins, moved, norm, name, also="peak_pos")
            assert (r.returncode == 0) == ok, (to, r.stdout)
            if ok:
                assert "peak_pos: 1 to another locus of the same score" in r.stdout, r.stdout
            # Not named, a peak stays where it is.
            r = units(d, whead + wins, moved, norm, name)
            assert r.returncode == 1 and (not ok or "--also peak_pos" in r.stdout), (to, r.stdout)
        # Without the .norm file a moved peak cannot be judged, and fails.
        r = units(d, whead + wins, whead + wins.replace("\t200\n", "\t100\n"), None, name,
                  also="peak_pos")
        assert r.returncode == 1 and "to judge them by" in r.stdout, r.stdout
        # A window count is a whole number like any other.
        r = units(d, whead + wins, whead + wins.replace("\t3\t2.5", "\t4\t2.5"), norm, name,
                  also="peak_pos,n_snps")
        assert r.returncode == 1, r.stdout


def main() -> int:
    test_golden_sh()
    test_golden_sets()
    test_goldencmp()
    test_units()
    print("golden gate: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
