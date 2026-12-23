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


def golden_sh(d: Path, cmd: str, mode: str, panel: bool = True) -> subprocess.CompletedProcess:
    vcf = d / "panel.vcf"
    if panel:
        vcf.write_text("##fileformat=VCFv4.2\n")
    env = {**os.environ, "HOUKI": str(d / "fake"), "MODE": mode, "GOOD": str(d / "good.out"),
           "GOLDEN_DIR": str(d / "golden"), "GOLDEN_SPECS": f"p:{vcf}:1000:1"}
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
        for cmd in ("exact", "check"):
            r = golden_sh(d, cmd, "good")
            assert r.returncode == 0, (cmd, r.stdout, r.stderr)
        # The work directory now holds a matching output from the passing
        # run. A binary that fails must not be judged by it.
        for mode in ("crash", "silent"):
            for cmd in ("exact", "check"):
                r = golden_sh(d, cmd, mode)
                assert r.returncode == 1 and "FAILED" in r.stderr, (mode, cmd, r.stdout, r.stderr)
                assert "byte-identical" not in r.stdout
        assert golden_sh(d, "write", "crash").returncode == 1
        # A changed output fails both comparisons.
        (d / "good.out").write_text(HEAD + ROWS.replace("0.30103\n", "0.30104\n"))
        for cmd in ("exact", "check"):
            assert golden_sh(d, cmd, "good").returncode == 1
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
                vcf: str = "panel.vcf", rsb: str = "--rsb") -> subprocess.CompletedProcess:
            spec = f"p:{d / vcf}:1000:1" + (f":{sets}" if sets else "")
            env = {**os.environ, "HOUKI": str(fake), "MODE": mode, "RSB": rsb,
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
        for cmd in ("exact", "check"):
            r = run(cmd)
            assert r.returncode == 0, (cmd, r.stdout, r.stderr)
            assert "p one: 4 files" in r.stdout and "p uxp: 3 files" in r.stdout, r.stdout

        broken = [("missing", "MISSING p.one.nsl.out"), ("extra", "EXTRA p.one.more.out"),
                  ("changed", "p.one.nsl.out"), ("crash", "FAILED"), ("silent", "FAILED")]
        for mode, said in broken:
            for cmd in ("exact", "check"):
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


def main() -> int:
    test_golden_sh()
    test_golden_sets()
    test_goldencmp()
    print("golden gate: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
