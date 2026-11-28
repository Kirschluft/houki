#!/usr/bin/env python3
"""The option sweep reference: selscan on tiny.vcf under a grid of options,
for `tests/concordance.rs` (`option_sweep_matches_selscan`).

    bench/regen_sweep.py SELSCAN

Writes tests/fixtures/tiny.selscan.sweep.gz and tests/fixtures/tiny.map.gz.
Each case is a statistic (phased or unphased) with one combination of
options, run on the whole of tiny.vcf; XP compares the first 10 samples
against the last 10, unphased reads `0/1` genotypes, and the map cases use
tiny.map.gz (every site, a varying rate). A case is one line

    #case <name> <houki arguments> <columns> <loci>

then pos and the named columns of every locus, as selscan printed them.
The test checks the number of loci and each locus's values. `bench/regen_fixtures.sh` runs this.
"""

from __future__ import annotations

import gzip
import math
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
FX = REPO / "tests" / "fixtures"
VCF = FX / "tiny.vcf"

# The statistics and whether selscan needs --pmap without a map.
STATS = {"ihs": True, "nsl": False, "xpehh": True, "xpnsl": False, "ihh12": True}
OPTIONS = [
    [],
    ["--max-extend", "0"],
    ["--max-extend", "30000"],
    ["--max-extend-nsl", "0"],
    ["--max-extend-nsl", "7"],
    ["--trunc-ok"],
    ["--trunc-ok", "--max-extend", "0", "--max-extend-nsl", "0"],
    ["--cutoff", "0.2"],
    ["--maf", "0.2"],
    ["--keep-low-freq", "--maf", "0.2"],
    ["--max-gap", "5000"],
    ["--max-gap", "5000", "--trunc-ok"],
    ["--gap-scale", "3000"],
    ["--alt"],
    ["--alt", "--trunc-ok"],
    ["--alt", "--max-extend", "0", "--cutoff", "0.2"],
    ["--wagh"],
]
MAP_OPTIONS = [
    [],
    ["--trunc-ok"],
    ["--max-extend", "30000"],
    ["--max-gap", "5000"],
    ["--gap-scale", "3000"],
    ["--alt"],
]
SKIP_COLUMNS = {"id", "chr", "pos", "gpos"}


def applies(stat: str, unphased: bool, opts: list[str]) -> bool:
    """Whether houki takes the combination (it refuses options that do not
    apply: tests/cli.rs)."""
    xp = stat.startswith("xp")
    nsl = stat in ("nsl", "xpnsl")
    if unphased and stat == "ihh12":
        return False
    if "--max-extend-nsl" in opts and not nsl:
        return False
    if "--maf" in opts and xp:
        return False
    if "--wagh" in opts and (not xp or unphased):
        return False
    return True


def write_inputs(t: Path) -> None:
    lines = VCF.read_text().splitlines(keepends=True)
    body = [l for l in lines if not l.startswith("##")]
    unphased = [
        l if l.startswith("#") else "\t".join(
            f if i < 9 else f.replace("|", "/") for i, f in enumerate(l.rstrip("\n").split("\t"))
        ) + "\n"
        for l in body
    ]
    for name, rows in (("p", body), ("u", unphased)):
        cut = [r.rstrip("\n").split("\t") for r in rows]
        (t / f"{name}A.vcf").write_text("".join("\t".join(c[:19]) + "\n" for c in cut))
        (t / f"{name}B.vcf").write_text("".join("\t".join(c[:9] + c[19:29]) + "\n" for c in cut))
        (t / f"{name}.vcf").write_text("".join(rows))
    # The map: every site, a rate varying between 0.1 and 1.9 cM/Mb.
    out, cm, prev = [], 0.0, None
    for l in body:
        if l.startswith("#"):
            continue
        c = l.split("\t", 3)
        pos = int(c[1])
        if prev is not None:
            cm += (pos - prev) * 1e-6 * (1.0 + 0.9 * math.sin(pos / 150_000))
        prev = pos
        out.append(f"{c[0]}\t{c[2]}\t{cm:.8f}\t{pos}\n")
    (t / "tiny.map").write_text("".join(out))


def main() -> None:
    selscan = sys.argv[1]
    cases = [
        (stat, unphased, opts, False)
        for unphased in (False, True)
        for stat in STATS
        for opts in OPTIONS
        if applies(stat, unphased, opts)
    ] + [
        (stat, unphased, opts, True)
        for unphased in (False, True)
        for stat in ("ihs", "xpehh", "ihh12")
        for opts in MAP_OPTIONS
        if applies(stat, unphased, opts)
    ]
    text = []
    with tempfile.TemporaryDirectory() as tdir:
        t = Path(tdir)
        write_inputs(t)
        for stat, unphased, opts, genetic in cases:
            k = "u" if unphased else "p"
            xp = stat.startswith("xp")
            name = "_".join(
                [k, stat, "map" if genetic else "bp"] + [o.lstrip("-") for o in opts]
            )
            inputs = (
                ["--vcf", t / f"{k}A.vcf", "--vcf-ref", t / f"{k}B.vcf"]
                if xp
                else ["--vcf", t / f"{k}.vcf"]
            )
            dist = (
                ["--map", t / "tiny.map"] if genetic else (["--pmap"] if STATS[stat] else [])
            )
            flags = [f"--{stat}"] + (["--unphased"] if unphased else [])
            subprocess.run(
                [selscan, *flags, *inputs, *dist, *opts, "--threads", "1", "--out", t / name],
                check=True,
                capture_output=True,
            )
            suffix = ".alt.out" if "--alt" in opts else ".out"
            rows = (t / f"{name}.{stat}{suffix}").read_text().splitlines()
            header = rows[0].split("\t")
            cols = [c for c in header if c not in SKIP_COLUMNS]
            loci = rows[1:]
            houki = flags + (["--map", "MAP"] if genetic else []) + opts
            text.append(
                f"#case\t{name}\t{' '.join(houki)}\t{','.join(cols)}\t{len(loci)}\n"
            )
            ipos = header.index("pos")
            icols = [header.index(c) for c in cols]
            for locus in loci:
                f = locus.split("\t")
                text.append("\t".join([f[ipos]] + [f[j] for j in icols]) + "\n")
        mapped = (t / "tiny.map").read_bytes()
    with gzip.GzipFile(FX / "tiny.selscan.sweep.gz", "wb", 9, mtime=0) as g:
        g.write("".join(text).encode())
    with gzip.GzipFile(FX / "tiny.map.gz", "wb", 9, mtime=0) as g:
        g.write(mapped)
    print(f"regen_sweep: {len(cases)} cases", file=sys.stderr)


if __name__ == "__main__":
    main()
