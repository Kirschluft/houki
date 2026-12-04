#!/usr/bin/env python3
"""Rsb against rehh 3.2.3 on real data: 1000 Genomes chr22 YRI against CEU,
and chicken chr16 and chr10 split into the first 24 samples and the rest
(the XP inputs of bench/compat.py, which makes them).

Both tools get the same sites: rows with a duplicated position (every copy),
with a genotype other than 0|0, 0|1, 1|0, 1|1 in the two populations, or
monomorphic in both are left out first, and houki's report must then drop
nothing. Two cases, both without a reach (--max-extend 0, as rehh):
  gaps  houki's --gap-scale 20000 and --max-gap 200000; rehh scalegap and
        maxgap the same
  off   no gap rules in either (rehh's defaults)
and houki at its defaults (1 Mb reach) against `gaps`, to count the loci
the reach changes. Not timed.

    bench/rsb_rehh.py run [--only yri22,chr16,chr10]
    bench/rsb_rehh.py report

Results in bench/results/rsb_rehh/<set>/; the report in report.txt there.
"""

from __future__ import annotations

import argparse
import gzip
import math
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pins  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
IN = REPO / "bench/results/compat/in"
W = REPO / "bench/results/rsb_rehh"
HOUKI = pins.houki_bin()
RTHREADS = "16"

SETS = {
    "yri22": (IN / "xp_clean.vcf.gz", IN / "YRI.txt", IN / "CEU.txt"),
    "chr16": (REPO / "data/bench/real_chr/chr16.vcf", IN / "chr16.halfA.txt", IN / "chr16.halfB.txt"),
    "chr10": (REPO / "data/bench/real_chr/chr10.vcf", IN / "chr10.halfA.txt", IN / "chr10.halfB.txt"),
}
CASES = {
    "gaps": (["--max-extend", "0"], ["20000", "200000"]),
    "off": (["--max-extend", "0", "--gap-scale", "0", "--max-gap", "0"], []),
}
GT = {"0|0": "00", "0|1": "01", "1|0": "10", "1|1": "11"}


def say(msg: str) -> None:
    print(msg, flush=True)


def opener(p: Path):
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p)


def clean(name: str) -> None:
    """panel.vcf (the two populations' samples, the rows both tools read),
    haps.tsv for rehh, and A.txt, B.txt."""
    d = W / name
    if (d / "haps.tsv").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    vcf, a, b = SETS[name]
    names_a = open(a).read().split()
    names_b = open(b).read().split()
    seen: dict[tuple[str, str], int] = {}
    with opener(vcf) as f:
        for line in f:
            if line[0] != "#":
                k = tuple(line.split("\t", 2)[:2])
                seen[k] = seen.get(k, 0) + 1
    drop = {"duplicate": 0, "genotype": 0, "monomorphic": 0}
    kept = 0
    with opener(vcf) as f, open(d / "panel.vcf.part", "w") as out, open(d / "haps.tsv.part", "w") as hp:
        hp.write(f"{2 * len(names_a)}\n")
        for line in f:
            if line.startswith("##"):
                continue
            t = line.rstrip("\n").split("\t")
            if line[0] == "#":
                col = {s: i for i, s in enumerate(t)}
                idx = [col[s] for s in names_a + names_b]
                out.write("##fileformat=VCFv4.2\n")
                out.write("\t".join(t[:9] + names_a + names_b) + "\n")
                continue
            if seen[(t[0], t[1])] > 1:
                drop["duplicate"] += 1
                continue
            gts = [t[i].split(":", 1)[0] for i in idx]
            if any(g not in GT for g in gts):
                drop["genotype"] += 1
                continue
            haps = "".join(GT[g] for g in gts)
            ones = haps.count("1")
            if ones == 0 or ones == len(haps):
                drop["monomorphic"] += 1
                continue
            kept += 1
            out.write("\t".join(t[:8] + ["GT"] + gts) + "\n")
            hp.write(f"{t[1]}\t{haps}\n")
    (d / "panel.vcf.part").rename(d / "panel.vcf")
    (d / "haps.tsv.part").rename(d / "haps.tsv")
    (d / "A.txt").write_text("\n".join(names_a) + "\n")
    (d / "B.txt").write_text("\n".join(names_b) + "\n")
    (d / "clean.txt").write_text(f"kept {kept}\n" + "".join(f"{k} {v}\n" for k, v in drop.items()))
    say(f"{name}: kept {kept}, dropped {drop}")


def run(cmd: list, log: Path) -> None:
    say("  " + " ".join(map(str, cmd)))
    with open(log, "w") as f:
        subprocess.run([str(c) for c in cmd], check=True, stdout=f, stderr=subprocess.STDOUT)


def run_set(name: str) -> None:
    clean(name)
    d = W / name
    houki = [HOUKI, "--rsb", d / "panel.vcf", "--pop", d / "A.txt", "--ref-pop", d / "B.txt",
             "--layout", "plain", "--no-norm"]
    for case, (hargs, rargs) in list(CASES.items()) + [("cap", ([], None))]:
        out = d / f"houki.{case}"
        if not Path(f"{out}.rsb.out").exists():
            run(houki + hargs + ["--threads", "8", "--out", out], d / f"houki.{case}.err")
        dropped = [ln for ln in open(f"{out}.log") if "dropped" in ln and ln.split()[-2] != "0"]
        assert not dropped, f"{name} {case}: houki dropped rows of the cleaned panel: {dropped}"
        if rargs is None:
            continue
        r = d / f"rehh.{case}.tsv"
        if not r.exists():
            run(["Rscript", REPO / "bench/rsb_rehh.R", d / "haps.tsv", f"{r}.part", RTHREADS, *rargs],
                d / f"rehh.{case}.err")
            Path(f"{r}.part").rename(r)


def read_houki(p: Path) -> dict[int, tuple[float, float, float]]:
    out = {}
    with open(p) as f:
        next(f)
        for line in f:
            t = line.split("\t")
            out[int(t[2])] = (float(t[5]) * 1e6, float(t[6]) * 1e6, float(t[7]))
    return out


def read_rehh(p: Path) -> dict[int, tuple[float, float]]:
    out = {}
    with open(p) as f:
        next(f)
        for line in f:
            pos, a, b = line.split()
            if a == "NA" or b == "NA":
                continue
            a, b = float(a), float(b)
            if a > 0 and b > 0 and math.isfinite(a) and math.isfinite(b):
                out[int(pos)] = (a, b)
    return out


def report_set(name: str) -> list[str]:
    d = W / name
    lines = [f"## {name}", (d / "clean.txt").read_text().replace("\n", "; ").rstrip("; ")]
    for case in CASES:
        h, r = read_houki(d / f"houki.{case}.rsb.out"), read_rehh(d / f"rehh.{case}.tsv")
        both = sorted(set(h) & set(r))
        # houki prints INES in Mb to six decimals: 0.5 bp.
        dines = [max(abs(h[p][i] - r[p][i]) for i in (0, 1)) for p in both]
        rel = [max(abs(h[p][i] - r[p][i]) / r[p][i] for i in (0, 1)) for p in both]
        drsb = [abs(h[p][2] - math.log(r[p][0] / r[p][1])) for p in both]
        lines.append(
            f"{case}: houki {len(h)}, rehh {len(r)}, both {len(both)}, houki only {len(set(h) - set(r))}, "
            f"rehh only {len(set(r) - set(h))}; INES beyond printing (> 0.5 bp + 1e-9 rel) "
            f"{sum(x > 0.5 + 1e-9 * max(r[p]) for x, p in zip(dines, both))}, max |d| {max(dines):.3g} bp, "
            f"max rel {max(rel):.2e}; max |dRsb| {max(drsb):.2e}")
        only = sorted(set(h) ^ set(r))[:8]
        if only:
            lines.append(f"  first loci in one only: {only}")
    g, c = read_houki(d / "houki.gaps.rsb.out"), read_houki(d / "houki.cap.rsb.out")
    common = set(g) & set(c)
    moved = [p for p in common if abs(g[p][2] - c[p][2]) > 1e-6]
    lines.append(
        f"1 Mb reach against none (houki, gap defaults): {len(g)} loci unbounded, {len(c)} capped; "
        f"capped only {len(set(c) - set(g))}, unbounded only {len(set(g) - set(c))}; "
        f"rsb changed on {len(moved)} of {len(common)}"
        + (f", max |d| {max(abs(g[p][2] - c[p][2]) for p in moved):.3g}" if moved else ""))
    return lines


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "report"])
    ap.add_argument("--only", default=",".join(SETS))
    a = ap.parse_args()
    names = a.only.split(",")
    if a.cmd == "run":
        for n in names:
            say(f"== {n}")
            run_set(n)
        say("rsb_rehh: done")
    else:
        text = "\n".join(line for n in names if (W / n / "rehh.off.tsv").exists() for line in report_set(n) + [""])
        (W / "report.txt").write_text(text)
        print(text)


if __name__ == "__main__":
    main()
