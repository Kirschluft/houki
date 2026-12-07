"""Censored curves in the top-1% iHS windows (research.md, Section 3.32).

Three iHS runs per dataset, each normalised on its own with the default
100 kb windows:

    houki --ihs VCF --threads 44 --out DIR/A
    houki --ihs VCF --threads 44 --trunc-ok --max-gap 0 --out DIR/B
    houki --ihs VCF --max-extend 0 --out DIR/C

B writes the loci whose curve reaches a chromosome end or crosses a gap
over --max-gap, so B minus A are the loci those rules drop. A locus whose
score differs between A and C was cut short by --max-extend. VCF is the
chicken genome (data/bench/real.vcf.gz) or YRI chromosomes 1-22, the
biallelic SNPs of the unrelated YRI samples at MAF >= 0.05 with duplicate
positions removed (bench/tools.py writes them per chromosome to
data/bench/tools/human_chr*/sites.vcf.gz; bcftools concat joins them).

    python -I prototype/evaluation/censor.py DIR ...
"""

from __future__ import annotations

import bisect
import collections
import glob
import sys

Key = tuple[str, int]


def table(path: str) -> tuple[list[str], list[list[str]]]:
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return head, [line.rstrip("\n").split("\t") for line in f]


def scores(path: str, column: str) -> dict[Key, float]:
    head, rows = table(path)
    c, p, v = head.index("chr"), head.index("pos"), head.index(column)
    return {(r[c], int(r[p])): float(r[v]) for r in rows}


def windows(run: str) -> dict[Key, str]:
    """(chr, start): perc of the run's own 100 kb windows."""
    head, rows = table(glob.glob(f"{run}.ihs.*.norm.100kb.windows")[0])
    c, s, q = head.index("chr"), head.index("start"), head.index("perc")
    return {(r[c], int(r[s])): r[q] for r in rows}


def top(w: dict[Key, str]) -> set[Key]:
    return {k for k, perc in w.items() if perc == "1"}


def touching(wins: set[Key], keys: set[Key], width: int = 100_000) -> int:
    """Windows that hold the core of at least one of `keys`."""
    by: dict[str, list[int]] = collections.defaultdict(list)
    for c, p in keys:
        by[c].append(p)
    for v in by.values():
        v.sort()
    n = 0
    for c, s in wins:
        v = by.get(c, [])
        i = bisect.bisect_left(v, s)
        n += i < len(v) and v[i] < s + width
    return n


def report(d: str) -> None:
    A, B, C = (scores(f"{d}/{x}.ihs.out", "ihs") for x in "ABC")
    zB = scores(glob.glob(f"{d}/B.ihs.*.norm")[0], "norm_ihs")
    wA, wB, wC = (windows(f"{d}/{x}") for x in "ABC")
    tA, tB, tC = top(wA), top(wB), top(wC)
    censored = B.keys() - A.keys()
    capped = {k for k in A.keys() & C.keys() if abs(A[k] - C[k]) > 1e-9}
    extreme = {k for k in censored if abs(zB.get(k, 0.0)) >= 2}
    print(f"## {d}")
    print(f"loci written: A {len(A):,}, B {len(B):,}, C {len(C):,}")
    print(f"censored at an end or gap (B - A): {len(censored):,} "
          f"({len(censored) / len(B):.2%} of B), |z| >= 2: {len(extreme) / len(censored):.1%} "
          f"(all of B: {sum(abs(z) >= 2 for z in zB.values()) / len(zB):.1%})")
    print(f"cut by --max-extend: {len(capped):,} ({len(capped) / len(A):.2%}); "
          f"in C only {len(C.keys() - A.keys()):,}, in A only {len(A.keys() - C.keys()):,}")
    print(f"top-1% windows: A {len(tA)}, B {len(tB)}, C {len(tC)}")
    print(f"  of A's, holding a censored locus {touching(tA, censored)}, "
          f"a capped locus {touching(tA, capped)}")
    print(f"  B against A: {len(tB - tA)} gained, {len(tA - tB)} lost, "
          f"gained holding a censored locus {touching(tB - tA, censored)}")
    print(f"  C against A: {len(tC - tA)} gained, {len(tA - tC)} lost")
    loci = collections.Counter()
    wins: dict[str, set[Key]] = collections.defaultdict(set)
    for c, p in extreme:
        w = (c, (p - 1) // 100_000 * 100_000 + 1)
        perc = wB.get(w, "none")
        loci[perc] += 1
        wins[perc].add(w)
    order = sorted(loci, key=lambda k: int(k) if k != "none" else 999)
    print("  censored loci at |z| >= 2 by the perc of their window in B (loci / windows): "
          + ", ".join(f"{k} {loci[k]:,}/{len(wins[k])}" for k in order))
    print()


if __name__ == "__main__":
    for d in sys.argv[1:]:
        report(d)
