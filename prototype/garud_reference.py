#!/usr/bin/env python3
"""Compare houki --h12 with scikit-allel's moving_garud_h on the same sites.

    .venv/bin/python prototype/garud_reference.py VCF HOUKI_H12_OUT \
        [--maf 0.05] [--pop FILE] [--size 400] [--step 50]
    .venv/bin/python prototype/garud_reference.py VCF --write FILE ...

With --write, scikit-allel's windows go to FILE (houki's columns, values to
17 significant digits) instead: tests/fixtures/tiny.allel.h12.tsv is made so.

The site set is houki's: rows at a repeated position dropped (all of them),
then sites with minor allele frequency below --maf (over the samples kept).
Genotypes must be phased and biallelic (0|1); the reference stops at any
other. Windows per chromosome, as scikit-allel's index_windows: [s, s+size)
every step from the first site, the partial last one dropped. Exit 1 if any
value differs by more than printing (5e-7) or a window is missing.
"""

import argparse
import gzip
import sys

import allel
import numpy as np


def read(path, pop):
    opener = gzip.open if path.endswith(".gz") else open
    chroms = {}
    order = []
    cols = None
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                names = fields[9:]
                keep = set(pop) if pop else set(names)
                cols = [9 + i for i, n in enumerate(names) if n in keep]
                continue
            chrom, pos = fields[0], int(fields[1])
            hap = []
            for c in cols:
                gt = fields[c].split(":")[0]
                a, sep, b = gt.partition("|")
                if sep != "|" or a not in "01" or b not in "01":
                    sys.exit(f"{chrom}:{pos}: genotype {gt!r} is not phased 0/1")
                hap += [int(a), int(b)]
            if chrom not in chroms:
                chroms[chrom] = ([], [])
                order.append(chrom)
            chroms[chrom][0].append(pos)
            chroms[chrom][1].append(hap)
    return order, chroms


def sites(pos, haps, maf):
    pos = np.array(pos)
    h = np.array(haps, dtype=np.int8)
    values, counts = np.unique(pos, return_counts=True)
    dup = set(values[counts > 1])
    keep = np.array([p not in dup for p in pos], dtype=bool)
    pos, h = pos[keep], h[keep]
    ones = h.sum(axis=1)
    minor = np.minimum(ones, h.shape[1] - ones)
    keep = minor / h.shape[1] >= maf
    return pos[keep], h[keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf")
    ap.add_argument("houki", nargs="?")
    ap.add_argument("--write")
    ap.add_argument("--maf", type=float, default=0.05)
    ap.add_argument("--pop")
    ap.add_argument("--size", type=int, default=400)
    ap.add_argument("--step", type=int, default=50)
    a = ap.parse_args()
    pop = None
    if a.pop:
        with open(a.pop) as f:
            pop = [l.split()[0] for l in f if l.strip() and not l.startswith("#")]
    order, chroms = read(a.vcf, pop)

    expect = []
    for chrom in order:
        pos, h = sites(*chroms[chrom], a.maf)
        if len(pos) < a.size:
            continue
        hh = allel.HaplotypeArray(h)
        h1, h12, h123, h2_h1 = allel.moving_garud_h(hh, size=a.size, step=a.step)
        for k in range(len(h1)):
            s = k * a.step
            w = h[s : s + a.size]
            distinct = len(np.unique(w.T, axis=0))
            expect.append(
                (chrom, pos[s], pos[s + a.size - 1], distinct, h1[k], h12[k], h123[k], h2_h1[k])
            )

    if a.write:
        with open(a.write, "w") as f:
            f.write("chr\tstart\tend\thaplotypes\th1\th12\th123\th2_h1\n")
            for e in expect:
                f.write("\t".join([str(x) for x in e[:4]] + [f"{x:.17g}" for x in e[4:]]) + "\n")
        print(f"{len(expect)} windows written to {a.write}")
        return
    opener = gzip.open if a.houki.endswith(".gz") else open
    with opener(a.houki, "rt") as f:
        header = f.readline().split()
        got = [l.split("\t") for l in f]
    assert header == ["chr", "start", "end", "haplotypes", "h1", "h12", "h123", "h2_h1"], header

    bad = 0
    worst = 0.0
    if len(got) != len(expect):
        print(f"windows: houki {len(got)}, scikit-allel {len(expect)}")
        bad += 1
    for g, e in zip(got, expect):
        key = (g[0], int(g[1]), int(g[2]), int(g[3]))
        if key != tuple(e[:4]):
            bad += 1
            if bad <= 5:
                print(f"window differs: houki {key}, scikit-allel {e[:4]}")
            continue
        d = max(abs(float(x) - y) for x, y in zip(g[4:], e[4:]))
        worst = max(worst, d)
        if d > 5e-7 + 1e-12:
            bad += 1
            if bad <= 5:
                print(f"{key}: houki {g[4:]} scikit-allel {e[4:]}")
    print(
        f"{len(expect)} windows of {a.size} sites every {a.step} on {len(order)} chromosome(s); "
        f"largest difference {worst:.2e}; {bad} mismatch(es)"
    )
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
