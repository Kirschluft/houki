"""research.md 3.28, Table 48: how evenly one genome-wide scale fits the
chromosomes.

For normalised houki outputs (.norm files), per chromosome the SD of the
normalised scores, then over the chromosomes with at least 1,000 loci their
range and the loci-weighted mean of |SD - 1|, the quantity the report's
--norm-groups hint compares with 0.05 (src/post/norm.rs, SPREAD_HINT).

    python -I prototype/evaluation/spread.py LABEL=GLOB ...

The human baseline: iHS and nSL on the 1000 Genomes YRI samples,
chromosomes 13-22, one run each, then normalised together:

    for c in 13 14 15 16 17 18 19 20 21 22; do
        houki --ihs --nsl data/bench/1kGP/1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \\
            --pop bench/results/compat/in/YRI.txt --no-norm --out yri.chr$c
    done
    houki norm --ihs --files yri.chr*.ihs.out
    houki norm --nsl --files yri.chr*.nsl.out
"""

from __future__ import annotations

import glob
import math
import sys
from collections import defaultdict

MIN_LOCI = 1000


def moments(paths: list[str]) -> dict[str, list[float]]:
    """chrom: [n, sum, sum of squares] of the normalised score."""
    st: dict[str, list[float]] = defaultdict(lambda: [0, 0.0, 0.0])
    for path in paths:
        with open(path) as f:
            head = f.readline().rstrip("\n").split("\t")
            iz = next(i for i, x in enumerate(head) if x.startswith("norm_"))
            for line in f:
                t = line.split("\t", iz + 2)
                z = float(t[iz])
                c = st[t[0]]
                c[0] += 1
                c[1] += z
                c[2] += z * z
    return st


def spread(st: dict[str, list[float]]) -> tuple[int, float, float, float]:
    """(chromosomes counted, lowest SD, highest SD, mean |SD - 1| by loci)."""
    sds = {c: math.sqrt((v[2] - v[1] ** 2 / v[0]) / (v[0] - 1)) for c, v in st.items() if v[0] >= MIN_LOCI}
    loci = sum(st[c][0] for c in sds)
    dev = sum(st[c][0] * abs(sd - 1) for c, sd in sds.items()) / loci
    return len(sds), min(sds.values()), max(sds.values()), dev


def main(argv: list[str]) -> int:
    print("| data | chromosomes | SD range | mean |SD - 1| |")
    print("|---|---|---|---|")
    for arg in argv:
        label, pattern = arg.split("=", 1)
        n, lo, hi, dev = spread(moments(sorted(glob.glob(pattern))))
        print(f"| {label} | {n} | {lo:.2f}-{hi:.2f} | {dev:.3f} |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
