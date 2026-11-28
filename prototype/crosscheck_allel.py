"""Cross-check houki against scikit-allel's iHS.

selscan concordance proves houki reproduces selscan. It cannot prove the
definition is right, because a bug in selscan would be reproduced faithfully.
scikit-allel is a pure-numpy implementation on a wholly separate code path, so
agreement here is evidence about the statistic rather than about one program.

Exact agreement is not expected: scikit-allel integrates in base pairs unless a
map is supplied, applies gap scaling, and handles edges differently. Rank
correlation is the meaningful quantity.

Usage: .venv/bin/python prototype/crosscheck_allel.py <vcf> <houki.out>
"""

from __future__ import annotations

import sys

import allel
import numpy as np


def main() -> int:
    vcf_path, hap_path = sys.argv[1], sys.argv[2]

    cb = allel.read_vcf(vcf_path, fields=["variants/POS", "calldata/GT"])
    gt = allel.GenotypeArray(cb["calldata/GT"])
    h = gt.to_haplotypes()
    pos = cb["variants/POS"]
    print(f"loaded {h.shape[0]} variants x {h.shape[1]} haplotypes")

    # Match houki's conventions as closely as the API allows: same EHH cutoff
    # and MAF, and a genetic map in cM equal to Mb (the simulated rate is
    # 1e-8/bp = 1 cM/Mb), which is what --pmap gives selscan. allel.ihs returns
    # the unstandardised score and has no standardize argument.
    map_pos = pos / 1e6
    score = allel.ihs(
        h,
        pos,
        map_pos=map_pos,
        min_ehh=0.05,
        min_maf=0.05,
        include_edges=False,
    )

    by_pos = {int(p): float(s) for p, s in zip(pos, score) if np.isfinite(s)}

    ours = {}
    with open(hap_path) as fh:
        head = fh.readline().split()
        ip, ih = head.index("pos"), head.index("ihs")
        for line in fh:
            f = line.split()
            ours[int(f[ip])] = float(f[ih])

    common = sorted(set(by_pos) & set(ours))
    print(f"scikit-allel finite: {len(by_pos)}   houki: {len(ours)}   shared: {len(common)}")
    if len(common) < 100:
        print("too few shared loci to judge")
        return 1

    a = np.array([ours[p] for p in common])
    b = np.array([by_pos[p] for p in common])
    pear = float(np.corrcoef(a, b)[0, 1])
    ra = np.argsort(np.argsort(a))
    rb = np.argsort(np.argsort(b))
    spear = float(np.corrcoef(ra, rb)[0, 1])
    # scikit-allel reports ln, selscan and houki report log10.
    ratio = np.median(b[np.abs(a) > 0.05] / a[np.abs(a) > 0.05])

    print(f"Pearson r  = {pear:.4f}")
    print(f"Spearman r = {spear:.4f}")
    print(f"median ratio allel/houki = {ratio:.4f}  (ln/log10 = {np.log(10):.4f})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
