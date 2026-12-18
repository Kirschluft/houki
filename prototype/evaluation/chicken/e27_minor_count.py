#!/usr/bin/env python3
"""docs/research.md, Section 3.35, Table 69: the 99.99% quantile of
neutral |z| by the minor allele's count, iHS against unphased iHS and nSL
(the village_slim null of the 2Ns 1,000 regions, r/mu 11), each
normalised over its own loci as the evaluation does.

    python -m prototype.evaluation.chicken.e27_minor_count ROOT

ROOT is the village_slim grid's root (bench/results/e27/village_slim).
Run from the repository root with nix develop."""
import pathlib
import sys

import numpy as np

from . import e27 as E

root = pathlib.Path(sys.argv[1])
CLASSES = ((5, 9), (10, 14), (15, 19), (20, 29), (30, 49), (50, 10**9))
for n in (100, 200):
    c = E.chicken(11, 1_000, n, q=E.SLIM_Q, t_intro=5_000).null()
    d = E.load(root, c)
    for st in ("ihs", "uihs", "nsl", "unsl"):
        z = np.abs(E.signal(st, d[st], d[st], n))
        mac = np.minimum(d[st]["dac"], n - d[st]["dac"])
        out = []
        for lo, hi in CLASSES:
            sel = (mac >= lo) & (mac <= hi) & ~np.isnan(z)
            out.append(f"{np.quantile(z[sel], 0.9999):.1f} ({sel.sum() / 1e3:.0f}k)" if sel.sum() > 1000 else "-")
        print(f"| {st} | {n} | " + " | ".join(out) + " |")
