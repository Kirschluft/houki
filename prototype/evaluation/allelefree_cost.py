"""What each surviving score costs inside a PBWT walk: the reach it needs and
the split events and sites inside that reach (research.md 3.48, Table 14).

    python -I prototype/evaluation/allelefree.py cost [REPS]

Per core and side, from the divergence array of the same panels the power sets
use (neutral, deCODE segments, replicate numbers 80,000 upwards, so no
replicate of the power sets is touched):

  reach   the distance the outward walk must cover for the score to be exact
          (uncut: until every family is a singleton or --max-extend;
           cutoff 0.05: until EHH < 0.05; clock k: until k families remain;
           IBD t: t)
  splits  family-split events inside that reach, #{X_i <= reach}
  sites   panel loci inside that reach

The scan's own work per site is one PBWT update over M haplotypes plus, per
active core, the splits of that site, so splits is the per-core work measure
and sites the number of times a core is visited.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import allelefree as af  # noqa: E402
from evaluation import pbwt_hier as hier  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

BASE = 80_000
HALF = 250_000


def one(sc, rep):
    ts = S.simulate(sc, rep)
    pos, G = af.panel(ts)
    m = G.shape[1]
    site = af.SITE + sc.flank
    near = np.abs(pos - site) <= HALF + af.REACH
    pos, G = pos[near], G[near]
    cores = np.flatnonzero(np.abs(pos - site) <= HALF)
    cores = cores[(cores > 0) & (cores < len(pos) - 1)]
    rows = []
    for p, g, c in ((pos, G, cores), (-pos[::-1], G[::-1], len(pos) - 1 - cores)):
        o = np.argsort(c)
        X = af.side_X(p, g, c[o])
        cm = m * (m - 1) / 2.0
        Xs, loss, _, _ = hier.merges(X)
        E = np.cumsum(loss, 1) / cm
        j0 = np.argmax(E >= af.CUT, axis=1)
        r05 = Xs[np.arange(len(Xs)), j0]
        asc = Xs[:, ::-1]
        reach = {"uncut": np.minimum(X.max(1), af.REACH), "cut05": r05}
        for k in (12, 20, 32, 37, 50, 125, 150, 500):
            reach[f"k{k}"] = asc[:, k - 2] if m > k else np.full(len(X), np.nan)
        for t in af.IBD_T:
            reach[f"ibd{t // 1000}"] = np.full(len(X), float(t))
        pp = np.abs(p[c[o]])
        for name, R in reach.items():
            splits = (X <= R[:, None]).sum(1)
            sites = np.array([np.searchsorted(np.abs(p), pp[i] + R[i], "right")
                              - np.searchsorted(np.abs(p), pp[i], "left") if np.isfinite(R[i]) else 0
                              for i in range(len(R))])
            rows.append((name, m, np.nanmedian(R), np.nanmedian(splits), np.nanmedian(np.abs(sites))))
    return rows


def main(reps=20):
    for n in (100, 300, 1000):
        sc = af.neutral(n, "d")
        acc = {}
        for r in range(BASE, BASE + reps):
            for name, m, R, sp, si in one(sc, r):
                acc.setdefault(name, []).append((R, sp, si))
        print(f"\n== {n} haplotypes, deCODE segments, {reps} neutral replicates, "
              f"median per core and side")
        print("quantity".ljust(12), "reach kb".rjust(9), "splits".rjust(8), "sites".rjust(8))
        for name, v in acc.items():
            a = np.array(v)
            print(name.ljust(12), f"{np.median(a[:, 0]) / 1000:9.1f}",
                  f"{np.median(a[:, 1]):8.1f}", f"{np.median(a[:, 2]):8.1f}")


