#!/usr/bin/env python3
"""Self-test of the haplotype-merging screen (prototype/evaluation/merge.py). Runs in
`make test-s0`, a few seconds.

    python3 -I prototype/evaluation/test_merge.py [BINARY]
"""

import pathlib
import sys
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

import numpy as np  # noqa: E402

from evaluation import merge as M  # noqa: E402


def by_definition(sizes, n, K, pairs):
    """H1K (pairs False) or EHH1K (True) from family sizes, as written."""
    t = sorted(sizes, reverse=True)
    if pairs:
        own = sum(c * (c - 1) for c in t)
        den = n * (n - 1)
    else:
        own = sum(c * c for c in t)
        den = n * n
    cross = sum(2 * t[i] * t[j] for i in range(min(K, len(t))) for j in range(i + 1, min(K, len(t))))
    return (own + cross) / den


def panel(seed, n_sites, m):
    """A panel with long shared haplotypes: a few founders, sparse changes."""
    rng = np.random.default_rng(seed)
    founders = rng.integers(0, 2, (n_sites, 6), dtype=np.uint8)
    G = founders[:, rng.integers(0, 6, m)]
    G ^= (rng.random((n_sites, m)) < 0.01).astype(np.uint8)
    return G


def windows():
    G = panel(1, M.WINDOW + 3 * M.STEP, 60)
    pos = 1 + 100 * np.arange(len(G), dtype=np.int64)
    w = M.replicate_windows(pos, G, int(pos[len(G) // 2]))
    assert len(w["start"]) == 4
    for i in range(4):
        rows = G[i * M.STEP:i * M.STEP + M.WINDOW]
        sizes = Counter(map(bytes, rows.T)).values()
        for j, K in enumerate(M.KS):
            assert abs(w["h1k"][i, j] - by_definition(sizes, 60, K, False)) < 1e-12
    assert np.all(np.diff(w["h1k"], axis=1) >= 0)  # merging more never lowers it


def integrals():
    """iHH1K of every core against a walk that hashes allele tuples."""
    m = 40
    G = panel(2, 300, m)
    rng = np.random.default_rng(3)
    pos = 1 + np.cumsum(rng.integers(1, 60_000, len(G))).astype(np.int64)
    pos[104:] += 300_000  # one gap over max-gap, three loci from the site
    site = int(pos[100])
    col = M.replicate_cores(pos, G, site)
    cores = np.nonzero(np.abs(pos - site) <= M.HALF)[0]
    assert len(cores) == len(col["pos"]) > 5
    seen_drop = False
    for i, c in enumerate(cores):
        total, drop = np.zeros(len(M.KS)), False
        for step in (1, -1):
            fam = Counter(map(bytes, G[c:c + 1].T))
            plain = by_definition(fam.values(), m, 1, True)
            prev = np.array([by_definition(fam.values(), m, K, True) for K in M.KS])
            s, last = c + step, c
            while 0 <= s < len(G) and plain > M.CUTOFF:
                gap = abs(int(pos[s]) - int(pos[last]))
                if gap > M.MAX_GAP:
                    drop = True
                    break
                lo, hi = min(c, s), max(c, s)
                fam = Counter(map(bytes, G[lo:hi + 1].T))
                cur = np.array([by_definition(fam.values(), m, K, True) for K in M.KS])
                total += 0.5 * (prev + cur) * min(gap, M.GAP_SCALE) / 1e6
                prev, plain, last = cur, by_definition(fam.values(), m, 1, True), s
                if abs(int(pos[s]) - int(pos[c])) >= M.MAX_EXTEND:
                    break
                s += step
        seen_drop |= drop
        if drop:
            assert np.all(np.isnan(col["ihh1k"][i]))
        else:
            assert np.allclose(col["ihh1k"][i], total, rtol=0, atol=1e-12), (c, col["ihh1k"][i], total)
    assert seen_drop
    assert np.all(np.diff(col["ihh1k"][~np.isnan(col["ihh1k"][:, 0])], axis=1) >= 0)


def against_houki(binary):
    # The msprime set only: the SLiM set reads cached forward runs from
    # bench/results/, which a fresh clone does not have.
    for name, null, sweeps in M.sets(100):
        if name != "const":
            continue
        r = M.check(binary, sweeps[-1][1], 0)
        assert r["cores"] == r["houki_cores"] > 100 and r["windows"] > 5, r
        for k in ("ihh12_left", "ihh12_right", "ihh12", "h1", "h12", "h123"):
            assert r[k] <= 5.01e-7, (k, r)


if __name__ == "__main__":
    windows()
    integrals()
    n = 2
    if len(sys.argv) > 1:
        against_houki(sys.argv[1])
        n = 3
    print(f"OK: {n} merge tests passed")
