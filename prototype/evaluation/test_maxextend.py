#!/usr/bin/env python3
"""Self-test of prototype/evaluation/maxextend.py: the class ratio of bounded
shared lengths (the pair walk and its vectorised form) against a brute force
that compares two haplotypes site by site, the loader of stored chunks, and
the bootstrap tables on a tiny stored set. Runs in `make test-eval`, in a few
seconds.

    python3 -I prototype/evaluation/test_maxextend.py
"""

import math
import pathlib
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import maxextend as X  # noqa: E402


def brute_side(pos, G, c, i, j, step):
    """Shared length of haplotypes i and j on one side of core c: half the sum
    of the distance to the last site where they agree and to the first where
    they differ (the end of the panel, if they never differ)."""
    k = c + step
    prev = pos[c]
    while 0 <= k < len(pos):
        if G[k, i] != G[k, j]:
            return 0.5 * (abs(prev - pos[c]) + abs(pos[k] - pos[c]))
        prev = pos[k]
        k += step
    return float(abs((pos[0] if step < 0 else pos[-1]) - pos[c]))


def brute_scores(pos, G, c):
    m = G.shape[1]
    sides = {}
    for i in range(m):
        for j in range(i + 1, m):
            sides[i, j] = (brute_side(pos, G, c, i, j, -1), brute_side(pos, G, c, i, j, 1))
    out = {}
    for name, f in (("tr50k", lambda a, b: min(a + b, 50_000.0)),
                    ("tr100k", lambda a, b: min(a + b, 100_000.0)),
                    ("side50k", lambda a, b: min(a, 50_000.0) + min(b, 50_000.0))):
        md = [f(*v) for (i, j), v in sides.items() if G[c, i] == 1 and G[c, j] == 1]
        ma = [f(*v) for (i, j), v in sides.items() if G[c, i] == 0 and G[c, j] == 0]
        out[name] = math.log(np.mean(md) / np.mean(ma))
    return out


def panel():
    rng = np.random.default_rng(3)
    m, nsite = 14, 90
    G = (rng.random((nsite, m)) < rng.uniform(0.15, 0.6, (nsite, 1))).astype(np.uint8)
    G[:, 2:7] = G[:, 2:3]                       # a clade, so that some pairs are long
    pos = np.sort(rng.choice(160_000, nsite, replace=False)).astype(np.int64) + 1
    return pos, G


def walk_and_vector_equal_the_brute_force():
    pos, G = panel()
    cores = np.array([c for c in range(10, 80) if 3 <= G[c].sum() <= 11])[:12]
    vec = X.proto(pos, G, cores)
    for k, c in enumerate(cores):
        want = brute_scores(pos, G, int(c))
        L, _, _ = X.pair_lengths(pos, G, int(c))
        walk = X.core_scores(L, G[c])
        for s in ("tr50k", "tr100k"):
            assert abs(walk[s] - want[s]) < 1e-5, (c, s, walk[s], want[s])
        for s in want:
            assert abs(vec[s][k] - want[s]) < 1e-9, (c, s, vec[s][k], want[s])


def chunks_load_and_tables_run_on_a_tiny_set():
    """Two chunks of fake replicates in the files' layout: the loader joins
    them, and a bound on the region keeps the loci inside it."""
    rng = np.random.default_rng(1)
    with tempfile.TemporaryDirectory() as t:
        root = pathlib.Path(t)
        for part, (first, last) in enumerate(((0, 3), (3, 5))):
            reps = last - first
            lens = rng.integers(4, 9, reps)
            off = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
            tot = int(off[-1])
            arrays = {}
            pos = np.concatenate([X.SITE + rng.integers(-30_000, 30_000, n) for n in lens]).astype(np.int64)
            dac = rng.integers(5, 50, tot).astype(np.int64)
            for g in ("ihs", "pairs"):
                arrays[f"{g}.offsets"] = off
                arrays[f"{g}.pos"], arrays[f"{g}.dac"] = pos, dac
            arrays["ihs.score"] = rng.normal(size=tot)
            arrays["pairs.tr50k"] = rng.normal(size=tot)
            (root / "raw" / "neutral").mkdir(parents=True, exist_ok=True)
            np.savez(root / "raw" / "neutral" / X.chunk_name(first, last), **arrays)
        d = X.load(root, "neutral")
        assert sorted(d) == ["ihs", "pairs"], sorted(d)
        assert len(d["ihs"]["offsets"]) == 6 and d["ihs"]["offsets"][-1] == len(d["ihs"]["pos"])
        got = X.get(d, "tr50k", 25_000, ("tr50k",))
        keep = np.abs(d["pairs"]["pos"] - X.SITE) <= 25_000
        assert len(got["x"]) == keep.sum() and got["offsets"][-1] == keep.sum()
        assert np.array_equal(got["x"], d["pairs"]["tr50k"][keep])
        try:
            X.load(root, "old")
        except FileNotFoundError:
            pass
        else:
            raise AssertionError("a missing scenario is an error")


def main():
    walk_and_vector_equal_the_brute_force()
    chunks_load_and_tables_run_on_a_tiny_set()
    print("OK: 2 tests of maxextend.py passed")


if __name__ == "__main__":
    main()
