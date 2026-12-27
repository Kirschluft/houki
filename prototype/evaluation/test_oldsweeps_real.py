#!/usr/bin/env python3
"""Self-test of prototype/evaluation/oldsweeps_real.py on small hand-made
inputs, with no real data and no houki run: the pair-sharing score against a
brute force over pairs, a window's diversity per base pair and per callable
base pair, the rank of a window as a top share with ties, the tenth with the
fewest loci and the join of top windows into regions. Runs in `make test-eval`.

    python3 -I prototype/evaluation/test_oldsweeps_real.py
"""

import pathlib
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import oldsweeps_real as ev  # noqa: E402


def brute(pos, G, c, t):
    """Mean over the two sides of the share of pairs identical at every locus
    within t bp of locus c."""
    i, j = np.triu_indices(G.shape[1], 1)
    out = []
    for side in ((pos < pos[c]) & (pos[c] - pos <= t), (pos > pos[c]) & (pos - pos[c] <= t)):
        out.append((G[side][:, i] == G[side][:, j]).all(0).mean())
    return np.mean(out)


def pair_sharing_equals_the_brute_force():
    rng = np.random.default_rng(5)
    for trial in range(3):
        nsite, m = 120, 16
        G = (rng.random((nsite, m)) < rng.uniform(0.05, 0.5, (nsite, 1))).astype(np.uint8)
        G[:, 3:9] = G[:, 3:4]
        pos = np.sort(rng.choice(100_000, nsite, replace=False)).astype(np.int64) + 1
        for t in (300, 5_000, ev.T):
            s = ev.pair_sharing(pos, G, t)
            for c in range(nsite):
                got = (s["left"][c] + s["right"][c]) / 2
                assert abs(got - brute(pos, G, c, t)) < 1e-12, (trial, t, c, got)
            assert (s["ok"] == ((pos - pos[0] > t) & (pos[-1] - pos > t))).all()
        cores = np.flatnonzero(s["ok"])
        h = ev.pair_sharing(pos, G)
        want = ev.O.ibd_scores(pos, G, cores)
        assert len(cores) and np.abs(want - (h["left"] + h["right"])[cores] / 2).max() < 1e-12


def loci_are_single_rows_of_common_alleles():
    pos = np.array([10, 20, 20, 30, 40, 50])
    count = np.array([50, 50, 50, 4, 5, 98])      # of 100: 0.04 is rare, 0.05 is not
    assert ev.locus_mask(pos, count, 100).tolist() == [True, False, False, False, True, False]
    assert ev.locus_mask(pos, count, 98).tolist() == [True, False, False, False, True, False]


def a_windows_diversity_per_bp_and_per_callable_bp():
    """One chromosome of 200 kb in 100 kb tiles. The first tile has rows at
    1,000 (49 of 98 copies), 1,500 (1 copy) and 90,001 (fixed), with no row
    between 1,500 and 90,001 (88,500 rowless bases) and 9,999 after the last
    (under the bound)."""
    pos = np.array([1000, 1500, 90_001, 100_001, 101_000, 195_000])
    dac = [49, 1, 98, 10, 10, 10]
    G = np.array([[1] * c + [0] * (98 - c) for c in dac], np.uint8)
    an = np.array([98, 80, 98, 98, 98, 98])        # the row at 1,500 is called in 82%
    s, e = ev.rowless(pos, 200_000)
    assert list(zip(s.tolist(), e.tolist())) == [(1501, 90_001), (101_001, 195_000)]
    ov, mx = ev.rowless_overlap(s, e, np.array([1, 100_001]), 100_000)
    assert ov.tolist() == [88_500, 93_999] and mx.tolist() == [88_500, 93_999]
    with tempfile.TemporaryDirectory() as tmp:
        root = pathlib.Path(tmp)
        (root / "panel").mkdir()
        np.savez(root / "panel/1.npz", pos=pos, G=np.packbits(G, axis=1), length=200_000)
        np.savez(root / "panel/1.filt.npz", pos=pos, an=an, ac=np.array(dac))
        np.savez(root / "panel/1.ibd.npz", pos=pos[[0]], ibd=np.array([0.5]))
        out = ev.windows_one((root, "1", {}))[0]["tile100"]
    het = lambda c: 2 * c * (98 - c) / (98 * 97)  # noqa: E731
    pi = (het(49) + het(1)) / 100_000
    assert abs(out["pi"][0] - pi) < 1e-18, out["pi"][0]
    assert out["rows"].tolist() == [3, 3] and out["seg"].tolist() == [2, 3]
    assert out["callA"].tolist() == [11_500, 6_001]
    # 1 kb cells with a well-called row: those of 1,000 and 90,001, not of 1,500;
    # 100,001 and 101,000 share one
    assert out["callB"].tolist() == [2000, 2000], out["callB"]
    a = ev.per_callable(out["pi"], 100_000, out["callA"])
    assert abs(a[0] - (het(49) + het(1)) / 11_500) < 1e-15, a
    assert np.isnan(ev.per_callable([0.001], 100_000, [0])[0])


def a_rank_is_a_top_share_with_ties():
    x = np.zeros(200)
    x[[7, 150]] = 9.0
    x[[3, 40, 90]] = 5.0
    x[199] = -np.inf
    r, ties, top = ev.ranking(x)
    assert r[[7, 150, 3, 90, 0]].tolist() == [1, 1, 3, 3, 6]
    assert ties[[7, 3, 0, 199]].tolist() == [2, 3, 194, 1]
    assert r[3] / len(x) == 0.015 and r[199] == 200
    assert np.flatnonzero(top).tolist() == [7, 150]        # ceil(200 / 100)
    assert np.flatnonzero(ev.ranking(np.ones(150))[2]).tolist() == [0, 1]


def the_tenth_with_the_fewest_loci():
    loci = np.full(30, 100)
    loci[[4, 9]] = 3
    loci[[1, 12, 20]] = 10
    assert np.flatnonzero(ev.fewest_tenth(loci)).tolist() == [1, 4, 9]   # ties in order
    g = ev.count_groups(loci)
    assert np.flatnonzero(g == 0).tolist() == [1, 4, 9] and np.bincount(g).tolist() == [3] * 10


def top_windows_that_overlap_or_touch_are_one_region():
    d = pd.DataFrame({"chr": ["1", "1", "1", "1", "1", "2"],
                      "start": [1, 10_001, 110_001, 210_002, 500_001, 510_001]})
    d["end"] = d["start"] + 99_999
    # windows 0 and 1 overlap, 2 touches 1, 3 is 1 bp apart, 5 is on another chromosome
    assert ev.regions(d, np.array([True] * 6)) == 4
    assert ev.regions(d, np.array([True, False, True, False, False, False])) == 2
    assert ev.regions(d, np.array([True, True, True, False, False, False])) == 1


def main():
    tests = (pair_sharing_equals_the_brute_force, loci_are_single_rows_of_common_alleles,
             a_windows_diversity_per_bp_and_per_callable_bp, a_rank_is_a_top_share_with_ties,
             the_tenth_with_the_fewest_loci, top_windows_that_overlap_or_touch_are_one_region)
    for t in tests:
        t()
    print(f"OK: {len(tests)} tests of oldsweeps_real.py passed")


if __name__ == "__main__":
    main()
