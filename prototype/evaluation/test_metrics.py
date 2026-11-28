#!/usr/bin/env python3
"""Self-test of the metrics (prototype/evaluation/metrics.py). Runs in `make check`.

The normalisation is checked against `houki norm` on 20 neutral replicates:
same loci kept, same z to the six printed decimals.

    python3 -I prototype/evaluation/test_metrics.py [BINARY]
"""

import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

import numpy as np  # noqa: E402

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

REPS = 20


def normalisation_matches_houki_norm(binary):
    sc = S.by_name("const-human-n100-neutral")
    vcfs = [R.vcf_bytes(S.simulate(sc, r)) for r in range(REPS)]
    for st, norm_flag, suffix in (
        ("ihs", "--ihs", "100bins.norm"),
        ("nsl", "--nsl", "100bins.norm"),
        ("uihs", "--ihs", "100bins.norm"),
        ("unsl", "--nsl", "100bins.norm"),
        ("ihh12", "--ihh12", "norm"),
    ):
        flags, col = R.STATS[st]
        with tempfile.TemporaryDirectory() as d:
            files, parsed = [], []
            for i, vcf in enumerate(vcfs):
                text, _ = R.houki(binary, flags, vcf)
                f = pathlib.Path(d) / f"r{i}.out"
                f.write_text(text)
                files.append(str(f))
                parsed.append(R.parse(text, ["pos", "freq", col]))
            subprocess.run(
                [binary, "norm", norm_flag, "--files", *files],
                check=True, capture_output=True,
            )
            want = [
                np.genfromtxt(f"{f}.{suffix}", names=True, delimiter="\t", ndmin=1)
                for f in files
            ]
        # The runner keeps the derived count; freq = dac / n is the printed freq.
        fr = [np.rint(p["freq"] * sc.n_hap) / sc.n_hap for p in parsed]
        assert all(np.array_equal(a, p["freq"]) for a, p in zip(fr, parsed)), st
        bins = M.Bins(np.concatenate(fr), np.concatenate([p[col] for p in parsed]),
                      st in M.FREQ_BINNED)
        kept = 0
        for p, f, w in zip(parsed, fr, want):
            z = bins.normalise(f, p[col])
            keep = ~np.isnan(z)
            assert np.array_equal(p["pos"][keep], w["pos"]), (st, "loci kept differ")
            np.testing.assert_allclose(z[keep], w[f"norm_{col}"], rtol=0, atol=5.1e-7, err_msg=st)
            kept += keep.sum()
        assert kept > 1000, (st, kept)


def small_bins_are_dropped():
    # 25 loci at freq 0.305 (bin 30), 19 at 0.415 (bin 41): the second bin is
    # below MIN_PER_BIN = 20, so its loci get no z, as houki norm leaves them out.
    f = np.r_[np.full(25, 0.305), np.full(19, 0.415)]
    x = np.arange(len(f), dtype=float)
    b = M.Bins(f, x, by_freq=True)
    assert b.n[30] == 25 and b.n[41] == 19
    z = b.normalise(f, x)
    assert not np.isnan(z[:25]).any() and np.isnan(z[25:]).all()
    # A frequency of 1 is in no bin.
    assert np.isnan(b.normalise(np.array([1.0]), np.array([0.0])))[0]


def scores_on_a_known_replicate():
    site = S.SITE_VCF
    pos = np.array([100_000, site - 300_000, site - 40_000, site + 10_000, site + 200_000, 1_900_000])
    a = np.array([0.5, 3.0, 2.5, np.nan, 1.0, 4.0])
    d = {"pos": pos, "offsets": np.array([0, len(pos), len(pos)])}
    rs = M.replicate_scores("ihs", d, a)
    assert rs["max@50kb"][0] == 2.5
    assert rs["frac2@50kb"][0] == 1.0  # the NaN locus is dropped, as houki norm drops it
    assert rs["max@250kb"][0] == 2.5 and rs["frac2@250kb"][0] == 0.5
    assert rs["max@500kb"][0] == 3.0 and np.isclose(rs["top10@500kb"][0], (3 + 2.5 + 1) / 3)
    assert rs["dist"][0] == abs(1_900_000 - site)  # top locus anywhere in the region
    # The empty second replicate scores 0, with no localisation.
    assert rs["max@500kb"][1] == 0 and np.isnan(rs["dist"][1])
    w = rs["win"][0]
    assert w[1] == 0.5 and w[19] == 4.0 and np.isnan(w[0])


def wilson_and_auc():
    lo, hi = M.wilson(50, 100)
    assert abs(lo - 0.4038) < 1e-3 and abs(hi - 0.5962) < 1e-3
    assert M.wilson(0, 200)[0] == 0.0
    assert M.auc(np.array([3.0, 4.0]), np.array([1.0, 2.0])) == 1.0
    assert M.auc(np.array([1.0, 1.0]), np.array([1.0, 1.0])) == 0.5


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    normalisation_matches_houki_norm(binary)
    small_bins_are_dropped()
    scores_on_a_known_replicate()
    wilson_and_auc()
    print("OK: 4 metrics tests passed")


if __name__ == "__main__":
    main()
