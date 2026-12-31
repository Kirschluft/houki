#!/usr/bin/env python3
"""Self-test of prototype/evaluation/arrays.py: the choice of an array's sites on
cases worked out by hand, the VCF rows against tskit's, one replicate through
houki, and the region scores. Runs in `make test-eval`, in a few seconds.

    python3 -I prototype/evaluation/test_arrays.py target/release/houki
"""

import dataclasses
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import arrays as A  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

HOUKI = sys.argv[1] if len(sys.argv) > 1 else "target/release/houki"


def sites_are_chosen_by_design():
    # Four bins of 250 kb; the site at 130,000 is rare in the discovery panel.
    pos = np.array([10_000, 120_000, 130_000, 240_000, 300_000, 700_000, 990_000])
    maf = np.array([0.40, 0.10, 0.01, 0.30, 0.20, 0.25, 0.50])
    u = np.array([0.5, 0.1, 0.0, 0.9, 0.2, 0.8, 0.3])
    pick = lambda d, n=4: A.choose(pos, maf, 1_000_000, n, d, u).tolist()  # noqa: E731
    assert pick("even") == [1, 4, 5, 6]
    assert pick("common") == [0, 4, 5, 6]
    assert pick("random") == [0, 1, 4, 6]
    assert set(pick("random", 2)) < set(pick("random"))
    assert pick("random", 100) == [0, 1, 3, 4, 5, 6], "no more than there are"


def fitted_settings_never_go_below_the_defaults():
    assert A.fitted(600) == ["--gap-scale", "20000", "--max-gap", "200000", "--max-extend-nsl", "100"]
    assert A.fitted(10) == ["--gap-scale", "500000", "--max-gap", "2000000", "--max-extend-nsl", "10"]


def the_grid_has_a_null_for_every_sweep():
    names = {sc.name for sc in A.grid()}
    assert all(sc.null().name in names for sc in A.grid())
    assert {sc.demography for sc in A.grid()} == {"const", "bottleneck", "xp"}


def region_scores_by_hand():
    at = S.SITE_VCF
    pos = np.array([at, at + 250_000, at + 250_001, at, at])
    z = np.array([3.0, 1.0, 9.0, np.nan, -1.0])
    got = A.region(z, pos, np.array([0, 3, 4, 5, 5]))
    assert got["loci"].tolist() == [2, 0, 1, 0]
    assert got["share"].tolist() == [0.5, 0, 0, 0]
    assert got["mean"].tolist() == [2.0, -np.inf, -1.0, -np.inf]


def a_replicate_equals_the_reference_runner():
    """All sites, through this module's own VCF and joint passes, against
    run.one_stat on tskit's VCF of the same haplotypes."""
    sc = next(s for s in A.grid() if s.demography == "const" and s.n_hap == 100 and s.is_neutral)
    sc = dataclasses.replace(sc, flank=0)
    pos, g, disc, length = A.genotypes(sc, 0)
    assert g.shape[1] == 100 and disc.shape[1] == A.DISCOVERY and length == S.LENGTH
    names = S.sample_names(sc)[0]
    vcf = A.header(names, length) + b"".join(A.vcf_rows(pos, g))
    ts = S.simulate(dataclasses.replace(sc, n_hap=sc.n_hap + A.DISCOVERY), 0)
    theirs = R.vcf_bytes(ts).split(b"\n")
    rows = {ln.split(b"\t")[1]: ln.split(b"\t")[9:59] for ln in theirs if ln and not ln.startswith(b"#")}
    for ln in vcf.split(b"\n"):
        if ln and not ln.startswith(b"#"):
            f = ln.split(b"\t")
            assert len(f) == 59 and all(len(x) == 3 for x in f[9:])
    ours = {ln.split(b"\t")[1]: ln.split(b"\t")[9:] for ln in vcf.split(b"\n") if ln and not ln.startswith(b"#")}
    both = [p for p in ours if p in rows]
    assert len(both) > 0.99 * len(ours) and all(ours[p] == rows[p] for p in both)
    got = A.scan(HOUKI, vcf, [], None)
    assert set(got) == set(A.ONE)
    for st in A.ONE:
        ref = R.one_stat(HOUKI, st, vcf, [], 100)
        assert np.array_equal(got[st][0], ref["pos"]) and np.array_equal(got[st][2], ref["score"]), st
        assert len(ref["pos"]) > 50, st
    full = A.replicate(HOUKI, sc, 0)
    assert set(full) == set(A.variants())
    assert full["all.def"]["sites"] == len(pos)
    assert np.array_equal(full["all.def"]["ihs"][2], got["ihs"][2])
    for d in A.DENSITIES:
        assert full[f"random.{d}.def"]["sites"] <= 2 * d


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if callable(f) and getattr(f, "__module__", "") == "__main__":
            f()
            print("ok", name)
