#!/usr/bin/env python3
"""Self-test of the SLiM path (prototype/evaluation/slim.py, sweeps.slim,
scenarios.simulate_slim). `make check` runs the name checks only; `make
test-slim` (--forward) adds two short forward runs, 10-35 s with `slim` on
the PATH (the devshell has it).

    python3 -I prototype/evaluation/test_slim.py [--forward]
"""

import pathlib
import shutil
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

import numpy as np  # noqa: E402

from evaluation import scenarios as S  # noqa: E402
from evaluation import slim as SL  # noqa: E402


def names_and_bases():
    g = S.slim_grid()
    assert len(g) == 5 * 2 * 2 + 16 * 4, len(g)  # 20 nulls, 64 sweeps
    assert len({sc.name for sc in g}) == len(g)
    bases = {SL.base_name(sc) for sc in g}
    assert len(bases) == 21, bases  # one forward run serves 4 panels
    assert SL.base_name(S.by_name("xp-chicken-n1000-hard-s0.05-t300")) == "xp-hard-s0.05-t300"
    assert S.by_name("rec-human-n100-recurrent-s0.05-t500-theta5").null().name == "rec-human-n100-neutral"


def cutoff_dom_grid():
    # The dom scenarios at four cutoffs, flank 0, reading the stored runs.
    g = S.cutoff_dom_grid()
    assert S.FEW_CUTOFFS == (0.05, 0.1, 0.2, 0.3)
    assert len(g) == 4 * (2 * 2 * 4), len(g)  # cutoffs x (rates x sizes x (null + 3 sweeps))
    assert len({sc.name for sc in g}) == len(g)
    assert all(sc.demography == "dom" and sc.flank == 0 and sc.cutoff in S.FEW_CUTOFFS for sc in g)
    assert sum(sc.is_neutral for sc in g) == 16
    assert len(S.CUTOFFS) == 8 and len(S.cutoff_grid()) == 8 * sum(sc.demography == "const" for sc in S.grid())  # the cutoff sweep itself is untouched
    assert {sc.name for sc in S.pool(cutoffs_dom=True)} == {sc.name for sc in g}
    plain = {sc.name: sc for sc in S.slim_grid()}
    for sc in g:
        assert S.by_name(sc.name) == sc
        assert sc.name.endswith(f"-c{sc.cutoff:g}")
        nul = sc.null()
        assert nul.cutoff == sc.cutoff and nul.demography == "dom" and nul.is_neutral
        assert nul.name == f"dom-{sc.rates}-n{sc.n_hap}-neutral-c{sc.cutoff:g}"
        # The same forward run, genealogies and mutations as the plain scenario.
        p = plain[sc.clean_name]
        assert SL.base_name(sc) == SL.base_name(p)
        assert SL.cache_dir(S.STATS_ROOT, sc) == SL.cache_dir(S.STATS_ROOT, p)
        assert sc.seeds(3) == p.seeds(3)
    assert SL.base_name(S.by_name("dom-human-n100-hard-s0.01-t2000-c0.05")) == "dom-hard-s0.01-t2000"
    # X3's flanked XP runs are their own forward runs; settings share them.
    assert SL.base_name(S.by_name("xp-human-n100-hard-s0.05-t300-c0.1-x3")) == "xp-hard-s0.05-t300-flank1000000"
    assert SL.base_name(S.by_name("xp-chicken-n1000-hard-s0.05-t300-owagh-x3")) == "xp-hard-s0.05-t300-flank1000000"
    assert SL.base_name(S.by_name("dom-chicken-n1000-neutral-c0.3")) == "dom-neutral"


def forward_runs(slim):
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        S.STATS_ROOT = root
        rec = S.by_name("rec-human-n100-recurrent-s0.05-t500-theta5")
        meta = SL.run_one(slim, rec, 0, SL.cache_dir(root, rec))
        # theta 5 over 500 generations at s 0.05: several origins, not lost.
        assert meta["freq"] > 0 and meta["origins"] >= 2, meta
        full = SL.load(root, rec, 0)
        assert full.num_samples == 2 * SL.SAMPLE and full.num_sites == 0
        assert all(full.node(u).individual == u // 2 for u in range(full.num_samples))
        assert max(t.num_roots for t in full.trees()) == 1, "not recapitated"
        # Deterministic: the same seeds give the same tables.
        again = SL.run_one(slim, rec, 0, root / "again")
        assert SL.load(root, rec, 0).tables.equals(
            __import__("tskit").load(root / "again" / "r00000.trees").tables, ignore_provenance=True)
        assert again["seeds"] == meta["seeds"]
        # A panel: the first 50 individuals, neutral mutations at its rate.
        ts = S.simulate(rec, 0)
        assert ts.num_samples == 100 and ts.num_sites > 1000
        big = S.simulate(S.by_name("rec-chicken-n1000-recurrent-s0.05-t500-theta5"), 0)
        assert big.num_samples == 1000 and big.num_sites > 4 * ts.num_sites
        # dom from 250 ago at s 0.05: the allele is never lost (restarts).
        dom = S.by_name("dom-human-n100-hard-s0.05-t250")
        m = SL.run_one(slim, dom, 0, SL.cache_dir(root, dom))
        assert 0 < m["freq"] <= 1 and m["origins"] == 1, m
        assert np.isfinite(m["freq"])


def main():
    names_and_bases()
    cutoff_dom_grid()
    if "--forward" not in sys.argv:
        print("OK: SLiM names checked (forward runs: make test-slim)")
        return
    slim = shutil.which("slim")
    if slim is None:
        print("SKIP: SLiM forward runs (no slim on the PATH); names checked")
        return
    forward_runs(slim)
    print("OK: SLiM tests passed")


if __name__ == "__main__":
    main()
