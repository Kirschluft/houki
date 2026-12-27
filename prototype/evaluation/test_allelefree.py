#!/usr/bin/env python3
"""Self-test of prototype/evaluation/allelefree.py: the scores computed from the
divergence array of the sorted haplotypes (the H-scan with and without the
cutoff, the per-side IBD rate, the EHH at a number of families) against a
brute force that compares two haplotypes site by site, and the PBWT hierarchy
against the families of direct comparison. Runs in `make test-eval`, in a few
seconds.

    python3 -I prototype/evaluation/test_allelefree.py
"""

import io
import pathlib
import sys
from contextlib import redirect_stdout

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import allelefree as af  # noqa: E402
from evaluation import pbwt_hier as hier  # noqa: E402


def scores_equal_the_brute_force():
    """af.cmd_check: three random panels of 16 haplotypes and 120 sites with a
    planted clade, three cores each; hscan, every ibd<t> and the pair counts at
    every distance equal the exact pairwise values."""
    buf = io.StringIO()
    with redirect_stdout(buf):
        af.cmd_check(None)
    assert buf.getvalue().count("equal the brute force") == 3, buf.getvalue()


def truncated_scan_is_the_integral_cut_at_the_cutoff():
    """hscan05 (one side) is the mean pair length with every length cut at the
    largest x for which at least 5% of the pairs share x or more, on a panel
    built by hand."""
    rng = np.random.default_rng(5)
    m, n = 20, 60
    G = (rng.random((n, m)) < 0.3).astype(np.uint8)
    G[:, :8] = G[:, :1]
    pos = (np.arange(n) * 1000 + 1).astype(np.int64)
    c = 50
    s = af.side_scores(af.side_X(pos, G, np.array([c])), m, hier.clocks(m))
    L = af.brute(pos, G, c, m)[np.triu_indices(m, 1)]
    xc = max(x for x in np.unique(L) if np.mean(L >= x) >= af.CUT)
    want = np.minimum(L, xc).mean() / 1e6
    assert abs(s["hscan05"][0] - want) < 1e-9, (s["hscan05"][0], want)
    assert abs(s["hscan"][0] - L.mean() / 1e6) < 1e-9


def main():
    scores_equal_the_brute_force()
    truncated_scan_is_the_integral_cut_at_the_cutoff()
    hier.test()
    print("OK: 3 tests of allelefree.py passed")


if __name__ == "__main__":
    main()
