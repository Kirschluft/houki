#!/usr/bin/env python3
"""Self-test of prototype/evaluation/oldsweeps.py: the per-side IBD rate (a
run-length form) against the pairwise brute force, nucleotide diversity and
Tajima's D of a window against tskit's, and the window rule for the region
score on a case worked out by hand. Runs in `make test-eval`, in a few seconds.

    python3 -I prototype/evaluation/test_oldsweeps.py
"""

import io
import pathlib
import sys
from contextlib import redirect_stdout

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import oldsweeps as ev  # noqa: E402


def ibd_pi_and_d_equal_their_brute_forces():
    """ev.cmd_check: ibd25 against the pairwise comparison of random panels
    with a clade, and pi and Tajima's D against tskit's."""
    buf = io.StringIO()
    with redirect_stdout(buf):
        ev.cmd_check(None)
    assert "ibd25 equals the pairwise brute force; pi and D equal tskit" in buf.getvalue(), buf.getvalue()


def the_run_length_form_counts_runs():
    """Sorted neighbours 0..4 with X = [30, 10, 40, 40] (kb) at t = 25 kb: the
    runs above t are {0,1} (one pair) and {2,3,4} (three pairs)."""
    X = np.array([[30_000.0, 10_000.0, 40_000.0, 40_000.0]])
    got = ev.ibd_rate(X, 25_000)[0]
    assert abs(got - (1 + 3) / 10) < 1e-12, got       # 4 of the 10 pairs


def the_region_score_is_the_four_summaries():
    x = np.array([3.0, 1.0, 2.0, np.nan, 0.5])
    share, top10, mx, mean = ev.region(x)
    assert (share, mx) == (0.5, 3.0) and abs(mean - 1.625) < 1e-12 and abs(top10 - 1.625) < 1e-12
    assert ev.region(np.array([np.nan])) == (0.0, 0.0, 0.0, 0.0)


def main():
    ibd_pi_and_d_equal_their_brute_forces()
    the_run_length_form_counts_runs()
    the_region_score_is_the_four_summaries()
    print("OK: 3 tests of oldsweeps.py passed")


if __name__ == "__main__":
    main()
