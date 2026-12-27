#!/usr/bin/env python3
"""Self-test of prototype/evaluation/mergecheck.py: the patch that fixes K to
1 and 2 and shifts the replicate numbers, and the identity of the K = 2 score
and of H1, H12, H123 with houki's own on one replicate (merge.py's check;
merge.py's own brute-force test is test_merge.py). Runs in `make test-eval`,
in a few seconds.

    python3 -I prototype/evaluation/test_mergecheck.py [path to houki]
"""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import merge as Me  # noqa: E402
from evaluation import mergecheck as C  # noqa: E402
from evaluation import scenarios as S  # noqa: E402


def the_patch_shifts_the_replicate_numbers():
    seen = []
    C._simulate = lambda sc, rep: seen.append(rep) or None
    keep = (S.simulate, Me.KS)
    try:
        C.patch()
        assert Me.KS == (1, 2), Me.KS
        S.simulate(None, 7)
        assert seen == [7 + C.OFFSET], seen
    finally:
        S.simulate, Me.KS = keep
        C._simulate = keep[0]


def identity_with_houki(houki: str):
    sc = S.Scenario(demography="const", rates="human", n_hap=100, flank=S.FLANK, kind="neutral")
    r = Me.check(houki, sc, 0)
    assert r["cores"] == r["houki_cores"] > 0, r
    for k in ("ihh12_left", "ihh12_right", "ihh12", "h1", "h12", "h123"):
        assert r[k] < 1e-6, (k, r)


def main():
    houki = sys.argv[1] if len(sys.argv) > 1 else "target/release/houki"
    the_patch_shifts_the_replicate_numbers()
    identity_with_houki(houki)
    print("OK: 2 tests of mergecheck.py passed")


if __name__ == "__main__":
    main()
