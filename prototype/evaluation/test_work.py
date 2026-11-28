#!/usr/bin/env python3
"""Self-test of the work measure (prototype/evaluation/work.py). Runs in `make
check` when valgrind is on the PATH (the devshell has it), a few seconds.

    python3 -I prototype/evaluation/test_work.py [BINARY]
"""

import pathlib
import shutil
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

from evaluation import run as R  # noqa: E402
from evaluation import work as W  # noqa: E402


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    valgrind = shutil.which("valgrind")
    if valgrind is None:
        print("SKIP: work test (no valgrind on the PATH)")
        return
    rows = W.measure(valgrind, binary, "const-human-n100-neutral", 0)
    by = {r["stat"]: r["instructions"] for r in rows}
    stats = R.ONE_POP
    assert set(by) == {W.LOAD, *stats}, by
    # The load baseline reads every row and scores almost nothing: below
    # every statistic, but a real share of each (the parse is not free).
    for st in stats:
        assert by[W.LOAD] < by[st], (st, by)
    assert by[W.LOAD] > 0.05 * min(by[st] for st in stats), by
    # callgrind counts repeat to about 1e-5 relative, not exactly (measured
    # 2026-11-06: up to 2,861 of 139 M instructions between identical runs;
    # 2026-11-17: 4,299 of 32.6 M, 1.3e-4, on h12; the work counters are
    # the exact measure). 3e-4 still catches a real change in the work.
    again = {r["stat"]: r["instructions"] for r in W.measure(valgrind, binary, "const-human-n100-neutral", 0)}
    for st, n in by.items():
        assert abs(again[st] - n) <= 3e-4 * n, (st, again[st], n)
    print("OK: work test passed")


if __name__ == "__main__":
    main()
