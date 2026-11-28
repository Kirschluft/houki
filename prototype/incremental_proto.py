"""Incremental pair counts (docs/algorithm.md), against brute force.

The family walk recomputes, for every core c at every step k, the pairs of
haplotypes that agree from step c through k, by summing C(n, 2) over all of
c's families. But c's families at k are its families at k-1, each split by its
allele at k. So keep each core's pair sums S[c] = [S0, S1] and subtract what
the splits lose.

Before the PBWT update at step k, (a, d) is the previous column. A family of
core c is a run of a whose internal boundaries have d <= c. It splits at k iff
it contains a CHANGE BOUNDARY i, where the new allele differs between a[i-1]
and a[i]; it then loses zeros * ones pairs (prefix counts of the new allele
over a). Change boundary i is internal to a family of every core c >= d[i]. Two
consecutive change boundaries lie in the same family once c reaches the
largest d between them (inclusive), so each boundary OWNS the cores from d[i]
up to that link minus one, and every split is counted once. For an owned
(boundary, core) the family's ends move outward as c grows.

Cost per step: O(m) for the prefix counts and the links, plus one update per
split -- at most m - 2 splits per core over its whole extension.

Run:  python3 prototype/incremental_proto.py
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

# Beside pbwt_ehh_proto.py; `python3 -I` leaves the script's directory off the path.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pbwt_ehh_proto import pbwt_columns  # noqa: E402


def choose2(n: int) -> int:
    return n * (n - 1) // 2


def brute_pairs(panel, c: int, k: int) -> list[int]:
    """Pairs agreeing on steps c..=k, by allele at c."""
    groups: dict[tuple, int] = {}
    for hap in panel:
        key = tuple(hap[c : k + 1])
        groups[key] = groups.get(key, 0) + 1
    s = [0, 0]
    for key, n in groups.items():
        s[key[0]] += choose2(n)
    return s


class Incremental:
    """Pair sums of every core, updated per step from the previous column."""

    def __init__(self, m: int):
        self.m = m
        self.a = list(range(m))
        self.d = [0] * m
        self.S: dict[int, list[int]] = {}
        self.splits = 0  # owned (boundary, core) updates, for the cost

    def advance(self, k: int, col: list[int], lo: int, ncores: int, panel_col_at) -> None:
        """Step k with alleles col[hap]; cores lo..min(k, ncores) are live.
        panel_col_at(c, hap) is hap's allele at step c (the class of core c)."""
        m, a, d = self.m, self.a, self.d
        if k > 0:
            y = [col[h] for h in a]
            ones = [0] * (m + 1)
            for i in range(m):
                ones[i + 1] = ones[i] + y[i]
            top = min(k - 1, ncores - 1)
            changes = [i for i in range(1, m) if y[i - 1] != y[i]]
            prev = None
            for i in changes:
                # Link to the previous change boundary: same family for c >= link.
                link = max(d[prev : i + 1]) if prev is not None else None
                prev = i
                first = max(lo, d[i])
                last = top if link is None else min(top, link - 1)
                # Family ends at threshold c: nearest boundaries with d > c.
                left, right = i - 1, i + 1  # candidate end boundaries
                for c in range(first, last + 1):
                    while left > 0 and d[left] <= c:
                        left -= 1
                    while right < m and d[right] <= c:
                        right += 1
                    lo_i = left if left > 0 else 0
                    hi_i = right  # m when no boundary
                    o = ones[hi_i] - ones[lo_i]
                    z = (hi_i - lo_i) - o
                    cls = panel_col_at(c, a[lo_i])
                    self.S[c][cls] -= z * o
                    self.splits += 1
        # The PBWT update (pbwt_columns, one step).
        a0, a1, d0, d1 = [], [], [], []
        p = q = k + 1
        for idx, hap in enumerate(a):
            dk = d[idx]
            p = max(p, dk)
            q = max(q, dk)
            if col[hap] == 0:
                a0.append(hap); d0.append(p); p = 0
            else:
                a1.append(hap); d1.append(q); q = 0
        self.a, self.d = a0 + a1, d0 + d1
        if k < ncores:
            n1 = sum(col)
            self.S[k] = [choose2(m - n1), choose2(n1)]


def check(panel, ncores: int, lo_of) -> int:
    """Run the engine over every step; compare every live core with brute
    force. lo_of(k) is the oldest live core at step k (non-decreasing)."""
    m, n = len(panel), len(panel[0])
    eng = Incremental(m)
    checked = 0
    for k in range(n):
        lo = lo_of(k)
        col = [panel[h][k] for h in range(m)]
        eng.advance(k, col, lo, ncores, lambda c, h: panel[h][c])
        for c in range(lo, min(k, ncores - 1) + 1):
            want = brute_pairs(panel, c, k)
            assert eng.S[c] == want, f"m {m} step {k} core {c} lo {lo}: {eng.S[c]} != {want}"
            checked += 1
    # And the columns match the reference PBWT.
    assert (eng.a, eng.d) == tuple(map(list, pbwt_columns(panel)[-1]))
    return checked


def main() -> int:
    random.seed(20261030)
    checked = trials = 0
    for trial in range(300):
        m = random.choice([2, 3, 4, 7, 11, 16, 33, 64, 65, 70])
        n = random.randint(3, 40)
        # Haplotypes copied with mutation, so families are long and nested as
        # in real data, plus independent ones.
        base = [[random.randint(0, 1) for _ in range(n)] for _ in range(max(1, m // 5))]
        panel = []
        for _ in range(m):
            src = random.choice(base)
            panel.append([b ^ (random.random() < 0.08) for b in src])
        ncores = random.randint(1, n)
        lag = random.randint(0, n)
        checked += check(panel, ncores, lambda k: max(0, k - lag) if lag else 0)
        trials += 1
    print(f"OK: {checked} (core, step) pair sums of the incremental engine matched "
          f"brute force over {trials} panels")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
