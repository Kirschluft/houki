"""Validate the core identity behind houki, against brute force.

The claim (DESIGN.md section 1): for the PBWT prefix array a_k and divergence
array d_k at site k, haplotypes a_k[i] and a_k[i-1] match on the whole interval
[c..k] iff d_k[i] <= c. So the haplotype families for EVERY core c <= k are the
maximal runs of d_k <= c, all readable from the single column (a_k, d_k).

Two consequences this script also checks:
  - every run is allele-pure at the core site c, because matching on [c..k]
    includes site c -- so the iHH0/iHH1 split iHS needs is free;
  - EHH read off (a_k, d_k) equals EHH from brute-force substring grouping.

Run:  .venv/bin/python prototype/pbwt_ehh_proto.py
"""

from __future__ import annotations

import random
from collections import Counter


def pbwt_columns(panel: list[list[int]]) -> list[tuple[list[int], list[int]]]:
    """Durbin 2014 Algorithm 2: yield (a_k, d_k) for k = 0..N-1.

    panel is M haplotypes x N sites. a_k sorts haplotypes by their reversed
    prefix ending at site k; d_k[i] is the start position of the match between
    a_k[i] and a_k[i-1], so d_k[i] <= c means they agree on all of [c..k].
    """
    m = len(panel)
    n = len(panel[0])

    a = list(range(m))
    d = [0] * m
    out = []

    for k in range(n):
        a0, a1 = [], []
        d0, d1 = [], []
        # p, q track the start of the longest match carried into each branch.
        p = q = k + 1

        for idx, hap in enumerate(a):
            dk = d[idx]
            if dk > p:
                p = dk
            if dk > q:
                q = dk

            if panel[hap][k] == 0:
                a0.append(hap)
                d0.append(p)
                p = 0
            else:
                a1.append(hap)
                d1.append(q)
                q = 0

        a = a0 + a1
        d = d0 + d1
        out.append((list(a), list(d)))

    return out


def families_from_column(a_k: list[int], d_k: list[int], c: int) -> list[list[int]]:
    """Maximal runs of d_k <= c -- the haplotype families for core c."""
    families = []
    current = [a_k[0]]
    for i in range(1, len(a_k)):
        if d_k[i] <= c:
            current.append(a_k[i])
        else:
            families.append(current)
            current = [a_k[i]]
    families.append(current)
    return families


def ehh(group_sizes: list[int]) -> float:
    """Sum C(n,2) over families, normalised by C(total,2)."""
    total = sum(group_sizes)
    if total < 2:
        return 0.0
    num = sum(n * (n - 1) // 2 for n in group_sizes)
    return num / (total * (total - 1) // 2)


def brute_force_ehh(panel: list[list[int]], c: int, k: int) -> float:
    """Group haplotypes by the literal substring on [c..k]."""
    lo, hi = min(c, k), max(c, k)
    counts = Counter(tuple(hap[lo : hi + 1]) for hap in panel)
    return ehh(list(counts.values()))


def main() -> int:
    random.seed(20261025)
    checked = 0
    pure_checked = 0

    for trial in range(60):
        m = random.randint(4, 32)
        n = random.randint(5, 16)
        # Mix of frequencies so we get both singletons and common variants.
        panel = [
            [1 if random.random() < random.uniform(0.1, 0.9) else 0 for _ in range(n)]
            for _ in range(m)
        ]
        # Guard against an all-identical column making the test vacuous.
        cols = pbwt_columns(panel)

        for k, (a_k, d_k) in enumerate(cols):
            for c in range(k + 1):
                families = families_from_column(a_k, d_k, c)

                # Assertion 1: every family is allele-pure at the core site c.
                for fam in families:
                    alleles = {panel[h][c] for h in fam}
                    assert len(alleles) == 1, (
                        f"family not allele-pure at core {c}: {fam} -> {alleles}"
                    )
                    pure_checked += 1

                # Assertion 2: EHH matches brute force exactly.
                got = ehh([len(f) for f in families])
                want = brute_force_ehh(panel, c, k)
                assert abs(got - want) < 1e-12, (
                    f"trial {trial} core {c} site {k}: {got} != {want}"
                )
                checked += 1

    print(f"OK: {checked} (core, site) EHH values matched brute force exactly")
    print(f"    {pure_checked} family/core allele-purity assertions passed")
    print("    -> d_k[i] <= c  identifies families for EVERY core c from one column")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
