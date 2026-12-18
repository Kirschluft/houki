#!/usr/bin/env python3
"""Tables of the village_xp grids of e27.py (docs/research.md, Section
3.35, Table 70): power per cell, local against shared selection, and gene
flow within DOM (village_xp against village_slim at the cells both grids
hold).

    python3 -I prototype/evaluation/chicken/e27_xp_tables.py EVAL [SHARED_EVAL [SLIM_EVAL]]

EVAL is village_xp/eval_local.json (or eval_shared.json alone). Power at
1% FPR within 0.25 reach; three values r/mu 11/18/52, one where they agree.
"""

import json
import pathlib
import sys
from collections import defaultdict

ONE = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")
XP = ("xpehh", "xpnsl", "rsb", "uxpehh", "uxpnsl", "ursb")
R = (11, 18, 52)
KEY = "power@0.25"


def origin(row):
    return int(row["kind"].rsplit("intro", 1)[1])


def pooled_freq(path, cells):
    """Final frequencies of the cells' replicates, pooled over the rates:
    median, 10% and 90% quantiles and the share fixed, from the raw chunks
    beside the eval file."""
    import numpy as np
    root = pathlib.Path(path).parent
    f = np.concatenate([np.load(p)["freq"] for c in cells for p in sorted((root / "raw" / c).glob("r*.npz"))])
    lo, med, hi = np.quantile(f, (0.1, 0.5, 0.9))
    fixed = float(np.mean(f == 1))
    fx = fmt(fixed) if fixed in (0.0, 1.0) or 0.005 <= fixed <= 0.995 else f"{fixed:.3f}"
    return ("1" if lo == 1 else f"{med:.2f} [{lo:.2f}-{hi:.2f}]"), fx


def index(rows):
    """(n, 2Ns, origin, stat) -> {r_mu: row}"""
    out = defaultdict(dict)
    for r in rows:
        if r["null"] not in ("village", "village_xp"):
            continue
        out[(r["n_hap"], int(r["two_ns"]), origin(r), r["stat"])][int(r["r_mu"])] = r
    return out


def fmt(x):
    # Powers are k / 200: round half up on the exact decimal, as the plan notes did.
    from decimal import Decimal, ROUND_HALF_UP
    s = str(Decimal(repr(round(x, 6))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    return "1" if s == "1.00" else ("0" if s == "0.00" else s.lstrip("0"))


def triple(vals):
    f = [fmt(v) for v in vals]
    return f[0] if len(set(f)) == 1 else "/".join(f)


def power(ix, n, two_ns, t, st):
    d = ix.get((n, two_ns, t, st))
    if d is None or set(d) != set(R):
        return None
    return [d[r][KEY] for r in R]


def cells(ix, n):
    return sorted({(k[1], k[2]) for k in ix if k[0] == n})


def freq(ix, n, two_ns, t):
    d = ix[(n, two_ns, t, "ihs")]
    return pooled_freq(PATH, [d[r]["cell"] for r in R])


def power_table(ix, n, stats, title):
    print(f"\n{title}, n {n}\n")
    print("| 2Ns | origin | freq | fixed | " + " | ".join(stats) + " |")
    print("|---" * (4 + len(stats)) + "|")
    for two_ns, t in cells(ix, n):
        f, fx = freq(ix, n, two_ns, t)
        vals = [power(ix, n, two_ns, t, st) for st in stats]
        print(f"| {two_ns:,} | {t:,} | {f} | {fx} | "
              + " | ".join("-" if v is None else triple(v) for v in vals) + " |")


def diff_table(a, b, n, stats, title, la, lb):
    """Mean over r of a - b per cell and statistic, and the largest |a - b|
    of one r class; cells both hold."""
    print(f"\n{title}, n {n}: power {la} minus {lb}, mean over r (largest single r)\n")
    print("| 2Ns | origin | " + " | ".join(stats) + " |")
    print("|---" * (2 + len(stats)) + "|")
    for two_ns, t in cells(a, n):
        row = []
        for st in stats:
            pa, pb = power(a, n, two_ns, t, st), power(b, n, two_ns, t, st)
            if pa is None or pb is None:
                row.append(None)
                continue
            d = [x - y for x, y in zip(pa, pb)]
            row.append(f"{sum(d) / 3:+.2f} ({max(d, key=abs):+.2f})")
        if all(x is None for x in row):
            continue
        print(f"| {two_ns:,} | {t:,} | " + " | ".join("-" if x is None else x for x in row) + " |")


def by_freq(ix, n, stats):
    """Power by final frequency where a cell has mixed outcomes (classes
    with >= 20 replicates in every r class)."""
    print(f"\nPower by final frequency, n {n}\n")
    print("| 2Ns | origin | final freq | n | " + " | ".join(stats) + " |")
    print("|---" * (4 + len(stats)) + "|")
    for two_ns, t in cells(ix, n):
        d0 = ix[(n, two_ns, t, stats[0])]
        labels = [lab for lab in d0[R[0]].get("by_freq", {})
                  if all(d0[r].get("by_freq", {}).get(lab, {}).get("n", 0) >= 20 for r in R)]
        if len(labels) < 2:
            continue
        for lab in labels:
            ns = "/".join(str(d0[r]["by_freq"][lab]["n"]) for r in R)
            vals = []
            for st in stats:
                d = ix[(n, two_ns, t, st)]
                vals.append(triple([d[r]["by_freq"][lab][KEY] for r in R]))
            print(f"| {two_ns:,} | {t:,} | {lab} | {ns} | " + " | ".join(vals) + " |")


def main(argv):
    global PATH
    PATH = argv[0]
    ev = index(json.load(open(argv[0])))
    for n in (200, 100):
        power_table(ev, n, ONE, "One-population statistics within DOM")
        power_table(ev, n, XP, "XP statistics, DOM against GGS")
    by_freq(ev, 200, ONE + XP)
    if len(argv) > 1:
        sh = index(json.load(open(argv[1])))
        for n in (200, 100):
            diff_table(ev, sh, n, XP + ONE, "Local against shared selection", "local", "shared")
    if len(argv) > 2:
        sl = index(json.load(open(argv[2])))
        for n in (200, 100):
            diff_table(ev, sl, n, ONE, "Gene flow within DOM", "village_xp", "village_slim")


if __name__ == "__main__":
    main(sys.argv[1:])
