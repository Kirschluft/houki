#!/usr/bin/env python3
"""Tables of the line grid of e27.py (docs/research.md, Section 3.35,
Tables 71-74): outcomes, power per cell and statistic, the reference
panel (DOM against GGS), the panel size, power by final frequency,
simulation cost.

    python3 -I prototype/evaluation/chicken/e27_line_tables.py EVAL [MAX_REP]

EVAL is line/eval100.json or line/eval.json; MAX_REP (100 or 200) limits
the raw chunks read for the outcomes to the replicates EVAL holds. Power
at 1% FPR within 0.25 reach against the line's own null; three values
r/mu 11/18/52, one where they agree. Where EVAL has rows of the
misspecified nulls ("village", "const"), it adds their tables: the FPR of
the line's own null under each one's normalisation and threshold, and
the power under them.
"""

import json
import pathlib
import sys
from collections import defaultdict

import numpy as np

ONE = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")
XP = ("xpehh", "xpnsl", "rsb", "uxpehh", "uxpnsl", "ursb")
R = (11, 18, 52)
NC = (50, 200, 1000)
TC = (50, 100)
KINDS = (("soft0.05-drift-slim1", "standing"), ("hard-slim1", "hard"), ("soft0.05-slim1", "placed"))
KEY = "power@0.25"
FPR_KEY = "fpr@0.25"
MISNULLS = (("village", "village null (DOM's history)"),
            ("const", "constant-size null matched to the line's diversity"))


def fmt(x):
    from decimal import Decimal, ROUND_HALF_UP
    s = str(Decimal(repr(round(x, 6))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    return "1" if s == "1.00" else ("0" if s == "0.00" else s.lstrip("0"))


def triple(vals):
    f = [fmt(v) for v in vals]
    return f[0] if len(set(f)) == 1 else "/".join(f)


def s_of(row, n_c):
    return round(row["two_ns"] / (2 * n_c), 4)


def n_c_of(cell):
    return int(cell.split("-ne", 1)[1].split("-", 1)[0])


def t_c_of(cell):
    return int(cell.split("-", 1)[0].removeprefix("line"))


def index(rows, null="line"):
    """(n_c, t_c, kind, s, n, stat) -> {r_mu: row}"""
    out = defaultdict(dict)
    for r in rows:
        if r["null"] != null:
            continue
        n_c = n_c_of(r["cell"])
        out[(n_c, t_c_of(r["cell"]), r["kind"], s_of(r, n_c), r["n_hap"], r["stat"])][int(r["r_mu"])] = r
    return out


def keys(ix, n=None):
    """(n_c, t_c, kind, s) in table order, where panel n exists."""
    ks = {k[:4] for k in ix if n is None or k[4] == n}
    order = {k: i for i, (k, _) in enumerate(KINDS)}
    return sorted(ks, key=lambda k: (k[0], k[1], order[k[2]], k[3]))


def label(kind):
    return dict(KINDS)[kind]


def power(ix, k, n, st):
    d = ix.get(k + (n, st))
    if d is None or set(d) != set(R):
        return None
    return [d[r][KEY] for r in R]


def chunks(cell, max_rep):
    for p in sorted((ROOT / "raw" / cell).glob("r*.npz")):
        first, last = (int(x) for x in p.stem[1:].split("-"))
        if last <= max_rep:
            yield np.load(p)


def pooled(ix, k, n):
    """Final frequency, frequency at the founding, share fixed, restarts:
    the cell's replicates pooled over the r classes (raw chunks)."""
    d = ix[k + (n, "ihs")]
    cs = [list(chunks(d[r]["cell"], MAX_REP)) for r in R]
    f = np.concatenate([c["freq"] for cc in cs for c in cc])
    f0 = np.concatenate([c["freq0"] for cc in cs for c in cc])
    rs = np.concatenate([c["restarts"] for cc in cs for c in cc])
    return f, f0, rs


def q3(x):
    lo, med, hi = np.quantile(x, (0.1, 0.5, 0.9))
    return "1" if lo == 1 else f"{med:.2f} [{lo:.2f}-{hi:.2f}]"


def outcome_table(ix):
    print("\nOutcomes, panel 100, pooled over r (median [10%-90%])\n")
    print("| N_c | t_c | kind | s | freq at founding | final freq | fixed | lost restarts |")
    print("|---" * 8 + "|")
    for k in keys(ix, 100):
        f, f0, rs = pooled(ix, k, 100)
        f0s = f"{f0[0]:.4f}" if np.all(f0 == f0[0]) else q3(f0)
        print(f"| {k[0]:,} | {k[1]} | {label(k[2])} | {k[3]:g} | {f0s} | {q3(f)} | "
              f"{fmt(float(np.mean(f == 1)))} | {rs.mean():.1f} |")


def power_table(ix, n, stats, title):
    print(f"\n{title}, panel {n}\n")
    print("| N_c | t_c | kind | s | " + " | ".join(stats) + " |")
    print("|---" * (4 + len(stats)) + "|")
    for k in keys(ix, n):
        vals = [power(ix, k, n, st) for st in stats]
        print(f"| {k[0]:,} | {k[1]} | {label(k[2])} | {k[3]:g} | "
              + " | ".join("-" if v is None else triple(v) for v in vals) + " |")


def diff_table(ix, pairs, stats, title):
    """Mean over r of a - b per cell and statistic (largest single r)."""
    print(f"\n{title}: mean over r (largest single r)\n")
    print("| N_c | t_c | kind | s | " + " | ".join(stats) + " |")
    print("|---" * (4 + len(stats)) + "|")
    for k in keys(ix):
        row = []
        for st in stats:
            (ka, sa), (kb, sb) = pairs(k, st)
            pa, pb = power(ix, k, ka, sa), power(ix, k, kb, sb)
            if pa is None or pb is None:
                row.append(None)
                continue
            d = [x - y for x, y in zip(pa, pb)]
            row.append(f"{sum(d) / 3:+.2f} ({max(d, key=abs):+.2f})")
        if all(x is None for x in row):
            continue
        print(f"| {k[0]:,} | {k[1]} | {label(k[2])} | {k[3]:g} | "
              + " | ".join("-" if x is None else x for x in row) + " |")


def by_freq(ix, n, stats):
    """Power by final frequency where a cell has mixed outcomes (classes
    with >= 20 replicates in every r class)."""
    print(f"\nPower by final frequency, panel {n}\n")
    print("| N_c | t_c | kind | s | final freq | n | " + " | ".join(stats) + " |")
    print("|---" * (6 + len(stats)) + "|")
    for k in keys(ix, n):
        d0 = ix[k + (n, stats[0])]
        labels = [lab for lab in d0[R[0]].get("by_freq", {})
                  if all(d0[r].get("by_freq", {}).get(lab, {}).get("n", 0) >= 20 for r in R)]
        if len(labels) < 2:
            continue
        for lab in labels:
            ns = "/".join(str(d0[r]["by_freq"][lab]["n"]) for r in R)
            vals = [triple([ix[k + (n, st)][r]["by_freq"][lab][KEY] for r in R]) for st in stats]
            print(f"| {k[0]:,} | {k[1]} | {label(k[2])} | {k[3]:g} | {lab} | {ns} | " + " | ".join(vals) + " |")


def cost_table(rows):
    """Median simulation seconds of one replicate (every panel of a nested
    cell from one simulation), sweep cells and the null."""
    print("\nSimulation seconds per replicate (median; sweeps: range over kinds and s)\n")
    print("| N_c | t_c | r/mu | null | sweeps |")
    print("|---" * 5 + "|")
    sim = defaultdict(list)
    null = {}
    for r in rows:
        if r["null"] != "line" or r["stat"] != "ihs" or r["n_hap"] != 100:
            continue
        k = (n_c_of(r["cell"]), t_c_of(r["cell"]), int(r["r_mu"]))
        sim[k].append(r["sim_s_sweep"])
        null[k] = r["sim_s_null"]
    for k in sorted(sim):
        print(f"| {k[0]:,} | {k[1]} | {k[2]} | {null[k]:.0f} | {min(sim[k]):.0f}-{max(sim[k]):.0f} |")


def fpr_index(rows, null):
    """(n_c, t_c, n, stat) -> {r_mu: FPR of the line's own null}. Every
    sweep cell of a (n_c, t_c, r, n) shares the null pair, so its rows
    must agree."""
    out = defaultdict(dict)
    for r in rows:
        if r["null"] != null:
            continue
        k = (n_c_of(r["cell"]), t_c_of(r["cell"]), r["n_hap"], r["stat"])
        v = r[FPR_KEY]
        old = out[k].setdefault(int(r["r_mu"]), v)
        assert old == v, (k, r["r_mu"], old, v)
    return out


def fpr_table(fx, stats, title):
    print(f"\n{title}\n")
    print("| N_c | t_c | panel | " + " | ".join(stats) + " |")
    print("|---" * (3 + len(stats)) + "|")
    for n_c, t_c, n in sorted({k[:3] for k in fx}):
        vals = []
        for st in stats:
            d = fx.get((n_c, t_c, n, st))
            vals.append("-" if d is None or set(d) != set(R) else triple([d[r] for r in R]))
        if all(v == "-" for v in vals):
            continue
        print(f"| {n_c:,} | {t_c} | {n} | " + " | ".join(vals) + " |")


def misnull_tables(rows):
    present = {r["null"] for r in rows}
    for null, name in MISNULLS:
        if null not in present:
            continue
        fx = fpr_index(rows, null)
        stats_present = {k[3] for k in fx}
        one = tuple(s for s in ONE if s in stats_present)
        xp = tuple(s for s in XP if s in stats_present)
        xp_ggs = tuple(f"{s}_ggs" for s in XP if f"{s}_ggs" in stats_present)
        fpr_table(fx, one, f"FPR of the line's null at nominal 1% under the {name}, "
                  "one-population statistics")
        if xp:
            fpr_table(fx, xp, f"FPR of the line's null at nominal 1% under the {name}, "
                      "XP against DOM")
        if xp_ggs:
            fpr_table(fx, xp_ggs, f"FPR of the line's null at nominal 1% under the {name}, "
                      "XP against GGS")
        ix = index(rows, null)
        power_table(ix, 100, one, f"Power under the {name}, one-population statistics")
        if xp:
            power_table(ix, 100, xp, f"Power under the {name}, XP against DOM")


def main(argv):
    global ROOT, MAX_REP
    ROOT = pathlib.Path(argv[0]).parent
    MAX_REP = int(argv[1]) if len(argv) > 1 else 200
    rows = json.load(open(argv[0]))
    ix = index(rows)
    outcome_table(ix)
    power_table(ix, 100, ONE, "One-population statistics")
    power_table(ix, 100, XP, "XP statistics, the line against DOM")
    diff_table(ix, lambda k, st: ((100, st), (100, f"{st}_ggs")), XP,
               "Reference panel, panel 100: power against DOM minus against GGS")
    for big in (200, 400):
        diff_table(ix, lambda k, st, big=big: ((big, st), (100, st)), ONE + XP,
                   f"Panel size: power at {big} minus at 100")
    by_freq(ix, 100, ONE + XP)
    cost_table(rows)
    misnull_tables(rows)


if __name__ == "__main__":
    main(sys.argv[1:])
