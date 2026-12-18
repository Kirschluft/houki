#!/usr/bin/env python3
"""Tables of the village grids of e27.py (docs/research.md, Section 3.35,
Tables 65-68): msprime sweeps, wrong nulls, SLiM sweeps by origin and by
final frequency, and the unphased statistics' largest power. Power at 1%
FPR within 0.25 reach; three values r/mu 11/18/52, one where they agree.

    python3 -I prototype/evaluation/chicken/e27_village_tables.py ROOT

ROOT holds the grids' roots village/ and village_slim/ (each with
eval.json and raw/).
"""

import json
import pathlib
import sys
from collections import defaultdict

R = (11, 18, 52)
KEY = "power@0.25"
ONE = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")


def fmt(x):
    # Powers are k / 200: round half up on the exact decimal, as the plan notes did.
    from decimal import Decimal, ROUND_HALF_UP
    s = str(Decimal(repr(round(x, 6))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    return "1" if s == "1.00" else ("0" if s == "0.00" else s.lstrip("0"))


def triple(vals):
    f = [fmt(v) for v in vals]
    return f[0] if len(set(f)) == 1 else "/".join(f)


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


def index(path, null=None):
    out = defaultdict(dict)
    for r in json.load(open(path)):
        if null is not None and r["null"] != null:
            continue
        out[(r["n_hap"], int(r["two_ns"]), r["kind"], r["stat"])][int(r["r_mu"])] = r
    return out


def t1():
    ix = index(ROOT / "village/eval.json", "village")
    for n in (200, 100):
        print(f"\nT1 village msprime, n {n}\n")
        print("| 2Ns | kind | " + " | ".join(ONE) + " |")
        for two_ns in (3000, 6000):
            for kind in ("hard", "hard-age3000", "hard-end0.8", "hard-end0.5", "soft0.01", "soft0.05"):
                if (n, two_ns, kind, "ihs") not in ix:
                    continue
                vals = [triple([ix[(n, two_ns, kind, st)][r][KEY] for r in R]) for st in ONE]
                print(f"| {two_ns:,} | {kind} | " + " | ".join(vals) + " |")


def t2():
    rows = json.load(open(ROOT / "village/eval.json"))
    print("\nT2 misspecified nulls: actual FPR of the village null at nominal 1% (fpr@0.25), "
          "mean [min-max] over cells (each cell's sweep rows repeat the same null: one per (r, 2Ns, n))\n")
    for h in ("const400k", "village_gf"):
        for st in ONE:
            seen = {}
            for r in rows:
                if r["null"] == h and r["stat"] == st:
                    seen[(r["r_mu"], r["two_ns"], r["n_hap"])] = r["fpr@0.25"]
            v = list(seen.values())
            print(f"{h:10s} {st:6s} {sum(v)/len(v):.3f} [{min(v):.3f}-{max(v):.3f}] ({len(v)} nulls)")
        thr = defaultdict(list)
        for r in rows:
            if r["stat"] == "ihs" and r["kind"] == "hard":
                thr[r["null"]].append(r["thr@0.25"])
        print("  iHS thresholds @0.25, mean:", {k: round(sum(v) / len(v), 2) for k, v in thr.items()})


def present(path, title, stats, n=200):
    ix = index(path)
    print(f"\n{title}, n {n}\n")
    print("| 2Ns | origin | freq [10-90%] | fixed | " + " | ".join(stats) + " |")
    keys = sorted({(k[1], int(k[2].rsplit("intro", 1)[1].split("-")[0])) for k in ix
                   if k[0] == n and "intro" in k[2] and k[3] == stats[0]})
    for two_ns, t in keys:
        kind = next(k[2] for k in ix if k[0] == n and k[1] == two_ns and k[3] == stats[0]
                    and int(k[2].rsplit("intro", 1)[1].split("-")[0]) == t)
        d = ix[(n, two_ns, kind, stats[0])]
        fq, fx = pooled_freq(path, [d[r]["cell"] for r in R])
        vals = [triple([ix[(n, two_ns, kind, st)][r][KEY] for r in R]) for st in stats]
        print(f"| {two_ns:,} | {t:,} | {fq} | {fx} | " + " | ".join(vals) + " |")


def by_freq(path, n=200, stats=("ihs", "nsl", "ihh12", "h12")):
    ix = index(path)
    print(f"\nT4 by final frequency, n {n} (classes with >= 20 in every r)\n")
    for (nn, two_ns, kind, st), d in sorted(ix.items()):
        if nn != n or st != stats[0] or set(d) != set(R):
            continue
        labs = [lab for lab in d[R[0]].get("by_freq", {})
                if all(d[r].get("by_freq", {}).get(lab, {}).get("n", 0) >= 20 for r in R)]
        if len(labs) < 2:
            continue
        for lab in labs:
            vals = [triple([ix[(n, two_ns, kind, s)][r]["by_freq"][lab][KEY] for r in R]) for s in stats]
            ns = "/".join(str(d[r]["by_freq"][lab]["n"]) for r in R)
            print(f"| {two_ns:,} | {kind.rsplit('intro', 1)[1]} | {lab} | {ns} | " + " | ".join(vals) + " |")


def unphased_max():
    for path, null in ((ROOT / "village/eval.json", "village"), (ROOT / "village_slim/eval.json", None)):
        ix = index(path, null)
        for n in (200, 100):
            for st in ("uihs", "unsl"):
                v = [r[KEY] for (nn, _, kind, s), d in ix.items() if nn == n and s == st
                     for r in d.values()]
                print(f"{path} n {n} {st}: max power {max(v):.2f}, median {sorted(v)[len(v)//2]:.2f}")


if __name__ == "__main__":
    ROOT = pathlib.Path(sys.argv[1])
    slim = ROOT / "village_slim/eval.json"
    t1()
    t2()
    present(slim, "T3 village_slim", ("ihs", "nsl", "ihh12", "h12"))
    present(slim, "T3 village_slim", ("ihs", "nsl", "ihh12", "h12"), n=100)
    by_freq(slim)
    unphased_max()
