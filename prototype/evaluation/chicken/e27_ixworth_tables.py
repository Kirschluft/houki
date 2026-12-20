#!/usr/bin/env python3
"""Tables of the flock's grid of e27.py (grid "ixworth", docs/research.md
3.36): outcomes per case, power per case and statistic against the flock's
own null, what the misspecified nulls cost (the FPR of that null under each
one's normalisation and threshold, and the power under them), power by
final frequency, simulation cost.

    python3 -I prototype/evaluation/chicken/e27_ixworth_tables.py EVAL

EVAL is ixworth/eval.json. Power at 1% FPR within 0.25 reach (KEY); two
values r/mu 11/52, one where they agree. XP statistics against DOM; the
same against GGS as <stat>_ggs.
"""

import json
import sys
from collections import defaultdict

ONE = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")
XP = ("xpehh", "xpnsl", "rsb", "uxpehh", "uxpnsl", "ursb")
XP_GGS = tuple(f"{st}_ggs" for st in XP)
R = (11, 52)
CASES = (("strain", "one strain"), ("breed", "the breed"), ("bonn", "Bonn"))
KEY = "power@0.25"
FPR_KEY = "fpr@0.25"
N2 = 35  # Bonn's breeders: s = 2Ns / (2 N2)
MISNULLS = (("village", "village null (DOM's history)"), ("line", "line of 200 for 50 generations"),
            ("const", "constant size with the panel's diversity"))


def fmt(x):
    from decimal import Decimal, ROUND_HALF_UP
    s = str(Decimal(repr(round(x, 6))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    return "1" if s == "1.00" else ("0" if s == "0.00" else s.lstrip("0"))


def pair(vals):
    f = [fmt(v) if v is not None else "-" for v in vals]
    return f[0] if len(set(f)) == 1 else "/".join(f)


def case_of(kind):
    return next(c for c, _ in CASES if kind.split("-slim")[0].endswith(c))


def index(rows, null):
    """(case, s, stat) -> {r_mu: row}"""
    out = defaultdict(dict)
    for r in rows:
        if r["null"] == null:
            out[(case_of(r["kind"]), round(r["two_ns"] / (2 * N2), 3), r["stat"])][int(r["r_mu"])] = r
    return out


def cell_keys(ix):
    order = {c: i for i, (c, _) in enumerate(CASES)}
    return sorted({k[:2] for k in ix}, key=lambda k: (order[k[0]], k[1]))


def table(title, ix, stats, key=KEY):
    print(f"\n{title}\n")
    print("| case | s | " + " | ".join(stats) + " |")
    print("|---|---|" + "---|" * len(stats))
    for case, s in cell_keys(ix):
        vals = [pair([ix[(case, s, st)].get(r, {}).get(key) for r in R]) if (case, s, st) in ix else "-"
                for st in stats]
        print(f"| {dict(CASES)[case]} | {s:g} | " + " | ".join(vals) + " |")


def main(path):
    rows = json.loads(open(path).read())
    own = index(rows, "ixworth")
    print("Outcomes (r/mu 11/52): final frequency in Bonn 10/50/90%, share fixed, frequency when "
          "selection starts 10/50/90%, restarts per replicate")
    print("\n| case | s | final | fixed | at start | restarts |\n|---|---|---|---|---|---|")
    for case, s in cell_keys(own):
        rr = [own[(case, s, "ihs")][r] for r in R if r in own[(case, s, "ihs")]]
        q = lambda k: " ".join(pair([x[k][i] for x in rr]) for i in range(3))  # noqa: E731
        print(f"| {dict(CASES)[case]} | {s:g} | {q('freq_q')} | {pair([x['fixed'] for x in rr])} | "
              f"{q('freq0_q') if 'freq0_q' in rr[0] else '-'} | {pair([x['restarts_mean'] for x in rr])} |")
    table("Power at 1% FPR, the flock's own null, one-population statistics", own, ONE)
    table("Power at 1% FPR, the flock's own null, XP against DOM", own, XP)
    table("Power at 1% FPR, the flock's own null, XP against GGS", own, XP_GGS)
    for null, name in MISNULLS:
        mis = index(rows, null)
        if not mis:
            continue
        stats = [st for st in ONE + XP + XP_GGS if any(k[2] == st for k in mis)]
        print(f"\nFPR of the flock's null under the {name} (per statistic, r/mu 11/52; one row "
              "per null: the same for every case)\n")
        k0 = cell_keys(mis)[0]
        print("| " + " | ".join(stats) + " |\n|" + "---|" * len(stats))
        print("| " + " | ".join(pair([mis[(*k0, st)].get(r, {}).get(FPR_KEY) for r in R]) for st in stats) + " |")
        table(f"Power at 1% FPR under the {name}", mis, stats)
    print("\nPower by final frequency (iHS, nSL, iHH12, XP-EHH; r/mu 11): n, power")
    print("\n| case | s | bin | n | ihs | nsl | ihh12 | xpehh |\n|---|---|---|---|---|---|---|---|")
    for case, s in cell_keys(own):
        bins = own[(case, s, "ihs")].get(11, {}).get("by_freq", {})
        for b, v in bins.items():
            vals = [fmt(own[(case, s, st)][11]["by_freq"].get(b, {}).get(KEY, float("nan")))
                    for st in ("ihs", "nsl", "ihh12", "xpehh")]
            print(f"| {dict(CASES)[case]} | {s:g} | {b} | {v['n']} | " + " | ".join(vals) + " |")
    print("\nSimulation seconds per replicate (median), sweep cells and null, r/mu 11/52")
    sims = defaultdict(list)
    for r in rows:
        if r["null"] == "ixworth" and r["stat"] == "ihs":
            sims[int(r["r_mu"])].append(r["sim_s_sweep"])
            sims[f"null{int(r['r_mu'])}"] = [r["sim_s_null"]]
    print(" ".join(f"{k}: {sorted(v)[len(v) // 2]:.0f}" for k, v in sims.items()))


if __name__ == "__main__":
    main(sys.argv[1])
