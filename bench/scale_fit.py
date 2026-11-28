#!/usr/bin/env python3
"""Read the scaling grid and report the cost model's terms (docs/benchmarks.md,
"One million haplotypes", for the results).

The model, per direction and per statistic:

    T ~= n.[ c1.M + c2.rho.D_eff(M) ]

with n sites kept, rho = n/L the density and D_eff the distance a curve
reaches. houki's counters give two of these exactly, machine-agnostically:

    pbwt_updates    = 2n (one update per site per direction)
    core_site_evals = sum_k A(k) = 2.n.rho.D_eff

so D_eff is *measured*, not fitted:  D_eff = core_site_evals.L / (2 n^2).

Timing (phase d, one statistic at a time) then fits the two constants on
each axis:

    length axis  (rho fixed): T linear in n; the slope is the whole bracket.
    density axis (L fixed):   T = alpha.n + beta.n^2, alpha = c1.M,
                              beta = c2.D_eff/L.

nSL is the control: its curves end at a fixed site count, so it has no D
and its evals per site must not move with density.

    .venv/bin/python -I bench/scale_fit.py [--out bench/results/scale]
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re

REPO = pathlib.Path(__file__).resolve().parent.parent


def parse_cell(name: str):
    m = re.fullmatch(r"m(\d+)_l([\d.]+)_u([\d.]+)", name)
    if not m:
        return None
    return int(m.group(1)), float(m.group(2)), float(m.group(3))


def median(xs):
    xs = sorted(xs)
    n = len(xs)
    return None if not n else (xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2)


def fit(x, y, powers):
    """Least squares of y on the given powers of x, no constant term."""
    import numpy as np

    a = np.vstack([np.asarray(x, float) ** p for p in powers]).T
    coef, *_ = np.linalg.lstsq(a, np.asarray(y, float), rcond=None)
    pred = a @ coef
    yy = np.asarray(y, float)
    ss = float(((yy - pred) ** 2).sum())
    tot = float(((yy - yy.mean()) ** 2).sum())
    return list(map(float, coef)), (1 - ss / tot if tot else float("nan"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=pathlib.Path, default=REPO / "bench/results/scale")
    ap.add_argument("--max-extend", type=float, default=1e6, help="bp, to flag capped cells")
    a = ap.parse_args()
    work = json.loads((a.out / "scale_work.json").read_text()) if (a.out / "scale_work.json").exists() else {}
    res = json.loads((a.out / "scale.json").read_text()) if (a.out / "scale.json").exists() else {}

    # Per (stat, cell): counters, n, density, D_eff, and times.
    rows = {}
    for key, v in work.items():
        stat, _, name = key.partition("/")
        c = v.get("counters")
        cell = parse_cell(name)
        if not c or not cell:
            continue
        m, length_mb, u = cell
        n = c["pbwt_updates"] / 2
        rho = n / length_mb
        d_eff = c["core_site_evals"] * length_mb * 1e6 / (2 * n * n) if n else None
        rows[(stat, name)] = {
            "M": m, "L": length_mb, "mu": u, "n": n, "rho": rho,
            "evals": c["core_site_evals"], "families": c["families_walked"],
            "evals_per_site": c["core_site_evals"] / (2 * n) if n else None,
            "D_eff_kb": d_eff / 1e3 if d_eff else None,
        }
    for key, v in res.items():
        tool, name, t, _ = key.split("/")
        if not tool.startswith("houki-") or t != "t1" or not v.get("stages"):
            continue
        r = rows.get((tool[6:], name))
        if r is not None:
            r.setdefault("scan", []).append(v["stages"]["scan"])
            r.setdefault("load", []).append(v["stages"]["load"])
            r.setdefault("rss", []).append(v["maxrss_mib"])

    def val(r, k):
        return median(r.get(k) or []) if r.get(k) else None

    print("## Cells (counters exact; scan the median of phase d, 1 thread)\n")
    print("| stat | M | L Mb | mu | n | rho /Mb | evals/site | D_eff kb | scan s | us/site | RSS MiB |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for (stat, name), r in sorted(rows.items(), key=lambda kv: (kv[0][0], kv[1]["M"], kv[1]["L"], kv[1]["mu"])):
        scan = val(r, "scan")
        cap = " *" if r["D_eff_kb"] and r["D_eff_kb"] * 1e3 > 0.9 * a.max_extend else ""
        print(f"| {stat} | {r['M']} | {r['L']:g} | {r['mu']:g} | {r['n']:.0f} | {r['rho']:.0f} "
              f"| {r['evals_per_site']:.1f} | {r['D_eff_kb']:.1f}{cap} "
              f"| {scan:.2f} | {scan / r['n'] * 1e6:.1f} | {val(r, 'rss'):.0f} |"
              if scan else
              f"| {stat} | {r['M']} | {r['L']:g} | {r['mu']:g} | {r['n']:.0f} | {r['rho']:.0f} "
              f"| {r['evals_per_site']:.1f} | {r['D_eff_kb']:.1f}{cap} | - | - | - |")
    print("\n`*` D_eff within 10% of --max-extend: the density term is capped, "
          "so the cell must be left out of the quadratic fit.")

    print("\n## D_eff(M) at mu x1, L 10 Mb (the hypothesis: D falls and saturates)\n")
    print("| stat | M | D_eff kb | evals/site |")
    print("|---|---|---|---|")
    for stat in ("ihs", "nsl"):
        for m in (10_000, 100_000, 1_000_000):
            r = rows.get((stat, f"m{m}_l10_u1"))
            if r:
                print(f"| {stat} | {m} | {r['D_eff_kb']:.1f} | {r['evals_per_site']:.1f} |")

    for stat in ("ihs", "nsl"):
        print(f"\n## {stat}: length axis (rho fixed), T = slope.n\n")
        print("| M | cells | slope us/site | R2 |")
        print("|---|---|---|---|")
        for m in (10_000, 100_000, 1_000_000):
            pts = [(r["n"], val(r, "scan")) for (s, nm), r in rows.items()
                   if s == stat and r["M"] == m and r["mu"] == 1 and val(r, "scan")]
            if len(pts) >= 2:
                (slope,), r2 = fit([p[0] for p in pts], [p[1] for p in pts], [1])
                print(f"| {m} | {len(pts)} | {slope * 1e6:.2f} | {r2:.4f} |")

        print(f"\n## {stat}: density axis (L 10 Mb), T = alpha.n + beta.n^2\n")
        print("| M | cells | alpha us/site (= c1.M) | beta ps/site^2 | R2 | beta share at mu x1 |")
        print("|---|---|---|---|---|---|")
        for m in (10_000, 100_000, 1_000_000):
            pts = [(r["n"], val(r, "scan")) for (s, nm), r in rows.items()
                   if s == stat and r["M"] == m and r["L"] == 10 and val(r, "scan")]
            if len(pts) >= 3:
                (alpha, beta), r2 = fit([p[0] for p in pts], [p[1] for p in pts], [1, 2])
                base = rows.get((stat, f"m{m}_l10_u1"))
                share = (beta * base["n"] / (alpha + beta * base["n"])) if base else float("nan")
                print(f"| {m} | {len(pts)} | {alpha * 1e6:.2f} | {beta * 1e12:.2f} | {r2:.4f} | {share:.2f} |")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
