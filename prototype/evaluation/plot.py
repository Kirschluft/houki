"""Power versus work (research.md 3.1): one point per statistic.

Small multiples, one panel per (demography, rates, size). x: scan
instructions per neutral 2 Mb region (callgrind, mean of the work
replicates, load subtracted; log scale). y: mean power at 1% FPR over the
panel's sweep scenarios, the reference region score of each (SCORE). The
same numbers go to <root>/power_work.csv.

Colours: categorical slots 1-6 of the dataviz reference palette, validated
(light surface: all checks pass; three hues are below 3:1 contrast, so every
point also has its own marker and a direct label in text ink).
"""

from __future__ import annotations

import csv
import pathlib
import statistics

from . import scenarios as S

STATS = ("ihs", "nsl", "uihs", "unsl", "ihh12", "h12")
LABEL = {"ihs": "iHS", "nsl": "nSL", "uihs": "iHS unph.", "unsl": "nSL unph.",
         "ihh12": "iHH12", "h12": "H12"}
COLOUR = dict(zip(STATS, ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")))
MARKER = dict(zip(STATS, ("o", "s", "D", "^", "v", "P")))
# Label offsets (points, horizontal alignment): the unphased pair sit close.
OFFSET = {st: ((6, 3), "left") for st in STATS} | {
    "uihs": ((6, -11), "left"), "unsl": ((-6, 4), "right")}
# The reference region scores (report.DEFAULT, chosen on the msprime grid).
SCORE = {st: "frac2@250kb" for st in STATS} | {"h12": "max@250kb"}
FPR = "0.01"  # report.FPR
SURFACE = "#fcfcfb"
INK = "#1f1f1e"
MUTED = "#6b6a64"
GRID = "#e4e3de"


def table(root: pathlib.Path) -> list[dict]:
    met = list(csv.DictReader(open(root / "metrics.csv")))
    ins = list(csv.DictReader(open(root / "work_instructions.csv")))
    rows = []
    for null in [sc for sc in S.grid() if sc.is_neutral]:
        combo = null.name.removesuffix("-neutral")
        for st in STATS:
            p = [float(r["power"]) for r in met
                 if r["null"] == null.name and r["stat"] == st and r["score"] == SCORE[st]
                 and r["fpr"] == FPR and r["scenario"] != null.name]
            w = [int(r["scan_instructions"]) for r in ins if r["null"] == null.name and r["stat"] == st]
            rows.append({"combo": combo, "stat": st, "score": SCORE[st], "fpr": FPR,
                         "mean_power": statistics.mean(p), "sweeps": len(p),
                         "scan_ginstr": statistics.mean(w) / 1e9})
    return rows


def plot(root: pathlib.Path) -> pathlib.Path:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker  # noqa: F401

    rows = table(root)
    with (root / "power_work.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    combos = [f"{d}-{r}-n{n}" for d in S.DEMOGRAPHIES for r in S.RATES for n in S.SIZES]
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
    fig, axes = plt.subplots(2, 4, figsize=(15, 7.5), sharey=True, facecolor=SURFACE)
    for ax, combo in zip(axes.flat, combos):
        ax.set_facecolor(SURFACE)
        ax.grid(True, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        pts = {r["stat"]: r for r in rows if r["combo"] == combo}
        for st in STATS:
            r = pts[st]
            ax.scatter(r["scan_ginstr"], r["mean_power"], s=70, color=COLOUR[st],
                       marker=MARKER[st], edgecolor=SURFACE, linewidth=2, zorder=3)
            (dx, dy), ha = OFFSET[st]
            ax.annotate(LABEL[st], (r["scan_ginstr"], r["mean_power"]), xytext=(dx, dy),
                        textcoords="offset points", fontsize=8, color=INK, ha=ha)
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        lo, hi = ax.get_xlim()
        ax.set_xlim(lo / 1.3, hi * 1.6)
        ax.set_ylim(0, 1.05)
        ax.set_title(combo.replace("-", "  ·  "), fontsize=9, color=INK)
    for ax in axes[-1]:
        ax.set_xlabel("scan instructions per neutral 2 Mb (G, log)")
    for ax in axes[:, 0]:
        ax.set_ylabel(f"mean power at {float(FPR):.0%} FPR\n(16 sweep scenarios)")
    handles = [plt.Line2D([], [], linestyle="", marker=MARKER[s], color=COLOUR[s], markersize=8,
                          label=LABEL[s]) for s in STATS]
    fig.legend(handles=handles, loc="upper center", ncol=6, frameon=False,
               bbox_to_anchor=(0.5, 1.0))
    fig.suptitle("Power versus work of the reference statistics", y=1.04, fontsize=11)
    fig.tight_layout()
    out = root / "power_work.png"
    fig.savefig(out, dpi=130, bbox_inches="tight", facecolor=SURFACE)
    return out
