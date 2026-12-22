"""From how rare a minor allele on is the neutral tail of unphased iHS and nSL
inflated, and in which unit is that the same at every panel size?

`stored` repeats the measure of docs/research.md 3.35, Table 69
(e27_minor_count.py, one cell) on every neutral cell of e27's stored grids
that has chunks on disk. ROOT is a grid's root, named as the grid is
(GRIDS: village, village_slim, ixworth).

The loci are classed along three axes (AXES), for a panel of m haplotypes and
a locus with mac copies of the minor allele:
- count: mac, Table 69's classes;
- maf: mac / m;
- hom: h = mac^2 / (2 m), the minor homozygotes expected under Hardy-Weinberg
  among the m / 2 individuals. It is the expectation: the chunks hold no
  genotypes.
Every class includes its lower end and excludes its upper one.

Per null, statistic, axis and class: the loci, their share of the null's
scored loci, the 99.9% and 99.99% quantiles of |z| and the share of loci with
|z| >= 4. Each statistic is normalised over its own loci (e27.signal, the null
standing for itself), in frequency bins. A locus without a z counts nowhere,
and a class of fewer than MIN_LOCI loci has no quantile and no share of
|z| >= 4.

The floor is where an unphased statistic's tail is no longer inflated against
its phased partner's (PARTNER), which has no such tail. A class's `ratio` is
the unphased 99.99% quantile over the phased one, where both exist. `floor` is
the lowest class with a ratio such that it and every higher class with a ratio
have one of at most INFLATION; there is none if the highest ratio is above it
or the partner is absent. `floor_lower` is that class's lower end in the axis's
unit, `floor_count` and `floor_maf` the count and frequency it means at the
null's panel size, and `share_below` the share of the unphased statistic's
scored loci under it.

`agreement` sets the floors of one history (history, rate, 2Ns and simulator)
side by side for its panel sizes, per axis and statistic: `agree` says whether
they are the same class, and nothing where a size has no floor or there is only
one.

`summary` holds, per axis, unphased statistic and panel size, the median and
range of the ratio in each class over the nulls. At each limit of INFLATIONS it
also counts the histories whose panel sizes have the same floor class. It holds
the median and range of the 99.99% quantile in the same way for all four
statistics. Per statistic and panel size it counts the quantiles outside BAND in
the classes of the count axis from 10 copies up.

The floor as --maf (new scans). `cells` filters e27's grids: the village at
r/mu 11 and 2Ns 3,000 (a complete sweep, one to 50%, one from 1%, the null) and
its SLiM sweeps at 2Ns 1,000 arisen 3,000 and 12,000 generations ago with their
null, each at 100 and 200 haplotypes; --flock adds settings_axis.py's three
flock cells. Every setting reads the same simulated replicates. SETTINGS: the
default (--maf 0.05) and floors at 1, 2 and 4 expected minor homozygotes, each
passed as --maf (c - 0.5) / m for the floor's c copies among m haplotypes. A
setting whose smallest kept count is the default's reads the default's scan
(`source`). From about 800 haplotypes up a floor can lie below the default's
count, and its --maf then lowers the filter; no cell here is that large. For
every replicate of a null cell the chunk also holds, per locus
of each default scan, the minor homozygotes observed among the panel's
individuals (<stat>@default.hom).

`homs` stores the same for the other cells: it simulates each replicate of
their chunks again, as `run` did, and writes the chunk's side file
r<first>-<last>.hom.npz. It runs no scan, stops at a replicate whose sites or
allele counts are not the stored ones, and skips side files on disk. `eval`
needs them.

`eval`: power at 1% FPR and the paired differences as in settings_axis.py
(region scores, bootstrap over sweep and null replicates that fits the bins
again). Per floor two forms: the scan with --maf, and the screen, which drops
the default scan's loci under the floor before the bins are fitted, in the null
and the sweep alike. Two further forms read the default scan and its
observed homozygotes, in the null and the sweep alike: "pairs" drops the loci
under the P3 setting's floor of expected h that have at least PAIRS minor
homozygotes, and "classes" keeps every locus and normalises each class of
HOM_GROUPS apart, in frequency bins. Their differences are to the default, to
--maf and to the screen at the P3 setting's floor. The floor measure of `stored` is repeated on each null's
default scan, classed by the observed homozygotes (OBSERVED; where both alleles
have half, those of allele 1) and by the expected h. The observed classing is
also given apart for the loci under the P3 setting's floor of expected h and
for those from it up.

Rule (P3), on the unphased statistics with --maf, per floor, for each history
and over all of them: every sweep counts. A verdict names the sweep of the
largest gain; it holds if at least one sweep gains at least GAIN power with an
interval that excludes 0 and none loses more than LOSS. A loss is judged on the
difference itself, whatever its interval. The prediction is P3_SETTING's
verdict over all histories.

Run from the repository root with nix develop:
    python -m prototype.evaluation.chicken.minor_count stored OUT ROOT [ROOT ...]
writes OUT/stored.json and OUT/stored.md. --grid NAME takes every ROOT as that
grid's, whatever its directory is called.
    python -m prototype.evaluation.chicken.minor_count cells
    python -m prototype.evaluation.chicken.minor_count run ROOT BINARY JOBS
        [--reps 200] [--null-reps 500] [--chunk 5]
    python -m prototype.evaluation.chicken.minor_count cost ROOT [--jobs 22]
        [--reps 200] [--null-reps 500]
    python -m prototype.evaluation.chicken.minor_count check ROOT REFROOT
    python -m prototype.evaluation.chicken.minor_count homs ROOT JOBS
    python -m prototype.evaluation.chicken.minor_count eval ROOT [--jobs 4]
        [--boots 2000]
Each of the last six takes --flock. run resumes: a chunk on disk is skipped.
The manifest lists the flock's cells too, so they can be added to a ROOT later.
eval writes ROOT/eval.json and ROOT/eval.md.

On the public files. `real` scans both of analyses.REAL_PANELS with unphased
iHS and nSL at every setting of SETTINGS, the floors at the counts of the
file's haplotypes, and reports per statistic the loci, the default's loci
under each floor, the share of |z| >= 2, 3 and 4 beside a standard normal's,
the rank correlation of the scores with the default's, how many of the
default's top 1% windows stay and on how many of the chromosomes where the
default scores a locus the scan scores at least 1,000. `homozygotes` counts,
over one chromosome of a VCF, the individuals homozygous for the rarer allele
per locus, beside Hardy-Weinberg's expectation at each class's lower end. Rows
at a repeated position and rows with a genotype other than two alleles of 0
and 1 are skipped. Both need bcftools.
    python -m prototype.evaluation.chicken.minor_count real OUT BINARY [--threads 8]
    python -m prototype.evaluation.chicken.minor_count homozygotes OUT VCF [--chrom NAME]
write OUT/real.json and OUT/real.md, OUT/homozygotes.json and
OUT/homozygotes.md. real resumes: a scan with its window files is skipped.
"""

from __future__ import annotations

import os

# Before numpy is imported: one thread.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import argparse  # noqa: E402
import dataclasses  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import pathlib  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
import zlib  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .. import analyses as N  # noqa: E402
from .. import run as R  # noqa: E402
from .. import tables as T  # noqa: E402
from . import e27 as E  # noqa: E402
from . import settings_axis as A  # noqa: E402

STATS = ("uihs", "unsl", "ihs", "nsl")
NAMES = {"uihs": "unphased iHS", "unsl": "unphased nSL", "ihs": "iHS", "nsl": "nSL"}
PARTNER = {"uihs": "ihs", "unsl": "nsl"}
GRIDS = {"village": E.village_cells, "village_slim": E.village_slim_cells, "ixworth": E.ixworth_cells}
INF = float("inf")
# The classes [lo, hi) of each axis.
AXES = {
    "count": ((5, 10), (10, 15), (15, 20), (20, 30), (30, 50), (50, INF)),
    "maf": ((0.05, 0.075), (0.075, 0.1), (0.1, 0.125), (0.125, 0.15), (0.15, 0.2), (0.2, 0.3), (0.3, INF)),
    "hom": ((0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 8), (8, INF)),
}
COLUMNS = {"count": "minor copies", "maf": "MAF", "hom": "h"}
MIN_LOCI = 1_000
QUANTILES = {"q999": 0.999, "q9999": 0.9999}
TAIL = 4.0
INFLATION = 1.2
# The limits at which the agreement between panel sizes is counted.
INFLATIONS = (1.1, 1.2, 1.3, 1.4, 1.5)
# The range inside which a 99.99% quantile of |z| counts as having no heavy tail.
BAND = (3.5, 4.6)


def class_name(axis: str, lo: float, hi: float) -> str:
    if hi == INF:
        return f"{lo:g}+"
    if axis == "count" and hi - lo == 1:
        return f"{lo:g}"
    return f"{lo}-{hi - 1}" if axis == "count" else f"{lo:g}-{hi:g}"


def values(axis: str, mac: np.ndarray, n_hap: int) -> np.ndarray:
    """A locus's place on an axis."""
    mac = mac.astype(np.float64)
    return {"count": mac, "maf": mac / n_hap, "hom": mac * mac / (2 * n_hap)}[axis]


def floor_units(axis: str, lower: float, n_hap: int) -> tuple[int, float]:
    """(minor copies, MAF) of a floor at `lower` on an axis: the fewest copies
    that reach it, and for the frequency axis the frequency itself."""
    copies = {"count": lower, "maf": lower * n_hap, "hom": math.sqrt(2 * n_hap * lower)}[axis]
    # 0.15 x 100 is a little above 15.
    count = math.ceil(copies - 1e-9)
    return count, lower if axis == "maf" else count / n_hap


def history(c: E.Cell) -> str:
    """A null's history, rate, simulator and, where the region's length is
    set by it, 2Ns: what its panel sizes share."""
    name = {"ixworth": "flock", "line": f"line of {c.ne}", "village_line": "village, line layout",
            "const_line": f"constant {c.ne:,}", "const400k": "constant 400,000",
            "village_gf": "village with gene flow"}.get(c.history, c.history)
    if c.history == "village" and c.q:
        name += " (SLiM)"
    return f"{name}, r/mu {c.r_mu:g}" + (f", 2Ns {c.two_ns:g}" if c.two_ns else "")


def label(c: E.Cell) -> str:
    return f"{history(c)}, {c.n_hap} haplotypes"


def chunks(root: pathlib.Path, c: E.Cell) -> list[pathlib.Path]:
    # Not the glob r*.npz: that takes the side files of `homs` too.
    return [p for _, _, p in A.chunks(root, c)]


def stored_cells(root: pathlib.Path, grid: str | None = None) -> tuple[list[E.Cell], list[str]]:
    """The neutral cells of `grid` (by default the one `root` is named after)
    with chunks under `root`, and the names of those without."""
    grid = grid or root.resolve().name
    if grid not in GRIDS:
        raise SystemExit(f"{root}: not a root of a grid ({', '.join(GRIDS)})")
    neutral = [c for c in GRIDS[grid]() if c.neutral]
    have = [c for c in neutral if chunks(root, c)]
    if not have:
        raise SystemExit(f"{root}: no chunks of any neutral cell of {grid}")
    return have, [c.name for c in neutral if c not in have]


def scored(root: pathlib.Path, c: E.Cell, st: str) -> tuple[np.ndarray, np.ndarray] | None:
    """(|z|, minor-allele count) of every locus of a null, or None if its
    chunks do not hold the statistic. Reads that statistic's two arrays only:
    the flock's chunks hold many more."""
    dac, score = [], []
    for path in chunks(root, c):
        with np.load(path) as z:
            if f"{st}.score" not in z.files:
                return None
            dac.append(z[f"{st}.dac"])
            score.append(z[f"{st}.score"])
    d = {"dac": np.concatenate(dac), "score": np.concatenate(score)}
    mac = d["dac"].astype(np.int64)
    return np.abs(E.signal(st, d, d, c.n_hap)), np.minimum(mac, c.n_hap - mac)


def tail(z: np.ndarray, mac: np.ndarray, n_hap: int) -> dict:
    """The number of loci with a z, and per axis and class their number,
    share, quantiles and share of |z| >= TAIL."""
    ok = np.isfinite(z)
    z, mac = z[ok], mac[ok]
    out = {"scored": len(z)}
    for axis, classes in AXES.items():
        out[axis] = {"classes": class_rows(values(axis, mac, n_hap), z, classes)}
    return out


def class_rows(v: np.ndarray, z: np.ndarray, classes) -> list[dict]:
    """Per class [lo, hi) of the loci's places v, what `tail` reports."""
    rows = []
    for lo, hi in classes:
        x = z[(v >= lo) & (v < hi)]
        enough = len(x) >= MIN_LOCI
        row = {"loci": len(x), "share": len(x) / len(z) if len(z) else None}
        for key, q in QUANTILES.items():
            row[key] = float(np.quantile(x, q)) if enough else None
        row["frac4"] = float(np.mean(x >= TAIL)) if enough else None
        rows.append(row)
    return rows


def add_ratios(rows: list[dict], partner: list[dict] | None) -> list[float | None]:
    """Gives each class its `ratio` to the partner's and returns them."""
    for r, p in zip(rows, partner or [{"q9999": None}] * len(rows)):
        both = r["q9999"] is not None and p["q9999"] is not None
        r["ratio"] = r["q9999"] / p["q9999"] if both else None
    return [r["ratio"] for r in rows]


def floor(axis: str, ratios: list[float | None], classes=None,
          inflation: float = INFLATION) -> tuple[str | None, float | None]:
    """(class, its lower end) of the floor of an axis's ratios; (None, None)
    if there is none."""
    found = None, None
    for (lo, hi), ratio in zip(reversed(classes or AXES[axis]), reversed(ratios)):
        if ratio is None:
            continue
        if ratio > inflation:
            break
        found = class_name(axis, lo, hi), lo
    return found


def measure(root: pathlib.Path, c: E.Cell) -> dict:
    """{statistic: tail of one null}, the unphased ones with ratios and floors."""
    out, macs = {}, {}
    for st in STATS:
        got = scored(root, c, st)
        if got is not None:
            z, mac = got
            out[st] = tail(z, mac, c.n_hap)
            macs[st] = mac[np.isfinite(z)]
    for st, partner in PARTNER.items():
        if st not in out:
            continue
        for axis in AXES:
            res = out[st][axis]
            ratios = add_ratios(res["classes"], out[partner][axis]["classes"] if partner in out else None)
            name, lower = floor(axis, ratios)
            count, maf = (None, None) if name is None else floor_units(axis, lower, c.n_hap)
            share = None if name is None else float(np.mean(values(axis, macs[st], c.n_hap) < lower))
            res |= {"floor": name, "floor_lower": lower, "floor_count": count, "floor_maf": maf,
                    "share_below": share}
    return out


def agreement(nulls: list[dict], inflation: float | None = None) -> list[dict]:
    """Per axis, unphased statistic and history, the floor class of each
    panel size and whether they are one. The classes are the stored floors, or
    with `inflation` those of the stored ratios at that limit."""

    def floor_class(res, axis):
        if inflation is None:
            return res["floor"]
        return floor(axis, [r["ratio"] for r in res["classes"]], inflation=inflation)[0]

    out = []
    for axis in AXES:
        for st in PARTNER:
            floors: dict[str, dict[int, str | None]] = {}
            for n in nulls:
                if st in n["stats"]:
                    floors.setdefault(n["of"], {})[n["n_hap"]] = floor_class(n["stats"][st][axis], axis)
            for of, by_size in floors.items():
                found = list(by_size.values())
                agree = None if len(found) < 2 or None in found else len(set(found)) == 1
                out.append({"axis": axis, "statistic": st, "history": of,
                            "floors": dict(sorted(by_size.items())), "agree": agree})
    return out


def summary(nulls: list[dict]) -> dict:
    """{"quantiles": per axis, statistic, panel size and class, the median and
    range of the 99.99% quantile over the nulls that have one; "ratios": the
    same of the ratio, for the unphased statistics; "agreement": per limit of
    INFLATIONS, axis and unphased statistic, the histories with a floor at two
    or more panel sizes and those of them whose floors agree; "band": per
    statistic and panel size, the 99.99% quantiles of the count classes from
    10 copies up, and those of them outside BAND}."""
    sizes = sorted({n["n_hap"] for n in nulls})

    def class_values(axis: str, st: str, m: int, key: str) -> list[list[float]]:
        """Per class of the axis, `key` of the nulls of size m that have one."""
        found = [n["stats"][st][axis]["classes"] for n in nulls if n["n_hap"] == m and st in n["stats"]]
        return [[rows[k][key] for rows in found if rows[k][key] is not None] for k in range(len(AXES[axis]))]

    def spread(statistics, key: str) -> list[dict]:
        return [{"axis": axis, "statistic": st, "n_hap": m, "class": class_name(axis, *bounds),
                 "nulls": len(x), "median": float(np.median(x)) if x else None,
                 "min": min(x, default=None), "max": max(x, default=None)}
                for axis, classes in AXES.items() for st in statistics for m in sizes
                for bounds, x in zip(classes, class_values(axis, st, m, key))]

    counts = []
    for limit in INFLATIONS:
        by_history = agreement(nulls, limit)
        for axis in AXES:
            for st in PARTNER:
                agree = [a["agree"] for a in by_history
                         if (a["axis"], a["statistic"]) == (axis, st) and a["agree"] is not None]
                counts.append({"inflation": limit, "axis": axis, "statistic": st,
                               "histories": len(agree), "agree": sum(agree)})
    band = []
    for st in STATS:
        for m in sizes:
            x = [v for (lo, _), found in zip(AXES["count"], class_values("count", st, m, "q9999"))
                 if lo >= 10 for v in found]
            band.append({"statistic": st, "n_hap": m, "values": len(x),
                         "outside": sum(not BAND[0] <= v <= BAND[1] for v in x),
                         "min": min(x, default=None), "max": max(x, default=None)})
    return {"quantiles": spread(STATS, "q9999"), "ratios": spread(PARTNER, "ratio"), "agreement": counts,
            "band": band}


def table(nulls: list[dict]) -> str:
    def num(x, fmt):
        return "-" if x is None else format(x, fmt)

    def floor_cell(res):
        if res.get("floor") is None:
            return "-"
        return f"{res['floor']} (>= {res['floor_count']}, MAF {res['floor_maf']:.3g})"

    out = []
    for axis, classes in AXES.items():
        out += [f"## By {axis}", ""]
        for st in STATS:
            rows = [(n["label"], n["stats"][st][axis]) for n in nulls if st in n["stats"]]
            if not rows:
                continue
            out += [f"**{NAMES[st]}**", "",
                    f"| null | {COLUMNS[axis]} | loci | share | 99.9% | 99.99% | \\|z\\| >= 4 | ratio | floor |",
                    "|---|---|---|---|---|---|---|---|---|"]
            for name, res in rows:
                for k, r in zip(classes, res["classes"]):
                    out.append(f"| {name} | {class_name(axis, *k)} | {r['loci']:,} | {num(r['share'], '.1%')} | "
                               f"{num(r['q999'], '.1f')} | {num(r['q9999'], '.1f')} | "
                               f"{num(r['frac4'], '.3%')} | {num(r.get('ratio'), '.2f')} | {floor_cell(res)} |")
            out.append("")
    sizes = sorted({n["n_hap"] for n in nulls})
    out += ["## Agreement between panel sizes", "",
            "| axis | statistic | history | " + " | ".join(f"{m} hap." for m in sizes) + " | same |",
            "|---" * (len(sizes) + 4) + "|"]
    for a in agreement(nulls):
        found = " | ".join(a["floors"].get(m) or "-" for m in sizes)
        same = {None: "-", True: "yes", False: "no"}[a["agree"]]
        out.append(f"| {a['axis']} | {NAMES[a['statistic']]} | {a['history']} | {found} | {same} |")
    totals = summary(nulls)

    def by_class(title: str, key: str, statistics) -> list[str]:
        """A section of one table per axis from the summary's list `key`."""
        lines = [f"## {title}, over the nulls", ""]
        for axis, classes in AXES.items():
            names = [class_name(axis, *k) for k in classes]
            lines += [f"**{axis}**", "",
                      "| statistic | hap. | nulls | " + " | ".join(names) + " |",
                      "|---" * (len(names) + 3) + "|"]
            for st in statistics:
                for m in sizes:
                    row = [r for r in totals[key] if (r["axis"], r["statistic"], r["n_hap"]) == (axis, st, m)]
                    found = " | ".join("-" if r["median"] is None else
                                       f"{r['median']:.2f} [{r['min']:.2f}, {r['max']:.2f}]" for r in row)
                    lines.append(f"| {NAMES[st]} | {m} | {max(r['nulls'] for r in row)} | {found} |")
            lines.append("")
        return lines

    out += [""] + by_class("99.99% quantile by class", "quantiles", STATS)
    out += by_class("Ratio by class", "ratios", PARTNER)
    out += ["## Agreement by inflation limit", "",
            "| axis | statistic | " + " | ".join(f"{x:g}" for x in INFLATIONS) + " |",
            "|---" * (len(INFLATIONS) + 2) + "|"]
    for axis in AXES:
        for st in PARTNER:
            found = " | ".join(f"{a['agree']}/{a['histories']}" for a in totals["agreement"]
                               if (a["axis"], a["statistic"]) == (axis, st))
            out.append(f"| {axis} | {NAMES[st]} | {found} |")
    out += ["", "## Quantiles outside the band", "",
            "Counted are the 99.99% quantiles of |z| of the count axis's classes from 10 copies up, and as outside "
            f"those below {BAND[0]:g} or above {BAND[1]:g}.", "",
            "| statistic | hap. | values | outside | min | max |",
            "|---|---|---|---|---|---|"]
    for b in totals["band"]:
        out.append(f"| {NAMES[b['statistic']]} | {b['n_hap']} | {b['values']} | {b['outside']} | "
                   f"{num(b['min'], '.2f')} | {num(b['max'], '.2f')} |")
    return "\n".join(out) + "\n"


def stored(out: pathlib.Path, roots: list[pathlib.Path], grid: str | None = None) -> None:
    # Every root is checked before anything is read.
    grids = [(root, *stored_cells(root, grid)) for root in roots]
    nulls, skipped = [], []
    for root, cells, missing in grids:
        for name in missing:
            print(f"skipped, no chunks under {root}: {name}", flush=True)
        skipped += missing
        for c in cells:
            nulls.append({"root": str(root), "name": c.name, "label": label(c), "of": history(c), "history": c.history,
                          "r_mu": c.r_mu, "two_ns": c.two_ns, "n_hap": c.n_hap, "stats": measure(root, c)})
    out.mkdir(parents=True, exist_ok=True)
    (out / "stored.json").write_text(json.dumps({
        "roots": [str(r) for r in roots],
        "axes": {a: [[lo, None if hi == INF else hi] for lo, hi in k] for a, k in AXES.items()},
        "min_loci": MIN_LOCI, "inflation": INFLATION, "skipped": skipped, "nulls": nulls,
        "agreement": agreement(nulls), "inflations": list(INFLATIONS), "summary": summary(nulls)}, indent=1))
    md = table(nulls)
    (out / "stored.md").write_text(md)
    print(md)


# --- the floor as --maf: the design --------------------------------------------


# The floor of each setting in expected minor homozygotes; None is houki's
# default, --maf DEFAULT_MAF.
SETTINGS = {"default": None, "h1": 1, "h2": 2, "h4": 4}
FLOORS = tuple(s for s in SETTINGS if s != "default")
DEFAULT_MAF = 0.05
# The classes of the observed minor homozygotes.
OBSERVED = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 8), (8, INF))
HEADLINE = A.HEADLINE
ZONE = E.REACH_MULTS.index(HEADLINE)
SEED = 20261222
GAIN = 0.10
LOSS = 0.05
P3_SETTING = "h2"
# The form "pairs" drops a locus under the P3 setting's floor whose `hom` is at
# least this.
PAIRS = 2
# The classes of `hom` the form "classes" normalises apart.
HOM_GROUPS = ((0, 1), (1, 2), (2, 3), (3, 4), (4, INF))
# The forms beside the floors', both from the default scan: (form, setting).
HOM_FORMS = (("pairs", P3_SETTING), ("classes", "default"))


def cells(flock: bool = False) -> list[E.Cell]:
    """The sweeps of each history and panel size, then their null."""
    village = [c for c in E.village_cells()
               if c.history == "village" and c.r_mu == 11 and c.two_ns == 3_000
               and (c.neutral or (c.age == 0 and (c.start_freq, c.end_freq) in ((0, 1), (0, 0.5), (0.01, 1))))]
    slim = [c for c in E.village_slim_cells()
            if c.r_mu == 11 and c.two_ns == 1_000 and (c.neutral or c.t_intro in (3_000, 12_000))]
    return village + slim + ([c for c in A.cells() if c.history == "ixworth"] if flock else [])


def sweep_label(c: E.Cell) -> str:
    if not c.neutral and c.history == "village" and c.t_intro:
        return f"arisen {c.t_intro:,}"
    return A.sweep_label(c)


def copies(setting: str, n_hap: int) -> int:
    """The smallest minor-allele count a setting keeps."""
    h = SETTINGS[setting]
    if h is None:
        # houki's rule (src/panel.rs): a locus goes where minor / m < maf.
        return next(c for c in range(n_hap + 1) if not c / n_hap < DEFAULT_MAF)
    return floor_units("hom", h, n_hap)[0]


def source(setting: str, n_hap: int) -> str:
    """The setting whose scan holds `setting`'s scores: the first that keeps
    the same counts."""
    return next(s for s in SETTINGS if copies(s, n_hap) == copies(setting, n_hap))


def flags(setting: str, n_hap: int) -> list[str]:
    if SETTINGS[setting] is None:
        return []
    return ["--maf", str((copies(setting, n_hap) - 0.5) / n_hap)]


def scans(c: E.Cell) -> dict[str, list[str]]:
    """The scans of a cell: stored name <stat>@<setting> to houki's options."""
    return {f"{st}@{s}": flags(s, c.n_hap) for st in STATS for s in SETTINGS if source(s, c.n_hap) == s}


# --- the run -------------------------------------------------------------------


def minor_homozygotes(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per locus of a (loci, haplotypes) matrix of 0 and 1, haplotypes 2i and
    2i + 1 being individual i: the count of allele 1 and the individuals
    homozygous for the rarer allele (allele 1 where both have half)."""
    alt = g.sum(axis=1, dtype=np.int64)
    pairs = g[:, 0::2] + g[:, 1::2]
    hom = np.where(2 * alt <= g.shape[1], (pairs == 2).sum(axis=1), (pairs == 0).sum(axis=1))
    return alt, hom.astype(np.int32)


def observed_homozygotes(ts, n_hap: int, pos: np.ndarray, dac: np.ndarray) -> np.ndarray:
    """minor_homozygotes of the scanned loci, at the VCF positions `pos`
    (the tree sequence's plus one), among the panel's individuals."""
    nodes = np.concatenate([ts.individual(i).nodes for i in range(n_hap // 2)])
    at = np.rint(ts.tables.sites.position).astype(np.int64) + 1
    pos = np.asarray(pos).astype(np.int64)
    i = np.minimum(np.searchsorted(at, pos), len(at) - 1)
    if not np.array_equal(at[i], pos):
        raise ValueError("a scanned position is no site of the simulation")
    alt, hom = minor_homozygotes(ts.genotype_matrix(samples=nodes)[i])
    if not np.array_equal(alt, np.asarray(dac).astype(np.int64)):
        raise ValueError("the genotypes' allele counts are not the scan's")
    return hom


def replicate_panel(c: E.Cell, rep: int):
    """A replicate's panel as a tree sequence, SLiM's info and the seconds the
    simulation took."""
    top = E.simulated_cell(c)
    ts, info, t_sim = E.simulate_replicate(top, rep)
    return E.line_panel(ts, top.n_hap, c.n_hap), info, t_sim


def run_replicate(binary: str, c: E.Cell, rep: int) -> dict:
    """One simulation, then every scan of the cell on its VCF."""
    t0 = A.cpu_seconds()
    ts, info, t_sim = replicate_panel(c, rep)
    t1 = A.cpu_seconds()
    todo = scans(c)
    out = E.scan_replicate(binary, c, ts, info, t_sim, tuple(todo), todo)
    if c.neutral:
        for st in STATS:
            d = out[f"{st}@default"]
            d["hom"] = observed_homozygotes(ts, c.n_hap, d["pos"], d["dac"])
    return out | {"cpu_sim": t1 - t0, "cpu_scan": A.cpu_seconds() - t1, "peak_gb": A.peak_gb()}


def run_chunk(binary: str, c: E.Cell, first: int, last: int, path: str) -> None:
    rows = []
    for r in range(first, last):
        try:
            rows.append(run_replicate(binary, c, r))
        except Exception as e:
            raise RuntimeError(f"{c.name}, replicate {r}: {type(e).__name__}: {e}") from e
    if not c.neutral:
        E.write_chunk(rows, first, last, path, tuple(scans(c)), A.COSTS)
        return
    # e27 writes the columns it knows: the homozygotes are added before the
    # chunk takes its name, so that a chunk on disk is complete.
    path = pathlib.Path(path)
    part = path.with_name("part-" + path.name)
    E.write_chunk(rows, first, last, str(part), tuple(scans(c)), A.COSTS)
    arrays = R.load_chunk(part)
    for st in STATS:
        arrays[f"{st}@default.hom"] = np.concatenate([r[f"{st}@default"]["hom"] for r in rows])
    np.savez(part, **arrays)
    os.replace(part, path)


def claim(root: pathlib.Path, binary: str, chunk: int) -> None:
    """Writes the root's manifest, once. A later run must agree with it. It
    lists every cell, the flock's too, whether or not this run takes them."""
    every = cells(flock=True)
    m = R.manifest(binary, {
        "chunk": chunk,
        "scans": {c.name: scans(c) for c in every},
        "same_scan": {c.name: {s: source(s, c.n_hap) for s in SETTINGS if source(s, c.n_hap) != s}
                      for c in every},
        "cells": [dataclasses.asdict(c) | {"name": c.name, "length": c.length, "reach": c.reach}
                  for c in every]})
    root.mkdir(parents=True, exist_ok=True)
    path = root / "manifest.json"
    if not path.exists():
        with path.open("x") as f:
            f.write(json.dumps(m, indent=1) + "\n")
        return
    old = json.loads(path.read_text())
    for k in ("binary_sha256", "msprime", "chunk", "scans"):
        if old[k] != m[k]:
            raise SystemExit(f"error: {path} was written with another {k}; use another ROOT")


def run(root: pathlib.Path, binary: str, jobs: int, reps: int, null_reps: int, chunk: int,
        todo: list[E.Cell] | None = None) -> None:
    todo = todo or cells()
    claim(root, binary, chunk)
    tasks = A.plan(root, todo, reps, null_reps, chunk)
    print(f"{len(tasks)} chunks to run, {jobs} jobs", flush=True)
    failed = []
    with ProcessPoolExecutor(jobs) as ex:
        futs = {ex.submit(run_chunk, binary, c, f, l, str(E.chunk_path(root, c, f, l))): (c, f, l)
                for c, f, l in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            c, f, l = futs[fut]
            if e := fut.exception():
                failed.append(f"{c.name} r{f:05d}-{l:05d}")
                print(f"FAILED {failed[-1]}: {e}", file=sys.stderr, flush=True)
                if len(failed) == A.MAX_FAILED:
                    ex.shutdown(cancel_futures=True)
                    break
            else:
                print(f"{i}/{len(tasks)} {c.name} r{f:05d}-{l:05d}", flush=True)
    if failed:
        raise SystemExit("error: chunks without a result (run again to retry them): " + ", ".join(failed))
    print("DONE", flush=True)


def hom_path(chunk: pathlib.Path) -> pathlib.Path:
    """The side file of a chunk, which A.chunks does not take for one."""
    return chunk.with_suffix(".hom.npz")


def hom_chunk(c: E.Cell, first: int, last: int, path: pathlib.Path) -> None:
    """The side file of one chunk: <stat>@default.hom, a number per locus of
    the chunk, its replicates one after another."""
    with np.load(path) as z:
        stored = {st: A.part(z, f"{st}@default") for st in STATS}
    found: dict[str, list] = {st: [] for st in STATS}
    for i, r in enumerate(range(first, last)):
        try:
            ts = replicate_panel(c, r)[0]
            for st, d in stored.items():
                cut = slice(d["offsets"][i], d["offsets"][i + 1])
                found[st].append(observed_homozygotes(ts, c.n_hap, d["pos"][cut], d["dac"][cut]))
        except Exception as e:
            raise RuntimeError(f"{c.name}, replicate {r}: {type(e).__name__}: {e}") from e
    side = hom_path(path)
    part = side.with_name("part-" + side.name)
    np.savez(part, **{f"{st}@default.hom": np.concatenate(v) for st, v in found.items()})
    os.replace(part, side)


def homs(root: pathlib.Path, jobs: int, todo: list[E.Cell] | None = None) -> None:
    """The side files not on disk, of the chunks of every cell but the nulls."""
    tasks = [(c, f, l, p) for c in todo or cells() if not c.neutral
             for f, l, p in A.chunks(root, c) if not hom_path(p).exists()]
    print(f"{len(tasks)} chunks to run, {jobs} jobs", flush=True)
    with ProcessPoolExecutor(jobs) as ex:
        futs = {ex.submit(hom_chunk, *t): t for t in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            c, f, l, _ = futs[fut]
            if e := fut.exception():
                ex.shutdown(cancel_futures=True)
                raise SystemExit(f"error: {c.name} r{f:05d}-{l:05d}: {e}")
            print(f"{i}/{len(tasks)} {c.name} r{f:05d}-{l:05d}", flush=True)
    print("DONE", flush=True)


def default_hom(c: E.Cell, chunk: pathlib.Path, st: str) -> np.ndarray:
    """The observed minor homozygotes of the default scan's loci in a chunk:
    a null's from the chunk, another cell's from its side file."""
    path = chunk if c.neutral else hom_path(chunk)
    if not path.exists():
        raise SystemExit(f"error: no {path}; run homs")
    with np.load(path) as z:
        return z[f"{st}@default.hom"]


def cost(root: pathlib.Path, jobs: int, reps: int, null_reps: int,
         todo: list[E.Cell] | None = None) -> dict:
    """What the stored replicates took, and the whole run at that rate."""
    total = {"core_seconds": 0.0, "gb": 0.0}
    missing, peak = [], 0.0
    print("| cell | stored | simulation, CPU s | scans, CPU s | MB | replicates | core-s | GB |")
    print("|---|---|---|---|---|---|---|---|")
    for c in todo or cells():
        files = A.chunks(root, c)
        if not files:
            missing.append(c.name)
            continue
        a = {k: [] for k in A.COSTS}
        for _, _, p in files:
            with np.load(p) as z:
                for k in A.COSTS:
                    a[k].append(z[k])
        a = {k: np.concatenate(v) for k, v in a.items()}
        have, n = len(a["cpu_sim"]), A.replicates(c, reps, null_reps)
        mb = sum(p.stat().st_size for _, _, p in files) / have / 1e6
        sim, scan = a["cpu_sim"].mean(), a["cpu_scan"].mean()
        total["core_seconds"] += n * (sim + scan)
        total["gb"] += n * mb / 1e3
        peak = max(peak, a["peak_gb"].max())
        print(f"| {label(c)}, {sweep_label(c)} | {have} | {sim:.1f} | {scan:.1f} | {mb:.1f} "
              f"| {n} | {n * (sim + scan):,.0f} | {n * mb / 1e3:.1f} |")
    total["hours"] = total["core_seconds"] / jobs / 3600
    print(f"\nWhole run: {total['core_seconds']:,.0f} core-seconds, {total['hours']:.1f} h at {jobs} jobs, "
          f"{total['gb']:.1f} GB. The largest worker held {peak:.1f} GB.")
    if missing:
        print(f"Not in this sum, no replicate stored: {', '.join(missing)}")
    return total | {"missing": missing}


def check(root: pathlib.Path, ref: pathlib.Path, todo: list[E.Cell] | None = None) -> bool:
    """The default scans against e27's chunks of the same cells, replicate by
    replicate, as settings_axis.check does. A grid has a root of its own, so
    cells that `ref` lacks are passed over. True if some replicates were
    compared and all are equal."""
    compared, ok = 0, True
    for c in todo or cells():
        theirs = {r: (p, r - f) for f, l, p in A.chunks(ref, c) for r in range(f, l)}
        reps = differ = loci = 0
        largest, stats, numbers = 0.0, [], []
        for f, l, p in A.chunks(root, c):
            for r in (r for r in range(f, l) if r in theirs):
                q, j = theirs[r]
                reps += 1
                with np.load(p) as a, np.load(q) as b:
                    stats = [st for st in STATS if f"{st}.offsets" in b.files]
                    numbers = [k for k in ("sites", "sites_near", "freq", "freq0", "ticks", "restarts")
                               if k in b.files]
                    same = all(np.array_equal(a[k][r - f], b[k][j], equal_nan=k.startswith("freq"))
                               for k in numbers)
                    for st in stats:
                        x, y = A.part(a, f"{st}@default", r - f), A.part(b, st, j)
                        same &= all(np.array_equal(x[k], y[k]) for k in x)
                        loci += len(x["pos"])
                        if not np.array_equal(x["pos"], y["pos"]):
                            largest = float("inf")  # other loci: no difference of scores to give
                        elif len(x["pos"]):
                            largest = max(largest, float(np.abs(x["score"] - y["score"]).max()))
                    differ += not same
        if reps:
            compared += reps
            ok &= not differ and bool(stats)
            print(f"{c.name}: {reps} replicates, {', '.join(stats)} ({loci:,} loci) and {', '.join(numbers)}; "
                  f"{differ} replicates differ, largest score difference {largest:g}")
    print(f"{compared} replicates compared: " + ("equal" if ok and compared else "NOT EQUAL" if compared
                                                 else "the two roots share none"))
    return ok and compared > 0


# --- the evaluation ------------------------------------------------------------


def select(d: dict, mask: np.ndarray) -> dict:
    """The loci of `mask`, each still in its replicate."""
    n = len(d["offsets"]) - 1
    per = np.bincount(A.replicate_of(d)[mask], minlength=n)
    return {"offsets": np.concatenate([[0], np.cumsum(per)])} | {
        k: v[mask] for k, v in d.items() if k != "offsets"}


def minor_count(d: dict, n_hap: int) -> np.ndarray:
    """The copies of the minor allele at a scan's loci."""
    dac = d["dac"].astype(np.int64)
    return np.minimum(dac, n_hap - dac)


def screen(d: dict, n_hap: int, lowest: int) -> dict:
    """A scan's loci with at least `lowest` copies of the minor allele."""
    return select(d, minor_count(d, n_hap) >= lowest)


def under_floor(mac: np.ndarray, n_hap: int) -> np.ndarray:
    """The loci whose expected h is under the P3 setting's floor."""
    return values("hom", mac, n_hap) < SETTINGS[P3_SETTING]


def hom_group(hom: np.ndarray) -> np.ndarray:
    """The class of HOM_GROUPS of each locus."""
    return np.searchsorted([lo for lo, _ in HOM_GROUPS], hom, side="right") - 1


def draws(c: E.Cell, n: int, boots: int) -> np.ndarray:
    """(rounds, n): the replicates of a cell each round takes, the same for
    every setting and statistic."""
    rng = np.random.default_rng([SEED, zlib.crc32(c.name.encode())])
    return rng.integers(n, size=(boots, n))


def stored_files(root: pathlib.Path, c: E.Cell) -> list[pathlib.Path]:
    """The chunks of a cell, which hold every replicate from 0 once."""
    files = A.chunks(root, c)
    if not files:
        raise SystemExit(f"error: no replicates of {c.name} under {root}")
    starts, ends = [f for f, _, _ in files], [l for _, l, _ in files]
    if starts != [0] + ends[:-1]:
        raise SystemExit(f"error: {c.name} lacks replicates or holds some twice: "
                         f"{[(f, l) for f, l, _ in files]}")
    return [p for _, _, p in files]


def read_cell(root: pathlib.Path, c: E.Cell, st: str) -> tuple[dict, dict]:
    """One statistic of a cell, a chunk at a time, by (form, setting), the
    form "scan" (--maf), "screen" or one of HOM_FORMS: the summaries, and the
    loci per replicate in the whole region. The default is the scan's
    "default"."""
    keys = [("scan", s) for s in SETTINGS] + [("screen", s) for s in FLOORS] + list(HOM_FORMS)
    parts: dict = {k: [] for k in keys}
    total: dict = {k: [] for k in keys}
    for p in stored_files(root, c):
        with np.load(p) as z:
            d = {s: A.part(z, f"{st}@{s}") for s in {source(s, c.n_hap) for s in SETTINGS}}
        base, hom = d["default"], default_hom(c, p, st)
        drop = under_floor(minor_count(base, c.n_hap), c.n_hap) & (hom >= PAIRS)
        for form, s in keys:
            groups = None
            if form == "scan":
                x = d[source(s, c.n_hap)]
            elif form == "screen":
                x = screen(base, c.n_hap, copies(s, c.n_hap))
            elif form == "pairs":
                x = select(base, ~drop)
            else:
                x, groups = base, (hom_group(hom), len(HOM_GROUPS))
            parts[form, s].append(A.summarise(c, st, x, groups=groups))
            total[form, s].append(np.diff(x["offsets"]))
    return ({k: A.Summary.join(v) for k, v in parts.items()},
            {k: np.concatenate(v) for k, v in total.items()})


def kept_from(form: str, setting: str, n_hap: int) -> int:
    """The smallest minor-allele count a form keeps: HOM_FORMS put no floor of
    their own above the default's."""
    return copies("default" if (form, setting) in HOM_FORMS else setting, n_hap)


def loci_rows(c: E.Cell, st: str, summaries: dict, total: dict) -> list[dict]:
    rows = []
    for (form, s), x in summaries.items():
        row = {"cell": c.name, "history": history(c.null()), "n_hap": c.n_hap, "sweep": sweep_label(c),
               "stat": st, "setting": s, "form": form, "copies": kept_from(form, s, c.n_hap),
               "n": x.loci.shape[1], "loci": float(total[form, s].mean())}
        for i, m in enumerate(E.REACH_MULTS):
            row[f"loci@{m:g}"] = float(x.loci[i].mean())
            row[f"empty@{m:g}"] = float((x.loci[i] == 0).mean())
        rows.append(row)
    return rows


def power_rows(st: str, null: E.Cell, null_sums: dict, c: E.Cell, sums: dict, boots: int) -> list[dict]:
    """Power of every setting and form on one sweep, the difference to the
    default and, for a form other than the scan, to the scan and to the screen:
    a screen's to the scan at its own floor, the others at the P3 setting's."""
    base_key = ("scan", "default")
    n, n_null = len(sums[base_key].n), len(null_sums[base_key].n)
    i, j = draws(null, n_null, boots), draws(c, n, boots)
    got = {}
    for key in sums:
        for zone, m in enumerate(E.REACH_MULTS):
            hit, thr = A.hits(st, null_sums[key], sums[key], zone)
            got[key, m] = hit, A.boot_power(st, null_sums[key], sums[key], zone, i, j), thr
    rows = []
    for form, s in sums:
        row = {"cell": c.name, "history": history(c.null()), "n_hap": c.n_hap, "sweep": sweep_label(c),
               "stat": st, "setting": s, "form": form, "copies": kept_from(form, s, c.n_hap), "n": n,
               "n_null": n_null}
        for m in E.REACH_MULTS:
            hit, rounds, thr = got[(form, s), m]
            hit0, rounds0 = got[base_key, m][:2]
            row |= {f"thr@{m:g}": thr, f"power@{m:g}": int(hit.sum()) / n,
                    f"ci@{m:g}": A.interval(rounds), f"diff@{m:g}": (int(hit.sum()) - int(hit0.sum())) / n,
                    f"diff_ci@{m:g}": A.interval(rounds - rounds0)}
            if form != "scan":
                for name, key in (("to_scan", ("scan", s if form == "screen" else P3_SETTING)),
                                  ("to_screen", ("screen", P3_SETTING))):
                    other, other_rounds = got[key, m][:2]
                    row |= {f"{name}@{m:g}": (int(hit.sum()) - int(other.sum())) / n,
                            f"{name}_ci@{m:g}": A.interval(rounds - other_rounds)}
        rows.append(row)
    return rows


def evaluate_history(root: pathlib.Path, null: E.Cell, sweeps: list[E.Cell], st: str,
                     boots: int) -> tuple[list[dict], list[dict]]:
    null_sums, total = read_cell(root, null, st)
    loci = loci_rows(null, st, null_sums, total)
    rows = []
    for c in sweeps:
        sums, total = read_cell(root, c, st)
        loci += loci_rows(c, st, sums, total)
        rows += power_rows(st, null, null_sums, c, sums, boots)
    return rows, loci


def measure_observed(root: pathlib.Path, c: E.Cell) -> dict:
    """The floor measure of `stored` on a null's default scans, classed by the
    observed minor homozygotes ("observed") and by the expected h ("expected"),
    and the observed classing of the loci with h under the P3 setting's floor
    ("observed_under") and from it up ("observed_from")."""
    split = SETTINGS[P3_SETTING]
    axes = {"observed": ("count", OBSERVED), "expected": ("hom", AXES["hom"])}
    files = stored_files(root, c)
    out, places = {}, {}
    for st in STATS:
        cols = {k: [] for k in ("dac", "score", "hom")}
        for p in files:
            with np.load(p) as z:
                for k in ("dac", "score"):
                    cols[k].append(z[f"{st}@default.{k}"])
            cols["hom"].append(default_hom(c, p, st))
        d = {k: np.concatenate(v) for k, v in cols.items()}
        z = np.abs(E.signal(st, d, d, c.n_hap))
        ok = np.isfinite(z)
        z, hom = z[ok], d["hom"][ok]
        mac = minor_count(d, c.n_hap)[ok]
        places[st] = {"observed": hom, "expected": values("hom", mac, c.n_hap)}
        out[st] = {"scored": len(z)} | {
            k: {"classes": class_rows(places[st][k], z, classes)} for k, (_, classes) in axes.items()}
        under = under_floor(mac, c.n_hap)
        for k, keep in (("observed_under", under), ("observed_from", ~under)):
            out[st][k] = {"loci": int(keep.sum()), "classes": class_rows(hom[keep], z[keep], OBSERVED)}
    for st, partner in PARTNER.items():
        for k in (*axes, "observed_under", "observed_from"):
            res = out[st][k]
            ratios = add_ratios(res["classes"], out[partner][k]["classes"])
            if k not in axes:
                continue
            axis, classes = axes[k]
            name, lower = floor(axis, ratios, classes)
            res |= {"floor": name, "floor_lower": lower,
                    "share_below": None if name is None else float(np.mean(places[st][k] < lower))}
    return {"name": c.name, "label": label(c), "n_hap": c.n_hap,
            "split": {"h": split, "copies": floor_units("hom", split, c.n_hap)[0]}, "stats": out}


def apply_rule(rows: list[dict]) -> list[dict]:
    """The module's rule (P3), per floor: for each history, then for "all"."""
    d, ci = f"diff@{HEADLINE:g}", f"diff_ci@{HEADLINE:g}"
    out = []
    for s in FLOORS:
        mine = [r for r in rows if r["setting"] == s and r["form"] == "scan" and r["stat"] in PARTNER]
        groups = {h: [r for r in mine if r["history"] == h] for h in dict.fromkeys(r["history"] for r in mine)}
        for h, rs in (groups | {"all": mine} if mine else {}).items():
            names = ["{history}, {n_hap} haplotypes, {sweep}, {stat}".format(**r) for r in rs]
            best = max(range(len(rs)), key=lambda k: rs[k][d])
            gain = any(r[d] >= GAIN and r[ci][0] > 0 for r in rs)
            losses = [n for n, r in zip(names, rs) if r[d] < -LOSS]
            out.append({"setting": s, "history": h, "largest": rs[best][d], "largest_ci": rs[best][ci],
                        "at": names[best], "gain": gain, "losses": losses, "holds": gain and not losses})
    return out


def evaluate(root: pathlib.Path, jobs: int, boots: int, todo: list[E.Cell] | None = None) -> dict:
    todo = todo or cells()
    nulls = [c for c in todo if c.neutral]
    tasks = [(root, null, [c for c in todo if not c.neutral and c.null() == null], st, boots)
             for null in nulls for st in STATS]
    with ProcessPoolExecutor(jobs) as ex:
        parts = list(ex.map(evaluate_history, *zip(*tasks)))
        observed = list(ex.map(measure_observed, [root] * len(nulls), nulls))
    rows = [r for p in parts for r in p[0]]
    out = {"headline": HEADLINE, "fpr": E.FPR, "boots": boots, "seed": SEED, "gain": GAIN, "loss": LOSS,
           "p3_setting": P3_SETTING,
           "forms": {"pairs": PAIRS, "hom_groups": [[lo, None if hi == INF else hi] for lo, hi in HOM_GROUPS],
                     "split": SETTINGS[P3_SETTING]},
           "power": rows, "loci": [r for p in parts for r in p[1]],
           "homozygotes": observed, "rule": apply_rule(rows)}
    (root / "eval.json").write_text(json.dumps(out, indent=1) + "\n")
    text = eval_tables(out)
    (root / "eval.md").write_text(text)
    print(text)
    return out


def eval_tables(ev: dict) -> str:
    m = f"{HEADLINE:g}"
    split = f"{SETTINGS[P3_SETTING]:g}"
    groups = ", ".join(class_name("count", lo, hi) for lo, hi in HOM_GROUPS)
    hom_names = {"pairs": f"pairs (h < {split} with >= {PAIRS} homozygotes dropped)",
                 "classes": f"classes ({groups} homozygotes apart)"}
    out = [f"Power at {ev['fpr']:.0%} FPR, the largest score within {m} of a reach of the site. The default's "
           "power, then differences in power with 95% bootstrap intervals: of --maf and of the screen to the "
           f"default, and of the screen to --maf at the same floor. `*`: a gain of at least {GAIN:.2f} whose "
           "interval excludes 0. `!`: such an interval and a loss over "
           f"{LOSS:.2f}. The last rows are two forms of the default scan by observed minor homozygotes: pairs "
           f"drops the loci with expected h under {split} that have at least {PAIRS}, classes normalises each "
           f"class apart. Their differences are to the default, to --maf and to the screen at the {P3_SETTING} "
           "floor.\n"]

    def diff(r, key, ci):
        x, (lo, hi) = r[f"{key}@{m}"], r[f"{ci}@{m}"]
        mark = " *" if x >= GAIN and lo > 0 else " !" if x < -LOSS and hi < 0 else ""
        return f"{x:+.2f} [{lo:+.2f}, {hi:+.2f}]{mark}"

    by_cell: dict = {}
    for r in ev["power"]:
        by_cell.setdefault(r["cell"], {})[r["stat"], r["form"], r["setting"]] = r
    for rs in by_cell.values():
        first = next(iter(rs.values()))
        n_hap = first["n_hap"]
        out += [f"\n**{first['history']}, {n_hap} haplotypes, {first['sweep']}** ({first['n']} replicates, "
                f"{first['n_null']} of the null)\n",
                "| setting | " + " | ".join(NAMES[st] for st in STATS) + " |", "|---" * (len(STATS) + 1) + "|"]
        line = []
        for st in STATS:
            r = rs[st, "scan", "default"]
            lo, hi = r[f"ci@{m}"]
            line.append(f"{r[f'power@{m}']:.2f} [{lo:.2f}, {hi:.2f}]")
        out.append(f"| default, >= {copies('default', n_hap)} copies | " + " | ".join(line) + " |")
        for s in FLOORS:
            floor_at = f">= {copies(s, n_hap)} copies ({s})"
            for name, form, key, ci in (("--maf", "scan", "diff", "diff_ci"),
                                        ("screen", "screen", "diff", "diff_ci"),
                                        ("screen - --maf", "screen", "to_scan", "to_scan_ci")):
                out.append(f"| {floor_at}, {name} | "
                           + " | ".join(diff(rs[st, form, s], key, ci) for st in STATS) + " |")
        at_p3 = f">= {copies(P3_SETTING, n_hap)} copies ({P3_SETTING})"
        for form, s in HOM_FORMS:
            for name, key, ci in (("default", "diff", "diff_ci"),
                                  (f"--maf {at_p3}", "to_scan", "to_scan_ci"),
                                  (f"screen {at_p3}", "to_screen", "to_screen_ci")):
                out.append(f"| {hom_names[form]} - {name} | "
                           + " | ".join(diff(rs[st, form, s], key, ci) for st in STATS) + " |")
    out += [f"\n\nLoci per replicate, in the whole region and within {m} of a reach; the share of replicates "
            "without a locus there.\n",
            "| history | hap. | sweep | statistic | copies | form | loci | zone | empty |",
            "|---" * 9 + "|"]
    for r in ev["loci"]:
        out.append(f"| {r['history']} | {r['n_hap']} | {r['sweep']} | {r['stat']} | >= {r['copies']} "
                   f"| {r['form']} | {r['loci']:,.0f} | {r[f'loci@{m}']:,.1f} | {r[f'empty@{m}']:.2f} |")

    def num(x, fmt):
        return "-" if x is None else format(x, fmt)

    def row(null, st, subset, axis, bounds, r) -> str:
        """A class's row up to its ratio."""
        return (f"| {null['label']} | {NAMES[st]} | {subset} | {class_name(axis, *bounds)} "
                f"| {r['loci']:,} | {num(r['share'], '.1%')} | {num(r['q9999'], '.1f')} "
                f"| {num(r['frac4'], '.3%')} | {num(r.get('ratio'), '.2f')} |")

    out += ["\n\nThe nulls' default scans by observed minor homozygotes, beside the expected h. Ratio: the "
            "unphased 99.99% quantile of |z| over the phased one.\n",
            "| null | statistic | homozygotes | class | loci | share | 99.99% | \\|z\\| >= 4 | ratio | floor |",
            "|---" * 10 + "|"]
    for null in ev["homozygotes"]:
        for st in STATS:
            for k, axis, classes in (("observed", "count", OBSERVED), ("expected", "hom", AXES["hom"])):
                res = null["stats"][st][k]
                for c, r in zip(classes, res["classes"]):
                    out.append(row(null, st, k, axis, c, r) + f" {res.get('floor') or '-'} |")
    out += ["\n\nThe same classing by observed minor homozygotes, apart for the loci whose expected h is under the "
            "floor of the P3 setting and for those from it up, each statistic still normalised over all its loci.\n",
            "| null | statistic | loci | class | loci | share | 99.99% | \\|z\\| >= 4 | ratio |",
            "|---" * 9 + "|"]
    for null in ev["homozygotes"]:
        for st in STATS:
            for k, sign in (("observed_under", "<"), ("observed_from", ">=")):
                subset = f"h {sign} {null['split']['h']:g}"
                for c, r in zip(OBSERVED, null["stats"][st][k]["classes"]):
                    out.append(row(null, st, subset, "count", c, r))
    out += [f"\n\nP3, unphased statistics with --maf, over every sweep of a history and of all: a gain of at "
            f"least {GAIN:.2f} with an interval that excludes 0, and no loss over {LOSS:.2f} (on the difference "
            f"itself). The prediction is floor {P3_SETTING}, all.\n",
            "| floor | history | largest gain | at | gain | losses over the limit | holds |",
            "|---" * 7 + "|"]
    for r in ev["rule"]:
        lo, hi = r["largest_ci"]
        out.append(f"| {r['setting']} | {r['history']} | {r['largest']:+.2f} [{lo:+.2f}, {hi:+.2f}] | {r['at']} "
                   f"| {'yes' if r['gain'] else 'no'} | {'; '.join(r['losses']) or '-'} "
                   f"| {'yes' if r['holds'] else 'no'} |")
    return "\n".join(out) + "\n"


# --- the public files ------------------------------------------------------------


REAL_STATS = ("ihs", "nsl")  # houki's names; the scans are unphased
# P(|z| >= k) of a standard normal.
NORMAL = {2: 0.0455, 3: 0.0027, 4: 0.0000633}
# Rows of a VCF counted at a time.
BATCH = 4_096
# The smallest number of scored loci with which a chromosome counts as scanned.
MIN_CHROM_LOCI = 1_000


def haplotypes(vcf: pathlib.Path) -> int:
    """Twice the samples of the VCF's header."""
    names = subprocess.run(["bcftools", "query", "-l", str(vcf)], capture_output=True, text=True, check=True)
    return 2 * len(names.stdout.splitlines())


def norm_path(prefix: pathlib.Path, st: str) -> pathlib.Path:
    return prefix.parent / f"{prefix.name}.{st}.out.100bins.norm"


def windows_path(prefix: pathlib.Path, st: str) -> pathlib.Path:
    norm = norm_path(prefix, st)
    return norm.with_name(norm.name + ".100kb.windows")


def scan_real(binary: str, vcf: pathlib.Path, prefix: pathlib.Path, options: list[str], threads: int) -> None:
    """One unphased iHS and nSL scan, unless both window files are there."""
    if all(windows_path(prefix, st).exists() for st in REAL_STATS):
        return
    cmd = [binary, "--ihs", "--nsl", "--unphased", *options, "--threads", str(threads),
           "--out", str(prefix), str(vcf)]
    print(" ".join(cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"error: the scan failed ({r.returncode}):\n{r.stderr[-2000:]}")


def chromosomes_enough(base: pd.DataFrame, run: pd.DataFrame) -> dict:
    """The chromosomes with a scored locus of the default's (`of`), and those of
    them with at least MIN_CHROM_LOCI scored loci of the run's (`enough`)."""
    of, scored = (x.chr[np.isfinite(x.norm)].astype(str).value_counts() for x in (base, run))
    return {"of": len(of), "enough": int((scored.reindex(of.index, fill_value=0) >= MIN_CHROM_LOCI).sum())}


def real_measure(base: tuple, run: tuple) -> dict:
    """A scan's (loci, windows), as analyses._read_run gives them, against the
    default's."""
    (loci0, win0), (loci, win) = base, run
    z = np.abs(loci.norm.to_numpy(dtype=np.float64))
    z = z[np.isfinite(z)]
    both = loci0.merge(loci, on=["chr", "pos"], validate="one_to_one").dropna(subset=["norm_x", "norm_y"])
    # A default window that the scan does not have is not kept.
    top = win0[win0.perc == 1].merge(win, on=["chr", "start"], how="left", suffixes=("0", ""),
                                     validate="one_to_one")
    return {"loci": len(z), "tail": {str(k): float(np.mean(z >= k)) for k in NORMAL},
            "spearman": N._spearman(both.norm_x, both.norm_y),
            "top": {"n": len(top), "in1": int((top.perc == 1).sum()), "in5": int(top.perc.isin((1, 5)).sum())},
            "chromosomes": chromosomes_enough(loci0, loci)}


def loci_below(norm: pathlib.Path, st: str, n_hap: int) -> dict:
    """Per floor, the loci of a .norm file with fewer copies of the minor
    allele than it keeps."""
    t = T.read(norm, columns=("freq", f"norm_{st}"))
    t = t[np.isfinite(t[f"norm_{st}"])]
    dac = np.rint(t.freq.to_numpy() * n_hap).astype(np.int64)
    mac = np.minimum(dac, n_hap - dac)
    return {s: int((mac < copies(s, n_hap)).sum()) for s in FLOORS}


def real_tables(doc: dict) -> str:
    out = []
    for panel, p in doc["panels"].items():
        out += [f"## {panel}, {p['haplotypes']} haplotypes", "",
                "| setting | copies | statistic | loci | default's under | \\|z\\| >= 2 | >= 3 | >= 4 "
                f"| Spearman | top 1% in 1% | in 5% | chr >= {MIN_CHROM_LOCI:,} |",
                "|---" * 12 + "|",
                "| normal | - | - | - | - | " + " | ".join(f"{x:.3g}" for x in doc["normal"].values())
                + " | - | - | - | - |"]
        for s, setting in p["settings"].items():
            for st, r in setting["stats"].items():
                below = "-" if s == "default" else f"{p['settings']['default']['stats'][st]['below'][s]:,}"
                top, chroms = r["top"], r["chromosomes"]
                out.append(f"| {s} | {setting['copies']} | {NAMES[st]} | {r['loci']:,} | {below} | "
                           + " | ".join(f"{x:.4f}" for x in r["tail"].values())
                           + f" | {r['spearman']:.3f} | {top['in1']}/{top['n']} | {top['in5']}/{top['n']}"
                           + f" | {chroms['enough']}/{chroms['of']} |")
        out.append("")
    return "\n".join(out)


def real(out: pathlib.Path, binary: str, threads: int, panels: dict | None = None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    doc = {"normal": {str(k): v for k, v in NORMAL.items()}, "panels": {}}
    for panel, vcf in (panels or N.REAL_PANELS).items():
        n_hap = haplotypes(vcf)
        settings = {s: {"copies": copies(s, n_hap), "stats": {}} for s in SETTINGS}
        for s in SETTINGS:  # the default is the first
            scan_real(binary, vcf, out / f"{panel}-{s}", flags(s, n_hap), threads)
        for st in REAL_STATS:
            base = N._read_run(norm_path(out / f"{panel}-default", st), st)
            for s in SETTINGS:
                run = base if s == "default" else N._read_run(norm_path(out / f"{panel}-{s}", st), st)
                settings[s]["stats"][st] = real_measure(base, run)
            settings["default"]["stats"][st]["below"] = loci_below(norm_path(out / f"{panel}-default", st), st, n_hap)
        doc["panels"][panel] = {"vcf": str(vcf), "haplotypes": n_hap, "settings": settings}
    (out / "real.json").write_text(json.dumps(doc, indent=1) + "\n")
    md = real_tables(doc)
    (out / "real.md").write_text(md)
    print(md)


def genotype_matrix(fields: list[bytes], n: int) -> tuple[np.ndarray, int]:
    """The (rows, 2n) matrix of 0 and 1 of the rows whose n tab-separated
    genotypes are each two such alleles, and the number of other rows."""
    width = 4 * n - 1
    good = [f for f in fields if len(f) == width]
    text = np.frombuffer(b"".join(f + b"\t" for f in good), dtype=np.uint8).reshape(len(good), 4 * n)
    g = text[:, np.arange(2 * n) * 2] - np.uint8(ord("0"))  # columns 0, 2, 4, ...
    sep = text[:, 1::4]
    ok = ((g <= 1).all(axis=1) & ((sep == ord("|")) | (sep == ord("/"))).all(axis=1)
          & (text[:, 3::4] == ord("\t")).all(axis=1))
    return g[ok].astype(np.int8), len(fields) - int(ok.sum())


def chromosome_rows(vcf: pathlib.Path, chrom: str | None):
    """(chromosome, position, genotype fields) of the rows of one chromosome,
    by default the file's first, streamed from bcftools."""
    cmd = ["bcftools", "query", "-f", "%CHROM\\t%POS[\\t%GT]\\n"]
    if chrom is not None:
        indexed = any(pathlib.Path(f"{vcf}{x}").exists() for x in (".tbi", ".csi"))
        cmd += ["-r" if indexed else "-t", chrom]
    proc = subprocess.Popen(cmd + [str(vcf)], stdout=subprocess.PIPE)
    done = False
    try:
        for line in proc.stdout:
            name, pos, gts = line.rstrip(b"\n").split(b"\t", 2)
            name = name.decode()
            chrom = chrom or name
            if name != chrom:
                break  # the rest of the file is of no use
            yield name, pos, gts
        else:
            done = True
    finally:
        proc.stdout.close()
        if not done:
            proc.terminate()
        status = proc.wait()
    if done and status:
        raise SystemExit(f"error: bcftools failed on {vcf}")


def percentile(hist: np.ndarray, q: float) -> float:
    """np.percentile (linear) of the values whose counts are `hist`."""
    cum = np.cumsum(hist)
    at = q / 100 * (cum[-1] - 1)
    lo, hi = np.searchsorted(cum, [math.floor(at), math.ceil(at)], side="right")
    return float(lo + (at - math.floor(at)) * (hi - lo))


def homozygotes(out: pathlib.Path, vcf: pathlib.Path, chrom: str | None = None) -> None:
    n = haplotypes(vcf) // 2
    classes = AXES["count"]
    # Per class, the loci with 0, 1, ... n minor homozygotes.
    hist = np.zeros((len(classes), n + 1), dtype=np.int64)
    rows = duplicate = bad = loci = 0
    batch: list[bytes] = []

    def count():
        nonlocal bad, loci
        g, other = genotype_matrix(batch, n)
        alt, hom = minor_homozygotes(g)
        mac = np.minimum(alt, 2 * n - alt)
        for k, (lo, hi) in enumerate(classes):
            hist[k] += np.bincount(hom[(mac >= lo) & (mac < hi)], minlength=n + 1)
        bad += other
        loci += len(g)
        batch.clear()

    # A row waits for the next one's position: as in houki, every row of a
    # repeated position is dropped.
    last, pending = None, None
    for name, pos, gts in chromosome_rows(vcf, chrom):
        chrom = name
        rows += 1
        if pos == last:
            duplicate += 1 if pending is None else 2
            pending = None
            continue
        if pending is not None:
            batch.append(pending)
            if len(batch) >= BATCH:
                count()
        last, pending = pos, gts
    if not rows:
        raise SystemExit(f"error: {vcf}: no rows" + (f" on chromosome {chrom}" if chrom else ""))
    if pending is not None:
        batch.append(pending)
    count()

    table = []
    for (lo, hi), h in zip(classes, hist):
        row = {"class": class_name("count", lo, hi), "loci": int(h.sum())}
        for key, q in (("p10", 10), ("median", 50), ("p90", 90)):
            row[key] = percentile(h, q) if row["loci"] else None
        table.append(row | {"expected": lo * lo / (4 * n)})
    doc = {"vcf": str(vcf), "chrom": chrom, "haplotypes": 2 * n, "rows": rows, "duplicate": duplicate,
           "bad_genotype": bad, "loci": loci, "classes": table}

    def num(x, fmt="g"):
        return "-" if x is None else format(x, fmt)

    md = [f"Minor homozygotes per locus, chromosome {chrom}, {2 * n} haplotypes: {loci:,} loci of {rows:,} rows "
          f"({duplicate:,} at a repeated position, {bad:,} with another genotype).", "",
          "| minor copies | loci | 10% | median | 90% | Hardy-Weinberg at the lower end |", "|---" * 6 + "|"]
    md += [f"| {r['class']} | {r['loci']:,} | {num(r['p10'])} | {num(r['median'])} | {num(r['p90'])} "
           f"| {r['expected']:.2f} |" for r in table]
    md = "\n".join(md) + "\n"
    out.mkdir(parents=True, exist_ok=True)
    (out / "homozygotes.json").write_text(json.dumps(doc, indent=1) + "\n")
    (out / "homozygotes.md").write_text(md)
    print(md)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("stored", help="the stored grids' nulls")
    p.add_argument("out", type=pathlib.Path)
    p.add_argument("roots", type=pathlib.Path, nargs="+")
    p.add_argument("--grid", choices=sorted(GRIDS), help="the roots' grid, instead of their names")
    p = sub.add_parser("real", help="the floors on the public files")
    p.add_argument("out", type=pathlib.Path)
    p.add_argument("binary")
    p.add_argument("--threads", type=int, default=8)
    p = sub.add_parser("homozygotes", help="minor homozygotes per count, of a VCF")
    p.add_argument("out", type=pathlib.Path)
    p.add_argument("vcf", type=pathlib.Path)
    p.add_argument("--chrom", help="default: the file's first")
    q = {name: sub.add_parser(name, help=text) for name, text in (
        ("cells", "list the cells and their scans"), ("run", "simulate and scan the chunks not on disk"),
        ("homs", "store the observed homozygotes of the chunks but the nulls'"),
        ("cost", "CPU time and disk, and the whole run's"), ("check", "the default scans against e27's stored ones"),
        ("eval", "power, loci, homozygotes and the rule"))}
    for name, x in q.items():
        x.add_argument("--flock", action="store_true", help="the flock's cells too")
        if name != "cells":
            x.add_argument("root", type=pathlib.Path)
    q["run"].add_argument("binary")
    q["run"].add_argument("jobs", type=int)
    q["run"].add_argument("--chunk", type=int, default=5, help="replicates per file")
    q["homs"].add_argument("jobs", type=int)
    for name in ("run", "cost"):
        q[name].add_argument("--reps", type=int, default=200, help="replicates per sweep")
        q[name].add_argument("--null-reps", type=int, default=500, help="replicates per null")
    q["cost"].add_argument("--jobs", type=int, default=22)
    q["check"].add_argument("ref", type=pathlib.Path)
    q["eval"].add_argument("--jobs", type=int, default=4)
    q["eval"].add_argument("--boots", type=int, default=A.BOOTS)
    a = ap.parse_args(argv)
    if a.command == "stored":
        stored(a.out, a.roots, a.grid)
        return 0
    if a.command == "real":
        real(a.out, a.binary, a.threads)
        return 0
    if a.command == "homozygotes":
        homozygotes(a.out, a.vcf, a.chrom)
        return 0
    todo = cells(a.flock)
    if a.command == "cells":
        for c in todo:
            print(f"{c.name}\t{label(c)}, {sweep_label(c)}\tL={c.length / 1e6:.2f}Mb\t"
                  f"reach={c.reach / 1e3:.0f}kb\t{len(scans(c))} scans\t"
                  + ", ".join(f"{s} >= {copies(s, c.n_hap)}" for s in SETTINGS))
    elif a.command == "run":
        run(a.root, a.binary, a.jobs, a.reps, a.null_reps, a.chunk, todo)
    elif a.command == "homs":
        homs(a.root, a.jobs, todo)
    elif a.command == "cost":
        cost(a.root, a.jobs, a.reps, a.null_reps, todo)
    elif a.command == "check":
        return 0 if check(a.root, a.ref, todo) else 1
    else:
        evaluate(a.root, a.jobs, a.boots, todo)
    return 0


if __name__ == "__main__":
    sys.exit(main())
