"""X7: `--map` for unphased iHS and XP-EHH (research.md 3.26, E25),
from the arrays of `evaluate.py run --exp x7` (scenarios.x7_grid).

Scored as E13/E14 (recomb.py): every set is normalised and thresholded on
the neutral set of its genome, the uniform map (u) for the cold stretch and
the hotspot, any deCODE segment (d) for the deCODE tenths, each with the
same map setting given to houki (none, the true map, the map read every
1 Mb). For a neutral set the share of regions above the genome's 1%
threshold is its false-positive rate where the local rate is that map's;
for a sweep set it is the power there.

Three families, each with its own nulls (a simulator's nulls only judge its
own sweeps):

    one    unphased iHS on E13's msprime regions (seven sweeps per map)
    split  XP-EHH, phased and unphased, on msprime's two populations
           (neutral only: false positives by map)
    xp     XP-EHH, phased and unphased, SLiM xp: X3_WEAK's two sweeps on
           each map, against SLiM nulls on u and d (power by map)

Region score frac2@250kb (the reference); XP one-sided (top tail).

    python -I prototype/evaluation/recomb_x7.py [--root bench/results/rec/x7] [--jobs 6]

writes <root>/metrics_x7.csv and <root>/report_x7.md.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

FPR = 0.01
SCORE = "frac2@250kb"
HALF = 250_000
GENOME = {m: "u" for m in S.RMAPS_SYNTHETIC} | {m: "d" for m in S.RMAPS_REAL}
FAMILIES = {"one": R.X7_STATS["one"], "split": R.X7_STATS["xp"], "xp": R.X7_STATS["xp"]}
LABEL = {"uihs": "unphased iHS", "xpehh": "XP-EHH", "uxpehh": "unphased XP-EHH"}


def family(sc: S.Scenario) -> str:
    return "split" if sc.demography == "split" else "xp" if sc.is_xp else "one"


def signal(st: str, d: dict, bins: M.Bins, n_hap: int) -> np.ndarray:
    z = bins.normalise(M.freq(d, n_hap), d["score"])
    return z if st in M.ONE_SIDED else np.abs(z)


def region(st: str, d: dict, a: np.ndarray) -> tuple[np.ndarray, float]:
    rs = M.replicate_scores(st, d, a)[SCORE]
    near = np.abs(d["pos"].astype(np.int64) - S.SITE_VCF) <= HALF
    return rs, float(np.nanmean(a[near])) if near.any() else float("nan")


def evaluate_one(args) -> list[dict]:
    root, n, gmap, fam = args
    stats = FAMILIES[fam]
    scs = [sc for sc in S.x7_grid() if sc.n_hap == n and sc.gmap == gmap and family(sc) == fam]
    nulls = {sc.rmap: sc for sc in scs if sc.is_neutral}
    data = {sc.name: M.load(root, sc.name) for sc in scs}
    rows = []
    for st in stats:
        bins = {m: M.Bins(M.freq(data[sc.name][st], n), data[sc.name][st]["score"], st in M.FREQ_BINNED)
                for m, sc in nulls.items() if m in ("u", "d")}
        thr = {m: float(np.quantile(region(st, data[nulls[m].name][st],
                                           signal(st, data[nulls[m].name][st], b, n))[0], 1 - FPR))
               for m, b in bins.items()}
        for sc in scs:
            g = GENOME[sc.rmap]
            d = data[sc.name][st]
            rs, mean = region(st, d, signal(st, d, bins[g], n))
            k, tot = int((rs > thr[g]).sum()), len(rs)
            lo, hi = M.wilson(k, tot)
            rows.append({"n_hap": n, "family": fam, "gmap": gmap or "none", "stat": st, "map": sc.rmap,
                         "kind": "null" if sc.is_neutral else "sweep", "scenario": sc.name,
                         "ref_map": g, "threshold": thr[g], "rate": k / tot, "lo": lo, "hi": hi,
                         "n": tot, "mean_signal": mean,
                         "work": float(np.mean(d["core_site_evals"]))})
    return rows


def evaluate(root: pathlib.Path, jobs: int) -> pathlib.Path:
    from concurrent.futures import ProcessPoolExecutor

    tasks = [(root, n, g, f) for n in S.SIZES for g in S.X7_GMAPS for f in FAMILIES]
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for part in ex.map(evaluate_one, tasks):
            rows.extend(part)
    out = root / "metrics_x7.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return out


MAP_LABEL = {"u": "uniform", "cold": "cold stretch", "hot": "hotspot", "d": "deCODE, any segment",
             "dlo": "deCODE, lowest tenth", "dmid": "deCODE, middle tenth", "dhi": "deCODE, highest tenth"}
GMAP_LABEL = {"none": "no map", "t": "true map", "s": "map every 1 Mb"}


def report(root: pathlib.Path) -> pathlib.Path:
    from evaluation.report import fmt_table

    rows = list(csv.DictReader(open(root / "metrics_x7.csv")))
    for r in rows:
        for k in ("rate", "lo", "hi", "mean_signal", "work"):
            r[k] = float(r[k])

    def get(**kw):
        return [r for r in rows if all(r[k] == v for k, v in kw.items())]

    gmaps = [GMAP_LABEL[g or "none"] for g in S.X7_GMAPS]
    parts = ["# X7: --map for unphased iHS and XP-EHH", "",
             f"{S.FLANK // 1000} kb flanks, human rates, default cutoff. Region score {SCORE}; "
             "threshold the 1% quantile of the genome's null (u for cold and hot, d for the "
             "deCODE tenths), with the same map setting. Cells: 100 / 1,000 haplotypes "
             "(per population for XP).", ""]
    for fam, stats in FAMILIES.items():
        for st in stats:
            src = {"one": "msprime, one population", "split": "msprime, two populations",
                   "xp": "SLiM xp"}[fam]
            if fam != "xp":
                body = []
                for m in S.RMAPS:
                    if m == GENOME[m]:
                        continue
                    cells = [MAP_LABEL[m]]
                    for g in S.X7_GMAPS:
                        v = [get(n_hap=str(n), family=fam, gmap=g or "none", stat=st, map=m, kind="null")[0]
                             for n in S.SIZES]
                        cells.append(" / ".join(f"{r['rate']:.3f}" for r in v))
                    body.append(cells)
                parts += [f"## {LABEL[st]} ({src}): neutral regions above the genome's 1% threshold", "",
                          fmt_table(["map at the region"] + gmaps, body), ""]
            if fam != "split":
                body = []
                for m in S.RMAPS:
                    if m == "d":
                        continue
                    cells = [MAP_LABEL[m]]
                    for g in S.X7_GMAPS:
                        v = [np.mean([r["rate"] for r in get(n_hap=str(n), family=fam, gmap=g or "none",
                                                              stat=st, map=m, kind="sweep")])
                             for n in S.SIZES]
                        cells.append(" / ".join(f"{x:.2f}" for x in v))
                    body.append(cells)
                parts += [f"## {LABEL[st]} ({src}): power, mean over the sweeps", "",
                          fmt_table(["map at the sweep"] + gmaps, body), ""]
            w = []
            for g in S.X7_GMAPS:
                v = [r["work"] for r in get(family=fam, gmap=g or "none", stat=st)]
                w.append(f"{np.mean(v):.0f}")
            parts += [f"Mean core-site evaluations per region ({LABEL[st]}, {src}): "
                      + ", ".join(f"{a} {b}" for a, b in zip(gmaps, w)) + ".", ""]
    out = root / "report_x7.md"
    out.write_text("\n".join(parts))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path("bench/results/rec/x7"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--report-only", action="store_true")
    a = ap.parse_args(argv)
    if not a.report_only:
        print(evaluate(a.root, a.jobs))
    print(report(a.root))
    return 0


if __name__ == "__main__":
    sys.exit(main())
