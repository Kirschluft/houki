"""The reference statistics under
recombination-rate variation (research.md 3.14), from the arrays of `evaluate.py run --rmaps`
(scenarios.rmap_grid: the maps u, cold, hot, d, dlo, dmid, dhi).

A scan normalises and thresholds over the whole genome, so every set is
judged twice:

    genome   against the null of its genome: the uniform map (u) for cold and
             hot, random segments of the deCODE map (d) for dlo, dmid, dhi;
    own      against the null on its own map (what the other
             evaluations do: the ideal, which a scan cannot have).

For a neutral set, the share of regions above the genome's 1% threshold is
its false-positive rate where the local rate is that map's; for a sweep set
it is the power there. The d null is also split into fifths by the segment's
mean rate within RATE_HALF of the site.

Statistics: iHS, nSL, iHH12, H12 as stored, and iHH12 with the density
normalisation (ihh12d: iHH12 x sqrt(loci within DENSITY_WINDOW on each side,
per bp of that window inside the replicate's first to last locus), one bin;
houki's --density-norm). Region scores: the reference ones (report.DEFAULT).

    python -I prototype/evaluation/recomb.py [--root bench/results/p3] [--jobs 2] [--gmap t|s]

writes <root>/metrics_p3.csv and <root>/report_p3.md. With --gmap (research.md 3.15) the
same for the runs of `evaluate.py run --rmaps --gmap`, in which houki had a
genetic map (scenarios.GMAPS) and integrated iHH over genetic distance:
iHS and both iHH12 only, into metrics_p3_g<gmap>.csv and report_p3_g<gmap>.md.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

STATS = ("ihs", "nsl", "ihh12", "ihh12d", "h12")
LABEL = {"ihs": "iHS", "nsl": "nSL", "ihh12": "iHH12", "ihh12d": "iHH12 density", "h12": "H12"}
SOURCE = {st: st for st in STATS} | {"ihh12d": "ihh12"}
SCORE = {st: "frac2@250kb" for st in STATS} | {"h12": "max@250kb"}
FPR = 0.01
DENSITY_WINDOW = 500_000
HALF = 250_000  # the mean signal of a neutral set is taken within this of the site
GENOME = {m: "u" for m in S.RMAPS_SYNTHETIC} | {m: "d" for m in S.RMAPS_REAL}
FIFTHS = 5


def with_density(d: dict, w: int = DENSITY_WINDOW) -> dict:
    """The iHH12 arrays with score x sqrt(local density), as DensitySpec in
    src/post/norm.rs: loci within w bp on each side, per bp of that window
    inside the replicate's first to last locus."""
    off = d["offsets"]
    pos = d["pos"].astype(np.int64)
    score = d["score"].astype(np.float64).copy()
    for i in range(len(off) - 1):
        p = pos[off[i]:off[i + 1]]
        if len(p) == 0:
            continue
        k = np.searchsorted(p, p + w, "right") - np.searchsorted(p, p - w, "left")
        span = np.minimum(p + w, p[-1]) - np.maximum(p - w, p[0])
        score[off[i]:off[i + 1]] *= np.sqrt(k / np.maximum(span, 1))
    return dict(d, score=score)


def stats_of(gmap: str) -> tuple[str, ...]:
    return ("ihs", "ihh12", "ihh12d") if gmap else STATS


def prepare(data: dict) -> dict:
    """{statistic: arrays} of one scenario, ihh12d added."""
    out = {st: data[st] for st in ("ihs", "nsl", "ihh12", "h12") if st in data}
    out["ihh12d"] = with_density(data["ihh12"])
    return out


def bins_of(null: dict, n_hap: int) -> dict:
    return {st: M.Bins(M.freq(null[st], n_hap), null[st]["score"], st in M.FREQ_BINNED)
            for st in null if st != "h12"}


def signal(st: str, d: dict, bins: dict, n_hap: int) -> np.ndarray:
    """|z| for iHS and nSL, z for both iHH12, h12 for H12."""
    if st == "h12":
        return d["score"].astype(np.float64)
    z = bins[st].normalise(M.freq(d, n_hap), d["score"])
    return z if st.startswith("ihh12") else np.abs(z)


def region(st: str, d: dict, a: np.ndarray) -> tuple[np.ndarray, float]:
    """(the reference region score per replicate, the mean signal of the loci
    within HALF of the site)."""
    rs = M.replicate_scores(SOURCE[st], d, a)[SCORE[st]]
    centre = (d["pos"].astype(np.int64) + d["end"]) / 2 if st == "h12" else d["pos"]
    near = np.abs(centre - S.SITE_VCF) <= HALF
    return rs, float(np.nanmean(a[near])) if near.any() else float("nan")


def evaluate_size(args) -> list[dict]:
    root, n, gmap = args
    rows = []
    stats = stats_of(gmap)
    scs = [sc for sc in S.rmap_grid(gmap) if sc.n_hap == n]
    nulls = {sc.rmap: sc for sc in scs if sc.is_neutral}
    null_data = {m: prepare(M.load(root, sc.name)) for m, sc in nulls.items()}
    null_reps = {m: M.load(root, sc.name, stats=())["reps"] for m, sc in nulls.items()}
    bins = {m: bins_of(d, n) for m, d in null_data.items()}
    # The threshold of every reference null, by statistic.
    thr = {m: {st: float(np.quantile(region(st, d[st], signal(st, d[st], bins[m], n))[0], 1 - FPR))
               for st in stats} for m, d in null_data.items()}
    for sc in scs:
        m = sc.rmap
        data = null_data[m] if sc.is_neutral else prepare(M.load(root, sc.name))
        for ref, rm in (("genome", GENOME[m]), ("own", m)):
            for st in stats:
                rs, mean = region(st, data[st], signal(st, data[st], bins[rm], n))
                t = thr[rm][st]

                def row(label, sel):
                    k, tot = int((rs[sel] > t).sum()), int(np.sum(sel))
                    lo, hi = M.wilson(k, tot)
                    return {"n_hap": n, "map": label, "scenario": sc.name,
                            "kind": "null" if sc.is_neutral else "sweep", "stat": st,
                            "ref": ref, "ref_map": rm, "threshold": t, "rate": k / tot,
                            "lo": lo, "hi": hi, "n": tot, "mean_signal": mean}

                rows.append(row(m, np.ones(len(rs), bool)))
                if sc.is_neutral and m == "d" and ref == "genome":
                    r = np.array([S.segment("d", int(i))[2] for i in null_reps[m]])
                    edges = np.quantile(r, np.linspace(0, 1, FIFTHS + 1))
                    q = np.clip(np.searchsorted(edges, r, "right") - 1, 0, FIFTHS - 1)
                    for j in range(FIFTHS):
                        rw = row(f"d fifth {j + 1}", q == j)
                        rw["mean_signal"] = float("nan")
                        rw["cm_per_mb"] = float(r[q == j].mean())
                        rows.append(rw)
    return rows


def suffix(gmap: str) -> str:
    return f"_g{gmap}" if gmap else ""


def evaluate(root: pathlib.Path, jobs: int, gmap: str = "") -> pathlib.Path:
    from concurrent.futures import ProcessPoolExecutor

    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for part in ex.map(evaluate_size, [(root, n, gmap) for n in S.SIZES]):
            rows.extend(part)
    fields: list[str] = []
    for r in rows:
        fields.extend(k for k in r if k not in fields)
    out = root / f"metrics_p3{suffix(gmap)}.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return out


# --- report ------------------------------------------------------------------------

MAP_LABEL = {
    "u": "uniform, 1 cM/Mb", "cold": f"cold: x{S.COLD_FACTOR:g} over {S.COLD // 1000} kb",
    "hot": f"hot: x{S.HOTSPOT_FACTOR:g} over {S.HOTSPOT // 1000} kb",
    "d": "deCODE, any segment", "dlo": "deCODE, lowest tenth",
    "dmid": "deCODE, middle tenth", "dhi": "deCODE, highest tenth",
}


GMAP_LABEL = {"": "houki without a map (distances in bp)",
              "t": "houki --map, each replicate's true map",
              "s": f"houki --map, the true map read every {S.GMAP_COARSE // 1000} kb"}


def report(root: pathlib.Path, gmap: str = "") -> pathlib.Path:
    from evaluation.report import fmt_table

    stats = stats_of(gmap)
    gs = f"-g{gmap}" if gmap else ""
    rows = list(csv.DictReader(open(root / f"metrics_p3{suffix(gmap)}.csv")))
    for r in rows:
        for k in ("rate", "lo", "hi", "mean_signal"):
            r[k] = float(r[k])
    get = lambda **kw: [r for r in rows if all(r[k] == v for k, v in kw.items())]  # noqa: E731
    head = ["map"] + [LABEL[s] for s in stats]
    parts = ["# Recombination-rate variation" + (f" (map given to houki: {gmap})" if gmap else ""), "",
             GMAP_LABEL[gmap] + ".", "",
             f"Human mutation rate, constant size, {S.FLANK // 1000} kb flanks, default "
             f"cutoff. Region scores {SCORE['ihs']} (H12 {SCORE['h12']}), thresholds at "
             f"{FPR:.0%} of the reference null. \"Genome\": normalised and thresholded on "
             "the null of the whole genome (uniform for cold and hot, any deCODE segment "
             "for the deCODE classes); \"own\": on the null of the same map.", ""]
    rate_of = {m: np.mean([S.segment(m, i)[2] for i in range(500)]) for m in S.RMAPS_REAL}
    parts += ["Mean rate within "
              f"{S.RATE_HALF // 1000} kb of the site, cM/Mb: "
              + ", ".join(f"{m} {v:.2f}" for m, v in rate_of.items()) + ".", ""]
    for n in S.SIZES:
        nn = str(n)
        body = []
        for m in S.RMAPS:
            if m == GENOME[m]:
                continue
            body.append([MAP_LABEL[m]] + [
                "{rate:.3f} ({lo:.3f}-{hi:.3f})".format(**get(n_hap=nn, map=m, kind="null", ref="genome", stat=st)[0])
                for st in stats])
        for j in range(FIFTHS):
            rs = {st: get(n_hap=nn, map=f"d fifth {j + 1}", stat=st)[0] for st in stats}
            body.append([f"deCODE fifth {j + 1} ({float(rs['ihs']['cm_per_mb']):.2f} cM/Mb)"]
                        + [f"{rs[st]['rate']:.3f} ({rs[st]['lo']:.3f}-{rs[st]['hi']:.3f})" for st in stats])
        parts += [f"## {n} haplotypes: neutral regions above the genome's 1% threshold", "",
                  fmt_table(head, body), ""]
        body = []
        for m in S.RMAPS:
            body.append([MAP_LABEL[m]] + [
                f"{get(n_hap=nn, map=m, kind='null', ref='genome', stat=st)[0]['mean_signal']:.2f}"
                for st in stats])
        parts += [f"## {n} haplotypes: mean signal of neutral loci within {HALF // 1000} kb", "",
                  "Under the genome's normalisation: mean |z| (iHS, nSL), mean z (iHH12), "
                  "mean H12.", "", fmt_table(head, body), ""]
        for ref in ("genome", "own"):
            body = []
            for m in S.RMAPS:
                if m == "d":
                    continue
                cells = []
                for st in stats:
                    p = [r["rate"] for r in get(n_hap=nn, map=m, kind="sweep", ref=ref, stat=st)]
                    cells.append(f"{np.mean(p):.2f} (min {np.min(p):.2f})")
                body.append([MAP_LABEL[m]] + cells)
            parts += [f"## {n} haplotypes: power, {ref} null", "",
                      "Mean over the seven sweeps (and the lowest of them).", "",
                      fmt_table(head, body), ""]
        sweeps = [sc for sc in S.rmap_sweeps(n, "u")]
        for st in stats:
            body = []
            for sc in sweeps:
                tag = sc.name.split(f"-n{n}-")[1].removesuffix("-mu")
                assert not sc.gmap
                cells = [tag]
                for m in S.RMAPS:
                    if m == "d":
                        continue
                    name = sc.name.removesuffix("-mu") + f"-m{m}{gs}"
                    g = get(scenario=name, ref="genome", stat=st)[0]["rate"]
                    o = get(scenario=name, ref="own", stat=st)[0]["rate"]
                    cells.append(f"{g:.2f} / {o:.2f}")
                body.append(cells)
            parts += [f"### {n} haplotypes, {LABEL[st]}: power by sweep, genome / own", "",
                      fmt_table(["sweep"] + [m for m in S.RMAPS if m != "d"], body), ""]
    out = root / f"report_p3{suffix(gmap)}.md"
    out.write_text("\n".join(parts))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path("bench/results/p3"))
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--gmap", default="", choices=("", *S.GMAPS))
    a = ap.parse_args(argv)
    if not a.report_only:
        print(evaluate(a.root, a.jobs, a.gmap))
    print(report(a.root, a.gmap))
    return 0


if __name__ == "__main__":
    sys.exit(main())
