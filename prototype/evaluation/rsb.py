"""Rsb against XP-EHH, XP-EHH --wagh and XP-nSL, research.md 3.30.

The three SLiM two-population models of research.md 3.22 with 1 Mb flanks
(`xp` with its two weak sweeps, `xpmig`, `xpold`; both rate sets, 100 and 1,000
haplotypes per population; 1,000 neutral and 500 sweep replicates) are scanned
for Rsb, XP-EHH, XP-EHH --wagh and XP-nSL at houki's defaults (Rsb: 1 Mb reach,
gap rules on). The arrays of 3.22 are not kept, so its forward runs are
simulated again from their seeds (`prototype/evaluate.py slim --exp x3`) and
all four statistics scanned; `score` checks that XP-EHH, --wagh and XP-nSL give
the thresholds and power of 3.22 (bench/results/rec/x3/metrics_x3.csv).

Each statistic is normalised against its model's neutral replicates in one
bin, as in 3.22, once by mean and SD (houki's default) and once by median
and MAD (--norm-center median --norm-scale mad), and scored by its region
score: the share of loci with z >= 2 within 250 kb of the centre (the top
tail: the sweep is in --pop). Per panel, statistic and normalisation:

    power    at 1% FPR, per sweep
    fpr      realised on the neutral replicates

and, per panel, the Pearson and Spearman correlation of Rsb with each XP
statistic over the loci both write, on the neutral replicates.

    python -I prototype/evaluation/rsb.py run [--jobs 48]
    python -I prototype/evaluation/rsb.py score
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import os
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
E21 = ROOT / "bench/results/rec/x3/metrics_x3.csv"
SCORE = "frac2@250kb"
FPR = 0.01
MAD = 1.482602218505602  # R's mad constant, as houki's --norm-scale mad
# (label, statistic, option key of the scenario)
CASES = (("XP-EHH", "xpehh", ""), ("XP-EHH --wagh", "xpehh", "wagh"),
         ("XP-nSL", "xpnsl", ""), ("Rsb", "rsb", ""))
# The statistics scanned per option key.
SCANS = {"": ("xpehh", "xpnsl", "rsb"), "wagh": ("xpehh",)}
MODELS = ("xp", "xpmig", "xpold")


def scenarios() -> list[S.Scenario]:
    """The scenarios of research.md 3.22 at the default setting."""
    return [sc for sc in S.x3_grid() if not sc.opts and sc.cutoff is None]


def variant(sc: S.Scenario, opts: str) -> S.Scenario:
    return dataclasses.replace(sc, opts=opts)


# --- run -----------------------------------------------------------------------


def run_chunk(binary: str, name: str, first: int, last: int, path: str, stats) -> str:
    """Replicates [first, last) of scenario `name`, `stats` only, in run.py's
    chunk layout (so metrics.load reads them)."""
    sc = S.by_name(name)
    rows = [R.run_replicate(binary, sc, r, stats=stats) for r in range(first, last)]
    arrays = {"reps": np.arange(first, last, dtype=np.int64),
              "sites": np.array([r["sites"] for r in rows], dtype=np.int64)}
    for st in stats:
        per = [r[st] for r in rows]
        lens = [len(p["pos"]) for p in per]
        arrays[f"{st}.offsets"] = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        for col in ("pos", "dac", "score"):
            arrays[f"{st}.{col}"] = np.concatenate([p[col] for p in per]).astype(R.DTYPES[col])
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez(tmp, **arrays)
    os.replace(tmp, p)
    return path


def run(binary: str, root: pathlib.Path, jobs: int, chunk: int = 100) -> None:
    from concurrent.futures import ProcessPoolExecutor

    todo = []
    for opts, stats in SCANS.items():
        scs = [variant(sc, opts) for sc in scenarios()]
        todo += [(n, a, b, p, stats) for n, a, b, p in R.plan(scs, None, 500, chunk, root)]
    print(f"{len(todo)} chunks", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(run_chunk, binary, n, a, b, str(p), st) for n, a, b, p, st in todo]
        for i, f in enumerate(futs):
            f.result()
            if (i + 1) % 20 == 0 or i + 1 == len(futs):
                print(f"{i + 1}/{len(futs)} chunks, {time.time() - t0:.0f} s", flush=True)


# --- score ---------------------------------------------------------------------


class Norm:
    """One bin over the neutral loci: mean and SD (metrics.Bins, as in 3.22),
    or median and MAD."""

    def __init__(self, score: np.ndarray, robust: bool):
        self.robust = robust
        if robust:
            x = score.astype(np.float64)
            self.centre = float(np.median(x))
            self.scale = MAD * float(np.median(np.abs(x - self.centre)))
        else:
            self.bins = M.Bins(np.zeros(len(score)), score, False)

    def z(self, score: np.ndarray) -> np.ndarray:
        if self.robust:
            return (score.astype(np.float64) - self.centre) / self.scale
        return self.bins.normalise(np.zeros(len(score)), score)


def load(sc: S.Scenario, st: str, opts: str, root: pathlib.Path) -> dict:
    return M.load(root, variant(sc, opts).name, stats=(st,))[st]


def correlations(a: dict, b: dict) -> tuple[float, float, int]:
    """Pearson and Spearman of two statistics over the loci both write, all
    replicates pooled."""
    from scipy.stats import spearmanr

    def keyed(d):
        off = d["offsets"]
        rep = np.repeat(np.arange(len(off) - 1), np.diff(off))
        return rep.astype(np.int64) * 10**8 + d["pos"].astype(np.int64), d["score"].astype(np.float64)

    ka, xa = keyed(a)
    kb, xb = keyed(b)
    _, ia, ib = np.intersect1d(ka, kb, assume_unique=True, return_indices=True)
    x, y = xa[ia], xb[ib]
    return float(np.corrcoef(x, y)[0, 1]), float(spearmanr(x, y)[0]), len(x)


def score_panel(args) -> tuple[list[dict], list[dict]]:
    root, model, rates, n = args
    scs = [sc for sc in scenarios() if (sc.demography, sc.rates, sc.n_hap) == (model, rates, n)]
    null = next(sc for sc in scs if sc.is_neutral)
    rows, corr = [], []
    nulls = {}
    for label, st, opts in CASES:
        nd = load(null, st, opts, root)
        nulls[label] = nd
        for robust in (False, True):
            norm = Norm(nd["score"], robust)
            ns = M.replicate_scores(st, nd, norm.z(nd["score"]))[SCORE]
            thr = float(np.quantile(ns, 1 - FPR))
            base = {"model": model, "rates": rates, "n_hap": n, "stat": label, "st": st, "opts": opts,
                    "norm": "median/MAD" if robust else "mean/SD", "threshold": thr}
            rows.append({**base, "scenario": variant(null, opts).name, "s": "", "t": "",
                         "fpr": float(np.mean(ns > thr)), "power": float("nan"), "reps": len(ns)})
            for sc in scs:
                if sc.is_neutral:
                    continue
                d = load(sc, st, opts, root)
                rs = M.replicate_scores(st, d, norm.z(d["score"]))[SCORE]
                rows.append({**base, "scenario": variant(sc, opts).name, "s": sc.s, "t": sc.t_intro,
                             "fpr": float("nan"), "power": float(np.mean(rs > thr)), "reps": len(rs)})
    for label, _, _ in CASES[:3]:
        p, s, k = correlations(nulls["Rsb"], nulls[label])
        corr.append({"model": model, "rates": rates, "n_hap": n, "with": label,
                     "pearson": p, "spearman": s, "loci": k})
    return rows, corr


def check_e21(rows: list[dict]) -> str:
    """XP-EHH, --wagh and XP-nSL at mean/SD against research.md 3.22: threshold
    and power of every scenario."""
    ref = {}
    with E21.open() as fh:
        for r in csv.DictReader(fh):
            if r["score"] == SCORE and float(r["fpr"]) == FPR:
                ref[(r["scenario"], r["stat"])] = (float(r["threshold"]), float(r["power"]))
    n, bad = 0, []
    for x in rows:
        if x["norm"] != "mean/SD" or x["stat"] == "Rsb":
            continue
        key = (x["scenario"], x["st"])
        if key not in ref:
            bad.append(f"{key}: not in metrics_x3.csv")
            continue
        thr, power = ref[key]
        n += 1
        if abs(thr - x["threshold"]) > 1e-9 * max(1.0, abs(thr)) or (
                not np.isnan(x["power"]) and x["power"] != power):
            bad.append(f"{key}: metrics_x3.csv {thr:.6g}/{power} here {x['threshold']:.6g}/{x['power']}")
    return (f"check against research.md 3.22: {n} rows, {len(bad)} differ" + "".join(f"\n  {b}" for b in bad[:10]))


def score(root: pathlib.Path, jobs: int) -> None:
    from concurrent.futures import ProcessPoolExecutor

    panels = [(m, r, n) for m in MODELS for r in S.RATES for n in S.SIZES]
    rows: list[dict] = []
    corr: list[dict] = []
    with ProcessPoolExecutor(max_workers=min(jobs, len(panels))) as ex:
        for a, b in ex.map(score_panel, [(root, *p) for p in panels]):
            rows += a
            corr += b
    for name, data in (("metrics_rsb.csv", rows), ("corr_rsb.csv", corr)):
        with (root / name).open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    print(check_e21(rows))
    print()
    report(rows, corr)


def report(rows: list[dict], corr: list[dict]) -> None:
    def mean(sel):
        return float(np.mean([x["power"] for x in sel])) if sel else float("nan")

    def cell(label, norm, model, weak, n):
        sel = [x for x in rows if x["stat"] == label and x["norm"] == norm and x["model"] == model
               and x["n_hap"] == n and not np.isnan(x["power"])]
        if model == "xp":
            sel = [x for x in sel if ((x["s"], x["t"]) in S.X3_WEAK) == weak]
        return mean(sel)

    cols = [("xp", False), ("xp", True), ("xpmig", False), ("xpold", False)]
    print("Power at 1% FPR, mean over sweeps and rate sets, 100/1,000 haplotypes")
    print("| statistic | norm | `xp` | `xp`, weak | `xpmig` | `xpold` | FPR |")
    print("|---|---|---|---|---|---|---|")
    for label, _, _ in CASES:
        for norm in ("mean/SD", "median/MAD"):
            cs = [f"{cell(label, norm, m, w, 100):.2f}/{cell(label, norm, m, w, 1000):.2f}" for m, w in cols]
            fp = [x["fpr"] for x in rows if x["stat"] == label and x["norm"] == norm and not np.isnan(x["fpr"])]
            print(f"| {label} | {norm} | " + " | ".join(cs) + f" | {min(fp):.4f}-{max(fp):.4f} |")
    print()
    print("Per sweep, mean/SD, 100/1,000 haplotypes, mean over rate sets")
    sweeps = sorted({(x["model"], x["s"], x["t"]) for x in rows if not np.isnan(x["power"])})
    print("| model | s | t | " + " | ".join(lb for lb, _, _ in CASES) + " |")
    print("|---|---|---|" + "---|" * len(CASES))
    for m, s_, t in sweeps:
        cs = []
        for label, _, _ in CASES:
            v = [mean([x for x in rows if (x["model"], x["s"], x["t"], x["stat"], x["norm"], x["n_hap"])
                       == (m, s_, t, label, "mean/SD", n)]) for n in S.SIZES]
            cs.append(f"{v[0]:.2f}/{v[1]:.2f}")
        print(f"| {m} | {s_} | {t} | " + " | ".join(cs) + " |")
    print()
    print("Rsb against each XP statistic, neutral loci, Pearson / Spearman (range over rate sets)")
    print("| model | n | " + " | ".join(lb for lb, _, _ in CASES[:3]) + " |")
    print("|---|---|" + "---|" * 3)
    for m in MODELS:
        for n in S.SIZES:
            cs = []
            for label, _, _ in CASES[:3]:
                v = [x for x in corr if (x["model"], x["n_hap"], x["with"]) == (m, n, label)]
                cs.append(f"{min(x['pearson'] for x in v):.3f}-{max(x['pearson'] for x in v):.3f} / "
                          f"{min(x['spearman'] for x in v):.3f}-{max(x['spearman'] for x in v):.3f}")
            print(f"| {m} | {n} | " + " | ".join(cs) + " |")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("run", "score"))
    ap.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/rsb")
    ap.add_argument("--bin", default=str(ROOT / "target/release/houki"))
    ap.add_argument("--jobs", type=int, default=48)
    a = ap.parse_args(argv)
    if a.what == "run":
        run(a.bin, a.root, a.jobs)
    else:
        score(a.root, a.jobs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
