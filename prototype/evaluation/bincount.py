"""Equal-count frequency bins (`--bin-mode count`), research.md 3.29.

The msprime panels of 3.1 (two demographies, two rate sets, 100 and 1,000
haplotypes; 2,000 neutral replicates and 500 per sweep) are simulated again
from their seeds, and houki writes iHS and nSL without normalisation. Each
panel is then normalised against its neutral replicates, as in 3.1, once
with bins of equal width (houki's default, 100 bins) and once with 100
bins holding about as many neutral loci each (houki's FreqHistogram::edges,
ported below). Per panel, statistic and mode:

    lost     share of loci in bins of fewer than 20 neutral loci
    power    3.1's region score (share of |z| >= 2 within 250 kb of the
             centre) at 1% FPR, mean over the sweeps
    fpr      the realised FPR on the neutral replicates

    python -I prototype/evaluation/bincount.py run [--jobs 32]
    python -I prototype/evaluation/bincount.py score
"""

from __future__ import annotations

import argparse
import csv
import os
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

STATS = ("ihs", "nsl")
LABEL = {"ihs": "iHS", "nsl": "nSL"}
SCORE = "frac2@250kb"
FPR = 0.01
ROOT = pathlib.Path(__file__).resolve().parents[2]


# --- run -----------------------------------------------------------------------


def run_chunk(binary: str, name: str, first: int, last: int, path: str) -> str:
    """Replicates [first, last) of scenario `name`, iHS and nSL only, in
    run.py's chunk layout (so metrics.load reads them)."""
    sc = S.by_name(name)
    rows = [R.run_replicate(binary, sc, r, stats=STATS) for r in range(first, last)]
    arrays = {"reps": np.arange(first, last, dtype=np.int64),
              "sites": np.array([r["sites"] for r in rows], dtype=np.int64)}
    for st in STATS:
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

    todo = R.plan(S.grid(), 2000, 500, chunk, root)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(run_chunk, binary, n, a, b, str(p)) for n, a, b, p in todo]
        for i, f in enumerate(futs):
            f.result()
            if (i + 1) % 50 == 0:
                print(f"{i + 1}/{len(futs)} chunks, {time.time() - t0:.0f} s", flush=True)


# --- score ---------------------------------------------------------------------


def count_edges(freq: np.ndarray, n: int) -> np.ndarray:
    """houki's FreqHistogram::edges: lower edges of bins 2.. of at most n
    bins of about equal counts, never splitting a frequency; each edge
    before or after the frequency within whose loci bin k's end falls,
    whichever is nearer (after on a tie)."""
    f = freq[freq < 1.0]
    vals, counts = np.unique(f, return_counts=True)
    total = int(counts.sum())
    edges: list[float] = []
    before, k = 0, 1
    for i, c in enumerate(counts):
        c = int(c)
        while k < n and (before + c) * n >= k * total:
            short, over = k * total - before * n, (before + c) * n - k * total
            e = vals[i] if (short < over and i > 0) else (vals[i + 1] if i + 1 < len(vals) else None)
            if e is not None and (not edges or edges[-1] != e):
                edges.append(float(e))
            k += 1
        before += c
    return np.array(edges)


class CountBins(M.Bins):
    """metrics.Bins with equal-count edges from the neutral loci."""

    def __init__(self, freq: np.ndarray, score: np.ndarray, n: int = M.BINS):
        self.lower = count_edges(freq, n)
        k = self.bin(freq)
        ok = k >= 0
        nb = len(self.lower) + 1
        x = score[ok].astype(np.float64)
        self.n = np.bincount(k[ok], minlength=nb)
        s1 = np.bincount(k[ok], weights=x, minlength=nb)
        s2 = np.bincount(k[ok], weights=x * x, minlength=nb)
        with np.errstate(invalid="ignore", divide="ignore"):
            self.var = (s2 - s1 * s1 / self.n) / (self.n - 1.0)
            self.mean = s1 / self.n

    def bin(self, freq: np.ndarray) -> np.ndarray:
        k = np.searchsorted(self.lower, freq, side="right")
        return np.where(np.asarray(freq) >= 1.0, -1, k)

    def normalise(self, freq: np.ndarray, score: np.ndarray) -> np.ndarray:
        k = self.bin(freq)
        kk = np.where(k >= 0, k, 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            z = (score.astype(np.float64) - self.mean[kk]) / np.sqrt(self.var[kk])
        keep = (k >= 0) & (self.n[kk] >= M.MIN_PER_BIN)
        return np.where(keep, z, np.nan)


def score_panel(args) -> list[dict]:
    root, dem, rates, n = args
    scs = [sc for sc in S.grid() if (sc.demography, sc.rates, sc.n_hap) == (dem, rates, n)]
    null = next(sc for sc in scs if sc.is_neutral)
    data = {sc.name: M.load(root, sc.name, stats=STATS) for sc in scs}
    rows = []
    for st in STATS:
        nd = data[null.name][st]
        nf = M.freq(nd, n)
        for mode in ("width", "count"):
            bins = M.Bins(nf, nd["score"], True) if mode == "width" else CountBins(nf, nd["score"])
            z0 = bins.normalise(nf, nd["score"])
            ns = M.replicate_scores(st, nd, np.abs(z0))[SCORE]
            thr = float(np.quantile(ns, 1 - FPR))
            base = {"demography": dem, "rates": rates, "n_hap": n, "stat": st, "mode": mode,
                    "bins": int((bins.n > 0).sum()), "fpr": float(np.mean(ns > thr))}
            rows.append({**base, "scenario": null.name, "lost": float(np.mean(np.isnan(z0))),
                         "power": float("nan"), "reps": len(ns)})
            for sc in scs:
                if sc.is_neutral:
                    continue
                d = data[sc.name][st]
                z = bins.normalise(M.freq(d, n), d["score"])
                rs = M.replicate_scores(st, d, np.abs(z))[SCORE]
                rows.append({**base, "scenario": sc.name, "lost": float(np.mean(np.isnan(z))),
                             "power": float(np.mean(rs > thr)), "reps": len(rs)})
    return rows


def score(root: pathlib.Path, jobs: int) -> pathlib.Path:
    from concurrent.futures import ProcessPoolExecutor

    panels = [(d, r, n) for d in S.DEMOGRAPHIES for r in S.RATES for n in S.SIZES]
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=min(jobs, len(panels))) as ex:
        for part in ex.map(score_panel, [(root, *p) for p in panels]):
            rows.extend(part)
    path = root / "metrics_bincount.csv"
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    # Per panel: loci lost on the neutral set and power, width / count.
    print("| stat | panel | bins | lost (neutral) | lost (sweeps) | fpr | power |")
    print("|---|---|---|---|---|---|---|")
    for st in STATS:
        for d in S.DEMOGRAPHIES:
            for r in S.RATES:
                for n in S.SIZES:
                    cell = {}
                    for mode in ("width", "count"):
                        sel = [x for x in rows if (x["stat"], x["demography"], x["rates"], x["n_hap"], x["mode"])
                               == (st, d, r, n, mode)]
                        nul = next(x for x in sel if np.isnan(x["power"]))
                        sw = [x for x in sel if not np.isnan(x["power"])]
                        cell[mode] = (nul["bins"], 100 * nul["lost"], 100 * np.mean([x["lost"] for x in sw]),
                                      nul["fpr"], np.mean([x["power"] for x in sw]))
                    w, c = cell["width"], cell["count"]
                    print(f"| {LABEL[st]} | {d} {r} {n} | {w[0]}/{c[0]} | {w[1]:.2f}/{c[1]:.2f} | "
                          f"{w[2]:.2f}/{c[2]:.2f} | {w[3]:.4f}/{c[3]:.4f} | {w[4]:.3f}/{c[4]:.3f} |")
    return path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("run", "score"))
    ap.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/bincount")
    ap.add_argument("--bin", default=str(ROOT / "target/release/houki"))
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args(argv)
    if a.what == "run":
        run(a.bin, a.root, a.jobs)
    else:
        print(score(a.root, a.jobs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
