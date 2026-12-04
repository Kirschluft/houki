"""Metrics: normalisation from the null, region scores, power, AUC,
localisation and false peaks, from the runner's arrays (prototype/evaluation/run.py).

Normalisation. iHS, nSL and their unphased versions are standardised within
100 frequency bins of allele 1, as houki and selscan norm do
(src/post/norm.rs; selscan 3.1.0's freqBin): bin b is [b / 100, (b + 1) / 100),
found as floor(freq * 100 + 1e-4), freq 1 in none; mean and sample variance per bin, and loci in bins of fewer than 20 are
dropped. iHH12 has one bin. The bins come from the scenario's null (same
demography, rates and size; `Scenario.null()`), never from the scenario
itself, so a sweep cannot inflate its own null. H12 is not normalised.

Region scores, computed for every half-width h in HALF_WIDTHS around the
selected site (the same position in neutral replicates):

    max@h      the largest |z| (iHH12: z; H12: h12 of the windows overlapping)
    frac2@h    the fraction of loci with |z| >= 2 (iHH12: z >= 2)
    top10@h    the mean of the 10 largest |z| (fewer if fewer loci)

A replicate without loci in the region scores 0 (no evidence). H12 has only
max@h. Power at FPR f: the share of sweep replicates scoring above the null's
(1 - f) quantile; the null's own share above it (`fpr_actual`) is reported,
as ties (frac2 is often 0) can make it differ from f. Wilson 95% intervals.

Localisation: the distance from the selected site of the replicate's top
locus over the whole region (H12: centre of its top window).

False peaks: the region is cut into 100 kb windows; a window's score is its
max |z| (H12: largest h12 of windows centred in it). The 1% threshold is
taken over every window of every null replicate; a false peak is a window
above it, counted in null replicates over all windows and in sweep replicates
over windows whose centre is more than PEAK_EXCLUDE from the site (the
footprint of a sweep at s = 0.05 reaches about 500 kb). Per Mb of windows
counted.
"""

from __future__ import annotations

import glob
import math
import pathlib

import numpy as np

from . import run as R
from . import scenarios as S

BINS = 100
MIN_PER_BIN = 20
CRIT = 2.0
HALF_WIDTHS = (50_000, 250_000, 500_000)
TOP_K = 10
FPRS = (0.01, 0.05)
PEAK_WINDOW = 100_000
PEAK_EXCLUDE = 500_000
PEAK_FPR = 0.01
PER_SITE = ("ihs", "nsl", "uihs", "unsl", "ihh12", "ihh12f", "xpehh", "xpnsl", "uxpehh", "uxpnsl", "rsb", "ursb")
# Scored on z, not |z|: iHH12's top tail (as selscan's crit), and XP's top
# tail (the xp sweeps are in population A, --pop: longer haplotypes there),
# and Rsb's, which has XP's sign.
ONE_SIDED = ("ihh12", "ihh12f", "xpehh", "xpnsl", "uxpehh", "uxpnsl", "rsb", "ursb")
FREQ_BINNED = ("ihs", "nsl", "uihs", "unsl", "ihh12f")
# Scored statistics and the stored arrays each reads. ihh12f is iHH12
# normalised in frequency bins instead of one bin (does iHH12's power
# come from frequency shifts near a sweep, which one bin cannot remove?).
SOURCE = {st: st for st in R.STATS} | {"ihh12f": "ihh12"}
SCORED = (*R.STATS, "ihh12f")


def scored_for(sc: S.Scenario) -> list[str]:
    """The statistics scored for a scenario: those its runs computed."""
    have = R.stats_for(sc)
    return [st for st in SCORED if SOURCE[st] in have]


# --- loading -----------------------------------------------------------------


def load(root: pathlib.Path, name: str, stats=None) -> dict:
    """Every chunk of scenario `name`, concatenated: {stat: {col: array,
    'offsets': ...}, 'reps': ...}."""
    stats = stats or R.stats_for(S.by_name(name))
    paths = sorted(glob.glob(str(root / "raw" / name / "r*.npz")))
    if not paths:
        raise FileNotFoundError(f"no chunks for {name} under {root}/raw")
    chunks = [R.load_chunk(p) for p in paths]
    out: dict = {"reps": np.concatenate([c["reps"] for c in chunks])}
    for st in stats:
        d: dict = {}
        cols = [k.split(".", 1)[1] for k in chunks[0] if k.startswith(st + ".")]
        for col in cols:
            if col == "offsets":
                lens = np.concatenate([np.diff(c[f"{st}.offsets"]) for c in chunks])
                d["offsets"] = np.concatenate([[0], np.cumsum(lens)])
            else:
                d[col] = np.concatenate([c[f"{st}.{col}"] for c in chunks])
        out[st] = d
    return out


# --- normalisation -------------------------------------------------------------


def thresholds(by_freq: bool) -> np.ndarray:
    if not by_freq:
        return np.array([np.inf])
    step = (1.0 - 0.0) / BINS
    return np.array([0.0 + (b + 1) * step for b in range(BINS)])


def bin_of(freq: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """houki's Bins::bin: floor(freq * bins + 1e-6 * bins), clamped to the
    bins; -1 at freq 1 or more. One bin (an infinite edge) holds every locus."""
    freq = np.asarray(freq, dtype=np.float64)
    if len(edges) == 1 and np.isinf(edges[0]):
        return np.zeros(freq.shape, dtype=np.int64)
    nb = len(edges)
    k = np.clip(np.floor(freq * nb + 1e-6 * nb), 0, nb - 1).astype(np.int64)
    return np.where(freq >= 1.0, -1, k)


class Bins:
    def __init__(self, freq: np.ndarray, score: np.ndarray, by_freq: bool):
        self.edges = thresholds(by_freq)
        k = bin_of(freq, self.edges)
        ok = k >= 0
        nb = len(self.edges)
        x = score[ok].astype(np.float64)
        self.n = np.bincount(k[ok], minlength=nb)
        s1 = np.bincount(k[ok], weights=x, minlength=nb)
        s2 = np.bincount(k[ok], weights=x * x, minlength=nb)
        with np.errstate(invalid="ignore", divide="ignore"):
            self.var = (s2 - s1 * s1 / self.n) / (self.n - 1.0)
            self.mean = s1 / self.n

    def normalise(self, freq: np.ndarray, score: np.ndarray) -> np.ndarray:
        """z per locus; NaN outside every bin or in a bin of fewer than 20."""
        k = bin_of(freq, self.edges)
        kk = np.where(k >= 0, k, 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            z = (score.astype(np.float64) - self.mean[kk]) / np.sqrt(self.var[kk])
        keep = (k >= 0) & (self.n[kk] >= MIN_PER_BIN)
        return np.where(keep, z, np.nan)


def freq(d: dict, n_hap: int) -> np.ndarray:
    return d["dac"].astype(np.float64) / n_hap


def null_bins(null: dict, n_hap: int) -> dict:
    return {
        st: Bins(freq(null[SOURCE[st]], n_hap), null[SOURCE[st]]["score"], st in FREQ_BINNED)
        for st in PER_SITE if SOURCE[st] in null
    }


def signal(st: str, d: dict, bins: dict, n_hap: int) -> np.ndarray:
    """What the region scores rank: |z|, z for iHH12, h12 for H12."""
    if st in R.WINDOWED:
        return d["score"].astype(np.float64)
    z = bins[st].normalise(freq(d, n_hap), d["score"])
    return z if st in ONE_SIDED else np.abs(z)


# --- per-replicate scores ------------------------------------------------------


def score_names(st: str) -> list[str]:
    kinds = ("max",) if st in R.WINDOWED else ("max", "frac2", "top10")
    return [f"{k}@{h // 1000}kb" for k in kinds for h in HALF_WIDTHS]


def replicate_scores(st: str, d: dict, a: np.ndarray) -> dict:
    """{score name: array per replicate}, plus 'dist' (localisation) and
    'win_pos', 'win_max' (per 100 kb window, for false peaks)."""
    off = d["offsets"]
    nrep = len(off) - 1
    names = score_names(st)
    out = {n: np.zeros(nrep) for n in names}
    dist = np.full(nrep, np.nan)
    nwin = int(math.ceil((S.LENGTH + 1) / PEAK_WINDOW))
    win = np.full((nrep, nwin), np.nan)
    pos = d["pos"].astype(np.int64)
    centre = (pos + d["end"]) / 2 if st in R.WINDOWED else pos
    for i in range(nrep):
        sl = slice(off[i], off[i + 1])
        p, x, c = pos[sl], a[sl], centre[sl]
        if st in R.WINDOWED:
            e = d["end"][sl].astype(np.int64)
        good = ~np.isnan(x)
        if st not in R.WINDOWED:
            p, x, c = p[good], x[good], c[good]
        if len(x) == 0:
            continue
        top = int(np.argmax(x))
        dist[i] = abs(c[top] - S.SITE_VCF)
        w = (c // PEAK_WINDOW).astype(np.int64)
        np.fmax.at(win[i], w, x)
        for h in HALF_WIDTHS:
            tag = f"@{h // 1000}kb"
            if st in R.WINDOWED:
                m = (e >= S.SITE_VCF - h) & (p <= S.SITE_VCF + h)
                xs = x[m]
            else:
                lo = np.searchsorted(p, S.SITE_VCF - h, side="left")
                hi = np.searchsorted(p, S.SITE_VCF + h, side="right")
                xs = x[lo:hi]
            if len(xs) == 0:
                continue
            out["max" + tag][i] = xs.max()
            if st not in R.WINDOWED:
                out["frac2" + tag][i] = np.mean(xs >= CRIT)
                k = min(TOP_K, len(xs))
                out["top10" + tag][i] = np.partition(xs, len(xs) - k)[len(xs) - k:].mean()
    out["dist"] = dist
    out["win"] = win
    return out


# --- summaries -----------------------------------------------------------------


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    """P(sweep > null) + P(tie) / 2, by average ranks (Mann-Whitney)."""
    from scipy.stats import rankdata

    r = rankdata(np.concatenate([pos, neg]))
    n1, n0 = len(pos), len(neg)
    return (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def window_centres() -> np.ndarray:
    nwin = int(math.ceil((S.LENGTH + 1) / PEAK_WINDOW))
    return np.arange(nwin) * PEAK_WINDOW + PEAK_WINDOW / 2


def false_peaks(win: np.ndarray, thr: float, exclude: bool) -> tuple[int, float]:
    """(peaks, Mb counted): windows with data above thr, outside the
    excluded centre for sweeps."""
    cols = np.ones(win.shape[1], bool)
    if exclude:
        cols = np.abs(window_centres() - S.SITE_VCF) > PEAK_EXCLUDE
    w = win[:, cols]
    has = ~np.isnan(w)
    return int((w[has] > thr).sum()), has.sum() * PEAK_WINDOW / 1e6


def evaluate_combo(root: pathlib.Path, null_sc: S.Scenario) -> list[dict]:
    """Every row (scenario x statistic x score x FPR) of one (demography,
    rates, size), and one row per scenario x statistic for localisation and
    false peaks (score 'loc')."""
    rows = []
    null = load(root, null_sc.name)
    bins = null_bins(null, null_sc.n_hap)
    nscores = {}
    scored = scored_for(null_sc)
    for st in scored:
        d = null[SOURCE[st]]
        nscores[st] = replicate_scores(st, d, signal(st, d, bins, null_sc.n_hap))
    del null
    sweeps = [sc for sc in S.all_scenarios() if not sc.is_neutral and sc.null() == null_sc]
    for sc in [null_sc, *sweeps]:
        data = None if sc.is_neutral else load(root, sc.name)
        for st in scored:
            if sc.is_neutral:
                rs = nscores[st]
            else:
                d = data[SOURCE[st]]
                rs = replicate_scores(st, d, signal(st, d, bins, sc.n_hap))
            ns = nscores[st]
            base = {"scenario": sc.name, "null": null_sc.name, "stat": st}
            for name in score_names(st):
                for f in FPRS:
                    thr = float(np.quantile(ns[name], 1 - f))
                    k = int((rs[name] > thr).sum())
                    n = len(rs[name])
                    lo, hi = wilson(k, n)
                    rows.append({
                        **base, "score": name, "fpr": f, "threshold": thr,
                        "fpr_actual": float(np.mean(ns[name] > thr)),
                        "power": k / n, "power_lo": lo, "power_hi": hi,
                        "auc": auc(rs[name], ns[name]) if not sc.is_neutral else 0.5,
                        "n": n, "n_null": len(ns[name]),
                    })
            # Localisation and false peaks.
            d = rs["dist"]
            ok = ~np.isnan(d)
            thr = float(np.nanquantile(ns["win"], 1 - PEAK_FPR))
            peaks, mb = false_peaks(rs["win"], thr, exclude=not sc.is_neutral)
            rows.append({
                **base, "score": "loc",
                "median_dist": float(np.median(d[ok])) if ok.any() else math.nan,
                "within_50kb": float(np.mean(d[ok] <= 50_000)) if ok.any() else math.nan,
                "within_100kb": float(np.mean(d[ok] <= 100_000)) if ok.any() else math.nan,
                "within_250kb": float(np.mean(d[ok] <= 250_000)) if ok.any() else math.nan,
                "peak_threshold": thr, "false_peaks": peaks, "peak_mb": mb,
                "false_peaks_per_mb": peaks / mb if mb else math.nan,
                "n": int(ok.sum()),
            })
    return rows


def evaluate(root: pathlib.Path, jobs: int, match: str = "", slim: bool = False,
             errors: bool = False, cutoffs: bool = False,
             cutoffs_dom: bool = False, cutoffs_bottleneck: bool = False, thinning: bool = False,
             exp: str = "") -> pathlib.Path:
    """Every combination in parallel; writes <root>/metrics.csv (msprime),
    or, by the flags: metrics_slim.csv (SLiM), metrics_errors.csv (errors),
    metrics_w0.csv (the cutoff sweep), metrics_w0dom.csv and metrics_w0bn.csv
    (the cutoffs on the dom and bottleneck scenarios), metrics_r3.csv (thinning),
    metrics_<exp>.csv (a recommendations experiment)."""
    import csv
    from concurrent.futures import ProcessPoolExecutor

    pool = S.pool(slim, errors, cutoffs, cutoffs_dom, cutoffs_bottleneck, thinning, exp=exp)
    nulls = [sc for sc in pool if sc.is_neutral and match in sc.name]
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=min(jobs, len(nulls))) as ex:
        for part in ex.map(evaluate_combo, [root] * len(nulls), nulls):
            rows.extend(part)
    fields: list[str] = []
    for r in rows:
        fields.extend(k for k in r if k not in fields)
    out = root / (f"metrics_{exp}.csv" if exp else "metrics_r3.csv" if thinning else "metrics_w0bn.csv" if cutoffs_bottleneck else "metrics_w0dom.csv" if cutoffs_dom else "metrics_slim.csv" if slim else "metrics_errors.csv" if errors
                  else "metrics_w0.csv" if cutoffs else "metrics.csv")
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return out
