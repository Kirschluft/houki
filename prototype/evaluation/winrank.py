"""How a window is ranked: the share of extreme loci against three summaries
of the same loci (research.md 3.46).

houki ranks a window by the share of its loci that are extreme
(src/post/windows.rs). This compares that share with the mean of |z| (the
`mean_abs_norm` column of `--layout detail`), the largest |z| (the `score`
column) and the mean of the ten largest, on

  - a fixed 100 kb window grid whose offset is random per replicate, ranked
    by houki's rule (windows under `--min-snps` unranked, the rest ranked
    within `--qbins` groups of locus count), at the top 1% and 0.1% of
    neutral windows, and
  - regions of +-250 kb around the selected site, by both published region
    scores (the share at |z| >= 2 and the largest |z|), as research.md 2.5.

One-sided statistics (iHH12) are scored on z, not |z|, as `houki norm` does.
Nothing is normalised against itself: every set takes its bins and its
thresholds from its own neutral replicates (metrics.Bins, houki norm's rule).

Sets, all re-scored from stored replicates:

  unif maps big xp   the chunks of bench/results/power1226/windows/raw
                     (research.md 3.1's panel, 3.14's map segments, the same
                     panel at 1,000 haplotypes, 3.22's two populations)
  big5               the 1,000-haplotype panel with the unphased statistics,
                     the same replicate numbers (`simulate` writes it)
  chick chickxp      research.md 3.35's chicken village history: the msprime
                     grid of bench/results/e27/village, and the SLiM grid of
                     village_xp for XP-EHH, XP-nSL and Rsb

Commands:

    python -I prototype/evaluation/winrank.py simulate <houki> [--jobs 8]
    python -I prototype/evaluation/winrank.py run SET... [--jobs 8] [--boot 300]
    python -I prototype/evaluation/winrank.py ties <label> <windows file>...
    python -I prototype/evaluation/winrank.py table [--out <dir>]

`run` writes win_<set>.csv (detection and false-positive rate per scenario),
region_<set>.csv, boot_<set>.csv (paired bootstrap) and minsnps_<set>.csv
(the same at higher `--min-snps`, and the shrunk mean) under
bench/results/power1226/windows2/; `ties` writes ties.csv there; `table`
writes tables.md from them.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import os
import pathlib
import sys
import time
import zlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

ROOT = pathlib.Path("bench/results/power1226")
STORED = ROOT / "windows"          # the chunks of eval_windows.md
OUT = ROOT / "windows2"            # everything this module writes
E27 = pathlib.Path("bench/results/e27")

WINSIZE = 100_000
CRIT = 2.0
TOPK = 10
MIN_SNPS, QBINS = 10, 10
HALF = 250_000                     # the published region half-width
NEAR = 250_000
MIN_SNPS_LADDER = (10, 20, 30, 50)
SHRINK_K = 10                      # mean_shrunk's prior weight, in loci
BASE = "share"
SCORES = ("share", "mean_abs", "max", "top10")
REGION_SCORES = ("frac2", "max")
LEVELS = ((0.99, "1%"), (0.999, "0.1%"))

# Sets scored from the stored chunks of eval_windows.md: statistics and the
# panel size. big5 is simulated by `simulate` below.
SETS = {
    "unif": (("ihs", "nsl", "ihh12", "uihs", "unsl"), 100),
    "maps": (("ihs", "nsl", "ihh12"), 100),
    "big": (("ihs", "nsl", "ihh12"), 1000),
    "big5": (("uihs", "unsl"), 1000),
    "xp": (("xpehh", "ihs"), 100),
    "chick": (("ihs", "nsl", "ihh12", "uihs", "unsl"), 0),
    "chickxp": (("xpehh", "xpnsl", "rsb"), 0),
}
SIM_BASE = 50_000                  # eval_windows.md's replicate numbers
LABEL = {"ihs": "iHS", "nsl": "nSL", "ihh12": "iHH12", "uihs": "unphased iHS",
         "unsl": "unphased nSL", "xpehh": "XP-EHH", "xpnsl": "XP-nSL", "rsb": "Rsb"}


# --- the candidate scores of one replicate's windows ---------------------------


def offset_of(rep: int, length: int = S.LENGTH, winsize: int = WINSIZE) -> int:
    """The replicate's grid offset: a sweep falls anywhere in its window. A
    region shorter than two windows draws its offset from
    [0, length - winsize] instead, so that it still holds one whole window
    (the chicken cells of research.md 3.35 are 96 kb to 1.1 Mb long)."""
    bound = min(winsize, max(length - winsize, 1))
    return int(np.random.default_rng([zlib.crc32(b"winrank"), int(rep), winsize])
               .integers(0, bound))


def window_scores(pos: np.ndarray, x: np.ndarray, offset: int, length: int,
                  winsize: int = WINSIZE) -> tuple[np.ndarray, np.ndarray, dict]:
    """(starts, loci, {score: value}) for the windows of one replicate.

    `x` is the signal of each locus (|z|, or z one-sided). Windows tile
    [1 + offset, length] and only whole ones are kept, as the window
    experiments of research.md do."""
    nwin = max(int((length - offset) // winsize), 0)
    starts = 1 + offset + winsize * np.arange(nwin)
    if nwin == 0:
        empty = np.zeros(0)
        return starts, empty.astype(np.int64), {k: empty for k in SCORES + ("sum_abs",)}
    k = (pos - 1 - offset) // winsize
    inside = (pos >= 1 + offset) & (k >= 0) & (k < nwin)
    k, v = k[inside].astype(np.int64), x[inside]
    n = np.bincount(k, minlength=nwin).astype(np.int64)
    ext = np.bincount(k, weights=(v >= CRIT).astype(float), minlength=nwin)
    tot = np.bincount(k, weights=v, minlength=nwin)
    with np.errstate(invalid="ignore", divide="ignore"):
        share = np.where(n > 0, ext / np.maximum(n, 1), 0.0)
        mean = np.where(n > 0, tot / np.maximum(n, 1), 0.0)
    top = np.zeros(nwin)
    mx = np.zeros(nwin)
    order = np.argsort(k, kind="stable")
    ks, vs = k[order], v[order]
    edges = np.searchsorted(ks, np.arange(nwin + 1))
    for j in np.nonzero(n > 0)[0]:
        w = vs[edges[j]:edges[j + 1]]
        mx[j] = w.max()
        m = min(TOPK, len(w))
        top[j] = np.partition(w, len(w) - m)[len(w) - m:].mean()
    return starts, n, {"share": share, "mean_abs": mean, "max": mx, "top10": top,
                       "sum_abs": tot}


def shrunk(n: np.ndarray, sum_abs: np.ndarray, m0: float, k: int = SHRINK_K) -> np.ndarray:
    """The mean of |z| pulled towards the neutral mean m0 by k loci: a window
    of two loci then cannot reach the top on two scores alone."""
    return (sum_abs + k * m0) / (n + k)


def region_scores(pos: np.ndarray, x: np.ndarray, site: int) -> dict:
    """The two published region scores within +-HALF of the site."""
    m = (pos >= site - HALF) & (pos <= site + HALF)
    v = x[m]
    if len(v) == 0:
        return {"frac2": 0.0, "max": 0.0}
    return {"frac2": float(np.mean(v >= CRIT)), "max": float(v.max())}


# --- houki's window ranking ----------------------------------------------------


def ranker(counts: np.ndarray, vals: np.ndarray, q: float, min_snps: int = MIN_SNPS):
    """houki's rank(): quantile bins of locus count, the q-quantile of the
    score within each bin. Returns (bounds, thresholds) or None."""
    ok = counts >= min_snps
    if not ok.any():
        return None
    c, v = counts[ok].astype(float), vals[ok]
    bounds = np.quantile(np.sort(c), [(b + 1) / QBINS for b in range(QBINS)])
    b = np.minimum(np.searchsorted(bounds, c, "left"), QBINS - 1)
    thr = np.array([np.quantile(v[b == j], q) if (b == j).any() else np.inf
                    for j in range(QBINS)])
    return bounds, thr


def is_top(rk, counts: np.ndarray, vals: np.ndarray, min_snps: int = MIN_SNPS) -> np.ndarray:
    """Windows above their bin's threshold, strictly, as houki ranks."""
    if rk is None:
        return np.zeros(len(counts), bool)
    bounds, thr = rk
    b = np.minimum(np.searchsorted(bounds, counts.astype(float), "left"), QBINS - 1)
    return (counts >= min_snps) & (vals > thr[b])


# --- loading a family of scenarios ---------------------------------------------


@dataclasses.dataclass
class Family:
    """One null and its sweeps, with the arrays every replicate contributes."""
    set_name: str
    null: str
    sweeps: list[str]
    n_hap: int
    length: int
    site: int
    data: dict           # name -> {"reps", "offsets", "pos", "dac", "score"}

    def reps(self, name: str) -> np.ndarray:
        return self.data[name]["reps"]


def _chunks(root: pathlib.Path, name: str, stat: str) -> dict:
    paths = sorted(root.glob(f"{name}/r*.npz"))
    if not paths:
        raise FileNotFoundError(f"{root}/{name}")
    chunks = [dict(np.load(p)) for p in paths]
    lens = np.concatenate([np.diff(c[f"{stat}.offsets"]) for c in chunks])
    out = {"reps": np.concatenate([c["reps"] for c in chunks]),
           "offsets": np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)}
    for col in ("pos", "dac", "score"):
        out[col] = np.concatenate([c[f"{stat}.{col}"] for c in chunks])
    return out


def families(set_name: str, stat: str) -> list[Family]:
    """Every (null, sweeps) family of a set, with its arrays for `stat`."""
    if set_name in ("chick", "chickxp"):
        return _chicken_families(set_name, stat)
    raw = (OUT if set_name == "big5" else STORED) / "raw" / set_name
    names = sorted(p.name for p in raw.iterdir() if p.is_dir())
    out = []
    for null in [n for n in names if "neutral" in n]:
        pre = null.split("neutral")[0]
        fam = [n for n in names if n.startswith(pre) and "neutral" not in n]
        data = {n: _chunks(raw, n, stat) for n in [null] + fam}
        out.append(Family(set_name, null, fam, SETS[set_name][1], S.LENGTH, S.SITE_VCF, data))
    return out


def _chicken_families(set_name: str, stat: str) -> list[Family]:
    """research.md 3.35's grids, re-scored. A cell's null is its own history's
    (Cell.null()); misspecified nulls are left out of this experiment."""
    from evaluation.chicken import e27 as E

    sub, cells = (("village", E.village_cells()) if set_name == "chick"
                  else ("village_xp", E.village_xp_shared_cells()))
    root = E27 / sub
    by_null: dict[str, list] = {}
    for c in cells:
        if c.neutral or c.history not in ("village", "village_xp"):
            continue
        by_null.setdefault(c.null().name, []).append(c)
    out = []
    for null_name, sweeps in sorted(by_null.items()):
        cell = sweeps[0]
        try:
            data = {c.name: _chunks(root / "raw", c.name, stat)
                    for c in [cell.null()] + sweeps}
        except (FileNotFoundError, KeyError):
            continue
        out.append(Family(set_name, null_name, [c.name for c in sweeps], cell.n_hap,
                          cell.length, cell.site + 1, data))
    return out


def group_of(name: str) -> str:
    """The sweep group a scenario belongs to, for the per-group tables."""
    # "-age", not "age": a chicken cell's name begins with "village".
    for key, label in (("soft-x0.01", "soft from 1%"), ("soft-x0.05", "soft from 5%"),
                       ("soft0.01", "soft from 1%"), ("soft0.05", "soft from 5%"),
                       ("-age", "old"), ("end0.5", "to 50%"), ("end0.8", "to 80%"),
                       ("complete", "complete"), ("-f0.", "ongoing"), ("hard", "complete")):
        if key in name:
            return label
    return "other"


# --- scoring one (set, statistic) ----------------------------------------------


def signal_of(fam: Family, stat: str, name: str, bins: M.Bins) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(offsets, positions, signal) of a scenario: |z|, or z one-sided."""
    d = fam.data[name]
    z = bins.normalise(M.freq(d, fam.n_hap), d["score"])
    sig = z if stat in M.ONE_SIDED else np.abs(z)
    return d["offsets"], d["pos"].astype(np.int64), sig


def per_replicate(fam: Family, stat: str, bins: M.Bins, name: str) -> dict:
    """Window and region scores of every replicate of one scenario."""
    off, pos, sig = signal_of(fam, stat, name, bins)
    reps = fam.data[name]["reps"]
    wn, ws, starts, site_win = [], {k: [] for k in SCORES + ("sum_abs",)}, [], []
    region = {k: [] for k in REGION_SCORES}
    lens = np.zeros(len(reps), dtype=np.int64)
    for i, rep in enumerate(reps):
        sl = slice(off[i], off[i + 1])
        p, x = pos[sl], sig[sl]
        good = np.isfinite(x)
        p, x = p[good], x[good]
        r = region_scores(p, x, fam.site) if len(p) else {"frac2": 0.0, "max": 0.0}
        for k in REGION_SCORES:
            region[k].append(r[k])
        st, n, sc = window_scores(p, x, offset_of(rep, fam.length), fam.length)
        wn.append(n)
        starts.append(st)
        for k in ws:
            ws[k].append(sc[k])
        lens[i] = len(n)
        j = np.nonzero((st <= fam.site) & (st + WINSIZE > fam.site))[0]
        site_win.append(int(j[0]) if len(j) else -1)
    cat = lambda v: np.concatenate(v) if len(v) else np.zeros(0)  # noqa: E731
    return {"reps": reps, "offsets": np.concatenate([[0], np.cumsum(lens)]).astype(np.int64),
            "n": cat(wn).astype(np.int64), "starts": cat(starts).astype(np.int64),
            "site_window": np.array(site_win, dtype=np.int64),
            "region": {k: np.array(v) for k, v in region.items()},
            **{k: cat(v) for k, v in ws.items()}}


def detection(w: dict, rk, site: int, min_snps: int = MIN_SNPS, score: str = BASE):
    """(the site's window is in the top, a top window lies within NEAR)."""
    t = is_top(rk, w["n"], w[score], min_snps)
    off, sw = w["offsets"], w["site_window"]
    hit = np.zeros(len(sw), bool)
    near = np.zeros(len(sw), bool)
    for i in range(len(sw)):
        sl = slice(off[i], off[i + 1])
        ti, st = t[sl], w["starts"][sl]
        if 0 <= sw[i] < len(ti):
            hit[i] = ti[sw[i]]
        m = (st + WINSIZE - 1 >= site - NEAR) & (st <= site + NEAR)
        near[i] = bool(ti[m].any())
    return hit, near


def score_set(args) -> tuple:
    """Every table's rows for one (set, statistic)."""
    set_name, stat, boot = args
    rows, rrows, brows, mrows = [], [], [], []
    rng = np.random.default_rng(20261226)
    for fam in families(set_name, stat):
        nd = fam.data[fam.null]
        bins = M.Bins(M.freq(nd, fam.n_hap), nd["score"], stat in M.FREQ_BINNED)
        w = {name: per_replicate(fam, stat, bins, name)
             for name in [fam.null] + fam.sweeps}
        nw = w[fam.null]
        m0 = float(np.mean(nw["sum_abs"]) / max(np.mean(nw["n"]), 1e-9))
        nw["mean_shrunk"] = shrunk(nw["n"], nw["sum_abs"], m0)
        for name in fam.sweeps:
            w[name]["mean_shrunk"] = shrunk(w[name]["n"], w[name]["sum_abs"], m0)
        ranked_null = int((nw["n"] >= MIN_SNPS).sum())
        common = {"set": set_name, "stat": stat, "null": fam.null, "n_hap": fam.n_hap,
                  "length_kb": round(fam.length / 1000), "neutral_windows": ranked_null}
        # --- region scores (both published ones)
        for sc in REGION_SCORES:
            nv = nw["region"][sc]
            thr = float(np.quantile(nv, 0.99))
            for name in fam.sweeps:
                sv = w[name]["region"][sc]
                rrows.append(common | {"scenario": name, "group": group_of(name), "score": sc,
                                       "power": float((sv > thr).mean()), "reps": len(sv)})
        # --- the window grid
        for q, level in LEVELS:
            for sc in SCORES:
                rk = ranker(nw["n"], nw[sc], q)
                fpr = float(is_top(rk, nw["n"], nw[sc])[nw["n"] >= MIN_SNPS].mean())
                for name in fam.sweeps:
                    hit, near = detection(w[name], rk, fam.site, score=sc)
                    rows.append(common | {"scenario": name, "group": group_of(name),
                                          "score": sc, "level": level, "fpr": fpr,
                                          "power": float(hit.mean()), "near": float(near.mean()),
                                          "reps": len(hit)})
        # --- windows with few loci, and the shrunk mean, at the top 1%
        for ms in MIN_SNPS_LADDER:
            for sc in SCORES + ("mean_shrunk",):
                if ms != MIN_SNPS and sc == "mean_shrunk":
                    continue
                rk = ranker(nw["n"], nw[sc], 0.99, ms)
                keep = nw["n"] >= ms
                fpr = float(is_top(rk, nw["n"], nw[sc], ms)[keep].mean()) if keep.any() else float("nan")
                small = is_top(rk, nw["n"], nw[sc], ms)
                q10 = np.quantile(nw["n"][keep].astype(float), 0.1) if keep.any() else 0
                sparse = float(small[keep & (nw["n"] <= q10)].mean()) if keep.any() else float("nan")
                powers = []
                for name in fam.sweeps:
                    hit, _ = detection(w[name], rk, fam.site, ms, sc)
                    powers.append(hit.mean())
                mrows.append(common | {"score": sc, "min_snps": ms, "fpr": fpr,
                                       "fpr_sparsest_tenth": sparse,
                                       "ranked": int(keep.sum()),
                                       "power": float(np.mean(powers))})
        # --- paired bootstrap at the top 1%, the ranking rebuilt per resample
        nn = len(nw["site_window"])
        inull = rng.integers(0, nn, size=(boot, nn))
        isw = {name: rng.integers(0, len(w[name]["site_window"]),
                                 size=(boot, len(w[name]["site_window"]))) for name in fam.sweeps}
        per_rep = {sc: [nw[sc][nw["offsets"][i]:nw["offsets"][i + 1]] for i in range(nn)]
                   for sc in SCORES}
        per_rep_n = [nw["n"][nw["offsets"][i]:nw["offsets"][i + 1]] for i in range(nn)]
        curves = {}
        for sc in SCORES:
            vals = []
            for b in range(boot):
                ii = inull[b]
                rk = ranker(np.concatenate([per_rep_n[j] for j in ii]),
                            np.concatenate([per_rep[sc][j] for j in ii]), 0.99)
                ps = []
                for name in fam.sweeps:
                    hit, _ = detection(w[name], rk, fam.site, score=sc)
                    ps.append(hit[isw[name][b]].mean())
                vals.append(np.mean(ps))
            curves[sc] = np.array(vals)
        for sc in SCORES:
            diff = curves[sc] - curves[BASE]
            mean_power = np.mean([r["power"] for r in rows
                                  if r["score"] == sc and r["level"] == "1%"
                                  and r["null"] == fam.null])
            brows.append(common | {"score": sc, "base": BASE, "power": mean_power,
                                   "diff": float(diff.mean()),
                                   "lo": float(np.percentile(diff, 2.5)),
                                   "hi": float(np.percentile(diff, 97.5)), "boot": boot})
    return rows, rrows, brows, mrows


def write_csv(path: pathlib.Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    keys: list[str] = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with path.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)


def run(sets: list[str], jobs: int, boot: int) -> None:
    from concurrent.futures import ProcessPoolExecutor

    for set_name in sets:
        stats = SETS[set_name][0]
        t0 = time.time()
        parts = []
        with ProcessPoolExecutor(min(jobs, len(stats))) as ex:
            for part in ex.map(score_set, [(set_name, st, boot) for st in stats]):
                parts.append(part)
                print(f"  {set_name} {len(parts)}/{len(stats)} ({time.time()-t0:.0f}s)", flush=True)
        for name, idx in (("win", 0), ("region", 1), ("boot", 2), ("minsnps", 3)):
            write_csv(OUT / f"{name}_{set_name}.csv", [r for p in parts for r in p[idx]])
        print(f"{set_name}: {time.time()-t0:.0f}s", flush=True)


# --- the 1,000-haplotype set with the unphased statistics ------------------------


def big5_scenarios() -> list:
    return [sc for sc in S.grid()
            if sc.demography == "const" and sc.rates == "human" and sc.n_hap == 1000]


def simulate(binary: str, jobs: int, chunk: int = 25) -> None:
    """eval_windows.md's `big` set again, with unphased iHS and nSL: the same
    scenarios and replicate numbers, so the phased statistics would reproduce."""
    from concurrent.futures import ProcessPoolExecutor, as_completed

    stats = SETS["big5"][0]
    todo = []
    for sc in big5_scenarios():
        n = 500 if sc.is_neutral else 100
        for i in range(SIM_BASE, SIM_BASE + n, chunk):
            last = min(i + chunk, SIM_BASE + n)
            p = OUT / "raw" / "big5" / sc.name / f"r{i:06d}-{last:06d}.npz"
            if not p.exists():
                todo.append((binary, sc, stats, i, last, p))
    print(len(todo), "chunks", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(jobs) as ex:
        futs = [ex.submit(_sim_chunk, *t) for t in todo]
        for k, f in enumerate(as_completed(futs), 1):
            p, s = f.result()
            if k % 10 == 0 or k == len(todo):
                print(f"[{k}/{len(todo)}] {p} {s:.0f}s ({time.time()-t0:.0f}s)", flush=True)
    print("SIMULATED", flush=True)


def _sim_chunk(binary: str, sc, stats, first: int, last: int, path: pathlib.Path):
    t = time.time()
    rows = [R.run_replicate(binary, sc, r, stats) for r in range(first, last)]
    arr = {"reps": np.arange(first, last)}
    for st in stats:
        per = [r[st] for r in rows]
        arr[f"{st}.offsets"] = np.concatenate(
            [[0], np.cumsum([len(p["pos"]) for p in per])]).astype(np.int64)
        for col, dt in R.DTYPES.items():
            if col in per[0]:
                arr[f"{st}.{col}"] = np.concatenate([p[col] for p in per]).astype(dt)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp.npz")
    np.savez(tmp, **arr)
    os.replace(tmp, path)
    return path.name, time.time() - t


# --- ties in a real .windows file ------------------------------------------------


def read_windows(path) -> dict:
    """A `.windows` file as houki writes it: the columns a tie count needs.
    The XP statistics and Rsb carry two shares; the top one is used."""
    from evaluation import tables as T

    t = T.read(path)
    cols = set(t.columns)
    frac = "frac_extreme" if "frac_extreme" in cols else "frac_top"
    perc = "perc" if "perc" in cols else "perc_top"
    return {"n": t["n_snps"].to_numpy(), "frac": t[frac].to_numpy(dtype=float),
            "perc": t[perc].to_numpy(dtype=float)}


def tie_counts(w: dict) -> dict:
    """What a run can count: the ranked windows, those at each rank, the
    largest group of ranked windows tied at one share, and the windows tied
    at their locus-count group's 1% cutoff (the strict `>` leaves them out)."""
    ranked = (w["perc"] >= 0) & (w["n"] >= MIN_SNPS)
    n, frac = w["n"][ranked], w["frac"][ranked]
    row = {"windows": int(len(w["n"])), "ranked": int(ranked.sum()),
           "perc1": int((w["perc"] == 1).sum()), "perc5": int((w["perc"] == 5).sum())}
    if not ranked.any():
        return row | {"largest_tie": 0, "largest_tie_value": float("nan"),
                      "tied_at_cutoff": 0, "share_tied_at_cutoff": float("nan"),
                      "at_one": 0}
    vals, counts = np.unique(frac, return_counts=True)
    j = int(np.argmax(counts))
    rk = ranker(n, frac, 0.99)
    bounds, thr = rk
    b = np.minimum(np.searchsorted(bounds, n.astype(float), "left"), QBINS - 1)
    tied = int(np.sum(frac == thr[b]))
    return row | {"largest_tie": int(counts[j]), "largest_tie_value": float(vals[j]),
                  "tied_at_cutoff": tied, "share_tied_at_cutoff": tied / len(frac),
                  "at_one": int(np.sum(frac >= 1.0))}


def ties(label: str, paths: list[str]) -> list[dict]:
    rows = []
    for p in paths:
        stat = pathlib.Path(p).name.split(".")[1]
        rows.append({"panel": label, "statistic": stat, "file": pathlib.Path(p).name}
                    | tie_counts(read_windows(p)))
        print(rows[-1], flush=True)
    return rows


# --- one genome's windows under the three measures ----------------------------------


def read_measures(path) -> dict:
    """A one-sided statistic's detail-layout `.windows` file: each ranked
    window's rank, share, largest score and mean, keyed by chromosome and
    start."""
    from evaluation import tables as T

    t = T.read(path, columns=("chr", "start", "n_snps", "frac_extreme", "perc", "score", "mean_norm"))
    t = t[t["n_snps"] >= MIN_SNPS]
    return {(c, int(s)): {"perc": int(p), "share": float(f), "top": float(x), "mean": float(m)}
            for c, s, f, p, x, m in zip(t["chr"], t["start"], t["frac_extreme"], t["perc"],
                                        t["score"], t["mean_norm"])}


def top_lists(by: dict, k: int = 20) -> dict:
    """What the lists of one genome share. `by[measure]` is `read_measures`
    of the file `houki norm --win-rank measure` wrote, for share, mean and
    top. "Saturated" windows have a share of 1.00, which the share cannot
    order: the counts say where the other two measures put them."""
    first = {m: {w for w, r in by[m].items() if r["perc"] == 1} for m in by}
    vals = by["share"]
    sat = {w for w, r in vals.items() if r["share"] >= 1.0}
    lowest = max(r["perc"] for r in vals.values())
    best = {m: set(sorted(vals, key=lambda w: -vals[w][m])[:k]) for m in ("mean", "top")}
    row = {"ranked": len(vals), "saturated": len(sat), "k": k}
    for m in by:
        row[f"rank1_{m}"] = len(first[m])
        row[f"saturated_rank1_{m}"] = len(sat & first[m])
        row[f"saturated_last_{m}"] = sum(by[m][w]["perc"] == lowest for w in sat)
    for a, b in (("share", "mean"), ("share", "top"), ("mean", "top")):
        row[f"rank1_{a}_and_{b}"] = len(first[a] & first[b])
    for m in ("mean", "top"):
        row[f"best_{m}_saturated"] = len(best[m] & sat)
    row["best_mean_and_top"] = len(best["mean"] & best["top"])
    return row


# --- houki's `--win-rank` from a .norm file: the brute force ------------------------


def houki_quantile(sorted_vals: list[float], f: float) -> float:
    """src/post/norm.rs `quantile`, step for step: the position f * (n - 1),
    interpolated between its two neighbours. numpy's differs in the last bit,
    which matters where a window ties its group's cutoff."""
    n = len(sorted_vals)
    if n == 0:
        return 0.0
    index = f * (n - 1)
    lhs = int(index)
    delta = index - lhs
    if lhs >= n - 1:
        return sorted_vals[n - 1]
    return (1.0 - delta) * sorted_vals[lhs] + delta * sorted_vals[lhs + 1]


def read_norm(path, stat: str) -> list[tuple[str, int, float]]:
    """(chromosome, position, normalised score) of every row of a `.norm`
    file, in file order."""
    col = f"norm_{stat}"
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_pos, i_z = head.index("pos"), head.index(col)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[i_pos]), float(f[i_z])))
    return rows


def read_norm_gz(path, stat: str) -> list[tuple[str, int, float]]:
    """`read_norm` of a `.gz` (BGZF) file."""
    import gzip

    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_pos, i_z = head.index("pos"), head.index(f"norm_{stat}")
        rows = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[i_pos]), float(f[i_z])))
    return rows


def lay_windows(rows, winsize: int, step: int | None = None, offset: int = 0) -> list[dict]:
    """The windows of `rows` as houki lays them: per chromosome, from 1 +
    offset to the last window that holds its last locus, empty ones included.
    Each window keeps its loci's scores in position order."""
    step = step or winsize
    by_chrom: dict[str, list[tuple[int, float]]] = {}
    for c, pos, z in rows:
        by_chrom.setdefault(c, []).append((pos, z))
    out = []
    for c, loci in by_chrom.items():
        last = loci[-1][0]
        start = 1 + offset
        while start <= last:
            end = start + winsize - 1
            out.append({"chrom": c, "start": start,
                        "z": [z for pos, z in loci if start <= pos <= end]})
            start += step
    return out


def window_measures(z: list[float], stat: str, measure: str,
                    crit: float = 2.0) -> tuple[float, float, float]:
    """The quantity each of houki's three rank columns ranks a window by
    (extreme, positive, negative; for XP and Rsb, with the top tail second
    and the bottom third). `measure` is share, mean or top; a window with
    loci. The extreme column of a two-tailed statistic takes sizes."""
    n = len(z)
    one_sided = stat == "ihh12"
    if measure == "share":
        pos = sum(x >= crit for x in z) / n
        neg = 0.0 if one_sided else sum(x <= -crit for x in z) / n
        ext = pos if one_sided else (sum(x >= crit or x <= -crit for x in z) / n)
        return ext, pos, neg
    total = 0.0
    for x in z:                      # position order, as the Rust sum
        total += x
    mean = total / n
    if measure == "mean":
        if one_sided:
            return mean, mean, -mean
        sa = 0.0
        for x in z:
            sa += abs(x)
        return sa / n, mean, -mean
    top = max(z)
    return (top if one_sided else max(abs(x) for x in z)), top, -min(z)


def houki_ranks(windows: list[dict], stat: str, measure: str, min_snps: int = 10,
                qbins: int = 10, crit: float = 2.0) -> list[list[int]]:
    """The three rank columns (1, 5, 100, or -1 unranked) of every window,
    ranked together across chromosomes as houki ranks them: quantile bins of
    locus count, the strict `>` on the bin's 99th and 95th percentile."""
    n = [len(w["z"]) for w in windows]
    ok = [i for i, k in enumerate(n) if k >= min_snps and k > 0]
    perc = [[-1, -1, -1] for _ in windows]
    if not ok:
        return perc
    m = {i: window_measures(windows[i]["z"], stat, measure, crit) for i in ok}
    counts = sorted(float(n[i]) for i in ok)
    bounds = [houki_quantile(counts, (b + 1) / qbins) for b in range(qbins)]

    def bin_of(k: int) -> int:
        for b, q in enumerate(bounds):
            if k <= q:
                return b
        return qbins - 1

    for col in range(3):
        by_bin: list[list[float]] = [[] for _ in range(qbins)]
        for i in ok:
            by_bin[bin_of(n[i])].append(m[i][col])
        tops = []
        for v in by_bin:
            v.sort()
            tops.append((houki_quantile(v, 0.99), houki_quantile(v, 0.95)))
        for i in ok:
            t1, t5 = tops[bin_of(n[i])]
            x = m[i][col]
            perc[i][col] = 1 if x > t1 else 5 if x > t5 else 100
    return perc


# --- tables ----------------------------------------------------------------------


def read_rows(path: pathlib.Path) -> list[dict]:
    if not path.exists():
        return []
    rows = list(csv.DictReader(path.open()))
    for r in rows:
        for k, v in r.items():
            if k in ("set", "stat", "null", "scenario", "group", "score", "base",
                     "level", "panel", "statistic", "file"):
                continue
            try:
                r[k] = float(v)
            except ValueError:
                pass
    return rows


# A family whose region is short holds too few neutral windows for a 1%
# window cutoff (research.md 3.35's cells are 96 kb to 1.1 Mb long): the
# tables use the families that reach this many, and a 0.1% cutoff needs ten
# times as many again.
MIN_NEUTRAL_WINDOWS = 1_000


def mean_of(rows: list[dict], key: str = "power", **where) -> float:
    sel = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in where.items())]
    sel = [r for r in sel if r.get("neutral_windows", np.inf) >= MIN_NEUTRAL_WINDOWS]
    if where.get("level") == "0.1%":
        sel = [r for r in sel if r.get("neutral_windows", np.inf) >= 10 * MIN_NEUTRAL_WINDOWS]
    return float(np.mean([r[key] for r in sel])) if sel else float("nan")


def fmt(head: list[str], body: list[list[str]]) -> str:
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(["---"] * len(head)) + "|"]
    out += ["| " + " | ".join(row) + " |" for row in body]
    return "\n".join(out)


def table(out: pathlib.Path) -> pathlib.Path:
    parts = ["# Scoring a window: the tables", ""]
    sets = [s for s in SETS if (OUT / f"win_{s}.csv").exists()]
    # detection per set, statistic and score, at both levels
    body = []
    for s in sets:
        rows = read_rows(OUT / f"win_{s}.csv")
        for st in SETS[s][0]:
            cells = [s, LABEL[st]]
            for sc in SCORES:
                one = mean_of(rows, stat=st, score=sc, level="1%")
                tenth = mean_of(rows, stat=st, score=sc, level="0.1%")
                cells.append(f"{one:.2f}/" + ("-" if np.isnan(tenth) else f"{tenth:.2f}"))
            f1 = mean_of(rows, "fpr", stat=st, score="share", level="1%")
            nw = mean_of(rows, "neutral_windows", stat=st, score="share", level="1%")
            cells += [f"{f1:.4f}", f"{nw:.0f}"]
            body.append(cells)
    parts += ["## Detection of the sweep's window, top 1% / top 0.1%", "",
              fmt(["set", "statistic", *SCORES, "share FPR 1%", "neutral windows"], body), ""]
    # paired bootstrap
    body = []
    for s in sets:
        rows = read_rows(OUT / f"boot_{s}.csv")
        for st in SETS[s][0]:
            cells = [s, LABEL[st]]
            for sc in SCORES[1:]:
                sel = [r for r in rows if r["stat"] == st and r["score"] == sc
                       and r.get("neutral_windows", np.inf) >= MIN_NEUTRAL_WINDOWS]
                if not sel:
                    cells.append("")
                    continue
                d = float(np.mean([r["diff"] for r in sel]))
                lo = float(np.mean([r["lo"] for r in sel]))
                hi = float(np.mean([r["hi"] for r in sel]))
                verdict = "gain" if (lo > 0 and d >= 0.03) else ("loss" if (hi < 0 and d <= -0.03) else "")
                cells.append(f"{d:+.3f} [{lo:+.3f}, {hi:+.3f}] {verdict}".strip())
            body.append(cells)
    parts += ["## Paired bootstrap against the share, top 1%", "",
              fmt(["set", "statistic", *SCORES[1:]], body), ""]
    # region scores
    body = []
    for s in sets:
        rows = read_rows(OUT / f"region_{s}.csv")
        for st in SETS[s][0]:
            body.append([s, LABEL[st]] + [f"{mean_of(rows, stat=st, score=sc):.2f}"
                                          for sc in REGION_SCORES])
    parts += ["## Regions of +-250 kb, both published scores", "",
              fmt(["set", "statistic", *REGION_SCORES], body), ""]
    # min_snps ladder
    body = []
    for s in sets:
        rows = read_rows(OUT / f"minsnps_{s}.csv")
        for st in SETS[s][0]:
            for sc in SCORES + ("mean_shrunk",):
                cells = [s, LABEL[st], sc]
                for ms in MIN_SNPS_LADDER:
                    p = mean_of(rows, stat=st, score=sc, min_snps=float(ms))
                    f = mean_of(rows, "fpr", stat=st, score=sc, min_snps=float(ms))
                    sp = mean_of(rows, "fpr_sparsest_tenth", stat=st, score=sc, min_snps=float(ms))
                    cells.append("" if np.isnan(p) else f"{p:.2f} ({f:.4f}, {sp:.3f})")
                body.append(cells)
    parts += ["## --min-snps: power (realised FPR, FPR in the sparsest tenth)", "",
              fmt(["set", "statistic", "score", *[f"min {m}" for m in MIN_SNPS_LADDER]], body), ""]
    tie = read_rows(OUT / "ties.csv")
    if tie:
        body = [[r["panel"], r["statistic"], f"{r['ranked']:.0f}", f"{r['perc1']:.0f}",
                 f"{r['perc5']:.0f}", f"{r['largest_tie']:.0f}", f"{r['largest_tie_value']:.3f}",
                 f"{r['tied_at_cutoff']:.0f}", f"{r['share_tied_at_cutoff']:.3f}",
                 f"{r['at_one']:.0f}"] for r in tie]
        parts += ["## Ties of the share on real output", "",
                  fmt(["panel", "statistic", "ranked", "perc 1", "perc 5", "largest tie",
                       "at share", "tied at the 1% cutoff", "share of ranked", "at share 1.00"],
                      body), ""]
    out.mkdir(parents=True, exist_ok=True)
    path = out / "tables.md"
    path.write_text("\n".join(parts) + "\n")
    return path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("sets", nargs="+", choices=list(SETS))
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--boot", type=int, default=300)
    p = sub.add_parser("simulate")
    p.add_argument("binary")
    p.add_argument("--jobs", type=int, default=8)
    p = sub.add_parser("ties")
    p.add_argument("label")
    p.add_argument("files", nargs="+")
    p = sub.add_parser("tops")
    p.add_argument("share")
    p.add_argument("mean")
    p.add_argument("top")
    p = sub.add_parser("table")
    p.add_argument("--out", type=pathlib.Path, default=OUT)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        run(a.sets, a.jobs, a.boot)
    elif a.cmd == "simulate":
        simulate(a.binary, a.jobs)
    elif a.cmd == "ties":
        rows = read_rows(OUT / "ties.csv") + ties(a.label, a.files)
        write_csv(OUT / "ties.csv", rows)
        print(OUT / "ties.csv")
    elif a.cmd == "tops":
        for name, value in top_lists({m: read_measures(getattr(a, m))
                                      for m in ("share", "mean", "top")}).items():
            print(f"{name}\t{value}")
    else:
        print(table(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
