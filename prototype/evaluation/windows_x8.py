"""X8: window reporting (`--winsize`, `--crit-val`), research.md 3.27 (E26).

Re-scores the stored default runs of X4 (E1's msprime panels, no flanks,
`evaluate.py run --exp x4`): no new simulation. Each 2 Mb replicate is
treated as a stretch of a genome made of the neutral replicates, and laid
into windows as houki's window summary does (src/post/windows.rs):

    windows of W bp; a locus is extreme at |z| >= crit (iHH12: z >= crit);
    windows with fewer than MIN_SNPS loci are not ranked; ranked windows
    fall into QBINS bins by quantiles of their locus count; a window is in
    the top 1% when its extreme fraction is above its bin's 99th percentile.

Locus counts, bins and percentiles come from the neutral windows only (the
genome a sweep is ranked against), z from the null's normalisation
(metrics.Bins). The window grid starts at a random offset in [0, W) per
replicate (seeded by the replicate), as a sweep falls anywhere relative to
a genome's windows; only windows wholly inside the replicate are counted.

Per panel, statistic, W and crit:

    fpr      share of ranked neutral windows in the top 1%
    power    share of sweep replicates whose window holding the selected
             site is in the top 1% (an unranked window is not)
    power250 share whose windows reach a top-1% window within 250 kb of the
             site (overlapping [site - 250 kb, site + 250 kb]); null250 the
             same share among neutral replicates

    python -I prototype/evaluation/windows_x8.py [--root bench/results/rec/x4] [--out bench/results/rec/x8]
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys
import zlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

WINSIZES = (50_000, 100_000, 250_000, 500_000)  # houki's default 100 kb
CRITS = (2.0, 2.5)  # houki's default 2
MIN_SNPS, QBINS, TOP = 10, 10, 0.99
NEAR = 250_000
STATS = ("ihs", "nsl", "ihh12", "uihs", "unsl")
LABEL = {"ihs": "iHS", "nsl": "nSL", "ihh12": "iHH12", "uihs": "unphased iHS", "unsl": "unphased nSL"}


def offsets(reps: np.ndarray, w: int) -> np.ndarray:
    return np.array([np.random.default_rng([zlib.crc32(b"x8-offset"), int(r), w]).integers(0, w)
                     for r in reps])


def windows(d: dict, z: np.ndarray, reps: np.ndarray, w: int, crit: float, one_sided: bool):
    """Per replicate: (window starts, loci, extreme loci), the windows wholly
    inside [1, LENGTH] from the replicate's offset."""
    off = d["offsets"]
    pos = d["pos"].astype(np.int64)
    out = []
    for i, o in enumerate(offsets(reps, w)):
        p, x = pos[off[i]:off[i + 1]], z[off[i]:off[i + 1]]
        good = ~np.isnan(x)
        p, x = p[good], x[good]
        nwin = (S.LENGTH - o) // w
        starts = 1 + o + w * np.arange(nwin)
        k = (p - 1 - o) // w
        inside = (p >= 1 + o) & (k < nwin)
        k, x = k[inside], x[inside]
        ext = x >= crit if one_sided else np.abs(x) >= crit
        out.append((starts, np.bincount(k, minlength=nwin), np.bincount(k, weights=ext, minlength=nwin)))
    return out


def ranker(null_wins):
    """houki's rank() on the neutral windows: returns top(n, frac) -> bool."""
    n = np.concatenate([c for _, c, _ in null_wins])
    e = np.concatenate([x for _, _, x in null_wins])
    ok = (n >= MIN_SNPS) & (n > 0)
    counts = np.sort(n[ok].astype(float))
    bounds = np.array([np.quantile(counts, (b + 1) / QBINS) for b in range(QBINS)])

    def bin_of(c):
        b = np.searchsorted(bounds, c, "left")  # first bound with c <= bound
        return np.minimum(b, QBINS - 1)

    frac = e[ok] / n[ok]
    b = bin_of(n[ok])
    thr = np.array([np.quantile(np.sort(frac[b == j]), TOP) if (b == j).any() else np.inf
                    for j in range(QBINS)])

    def top(c, x):
        c = np.asarray(c)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = np.where(c > 0, x / np.maximum(c, 1), 0.0)
        return (c >= MIN_SNPS) & (c > 0) & (f > thr[bin_of(c)])

    return top, ok.sum()


def hits(wins, top, w):
    """(site window in the top 1%, a top-1% window within NEAR) per replicate."""
    site, near = [], []
    for starts, c, x in wins:
        t = top(c, x)
        j = np.nonzero((starts <= S.SITE_VCF) & (starts + w > S.SITE_VCF))[0]
        site.append(bool(t[j].any()) if len(j) else False)
        m = (starts + w - 1 >= S.SITE_VCF - NEAR) & (starts <= S.SITE_VCF + NEAR)
        near.append(bool(t[m].any()))
    return np.array(site), np.array(near)


def evaluate_panel(args) -> list[dict]:
    root, dem, rates, n = args
    scs = [sc for sc in S.x4_grid() if not sc.opts and (sc.demography, sc.rates, sc.n_hap) == (dem, rates, n)]
    null = next(sc for sc in scs if sc.is_neutral)
    data = {sc.name: M.load(root, sc.name, stats=STATS) for sc in scs}
    rows = []
    for st in STATS:
        nd = data[null.name][st]
        bins = M.Bins(M.freq(nd, n), nd["score"], st in M.FREQ_BINNED)
        one = st in M.ONE_SIDED
        z = {name: bins.normalise(M.freq(d[st], n), d[st]["score"]) for name, d in data.items()}
        for w in WINSIZES:
            for crit in CRITS:
                nw = windows(nd, z[null.name], data[null.name]["reps"], w, crit, one)
                top, ranked = ranker(nw)
                fpr = np.mean(np.concatenate([top(c, x)[(c >= MIN_SNPS)] for _, c, x in nw]))
                _, null_near = hits(nw, top, w)
                for sc in scs:
                    if sc.is_neutral:
                        continue
                    d = data[sc.name]
                    site, near = hits(windows(d[st], z[sc.name], d["reps"], w, crit, one), top, w)
                    rows.append({"demography": dem, "rates": rates, "n_hap": n, "stat": st, "winsize": w,
                                 "crit": crit, "scenario": sc.name, "fpr": fpr, "null250": null_near.mean(),
                                 "power": site.mean(), "power250": near.mean(), "reps": len(site),
                                 "ranked_null_windows": int(ranked)})
    return rows


def evaluate(root: pathlib.Path, out: pathlib.Path, jobs: int) -> pathlib.Path:
    from concurrent.futures import ProcessPoolExecutor

    panels = [(d, r, n) for d in S.DEMOGRAPHIES for r in S.RATES for n in S.SIZES]
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for part in ex.map(evaluate_panel, [(root, *p) for p in panels]):
            rows.extend(part)
    out.mkdir(parents=True, exist_ok=True)
    path = out / "metrics_x8.csv"
    with path.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    return path


def report(out: pathlib.Path) -> pathlib.Path:
    from evaluation.report import fmt_table

    rows = list(csv.DictReader(open(out / "metrics_x8.csv")))
    for r in rows:
        for k in ("fpr", "null250", "power", "power250"):
            r[k] = float(r[k])
    panels = [(d, r, n) for d in S.DEMOGRAPHIES for r in S.RATES for n in S.SIZES]
    parts = ["# X8: window size and critical value", "",
             "Window-level power at the top 1% of neutral windows (E1's panels, X4's default runs). "
             "Cells per panel: power of the site's window; mean over the sweeps.", ""]
    for st in STATS:
        head = ["winsize", "crit", "fpr (range)"] + [f"{d} {r} {n}" for d, r, n in panels] + ["const mean", "bottleneck mean"]
        body = []
        for w in WINSIZES:
            for c in CRITS:
                sel = [x for x in rows if x["stat"] == st and int(x["winsize"]) == w and float(x["crit"]) == c]
                cells = [f"{w // 1000} kb", f"{c:g}"]
                f = sorted({(x["demography"], x["rates"], x["n_hap"]): x["fpr"] for x in sel}.values())
                cells.append(f"{f[0]:.4f}-{f[-1]:.4f}")
                pm = {}
                for d, r, n in panels:
                    v = [x["power"] for x in sel if (x["demography"], x["rates"], x["n_hap"]) == (d, r, str(n))]
                    pm[(d, r, n)] = np.mean(v)
                    cells.append(f"{np.mean(v):.2f}")
                for d in S.DEMOGRAPHIES:
                    cells.append(f"{np.mean([v for k, v in pm.items() if k[0] == d]):.2f}")
                body.append(cells)
        parts += [f"## {LABEL[st]}: power of the site's window", "", fmt_table(head, body), ""]
        body = []
        for w in WINSIZES:
            for c in CRITS:
                sel = [x for x in rows if x["stat"] == st and int(x["winsize"]) == w and float(x["crit"]) == c]
                for d in S.DEMOGRAPHIES:
                    s2 = [x for x in sel if x["demography"] == d]
                    body.append([f"{w // 1000} kb", f"{c:g}", d, f"{np.mean([x['power250'] for x in s2]):.2f}",
                                 f"{np.mean(list({(x['rates'], x['n_hap']): x['null250'] for x in s2}.values())):.3f}"])
        parts += [f"## {LABEL[st]}: a top-1% window within 250 kb", "",
                  fmt_table(["winsize", "crit", "demography", "sweeps", "neutral"], body), ""]
    path = out / "report_x8.md"
    path.write_text("\n".join(parts))
    return path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path("bench/results/rec/x4"))
    ap.add_argument("--out", type=pathlib.Path, default=pathlib.Path("bench/results/rec/x8"))
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--report-only", action="store_true")
    a = ap.parse_args(argv)
    if not a.report_only:
        print(evaluate(a.root, a.out, a.jobs))
    print(report(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
