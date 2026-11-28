"""iHH12 standardised with the local marker density (research.md 3.13),
against the genome-wide standardisation houki and
selscan norm --ihh12 use. Python only, on shape.py's stored cores
(`shape.py run --density`) and on a houki iHH12 output of a real genome.

The score of a locus, n_w being the panel's loci within w bp on each side:

    shipped   z of iHH12 over all loci (one bin);
    sqrt      z of iHH12 x sqrt(n_w): houki's --density-norm;
    log       z of ln iHH12 - a ln n_w, a fixed or the least-squares slope
              over the loci the normalisation is fitted on (a = -0.5 ranks
              the loci as sqrt does; its z has another scale).

`design`: a "genome" is a pool of neutral sets of different marker density
(mutation rate or thinning), or one set alone (the reference: each
density's sweeps against their own null). Each method is fitted on the pool; a region
(one replicate) scores its largest z over the cores within 25 kb of the
site; the threshold is the pool's 99th percentile. (The share of cores
with z >= 2 saturates in so short a region: over 1% of neutral regions
reach 1.) Reported: every neutral
set's mean z and its share of regions above the threshold (0.01 each if the
method is density-free), and the power of the sweep sets at each density.

`real`: on a houki `.ihh12.out`, the share of the top 1% of 250 kb windows
(by the share of loci with z >= 2, and by the largest z) that lie in the
sparsest 10% of windows, and the windows tied at the top score.

Run: `python -I prototype/evaluation/density.py design --root bench/results/p2`
     `python -I prototype/evaluation/density.py real bench/results/tshr/chicken.ihh12.out`
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import shape as H  # noqa: E402

WINDOWS = ("100k", "500k", "1000k")
SLOPES = (None, -0.5, -0.6)  # None: fitted
REAL_WIN = 250_000
REAL_COV = (100_000, 500_000, 1_000_000)


# --- the methods -----------------------------------------------------------------


def methods() -> list[tuple[str, str | None, float | None, bool]]:
    """(label, window or None, slope or None for fitted, raw scale)."""
    out = [("shipped", None, 0.0, True)]
    for w in WINDOWS:
        out.append((f"sqrt {w}", w, -0.5, True))
        for a in SLOPES:
            out.append((f"log {w} " + ("fitted" if a is None else f"a={a:g}"), w, a, False))
    return out


def transform(x: np.ndarray, v: np.ndarray, a: float, raw: bool) -> np.ndarray:
    """The score standardised: v exp(-a x) on the raw scale, ln v - a x on
    the log scale (x = ln n_w)."""
    return v * np.exp(-a * x) if raw else np.log(v) - a * x


def fit(x: np.ndarray, v: np.ndarray, slope: float | None, raw: bool) -> tuple[float, float, float]:
    """(a, mean, sd) of the transformed score; a fitted on the logs."""
    a = float(np.polyfit(x, np.log(v), 1)[0]) if slope is None else slope
    r = transform(x, v, a, raw)
    return a, float(r.mean()), float(r.std(ddof=1))


# --- simulated genomes -------------------------------------------------------------


def columns(d: dict, window: str | None):
    ok = np.isfinite(d["ihh12"]) & (d["ihh12"] > 0)
    x = np.log(d[f"nloc_{window}"][ok]) if window else np.zeros(int(ok.sum()))
    return x, d["ihh12"][ok], d["rep"][ok]


def region(z: np.ndarray, rep: np.ndarray, nrep: int) -> np.ndarray:
    """Per replicate: the largest z. No core: 0 (no evidence)."""
    m = np.full(nrep, -np.inf)
    np.maximum.at(m, rep, z)
    return np.where(np.isfinite(m), m, 0.0)


def density_of(name: str) -> str:
    """The set's marker density against the human-rate panel."""
    if "-thin" in name:
        return name.split("-thin")[1].split("-")[0]
    return "4" if "chicken" in name else "1"


def design(root: pathlib.Path, n_hap: int, neutral_reps: int, sweep_reps: int) -> list[dict]:
    sets = [s for s in H.sets(n_hap, density=True) if (root / f"{s.name}.npz").exists()]
    data = {s.name: H.load(root, s.name) for s in sets}
    nulls = [s.name for s in sets if s.sc.is_neutral and not s.hotspot]
    hotspot = [s.name for s in sets if s.hotspot]
    sweeps = [s.name for s in sets if not s.sc.is_neutral]
    nrep = {s.name: neutral_reps if s.sc.is_neutral else sweep_reps for s in sets}
    if not nulls:
        return []
    # One genome per density (its own null: the reference for that density's
    # sweeps), then all of them together.
    genomes = {f"only x{density_of(n)}": [n] for n in nulls}
    if len(nulls) > 1:
        genomes["mixed"] = nulls
    rows = []
    for gname, pool in genomes.items():
        for label, window, slope, raw in methods():
            cols = {n: columns(data[n], window) for n in data}
            a, mu, sd = fit(np.concatenate([cols[n][0] for n in pool]),
                            np.concatenate([cols[n][1] for n in pool]), slope, raw)
            z = {n: (transform(x, v, a, raw) - mu) / sd for n, (x, v, _) in cols.items()}
            reg = {n: region(z[n], cols[n][2], nrep[n]) for n in data}
            thr = float(np.quantile(np.concatenate([reg[n] for n in pool]), 0.99))
            row = {"n": n_hap, "genome": gname, "method": label, "a": a}
            for n in nulls + hotspot:
                tag = "hotspot" if n in hotspot else f"x{density_of(n)}"
                row[f"z {tag}"] = float(z[n].mean())
                row[f"fpr {tag}"] = float(np.mean(reg[n] > thr))
            for dens in sorted({density_of(n) for n in sweeps}, key=float):
                p = [float(np.mean(reg[n] > thr)) for n in sweeps if density_of(n) == dens]
                row[f"power x{dens}"] = float(np.mean(p))
                row[f"min x{dens}"] = float(np.min(p))
            rows.append(row)
    return rows


# --- a real genome -----------------------------------------------------------------


def read_ihh12(path: pathlib.Path):
    chrom, pos, v = [], [], []
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        ic, ip, iv = head.index("chr"), head.index("pos"), head.index("ihh12")
        for line in f:
            a = line.split("\t")
            chrom.append(a[ic])
            pos.append(int(a[ip]))
            v.append(float(a[iv]))
    return np.array(chrom), np.array(pos), np.array(v)


def local_counts(chrom: np.ndarray, pos: np.ndarray, w: int) -> np.ndarray:
    """Loci within w bp on each side, per bp of that window inside the
    chromosome's first to last locus (so a chromosome end is not sparse),
    as houki's DensitySpec::scores; scaled to the full window: loci per
    2w bp."""
    n = np.zeros(len(pos))
    start = np.flatnonzero(np.r_[True, chrom[1:] != chrom[:-1]])
    for a, b in zip(start, np.r_[start[1:], len(pos)]):
        p = pos[a:b]
        k = np.searchsorted(p, p + w, "right") - np.searchsorted(p, p - w, "left")
        span = np.minimum(p + w, p[-1]) - np.maximum(p - w, p[0])
        n[a:b] = k / np.maximum(span, 1) * (2 * w)
    return n


def real(path: pathlib.Path) -> list[dict]:
    chrom, pos, v = read_ihh12(path)
    keep = v > 0
    chrom, pos, v = chrom[keep], pos[keep], v[keep]
    _, ci = np.unique(chrom, return_inverse=True)
    _, wi, wn = np.unique(ci.astype(np.int64) * 100_000 + (pos - 1) // REAL_WIN,
                          return_inverse=True, return_counts=True)
    okw = wn >= 10
    sparse = wn <= np.quantile(wn[okw], 0.1)
    k = max(1, round(0.01 * int(okw.sum())))
    rows = []

    def add(label, a, z):
        frac = np.bincount(wi, weights=(z >= 2).astype(float)) / wn
        mx = np.full(len(wn), -np.inf)
        np.maximum.at(mx, wi, z)
        row = {"method": label, "a": a, "loci z>=2": float(np.mean(z >= 2))}
        for name, score in (("frac", frac), ("max", mx)):
            s = np.where(okw, score, -np.inf)
            top = np.argsort(-s, kind="stable")[:k]
            row[f"{name}: sparse share"] = float(sparse[top].mean())
            row[f"{name}: tied at top"] = int((s == s[top[0]]).sum())
            row[f"{name}: median loci"] = float(np.median(wn[top]))
        rows.append(row)

    add("shipped", 0.0, (v - v.mean()) / v.std(ddof=1))
    for w in REAL_COV:
        x = np.log(local_counts(chrom, pos, w))
        for label, slope, raw in ((f"sqrt {w // 1000}k", -0.5, True),
                                  (f"log {w // 1000}k fitted", None, False)):
            a, mu, sd = fit(x, v, slope, raw)
            add(label, a, (transform(x, v, a, raw) - mu) / sd)
    print(f"{len(v)} loci, {int(okw.sum())} windows of {REAL_WIN // 1000} kb with >= 10 loci "
          f"(median {np.median(wn[okw]):.0f} loci); top {k}")
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("design")
    d.add_argument("--root", type=pathlib.Path, default=pathlib.Path("bench/results/p2"))
    d.add_argument("--neutral-reps", type=int, default=500)
    d.add_argument("--sweep-reps", type=int, default=200)
    r = sub.add_parser("real")
    r.add_argument("ihh12", type=pathlib.Path)
    r.add_argument("--out", type=pathlib.Path)
    a = ap.parse_args(argv)
    if a.cmd == "design":
        for n in (100, 1000):
            root = a.root / f"n{n}"
            if not root.exists():
                continue
            t = H.fmt_rows(design(root, n, a.neutral_reps, a.sweep_reps))
            (root / "density.tsv").write_text(t)
            print(t)
    else:
        t = H.fmt_rows(real(a.ihh12))
        if a.out:
            a.out.write_text(t)
        print(t)
    return 0


if __name__ == "__main__":
    sys.exit(main())
