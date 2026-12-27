"""Scores that contrast no allele classes against a null that knows the local
rate (research.md 3.48).

    python -I prototype/evaluation/allelefree.py check
    python -I prototype/evaluation/allelefree.py run SET [--jobs 12] [--houki BIN]
    python -I prototype/evaluation/allelefree.py table [SET...]
    python -I prototype/evaluation/allelefree.py holdout [--part heldout|discovery|all]
    python -I prototype/evaluation/allelefree.py cost [REPS]

`run` is `sim`, `score` and `power` in turn (each is a command of its own).
Every command takes `--root DIR` (default bench/results/power1226/allelefree;
the raw chunks, the scores and the bootstrap draws are large and not in git).
`table` writes tables_<set>.md from power_<set>.csv, win_<set>.csv and the
bootstrap draws; `holdout` and `cost` print their tables.

SET: unif (uniform rate, control), maps (deCODE segments), big (1,000
haplotypes, middle rate, and the lowest rate decile's neutral regions), bigu
(1,000 haplotypes, uniform), mid3 and mid3u (300 haplotypes), bigr (the rate
classes at 1,000 haplotypes; its neutral and middle-rate chunks are those of
`big`, linked into raw/bigr).

Per replicate the script keeps houki's per-locus iHS, nSL and iHH12 (the shipped
binary) and the allele-free prototypes computed from the PBWT divergence array
of each side, at every locus of the central region (`big`: within 250 kb of the
centre). Replicate numbers start at BASE = 70,000 (fresh seeds).

Scores per locus, two-sided, from the sorted divergence X of one side (X_i is
the distance from the core to the first site at which neighbours i, i+1 of the
sorted order differ, capped at REACH). Merging from the largest X down gives
the pair count P(x) and so EHH(x) = P(x) / C(M,2) and the family count k(x):

  hscan   mean over all pairs of the shared tract, uncut:  sum_j loss_j X_j / C(M,2),
          summed over the two sides (H-scan; iHH1K at K = 1 with no cutoff)
  hscan05 the same truncated where EHH falls below 0.05 (houki's iHH12 rule):
          sum_j loss_j min(X_j, x_c) / C(M,2)
  ibd<t>  share of pairs sharing more than t on one side, mean of the two sides
          (the per-side IBD rate = EHH(t)); t = 25 kb, 100 kb
  clock   mean over k in LADDER of log[EHH(k) (k+1) / 2], summed over the sides
  clockf  the same over hier.clocks(M), the full ladder of the distance-free score
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import pathlib
import re
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import pbwt_hier as hier  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

ROOT = pathlib.Path("bench/results/power1226/allelefree")
HERE = ROOT                # the output directory; main() sets it from --root
BIN = os.environ.get("HOUKI_BIN", "target/release/houki")
BASE = 70_000
REACH = 1_000_000          # houki's --max-extend default
MAF = 0.05
CUT = 0.05                 # houki's EHH cutoff, for hscan05
LADDER = (8, 12, 20)       # the pre-registered clock ladder (its rungs sit inside the default cutoff)
IBD_T = (25_000, 100_000)  # per-side IBD thresholds (two-sided 50 kb, 200 kb)
DENS_W = 500_000           # the density covariate's window, one side (research.md 3.13)
PROTO = ("hscan", "hscan05", "ibd25", "ibd100", "clock", "clockm", "clockf")
HOUKI_STATS = ("ihs", "nsl", "ihh12")
SITE = S.SITE_VCF          # in central coordinates, after R.central
HALF = 250_000
HALF2 = 25_000
CRIT = 2.0
TOPK = 10
WINSIZE = 100_000
MIN_SNPS, QBINS = 10, 10


# --- the panel and the scores -------------------------------------------------


def panel(ts):
    """(pos, G) as houki keeps them: 1-based, duplicate positions dropped,
    then MAF < 0.05 dropped (pairs.py's rule)."""
    pos = 1 + np.rint(ts.tables.sites.position).astype(np.int64)
    G = ts.genotype_matrix().astype(np.uint8)
    dup = np.zeros(len(pos), bool)
    same = pos[1:] == pos[:-1]
    dup[1:] |= same
    dup[:-1] |= same
    pos, G = pos[~dup], G[~dup]
    m = G.shape[1]
    n1 = G.sum(1, dtype=np.int64)
    maf = np.minimum(n1, m - n1) / m
    keep = maf >= MAF
    return pos[keep], G[keep]


def side_X(pos, G, cores):
    """(C, M-1) distance from each core to the first differing site, per
    neighbour pair of the sorted order of the sites before the core."""
    st = hier.pbwt(G, cores - 1)
    p = np.concatenate([[pos[0]], pos])  # p[d] = pos[d-1]; d = 0 is the region's end
    X = np.empty((len(cores), G.shape[1] - 1))
    for j, c in enumerate(cores):
        _, d = st[int(c) - 1]
        X[j] = pos[int(c)] - p[d[1:]]
    return np.minimum(X, REACH)


def side_scores(X, m, ladder_full):
    """The one-side parts of every score, from the divergence array."""
    cm = m * (m - 1) / 2.0
    Xs, loss, _, _ = hier.merges(X)
    P = np.cumsum(loss, 1)
    E = P / cm
    out = {}
    out["hscan"] = (loss * Xs).sum(1) / cm / 1e6
    # truncate where EHH falls below the cutoff: x_c is the largest x with EHH >= CUT
    j0 = np.argmax(E >= CUT, axis=1)
    xc = Xs[np.arange(len(Xs)), j0]
    out["hscan05"] = (loss * np.minimum(Xs, xc[:, None])).sum(1) / cm / 1e6
    for t in IBD_T:
        out[f"ibd{t // 1000}"] = (loss * (Xs > t)).sum(1) / cm
    mid = [k for k in ladder_full if k <= m / 8]
    for name, ks in (("clock", LADDER), ("clockm", mid), ("clockf", ladder_full)):
        v = [np.log(np.maximum(E[:, m - 1 - k], 1.0 / cm) * (k + 1) / 2.0) for k in ks if k <= m - 1]
        out[name] = np.mean(v, 0)
    return out


def proto_scores(pos, G, cores):
    """{score: per-core array}, two-sided."""
    m = G.shape[1]
    n = len(pos)
    ladder_full = hier.clocks(m)
    acc = {}
    for p, g, c in ((pos, G, cores), (-pos[::-1], G[::-1], n - 1 - cores)):
        o = np.argsort(c)
        X = side_X(p, g, c[o])
        s = side_scores(X, m, ladder_full)
        inv = np.empty_like(o)
        inv[o] = np.arange(len(o))
        for k, v in s.items():
            acc[k] = acc.get(k, 0) + v[inv]
    for t in IBD_T:  # the IBD rate is a mean of the two sides, not a sum
        acc[f"ibd{t // 1000}"] = acc[f"ibd{t // 1000}"] / 2.0
    return acc


def density(pos, w=DENS_W):
    """Loci within w bp on each side, per bp of that window inside the panel
    (src/post/norm.rs DensitySpec, as research.md 3.13)."""
    k = np.searchsorted(pos, pos + w, "right") - np.searchsorted(pos, pos - w, "left")
    span = np.minimum(pos + w, pos[-1]) - np.maximum(pos - w, pos[0])
    return k / np.maximum(span, 1)


def replicate(sc, rep, core_half):
    ts = S.simulate(sc, rep)
    vcf = R.vcf_bytes(ts)
    out = {}
    for st in HOUKI_STATS:
        d = R.central(R.one_stat(BIN, st, vcf, [], sc.n_hap), sc.flank)
        out[f"{st}.pos"] = d["pos"].astype(np.int32)
        out[f"{st}.dac"] = d["dac"].astype(np.uint16)
        out[f"{st}.score"] = d["score"].astype(np.float32)
    pos, G = panel(ts)
    site = SITE + sc.flank
    near = np.abs(pos - site) <= core_half + REACH
    pos, G = pos[near], G[near]
    cores = np.flatnonzero(np.abs(pos - site) <= core_half)
    cores = cores[(cores > 0) & (cores < len(pos) - 1)]
    dens = density(pos)
    out["p.pos"] = (pos[cores] - sc.flank).astype(np.int32)
    out["p.dac"] = G[cores].sum(1).astype(np.uint16)
    out["p.dens"] = dens[cores].astype(np.float32)
    if len(cores):
        for k, v in proto_scores(pos, G, cores).items():
            out["p." + k] = v.astype(np.float32)
    else:
        for k in PROTO:
            out["p." + k] = np.zeros(0, np.float32)
    out["rate"] = np.array([S.segment(sc.rmap, rep)[2] if sc.rmap in S.RMAPS_REAL else 1.0])
    return out


def chunk(sc, a, b, path, core_half):
    t0 = time.time()
    rows = [replicate(sc, r, core_half) for r in range(a, b)]
    arr = {"reps": np.arange(a, b)}
    for st in HOUKI_STATS + ("p",):
        lens = [len(r[f"{st}.pos"]) for r in rows]
        arr[f"{st}.offsets"] = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        for col in [k.split(".", 1)[1] for k in rows[0] if k.startswith(st + ".")]:
            arr[f"{st}.{col}"] = np.concatenate([r[f"{st}.{col}"] for r in rows])
    arr["rate"] = np.concatenate([r["rate"] for r in rows])
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp.npz")
    np.savez(tmp, **arr)
    os.replace(tmp, path)
    return str(path.relative_to(HERE)), time.time() - t0


# --- the sets ------------------------------------------------------------------


def sweep_set(n, rmap):
    b = lambda **k: S.Scenario("const", "human", n, flank=S.FLANK, rmap=rmap, **k)  # noqa: E731
    return [b(kind="hard", end_freq=0.7, s=0.01),
            b(kind="hard", end_freq=S.COMPLETE, s=0.05),
            b(kind="hard", end_freq=S.COMPLETE, s=0.01, age=2000),
            b(kind="soft", end_freq=S.COMPLETE, s=0.05, start_freq=0.01),
            b(kind="soft", end_freq=S.COMPLETE, s=0.05, start_freq=0.05)]


def neutral(n, rmap):
    return S.Scenario("const", "human", n, "neutral", flank=S.FLANK, rmap=rmap)


def sets(name):
    """[(scenario, replicates, core half-width)]"""
    if name == "unif":
        return ([(neutral(100, "u"), 1000, 1_000_000)]
                + [(sc, 300, 1_000_000) for sc in sweep_set(100, "u")])
    if name == "maps":
        out = [(neutral(100, "d"), 1000, 1_000_000),
               (neutral(100, "dlo"), 500, 1_000_000),
               (neutral(100, "dhi"), 500, 1_000_000)]
        for m in ("dlo", "dmid", "dhi"):
            out += [(sc, 300, 1_000_000) for sc in sweep_set(100, m)]
        return out
    if name == "big":
        out = [(neutral(1000, "d"), 800, 1_000_000), (neutral(1000, "dlo"), 600, 1_000_000)]
        out += [(sc, 400, 1_000_000) for sc in sweep_set(1000, "dmid")]
        return out
    if name == "mid3u":
        return ([(neutral(300, "u"), 600, 1_000_000)]
                + [(sc, 250, 1_000_000) for sc in sweep_set(300, "u")])
    if name == "bigr":  # the rate classes at 1,000 haplotypes; the neutral and
        # dmid chunks are symlinked from raw/big (same scenarios, same seeds)
        out = [(neutral(1000, "d"), 800, 1_000_000), (neutral(1000, "dlo"), 600, 1_000_000),
               (neutral(1000, "dhi"), 400, 1_000_000)]
        out += [(sc, 400, 1_000_000) for sc in sweep_set(1000, "dmid")]
        for m in ("dlo", "dhi"):
            out += [(sc, 200, 1_000_000) for sc in sweep_set(1000, m)]
        return out
    if name == "mid3":
        out = [(neutral(300, "d"), 600, 1_000_000), (neutral(300, "dlo"), 400, 1_000_000)]
        out += [(sc, 250, 1_000_000) for sc in sweep_set(300, "dmid")]
        return out
    if name == "bigu":
        return ([(neutral(1000, "u"), 400, 1_000_000)]
                + [(sc, 150, 1_000_000) for sc in sweep_set(1000, "u")])
    raise SystemExit(name)


def cmd_sim(a):
    todo = []
    for sc, n, ch in sets(a.set):
        for i in range(BASE, BASE + n, 25):
            p = HERE / "raw" / a.set / sc.name / f"r{i:06d}-{min(i + 25, BASE + n):06d}.npz"
            if not p.exists():
                todo.append((sc, i, min(i + 25, BASE + n), p, ch))
    print(len(todo), "chunks", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(a.jobs) as ex:
        fs = [ex.submit(chunk, *t) for t in todo]
        for k, f in enumerate(as_completed(fs), 1):
            p, s = f.result()
            if k % 10 == 0 or k == len(todo):
                print(f"[{k}/{len(todo)}] {p} {s:.0f}s ({time.time() - t0:.0f}s)", flush=True)
    print("DONE", flush=True)


# --- scoring -------------------------------------------------------------------


ALL_SCORES = PROTO + HOUKI_STATS
STANDS = ("gw", "dec", "cov")
REGION = ("frac2", "top10", "max", "mean")


def load(setname, name):
    paths = sorted(glob.glob(str(HERE / "raw" / setname / name / "r*.npz")))
    if not paths:
        raise FileNotFoundError(name)
    cs = [dict(np.load(p)) for p in paths]
    out = {"reps": np.concatenate([c["reps"] for c in cs]),
           "rate": np.concatenate([c["rate"] for c in cs]),
           "nhap": int(re.search(r"-n(\d+)-", name).group(1))}
    for st in HOUKI_STATS + ("p",):
        lens = np.concatenate([np.diff(c[f"{st}.offsets"]) for c in cs])
        out[f"{st}.offsets"] = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        for col in [k.split(".", 1)[1] for k in cs[0] if k.startswith(st + ".") and not k.endswith("offsets")]:
            out[f"{st}.{col}"] = np.concatenate([c[f"{st}.{col}"] for c in cs])
    return out


TWO_SIDED = ("ihs", "nsl")  # frequency bins and |z|, as houki norm does


def raw_of(d, score):
    """(offsets, pos, raw score, density, replicate index per locus, freq)."""
    st = "p" if score in PROTO else score
    off = d[f"{st}.offsets"]
    pos = d[f"{st}.pos"].astype(np.int64)
    v = d[f"{st}.{score}" if score in PROTO else f"{st}.score"].astype(np.float64)
    if score in PROTO:
        dens = d["p.dens"].astype(np.float64)
    else:  # houki's loci: the density of the prototype's loci, matched by position
        dens = np.full(len(v), np.nan)
        po, pp, pd = d["p.offsets"], d["p.pos"].astype(np.int64), d["p.dens"].astype(np.float64)
        for i in range(len(off) - 1):
            a, b = pp[po[i]:po[i + 1]], pos[off[i]:off[i + 1]]
            if len(a) == 0 or len(b) == 0:
                continue
            j = np.clip(np.searchsorted(a, b), 0, len(a) - 1)
            dens[off[i]:off[i + 1]] = np.where(a[j] == b, pd[po[i]:po[i + 1]][j], np.nan)
    rep = np.repeat(np.arange(len(off) - 1), np.diff(off))
    nhap = d["nhap"]
    fr = d[f"{st}.dac"].astype(np.float64) / nhap
    return off, pos, v, dens, rep, fr


def decile_edges(rates):
    return np.quantile(rates, np.linspace(0, 1, 11)[1:-1])


def fit(nulls, score):
    """The three standardisations, fitted on the genome's neutral replicates.
    nulls: the genome null's loaded arrays."""
    off, pos, v, dens, rep, fr = raw_of(nulls, score)
    ok = np.isfinite(v)
    if score in TWO_SIDED:  # iHS and nSL: 100 frequency bins, |z| (houki norm)
        par = {"gw": M.Bins(fr, v, True)}
        r = nulls["rate"]
        edges = decile_edges(r)
        b = np.searchsorted(edges, r[rep], "right")
        par["dec"] = (edges, [M.Bins(fr[b == j], v[b == j], True) if (b == j).sum() > 500 else None
                              for j in range(10)])
        par["cov"] = None
        return par
    par = {"gw": (v[ok].mean(), v[ok].std(ddof=1))}
    # rate deciles of the neutral replicates
    r = nulls["rate"]
    edges = decile_edges(r)
    b = np.searchsorted(edges, r[rep], "right")
    mu = np.array([v[ok & (b == j)].mean() if (ok & (b == j)).any() else np.nan for j in range(10)])
    sd = np.array([v[ok & (b == j)].std(ddof=1) if (ok & (b == j)).sum() > 2 else np.nan for j in range(10)])
    par["dec"] = (edges, mu, sd)
    # density covariate, no map: raw ~ a + b log10(density)
    g = ok & np.isfinite(dens) & (dens > 0)
    if g.sum() > 100:
        x = np.log10(dens[g])
        A = np.column_stack([np.ones(g.sum()), x])
        coef, *_ = np.linalg.lstsq(A, v[g], rcond=None)
        res = v[g] - A @ coef
        par["cov"] = (coef, res.mean(), res.std(ddof=1))
    else:
        par["cov"] = (np.array([0.0, 0.0]), 0.0, 1.0)
    return par


def zs(d, score, par, stand):
    off, pos, v, dens, rep, fr = raw_of(d, score)
    if score in TWO_SIDED:
        if stand == "cov":
            return np.full(len(v), np.nan)
        if stand == "gw":
            return np.abs(par["gw"].normalise(fr, v))
        edges, bins = par["dec"]
        b = np.searchsorted(edges, d["rate"][rep], "right")
        out = np.full(len(v), np.nan)
        for j in range(10):
            m = b == j
            if m.any() and bins[j] is not None:
                out[m] = np.abs(bins[j].normalise(fr[m], v[m]))
        return out
    if stand == "gw":
        mu, sd = par["gw"]
        return (v - mu) / sd
    if stand == "dec":
        edges, mu, sd = par["dec"]
        b = np.searchsorted(edges, d["rate"][rep], "right")
        return (v - mu[b]) / sd[b]
    coef, rm, rs = par["cov"]
    with np.errstate(invalid="ignore", divide="ignore"):
        x = np.log10(np.where(dens > 0, dens, np.nan))
    return (v - coef[0] - coef[1] * x - rm) / rs


def offset_of(rep):
    return int(np.random.default_rng([zlib.crc32(b"allelefree-1226"), int(rep)]).integers(0, WINSIZE))


def region_scores(d, score, z, half):
    off = d[f"{'p' if score in PROTO else score}.offsets"]
    pos = d[f"{'p' if score in PROTO else score}.pos"].astype(np.int64)
    nrep = len(off) - 1
    out = {k: np.zeros(nrep) for k in REGION}
    for i in range(nrep):
        sl = slice(off[i], off[i + 1])
        p, x = pos[sl], z[sl]
        g = np.isfinite(x)
        p, x = p[g], x[g]
        m = (p >= SITE - half) & (p <= SITE + half)
        xs = x[m]
        if len(xs) == 0:
            continue
        out["frac2"][i] = np.mean(xs >= CRIT)
        out["max"][i] = xs.max()
        out["mean"][i] = xs.mean()
        k = min(TOPK, len(xs))
        out["top10"][i] = np.partition(xs, len(xs) - k)[len(xs) - k:].mean()
    return out


def window_scores(d, score, z, reps):
    """Ragged per-replicate 100 kb windows: counts and the four summaries."""
    off = d[f"{'p' if score in PROTO else score}.offsets"]
    pos = d[f"{'p' if score in PROTO else score}.pos"].astype(np.int64)
    cnt, frac, wmax, wmean, wtop, site_w, lens = [], [], [], [], [], [], []
    for i, rep in enumerate(reps):
        sl = slice(off[i], off[i + 1])
        p, x = pos[sl], z[sl]
        g = np.isfinite(x)
        p, x = p[g], x[g]
        o = offset_of(rep)
        nwin = (S.LENGTH - o) // WINSIZE
        starts = 1 + o + WINSIZE * np.arange(nwin)
        kk = (p - 1 - o) // WINSIZE
        ins = (p >= 1 + o) & (kk < nwin)
        kk, xin = kk[ins], x[ins]
        c = np.bincount(kk, minlength=nwin).astype(np.int64)
        e = np.bincount(kk, weights=(xin >= CRIT).astype(float), minlength=nwin)
        f = np.where(c > 0, e / np.maximum(c, 1), 0.0)
        mx = np.zeros(nwin); mn = np.zeros(nwin); tp = np.zeros(nwin)
        order = np.argsort(kk, kind="stable")
        ks, xs = kk[order], xin[order]
        edges = np.searchsorted(ks, np.arange(nwin + 1))
        for j in range(nwin):
            aa, bb = edges[j], edges[j + 1]
            if bb > aa:
                vv = xs[aa:bb]
                mx[j] = vv.max(); mn[j] = vv.mean()
                k = min(TOPK, len(vv))
                tp[j] = np.partition(vv, len(vv) - k)[len(vv) - k:].mean()
        cnt.append(c); frac.append(f); wmax.append(mx); wmean.append(mn); wtop.append(tp)
        sw = np.nonzero((starts <= SITE) & (starts + WINSIZE > SITE))[0]
        site_w.append(int(sw[0]) if len(sw) else -1)
        lens.append(nwin)
    return {"n": np.concatenate(cnt), "frac_extreme": np.concatenate(frac),
            "wmax": np.concatenate(wmax), "wmean": np.concatenate(wmean),
            "wtop10": np.concatenate(wtop),
            "offsets": np.concatenate([[0], np.cumsum(lens)]).astype(np.int64),
            "site_window": np.array(site_w)}


GENOME_NULL = {"unif": "u", "maps": "d", "big": "d", "bigu": "u", "mid3": "d", "bigr": "d", "mid3u": "u"}


def cmd_score(a):
    n_hap = sets(a.set)[0][0].n_hap
    allsets = sets(a.set)
    names = [sc.name for sc, _, _ in allsets]
    gn = neutral(n_hap, GENOME_NULL[a.set]).name
    nulls = load(a.set, gn)
    windows = True
    t0 = time.time()
    have = [sc for sc in ALL_SCORES
            if sc not in PROTO or f"p.{sc}" in nulls]
    for score in have:
        par = fit(nulls, score)
        res = {}
        for nm in names:
            d = nulls if nm == gn else load(a.set, nm)
            r = {}
            for st in STANDS:
                z = zs(d, score, par, st)
                for half, tag in ((HALF, "250"), (HALF2, "25")):
                    for k, v in region_scores(d, score, z, half).items():
                        r[f"{st}.{tag}.{k}"] = v
                if windows:
                    w = window_scores(d, score, z, d["reps"])
                    for k, v in w.items():
                        r[f"w.{st}.{k}"] = v
            r["reps"] = d["reps"]
            r["rate"] = d["rate"]
            res[nm] = r
            del d
        out = HERE / f"scores_{a.set}_{score}.npz"
        np.savez(out, **{f"{nm}|{k}": v for nm, rr in res.items() for k, v in rr.items()})
        print(out.name, f"{time.time() - t0:.0f}s", flush=True)
    print("SCORED", flush=True)


# --- power ---------------------------------------------------------------------


def group(name):
    if "neutral" in name:
        return "neutral"
    if "soft-x0.01" in name:
        return "soft 1%"
    if "soft-x0.05" in name:
        return "soft 5%"
    if "age" in name:
        return "old"
    if "complete" in name:
        return "complete"
    return "ongoing"


def rmap_of(name):
    for m in ("dlo", "dmid", "dhi", "d", "u"):
        if name.endswith("-m" + m):
            return m
    return "u"


def ranker(counts, vals, q):
    ok = counts >= MIN_SNPS
    c, v = counts[ok].astype(float), vals[ok]
    if len(c) == 0:
        return None
    bounds = np.quantile(np.sort(c), [(b + 1) / QBINS for b in range(QBINS)])
    b = np.minimum(np.searchsorted(bounds, c, "left"), QBINS - 1)
    thr = np.array([np.quantile(v[b == j], q) if (b == j).any() else np.inf for j in range(QBINS)])
    return bounds, thr


def is_top(rk, counts, vals):
    if rk is None:
        return np.zeros(len(counts), bool)
    bounds, thr = rk
    b = np.minimum(np.searchsorted(bounds, counts.astype(float), "left"), QBINS - 1)
    return (counts >= MIN_SNPS) & (vals > thr[b])


def read(path):
    z = np.load(path)
    out = {}
    for k in z.files:
        nm, key = k.split("|", 1)
        out.setdefault(nm, {})[key] = z[k]
    return out


def cmd_power(a):
    n_hap = sets(a.set)[0][0].n_hap
    gn = neutral(n_hap, GENOME_NULL[a.set]).name
    rng = np.random.default_rng(20261226)
    rows, wrows = [], []
    boot = {}
    for score in ALL_SCORES:
        if not (HERE / f"scores_{a.set}_{score}.npz").exists():
            continue
        d = read(HERE / f"scores_{a.set}_{score}.npz")
        fam = sorted(n for n in d if "neutral" not in n)
        neut = sorted(n for n in d if "neutral" in n)
        nul = d[gn]
        nn = len(nul["reps"])
        if "inull" not in boot:
            boot["inull"] = rng.integers(0, nn, size=(a.boot, nn))
            boot["isw"] = {n: rng.integers(0, len(d[n]["reps"]), size=(a.boot, len(d[n]["reps"])))
                           for n in fam}
        inull, isw = boot["inull"], boot["isw"]
        for st in STANDS:
            for tag in ("250", "25"):
                for rs in REGION:
                    key = f"{st}.{tag}.{rs}"
                    nv = nul[key]
                    thr = float(np.quantile(nv, 0.99))
                    thr_b = np.quantile(nv[inull], 0.99, axis=1)
                    per = []
                    for n in fam:
                        sv = d[n][key]
                        rows.append({"set": a.set, "score": score, "stand": st, "half": tag,
                                     "region": rs, "scenario": n, "group": group(n),
                                     "rmap": rmap_of(n), "power": float(np.mean(sv > thr)),
                                     "n": len(sv)})
                        per.append((sv[isw[n]] > thr_b[:, None]).mean(1))
                    for n in neut:
                        sv = d[n][key]
                        rows.append({"set": a.set, "score": score, "stand": st, "half": tag,
                                     "region": rs, "scenario": n, "group": "neutral",
                                     "rmap": rmap_of(n), "power": float(np.mean(sv > thr)),
                                     "n": len(sv)})
                    np.savez(HERE / f"boot_{a.set}_{score}_{st}_{tag}_{rs}.npz",
                             per=np.array(per), names=np.array(fam))
        # windows
        if f"w.gw.n" in nul:
            for st in STANDS:
                for ws in ("frac_extreme", "wmax", "wmean", "wtop10"):
                    for q, lvl in ((0.99, "1%"), (0.999, "0.1%")):
                        nc, nv = nul[f"w.{st}.n"], nul[f"w.{st}.{ws}"]
                        rk = ranker(nc, nv, q)
                        top = is_top(rk, nc, nv)
                        fpr = float(top[nc >= MIN_SNPS].mean())
                        for n in fam + neut:
                            dd = d[n]
                            o = dd[f"w.{st}.offsets"]
                            sw = dd[f"w.{st}.site_window"].astype(np.int64)
                            t = is_top(rk, dd[f"w.{st}.n"], dd[f"w.{st}.{ws}"])
                            hit = np.array([bool(t[o[i] + sw[i]]) if 0 <= sw[i] < o[i + 1] - o[i]
                                            else False for i in range(len(sw))])
                            wrows.append({"set": a.set, "score": score, "stand": st, "wscore": ws,
                                          "level": lvl, "scenario": n, "group": group(n),
                                          "rmap": rmap_of(n), "fpr": fpr,
                                          "power": float(hit.mean()), "n": len(sw)})
        print(score, "done", flush=True)
    for nm, data in (("power", rows), ("win", wrows)):
        if not data:
            continue
        p = HERE / f"{nm}_{a.set}.csv"
        with p.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
        print(p)


# --- the check against brute force ----------------------------------------------


def brute(pos, G, c, m):
    """Exact per-side pair lengths at core c by direct comparison."""
    L = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1, m):
            s = c - 1
            while s >= 0 and G[s, i] == G[s, j]:
                s -= 1
            L[i, j] = L[j, i] = pos[c] - (pos[s] if s >= 0 else pos[0])
    return L


def cmd_check(a):
    rng = np.random.default_rng(7)
    for trial in range(3):
        m, nsite = 16, 120
        G = (rng.random((nsite, m)) < rng.uniform(0.1, 0.6, (nsite, 1))).astype(np.uint8)
        G[:, 3:8] = G[:, 3:4]
        pos = np.sort(rng.choice(200_000, nsite, replace=False)).astype(np.int64) + 1
        cores = np.array([40, 70, 100])
        X = side_X(pos, G, cores)
        s = side_scores(X, m, hier.clocks(m))
        cm = m * (m - 1) / 2
        for j, c in enumerate(cores):
            L = brute(pos, G, int(c), m)
            iu = np.triu_indices(m, 1)
            want_mean = np.minimum(L[iu], REACH).mean() / 1e6
            assert abs(want_mean - s["hscan"][j]) < 1e-9, (want_mean, s["hscan"][j])
            for t in IBD_T:
                want = float(np.mean(np.minimum(L[iu], REACH) > t))
                assert abs(want - s[f"ibd{t // 1000}"][j]) < 1e-12
            for k in hier.clocks(m):
                nfam = len(np.unique(np.sort(np.minimum(L[iu], REACH))))  # not used
            # EHH at k families against direct haplotype comparison
            for sidx in range(int(c) - 1, -1, -8):
                x = pos[int(c)] - pos[sidx]
                _, cn = np.unique(G[sidx:int(c)].T, axis=0, return_counts=True)
                pairs = (cn * (cn - 1) / 2).sum()
                got = float((np.minimum(L[iu], REACH) > x).sum())
                assert got == pairs, (x, got, pairs)
        print(f"trial {trial}: hscan, the IBD rates and the pair counts equal the brute force")
    hier.test()


def main(argv=None):
    global HERE, BIN
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("sim", "score", "power", "run", "check", "table", "holdout", "cost"))
    ap.add_argument("set", nargs="*", default=[])
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--root", type=pathlib.Path, default=ROOT)
    ap.add_argument("--houki", default=BIN)
    ap.add_argument("--part", choices=("heldout", "discovery", "all"), default="heldout",
                    help="holdout: which replicates of the 1,000-haplotype set")
    ap.add_argument("--out", type=pathlib.Path, help="table: where tables_<set>.md go (default: the root)")
    a = ap.parse_args(argv)
    HERE, BIN = a.root, a.houki
    if a.cmd == "table":
        from evaluation import allelefree_tables as T
        T.HERE, T.OUT = HERE, a.out
        T.main(a.set or ["maps", "unif", "big", "bigu", "mid3", "mid3u", "bigr"])
    elif a.cmd == "holdout":
        from evaluation import allelefree_tables as T
        T.HERE = HERE
        T.holdout(a.part)
    elif a.cmd == "cost":
        from evaluation import allelefree_cost as C
        C.main(int(a.set[0]) if a.set else 20)
    elif a.cmd == "check":
        cmd_check(a)
    else:
        a.set = a.set[0] if a.set else "unif"
        for step in (("sim", "score", "power") if a.cmd == "run" else (a.cmd,)):
            {"sim": cmd_sim, "score": cmd_score, "power": cmd_power}[step](a)


if __name__ == "__main__":
    main()
