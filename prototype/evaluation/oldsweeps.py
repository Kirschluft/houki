"""Old complete sweeps: the per-side IBD rate against nucleotide diversity in
windows (research.md 3.49).

    python -I prototype/evaluation/oldsweeps.py check
    python -I prototype/evaluation/oldsweeps.py run SET [--jobs 8] [--houki BIN]
    python -I prototype/evaluation/oldsweeps.py table [--out DIR]

SET: maps (deCODE segments, 100 haplotypes), unif (uniform rate), maps1k and
unif1k (1,000 haplotypes), stress and stress1k (neutral regions with a
bottleneck and with a mutation rate halved over 200 kb). `run` is `sim` and
`score` in turn (each a command of its own); `table` reads the scores and
writes tables.md, results.md (the numbered tables) and win.csv to --out
(default: the root). The root, bench/results/power1226/oldsweeps unless
--root says otherwise, holds the raw chunks and the scores, which are large and
not in git.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import allelefree as af  # noqa: E402
from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

ROOT = pathlib.Path("bench/results/power1226/oldsweeps")
HERE = ROOT          # main() sets it from --root
BASE, BASE_STRESS = 90_000, 95_000
T = 25_000
STEP = 10_000
L = S.LENGTH
SITE = S.SITE_VCF
HOUKI = ("ihs", "nsl", "ihh12")
WIDTHS = {"100": 100_000, "50": 50_000}
LOCI = ("ibd25", "comb") + HOUKI
WIN = ("pi100", "pi50", "d100", "d50")
SCORES = ("ibd25", "pi100", "pi50", "d100", "d50", "comb") + HOUKI
PRIMARY = {"ibd25": "top10", "pi100": "max", "pi50": "max", "d100": "max", "d50": "max",
           "comb": "top10", "ihh12": "top10", "ihs": "frac2", "nsl": "frac2"}
WPRIMARY = {"ibd25": "wmean", "pi100": "direct", "pi50": "direct", "d100": "direct",
            "d50": "direct", "comb": "wmean", "ihh12": "wmax", "ihs": "wmean", "nsl": "wmean"}
STANDS = ("gw", "dec")
REGION = ("frac2", "top10", "max", "mean")


# --- sets ----------------------------------------------------------------------

def sweep_types(n, m):
    b = lambda **k: S.Scenario("const", "human", n, flank=S.FLANK, rmap=m, **k)  # noqa: E731
    old = lambda s, a: b(kind="hard", end_freq=S.COMPLETE, s=s, age=a)  # noqa: E731
    return [b(kind="hard", end_freq=0.7, s=0.01),
            b(kind="hard", end_freq=S.COMPLETE, s=0.05),
            b(kind="soft", end_freq=S.COMPLETE, s=0.05, start_freq=0.01),
            b(kind="soft", end_freq=S.COMPLETE, s=0.05, start_freq=0.05),
            old(0.01, 500), old(0.01, 1000), old(0.01, 2000), old(0.01, 4000),
            old(0.05, 500), old(0.05, 2000)]


def neutral(n, m, demo="const", tag=""):
    return S.Scenario(demo, "human", n, "neutral", flank=S.FLANK, rmap=m, opts=tag)


def dirname(sc):
    return sc.name


def sets(name):
    """[(scenario, first replicate, count)]"""
    if name in ("maps", "maps1k"):
        n, big = (100, False) if name == "maps" else (1000, True)
        nn, nd, ns = (400, 300, 150) if big else (1000, 500, 300)
        out = [(neutral(n, "d"), BASE, nn), (neutral(n, "dlo"), BASE, nd),
               (neutral(n, "dhi"), BASE, nd)]
        out += [(sc, BASE, ns) for sc in sweep_types(n, "dmid")]
        if not big:
            for m in ("dlo", "dhi"):
                out.append((sweep_types(n, m)[6], BASE, ns))
        return out
    if name in ("unif", "unif1k"):
        n, nn, ns = (100, 1000, 300) if name == "unif" else (1000, 400, 150)
        return [(neutral(n, "u"), BASE, nn)] + [(sc, BASE, ns) for sc in sweep_types(n, "u")]
    if name in ("stress", "stress1k"):
        n, nn = (100, 1000) if name == "stress" else (1000, 400)
        return [(neutral(n, "u", "bottleneck"), BASE_STRESS, nn),
                (neutral(n, "u", tag="mutdip"), BASE_STRESS, nn)]
    raise SystemExit(name)


def simulate(sc, rep):
    if sc.opts != "mutdip":
        return S.simulate(sc, rep)
    import msprime
    seed_a, seed_m = sc.seeds(rep)
    length = L + 2 * sc.flank
    site = S.SITE + sc.flank
    ts = msprime.sim_ancestry(samples=sc.n_hap // 2, ploidy=2, sequence_length=length,
                              recombination_rate=S.RECOMBINATION,
                              population_size=S.N, random_seed=seed_a)
    mu = S.MUTATION[sc.rates]
    rm = msprime.RateMap(position=[0, site - 100_000, site + 100_000, length],
                         rate=[mu, mu / 2, mu])
    return msprime.sim_mutations(ts, rate=rm, random_seed=seed_m,
                                 model=msprime.BinaryMutationModel())


# --- per replicate -------------------------------------------------------------

def ibd_rate(X, t):
    """Share of pairs sharing more than t: runs of X > t in the sorted order."""
    m1 = X.shape[1]
    idx = np.arange(m1)
    on = X > t
    last_off = np.maximum.accumulate(np.where(on, -1, idx), axis=1)
    return ((idx - last_off) * on).sum(1) / ((m1 + 1) * m1 / 2.0)


def ibd_scores(pos, G, cores):
    n = len(pos)
    acc = 0
    for p, g, c in ((pos, G, cores), (-pos[::-1], G[::-1], n - 1 - cores)):
        o = np.argsort(c)
        v = ibd_rate(af.side_X(p, g, c[o]), T)
        inv = np.empty_like(o)
        inv[o] = np.arange(len(o))
        acc = acc + v[inv]
    return acc / 2.0


def replicate(sc, rep):
    ts = simulate(sc, rep)
    vcf = R.vcf_bytes(ts)
    out = {}
    for st in HOUKI:
        d = R.central(R.one_stat(af.BIN, st, vcf, [], sc.n_hap), sc.flank)
        out[f"{st}.pos"] = d["pos"].astype(np.int32)
        out[f"{st}.dac"] = d["dac"].astype(np.uint16)
        out[f"{st}.score"] = d["score"].astype(np.float32)
    # every segregating site of the central region, for pi and D
    pos = 1 + np.rint(ts.tables.sites.position).astype(np.int64) - sc.flank
    count = ts.genotype_matrix().sum(1, dtype=np.int64)
    keep = (pos >= 1) & (pos <= L) & (count > 0) & (count < sc.n_hap)
    out["s.pos"] = pos[keep].astype(np.int32)
    out["s.dac"] = count[keep].astype(np.uint16)
    p, G = af.panel(ts)
    cores = np.flatnonzero((p > sc.flank) & (p <= sc.flank + L))
    cores = cores[(cores > 0) & (cores < len(p) - 1)]
    out["p.pos"] = (p[cores] - sc.flank).astype(np.int32)
    out["p.dac"] = G[cores].sum(1).astype(np.uint16)
    out["p.ibd25"] = ibd_scores(p, G, cores).astype(np.float32)
    real = sc.rmap in S.RMAPS_REAL
    out["rate"] = np.array([S.segment(sc.rmap, rep)[2] if real else 1.0])
    return out


PREFIXES = HOUKI + ("s", "p")


def chunk(sc, a, b, path):
    t0 = time.time()
    rows = [replicate(sc, r) for r in range(a, b)]
    arr = {"reps": np.arange(a, b)}
    for st in PREFIXES:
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


def cmd_sim(a):
    todo = []
    for sc, base, n in sets(a.set):
        for i in range(base, base + n, 25):
            p = HERE / "raw" / a.set / sc.name / f"r{i:06d}.npz"
            if not p.exists():
                todo.append((sc, i, min(i + 25, base + n), p))
    print(len(todo), "chunks", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(a.jobs) as ex:
        fs = [ex.submit(chunk, *t) for t in todo]
        for k, f in enumerate(as_completed(fs), 1):
            p, s = f.result()
            if k % 20 == 0 or k == len(todo):
                print(f"[{k}/{len(todo)}] {p} {s:.0f}s ({time.time() - t0:.0f}s)", flush=True)
    print("DONE", a.set, flush=True)


# --- scoring -------------------------------------------------------------------

def load(setname, sc):
    paths = sorted(glob.glob(str(HERE / "raw" / setname / sc.name / "r??????.npz")))
    assert paths, sc.name
    cs = [dict(np.load(p)) for p in paths]
    out = {"reps": np.concatenate([c["reps"] for c in cs]),
           "rate": np.concatenate([c["rate"] for c in cs]), "nhap": sc.n_hap}
    for st in PREFIXES:
        lens = np.concatenate([np.diff(c[f"{st}.offsets"]) for c in cs])
        out[f"{st}.offsets"] = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        for col in [k.split(".", 1)[1] for k in cs[0] if k.startswith(st + ".") and not k.endswith("offsets")]:
            out[f"{st}.{col}"] = np.concatenate([c[f"{st}.{col}"] for c in cs])
    out["rep_of"] = {st: np.repeat(np.arange(len(out["reps"])), np.diff(out[f"{st}.offsets"]))
                     for st in PREFIXES}
    return out


def window_stats(pos, dac, m, lo, w):
    """pi per bp and Tajima's D of the windows [lo, lo + w) (1-based lo)."""
    c = dac.astype(float)
    cum = np.concatenate([[0.0], np.cumsum(2 * c * (m - c) / (m * (m - 1)))])
    i = np.searchsorted(pos, lo, "left")
    j = np.searchsorted(pos, lo + w, "left")
    P = cum[j] - cum[i]
    Sn = (j - i).astype(float)
    a1 = (1 / np.arange(1, m)).sum()
    a2 = (1 / np.arange(1, m) ** 2.).sum()
    b1, b2 = (m + 1) / (3 * (m - 1)), 2 * (m * m + m + 3) / (9 * m * (m - 1))
    c1, c2 = b1 - 1 / a1, b2 - (m + 2) / (a1 * m) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.where(Sn > 0, (P - Sn / a1) / np.sqrt(e1 * Sn + e2 * Sn * (Sn - 1)), np.nan)
    return P / w, D


def centres(w):
    """Window starts, windows inside the central region, every STEP."""
    return 1 + np.arange(0, L - w + 1, STEP)


def grid_values(d, score):
    """(reps x centres) raw values oriented so that large = sweep; centres."""
    w = WIDTHS[score.lstrip("pid")]
    lo = centres(w)
    off = d["s.offsets"]
    out = np.empty((len(d["reps"]), len(lo)))
    for i in range(len(d["reps"])):
        sl = slice(off[i], off[i + 1])
        P, D = window_stats(d["s.pos"][sl].astype(np.int64), d["s.dac"][sl], d["nhap"], lo, w)
        out[i] = -(P if score.startswith("pi") else D)
    return out, lo + w // 2


def direct_values(d, score, i, starts):
    w = WIDTHS[score.lstrip("pid")]
    off = d["s.offsets"]
    sl = slice(off[i], off[i + 1])
    pos, dac = d["s.pos"][sl].astype(np.int64), d["s.dac"][sl]
    # the 100 kb grid window itself; 50 kb: the more extreme of its halves
    out = []
    for k in range(100_000 // w):
        P, D = window_stats(pos, dac, d["nhap"], starts + k * w, w)
        out.append(-(P if score.startswith("pi") else D))
    return np.fmax.reduce(out)


class Null:
    """Mean and SD genome-wide and per decile of the replicate's local rate."""

    def __init__(self, v, b):
        ok = np.isfinite(v)
        self.gw = (v[ok].mean(), v[ok].std(ddof=1))
        self.mu = np.full(10, np.nan)
        self.sd = np.full(10, np.nan)
        for j in range(10):
            m = ok & (b == j)
            if m.sum() > 2:
                self.mu[j], self.sd[j] = v[m].mean(), v[m].std(ddof=1)

    def z(self, v, b, stand):
        if stand == "gw":
            return (v - self.gw[0]) / self.gw[1]
        return (v - self.mu[b]) / self.sd[b]


class Std:
    def __init__(self, nul):
        r = nul["rate"]
        self.flat = np.ptp(r) == 0
        self.edges = np.quantile(r, np.linspace(0, 1, 11)[1:-1])
        self.par = {}
        nb = self.decile(nul)
        for s in ("ibd25", "ihh12"):
            st = "p" if s == "ibd25" else s
            v = nul["p.ibd25" if s == "ibd25" else "ihh12.score"].astype(float)
            self.par[s] = Null(v, nb[nul["rep_of"][st]])
        for s in ("ihs", "nsl"):
            v = nul[f"{s}.score"].astype(float)
            fr = nul[f"{s}.dac"] / nul["nhap"]
            b = nb[nul["rep_of"][s]]
            self.par[s] = (M.Bins(fr, v, True),
                           [M.Bins(fr[b == j], v[b == j], True) if (b == j).sum() > 500 else None
                            for j in range(10)])
        for s in WIN:
            g, _ = grid_values(nul, s)
            self.par[s] = Null(g.ravel(), np.repeat(nb, g.shape[1]))
        for stand in self.stands():
            v = self.comb_raw(nul, stand)
            self.par["comb." + stand] = Null(v, nb[nul["rep_of"]["p"]])

    def stands(self):
        return ("gw",) if self.flat else STANDS

    def decile(self, d):
        if self.flat:
            return np.zeros(len(d["rate"]), int)
        return np.searchsorted(self.edges, d["rate"], "right")

    def comb_raw(self, d, stand):
        """mean of z(ibd25) and z(pi100 centred on the locus)."""
        b = self.decile(d)[d["rep_of"]["p"]]
        zi = self.par["ibd25"].z(d["p.ibd25"].astype(float), b, stand)
        pi = np.empty(len(zi))
        po, so = d["p.offsets"], d["s.offsets"]
        w = WIDTHS["100"]
        for i in range(len(d["reps"])):
            x = d["p.pos"][po[i]:po[i + 1]].astype(np.int64)
            lo = np.clip(x - w // 2, 1, L - w + 1)
            sl = slice(so[i], so[i + 1])
            pi[po[i]:po[i + 1]] = -window_stats(d["s.pos"][sl].astype(np.int64), d["s.dac"][sl],
                                                d["nhap"], lo, w)[0]
        return (zi + self.par["pi100"].z(pi, b, stand)) / 2.0

    def z(self, d, s, stand):
        """Standard scores: per locus (LOCI) or reps x centres (WIN)."""
        if self.flat:
            stand = "gw"
        b = self.decile(d)
        if s in WIN:
            g, _ = grid_values(d, s)
            return self.par[s].z(g, b[:, None], stand)
        if s == "comb":
            return self.par["comb." + stand].z(self.comb_raw(d, stand), b[d["rep_of"]["p"]], stand)
        st = "p" if s == "ibd25" else s
        bl = b[d["rep_of"][st]]
        if s in ("ibd25", "ihh12"):
            v = d["p.ibd25" if s == "ibd25" else "ihh12.score"].astype(float)
            return self.par[s].z(v, bl, stand)
        v = d[f"{s}.score"].astype(float)
        fr = d[f"{s}.dac"] / d["nhap"]
        gw, bins = self.par[s]
        if stand == "gw":
            return np.abs(gw.normalise(fr, v))
        out = np.full(len(v), np.nan)
        for j in range(10):
            m = bl == j
            if m.any() and bins[j] is not None:
                out[m] = np.abs(bins[j].normalise(fr[m], v[m]))
        return out


def region(x):
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return (0.0, 0.0, 0.0, 0.0)
    k = min(10, len(x))
    return (np.mean(x >= 2.0), np.partition(x, len(x) - k)[len(x) - k:].mean(), x.max(), x.mean())


def grid_starts(rep):
    o = af.offset_of(rep)
    nwin = (L - o) // 100_000
    return 1 + o + 100_000 * np.arange(nwin)


def score_one(d, s, z, std, stand):
    """Region scores and 100 kb grid window summaries of one scenario."""
    reg = np.zeros((len(d["reps"]), 4))
    W = {k: [] for k in ("n", "frac_extreme", "wmax", "wmean", "wtop10", "direct")}
    lens, sitew = [], []
    st = None if s in WIN else ("p" if s in ("ibd25", "comb") else s)
    if s in WIN:
        cen = centres(WIDTHS[s.lstrip("pid")]) + WIDTHS[s.lstrip("pid")] // 2
        inreg = np.abs(cen - SITE) <= 250_000
        b = std.decile(d)
    for i, rep in enumerate(d["reps"]):
        if s in WIN:
            p, x = cen, z[i]
        else:
            sl = slice(d[f"{st}.offsets"][i], d[f"{st}.offsets"][i + 1])
            p, x = d[f"{st}.pos"][sl].astype(np.int64), z[sl]
        reg[i] = region(x[np.abs(p - SITE) <= 250_000])
        g = np.isfinite(x)
        p, x = p[g], x[g]
        starts = grid_starts(rep)
        lo = np.searchsorted(p, starts)
        hi = np.searchsorted(p, starts + 100_000)
        cols = np.zeros((5, len(starts)))
        for j, (a, c) in enumerate(zip(lo, hi)):
            cols[0, j] = c - a
            if c > a:
                v = x[a:c]
                k = min(10, len(v))
                cols[1:, j] = (np.mean(v >= 2.0), v.max(), v.mean(),
                               np.partition(v, len(v) - k)[len(v) - k:].mean())
        for k, c in zip(("n", "frac_extreme", "wmax", "wmean", "wtop10"), cols):
            W[k].append(c)
        if s in WIN:
            raw = direct_values(d, s, i, starts)
            sd = "gw" if std.flat else stand
            W["direct"].append(std.par[s].z(raw, b[i], sd))
        sw = np.nonzero((starts <= SITE) & (starts + 100_000 > SITE))[0]
        sitew.append(int(sw[0]) if len(sw) else -1)
        lens.append(len(starts))
    out = {f"reg.{k}": reg[:, j] for j, k in enumerate(REGION)}
    for k, v in W.items():
        if v:
            out["w." + k] = np.concatenate(v)
    out["w.offsets"] = np.concatenate([[0], np.cumsum(lens)])
    out["w.site"] = np.array(sitew)
    return out


NULLOF = {"maps": ("maps", "d"), "maps1k": ("maps1k", "d"), "unif": ("unif", "u"),
          "unif1k": ("unif1k", "u"), "stress": ("unif", "u"), "stress1k": ("unif1k", "u")}


def cmd_score(a):
    t0 = time.time()
    nset, m = NULLOF[a.set]
    allsc = sets(a.set)
    n = allsc[0][0].n_hap
    nul = load(nset, neutral(n, m))
    std = Std(nul)
    stress = a.set.startswith("stress")
    todo = [(a.set, sc) for sc, _, _ in allsc]
    res = {}
    locus_cor = {}
    for setname, sc in todo:
        d = load(setname, sc)
        own = Std(d) if stress and sc.demography == "bottleneck" else None
        for s in SCORES:
            for stand in std.stands():
                z = std.z(d, s, stand)
                for k, v in score_one(d, s, z, std, stand).items():
                    res[f"{sc.name}|{s}|{stand}|{k}"] = v
            if own is not None:
                for k, v in score_one(d, s, own.z(d, s, "gw"), own, "gw").items():
                    res[f"{sc.name}+own|{s}|gw|{k}"] = v
        # locus-level correlation of the two candidates within +-250 kb
        for stand in std.stands():
            zi = std.z(d, "ibd25", stand)
            b = std.decile(d)
            off = d["p.offsets"]
            so = d["s.offsets"]
            cs = []
            w = WIDTHS["100"]
            for i in range(len(d["reps"])):
                x = d["p.pos"][off[i]:off[i + 1]].astype(np.int64)
                m_ = np.abs(x - SITE) <= 250_000
                if m_.sum() < 10:
                    continue
                sl = slice(so[i], so[i + 1])
                lo = np.clip(x[m_] - w // 2, 1, L - w + 1)
                pi = -window_stats(d["s.pos"][sl].astype(np.int64), d["s.dac"][sl], d["nhap"], lo, w)[0]
                u = zi[off[i]:off[i + 1]][m_]
                if np.std(u) > 0 and np.std(pi) > 0:
                    cs.append(np.corrcoef(u, pi)[0, 1])
            res[f"{sc.name}|lcor|{stand}|r"] = np.array(cs)
        res[f"{sc.name}|info|gw|reps"] = d["reps"]
        print(sc.name, f"{time.time() - t0:.0f}s", flush=True)
    np.savez(HERE / f"scores_{a.set}.npz", **res)
    print("SCORED", a.set, flush=True)


# --- check ---------------------------------------------------------------------

def cmd_check(a):
    rng = np.random.default_rng(11)
    for trial in range(3):
        m, nsite = 16, 200
        G = (rng.random((nsite, m)) < rng.uniform(0.1, 0.6, (nsite, 1))).astype(np.uint8)
        G[:, 3:9] = G[:, 3:4]
        pos = np.sort(rng.choice(200_000, nsite, replace=False)).astype(np.int64) + 1
        cores = np.array([40, 100, 160])
        got = ibd_scores(pos, G, cores)
        iu = np.triu_indices(m, 1)
        for j, c in enumerate(cores):
            left = af.brute(pos, G, int(c), m)[iu]
            right = af.brute(-pos[::-1], G[::-1], nsite - 1 - int(c), m)[iu]
            want = (np.mean(left > T) + np.mean(right > T)) / 2
            assert abs(want - got[j]) < 1e-12, (want, got[j])
    import msprime
    ts = msprime.sim_ancestry(10, sequence_length=200_000, recombination_rate=1e-8,
                              population_size=10_000, random_seed=5, discrete_genome=True)
    ts = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=6, model=msprime.BinaryMutationModel())
    pos = 1 + ts.tables.sites.position.astype(np.int64)
    count = ts.genotype_matrix().sum(1)
    P, D = window_stats(pos, count, 20, np.array([1]), 200_000)
    assert abs(P[0] - ts.diversity(span_normalise=True)) < 1e-15, (P[0], ts.diversity())
    assert abs(D[0] - ts.Tajimas_D()) < 1e-9, (D[0], ts.Tajimas_D())
    print("ibd25 equals the pairwise brute force; pi and D equal tskit")


def main(argv=None):
    global HERE
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("sim", "score", "run", "check", "table"))
    ap.add_argument("set", nargs="?", default="unif")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--root", type=pathlib.Path, default=ROOT)
    ap.add_argument("--out", type=pathlib.Path)
    ap.add_argument("--houki", default=af.BIN)
    a = ap.parse_args(argv)
    HERE, af.BIN = a.root, a.houki
    if a.cmd == "table":
        from evaluation import oldsweeps_tables as T
        T.main(a.root, a.out or a.root)
        return
    for step in (("sim", "score") if a.cmd == "run" else (a.cmd,)):
        {"sim": cmd_sim, "score": cmd_score, "check": cmd_check}[step](a)


if __name__ == "__main__":
    main()
