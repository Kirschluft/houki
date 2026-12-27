"""Whether a bound on the shared length gives iHS the power of a class ratio of
truncated tracts, and whether houki's own `--max-extend` does (research.md 3.47).

Two rounds on the same replicate design (constant size, human rates, 100
haplotypes, 1 Mb flanks, a hard sweep at 0.7 and a complete, an old and a soft
sweep from 5%, and three recombination maps), each scored on cores within
+-25 kb and +-250 kb of the site:

  b    replicate numbers +200,000: houki iHS at the default, `--cutoff 0.3`
       and `--cutoff 0.5`, against the ratio of the mean shared length of the
       derived and the ancestral class, each pair's length bounded at 50, 100
       and 200 kb (the two sides summed, then bounded), from the pair walk of
       every core. Needs only the pairs walk (`walk`).
  ext  replicate numbers +400,000: houki iHS at the default, `--cutoff 0.3`,
       `--max-extend` 25 to 200 kb with the default cutoff and with `--cutoff
       0`, against the same ratio at 50 and 100 kb and with each side bounded
       at 50 kb, from a vectorised form of the walk (`proto`).

    python -I prototype/evaluation/maxextend.py check
    python -I prototype/evaluation/maxextend.py run b|ext [--maps] [--houki BIN]
                [--root DIR] [--jobs 8] [--neutral-reps N --sweep-reps N]
    python -I prototype/evaluation/maxextend.py table b|ext [--root DIR]

`run` writes chunks under <root>/raw (large, not in git; the defaults are
bench/results/power1226/checks/b and .../checks2); `table` reads them and prints
the tables of the section. Paired bootstrap, 4,000 resamples, the threshold
recomputed in each.
"""
from __future__ import annotations

import argparse
import math
import os
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as Mx  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

HOUKI = os.environ.get("HOUKI_BIN", "target/release/houki")
CORE_HALF = 25_000
HALF = 250_000
MAX_EXTEND = 1_000_000
WALK = 300_000     # per side; exact for every bound used here
OFFSET = {"b": 200_000, "ext": 400_000}   # fresh replicate numbers, hence fresh seeds
NEAR = 300_000     # a mismatch farther than this saturates every bound
MAF = 0.05
FLANK = S.FLANK
SITE = S.SITE_VCF + FLANK  # the selected site in the flanked VCF's coordinates
TRUNCS = (50_000, 100_000, 200_000)
SWEEPS = ("ongoing07", "complete", "old", "soft5")

# round b: houki settings and the walk's scores
B_FLAGS = {"ihs": [], "ihs_c03": ["--cutoff", "0.3"], "ihs_c05": ["--cutoff", "0.5"]}
B_PROTO = tuple(f"tr{t // 1000}k" for t in TRUNCS)
# round ext: houki settings and the vectorised scores
BOUNDS = (25, 50, 100, 200)
EXT_FLAGS = {"ihs": [], "ihs_c03": ["--cutoff", "0.3"]}
EXT_FLAGS.update({f"me{b}": ["--max-extend", str(b * 1000)] for b in BOUNDS})
EXT_FLAGS.update({f"me{b}_c0": ["--max-extend", str(b * 1000), "--cutoff", "0"] for b in BOUNDS})
EXT_PROTO = ("tr50k", "tr100k", "side50k")  # side50k: each side bounded at 50 kb
ROUNDS = {"b": (B_FLAGS, B_PROTO), "ext": (EXT_FLAGS, EXT_PROTO)}
ROOTS = {"b": pathlib.Path("bench/results/power1226/checks/b"),
         "ext": pathlib.Path("bench/results/power1226/checks2")}


# --- the panel and the pair walk (the exact form) --------------------------------


def panel(ts):
    """(pos, G) as houki's panel: 1-based positions, rows at a repeated
    position dropped, then MAF < 0.05 dropped (shape.py's rule)."""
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




def side_lengths(pos, G, c: int, step: int, limit: int):
    """Shared length of every pair on one side of core `c` (step +1 or -1),
    measured from pos[c], with the trapezoid convention and censoring at
    `limit` bp or the panel's end. Returns (L, censored, ndist) where L is
    M x M (diagonal 0), censored is M x M bool, and ndist is a list of
    (distance, number of families of all haplotypes) at each step."""
    m = G.shape[1]
    L = np.zeros((m, m), dtype=np.float32)
    cens = np.ones((m, m), dtype=bool)
    lab = np.zeros(m, dtype=np.int64)
    prev = pos[c]
    k = c + step
    ndist = []
    done = False
    reach = 0.0
    while 0 <= k < len(pos):
        d = abs(pos[k] - pos[c])
        if d > limit:
            reach = float(limit)
            break
        # length written for pairs that break at site k
        length = 0.5 * (abs(prev - pos[c]) + d)
        key = lab * 2 + G[k]
        order = np.argsort(key, kind="stable")
        ks = key[order]
        bounds = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1]])
        # split pairs: within an old group, the 0-part against the 1-part
        new = np.empty(m, dtype=np.int64)
        new[order] = np.cumsum(np.r_[True, ks[1:] != ks[:-1]]) - 1
        # old group g splits iff both g*2 and g*2+1 are present
        present = ks[bounds]
        g_old = present // 2
        dup = np.flatnonzero(np.r_[False, g_old[1:] == g_old[:-1]])
        for j in dup:
            b0, b1 = bounds[j - 1], bounds[j]
            b2 = bounds[j + 1] if j + 1 < len(bounds) else m
            p0 = order[b0:b1]
            p1 = order[b1:b2]
            if len(p0) and len(p1):
                L[np.ix_(p0, p1)] = length
                L[np.ix_(p1, p0)] = length
                cens[np.ix_(p0, p1)] = False
                cens[np.ix_(p1, p0)] = False
        lab = new
        nfam = len(bounds)
        ndist.append((d, nfam))
        prev = pos[k]
        reach = float(d)
        k += step
        if nfam == m:  # every haplotype distinct: no pair left to split
            done = True
            break
    if not done:  # pairs still together at the reach: censored there
        if not (0 <= k < len(pos)):  # ran off the panel's end
            reach = float(min(limit, abs(pos[0 if step < 0 else -1] - pos[c])))
        far = cens & ~np.eye(m, dtype=bool)
        L[far] = reach
    np.fill_diagonal(L, 0.0)
    return L, cens & ~np.eye(m, dtype=bool), ndist


def pair_lengths(pos, G, c: int):
    """Two-sided shared length of every pair at core `c` (M x M, bp), the
    censored mask, and the family counts of both sides."""
    Ll, cl, nl = side_lengths(pos, G, c, -1, WALK)
    Lr, cr, nr = side_lengths(pos, G, c, +1, WALK)
    return Ll + Lr, cl | cr, (nl, nr)




def upper(L, idx):
    """The pair values of a class (indices idx), as a flat array (Mb)."""
    sub = L[np.ix_(idx, idx)]
    iu = np.triu_indices(len(idx), 1)
    return sub[iu] / 1e6




def core_scores(L, g) -> dict:
    der = np.flatnonzero(g == 1)
    anc = np.flatnonzero(g == 0)
    out = {s: math.nan for s in SCORES}
    if len(der) < 3 or len(anc) < 3:
        return out
    xd, xa = upper(L, der), upper(L, anc)
    for t in TRUNCS:
        md = float(np.mean(np.minimum(xd, t / 1e6)))
        ma = float(np.mean(np.minimum(xa, t / 1e6)))
        out[f"tr{t//1000}k"] = math.log(md / ma) if md > 0 and ma > 0 else math.nan
    return out






# --- scenarios and region scores ----------------------------------------------

def scenarios(n_hap: int = 100) -> dict[str, "S.Scenario"]:
    """The null and the four sweeps, all constant size, human rates, with the
    1 Mb flanks (so no curve reaches the region's end)."""
    base = dict(demography="const", rates="human", n_hap=n_hap, flank=FLANK)
    return {
        "neutral": S.Scenario(**base, kind="neutral"),
        "ongoing07": S.Scenario(**base, kind="hard", end_freq=0.7, s=0.01),
        "complete": S.Scenario(**base, kind="hard", end_freq=S.COMPLETE, s=0.05),
        "old": S.Scenario(**base, kind="hard", end_freq=S.COMPLETE, s=0.01, age=2000),
        "soft5": S.Scenario(**base, kind="soft", end_freq=S.COMPLETE, s=0.05, start_freq=0.05),
    }




def map_scenarios(n_hap: int = 100) -> dict[str, "S.Scenario"]:
    """Neutral replicates on three recombination maps (research.md 3.14):
    uniform, a tenfold hotspot at the site, a tenfold cold stretch."""
    base = dict(demography="const", rates="human", n_hap=n_hap, flank=FLANK,
                kind="neutral")
    return {f"map_{m}": S.Scenario(**base, rmap=m) for m in ("u", "hot", "cold")}






def region_scores(d: dict, z: np.ndarray, one_sided: bool) -> dict:
    off = d["offsets"]
    nrep = len(off) - 1
    x = z if one_sided else np.abs(z)
    frac = np.zeros(nrep)
    mx = np.zeros(nrep)
    for i in range(nrep):
        v = x[off[i]:off[i + 1]]
        v = v[~np.isnan(v)]
        if len(v) == 0:
            continue
        frac[i] = float(np.mean(v >= 2.0))
        mx[i] = float(np.max(v))
    return {"frac2": frac, "max": mx}







SCORES = B_PROTO


# --- the vectorised form (round ext) ---------------------------------------------


def proto(pos, G, cores):
    """{score: array over cores}: log(derived / ancestral) of the mean bounded
    pair length, from the next and the last mismatch of every pair."""
    m = G.shape[1]
    iu, ju = np.triu_indices(m, 1)
    lo = np.searchsorted(pos, pos[cores[0]] - NEAR - 1)
    hi = np.searchsorted(pos, pos[cores[-1]] + NEAR + 1, "right")
    p = pos[lo:hi]
    Gs = G[lo:hi]
    n = len(p)
    diff = Gs[:, iu] != Gs[:, ju]
    idx = np.arange(n, dtype=np.int32)[:, None]
    nxt = np.where(diff, idx, np.int32(n))
    nxt = np.minimum.accumulate(nxt[::-1], axis=0)[::-1]      # first mismatch >= row
    prv = np.where(diff, idx, np.int32(-1))
    prv = np.maximum.accumulate(prv, axis=0)                  # last mismatch <= row
    out = {s: np.full(len(cores), np.nan) for s in EXT_PROTO}
    for k, c in enumerate(cores):
        r = c - lo
        g = Gs[r]
        x = p[r]
        der = (g[iu] == 1) & (g[ju] == 1)
        anc = (g[iu] == 0) & (g[ju] == 0)
        nd = int(g.sum())
        if nd < 3 or m - nd < 3:
            continue
        sides = []
        for tab, step in ((prv, -1), (nxt, 1)):
            j = tab[r]
            found = (j >= 0) & (j < n)
            jj = np.clip(j, 0, n - 1)
            dist = np.abs(p[jj] - x)
            before = np.abs(p[np.clip(jj - step, 0, n - 1)] - x)
            end = abs((pos[0] if step < 0 else pos[-1]) - x)
            L = np.full(len(iu), float(min(NEAR, end)))
            w = found & (dist <= NEAR)
            L[w] = 0.5 * (before[w] + dist[w])
            sides.append(L)
        tot = sides[0] + sides[1]
        vals = {"tr50k": np.minimum(tot, 50_000.0), "tr100k": np.minimum(tot, 100_000.0),
                "side50k": np.minimum(sides[0], 50_000.0) + np.minimum(sides[1], 50_000.0)}
        for s, v in vals.items():
            md, ma = v[der].mean(), v[anc].mean()
            out[s][k] = math.log(md / ma) if md > 0 and ma > 0 else math.nan
    return out


# --- one replicate, a chunk of replicates ---------------------------------------


def replicate(rnd: str, sc: "S.Scenario", rep: int) -> dict:
    flags, protos = ROUNDS[rnd]
    half = CORE_HALF if rnd == "b" else HALF
    ts = S.simulate(sc, rep + OFFSET[rnd])
    vcf = R.vcf_bytes(ts)
    res = {}
    for st, fl in flags.items():
        text, _ = R.houki(HOUKI, ["--ihs", *fl], vcf)
        c = R.parse(text, ["pos", "freq", "ihs"])
        keep = np.abs(c["pos"] - SITE) <= half
        res[st] = (c["pos"][keep].astype(np.int64), np.rint(c["freq"][keep] * sc.n_hap).astype(np.int64),
                   c["ihs"][keep].astype(np.float64))
    pos, G = panel(ts)
    cores = np.flatnonzero(np.abs(pos - SITE) <= half)
    common = pos[cores]            # the same cores for every score: those every run kept
    for st in flags:
        common = np.intersect1d(common, res[st][0])
    out: dict = {}
    for st in flags:
        p, d, x = res[st]
        k = np.isin(p, common)
        out[st] = {"pos": p[k], "dac": d[k], "score": x[k]}
    cc = cores[np.isin(pos[cores], common)]
    if rnd == "b":
        rows = {s: [] for s in protos}
        for c in cc:
            L, _, _ = pair_lengths(pos, G, int(c))
            v = core_scores(L, G[c])
            for s in protos:
                rows[s].append(v[s])
        v = {s: np.array(rows[s], dtype=np.float64) for s in protos}
        dac = np.array([int(G[c].sum()) for c in cc], dtype=np.int64)
    else:
        v = proto(pos, G, cc)
        dac = G[cc].sum(1, dtype=np.int64)
    out["pairs"] = {"pos": common.astype(np.int64), "dac": dac,
                    "ncores": np.array([len(cores), len(common)], dtype=np.int64), **v}
    return out


def run_chunk(rnd, sc, first, last, path):
    t0 = time.time()
    per = [replicate(rnd, sc, r) for r in range(first, last)]
    arrays: dict[str, np.ndarray] = {}
    for st in (*ROUNDS[rnd][0], "pairs"):
        lens = [len(p[st]["pos"]) for p in per]
        arrays[f"{st}.offsets"] = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        for col in per[0][st]:
            arrays[f"{st}.{col}"] = np.concatenate([p[st][col] for p in per])
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez(tmp, **arrays)
    os.replace(tmp, p)
    return path, time.time() - t0


def chunk_name(first, last):
    return f"r{first:05d}-{last:05d}.npz"


def run(rnd, root, maps, jobs, neutral_reps, sweep_reps, map_reps, chunk):
    names = map_scenarios(100) if maps else scenarios(100)
    todo = []
    for key, sc in names.items():
        n = map_reps if maps else (neutral_reps if key == "neutral" else sweep_reps)
        for first in range(0, n, chunk):
            last = min(first + chunk, n)
            p = root / "raw" / key / chunk_name(first, last)
            if not p.exists():
                todo.append((rnd, sc, first, last, str(p)))
    print(f"{len(todo)} chunks, {jobs} jobs", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(run_chunk, *t) for t in todo]
        for i, f in enumerate(as_completed(futs), 1):
            path, secs = f.result()
            print(f"[{i}/{len(todo)}] {pathlib.Path(path).parent.name}/{pathlib.Path(path).name} "
                  f"{secs:.0f}s ({time.time() - t0:.0f}s)", flush=True)
    print(f"DONE {len(todo)} chunks in {time.time() - t0:.0f}s", flush=True)


# --- scores of the stored chunks ---------------------------------------------------


def load(root: pathlib.Path, name: str) -> dict:
    """{group: {column: array}} of a scenario's chunks, whatever groups the
    files hold (the houki settings of the round, and `pairs`)."""
    paths = sorted((root / "raw" / name).glob("r?????-?????.npz"))
    if not paths:
        raise FileNotFoundError(f"no chunks for {name} under {root}")
    chunks = [dict(np.load(p)) for p in paths]
    out: dict = {}
    for g in sorted({k.split(".", 1)[0] for k in chunks[0]}):
        d: dict = {}
        for col in [k.split(".", 1)[1] for k in chunks[0] if k.startswith(g + ".")]:
            if col == "offsets":
                lens = np.concatenate([np.diff(c[f"{g}.offsets"]) for c in chunks])
                d["offsets"] = np.concatenate([[0], np.cumsum(lens)])
            else:
                d[col] = np.concatenate([c[f"{g}.{col}"] for c in chunks])
        out[g] = d
    return out


def get(data, score, half, protos):
    """The score's loci within +-half of the site, as {dac, x, offsets}."""
    pairs = score in protos
    d = data["pairs" if pairs else score]
    off = d["offsets"]
    keep = np.abs(d["pos"] - SITE) <= half
    new = np.concatenate([[0], np.cumsum(keep)])[off]
    return {"dac": d["dac"][keep], "x": d[score if pairs else "score"][keep], "offsets": new}



# --- tables, round b -------------------------------------------------------------


def table_b(root: pathlib.Path) -> str:
    N = 100
    out: list[str] = []
    emit = out.append
    names = list(scenarios(N))
    data = {k: load(root, k) for k in names}
    maps = {k: load(root, k) for k in map_scenarios(N)}
    flags, protos = ROUNDS["b"]
    cols = [(s, s, "score") for s in flags] + [(s, "pairs", s) for s in protos]
    res = {}
    for label, group, col in cols:
        d0 = data["neutral"][group]
        b = Mx.Bins(d0["dac"] / N, d0[col], True)

        def reg(d, b=b, col=col):
            return region_scores(d, b.normalise(d["dac"] / N, d[col]), False)
        res[label] = {k: reg(data[k][group]) for k in names}
        ref = maps["map_u"][group]
        mb = Mx.Bins(ref["dac"] / N, ref[col], True)
        mz = {k: mb.normalise(maps[k][group]["dac"] / N, maps[k][group][col]) for k in maps}
        mr = {k: region_scores(maps[k][group], mz[k], False) for k in maps}
        res[label]["maps"] = (mz, mr)
    emit("replicates: " + str({k: len(data[k]["pairs"]["offsets"]) - 1 for k in names}))
    for k in names + list(maps):
        d = (data if k in data else maps)[k]["pairs"]
        nc = d["ncores"].reshape(-1, 2)
        emit(f"{k}: MAF-kept cores {nc[:, 0].sum()}, common to all runs {nc[:, 1].sum()}, "
             f"replicates with none {(nc[:, 1] == 0).sum()}")
    rng = np.random.default_rng(1)
    B = 4000
    n0 = len(res["ihs"]["neutral"]["max"])
    inull = rng.integers(0, n0, (B, n0))
    isw = {k: rng.integers(0, len(res["ihs"][k]["max"]), (B, len(res["ihs"][k]["max"]))) for k in SWEEPS}
    for kind in ("frac2", "max"):
        point, boot = {}, {}
        emit(f"\n## power at 1% FPR, {kind}\n| score | ongoing 0.7 | complete | old | soft 5% | mean | "
             "null share above |\n|---|---|---|---|---|---|---|")
        for label, _, _ in cols:
            ns = res[label]["neutral"][kind]
            thr = np.quantile(ns, 0.99)
            bthr = np.quantile(ns[inull], 0.99, axis=1)[:, None]
            p = [float(np.mean(res[label][k][kind] > thr)) for k in SWEEPS]
            point[label] = np.array(p + [np.mean(p)])
            bb = np.stack([(res[label][k][kind][isw[k]] > bthr).mean(1) for k in SWEEPS], 1)
            boot[label] = np.concatenate([bb, bb.mean(1, keepdims=True)], 1)
            emit(f"| {label} | " + " | ".join(f"{v:.3f}" for v in point[label]) + f" | {np.mean(ns > thr):.3f} |")
        emit(f"\n## difference from ihs_c03, {kind} (bootstrap 95%)\n| score | ongoing 0.7 | complete | old | "
             "soft 5% | mean |\n|---|---|---|---|---|---|")
        for label, _, _ in cols:
            if label == "ihs_c03":
                continue
            d = point[label] - point["ihs_c03"]
            lo, hi = np.quantile(boot[label] - boot["ihs_c03"], [0.025, 0.975], axis=0)
            emit(f"| {label} | " + " | ".join(f"{a:+.3f} ({l:+.3f}, {h:+.3f})" for a, l, h in zip(d, lo, hi)) + " |")
    emit("\n## maps: shift of neutral loci (SD of uniform null) and FPR at the uniform 1% threshold")
    emit("| score | shift hot | shift cold | FPR hot frac2 | FPR cold frac2 | FPR hot max | FPR cold max |\n"
         "|---|---|---|---|---|---|---|")
    for label, _, _ in cols:
        mz, mr = res[label]["maps"]
        sh = [np.nanmean(mz[k]) - np.nanmean(mz["map_u"]) for k in ("map_hot", "map_cold")]
        fp = [np.mean(mr[k][kind] > np.quantile(mr["map_u"][kind], 0.99))
              for kind in ("frac2", "max") for k in ("map_hot", "map_cold")]
        emit(f"| {label} | {sh[0]:+.2f} | {sh[1]:+.2f} | " + " | ".join(f"{v:.3f}" for v in fp) + " |")
    emit("\n## maps: FPR at the threshold of the 600-replicate neutral set")
    emit("| score | uni frac2 | hot frac2 | cold frac2 | uni max | hot max | cold max |\n|---|---|---|---|---|---|---|")
    for label, group, col in cols:
        d0 = data["neutral"][group]
        b = Mx.Bins(d0["dac"] / N, d0[col], True)
        mr = {k: region_scores(maps[k][group], b.normalise(maps[k][group]["dac"] / N, maps[k][group][col]), False)
              for k in maps}
        fp = [np.mean(mr[k][kind] > np.quantile(res[label]["neutral"][kind], 0.99))
              for kind in ("frac2", "max") for k in ("map_u", "map_hot", "map_cold")]
        emit(f"| {label} | " + " | ".join(f"{v:.3f}" for v in fp) + " |")
    return "\n".join(out) + "\n"


# --- tables, round ext ------------------------------------------------------------


def table_ext(root: pathlib.Path) -> str:
    N = 100
    out: list[str] = []
    emit = out.append
    flags, protos = ROUNDS["ext"]
    scores = tuple(flags) + protos
    names = list(scenarios(N))
    data = {k: load(root, k) for k in names}
    maps = {k: load(root, k) for k in map_scenarios(N)}
    emit("replicates: " + str({k: len(v["pairs"]["offsets"]) - 1 for k, v in {**data, **maps}.items()}))
    for k, v in {**data, **maps}.items():
        nc = v["pairs"]["ncores"].reshape(-1, 2)
        emit(f"{k}: MAF-kept cores {nc[:, 0].sum()}, common to all runs {nc[:, 1].sum()}")
    rng = np.random.default_rng(1)
    B = 4000
    for half in (25_000, 250_000):
        res, mapres = {}, {}
        for s in scores:
            d0 = get(data["neutral"], s, half, protos)
            b = Mx.Bins(d0["dac"] / N, d0["x"], True)

            def reg(d, b=b):
                return region_scores(d, b.normalise(d["dac"] / N, d["x"]), False)
            res[s] = {k: reg(get(data[k], s, half, protos)) for k in names}
            ref = get(maps["map_u"], s, half, protos)
            mb = Mx.Bins(ref["dac"] / N, ref["x"], True)
            mz = {k: mb.normalise(get(maps[k], s, half, protos)["dac"] / N, get(maps[k], s, half, protos)["x"])
                  for k in maps}
            mapres[s] = ([np.nanmean(mz[k]) - np.nanmean(mz["map_u"]) for k in ("map_hot", "map_cold")],
                         {k: reg(get(maps[k], s, half, protos)) for k in maps})
        P = {}
        n0 = len(res["ihs"]["neutral"]["max"])
        inull = rng.integers(0, n0, (B, n0))
        isw = {k: rng.integers(0, len(res["ihs"][k]["max"]), (B, len(res["ihs"][k]["max"]))) for k in SWEEPS}
        for kind in ("frac2", "max"):
            point, boot = {}, {}
            P[kind] = (point, boot)
            emit(f"\n## +-{half // 1000} kb, {kind}: power at 1% FPR\n| score | ongoing 0.7 | complete | old | "
                 "soft 5% | mean | null share above |\n|---|---|---|---|---|---|---|")
            for s in scores:
                ns = res[s]["neutral"][kind]
                thr = np.quantile(ns, 0.99)
                bthr = np.quantile(ns[inull], 0.99, axis=1)[:, None]
                p = [float(np.mean(res[s][k][kind] > thr)) for k in SWEEPS]
                point[s] = np.array(p + [np.mean(p)])
                bb = np.stack([(res[s][k][kind][isw[k]] > bthr).mean(1) for k in SWEEPS], 1)
                boot[s] = np.concatenate([bb, bb.mean(1, keepdims=True)], 1)
                emit(f"| {s} | " + " | ".join(f"{v:.3f}" for v in point[s]) + f" | {np.mean(ns > thr):.3f} |")
            for base in ("ihs", "ihs_c03"):
                emit(f"\n## +-{half // 1000} kb, {kind}: difference from {base} (bootstrap 95%)\n| score | "
                     "ongoing 0.7 | complete | old | soft 5% | mean |\n|---|---|---|---|---|---|")
                for s in scores:
                    if s == base:
                        continue
                    d = point[s] - point[base]
                    lo, hi = np.quantile(boot[s] - boot[base], [0.025, 0.975], axis=0)
                    if base == "ihs":
                        emit(f"| {s} | " + " | ".join(f"{a:+.3f} ({l:+.3f}, {h:+.3f})"
                                                       for a, l, h in zip(d, lo, hi)) + " |")
                    else:
                        emit(f"| {s} | " + " | ".join(f"{a:+.3f}" for a in d[:4])
                             + f" | {d[4]:+.3f} ({lo[4]:+.3f}, {hi[4]:+.3f}) |")
        emit(f"\n## +-{half // 1000} kb, houki setting minus prototype: mean power over the four sweeps "
             "(bootstrap 95%)\n| pair | frac2 | max |\n|---|---|---|")
        for a, b_ in (("me25", "tr50k"), ("me50", "tr50k"), ("me50", "tr100k"), ("me100", "tr100k")):
            cells = []
            for kind in ("frac2", "max"):
                point, boot = P[kind]
                d = point[a][4] - point[b_][4]
                lo, hi = np.quantile(boot[a][:, 4] - boot[b_][:, 4], [0.025, 0.975])
                cells.append(f"{d:+.3f} ({lo:+.3f}, {hi:+.3f})")
            emit(f"| {a} - {b_} | " + " | ".join(cells) + " |")
        emit(f"\n## +-{half // 1000} kb: maps. Shift in SD of the uniform-map null; FPR at the 1% threshold of "
             "the 600-replicate neutral set")
        emit("| score | shift hot | shift cold | uni frac2 | hot frac2 | cold frac2 | uni max | hot max | "
             "cold max |\n|---|---|---|---|---|---|---|---|---|")
        for s in scores:
            sh, mr = mapres[s]
            fp = [np.mean(mr[k][kind] > np.quantile(res[s]["neutral"][kind], 0.99))
                  for kind in ("frac2", "max") for k in ("map_u", "map_hot", "map_cold")]
            emit(f"| {s} | {sh[0]:+.2f} | {sh[1]:+.2f} | " + " | ".join(f"{v:.3f}" for v in fp) + " |")
    emit("\n## per-locus agreement, first 10 replicates of neutral and of complete (all cores within +-250 kb)")
    emit("| pair (x vs y) | loci | Pearson r | Spearman r | slope of x on y | median abs residual | "
         "max abs residual |\n|---|---|---|---|---|---|---|")

    def raw(s):
        o = []
        for k in ("neutral", "complete"):
            d = get(data[k], s, HALF, protos)
            o.append(d["x"][:d["offsets"][10]])
        return np.concatenate(o)

    def rank(v):
        return np.argsort(np.argsort(v))
    for a, b in (("me50_c0", "tr50k"), ("me25_c0", "tr50k"), ("me100_c0", "tr100k"),
                 ("me50_c0", "side50k"), ("me50", "me50_c0")):
        x, y = raw(a), raw(b)
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        if np.corrcoef(x, y)[0, 1] < 0:
            y = -y
        slope, icpt = np.polyfit(y, x, 1)
        r = x - (slope * y + icpt)
        emit(f"| {a} vs {b} | {ok.sum()} | {np.corrcoef(x, y)[0, 1]:.4f} | "
             f"{np.corrcoef(rank(x), rank(y))[0, 1]:.4f} | {slope:.4f} | {np.median(np.abs(r)):.4f} | "
             f"{np.abs(r).max():.3f} |")
    return "\n".join(out) + "\n"


def probe(binary: str) -> None:
    """One replicate of the round: the vectorised form against the pair walk."""
    sc = scenarios(100)["complete"]
    ts = S.simulate(sc, OFFSET["ext"])
    pos, G = panel(ts)
    cores = np.flatnonzero(np.abs(pos - SITE) <= CORE_HALF)
    v = proto(pos, G, cores)
    worst = 0.0
    for i in range(0, len(cores), 10):
        L, _, _ = pair_lengths(pos, G, int(cores[i]))
        w = core_scores(L, G[cores[i]])
        for s in ("tr50k", "tr100k"):
            if not math.isnan(w[s]):
                worst = max(worst, abs(w[s] - v[s][i]))
    print(f"vectorised against the walk on {len(range(0, len(cores), 10))} cores: max |diff| {worst:.2e}")


def main(argv=None) -> int:
    global HOUKI
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("check")
    p.add_argument("--houki", default=HOUKI)
    p = sub.add_parser("run")
    p.add_argument("round", choices=list(ROUNDS))
    p.add_argument("--maps", action="store_true")
    p.add_argument("--houki", default=HOUKI)
    p.add_argument("--root", type=pathlib.Path)
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--neutral-reps", type=int, default=600)
    p.add_argument("--sweep-reps", type=int, default=300)
    p.add_argument("--map-reps", type=int, default=120)
    p.add_argument("--chunk", type=int, default=None)
    p = sub.add_parser("table")
    p.add_argument("round", choices=list(ROUNDS))
    p.add_argument("--root", type=pathlib.Path)
    a = ap.parse_args(argv)
    if a.cmd == "check":
        HOUKI = a.houki
        probe(a.houki)
        return 0
    root = a.root or ROOTS[a.round]
    if a.cmd == "run":
        HOUKI = a.houki
        chunk = a.chunk or (25 if a.round == "b" else 20)
        run(a.round, root, a.maps, a.jobs, a.neutral_reps, a.sweep_reps, a.map_reps, chunk)
    else:
        print((table_b if a.round == "b" else table_ext)(root), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
