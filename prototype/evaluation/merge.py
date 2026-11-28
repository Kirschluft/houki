"""Merging the K most common haplotypes (research.md 3.17), for
fixed K, screened in Python on the simulated replicates. No houki run except `check`.

With family sizes c over n haplotypes and t1 >= t2 >= ... the largest:

    H1K   = [ sum c^2 + 2 sum_{i<j<=K} ti tj ] / n^2          (a window)
    EHH1K = [ sum c(c-1) + 2 sum_{i<j<=K} ti tj ] / n(n-1)    (core to a site)

K = 1 is H1 and the plain EHH of all haplotypes; K = 2 is H12 and EHH12;
K = 3 is H123. iHH1K integrates EHH1K by houki's iHH12 rules, the same for
every K (so every K costs the same walk): the families at the core are its
two alleles; a side stops before a step once EHH12 is at the cutoff 0.05
(selscan 3.1.0's iHH12; until 3.0.1 the plain EHH), after a step that leaves
every haplotype distinct, or once the site is max-extend 1 Mb from the core; gaps are scaled at 20 kb
and a gap over 200 kb drops the locus; trapezoids in Mb.

Per replicate: the panel as houki filters it (shape.panel). iHH1K for the
cores within HALF of the selected site, standardised in one bin from the
set's null; the region score is the share of those cores with z >= 2
(`frac2`, the reference score for iHH12) or the largest z (`max`). H1K in windows
of 400 sites every 50 (houki's defaults), the region score the largest
value of the windows overlapping the site +- HALF (the reference score for H12).

Sets (SETS): constant size, human rates, 1 Mb flanks: hard sweeps (ongoing,
complete, old), soft sweeps from 1% and 5%; and SLiM's recurrent-mutation
sweeps (theta 1 and 5) against their own null. Each sweep is judged against
its set's null.

With `--rmaps`, the same on recombination maps (rmap_sets; needs the map of
docs/research.md 2.3): the null is the genome's, as a scan's is.

Run: `python -I prototype/evaluation/merge.py run|table|check --root bench/results/s9 [--rmaps]`.
"""

from __future__ import annotations

import argparse
import dataclasses
import os
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as Mx  # noqa: E402
from evaluation import scenarios as S  # noqa: E402
from evaluation import shape as H  # noqa: E402

KS = (1, 2, 3, 4, 5, 6, 8, 10)
HALF = 250_000
CUTOFF = H.CUTOFF
MAX_EXTEND = H.MAX_EXTEND
GAP_SCALE = H.GAP_SCALE
MAX_GAP = H.MAX_GAP
WINDOW, STEP = 400, 50
CRIT = 2.0
FPRS = (0.01, 0.05)


def merged(sizes: np.ndarray) -> np.ndarray:
    """(rows, len(KS)): sum_{i<j<=K} 2 ti tj of each row's largest sizes."""
    kmax = max(KS)
    top = -np.partition(-sizes, kmax - 1, axis=1)[:, :kmax]
    top = -np.sort(-top, axis=1)
    s1, s2 = np.cumsum(top, 1), np.cumsum(top * top, 1)
    return np.stack([s1[:, K - 1] ** 2 - s2[:, K - 1] for K in KS], 1)


# --- iHH1K ---------------------------------------------------------------------


def walk(pos: np.ndarray, G: np.ndarray, cores: np.ndarray, direction: int):
    """(iHH1K (C, len(KS)) in Mb, dropped (C), steps (C)) of one side."""
    n, m = G.shape
    C = len(cores)
    L = G[cores].astype(np.int64)  # the families at the core: its alleles
    pairs = m * (m - 1.0)
    n1 = L.sum(1).astype(np.float64)
    sq0 = n1 * (n1 - 1) + (m - n1) * (m - n1 - 1)
    first = np.zeros((C, 2 * m))
    first[:, 0], first[:, 1] = m - n1, n1
    e_prev = (sq0[:, None] + merged(first)) / pairs
    ihh = np.zeros((C, len(KS)))
    dropped = np.zeros(C, bool)
    done = np.zeros(C, bool)
    steps = np.zeros(C)
    prev_site = cores.copy()
    s = (cores.min() + 1) if direction > 0 else (cores.max() - 1)
    while 0 <= s < n:
        started = (cores < s) if direction > 0 else (cores > s)
        A = np.nonzero(started & ~done)[0]
        if len(A) == 0:
            if started.all():
                break
            s += direction
            continue
        # Stop before the step where EHH12 is already at the cutoff.
        stop = e_prev[A, KS.index(2)] <= CUTOFF
        done[A[stop]] = True
        A = A[~stop]
        gap = np.abs(pos[s] - pos[prev_site[A]]).astype(np.float64)
        big = gap > MAX_GAP
        dropped[A[big]] = True
        done[A[big]] = True
        A, gap = A[~big], gap[~big]
        k = len(A)
        if k == 0:
            s += direction
            continue
        key = L[A] * 2 + G[s].astype(np.int64)[None, :]
        cnt = np.bincount((key + (np.arange(k) * 2 * m)[:, None]).ravel(),
                          minlength=k * 2 * m).reshape(k, 2 * m).astype(np.float64)
        sq = (cnt * (cnt - 1)).sum(1)
        e = (sq[:, None] + merged(cnt)) / pairs
        d = np.minimum(gap, GAP_SCALE) / 1e6
        ihh[A] += 0.5 * (e_prev[A] + e) * d[:, None]
        e_prev[A] = e
        steps[A] += 1
        L[A] = np.take_along_axis(np.cumsum(cnt > 0, 1) - 1, key, 1)
        prev_site[A] = s
        done[A] = (np.abs(pos[s] - pos[cores[A]]) >= MAX_EXTEND) | (sq == 0)
        s += direction
    return ihh, dropped, steps


def replicate_cores(pos: np.ndarray, G: np.ndarray, site_vcf: int) -> dict:
    """pos (relative to the site), dac, ihh1k (cores, len(KS); NaN where the
    locus is dropped) and steps of the cores within HALF of site_vcf."""
    cores = np.nonzero(np.abs(pos - site_vcf) <= HALF)[0]
    if len(cores) == 0:
        return {}
    r, rd, rs = walk(pos, G, cores, +1)
    lf, ld, ls = walk(pos, G, cores, -1)
    ihh = r + lf
    ihh[rd | ld] = np.nan
    return {"pos": pos[cores] - site_vcf, "dac": G[cores].sum(1, dtype=np.int64),
            "ihh1k": ihh, "ihh1k_left": lf, "ihh1k_right": r, "steps": rs + ls}


# --- H1K -----------------------------------------------------------------------


def window_stats(G: np.ndarray, first: int) -> np.ndarray:
    """H1K (len(KS)) of the window of WINDOW sites from panel index `first`."""
    m = G.shape[1]
    hap = np.ascontiguousarray(np.packbits(G[first:first + WINDOW], axis=0).T)
    _, c = np.unique(hap.view([("", hap.dtype)] * hap.shape[1]).ravel(), return_counts=True)
    c = np.concatenate([c, np.zeros(max(KS))]).astype(np.float64)[None, :]
    return ((c * c).sum() + merged(c)[0]) / (m * m)


def replicate_windows(pos: np.ndarray, G: np.ndarray, site_vcf: int) -> dict:
    """start, end (bp, relative to the site) and h1k (windows, len(KS)) of
    the windows that overlap the site +- HALF; houki's layout from the
    panel's first locus."""
    firsts = np.arange(0, len(pos) - WINDOW + 1, STEP)
    if len(firsts) == 0:
        return {"start": np.empty(0, np.int64), "end": np.empty(0, np.int64),
                "h1k": np.empty((0, len(KS)))}
    start, end = pos[firsts], pos[firsts + WINDOW - 1]
    keep = (end >= site_vcf - HALF) & (start <= site_vcf + HALF)
    firsts = firsts[keep]
    h = np.array([window_stats(G, f) for f in firsts]).reshape(len(firsts), len(KS))
    return {"start": start[keep] - site_vcf, "end": end[keep] - site_vcf, "h1k": h}


# --- sets and the run ------------------------------------------------------------


def sets(n_hap: int) -> list[tuple[str, S.Scenario, list[tuple[str, S.Scenario]]]]:
    """(set name, its null, [(label, sweep)])."""
    f = S.FLANK
    const = lambda **kw: dataclasses.replace(S.Scenario("const", "human", n_hap, **kw), flank=f)  # noqa: E731
    C = S.COMPLETE
    msp = [
        ("hard f0.7 s0.01", const(kind="hard", end_freq=0.7, s=0.01)),
        ("hard complete s0.05", const(kind="hard", end_freq=C, s=0.05)),
        ("hard complete s0.01, 2000 gen", const(kind="hard", end_freq=C, s=0.01, age=2000)),
        ("soft 1% f0.9", const(kind="soft", end_freq=0.9, s=0.05, start_freq=0.01)),
        ("soft 1% complete", const(kind="soft", end_freq=C, s=0.05, start_freq=0.01)),
        ("soft 5% f0.9", const(kind="soft", end_freq=0.9, s=0.05, start_freq=0.05)),
        ("soft 5% complete", const(kind="soft", end_freq=C, s=0.05, start_freq=0.05)),
    ]
    rec = [(f"recurrent theta {sc.theta:g}", sc) for sc in S.slim_sweeps("rec", "human", n_hap)]
    return [("const", const(kind="neutral"), msp),
            ("rec", S.Scenario("rec", "human", n_hap, "neutral"), rec)]


def rmap_sets(n_hap: int) -> list[tuple[str, S.Scenario, list[tuple[str, S.Scenario]]]]:
    """Recombination maps (research.md 3.14; scenarios.RMAPS): the null is the genome,
    random segments of the pedigree map ("d"). Judged against it: neutral
    regions in the lowest, middle and highest tenth of the local rate
    (their "power" is the false-positive rate there) and the sweeps of
    `sets` at a middle and a high rate."""
    _, _, sweeps = sets(n_hap)[0]
    on = lambda sc, m: dataclasses.replace(sc, rmap=m)  # noqa: E731
    neutral = dataclasses.replace(S.Scenario("const", "human", n_hap, "neutral"), flank=S.FLANK)
    judged = [(f"neutral {m}", on(neutral, m)) for m in ("dlo", "dmid", "dhi")]
    judged += [(f"{label}, {m}", on(sc, m)) for m in ("dmid", "dhi") for label, sc in sweeps]
    return [("map", on(neutral, "d"), judged)]


def run_chunk(sc: S.Scenario, reps: list[int]) -> dict:
    """The chunk's cores and windows, each with its replicate number."""
    site = S.SITE_VCF + sc.flank
    cores, wins = [], []
    for rep in reps:
        pos, G = H.panel(S.simulate(sc, rep))
        c = replicate_cores(pos, G, site)
        if c:
            c["rep"] = np.full(len(c["pos"]), rep)
            cores.append(c)
        w = replicate_windows(pos, G, site)
        w["rep"] = np.full(len(w["start"]), rep)
        wins.append(w)
    out = {f"w.{k}": np.concatenate([w[k] for w in wins]) for k in wins[0]}
    if cores:
        out.update({f"c.{k}": np.concatenate([c[k] for c in cores]) for k in cores[0]})
    return out


def run(root: pathlib.Path, n_hap: int, neutral_reps: int, sweep_reps: int, jobs: int,
        chunk: int, rmaps: bool = False) -> None:
    from concurrent.futures import ProcessPoolExecutor, as_completed

    root.mkdir(parents=True, exist_ok=True)
    todo = []
    for _, null, sweeps in (rmap_sets if rmaps else sets)(n_hap):
        for sc in [null] + [s for _, s in sweeps]:
            path = root / f"{sc.name}.npz"
            if not path.exists():
                n = neutral_reps if sc.is_neutral else sweep_reps
                todo.append((sc, path, [list(range(a, min(a + chunk, n))) for a in range(0, n, chunk)]))
    t0 = time.time()
    parts: dict = {}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = {ex.submit(run_chunk, sc, ch): (sc.name, ch[0]) for sc, _, chunks in todo for ch in chunks}
        for i, fu in enumerate(as_completed(futs), 1):
            name, first = futs[fu]
            parts.setdefault(name, {})[first] = fu.result()
            print(f"[{i}/{len(futs)}] {name} r{first} ({time.time() - t0:.0f}s)", flush=True)
    for sc, path, chunks in todo:
        ps = [parts[sc.name][ch[0]] for ch in chunks]
        keys = sorted(set().union(*ps))
        tmp = path.with_name(path.name + ".tmp.npz")
        np.savez(tmp, **{k: np.concatenate([p[k] for p in ps if k in p]) for k in keys})
        os.replace(tmp, path)
    print(f"n{n_hap}: {len(todo)} scenarios in {time.time() - t0:.0f}s", flush=True)


# --- the table -------------------------------------------------------------------


def load(root: pathlib.Path, sc: S.Scenario) -> dict:
    with np.load(root / f"{sc.name}.npz") as z:
        return {k: z[k] for k in z.files}


def region_scores(d: dict, nrep: int, mean: np.ndarray, sd: np.ndarray) -> dict:
    """{(statistic, region score): (nrep, len(KS))}; a replicate without a
    core or a window scores 0."""
    out = {}
    h = np.zeros((nrep, len(KS)))
    np.maximum.at(h, d["w.rep"], d["w.h1k"])
    out["H1K", "max"] = h
    frac, zmax = np.zeros((nrep, len(KS))), np.zeros((nrep, len(KS)))
    if "c.rep" in d:
        z = (d["c.ihh1k"] - mean) / sd
        ok = ~np.isnan(z[:, 0])
        rep, z = d["c.rep"][ok], z[ok]
        cnt = np.bincount(rep, minlength=nrep)
        for j in range(len(KS)):
            frac[:, j] = np.bincount(rep, weights=z[:, j] >= CRIT, minlength=nrep) / np.maximum(cnt, 1)
        zmax[:] = -np.inf
        np.maximum.at(zmax, rep, z)
        zmax[~np.isfinite(zmax)] = 0.0
    out["iHH1K", "frac2"] = frac
    out["iHH1K", "max"] = zmax
    return out


def table(root: pathlib.Path, n_hap: int, neutral_reps: int, sweep_reps: int,
          rmaps: bool = False) -> list[dict]:
    """Per FPR, statistic, region score and K: the power of every sweep."""
    rows = []
    for set_name, null_sc, sweeps in (rmap_sets if rmaps else sets)(n_hap):
        null = load(root, null_sc)
        mean = np.nanmean(null["c.ihh1k"], 0)
        sd = np.nanstd(null["c.ihh1k"], 0, ddof=1)
        nr = region_scores(null, neutral_reps, mean, sd)
        sw = [(label, region_scores(load(root, sc), neutral_reps if sc.is_neutral else sweep_reps, mean, sd))
              for label, sc in sweeps]
        for fpr in FPRS:
            for key in nr:
                for j, K in enumerate(KS):
                    thr = np.quantile(nr[key][:, j], 1 - fpr)
                    row = {"n": n_hap, "set": set_name, "fpr": fpr, "stat": key[0],
                           "region": key[1], "K": K,
                           "fpr_actual": float(np.mean(nr[key][:, j] > thr))}
                    for label, r in sw:
                        row[label] = float(np.mean(r[key][:, j] > thr))
                    rows.append(row)
    return rows


def fmt(rows: list[dict]) -> str:
    out = []
    for keyset in dict.fromkeys(tuple(r) for r in rows):
        out.append("\t".join(keyset))
        for r in rows:
            if tuple(r) == keyset:
                out.append("\t".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r.values()))
    return "\n".join(out) + "\n"


# --- the check against houki -------------------------------------------------------


def check(binary: str, sc: S.Scenario, rep: int) -> dict:
    """K = 2 against houki's iHH12 (each side and the sum) and K = 1, 2, 3
    against houki's h1, h12, h123 on one replicate: the largest absolute
    differences (houki prints six decimals) and the counts compared."""
    from evaluation import run as R

    ts = S.simulate(sc, rep)
    pos, G = H.panel(ts)
    site = S.SITE_VCF + sc.flank
    vcf = R.vcf_bytes(ts)
    out = {}
    col = replicate_cores(pos, G, site)
    text, _ = R.houki(binary, ["--ihh12"], vcf)
    h = R.parse(text, ["pos", "ihh12_left", "ihh12_right", "ihh12"])
    idx = {int(p): i for i, p in enumerate(h["pos"])}
    kept = ~np.isnan(col["ihh1k"][:, 1])
    j = np.array([idx[int(p)] for p in col["pos"][kept] + site])
    out["cores"] = int(kept.sum())
    out["houki_cores"] = int((np.abs(h["pos"] - site) <= HALF).sum())
    for name, mine in (("ihh12_left", col["ihh1k_left"]), ("ihh12_right", col["ihh1k_right"]),
                       ("ihh12", col["ihh1k"])):
        out[name] = float(np.abs(mine[kept, 1] - h[name][j]).max())
    w = replicate_windows(pos, G, site)
    text, _ = R.houki(binary, ["--h12"], vcf)
    g = R.parse(text, ["start", "end", "h1", "h12", "h123"])
    idx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(g["start"], g["end"]))}
    j = np.array([idx[int(a) + site, int(b) + site] for a, b in zip(w["start"], w["end"])])
    out["windows"] = len(j)
    for K, name in ((1, "h1"), (2, "h12"), (3, "h123")):
        out[name] = float(np.abs(w["h1k"][:, K - 1] - g[name][j]).max())
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("run", "table", "check"))
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path("bench/results/s9"))
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--neutral-reps", type=int, default=500)
    ap.add_argument("--sweep-reps", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--chunk", type=int, default=5)
    ap.add_argument("--rmaps", action="store_true", help="the recombination-map sets (rmap_sets)")
    ap.add_argument("--binary", default=str(pathlib.Path(__file__).resolve().parents[2] / "target/release/houki"))
    a = ap.parse_args(argv)
    root = a.root / f"n{a.n}"
    if a.cmd == "run":
        run(root, a.n, a.neutral_reps, a.sweep_reps, a.jobs, a.chunk, a.rmaps)
    elif a.cmd == "check":
        for _, null, sweeps in sets(a.n):
            for sc in (null, sweeps[-1][1]):
                print(sc.name, check(a.binary, sc, 0))
    else:
        t = fmt(table(root, a.n, a.neutral_reps, a.sweep_reps, a.rmaps))
        (root / ("s9_p3.tsv" if a.rmaps else "s9.tsv")).write_text(t)
        print(t, end="")
    return 0


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    sys.exit(main())
