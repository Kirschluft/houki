#!/usr/bin/env python3
"""The dataset profile (research.md 3.18) a `houki tune` command (not built) would print, as a
Python prototype around houki itself, and the validation of its sampler.

A unit is one chromosome of a dataset: the chicken chromosomes
(data/bench/real_chr/), 1kGP YRI chr22, and four simulated neutral regions
(constant size, human or chicken mutation rate, 100 or 1,000 haplotypes,
4 Mb). Each unit is run with the counters build at one thread, without
normalisation, once per variant (VARIANTS): the defaults of iHS, nSL and
iHH12, and each with one bound lifted. A bound's effect is the share of the
default run's loci whose printed values differ in the lifted run, or that
only one of the two runs writes.

    profile   run what is missing, then one row per unit and one per
              dataset: haplotypes, loci, density, gaps, frequency bins, the
              EHH evaluations per locus, each bound's effect
    sample    on the chicken genome's stored outputs: how far a sample's
              descriptors are from the genome's, by scheme and size
    nsl       nSL's power at several --max-extend-nsl on simulated sweeps
              (constant size, human and chicken rates): does the best
              limit differ with the marker density? `--unphased`: unphased
              nSL; `--demography bottleneck`: the held-out panels
              (research.md 3.21)
    nsl-errors
              the design of `nsl` (its scenarios, replicates 0-1999 and
              0-399, of which the first 500 / 200 are Table 34's) with the
              data errors of research.md 3.6 and their combination injected,
              at the limits NSLERR_LIMITS, for nSL and unphased nSL;
              resumable chunks under <root>/raw (default
              bench/results/nsl_errors)
    nsl-errors-table
              its tables and the readings of bench/results/nsl_errors/NOTE.md

Run: `.venv/bin/python -I prototype/tune.py profile|sample --root bench/results/t0`.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import re
import subprocess
import sys
import time

import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "prototype"))

GAP_SCALE, MAX_GAP, MAX_EXTEND, BINS, MIN_PER_BIN = 20_000, 200_000, 1_000_000, 100, 20
# name: (statistic flag, extra options, the default run it is compared with)
VARIANTS = {
    "ihs": ("--ihs", [], None),
    "ihs_noextend": ("--ihs", ["--max-extend", "0"], "ihs"),
    "ihs_nogapscale": ("--ihs", ["--gap-scale", "0"], "ihs"),
    "nsl": ("--nsl", [], None),
    "nsl_noextend": ("--nsl", ["--max-extend-nsl", "100000000"], "nsl"),
    "ihh12": ("--ihh12", [], None),
    "ihh12_noextend": ("--ihh12", ["--max-extend", "0"], "ihh12"),
    "ihh12_nomaxgap": ("--ihh12", ["--max-gap", "0"], "ihh12"),
    # research.md 3.25: the unphased statistics' bounds, and the
    # loci --trunc-ok adds, on every unit.
    "uihs": ("--ihs", ["--unphased"], None),
    "uihs_noextend": ("--ihs", ["--unphased", "--max-extend", "0"], "uihs"),
    "uihs_nogapscale": ("--ihs", ["--unphased", "--gap-scale", "0"], "uihs"),
    "unsl": ("--nsl", ["--unphased"], None),
    "unsl_noextend": ("--nsl", ["--unphased", "--max-extend-nsl", "100000000"], "unsl"),
    **{f"{v}_truncok": (f, x + ["--trunc-ok"], v) for v, (f, x) in {
        "ihs": ("--ihs", []), "nsl": ("--nsl", []), "ihh12": ("--ihh12", []),
        "uihs": ("--ihs", ["--unphased"]), "unsl": ("--nsl", ["--unphased"])}.items()},
}
SUFFIX = {"--ihs": "ihs", "--nsl": "nsl", "--ihh12": "ihh12"}
SIMS = [("human", 100), ("human", 1000), ("chicken", 100), ("chicken", 1000)]


def chrom_key(name: str):
    m = re.fullmatch(r"chr(\d+)", name)
    return (0, int(m.group(1))) if m else (1, name)


def units() -> list[tuple[str, str, object]]:
    """(dataset, unit, VCF path or (rates, n_hap))."""
    out = []
    files = sorted((REPO / "data/bench/real_chr").glob("chr*.vcf"), key=lambda p: chrom_key(p.stem))
    out += [("chicken", p.stem, p) for p in files]
    out.append(("YRI", "chr22", REPO / "data/bench/1kGP/YRI.chr22.snps.vcf.gz"))
    out += [(f"sim-{r}-n{n}", "region", (r, n)) for r, n in SIMS]
    return out


def sim_vcf(rates: str, n_hap: int, path: pathlib.Path) -> None:
    import dataclasses

    from evaluation import scenarios as S

    sc = dataclasses.replace(S.Scenario("const", rates, n_hap, "neutral"), flank=S.FLANK)
    S.write_vcf(S.simulate(sc, 0), path)


def run_variant(binary: str, root: str, dataset: str, unit: str, src, variant: str) -> str:
    d = pathlib.Path(root) / dataset / unit
    d.mkdir(parents=True, exist_ok=True)
    flag, extra, _ = VARIANTS[variant]
    if (d / f"{variant}.stderr").exists():
        return f"{dataset}/{unit}/{variant} (kept)"
    if isinstance(src, tuple):
        vcf = d / "panel.vcf"
        if not vcf.exists():
            tmp = d / f"panel.{os.getpid()}.vcf"
            sim_vcf(*src, tmp)
            os.replace(tmp, vcf)
    else:
        vcf = src
    r = subprocess.run([binary, flag, str(vcf), *extra, "--no-norm", "--threads", "1", "--timing",
                        "--out", str(d / variant)], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{dataset}/{unit}/{variant}: {r.stderr[-1500:]}")
    (d / f"{variant}.stderr").write_text(r.stderr)
    return f"{dataset}/{unit}/{variant}"


def run_all(binary: str, root: pathlib.Path, jobs: int) -> None:
    from concurrent.futures import ProcessPoolExecutor, as_completed

    # A simulated panel is written by its first variant: run those first.
    todo = [(ds, u, src, v) for v in VARIANTS for ds, u, src in units()
            if not (root / ds / u / f"{v}.stderr").exists()]
    first = [t for t in todo if isinstance(t[2], tuple) and t[3] == "ihs"]
    rest = [t for t in todo if t not in first]
    t0 = time.time()
    for batch in (first, rest):
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            futs = [ex.submit(run_variant, binary, str(root), *t) for t in batch]
            for i, f in enumerate(as_completed(futs), 1):
                print(f"[{i}/{len(batch)}] {f.result()} ({time.time() - t0:.0f}s)", flush=True)


# --- reading a unit ---------------------------------------------------------------


def table(d: pathlib.Path, variant: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(pos, freq, the value columns after freq) of a variant's output."""
    path = d / f"{variant}.{SUFFIX[VARIANTS[variant][0]]}.out"
    with path.open() as fh:
        names = fh.readline().rstrip("\n").split("\t")
    ip, ifr = names.index("pos"), names.index("freq")
    cols = [ip, ifr] + list(range(ifr + 1, len(names)))
    a = np.loadtxt(path, delimiter="\t", skiprows=1, usecols=cols, ndmin=2)
    return a[:, 0].astype(np.int64), a[:, 1], a[:, 2:]


def stderr_info(d: pathlib.Path, variant: str) -> dict:
    out = {}
    for line in (d / f"{variant}.stderr").read_text().splitlines():
        if line.startswith(("COUNTERS ", "TIMING ")):
            for f in line.split()[1:]:
                k, _, v = f.partition("=")
                out[k] = float(v)
        # "  loci kept   2,735  on 1 chromosome, 40 haplotypes"
        m = re.match(r"\s+loci kept .*, ([\d,]+) haplotypes$", line)
        if m:
            out["haplotypes"] = int(m.group(1).replace(",", ""))
    return out


def changed(d: pathlib.Path, variant: str) -> tuple[np.ndarray, np.ndarray, int]:
    """(pos of the default run, whether each locus differs in or is missing
    from `variant`, loci only `variant` writes)."""
    p0, _, v0 = table(d, VARIANTS[variant][2])
    p1, _, v1 = table(d, variant)
    _, i0, i1 = np.intersect1d(p0, p1, assume_unique=True, return_indices=True)
    diff = np.ones(len(p0), bool)
    diff[i0] = np.any(v0[i0] != v1[i1], axis=1)
    return p0, diff, len(p1) - len(i1)


def unit_data(d: pathlib.Path) -> dict:
    """Per-locus arrays and totals of one unit."""
    pos, freq, _ = table(d, "ihs")
    out = {"pos": pos, "freq": freq}
    for v, (_, _, base) in VARIANTS.items():
        info = stderr_info(d, v)
        if base is None:
            out[f"evals_{v}"] = info.get("core_site_evals", np.nan)
            out[f"loci_{v}"] = len(table(d, v)[0])
            out[f"scan_{v}"] = info.get("scan", np.nan)
            out["haplotypes"] = info.get("haplotypes", 0)
        else:
            p, diff, extra = changed(d, v)
            out[f"pos_{v}"], out[f"diff_{v}"], out[f"extra_{v}"] = p, diff, extra
    return out


def descriptors(us: list[dict]) -> dict:
    """The profile of a set of units (one, or a dataset's)."""
    gaps = np.concatenate([np.diff(u["pos"]) for u in us])
    span = sum(int(u["pos"][-1] - u["pos"][0]) for u in us)
    freq = np.concatenate([u["freq"] for u in us])
    loci = len(freq)
    per_bin = np.bincount(np.minimum((freq * BINS).astype(int), BINS - 1), minlength=BINS)
    occupied = per_bin[per_bin > 0]
    row = {
        "haplotypes": us[0]["haplotypes"], "loci": loci, "Mb": span / 1e6,
        "loci_per_kb": loci / span * 1e3, "gap_median": float(np.median(gaps)),
        "gap_p99": float(np.quantile(gaps, 0.99)), "gap_max": int(gaps.max()),
        "gaps_over_gap_scale": int((gaps > GAP_SCALE).sum()),
        "gaps_over_max_gap": int((gaps > MAX_GAP).sum()),
        "bins_occupied": len(occupied), "bins_under_20": int((occupied < MIN_PER_BIN).sum()),
        "loci_in_bins_under_20": float(occupied[occupied < MIN_PER_BIN].sum() / loci),
    }
    for st in ("ihs", "nsl", "ihh12"):
        row[f"evals_per_locus_{st}"] = sum(u[f"evals_{st}"] for u in us) / sum(u[f"loci_{st}"] for u in us)
    row["scan_us_per_locus_ihs"] = sum(u["scan_ihs"] for u in us) / loci * 1e6
    for v, (_, _, base) in VARIANTS.items():
        if base is not None:
            row[f"changed_{v}"] = (sum(int(u[f"diff_{v}"].sum()) for u in us)
                                   / sum(len(u[f"diff_{v}"]) for u in us))
            row[f"added_{v}"] = sum(u[f"extra_{v}"] for u in us)
    return row


def fmt(rows: list[dict]) -> str:
    keys = list(rows[0])
    out = ["\t".join(keys)]
    for r in rows:
        out.append("\t".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in r.values()))
    return "\n".join(out) + "\n"


def load_units(root: pathlib.Path) -> dict:
    """{dataset: {unit: data}}, cached in <root>/units.npz."""
    cache = root / "units.npz"
    if cache.exists():
        with np.load(cache, allow_pickle=True) as z:
            return z["data"].item()
    data: dict = {}
    for ds, u, _ in units():
        data.setdefault(ds, {})[u] = unit_data(root / ds / u)
    np.savez(cache, data=np.array(data, dtype=object))
    return data


def profile(root: pathlib.Path) -> None:
    data = load_units(root)
    rows = []
    for ds, us in data.items():
        if len(us) > 1:
            rows.append({"dataset": ds, "unit": "all", **descriptors(list(us.values()))})
        rows += [{"dataset": ds, "unit": u, **descriptors([d])} for u, d in us.items()]
    text = fmt(rows)
    (root / "profile.tsv").write_text(text)
    print(text, end="")


# --- the sampler -------------------------------------------------------------------

SAMPLE_KEYS = ("loci_per_kb", "gap_median", "gap_p99", "bins_under_20",
               "changed_ihs_noextend", "changed_ihh12_noextend", "changed_nsl_noextend")


def cut(u: dict, lo: int, hi: int) -> dict | None:
    """The loci of a unit in [lo, hi)."""
    i, j = np.searchsorted(u["pos"], (lo, hi))
    if j - i < 2:
        return None
    out = dict(u, pos=u["pos"][i:j], freq=u["freq"][i:j])
    for v, (_, _, base) in VARIANTS.items():
        if base is not None:
            i, j = np.searchsorted(u[f"pos_{v}"], (lo, hi))
            out[f"pos_{v}"], out[f"diff_{v}"] = u[f"pos_{v}"][i:j], u[f"diff_{v}"][i:j]
    # Totals of the whole unit do not apply to a part of it.
    for st in ("ihs", "nsl", "ihh12"):
        out[f"evals_{st}"], out[f"loci_{st}"] = np.nan, 1
    return out


def sample(root: pathlib.Path, seeds: int, window: int) -> None:
    """Scheme 1, whole chromosomes at random until the fraction of the
    genome's loci is reached; scheme 2, windows of `window` bp in every
    chromosome, their number proportional to its length (at least one)."""
    chick = load_units(root)["chicken"]
    us = list(chick.values())
    full = descriptors(us)
    total = sum(len(u["pos"]) for u in us)
    lengths = np.array([int(u["pos"][-1] - u["pos"][0]) for u in us])
    rows = []
    for frac in (0.01, 0.05, 0.1, 0.25):
        for scheme in ("chromosomes", "windows"):
            est = {k: [] for k in SAMPLE_KEYS}
            found = []
            for seed in range(seeds):
                rng = np.random.default_rng([seed, int(frac * 1000), scheme == "windows"])
                parts = []
                if scheme == "chromosomes":
                    n = 0
                    for i in rng.permutation(len(us)):
                        parts.append(us[i])
                        n += len(us[i]["pos"])
                        if n >= frac * total:
                            break
                else:
                    for u, length in zip(us, lengths):
                        k = max(1, int(round(frac * length / window)))
                        for s in rng.integers(0, max(1, length - window), k):
                            lo = int(u["pos"][0] + s)
                            c = cut(u, lo, lo + window)
                            if c:
                                parts.append(c)
                d = descriptors(parts)
                for k in SAMPLE_KEYS:
                    est[k].append(d[k])
                found.append(sum(int(p["diff_ihs_noextend"].sum()) for p in parts) > 0)
            row = {"fraction": frac, "scheme": scheme}
            for k in SAMPLE_KEYS:
                e = np.array(est[k], dtype=float)
                rel = np.abs(e - full[k]) / full[k] if full[k] else np.abs(e)
                row[f"{k}:median_err"] = float(np.median(rel))
                row[f"{k}:p95_err"] = float(np.quantile(rel, 0.95))
            row["finds_a_cut_ihs_curve"] = float(np.mean(found))
            rows.append(row)
    print("genome:", {k: round(float(full[k]), 5) for k in SAMPLE_KEYS})
    text = fmt(rows)
    (root / "sample.tsv").write_text(text)
    print(text, end="")
    # Scheme 3's premise: are the cut curves where markers are sparse?
    wins = []
    for u in us:
        p, diff = u["pos_ihs_noextend"], u["diff_ihs_noextend"]
        w = (p - p[0]) // window
        n = np.bincount(w)
        c = np.bincount(w, weights=diff)
        wins += [(a, b) for a, b in zip(n, c) if a > 0]
    n, c = np.array(wins).T
    order = np.argsort(n)
    for q in (0.05, 0.1, 0.25):
        k = int(len(n) * q)
        print(f"sparsest {q:.0%} of {window // 1000} kb windows hold {c[order[:k]].sum() / max(c.sum(), 1):.1%} "
              f"of the cut iHS curves and {n[order[:k]].sum() / n.sum():.1%} of the loci")


# --- nSL's site limit ----------------------------------------------------------------

NSL_LIMITS = (25, 50, 100, 200, 400, 1600)
NSL_HALF = 250_000


def nsl_sets(rates: str, n_hap: int, demography: str = "const"):
    """The neutral scenario and seven sweeps (those of merge.py), with 1 Mb flanks."""
    import dataclasses

    from evaluation import scenarios as S

    mk = lambda **kw: dataclasses.replace(S.Scenario(demography, rates, n_hap, **kw), flank=S.FLANK)  # noqa: E731
    C = S.COMPLETE
    return [mk(kind="neutral"),
            mk(kind="hard", end_freq=0.7, s=0.01), mk(kind="hard", end_freq=C, s=0.05),
            mk(kind="hard", end_freq=C, s=0.01, age=2000),
            mk(kind="soft", end_freq=0.9, s=0.05, start_freq=0.01),
            mk(kind="soft", end_freq=C, s=0.05, start_freq=0.01),
            mk(kind="soft", end_freq=0.9, s=0.05, start_freq=0.05),
            mk(kind="soft", end_freq=C, s=0.05, start_freq=0.05)]


def nsl_chunk(binary: str, name: str, rates: str, n_hap: int, reps: list[int],
              demography: str = "const", stat: str = "nsl") -> dict:
    """Per limit: freq, nSL and replicate of the loci within NSL_HALF of the
    site, and the core-site evaluations of each replicate."""
    from evaluation import run as R
    from evaluation import scenarios as S

    sc = next(s for s in nsl_sets(rates, n_hap, demography) if s.name == name)
    out: dict = {}
    for rep in reps:
        vcf = R.vcf_bytes(S.simulate(sc, rep))
        for lim in NSL_LIMITS:
            d = R.central(R.one_stat(binary, stat, vcf, ["--max-extend-nsl", str(lim)], n_hap), sc.flank)
            m = np.abs(d["pos"] - S.SITE_VCF) <= NSL_HALF
            o = out.setdefault(lim, {"freq": [], "score": [], "rep": [], "evals": []})
            o["freq"].append(d["dac"][m] / n_hap)
            o["score"].append(d["score"][m])
            o["rep"].append(np.full(int(m.sum()), rep))
            o["evals"].append(d["core_site_evals"])
    return {lim: {k: np.concatenate(v) if k != "evals" else np.array(v) for k, v in o.items()}
            for lim, o in out.items()}


def nsl(root: pathlib.Path, binary: str, jobs: int, neutral_reps: int, sweep_reps: int,
        unphased: bool = False, demography: str = "const") -> None:
    """Power of nSL (share of loci with |z| >= 2 within NSL_HALF, 1% FPR,
    frequency bins from the null) at each --max-extend-nsl; unphased nSL with
    `unphased` (research.md 3.21), on `demography`'s panels (const:
    3.18's design; bottleneck: held out). Into <root>/nsl.tsv, or
    <root>/[u]nsl-<demography>.tsv for the others."""
    from concurrent.futures import ProcessPoolExecutor

    from evaluation import metrics as Mx

    stat = "unsl" if unphased else "nsl"
    out = "nsl.tsv" if stat == "nsl" and demography == "const" else f"{stat}-{demography}.tsv"
    rows = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for rates, n_hap in SIMS:
            futs = {}
            for sc in nsl_sets(rates, n_hap, demography):
                n = neutral_reps if sc.is_neutral else sweep_reps
                futs[sc.name] = [ex.submit(nsl_chunk, binary, sc.name, rates, n_hap, list(range(a, min(a + 5, n))),
                                           demography, stat)
                                 for a in range(0, n, 5)]
            data = {}
            for name, fs in futs.items():
                parts = [f.result() for f in fs]
                data[name] = {lim: {k: np.concatenate([p[lim][k] for p in parts]) for k in parts[0][lim]}
                              for lim in NSL_LIMITS}
                print(f"{name} done", flush=True)
            names = list(data)
            base = data[names[0]][100]["evals"].mean()
            for lim in NSL_LIMITS:
                null = data[names[0]][lim]
                bins = Mx.Bins(null["freq"], null["score"], True)

                def region(d, nrep):
                    z = np.abs(bins.normalise(d["freq"], d["score"]))
                    ok = ~np.isnan(z)
                    cnt = np.bincount(d["rep"][ok], minlength=nrep)
                    return np.bincount(d["rep"][ok], weights=z[ok] >= 2.0, minlength=nrep) / np.maximum(cnt, 1)

                thr = np.quantile(region(null, neutral_reps), 0.99)
                row = {"rates": rates, "n": n_hap, "limit": lim,
                       "evals": float(null["evals"].mean() / base),
                       "fpr": float(np.mean(region(null, neutral_reps) > thr))}
                pw = []
                for name in names[1:]:
                    pw.append(float(np.mean(region(data[name][lim], sweep_reps) > thr)))
                    row[name.split(f"-n{n_hap}-")[1]] = pw[-1]
                rows.append({**row, "mean": float(np.mean(pw))})
            (root / out).write_text(fmt(rows))
    print(fmt(rows), end="")


# --- nSL's site limit with data errors ---------------------------------------------------
#
# bench/results/nsl_errors/NOTE.md. The design of `nsl` (nsl_sets, constant size, its
# replicate numbers extended, so the first 500 / 200 replicates of the clean condition
# are those of Tables 34 and 37) with the errors of research.md 3.6 injected by
# errors.apply, as `evaluate.py run --errors` does. Each replicate is simulated once per
# chunk; every condition, statistic and limit of it reads the same genealogy, and every
# limit of a condition the same errors, so all differences are paired by replicate. Each
# cell is judged against the null with the same errors at the same limit.

NSLERR_LIMITS = (25, 50, 100, 200, 400)
NSLERR_REPS = (2000, 400)  # neutral, per sweep
COMBINED = "g0.001+p0.01"
NSLERR_CONDITIONS = ("none", "g0.001", "g0.01", "p0.01", "p0.05", COMBINED)  # "none", scenarios.ERRORS, both
NSLERR_REALISTIC = ("g0.001", "p0.01", COMBINED)  # g0.01 and p0.05 are stress tests
# What runs. Phase switches leave the genotypes, hence unphased nSL, as they were
# (test_errors.py), so unphased nSL runs without them ...
NSLERR_STATS = {"nsl": NSLERR_CONDITIONS, "unsl": ("none", "g0.001", "g0.01")}
# ... and what is read: unphased nSL under the combination is its genotype part.
NSLERR_READ = {"nsl": NSLERR_CONDITIONS, "unsl": ("none", "g0.001", "g0.01", COMBINED)}
NSLERR_SAME = {("unsl", COMBINED): "g0.001"}
NSLERR_CHUNK = 5
NSLERR_ROOT = REPO / "bench/results/nsl_errors"
# The stored results of Table 34 (phased) and Table 37 (unphased, constant size), and
# the replicates they read (neutral, per sweep).
NSLERR_REFS = {"nsl": REPO / "bench/results/rerun310/t0/nsl.tsv",
               "unsl": REPO / "bench/results/rec/x2b/unsl-const.tsv"}
NSLERR_REF_REPS = (500, 200)
NSLERR_CHECK = 0.01  # largest difference of a sweep's power from the stored one (2 of 200)
# Table 34's columns, as indices into the seven sweeps of nsl_sets.
NSLERR_GROUPS = {"hard": (0, 1), "old": (2,), "soft from 1%": (3, 4), "soft from 5%": (5, 6)}
NSLERR_EQUAL = 0.03                # "equal": the interval within this of 0; "not worse": lower end at -this
NSLERR_WORSE = 0.02                # "worse": the upper end below -this
NSLERR_FLOOR, NSLERR_CEIL = 0.02, 0.98  # both powers at or beyond one of these: no evidence
NSLERR_HOLDOUT = 0.02              # a condition whose mean hold-out FPR exceeds this reads open
NSLERR_KEY_COLS = ("dac", "score", "rep", "evals", "loci")


def nslerr_chunk(binary: str, name: str, rates: str, n_hap: int, first: int, last: int, path: str,
                 limits=NSLERR_LIMITS, conditions=NSLERR_CONDITIONS) -> tuple[str, float]:
    """Replicates [first, last) of one scenario of nsl_sets into the npz `path`: per
    condition, statistic and limit (key <condition>:<statistic>:<limit>), the loci
    within NSL_HALF of the site (`dac`, the unnormalised `score`, `rep`) and per
    replicate the core-site evaluations (`evals`) and the loci kept in the central
    region (`loci`); also `reps`, `sites` and the chunk's `seconds`."""
    import dataclasses

    from evaluation import errors as E
    from evaluation import run as R
    from evaluation import scenarios as S

    t0 = time.time()
    sc = next(s for s in nsl_sets(rates, n_hap) if s.name == name)
    acc: dict = {}
    sites = []
    for rep in range(first, last):
        ts = S.simulate(sc, rep)
        clean = R.vcf_bytes(ts)
        sites.append(ts.num_sites)
        for cond in conditions:
            stats = [st for st, cs in NSLERR_STATS.items() if cond in cs]
            if not stats:
                continue
            vcf = clean if cond == "none" else E.apply(clean, ts, dataclasses.replace(sc, errors=cond), rep)
            for st in stats:
                for lim in limits:
                    d = R.central(R.one_stat(binary, st, vcf, ["--max-extend-nsl", str(lim)], n_hap), sc.flank)
                    m = np.abs(d["pos"] - S.SITE_VCF) <= NSL_HALF
                    o = acc.setdefault(f"{cond}:{st}:{lim}", {k: [] for k in NSLERR_KEY_COLS})
                    o["dac"].append(d["dac"][m])
                    o["score"].append(d["score"][m])
                    o["rep"].append(np.full(int(m.sum()), rep))
                    o["evals"].append(d["core_site_evals"])
                    o["loci"].append(len(d["pos"]))
    arrays = {"reps": np.arange(first, last, dtype=np.int64), "sites": np.array(sites, dtype=np.int64)}
    for key, o in acc.items():
        arrays[f"{key}:dac"] = np.concatenate(o["dac"]).astype(np.uint16)
        arrays[f"{key}:score"] = np.concatenate(o["score"]).astype(np.float64)  # as `nsl` read it
        arrays[f"{key}:rep"] = np.concatenate(o["rep"]).astype(np.int32)
        arrays[f"{key}:evals"] = np.array(o["evals"], dtype=np.int64)
        arrays[f"{key}:loci"] = np.array(o["loci"], dtype=np.int64)
    arrays["seconds"] = np.array(time.time() - t0)
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez(tmp, **arrays)
    os.replace(tmp, p)
    return path, time.time() - t0


def nslerr_plan(root: pathlib.Path, neutral_reps: int, sweep_reps: int) -> list[tuple]:
    """(scenario name, rates, n_hap, first, last, path) of every chunk not yet on disk,
    the largest panels first."""
    todo = []
    for rates, n_hap in SIMS:
        for sc in nsl_sets(rates, n_hap):
            n = neutral_reps if sc.is_neutral else sweep_reps
            for first in range(0, n, NSLERR_CHUNK):
                last = min(first + NSLERR_CHUNK, n)
                p = root / "raw" / sc.name / f"r{first:05d}-{last:05d}.npz"
                if not p.exists():
                    todo.append((n_hap * (4 if rates == "chicken" else 1), sc.name, rates, n_hap, first, last, p))
    todo.sort(key=lambda t: -t[0])
    return [t[1:] for t in todo]


def nslerr_run(root: pathlib.Path, binary: str, jobs: int, neutral_reps: int, sweep_reps: int,
               limits=NSLERR_LIMITS, conditions=NSLERR_CONDITIONS) -> None:
    import json
    from concurrent.futures import ProcessPoolExecutor, as_completed

    from evaluation import run as R

    args = {"study": "nsl-errors", "limits": list(limits), "conditions": list(conditions),
            "neutral_reps": neutral_reps, "sweep_reps": sweep_reps, "chunk": NSLERR_CHUNK}
    m = R.manifest(binary, args)
    mpath = root / "raw" / "MANIFEST.json"
    if mpath.exists():
        old = json.loads(mpath.read_text())
        diff = [k for k in ("binary_sha256", "msprime", *args) if old.get(k) != m[k]]
        if diff:
            raise SystemExit(f"{mpath} differs in {diff}: use another --root")
    mpath.parent.mkdir(parents=True, exist_ok=True)
    mpath.write_text(json.dumps(m, indent=2) + "\n")
    todo = nslerr_plan(root, neutral_reps, sweep_reps)
    print(f"{len(todo)} chunks to run, {jobs} jobs, {m['git']}", flush=True)
    t0 = time.time()
    cost: dict = {}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = {ex.submit(nslerr_chunk, binary, name, rates, n_hap, a, b, str(p), limits, conditions):
                (rates, n_hap, b - a) for name, rates, n_hap, a, b, p in todo}
        try:
            for i, f in enumerate(as_completed(futs), 1):
                path, secs = f.result()  # a failed chunk raises here and stops the run
                rates, n_hap, k = futs[f]
                c = cost.setdefault((rates, n_hap), [0.0, 0])
                c[0] += secs
                c[1] += k
                q = pathlib.Path(path)
                print(f"[{i}/{len(todo)}] {q.parent.name}/{q.name} {secs:.0f}s ({time.time() - t0:.0f}s)", flush=True)
        except BaseException:
            ex.shutdown(cancel_futures=True)
            raise
    # The cost of the full design (NSLERR_REPS), from what ran.
    full = NSLERR_REPS[0] + 7 * NSLERR_REPS[1]
    cpu = 0.0
    for (rates, n_hap), (secs, reps) in sorted(cost.items()):
        print(f"cost {rates} n{n_hap}: {secs / reps:.2f} s per replicate ({reps} replicates)", flush=True)
        cpu += secs / reps * full
    if cost:
        print(f"projected for the full design ({NSLERR_REPS[0]} neutral, {NSLERR_REPS[1]} per sweep): "
              f"{cpu / 3600:.1f} CPU-h, {cpu / 3600 / jobs:.2f} h at {jobs} jobs", flush=True)
    print(f"DONE {len(todo)} chunks in {time.time() - t0:.0f}s", flush=True)


def nslerr_load(root: pathlib.Path, name: str) -> tuple[dict, np.ndarray]:
    """({key: {column: array}}, replicate numbers) of a scenario's chunks, in order."""
    from evaluation import run as R

    chunks = [R.load_chunk(p) for p in sorted((root / "raw" / name).glob("r?????-?????.npz"))]
    if not chunks:
        return {}, np.empty(0, np.int64)
    reps = np.concatenate([c["reps"] for c in chunks])
    keys = sorted({k.rsplit(":", 1)[0] for k in chunks[0] if k.count(":") == 3})
    return {key: {col: np.concatenate([c[f"{key}:{col}"] for c in chunks]) for col in NSLERR_KEY_COLS}
            for key in keys}, reps


def nslerr_head(d: dict, n: int) -> dict:
    """The loci of replicates below n (the per-replicate columns cut to n)."""
    k = d["rep"] < n
    return {"dac": d["dac"][k], "score": d["score"][k], "rep": d["rep"][k],
            "evals": d["evals"][:n], "loci": d["loci"][:n]}


def nslerr_region(bins, d: dict, nrep: int, n_hap: int) -> np.ndarray:
    """Per replicate, the share of loci with |z| >= 2 (0 without loci): `nsl`'s score."""
    z = np.abs(bins.normalise(d["dac"] / n_hap, d["score"]))
    ok = ~np.isnan(z)
    cnt = np.bincount(d["rep"][ok], minlength=nrep)
    return np.bincount(d["rep"][ok], weights=z[ok] >= 2.0, minlength=nrep) / np.maximum(cnt, 1)


def nslerr_scores(null: dict, sweeps: list, n0: int, ns: int, n_hap: int):
    """Region scores of the null and of each sweep, in the null's frequency bins."""
    from evaluation import metrics as Mx

    bins = Mx.Bins(null["dac"] / n_hap, null["score"], True)
    return nslerr_region(bins, null, n0, n_hap), [nslerr_region(bins, d, ns, n_hap) for d in sweeps]


def nslerr_power(r0: np.ndarray, rs: list, i0: np.ndarray, iss: list):
    """(power of each sweep at 1% FPR, the null's share above its cutoff, the hold-out
    share, bootstrap powers B x sweeps). The cutoff is the null's 0.99 quantile, a sweep
    replicate counts when strictly above it (as `nsl`). Hold-out: the cutoff of one half of
    the null replicates, the share of the other half above it, both ways averaged. The
    bootstrap resamples replicates with the indices i0 (null) and iss (per sweep), the
    cutoff recomputed in each resample (the frequency bins are not)."""
    thr = np.quantile(r0, 0.99)
    point = np.array([np.mean(r > thr) for r in rs])
    h = len(r0) // 2
    hold = 0.5 * (np.mean(r0[h:] > np.quantile(r0[:h], 0.99)) + np.mean(r0[:h] > np.quantile(r0[h:], 0.99)))
    bthr = np.quantile(r0[i0], 0.99, axis=1)[:, None]
    boot = np.stack([(r[ix] > bthr).mean(1) for r, ix in zip(rs, iss)], 1)
    return point, float(np.mean(r0 > thr)), float(hold), boot


def nslerr_verdict(lo: float, hi: float) -> str:
    """A paired difference by its 95% interval (NOTE.md), the first that applies."""
    if hi < -NSLERR_WORSE:
        return "worse"
    if hi < 0:
        return "slightly worse"
    if lo > 0:
        return "beats"
    if lo >= -NSLERR_EQUAL and hi <= NSLERR_EQUAL:
        return "equal"
    if lo >= -NSLERR_EQUAL:
        return "not worse"
    return "open"


NSLERR_HOLDS = ("slightly worse", "beats", "equal", "not worse")
NSLERR_NONE = ("no evidence", "unmoved")  # readings that carry no evidence


def nslerr_evidence(a: float, b: float) -> bool:
    """False when both powers are at the floor or both at the ceiling."""
    return not ((a <= NSLERR_FLOOR and b <= NSLERR_FLOOR) or (a >= NSLERR_CEIL and b >= NSLERR_CEIL))


def nslerr_q1(rs: list) -> str:
    """Q1's answer over the cells of a statistic and condition (NOTE.md)."""
    ev = [r for r in rs if r not in NSLERR_NONE]
    if len(ev) < 3:
        return "no evidence"
    if "worse" in ev:
        return "no"
    if len(rs) == 4 and rs.count("beats") == 4:
        return "keeps gain"
    if all(r in NSLERR_HOLDS for r in ev):
        return "yes"
    return "open"


def nslerr_q2(rs: list) -> str:
    """Q2's summary over the rows of a statistic, condition and sweep group (NOTE.md)."""
    ev = [r for r in rs if r not in NSLERR_NONE]
    if len(ev) < 2:
        return "no evidence"
    if "worse" in ev:
        return "no"
    nb = ev.count("beats")
    return "yes" if nb > len(ev) / 2 and nb >= 2 else "open"


def nslerr_ref(path: pathlib.Path) -> dict:
    """{(rates, n, limit): seven powers} of a stored `nsl` table."""
    lines = path.read_text().splitlines()
    names = lines[0].split("\t")
    sweeps = [c for c in names if c.startswith(("hard", "soft"))]
    out = {}
    for ln in lines[1:]:
        f = dict(zip(names, ln.split("\t")))
        out[(f["rates"], int(f["n"]), int(f["limit"]))] = np.array([float(f[c]) for c in sweeps])
    return out


def nslerr_table(root: pathlib.Path, boot: int = 4000, refs: dict | None = None,
                 ref_reps: tuple = NSLERR_REF_REPS) -> str:
    import json

    refs = NSLERR_REFS if refs is None else refs
    m = json.loads((root / "raw" / "MANIFEST.json").read_text())
    limits, conds = m["limits"], m["conditions"]
    n0, ns = m["neutral_reps"], m["sweep_reps"]
    out: list[str] = []
    emit = out.append
    emit(f"# nSL's site limit with data errors\n\nbinary {m['git']} (sha256 {m['binary_sha256'][:12]}), "
         f"msprime {m['msprime']}; {n0} neutral and {ns} per sweep; limits {limits}; conditions {conds}; "
         f"{boot} bootstrap resamples, paired by replicate, the cutoff recomputed in each, the frequency "
         "bins not (the intervals are slightly narrow). Unphased nSL under "
         f"{COMBINED} is its genotype part, g0.001 (switches leave it unchanged).")
    res: dict = {}
    check: dict = {}  # (statistic, rates, n, limit): the clean condition on the stored tables' replicates
    missing, empty = [], []
    for pi, (rates, n_hap) in enumerate(SIMS):
        scs = nsl_sets(rates, n_hap)
        data = {}
        for sc in scs:
            n = n0 if sc.is_neutral else ns
            data[sc.name], reps = nslerr_load(root, sc.name)
            if not np.array_equal(np.sort(reps), np.arange(n)):
                missing.append(f"{sc.name}: {len(reps)} of {n} replicates")
        rng = np.random.default_rng([1, pi])
        i0 = rng.integers(0, n0, (boot, n0))
        iss = [rng.integers(0, ns, (boot, ns)) for _ in scs[1:]]
        for st, rconds in NSLERR_READ.items():
            for cond in (c for c in conds if c in rconds):
                src = NSLERR_SAME.get((st, cond), cond)
                for lim in limits:
                    key = f"{src}:{st}:{lim}"
                    if any(key not in data[sc.name] for sc in scs):
                        continue  # cells are counted from the data
                    null = data[scs[0].name][key]
                    r0, rs = nslerr_scores(null, [data[sc.name][key] for sc in scs[1:]], n0, ns, n_hap)
                    point, fpr, hold, b = nslerr_power(r0, rs, i0, iss)
                    for sc in (scs if lim == 100 and src == cond else ()):
                        d = data[sc.name][key]
                        n = n0 if sc.is_neutral else ns
                        none = n - len(np.unique(d["rep"]))
                        if none > 0.05 * n:
                            empty.append(f"{key} {sc.name}: {none} of {n} replicates without loci near the site")
                    res[(st, cond, rates, n_hap, lim)] = {
                        "point": point, "fpr": fpr, "hold": hold, "boot": b, "r": [r0, *rs],
                        "evals": float(null["evals"].mean()), "loci": float(null["loci"].mean())}
                    if cond == "none" and n0 >= ref_reps[0] and ns >= ref_reps[1]:
                        h0, hs = ref_reps
                        c0, cs = nslerr_scores(nslerr_head(null, h0),
                                               [nslerr_head(data[sc.name][key], hs) for sc in scs[1:]], h0, hs, n_hap)
                        thr = np.quantile(c0, 0.99)
                        check[(st, rates, n_hap, lim)] = np.array([np.mean(r > thr) for r in cs])
    nph = sum(k[0] == "nsl" for k in res)
    emit(f"\nCells (statistic, condition, rates, haplotypes, limit) in the data: {len(res)} "
         f"({nph} nSL, {len(res) - nph} unphased nSL).")
    if missing:
        emit("\n**INCOMPLETE: no reading.**\n\n" + "\n".join(f"- {x}" for x in missing))
    if empty:
        emit("\nScenarios with more than 5% of replicates without loci within 250 kb:\n\n"
             + "\n".join(f"- {x}" for x in empty))

    def ci(x):
        lo, hi = np.quantile(x, [0.025, 0.975])
        return float(lo), float(hi)

    def fmt_d(d, lo, hi):
        return f"{d:+.3f} ({lo:+.3f}, {hi:+.3f})"

    # The check: the clean condition, on the first 500 / 200 replicates, against the stored tables.
    emit(f"\n## Check: the clean condition on replicates below {ref_reps[0]} / {ref_reps[1]} against "
         "Tables 34 and 37\n")
    emit("Rows that are not exact:\n\n| statistic | rates | n | sites | stored | now | largest difference |\n"
         "|---|---|---|---|---|---|---|")
    compared = exact = bad = 0
    for st, path in refs.items():
        if not pathlib.Path(path).exists():
            emit(f"| {st} | | | | {path} missing | | |")
            bad += 1
            continue
        ref = nslerr_ref(pathlib.Path(path))
        for (s, rates, n_hap, lim), now in check.items():
            if s != st or (rates, n_hap, lim) not in ref:
                continue
            p7 = ref[(rates, n_hap, lim)]
            dd = np.abs(now - p7)
            compared += 1
            if dd.max() < 1e-9:
                exact += 1
                continue
            bad += dd.max() > NSLERR_CHECK + 1e-9
            emit(f"| {st} | {rates} | {n_hap} | {lim} | " + " ".join(f"{x:.3f}" for x in p7) + " | "
                 + " ".join(f"{x:.3f}" for x in now) + f" | {dd.max():.3f} |")
    passed = compared > 0 and bad == 0
    emit(f"\nCheck: {exact} of {compared} rows exact, {bad} with a sweep more than {NSLERR_CHECK} away: "
         + ("PASSED" if passed else "FAILED, no reading"))
    reading = passed and not missing

    # Power by limit.
    tsv = ["\t".join(["statistic", "condition", "rates", "n", "limit", "evals_rel", "loci_per_rep",
                      *[sc.name.split("-n100-")[1] for sc in nsl_sets("human", 100)[1:]], "mean", "fpr",
                      "fpr_holdout"])]
    for st in NSLERR_READ:
        for cond in conds:
            rows = [(k, v) for k, v in res.items() if k[0] == st and k[1] == cond]
            if not rows:
                continue
            emit(f"\n## Power at 1% FPR, {st}, errors {cond}\n")
            emit("| rates | n | sites | EHH work | " + " | ".join(NSLERR_GROUPS) + " | mean of seven | null FPR | "
                 "hold-out FPR |\n|---|---|---|---|" + "---|" * (len(NSLERR_GROUPS) + 3))
            for (_, _, rates, n_hap, lim), v in rows:
                base = res.get((st, cond, rates, n_hap, 100))
                work = v["evals"] / base["evals"] if base and base["evals"] > 0 else float("nan")
                g = [v["point"][list(ix)].mean() for ix in NSLERR_GROUPS.values()]
                emit(f"| {rates} | {n_hap} | {lim} | {work:.2f} | " + " | ".join(f"{x:.3f}" for x in g)
                     + f" | {v['point'].mean():.3f} | {v['fpr']:.3f} | {v['hold']:.3f} |")
                tsv.append("\t".join([st, cond, rates, str(n_hap), str(lim), f"{work:.4g}", f"{v['loci']:.1f}",
                                      *[f"{x:.4g}" for x in v["point"]], f"{v['point'].mean():.4g}",
                                      f"{v['fpr']:.4g}", f"{v['hold']:.4g}"]))
    (root / "power.tsv").write_text("\n".join(tsv) + "\n")

    # A condition whose null cutoff is unstable (hold-out FPR) reads open.
    unstable = set()
    for st in NSLERR_READ:
        for cond in conds:
            h = [v["hold"] for k, v in res.items() if k[0] == st and k[1] == cond]
            if h and np.mean(h) > NSLERR_HOLDOUT:
                unstable.add((st, cond))

    def diff(st, cond, rates, n_hap, a, b, ix=None):
        """Point and bootstrap of power(a) - power(b) (limits), over the sweeps ix (default
        all: the mean of seven), with the two cells."""
        ix = list(range(7)) if ix is None else list(ix)
        va, vb = res.get((st, cond, rates, n_hap, a)), res.get((st, cond, rates, n_hap, b))
        if va is None or vb is None:
            return None
        return (va["point"][ix].mean() - vb["point"][ix].mean(),
                va["boot"][:, ix].mean(1) - vb["boot"][:, ix].mean(1), va, vb, ix)

    def read(o):
        """The reading of a difference: no evidence, unmoved (the null and the sweeps
        compared), or its verdict."""
        pt, bt, va, vb, ix = o
        if not nslerr_evidence(va["point"][ix].mean(), vb["point"][ix].mean()):
            return "no evidence"
        if all(np.array_equal(va["r"][j], vb["r"][j]) for j in [0, *(i + 1 for i in ix)]):
            return "unmoved"
        return nslerr_verdict(*ci(bt))

    def answer(st, cond, a):
        if not reading:
            return "no reading"
        return "open (hold-out FPR)" if (st, cond) in unstable else a

    def limit_table(title, a, b, ix, panels):
        """A difference a - b of two limits per cell, with its reading, the same under
        no errors, and the difference of the two; returns {(st, cond): readings}."""
        emit(f"\n## {title}\n")
        emit("| statistic | errors | rates | n | " + f"{b} | {a} | {a} - {b} | reading | no errors: reading | "
             "minus the same, no errors |\n|---|---|---|---|---|---|---|---|---|---|")
        got: dict = {}
        for st in NSLERR_READ:
            for cond in conds:
                for rates, n_hap in panels:
                    o = diff(st, cond, rates, n_hap, a, b, ix)
                    if o is None:
                        continue
                    r = read(o)
                    got.setdefault((st, cond), []).append(r)
                    base = diff(st, "none", rates, n_hap, a, b, ix) if cond != "none" else None
                    extra = f"{read(base)} | {fmt_d(o[0] - base[0], *ci(o[1] - base[1]))}" if base else " | "
                    emit(f"| {st} | {cond} | {rates} | {n_hap} | {o[3]['point'][o[4]].mean():.3f} | "
                         f"{o[2]['point'][o[4]].mean():.3f} | {fmt_d(o[0], *ci(o[1]))} | {r} | {extra} |")
        return got

    # Q1: 200 against 100 on the mean of seven.
    q1 = limit_table("Q1: 200 sites against 100, mean of seven sweeps", 200, 100, None, SIMS)
    emit("\n| statistic | errors | realistic | cells | beats | equal | not worse | slightly worse | open | worse | "
         "no evidence | unmoved | Q1 |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    ans1 = {}
    for (st, cond), rs in q1.items():
        ans1[(st, cond)] = answer(st, cond, nslerr_q1(rs))
        c = [rs.count(k) for k in ("beats", "equal", "not worse", "slightly worse", "open", "worse",
                                   "no evidence", "unmoved")]
        kind = "realistic" if cond in NSLERR_REALISTIC else "stress" if cond != "none" else ""
        emit(f"| {st} | {cond} | {kind} | {len(rs)} | " + " | ".join(map(str, c)) + f" | {ans1[(st, cond)]} |"
             + (" (decides nothing)" if st == "unsl" else ""))
    ph = [ans1.get(("nsl", c), "missing") for c in NSLERR_REALISTIC]
    if not reading:
        act = "no reading"
    elif all(a in ("yes", "keeps gain") for a in ph):
        act = "200 stands"
    elif "no" in ph:
        act = "reopened: a 'no' at a realistic condition, for the user"
    else:
        act = "undecided: for the user"
    emit(f"\nAction for `--recommended` (phased nSL; realistic conditions {', '.join(NSLERR_REALISTIC)}: "
         f"{', '.join(ph)}): **{act}**. A 'no' under stress only is a finding and changes nothing.")

    # Q2: the old sweep and soft sweeps from 1% by limit.
    emit("\n## Q2: the old sweep and soft sweeps from 1%, power by limit\n")
    emit("| statistic | errors | rates | n | sweep | " + " | ".join(str(x) for x in limits)
         + " |\n|---|---|---|---|---|" + "---|" * len(limits))
    for st in NSLERR_READ:
        for cond in conds:
            for rates, n_hap in SIMS:
                for label in ("old", "soft from 1%"):
                    ix = list(NSLERR_GROUPS[label])
                    cells = [res.get((st, cond, rates, n_hap, x)) for x in limits]
                    if all(v is None for v in cells):
                        continue
                    emit(f"| {st} | {cond} | {rates} | {n_hap} | {label} | "
                         + " | ".join("" if v is None else f"{v['point'][ix].mean():.3f}" for v in cells) + " |")
    q2 = {"old": limit_table("Q2: the old sweep, 50 sites against 100", 50, 100, NSLERR_GROUPS["old"], SIMS),
          "soft from 1%": limit_table("Q2: soft sweeps from 1%, 200 sites against 100", 200, 100,
                                      NSLERR_GROUPS["soft from 1%"], SIMS)}
    emit("\n| statistic | errors | sweep | rows | with evidence | beats | worse | Q2 |\n"
         "|---|---|---|---|---|---|---|---|")
    for label, got in q2.items():
        for (st, cond), rs in got.items():
            ev = [r for r in rs if r not in NSLERR_NONE]
            emit(f"| {st} | {cond} | {label} | {len(rs)} | {len(ev)} | {ev.count('beats')} | {ev.count('worse')} | "
                 f"{answer(st, cond, nslerr_q2(rs))} |")
    emit("\nThe error effects (minus the same, no errors) are reported and decide nothing.")

    # Reported, deciding nothing.
    emit("\n## Reported, deciding nothing")
    limit_table("400 sites against 100 at chicken rates, mean of seven (the Q1 rule)", 400, 100, None,
                [p for p in SIMS if p[0] == "chicken"])
    limit_table("The ongoing hard sweep (0.7, s 0.01), 200 sites against 100", 200, 100, [0], SIMS)
    emit("\n### Phase-switch nulls against the clean null's cutoff\n")
    emit("The share of the errored null's replicates above the 0.99 quantile of the clean null, each "
         "standardised in its own bins (a simulated null without switches, as scripts/simnull.py makes).\n")
    emit("| errors | rates | n | " + " | ".join(str(x) for x in limits) + " |\n|---|---|---|" + "---|" * len(limits))
    for cond in (c for c in conds if "p" in c):
        for rates, n_hap in SIMS:
            cells = []
            for lim in limits:
                va, vb = res.get(("nsl", cond, rates, n_hap, lim)), res.get(("nsl", "none", rates, n_hap, lim))
                cells.append("" if va is None or vb is None
                             else f"{np.mean(va['r'][0] > np.quantile(vb['r'][0], 0.99)):.4f}")
            emit(f"| {cond} | {rates} | {n_hap} | " + " | ".join(cells) + " |")

    # Diagnostics.
    emit("\n## Diagnostics\n")
    for st in NSLERR_READ:
        for cond in conds:
            h = [v["hold"] for k, v in res.items() if k[0] == st and k[1] == cond]
            if h:
                flag = " (over 0.02: the condition reads open)" if (st, cond) in unstable else ""
                emit(f"- Hold-out FPR, {st}, {cond}: mean {np.mean(h):.4f} over {len(h)} cells, "
                     f"largest {max(h):.3f}{flag}")
    low = [k for k, v in res.items() if v["fpr"] < 0.005]
    emit(f"- Cells whose null share above the cutoff is under 0.005 (ties): {len(low)}"
         + ("".join(f"\n  - {k}" for k in low) if low else ""))
    emit("- Loci kept per null replicate at 100 sites, relative to no errors:")
    for st in NSLERR_STATS:
        for rates, n_hap in SIMS:
            b0 = res.get((st, "none", rates, n_hap, 100))
            if b0 is None:
                continue
            xs = [f"{c} {res[(st, c, rates, n_hap, 100)]['loci'] / b0['loci']:.3f}" for c in conds
                  if c != "none" and (st, c, rates, n_hap, 100) in res]
            emit(f"  - {st} {rates} n{n_hap}: {b0['loci']:.0f} loci; " + ", ".join(xs))
    text = "\n".join(out) + "\n"
    (root / "tables.md").write_text(text)
    return text


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("profile", "sample", "nsl", "nsl-errors", "nsl-errors-table"))
    ap.add_argument("--root", type=pathlib.Path, default=None,
                    help="default bench/results/t0; nsl-errors: bench/results/nsl_errors")
    ap.add_argument("--binary", default=str(REPO / "target/counters/release/houki"))
    ap.add_argument("--jobs", type=int, default=40)
    ap.add_argument("--seeds", type=int, default=100)
    ap.add_argument("--window", type=int, default=1_000_000)
    ap.add_argument("--neutral-reps", type=int, default=None, help="default 500; nsl-errors: 2000")
    ap.add_argument("--sweep-reps", type=int, default=None, help="default 200; nsl-errors: 400")
    ap.add_argument("--unphased", action="store_true", help="nsl: unphased nSL (research.md 3.21)")
    ap.add_argument("--demography", default="const", choices=("const", "bottleneck"),
                    help="nsl: the panels (bottleneck: held out)")
    ap.add_argument("--limits", default=",".join(map(str, NSLERR_LIMITS)),
                    help="nsl-errors: the --max-extend-nsl values")
    ap.add_argument("--conditions", default=",".join(NSLERR_CONDITIONS),
                    help="nsl-errors: 'none' and errors.py specs")
    ap.add_argument("--boot", type=int, default=4000, help="nsl-errors-table: bootstrap resamples")
    a = ap.parse_args(argv)
    errs = a.cmd.startswith("nsl-errors")
    if a.root is None:
        a.root = NSLERR_ROOT if errs else REPO / "bench/results/t0"
    if a.neutral_reps is None:
        a.neutral_reps = NSLERR_REPS[0] if errs else 500
    if a.sweep_reps is None:
        a.sweep_reps = NSLERR_REPS[1] if errs else 200
    a.root.mkdir(parents=True, exist_ok=True)
    if a.cmd == "nsl-errors":
        conds = tuple(a.conditions.split(","))
        if not set(conds) <= set(NSLERR_CONDITIONS):
            ap.error(f"--conditions: each of {NSLERR_CONDITIONS}")
        nslerr_run(a.root, a.binary, a.jobs, a.neutral_reps, a.sweep_reps,
                   tuple(int(x) for x in a.limits.split(",")), conds)
        return 0
    if a.cmd == "nsl-errors-table":
        print(nslerr_table(a.root, a.boot), end="")
        return 0
    if a.cmd == "profile":
        run_all(a.binary, a.root, a.jobs)
        profile(a.root)
    elif a.cmd == "nsl":
        nsl(a.root, a.binary, a.jobs, a.neutral_reps, a.sweep_reps, a.unphased, a.demography)
    else:
        sample(a.root, a.seeds, a.window)
    return 0


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    sys.exit(main())
