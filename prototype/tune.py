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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("profile", "sample", "nsl"))
    ap.add_argument("--root", type=pathlib.Path, default=REPO / "bench/results/t0")
    ap.add_argument("--binary", default=str(REPO / "target/counters/release/houki"))
    ap.add_argument("--jobs", type=int, default=40)
    ap.add_argument("--seeds", type=int, default=100)
    ap.add_argument("--window", type=int, default=1_000_000)
    ap.add_argument("--neutral-reps", type=int, default=500)
    ap.add_argument("--sweep-reps", type=int, default=200)
    ap.add_argument("--unphased", action="store_true", help="nsl: unphased nSL (research.md 3.21)")
    ap.add_argument("--demography", default="const", choices=("const", "bottleneck"),
                    help="nsl: the panels (bottleneck: held out)")
    a = ap.parse_args(argv)
    a.root.mkdir(parents=True, exist_ok=True)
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
