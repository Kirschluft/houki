"""Unphased Rsb against phased Rsb, research.md 3.31.

The scenarios of rsb.py (research.md 3.30: the SLiM two-population models
`xp`, `xpmig`, `xpold` of 3.22 with 1 Mb flanks, both rate sets, 100 and
1,000 haplotypes per population; 1,000 neutral and 500 sweep replicates) are
scanned for unphased Rsb (`--rsb --unphased`: individuals by genotype, nEHHS
over the pairs within the core's genotypes). The forward runs are the cached
ones; phased Rsb is rsb.py's scan (bench/results/rsb/raw), and `score` checks
that it gives rsb.py's thresholds and power
(bench/results/rsb/metrics_rsb.csv).

Normalised and scored as rsb.py does (one bin over the model's neutral loci,
mean and SD; the region score frac2@250kb, the top tail). Per panel:

    power    at 1% FPR per sweep, phased and unphased Rsb, beside 3.22's
             phased and unphased XP-EHH and XP-nSL (metrics_x3.csv)
    agree    on the neutral replicates, over the loci both write: Pearson
             and Spearman of the two z, and the share of phased Rsb's top 1%
             loci that are in unphased Rsb's top 1%
    loci     written per replicate, phased and unphased

and, as a yardstick for `agree`, the same for XP-EHH and XP-nSL: unphased
scans of the neutral replicates (`run-xp`, under <root>/xp) against rsb.py's
phased ones.

A reference point on a subset (`rehh`): rehh 3.2.3's scan_hh phased and
with phased = FALSE (its unphased rule: the individuals homozygous at the
core that stay homozygous, not pairs of individuals) on REHH_REPS neutral
and REHH_REPS replicates of the strongest sweep of each model, human rates,
100 haplotypes per population (prototype/evaluation/ursb_rehh.R). houki
runs there unbounded (--max-extend 0) as rehh, both with houki's gap rules.
Pearson and Spearman of raw Rsb, and the top-1% overlap, between every pair
of the four, over the loci all four write in the central 2 Mb.

    python -I prototype/evaluation/ursb.py run [--jobs 32]
    python -I prototype/evaluation/ursb.py run-xp [--jobs 32]
    python -I prototype/evaluation/ursb.py score
    python -I prototype/evaluation/ursb.py rehh [--jobs 32]
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import rsb as E30  # noqa: E402
from evaluation import scenarios as S  # noqa: E402
from evaluation import tables as T  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
E30_ROOT = ROOT / "bench/results/rsb"
E21 = E30.E21
SCORE, FPR = E30.SCORE, E30.FPR
# (label, statistic, root): phased Rsb from rsb.py's scans, unphased Rsb from
# this script's.
CASES = (("Rsb", "rsb", "e30"), ("Rsb unphased", "ursb", "e31"))
# The XP columns of research.md 3.22 for context: (label, statistic in
# metrics_x3.csv).
XP = (("XP-EHH", "xpehh"), ("XP-EHH unphased", "uxpehh"),
      ("XP-nSL", "xpnsl"), ("XP-nSL unphased", "uxpnsl"))
MODELS = E30.MODELS
REHH_REPS = 20
REHH_RATES, REHH_N = "human", 100


def run(binary: str, root: pathlib.Path, jobs: int, chunk: int = 100) -> None:
    from concurrent.futures import ProcessPoolExecutor

    from evaluation import run as R

    todo = [(n, a, b, p) for n, a, b, p in R.plan(E30.scenarios(), None, 500, chunk, root)]
    print(f"{len(todo)} chunks", flush=True)
    import time

    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(E30.run_chunk, binary, n, a, b, str(p), ("ursb",)) for n, a, b, p in todo]
        for i, f in enumerate(futs):
            f.result()
            if (i + 1) % 20 == 0 or i + 1 == len(futs):
                print(f"{i + 1}/{len(futs)} chunks, {time.time() - t0:.0f} s", flush=True)


def run_xp(binary: str, root: pathlib.Path, jobs: int, chunk: int = 100) -> None:
    """Unphased XP-EHH and XP-nSL on the neutral replicates, under root/xp."""
    from concurrent.futures import ProcessPoolExecutor

    from evaluation import run as R

    nulls = [sc for sc in E30.scenarios() if sc.is_neutral]
    todo = R.plan(nulls, None, 500, chunk, root / "xp")
    print(f"{len(todo)} chunks", flush=True)
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(E30.run_chunk, binary, n, a, b, str(p), ("uxpehh", "uxpnsl"))
                for n, a, b, p in todo]
        for i, f in enumerate(futs):
            f.result()
            if (i + 1) % 20 == 0 or i + 1 == len(futs):
                print(f"{i + 1}/{len(futs)} chunks", flush=True)


def neutral_z(d: dict) -> tuple[np.ndarray, np.ndarray]:
    return E30.Norm(d["score"], False).z(d["score"]), keyed(d)


def load(sc: S.Scenario, st: str, where: str, root: pathlib.Path) -> dict:
    return M.load(E30_ROOT if where == "e30" else root, sc.name, stats=(st,))[st]


def keyed(d: dict) -> np.ndarray:
    off = d["offsets"]
    rep = np.repeat(np.arange(len(off) - 1), np.diff(off))
    return rep.astype(np.int64) * 10**8 + d["pos"].astype(np.int64)


def agreement(za: np.ndarray, ka: np.ndarray, zb: np.ndarray, kb: np.ndarray) -> dict:
    """Over the loci both write: Pearson, Spearman, and the share of a's top
    1% (by z, the top tail) in b's top 1%."""
    from scipy.stats import spearmanr

    _, ia, ib = np.intersect1d(ka, kb, assume_unique=True, return_indices=True)
    x, y = za[ia], zb[ib]
    k = max(1, int(round(0.01 * len(x))))
    top_x = set(np.argsort(-x, kind="stable")[:k])
    top_y = set(np.argsort(-y, kind="stable")[:k])
    return {"pearson": float(np.corrcoef(x, y)[0, 1]), "spearman": float(spearmanr(x, y)[0]),
            "top1": len(top_x & top_y) / k, "common": len(x)}


def score_panel(args) -> tuple[list[dict], dict]:
    root, model, rates, n = args
    scs = [sc for sc in E30.scenarios() if (sc.demography, sc.rates, sc.n_hap) == (model, rates, n)]
    null = next(sc for sc in scs if sc.is_neutral)
    rows: list[dict] = []
    z = {}
    agree = {"model": model, "rates": rates, "n_hap": n}
    for label, st, where in CASES:
        nd = load(null, st, where, root)
        norm = E30.Norm(nd["score"], False)
        nz = norm.z(nd["score"])
        z[label] = (nz, keyed(nd))
        agree[f"loci {label}"] = len(nd["score"]) / (len(nd["offsets"]) - 1)
        ns = M.replicate_scores(st, nd, nz)[SCORE]
        thr = float(np.quantile(ns, 1 - FPR))
        base = {"model": model, "rates": rates, "n_hap": n, "stat": label, "st": st, "threshold": thr}
        rows.append({**base, "scenario": null.name, "s": "", "t": "",
                     "fpr": float(np.mean(ns > thr)), "power": float("nan"), "reps": len(ns)})
        for sc in scs:
            if sc.is_neutral:
                continue
            d = load(sc, st, where, root)
            rs = M.replicate_scores(st, d, norm.z(d["score"]))[SCORE]
            rows.append({**base, "scenario": sc.name, "s": sc.s, "t": sc.t_intro,
                         "fpr": float("nan"), "power": float(np.mean(rs > thr)), "reps": len(rs)})
    agree.update(agreement(*z["Rsb"], *z["Rsb unphased"]))
    # The yardstick: phased against unphased XP-EHH and XP-nSL.
    if (root / "xp").exists():
        for label, st in (("XP-EHH", "xpehh"), ("XP-nSL", "xpnsl")):
            ph = M.load(E30_ROOT, null.name, stats=(st,))[st]
            un = M.load(root / "xp", null.name, stats=("u" + st,))["u" + st]
            a = agreement(*neutral_z(ph), *neutral_z(un))
            agree.update({f"{k} {label}": v for k, v in a.items()})
    return rows, agree


def check_e30(rows: pd.DataFrame) -> str:
    """Phased Rsb against rsb.py's metrics_rsb.csv (mean/SD)."""
    ref = T.read(E30_ROOT / "metrics_rsb.csv", sep=",")
    ref = ref[(ref.stat == "Rsb") & (ref.norm == "mean/SD")]
    m = rows[rows.stat == "Rsb"].merge(ref, on="scenario", how="left", suffixes=("", "_e30"), validate="one_to_one")
    same = (m.threshold - m.threshold_e30).abs() <= 1e-9 * m.threshold_e30.abs().clip(lower=1)
    bad = m[~same | (m.power.notna() & (m.power != m.power_e30))]
    return f"check against rsb.py: {len(m)} rows, {len(bad)} differ" + "".join(
        f"\n  {x.scenario}: rsb.py {x.threshold_e30:.6g}/{x.power_e30} here {x.threshold:.6g}/{x.power}"
        for x in bad[:10].itertuples())


def e21_xp() -> pd.DataFrame:
    """The XP power of research.md 3.22 at the default setting, frac2@250kb,
    1% FPR."""
    sweeps = {sc.name: sc for sc in E30.scenarios() if not sc.is_neutral}
    labels = {st: label for label, st in XP}
    t = T.read(E21, sep=",")
    t = t[(t.score == SCORE) & (t.fpr == FPR) & t.scenario.isin(sweeps) & t.stat.isin(labels)]
    sc = t.scenario.map(sweeps)
    return pd.DataFrame({"model": [x.demography for x in sc], "n_hap": [x.n_hap for x in sc],
                         "stat": t.stat.map(labels), "s": [x.s for x in sc], "t": [x.t_intro for x in sc],
                         "power": t.power})


def score(root: pathlib.Path, jobs: int) -> None:
    from concurrent.futures import ProcessPoolExecutor

    panels = [(m, r, n) for m in MODELS for r in S.RATES for n in S.SIZES]
    rows: list[dict] = []
    agree: list[dict] = []
    with ProcessPoolExecutor(max_workers=min(jobs, len(panels))) as ex:
        for a, b in ex.map(score_panel, [(root, *p) for p in panels]):
            rows += a
            agree.append(b)
    power, agree = pd.DataFrame(rows), pd.DataFrame(agree)
    power.to_csv(root / "metrics_ursb.csv", index=False, na_rep="nan", lineterminator="\r\n")
    agree.to_csv(root / "agree_ursb.csv", index=False, na_rep="nan", lineterminator="\r\n")
    print(check_e30(power))
    print()
    report(pd.concat([power, e21_xp()]), agree)
    report_yardstick(agree)


def ranges(agree: pd.DataFrame):
    """f(model, n, column, format): the column's range over the rate sets."""
    g = agree.drop(columns="rates").groupby(["model", "n_hap"])
    lo, hi = g.min(), g.max()
    return lambda m, n, col, f: f"{lo.at[(m, n), col]:{f}}-{hi.at[(m, n), col]:{f}}"


def report(rows: pd.DataFrame, agree: pd.DataFrame) -> None:
    labels = [lb for lb, _, _ in CASES] + [lb for lb, _ in XP]
    fp = rows[rows.stat == "Rsb unphased"].fpr.dropna()
    rows = rows[rows.power.notna()]

    def mean(d, by):  # numpy's mean: pandas' own sums differently
        return d.groupby(by).power.agg(lambda v: np.mean(v.to_numpy()))

    col = ["xp weak" if m == "xp" and (s_, t) in S.X3_WEAK else m for m, s_, t in zip(rows.model, rows.s, rows.t)]
    power = mean(rows.assign(col=col), ["stat", "col", "n_hap"])
    print("Power at 1% FPR, mean over sweeps and rate sets, 100/1,000 haplotypes")
    print("| statistic | `xp` | `xp`, weak | `xpmig` | `xpold` |")
    print("|---|---|---|---|---|")
    for label in labels:
        cs = [f"{power[label, c, 100]:.2f}/{power[label, c, 1000]:.2f}" for c in ("xp", "xp weak", "xpmig", "xpold")]
        print(f"| {label} | " + " | ".join(cs) + " |")
    print(f"\nUnphased Rsb realised FPR {min(fp):.4f}-{max(fp):.4f}")
    print()
    print("Per sweep, 100/1,000 haplotypes, mean over rate sets")
    power = mean(rows, ["model", "s", "t", "stat", "n_hap"])
    print("| model | s | t | " + " | ".join(labels) + " |")
    print("|---|---|---|" + "---|" * len(labels))
    for m, s_, t in sorted(set(zip(rows.model, rows.s, rows.t))):
        cs = [f"{power[m, s_, t, label, 100]:.2f}/{power[m, s_, t, label, 1000]:.2f}" for label in labels]
        print(f"| {m} | {s_} | {t} | " + " | ".join(cs) + " |")
    print()
    print("Phased against unphased Rsb, neutral loci (range over rate sets)")
    print("| model | n | Pearson | Spearman | top 1% shared | loci phased | loci unphased |")
    print("|---|---|---|---|---|---|---|")
    rng = ranges(agree)
    for m in MODELS:
        for n in S.SIZES:
            print(f"| {m} | {n} | {rng(m, n, 'pearson', '.3f')} | {rng(m, n, 'spearman', '.3f')} | "
                  f"{rng(m, n, 'top1', '.2f')} | {rng(m, n, 'loci Rsb', '.0f')} | "
                  f"{rng(m, n, 'loci Rsb unphased', '.0f')} |")


# --- rehh subset -----------------------------------------------------------------


def rehh_one(args) -> dict:
    """One replicate: {rule: (pos, raw Rsb)} for houki phased and unphased,
    rehh phased and unphased, central loci with a finite Rsb."""
    import subprocess
    import tempfile

    from evaluation import run as R

    binary, name, rep = args
    sc = S.by_name(name)
    ts = S.simulate(sc, rep)
    a, b = S.sample_names(sc)
    vcf = R.vcf_bytes(ts, a + b)
    lo, hi = sc.flank, sc.flank + S.LENGTH
    out = {}
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "A.txt").write_text("\n".join(a) + "\n")
        (d / "B.txt").write_text("\n".join(b) + "\n")
        (d / "in.vcf").write_bytes(vcf)
        pops = ["--pop", str(d / "A.txt"), "--ref-pop", str(d / "B.txt"), "--max-extend", "0"]
        for rule, st in (("houki phased", "rsb"), ("houki unphased", "ursb")):
            r = R.one_stat(binary, st, vcf, pops, sc.n_hap)
            out[rule] = (r["pos"].astype(np.int64), r["score"].astype(np.float64))
        subprocess.run(["Rscript", str(pathlib.Path(__file__).with_name("ursb_rehh.R")),
                        str(d / "in.vcf"), str(2 * len(a)), str(d / "rehh.tsv")],
                       check=True, capture_output=True)
        t = np.genfromtxt(d / "rehh.tsv", names=True, delimiter="\t")
        for rule, col in (("rehh phased", "phased"), ("rehh unphased", "unphased")):
            ok = np.isfinite(t[col])
            out[rule] = (t["pos"][ok].astype(np.int64), t[col][ok])
    return {rule: (p[(p > lo) & (p <= hi)], x[(p > lo) & (p <= hi)]) for rule, (p, x) in out.items()}


RULES = ("houki phased", "houki unphased", "rehh phased", "rehh unphased")


def rehh(binary: str, root: pathlib.Path, jobs: int) -> None:
    from concurrent.futures import ProcessPoolExecutor

    from scipy.stats import spearmanr

    rows = []
    for model in MODELS:
        scs = [sc for sc in E30.scenarios()
               if (sc.demography, sc.rates, sc.n_hap) == (model, REHH_RATES, REHH_N)]
        null = next(sc for sc in scs if sc.is_neutral)
        sweep = max((sc for sc in scs if not sc.is_neutral), key=lambda sc: (sc.s, -sc.t_intro))
        for sc in (null, sweep):
            todo = [(binary, sc.name, r) for r in range(REHH_REPS)]
            with ProcessPoolExecutor(max_workers=jobs) as ex:
                reps = list(ex.map(rehh_one, todo))
            # Loci all four write, keyed by (replicate, pos).
            keyed = {rule: pd.Series(np.concatenate([r[rule][1] for r in reps]),
                                     index=np.concatenate([i * 10**8 + r[rule][0] for i, r in enumerate(reps)]))
                     for rule in RULES}
            x = pd.concat(keyed, axis=1, join="inner").sort_index()
            kk = max(1, int(round(0.01 * len(x))))
            top = {rule: set(np.argsort(-x[rule].to_numpy(), kind="stable")[:kk]) for rule in RULES}
            what = "neutral" if sc.is_neutral else f"s {sc.s} t {sc.t_intro}"
            for i, ra in enumerate(RULES):
                for rb in RULES[i + 1:]:
                    rows.append({"model": model, "replicates": what, "a": ra, "b": rb,
                                 "pearson": float(np.corrcoef(x[ra], x[rb])[0, 1]),
                                 "spearman": float(spearmanr(x[ra], x[rb])[0]),
                                 "top1": len(top[ra] & top[rb]) / kk, "common": len(x),
                                 **{f"loci {r}": len(keyed[r]) for r in RULES}})
            print(f"{model} {what}: {len(x)} common loci", flush=True)
    root.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(root / "rehh_ursb.csv", index=False, na_rep="nan", lineterminator="\r\n")
    print(f"\nRaw Rsb, {REHH_REPS} replicates each, {REHH_RATES} rates, {REHH_N} haplotypes; "
          "Pearson / Spearman / top 1% shared")
    print("| model | replicates | pair | Pearson | Spearman | top 1% |")
    print("|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['model']} | {r['replicates']} | {r['a']} ~ {r['b']} | {r['pearson']:.3f} | "
              f"{r['spearman']:.3f} | {r['top1']:.2f} |")


def report_yardstick(agree: pd.DataFrame) -> None:
    if "pearson XP-EHH" not in agree:
        return
    print()
    print("Phased against unphased, neutral loci: Pearson / top 1% shared (range over rate sets)")
    print("| model | n | XP-EHH | XP-nSL | Rsb |")
    print("|---|---|---|---|---|")
    rng = ranges(agree)
    for m in MODELS:
        for n in S.SIZES:
            cs = [f"{rng(m, n, f'pearson{sfx}', '.2f')} / {rng(m, n, f'top1{sfx}', '.2f')}"
                  for sfx in (" XP-EHH", " XP-nSL", "")]
            print(f"| {m} | {n} | " + " | ".join(cs) + " |")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("run", "run-xp", "score", "rehh"))
    ap.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/ursb")
    ap.add_argument("--bin", default=str(ROOT / "target/release/houki"))
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args(argv)
    if a.what == "run":
        run(a.bin, a.root, a.jobs)
    elif a.what == "run-xp":
        run_xp(a.bin, a.root, a.jobs)
    elif a.what == "rehh":
        rehh(a.bin, a.root, a.jobs)
    else:
        score(a.root, a.jobs)
    return 0


if __name__ == "__main__":
    sys.exit(main())
