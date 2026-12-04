"""E31: unphased Rsb against phased Rsb, research.md 3.31.

E30's scenarios (E21's SLiM two-population models `xp`, `xpmig`, `xpold`
with 1 Mb flanks, both rate sets, 100 and 1,000 haplotypes per population;
1,000 neutral and 500 sweep replicates) are scanned for unphased Rsb
(`--rsb --unphased`: individuals by genotype, nEHHS over the pairs within the
core's genotypes). The forward runs are the cached ones; phased Rsb is E30's
scan (bench/results/rsb/raw), and `score` checks that it gives E30's
thresholds and power (bench/results/rsb/metrics_rsb.csv).

Normalised and scored as E30 (one bin over the model's neutral loci, mean
and SD; E21's region score frac2@250kb, the top tail). Per panel:

    power    at 1% FPR per sweep, phased and unphased Rsb, beside E21's
             phased and unphased XP-EHH and XP-nSL (metrics_x3.csv)
    agree    on the neutral replicates, over the loci both write: Pearson
             and Spearman of the two z, and the share of phased Rsb's top 1%
             loci that are in unphased Rsb's top 1%
    loci     written per replicate, phased and unphased

and, as a yardstick for `agree`, the same for XP-EHH and XP-nSL: unphased
scans of the neutral replicates (`run-xp`, under <root>/xp) against E30's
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
import csv
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import rsb as E30  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
E30_ROOT = ROOT / "bench/results/rsb"
E21 = E30.E21
SCORE, FPR = E30.SCORE, E30.FPR
# (label, statistic, root): Rsb from E30's scans, unphased Rsb from E31's.
CASES = (("Rsb", "rsb", "e30"), ("Rsb unphased", "ursb", "e31"))
# E21's XP columns for context: (label, statistic in metrics_x3.csv).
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


def check_e30(rows: list[dict]) -> str:
    """Phased Rsb against E30's metrics_rsb.csv (mean/SD)."""
    ref = {}
    with (E30_ROOT / "metrics_rsb.csv").open() as fh:
        for r in csv.DictReader(fh):
            if r["stat"] == "Rsb" and r["norm"] == "mean/SD":
                ref[r["scenario"]] = (float(r["threshold"]), float(r["power"]))
    n, bad = 0, []
    for x in rows:
        if x["stat"] != "Rsb":
            continue
        thr, power = ref[x["scenario"]]
        n += 1
        if abs(thr - x["threshold"]) > 1e-9 * max(1.0, abs(thr)) or (
                not np.isnan(x["power"]) and x["power"] != power):
            bad.append(f"{x['scenario']}: E30 {thr:.6g}/{power} here {x['threshold']:.6g}/{x['power']}")
    return f"E30 check: {n} rows, {len(bad)} differ" + "".join(f"\n  {b}" for b in bad[:10])


def e21_xp() -> list[dict]:
    """E21's XP rows at the default setting, frac2@250kb, 1% FPR."""
    names = {sc.name: sc for sc in E30.scenarios()}
    out = []
    with E21.open() as fh:
        for r in csv.DictReader(fh):
            if r["score"] != SCORE or float(r["fpr"]) != FPR or r["scenario"] not in names:
                continue
            for label, st in XP:
                if r["stat"] == st:
                    sc = names[r["scenario"]]
                    out.append({"model": sc.demography, "rates": sc.rates, "n_hap": sc.n_hap,
                                "stat": label, "s": sc.s if not sc.is_neutral else "",
                                "t": sc.t_intro if not sc.is_neutral else "",
                                "power": float(r["power"]) if not sc.is_neutral else float("nan")})
    return out


def score(root: pathlib.Path, jobs: int) -> None:
    from concurrent.futures import ProcessPoolExecutor

    panels = [(m, r, n) for m in MODELS for r in S.RATES for n in S.SIZES]
    rows: list[dict] = []
    agree: list[dict] = []
    with ProcessPoolExecutor(max_workers=min(jobs, len(panels))) as ex:
        for a, b in ex.map(score_panel, [(root, *p) for p in panels]):
            rows += a
            agree.append(b)
    for name, data in (("metrics_ursb.csv", rows), ("agree_ursb.csv", agree)):
        with (root / name).open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    print(check_e30(rows))
    print()
    report(rows + e21_xp(), agree)
    report_yardstick(agree)


def report(rows: list[dict], agree: list[dict]) -> None:
    labels = [lb for lb, _, _ in CASES] + [lb for lb, _ in XP]

    def mean(sel):
        return float(np.mean([x["power"] for x in sel])) if sel else float("nan")

    def cell(label, model, weak, n):
        sel = [x for x in rows if x["stat"] == label and x["model"] == model
               and x["n_hap"] == n and not np.isnan(x["power"])]
        if model == "xp":
            sel = [x for x in sel if ((x["s"], x["t"]) in S.X3_WEAK) == weak]
        return mean(sel)

    cols = [("xp", False), ("xp", True), ("xpmig", False), ("xpold", False)]
    print("Power at 1% FPR, mean over sweeps and rate sets, 100/1,000 haplotypes")
    print("| statistic | `xp` | `xp`, weak | `xpmig` | `xpold` |")
    print("|---|---|---|---|---|")
    for label in labels:
        cs = [f"{cell(label, m, w, 100):.2f}/{cell(label, m, w, 1000):.2f}" for m, w in cols]
        print(f"| {label} | " + " | ".join(cs) + " |")
    fp = [x["fpr"] for x in rows if x["stat"] == "Rsb unphased" and not np.isnan(x.get("fpr", np.nan))]
    print(f"\nUnphased Rsb realised FPR {min(fp):.4f}-{max(fp):.4f}")
    print()
    print("Per sweep, 100/1,000 haplotypes, mean over rate sets")
    sweeps = sorted({(x["model"], x["s"], x["t"]) for x in rows if not np.isnan(x["power"])})
    print("| model | s | t | " + " | ".join(labels) + " |")
    print("|---|---|---|" + "---|" * len(labels))
    for m, s_, t in sweeps:
        cs = []
        for label in labels:
            v = [mean([x for x in rows if (x["model"], x["s"], x["t"], x["stat"], x["n_hap"])
                       == (m, s_, t, label, n)]) for n in S.SIZES]
            cs.append(f"{v[0]:.2f}/{v[1]:.2f}")
        print(f"| {m} | {s_} | {t} | " + " | ".join(cs) + " |")
    print()
    print("Phased against unphased Rsb, neutral loci (range over rate sets)")
    print("| model | n | Pearson | Spearman | top 1% shared | loci phased | loci unphased |")
    print("|---|---|---|---|---|---|---|")

    def rng(v, f):
        return f"{f.format(min(v))}-{f.format(max(v))}"

    for m in MODELS:
        for n in S.SIZES:
            v = [x for x in agree if (x["model"], x["n_hap"]) == (m, n)]
            print(f"| {m} | {n} | {rng([x['pearson'] for x in v], '{:.3f}')} | "
                  f"{rng([x['spearman'] for x in v], '{:.3f}')} | {rng([x['top1'] for x in v], '{:.2f}')} | "
                  f"{rng([x['loci Rsb'] for x in v], '{:.0f}')} | "
                  f"{rng([x['loci Rsb unphased'] for x in v], '{:.0f}')} |")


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
            keyed = {}
            for rule in RULES:
                k = np.concatenate([i * 10**8 + r[rule][0] for i, r in enumerate(reps)])
                x = np.concatenate([r[rule][1] for r in reps])
                keyed[rule] = dict(zip(k.tolist(), x.tolist()))
            common = sorted(set.intersection(*(set(v) for v in keyed.values())))
            x = {rule: np.array([keyed[rule][k] for k in common]) for rule in RULES}
            kk = max(1, int(round(0.01 * len(common))))
            top = {rule: set(np.argsort(-x[rule], kind="stable")[:kk]) for rule in RULES}
            what = "neutral" if sc.is_neutral else f"s {sc.s} t {sc.t_intro}"
            for i, ra in enumerate(RULES):
                for rb in RULES[i + 1:]:
                    rows.append({"model": model, "replicates": what, "a": ra, "b": rb,
                                 "pearson": float(np.corrcoef(x[ra], x[rb])[0, 1]),
                                 "spearman": float(spearmanr(x[ra], x[rb])[0]),
                                 "top1": len(top[ra] & top[rb]) / kk, "common": len(common),
                                 **{f"loci {r}": len(keyed[r]) for r in RULES}})
            print(f"{model} {what}: {len(common)} common loci", flush=True)
    root.mkdir(parents=True, exist_ok=True)
    with (root / "rehh_ursb.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nRaw Rsb, {REHH_REPS} replicates each, {REHH_RATES} rates, {REHH_N} haplotypes; "
          "Pearson / Spearman / top 1% shared")
    print("| model | replicates | pair | Pearson | Spearman | top 1% |")
    print("|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['model']} | {r['replicates']} | {r['a']} ~ {r['b']} | {r['pearson']:.3f} | "
              f"{r['spearman']:.3f} | {r['top1']:.2f} |")


def report_yardstick(agree: list[dict]) -> None:
    if "pearson XP-EHH" not in agree[0]:
        return
    print()
    print("Phased against unphased, neutral loci: Pearson / top 1% shared (range over rate sets)")
    print("| model | n | XP-EHH | XP-nSL | Rsb |")
    print("|---|---|---|---|---|")
    for m in MODELS:
        for n in S.SIZES:
            v = [x for x in agree if (x["model"], x["n_hap"]) == (m, n)]
            cs = []
            for sfx in (" XP-EHH", " XP-nSL", ""):
                p = [x[f"pearson{sfx}"] for x in v]
                t = [x[f"top1{sfx}"] for x in v]
                cs.append(f"{min(p):.2f}-{max(p):.2f} / {min(t):.2f}-{max(t):.2f}")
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
