"""Tables of research.md 3.48 from power_<set>.csv, win_<set>.csv and the
bootstrap arrays of allelefree.py, and the held-out confirmation.

    python -I prototype/evaluation/allelefree.py table [SET...]
    python -I prototype/evaluation/allelefree.py holdout

Writes tables_<set>.md: for every standardisation the mean power over the
sweep types (per rate class on the map sets), the per-type powers, the
false-positive rate in the lowest rate decile, the paired bootstrap against
houki's iHH12 with its best region score, and the fixed-window detection.
"""
from __future__ import annotations

import csv
import pathlib
import sys

import numpy as np

HERE = pathlib.Path("bench/results/power1226/allelefree")   # set by allelefree.py
OUT = None                                                   # where tables_<set>.md go (default HERE)
SCORES = ("hscan", "hscan05", "ibd25", "ibd100", "clock", "clockm", "clockf", "ihh12", "ihs", "nsl")
LABEL = {"hscan": "H-scan (uncut)", "hscan05": "H-scan, cutoff 0.05", "ibd25": "IBD rate 25 kb",
         "ibd100": "IBD rate 100 kb", "clock": "clock {8,12,20}", "clockm": "clock, k <= M/8", "clockf": "clock, full ladder",
         "ihh12": "**iHH12**", "ihs": "**iHS**", "nsl": "**nSL**"}
STANDS = ("gw", "dec", "cov")
SLABEL = {"gw": "genome-wide (houki norm)", "dec": "rate-decile matched",
          "cov": "density covariate, no map"}
TYPES = ("ongoing", "complete", "old", "soft 1%", "soft 5%")
REGION = ("frac2", "top10", "max", "mean")


def rows(path):
    with open(path) as fh:
        out = list(csv.DictReader(fh))
    for r in out:
        r["power"] = float(r["power"])
        r["n"] = int(r["n"])
    return out


def mean_power(rs, **kw):
    sel = [r for r in rs if all(r[k] == v for k, v in kw.items())]
    return float(np.mean([r["power"] for r in sel])) if sel else float("nan")


def boot(setname, score, stand, tag, region, rmap=None):
    p = HERE / f"boot_{setname}_{score}_{stand}_{tag}_{region}.npz"
    if not p.exists():
        return None
    z = np.load(p)
    per, names = z["per"], [str(x) for x in z["names"]]
    if rmap:
        keep = [i for i, n in enumerate(names) if n.endswith("-m" + rmap)]
        per = per[keep]
    return per.mean(0)


def fmt(x):
    return "–" if not np.isfinite(x) else f"{x:.3f}"


def main(setnames):
    for setname in setnames:
        rs = rows(HERE / f"power_{setname}.csv")
        maps = setname in ("maps", "big", "mid3", "bigr")
        classes = (("dlo", "dmid", "dhi") if setname in ("maps", "bigr")
                   else ("dmid",) if setname in ("big", "mid3") else ("u",))
        out = [f"# {setname}", ""]
        # --- mean power and the FPR in the lowest decile, per standardisation
        for stand in STANDS:
            out += [f"## {setname}, {SLABEL[stand]}, region +-250 kb", "",
                    "| score | " + " | ".join(f"mean {c}" for c in classes)
                    + " | region | FPR dlo | FPR dhi |", "|---" * (len(classes) + 4) + "|"]
            for score in SCORES:
                for region in REGION:
                    cells = [mean_power(rs, score=score, stand=stand, half="250", region=region,
                                        rmap=c, group=g)
                             for c in classes for g in ()]
                    means = []
                    for c in classes:
                        sel = [r for r in rs if r["score"] == score and r["stand"] == stand
                               and r["half"] == "250" and r["region"] == region
                               and r["rmap"] == c and r["group"] != "neutral"]
                        means.append(float(np.mean([r["power"] for r in sel])) if sel else np.nan)
                    fdlo = mean_power(rs, score=score, stand=stand, half="250", region=region,
                                      group="neutral", rmap="dlo") if maps else np.nan
                    fdhi = mean_power(rs, score=score, stand=stand, half="250", region=region,
                                      group="neutral", rmap="dhi") if setname == "maps" else np.nan
                    out.append("| " + LABEL[score] + " | " + " | ".join(fmt(m) for m in means)
                               + f" | {region} | {fmt(fdlo)} | {fmt(fdhi)} |")
            out.append("")
        # --- per sweep type, the best region score of each statistic
        for stand in STANDS:
            for c in classes:
                out += [f"## {setname}, {SLABEL[stand]}, sweeps at {c}, per type (+-250 kb)", "",
                        "| score | region | " + " | ".join(TYPES) + " | mean |",
                        "|---" * (len(TYPES) + 3) + "|"]
                for score in SCORES:
                    for region in ("frac2", "top10"):
                        per = []
                        for t in TYPES:
                            per.append(mean_power(rs, score=score, stand=stand, half="250",
                                                  region=region, rmap=c, group=t))
                        out.append(f"| {LABEL[score]} | {region} | "
                                   + " | ".join(fmt(x) for x in per)
                                   + f" | {fmt(float(np.nanmean(per)))} |")
                out.append("")
        # --- paired bootstrap against iHH12's best region score
        out += [f"## {setname}, paired bootstrap against iHH12's best region score", "",
                "Baseline per standardisation: iHH12 with the region score that gives it the",
                "highest mean power there. Difference in mean power over the sweep types,",
                "with the 95% interval of the paired bootstrap (1,000 resamples).", "",
                "| standardisation | class | baseline (iHH12) | score | region | power | diff | 95% interval |",
                "|---|---|---|---|---|---|---|---|"]
        for stand in STANDS:
            for c in classes:
                best, bestp = None, -1
                for region in REGION:
                    b = boot(setname, "ihh12", stand, "250", region, c if maps else None)
                    if b is None:
                        continue
                    if b.mean() > bestp:
                        best, bestp = region, b.mean()
                base = boot(setname, "ihh12", stand, "250", best, c if maps else None)
                for score in SCORES:
                    for region in REGION:
                        v = boot(setname, score, stand, "250", region, c if maps else None)
                        if v is None:
                            continue
                        d = v - base
                        out.append(f"| {stand} | {c} | {best} {bestp:.3f} | {LABEL[score]} | {region} "
                                   f"| {v.mean():.3f} | {d.mean():+.3f} "
                                   f"| {np.percentile(d, 2.5):+.3f} to {np.percentile(d, 97.5):+.3f} |")
        out.append("")
        # --- the secondary region
        out += [f"## {setname}, the secondary region (+-25 kb), mean power", "",
                "| score | region | " + " | ".join(classes) + " |", "|---" * (len(classes) + 2) + "|"]
        for score in SCORES:
            for region in ("frac2", "top10"):
                means = []
                for c in classes:
                    sel = [r for r in rs if r["score"] == score and r["stand"] == "gw"
                           and r["half"] == "25" and r["region"] == region
                           and r["rmap"] == c and r["group"] != "neutral"]
                    means.append(float(np.mean([r["power"] for r in sel])) if sel else np.nan)
                out.append(f"| {LABEL[score]} | {region} | " + " | ".join(fmt(m) for m in means) + " |")
        out.append("")
        # --- windows
        wp = HERE / f"win_{setname}.csv"
        if wp.exists():
            wr = rows(wp)
            for stand in STANDS:
                out += [f"## {setname}, fixed 100 kb windows, {SLABEL[stand]}", "",
                        "| score | window score | level | " + " | ".join(classes) + " | FPR windows |",
                        "|---" * (len(classes) + 4) + "|"]
                for score in SCORES:
                    for ws in ("frac_extreme", "wmax", "wtop10", "wmean"):
                        for lvl in ("1%", "0.1%"):
                            means, fpr = [], np.nan
                            for c in classes:
                                sel = [r for r in wr if r["score"] == score and r["stand"] == stand
                                       and r["wscore"] == ws and r["level"] == lvl
                                       and r["rmap"] == c and "neutral" not in r["scenario"]]
                                means.append(float(np.mean([r["power"] for r in sel])) if sel else np.nan)
                                if sel:
                                    fpr = float(sel[0]["fpr"])
                            out.append(f"| {LABEL[score]} | {ws} | {lvl} | "
                                       + " | ".join(fmt(m) for m in means) + f" | {fpr:.4f} |")
                out.append("")
        p = (OUT or HERE) / f"tables_{setname}.md"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("\n".join(out) + "\n")
        print(p)




# --- the held-out confirmation (research.md 3.48, Table 10) ------------------------
# Sweep replicates 70,150 upwards (the first table used 70,000-70,150) and neutral
# replicates 70,400 upwards for the genome reference and 70,300 upwards for the
# lowest decile: the replicates simulated after the first 1,000-haplotype result.

from evaluation import allelefree as af  # noqa: E402

SW_FROM = 70_150
NULL_FROM = 70_400
DLO_FROM = 70_300
HO_SCORES = ("ihh12", "clock", "clockm", "clockf", "ibd25", "ibd100", "hscan", "hscan05", "ihs", "nsl")
HO_REG = ("frac2", "top10", "max", "mean")


def holdout(part="heldout", setname="big", boot=1000):
    """part: "heldout" (the replicates simulated after the first 1,000-haplotype
    result), "discovery" (the ones before it: the first table) or "all"."""
    gn = af.neutral(1000, "d").name
    dlo = af.neutral(1000, "dlo").name
    rng = np.random.default_rng(31415)
    idx = {}
    res = {}
    for score in HO_SCORES:
        p = HERE / f"scores_{setname}_{score}.npz"
        if not p.exists():
            continue
        d = af.read(p)
        fam = sorted(n for n in d if "neutral" not in n)
        lim = {n: (NULL_FROM if n == gn else DLO_FROM if n == dlo else SW_FROM) for n in d}
        keep = {n: (d[n]["reps"] >= lim[n] if part == "heldout" else
                    d[n]["reps"] < lim[n] if part == "discovery" else d[n]["reps"] >= 0) for n in d}
        if not idx:
            for n in d:
                k = int(keep[n].sum())
                idx[n] = rng.integers(0, k, size=(boot, k))
        for st in ("gw", "dec"):
            for reg in HO_REG:
                key = f"{st}.250.{reg}"
                nv = d[gn][key][keep[gn]]
                thr = float(np.quantile(nv, 0.99))
                thr_b = np.quantile(nv[idx[gn]], 0.99, axis=1)
                per, pw = [], []
                for n in fam:
                    sv = d[n][key][keep[n]]
                    pw.append(float(np.mean(sv > thr)))
                    per.append((sv[idx[n]] > thr_b[:, None]).mean(1))
                f = d[dlo][key][keep[dlo]]
                res[(score, st, reg)] = (float(np.mean(pw)), np.mean(per, 0),
                                         float(np.mean(f > thr)), len(nv),
                                         int(keep[fam[0]].sum()), dict(zip([af.group(n) for n in fam], pw)))
    print(f"{part}: sweeps from {SW_FROM}, genome null from {NULL_FROM}, "
          f"lowest decile from {DLO_FROM}")
    for st in ("gw", "dec"):
        base_key = max([k for k in res if k[0] == "ihh12" and k[1] == st], key=lambda k: res[k][0])
        base = res[base_key][1]
        print(f"\n== {st}: baseline iHH12 {base_key[2]} {res[base_key][0]:.3f} "
              f"(neutral {res[base_key][3]}, {res[base_key][4]} per sweep)")
        for score in HO_SCORES:
            for reg in HO_REG:
                if (score, st, reg) not in res:
                    continue
                pw, bv, fpr, _, _, per_type = res[(score, st, reg)]
                diff = bv - base
                print(f"{score:8s} {reg:6s} {pw:.3f}  {diff.mean():+.3f} "
                      f"[{np.percentile(diff, 2.5):+.3f},{np.percentile(diff, 97.5):+.3f}]  "
                      f"FPRdlo {fpr:.3f}  by type "
                      + " ".join(f"{k} {v:.3f}" for k, v in sorted(per_type.items())))


