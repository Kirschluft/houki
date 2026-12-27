"""The simulated null's cutoff for a window's mean normalised score
(research.md 3.50), beside its cutoffs for the share of extreme loci and for
the largest score.

`scripts/simnull.py` pools a measure over the ranked windows of every
simulated region and takes one quantile. This reads the regions Section 3.40
stored and measures that rule with the script's own `window_values`, `cutoff`
and `write_windows`, so what is evaluated is what the script does.

    python3 -I prototype/evaluation/winmean_null.py COMMAND [HOUKI]

Three commands make what is not stored, each with `--threads` (default 8):

    renorm HOUKI      iHH12 of every stored null and panel normalised again
                      with --density-norm --win-rank mean, as `--recommended`
                      does, and the panels ranked again by the mean
    unphased HOUKI    one unphased case end to end: the chicken panel scanned
                      with --unphased --recommended, then scripts/simnull.py
    twopop HOUKI      one two-population case end to end: the YRI panel
                      against CEU scanned with --xpehh --xpnsl --rsb, then
                      scripts/simnull.py

The others write one table each, NAME.md, and its numbers, NAME.csv:

    cutoffs [--rate R]  the cutoffs of every stored null (Tables 175 and 176)
    regions             the 1% cutoff from 5, 10, 20 and 50 regions (Table 177)
    heldout             the rate held-out regions realise (Table 178)
    sparsest            where a null's own exceedances lie (Table 179)
    panels              the panels' windows against each null (Table 180)
    unphased-table      the unphased case (Table 181)
    twopop-table        the two-population case, both tails (Table 182)
    thin                the panel beside its thinned and its unthinned null
                        (Table 183)
    rule                the two parts of the decision rule, with the median
                        relative error per statistic (in the findings)
    check               what the tables rest on: the stored cutoffs again, the
                        cases left out as copies, and this houki's window
                        files against the stored ones

A statistic of two populations is read in both of its tails, the bottom one
as a condition of its own (`xpehh_bottom`, `rsb_bottom`).

Everything is read from bench/results/simnull_script/s2 and written to
bench/results/winmean_null.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import simnull_eval as E  # noqa: E402
from evaluation import winrank as W  # noqa: E402

S = E.script()
STORED = E.REPO / "bench/results/simnull_script/s2"
OUT = E.REPO / "bench/results/winmean_null"

MEASURES = ("extreme_share", "max_score", "mean_score")
DIGITS = {"extreme_share": 3, "max_score": 2, "mean_score": 3}
RATES = (0.01, 0.001)
QBINS = 10
# A statistic as one normalisation leaves it: its label and its name in the
# script. iHH12 comes twice, plain and as `--recommended` normalises it.
# A `_bottom` condition is the same window files read in their bottom tail,
# which only the two-population statistics have.
CONDITIONS = {"ihs": ("iHS", "ihs"), "nsl": ("nSL", "nsl"), "ihh12": ("iHH12", "ihh12"),
              "ihh12_density": ("iHH12, density", "ihh12"),
              "xpehh": ("XP-EHH", "xpehh"), "xpehh_bottom": ("XP-EHH, bottom", "xpehh"),
              "xpnsl": ("XP-nSL", "xpnsl"), "xpnsl_bottom": ("XP-nSL, bottom", "xpnsl"),
              "rsb": ("Rsb", "rsb"), "rsb_bottom": ("Rsb, bottom", "rsb")}

# The stored nulls that still hold their regions. Whether one was thinned and
# how many regions it has are read from its params.json.
NULLS = {
    "v2_chicken_null_r21": "chicken, 2.1 × 10⁻⁸",
    "v2_chicken_null_r34": "chicken, 3.4 × 10⁻⁸",
    "v2_chicken_null_r100": "chicken, 1.0 × 10⁻⁷",
    "v3_human_yri_bp": "YRI, base pairs",
    "v3_human_yri_map": "YRI, map",
    "v3_human_yri_min100_bp": "YRI, base pairs, 100 loci",
    "v3_human_yri_min100_map": "YRI, map, 100 loci",
    "v3_human_yri_floor_map": "YRI, map, floor 0.05",
    "v3_human_yri_flat": "YRI, uniform rate",
    "v3_human_ceu_bp": "CEU, base pairs",
    "v3_human_ceu_map": "CEU, map",
    "v2_reps_chicken_k5": "chicken, nested",
    "v2_reps_chicken_k10": "chicken, nested",
    "v2_reps_chicken_k20": "chicken, nested",
    "v2_reps_chicken_k50": "chicken, nested",
    "v2_phase_chicken_truth": "chicken, true phase",
    "v2_phase_chicken_errors": "chicken, errors",
    "v2_phase_chicken_beagle": "chicken, Beagle",
    "v3_phase_chicken_beagle": "chicken, Beagle again",
    "v4_time_default_t1": "chicken, iHS alone",
    "v4_time_200mb_t1": "chicken, iHS alone",
    "v4_time_genome_t40": "chicken, iHS alone",
    "phase_human_truth": "YRI, map, true phase",
    "phase_human_beagle": "YRI, map, Beagle",
    "human_xp_profile": "YRI against CEU",
}
# Stored nulls whose cutoffs are those of another to the last digit (`check`
# compares them): the same regions, scanned the same way.
SAME = {"v2_human_yri": "v3_human_yri_map", "v2_human_ceu": "v3_human_ceu_map",
        "v2_human_yri_floor": "v3_human_yri_floor_map",
        "v2_human_yri_min100": "v3_human_yri_min100_map",
        "v2_human_yri_flat": "v3_human_yri_flat",
        "human_xp_stdpopsim": "human_xp_profile",
        "phase_human_errors": "phase_human_truth",
        "v4_time_default_t40": "v4_time_default_t1"}
NESTED = ("v2_reps_chicken_k5", "v2_reps_chicken_k10", "v2_reps_chicken_k20",
          "v2_reps_chicken_k50")
# Nulls whose plain iHH12 is normalised again too, to hold this houki's window
# files against the stored ones.
PLAIN_AGAIN = ("v2_reps_chicken_k10", "v3_human_yri_bp")
# The held-out table: the regions a cutoff is taken from, the random splits
# and their seed.
TRAIN, SPLITS, SEED = 10, 40, 350


# --- reading ------------------------------------------------------------------


def params(case: str) -> dict:
    return json.loads((STORED / case / "params.json").read_text())["settings"]


def renormed(case: str, condition: str) -> pathlib.Path:
    """Where `renorm` puts one null or panel, per normalisation."""
    return OUT / "renorm" / case / condition


def tail_of(condition: str) -> str:
    """Which tail of a window a condition reads."""
    return "bottom" if condition.endswith("_bottom") else "top"


def read_regions(files: list, stat: str, tail: str = "top") -> list[dict]:
    """The measures of one tail and the locus count of every ranked window,
    per region, as the script reads them. The bottom tail's three measures are
    carried under the names of the top tail's, so that a table reads one tail
    like the other and its rows say which it is."""
    names = {m: S.BOTTOM[m] if tail == "bottom" else m for m in MEASURES}
    out = []
    for f in files:
        w = S.window_values(f, stat)
        out.append({"n": w["n_snps"], **{m: w[names[m]] for m in MEASURES}})
    return out


def regions(case: str, condition: str) -> list[dict]:
    stat = CONDITIONS[condition][1]
    d = renormed(case, condition) if condition == "ihh12_density" else STORED / case / "sim"
    files = sorted(d.glob(f"r*.{stat}.out*.windows"))
    want = params(case)["replicates"]
    if len(files) != want:
        raise SystemExit(f"{d}: {len(files)} window files of {stat}, but {case} has {want} "
                         "regions")
    return read_regions(files, stat, tail_of(condition))


def conditions(case: str) -> list[str]:
    """The conditions a stored null can be read in."""
    has = {st for st in ("ihs", "nsl", "ihh12", "xpehh", "rsb")
           if any((STORED / case / "sim").glob(f"r0000.{st}.out*.windows"))}
    return [c for c, (_, st) in CONDITIONS.items() if st in has]


def pairs() -> list[tuple[str, str]]:
    """Each null and the panel it is read against, as Section 3.40 paired
    them, and the chicken panel against the unthinned null at its rate."""
    cases = E.cases()
    return [(c, cases[c]["real"]) for c in NULLS if cases[c].get("real")] + [
        ("v2_reps_chicken_k50", "chicken_r21")]


def null_label(case: str) -> str:
    p = params(case)
    return f"{NULLS[case]} ({p['replicates']}{', thinned' if p['thin'] else ''})"


# --- the measurements -----------------------------------------------------------


def pooled(parts: list, measure: str) -> np.ndarray:
    return np.concatenate([p[measure] for p in parts])


def tenth_bounds(n) -> np.ndarray:
    """The upper bounds of houki's ten groups of locus count."""
    counts = np.sort(np.asarray(n, dtype=float))
    return np.array([W.houki_quantile(counts, (b + 1) / QBINS) for b in range(QBINS)])


def tenth_of(n, bounds) -> np.ndarray:
    """The group of each window: the first whose bound it does not exceed."""
    return np.minimum(np.searchsorted(bounds, np.asarray(n, dtype=float), "left"), QBINS - 1)


def splits(k: int, train: int, times: int) -> list[tuple]:
    """Random splits of k regions into those a cutoff is taken from and the
    others, the same for every statistic and measure."""
    rng = np.random.default_rng(SEED)
    return [(np.sort(p[:train]), np.sort(p[train:]))
            for p in (rng.permutation(k) for _ in range(times))]


def realised(train: list, test: list, measure: str, rate: float, grouped: bool = False) -> dict:
    """The share of the test windows beyond the training windows' cutoff:
    overall, and in the sparsest and the densest tenth of the test windows by
    locus count. `grouped` takes a cutoff inside each of the training windows'
    ten groups of locus count and holds a test window against its group's."""
    n, v = pooled(test, "n"), pooled(test, measure)
    if grouped:
        n_train, v_train = pooled(train, "n"), pooled(train, measure)
        bounds = tenth_bounds(n_train)
        g = tenth_of(n_train, bounds)
        # An empty group, which ties of the locus count can leave, holds no
        # cutoff, and no window is beyond it.
        cuts = np.array([S.cutoff([v_train[g == b]], rate)[0] if (g == b).any() else np.inf
                         for b in range(QBINS)])
        beyond = v > cuts[tenth_of(n, bounds)]
    else:
        beyond = v > S.cutoff([p[measure] for p in train], rate)[0]
    g = tenth_of(n, tenth_bounds(n))
    return {"overall": float(beyond.mean()), "sparsest": float(beyond[g == 0].mean()),
            "densest": float(beyond[g == QBINS - 1].mean())}


def sparsest(parts: list, measure: str, rate: float) -> dict:
    """Of a null's own windows beyond its cutoff, those in its sparsest tenth
    by locus count, as the script counts them, and Spearman's correlation of
    the count and the measure."""
    from scipy.stats import spearmanr

    n, v = pooled(parts, "n"), pooled(parts, measure)
    c = S.beyond_cutoff([p["n"] for p in parts], [p[measure] for p in parts], rate)
    rho = float("nan") if v.min() == v.max() else float(spearmanr(n, v).statistic)
    return {"in_sparsest": c["sparsest"], "beyond": c["beyond"],
            "tenth": int(S.sparsest_tenth(n).sum()), "windows": len(n), "rho": rho}


def against_null(parts: list, scan: pathlib.Path, stat: str, out: pathlib.Path) -> dict:
    """A panel, its windows ranked by the mean, against a null: the share of
    its ranked windows beyond each 1% cutoff, and the windows houki ranks 1
    and those the script gives a p of 0.01 or less for their mean."""
    out.parent.mkdir(parents=True, exist_ok=True)
    S.write_windows(out, {"stats": [stat], "scan_output": str(scan)},
                    {stat: {"window": parts}}, print)
    files = [w for _, w in S.scan_files(str(scan), stat)]
    real = [S.window_values(f, stat) for f in files]
    row = {"windows": sum(r["n"] for r in real)}
    for m in MEASURES:
        cut = S.cutoff([p[m] for p in parts], 0.01)[0]
        row[m] = float((np.concatenate([r[m] for r in real]) > cut).mean())
    column = "perc_top" if stat in S.TWO_POP else "perc"
    first = np.array([int(w[r["index"][column]]) == 1 for r in real for w in r["rows"]])
    _, rows = S.table(out)
    small = np.array([float(r[7]) <= 0.01 for r in rows if r[5] == "mean_score"])
    assert len(small) == len(first) == row["windows"], (len(small), len(first))
    return row | {"rank1": int(first.sum()), "small_p": int(small.sum()),
                  "rank1_small_p": int((first & small).sum())}


def relative(q: float, se: float) -> float:
    """A cutoff's error as a share of the cutoff."""
    return se / abs(q) if q else float("nan")


def part_a(rows: list[dict]) -> list[dict]:
    """The rule's first part, per condition: the mean's held-out rate at a
    nominal 1% lies within 0.5 to 2.0%."""
    return [{"condition": r["condition"], "overall": r["overall"],
             "holds": 0.005 <= r["overall"] <= 0.02}
            for r in rows if r["rule"] == "mean_score" and r["rate"] == 0.01]


def part_b_row(parts: list) -> dict | None:
    """The rule's second part for one null: the jackknife error of the 1%
    cutoff relative to the cutoff at ten regions, the first ten of a longer
    run. None for a run of fewer."""
    if len(parts) < TRAIN:
        return None
    row = {}
    for name, m in (("share", "extreme_share"), ("largest", "max_score"), ("mean", "mean_score")):
        q, se, _ = S.cutoff([p[m] for p in parts[:TRAIN]], 0.01)
        row[f"{name}_cutoff"], row[f"{name}_se"] = q, se
        row[f"{name}_relative"] = relative(q, se)
    return row | {"holds": bool(row["mean_relative"] <= row["share_relative"])}


# --- the tables -------------------------------------------------------------------


def write(name: str, head: list, body: list, rows: list[dict],
          out: pathlib.Path | None = None) -> None:
    """NAME.md (the table) and NAME.csv (its numbers) in `out`, by default
    this module's own directory."""
    out = out or OUT
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{name}.md").write_text(W.fmt(head, body) + "\n")
    W.write_csv(out / f"{name}.csv", rows)
    print((out / f"{name}.md").read_text())


def number(q: float, se: float, measure: str) -> str:
    d = DIGITS[measure]
    return f"{q:.{d}f} ± {se:.{d}f}"


def cutoffs(rate: float) -> None:
    body, rows = [], []
    for case in NULLS:
        for i, cond in enumerate(conditions(case)):
            parts = regions(case, cond)
            cells, row = [], {"null": case, "thinned": params(case)["thin"],
                              "regions": len(parts), "condition": cond, "rate": rate}
            for m in MEASURES:
                q, se, n = S.cutoff([p[m] for p in parts], rate)
                cells.append(number(q, se, m))
                row |= {"windows": n, m: q, f"{m}_se": se}
            rows.append(row)
            body.append(["" if i else null_label(case), CONDITIONS[cond][0], f"{row['windows']:,}",
                         *cells])
    write(f"cutoffs_{rate:g}", ["null (regions)", "statistic", "windows", "share", "largest",
                                "mean"], body, rows)


def nested() -> None:
    body, rows = [], []
    for cond in conditions(NESTED[0]):
        for i, case in enumerate(NESTED):
            parts = regions(case, cond)
            row, cells = {"condition": cond, "regions": len(parts)}, []
            for m in MEASURES:
                q, se, n = S.cutoff([p[m] for p in parts], 0.01)
                cells.append(number(q, se, m))
                row |= {"windows": n, m: q, f"{m}_se": se, f"{m}_relative": relative(q, se)}
            rows.append(row)
            body.append(["" if i else CONDITIONS[cond][0], str(len(parts)), *cells])
    write("regions", ["statistic", "regions", "share", "largest", "mean"], body, rows)


PLACES = ("overall", "sparsest", "densest")
RULES = (("extreme_share", "share"), ("max_score", "largest"), ("mean_score", "mean"),
         ("mean_grouped", "mean, per group"))


def heldout_rows() -> tuple[list[dict], list[dict]]:
    """Every split's realised rates, and their mean and range."""
    single, summary = [], []
    case = NESTED[-1]
    for cond in conditions(case):
        parts = regions(case, cond)
        for rate in RATES:
            for rule, _ in RULES:
                got = []
                for i, (a, b) in enumerate(splits(len(parts), TRAIN, SPLITS)):
                    r = realised([parts[j] for j in a], [parts[j] for j in b],
                                 "mean_score" if rule == "mean_grouped" else rule, rate,
                                 grouped=rule == "mean_grouped")
                    got.append(r)
                    single.append({"condition": cond, "rate": rate, "rule": rule, "split": i, **r})
                row = {"condition": cond, "rate": rate, "rule": rule, "splits": len(got)}
                for p in PLACES:
                    v = [r[p] for r in got]
                    row |= {p: float(np.mean(v)), f"{p}_min": min(v), f"{p}_max": max(v)}
                summary.append(row)
    return single, summary


def heldout() -> None:
    single, summary = heldout_rows()
    W.write_csv(OUT / "heldout_splits.csv", single)
    body, last = [], None
    for r in summary:
        first = (r["condition"], r["rate"])
        body.append([CONDITIONS[r["condition"]][0] if last is None or last[0] != first[0] else "",
                     f"{r['rate']:.1%}" if last != first else "", dict(RULES)[r["rule"]],
                     *(f"{100 * r[p]:.2f} ({100 * r[p + '_min']:.2f}–{100 * r[p + '_max']:.2f})"
                       for p in PLACES)])
        last = first
    write("heldout", ["statistic", "nominal", "cutoff of", "overall, %", "sparsest tenth, %",
                      "densest tenth, %"], body, summary)


def sparsest_table() -> None:
    body, rows = [], []
    for case in NULLS:
        for i, cond in enumerate(conditions(case)):
            parts = regions(case, cond)
            row = {"null": case, "thinned": params(case)["thin"], "regions": len(parts),
                   "condition": cond}
            cells = []
            for m in MEASURES:
                r = sparsest(parts, m, 0.01)
                row |= {"windows": r["windows"], "tenth": r["tenth"],
                        f"{m}_in_sparsest": r["in_sparsest"], f"{m}_beyond": r["beyond"],
                        f"{m}_rho": r["rho"]}
                cells += [f"{r['in_sparsest']} of {r['beyond']}",
                          "–" if np.isnan(r["rho"]) else f"{r['rho']:.2f}".replace("-", "−")]
            rows.append(row)
            body.append(["" if i else null_label(case), CONDITIONS[cond][0], *cells])
    write("sparsest", ["null (regions)", "statistic", "share", "ρ", "largest", "ρ", "mean", "ρ"],
          body, rows)


def panels() -> None:
    body, rows = [], []
    for case, panel in pairs():
        for i, cond in enumerate(conditions(case)):
            stat = CONDITIONS[cond][1]
            scan = renormed(f"panel_{panel}", "density" if cond == "ihh12_density" else "mean")
            r = against_null(regions(case, cond), scan, stat,
                             OUT / "panels" / f"{case}.{panel}.{cond}.windows.tsv")
            rows.append({"null": case, "panel": panel, "condition": cond, **r})
            body.append(["" if i else null_label(case), CONDITIONS[cond][0], f"{r['windows']:,}",
                         *(f"{r[m]:.1%}" for m in MEASURES),
                         f"{r['rank1_small_p']} of {r['rank1']}"])
    write("panels", ["null (regions)", "statistic", "windows", "share", "largest", "mean",
                     "rank 1"], body, rows)


def unphased_table() -> None:
    """The unphased case, from what the script wrote for it."""
    d = OUT / "unphased" / "null"
    _, cut = S.table(d / "cutoffs.tsv")
    _, win = S.table(d / "windows.tsv")
    body, rows = [], []
    for stat in ("ihs", "nsl"):
        parts = read_regions(sorted((d / "sim").glob(f"r*.{stat}.out*.windows")), stat)
        for i, m in enumerate(MEASURES):
            at = {float(r[3]): (float(r[4]), float(r[5]), int(r[6]))
                  for r in cut if r[0] == stat and r[1] == "window" and r[2] == m}
            mine = [r for r in win if r[0] == stat and r[5] == m]
            v = np.array([float(r[6]) for r in mine])
            yes = sum(r[8] == "yes" for r in mine)
            q, se, n = at[0.01]
            row = {"statistic": stat, "measure": m, "null_windows": n,
                   "cutoff_1": q, "se_1": se, "cutoff_01": at[0.001][0], "se_01": at[0.001][1],
                   "relative_1": relative(q, se), "panel_windows": len(mine),
                   "beyond_1": float((v > q).mean()), "beyond_01": float((v > at[0.001][0]).mean()),
                   "ranked_yes": yes, **{f"null_{k}": x for k, x in sparsest(parts, m, 0.01).items()
                                         if k != "windows"}}
            rows.append(row)
            body.append(["" if i else f"unphased {CONDITIONS[stat][0]}", dict(RULES)[m],
                         number(q, se, m), number(*at[0.001][:2], m), f"{row['beyond_1']:.1%}",
                         f"{yes:,} of {len(mine):,}"])
    write("unphased", ["statistic", "measure", "1%", "0.1%", "panel beyond 1%", "ranked by it"],
          body, rows)


def twopop_table() -> None:
    """The two-population case, from what the script wrote for it: both tails
    of every measure of every statistic."""
    d = OUT / "twopop" / "null"
    _, cut = S.table(d / "cutoffs.tsv")
    _, win = S.table(d / "windows.tsv")
    body, rows = [], []
    for stat in ("xpehh", "xpnsl", "rsb"):
        for tail in ("top", "bottom"):
            for i, m in enumerate(MEASURES):
                name = S.BOTTOM[m] if tail == "bottom" else m
                at = {float(r[3]): (float(r[4]), float(r[5]), int(r[6]))
                      for r in cut if r[0] == stat and r[1] == "window" and r[2] == name}
                mine = [r for r in win if r[0] == stat and r[5] == name]
                v = np.array([float(r[6]) for r in mine])
                yes = sum(r[8] == "yes" for r in mine)
                q, se, n = at[0.01]
                rows.append({"statistic": stat, "tail": tail, "measure": name,
                             "null_windows": n, "cutoff_1": q, "se_1": se,
                             "relative_1": relative(q, se), "panel_windows": len(mine),
                             "beyond_1": float((v > q).mean()), "ranked_yes": yes})
                label = CONDITIONS[stat if tail == "top" else f"{stat}_bottom"][0]
                body.append(["" if i else label, dict(RULES)[m], number(q, se, m),
                             f"{rows[-1]['beyond_1']:.1%}", f"{yes:,} of {len(mine):,}"])
    write("twopop", ["statistic", "measure", "1%", "panel beyond 1%", "ranked by it"], body, rows)


# The sets Table 183 holds against each other: the chicken panel at 2.1e-8
# per bp, the thinned null of its own and the unthinned nested null, both of
# ten regions.
THIN_SETS = (("panel", "chicken panel"), ("v2_chicken_null_r21", "thinned null"),
             ("v2_reps_chicken_k10", "unthinned null"))
THIN_PANEL = "chicken_r21"


def locus_spread(n, v) -> dict:
    """What Table 183 says of one set: the percentiles of its locus count, and
    the 99th percentile of the measure overall, in the sparsest tenth of its
    windows and in its denser half."""
    half = n >= np.quantile(n, 0.5)
    few = S.sparsest_tenth(n)
    return {"windows": len(n), "tenth": int(few.sum()),
            **{f"n_{p}": float(np.percentile(n, p)) for p in (10, 50, 90)},
            "overall": float(np.percentile(v, 99)),
            "sparsest": float(np.percentile(v[few], 99)),
            "denser": float(np.percentile(v[half], 99))}


THIN_HEAD = ["statistic", "set", "windows", "loci (10th, 50th, 90th)", "mean 99th",
             "sparsest tenth", "denser half", "panel beyond 1%", "of those sparsest"]


def thin_rows(stat: str, sets: list) -> tuple[list, list[dict]]:
    """One statistic's rows of Table 183 from its sets, each (name, label,
    regions): the panel first, then the nulls it is held against."""
    body, rows = [], []
    own = sets[0][2]
    for i, (case, label, parts) in enumerate(sets):
        n, v = pooled(parts, "n"), pooled(parts, "mean_score")
        row = {"statistic": stat, "set": case, **locus_spread(n, v)}
        cells = []
        if i == 0:
            cells = ["–", "–"]
        else:
            cut = S.cutoff([p["mean_score"] for p in parts], 0.01)[0]
            beyond = pooled(own, "mean_score") > cut
            few = S.sparsest_tenth(pooled(own, "n"))
            row |= {"cutoff_1": cut, "panel_beyond": int(beyond.sum()),
                    "panel_beyond_sparsest": int((beyond & few).sum()),
                    "panel_windows": int(len(few)), "panel_tenth": int(few.sum())}
            cells = [f"{row['panel_beyond']:,} of {row['panel_windows']:,}",
                     f"{row['panel_beyond_sparsest']:,}"]
        rows.append(row)
        body.append(["" if i else CONDITIONS[stat][0], label, f"{row['windows']:,}",
                     ", ".join(f"{row[f'n_{p}']:,.0f}" for p in (10, 50, 90)),
                     *(f"{row[k]:.3f}" for k in ("overall", "sparsest", "denser")), *cells])
    return body, rows


def thin_table() -> None:
    """What the thinning does to the statistics that are not its reason: the
    panel beside a thinned and an unthinned null of the same regions."""
    body, rows = [], []
    for stat in ("ihs", "nsl", "ihh12"):
        panel, = renormed(f"panel_{THIN_PANEL}", "mean").glob(f"panel.{stat}.out*.windows")
        own = read_regions([panel], stat)
        b, r = thin_rows(stat, [(case, label, own if case == "panel" else regions(case, stat))
                                for case, label in THIN_SETS])
        body += b
        rows += r
    write("thin", THIN_HEAD, body, rows)


def rule() -> None:
    a = part_a(heldout_rows()[1])
    rows = [{"part": "a", **r} for r in a]
    body = []
    for case in NULLS:
        if params(case)["thin"]:
            continue
        first = True
        for cond in conditions(case):
            r = part_b_row(regions(case, cond))
            if r is None:
                continue
            rows.append({"part": "b", "null": case, "condition": cond, **r})
            body.append([null_label(case) if first else "", CONDITIONS[cond][0],
                         *(f"{r[k + '_relative']:.1%}" for k in ("share", "largest", "mean")),
                         "yes" if r["holds"] else "no"])
            first = False
    b = [r for r in rows if r["part"] == "b"]
    # How large the difference of the second part is, per condition: the
    # median of each measure's error relative to its cutoff over those nulls.
    for cond in CONDITIONS:
        mine = [r for r in b if r["condition"] == cond]
        if mine:
            rows.append({"part": "median", "condition": cond, "nulls": len(mine),
                         **{f"{k}_relative": float(np.median([r[f"{k}_relative"] for r in mine]))
                            for k in ("share", "largest", "mean")}})
    write("rule", ["null (regions)", "statistic", "share", "largest", "mean", "no larger"],
          body, rows)
    for r in a:
        print(f"a: {CONDITIONS[r['condition']][0]} {r['overall']:.3%} "
              f"{'holds' if r['holds'] else 'FAILS'}")
    print(f"b: holds in {sum(r['holds'] for r in b)} of {len(b)}")
    for r in rows:
        if r["part"] == "median":
            print(f"median {CONDITIONS[r['condition']][0]} over {r['nulls']}: "
                  f"mean {r['mean_relative']:.1%}, share {r['share_relative']:.1%}, "
                  f"largest {r['largest_relative']:.1%}")


# --- what the tables rest on -----------------------------------------------------


def numbers(path: pathlib.Path) -> tuple[list, np.ndarray]:
    """The windows of a file that hold loci, without their ranks, which
    depend on --win-rank, and without the position of the largest score,
    which no measure reads."""
    head, rows = S.table(path)
    rows = [r for r in rows if int(r[head.index("n_snps")])]
    keep = [i for i, h in enumerate(head) if not h.startswith("perc") and h != "peak_pos"]
    return ([head[i] for i in keep],
            np.array([[float("nan") if r[i] == "NA" else float(r[i].removeprefix("chr"))
                       for i in keep] for r in rows]))


def difference(a: pathlib.Path, b: pathlib.Path) -> float:
    (ha, x), (hb, y) = numbers(a), numbers(b)
    if ha != hb or x.shape != y.shape or (np.isnan(x) != np.isnan(y)).any():
        return float("inf")
    return float(np.nanmax(np.abs(x - y)))


def check() -> None:
    lines = ["# What the tables of Section 3.50 rest on", ""]
    held = {d.name for d in STORED.iterdir() if (d / "sim").is_dir()}
    lines += ["Cases that hold regions but are in neither list: "
              + (", ".join(sorted(held - set(NULLS) - set(SAME))) or "none") + ".", ""]
    for case, twin in SAME.items():
        same = (STORED / case / "cutoffs.tsv").read_bytes() == \
            (STORED / twin / "cutoffs.tsv").read_bytes()
        lines.append(f"- {case}: cutoffs.tsv {'equal to' if same else 'DIFFERS FROM'} {twin}'s")
    lines += ["", "## The stored cutoffs again, to six decimals", ""]
    equal = 0
    for case in NULLS:
        stored = {(r[0], r[2], float(r[3])): r for r in S.table(STORED / case / "cutoffs.tsv")[1]
                  if r[1] == "window"}
        for cond in conditions(case):
            # The density condition is this experiment's own, and no stored
            # run wrote the bottom tail's cutoffs: there is nothing to hold
            # either against.
            if cond == "ihh12_density" or tail_of(cond) == "bottom":
                continue
            parts = regions(case, cond)
            for m in MEASURES[:2]:
                for rate in RATES:
                    q, se, n = S.cutoff([p[m] for p in parts], rate)
                    was = stored[(cond, m, rate)]
                    if (f"{q:.6f}", f"{se:.6f}", str(n)) == tuple(was[4:7]):
                        equal += 1
                    else:
                        lines.append(f"- {case} {cond} {m} {rate:g}: {q:.6f} ± {se:.6f} ({n}), "
                                     f"stored {was[4]} ± {was[5]} ({was[6]})")
    lines += [f"- equal: {equal}", "", "## This houki's window files against the stored ones",
              "", "The largest difference of any number but the ranks and the position of the",
              "largest score, over the windows that hold loci.", ""]
    for case in PLAIN_AGAIN:
        ds = [difference(f, STORED / case / "sim" / f.name)
              for f in sorted(renormed(case, "ihh12").glob("r*.windows"))]
        lines.append(f"- {case} ihh12: {len(ds)} files, {max(ds):.3g}")
    for panel in sorted({p for _, p in pairs()}):
        for st in ("ihs", "nsl", "ihh12"):
            f, = renormed(f"panel_{panel}", "mean").glob(f"panel.{st}.out*.windows")
            lines.append(f"- panel {panel} {st}: "
                         f"{difference(f, STORED / 'real' / panel / f.name):.3g}")
    moved = []
    for case, panel in pairs():
        for st in ("ihs", "nsl", "ihh12"):
            parts = regions(case, st)
            f, = renormed(f"panel_{panel}", "mean").glob(f"panel.{st}.out*.windows")
            new, old = S.window_values(f, st), S.window_values(STORED / "real" / panel / f.name, st)
            for m in MEASURES:
                cut = S.cutoff([p[m] for p in parts], 0.01)[0]
                a, b = int((new[m] > cut).sum()), int((old[m] > cut).sum())
                if (a, new["n"]) != (b, old["n"]):
                    moved.append(f"{case} {st} {m}: {a} of {new['n']}, stored {b} of {old['n']}")
    lines += ["", "Panel windows beyond a 1% cutoff that differ between the two: "
              + ("; ".join(moved) or "none") + "."]
    lines += ["", "## Ten regions normalised on their own and with forty others", "",
              "The 1% cutoffs of the nested run of ten regions, and of the same ten regions",
              "in the run of fifty.", ""]
    for cond in conditions(NESTED[1]):
        ten, fifty = regions(NESTED[1], cond), regions(NESTED[3], cond)[:TRAIN]
        lines.append(f"- {cond}: " + ", ".join(
            f"{m} {S.cutoff([p[m] for p in ten], 0.01)[0]:.4f} and "
            f"{S.cutoff([p[m] for p in fifty], 0.01)[0]:.4f}" for m in MEASURES))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "check.md").write_text("\n".join(lines) + "\n")
    print((OUT / "check.md").read_text())


# --- what is made anew --------------------------------------------------------------


def run(cmd: list, log: pathlib.Path) -> None:
    """One command, kept with its output."""
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(" ".join(map(str, cmd)) + "\n\n" + r.stdout + r.stderr)
    with open(OUT / "commands.txt", "a") as fh:
        fh.write(" ".join(map(str, cmd)) + "\n")
    if r.returncode != 0:
        raise SystemExit(f"{log}:\n{r.stderr[-3000:]}")


def norm_again(houki: str, threads: int, files: list, out: pathlib.Path, stat: str,
               args: list) -> None:
    """`houki norm` over copies of `files` together, so that nothing is
    written beside the stored ones. The copies go again afterwards."""
    if any(out.glob(f"*.{stat}.out*.windows")):
        print(f"{out}: already normalised", flush=True)
        return
    out.mkdir(parents=True, exist_ok=True)
    copies = [out / f.name for f in files]
    for f, c in zip(files, copies):
        shutil.copyfile(f, c)
    run([houki, "norm", S.STATS[stat]["norm"], "--files", *copies, "--threads", threads, *args],
        out / f"norm.{stat}.log")
    for c in copies:
        c.unlink()
    print(f"{out}: {stat}, {len(files)} files", flush=True)


def renorm(houki: str, threads: int) -> None:
    takes = S.houki_options(houki, ["norm"])
    for case in NULLS:
        if "ihh12" not in conditions(case):
            continue
        files = sorted((STORED / case / "sim").glob("r*.ihh12.out"))
        assert len(files) == params(case)["replicates"], case
        # The case's own normalisation options, with what the preset adds.
        given = S.split_args(houki, params(case)["houki_args"])[1]
        cfg = {"norm_args_list": given, "norm_takes": takes,
               "houki_args_list": ["--recommended"]}
        norm_again(houki, threads, files, renormed(case, "ihh12_density"), "ihh12",
                   S.stat_norm_args(cfg, "ihh12"))
        if case in PLAIN_AGAIN:
            norm_again(houki, threads, files, renormed(case, "ihh12"), "ihh12", given)
    for panel in sorted({p for _, p in pairs()}):
        real = STORED / "real" / panel
        for cond, stat in (("mean", "ihs"), ("mean", "nsl"), ("mean", "ihh12"),
                           ("density", "ihh12")):
            args = S.merge_args(S.record_entry(real, stat)["norm_args"],
                                ["--win-rank", "mean"]
                                + (["--density-norm"] if cond == "density" else []), takes)
            norm_again(houki, threads, [real / f"panel.{stat}.out"],
                       renormed(f"panel_{panel}", cond), stat, args)
    print("RENORMED", flush=True)


def unphased(houki: str, threads: int) -> None:
    """The chicken panel of the stored case at 2.1e-8 per bp, unphased under
    the preset, and the script's null for it from the scan's own record."""
    d = OUT / "unphased"
    if not (d / "panel" / "panel.settings.json").exists():
        (d / "panel").mkdir(parents=True, exist_ok=True)
        run([houki, "--ihs", "--nsl", "--unphased", "--recommended",
             "--chrom", E.CHICKEN_CLASSES["r21"][1], E.CHICKEN, "--threads", threads,
             "--out", d / "panel" / "panel"], d / "scan.log")
    if not (d / "null" / "cutoffs.tsv").exists():
        run([sys.executable, "-I", E.SCRIPT, *E.chicken_null("r21", stats="ihs,nsl")["args"],
             "--scan-output", d / "panel", "--houki", houki, "--threads", threads,
             "--out", d / "null"], d / "simnull.log")
    print("UNPHASED", flush=True)


def twopop(houki: str, threads: int) -> None:
    """The one two-population case end to end: the 1000 Genomes YRI panel
    against CEU over the span of the deCODE map, scanned with the three
    statistics of two populations, and the script's null for it from that
    scan's record. The inputs are the human scans' and the stored
    two-population null's, with ten regions in place of five."""
    d = OUT / "twopop"
    if not (d / "panel" / "panel.settings.json").exists():
        (d / "panel").mkdir(parents=True, exist_ok=True)
        scan = E.human_scan("YRI")
        args = [a for a in scan["args"] if a not in ("--ihs", "--nsl", "--ihh12")]
        run([houki, "--xpehh", "--xpnsl", "--rsb", *args,
             "--ref-pop", str(E.KGP / "CEU.unrelated.txt"), scan["vcf"], "--threads", threads,
             "--out", d / "panel" / "panel"], d / "scan.log")
    if not (d / "null" / "cutoffs.tsv").exists():
        args = list(E.cases()["human_xp_profile"]["args"])
        for key, value in (("--stats", "xpehh,xpnsl,rsb"), ("--replicates", "10"),
                           ("--seed", "900")):
            args[args.index(key) + 1] = value
        run([sys.executable, "-I", E.SCRIPT, *args, "--scan-output", d / "panel",
             "--houki", houki, "--threads", threads, "--out", d / "null"], d / "simnull.log")
    print("TWOPOP", flush=True)


def main(argv: list[str]) -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    tables = {"regions": nested, "heldout": heldout, "sparsest": sparsest_table,
              "panels": panels, "unphased-table": unphased_table, "twopop-table": twopop_table,
              "thin": thin_table, "rule": rule, "check": check}
    runs = {"renorm": renorm, "unphased": unphased, "twopop": twopop}
    p.add_argument("command", choices=[*runs, "cutoffs", *tables])
    p.add_argument("houki", nargs="?", help="for " + ", ".join(runs))
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--rate", type=float, choices=RATES, default=RATES[0])
    a = p.parse_args(argv)
    if a.command in runs:
        if not a.houki:
            p.error(f"{a.command} needs the houki binary")
        houki = str(pathlib.Path(a.houki).resolve())
        runs[a.command](houki, a.threads)
    elif a.command == "cutoffs":
        cutoffs(a.rate)
    else:
        tables[a.command]()


if __name__ == "__main__":
    main(sys.argv[1:])
