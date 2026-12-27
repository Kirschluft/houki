"""A window cutoff that follows the window's locus count.

`scripts/simnull.py` pools a window measure over every ranked window of the
simulated regions and takes one quantile (research.md 3.40, 3.50). Section
3.50 found that this is not a 1% cutoff for a window of a given locus count.
This module makes nulls large enough to ask what a rule that follows the
locus count needs.

    python3 -I prototype/evaluation/count_cutoff.py COMMAND [HOUKI]

Three commands make the data, with `--threads` (default 8):

    null NAME HOUKI     one case end to end: the panel scanned by HOUKI, then
                        scripts/simnull.py against that scan's settings record
    genome HOUKI        the YRI panel on its 22 autosomes, scanned and
                        normalised as one genome (iHH12 a second time with
                        --density-norm), for `genome-table`
    density NAME HOUKI  iHH12 of that case's null and panel normalised again
                        with --density-norm --win-rank mean, as
                        `--recommended` does, on copies in NAME/density and
                        NAME/panel_density

The others write one table each, NAME.md (the table alone) and NAME.csv (every
number, unrounded), into bench/results/count_cutoff. A case is complete once
its null/cutoffs.tsv exists; a command skips the others and says so in one
line. `--jobs` (default 8) is the number of processes:

    heldout [--jobs]    the six rules against held-out regions, 40 splits of
                        each of K = 10, 20, 50, 100, 200 regions, for every
                        case, condition and measure (heldout_splits.csv,
                        heldout.csv)
    works               from heldout.csv at 1%: the smallest K from which a
                        rule holds the level and both ends, and the level
                        alone (works)
    tables              from heldout.csv: heldout_mean, heldout_share, spread,
                        heldout_low and twopop
    nulls [--jobs]      each null's regions, windows, locus counts,
                        correlations and 1% cutoffs (nulls)
    panels [--jobs]     the panel's windows against the whole null, each rule
                        at 1% (panels)
    thin                the chicken panel beside its thinned and its
                        unthinned null (thin)
    unphased            the unphased case (unphased)
    detection [--jobs]  what a threshold pooled over the locus count costs or
                        gains in detection against one inside ten groups of
                        it, from the stored replicates of research.md 3.46
                        (detection); run from the repository root
    genome-table [--jobs]  the whole YRI genome's windows against the null
                        of chromosome 22, each rule at 1%, by tenth of the
                        genome's locus counts (genome)
    check               what the tables rest on (check.md)

The six rules, at a nominal rate a, for a test window of locus count n and
value v against training windows (tn, tv): pooled_cut (v above the 1 - a
quantile of tv), pooled_p ((1 + number of tv at or above v) / (1 + N) <= a),
tenth_cut and tenth_p (the same inside the window's tenth of locus count, as
houki ranks it), neighbours (pooled_p over the tenth of the training windows
nearest in locus count) and standard (pooled_p of the value standardised by
the location and spread of the measure in 20 groups of locus count).

Everything is written to bench/results/count_cutoff.
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from evaluation import simnull_eval as E  # noqa: E402
from evaluation import winmean_null as M  # noqa: E402
from evaluation import winrank as W  # noqa: E402

S = E.script()

OUT = E.REPO / "bench/results/count_cutoff"
CEU = str(E.KGP / "CEU.unrelated.txt")


def _without(args: list, drop: tuple) -> list:
    return [a for a in args if a not in drop]


def cases() -> dict[str, dict]:
    """Every case: the panel's scan and the script's arguments for its null.
    Region i of a null is simulated from seed + i. The two YRI nulls hold
    the same 500 regions, scored in base pairs and on the map. The two
    chicken nulls are of one model and the same seeds, once as simulated and
    once with mutations at twice the rate thinned to the panel's marker
    spacing, and not the same regions."""
    chicken = {"vcf": str(E.CHICKEN), "args": ["--ihs", "--nsl", "--ihh12", "--chrom", "1"]}
    yri = E.human_scan("YRI")
    yri_map = E.human_scan("YRI", gmap=True)
    xp_null = list(E.cases()["human_xp_profile"]["args"])
    for key, value in (("--stats", "xpehh,xpnsl,rsb"), ("--replicates", "300"),
                       ("--seed", "7000")):
        xp_null[xp_null.index(key) + 1] = value
    plain = _without(yri["args"], ("--ihs", "--nsl", "--ihh12"))
    return {
        "chicken_plain": {
            "scan": chicken,
            "null": E.chicken_null("r21", stats="ihs,nsl,ihh12", reps=500, seed=5000,
                                   extra=["--no-thin"])["args"]},
        "chicken_thin": {
            "scan": chicken,
            "null": E.chicken_null("r21", stats="ihs,nsl,ihh12", reps=500, seed=5000)["args"]},
        "yri_bp": {
            "scan": yri,
            "null": E.human_null("YRI", reps=500, seed=6000)["args"]},
        "yri_map": {
            "scan": yri_map,
            "null": E.human_null("YRI", reps=500, seed=6000, scans_map=True)["args"]},
        "twopop": {
            "scan": {"vcf": yri["vcf"],
                     "args": ["--xpehh", "--xpnsl", "--rsb", *plain, "--ref-pop", CEU]},
            "null": xp_null},
        "unphased_yri": {
            "scan": {"vcf": yri["vcf"],
                     "args": ["--ihs", "--nsl", "--unphased", "--recommended", *plain]},
            "null": E.human_null("YRI", stats="ihs,nsl", reps=100, seed=8000)["args"]},
    }


def run(cmd: list, log: pathlib.Path) -> None:
    """One command, kept with its output."""
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(" ".join(map(str, cmd)) + "\n\n" + r.stdout + r.stderr)
    with open(OUT / "commands.txt", "a") as fh:
        fh.write(" ".join(map(str, cmd)) + "\n")
    if r.returncode != 0:
        raise SystemExit(f"{log}:\n{r.stderr[-3000:]}")


def null(name: str, houki: str, threads: int) -> None:
    case = cases()[name]
    d = OUT / name
    if not (d / "panel" / "panel.settings.json").exists():
        (d / "panel").mkdir(parents=True, exist_ok=True)
        run([houki, *case["scan"]["args"], case["scan"]["vcf"], "--threads", min(threads, 20),
             "--out", d / "panel" / "panel"], d / "scan.log")
    if not (d / "null" / "cutoffs.tsv").exists():
        run([sys.executable, "-I", E.SCRIPT, *case["null"], "--scan-output", d / "panel",
             "--houki", houki, "--threads", threads, "--out", d / "null"], d / "simnull.log")
    print(f"NULL {name}", flush=True)


def norm_args(record: pathlib.Path) -> list:
    """The normalisation options a settings record holds for iHH12."""
    return json.loads(record.read_text())["statistics"]["ihh12"]["norm_args"]


def density(name: str, houki: str, threads: int) -> None:
    """iHH12 as the preset normalises it: the regions of the null together,
    as the script normalises them, and the panel, each with the options its
    own record holds. The copies of the scans go again afterwards."""
    d = OUT / name
    sim = d / "null" / "sim"
    sets = (("density", sorted(sim.glob("r*.ihh12.out")), sim / "r0000.ihh12.out.norm.settings.json"),
            ("panel_density", [d / "panel" / "panel.ihh12.out"], d / "panel" / "panel.settings.json"))
    for sub, files, record in sets:
        out = d / sub
        if any(out.glob("*.ihh12.out*.windows")):
            continue
        out.mkdir(parents=True, exist_ok=True)
        copies = [out / f.name for f in files]
        for f, c in zip(files, copies):
            shutil.copyfile(f, c)
        run([houki, "norm", "--ihh12", "--files", *copies, "--threads", threads,
             *norm_args(record), "--density-norm", "--win-rank", "mean"], out / "norm.log")
        for c in copies:
            c.unlink()
    print(f"DENSITY {name}", flush=True)


# --- the evaluation: what a rule that follows the locus count realises ----------------

ORDER = ("chicken_plain", "chicken_thin", "yri_bp", "yri_map", "twopop", "unphased_yri")
SINGLE = ORDER[:4]
POP_CONDITIONS = ("ihs", "nsl", "ihh12", "ihh12_density")
CASE_CONDITIONS = {
    **{c: POP_CONDITIONS for c in SINGLE},
    "twopop": ("xpehh", "xpehh_bottom", "xpnsl", "xpnsl_bottom", "rsb", "rsb_bottom"),
    "unphased_yri": ("ihs", "nsl")}
# A null of a run that holds iHH12 is thinned to its panel's marker spacing
# unless --no-thin says otherwise: the two YRI nulls and one of the chicken's.
LABEL = {"chicken_plain": "chicken, 2.1 × 10⁻⁸", "chicken_thin": "chicken, 2.1 × 10⁻⁸, thinned",
         "yri_bp": "YRI, base pairs, thinned", "yri_map": "YRI, map, thinned",
         "twopop": "YRI against CEU", "unphased_yri": "YRI, unphased"}
MEASURES = M.MEASURES
MLABEL = {"extreme_share": "share", "max_score": "largest", "mean_score": "mean"}
RULES = ("pooled_cut", "pooled_p", "tenth_cut", "tenth_p", "neighbours", "standard")
RLABEL = {"pooled_cut": "pooled cut", "pooled_p": "pooled p", "tenth_cut": "tenth cut",
          "tenth_p": "tenth p", "neighbours": "neighbours", "standard": "standardised"}
KS = (10, 20, 50, 100, 200)
SPLITS, SEED = 40, 352
RATES = M.RATES
QBINS = M.QBINS
TENTHS = [f"t{b}" for b in range(QBINS)]
# The rule that decides whether a rule works, fixed before any table was made.
LEVEL_BOUNDS = (0.008, 0.0125)
END_BOUNDS = (0.005, 0.02)


def permutations(r: int) -> dict[int, list]:
    """The splits: for each K in order, 40 permutations of the R regions, all
    of them drawn whatever R is. The first K entries of one are the training
    regions."""
    rng = np.random.default_rng(SEED)
    return {k: [rng.permutation(r) for _ in range(SPLITS)] for k in KS}


# --- the six rules ------------------------------------------------------------------


def p_small(sorted_tv: np.ndarray, v: np.ndarray, rate: float) -> np.ndarray:
    """(1 + the training values at or above v) / (1 + their number) <= rate."""
    n = len(sorted_tv)
    c = n - np.searchsorted(sorted_tv, v, "left")
    return (1 + c) / (1 + n) <= rate


def _by_group(tn, tv, n, v, rates, p):
    """Rules 3 and 4: the cut or the p inside the training windows of the
    test window's group. A group without training windows marks nothing."""
    bounds = M.tenth_bounds(tn)
    gt, gn = M.tenth_of(tn, bounds), M.tenth_of(n, bounds)
    out = {a: np.zeros(len(v), bool) for a in rates}
    for b in range(QBINS):
        sel, here = gt == b, gn == b
        if not sel.any() or not here.any():
            continue
        t = tv[sel]
        s = np.sort(t)
        for a in rates:
            out[a][here] = p_small(s, v[here], a) if p else v[here] > np.quantile(t, 1 - a)
    return out


def _neighbours(tn, tv, n, v, rates):
    """Rule 5: p over the m = a tenth of the training windows nearest in
    locus count, centred on the test window's count (the middle of the tied
    ones), the range clamped to the training windows. One pass per distinct
    locus count of the test windows."""
    out = {a: np.zeros(len(v), bool) for a in rates}
    size = len(tn)
    if not size:
        return out
    order = np.argsort(tn, kind="stable")
    sn, sv = tn[order], tv[order]
    m = max(1, int(round(0.1 * size)))
    o = np.argsort(n, kind="stable")
    uniq, first = np.unique(n[o], return_index=True)
    last = np.append(first[1:], len(o))
    for c, i, j in zip(uniq, first, last):
        lo, hi = np.searchsorted(sn, c, "left"), np.searchsorted(sn, c, "right")
        mid = (lo + hi) // 2
        start = min(max(mid - m // 2, 0), size - m)
        s = np.sort(sv[start:start + m])
        ids = o[i:j]
        for a in rates:
            out[a][ids] = p_small(s, v[ids], a)
    return out


def _standard(tn, tv, n, v, rates):
    """Rule 6: location and upper spread of the measure in 20 groups of
    locus count, interpolated, then the pooled p of the standardised value.
    The pooled p of the raw values if a spread is not positive."""
    parts = np.array_split(np.argsort(tn, kind="stable"), 20)
    if all(len(p) for p in parts):
        x = np.array([np.median(tn[p]) for p in parts])
        loc = np.array([np.median(tv[p]) for p in parts])
        spread = np.array([np.quantile(tv[p], 0.9) for p in parts]) - loc
    if not all(len(p) for p in parts) or not (spread > 0).all():
        s = np.sort(tv)
        return {a: p_small(s, v, a) for a in rates}, 1

    def z(count, value):
        count = np.asarray(count, dtype=float)
        return (value - np.interp(count, x, loc)) / np.interp(count, x, spread)

    s = np.sort(z(tn, tv))
    zv = z(n, v)
    return {a: p_small(s, zv, a) for a in rates}, 0


def rule_marks(rule: str, tn, tv, n, v, rates) -> tuple[dict, int]:
    """Which test windows (locus counts n, values v) a rule marks at each
    rate, from the training windows (tn, tv), and whether it fell back."""
    if rule == "pooled_cut":
        return {a: v > np.quantile(tv, 1 - a) for a in rates}, 0
    if rule == "pooled_p":
        s = np.sort(tv)
        return {a: p_small(s, v, a) for a in rates}, 0
    if rule in ("tenth_cut", "tenth_p"):
        return _by_group(tn, tv, n, v, rates, rule == "tenth_p"), 0
    if rule == "neighbours":
        return _neighbours(tn, tv, n, v, rates), 0
    if rule == "standard":
        return _standard(tn, tv, n, v, rates)
    raise ValueError(rule)


def shares(marks: np.ndarray, g: np.ndarray) -> dict:
    """The share of the test windows marked: overall and in each of the ten
    groups of locus count (nan where a group holds no test window)."""
    out = {"overall": float(marks.mean())}
    for b in range(QBINS):
        sel = g == b
        out[f"t{b}"] = float(marks[sel].mean()) if sel.any() else float("nan")
    return out


# --- reading the cases -----------------------------------------------------------------


def replicates(case: str) -> int:
    return json.loads((OUT / case / "null" / "settings.json").read_text())["settings"]["replicates"]


def complete(case: str) -> bool:
    return (OUT / case / "null" / "cutoffs.tsv").exists()


def null_files(case: str, cond: str) -> list:
    stat = M.CONDITIONS[cond][1]
    d = OUT / case / ("density" if cond == "ihh12_density" else "null/sim")
    return sorted(d.glob(f"r*.{stat}.out*.windows"))


def panel_files(case: str, cond: str) -> list:
    stat = M.CONDITIONS[cond][1]
    d = OUT / case / ("panel_density" if cond == "ihh12_density" else "panel")
    return sorted(d.glob(f"panel.{stat}.out*.windows"))


def conditions(case: str) -> list[str]:
    """The conditions of a complete case whose window files are all there."""
    want = replicates(case)
    return [c for c in CASE_CONDITIONS[case] if len(null_files(case, c)) == want]


def regions(case: str, cond: str) -> list[dict]:
    files = null_files(case, cond)
    if len(files) != replicates(case):
        raise SystemExit(f"{case} {cond}: {len(files)} window files, {replicates(case)} regions")
    return M.read_regions(files, M.CONDITIONS[cond][1], M.tail_of(cond))


def label(case: str, r: int) -> str:
    return f"{LABEL[case]} ({r})"


def ready(cases: tuple = ORDER) -> list[str]:
    """The cases that are complete, saying in one line of each other why not."""
    out = []
    for c in cases:
        if complete(c):
            out.append(c)
        else:
            print(f"skipped {c}: {OUT / c / 'null' / 'cutoffs.tsv'} is not there yet", flush=True)
    return out


def read_csv(name: str) -> list[dict]:
    """A CSV of this module back, numbers as numbers."""
    def conv(x):
        for f in (int, float):
            try:
                return f(x)
            except ValueError:
                pass
        return x

    with open(OUT / f"{name}.csv", newline="") as fh:
        return [{k: conv(v) for k, v in r.items()} for r in csv.DictReader(fh)]


def write(name: str, head: list, body: list, rows: list[dict]) -> None:
    M.write(name, head, body, rows, OUT)


def cell(r, keys: tuple, digits: int) -> str:
    """Shares as percent, `/`-separated; a dash where there is no number."""
    if r is None or any(isinstance(r[k], float) and np.isnan(r[k]) for k in keys):
        return "–"
    return " / ".join(f"{100 * r[k]:.{digits}f}" for k in keys)


def label_columns(rows: list, keys: tuple) -> list[list[str]]:
    """The leading label cells with a repeated one left blank, as the tables
    of Section 3.50 have them."""
    out, last = [], [None] * len(keys)
    for r in rows:
        cells, same = [], True
        for i, k in enumerate(keys):
            same = same and r[k][0] == last[i]
            cells.append("" if same else r[k][1])
            last[i] = r[k][0]
        out.append(cells)
    return out


# --- heldout ---------------------------------------------------------------------------


def heldout_job(args) -> list[dict]:
    """Every split of one case and condition: each rule's share of the test
    windows marked, overall and per group of locus count of the whole null."""
    case, cond = args
    parts = regions(case, cond)
    r = len(parts)
    perms = permutations(r)
    n_all = np.concatenate([p["n"] for p in parts])
    g_all = M.tenth_of(n_all, M.tenth_bounds(n_all))
    cuts = np.cumsum([0] + [len(p["n"]) for p in parts])
    gs = [g_all[cuts[i]:cuts[i + 1]] for i in range(r)]
    rows = []
    for k in KS:
        if k >= r:
            continue
        for s, perm in enumerate(perms[k]):
            # In the order of the regions, whatever the permutation: the
            # stable sorts of rules 5 and 6 keep that order among windows of
            # one locus count, so it is part of what the two rules are.
            tr, te = np.sort(perm[:k]), np.sort(perm[k:])
            tn = np.concatenate([parts[i]["n"] for i in tr])
            n = np.concatenate([parts[i]["n"] for i in te])
            g = np.concatenate([gs[i] for i in te])
            for m in MEASURES:
                tv = np.concatenate([parts[i][m] for i in tr])
                v = np.concatenate([parts[i][m] for i in te])
                for rule in RULES:
                    marks, fb = rule_marks(rule, tn, tv, n, v, RATES)
                    for a in RATES:
                        rows.append({"case": case, "condition": cond, "measure": m,
                                     "rule": rule, "K": k, "split": s, "rate": a,
                                     "fallback": fb, **shares(marks[a], g)})
    return rows


def pool(fn, jobs_list: list, jobs: int) -> list:
    from concurrent.futures import ProcessPoolExecutor

    if jobs <= 1:
        return [fn(j) for j in jobs_list]
    with ProcessPoolExecutor(jobs) as ex:
        return list(ex.map(fn, jobs_list))


def heldout(jobs: int) -> None:
    todo = [(c, k) for c in ready() for k in conditions(c)]
    rows = [r for part in pool(heldout_job, todo, jobs) for r in part]
    W.write_csv(OUT / "heldout_splits.csv", rows)
    groups: dict = {}
    for r in rows:
        groups.setdefault((r["case"], r["condition"], r["measure"], r["rule"], r["K"],
                           r["rate"]), []).append(r)
    summary = []
    for key, rs in groups.items():
        row = dict(zip(("case", "condition", "measure", "rule", "K", "rate"), key))
        row["splits"] = len(rs)
        row["overall"] = float(np.mean([x["overall"] for x in rs]))
        row["overall_sd"] = float(np.std([x["overall"] for x in rs], ddof=1))
        for t in TENTHS:
            row[t] = float(np.mean([x[t] for x in rs]))
        row["fallback"] = float(np.mean([x["fallback"] for x in rs]))
        summary.append(row)
    W.write_csv(OUT / "heldout.csv", summary)
    print(f"heldout: {len(rows)} split rows, {len(summary)} summary rows", flush=True)


# --- works and the tables of the held-out rates --------------------------------------------


def works_from(rows: list[dict]) -> tuple:
    """The smallest K from which a rule holds the level and both ends at that
    K and at every larger K run, and the same for the level alone (None if
    there is none)."""
    rows = sorted(rows, key=lambda r: r["K"])

    def level(r):
        return LEVEL_BOUNDS[0] <= r["overall"] <= LEVEL_BOUNDS[1]

    def ends(r):
        return all(END_BOUNDS[0] <= r[t] <= END_BOUNDS[1] for t in ("t0", "t9"))

    def from_k(ok):
        got = None
        for r in reversed(rows):
            if not ok(r):
                break
            got = r["K"]
        return got

    return from_k(lambda r: level(r) and ends(r)), from_k(level)


def at_one_percent(measure: str | None = None, rate: float = 0.01) -> list[dict]:
    return [r for r in read_csv("heldout") if r["rate"] == rate
            and (measure is None or r["measure"] == measure)]


def works() -> None:
    held = at_one_percent()
    rows, keys = [], []
    for r in held:
        k = (r["case"], r["condition"], r["measure"], r["rule"])
        if k not in keys:
            keys.append(k)
    for k in keys:
        mine = [r for r in held if (r["case"], r["condition"], r["measure"], r["rule"]) == k]
        both, level = works_from(mine)
        rows.append(dict(zip(("case", "condition", "measure", "rule"), k))
                    | {"ks_run": " ".join(str(r["K"]) for r in sorted(mine, key=lambda r: r["K"])),
                       "works_from": "" if both is None else both,
                       "level_from": "" if level is None else level})
    cases = [c for c in ORDER if any(r["case"] == c for r in rows)]
    body = []
    for c in cases:
        r_count = replicates(c)
        for cond in CASE_CONDITIONS[c]:
            cells = []
            for m in ("mean_score", "extreme_share"):
                for rule in RULES:
                    hit = [r for r in rows if (r["case"], r["condition"], r["measure"],
                                               r["rule"]) == (c, cond, m, rule)]
                    cells.append(str(hit[0]["works_from"]) if hit and hit[0]["works_from"] != ""
                                 else "–" if hit else "")
            if any(cells):
                body.append([label(c, r_count) if cond == CASE_CONDITIONS[c][0] else "",
                             M.CONDITIONS[cond][0], *cells])
    head = ["null (regions)", "statistic"] + [f"{m}, {RLABEL[r]}" for m in ("mean", "share")
                                              for r in RULES]
    write("works", head, body, rows)


def table_rows(held: list[dict], measure: str, rate: float, cases: tuple, ks: tuple,
               keys: tuple, digits: int) -> tuple[list, list]:
    """Rows null, statistic, rule with one cell per K."""
    rows = []
    for c in cases:
        for cond in CASE_CONDITIONS[c]:
            for rule in RULES:
                mine = {r["K"]: r for r in held if (r["case"], r["condition"], r["measure"],
                                                    r["rule"], r["rate"]) ==
                        (c, cond, measure, rule, rate)}
                if not mine:
                    continue
                rows.append({"null": (c, label(c, replicates(c))),
                             "stat": (cond, M.CONDITIONS[cond][0]), "rule": (rule, RLABEL[rule]),
                             "cells": [cell(mine.get(k), keys, digits) for k in ks]})
    cols = label_columns(rows, ("null", "stat"))
    body = [[*c, r["rule"][1], *r["cells"]] for c, r in zip(cols, rows)]
    return ["null (regions)", "statistic", "rule", *[f"K = {k}" for k in ks]], body


def tables() -> None:
    if (OUT / "detection.csv").exists():
        detection_md()
    held = read_csv("heldout")
    have = [c for c in SINGLE if any(r["case"] == c for r in held)]
    for name, measure in (("heldout_mean", "mean_score"), ("heldout_share", "extreme_share")):
        head, body = table_rows(held, measure, 0.01, tuple(have), (10, 50, 200),
                                ("overall", "t0", "t9"), 2)
        write(name, head, body, [r for r in held if r["case"] in have and r["measure"] == measure
                                 and r["rate"] == 0.01 and r["K"] in (10, 50, 200)])
    # The spread over the splits, the median over the single-population conditions.
    rows, body = [], []
    for rule in RULES:
        cells = []
        for k in KS:
            sds = [r["overall_sd"] for r in held if r["case"] in have and r["rule"] == rule
                   and r["measure"] == "mean_score" and r["rate"] == 0.01 and r["K"] == k]
            rows.append({"rule": rule, "K": k, "conditions": len(sds),
                         "median_sd": float(np.median(sds)) if sds else float("nan")})
            cells.append(f"{100 * rows[-1]['median_sd']:.2f}" if sds else "–")
        body.append([RLABEL[rule], *cells])
    write("spread", ["rule", *[f"K = {k}" for k in KS]], body, rows)
    # 0.1%.
    cases = tuple(c for c in ORDER if any(r["case"] == c for r in held))
    head, body = table_rows(held, "mean_score", 0.001, cases, (50, 100, 200),
                            ("overall", "t0"), 3)
    write("heldout_low", head, body, [r for r in held if r["measure"] == "mean_score"
                                      and r["rate"] == 0.001 and r["K"] in (50, 100, 200)])
    # The two-population case.
    rows, body = [], []
    for cond in CASE_CONDITIONS["twopop"]:
        for a in RATES:
            for m in MEASURES:
                hit = [r for r in held if (r["case"], r["condition"], r["measure"], r["rule"],
                                           r["K"], r["rate"]) == ("twopop", cond, m,
                                                                  "pooled_cut", 10, a)]
                if hit:
                    rows.append(hit[0])
                    body.append([M.CONDITIONS[cond][0], f"{a:.1%}", MLABEL[m],
                                 *(f"{100 * hit[0][k]:.2f}" for k in ("overall", "t0", "t9"))])
    cols = label_columns([{"s": (r["condition"], b[0]), "a": (r["rate"], b[1])}
                          for r, b in zip(rows, body)], ("s", "a"))
    body = [[*c, b[2], *b[3:]] for c, b in zip(cols, body)]
    write("twopop", ["statistic", "nominal", "measure", "overall, %", "sparsest tenth, %",
                     "densest tenth, %"], body, rows)


# --- nulls ------------------------------------------------------------------------------------


def nulls_job(args) -> dict:
    case, cond = args
    parts = regions(case, cond)
    n = M.pooled(parts, "n")
    row = {"case": case, "condition": cond, "regions": len(parts), "windows": len(n),
           **{f"n_{p}": float(np.percentile(n, p)) for p in (10, 50, 90)}}
    for m in MEASURES:
        q, se, _ = S.cutoff([p[m] for p in parts], 0.01)
        row |= {f"{m}_cutoff": q, f"{m}_se": se, f"{m}_rho": M.sparsest(parts, m, 0.01)["rho"]}
    return row


def nulls(jobs: int) -> None:
    todo = [(c, k) for c in ready() for k in conditions(c)]
    rows = pool(nulls_job, todo, jobs)
    body = []
    for c, cols in zip(rows, label_columns(
            [{"n": (r["case"], label(r["case"], r["regions"])),
              "s": (r["condition"], M.CONDITIONS[r["condition"]][0])} for r in rows],
            ("n", "s"))):
        def rho(x):
            return "–" if np.isnan(x) else f"{x:.2f}".replace("-", "−")
        body.append([*cols, f"{c['regions']}", f"{c['windows']:,}",
                     ", ".join(f"{c[f'n_{p}']:,.0f}" for p in (10, 50, 90)),
                     rho(c["mean_score_rho"]), rho(c["extreme_share_rho"]),
                     M.number(c["extreme_share_cutoff"], c["extreme_share_se"], "extreme_share"),
                     M.number(c["mean_score_cutoff"], c["mean_score_se"], "mean_score")])
    write("nulls", ["null", "statistic", "regions", "windows", "loci (10th, 50th, 90th)",
                    "ρ mean", "ρ share", "share 1%", "mean 1%"], body, rows)


# --- panels ----------------------------------------------------------------------------------


def panels_job(args) -> list[dict]:
    case, cond = args
    stat = M.CONDITIONS[cond][1]
    parts = regions(case, cond)
    files = panel_files(case, cond)
    if len(files) != 1:
        raise SystemExit(f"{case} {cond}: {len(files)} panel window files")
    panel = M.read_regions(files, stat, M.tail_of(cond))[0]
    tn, n = M.pooled(parts, "n"), panel["n"]
    lo, hi = np.quantile(tn, 0.01), np.quantile(tn, 0.99)
    outside = float(((n < lo) | (n > hi)).mean())
    g = M.tenth_of(n, M.tenth_bounds(n))
    rows = []
    for m in ("mean_score", "extreme_share"):
        tv, v = M.pooled(parts, m), panel[m]
        rank1 = np.zeros(len(v), bool)
        for b in range(QBINS):
            here = g == b
            if here.any():
                rank1[here] = v[here] > W.houki_quantile(np.sort(v[here]).tolist(), 0.99)
        for rule in RULES:
            marks = rule_marks(rule, tn, tv, n, v, (0.01,))[0][0.01]
            sh = shares(marks, g)
            rows.append({"case": case, "condition": cond, "measure": m, "rule": rule,
                         "windows": len(v), "outside": outside, "marked": sh["overall"],
                         "sparsest": sh["t0"], "densest": sh["t9"], "rank1": int(rank1.sum()),
                         "rank1_marked": int((rank1 & marks).sum())})
    return rows


def panels(jobs: int) -> None:
    todo = [(c, k) for c in ready(SINGLE) for k in conditions(c) if panel_files(c, k)]
    rows = [r for part in pool(panels_job, todo, jobs) for r in part]
    keyed = [{"n": (r["case"], label(r["case"], replicates(r["case"]))),
              "s": (r["condition"], M.CONDITIONS[r["condition"]][0]),
              "m": ((r["case"], r["condition"], r["measure"]), MLABEL[r["measure"]])}
             for r in rows]
    cols = label_columns(keyed, ("n", "s", "m"))
    body = [[*c, RLABEL[r["rule"]], f"{r['windows']:,}", f"{100 * r['outside']:.1f}",
             *(f"{100 * r[k]:.1f}" if r[k] == r[k] else "–" for k in ("marked", "sparsest",
                                                                      "densest")),
             str(r["rank1"]), str(r["rank1_marked"])] for c, r in zip(cols, rows)]
    write("panels", ["null (regions)", "statistic", "measure", "rule", "windows", "outside, %",
                     "marked, %", "sparsest, %", "densest, %", "rank 1", "of those marked"],
          body, rows)


# --- thin --------------------------------------------------------------------------------------


def thin() -> None:
    """Table 183's layout, on the 500 regions of the two chicken nulls."""
    cases = ready(("chicken_plain", "chicken_thin"))
    if len(cases) < 2:
        return
    body, rows = [], []
    for stat in ("ihs", "nsl", "ihh12"):
        panel = M.read_regions(panel_files("chicken_plain", stat), stat)
        b, r = M.thin_rows(stat, [("panel", "chicken panel", panel),
                                  ("chicken_thin", "thinned null", regions("chicken_thin", stat)),
                                  ("chicken_plain", "unthinned null",
                                   regions("chicken_plain", stat))])
        body += b
        rows += r
    write("thin", M.THIN_HEAD, body, rows)


# --- unphased ----------------------------------------------------------------------------------


def unphased() -> None:
    case = "unphased_yri"
    if not complete(case):
        print(f"skipped {case}: not complete", flush=True)
        return
    held = {(r["condition"], r["measure"]): r for r in read_csv("heldout")
            if r["case"] == case and r["rule"] == "pooled_cut" and r["K"] == 10
            and r["rate"] == 0.01} if (OUT / "heldout.csv").exists() else {}
    body, rows = [], []
    for stat in ("ihs", "nsl"):
        parts = regions(case, stat)
        panel = M.read_regions(panel_files(case, stat), stat)[0]
        mine = [norm or wins for norm, wins in S.scan_files(str(OUT / case / "panel"), stat)]
        theirs = sorted(f for p in (OUT / case / "null" / "sim").glob(f"r*.{stat}.out")
                        for f in p.parent.glob(p.name + "*norm"))
        a, b = S.raw_median(mine, stat), S.raw_median(theirs, stat)
        for i, m in enumerate(MEASURES):
            q, se, n = S.cutoff([p[m] for p in parts], 0.01)
            h = held.get((stat, m))
            row = {"statistic": stat, "measure": m, "panel_median": a, "null_median": b,
                   "ratio": a / b, "null_windows": n, "cutoff_1": q, "se_1": se,
                   "relative_1": M.relative(q, se), "panel_windows": len(panel[m]),
                   "beyond_1": float((panel[m] > q).mean()),
                   **({f"heldout_{k}": h[k] for k in ("overall", "t0", "t9")} if h else {})}
            rows.append(row)
            body.append([f"unphased {M.CONDITIONS[stat][0]}" if not i else "", MLABEL[m],
                         f"{a:.5g}" if not i else "", f"{b:.5g}" if not i else "",
                         f"{a / b:.1f}" if not i else "", M.number(q, se, m),
                         f"{row['beyond_1']:.1%}",
                         *((f"{100 * h[k]:.2f}" for k in ("overall", "t0", "t9")) if h
                           else ("–", "–", "–"))])
    write("unphased", ["statistic", "measure", "median, panel", "median, null", "ratio", "1%",
                       "panel beyond 1%", "held out, %", "sparsest, %", "densest, %"],
          body, rows)


# --- detection -----------------------------------------------------------------------------------

DETECT_SETS = ("unif", "maps", "big", "xp", "chick", "chickxp")
DETECT_SCORES = ("share", "mean_abs")
DETECT_LEVELS = ((0.99, "1%"), (0.95, "5%"))


class one_group:
    """winrank's ranker and is_top read the module's QBINS: set to 1 for a
    pooled threshold, and restored."""

    def __enter__(self):
        self.was, W.QBINS = W.QBINS, 1

    def __exit__(self, *exc):
        W.QBINS = self.was


def detect_set(args) -> list[dict]:
    """The rows of one (set, statistic): winrank.score_set's grid, the top
    threshold of each family's neutral windows taken inside ten groups of
    locus count and pooled, for every scenario of the family."""
    set_name, stat = args
    rows = []
    for fam in W.families(set_name, stat):
        nd = fam.data[fam.null]
        bins = W.M.Bins(W.M.freq(nd, fam.n_hap), nd["score"], stat in W.M.FREQ_BINNED)
        w = {name: W.per_replicate(fam, stat, bins, name) for name in [fam.null] + fam.sweeps}
        nw = w[fam.null]
        keep = nw["n"] >= W.MIN_SNPS
        if not keep.any():
            continue
        ranked = nw["n"][keep].astype(float)
        q10, q90 = np.quantile(ranked, 0.1), np.quantile(ranked, 0.9)
        for sc in DETECT_SCORES:
            for q, level in DETECT_LEVELS:
                grouped = W.ranker(nw["n"], nw[sc], q)
                fpr_g = float(W.is_top(grouped, nw["n"], nw[sc])[keep].mean())
                with one_group():
                    pooled_rk = W.ranker(nw["n"], nw[sc], q)
                    top = W.is_top(pooled_rk, nw["n"], nw[sc])
                fpr_p = float(top[keep].mean())
                low = float(top[keep & (nw["n"] <= q10)].mean())
                high = float(top[keep & (nw["n"] >= q90)].mean())
                for name in fam.sweeps:
                    sw = w[name]
                    hit_g = W.detection(sw, grouped, fam.site, score=sc)[0]
                    with one_group():
                        hit_p = W.detection(sw, pooled_rk, fam.site, score=sc)[0]
                    off, at = sw["offsets"], sw["site_window"]
                    site_n = np.array([sw["n"][off[i] + at[i]] for i in range(len(at))
                                       if 0 <= at[i] < off[i + 1] - off[i]], dtype=float)
                    rows.append({
                        "set": set_name, "stat": stat, "null": fam.null, "scenario": name,
                        "group": W.group_of(name), "score": sc, "level": level,
                        "neutral_windows": int(keep.sum()), "reps": len(hit_g),
                        "power_grouped": float(hit_g.mean()), "power_pooled": float(hit_p.mean()),
                        "only_grouped": int((hit_g & ~hit_p).sum()),
                        "only_pooled": int((hit_p & ~hit_g).sum()),
                        "fpr_grouped": fpr_g, "fpr_pooled": fpr_p,
                        "fpr_pooled_sparsest": low, "fpr_pooled_densest": high,
                        "site_windows": len(site_n),
                        "site_median_n": float(np.median(site_n)) if len(site_n) else float("nan"),
                        "neutral_median_n": float(np.median(ranked)),
                        "site_sparsest_share": float((site_n <= q10).mean()) if len(site_n)
                        else float("nan")})
    return rows


def detection_table(rows: list[dict], by_group: bool = True) -> tuple[list, list, list[dict]]:
    """Means over scenarios, each weighted equally, per set, statistic, score
    and level: over the scenarios of a sweep group, or with `by_group` off
    over all of them."""
    groups: dict = {}
    for r in rows:
        groups.setdefault((r["set"], r["stat"], r["score"], r["level"],
                           r["group"] if by_group else "all"), []).append(r)
    head = ["set", "statistic", "score", "level", "sweep group", "scenarios", "replicates",
            "detection grouped, %", "pooled, %", "difference", "FPR grouped, %", "FPR pooled, %",
            "site sparsest, %"]
    body, agg = [], []
    for key, rs in groups.items():
        def mean(k):
            return float(np.mean([r[k] for r in rs]))

        a = dict(zip(("set", "stat", "score", "level", "group"), key))
        a |= {"scenarios": len(rs), "reps": mean("reps"),
              "power_grouped": mean("power_grouped"), "power_pooled": mean("power_pooled"),
              "fpr_grouped": mean("fpr_grouped"), "fpr_pooled": mean("fpr_pooled"),
              "site_sparsest_share": mean("site_sparsest_share")}
        a["difference"] = a["power_pooled"] - a["power_grouped"]
        agg.append(a)
        body.append([a["set"], W.LABEL[a["stat"]], a["score"], a["level"], a["group"],
                     str(a["scenarios"]), f"{a['reps']:,.0f}", f"{100 * a['power_grouped']:.1f}",
                     f"{100 * a['power_pooled']:.1f}", f"{100 * a['difference']:+.1f}",
                     f"{100 * a['fpr_grouped']:.2f}", f"{100 * a['fpr_pooled']:.2f}",
                     f"{100 * a['site_sparsest_share']:.1f}"])
    if not by_group:
        head = [h for h in head if h != "sweep group"]
        body = [b[:4] + b[5:] for b in body]
    return head, body, agg


def detection_md() -> None:
    """From detection.csv, which holds every scenario: detection.md with a
    row per set, statistic, score and level, and detection_groups.md and
    .csv with a row per sweep group of each."""
    rows = read_csv("detection")
    head, body, agg = detection_table(rows)
    (OUT / "detection_groups.md").write_text(W.fmt(head, body) + "\n")
    W.write_csv(OUT / "detection_groups.csv", agg)
    head, body, agg = detection_table(rows, by_group=False)
    (OUT / "detection.md").write_text(W.fmt(head, body) + "\n")
    W.write_csv(OUT / "detection_sets.csv", agg)
    print((OUT / "detection.md").read_text())


def detection(jobs: int) -> None:
    todo = [(s, st) for s in DETECT_SETS for st in W.SETS[s][0]]
    rows = []
    for part in pool(detect_set, todo, jobs):
        rows += part
    W.write_csv(OUT / "detection.csv", rows)
    detection_md()


# --- check ---------------------------------------------------------------------------------------


def window_counts(path: pathlib.Path) -> dict:
    head, rows = S.table(path)
    k, s = head.index("n_snps"), head.index("start")
    return {int(r[s]): int(r[k]) for r in rows}


def check() -> None:
    from scipy.stats import spearmanr

    lines = ["# What the tables of Section 3.52 rest on", "", "## Regions and window files", ""]
    for c in ORDER:
        if not (OUT / c / "null" / "settings.json").exists():
            lines.append(f"- {c}: no null yet")
            continue
        got = ", ".join(f"{k} {len(null_files(c, k))}" for k in CASE_CONDITIONS[c])
        lines.append(f"- {c}: {replicates(c)} regions, complete: "
                     f"{'yes' if complete(c) else 'no'}; window files per condition: {got}")
    lines += ["", "## The two chicken nulls hold the same regions", ""]
    a, b = (OUT / c / "null" / "settings.json" for c in ("chicken_plain", "chicken_thin"))
    if a.exists() and b.exists():
        sa, sb = (json.loads(f.read_text())["settings"] for f in (a, b))
        differ = sorted(k for k in sa if sa[k] != sb[k])
        lines.append("- settings.json of the two nulls (seed, replicates, length, profile, rate, "
                     f"demography, samples, VCF): they differ in {', '.join(differ) or 'nothing'}"
                     f" (seed {sa['seed']} and {sb['seed']}, region i from seed + i)")
        lines.append("  The region's positions are not the same set: the thinned one has its "
                     "mutation rate doubled before thinning, so the stored files carry no "
                     "common position. Whether a region of the two has one ancestry is not "
                     "in any stored file either: a thinned region's locus counts follow the "
                     "panel's marker density, so the correlation below does not show it, and "
                     "under the chicken profile one seed gave one of two ancestries, by the "
                     "order in which msprime listed a split's demes.")
        done = min(len(null_files("chicken_plain", "ihs")), len(null_files("chicken_thin", "ihs")))
        same, shifted = [], []
        mats = []
        for i in range(done):
            names = [OUT / c / "null" / "sim" / f"r{i:04d}.ihs.out" for c in
                     ("chicken_plain", "chicken_thin")]
            mats.append([window_counts(next(f.parent.glob(f.name + "*windows"))) for f in names])
        for i in range(done):
            x, y = mats[i][0], mats[i][1]
            ks = sorted(set(x) & set(y))
            same.append(spearmanr([x[k] for k in ks], [y[k] for k in ks]).statistic)
            if i + 1 < done:
                z = mats[i + 1][1]
                ks = sorted(set(x) & set(z))
                shifted.append(spearmanr([x[k] for k in ks], [z[k] for k in ks]).statistic)
        if done:
            lines.append(f"- rank correlation of the windows' locus counts (all windows), plain "
                         f"region i against thinned region i: mean {np.nanmean(same):.3f} over "
                         f"{done} regions; against thinned region i + 1: mean "
                         f"{np.nanmean(shifted):.3f}")
        pa, pb = (sorted((OUT / c / "panel").glob("panel.*windows")) for c in
                  ("chicken_plain", "chicken_thin"))
        eq = [x.read_bytes() == y.read_bytes() for x, y in zip(pa, pb)]
        lines.append(f"- the panel's window files of the two cases: {sum(eq)} of {len(pa)} "
                     "byte for byte equal")
    else:
        lines.append("- not both chicken nulls are there yet")
    lines += ["", "## The two YRI nulls hold the same regions", ""]
    if all((OUT / c / "null" / "sim").exists() for c in ("yri_bp", "yri_map")):
        same, rows_same, total = 0, 0, 0
        for i in range(min(len(null_files("yri_bp", "ihs")), len(null_files("yri_map", "ihs")))):
            sims = [OUT / c / "null" / "sim" / f"r{i:04d}" for c in ("yri_bp", "yri_map")]
            rows = [json.loads(pathlib.Path(f"{x}.rows.json").read_text()) for x in sims]
            total += 1
            rows_same += int(rows[0] == rows[1])
            xs = [np.loadtxt(f"{x}.ihs.out", skiprows=1, usecols=2) for x in sims]
            same += int(len(xs[0]) == len(xs[1]) and (xs[0] == xs[1]).all())
        lines.append(f"- r*.rows.json, the simulated rows at the scan's MAF and those lost to "
                     f"missing calls, written before the scan: equal in {rows_same} of {total} "
                     "regions")
        lines.append(f"- the positions of the loci in ihs.out: the same in {same} of {total} "
                     "regions (the scans differ in how they measure distance, which skips "
                     "different loci)")
    else:
        lines.append("- not both YRI nulls are there yet")
    lines += ["", "## The pooled 1% cutoffs against what the script wrote (yri_bp)", ""]
    if (OUT / "nulls.csv").exists() and complete("yri_bp"):
        _, cut = S.table(OUT / "yri_bp" / "null" / "cutoffs.tsv")
        want = {(r[0], r[2]): r for r in cut if r[1] == "window" and r[3] == "0.01"}
        equal = bad = 0
        for r in read_csv("nulls"):
            if r["case"] != "yri_bp" or r["condition"] not in ("ihs", "nsl", "ihh12"):
                continue
            for m in MEASURES:
                w = want.get((r["condition"], m))
                mine = (f"{r[m + '_cutoff']:.6f}", f"{r[m + '_se']:.6f}")
                if w and (w[4], w[5]) == mine and int(w[6]) == r["windows"]:
                    equal += 1
                else:
                    bad += 1
                    lines.append(f"- DIFFERS {r['condition']} {m}: {mine}, cutoffs.tsv "
                                 f"{w[4:7] if w else None}")
        lines.append(f"- equal to the six decimals the script prints (cutoff, error, pool): "
                     f"{equal}; differing: {bad}")
    else:
        lines.append("- nulls.csv or the yri_bp null is not there yet")
    (OUT / "check.md").write_text("\n".join(lines) + "\n")
    print((OUT / "check.md").read_text())


# --- the genome -----------------------------------------------------------------------------------

GENOME = "yri_genome"
GENOME_NULL = "yri_bp"
AUTOSOMES = tuple(range(1, 23))


def genome(houki: str, threads: int) -> None:
    """The YRI panel on its 22 autosomes, scanned as the panel of `yri_bp`
    was on chromosome 22 and normalised as one genome with that scan's own
    options, and iHH12 a second time with --density-norm --win-rank mean."""
    d = OUT / GENOME / "panel"
    d.mkdir(parents=True, exist_ok=True)
    pop = str(E.KGP / "YRI.unrelated.txt")
    for c in AUTOSOMES:
        if not (d / f"chr{c}.settings.json").exists():
            run([houki, "--ihs", "--nsl", "--ihh12", "--no-norm", "--pop", pop,
                 E.KGP / f"YRI_CEU.chr{c}.snps.vcf.gz", "--threads", threads,
                 "--out", d / f"chr{c}"], d / f"chr{c}.scan.log")
    record = json.loads((OUT / GENOME_NULL / "panel" / "panel.settings.json").read_text())
    for stat in ("ihs", "nsl", "ihh12"):
        files = [d / f"chr{c}.{stat}.out" for c in AUTOSOMES]
        args = record["statistics"][stat]["norm_args"]
        if not any(d.glob(f"chr*.{stat}.out*.windows")):
            run([houki, "norm", f"--{stat}", "--files", *files, "--threads", threads, *args],
                d / f"norm.{stat}.log")
        dens = OUT / GENOME / "panel_density"
        if stat == "ihh12" and not any(dens.glob("chr*.ihh12.out*.windows")):
            dens.mkdir(parents=True, exist_ok=True)
            copies = [dens / f.name for f in files]
            for f, c in zip(files, copies):
                shutil.copyfile(f, c)
            run([houki, "norm", "--ihh12", "--files", *copies, "--threads", threads, *args,
                 "--density-norm", "--win-rank", "mean"], dens / "norm.log")
            for c in copies:
                c.unlink()
    print("GENOME", flush=True)


def genome_files(cond: str) -> list:
    stat = M.CONDITIONS[cond][1]
    d = OUT / GENOME / ("panel_density" if cond == "ihh12_density" else "panel")
    return sorted(d.glob(f"chr*.{stat}.out*.windows"))


def genome_job(cond: str) -> list[dict]:
    """The genome's ranked windows against the whole null of chromosome 22,
    per measure and rule at 1%: the share marked overall and in each of the
    genome's own ten groups of locus count, and the share of the genome's
    windows whose locus count is below the 1st and above the 99th percentile
    of the null's."""
    stat = M.CONDITIONS[cond][1]
    parts = regions(GENOME_NULL, cond)
    files = genome_files(cond)
    if len(files) != len(AUTOSOMES):
        raise SystemExit(f"{GENOME} {cond}: {len(files)} window files")
    chroms = M.read_regions(files, stat)
    tn, n = M.pooled(parts, "n"), M.pooled(chroms, "n")
    lo, hi = np.quantile(tn, 0.01), np.quantile(tn, 0.99)
    g = M.tenth_of(n, M.tenth_bounds(n))
    rows = []
    for m in ("mean_score", "extreme_share"):
        tv, v = M.pooled(parts, m), M.pooled(chroms, m)
        rank1 = np.zeros(len(v), bool)
        for b in range(QBINS):
            here = g == b
            if here.any():
                rank1[here] = v[here] > W.houki_quantile(np.sort(v[here]).tolist(), 0.99)
        for rule in RULES:
            marks, fb = rule_marks(rule, tn, tv, n, v, (0.01,))
            marks = marks[0.01]
            rows.append({"case": GENOME, "null": GENOME_NULL, "condition": cond, "measure": m,
                         "rule": rule, "windows": len(v),
                         "below": float((n < lo).mean()), "above": float((n > hi).mean()),
                         "fallback": fb,
                         "rank1": int(rank1.sum()), "rank1_marked": int((rank1 & marks).sum()),
                         **shares(marks, g)})
    return rows


def genome_table(jobs: int) -> None:
    rows = [r for part in pool(genome_job, list(POP_CONDITIONS), jobs) for r in part]
    body, last = [], None
    for r in rows:
        if r["measure"] != "mean_score":
            continue
        first = r["condition"] != last
        last = r["condition"]
        body.append([M.CONDITIONS[r["condition"]][0] if first else "",
                     f"{r['windows']:,}" if first else "",
                     f"{100 * r['below']:.1f}" if first else "",
                     f"{100 * r['above']:.1f}" if first else "",
                     RLABEL[r["rule"]], f"{100 * r['overall']:.2f}",
                     *(f"{100 * r[f't{t}']:.2f}" for t in range(QBINS)),
                     f"{r['rank1_marked']} of {r['rank1']}"])
    write("genome", ["statistic", "windows", "below, %", "above, %", "rule", "marked, %",
                     *(f"t{t}" for t in range(QBINS)), "rank 1 marked"], body, rows)


def main(argv: list[str]) -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("genome")
    p.add_argument("houki")
    p.add_argument("--threads", type=int, default=8)
    p = sub.add_parser("genome-table")
    p.add_argument("--jobs", type=int, default=8)
    for name in ("null", "density"):
        p = sub.add_parser(name)
        p.add_argument("name", choices=sorted(cases()))
        p.add_argument("houki")
        p.add_argument("--threads", type=int, default=8)
    for name in ("heldout", "nulls", "panels", "detection"):
        p = sub.add_parser(name)
        p.add_argument("--jobs", type=int, default=8)
    for name in ("works", "tables", "thin", "unphased", "check"):
        sub.add_parser(name)
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.cmd == "null":
        null(a.name, a.houki, a.threads)
    elif a.cmd == "genome":
        genome(a.houki, a.threads)
    elif a.cmd == "genome-table":
        genome_table(a.jobs)
    elif a.cmd == "density":
        density(a.name, a.houki, a.threads)
    elif a.cmd in ("heldout", "nulls", "panels", "detection"):
        {"heldout": heldout, "nulls": nulls, "panels": panels, "detection": detection}[a.cmd](
            a.jobs)
    else:
        {"works": works, "tables": tables, "thin": thin, "unphased": unphased,
         "check": check}[a.cmd]()


if __name__ == "__main__":
    main(sys.argv[1:])
