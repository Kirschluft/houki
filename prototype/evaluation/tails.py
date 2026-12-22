"""The tails of normalised scores against a standard normal's, and what the
normal p-values (`--p-value`, `--p-adjust`) make of them (research.md 3.44).

For one set of normalised scores: the share of loci with |z| >= 2, 3 and 4
(z >= for iHH12, whose top tail alone is extreme), each over the share a
standard normal has there, and the loci whose normal p-value passes 5% after
Bonferroni and after Benjamini-Hochberg over the loci of the set.

`stored`: the neutral sets of the chicken grids (e27.py, their roots under
bench/results/e27), each normalised over its own loci as `houki norm` does.
`genome`: the YRI and CEU genomes of simnull.py and its simulated ones
(bench/results/simnull/genome), each genome normalised over its loci.
`empirical`: on those genomes, p-values from a simulated null instead.
`real`: `.norm` files of one statistic, as houki wrote them.

Run: `python -m prototype.evaluation.tails stored bench/results/e27 --out <dir>`
     `python -m prototype.evaluation.tails genome bench/results/simnull/genome --out <dir>`
     `python -m prototype.evaluation.tails empirical bench/results/simnull/genome --out <dir>`
     `python -m prototype.evaluation.tails real <label> <files>.norm --out <dir>`
"""

from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

from . import metrics as M

LEVELS = (2, 3, 4)
ALPHA = 0.05
ONE_SIDED = ("ihh12",)
XP = ("xpehh", "xpnsl", "rsb", "uxpehh", "uxpnsl", "ursb")


def upper(z: float) -> float:
    """P(Z >= z) for a standard normal."""
    return 0.5 * math.erfc(z / math.sqrt(2))


def expected(level: float, one_sided: bool) -> float:
    return upper(level) * (1 if one_sided else 2)


def p_values(z: np.ndarray, one_sided: bool) -> np.ndarray:
    """Normal p-values as houki's `--p-value right` (one-sided) and
    `two-sided` give them."""
    from scipy.special import erfc

    if one_sided:
        return 0.5 * erfc(z / math.sqrt(2))
    return np.minimum(1.0, erfc(np.abs(z) / math.sqrt(2)))


def bh_count(p: np.ndarray, alpha: float) -> int:
    """Loci whose Benjamini-Hochberg adjusted p-value is at most alpha: the
    largest k with p_(k) <= alpha k / m."""
    s = np.sort(p)
    ok = np.flatnonzero(s <= alpha * np.arange(1, len(s) + 1) / len(s))
    return int(ok[-1] + 1) if len(ok) else 0


def tails(z: np.ndarray, one_sided: bool) -> dict:
    """`z` are the normalised scores of one set, NaN where a locus was not
    normalised."""
    z = z[np.isfinite(z)]
    a = z if one_sided else np.abs(z)
    p = p_values(z, one_sided)
    row = {"loci": len(z)}
    for level in LEVELS:
        row[f"share {level}"] = float((a >= level).mean())
        row[f"ratio {level}"] = float((a >= level).mean() / expected(level, one_sided))
    row["bonferroni"] = int((p <= ALPHA / len(z)).sum())
    row["bh"] = bh_count(p, ALPHA)
    row["bh per million"] = row["bh"] / len(z) * 1e6
    return row


def summary(rows: list[dict]) -> dict:
    """Median and range of each measure over sets."""
    out = {"sets": len(rows), "loci": int(np.median([r["loci"] for r in rows]))}
    for key in rows[0]:
        if key == "loci":
            continue
        v = np.array([r[key] for r in rows], dtype=float)
        out[key] = float(np.median(v))
        out[f"{key} lo"], out[f"{key} hi"] = float(v.min()), float(v.max())
    return out


# --- the stored chicken nulls ---------------------------------------------------


def stored(root: pathlib.Path) -> list[dict]:
    from .chicken import e27 as E

    grids = (("village", "village, msprime", E.village_cells),
             ("village_slim", "village, SLiM", E.village_slim_cells),
             ("village_xp", "village and junglefowl, SLiM", E.village_xp_shared_cells),
             ("linepilot", "line", E.linepilot_cells))
    stats = ("ihs", "nsl", "ihh12", "uihs", "unsl") + XP
    rows = []
    for sub, label, make in grids:
        per = {}
        for c in make():
            if not c.neutral or (sub == "linepilot" and c.k not in (10, 15)):
                continue
            d = E.load(root / sub, c)
            for st in stats:
                if st not in d:
                    continue
                f = M.freq(d[st], c.n_hap)
                z = M.Bins(f, d[st]["score"], st in M.FREQ_BINNED).normalise(f, d[st]["score"])
                per.setdefault(st, []).append(tails(z, st in ONE_SIDED))
        for st, sets in sorted(per.items(), key=lambda kv: stats.index(kv[0])):
            rows.append({"grid": label, "statistic": st, **summary(sets)})
    return rows


# --- the human genomes ----------------------------------------------------------


def genome(root: pathlib.Path) -> list[dict]:
    from . import simnull as S

    cs = tuple(sorted(int(p.stem[3:]) for p in (root / "real").glob("chr*.npz")))
    conds = [c for g in S.GROUPS.values() for c in g if (root / c).is_dir()]
    rows = []
    for pop, n_hap in (("YRI", 2 * S.N_YRI), ("CEU", 2 * S.N_CEU)):
        for st in S.STATS:
            def one(sets):
                per = S.zscores(sets, f"{pop}.alt", st, n_hap)
                return tails(np.concatenate([z for _, z in per]), st in ONE_SIDED)

            real = [dict(np.load(root / "real" / f"chr{c}.npz")) for c in cs]
            rows.append({"panel": pop, "statistic": st, "genome": "real", **summary([one(real)])})
            for cond in conds:
                reps = sorted({p.stem.split(".")[1] for p in (root / cond).glob("chr*.r*.npz")})
                sets = []
                for r in reps:
                    g = [dict(np.load(root / cond / f"chr{c}.{r}.npz")) for c in cs
                         if (root / cond / f"chr{c}.{r}.npz").exists()]
                    g = [s for s in g if f"{pop}.alt.{st}.pos" in s]
                    if len(g) == len(cs):
                        sets.append(one(g))
                if sets:
                    rows.append({"panel": pop, "statistic": st, "genome": cond, **summary(sets)})
    return rows


def empirical_p(a: np.ndarray, null: np.ndarray) -> np.ndarray:
    """The p-value of each of `a` among the sorted `null`: the share of the
    null at or above it, counting the score itself, (1 + k) / (1 + n)."""
    k = len(null) - np.searchsorted(null, a, "left")
    return (1.0 + k) / (1.0 + len(null))


def empirical(root: pathlib.Path) -> list[dict]:
    """Per-locus p-values from a simulated null in place of the normal's:
    the first simulated genome of a condition is the null, each normalised
    over its own loci, and Benjamini-Hochberg at 5% is counted on the real
    genome and on the other simulated genomes of every condition, beside
    the count from the normal p-values."""
    from . import simnull as S

    cs = tuple(sorted(int(p.stem[3:]) for p in (root / "real").glob("chr*.npz")))
    conds = [c for g in S.GROUPS.values() for c in g if (root / c).is_dir()]

    def load(cond, rep):
        return [dict(np.load(root / cond / f"chr{c}.{rep}.npz")) for c in cs]

    rows = []
    for pop, n_hap in (("YRI", 2 * S.N_YRI), ("CEU", 2 * S.N_CEU)):
        for st in S.STATS:
            def scores(sets):
                return np.concatenate([z for _, z in S.zscores(sets, f"{pop}.alt", st, n_hap)])

            tests = [("real", "", scores([dict(np.load(root / "real" / f"chr{c}.npz")) for c in cs]))]
            tests += [(cond, rep, scores(load(cond, rep))) for cond in conds for rep in ("r01", "r02")]
            for null_cond in conds:
                null = np.sort(scores(load(null_cond, "r00")))
                for cond, rep, a in tests:
                    # zscores gives |z|, and z for iHH12: the tail is the upper one.
                    normal = p_values(a, True) * (1 if st in ONE_SIDED else 2)
                    rows.append({"panel": pop, "statistic": st, "null": null_cond, "genome": cond,
                                 "replicate": rep, "loci": len(a), "null loci": len(null),
                                 "bh normal": bh_count(np.minimum(normal, 1.0), ALPHA),
                                 "bh empirical": bh_count(empirical_p(a, null), ALPHA),
                                 "beyond null 0.1%": float((a >= np.quantile(null, 0.999)).mean()),
                                 "beyond null 0.01%": float((a >= np.quantile(null, 0.9999)).mean())})
    return rows


# --- houki's normalised files -----------------------------------------------------


def read_norm(paths: list[pathlib.Path]) -> tuple[str, np.ndarray]:
    """The statistic and the normalised scores of houki's `.norm` files."""
    z, name = [], None
    for path in paths:
        with open(path) as f:
            head = f.readline().rstrip("\n").split("\t")
            col = [i for i, h in enumerate(head) if h.startswith("norm")]
            assert len(col) == 1, (path, head)
            assert name in (None, head[col[0]]), (path, name, head[col[0]])
            name = head[col[0]]
            z.extend(float(line.split("\t")[col[0]]) for line in f)
    return name.removeprefix("norm_"), np.array(z)


def real(label: str, paths: list[pathlib.Path]) -> list[dict]:
    st, z = read_norm(paths)
    return [{"panel": label, "statistic": st, "files": len(paths), **tails(z, st in ONE_SIDED)}]


def fmt(rows: list[dict]) -> str:
    cols = list(rows[0])
    def cell(v):
        return f"{v:.6g}" if isinstance(v, float) else str(v)
    return "\n".join(["\t".join(cols)] + ["\t".join(cell(r.get(c, "")) for c in cols) for r in rows]) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("stored", "genome", "empirical"):
        p = sub.add_parser(name)
        p.add_argument("root", type=pathlib.Path)
        p.add_argument("--out", type=pathlib.Path)
    r = sub.add_parser("real")
    r.add_argument("label")
    r.add_argument("norm", type=pathlib.Path, nargs="+")
    r.add_argument("--out", type=pathlib.Path)
    a = ap.parse_args(argv)
    rows = (stored(a.root) if a.cmd == "stored" else genome(a.root) if a.cmd == "genome"
            else empirical(a.root) if a.cmd == "empirical" else real(a.label, a.norm))
    t = fmt(rows)
    if a.out:
        a.out.mkdir(parents=True, exist_ok=True)
        name = a.cmd if a.cmd != "real" else f"real_{a.label}_{rows[0]['statistic']}"
        (a.out / f"{name}.tsv").write_text(t)
    print(t)
    return 0


if __name__ == "__main__":
    sys.exit(main())
