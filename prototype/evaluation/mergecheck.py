"""Check of research.md 3.17: the integral over all haplotypes (K = 1) against
K = 2 on recombination maps, with intervals and the `max` score.

It reruns `merge.py --rmaps` for K = 1 and 2 on replicate numbers shifted by
100,000 (new ancestry seeds, mutation seeds and map segments) and compares the
two K by a paired bootstrap that recomputes the threshold.

    python -I prototype/evaluation/mergecheck.py check <houki>
    python -I prototype/evaluation/mergecheck.py run [--root DIR] [--jobs 8]
    python -I prototype/evaluation/mergecheck.py table [--root DIR]

`run` writes the chunks under <root>/n100 (default
bench/results/power1226/checks/a, large and not in git); `table` reads them and
prints the two tables of region scores `frac2` and `max`.
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import merge as Me  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

OFFSET = 100_000
NEUTRAL, SWEEP = 500, 200
BOOT = 2000
ROOT = pathlib.Path("bench/results/power1226/checks/a")
_simulate = S.simulate


def shifted(sc, rep):
    return _simulate(sc, rep + OFFSET)


def patch():
    """K = 1 and 2 only, and fresh replicate numbers."""
    Me.KS = (1, 2)
    S.simulate = shifted


def tables(root: pathlib.Path, n: int = 100) -> str:
    patch()
    (_, null_sc, judged), = Me.rmap_sets(n)
    null = Me.load(root, null_sc)
    mean, sd = np.nanmean(null["c.ihh1k"], 0), np.nanstd(null["c.ihh1k"], 0, ddof=1)
    nr = Me.region_scores(null, NEUTRAL, mean, sd)
    sw = {lab: Me.region_scores(Me.load(root, sc), NEUTRAL if sc.is_neutral else SWEEP, mean, sd)
          for lab, sc in judged}
    rng = np.random.default_rng(1)
    inull = rng.integers(0, NEUTRAL, (BOOT, NEUTRAL))
    iset = {lab: rng.integers(0, len(sw[lab][("iHH1K", "max")]), (BOOT, len(sw[lab][("iHH1K", "max")])))
            for lab in sw}
    out = []
    for reg in ("frac2", "max"):
        key = ("iHH1K", reg)
        thr = np.quantile(nr[key], 0.99, axis=0)
        bthr = np.stack([np.quantile(nr[key][:, j][inull], 0.99, axis=1) for j in range(2)], 1)
        point, boot = {}, {}
        for lab in sw:
            x = sw[lab][key]
            point[lab] = (x > thr).mean(0)
            boot[lab] = np.stack([(x[:, j][iset[lab]] > bthr[:, j:j + 1]).mean(1) for j in range(2)], 1)
        out.append(f"\n## region score {reg}  (threshold K1 {thr[0]:.3f}, K2 {thr[1]:.3f}; "
                   f"null share above: {np.mean(nr[key] > thr, 0)})")
        out.append("| set | K = 1 | K = 2 | K1 - K2 | 95% interval |\n|---|---|---|---|---|")

        def row(name, labs):
            p = np.mean([point[l] for l in labs], 0)
            b = np.mean([boot[l] for l in labs], 0)
            lo, hi = np.quantile(b[:, 0] - b[:, 1], [0.025, 0.975])
            out.append(f"| {name} | {p[0]:.3f} | {p[1]:.3f} | {p[0] - p[1]:+.3f} | {lo:+.3f} to {hi:+.3f} |")
        for lab in sw:
            row(lab, [lab])
        for m in ("dmid", "dhi"):
            row(f"mean of seven, {m}", [l for l in sw if l.endswith(", " + m)])
        row("mean of fourteen", [l for l in sw if not l.startswith("neutral")])
    return "\n".join(out) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("check")
    p.add_argument("houki")
    for name in ("run", "table"):
        p = sub.add_parser(name)
        p.add_argument("--root", type=pathlib.Path, default=ROOT)
        p.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args(argv)
    mp.set_start_method("fork", force=True)
    if a.cmd == "check":
        Me.KS = (1, 2, 3)
        _, null, sweeps = Me.sets(100)[0]
        for sc in (null, sweeps[1][1], sweeps[-1][1]):
            print(sc.name, Me.check(a.houki, sc, 0))
    elif a.cmd == "run":
        patch()
        Me.run(a.root / "n100", 100, NEUTRAL, SWEEP, a.jobs, 5, True)
    else:
        print(tables(a.root / "n100"), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
