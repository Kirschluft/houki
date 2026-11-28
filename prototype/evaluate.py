#!/usr/bin/env python3
"""The simulation study of docs/research.md: scenarios, runs, metrics, reports.

    .venv/bin/python -I prototype/evaluate.py list [--slim | --errors]
    nix develop --command .venv/bin/python -I prototype/evaluate.py slim [--jobs N]
    .venv/bin/python -I prototype/evaluate.py run [--match SUBSTR] [--jobs N]
    .venv/bin/python -I prototype/evaluate.py score [--match SUBSTR]
    nix develop --command .venv/bin/python -I prototype/evaluate.py work
    .venv/bin/python -I prototype/evaluate.py plot
    .venv/bin/python -I prototype/evaluate.py report
    .venv/bin/python -I prototype/evaluate.py tshr
    .venv/bin/python -I prototype/evaluate.py analyse {trough,bottleneck,unphased,ihh12}

The whole pipeline in order: `make eval` (msprime) and `make eval-slim` (SLiM).

`slim` runs the forward simulations of the SLiM scenarios into
bench/results/stats/slim/ (prototype/evaluation/slim.py; SLiM from the devshell);
`--slim` makes list, run and score work on those scenarios instead of the
msprime ones; `--errors` likewise on the error-injection scenarios
(prototype/evaluation/errors.py). `run` simulates every replicate and runs every reference statistic on it with
a counters build of houki, into bench/results/stats/raw/ (resumable; see
prototype/evaluation/run.py for the layout). `score` normalises from each null and
writes power, AUC, localisation and false peaks to bench/results/stats/
metrics.csv (prototype/evaluation/metrics.py). `work` measures each statistic's
instructions with callgrind on neutral replicates and averages the counters of
every scenario (prototype/evaluation/work.py; valgrind from the devshell). Build the
binary first:

    cargo build --release --features counters --target-dir target/counters
"""

import argparse
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "prototype"))

from evaluation import analyses as A  # noqa: E402
from evaluation import metrics as M  # noqa: E402
from evaluation import plot as P  # noqa: E402
from evaluation import report as RP  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402
from evaluation import slim as SL  # noqa: E402
from evaluation import tshr as T  # noqa: E402
from evaluation import work as W  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    ls = sub.add_parser("list", help="the scenarios")
    ls.add_argument("--match", default="", help="only names containing this")
    ls.add_argument("--slim", action="store_true", help="the SLiM scenarios (research.md 2.3)")
    ls.add_argument("--errors", action="store_true", help="the error-injection scenarios (research.md 3.6)")
    ls.add_argument("--cutoffs", action="store_true", help="the EHH cutoff sweep (research.md 3.7)")
    ls.add_argument("--cutoffs-dom", action="store_true", help="the cutoffs on the SLiM dom scenarios (research.md 3.7)")
    ls.add_argument("--cutoffs-bottleneck", action="store_true", help="the cutoffs on the msprime bottleneck scenarios (research.md 3.7)")
    ls.add_argument("--thinning", action="store_true", help="marker thinning on the constant-size scenarios (research.md 3.9)")
    ls.add_argument("--rmaps", action="store_true", help="recombination maps, research.md 3.14 (prototype/evaluation/recomb.py scores them)")
    ls.add_argument("--gmap", default="", choices=("", *S.GMAPS), help="with --rmaps: houki --map (research.md 3.15)")

    ls.add_argument("--exp", default="", choices=("", *S.EXPERIMENTS),
                    help="a recommendations experiment (research.md 3.19-3.26)")

    sl = sub.add_parser("slim", help="forward simulations of the SLiM scenarios")
    sl.add_argument("--match", default="", help="only scenarios whose name contains this")
    sl.add_argument("--neutral-reps", type=int, default=1000)
    sl.add_argument("--sweep-reps", type=int, default=500)
    sl.add_argument("--jobs", type=int, default=64)
    sl.add_argument("--slim-bin", default="slim")
    sl.add_argument("--exp", default="", choices=("", "x3", "x7"),
                    help="x3: the XP models with flanks; x7: xp on the recombination maps")
    sl.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")

    rn = sub.add_parser("run", help="simulate and scan every replicate")
    rn.add_argument("--match", default="", help="only scenarios whose name contains this")
    rn.add_argument("--slim", action="store_true", help="the SLiM scenarios (run `slim` first)")
    rn.add_argument("--errors", action="store_true", help="the error-injection scenarios (research.md 3.6)")
    rn.add_argument("--cutoffs", action="store_true", help="the EHH cutoff sweep (research.md 3.7)")
    rn.add_argument("--cutoffs-dom", action="store_true", help="the cutoffs on the SLiM dom scenarios (research.md 3.7)")
    rn.add_argument("--cutoffs-bottleneck", action="store_true", help="the cutoffs on the msprime bottleneck scenarios (research.md 3.7)")
    rn.add_argument("--thinning", action="store_true", help="marker thinning on the constant-size scenarios (research.md 3.9)")
    rn.add_argument("--rmaps", action="store_true", help="recombination maps, research.md 3.14 (prototype/evaluation/recomb.py scores them)")
    rn.add_argument("--gmap", default="", choices=("", *S.GMAPS),
                    help="with --rmaps: houki --map (research.md 3.15), the true map (t) or read every 1 Mb (s)")
    rn.add_argument("--neutral-reps", type=int, default=None,
                    help="default 2000 (msprime), 1000 (--slim: the forward runs there are; --errors)")
    rn.add_argument("--sweep-reps", type=int, default=500)
    rn.add_argument("--chunk", type=int, default=100, help="replicates per job")
    rn.add_argument("--jobs", type=int, default=64)
    rn.add_argument("--bin", default=str(ROOT / "target/counters/release/houki"))
    rn.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")
    rn.add_argument("--force", action="store_true", help="mix results of another binary")

    rn.add_argument("--exp", default="", choices=("", *S.EXPERIMENTS),
                    help="a recommendations experiment (research.md 3.19-3.26)")

    sc_ = sub.add_parser("score", help="metrics from the stored arrays")
    sc_.add_argument("--match", default="", help="only (demography, rates, size) whose null name contains this")
    sc_.add_argument("--jobs", type=int, default=8)
    sc_.add_argument("--slim", action="store_true", help="the SLiM scenarios: metrics_slim.csv")
    sc_.add_argument("--errors", action="store_true", help="the error scenarios: metrics_errors.csv")
    sc_.add_argument("--cutoffs", action="store_true", help="the cutoff sweep: metrics_w0.csv")
    sc_.add_argument("--cutoffs-dom", action="store_true", help="metrics_w0dom.csv")
    sc_.add_argument("--cutoffs-bottleneck", action="store_true", help="metrics_w0bn.csv")
    sc_.add_argument("--thinning", action="store_true", help="metrics_r3.csv")
    sc_.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")

    sc_.add_argument("--exp", default="", choices=("", *S.EXPERIMENTS),
                    help="a recommendations experiment (research.md 3.19-3.26)")

    wk = sub.add_parser("work", help="instructions (callgrind) and counters per statistic")
    wk.add_argument("--jobs", type=int, default=32)
    wk.add_argument("--reps", type=int, default=W.REPS, help="neutral replicates per combination")
    wk.add_argument("--valgrind", default="valgrind")
    wk.add_argument("--bin", default=str(ROOT / "target/counters/release/houki"))
    wk.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")

    pl = sub.add_parser("plot", help="power versus work (needs score and work first)")
    pl.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")

    rp = sub.add_parser("report", help="markdown tables from metrics.csv")
    rp.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")
    rp.add_argument("--slim", action="store_true", help="metrics_slim.csv -> report_slim.md")
    rp.add_argument("--errors", action="store_true", help="metrics_errors.csv -> report_errors.md")
    rp.add_argument("--cutoffs", action="store_true", help="metrics_w0.csv -> report_w0.md")
    rp.add_argument("--cutoffs-dom", action="store_true", help="metrics_w0dom.csv -> report_w0dom.md")
    rp.add_argument("--cutoffs-bottleneck", action="store_true", help="metrics_w0bn.csv -> report_w0bn.md")
    rp.add_argument("--thinning", action="store_true", help="metrics_r3.csv -> report_r3.md")

    rp.add_argument("--exp", default="", choices=("", *S.EXPERIMENTS),
                    help="a recommendations experiment (research.md 3.19-3.26)")

    ts_ = sub.add_parser("tshr", help="the chicken genome around TSHR, research.md 3.10 (GRCg6a)")
    ts_.add_argument("--vcf", type=pathlib.Path, default=ROOT / "data/bench/real.vcf.gz")
    ts_.add_argument("--bin", default=str(ROOT / "target/release/houki"))
    ts_.add_argument("--threads", type=int, default=16)
    ts_.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results")

    an = sub.add_parser("analyse", help="an analysis quoted in docs/research.md")
    an.add_argument("name", choices=sorted(A.ANALYSES))
    an.add_argument("--root", type=pathlib.Path, default=ROOT / "bench/results/stats")

    a = ap.parse_args()
    if a.cmd == "tshr":
        T.report(a.root, a.bin, a.vcf, a.threads)
        return 0
    if a.cmd == "analyse":
        A.ANALYSES[a.name](a.root)
        return 0
    if a.cmd == "report" and a.exp:
        print(RP.report_rec(a.root, a.exp))
        return 0
    if a.cmd == "report":
        print(RP.report_slim(a.root) if a.slim else RP.report_errors(a.root) if a.errors
              else RP.report_cutoffs_dom(a.root) if a.cutoffs_dom
              else RP.report_cutoffs_bottleneck(a.root) if a.cutoffs_bottleneck
              else RP.report_thinning(a.root) if a.thinning
              else RP.report_cutoffs(a.root) if a.cutoffs else RP.report(a.root))
        return 0
    if a.cmd == "plot":
        print(P.plot(a.root))
        return 0
    if a.cmd == "work":
        print(W.counters_all(a.root, a.jobs))
        print(W.measure_all(a.valgrind, a.bin, a.root, a.jobs, a.reps))
        return 0
    if a.cmd == "score":
        print(M.evaluate(a.root, a.jobs, a.match, a.slim, a.errors, a.cutoffs, a.cutoffs_dom, a.cutoffs_bottleneck, a.thinning,
                         a.exp))
        return 0
    if a.cmd == "slim":
        grid = ([sc for sc in S.EXPERIMENTS[a.exp]() if sc.is_slim and not sc.opts and sc.cutoff is None]
                if a.exp else S.slim_grid())
        scs = [sc for sc in grid if a.match in sc.name]
        return SL.run_all(a.slim_bin, scs, a.root, a.neutral_reps, a.sweep_reps, a.jobs)
    scs = [sc for sc in S.pool(a.slim, a.errors, a.cutoffs, a.cutoffs_dom, a.cutoffs_bottleneck, a.thinning, a.rmaps, a.gmap,
                               a.exp) if a.match in sc.name]
    if a.cmd == "list":
        for sc in scs:
            print(sc.name)
        print(f"{len(scs)} scenarios", file=sys.stderr)
        return 0
    if not scs:
        sys.exit(f"no scenario matches {a.match!r}")
    if a.exp:  # per scenario: 1,000 neutral for SLiM, 2,000 for msprime (run.plan)
        return R.run(a.bin, scs, a.root, a.neutral_reps, a.sweep_reps, a.chunk, a.jobs, a.force)
    neutral = a.neutral_reps or (1000 if a.slim or a.errors or a.cutoffs or a.cutoffs_dom or a.cutoffs_bottleneck or a.thinning else 2000)  # --rmaps: 2000
    return R.run(a.bin, scs, a.root, neutral, a.sweep_reps, a.chunk, a.jobs, a.force)


if __name__ == "__main__":
    sys.exit(main())
