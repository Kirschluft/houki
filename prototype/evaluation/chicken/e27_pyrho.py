#!/usr/bin/env python3
"""The Bonn Ixworth panel's fine-scale recombination map from LD with pyrho
(Spence and Song 2019), under the flock's history (docs/research.md
3.36, 3.37), and the same for two of the paper's comparison populations as a
check of the method.

    python3 -m prototype.evaluation.chicken.e27_pyrho [--pop POP] sizes
    python3 -m prototype.evaluation.chicken.e27_pyrho [--pop POP] table OUT THREADS
    python3 -m prototype.evaluation.chicken.e27_pyrho [--pop POP] hyperparam OUT THREADS [PENALTIES WINDOWS NAME]
    python3 -m prototype.evaluation.chicken.e27_pyrho [--pop POP] optimize OUT VCF WINDOW PENALTY THREADS [CHROM ...]
    python3 -m prototype.evaluation.chicken.e27_pyrho houki OUT SPAN MAP

POP is ixworth (the default), broiler_a or rjf (POPS).

pyrho runs as `nix run .#pyrho` (flake.nix). pyrho models one panmictic
population with piecewise-constant sizes; the flock's history has a cross of
four strains. Its sizes here are the history's inverse instantaneous
coalescence rate (IICR) for two Bonn haplotypes, from msprime's model of the
same history (Bonn, the strains, the breed, then DOM's history from the demes
file), taken at the middle of each of its epochs (POPS). Mutations at its rate
(mu x IX_C). The table is for the panel's 98 haplotypes, --approx with a Moran
population of 98 (pyrho's recommendation).

sizes prints the epochs; table writes OUT/table.hdf; hyperparam simulates
under the same sizes (pyrho's own simulations, its HapMap-shaped maps) and
writes OUT/hyperparam.tsv (or OUT/NAME.tsv on a grid of comma-separated
block penalties and window sizes; pyrho's own grid by default); optimize splits VCF by chromosome (bcftools)
and writes OUT/<chrom>.rmap (pyrho's start, end, r per bp); houki writes
houki's map (CHR ID CM BP) for the chromosomes of SPAN, cM summed from
pyrho's rates, one point per pyrho interval.

The comparison populations (data/<pop>.filtered.vcf.gz, filtered like the
panel, phased the same way with Beagle 5.5): broiler_a (20 birds) under
a commercial line's history (a breed of BREED_N for BREED_T generations
from DOM, then a line of 200 for 50 generations, as IX_LINE_NULL), rjf (25 red
junglefowl) under GGS's lineage of the demes graph with its gene flow. Each
one's mutation scale is its pi over the model's expected pi at mu: pi from the
sum of 2pq n/(n-1) over biallelic SNPs of GGA1-5 relative to the panel's
(ixworth 2.14142e6, broiler_a 2.23193e6, rjf 2.66160e6; 2026-12-14),
times IX_PI.
"""

import dataclasses

import pathlib
import subprocess
import sys

import numpy as np

from . import e27 as E

OLD = (1_000, 3_000, 6_000, 10_000, 20_000, 30_000, 100_000, 300_000, 1_000_000)
SUM_2PQ_IX = 2.14142e6


@dataclasses.dataclass(frozen=True)
class Pop:
    n_hap: int
    deme: str  # the demography's population the samples come from
    epochs: tuple[int, ...]  # breakpoints, generations ago
    sum_2pq: float  # GGA1-5, for the mutation scale (None: IX_C)


POPS = {
    # Bonn, the strains (four steps), the breed, then DOM's history.
    "ixworth": Pop(E.IX_N, "bonn", (4, 8, 12, 16, 20, 90) + OLD, 0.0),
    # The line, the breed, then DOM's history.
    "broiler_a": Pop(40, "line", (10, 25, 50, 100, 175, 250) + OLD, 2.23193e6),
    "rjf": Pop(50, "GGS", (100, 300) + OLD, 2.66160e6),
}
POP = "ixworth"
LINE_N, LINE_T = E.IX_LINE_NULL


def P() -> Pop:
    return POPS[POP]


def demography():
    """msprime's model of the population POP: the flock's (as test_e27's check
    of the forward run) with DOM's history behind the breed, the commercial
    line, or the demes graph."""
    import msprime

    if POP == "rjf":
        return msprime.Demography.from_demes(E._graph())
    if POP == "broiler_a":
        dem = msprime.Demography()
        dem.add_population(name="line", initial_size=LINE_N)
        dem.add_population(name="breed", initial_size=E.BREED_N, initially_active=False)
        dem.add_population(name="DOM", initial_size=1, initially_active=False)
        dem.add_population(name="GGS", initial_size=1)
        E.dom_ggs_history(dem, "DOM", "GGS", 0.0, 1)
        dem.add_population_split(time=LINE_T, derived=["line"], ancestral="breed")
        dem.add_population_split(time=LINE_T + E.BREED_T, derived=["breed"], ancestral="DOM")
        dem.sort_events()
        return dem

    dem = msprime.Demography()
    dem.add_population(name="bonn", initial_size=E.IX_N2)
    strains = [f"S{i}" for i in range(4)]
    for name in strains:
        dem.add_population(name=name, initial_size=E.IX_NS, initially_active=False)
    dem.add_population(name="breed", initial_size=E.IX_NB, initially_active=False)
    dem.add_population(name="DOM", initial_size=1, initially_active=False)
    dem.add_population(name="GGS", initial_size=1)
    E.dom_ggs_history(dem, "DOM", "GGS", 0.0, 1)
    dem.add_admixture(time=E.IX_T_X, derived="bonn", ancestral=strains, proportions=[0.25] * 4)
    dem.add_population_split(time=E.IX_T_SPLIT, derived=strains, ancestral="breed")
    dem.add_population_split(time=E.IX_T, derived=["breed"], ancestral="DOM")
    dem.sort_events()
    return dem


def sizes() -> list[float]:
    """The model's IICR (diploid size) for two of its sampled haplotypes at
    the middle of each epoch: the present one first, then one per
    breakpoint of the epochs."""
    import warnings

    ep = P().epochs
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dd = demography().debug()
        edges = (0.0, *ep, ep[-1] * 3)
        mids = [(a + b) / 2 for a, b in zip(edges[:-1], edges[1:])]
        rate, _ = dd.coalescence_rate_trajectory(np.array(mids), {P().deme: 2})
    return [float(1 / (2 * r)) for r in rate]


def mu() -> float:
    """The flock's rate (mu x IX_C), or mu times the population's pi over the
    model's expected pi at mu (2 mu E[T2])."""
    if POP == "ixworth":
        return E.MU_CHICKEN * E.IX_C
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t2 = demography().debug().mean_coalescence_time({P().deme: 2})
    pi = E.IX_PI * P().sum_2pq / SUM_2PQ_IX
    return pi / (2 * t2)


def size_args() -> list[str]:
    return ["--popsizes", ",".join(f"{x:.1f}" for x in sizes()),
            "--epochtimes", ",".join(str(t) for t in P().epochs)]


def pyrho(*args: str) -> None:
    subprocess.run(["nix", "run", ".#pyrho", "--", *args], check=True)


def table(out: pathlib.Path, threads: int) -> None:
    out.mkdir(parents=True, exist_ok=True)
    pyrho("make_table", "--samplesize", str(P().n_hap), "--approx", "--moran_pop_size", str(P().n_hap),
          "--numthreads", str(threads), "--mu", f"{mu():.4e}", "--outfile", str(out / "table.hdf"), *size_args())


def hyperparam(out: pathlib.Path, threads: int, grid: list[str]) -> None:
    name, extra = "hyperparam", []
    if grid:
        name, extra = grid[2], ["--blockpenalty", grid[0], "--windowsize", grid[1]]
    pyrho("hyperparam", "--samplesize", str(P().n_hap), "--tablefile", str(out / "table.hdf"), "--mu", f"{mu():.4e}",
          "--ploidy", "1", "--numthreads", str(threads), "--outfile", str(out / f"{name}.tsv"), *extra, *size_args())


def optimize(out: pathlib.Path, vcf: str, window: int, penalty: float, threads: int, chroms: list[str]) -> None:
    if not chroms:
        q = subprocess.run(["bcftools", "index", "-s", vcf], capture_output=True, text=True, check=True)
        chroms = [ln.split("\t")[0] for ln in q.stdout.splitlines()]
    for c in chroms:
        rmap = out / f"{c}.rmap"
        if rmap.exists():
            continue
        one = out / f"{c}.vcf.gz"
        subprocess.run(["bcftools", "view", "-r", c, "-m2", "-M2", "-v", "snps", vcf, "-Oz", "-o", str(one)],
                       check=True)
        tmp = rmap.with_suffix(".tmp")
        pyrho("optimize", "--vcffile", str(one), "--windowsize", str(window), "--blockpenalty", str(penalty),
              "--tablefile", str(out / "table.hdf"), "--ploidy", "1", "--outfile", str(tmp),
              "--numthreads", str(threads))
        tmp.rename(rmap)
        one.unlink()


def houki_map(out: pathlib.Path, span: pathlib.Path, dst: pathlib.Path) -> None:
    with open(dst, "w") as fh:
        for ln in span.read_text().splitlines():
            c = ln.split("\t")[0]
            rmap = out / f"{c}.rmap"
            if not rmap.exists():
                continue
            a = np.loadtxt(rmap, ndmin=2)
            cm = np.concatenate([[0.0], np.cumsum((a[:, 1] - a[:, 0]) * a[:, 2] * 100)])
            pos = np.concatenate([[a[0, 0]], a[:, 1]]).astype(np.int64) + 1
            for p, x in zip(pos, cm):
                fh.write(f"{c}\t.\t{x:.6f}\t{p}\n")


def main(argv: list[str]) -> None:
    global POP
    if argv[:1] == ["--pop"] and len(argv) > 1 and argv[1] in POPS:
        POP, argv = argv[1], argv[2:]
    if argv == ["sizes"]:
        print(f"{POP}: {P().n_hap} haplotypes, mu {mu():.4e} ({mu() / E.MU_CHICKEN:.2f} x mu)")
        for t0, n in zip((0, *P().epochs), sizes()):
            print(f"from {t0:>9} generations ago: {n:12.1f}")
    elif argv[:1] == ["table"] and len(argv) == 3:
        table(pathlib.Path(argv[1]), int(argv[2]))
    elif argv[:1] == ["hyperparam"] and len(argv) in (3, 6):
        hyperparam(pathlib.Path(argv[1]), int(argv[2]), argv[3:])
    elif argv[:1] == ["optimize"] and len(argv) >= 6:
        optimize(pathlib.Path(argv[1]), argv[2], int(argv[3]), float(argv[4]), int(argv[5]), argv[6:])
    elif argv[:1] == ["houki"] and len(argv) == 4:
        houki_map(pathlib.Path(argv[1]), pathlib.Path(argv[2]), pathlib.Path(argv[3]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
