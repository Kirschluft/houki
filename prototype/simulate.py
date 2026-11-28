"""Simulate phased panels for houki benchmarking, written straight to VCF.

Sequence length is tuned per rung so every panel lands in the same ballpark of
segregating sites (~25k), because the scan cost is per-site: holding sites
roughly constant isolates the M axis, which is the one that decides the project.
Mutation and recombination rates stay fixed, so LD decay per bp -- and hence the
EHH window width W in SNPs -- stays comparable across rungs.

Usage:
    .venv/bin/python prototype/simulate.py --rung small
    .venv/bin/python prototype/simulate.py --all
    .venv/bin/python prototype/simulate.py --haplotypes 2000 --length 10e6 --which sweep
"""

from __future__ import annotations

import argparse
import pathlib
import sys
import time

NE = 10_000
MU = 1.25e-8
R = 1e-8

# name -> (haplotypes, sequence length). Lengths chosen so sites ~= 25k.
RUNGS = {
    "small": (100, 10e6),      # 50 diploid samples -- the small-scale case
    "mid": (2_000, 10e6),
    "large": (10_000, 5e6),
    "xlarge": (50_000, 2e6),   # opt-in: VCF gets big
    # Marker-count axis rather than cohort-size axis: 50 diploid samples but
    # ~2M segregating sites. Expected sites = 4*Ne*mu*L*H_(M-1), and H_99 =
    # 5.177, so 2e6 sites needs L ~ 7.7e8 -- about 3x human chr1. Flagged
    # because that is a deliberately unrealistic chromosome length; it is the
    # number of loci we are testing here, not the genome.
    "long": (100, 7.72e8),
}


def simulate(
    n_hap: int,
    length: float,
    sweep: bool,
    seed: int,
    out: pathlib.Path,
    sweep_freq: float = 0.8,
    n_sweeps: int = 1,
    mu: float = MU,
    contig: str = "1",
):
    import msprime

    length = float(length)
    t0 = time.time()

    if sweep and n_sweeps > 1:
        # Several sweeps, at evenly spaced positions. msprime applies a model
        # list backwards in time, one after another, so each sweep sits at a
        # different time depth as well as a different position -- sweeps in a
        # real genome are not contemporaneous either. The most recent sweep is
        # listed first.
        #
        # CAVEAT, measured: because the sweeps stack in time, only the most
        # recent is really visible to iHS. On 3 sweeps over 5 Mb the per-window
        # iHH1 elevation was 1.2-1.6x and did not peak at the sweep positions,
        # against 4.67x for a single sweep. That is iHS behaving correctly --
        # it detects recent and ongoing sweeps, and recombination has already
        # eroded the older ones. For a panel with several SIMULTANEOUS and
        # individually detectable sweeps, simulate independent regions each
        # with one sweep and concatenate them with offset positions instead.
        models = []
        for j in range(n_sweeps):
            frac = (j + 1) / (n_sweeps + 1)
            models.append(
                msprime.SweepGenicSelection(
                    position=length * frac,
                    start_frequency=1.0 / (2 * NE),
                    end_frequency=sweep_freq,
                    s=0.1,
                    dt=1e-6,
                )
            )
        models.append(msprime.StandardCoalescent())
    elif sweep:
        # A PARTIAL sweep. Taking end_frequency to ~1 (i.e. 1 - 1/(2Ne), the
        # usable maximum, since 1.0 raises InputError) produces a completed
        # sweep, which iHS cannot see: the derived allele is near fixation, so
        # the MAF filter drops the core and diversity at the centre is already
        # restored. Measured ratio of mean|iHS| at the centre vs genome-wide was
        # 0.61 -- a trough, not a peak. iHS has power at intermediate frequency,
        # so the default here is 0.8.
        model = msprime.SweepGenicSelection(
            position=length / 2,
            start_frequency=1.0 / (2 * NE),
            end_frequency=sweep_freq,
            s=0.1,
            dt=1e-6,
        )
        models = [model, msprime.StandardCoalescent()]
    else:
        models = [msprime.StandardCoalescent()]

    ts = msprime.sim_ancestry(
        samples=n_hap // 2,          # diploid individuals -> n_hap haplotypes
        ploidy=2,
        sequence_length=length,
        recombination_rate=R,
        population_size=NE,
        model=models,
        random_seed=seed,
    )
    # Binary model: the default (JC69) yields multi-allelic sites, and selscan
    # rejects anything but 0/1. Biallelic is also what the PBWT assumes.
    ts = msprime.sim_mutations(
        ts,
        rate=mu,
        random_seed=seed + 1,
        model=msprime.BinaryMutationModel(),
    )

    t_sim = time.time() - t0
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as fh:
        ts.write_vcf(fh, contig_id=contig)

    size_mb = out.stat().st_size / 1e6
    print(
        f"{out.name}: {n_hap} hap, {length/1e6:.0f} Mb, "
        f"{ts.num_sites} sites, {size_mb:.1f} MB, {t_sim:.1f}s sim"
    )
    return ts.num_sites


# The design genome for scheduling (bench/trace.py, "Not overfitting"):
# many chromosomes of uneven length, as a real genome has, so that chunking across chromosomes can be designed without the
# chicken genome, which stays held out. Lengths in Mb; four times the mutation
# rate puts sites per bp, and so extensions in sites, near the chicken's.
# Chromosomes 1, 4 and 9 carry one partial sweep each.
GENOME_MB = [180, 140, 120, 100, 90, 80, 70, 60, 50, 40, 40, 30]
GENOME_SWEEPS = {1, 4, 9}
GENOME_MU = 4 * MU


def simulate_genome(n_hap: int, seed: int, out: pathlib.Path) -> None:
    """One multi-chromosome VCF (plain text; bgzip it), chromosomes 1..12."""
    parts = []
    for i, mb in enumerate(GENOME_MB, start=1):
        part = out.with_name(f"{out.stem}.chr{i}.vcf")
        simulate(n_hap, mb * 1e6, i in GENOME_SWEEPS, seed + 100 * i, part,
                 mu=GENOME_MU, contig=str(i))
        parts.append(part)
    with out.open("w") as fh:
        for i, part in enumerate(parts):
            with part.open() as src:
                for line in src:
                    # One header, the first chromosome's; data rows of all.
                    if i == 0 or not line.startswith("#"):
                        fh.write(line)
            part.unlink()
    print(f"{out.name}: {len(parts)} chromosomes, {sum(GENOME_MB)} Mb")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rung", choices=sorted(RUNGS))
    ap.add_argument("--all", action="store_true", help="small, mid and large")
    ap.add_argument("--haplotypes", type=int)
    ap.add_argument("--length", type=float)
    ap.add_argument(
        "--which", choices=("both", "neutral", "sweep"), default="both"
    )
    ap.add_argument("--sweep-freq", type=float, default=0.8)
    ap.add_argument(
        "--n-sweeps", type=int, default=1, help="sweeps at evenly spaced positions"
    )
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--outdir", type=pathlib.Path, default=pathlib.Path("data"))
    ap.add_argument(
        "--genome", type=pathlib.Path, help="write the design genome to this VCF (see GENOME_MB)"
    )
    args = ap.parse_args()

    if args.genome:
        simulate_genome(args.haplotypes or 100, args.seed, args.genome)
        return 0

    jobs = []
    if args.all:
        jobs = [(n, *RUNGS[n]) for n in ("small", "mid", "large")]
    elif args.rung:
        jobs = [(args.rung, *RUNGS[args.rung])]
    elif args.haplotypes:
        jobs = [("custom", args.haplotypes, args.length or 10e6)]
    else:
        ap.error("give --rung, --all, or --haplotypes")

    want = {
        "both": (False, True),
        "neutral": (False,),
        "sweep": (True,),
    }[args.which]
    for name, n_hap, length in jobs:
        for sweep in want:
            tag = "sweep" if sweep else "neutral"
            if sweep and args.n_sweeps > 1:
                tag = f"sweep{args.n_sweeps}"
            out = args.outdir / f"{name}_{tag}.vcf"
            simulate(
                n_hap, length, sweep, args.seed, out, args.sweep_freq, args.n_sweeps
            )

    return 0


if __name__ == "__main__":
    sys.exit(main())
