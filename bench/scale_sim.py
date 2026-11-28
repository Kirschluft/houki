#!/usr/bin/env python3
"""Simulated panels for the scaling benchmark (docs/benchmarks.md, "One million
haplotypes"): one chromosome at a
given haplotype count, length and mutation rate, constant N 10,000, human-like
rates (mu 1.25e-8, r 1e-8), binary mutations (0 ancestral).

Three axes, crossed by bench/scale_run.py to separate the cost model's two
terms: *M* (--sizes), length (--length, rho fixed) and density (--mu-scale,
L fixed). Panels are named m<M>_l<Mb>_u<scale>; the M-axis panels are the
l10_u1 cells and keep their original seeds.

Writes data/bench/scale/<name>.trees, <name>.vcf.gz (bgzip, phased GT, samples
i0..) and <name>.json (seeds, sites, seconds, tool versions). Untimed: the
benchmark times houki on these files, not this script. tskit's write_vcf
formats in Python per genotype (about a day at 1M samples); the writer here
formats a whole row with numpy and pipes it to `bgzip -@`; `--jobs` writes
parts of the chromosome side by side (a 250 Mb chromosome at 1M haplotypes
has ~1.8M rows, about 10 h for one writer).

    .venv/bin/python -I bench/scale_sim.py [--sizes 10000 100000 1000000]
                                           [--length 10] [--mu-scale 1]

`--genome` instead simulates the 22 autosomes at their GRCh38 lengths, each
an independent chromosome under the same model, into
data/bench/scale/genome_m<M>/chr<k>.vcf.gz (CHROM <k>) with a .json each;
`--parallel` chromosomes at a time, each writing with `--jobs / --parallel`
writers. A chromosome whose VCF exists is skipped, so an interrupted run
resumes. At 1M haplotypes this is ~21M rows and ~0.9 TB of bgzip.

    .venv/bin/python -I bench/scale_sim.py --genome --sizes 1000000 --jobs 32 --parallel 4
"""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
N, MU, R, LENGTH = 10_000, 1.25e-8, 1e-8, 10_000_000
SEED = 20261106
# GRCh38 autosome lengths (bp), for --genome.
AUTOSOMES = (248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
             145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718,
             101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468)


def fmt(x: float) -> str:
    """Panel-name number: 10 not 10.0, 0.5 as 0.5."""
    return f"{x:g}"


def cell_name(m: int, length: int, mu_scale: float) -> str:
    return f"m{m}_l{fmt(length / 1e6)}_u{fmt(mu_scale)}"

# "a|b\t" for code 2a + b.
CODES = np.frombuffer(b"0|0\t0|1\t1|0\t1|1\t", dtype=np.uint8).reshape(4, 4)


def header(ts, chrom: str = "1") -> bytes:
    k = ts.num_samples // 2
    return ("##fileformat=VCFv4.2\n"
            f"##contig=<ID={chrom},length={int(ts.sequence_length)}>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(f"i{i}" for i in range(k)) + "\n").encode()


def kept_positions(ts) -> np.ndarray:
    """1-based positions (floor + 1) of the sites written; of sites that round
    to the same position only the first is kept, as selscan would."""
    pos = np.floor(ts.tables.sites.position).astype(np.int64) + 1
    keep = np.ones(len(pos), dtype=bool)
    keep[1:] = pos[1:] != pos[:-1]
    return pos, keep


def write_part(trees: str, left: float, right: float, out: str, threads: int, chrom: str = "1") -> int:
    """Rows of the sites in [left, right), bgzipped to `out`."""
    import tskit
    ts = tskit.load(trees)
    pos, keep = kept_positions(ts)
    n = 0
    with open(out, "wb") as fh:
        bg = subprocess.Popen(["bgzip", "-@", str(threads), "-c"], stdin=subprocess.PIPE, stdout=fh)
        for v in ts.variants(left=left, right=right):
            i = v.site.id
            if not keep[i]:
                continue
            g = v.genotypes
            row = CODES[2 * g[0::2] + g[1::2]].reshape(-1)
            row[-1] = ord("\n")
            bg.stdin.write(f"{chrom}\t{pos[i]}\t.\tA\tT\t.\tPASS\t.\tGT\t".encode())
            bg.stdin.write(row.tobytes())
            n += 1
        bg.stdin.close()
        if bg.wait() != 0:
            raise SystemExit("bgzip failed")
    return n


def write_vcf(ts, trees: pathlib.Path, out: pathlib.Path, threads: int, jobs: int = 1,
              chrom: str = "1") -> int:
    """The VCF in `jobs` parts written side by side, each a complete BGZF
    stream; concatenated BGZF streams are one valid file. The rows are the
    same for any `jobs`."""
    from concurrent.futures import ProcessPoolExecutor
    tmp = out.with_suffix(".tmp")
    head = out.with_suffix(".head.gz")
    with open(head, "wb") as fh:
        subprocess.run(["bgzip", "-c"], input=header(ts, chrom), stdout=fh, check=True)
    x = ts.tables.sites.position
    cuts = [0.0] + [float(x[len(x) * j // jobs]) for j in range(1, jobs)] + [ts.sequence_length]
    parts = [out.with_suffix(f".part{j:03d}.gz") for j in range(jobs)]
    per = max(1, threads // jobs)
    with ProcessPoolExecutor(jobs) as ex:
        futs = [ex.submit(write_part, str(trees), cuts[j], cuts[j + 1], str(parts[j]), per, chrom)
                for j in range(jobs) if cuts[j] < cuts[j + 1]]
        n = sum(f.result() for f in futs)
    with open(tmp, "wb") as fh:
        for p in [head, *parts]:
            if p.exists():
                with open(p, "rb") as src:
                    while chunk := src.read(1 << 24):
                        fh.write(chunk)
                p.unlink()
    tmp.rename(out)
    return n


def simulate(m: int, length: int, mu_scale: float, entropy: list[int], vcf: pathlib.Path,
             threads: int, jobs: int, chrom: str = "1") -> None:
    """One chromosome: msprime ancestry and mutations, the .trees, the VCF and
    its .json beside it."""
    import msprime
    import tskit

    if vcf.exists():
        print(f"{vcf} exists, skipped", flush=True)
        return
    stem = vcf.name.removesuffix(".vcf.gz")
    t0 = time.time()
    seed_a, seed_m = np.random.SeedSequence(entropy).generate_state(2)
    ts = msprime.sim_ancestry(samples=m // 2, ploidy=2, sequence_length=length,
                              recombination_rate=R, population_size=N,
                              random_seed=int(seed_a) or 1)
    ts = msprime.sim_mutations(ts, rate=MU * mu_scale, random_seed=int(seed_m) or 1,
                               model=msprime.BinaryMutationModel())
    trees = vcf.with_name(f"{stem}.trees")
    ts.dump(trees)
    t1 = time.time()
    print(f"{stem}: simulated {ts.num_sites} sites in {t1 - t0:.0f}s", flush=True)
    n = write_vcf(ts, trees, vcf, threads, jobs, chrom)
    t2 = time.time()
    meta = {"haplotypes": m, "length": length, "chrom": chrom, "N": N, "mu": MU * mu_scale,
            "mu_scale": mu_scale, "r": R, "seeds": [int(seed_a), int(seed_m)],
            "sites_simulated": ts.num_sites, "rows_written": n, "simulate_s": round(t1 - t0),
            "vcf_s": round(t2 - t1), "vcf_bytes": vcf.stat().st_size,
            "msprime": msprime.__version__, "tskit": tskit.__version__}
    vcf.with_name(f"{stem}.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"{stem}: wrote {n} rows in {t2 - t1:.0f}s, {vcf.stat().st_size / 1e9:.1f} GB", flush=True)


def _genome_chrom(args: tuple) -> str:
    m, k, length, mu_scale, out, threads, jobs = args
    simulate(m, length, mu_scale, [SEED, m, 22, k, int(round(mu_scale * 1000))],
             out / f"chr{k}.vcf.gz", threads, jobs, chrom=str(k))
    return f"chr{k}"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sizes", type=int, nargs="+", default=[10_000, 100_000, 1_000_000])
    ap.add_argument("--length", type=float, default=10.0, help="chromosome length, Mb")
    ap.add_argument("--mu-scale", type=float, default=1.0, help="mutation rate, multiples of 1.25e-8")
    ap.add_argument("--out", type=pathlib.Path, default=ROOT / "data/bench/scale")
    ap.add_argument("--threads", type=int, default=16, help="bgzip threads, over all jobs")
    ap.add_argument("--jobs", type=int, default=1,
                    help="write the VCF in this many parts side by side (same rows)")
    ap.add_argument("--genome", action="store_true",
                    help="the 22 autosomes at GRCh38 lengths, one file each (ignores --length)")
    ap.add_argument("--parallel", type=int, default=1, help="--genome: chromosomes at a time")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    for m in a.sizes:
        if a.genome:
            from concurrent.futures import ProcessPoolExecutor
            out = a.out / (f"genome_m{m}" + ("" if a.mu_scale == 1 else f"_u{fmt(a.mu_scale)}"))
            out.mkdir(parents=True, exist_ok=True)
            p = max(1, a.parallel)
            per_j, per_t = max(1, a.jobs // p), max(1, a.threads // p)
            # Longest first, so the pool's tail is short.
            order = sorted(range(1, 23), key=lambda k: -AUTOSOMES[k - 1])
            todo = [(m, k, AUTOSOMES[k - 1], a.mu_scale, out, per_t, per_j) for k in order]
            with ProcessPoolExecutor(p) as ex:
                for name in ex.map(_genome_chrom, todo):
                    print(f"{name} done", flush=True)
            continue
        length = int(round(a.length * 1e6))
        name = cell_name(m, length, a.mu_scale)
        # The l10_u1 cells keep the M-axis run's seeds; other cells add the axes.
        entropy = [SEED, m] if (length, a.mu_scale) == (LENGTH, 1.0) else [SEED, m, length, int(round(a.mu_scale * 1000))]
        simulate(m, length, a.mu_scale, entropy, a.out / f"{name}.vcf.gz", a.threads, a.jobs)
    print("DONE", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
