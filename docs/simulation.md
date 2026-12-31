# Simulated panels

Every simulated panel that houki is tested, benchmarked or evaluated on is
made by a script in this repository, with fixed seeds, so anyone can make
the same files. This page lists them all, and a new simulation belongs
here too.

- **`prototype/simulate.py`** makes the size ladder and the design genome
  (`--genome`), both described below. Each panel has one hard sweep with
  final frequency 0.8. They serve quick comparisons, and the design genome
  was used to design the scheduling.
- **`bench/run.py`** runs the benchmark panels listed in
  `bench/cases.json`. These are `tiny`, `small`, `dense`, `mid`, `cohort`
  and `long`, made by `prototype/simulate.py`, plus `wgs`, which is real
  data. They are used for benchmarks and goldens
  ([testing.md](testing.md)).
- **`tests/fixtures/`** holds the test panels
  ([README](../tests/fixtures/README.md)). `tiny.vcf` comes from
  `prototype/simulate.py`, and `twochrom.vcf` joins two subsamples of it
  with duplicate positions (`make_twochrom.py`).
- **`bench/wide_panel.py`** writes the golden panel `wide`: 400,000 made-up
  haplotypes on 0.3 Mb, copied from 300 random founders without a population
  model. It holds the output of scans on teams of threads.
- **`bench/scale_sim.py`** simulates 1,000,000 haplotypes without a sweep,
  on 10 Mb, on 250 Mb and on the 22 human autosomes, plus a grid of sizes
  and densities. These are the large benchmarks, and the haplotype ladder
  of the tool comparison is cut from the 10 Mb panel
  ([benchmarks.md](benchmarks.md)).
- **`prototype/evaluation/`**, run by `prototype/evaluate.py`, simulates
  2 Mb regions in msprime and SLiM, some with errors or on recombination
  maps, with many kinds of sweep (below). These are the power evaluations
  ([research.md](research.md), section 2.3).

All panels are phased and biallelic, with allele 0 ancestral.

## Sweeps

The test and benchmark panels carry **one hard sweep**, a new allele with
selection coefficient 0.1 at the centre of the panel, sampled while it is
at frequency 0.8. Its only job is to give the scan something to find, so
no other frequency or number of sweeps is used in them. At 0.8 the sweep
raises `ihh1` around the site. On `small` (seed 42), within 250 kb of the
site, `ihh1` is 1.9 times its mean over the panel. A sweep near fixation
would leave the derived allele below the MAF filter, and iHS could not
score it.

The **power evaluations** vary the sweep widely. They include hard sweeps
sampled at 0.5, 0.7 and 0.9 or at fixation, old sweeps 500 and 2,000
generations after fixation, soft sweeps from 1% and 5%, and two selection
coefficients. In SLiM they also include sweeps during a bottleneck, from
repeated mutation and in one of two populations. Tables 1–4 of
[research.md](research.md) list them.

## `prototype/simulate.py`

Its panels use *N*ₑ = 10,000, μ = 1.25 × 10⁻⁸/bp and *r* = 10⁻⁸/bp. 1 Mb
is then 1 cM, so physical distance in Mb is exact.

```sh
make venv
.venv/bin/python prototype/simulate.py --rung small
.venv/bin/python prototype/simulate.py --haplotypes 2000 --length 10e6 --which sweep
```

| Option | Default | Meaning |
|---|---|---|
| `--rung <name>` | | a named size (below) |
| `--all` | | `small`, `mid` and `large` (`make panels`) |
| `--haplotypes <int>` | | an explicit number of haplotypes |
| `--length <bp>` | | an explicit length |
| `--which <kind>` | `both` | `both`, `neutral` or `sweep` |
| `--sweep-freq <float>` | 0.8 | frequency at sampling |
| `--n-sweeps <int>` | 1 | number of sweeps (see the notes) |
| `--seed <int>` | 42 | random seed |
| `--outdir <dir>` | `data/` | where the panels go |
| `--genome <file>` | | the design genome (`make simgenome`) |

| Rung | Haplotypes | Length |
|---|---:|---:|
| `small` | 100 | 10 Mb |
| `mid` | 2,000 | 10 Mb |
| `large` | 10,000 | 5 Mb |
| `xlarge` | 50,000 | 2 Mb |
| `long` | 100 | 772 Mb |

`xlarge` is made only on request, since its VCF is large. `long` has about
2.1 million sites. The lengths give similar site counts across cohort
sizes, since the expected number of sites is `4·Nₑ·μ·L·H_(M-1)`.

The **design genome** has 12 chromosomes from 180 to 30 Mb, four times the
mutation rate (a chicken-like density) and a sweep on chromosomes 1, 4 and
9. It was used to design the scheduling of chunks across threads.

Two notes on the script:

- It needs `BinaryMutationModel`. The default JC69 model gives
  multi-allelic sites.
- With `--n-sweeps` above 1, sweeps are placed at evenly spaced positions.
  msprime applies them one after another backwards in time, though, so
  they have increasing ages and only the most recent is clearly visible.
  For several detectable sweeps, simulate regions separately and
  concatenate them.

## Comparison scripts

```sh
python3 prototype/compare.py houki.out selscan.ihs.out              # selscan
.venv/bin/python prototype/crosscheck_allel.py panel.vcf houki.out  # scikit-allel
python3 prototype/pbwt_ehh_proto.py                                 # PBWT identity
```

[benchmarks.md](benchmarks.md#method) describes how houki, selscan,
hapbin and rehh get the same input for the speed comparison.
