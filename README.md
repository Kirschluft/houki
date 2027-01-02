# houki (箒)

[![CI](https://github.com/Kirschluft/houki/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/Kirschluft/houki/actions/workflows/ci.yml)
[![Latest release](https://img.shields.io/github/v/release/Kirschluft/houki)](https://github.com/Kirschluft/houki/releases/latest)
[![Linux, macOS and Windows, x86_64 and arm64](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey.svg)](#install)
[![Rust 1.88+](https://img.shields.io/badge/rust-1.88%2B-orange.svg)](#install)
[![Licence: GPL-3.0-or-later](https://img.shields.io/badge/licence-GPL--3.0--or--later-blue.svg)](LICENSE)

> [!IMPORTANT]
> houki is a fun little experiment: can the positional Burrows–Wheeler
> transform make haplotype-based selection scans faster? It was written by
> an AI coding assistant and the code has not been reviewed line by line.
> Its output is checked against selscan and scikit-allel, and its speed
> against selscan, gensel, hapbin and rehh. It matches selscan within
> selscan's printed digits, and it differs from hapbin and rehh only where
> their conventions differ, for example at chromosome ends. Check anything
> that matters against an established tool.

Haplotype-based scans for positive selection, fast. houki computes iHS,
nSL, XP-EHH, XP-nSL, Rsb, iHH12 and H12 from a VCF, normalises them and
summarises them in windows. It uses the positional Burrows–Wheeler
transform (PBWT), so a single pass over the sites finds the haplotype
families of every core site at once. gensel and selscan from v3.2.0 use the
PBWT too. hapbin, rehh and selscan's classic engine walk outwards from each
core separately.

<!-- gen:readme-large -->
houki runs at biobank scale. On a simulated genome of 1,000,000 haplotypes,
the 22 human autosomes at their real lengths (4.2 million loci, 0.9 TB of
bgzip VCF), iHS and nSL take 25 minutes at 44 threads with at most 42.9 GiB
of memory. On one simulated 250 Mb chromosome, selscan takes 84× as long as
houki and gensel 5.2×
([docs/benchmarks.md](docs/benchmarks.md#chromosome-scale)).
<!-- /gen:readme-large -->

## Speed

<!-- gen:readme-intro -->
The benchmarks use two public panels and several simulated ones
([simulation.md](docs/simulation.md)).

- The **chicken panel** holds the whole genomes of 49 chickens, 98
  haplotypes on 33 chromosomes (ENA
  [PRJEB89160](https://www.ebi.ac.uk/ena/browser/view/PRJEB89160)). Of its
  12.8 million rows, houki keeps 11.3 million loci at MAF 0.05, and the
  comparison uses the 10.0 million biallelic SNPs among them.

- The **human panel** is the 1000 Genomes Project's YRI samples, 240
  haplotypes (122 on chrX) on chromosomes 1–22 and X, with 8.7 million
  biallelic SNPs at MAF 0.05.
<!-- /gen:readme-intro -->

<!-- gen:readme-tools -->
| iHS, 44 threads | Chicken panel | Human panel |
|---|---:|---:|
| houki | 1.01 s | 1.36 s |
| selscan v3.2.0 | 34.0 s | 50.9 s |
| selscan v3.2.0, classic | 192 s | 89.5 s |
| gensel 0.1.4 | 7.13 s | 7.15 s |
| tidygensel 0.1.4 | 45.3 s | 40.9 s |
| hapbin 1.3.0 | 163 s | 99.3 s |
| rehh 3.2.3 | 2,743 s | 2,054 s |
<!-- /gen:readme-tools -->

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/tools-dark.svg">
  <img src="docs/figures/tools.svg" alt="Four panels, one row for the chicken and one for the human panel: wall time and peak memory per chromosome against its number of loci, at 44 threads, for houki, selscan with each of its two engines, gensel, tidygensel, hapbin and rehh. houki is the fastest on every chromosome, about 5 to 7 times faster than gensel in total and 30 to 2,700 times faster than the others.">
</picture>

<!-- gen:readme-time -->
On the whole chicken file, houki's iHS with normalisation takes 16 seconds
on one thread and 1.3 seconds on 44.
[docs/benchmarks.md](docs/benchmarks.md) has every timing, the machine and
how to repeat them.
<!-- /gen:readme-time -->

### Scaling

<!-- gen:readme-lead -->
How houki compares with the other tools that use the PBWT depends on the
input and on the thread count.

| Time over houki's | selscan, 1 thread | 44 threads | gensel, 1 thread | 44 threads |
|---|---:|---:|---:|---:|
| Chicken chr10, 98 haplotypes | 5.3× | 24× | 2.0× | 5.3× |
| YRI chromosomes, 240 haplotypes | 3.6× | 37× | 1.2× | 5.3× |
| 1000 Genomes chr19, 6,404 haplotypes | 3.5× | 49× | 1.1× | 3.1× |
| Simulated 1 Mb, 1,000,000 haplotypes | 6.4× | 12× | 1.8× | 2.4× |

The one-thread YRI figure covers chr10 and chr22. On chicken chr10 selscan
3.2.0 is 1.7× faster at 44 threads than at one, and houki 8.0×
([benchmarks.md](docs/benchmarks.md#haplotypes)).
<!-- /gen:readme-lead -->

## Install

**Release binaries.** Each [release](https://github.com/Kirschluft/houki/releases)
has a ready-to-run program for Linux, macOS and Windows, on x86_64 and
arm64. The Linux programs are linked statically, so they need no system
libraries and run on old distributions and on Alpine alike. Each archive
holds the program, the licence texts and this README. The release page shows the SHA-256 of every file.
Compare it with the archive's before unpacking.

```sh
sha256sum houki-1.4.1-linux-x86_64.tar.gz
tar xzf houki-1.4.1-linux-x86_64.tar.gz
houki-1.4.1-linux-x86_64/houki --version
```

On macOS, use `shasum -a 256` instead of `sha256sum`. If macOS refuses to
open a program downloaded with a browser, clear its quarantine flag with
`xattr -d com.apple.quarantine houki`. On Windows, the archive is a `.zip`
with `houki.exe` in it, and `Get-FileHash` in PowerShell prints its
SHA-256.

**With Rust.** You need Rust 1.88 or newer, from
[rustup](https://rustup.rs) or a distribution package. In a checkout, run

```sh
cargo install --locked --path .   # installs houki into ~/.cargo/bin
```

or `cargo build --release`, which leaves the binary in
`target/release/houki`. On x86-64 the checkout's `.cargo/config.toml`
makes the compiler start every loop at a multiple of 64 bytes, which the
scan of wide panels needs for its full speed. If you set `RUSTFLAGS`
yourself, it replaces that setting, so add `-C llvm-args=-align-loops=64`
to it. `python3 scripts/check_layout.py target/release/houki` says whether
a build has it (it needs `objdump`).

**With [nix](https://nixos.org).** `nix develop` opens a shell with the
Rust toolchain and everything the tests, benchmarks and evaluations use,
such as selscan's build dependencies, Python with its packages, bcftools
and the profilers. Build houki inside it as above. `nix build` builds just
the binary. See [Development](#development).

Before scanning your own data, please read [docs/setup.md](docs/setup.md).
The defaults are the conventional ones, but several settings depend on the
data. Runs are fast enough that trying a few values of those settings and
comparing the results costs little, and we recommend doing so.

## Quickstart

```sh
houki --ihs tests/fixtures/tiny.vcf --max-extend 200000 --out tiny
```

```
houki 1.4.1
  statistics    iHS
  input         tests/fixtures/tiny.vcf
  output        tiny.*  (log: tiny.log)
  threads       44 (default: the physical cores)

Input
  rows read              3,570
    duplicate position       0  dropped
    bad genotype             0  dropped
    MAF below 0.05         835  dropped
  loci kept              2,735  on 1 chromosome, 40 haplotypes
  spacing               419 bp  median between loci
    gaps over 20 kb          0  each counted as that long (--gap-scale)
    gaps over 200 kb         0  a locus whose curve crosses one is not written (--max-gap)

Results
       scored  written  not written  normalised  extreme  top 1% windows
  iHS   2,735    2,134          601       2,121       85               6

  not written: EHH had not decayed at a chromosome end or the curve crossed a
    gap over --max-gap, or iHH was 0 (per chromosome in the log)
  normalised: 100 frequency bins. Loci in bins of fewer than 20 are left out
  extreme: |z| ≥ 2 (--crit-val 2)
  top 1% windows: 100 kb windows, ranked with at least 10 loci

  most extreme window
    iHS    1:1,600,001-1,700,000, 12 of 126 loci beyond the cutoffs, peak 2.40 at 1,686,989

Time and memory
  load          0.00 s
  scan          0.00 s  iHS, 22 chunks
  normalise     0.00 s  bins, normalised files, windows
  total         0.01 s
  peak memory  6.7 MiB

Sign: iHS above 0 means the derived allele (1) has the longer haplotypes. rehh
  and Voight et al. (2006) use the opposite sign
```

One run can compute several statistics, two populations can come from
the same VCF, and `--pops` scans every population of a VCF in one run.

```sh
houki --ihs --nsl --h12 genome.vcf.gz --out run
houki --xpehh --xpnsl all.vcf.gz --pop YRI.txt --ref-pop CEU.txt --out yri_ceu
houki --ihs --nsl all.vcf.gz --pops populations.txt --out all
```

## Statistics

| Flag | Statistic | Normalised |
|---|---|---|
| `--ihs` | iHS | per frequency bin |
| `--nsl` | nSL: iHS counting steps in sites, no map needed | per frequency bin |
| `--xpehh` | XP-EHH of `--pop` against `--ref-pop` | genome-wide |
| `--xpnsl` | XP-nSL | genome-wide |
| `--rsb` | Rsb of `--pop` against `--ref-pop` (rehh) | genome-wide |
| `--ihh12` | iHH12: the two most common haplotypes joined | genome-wide |
| `--h12` | H1, H12, H123, H2/H1 in windows of sites | no |

Each statistic writes its scores to `<PREFIX>.<statistic>.out`. By default
the same run also normalises them over all chromosomes together. The
result goes into a `.norm` file beside the `.out`, along with a summary in
100 kb windows. With `--no-norm`, houki writes only the `.out` files.
Every run also writes its report to `<PREFIX>.log` and its settings to
`<PREFIX>.settings.json`, as JSON for programs to read.
`houki norm` normalises the outputs of separate runs together, for example
when a genome was split by chromosome over several machines. The scores
are standardised by mean and SD by default. The median, the MAD,
p-values and their Bonferroni or BH adjustment are options for every
statistic, and so is normalising each chromosome, or each group of
chromosomes, on its own.

`--unphased` computes iHS, nSL, XP-EHH, XP-nSL and Rsb from unphased
genotypes (`0/1`). iHS with nSL, and XP-EHH, XP-nSL and Rsb with each
other, share one pass over the data when they run together.

Common options are `--out`, `--gzip` (BGZF, tabix-indexable), `--threads`
(by default the number of physical cores, with the same output at any
count), `--chrom`, `--region`, `--maf`, `--map` (a genetic map),
`--ancestral` (polarise by `INFO/AA`) and `--layout plain` (the standard
columns only). [docs/usage.md](docs/usage.md) describes every option and
output column.

## Documentation

- [workflow.md](docs/workflow.md) is the order to work in, from a VCF to a
  list of candidates, and links the page for each step.
- [usage.md](docs/usage.md) describes every option, output and report.
- [setup.md](docs/setup.md) covers the settings that depend on the data,
  what to choose and how to check the choice on your own data.
- [null.md](docs/null.md) builds tail cutoffs from simulated neutral data,
  for scores that the genome-wide normalisation can only rank.
- [compatibility.md](docs/compatibility.md) gives the houki command for
  each selscan run and lists every difference between the two.
- [algorithm.md](docs/algorithm.md) explains how the PBWT finds every
  core's families, how the pair counts are updated, and how the code is
  laid out.
- [benchmarks.md](docs/benchmarks.md) has the timings against selscan,
  hapbin and rehh.
- [research.md](docs/research.md) evaluates the statistics for power,
  localisation, robustness and cost, and on real genomes.
- [testing.md](docs/testing.md) describes the tests and benchmark gates.
- [simulation.md](docs/simulation.md) describes the simulated test panels.

## Development

```sh
nix develop      # toolchain, Python, profilers, bcftools
make check       # fmt, clippy -D warnings, tests
make golden      # output against the recorded goldens
make bench-work  # work counters, exact and machine-independent
make help        # all targets
```

Benchmarks wait for the machine's load average to fall before their first
timing, so they can print nothing for minutes without being stuck. See
[docs/testing.md](docs/testing.md).

## Citing and references

houki reimplements statistics that others defined, follows selscan's
definitions and conventions, and rests on Durbin's PBWT. If you use it,
please cite the papers of the statistics you report, and selscan (rehh for
Rsb). houki
itself can be cited as given in [CITATION.cff](CITATION.cff). H12 was
checked against scikit-allel, and the benchmarks compare houki with hapbin
and rehh ([benchmarks.md](docs/benchmarks.md#references)).

**The statistics**

Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006). A map of recent
positive selection in the human genome. *PLoS Biology* 4:e72.
doi:10.1371/journal.pbio.0040072 (iHS)

Sabeti PC, Varilly P, Fry B, et al. (2007). Genome-wide detection and
characterization of positive selection in human populations. *Nature*
449:913–918. doi:10.1038/nature06250 (XP-EHH)

Ferrer-Admetlla A, Liang M, Korneliussen T, Nielsen R (2014). On detecting
incomplete soft or hard selective sweeps using haplotype structure.
*Molecular Biology and Evolution* 31:1275–1291. doi:10.1093/molbev/msu077
(nSL)

Garud NR, Messer PW, Buzbas EO, Petrov DA (2015). Recent selective sweeps
in North American *Drosophila melanogaster* show signatures of soft
sweeps. *PLoS Genetics* 11:e1005004. doi:10.1371/journal.pgen.1005004 (H12)

Torres R, Szpiech ZA, Hernandez RD (2018). Human demographic history has
amplified the effects of background selection across the genome. *PLoS
Genetics* 14:e1007387. doi:10.1371/journal.pgen.1007387; correction
15:e1007898 (2019), doi:10.1371/journal.pgen.1007898 (iHH12)

Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021). Application of a novel
haplotype-based scan for local adaptation to study high-altitude adaptation
in rhesus macaques. *Evolution Letters* 5:408–421. doi:10.1002/evl3.232
(XP-nSL)

Tang K, Thornton KR, Stoneking M (2007). A new approach for using genome
scans to detect recent positive selection in the human genome. *PLoS
Biology* 5:e171. doi:10.1371/journal.pbio.0050171 (Rsb)

Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
practical and powerful approach to multiple testing. *Journal of the Royal
Statistical Society B* 57:289–300.
doi:10.1111/j.2517-6161.1995.tb02031.x (`--p-adjust bh`)

**rehh**

Gautier M, Vitalis R (2012). rehh: an R package to detect footprints of
selection in genome-wide SNP data from haplotype structure.
*Bioinformatics* 28:1176–1177. doi:10.1093/bioinformatics/bts115

Gautier M, Klassmann A, Vitalis R (2017). rehh 2.0: a reimplementation of
the R package rehh to detect positive selection from haplotype structure.
*Molecular Ecology Resources* 17:78–90. doi:10.1111/1755-0998.12634

Klassmann A, Gautier M (2022). Detecting selection using extended haplotype
homozygosity (EHH)-based statistics in unphased or unpolarized data. *PLOS
ONE* 17:e0262024. doi:10.1371/journal.pone.0262024

**selscan**

Szpiech ZA, Hernandez RD (2014). selscan: an efficient multithreaded
program to perform EHH-based scans for positive selection. *Molecular
Biology and Evolution* 31:2824–2827. doi:10.1093/molbev/msu211

Szpiech ZA (2024). selscan 2.0: scanning for sweeps in unphased data.
*Bioinformatics* 40:btae006. doi:10.1093/bioinformatics/btae006 (unphased
iHS and nSL)

Rahman A, Smith TQ, Szpiech ZA (2025). Fast and memory-efficient dynamic
programming approach for large-scale EHH-based selection scans. *Molecular
Biology and Evolution* 42:msaf275. doi:10.1093/molbev/msaf275 (selscan 2.1)

Rahman A, Smith TQ, Szpiech ZA (2026). Selection scans and downstream
analysis with selscan. *Human Population Genetics and Genomics* 6:0005.
doi:10.47248/hpgg2606020005 (selscan 3.0)

**The PBWT**

Durbin R (2014). Efficient haplotype matching and storage using the
positional Burrows–Wheeler transform (PBWT). *Bioinformatics* 30:1266–1272.
doi:10.1093/bioinformatics/btu014

## Licence

GPL-3.0-or-later. See [LICENSE](LICENSE).
