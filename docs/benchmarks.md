# Benchmarks

This page compares houki's speed with selscan, gensel, tidygensel, hapbin
and rehh on public real data and on simulated panels, and shows what limits
houki's own speed.

## Measured

<!-- gen:bench-measured -->
| Tool | Version |
|---|---|
| houki | 1.3.0 |
| selscan | v3.2.0 |
| selscan-classic | v3.2.0 with `--algorithm classic` |
| gensel | 0.1.4 |
| tidygensel | 0.1.4 |
| hapbin | 1.3.0 |
| rehh | 3.2.3 |
| Machine | Intel Xeon w9-3575X (44 cores, 88 threads), 503 GiB, Linux 6.17 |

Every figure comes from the records that `make refresh` keeps
(`bench/refresh.py`, see [testing.md](testing.md)). A tool's records are
kept until its version changes.
<!-- /gen:bench-measured -->

## Summary

Every tool computed iHS without normalisation, on the same input and with
the same settings (see "Method"). Wall times are summed over chromosomes.

<!-- gen:bench-summary -->
| Data | Threads | Tool | Wall | Time over houki's |
|---|---:|---|---:|---:|
| Chicken genome | 44 | houki | 1.01 s | |
| | 44 | selscan | 34.0 s | 34× |
| | 44 | selscan-classic | 192 s | 190× |
| | 44 | gensel | 7.13 s | 7.1× |
| | 44 | tidygensel | 45.3 s | 45× |
| | 44 | hapbin | 163 s | 162× |
| | 44 | rehh | 2,743 s | 2,716× |
| 1000 Genomes YRI | 44 | houki | 1.36 s | |
| | 44 | selscan | 50.9 s | 37× |
| | 44 | selscan-classic | 89.5 s | 66× |
| | 44 | gensel | 7.15 s | 5.3× |
| | 44 | tidygensel | 40.9 s | 30× |
| | 44 | hapbin | 99.3 s | 73× |
| | 44 | rehh | 2,054 s | 1,511× |
| One million haplotypes | 1 | houki | 29.4 s | |
| | 1 | selscan | 233 s | 7.9× |
| | 1 | selscan-classic | 11,431 s | 388× |
| | 1 | gensel | 59.6 s | 2.0× |
| | 1 | tidygensel | 142 s | 4.8× |

The chicken genome has 98 haplotypes on 33 chromosomes and 10.0 million
loci. The 1000 Genomes set is the YRI samples, 240 haplotypes (122 on chrX)
on chromosomes 1–22 and X, with 8.7 million loci. One million haplotypes is
a simulated 10 Mb chromosome.
<!-- /gen:bench-summary -->

On every set, every tool's iHH agrees with houki's (r = 1.0000, see
"Agreement"). One command repeats the comparison with selscan on YRI chr22
(see "Reproducing").

## Method

Every tool reads the same sites, prepared per chromosome by `bench/tools.py
prepare`. Only biallelic SNPs with MAF ≥ 0.05 are kept, and any position
that occurs more than once is dropped, as houki and selscan do themselves.
Because this input holds SNPs only, it has fewer loci than houki keeps from
the raw files. Chicken chr10 has 213,209 loci instead of 240,160, and YRI
chr22 has 120,996 instead of 125,427.

selscan has two engines and both were run: its default, which uses the
PBWT, and `--algorithm classic`, shown as selscan-classic. tidygensel is the
R package around gensel's scan. Its time includes importing the VCF into a
file of one byte per genotype, and rehh's includes reading the VCF into R.
gensel standardises its scores in the same run.

hapbin cannot read a VCF. It reads IMPUTE haplotypes and a map made from
the same VCF, and the time for that conversion is not included in its
results.

Each tool runs once per chromosome, and the figure for a genome is the sum
over its chromosomes. The one-thread rows sum chromosomes 10 and 22 of each
set. Where the tools have the same settings, they are set alike. The EHH
cutoff is 0.05, gaps over 20 kb are scaled, and curves stop 1 Mb from the
core (rehh has no such bound). Loci whose curve reaches a chromosome end are
not scored. The commands are:

```sh
houki --ihs <vcf> --no-norm --threads <n>
selscan --ihs --pmap --vcf <vcf> --threads <n>
selscan --ihs --pmap --vcf <vcf> --threads <n> --algorithm classic
gensel ihs --vcf <vcf> --pmap --skip-missing-sites --threads <n>
OMP_NUM_THREADS=<n> ihsbin --hap <hap> --map <map> --cutoff 0.05 --minmaf 0.05 \
    --scale 20000 --max-extend 1000000 --binom
```

```r
# tidygensel
x <- gen_tibble("<vcf>", backingfile = "<file>", parser = "cpp", phased = TRUE, n_cores = <n>)
loci_ihs(x, maf = 0.05, cutoff = 0.05, max_extend = 1e6, gap_scale = 20000,
         max_gap = 2e5, map = "physical", phased = TRUE, n_cores = <n>)

# rehh
h <- data2haplohh(hap_file = "<vcf>", polarize_vcf = FALSE, vcf_reader = "data.table")
scan_hh(h, limehh = 0.05, scalegap = 20000, lower_ehh_y_bound = 0,
        discard_integration_at_border = TRUE, threads = <n>)
```

With `--binom`, hapbin computes EHH from pairs of haplotypes like the other
tools. Its default would use the squared allele frequency instead. Each job
ran alone on a quiet machine (`bench/machine.py`) and was timed with GNU
`time -v` (`bench/tools.py run`). `bench/tools.py report` prints the tables
below from `bench/results/tools/runs.json`.

## Real data

The tables in this section are the detailed results behind the summary
above, per data set and thread count.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/tools-dark.svg">
  <img src="figures/tools.svg" alt="Four panels, one row for the chicken and one for the 1000 Genomes YRI chromosomes: wall time and peak memory per chromosome against its number of loci, at 44 threads, for houki, selscan with each of its two engines, gensel, tidygensel, hapbin and rehh. houki is the fastest on every chromosome, about 5 to 7 times faster than gensel in total and 30 to 2,700 times faster than the others, and uses the least memory on the larger chromosomes.">
</picture>

Each point is one chromosome at 44 threads. The top row is the chicken
genome and the bottom row YRI, where the open marker is chrX with its 122
haplotypes.

### Chicken genome

The panel has 49 phased samples (98 haplotypes) on 33 chromosomes, with
10,001,777 loci in the common input. It is public data, ENA accession
PRJEB89160.

<!-- gen:bench-chicken -->
| Threads | Tool | Wall | CPU | Peak memory | Time over houki's |
|---|---|---:|---:|---:|---:|
| 44 | houki | 1.01 s | 21.5 s | 241 MiB | |
| | selscan | 34.0 s | 91.8 s | 847 MiB | 34× |
| | selscan-classic | 191.6 s | 8,300 s | 844 MiB | 190× |
| | gensel | 7.13 s | 124.1 s | 385 MiB | 7.1× |
| | tidygensel | 45.3 s | 148.9 s | 565 MiB | 45× |
| | hapbin | 163.4 s | 5,251 s | 892 MiB | 162× |
| | rehh | 2,743 s | 88,928 s | 5,028 MiB | 2,716× |
| 1 (chr10 and chr22) | houki | 0.28 s | 0.3 s | 41 MiB | |
| | selscan | 1.44 s | 1.5 s | 93 MiB | 5.1× |
| | selscan-classic | 161.8 s | 166.9 s | 98 MiB | 578× |
| | gensel | 0.55 s | 0.6 s | 53 MiB | 2.0× |
| | tidygensel | 2.27 s | 2.3 s | 197 MiB | 8.1× |
| | hapbin | 99.3 s | 99.2 s | 102 MiB | 355× |
| | rehh | 389.5 s | 392.1 s | 547 MiB | 1,391× |

Peak memory is the largest over the chromosomes. hapbin cannot read a VCF,
so its input was converted beforehand, which took 30.0 s for the genome and
is not in its row. Run as one file of all 33 chromosomes instead of 33 runs,
houki takes 0.72 s ("The chicken genome as one file", below).
<!-- /gen:bench-chicken -->

### 1000 Genomes, YRI

The panel is the 120 unrelated YRI samples (240 haplotypes) of the 1000
Genomes high-coverage phased panel, chromosomes 1–22 and X, with 8,682,361
loci in the common input. Outside the pseudoautosomal regions, males carry
one X, which houki and selscan skip as haploid. chrX therefore keeps only
the 61 unrelated females (122 haplotypes and 312,460 loci). The data is
public and serves as input of a known size. Nothing is inferred about the
population.

<!-- gen:bench-human -->
| Threads | Tool | Wall | CPU | Peak memory | Time over houki's |
|---|---|---:|---:|---:|---:|
| 44 | houki | 1.36 s | 39.7 s | 117 MiB | |
| | selscan | 50.9 s | 149.9 s | 309 MiB | 37× |
| | selscan-classic | 89.5 s | 2,949 s | 302 MiB | 66× |
| | gensel | 7.15 s | 142.8 s | 177 MiB | 5.3× |
| | tidygensel | 40.9 s | 235.5 s | 350 MiB | 30× |
| | hapbin | 99.3 s | 2,507 s | 308 MiB | 73× |
| | rehh | 2,054 s | 30,470 s | 5,735 MiB | 1,511× |
| 1 (chr10 and chr22) | houki | 1.62 s | 1.6 s | 84 MiB | |
| | selscan | 5.79 s | 6.3 s | 200 MiB | 3.6× |
| | selscan-classic | 117.1 s | 123.0 s | 198 MiB | 72× |
| | gensel | 1.93 s | 1.9 s | 106 MiB | 1.2× |
| | tidygensel | 4.29 s | 4.3 s | 257 MiB | 2.6× |
| | hapbin | 95.2 s | 95.2 s | 199 MiB | 59× |
| | rehh | 543.8 s | 560.9 s | 3,478 MiB | 336× |

Converting the input for hapbin took 75.3 s for the 23 chromosomes.
<!-- /gen:bench-human -->

### Agreement

Loci are matched by position. Shared loci is the share of houki's loci
that the tool also scores. r is the Pearson correlation of ln(iHH1/iHH0)
with houki's, which removes the tools' different log bases and signs. The
last two columns compare each of iHH1 and iHH0 with houki's, as the share
of values within 1% and the median relative difference.

<!-- gen:bench-agreement -->
| Set | Tool | Shared loci | r | iHH within 1% | Median difference |
|---|---|---:|---:|---:|---:|
| Chicken genome | selscan | 100% | 1.0000 | 99.999% | 3.4e-6 |
| | selscan-classic | 100% | 1.0000 | 99.999% | 3.4e-6 |
| | gensel | 100% | 1.0000 | 99.999% | 3.7e-6 |
| | tidygensel | 100% | 1.0000 | 99.999% | 3.7e-6 |
| | hapbin | 99.998% | 1.0000 | 98.8% | 3.7e-6 |
| | rehh | 100% | 1.0000 | 99.6% | 5.9e-5 |
| YRI, chr1–22 and X | selscan | 100% | 1.0000 | 100% | 1.1e-5 |
| | selscan-classic | 100% | 1.0000 | 100% | 1.1e-5 |
| | gensel | 100% | 1.0000 | 100% | 1.1e-5 |
| | tidygensel | 100% | 1.0000 | 100% | 1.1e-5 |
| | hapbin | 99.9996% | 1.0000 | 99.0% | 1.1e-5 |
| | rehh | 100% | 1.0000 | 99.0% | 6.9e-4 |
<!-- /gen:bench-agreement -->

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/agreement-dark.svg">
  <img src="figures/agreement.svg" alt="Density of houki's ln(iHH1/iHH0) against selscan's, gensel's, hapbin's and rehh's on the chicken genome: every locus lies on the diagonal for selscan, with a narrow spread for hapbin and rehh.">
</picture>

The tests compare every statistic and its normalisation with selscan on a
committed fixture ([testing.md](testing.md)).
[compatibility.md](compatibility.md) compares every statistic on real data.

### Load and scan

<!-- gen:bench-phases -->
Each tool's own timers split its run into reading the input and the scan
(`bench/phases.py`). This table is for 1,000,000 haplotypes (see
"Haplotypes" below) at 44 threads. gensel prints no timers, so the table has
only its wall time.

| Tool | Load | Scan | Wall |
|---|---:|---:|---:|
| houki | 0.15 s | 0.50 s | 0.70 s |
| selscan | 3.66 s | 4.96 s | 8.63 s |
| selscan-classic | 3.66 s | 26.2 s | 29.9 s |
| gensel | | | 1.72 s |
| hapbin | 6.18 s | 769 s | 776 s |
| hapbin, binary input | 0.10 s | 767 s | 767 s |

Decompressing the VCF alone with `zcat` on one thread takes 2.13 s. houki
decompresses in parallel and loads in 0.15 s. selscan's load takes 3.66 s,
which is 42% of the run of its default engine. hapbin reads its input as
uncompressed text, and its load time here also includes writing the output.
In its own binary format (made by `hapbinconv` in 6.5 s), the input loads in
0.10 s. On chicken chr10, human chr22 and 100,000 haplotypes, at one and at
44 threads, houki, selscan and hapbin load in under a second, and rehh takes
12 to 78 s to read the VCF into R.
<!-- /gen:bench-phases -->

## The chicken genome as one file

<!-- gen:bench-genome -->
Here houki reads the whole chicken file (`data/bench/real.vcf.gz`, 12.8
million rows and 11.3 million loci at MAF 0.05) and runs all 33 chromosomes
at once. Times are the minimum of five runs.

| Threads | `--ihs --no-norm` | Peak RSS |
|---|---|---|
| 22 | 1.00 s | 492 MiB |
| 44 | 0.72 s | 595 MiB |
| 88 | 0.72 s | 604 MiB |

With every default, houki also normalises and writes window summaries in the
same run. These times are at 44 threads, again the minimum of five runs.

| Statistics | Wall | Peak RSS |
|---|---|---|
| `--ihs` | 1.27 s | 763 MiB |
| `--ihs --nsl` | 1.72 s | 1,234 MiB |
| `--ihs --nsl --ihh12 --h12` | 3.52 s | 1,125 MiB |

Of the 1.27 s, loading takes 0.26 s and the scan 0.46 s. The rest goes to
normalisation and windows. Every timed run starts once the output of the run
before it is on disk. These runs write gigabytes, and on hard drives a run
that starts while earlier output is still being written takes about twice as
long. `--ihs` with every default at one thread takes 16.3 s (minimum of
three).
<!-- /gen:bench-genome -->

## Statistics

<!-- gen:bench-stats -->
houki ran each statistic alone and in the combinations that share a pass,
without normalisation (`--no-norm`): on chicken chr10 at one thread, and on
the whole chicken genome as one file at 44 threads. The XP statistics
compare the first 24 samples with the other 25. Times are the minimum of
five runs of houki 1.3.0, and the peak RSS is the genome run's.

| Statistics | chr10, 1 thread | Genome, 44 threads | Peak RSS |
|---|---:|---:|---:|
| `--ihs` | 0.32 s | 0.70 s | 600 MiB |
| `--nsl` | 0.19 s | 0.58 s | 581 MiB |
| `--ihs --nsl` | 0.37 s | 0.96 s | 885 MiB |
| `--ihh12` | 0.34 s | 0.80 s | 540 MiB |
| `--h12` | 0.04 s | 0.31 s | 484 MiB |
| `--ihs --nsl --ihh12 --h12` | 0.68 s | 1.47 s | 935 MiB |
| `--xpehh` | 0.26 s | 0.74 s | 657 MiB |
| `--xpnsl` | 0.21 s | 0.69 s | 844 MiB |
| `--rsb` | 0.46 s | 0.99 s | 682 MiB |
| `--xpehh --xpnsl` | 0.36 s | 1.12 s | 993 MiB |
| `--xpehh --xpnsl --rsb` | 0.72 s | 1.96 s | 1,106 MiB |
| the same, `--separate-passes` | 0.86 s | 1.95 s | 813 MiB |
| `--unphased --ihs` | 0.29 s | 0.74 s | 603 MiB |
| `--unphased --ihs --nsl` | 0.51 s | 1.12 s | 609 MiB |
| `--unphased --rsb` | 0.45 s | 0.98 s | 675 MiB |
| `--unphased --xpehh --xpnsl --rsb` | 0.69 s | 1.92 s | 1,122 MiB |

XP-EHH, XP-nSL and Rsb share one pass. On chr10 the three take 0.72 s
together, 0.86 s with `--separate-passes` and 0.93 s as three runs. On the
genome the shared pass takes 1.96 s against 1.95 s, but holds more in memory
(1,106 MiB against 813 MiB).
<!-- /gen:bench-stats -->

## All individuals of one chromosome

<!-- gen:bench-pooled -->
The input is chromosome 19 of the 1000 Genomes high-coverage panel with all
3,202 individuals: 6,404 haplotypes and 1,380,923 biallelic SNPs, of which
160,844 have MAF 0.05 or more. Every tool computed iHS and applied the MAF
filter itself.

| Threads | Tool | Wall | CPU | Peak memory | Time over houki's |
|---:|---|---:|---:|---:|---:|
| 1 | houki | 8.26 s | 8.2 s | 154 MiB | |
| | selscan | 29.2 s | 45.0 s | 204 MiB | 3.5× |
| | selscan-classic | 518.5 s | 539.9 s | 196 MiB | 63× |
| | gensel | 9.15 s | 9.2 s | 256 MiB | 1.1× |
| | tidygensel | 19.5 s | 20.5 s | 4.4 GiB | 2.4× |
| 8 | houki | 1.15 s | 9.4 s | 159 MiB | |
| | selscan | 17.5 s | 46.8 s | 196 MiB | 15× |
| | selscan-classic | 81.3 s | 548.1 s | 200 MiB | 71× |
| | gensel | 1.91 s | 14.3 s | 258 MiB | 1.7× |
| | tidygensel | 6.72 s | 34.7 s | 4.4 GiB | 5.8× |
| 22 | houki | 0.53 s | 11.2 s | 196 MiB | |
| | selscan | 16.9 s | 56.1 s | 201 MiB | 32× |
| | selscan-classic | 42.9 s | 641.3 s | 198 MiB | 81× |
| | gensel | 1.29 s | 25.4 s | 258 MiB | 2.4× |
| | tidygensel | 6.15 s | 69.8 s | 4.4 GiB | 12× |
| 44 | houki | 0.34 s | 12.9 s | 256 MiB | |
| | selscan | 16.7 s | 64.2 s | 202 MiB | 49× |
| | selscan-classic | 31.3 s | 714.1 s | 192 MiB | 92× |
| | gensel | 1.07 s | 41.6 s | 266 MiB | 3.1× |
| | tidygensel | 6.19 s | 134.5 s | 4.4 GiB | 18× |

Every tool writes the same 160,059 loci as houki. tidygensel's time includes
importing the VCF (11.1 s of its 19.5 s at one thread).
<!-- /gen:bench-pooled -->

## Many populations in one run

<!-- gen:bench-populations -->
Here iHS and nSL are computed in each of the 26 populations of the same file
(74 to 179 individuals each). houki (`--pops`), gensel and tidygensel read
the one file with a list of the samples of each population, and score every
population in one run.

| Threads | Tool | Wall | CPU | Peak memory | Time over houki's |
|---:|---|---:|---:|---:|---:|
| 1 | houki | 17.1 s | 17.2 s | 272 MiB | |
| | gensel | 25.0 s | 25.0 s | 1.6 GiB | 1.5× |
| | tidygensel | 36.5 s | 40.3 s | 9.9 GiB | 2.1× |
| 8 | houki | 2.40 s | 19.0 s | 371 MiB | |
| | gensel | 5.31 s | 34.2 s | 1.7 GiB | 2.2× |
| | tidygensel | 13.0 s | 57.1 s | 10.0 GiB | 5.4× |
| 22 | houki | 1.44 s | 22.2 s | 412 MiB | |
| | gensel | 3.58 s | 52.3 s | 1.8 GiB | 2.5× |
| | tidygensel | 11.1 s | 93.8 s | 10.1 GiB | 7.7× |
| 44 | houki | 1.13 s | 25.2 s | 482 MiB | |
| | gensel | 3.00 s | 79.8 s | 1.9 GiB | 2.7× |
| | tidygensel | 10.6 s | 158.8 s | 10.3 GiB | 9.4× |

selscan reads one VCF per population. Cutting the 26 files with `bcftools
view -S` took 38 minutes at one thread, which is not in the table. houki ran
on the same files, one run per population, and each row is the sum of those
runs.

| Threads | Tool | Wall | CPU | Peak memory | Time over houki's |
|---:|---|---:|---:|---:|---:|
| 1 | houki | 46.3 s | 44.3 s | 66 MiB | |
| | selscan | 112.0 s | 142.5 s | 107 MiB | 2.4× |
| | selscan-classic | 949.8 s | 1,047 s | 107 MiB | 21× |
| 8 | houki | 5.56 s | 44.0 s | 56 MiB | |
| | selscan | 86.7 s | 152.9 s | 108 MiB | 16× |
| | selscan-classic | 184.5 s | 1,135 s | 106 MiB | 33× |
| 22 | houki | 2.68 s | 53.8 s | 71 MiB | |
| | selscan | 86.4 s | 193.4 s | 106 MiB | 32× |
| | selscan-classic | 120.2 s | 1,399 s | 102 MiB | 45× |
| 44 | houki | 1.79 s | 57.9 s | 86 MiB | |
| | selscan | 87.5 s | 224.4 s | 103 MiB | 49× |
| | selscan-classic | 105.9 s | 1,618 s | 99 MiB | 59× |

Every tool writes the same 8,033,662 loci as houki.
<!-- /gen:bench-populations -->

## Two populations

<!-- gen:bench-xp -->
XP-EHH and XP-nSL on chromosome 1 of the same panel, CEU (99 individuals)
against CHB (103), on the 1,369,105 biallelic SNPs that vary in the two
together. No MAF filter applies. houki, gensel and tidygensel read one file
and two lists of samples and compute both statistics in one run. selscan
reads one VCF per population, cut beforehand in 61 seconds that are not in
the table, and runs once per statistic, so its rows are the sum of two runs.

| Threads | Tool | Wall | CPU | Peak memory | Time over houki's |
|---:|---|---:|---:|---:|---:|
| 1 | houki | 5.66 s | 5.7 s | 438 MiB | |
| | selscan | 35.7 s | 40.5 s | 730 MiB | 6.3× |
| | selscan-classic | 405.8 s | 410.4 s | 561 MiB | 72× |
| | gensel | 7.77 s | 7.8 s | 437 MiB | 1.4× |
| | tidygensel | 9.01 s | 10.1 s | 718 MiB | 1.6× |
| 8 | houki | 0.75 s | 6.0 s | 234 MiB | |
| | selscan | 22.6 s | 42.3 s | 730 MiB | 30× |
| | selscan-classic | 66.9 s | 475.8 s | 763 MiB | 89× |
| | gensel | 1.96 s | 10.7 s | 521 MiB | 2.6× |
| | tidygensel | 3.59 s | 14.6 s | 777 MiB | 4.8× |
| 22 | houki | 0.36 s | 7.5 s | 263 MiB | |
| | selscan | 21.8 s | 49.5 s | 728 MiB | 61× |
| | selscan-classic | 36.9 s | 582.4 s | 753 MiB | 102× |
| | gensel | 1.58 s | 16.7 s | 486 MiB | 4.4× |
| | tidygensel | 3.15 s | 22.6 s | 789 MiB | 8.8× |
| 44 | houki | 0.24 s | 8.2 s | 262 MiB | |
| | selscan | 21.4 s | 54.5 s | 725 MiB | 89× |
| | selscan-classic | 28.5 s | 676.7 s | 747 MiB | 119× |
| | gensel | 1.31 s | 26.1 s | 495 MiB | 5.5× |
| | tidygensel | 3.32 s | 38.3 s | 776 MiB | 14× |

Every tool writes the same 2,737,530 loci as houki.
<!-- /gen:bench-xp -->

## How far a curve reaches

<!-- gen:bench-reach -->
The first input is a simulated hard sweep: 20,000 haplotypes on 10 Mb with
798,467 rows, the selected allele taken from 0.1 to 0.9 in the middle
(`bench/scenarios.py`, msprime). iHS ran at one thread with the curves
stopped 50 kb to 5 Mb from the core (`--max-extend`). Wall time in seconds
(classic is selscan's classic engine):

| Bound | houki | selscan | classic | gensel | tidygensel |
|---:|---:|---:|---:|---:|---:|
| 50 kb | 3.93 | 34.3 | 366 | 8.06 | 27.3 |
| 100 kb | 3.95 | 34.3 | 655 | 8.02 | 27.7 |
| 250 kb | 3.97 | 34.2 | 1,479 | 8.16 | 27.6 |
| 500 kb | 4.01 | 34.5 | 2,670 | 8.21 | 27.6 |
| 1 Mb | 4.08 | 34.5 | 4,900 | 8.21 | 27.8 |
| 2 Mb | 4.17 | 35.0 | stopped | 8.25 | 27.6 |
| 5 Mb | 4.40 | 35.8 | | 8.42 | 28.1 |

selscan-classic was stopped at its limit of 2 h at 2 Mb, and larger bounds
were not run.

The second input is chr19:10,000,001–15,000,000 of the 1000 Genomes file
above, 6,404 haplotypes and 116,041 rows. nSL ran at one thread with the
curves stopped 10 to 1,000 sites from the core (`--max-extend-nsl`). Wall
time in seconds:

| Bound | houki | selscan | classic | gensel | tidygensel |
|---:|---:|---:|---:|---:|---:|
| 10 sites | 0.42 | 1.85 | 2.62 | 0.63 | 2.09 |
| 25 sites | 0.51 | 1.87 | 4.70 | 0.63 | 2.12 |
| 50 sites | 0.55 | 1.89 | 8.47 | 0.65 | 2.11 |
| 100 sites | 0.62 | 1.96 | 16.7 | 0.68 | 2.14 |
| 250 sites | 0.72 | 2.12 | 44.5 | 0.77 | 2.24 |
| 500 sites | 0.81 | 2.39 | 93.7 | 0.88 | 2.33 |
| 1,000 sites | 0.87 | 2.70 | 172 | 0.99 | 2.44 |
<!-- /gen:bench-reach -->

## Haplotypes

Every tool ran on the same 1 Mb with 10 to 1,000,000 haplotypes, at
1, 8, 22 and 44 threads. The input is the first 1 Mb of the panel in "One
million haplotypes" below, and nested subsets of its haplotypes
(`bench/tools.py`, set `sim`). The common input has 1,296 to 1,382 loci.
Settings and commands are the same as in "Method". Jobs under 30 s ran
three times, and the fastest run counts. The first table is at one thread.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/haplotypes-dark.svg">
  <img src="figures/haplotypes.svg" alt="Six panels. Four show wall time against the number of haplotypes, 10 to one million, at 1, 8, 22 and 44 threads, for houki, selscan with each of its two engines, gensel, tidygensel, hapbin and rehh on the same simulated 1 Mb; one shows peak memory at one thread; one shows each tool's time over houki's at 100,000 haplotypes by thread count. From 10,000 haplotypes on, houki is the fastest at every thread count and gensel the second; below that, both take a few hundredths of a second at most.">
</picture>

<!-- gen:bench-haplotypes -->
| Haplotypes | Tool | Wall | Peak memory |
|---:|---|---:|---:|
| 10 | houki | < 0.01 s | 5.7 MiB |
| | selscan | < 0.01 s | 5.7 MiB |
| | selscan-classic | 0.01 s | 5.7 MiB |
| | gensel | < 0.01 s | 22 MiB |
| | tidygensel | 0.70 s | 149 MiB |
| | hapbin | 0.01 s | 5.1 MiB |
| | rehh | 0.24 s | 78 MiB |
| 100 | houki | < 0.01 s | 5.7 MiB |
| | selscan | 0.01 s | 5.7 MiB |
| | selscan-classic | 0.11 s | 5.7 MiB |
| | gensel | 0.01 s | 22 MiB |
| | tidygensel | 0.70 s | 147 MiB |
| | hapbin | 0.10 s | 4.4 MiB |
| | rehh | 0.44 s | 93 MiB |
| 1,000 | houki | 0.01 s | 5.7 MiB |
| | selscan | 0.02 s | 6.4 MiB |
| | selscan-classic | 0.76 s | 6.4 MiB |
| | gensel | 0.01 s | 22 MiB |
| | tidygensel | 0.70 s | 149 MiB |
| | hapbin | 0.75 s | 5.1 MiB |
| | rehh | 3.28 s | 149 MiB |
| 10,000 | houki | 0.03 s | 8.1 MiB |
| | selscan | 0.14 s | 8.4 MiB |
| | selscan-classic | 5.81 s | 7.7 MiB |
| | gensel | 0.04 s | 28 MiB |
| | tidygensel | 0.76 s | 160 MiB |
| | hapbin | 14.0 s | 13 MiB |
| | rehh | 76.7 s | 453 MiB |
| 100,000 | houki | 0.21 s | 25 MiB |
| | selscan | 1.23 s | 27 MiB |
| | selscan-classic | 56.5 s | 22 MiB |
| | gensel | 0.31 s | 47 MiB |
| | tidygensel | 1.16 s | 224 MiB |
| | hapbin | 401 s | 193 MiB |
| | rehh | 5,253 s | 3.3 GiB |
| 1,000,000 | houki | 2.00 s | 202 MiB |
| | selscan | 12.8 s | 223 MiB |
| | selscan-classic | 611 s | 184 MiB |
| | gensel | 3.59 s | 295 MiB |
| | tidygensel | 5.57 s | 912 MiB |
| | hapbin | 10,517 s | 2.0 GiB |

rehh ran out of its 3 h limit at 250,000 haplotypes, so its larger sizes
were not run. houki's runs under 1,000 haplotypes took less than GNU time's
resolution of 10 ms, shown as < 0.01 s. At one million haplotypes the other
tools take these multiples of houki's time: selscan 6.4×, selscan-classic
305×, gensel 1.8×, tidygensel 2.8× and hapbin 5,258×.

Wall time in seconds by thread count (classic is selscan's classic engine):

| Haplotypes | Threads | houki | selscan | classic | gensel | tidygensel | hapbin | rehh |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100,000 | 1 | 0.21 | 1.23 | 56.5 | 0.31 | 1.16 | 401 | 5,253 |
| | 8 | 0.08 | 0.81 | 7.74 | 0.14 | 0.93 | 80.9 | 1,157 |
| | 22 | 0.09 | 0.84 | 3.58 | 0.14 | 0.95 | 55.1 | 1,158 |
| | 44 | 0.10 | 0.85 | 2.21 | 0.15 | 0.96 | 51.6 | 1,164 |
| 1,000,000 | 1 | 2.00 | 12.8 | 611 | 3.59 | 5.57 | 10,517 | |
| | 8 | 0.68 | 8.44 | 84.5 | 1.63 | 3.05 | 1,716 | |
| | 22 | 0.69 | 8.46 | 39.2 | 1.62 | 3.14 | 1,024 | |
| | 44 | 0.70 | 8.59 | 29.9 | 1.70 | 3.31 | 773 | |
<!-- /gen:bench-haplotypes -->

With only about 1,400 loci, houki has little work to divide between
threads. At one million haplotypes its time falls threefold up to 8
threads and changes little after that. gensel and selscan stop gaining at
8 threads too. hapbin and selscan's classic engine keep gaining from more
threads, so their ratios to houki shrink as threads are added. Real
chromosomes have far more loci, and "Threads" below shows how houki scales
on them.

## Simulated panels

houki's times come from `bench/baseline.json` and are the minimum of seven
runs. selscan ran once per row with the command below
(`bench/headtohead.py`). The panels are defined in `bench/cases.json` and
simulated with msprime ([simulation.md](simulation.md)).

```sh
selscan --ihs --ihs-detail --pmap --vcf <panel> --threads <n> \
    --max-extend 1000000 --maf 0.05 --cutoff 0.05
```

<!-- gen:bench-simulated -->
| Panel | Haplotypes / length | Threads | houki | selscan | Ratio | houki peak RSS |
|---|---|---|---|---|---|---|
| dense | 100 / 100 Mb | 1 | 0.22 s | 0.9 s | 3.9× | 30 MiB |
| | | 22 | 0.031 s | 0.3 s | 9.6× | 47 MiB |
| | | 44 | 0.028 s | 0.3 s | 11× | 52 MiB |
| | | 88 | 0.029 s | 0.3 s | 11× | 52 MiB |
| mid | 2,000 / 10 Mb | 1 | 0.12 s | 0.5 s | 3.8× | 24 MiB |
| | | 22 | 0.028 s | 0.1 s | 3.9× | 52 MiB |
| | | 44 | 0.032 s | 0.1 s | 3.8× | 97 MiB |
| | | 88 | 0.032 s | 0.1 s | 4.7× | 96 MiB |
| cohort | 10,000 / 5 Mb | 1 | 0.47 s | 2.1 s | 4.4× | 24 MiB |
| | | 22 | 0.058 s | 0.5 s | 7.8× | 59 MiB |
| | | 44 | 0.058 s | 0.5 s | 7.9× | 102 MiB |
| | | 88 | 0.059 s | 0.5 s | 8.0× | 106 MiB |
| long | 100 / 772 Mb | 1 | 1.73 s | 5.9 s | 3.4× | 210 MiB |
| | | 22 | 0.13 s | 2.1 s | 16× | 115 MiB |
| | | 44 | 0.11 s | 2.2 s | 19× | 150 MiB |
| | | 88 | 0.11 s | 2.1 s | 19× | 152 MiB |

selscan's peak RSS on these panels is 68–142 MiB (dense), 14–96 MiB (mid),
16–97 MiB (cohort) and 515–527 MiB (long).
<!-- /gen:bench-simulated -->

## One million haplotypes

<!-- gen:bench-m1 -->
This simulated panel has 1,000,000 haplotypes on one 10 Mb chromosome, with
71,961 rows and 14,893 loci at MAF 0.05 (`bench/scale_sim.py`, msprime). The
other tools (selscan, gensel and tidygensel) ran iHS once per thread count.
selscan v3.2.0 ran with `--ihs --pmap --maf 0.05 --cutoff 0.05` and its
default `--max-extend` (1 Mb, as houki's). Its classic engine ran at one
thread only. houki's figures are medians of two or three runs
(`bench/refresh.py`, stage `m1`). All runs were timed with GNU `time -v`,
one job at a time.

| | Threads | Runs | Wall | Load | Scan | Peak RSS |
|---|---|---|---|---|---|---|
| houki `--ihs` | 1 | 2 | 29.4 s | 19.4 s | 9.90 s | 1.8 GiB |
| houki `--ihs --nsl` | 1 | 3 | 29.7 s | 19.5 s | 10.1 s | 1.8 GiB |
| houki `--ihs --nsl` | 22 | 3 | 3.20 s | 1.34 s | 1.74 s | 2.1 GiB |
| selscan | 1 | 1 | 233 s | | | 1.8 GiB |
| selscan | 22 | 1 | 131 s | | | 2.4 GiB |
| selscan-classic | 1 | 1 | 11,431 s (3.2 h) | | | 1.8 GiB |
| gensel | 1 | 1 | 59.6 s | | | 1.9 GiB |
| gensel | 22 | 1 | 10.3 s | | | 2.6 GiB |
| tidygensel | 1 | 1 | 142 s | 75.1 s | 64.1 s | 33.7 GiB |
| tidygensel | 22 | 1 | 95.4 s | 74.2 s | 18.4 s | 34.3 GiB |

At one thread the other tools take these multiples of houki's time for iHS:
selscan 7.9×, selscan-classic 388×, gensel 2.0× and tidygensel 4.8×. At 22
threads, against houki's run of iHS and nSL together, they are selscan 41×,
gensel 3.2× and tidygensel 30×. houki's peak RSS is 1.8 GiB, about the same
as selscan's (1.8 GiB). Loading takes 66% of houki's run at one thread and
42% at 22. The two one-thread rows show that the load does not depend on the
statistics. tidygensel's load is its import of the VCF into a file of one
byte per genotype, which is also what its memory holds.

houki reports every one of selscan's 13,851 loci, with identical allele
frequencies. iHH agrees within selscan's printed digits (6.7e-5 relative at
most), and iHS within 5.0e-6.
<!-- /gen:bench-m1 -->

## Chromosome scale

<!-- gen:bench-large -->
These panels use the model of "One million haplotypes"
(`bench/scale_sim.py`). The 250 Mb panel has 1,000,000 haplotypes on one
chromosome, with 1,789,792 rows, 367,094 loci at MAF 0.05 and 74 GB of bgzip
VCF. houki ran at every thread count shown and the other tools at 44
threads, once each and without normalisation. The genome is the 22 human
autosomes at their GRCh38 lengths, one file each, with 20,590,137 rows,
4,218,812 loci and 0.85 TB in total. Its times are summed over the files,
and its peak memory is the largest of them.

| Panel | Tool | Statistics | Threads | Wall | Load | Scan | Peak RSS |
|---|---|---|---:|---:|---:|---:|---:|
| 250 Mb | houki | iHS, nSL | 44 | 40 s | 26 s | 12 s | 43.7 GiB |
| | selscan | iHS | 44 | 55.6 min | | | 45.5 GiB |
| | selscan-classic | iHS | 44 | 4.5 h | | | 43.6 GiB |
| | gensel | iHS | 44 | 3.4 min | | | 45.7 GiB |
| | houki | iHS, nSL | 22 | 53 s | 32 s | 19 s | 43.2 GiB |
| | houki | iHS | 1 | 12.1 min | 8.0 min | 4.1 min | 42.8 GiB |
| Genome | houki | iHS, nSL | 44 | 25.1 min | 21.9 min | 2.9 min | 42.9 GiB |

Loading takes 65% of the 44-thread run, in which houki decompresses and
parses 2,881 MB of bgzip per second (139.3 GB of VCF text). Memory is the
panel itself, one bit per haplotype and locus (43 GiB here). At 44 threads
the other tools take these multiples of houki's time: selscan 84×,
selscan-classic 406× and gensel 5.2×. selscan ran as `selscan --ihs --pmap
--maf 0.05 --cutoff 0.05`. Of selscan's 365,874 loci, houki reports all of
them, with iHS within 5.0e-6 and iHH within 8.7e-5 relative. The 250 Mb file
was read from the file-system cache, not from disk. The genome's 0.9 TB do
not fit in that cache (503 GiB of memory), so it was read mostly from hard
drives in a ZFS pool. There houki loaded 647 MB of bgzip per second, so the
disks limit the genome's load, not decompression and parsing. The genome
takes 37.9× as long as the chromosome and has 11.5× its loci.
<!-- /gen:bench-large -->

## Reading a region

With an index beside a bgzip VCF, `--region` starts reading at the region
instead of at the top of the file ([usage.md](usage.md#index)). The table
shows the load time with and without the index. The simulated panel has
1,000,000 haplotypes on 10 Mb, and the region is 100 kb at 9 Mb. On the
chicken panel, the region is 1 Mb on chromosomes 5, 28 and Z.

| Panel | Threads | Without index | With index |
|---|---:|---:|---:|
| Simulated | 22 | 1.36 s | 0.36 s |
| Chicken | 8 | 0.12–0.19 s | 0.01–0.02 s |

## Threads

houki's wall time by thread count, from `bench/baseline.json` (minimum of
seven runs):

<!-- gen:bench-threads -->
| Panel | 1 | 8 | 22 | 44 | 88 | Speedup | Load |
|---|---:|---:|---:|---:|---:|---:|---:|
| small | 0.023 | 0.012 | 0.010 | | | 2.3× | 52% |
| dense | 0.220 | 0.042 | 0.031 | 0.028 | 0.029 | 7.8× | 44% |
| mid | 0.121 | 0.036 | 0.028 | 0.032 | 0.032 | 4.3× | 54% |
| cohort | 0.471 | 0.094 | 0.058 | 0.058 | 0.059 | 8.1× | 66% |
| long | 1.727 | 0.240 | 0.135 | 0.114 | 0.111 | 15.5× | 26% |

The columns 1 to 88 are thread counts, with wall time in seconds. Speedup is
the best of them against one thread, and load is the share of the run spent
reading the VCF at 22 threads.
<!-- /gen:bench-threads -->

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/threads-dark.svg">
  <img src="figures/threads.svg" alt="Left: houki's speedup over one thread, 1 to 88 threads, on the simulated panels and the chicken genome; at 44 threads the chicken genome reaches 19 times and long 16; dense, cohort and mid, which take 20 to 60 ms there, reach 5 to 11. Right: wall time of every tool on chicken chr10 by thread count; houki is the fastest at every thread count, 5 times faster than gensel and 24 times faster than selscan at 44.">
</picture>

The left panel shows houki's speedup over its own one-thread time, with
the chicken genome as one file (`bench/plots.py measure`, fastest of three
runs). The right panel shows every tool on chicken chr10 with the common
input (`bench/tools.py`).

- Threads take chunks of a chromosome, and each chunk has an overlap that
  is scanned and then discarded ([algorithm.md](algorithm.md)). Short
  panels have little to divide.
- At many threads, much of the remaining time goes to reading the VCF. On
  cohort, a 1.76 GB plain VCF of 10,000 haplotypes, reading takes 66% of the
  run at 22 threads.
- Hyperthreads add nothing, because the scan runs from cache at over four
  instructions per cycle. At 88 threads the simulated panels take within 3%
  of their time at 44. houki's default is the number of physical cores.

## A second machine

All other sections ran on the Xeon listed under "Measured". This one is a
desktop processor with a smaller cache (36 MB L3) and two kinds of core.
houki ran iHS and nSL on 1,000,000 haplotypes over 10 Mb, from a warm
cache, once per row (`bench/portable.py diagnose`).

<!-- gen:bench-second -->
13th Gen Intel Core i9-13900K (24 cores, 32 threads), 61 GiB, Linux 7.0.

| Threads | CPUs | Load | Scan | Wall |
|---|---|---|---|---|
| 2 | any | 56.0 s | 31.7 s | 87.9 s |
| 4 | any | 28.7 s | 17.1 s | 45.9 s |
| 8 | any | 15.3 s | 10.0 s | 25.3 s |
| 16 | any | 11.8 s | 10.1 s | 22.0 s |
| 8 | performance cores, one thread per core | 15.2 s | 9.6 s | 24.9 s |
| 16 | performance cores, both hyperthreads | 13.8 s | 9.7 s | 23.6 s |
| 16 | efficiency cores | 14.0 s | 11.3 s | 25.4 s |
<!-- /gen:bench-second -->

- The scan scales up to 8 threads. 16 threads are no faster than 8.
- Reading the VCF scales up to 16 threads, where it takes about half the
  run.
- The 8 performance cores alone (one thread each) and the 16 efficiency
  cores alone each come within 15% of 16 threads on any cores.
- One thread was not measured on this machine. Times for the chicken
  genome varied several-fold between repeats of the same binary there, so
  they are not shown.

## The recorded baseline

`bench/baseline.json` holds the full suite (`bench/run.py --tier all`),
with every case repeated seven times. It also records the processor model
and the commit it was made at. `make bench-standard` and `make bench-large`
compare a build with it ([testing.md](testing.md)). The comparison only
fails a build on a machine with the same processor model and core count.

### Peak RSS

Peak RSS varies between runs of the same binary. The seven runs on dense
at 8 threads ranged from 23.8 to 26.3 MiB. The baseline therefore records
the minimum over the repeats, as it does for wall time. A case fails only
when an increase is also larger than the spread between the best and the
worst repeat in the baseline. That spread is 0–15%, largest on cohort at 8
threads. At one thread mid and cohort sit at the process floor of about
24 MiB. cohort, for example, streams a 1.76 GB VCF into a packed panel of
about 5 MB. On both, peak RSS grows with the thread count up to the
number of physical cores, to 97 MiB on mid and 103 MiB on cohort at 44
threads.

## Reproducing

From a fresh clone, one command downloads 1000 Genomes chromosome 22
(about 450 MB) and keeps the biallelic SNPs of the 120 unrelated YRI
samples. It then builds <!-- gen:bench-reproduce-selscan -->selscan v3.2.0<!-- /gen:bench-reproduce-selscan --> and houki, runs iHS with both
and prints a comparison.

```sh
scripts/reproduce.sh [DIR] [THREADS]
```

It needs curl, bcftools, git, make, a C++ compiler with zlib, cargo and
awk. `DIR` (default `./reproduce`) keeps the downloads and outputs, and a
second run skips what is already there.

<!-- gen:bench-reproduce -->
On the Xeon at 44 threads:

```
1000 Genomes chr22, YRI, 240 haplotypes; iHS, unstandardised; 44 threads
tool               wall (s)   peak (MiB)       loci
houki                  0.06           30     125371
selscan 3.2.0          2.25           70     125371

selscan takes 38 times as long as houki.
Of 125371 selscan loci, 125371 are in houki's output; iHH1 and iHH0 are within 1% of
selscan's at 100.00% of them; the largest difference in iHS is 5.0e-06.
```
<!-- /gen:bench-reproduce -->

`make refresh` re-runs everything these pages report and regenerates
their tables ([testing.md](testing.md)). The bench scripts can also be run
one at a time.

```sh
make selscan panels build
make bench-large                              # houki, all thread counts
python3 bench/tools.py prepare && python3 bench/tools.py run   # every tool
python3 bench/tools.py report                 # the "Real data" tables
python3 bench/headtohead.py out/h2h.json plan.json   # houki and selscan
python3 bench/threadprof.py data/bench/dense.vcf 88  # per-thread profile
```

hapbin and rehh are in the flake (`nix develop`). A `headtohead.py` plan is
a JSON list of `[name, vcf, max_extend, [threads], [tools]]`. It runs
`target/release/houki`, or the binary named in `$HOUKI`.

## References

Maclean CA, Chue Hong NP, Prendergast JGD (2015). hapbin: an efficient
program for performing haplotype-based scans for positive selection in
large genomic datasets. *Molecular Biology and Evolution* 32:3027–3029.
doi:10.1093/molbev/msv172

Gautier M, Vitalis R (2012). rehh: an R package to detect footprints of
selection in genome-wide SNP data from haplotype structure.
*Bioinformatics* 28:1176–1177. doi:10.1093/bioinformatics/bts115

Gautier M, Klassmann A, Vitalis R (2017). rehh 2.0: a reimplementation of
the R package rehh to detect positive selection from haplotype structure.
*Molecular Ecology Resources* 17:78–90. doi:10.1111/1755-0998.12634

Szpiech ZA, Hernandez RD (2014). selscan: an efficient multithreaded program
to perform EHH-based scans for positive selection. *Molecular Biology and
Evolution* 31:2824–2827. doi:10.1093/molbev/msu211

Han J-X, Manica A (2026). tidygensel and gensel: exact EHH-based selection
scans with the positional Burrows-Wheeler transform. *bioRxiv*.
doi:10.64898/2026.12.15.774234
