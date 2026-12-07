# Benchmarks

This page compares houki's speed with selscan, hapbin and rehh on public
real data and on simulated panels, and shows what limits houki's own speed.

## Measured

<!-- gen:bench-measured -->
| Tool | Version |
|---|---|
| houki | 1.0.0 |
| selscan | v3.1.0 |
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
| Chicken genome | 44 | houki | 1.68 s | |
| | 44 | selscan | 199 s | 118× |
| | 44 | hapbin | 163 s | 97× |
| | 44 | rehh | 2,743 s | 1,633× |
| 1000 Genomes YRI | 44 | houki | 2.78 s | |
| | 44 | selscan | 89.0 s | 32× |
| | 44 | hapbin | 99.3 s | 36× |
| | 44 | rehh | 2,054 s | 739× |
| One million haplotypes | 1 | houki | 185 s | |
| | 1 | selscan | 11,278 s | 61× |

The chicken genome has 98 haplotypes on 33 chromosomes and 10.0 million
loci. The 1000 Genomes set is the YRI samples, 240 haplotypes (122 on chrX)
on chromosomes 1–22 and X, with 8.7 million loci. One million haplotypes is
a simulated 10 Mb chromosome, which selscan ran at one thread only.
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

hapbin cannot read a VCF. It reads IMPUTE haplotypes and a map made from
the same VCF, and the time for that conversion is not included in its
results. rehh's time includes reading the VCF into R.

Each tool runs once per chromosome, and the figure for a genome is the sum
over its chromosomes. The one-thread rows sum chromosomes 10 and 22 of each
set. Where the tools have the same settings, they are set alike. The EHH
cutoff is 0.05, gaps over 20 kb are scaled, and curves stop 1 Mb from the
core (rehh has no such bound). Loci whose curve reaches a chromosome end are
not scored. The commands are:

```sh
houki --ihs <vcf> --no-norm --threads <n>
selscan --ihs --pmap --vcf <vcf> --threads <n>
OMP_NUM_THREADS=<n> ihsbin --hap <hap> --map <map> --cutoff 0.05 --minmaf 0.05 \
    --scale 20000 --max-extend 1000000 --binom
```

```r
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
  <img src="figures/tools.svg" alt="Four panels, one row for the chicken and one for the 1000 Genomes YRI chromosomes: wall time and peak memory per chromosome against its number of loci, at 44 threads, for houki, selscan, hapbin and rehh. houki is one to three orders of magnitude faster than the others on every chromosome but the smallest, where its runs take hundredths of a second and uses the least memory on the larger ones.">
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
| 44 | houki | 1.68 s | 44.7 s | 238 MiB | |
| | selscan | 198.7 s | 8,504 s | 856 MiB | 118× |
| | hapbin | 163.4 s | 5,251 s | 892 MiB | 97× |
| | rehh | 2,743 s | 88,928 s | 5,028 MiB | 1,633× |
| 1 (chr10 and chr22) | houki | 0.64 s | 0.7 s | 46 MiB | |
| | selscan | 161.7 s | 166.8 s | 96 MiB | 253× |
| | hapbin | 99.3 s | 99.2 s | 102 MiB | 155× |
| | rehh | 389.5 s | 392.1 s | 547 MiB | 609× |

Peak memory is the largest over the chromosomes. hapbin cannot read a VCF,
so its input was converted beforehand, which took 30.0 s for the genome and
is not in its row. Run as one file of all 33 chromosomes instead of 33 runs,
houki takes 1.15 s ("The chicken genome as one file", below).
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
| 44 | houki | 2.78 s | 92.9 s | 132 MiB | |
| | selscan | 89.0 s | 2,947 s | 311 MiB | 32× |
| | hapbin | 99.3 s | 2,507 s | 308 MiB | 36× |
| | rehh | 2,054 s | 30,470 s | 5,735 MiB | 739× |
| 1 (chr10 and chr22) | houki | 3.53 s | 3.5 s | 94 MiB | |
| | selscan | 109.3 s | 114.9 s | 198 MiB | 31× |
| | hapbin | 95.2 s | 95.2 s | 199 MiB | 27× |
| | rehh | 543.8 s | 560.9 s | 3,478 MiB | 154× |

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
| | hapbin | 99.998% | 1.0000 | 98.8% | 3.7e-6 |
| | rehh | 100% | 1.0000 | 99.6% | 5.9e-5 |
| YRI, chr1–22 and X | selscan | 100% | 1.0000 | 100% | 1.1e-5 |
| | hapbin | 99.9996% | 1.0000 | 99.0% | 1.1e-5 |
| | rehh | 100% | 1.0000 | 99.0% | 6.9e-4 |
<!-- /gen:bench-agreement -->

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/agreement-dark.svg">
  <img src="figures/agreement.svg" alt="Density of houki's ln(iHH1/iHH0) against selscan's, hapbin's and rehh's on the chicken genome: every locus lies on the diagonal for selscan, with a narrow spread for hapbin and rehh.">
</picture>

The tests compare every statistic and its normalisation with selscan on a
committed fixture ([testing.md](testing.md)).
[compatibility.md](compatibility.md) compares every statistic on real data.

### Load and scan

Each tool's own timers split its run into reading the input and the scan
(`bench/phases.py`). This table is for 1,000,000 haplotypes (see
"Haplotypes" below) at 44 threads.

| Tool | Load | Scan | Wall |
|---|---:|---:|---:|
| houki | 0.24 s | 3.85 s | 4.11 s |
| selscan | 2.97 s | 26.6 s | 29.6 s |
| hapbin | 6.18 s | 769 s | 776 s |
| hapbin, binary input | 0.10 s | 767 s | 767 s |

Decompressing the VCF alone with `zcat` on one thread takes 2.06 s. houki
decompresses in parallel, while selscan reads at about the speed of `zcat`.
hapbin reads its input as uncompressed text, and its load time here also
includes writing the output. In its own binary format (made by
`hapbinconv` in 6.5 s), the input loads in 0.1 s. On chicken chr10, human
chr22 and 100,000 haplotypes, at one and at 44 threads, every tool except
rehh loads in under a second, and rehh takes 12 to 77 s. The real
differences between the tools are in the scan.

## The chicken genome as one file

<!-- gen:bench-genome -->
Here houki reads the whole chicken file (`data/bench/real.vcf.gz`, 12.8
million rows and 11.3 million loci at MAF 0.05) and runs all 33 chromosomes
at once. Times are the minimum of five runs.

| Threads | `--ihs --no-norm` | Peak RSS |
|---|---|---|
| 22 | 1.84 s | 487 MiB |
| 44 | 1.15 s | 599 MiB |
| 88 | 1.19 s | 643 MiB |

With every default, houki also normalises and writes window summaries in the
same run. These times are at 44 threads, again the minimum of five runs.

| Statistics | Wall | Peak RSS |
|---|---|---|
| `--ihs` | 1.82 s | 770 MiB |
| `--ihs --nsl` | 2.91 s | 1,065 MiB |
| `--ihs --nsl --ihh12 --h12` | 5.02 s | 1,066 MiB |

Of the 1.82 s, loading takes 0.22 s and the scan 0.96 s. The rest goes to
normalisation and windows. The runs with more statistics varied more between
repeats on the shared machine (2.91–7.63 s and 5.02–10.79 s). `--ihs` with
every default at one thread takes 35.5 s (minimum of three).
<!-- /gen:bench-genome -->

## Statistics

<!-- gen:bench-stats -->
houki ran each statistic alone and in the combinations that share a pass,
without normalisation (`--no-norm`): on chicken chr10 at one thread, and on
the whole chicken genome as one file at 44 threads. The XP statistics
compare the first 24 samples with the other 25. Times are the minimum of
five runs of houki 1.1.0, and the peak RSS is the genome run's.

| Statistics | chr10, 1 thread | Genome, 44 threads | Peak RSS |
|---|---:|---:|---:|
| `--ihs` | 0.58 s | 1.14 s | 597 MiB |
| `--nsl` | 0.32 s | 0.72 s | 523 MiB |
| `--ihs --nsl` | 0.79 s | 1.49 s | 714 MiB |
| `--ihh12` | 0.61 s | 1.16 s | 576 MiB |
| `--h12` | 0.08 s | 0.34 s | 507 MiB |
| `--ihs --nsl --ihh12 --h12` | 1.38 s | 2.48 s | 732 MiB |
| `--xpehh` | 0.55 s | 1.11 s | 651 MiB |
| `--xpnsl` | 0.42 s | 0.86 s | 580 MiB |
| `--rsb` | 0.64 s | 1.25 s | 669 MiB |
| `--xpehh --xpnsl` | 0.77 s | 1.51 s | 798 MiB |
| `--xpehh --xpnsl --rsb` | 1.19 s | 2.37 s | 1,039 MiB |
| the same, `--separate-passes` | 1.47 s | 2.64 s | 694 MiB |
| `--unphased --ihs` | 0.61 s | 1.13 s | 676 MiB |
| `--unphased --ihs --nsl` | 0.98 s | 1.74 s | 673 MiB |
| `--unphased --rsb` | 0.55 s | 1.10 s | 680 MiB |
| `--unphased --xpehh --xpnsl --rsb` | 0.97 s | 2.10 s | 1,061 MiB |

XP-EHH, XP-nSL and Rsb share one pass. On chr10 the three take 1.19 s
together, 1.47 s with `--separate-passes` and 1.61 s as three runs. On the
genome the shared pass takes 2.37 s against 2.64 s, but holds more in memory
(1,039 MiB against 694 MiB).
<!-- /gen:bench-stats -->

## Haplotypes

All four tools ran on the same 1 Mb with 10 to 1,000,000 haplotypes, at
1, 8, 22 and 44 threads. The input is the first 1 Mb of the panel in "One
million haplotypes" below, and nested subsets of its haplotypes
(`bench/tools.py`, set `sim`). The common input has 1,296 to 1,382 loci.
Settings and commands are the same as in "Method". Jobs under 30 s ran
three times, and the fastest run counts. The first table is at one thread.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/haplotypes-dark.svg">
  <img src="figures/haplotypes.svg" alt="Six panels. Four show wall time against the number of haplotypes, 10 to one million, at 1, 8, 22 and 44 threads, for houki, selscan, hapbin and rehh on the same simulated 1 Mb; one shows peak memory at one thread; one shows each tool's time over houki's at 100,000 haplotypes by thread count. houki is the fastest at every size and thread count; below 1,000 haplotypes it and hapbin both finish within a few hundredths of a second.">
</picture>

<!-- gen:bench-haplotypes -->
| Haplotypes | Tool | Wall | Peak memory |
|---:|---|---:|---:|
| 10 | houki | < 0.01 s | 4.9 MiB |
| | selscan | 0.10 s | 7.7 MiB |
| | hapbin | 0.01 s | 5.1 MiB |
| | rehh | 0.24 s | 78 MiB |
| 100 | houki | < 0.01 s | 4.9 MiB |
| | selscan | 0.20 s | 7.7 MiB |
| | hapbin | 0.10 s | 4.4 MiB |
| | rehh | 0.44 s | 93 MiB |
| 1,000 | houki | 0.02 s | 5.6 MiB |
| | selscan | 0.71 s | 7.7 MiB |
| | hapbin | 0.75 s | 5.1 MiB |
| | rehh | 3.28 s | 149 MiB |
| 10,000 | houki | 0.09 s | 6.9 MiB |
| | selscan | 5.74 s | 9.1 MiB |
| | hapbin | 14.0 s | 13 MiB |
| | rehh | 76.7 s | 453 MiB |
| 100,000 | houki | 0.80 s | 26 MiB |
| | selscan | 55.3 s | 24 MiB |
| | hapbin | 401 s | 193 MiB |
| | rehh | 5,253 s | 3.3 GiB |
| 1,000,000 | houki | 7.60 s | 206 MiB |
| | selscan | 599 s | 184 MiB |
| | hapbin | 10,517 s | 2.0 GiB |

rehh ran out of its 3 h limit at 250,000 haplotypes, so its larger sizes
were not run. houki's runs under 250 haplotypes took less than GNU time's
resolution of 10 ms, shown as < 0.01 s. At one million haplotypes houki is
79× faster than selscan and 1,384× faster than hapbin.

Wall time by thread count (in brackets, the tool's time over houki's):

| Haplotypes | Threads | houki | selscan | hapbin | rehh |
|---:|---:|---:|---:|---:|---:|
| 100,000 | 1 | 0.80 s | 55.3 s (69×) | 401 s (502×) | 5,253 s (6,566×) |
| | 8 | 0.24 s | 7.70 s (32×) | 80.9 s (337×) | 1,157 s (4,822×) |
| | 22 | 0.20 s | 3.50 s (18×) | 55.1 s (276×) | 1,158 s (5,788×) |
| | 44 | 0.13 s | 2.20 s (17×) | 51.6 s (397×) | 1,164 s (8,953×) |
| 1,000,000 | 1 | 7.60 s | 599 s (79×) | 10,517 s (1,384×) | |
| | 8 | 1.67 s | 85.3 s (51×) | 1,716 s (1,028×) | |
| | 22 | 0.98 s | 38.9 s (40×) | 1,024 s (1,045×) | |
| | 44 | 0.88 s | 29.5 s (33×) | 773 s (878×) | |
<!-- /gen:bench-haplotypes -->

With only about 1,400 loci, houki has little work to divide between
threads. At one million haplotypes its time falls ninefold up to 22
threads and changes little after that. selscan and hapbin keep gaining
from more threads, so the ratios shrink as threads are added. Real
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
| dense | 100 / 100 Mb | 1 | 0.43 s | 28.6 s | 67× | 29 MiB |
| | | 22 | 0.066 s | 1.9 s | 29× | 24 MiB |
| | | 44 | 0.059 s | 1.2 s | 21× | 22 MiB |
| | | 88 | 0.046 s | 0.9 s | 20× | 17 MiB |
| mid | 2,000 / 10 Mb | 1 | 0.33 s | 48.8 s | 150× | 17 MiB |
| | | 22 | 0.083 s | 3.0 s | 36× | 17 MiB |
| | | 44 | 0.080 s | 1.9 s | 24× | 17 MiB |
| | | 88 | 0.080 s | 1.5 s | 19× | 17 MiB |
| cohort | 10,000 / 5 Mb | 1 | 1.55 s | 116.5 s | 75× | 17 MiB |
| | | 22 | 0.48 s | 8.3 s | 17× | 17 MiB |
| | | 44 | 0.48 s | 5.5 s | 12× | 17 MiB |
| | | 88 | 0.48 s | 4.8 s | 10× | 17 MiB |
| long | 100 / 772 Mb | 1 | 3.31 s | 217.7 s | 66× | 215 MiB |
| | | 22 | 0.29 s | 14.2 s | 49× | 129 MiB |
| | | 44 | 0.23 s | 8.5 s | 37× | 138 MiB |
| | | 88 | 0.22 s | 7.0 s | 32× | 137 MiB |

selscan's peak RSS on these panels is 66–73 MiB (dense), 12–13 MiB (mid),
16–17 MiB (cohort) and 472–542 MiB (long).
<!-- /gen:bench-simulated -->

## One million haplotypes

<!-- gen:bench-m1 -->
This simulated panel has 1,000,000 haplotypes on one 10 Mb chromosome, with
71,961 rows and 14,893 loci at MAF 0.05 (`bench/scale_sim.py`, msprime).
selscan v3.1.0 ran once over the whole chromosome at one thread, with `--ihs
--pmap --maf 0.05 --cutoff 0.05` and its default `--max-extend` (1 Mb, as
houki's). houki's figures are medians of two or three runs
(`bench/refresh.py`, stage `m1`). All runs were timed with GNU `time -v`,
one job at a time.

| | Threads | Runs | Wall | Load | Scan | Peak RSS |
|---|---|---|---|---|---|---|
| selscan `--ihs` | 1 | 1 | 11,278 s (3.1 h) | | | 1.8 GiB |
| houki `--ihs` | 1 | 2 | 185 s | 134 s | 51.2 s | 1.8 GiB |
| houki `--ihs --nsl` | 1 | 3 | 181 s | 132 s | 49.1 s | 1.8 GiB |
| houki `--ihs --nsl` | 22 | 3 | 16.0 s | 8.16 s | 7.73 s | 2.2 GiB |

At one thread each, houki's iHS is **61×** faster than selscan's. houki's
peak RSS is 1.8 GiB, about the same as selscan's (1.8 GiB). The two
one-thread houki rows differ in load (134 s and 132 s), which does not
depend on the statistics. selscan was not run at 22 threads (a second ~3 h
job), so no ratio across thread counts is given. At 22 threads load is 51%
of houki's run.

houki reports every one of selscan's 13,851 loci, with identical allele
frequencies. iHH agrees within selscan's printed digits (6.7e-5 relative at
most), and iHS within 5.0e-6.
<!-- /gen:bench-m1 -->

## Chromosome scale

<!-- gen:bench-large -->
These panels use the model of "One million haplotypes"
(`bench/scale_sim.py`). The 250 Mb panel has 1,000,000 haplotypes on one
chromosome, with 1,789,792 rows, 367,094 loci at MAF 0.05 and 74 GB of bgzip
VCF. houki ran at every thread count shown and selscan at 44 threads, once
each and without normalisation. The genome is the 22 human autosomes at
their GRCh38 lengths, one file each, with 20,590,137 rows, 4,218,812 loci
and 0.85 TB in total. Its times are summed over the files, and its peak
memory is the largest of them.

| Panel | Tool | Statistics | Threads | Wall | Load | Scan | Peak RSS |
|---|---|---|---:|---:|---:|---:|---:|
| 250 Mb | houki | iHS, nSL | 44 | 4.1 min | 2.1 min | 1.9 min | 43.5 GiB |
| | selscan | iHS | 44 | 4.6 h | | | 43.6 GiB |
| | houki | iHS, nSL | 22 | 6.6 min | 3.4 min | 3.2 min | 43.2 GiB |
| | houki | iHS | 1 | 1.3 h | 55.0 min | 21.6 min | 42.8 GiB |
| Genome | houki | iHS, nSL | 44 | 47.1 min | 24.4 min | 22.4 min | 42.9 GiB |

Loading takes 52% of the 44-thread run, in which houki decompresses and
parses 583 MB of bgzip per second (28.2 GB of VCF text). Memory is the panel
itself, one bit per haplotype and locus (43 GiB here). selscan 3.1.0, run as
`selscan --ihs --pmap --maf 0.05 --cutoff 0.05`, takes 68× as long as
houki's iHS at 44 threads. Of selscan's 365,874 loci, houki reports all of
them, with iHS within 5.0e-6 and iHH within 8.7e-5 relative. The 250 Mb file
had just been written and was read from the file-system cache, not from
disk. The genome's 0.9 TB do not fit in that cache (503 GiB of memory), so
it was read mostly from hard drives in a ZFS pool. houki still loaded it at
the same rate (581 MB of bgzip per second), so loading is limited by
decompression and parsing, not by the disks. The genome takes 11.6× as long
as the chromosome and has 11.5× its loci.
<!-- /gen:bench-large -->

## Reading a region

With an index beside a bgzip VCF, `--region` starts reading at the region
instead of at the top of the file ([usage.md](usage.md#index)). The table
shows the load time with and without the index. The simulated panel has
1,000,000 haplotypes on 10 Mb, and the region is 100 kb at 9 Mb. On the
chicken panel, the region is 1 Mb on chromosomes 5, 28 and Z.

| Panel | Threads | Without index | With index |
|---|---:|---:|---:|
| Simulated | 22 | 24.1 s | 4.8 s |
| Chicken | 8 | 0.32–0.52 s | 0.02–0.04 s |

## Threads

houki's wall time by thread count, from `bench/baseline.json` (minimum of
seven runs):

<!-- gen:bench-threads -->
| Panel | 1 | 8 | 22 | 44 | 88 | Speedup | Load |
|---|---:|---:|---:|---:|---:|---:|---:|
| small | 0.042 | 0.016 | 0.014 | | | 3.0× | 45% |
| dense | 0.428 | 0.089 | 0.066 | 0.059 | 0.046 | 9.3× | 50% |
| mid | 0.328 | 0.097 | 0.083 | 0.080 | 0.080 | 4.1× | 67% |
| cohort | 1.546 | 0.523 | 0.476 | 0.482 | 0.481 | 3.3× | 82% |
| long | 3.308 | 0.510 | 0.291 | 0.231 | 0.221 | 14.9× | 39% |

The columns 1 to 88 are thread counts, with wall time in seconds. Speedup is
the best of them against one thread, and load is the share of the run spent
reading the VCF at 22 threads.
<!-- /gen:bench-threads -->

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/threads-dark.svg">
  <img src="figures/threads.svg" alt="Left: houki's speedup over one thread, 1 to 88 threads, on the simulated panels and the chicken genome; at 44 threads the chicken genome reaches 23 times, long 17, dense 14, cohort 11 and mid 9. Right: wall time of houki, selscan, hapbin and rehh on chicken chr10 by thread count; houki stays 70 to 600 times below the others.">
</picture>

The left panel shows houki's speedup over its own one-thread time, with
the chicken genome as one file (`bench/plots.py measure`, fastest of three
runs). The right panel shows every tool on chicken chr10 with the common
input (`bench/tools.py`).

- Threads take chunks of a chromosome, and each chunk has an overlap that
  is scanned and then discarded ([algorithm.md](algorithm.md)). Short
  panels have little to divide.
- At many threads, most of the remaining time goes to reading the VCF. On
  cohort, a 1.76 GB plain VCF of 10,000 haplotypes, reading takes 82% of the
  run at 22 threads.
- Hyperthreads add little, because the scan runs from cache at over four
  instructions per cycle. 88 threads are at most about a fifth faster than
  44 (22% on dense). houki's default is the number of physical cores.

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

Peak RSS varies between runs of the same binary. Twelve runs on dense at 8
threads ranged from 25.3 to 29.0 MiB. The baseline therefore records the
minimum over the repeats, as it does for wall time. A case fails only when
an increase is also larger than the spread between the best and the worst
repeat in the baseline. That spread is 0–26%, largest on long at 88
threads. Most cases sit at the process floor of about 17 MiB. cohort, for example,
streams a 1.76 GB VCF into a packed panel of about 5 MB. The
RSS check is therefore informative mainly on long (129–215 MiB) and dense
(17–29 MiB).

## Reproducing

From a fresh clone, one command downloads 1000 Genomes chromosome 22
(about 450 MB) and keeps the biallelic SNPs of the 120 unrelated YRI
samples. It then builds <!-- gen:bench-reproduce-selscan -->selscan v3.1.0<!-- /gen:bench-reproduce-selscan --> and houki, runs iHS with both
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
houki                  0.14           74     125371
selscan 3.1.0          2.37           65     125371

selscan takes 17 times as long as houki.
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
