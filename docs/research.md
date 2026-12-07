# Evaluation of haplotype-based selection statistics

This document evaluates the haplotype statistics that houki computes, on
simulated and real data. Results name the houki version they depend on.

## Contents

1. [Objectives](#1-objectives)
2. [Prerequisites](#2-prerequisites): software, statistics, simulated data,
   real data, evaluation method, experiments
3. [Results](#3-results)
4. [Limitations](#4-limitations)
5. [Reproducibility](#5-reproducibility)
6. [Open questions](#6-open-questions)
7. [References](#7-references)

## 1. Objectives

### 1.1 Background

A selective sweep leaves long haplotypes around the selected site, because
the favoured allele rises in frequency faster than recombination can break
up the haplotype it sits on. Haplotype-based statistics detect this pattern.
They measure how far, from each site, the sampled haplotypes stay identical.

**selscan** (Szpiech & Hernandez 2014, Rahman et al. 2025, 2026) is the
standard implementation of these statistics. **houki** computes the same
statistics from a VCF, with the same results and much faster
(`README.md`). `docs/usage.md` describes its statistics and options,
`docs/compatibility.md` its agreement with selscan 3.1.0 and the few
differences of form that remain, and `docs/algorithm.md` its algorithm.

These statistics are evaluated here.

- **iHS** (Voight et al. 2006) measures whether one allele of a site lies
  on longer haplotypes than the other.
- **nSL** (Ferrer-Admetlla et al. 2014) is iHS with distance counted in
  sites instead of base pairs.
- **iHH12** (Torres et al. 2018, after Garud et al. 2015) measures how long
  haplotypes are shared among all haplotypes, with the two most common
  counted as one. selscan's authors introduced it in selscan 1.2.0 in
  2017, adapting H12 to the integrated EHH of iHS. It was first used in a
  study of background selection (Torres et al. 2018), not in a dedicated
  methods paper.
- **H12** (Garud et al. 2015) measures how often haplotypes are identical
  in a window, with the two most common counted as one.
- **Unphased iHS and nSL** (Szpiech 2024) compute iHS and nSL from
  genotypes, without phase.
- **XP-EHH** (Sabeti et al. 2007) measures whether haplotypes are longer in
  one population than in another.
- **XP-nSL** (Szpiech et al. 2021) is XP-EHH with distance counted in
  sites.

Published evaluations of these statistics differ in design. iHS and XP-EHH
were evaluated on hard sweeps at HapMap density (Voight et al. 2006; Sabeti
et al. 2007), nSL on incomplete sweeps (Ferrer-Admetlla et al. 2014), H12
on short Drosophila windows (Garud et al. 2015). iHH12 has one power
comparison, against iHS on sweeps from standing variation, in the
supplement of the paper that first used it (Torres et al. 2018). No study
found compares iHH12 with H12 or nSL, measures its false-positive rate, or
tests it under data errors or different EHH cutoffs. Selection candidates
from human genome scans are enriched in regions of low recombination,
except those from tests that compare the haplotypes of two alleles at one
site (O'Reilly et al. 2008).

### 1.2 Objectives

1. Measure each statistic's power to detect sweeps of different kinds, at a
   fixed false-positive rate.
2. Measure how precisely each statistic locates the selected site.
3. Measure robustness to demography, sample size, marker density and data
   errors.
4. Measure computational cost, and whether cheaper settings keep power.
5. Check the behaviour of the statistics and settings on real genomes.
6. Compare houki's runtime and results with selscan's.

The results describe the statistics, not houki in particular, since
houki's output equals selscan's and scikit-allel's to their printed
precision. They are not recommendations, and houki's defaults remain
selscan's.

## 2. Prerequisites

### 2.1 Software and hardware

<!-- gen:research-software -->
| software | version | use |
|---|---|---|
| houki | this repository | all statistics; exact work counters |
| selscan | 3.1.0 | the rules of every statistic; agreement and runtime |
| scikit-allel | 1.3.13 | reference results for H12 |
| msprime | 1.4.4 | coalescent simulation; neutral mutations |
| SLiM | 5.2 | forward simulation |
| pyslim | 1.1.1 | completing SLiM's history with msprime |
<!-- /gen:research-software -->

All timings ran on one Intel Xeon w9-3575X (44 cores, 88 threads, 503 GiB
of memory, Linux). The machine was shared, so timed runs started only when
it was idle, and one at a time.

### 2.2 Statistics and settings

**Haplotype homozygosity.** Take a core site and a distance *x* from it.
The haplotypes form groups that are identical from the core to *x*. With
group sizes *c* and *n* haplotypes, EHH(*x*) = Σ *c*(*c*−1) / *n*(*n*−1).
This is the probability that two randomly drawn haplotypes are identical
over that stretch. It falls from the core outwards. Its integral over
distance (iHH) measures how far haplotypes typically stay identical.

- **iHS** computes iHH separately for the carriers of each allele and
  takes the log ratio.
- **iHH12** computes it over all haplotypes and counts the two largest
  groups, of sizes *t*₁ and *t*₂, as one:
  EHH12(*x*) = [Σ *c*(*c*−1) + 2*t*₁*t*₂] / *n*(*n*−1).
  Merging adds exactly the 2*t*₁*t*₂ pairs between the two groups.
- **H12** applies the same merge to haplotype frequencies in a window:
  H12 = (*p*₁ + *p*₂)² + Σ*ᵢ*>₂ *pᵢ*².

**Settings.** All statistics used selscan 3.1.0's defaults:

| setting | value |
|---|---|
| minimum allele frequency | 0.05 |
| EHH cutoff | 0.05 |
| maximum extension, iHS, iHH12, XP-EHH | 1 Mb |
| maximum extension, nSL, XP-nSL | 100 sites |
| maximum gap | 200 kb |
| gap scale | 20 kb |
| H12 windows | 400 sites, every 50 sites |

Section 3.7 varies the EHH cutoff. A locus whose curve crosses a gap
longer than the maximum gap is not written. Distance is physical, and a
step over a gap longer than 20 kb counts as 20 kb.

The EHH cutoff ends a curve once EHH has decayed to it. For iHS, that is
each allele's EHH, for iHH12 the EHH12, and for XP-EHH and XP-nSL the
pooled EHH of both populations. nSL has no cutoff, and its curves run to
the maximum extension of 100 sites.

### 2.3 Simulated data

All simulated samples are phased and biallelic. Allele 0 is ancestral and
allele 1 derived. There is no missing data, and the selected site is not
in the VCF. The simulation code is in `prototype/evaluation/scenarios.py`
(msprime), `prototype/evaluation/slim.py` and
`prototype/evaluation/sweeps.slim` (SLiM), `prototype/evaluation/errors.py`
(errors) and `bench/scale_sim.py` (scaling panels). `docs/simulation.md`
describes the panels of the test suite.

#### Coalescent regions (msprime)

Each replicate is a 2 Mb region with the selected site at its centre.
Neutral replicates use the same coordinates.

*Table 1. Parameters of the msprime regions.*

| parameter | value |
|---|---|
| effective population size *N* | 10,000 diploids |
| region length | 2 Mb |
| recombination rate | 1 × 10⁻⁸ per bp per generation, uniform |
| mutation rate, human-like | 1.25 × 10⁻⁸ per bp per generation |
| mutation rate, chicken-like | 5 × 10⁻⁸ per bp per generation |
| demography, constant | size *N* throughout |
| demography, bottleneck | 1,000 from 8,500 to 8,000 generations ago |
| sample size | 100 or 1,000 haplotypes |
| replicates per panel | 2,000 neutral, 500 per sweep |
| loci per region, human-like | about 3,000 |
| loci per region, chicken-like | about 12,000 |

The chicken-like rate gives four times as many markers per unit of
linkage. Outside the bottleneck, the population has size *N*, and the
bottleneck is older than every sweep. The samples are 50 or 500 diploids.
Loci are counted at MAF ≥ 0.05.

The two demographies, two mutation rates and two sample sizes give eight
**panels**. Each panel has a neutral set and 16 sweep scenarios (Table 2).
Sweeps use msprime's structured-coalescent model of genic selection, with
heterozygote fitness 1 + *s*. At *N* = 10,000, 2*Ns* is 200 for
*s* = 0.01 and 1,000 for *s* = 0.05.

*Table 2. Sweep scenarios per panel (16), in six groups.*

| group | count | *s* | start | end | sampled |
|---|---:|---|---|---|---|
| ongoing | 3 | 0.01 | one copy | 0.5, 0.7, 0.9 | at the end |
| ongoing | 3 | 0.05 | one copy | 0.5, 0.7, 0.9 | at the end |
| complete | 2 | 0.01, 0.05 | one copy | fixed | at fixation |
| old | 4 | 0.01, 0.05 | one copy | fixed | later |
| soft | 2 | 0.05 | 1% | 0.9, fixed | at the end |
| soft | 2 | 0.05 | 5% | 0.9, fixed | at the end |

Start and end are the allele's frequency when selection starts and when
the sample is taken. Old sweeps are sampled 500 or 2,000 generations after
fixation. A hard sweep starts from one new copy of the allele. A soft sweep
starts from an allele already at 1% or 5%, so it rises on several
haplotype backgrounds.

#### Forward simulations (SLiM)

msprime cannot model a sweep during a change in population size, in one of
two populations, or from repeated mutation. These cases were simulated
forward in SLiM, and msprime completed the older history (ancestral size
10,000). Selection matches msprime's, with heterozygote fitness 1 + *s*.
Region length, recombination and the two mutation rates are as in Table 1.
Neutral sets are SLiM runs of the same demography without selection. Each
scenario has 1,000 neutral and 500 sweep replicates, at 100 and 1,000
haplotypes. For Section 3.22 the three two-population models were
simulated again with 1 Mb added on each side, and Section 3.30
regenerated these runs from their seeds.

*Table 3. SLiM models. Times are generations before the present, and each
sweep is given as its selection coefficient s and when the allele arose.*

- **Domestication (`dom`).** The population has size 10,000, drops to
  1,000 from 2,000 generations ago for 500 generations, then grows to
  5,000. Old sweeps have s 0.01 and 0.05 from 2,000 ago, and a recent one
  s 0.05 from 250 ago.
- **Repeated mutation (`rec`).** The size is constant at 10,000. The
  allele (s 0.05) arises repeatedly from 500 generations ago, at a
  population mutation rate θ of 1 or 5.
- **Two populations (`xp`).** One population splits 2,001 generations ago
  into two of 10,000, and the sweep is in the first. Sweeps have s 0.005
  from 1,500 and 2,000 ago, 0.01 from 1,500, and 0.05 from 1,000 and 300.
  Section 3.22 adds s 0.005 from 1,000 and 0.0025 from 2,000.
- **With migration (`xpmig`).** As `xp`, but the second population has
  size 2,000, and migration is 10⁻⁴ per generation each way. Sweeps have
  s 0.005 and 0.01 from 1,500 and 0.05 from 1,000.
- **Old split (`xpold`).** As `xp`, but the split is 4,001 generations
  ago. Sweeps have s 0.005 and 0.01 from 4,000 and 0.05 from 3,000, all
  fixed long ago.

#### Data errors

Errors were added to the same replicates as the constant-size panels, so
results with and without errors are paired. Each error level has its own
neutral set with the same errors (1,000 replicates).

*Table 4. Error types.*

| error | rates |
|---|---|
| genotype error | 0.1%, 1% per genotype |
| phase switch | 1%, 5% per heterozygous site |

A genotype error replaces a genotype by one of the other two. A phase
switch swaps an individual's two haplotypes from a heterozygous site on.

#### Recombination maps

Section 3.14 repeats the constant-size, human-rate regions (1 Mb added on each
side) on seven recombination maps. Each map has its own neutral set (2,000
replicates) and the seven sweep types of Section 3.12 (500 replicates each). These
are the maps.

- **Uniform.** 1 cM/Mb throughout, the reference.
- **Cold stretch.** 0.1 cM/Mb over 300 kb centred on the selected site,
  and 1 cM/Mb elsewhere.
- **Hotspot.** 10 cM/Mb over 20 kb next to the selected site, and 1 cM/Mb
  elsewhere.
- **Pedigree map, any segment.** A 4 Mb segment of the human pedigree map,
  a new one for each replicate (neutral only).
- **Pedigree map, lowest tenth.** Segments whose mean rate within 150 kb
  of the centre is in the lowest tenth of all segments (mean 0.08 cM/Mb).
- **Pedigree map, middle tenth.** The 45th to 55th percentile (mean
  0.75 cM/Mb).
- **Pedigree map, highest tenth.** Mean 2.9 cM/Mb.

The pedigree map is the sex-averaged deCODE map (Kong et al. 2010;
15,257 parent–offspring pairs), in the GRCh38 coordinates distributed by
stdpopsim (`DeCodeSexAveraged_GRCh38`), in steps of 10 kb. Its mean rate is
0.96 cM/Mb. Candidate segments are centred every 100 kb and cross no gap
of the map (20,055 candidates). The simulations use only the map's rates,
and no human genotypes are involved.

Section 3.26 adds three sets on the same maps, again with 1 Mb added on each side.

- The regions of Section 3.14 again, for unphased iHS.
- Neutral msprime regions of two populations that split 2,001 generations
  ago from one of 10,000, as in SLiM `xp` (2,000 replicates per map).
- SLiM `xp` with the two weak sweeps of Section 3.22, run on each map except the
  any-segment one (300 replicates each), with SLiM neutral sets on the
  uniform map and on any segment (1,000 replicates each). SLiM simulates
  the map, and msprime completes the older history on it.

On YRI against CEU, Section 3.26 uses the map's chromosome 22 as
`--map`.

#### Scaling panels

These panels measure runtime only. Each is one chromosome simulated with
msprime, at constant size 10,000 and human-like rates. The grid has 17
panels, with 10,000, 100,000 and 1,000,000 haplotypes, lengths of 10, 30
and 100 Mb, and mutation rates × 0.5, 1, 2 and 4. The panel used against
selscan has 1,000,000 haplotypes on 10 Mb, with 71,961 VCF rows and 14,893
loci at MAF ≥ 0.05.

### 2.4 Real data

Both datasets are public. They test how the statistics behave on real
genomes, and no conclusions about any population are drawn.

*Table 5. Real datasets.*

| | chicken | human |
|---|---|---|
| source | ENA PRJEB89160 | 1000 Genomes, NYGC 30x |
| samples | 49 birds, one breed | 120 YRI individuals |
| haplotypes | 98 | 240 |
| genome | GRCg6a | GRCh38 |
| chromosomes | 33 | chromosome 22 |
| phasing | Beagle | the panel's |
| rows | 12.8 million | 925,730 |
| loci at MAF ≥ 0.05 | 11.3 million | 125,427 |
| duplicate rows removed | 664,000 | 23,064 |

The chicken chromosomes are 1–28, 30–33 and Z. They were phased and
imputed with Beagle. The human data are the biallelic SNPs of the 1000
Genomes high-coverage phased panel (release 2022-04-22), with the
individuals unrelated and trio children removed. In neither dataset is the
ancestral allele known, so allele 1 is the alternative allele.

For the two-population comparison of Section 3.22, the 122 unrelated CEU
individuals of the same panel (244 haplotypes) were added on chromosome 22
as the reference population, with YRI as the first.

One bird is almost never heterozygous on the chicken Z chromosome. It is
probably a female whose single Z was imputed as diploid. A principal
component analysis of the chicken data shows no separate subgroups.

Because the ancestral allele is unknown, the sign of iHS refers to the
alternative allele. The window scores used in Section 3 do not depend on
the sign.

### 2.5 Evaluation method

1. **Normalisation.** Each statistic was standardised against the neutral
   replicates of its panel. iHS, nSL and the unphased pair were
   standardised within allele-frequency bins, and iHH12, XP-EHH and XP-nSL
   genome-wide. This equals `selscan norm` and `houki norm`.
2. **Region score.** Each replicate was reduced to one score, the share of
   loci with |*z*| ≥ 2 within 250 kb of the centre (for iHH12, *z* ≥ 2).
   H12 used its maximum within 250 kb. These were the best of nine
   candidate scores.
3. **Power.** The neutral scores set a threshold. Power is the share of
   sweep replicates above it. At a 1% false-positive rate (FPR), 1% of
   neutral replicates exceed the threshold. **All results use 1% FPR**
   unless stated. 95% confidence intervals are about ±0.02.
4. **Calibration.** On neutral replicates the realised FPR was
   0.0095–0.0100 at nominal 1%.
5. **Other measures.** Localisation is the distance from the selected
   site to the highest-scoring locus. A ROC AUC below 0.5 means that
   sweeps score lower than neutral regions. Work is measured with houki's
   exact counters and instruction counts, which do not depend on the
   machine. Wall time and peak memory are reported too.

### 2.6 Experiments

*Table 6. Experiments, by the section that reports them, and the data
they use.*

- **3.1–3.4.** Power, localisation and cost of each statistic. Data:
  msprime regions, all 8 panels.
- **3.4–3.5.** Demographies msprime cannot model. Data: SLiM models.
- **3.6.** Robustness to data errors. Data: msprime constant-size panels
  with errors.
- **3.7, Table 16.** Effect of the EHH cutoff (0.01–0.5). Data: msprime
  constant-size panels, 1 Mb added on each side.
- **3.7, Table 17.** Effect of the EHH cutoff (0.05–0.3) under a
  domestication bottleneck. Data: SLiM `dom` model, the replicates of
  Section 3.4.
- **3.7, Table 18.** Effect of the EHH cutoff (0.05–0.3) under an old
  bottleneck, with flanks. Data: msprime bottleneck panels, 1 Mb added on
  each side.
- **3.8.** Effect of the EHH cutoff on real genomes. Data: chicken genome,
  YRI chromosome 22.
- **3.9.** Effect of marker density (random thinning, a higher MAF
  filter). Data: msprime constant-size panels, 1 Mb added on each side.
- **3.10.** A known domestication locus. Data: chicken genome.
- **3.11.** Runtime and agreement with selscan. Data: scaling panels,
  chicken genome.
- **3.12.** An extrapolated tail beyond the EHH cutoff, for iHS and iHH12.
  Data: msprime constant-size regions with 1 Mb added on each side, seven
  sweep types.
- **3.13.** IHH12 standardised with the local marker density. Data: the
  regions of Section 3.12 at 0.1 to 4 times the marker density; chicken
  genome.
- **3.14.** Effect of the local recombination rate on false positives and
  power. Data: msprime constant-size regions on seven recombination maps
  (Section 2.3).
- **3.15.** Corrections for the local recombination rate: a genetic map,
  the rate as a covariate. Data: the replicates of Section 3.14.
- **3.16.** The distance at which EHH falls to a quantile, against iHS
  stopped at the same point. Data: the regions of Section 3.12.
- **3.17.** Merging the K most common haplotypes (K = 1 to 10), in
  windows and integrated. Data: msprime constant-size regions with 1 Mb
  added on each side, seven sweep types; the recurrent-mutation sweeps of
  Section 3.4.
- **3.18, Table 33.** Which default bounds act, by dataset; a sample of
  the genome against the whole. Data: chicken genome by chromosome, YRI
  chr22, four simulated neutral regions.
- **3.18, Table 34.** Effect of nSL's site limit. Data: the sweep types of
  Section 3.17 at human and chicken rates.
- **3.20.** Effect of the EHH cutoff on unphased iHS. Data: msprime
  constant-size and bottleneck panels with flanks; SLiM `dom`; chicken
  genome, YRI chromosome 22.
- **3.21.** Effect of unphased nSL's site limit. Data: the sweep types of
  Table 34, constant size and the bottleneck; chicken genome, YRI
  chromosome 22.
- **3.22.** Settings of XP-EHH and XP-nSL, phased and unphased: cutoff,
  site limit, `--alt`, `--wagh`. Data: SLiM `xp`, `xpmig`, `xpold` with
  flanks; YRI against CEU, chromosome 22.
- **3.23.** `--alt` and `--keep-low-freq` for the one-population
  statistics. Data: msprime regions, all 8 panels; chicken genome, YRI
  chromosome 22.
- **3.24.** H12's window (100 to 1,600 sites). Data: msprime regions, all
  8 panels; SLiM `dom`.
- **3.25.** Which bounds act on the unphased statistics; loci added by
  `--trunc-ok`. Data: as Table 33.
- **3.26.** A genetic map (`--map`) for XP-EHH and unphased iHS. Data: the
  maps of Section 3.14: msprime one- and two-population regions, SLiM
  `xp`; YRI against CEU, chromosome 22.
- **3.27.** Window size (50–500 kb) and `--crit-val` (2, 2.5). Data: the
  default runs of Section 3.23; chicken genome, YRI chromosome 22.
- **3.28.** Normalising per chromosome or per chromosome class
  (`--norm-by`, `--norm-groups`). Data: chicken genome.
- **3.29.** Frequency bins of equal count (`--bin-mode count`) against
  equal width, for iHS and nSL. Data: msprime regions, all 8 panels;
  chicken genome, YRI chromosome 22.
- **3.30.** Rsb against XP-EHH, XP-EHH `--wagh` and XP-nSL, each
  normalised by mean and SD and by median and MAD. Data: the SLiM `xp`,
  `xpmig`, `xpold` runs with flanks of Section 3.22.
- **3.31.** Unphased Rsb against phased Rsb and the unphased XP
  statistics, and against rehh's unphased rule. Data: the runs of Section
  3.30; YRI against CEU, chromosome 22; chicken chromosomes 10 and 16.
- **3.32.** iHS loci whose curve reaches a chromosome end, a gap or
  `--max-extend`, and the top-1% windows they touch. Data: chicken
  genome, YRI chromosomes 1–22.
- **3.33.** Rows with a missing genotype. Data: chicken genome, 1000
  Genomes chromosome 22.

## 3. Results

### 3.1 Overview

*Table 7. Mean power over the 16 sweep scenarios at 100 and 1,000
haplotypes, and power and cost relative to iHS. Ranges are over the
eight panels. Cost is instructions per neutral region, excluding reading
the file.*

| statistic | power, 100 | power, 1,000 | relative power | relative cost |
|---|---|---|---|---|
| iHS | 0.57 | 0.69 | 1 | 1 |
| nSL | 0.66 | 0.68 | 0.97–1.22 | 0.45–0.72 |
| iHH12 | 0.81 | 0.85 | 1.20–1.45 | 0.64–0.79 |
| H12 | 0.48 | 0.53 | 0.71–0.95 | 0.09–0.20 |
| unphased iHS | 0.38 | 0.64 | 0.63–0.97 | 0.71–1.04 |
| unphased nSL | 0.39 | 0.64 | 0.65–0.97 | 0.63–0.91 |

- iHH12 has the highest power and costs less than iHS. This holds for a
  uniform recombination rate. With a rate that varies along the genome,
  iHS and nSL are above it outside low-recombination regions
  (Section 3.14).
- H12 is the cheapest statistic, at about 60% of iHH12's power.
- Unphased statistics approach phased ones only at 1,000 haplotypes.

*Table 8. Strengths and weaknesses of each statistic, summarising Tables
9–15.*

- **iHS** is strongest on ongoing sweeps and weakest on complete and old
  sweeps and on soft sweeps from 5%. Its allele ratio cancels the local
  recombination rate.
- **nSL** is strongest on ongoing and recently completed sweeps and
  weakest on soft sweeps. Its power depends on marker density.
- **iHH12** is strongest on completed sweeps, soft sweeps from 1%, and old
  sweeps after a bottleneck, and weakest on soft sweeps from 5%. It
  localises best, and on real data it is enriched in regions with sparse
  markers.
- **H12** is strongest on soft sweeps from 5% and weakest on completed and
  old sweeps. It is the most affected by genotype errors.
- **Unphased iHS and nSL** are strongest on ongoing sweeps at 1,000
  haplotypes and weakest at 100 haplotypes. Phase errors do not affect
  them.
- **XP-EHH and XP-nSL** are strongest on old, fixed sweeps and weakest on
  sweeps with migration. They need a second population.

### 3.2 Sweep type

*Table 9. Power by sweep group, 100 / 1,000 haplotypes.*

| group | iHS | nSL | iHH12 | H12 | unphased iHS | unphased nSL |
|---|---|---|---|---|---|---|
| ongoing, *s* 0.01 | 0.77/0.93 | 0.91/0.94 | 0.91/0.95 | 0.24/0.34 | 0.30/0.86 | 0.38/0.87 |
| ongoing, *s* 0.05 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 0.98/1.00 | 0.95/1.00 |
| complete | 0.60/0.75 | 0.81/0.84 | 0.85/0.92 | 0.48/0.50 | 0.46/0.76 | 0.50/0.81 |
| old | 0.35/0.54 | 0.57/0.61 | 0.63/0.70 | 0.11/0.14 | 0.18/0.55 | 0.21/0.61 |
| soft, from 1% | 0.45/0.65 | 0.45/0.44 | 1.00/1.00 | 0.93/0.97 | 0.25/0.43 | 0.14/0.30 |
| soft, from 5% | 0.13/0.12 | 0.04/0.03 | 0.54/0.54 | 0.35/0.47 | 0.05/0.06 | 0.04/0.02 |
| **all 16** | **0.57/0.69** | **0.66/0.68** | **0.81/0.85** | **0.48/0.53** | **0.38/0.64** | **0.39/0.64** |

- Every statistic detects strong ongoing sweeps.
- iHS loses power as sweeps complete. Near an old complete sweep its mean
  |*z*| within 50 kb is 0.86, the same as in neutral regions (0.82). Once
  the favoured allele is fixed, both alleles at nearby sites lie on the
  swept haplotype, and iHS has no contrast left to measure.
- iHH12 keeps power on completed sweeps. Near an old complete sweep its
  mean *z* within 50 kb is 2.7, and 61% of loci reach *z* ≥ 2, at every
  allele frequency. It does not need a contrast between alleles.
- Soft sweeps from 5% are hard for all statistics. They rise on more than
  two backgrounds, and H12 and iHH12 merge only two. iHH12 detects about
  half of them (0.54), the others at most 0.47.
- iHS is strongest at intermediate frequency. Its power is 0.86, 0.91 and
  0.77 for ongoing sweeps at *s* 0.01 ending at 0.5, 0.7 and 0.9.

### 3.3 Localisation

*Table 10. Median distance from the selected site to the highest-scoring
locus, and the share within 100 kb.*

| sweeps | measure | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|---|
| ongoing | median | 43 kb | 35 kb | 18 kb | 154 kb |
| | within 100 kb | 0.78 | 0.81 | 0.92 | 0.34 |
| complete | median | 216 kb | 155 kb | 36 kb | 541 kb |
| | within 100 kb | 0.26 | 0.30 | 0.85 | 0.03 |
| soft | median | 301 kb | 373 kb | 118 kb | 188 kb |
| | within 100 kb | 0.17 | 0.17 | 0.51 | 0.35 |

- iHH12 locates the selected site most precisely for every sweep type.
- H12 locates poorly. A 400-site window spans a median 260 kb at
  human-like density.

### 3.4 Demography, sample size and marker density

*Table 11. Mean power by panel property. Each column averages over
the other properties.*

| panel property | iHS | nSL | iHH12 | H12 | unphased iHS | unphased nSL |
|---|---|---|---|---|---|---|
| constant size | 0.63 | 0.68 | 0.83 | 0.52 | 0.52 | 0.52 |
| old bottleneck | 0.63 | 0.67 | 0.83 | 0.49 | 0.50 | 0.51 |
| human-like density | 0.62 | 0.66 | 0.84 | 0.47 | 0.51 | 0.51 |
| chicken-like density | 0.63 | 0.69 | 0.82 | 0.54 | 0.51 | 0.52 |
| 100 haplotypes | 0.57 | 0.66 | 0.81 | 0.48 | 0.38 | 0.39 |
| 1,000 haplotypes | 0.69 | 0.68 | 0.85 | 0.53 | 0.64 | 0.64 |

- An old bottleneck, before the sweep, changes nothing.
- Higher marker density helps H12, whose fixed windows then span less
  sequence. nSL gains slightly (0.66 to 0.69).
- A larger sample helps the unphased statistics most. With 50 individuals
  their neutral scores have heavy tails (from rare homozygous genotype
  classes), which raises the threshold.

*Table 12. Power for a sweep during a domestication-like bottleneck (model
`dom`). Ranges are over mutation rates and sample sizes. The old
sweeps arose 2,000 generations ago, the recent one 250 generations ago.*

| sweep | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|
| old, *s* 0.01 | 0.01–0.07 | 0.06–0.10 | 0.13–0.38 | 0.00 |
| old, *s* 0.05 | 0.01–0.09 | 0.04–0.19 | 0.21–0.70 | 0.00 |
| recent, *s* 0.05 | 0.65–0.95 | 0.91–0.99 | 0.71–1.00 | 0.99–1.00 |

- Recent sweeps are detected by every statistic.
- iHS and H12 miss old sweeps. Their AUC is below 0.5 (iHS 0.22–0.54, H12
  0.04–0.23), so sweep regions score *lower* than neutral regions after
  the bottleneck.
- iHH12 is the only statistic that detects old sweeps, best at human-like
  density (0.68–0.70 at *s* 0.05, against 0.21–0.41 at chicken-like
  density).
- nSL detects them rarely (0.04–0.19), most often at chicken-like density
  and 100 haplotypes.

*Table 13. Power with soft sweeps from repeated mutation (model
`rec`). θ is the population mutation rate of the favoured allele.*

| θ | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|
| 1 | 0.76–0.98 | 0.85–0.91 | 1.00 | 0.99–1.00 |
| 5 | 0.37–0.83 | 0.45–0.52 | 0.99–1.00 | 0.76–0.99 |

- iHS and nSL lose power as the allele arises on more backgrounds.
- iHH12 and H12 keep it.

### 3.5 Two populations

*Table 14. Power with a sweep in one of two populations. Ranges are
over mutation rates and sample sizes. Each sweep is given by its model,
*s* and when it arose, in generations ago. The `xpold` sweeps are fixed.*

| scenario | iHS | nSL | iHH12 | H12 | XP-EHH | XP-nSL |
|---|---|---|---|---|---|---|
| `xp`, 0.005, 2,000 | 0.32–0.73 | 0.68–0.89 | 0.83–0.94 | 0.01–0.18 | 0.99 | 0.98–0.99 |
| `xpmig`, 0.01, 1,500 | 0.79–0.98 | 0.96–0.99 | 1.00 | 0.01–0.54 | 0.46–0.56 | 0.58–0.75 |
| `xpold`, 0.01, 4,000 | 0.00–0.20 | 0.11–0.27 | 0.09–0.72 | 0.00 | 0.95–0.98 | 0.95–0.99 |
| `xpold`, 0.05, 3,000 | 0.12–0.96 | 0.61–0.88 | 0.95–1.00 | 0.00 | 1.00 | 1.00 |

- XP-EHH and XP-nSL detect old, fixed sweeps that iHS and H12 miss.
- Migration between the populations reduces their power most. XP-nSL is
  less affected than XP-EHH.

### 3.6 Data errors

*Table 15. Mean power with errors, 100 haplotypes, constant size.*

| errors | iHS | nSL | iHH12 | H12 | unphased iHS | unphased nSL |
|---|---|---|---|---|---|---|
| none | 0.57 | 0.67 | 0.81 | 0.49 | 0.38 | 0.38 |
| genotype 0.1% | 0.62 | 0.66 | 0.82 | 0.49 | 0.40 | 0.38 |
| genotype 1% | 0.64 | 0.64 | 0.83 | 0.07 | 0.41 | 0.43 |
| phase switch 1% | 0.64 | 0.65 | 0.82 | 0.43 | 0.39 | 0.38 |
| phase switch 5% | 0.66 | 0.66 | 0.78 | 0.41 | 0.39 | 0.38 |

- At realistic rates (0.1% genotype errors, 1% phase switches), mean power
  changes by at most 0.08.
- Errors move power between sweep types. Soft sweeps lose, for example
  iHH12 on soft sweeps from 5% falls from 0.53 to 0.06 at 5% phase
  switches. Completed sweeps gain, with iHS on old complete sweeps rising
  from 0.34 to 0.60 and iHH12 from 0.62 to 0.86. This explains why mean
  iHS power rises with errors.
- H12 fails with 1% genotype errors (0.49 to 0.07). One error breaks the
  identity of a whole window. Its false-positive rate also becomes
  unreliable under heavy errors.
- Unphased statistics are unaffected by phase switches, as expected.

### 3.7 The EHH cutoff in simulation

*Table 16. Power and work by EHH cutoff, 100 / 1,000 haplotypes,
constant size. Work and run time are relative to cutoff 0.05 (ranges over
four panels). Run time is one thread, whole run.*

| cutoff | iHS | nSL | iHH12 | iHS work | iHS time | iHH12 work |
|---|---|---|---|---|---|---|
| 0.01 | 0.47/0.72 | 0.66/0.68 | 0.66/0.86 | 1.28–1.86 | 1.01–1.08 | 2.05–3.77 |
| 0.025 | 0.52/0.73 | 0.66/0.68 | 0.78/0.86 | 1.16–1.43 | 1.00–1.05 | 1.47–1.95 |
| **0.05** | **0.59/0.72** | **0.66/0.68** | **0.82/0.84** | **1** | **1** | **1** |
| 0.1 | 0.66/0.73 | 0.66/0.68 | 0.83/0.82 | 0.61–0.77 | 0.94–0.99 | 0.47–0.62 |
| 0.2 | 0.73/0.77 | 0.66/0.68 | 0.81/0.81 | 0.34–0.54 | 0.84–0.93 | 0.22–0.36 |
| 0.3 | 0.74/0.78 | 0.66/0.68 | 0.79/0.79 | 0.22–0.41 | 0.78–0.90 | 0.14–0.25 |
| 0.4 | 0.75/0.77 | 0.66/0.68 | 0.76/0.77 | 0.16–0.33 | 0.76–0.87 | 0.10–0.18 |
| 0.5 | 0.74/0.76 | 0.66/0.68 | 0.74/0.74 | 0.12–0.27 | 0.73–0.85 | 0.08–0.14 |

- iHS gains power with a higher cutoff and does less work. Power levels
  off between 0.2 and 0.4. The gain comes from soft sweeps from 1% (0.51
  to 0.92 at 0.3) and old complete sweeps (0.40 to 0.57).
- iHH12 is best at 0.05–0.1 and loses little up to 0.3 (0.79 / 0.79).
  Higher cutoffs help completed sweeps (old sweeps from 0.64 to 0.88 at
  0.3, 100 haplotypes) and hurt soft sweeps (from 5%, 0.56 to 0.06). At
  0.01 it loses power at 100 haplotypes (0.66).
- nSL has no cutoff, so its values are the same at every cutoff.
- Run time falls less than EHH work, because sorting the haplotypes at
  each site and reading the file remain.

*Table 17. Power and work by EHH cutoff under a domestication bottleneck
(SLiM `dom`, its three sweeps), 100 / 1,000 haplotypes. EHH work is
relative to cutoff 0.05 (ranges over four panels). Loci are the iHS loci
kept per replicate as a share of nSL's, on the sweep from 250 generations
ago.*

| cutoff | iHS | nSL | iHH12 | iHS work | iHH12 work | iHS loci |
|---|---|---|---|---|---|---|
| **0.05** | **0.30/0.30** | **0.38/0.37** | **0.52/0.58** | **1** | **1** | **0.05–0.22** |
| 0.1 | 0.32/0.35 | 0.38/0.37 | 0.60/0.63 | 0.65–0.78 | 0.49–0.65 | 0.30–0.51 |
| 0.2 | 0.33/0.34 | 0.38/0.37 | 0.69/0.69 | 0.36–0.54 | 0.26–0.40 | 0.68–0.77 |
| 0.3 | 0.33/0.34 | 0.38/0.37 | 0.74/0.75 | 0.24–0.41 | 0.17–0.28 | 0.87–0.88 |

- The regions have no added flanks. On the recent sweep, iHS at 0.05 drops
  most loci because their curves reach the region's ends. Its gain at
  higher cutoffs (0.86 to 0.94 and 0.80 to 0.93) is therefore at least
  partly an edge effect. The two older sweeps stay at 0.01–0.07 at every
  cutoff.
- iHH12 gains power with the cutoff, the reverse of Table 16. Most of the
  gain is on the old sweeps (*s* 0.05, 0.44 to 0.78 and 0.56 to 0.80), and
  `dom` has no soft sweeps. On the recent sweep, iHH12 also drops loci at
  the region's ends at 0.05 (0.17–0.23 of those kept at 0.3, at
  human-like density), and it gains 0.89 to 0.96 and 0.85 to 0.93.
- nSL has no cutoff, so its values are the same at every cutoff.
- Cutoff 0.1 lowers no statistic's power over all sweeps by more than
  0.02, in Table 16 or here.
- The 0.05 values reproduce the replicates of Section 3.4 exactly.

*Table 18. Power and work by EHH cutoff under an old bottleneck
(msprime, all 16 sweeps, 1 Mb added on each side), 100 / 1,000 haplotypes.
Work and run time are relative to cutoff 0.05 (ranges over four panels).
Run time is one thread, whole run.*

| cutoff | iHS | nSL | iHH12 | iHS work | iHS time | iHH12 work |
|---|---|---|---|---|---|---|
| **0.05** | **0.61/0.72** | **0.66/0.69** | **0.81/0.86** | **1** | **1** | **1** |
| 0.1 | 0.68/0.76 | 0.66/0.69 | 0.82/0.83 | 0.61–0.78 | 0.94–0.97 | 0.47–0.62 |
| 0.2 | 0.72/0.78 | 0.66/0.69 | 0.80/0.82 | 0.34–0.54 | 0.86–0.95 | 0.22–0.36 |
| 0.3 | 0.74/0.79 | 0.66/0.69 | 0.79/0.79 | 0.23–0.42 | 0.81–0.89 | 0.15–0.26 |

- The bottleneck (8,000 generations ago) is older than every sweep. Power
  at 0.05 equals that at constant size (Table 16) within 0.02, as in Table 11.
- iHS gains power with the cutoff as at constant size (0.61 to 0.74 and
  0.72 to 0.79). The gain again comes from soft sweeps from 1% (0.55 to
  0.94 and 0.72 to 0.98) and old complete sweeps (0.41 to 0.54 and 0.57 to
  0.64). Loci kept per replicate do not change with the cutoff, so the
  gain is not an edge effect.
- nSL has no cutoff, so its values are the same at every cutoff.
- iHH12 loses power with the cutoff at 1,000 haplotypes (0.86 to 0.79) and
  little at 100 (0.81 to 0.79). As at constant size, soft sweeps lose
  (from 1%, 1.00 to 0.75 and 0.71, and from 5%, 0.53 to 0.06 and 0.55 to
  0.04), and old complete sweeps gain (0.64 to 0.86 and 0.71 to 0.88).
- Cutoff 0.1 lowers no statistic's power by more than 0.03 here (iHH12 at
  1,000 haplotypes).

### 3.8 The EHH cutoff on real genomes

*Table 19. Agreement of each cutoff with cutoff 0.05, chicken /
YRI chromosome 22. Window scores are the share of extreme loci in 100 kb
windows. The chicken genome has 10,294 windows, 110 of them in the top 1%,
and YRI 380 windows, 10 in the top 1%. The rank correlations are over the
scores per locus and the window scores. Kept counts the top-1% windows of
0.05 that stay in the top 1%, and top 5% those still in the top 5%.*

| cutoff | EHH work | loci, r | windows, r | kept | top 5% |
|---|---|---|---|---|---|
| 0.1 | 0.83/0.76 | 0.987/0.956 | 0.921/0.894 | 99/9 | 110/9 |
| 0.2 | 0.62/0.52 | 0.937/0.873 | 0.724/0.758 | 58/6 | 104/7 |
| 0.3 | 0.48/0.40 | 0.859/0.811 | 0.547/0.711 | 53/5 | 87/7 |
| 0.4 | 0.38/0.31 | 0.796/0.760 | 0.473/0.611 | 51/2 | 89/6 |
| 0.5 | 0.30/0.25 | 0.738/0.710 | 0.366/0.486 | 49/3 | 85/6 |

- A cutoff of 0.1 keeps about 90% of the top windows and saves 17–24% of
  the EHH work.
- A cutoff of 0.3 replaces about half of the top windows.
- Real data cannot show which list is closer to the truth. The simulated
  gain at 0.3 (Table 16) therefore does not justify a change of default.
- EHH work falls less than in simulation (0.48 against 0.22–0.41 at 0.3).

### 3.9 Marker density

*Table 20. Power and work by marker thinning, 100 / 1,000 haplotypes,
constant size, the replicates of Table 16. rf keeps each VCF row with probability
f, and m0.1 raises the MAF filter to 0.1. H12 scaled shrinks its window
and step (in sites) by f. EHH work and run time are relative to the full
panel (ranges over four panels). Run time is one thread, whole run.*

| level | iHS | nSL | iHH12 | H12 | H12 scaled | iHS work | iHH12 work | iHS time |
|---|---|---|---|---|---|---|---|---|
| **r1** | **0.59/0.72** | **0.66/0.68** | **0.82/0.84** | **0.49/0.56** | **0.49/0.56** | **1** | **1** | **1** |
| r0.5 | 0.60/0.72 | 0.65/0.67 | 0.84/0.85 | 0.42/0.50 | 0.52/0.58 | 0.38–0.48 | 0.39–0.50 | 0.48–0.51 |
| r0.25 | 0.62/0.71 | 0.64/0.67 | 0.83/0.85 | 0.31/0.43 | 0.54/0.60 | 0.13–0.22 | 0.14–0.24 | 0.23–0.25 |
| r0.1 | 0.60/0.66 | 0.58/0.65 | 0.79/0.78 | 0.15/0.21 | 0.52/0.56 | 0.03–0.08 | 0.04–0.08 | 0.09–0.11 |
| m0.1 | 0.56/0.66 | 0.63/0.64 | 0.81/0.85 | 0.47/0.53 | – | 0.53–0.68 | 0.72–0.87 | 0.74–0.78 |

- The full panel reproduces Table 16 at cutoff 0.05. Random thinning acts like
  a lower mutation rate. The chicken-rate panels at f = 0.25 match the
  human-rate panels at f = 1 within 0.03 for iHS, nSL, iHH12 and H12.
- iHH12 keeps its power down to f = 0.25, at a quarter of the run time. At
  equal EHH work it does better than a higher cutoff (Table 16). f = 0.25
  does as much EHH work as cutoff 0.3 (0.14–0.24 against 0.14–0.25 of
  0.05) and has more power (0.83 / 0.85 against 0.79 / 0.79), at a run
  time of 0.26–0.28 against 0.66–0.80. Sorting the haplotypes and reading
  the file get cheaper with thinning but not with the cutoff.
- iHS does not gain from thinning, while a higher cutoff raises its power
  (Table 16). At equal EHH work, thinning does worse than the cutoff.
  f = 0.25 does 0.16–0.18 of the EHH work at 0.62 / 0.71, and cutoffs
  0.3–0.4 do 0.23–0.32 at 0.74–0.78.
- nSL loses a little (0.66 to 0.64 at f = 0.25, 100 haplotypes) and more
  at f = 0.1 (0.58). Its limit is 100 sites, so it spans 1/f more base
  pairs.
- H12 with a fixed window in sites loses power with thinning. With the
  window scaled to keep its length in base pairs, it gains slightly.
- Localisation weakens with thinning. The share of peaks within 50 kb
  falls from 0.22 to 0.19 for iHS and from 0.61 to 0.59 for iHH12 at
  f = 0.25 and 100 haplotypes, and further at f = 0.1.
- A MAF filter of 0.1 lowers iHS power (0.59 to 0.56 and 0.72 to 0.66)
  and saves less work than random thinning.

### 3.10 A known domestication locus

*Table 21. Ranks of the 250 kb windows over TSHR (GRCg6a,
5:40,973,083–41,021,853) in the chicken genome. The rank is the share
of windows scoring higher.*

| statistic | rank of the windows over TSHR |
|---|---|
| iHS | top 13–73% |
| nSL | top 9–30% |
| iHH12 | top 67% |
| H12 | top 18–23% |

- TSHR, reported as a domestication sweep in chicken (Rubin et al.
  2010), does not stand out for any haplotype statistic.
- Diversity is low at the gene's 3′ end (lowest 7–9% of chromosome 5's
  25 kb tiles). Low diversity with little haplotype structure is the
  pattern that Table 12 predicts for an old sweep during domestication.
- A broad block of high haplotype homozygosity lies just upstream (about
  34–40.7 Mb). A recombination map would be needed to interpret it.

*Table 22. Share of each statistic's top-1% windows that lie in the
sparsest 10% of windows (chicken genome).*

| statistic | share |
|---|---|
| iHS | 12% |
| nSL | 15% |
| H12 | 5% |
| iHH12 | 44% |

- iHH12's top windows are strongly enriched in sparse-marker regions. Its
  simulated advantage partly reflects simulations without such regions.
- With one genome-wide normalisation, many iHH12 windows tie at the
  maximum score. Real genomes need a score that does not saturate.

### 3.11 Runtime and agreement with selscan

<!-- gen:research-table23-caption -->
*Table 23. iHS on one simulated chromosome of 1,000,000 haplotypes and 10
Mb. selscan ran once. houki's times are the median of two runs at one
thread, and of three runs at 22 threads, where iHS and nSL share one pass.*
<!-- /gen:research-table23-caption -->

<!-- gen:research-table23-table -->
| | threads | wall time | peak memory |
|---|---|---|---|
| selscan 3.1.0 | 1 | 11,278 s (3.1 h) | 1.8 GiB |
| houki | 1 | 185 s | 1.8 GiB |
| houki | 22 | 16 s | 2.2 GiB |
<!-- /gen:research-table23-table -->

<!-- gen:research-table23-speed -->
- houki is 61 times faster than selscan at one thread and uses about as much
  memory.
<!-- /gen:research-table23-speed -->
<!-- gen:research-table23-concordance -->
- Both report the same 13,851 loci with identical allele frequencies, and
  iHS differs by at most 5 × 10⁻⁶.
<!-- /gen:research-table23-concordance -->
<!-- gen:research-table23-chicken -->
- On the chicken genome at 44 threads, one run per chromosome, iHS without
  normalisation takes 1.7 s in houki and 3.3 minutes in selscan 3.1.0 (118×,
  see `docs/benchmarks.md`). houki on the whole genome as one file, with
  normalisation, takes 1.8 s.
<!-- /gen:research-table23-chicken -->
- houki's run time grows linearly with the number of loci and of
  haplotypes. selscan's grows faster than linearly with marker density: on
  1 Mb of the scaling panels at mutation rate × 0.5 to 4, at one thread,
  selscan 3.1.0's run time rises as density to the power 1.7 (10,000
  haplotypes) and 1.9 (100,000). `docs/benchmarks.md` has the detailed
  tables.

### 3.12 A tail term for the EHH integral

The integral of EHH stops at the cutoff (0.05). This experiment added the area of an
exponential tail beyond it. A line was fitted to log EHH over the last *K*
integrated points, and EHH at the last point divided by the fitted decay
rate was added to each integral (each allele for iHS, EHH12 for iHH12).
Scores were computed by brute force in Python on the loci within 25 kb of
the selected site, and the plain values equal houki's. Each variant was
standardised against its own 500 neutral replicates, and a replicate's
score is its most extreme locus. Under neutrality the uncut integral does
not converge, so no true value exists, and the variants were judged by
power.

*Table 24. Power with and without the tail term, mean of seven
sweep types (200 replicates each), 100 / 1,000 haplotypes. The last two
columns give the tail as a share of the plain iHH12 on neutral loci, 100 /
1,000 haplotypes.*

| integral | iHS | iHH12 | tail, median | tail, 99th percentile |
|---|---|---|---|---|
| **plain** | **0.39/0.55** | **0.81/0.82** | – | – |
| tail, *K* = 3 | 0.34/0.23 | 0.50/0.10 | 0.09/0.13 | 1.2/2.5 |
| tail, *K* = 5 | 0.30/0.21 | 0.27/0.03 | 0.16/0.21 | 2.0/2.7 |
| tail, *K* = 20 | 0.21/0.20 | 0.04/0.28 | 0.38/0.34 | 4.5/1.9 |

- The tail term lowers power for both statistics, at both sample sizes and
  for every *K*. No sweep type gains, and iHH12 loses up to 1.00 on a
  single type.
- For an exponential curve the tail is 5% of the area above the cutoff. On
  neutral loci its median is 9–38%, and 1% of loci receive a tail of 1.2
  to 4.5 times their plain integral. Neutral EHH decays more slowly than
  an exponential near the cutoff, and a slope from few points is noisy.
  The added variance on neutral loci raises the threshold.
- The plain integral was kept.

### 3.13 Marker density and the normalisation of iHH12

iHH12 is standardised over all loci at once (`selscan norm --ihh12`). This
experiment tested whether this holds when marker density varies along a genome, and
a correction. Neutral regions were simulated at 0.1, 0.25, 0.5, 1 and 4
times the human-rate marker density (random thinning, or the chicken
mutation rate for 4, and at 1,000 haplotypes 0.25, 1 and 4 only), with
500 replicates each, and seven sweep types (200 replicates each) at 0.25,
1 and 4 times. A "genome" pooled the neutral sets of all densities. Each
normalisation was fitted on the pool. A region's score is its largest
normalised iHH12 within 25 kb of the centre, and 1% of the pool's regions
exceed the threshold. The corrected score is iHH12 × √density, where the
density of a locus is the number of loci within a window on each side. It
is standardised over all loci as before. Scores were computed in Python
and equal houki's `--density-norm` on the chicken genome to the printed
precision.

*Table 25. False-positive rate of neutral regions by marker density, and
power by the density at the sweep, on a genome that mixes all
densities, 100 / 1,000 haplotypes. Densities are relative to the
human-rate panel. The reference row scores each density against its own
neutral set. The bold row is the normalisation of selscan and of houki's
default.*

| normalisation | FPR ×0.25 | FPR ×1 | FPR ×4 | power ×0.25 | power ×1 | power ×4 |
|---|---|---|---|---|---|---|
| own density | 0.010/0.010 | 0.010/0.010 | 0.010/0.010 | 0.76/0.73 | 0.81/0.82 | 0.80/– |
| **all loci** | **0.000/0.030** | **0.000/0.000** | **0.000/0.000** | **0.60/0.76** | **0.30/0.58** | **0.27/–** |
| × √density, ±100 kb | 0.002/0.002 | 0.018/0.014 | 0.024/0.014 | 0.60/0.50 | 0.76/0.74 | 0.71/– |
| × √density, ±500 kb | 0.002/0.004 | 0.024/0.016 | 0.016/0.010 | 0.73/0.68 | 0.84/0.81 | 0.81/– |
| × √density, ±1 Mb | 0.000/0.006 | 0.024/0.014 | 0.020/0.010 | 0.74/0.69 | 0.84/0.82 | 0.82/– |

- With one mean and standard deviation for all loci, every false positive
  lies in the sparsest part of the genome (at 100 haplotypes, 5% of the
  regions at 0.1 times the density and none elsewhere). Sweeps at ordinary density lose
  most of their power (0.81 to 0.30 at 100 haplotypes).
- A threshold set on the human-rate panel alone is exceeded by 71% / 81%
  of neutral regions at a quarter of the density and by none at four times.
  At 100 haplotypes the mean neutral iHH12 moves by +3.6 standard
  deviations at a quarter of the density and −2.0 at four times, and the
  corrected score (±500 kb) moves by −0.1 and −0.3.
- iHH12 × √density is nearly independent of the density. On the mixed
  genome, each density has a false-positive rate of 0.2–2.4% with a window
  of ±500 kb (0.002 at 0.1 and 0.006 at 0.5 times, 100 haplotypes). Fitted on one
  density and applied to the others, the rates are 0–7%, the highest when
  fitted on the sparsest set (0.1 times). Power is within 0.05 of the
  reference at every density with a window of ±500 kb or more.
- A narrow window costs power (±100 kb: 0.76 / 0.74 against 0.84 / 0.81 at
  ordinary density). A sweep lowers the number of common variants around
  it, so a density measured near the sweep removes part of its signal.
- The exponent was not fitted per genome. A least-squares slope of
  ln iHH12 on ln density is −0.53 / −0.49 on the mixed genome, but −0.5 to
  −0.9 on a genome of one density, where the density varies only with the
  local genealogy.
- A tenfold recombination hotspot lowers iHH12 (−1.3 standard deviations
  on neutral loci, 100 haplotypes) with either normalisation. The density
  does not capture the recombination rate.

*Table 26. iHH12 on the chicken genome with both normalisations,
with 250 kb windows ranked by the share of loci with z ≥ 2. The first row
is the share of the 42 top-1% windows that lie in the sparsest 10% of
windows. The slope is the least-squares slope of ln iHH12 on ln density.*

| | all loci | × √density, ±500 kb |
|---|---|---|
| top windows in the sparsest 10% | 0.45 | 0.10 |
| windows tied at the highest score | 45 | 15 |
| loci with z ≥ 2 | 4.2% | 4.0% |
| slope | – | −0.42 |

- On the chicken genome the slope of ln iHH12 on ln density is −0.42 to
  −0.46 for windows of ±100 kb to ±1 Mb, close to the square root.
- With the correction, the top windows are no longer enriched in
  sparse-marker regions (0.10, which is what no relation would give), and
  fewer windows tie at the highest score. The highest-scoring window is
  the same (chromosome 5, 38.00–38.25 Mb).
- Low marker density on a sequenced genome is partly low diversity, which
  sweeps also cause. Whether the windows removed from the top were false
  positives cannot be told from these data.

### 3.14 Recombination-rate variation

This experiment asked how each statistic behaves where the recombination rate differs
from the rest of the genome. A scan standardises and sets its threshold
over the whole genome, so each set was scored against the neutral set of
its genome. That is the uniform map for the cold stretch and the hotspot,
and random segments of the pedigree map for its three rate classes. The
reference scores each set against the neutral set of its own map, which a
scan cannot do. iHH12 was scored with both normalisations of Section 3.13.

*Table 27. Share of neutral regions above the genome's 1% threshold, by
the recombination map at the region, 100 / 1,000 haplotypes, 2,000
regions each. Without an effect of the rate, 0.010 is expected, and 95%
intervals are about ±0.005 at 0.010. The maps are described in
Section 2.3.*

| map at the region | iHS | nSL | iHH12 | iHH12 × √density | H12 |
|---|---|---|---|---|---|
| cold stretch | 0.008/0.021 | 0.029/0.036 | **0.922/0.996** | **0.936/0.998** | **0.797/0.956** |
| hotspot | 0.011/0.011 | 0.011/0.007 | 0.004/0.003 | 0.004/0.004 | 0.004/0.009 |
| pedigree, lowest tenth | 0.006/0.004 | 0.022/0.022 | **0.098/0.120** | **0.095/0.099** | 0.039/0.025 |
| pedigree, middle tenth | 0.007/0.006 | 0.011/0.009 | 0.000/0.000 | 0.000/0.000 | 0.009/0.005 |
| pedigree, highest tenth | 0.006/0.021 | 0.004/0.006 | 0.000/0.000 | 0.000/0.000 | 0.002/0.003 |

*Table 28. Power by the recombination map at the sweep, mean over
seven sweep types, 100 / 1,000 haplotypes. Upper block: against the
genome's neutral set, as a scan sees it. Lower block: against the neutral
set of the same map.*

| map at the sweep | iHS | nSL | iHH12 | iHH12 × √density | H12 |
|---|---|---|---|---|---|
| *genome's neutral set* | | | | | |
| uniform | 0.54/0.67 | 0.63/0.66 | 0.78/0.81 | 0.76/0.79 | 0.32/0.40 |
| cold stretch | 0.51/0.68 | 0.60/0.64 | (0.98/0.97) | (0.98/0.97) | (0.50/0.56) |
| hotspot | 0.48/0.60 | 0.54/0.58 | 0.59/0.65 | 0.56/0.62 | 0.29/0.36 |
| pedigree, lowest tenth | 0.42/0.52 | 0.48/0.50 | 0.72/0.67 | 0.53/0.47 | 0.28/0.26 |
| pedigree, middle tenth | 0.50/0.58 | 0.57/0.61 | 0.31/0.28 | 0.27/0.24 | 0.23/0.21 |
| pedigree, highest tenth | 0.45/0.55 | 0.44/0.47 | 0.05/0.04 | 0.04/0.03 | 0.08/0.07 |
| *neutral set of the same map* | | | | | |
| cold stretch | 0.55/0.65 | 0.56/0.57 | 0.65/0.69 | 0.56/0.60 | 0.22/0.20 |
| hotspot | 0.47/0.58 | 0.54/0.59 | 0.67/0.73 | 0.64/0.69 | 0.31/0.37 |
| pedigree, lowest tenth | 0.51/0.60 | 0.46/0.48 | 0.49/– | 0.35/– | 0.23/0.24 |
| pedigree, middle tenth | 0.51/0.62 | 0.56/0.61 | 0.57/0.57 | 0.48/0.49 | 0.24/0.24 |
| pedigree, highest tenth | 0.47/0.55 | 0.49/0.50 | 0.35/0.36 | 0.32/0.32 | 0.12/0.11 |

- **iHS is calibrated at every local rate** (0.004–0.021 against 0.010).
  nSL is two to three times too high in low-rate regions (0.022–0.036).
- **iHH12 and H12 mark low-recombination regions as sweeps.** Neutral
  regions with a 300 kb stretch at a tenth of the rate exceed the genome's
  threshold in 92–100% (iHH12) and 80–96% (H12) of cases. The values in
  brackets in Table 28 are therefore not power. On the pedigree map the
  lowest tenth holds 10–12% (iHH12) and 2.5–3.9% (H12) instead of 1%, and
  the middle and highest tenths almost none. The mean standardised iHH12
  of neutral loci is +1.3 to +1.5 in the lowest tenth and −0.8 in the
  highest.
- **On the pedigree map iHH12 loses most of its power outside
  low-recombination regions.** The genome's threshold is set by its
  low-rate regions. A sweep at an average rate is detected in 0.31 / 0.28
  of cases against 0.57 / 0.57 with a neutral set of the same map, and at
  a high rate in 0.05 / 0.04. iHS and nSL keep 0.42–0.61 at every rate
  and are above iHH12 at average and high rates. On the uniform map
  iHH12 is the most powerful statistic (0.78 / 0.81), as in Table 7.
- **iHH12 cannot be judged against the neutral set of the lowest tenth at
  1,000 haplotypes** (– in Table 28). More than 1% of those neutral
  regions have every locus at z ≥ 2, so the threshold is the highest
  possible score and no region exceeds it.
- **The density correction does not remove the effect of the rate.** It
  changes the false-positive rates little and lowers power slightly. The
  mutation rate was uniform, so the marker density of a neutral region
  does not follow its recombination rate.
- A 20 kb hotspot causes no false positives. It lowers power for every
  statistic (iHH12 0.78 to 0.59, iHS 0.54 to 0.48, 100 haplotypes).
- A higher local rate lowers power for every statistic, also against the
  neutral set of the same map, because the sweep's footprint is shorter.
- The pedigree map is noisy at its 10 kb step, where 42% of steps have rate
  zero. The simulated rate variation at short distances is therefore
  larger than the true one, and the rate classes use means over 300 kb.

### 3.15 Corrections for the recombination rate

This experiment tested three corrections of iHH12 on the replicates of
Section 3.14.

1. houki was given each replicate's exact genetic map (`--map`), so that
   iHH is integrated over genetic distance.
2. The same map was read every 1 Mb only, which does not resolve shorter
   stretches.
3. No map was used in the run. Instead, the score standardised is iHH12 ×
   √density × √rate, where the rate is the exact map's mean within 150 kb
   on each side of the locus. This is the density correction of Section
   3.13 with the density counted per unit of genetic distance.

Scoring is as in Table 27, against the neutral set of the genome.

*Table 29. iHH12 with corrections for the recombination rate, 100 /
1,000 haplotypes. The false-positive rate (FPR) is the share of neutral
regions above the genome's 1% threshold, and power is the mean over seven
sweep types. Lowest, middle and highest are the tenths of the pedigree
map. The × √density × √rate correction uses ±150 kb. The reference rows
score against the neutral set of the same map, without a correction.*

| correction | measure | cold stretch | hotspot | lowest | middle | highest |
|---|---|---|---|---|---|---|
| none | FPR | 0.922/0.996 | 0.004/0.003 | 0.098/0.120 | 0.000/0.000 | 0.000/0.000 |
| | power | | | (0.72/0.67) | 0.31/0.28 | 0.05/0.04 |
| map, exact | FPR | 0.000/0.001 | 0.029/0.024 | 0.000/0.000 | 0.000/0.000 | 0.090/0.075 |
| | power | | | 0.33/0.35 | 0.54/0.58 | (0.74/0.73) |
| map, every 1 Mb | FPR | 0.747/0.954 | 0.019/0.017 | 0.041/0.049 | 0.005/0.005 | 0.001/0.001 |
| | power | | | 0.44/0.44 | 0.37/0.35 | 0.25/0.24 |
| × √density × √rate | FPR | 0.112/0.249 | 0.033/0.048 | 0.007/0.006 | 0.009/0.003 | 0.028/0.011 |
| | power | | | 0.44/0.43 | 0.56/0.54 | 0.47/0.40 |
| reference | FPR | 0.010 | 0.010 | 0.010 | 0.010 | 0.010 |
| | power | | | 0.49/– | 0.57/0.57 | 0.35/0.36 |

- **Integration over genetic distance with the exact map overcorrects.**
  Low-rate regions no longer exceed the threshold, but 7.5–9.0% of
  neutral regions in the highest tenth do (values in brackets are inflated by
  false positives). A high-rate region has few markers per unit of genetic
  distance, and sparse markers lengthen the haplotypes (Section 3.13).
- **The exact map miscalibrates iHS.** With it, 49–50% of neutral regions
  with a cold stretch and 5–10% in the lowest tenth of the pedigree map
  exceed the genome's iHS threshold (0.4–2.1% without a map, Table 27),
  and mean iHS power on the pedigree map falls from 0.42–0.58 to
  0.30–0.51. The map's steps of zero rate make the two alleles' integrals
  more variable. With the map read every 1 Mb, iHS is unchanged
  (0.4–2.6%).
- **A map that does not resolve the low-rate stretch does not correct
  it.** With 1 Mb steps the lowest tenth falls to 4.1–4.9%, but the 300 kb
  cold stretch stays at 75–95%.
- **The rate as a covariate is the most even, but not calibrated.** With
  the square root of the rate within 150 kb, the three rate classes hold
  0.3–2.8%, and power is 0.40–0.56 in each, close to the reference. The
  cold stretch still holds 11–25% and the hotspot 3–5%. Windows of ±500 kb
  and ±1 Mb, and the rate without the square root, are worse (the cold
  stretch 43–99%, or the hotspot 31–46%).
- The cold stretch is extreme only against a uniform genome. Against the
  neutral set of the pedigree map, no cold-stretch region exceeds the
  threshold without a correction, and 0.1–0.2% do with the covariate. The
  covariate then holds 0.0–2.8% for every map, with power 0.34–0.59.
- Standardising within 20 bins of the local rate instead (a rate-matched
  neutral set) leaves 3–4% in the lowest tenth with the rate within
  150 kb, and 5–8% with the rate within 500 kb or 1 Mb (10–12% without a
  correction). The resolution of the map decides.
- Every correction used the exact map of the simulation. A map estimated
  from linkage disequilibrium is itself lowered at sweeps (O'Reilly et
  al. 2008), which was not simulated.

### 3.16 EHH quantile distances

This experiment tested a statistic that keeps one point of each EHH curve instead of
its area. For each allele of a locus, *x_q* is the distance from the locus
at which the allele's EHH first is at or below *q*, with both sides
summed. The score is log10 of *x_q* of the derived allele over *x_q* of
the ancestral allele, standardised in derived-frequency bins as iHS is.
The scan stops when both alleles are at *q*, which is where iHS with
cutoff *q* stops, so the two do the same EHH work and differ only in what
they keep. Two forms were scored, the distance in base pairs with iHS's
gap scaling, interpolated between sites, and the distance counted in
sites, as nSL counts. Scores were computed by brute force in Python on the
loci of the regions of Section 3.12 within 25 kb of the selected site, and iHS at
cutoff 0.3 equals houki's. Each score was standardised against its own 500
neutral replicates. A replicate's score is the share of its loci with
|z| ≥ 2, or its most extreme locus.

*Table 30. Power of the EHH quantile distances and of iHS stopped at the
same EHH level, mean of seven sweep types (200 replicates each),
100 / 1,000 haplotypes. EHH work is the evaluations per neutral locus
relative to iHS at cutoff 0.05.*

| stop at EHH | EHH work | score | share with \|z\| ≥ 2 | most extreme locus |
|---|---|---|---|---|
| **0.05** | **1** | **iHS** | **0.53/0.66** | **0.39/0.55** |
| 0.3 | 0.17/0.15 | iHS | 0.49/0.58 | 0.30/0.31 |
| 0.25 | 0.23/0.18 | distance, bp | 0.37/0.57 | 0.28/0.31 |
| | | distance, sites | 0.35/0.47 | 0.29/0.31 |
| 0.5 | 0.09/0.07 | iHS | 0.48/0.51 | 0.19/0.17 |
| | | distance, bp | 0.38/0.48 | 0.19/0.19 |
| | | distance, sites | 0.38/0.48 | 0.26/0.28 |
| 0.75 | 0.05/0.04 | iHS | 0.40/0.41 | 0.13/0.12 |
| | | distance, bp | 0.40/0.42 | 0.13/0.16 |
| | | distance, sites | 0.41/0.46 | 0.27/0.23 |

- No quantile distance exceeds iHS at cutoff 0.3 under either region
  score. With the share of loci, the distance in base pairs is within 0.03
  of iHS stopped at the same level at 0.75 and at 1,000 haplotypes, and is
  0.10–0.12 below it at 0.5 and 0.25 with 100 haplotypes. The distance in
  sites is 0.11 below at 0.25 with 1,000 haplotypes as well.
- With the most extreme locus, the distance in sites is 0.07–0.14 above
  iHS stopped at 0.5 or 0.75, but every score stopped above 0.05 is far
  below its own power with the share of loci.
- The savings are in work that Table 16 shows to be a small part of the
  run time. iHS at cutoff 0.3 already takes 0.78–0.90 of the time at 0.05.
- Within 25 kb, iHS at cutoff 0.3 does not exceed iHS at 0.05 (0.49
  against 0.53, 0.58 against 0.66). Table 16 scored 250 kb around the
  site and included soft sweeps from 1%, which carried the gain there.
- The mean of seven sweep types has a 95% interval of about ±0.03, a
  single type ±0.07.
- The quantile distance was not implemented in houki.

### 3.17 Merging the K most common haplotypes

This experiment varied the number of haplotype classes that are merged. Take class
sizes *c* among *n* haplotypes, with *t*₁ ≥ *t*₂ ≥ … the largest. Then
H1K = [Σ *c*² + 2 Σ*ᵢ*<*ⱼ*≤K *tᵢtⱼ*] / *n*² in a window, and EHH1K is the
same over pairs, [Σ *c*(*c*−1) + 2 Σ*ᵢ*<*ⱼ*≤K *tᵢtⱼ*] / *n*(*n*−1), from a
locus to a site. K = 1 is H1 and the EHH of all haplotypes, K = 2 is H12
and the EHH12 of iHH12, and K = 3 is H123. iHH1K integrates EHH1K by
iHH12's rules, which stop on the unmerged EHH, so every K does the same
EHH work.

Scores were computed by brute force in Python. K = 2 equals houki's iHH12,
and K = 1, 2 and 3 its H1, H12 and H123. The data were constant-size
regions at human rates with 1 Mb added on each side (seven sweep types,
200 replicates each, 500 neutral), and the recurrent-mutation sweeps of
Section 3.4 (200 replicates, 500 neutral). iHH1K was standardised in one bin
against the neutral replicates, over the loci within 250 kb of the site,
and a replicate's score is the share of those loci with z ≥ 2. For H1K,
the score is the largest value of the windows (400 sites, every 50) that
overlap the same 500 kb.

*Table 31. Power at 1% FPR by the number of merged classes K, 100 /
1,000 haplotypes. Hard: the mean of an ongoing sweep (s 0.01, at 0.7) and
a complete one (s 0.05). Old: a complete sweep (s 0.01) 2,000 generations
ago. Soft: the mean of two sweeps (to 0.9 and complete, s 0.05) from each
starting frequency.*

| statistic | K | hard | old | soft from 1% | soft from 5% | mean of seven |
|---|---|---|---|---|---|---|
| H1K | 1 | 0.52/0.63 | 0.00/0.00 | 0.89/0.98 | 0.49/0.78 | 0.54/0.68 |
|  | 2 | 0.51/0.66 | 0.00/0.00 | 0.90/0.99 | 0.46/0.75 | 0.53/0.68 |
|  | 3 | 0.50/0.64 | 0.00/0.00 | 0.90/0.99 | 0.49/0.75 | 0.54/0.68 |
|  | 4 | 0.50/0.64 | 0.00/0.00 | 0.91/0.99 | 0.51/0.74 | 0.55/0.68 |
|  | 5 | 0.50/0.63 | 0.00/0.00 | 0.91/0.99 | 0.51/0.76 | 0.55/0.68 |
|  | 6 | 0.50/0.64 | 0.00/0.00 | 0.90/0.99 | 0.55/0.79 | 0.56/0.69 |
|  | 8 | 0.46/0.61 | 0.00/0.00 | 0.88/0.99 | 0.54/0.80 | 0.54/0.69 |
|  | 10 | 0.42/0.58 | 0.00/0.00 | 0.85/0.98 | 0.50/0.82 | 0.50/0.68 |
| iHH1K | 1 | 0.98/0.98 | 0.19/0.22 | 1.00/1.00 | 0.53/0.44 | 0.74/0.72 |
|  | 2 | 0.97/0.98 | 0.16/0.20 | 1.00/1.00 | 0.51/0.39 | 0.73/0.71 |
|  | 3 | 0.97/0.98 | 0.14/0.19 | 1.00/1.00 | 0.58/0.47 | 0.75/0.73 |
|  | 4 | 0.97/0.98 | 0.10/0.17 | 1.00/1.00 | 0.62/0.53 | 0.75/0.74 |
|  | 5 | 0.97/0.98 | 0.07/0.14 | 1.00/1.00 | 0.63/0.57 | 0.75/0.75 |
|  | 6 | 0.97/0.98 | 0.05/0.13 | 1.00/1.00 | 0.65/0.62 | 0.75/0.76 |
|  | 8 | 0.95/0.99 | 0.04/0.12 | 1.00/1.00 | 0.68/0.72 | 0.76/0.79 |
|  | 10 | 0.92/0.97 | 0.03/0.07 | 1.00/1.00 | 0.67/0.77 | 0.74/0.79 |

- For H1K, K has no effect up to 6, with every mean within 0.03 of H12's.
  At 100 haplotypes, K = 8 and 10 lose 0.10–0.14 on the complete hard
  sweep.
- iHH1K at K = 1, the integral of the unmerged EHH of all haplotypes, has
  the power of iHH12 (0.74 against 0.73, 0.72 against 0.71) and is
  0.02–0.03 above it on the old sweep. Merging two classes is not the
  source of iHH12's power.
- For iHH1K, power on soft sweeps from 5% rises with K, from 0.51 / 0.39
  at K = 2 to 0.67–0.68 at 100 haplotypes (K = 8 to 10) and 0.77 at 1,000
  (K = 10). Power on the old sweep falls from 0.16 to 0.03 at 100
  haplotypes and from 0.20 to 0.07 at 1,000. The other sweeps are at
  0.92–1.00 for every K, and the mean of seven changes by at most 0.08.
- The recurrent-mutation sweeps do not separate the values of K. iHH1K is
  at 0.99–1.00 for every K at θ 1 and 5, and H1K at 0.89–1.00 at θ 1 and
  0.66–0.96 at θ 5, lowest at K = 10.
- With the most extreme locus as the replicate's score, iHH1K shows the
  same rise on soft sweeps from 5% (0.41 / 0.25 at K = 2, 0.62 / 0.69 at
  K = 10) and a larger loss on the old sweep (0.50 to 0.07 at 100
  haplotypes, 0.66 to 0.27 at 1,000).
- A single sweep type has a 95% interval of about ±0.07, a mean of two
  ±0.05 and the mean of seven ±0.03. The replicates are the same for every
  K.

The same scores were then judged as a genome scan judges them, on the
recombination maps of Section 3.14. The neutral reference is random segments of
the pedigree map (1,000 replicates). The regions scored are neutral ones
in the lowest and the middle tenth of the local rate (1,000 each), and
the seven sweep types at a middle and at a high rate (200 each).

*Table 32. iHH1K against a genome-wide neutral reference on the pedigree
map, 1% FPR, 100 / 1,000 haplotypes. The neutral columns are
false-positive rates at a low and a middle rate. Hard and soft are as in
Table 31, at a middle rate. The last two columns are the mean of seven
sweep types at a middle and at a high rate.*

| K | neutral, low | neutral, middle | hard | soft from 1% | soft from 5% | mean, middle | mean, high |
|---|---|---|---|---|---|---|---|
| 1 | 0.130/0.136 | 0.000/0.000 | 0.52/0.44 | 0.62/0.47 | 0.03/0.01 | 0.33/0.26 | 0.02/0.01 |
| 2 | 0.130/0.130 | 0.000/0.000 | 0.55/0.45 | 0.70/0.53 | 0.04/0.01 | 0.37/0.28 | 0.03/0.01 |
| 3 | 0.136/0.137 | 0.000/0.000 | 0.54/0.45 | 0.71/0.57 | 0.04/0.01 | 0.37/0.29 | 0.03/0.01 |
| 5 | 0.107/0.133 | 0.000/0.000 | 0.46/0.41 | 0.60/0.53 | 0.02/0.01 | 0.31/0.27 | 0.01/0.00 |
| 6 | 0.116/0.108 | 0.000/0.000 | 0.45/0.38 | 0.59/0.46 | 0.02/0.01 | 0.30/0.24 | 0.01/0.00 |
| 8 | 0.113/– | 0.000/– | 0.40/– | 0.53/– | 0.01/– | 0.27/– | 0.00/– |
| 10 | 0.098/– | 0.000/– | 0.36/– | 0.43/– | 0.01/– | 0.23/– | 0.00/– |

- With rate variation the gain of a larger K is absent. Soft sweeps from
  5% are not detected at any K (0.01–0.04), and the mean power at a middle
  rate falls from 0.37 / 0.28 at K = 2 to 0.23 at K = 10 (100 haplotypes).
- K = 1 is 0.02–0.04 below K = 2 in the mean, and K = 3 equals K = 2.
- The false-positive rate in low-rate regions is 0.10–0.14 for every K.
  Merging more classes neither causes nor reduces it.
- At 1,000 haplotypes and K = 8 or 10, more than 1% of the reference's
  neutral regions have every locus at z ≥ 2. The threshold is then the
  highest possible score, and nothing exceeds it (–).
- The same holds for H1K. Its mean power at a middle rate falls from
  0.30 / 0.18 at K = 2 to 0.15 / 0.07 at K = 10.
- No K other than 2 and 3 (H123) is implemented in houki.

### 3.18 Dataset descriptors and the bounds of the defaults

This experiment asked which of houki's defaults act differently on different data.
Each chicken chromosome, YRI chromosome 22 and four simulated neutral
regions were scanned at the defaults and again with one bound lifted. A
bound's effect is the share of loci whose printed values differ between
the two runs, or that only one run writes.

*Table 33. Descriptors at the default settings. EHH evaluations are
per locus (iHS / nSL / iHH12). The chicken range is over its 33
chromosomes. Density and gaps are measured between the loci that iHS
writes, so they differ slightly from the run report, which counts all
loci kept (442 gaps over 20 kb on the chicken genome).*

| | chicken, genome | chicken, range | YRI chr22 |
|---|---|---|---|
| haplotypes | 98 | | 240 |
| loci per kb | 10.9 | 3.8–13.3 | 3.1 |
| median gap between loci, bp | 41 | 15–74 | 156 |
| gaps over 20 kb (`--gap-scale`) | 432 | | 29 |
| gaps over 200 kb (`--max-gap`) | 12 | | 1 |
| frequency bins with fewer than 20 loci | 0 of 89 | 0–11 | 0 of 91 |
| EHH evaluations per locus | 106/21/91 | 58–111/18–74/47–100 | 133/78/75 |
| iHS loci changed without `--max-extend` | 0.004% | 0–0.14% | 0.32% |
| iHH12 loci changed without `--max-extend` | 0 | 0 | 0 |
| iHS loci changed without `--gap-scale` | 1.5% | 0–14% (Z) | 2.2% |
| iHH12 loci added without `--max-gap` | 4,264 (0.04%) | 0–1,351 | 42 (0.03%) |
| nSL loci changed without `--max-extend-nsl` | 99.95% | 96.7–100% | 99.6% |

- `--max-extend`, `--max-gap` and the frequency bins act on fewer than
  0.4% of the loci of either real dataset (the bins with fewer than 20
  loci are on the two smallest chicken chromosomes, 30 and 32).
  `--gap-scale` acts on 1.5–2.2%, and on 14% of the chicken Z chromosome,
  whose loci are half as dense.
- nSL's limit of 100 sites ends nearly every curve, on every chromosome
  (96.7–100%). It is the only bound that does.
- The simulated regions (4 Mb) are too short for this comparison. 4–13%
  of their iHS loci change without `--max-extend`, because more curves
  reach the region's end.
- A sample of 1 Mb windows in every chromosome estimates the common
  descriptors of the chicken genome. With 5% of the genome, the density
  is within 2% (median over 100 samples, 7% at the 95th percentile), and
  the share of nSL curves cut within 0.03% (0.1%). Whole chromosomes drawn
  at random are 2–3 times less accurate. Rare events are not estimated.
  The genome has about 450 iHS loci that `--max-extend` changes, a 5%
  sample contains one of them in 57% of the draws, and they are not
  concentrated where loci are sparse (the sparsest 10% of windows hold
  1.8% of them).

A second experiment measured nSL's power at other limits, on the sweep
types of Section 3.17 at
human and chicken mutation rates (200 replicates each, 500 neutral). nSL
was standardised in frequency bins of the neutral replicates at the same
limit, and the score is the share of loci with |z| ≥ 2 within 250 kb.

*Table 34. Power of nSL at 1% FPR by `--max-extend-nsl`, 100 / 1,000
haplotypes. EHH work is relative to the default, 100 sites. Columns as in
Table 31.*

| rates | sites | EHH work | hard | old | soft from 1% | soft from 5% | mean of seven |
|---|---|---|---|---|---|---|---|
| human | 25 | 0.41/0.31 | 0.97/0.95 | 0.24/0.15 | 0.27/0.17 | 0.04/0.01 | 0.40/0.34 |
|  | 50 | 0.66/0.56 | 0.98/0.95 | 0.15/0.05 | 0.36/0.19 | 0.06/0.01 | 0.42/0.34 |
|  | 100 | 1.00/1.00 | 0.97/0.98 | 0.06/0.04 | 0.49/0.38 | 0.08/0.01 | 0.45/0.40 |
|  | 200 | 1.42/1.74 | 0.96/0.98 | 0.03/0.01 | 0.58/0.53 | 0.11/0.02 | 0.48/0.44 |
|  | 400 | 1.83/2.92 | 0.94/0.99 | 0.02/0.01 | 0.59/0.67 | 0.12/0.06 | 0.47/0.49 |
|  | 1600 | 2.39/6.56 | 0.80/0.99 | 0.01/0.02 | 0.44/0.76 | 0.09/0.17 | 0.38/0.55 |
| chicken | 25 | 0.46/0.37 | 0.96/0.96 | 0.27/0.26 | 0.26/0.22 | 0.04/0.03 | 0.40/0.38 |
|  | 50 | 0.69/0.61 | 0.97/0.97 | 0.18/0.18 | 0.33/0.31 | 0.04/0.03 | 0.41/0.40 |
|  | 100 | 1.00/1.00 | 0.98/0.98 | 0.09/0.10 | 0.45/0.46 | 0.04/0.03 | 0.43/0.43 |
|  | 200 | 1.41/1.65 | 0.99/0.98 | 0.07/0.04 | 0.62/0.54 | 0.08/0.03 | 0.49/0.45 |
|  | 400 | 1.92/2.71 | 0.99/0.99 | 0.02/0.04 | 0.72/0.66 | 0.11/0.08 | 0.52/0.50 |
|  | 1600 | 3.09/7.03 | 0.92/0.98 | 0.01/0.02 | 0.65/0.77 | 0.14/0.14 | 0.49/0.54 |

- A longer limit raises nSL's mean power at both densities, from 0.45 /
  0.40 at 100 sites to 0.48 / 0.44 at 200 at human rates, and from 0.43 /
  0.43 to 0.52 / 0.50 at 400 at chicken rates. The gain is on soft sweeps
  from 1% (0.38–0.49 at 100 sites, 0.53–0.72 at 200–400).
- The old sweep is detected only at short limits (0.15–0.27 at 25 sites,
  0.04–0.10 at 100, 0.01–0.07 above).
- At 100 haplotypes, power falls again beyond 200–400 sites, at both
  rates (0.38 and 0.49 at 1,600 sites). At 1,000 haplotypes it rises up to
  1,600 sites, for 6.6–7.0 times the EHH work.
- On the real genomes, each limit was compared with 100 sites as in Table
  19 (chicken / YRI chromosome 22). 200 sites keep 92 of 110 / 8 of 10 of
  the top-1% windows, with 110 / 10 of them in the top 5%, for 1.52 / 1.50
  times the EHH work. 400 sites keep 78 / 8 (109 / 9 in the top 5%) for
  2.37 / 2.11 times, and 50 sites keep 92 / 9 for 0.69 / 0.64 times. The
  window scores correlate 0.94 / 0.89 at 200 sites and 0.83 / 0.81 at 400
  (Spearman).
- houki's default is selscan's, 100 sites.

### 3.19 Settings compared against the defaults

Sections 3.20–3.27 compared the options that change a score against their default,
for the statistics that had no evaluated setting: the unphased and the
two-population statistics, the options `--alt`, `--keep-low-freq`,
`--wagh` and H12's window for every statistic they apply to, the genetic
map for XP-EHH and unphased iHS (Section 3.26), and the window summary (Section 3.27). Each
setting was compared with the default on the same replicates, each against
its own neutral reference. Before the runs, the panels were split into
design panels and held-out panels, and four criteria were fixed.

1. **Design panels.** Power over all sweeps rises by more than 0.02 on at
   least half the design panels, or the EHH work falls by at least 20%.
   In either case, no sweep group loses more than 0.05.
2. **Held-out panels.** No panel's power over all sweeps falls by more
   than 0.03.
3. **Calibration.** The realised FPR at nominal 1% is within
   0.008–0.012.
4. **Real genomes.** At least 80% of the default's top-1% windows stay in
   the top 1% (as in Table 19).

A sweep group is one of Table 2's six for msprime, and a single sweep for
SLiM. The realised FPR was 0.008–0.010 for every setting of Sections
3.20–3.25, and 0.008–0.011 for every window setting of Section 3.27 (the share of neutral windows
in the top 1%), so criterion 3 held throughout. Section 3.26 has no design and
held-out panels. Its map settings were judged by their false-positive
rates on each map, their power, and criterion 4.

*Table 35. Settings that met the criteria. Every other setting
tested failed criterion 1, 2 or both.*

- **Unphased iHS, `--cutoff`** 0.025–0.3: no value met criteria 1–3.
- **Unphased nSL, `--max-extend-nsl`** 25–1,600 sites: none.
- **iHS, nSL and unphased iHS, `--alt`**: did not meet them.
- **Unphased nSL, `--alt`**: met criteria 1–3. Criterion 4 kept 55 of 110
  windows on the chicken genome and 0 of 10 on YRI chr22.
- **iHS, nSL, H12, unphased iHS and nSL, `--keep-low-freq`**: did not
  meet them.
- **iHH12, `--alt`**: did not meet them.
- **iHH12, `--keep-low-freq`**: met criteria 1–3. Criterion 4 kept 49 of
  52 and 1 of 5.
- **H12, `--h12-window`** 100–1,600 sites: none.
- **XP-EHH and XP-nSL, phased and unphased, `--cutoff`** 0.025–0.3: none.
- **XP-nSL, phased and unphased, `--max-extend-nsl`** 50–800 sites: none.
- **XP-EHH and XP-nSL, phased and unphased, `--alt`**: did not meet them.
- **XP-EHH and XP-nSL, `--wagh`**: did not meet them.
- **Unphased iHS, `--map`** with the true map or every 1 Mb: neither met
  them.
- **XP-EHH, phased and unphased, `--map`**: the true map gained power.
  Criterion 4 kept 5 of 10 windows (YRI against CEU).
- **iHS and nSL, `--winsize` and `--crit-val`** (50–500 kb, 2 and 2.5):
  250 kb at 2 and 2.5, and 500 kb at 2.5, met criteria 1–3. They
  overlapped 50–69% of the chicken windows and 7–8 of 10 on YRI chr22.
- **Unphased iHS and nSL, `--winsize` and `--crit-val`**: 250 kb at 2 met
  criteria 1–3, overlapping 56–62% and 5–6 of 10.
- **iHH12, `--winsize` and `--crit-val`**: none.

Two settings of Sections 3.20–3.25 met criteria 1–3. Neither met criterion 4, since
on YRI chromosome 22 they keep none of 10 and one of 5 of the default's
top-1% windows. Of Sections 3.26 and 3.27, the true map for XP-EHH and windows of
250 kb (500 kb at critical value 2.5) gained power, but none met criterion
4. Windows of another size are not the default's windows, so for them
criterion 4 counts the default's top-1% windows that a top-1% window of
the setting overlaps.

### 3.20 The EHH cutoff for unphased iHS

This experiment repeated the cutoff study of Section 3.7 for unphased
iHS. The
design panels were the msprime constant-size panels with 1 Mb added on
each side. The bottleneck panels with the same flanks and the SLiM `dom`
model were held out.

*Table 36. Power of unphased iHS at 1% FPR by cutoff, 100 / 1,000
haplotypes, mean over the 16 sweeps of a panel (for `dom`, its three).
EHH work is relative to the default, over the design panels. The panels
are named by demography and rate. The last column counts the default's
top-1% windows that stay in the top 1% on the chicken genome and on YRI
chromosome 22.*

| cutoff | EHH work | constant, human | constant, chicken | bottleneck, human | bottleneck, chicken | `dom`, human | `dom`, chicken | real |
|---|---|---|---|---|---|---|---|---|
| 0.025 | 1.23 | 0.43/0.66 | 0.33/0.70 | 0.43/0.64 | 0.36/0.66 | – | – | 101/110, 10/10 |
| 0.05 (default) | 1.00 | 0.42/0.65 | 0.33/0.68 | 0.42/0.64 | 0.36/0.66 | 0.23/0.31 | 0.23/0.33 | |
| 0.1 | 0.77 | 0.40/0.65 | 0.34/0.66 | 0.41/0.62 | 0.35/0.65 | 0.23/0.31 | 0.22/0.34 | 93/110, 9/10 |
| 0.2 | 0.56 | 0.37/0.62 | 0.31/0.64 | 0.38/0.62 | 0.33/0.65 | 0.22/0.31 | 0.21/0.34 | 78/110, 9/10 |
| 0.3 | 0.47 | 0.34/0.60 | 0.29/0.64 | 0.36/0.60 | 0.31/0.64 | 0.21/0.32 | 0.19/0.34 | 66/110, 8/10 |

- Power changes by at most 0.02 per panel between 0.025 and 0.1. Above
  0.1 it falls on the msprime panels, by up to 0.08 at 0.3. On `dom` it is
  the same at every cutoff (0.19–0.34).
- Unlike phased iHS (Table 16), unphased iHS gains nothing from a higher
  cutoff. At 0.1 the work falls by 23%, and the largest loss in a sweep
  group is 0.07.
- On the real genomes, 0.1 keeps 93 / 110 and 9 / 10 of the top-1%
  windows, and all 110 and 9 of the 10 stay in the top 5%.

### 3.21 The site limit of unphased nSL

This experiment repeated the study of Table 34 with unphased nSL, with the same sweep types (200
replicates each, 500 neutral). The design set was constant-size regions,
and the bottleneck panels' demography was held out.

*Table 37. Power of unphased nSL at 1% FPR by `--max-extend-nsl`,
100 / 1,000 haplotypes. EHH work is relative to 100 sites. Hard, old and
the soft groups are as in Table 31. EHH work and these groups are on the
constant-size regions. The last two columns are the mean of seven sweep
types at constant size and with the bottleneck.*

| rates | sites | EHH work | hard | old | soft from 1% | soft from 5% | mean, constant | mean, bottleneck |
|---|---|---|---|---|---|---|---|---|
| human | 25 | 0.59/0.33 | 0.64/0.92 | 0.02/0.12 | 0.09/0.13 | 0.02/0.01 | 0.22/0.32 | 0.22/0.29 |
|  | 50 | 0.83/0.59 | 0.73/0.96 | 0.04/0.13 | 0.15/0.17 | 0.04/0.01 | 0.27/0.34 | 0.27/0.33 |
|  | 100 | 1.00/1.00 | 0.77/0.97 | 0.04/0.11 | 0.27/0.31 | 0.08/0.01 | 0.32/0.38 | 0.29/0.38 |
|  | 200 | 1.08/1.54 | 0.74/0.97 | 0.02/0.08 | 0.30/0.46 | 0.07/0.03 | 0.32/0.43 | 0.31/0.44 |
|  | 400 | 1.11/2.03 | 0.62/0.97 | 0.01/0.07 | 0.29/0.52 | 0.07/0.05 | 0.28/0.45 | 0.28/0.46 |
|  | 1600 | 1.12/2.35 | 0.49/0.96 | 0.01/0.05 | 0.16/0.51 | 0.04/0.04 | 0.20/0.44 | 0.17/0.46 |
| chicken | 25 | 0.56/0.38 | 0.64/0.95 | 0.05/0.30 | 0.08/0.23 | 0.05/0.03 | 0.23/0.39 | 0.21/0.31 |
|  | 50 | 0.78/0.62 | 0.70/0.97 | 0.03/0.23 | 0.11/0.26 | 0.05/0.03 | 0.25/0.39 | 0.24/0.33 |
|  | 100 | 1.00/1.00 | 0.69/0.97 | 0.03/0.14 | 0.12/0.31 | 0.04/0.02 | 0.25/0.39 | 0.27/0.36 |
|  | 200 | 1.17/1.59 | 0.68/0.98 | 0.02/0.12 | 0.16/0.44 | 0.04/0.04 | 0.25/0.43 | 0.28/0.40 |
|  | 400 | 1.28/2.42 | 0.61/0.98 | 0.01/0.10 | 0.18/0.55 | 0.07/0.07 | 0.25/0.47 | 0.28/0.45 |
|  | 1600 | 1.35/4.16 | 0.38/0.98 | 0.01/0.11 | 0.15/0.65 | 0.08/0.11 | 0.18/0.51 | 0.20/0.48 |

- At 1,000 haplotypes, a longer limit raises the mean power, as for
  phased nSL (Table 34). It rises from 0.38 (human rates) and 0.39
  (chicken rates) at 100 sites to 0.43 at 200, on soft sweeps from 1%. At
  100 haplotypes, the mean is the same at 100 and 200 sites and lower at
  1,600.
- At 200 sites, the ongoing sweep (*s* 0.01, at 0.7) loses 0.055 at 100
  haplotypes and human rates. No held-out panel loses power.
- At 100 haplotypes, 1,600 sites take 1.12–1.35 times the work of 100
  sites, and at 1,000 haplotypes 2.35–4.16 times.
- On the real genomes (chicken / YRI chromosome 22, as in Table 19), 200
  sites keep 90 / 110 and 6 / 10 of the top-1% windows (108 / 110 and
  10 / 10 in the top 5%), for 1.42 / 1.20 times the work. 50 sites keep
  92 / 110 and 5 / 10, and 400 sites 74 / 110 and 6 / 10.

### 3.22 Two populations

This experiment compared the settings of XP-EHH and XP-nSL, phased and unphased, on
the three SLiM two-population models, regenerated with 1 Mb added on each
side (Section 2.3). `xp` was the design model, `xpmig` and `xpold` were
held out. `xp`'s own five sweeps are detected at 0.95–0.98 by every
setting, so two weaker sweeps were added to it (Table 3). On real data the
settings were compared on 1000 Genomes chromosome 22, YRI against CEU
(Section 2.4).

*Table 38. Power of the two-population statistics at 1% FPR, 100 /
1,000 haplotypes per population, mean over the sweeps of a model and
both mutation rates. EHH work is relative to the default, over the design
panels. The `xp` columns are its five sweeps and the two weak ones added
for this comparison. The last column counts the default's 10 top-1% windows on YRI against
CEU, chromosome 22, that stay in the top 1%.*

| statistic | setting | EHH work | `xp` | `xp`, weak | `xpmig` | `xpold` | YRI |
|---|---|---|---|---|---|---|---|
| XP-EHH | default | 1.00 | 0.97/0.98 | 0.37/0.38 | 0.65/0.69 | 0.94/0.96 | |
|  | cutoff 0.025 | 1.58 | 0.97/0.98 | 0.40/0.43 | 0.73/0.77 | 0.93/0.94 | 8 |
|  | cutoff 0.1 | 0.60 | 0.97/0.97 | 0.33/0.32 | 0.57/0.59 | 0.96/0.96 | 6 |
|  | cutoff 0.2 | 0.32 | 0.96/0.96 | 0.25/0.26 | 0.51/0.53 | 0.95/0.96 | 3 |
|  | cutoff 0.3 | 0.21 | 0.95/0.96 | 0.21/0.25 | 0.49/0.48 | 0.94/0.95 | 4 |
|  | `--alt` | 1.04 | 0.97/0.98 | 0.37/0.38 | 0.67/0.70 | 0.94/0.96 | 9 |
|  | `--wagh` | 1.00 | 0.97/0.98 | 0.38/0.40 | 0.66/0.71 | 0.94/0.96 | 9 |
| XP-nSL | default | 1.00 | 0.97/0.97 | 0.36/0.34 | 0.75/0.80 | 0.94/0.97 | |
|  | cutoff 0.025 | 1.14 | 0.97/0.97 | 0.37/0.35 | 0.80/0.81 | 0.94/0.96 | 10 |
|  | cutoff 0.1 | 0.68 | 0.97/0.97 | 0.32/0.31 | 0.60/0.67 | 0.95/0.96 | 7 |
|  | cutoff 0.2 | 0.37 | 0.96/0.96 | 0.26/0.26 | 0.52/0.55 | 0.95/0.96 | 4 |
|  | cutoff 0.3 | 0.24 | 0.95/0.96 | 0.21/0.24 | 0.49/0.50 | 0.94/0.96 | 5 |
|  | limit 50 | 0.66 | 0.97/0.96 | 0.31/0.28 | 0.72/0.68 | 0.95/0.96 | 6 |
|  | limit 200 | 1.15 | 0.97/0.97 | 0.37/0.37 | 0.68/0.78 | 0.94/0.96 | 9 |
|  | limit 400 | 1.17 | 0.97/0.97 | 0.37/0.38 | 0.66/0.70 | 0.94/0.96 | 9 |
|  | limit 800 | 1.17 | 0.97/0.97 | 0.37/0.38 | 0.66/0.70 | 0.94/0.96 | 9 |
|  | `--alt` | 1.02 | 0.97/0.97 | 0.36/0.34 | 0.76/0.80 | 0.94/0.97 | 10 |
|  | `--wagh` | 1.00 | 0.97/0.97 | 0.37/0.35 | 0.77/0.83 | 0.95/0.97 | 8 |
| unphased XP-EHH | default | 1.00 | 0.96/0.96 | 0.28/0.27 | 0.49/0.52 | 0.96/0.98 | |
|  | cutoff 0.025 | 1.43 | 0.97/0.97 | 0.31/0.31 | 0.52/0.55 | 0.96/0.97 | 8 |
|  | cutoff 0.1 | 0.66 | 0.95/0.96 | 0.21/0.24 | 0.47/0.49 | 0.97/0.97 | 7 |
|  | cutoff 0.2 | 0.40 | 0.95/0.95 | 0.19/0.22 | 0.44/0.44 | 0.96/0.96 | 6 |
|  | cutoff 0.3 | 0.28 | 0.94/0.95 | 0.16/0.21 | 0.41/0.42 | 0.92/0.94 | 4 |
|  | `--alt` | 1.06 | 0.97/0.96 | 0.29/0.26 | 0.51/0.52 | 0.96/0.98 | 8 |
| unphased XP-nSL | default | 1.00 | 0.96/0.96 | 0.27/0.27 | 0.50/0.55 | 0.97/0.98 | |
|  | cutoff 0.025 | 1.40 | 0.97/0.96 | 0.30/0.30 | 0.54/0.62 | 0.96/0.97 | 6 |
|  | cutoff 0.1 | 0.66 | 0.95/0.96 | 0.21/0.24 | 0.48/0.49 | 0.97/0.98 | 9 |
|  | cutoff 0.2 | 0.40 | 0.95/0.96 | 0.18/0.23 | 0.45/0.46 | 0.96/0.96 | 6 |
|  | cutoff 0.3 | 0.28 | 0.93/0.95 | 0.15/0.20 | 0.41/0.42 | 0.92/0.94 | 6 |
|  | limit 50 | 0.96 | 0.96/0.96 | 0.26/0.26 | 0.53/0.58 | 0.97/0.97 | 10 |
|  | limit 200 | 1.00 | 0.96/0.96 | 0.27/0.27 | 0.49/0.52 | 0.97/0.98 | 10 |
|  | limit 400 | 1.00 | 0.96/0.96 | 0.27/0.27 | 0.49/0.52 | 0.97/0.98 | 10 |
|  | limit 800 | 1.00 | 0.96/0.96 | 0.27/0.27 | 0.49/0.52 | 0.97/0.98 | 10 |
|  | `--alt` | 1.06 | 0.96/0.96 | 0.28/0.27 | 0.51/0.55 | 0.97/0.98 | 10 |

- A lower cutoff (0.025) raises power on the weak sweeps by 0.01–0.05
  and with migration by 0.01–0.08, for 1.14–1.58 times the work. On the
  design panels, the mean gain is at most 0.02 per panel. Higher cutoffs
  lose on the weak sweeps and with migration (up to 0.30 at 0.3) and stay
  within 0.04 on `xpold`.
- XP-nSL's limit above 100 sites raises power on the weak sweeps by
  0.01–0.04 and lowers it with migration at 100 haplotypes (0.75 to
  0.66–0.68). For unphased XP-nSL, a limit above 100 sites changes
  nothing, because its curves end at the cutoff first (work 1.00).
- `--alt` and `--wagh` change power by at most 0.03 on any model.
- On YRI against CEU, cutoff 0.1 keeps 6–9 of the 10 top windows,
  `--alt` keeps 8–10, and `--wagh` 8–9.

### 3.23 The alternative EHH and sites below the MAF

This experiment compared `--alt` (EHH as the sum of squared haplotype frequencies)
and `--keep-low-freq` (sites below the MAF kept for the curves and H12's
windows, without being scored) with the default, on the eight msprime panels
without flanks. The constant-size panels were the design panels, and the
bottleneck panels were held out.

*Table 39. Power at 1% FPR with `--alt` and `--keep-low-freq`, 100
/ 1,000 haplotypes, mean over the 16 sweeps of a panel. EHH work is
relative to the default, over the design panels. The real column is as in
Table 36, with the work on YRI chromosome 22 in brackets.*

| statistic | setting | EHH work | constant, human | constant, chicken | bottleneck, human | bottleneck, chicken | real |
|---|---|---|---|---|---|---|---|
| iHS | default | 1.00 | 0.57/0.68 | 0.57/0.69 | 0.57/0.68 | 0.56/0.70 | |
|  | `--alt` | 1.15 | 0.43/0.68 | 0.44/0.68 | 0.44/0.68 | 0.41/0.69 | 73/110, 9/10 (1.32) |
|  | `--keep-low-freq` | 3.59 | 0.52/0.68 | 0.54/0.70 | 0.54/0.65 | 0.53/0.70 | 97/110, 7/10 (7.05) |
| nSL | default | 1.00 | 0.64/0.69 | 0.69/0.69 | 0.64/0.66 | 0.69/0.68 | |
|  | `--alt` | 1.00 | 0.65/0.69 | 0.70/0.69 | 0.65/0.67 | 0.69/0.69 | 97/110, 7/10 (1.00) |
|  | `--keep-low-freq` | 3.54 | 0.60/0.68 | 0.65/0.67 | 0.63/0.65 | 0.62/0.68 | 102/110, 3/10 (4.65) |
| iHH12 | default | 1.00 | 0.82/0.86 | 0.79/0.85 | 0.82/0.85 | 0.82/0.84 | |
|  | `--alt` | 1.08 | 0.80/0.86 | 0.78/0.85 | 0.81/0.85 | 0.78/0.84 | 48/52, 5/5 (1.05) |
|  | `--keep-low-freq` | 3.31 | 0.85/0.88 | 0.85/0.90 | 0.84/0.88 | 0.87/0.89 | 49/52, 1/5 (12.2) |
| H12 | default | – | 0.44/0.52 | 0.54/0.56 | 0.42/0.48 | 0.52/0.56 | |
|  | `--keep-low-freq` | – | 0.39/0.60 | 0.47/0.64 | 0.38/0.60 | 0.43/0.64 | – |
| unphased iHS | default | 1.00 | 0.40/0.66 | 0.36/0.66 | 0.40/0.60 | 0.36/0.66 | |
|  | `--alt` | 1.74 | 0.24/0.59 | 0.20/0.62 | 0.21/0.55 | 0.19/0.60 | 8/110, 0/10 (1.83) |
|  | `--keep-low-freq` | 2.26 | 0.39/0.61 | 0.40/0.61 | 0.37/0.56 | 0.38/0.61 | 94/110, 8/10 (3.36) |
| unphased nSL | default | 1.00 | 0.40/0.66 | 0.37/0.66 | 0.39/0.61 | 0.39/0.65 | |
|  | `--alt` | 1.00 | 0.46/0.67 | 0.50/0.68 | 0.42/0.64 | 0.47/0.67 | 55/110, 0/10 (1.00) |
|  | `--keep-low-freq` | 3.34 | 0.39/0.62 | 0.41/0.61 | 0.38/0.57 | 0.39/0.63 | 99/110, 3/10 (2.13) |

- `--alt` lowers power at 100 haplotypes for iHS (by 0.13–0.15) and
  unphased iHS (by 0.16–0.19), and raises it for unphased nSL (by
  0.03–0.13). At 1,000 haplotypes it changes power by at most 0.07.
- `--keep-low-freq` raises iHH12's power on every panel, by 0.02–0.06,
  most on complete sweeps (up to 0.14 in a group), for 3.3 times the
  work. It lowers the power of iHS and nSL at 100 haplotypes (by
  0.01–0.07) and of the unphased statistics at 1,000 (by 0.02–0.05). H12
  gains 0.08 at 1,000 haplotypes and loses 0.04–0.09 at 100.
- On the real genomes, the two settings that met criteria 1–3 differ from
  the default most on YRI. Unphased nSL with `--alt` keeps none of the 10
  top windows, and its window scores correlate 0.05 with the default's
  (Spearman, 0.58 on the chicken genome). iHH12 with `--keep-low-freq`
  keeps one of 5, for 12.2 times the work. On the chicken genome,
  `--keep-low-freq` adds 6–9% to the work of every statistic.

### 3.24 H12's window

This experiment compared H12 windows of 100 to 1,600 sites, each with a step of an
eighth of its length, with the default (400 sites, every 50), on the eight
msprime panels and the SLiM `dom` model.

*Table 40. Power of H12 at 1% FPR by window, 100 / 1,000
haplotypes, mean over the sweeps of a panel.*

| sites | constant, human | constant, chicken | bottleneck, human | bottleneck, chicken | `dom`, human | `dom`, chicken |
|---|---|---|---|---|---|---|
| 100 | 0.56/0.59 | 0.55/0.52 | 0.54/0.57 | 0.52/0.50 | 0.34/0.34 | 0.34/0.34 |
| 200 | 0.52/0.56 | 0.58/0.60 | 0.53/0.56 | 0.56/0.55 | 0.33/0.33 | 0.34/0.34 |
| 400 (default) | 0.44/0.52 | 0.54/0.56 | 0.42/0.48 | 0.52/0.56 | 0.33/0.33 | 0.33/0.33 |
| 800 | 0.32/0.39 | 0.48/0.53 | 0.28/0.36 | 0.44/0.53 | 0.25/0.29 | 0.33/0.33 |
| 1600 | 0.08/0.23 | 0.38/0.45 | 0.04/0.18 | 0.34/0.44 | 0.02/0.03 | 0.29/0.32 |

- Windows of 100 and 200 sites raise the mean power on most msprime
  panels (by up to 0.12 at human rates) and leave `dom` unchanged. They
  lose on soft sweeps from 5%, where 200 sites lose 0.43 at human rates
  and 1,000 haplotypes, and 100 sites lose 0.67. Windows of 800 and 1,600
  sites lose on every panel.
- Long windows lose most at human rates, where loci are sparser (about
  1.3 per kb against 5.3 at chicken rates). 400 sites span about 300 kb
  there and 75 kb at chicken rates.

### 3.25 Bounds of the unphased statistics

This experiment repeated the comparison of Table 33 for unphased iHS and nSL, and
counted the loci `--trunc-ok` adds: those whose curve reaches a
chromosome's end before it ends.

*Table 41. Effect of the bounds on the unphased statistics, and loci added
by `--trunc-ok`. Values are shares of loci, except for the counts of
loci added, and the chicken range is over its 33 chromosomes.*

| | chicken, genome | chicken, range | YRI chr22 |
|---|---|---|---|
| unphased iHS loci changed without `--max-extend` | 0 | 0 | 0 |
| unphased iHS loci changed without `--gap-scale` | 0.67% | 0–6.9% (Z) | 0.68% |
| unphased nSL loci changed without `--max-extend-nsl` | 99.1% | 54–100% | 95.7% |
| iHS loci added by `--trunc-ok` | 4,737 | | 75 |
| nSL loci added by `--trunc-ok` | 6,210 | | 200 |
| iHH12 loci added by `--trunc-ok` | 2,319 | | 49 |
| unphased iHS loci added by `--trunc-ok` | 1,631 | | 29 |
| unphased nSL loci added by `--trunc-ok` | 3,495 | | 108 |

- `--max-extend` and `--gap-scale` act on fewer than 0.7% of the loci of
  unphased iHS on either genome (6.9% on the chicken Z chromosome), less
  than half as many as for phased iHS (Table 33).
- Unphased nSL's limit ends most curves, as phased nSL's does. On
  chromosomes 16, 31 and 33, whose median gap between loci is 15–18 bp, it
  ends about half.
- `--trunc-ok` adds at most 0.06% of the loci on the chicken genome and
  0.16% on YRI chromosome 22.

### 3.26 A genetic map for XP-EHH and unphased iHS

This experiment repeated the map settings of Section 3.15 for the
statistics that section did not test:
houki without a map, with each replicate's true map, and with the true map
read every 1 Mb. Unphased iHS ran on the regions of Section 3.14. XP-EHH, phased and
unphased, needs two populations, which msprime cannot combine with a
sweep. Its false-positive rates therefore come from neutral msprime
regions on two populations, and its power from SLiM `xp` sweeps on the
same maps (Section 2.3), each judged against neutral sets from its own
simulator. As in Section 3.14, every set was normalised and thresholded on the
neutral set of its genome, with the same map setting. That is the uniform
map for the cold stretch and the hotspot, and any segment for the
pedigree-map tenths.

*Table 42. Share of neutral regions above the genome's 1% threshold, by
the recombination map at the region and the map given to houki, 100
/ 1,000 haplotypes (per population for XP-EHH), 2,000 regions each.*

| statistic | map at the region | no map | true map | true map every 1 Mb |
|---|---|---|---|---|
| unphased iHS | cold stretch | 0.099/0.042 | 0.181/0.431 | 0.099/0.042 |
| | hotspot | 0.009/0.009 | 0.009/0.013 | 0.009/0.009 |
| | pedigree, lowest tenth | 0.032/0.016 | 0.022/0.020 | 0.029/0.021 |
| | pedigree, middle tenth | 0.004/0.007 | 0.005/0.011 | 0.004/0.009 |
| | pedigree, highest tenth | 0.001/0.009 | 0.001/0.005 | 0.001/0.008 |
| XP-EHH | cold stretch | 0.035/0.033 | 0.038/0.035 | 0.035/0.033 |
| | hotspot | 0.009/0.009 | 0.009/0.009 | 0.009/0.009 |
| | pedigree, lowest tenth | 0.018/0.029 | 0.021/0.034 | 0.018/0.029 |
| | pedigree, middle tenth | 0.004/0.011 | 0.004/0.011 | 0.004/0.011 |
| | pedigree, highest tenth | 0.001/0.004 | 0.000/0.003 | 0.001/0.004 |
| unphased XP-EHH | cold stretch | 0.043/0.043 | 0.045/0.045 | 0.043/0.043 |
| | hotspot | 0.006/0.009 | 0.007/0.009 | 0.006/0.009 |
| | pedigree, lowest tenth | 0.023/0.028 | 0.022/0.027 | 0.023/0.028 |
| | pedigree, middle tenth | 0.005/0.010 | 0.009/0.011 | 0.005/0.010 |
| | pedigree, highest tenth | 0.004/0.003 | 0.002/0.003 | 0.004/0.003 |

*Table 43. Power by the recombination map at the sweep and the map given
to houki, against the genome's neutral set, 100 / 1,000 haplotypes.
For unphased iHS, the mean is over the seven sweep types of Section 3.14 (msprime).
For XP-EHH, it is over the two weak `xp` sweeps of Section 3.22 (SLiM, 300 replicates
each).*

| statistic | map at the sweep | no map | true map | true map every 1 Mb |
|---|---|---|---|---|
| unphased iHS | uniform | 0.36/0.65 | 0.36/0.65 | 0.36/0.65 |
| | cold stretch | (0.38/0.58) | (0.41/0.69) | (0.38/0.58) |
| | hotspot | 0.31/0.54 | 0.33/0.56 | 0.31/0.55 |
| | pedigree, lowest tenth | 0.19/0.40 | 0.15/0.38 | 0.18/0.40 |
| | pedigree, middle tenth | 0.21/0.52 | 0.16/0.50 | 0.21/0.52 |
| | pedigree, highest tenth | 0.13/0.45 | 0.09/0.40 | 0.12/0.44 |
| XP-EHH | uniform | 0.35/0.37 | 0.35/0.37 | 0.35/0.37 |
| | cold stretch | 0.53/0.55 | 0.54/0.55 | 0.53/0.55 |
| | hotspot | 0.22/0.23 | 0.22/0.22 | 0.21/0.23 |
| | pedigree, lowest tenth | 0.49/0.54 | 0.52/0.59 | 0.50/0.54 |
| | pedigree, middle tenth | 0.39/0.45 | 0.42/0.49 | 0.39/0.45 |
| | pedigree, highest tenth | 0.12/0.15 | 0.12/0.18 | 0.12/0.15 |
| unphased XP-EHH | uniform | 0.27/0.26 | 0.27/0.26 | 0.27/0.26 |
| | cold stretch | 0.45/0.43 | 0.45/0.44 | 0.45/0.43 |
| | hotspot | 0.15/0.14 | 0.15/0.14 | 0.15/0.14 |
| | pedigree, lowest tenth | 0.35/0.38 | 0.35/0.37 | 0.35/0.38 |
| | pedigree, middle tenth | 0.26/0.26 | 0.26/0.31 | 0.26/0.26 |
| | pedigree, highest tenth | 0.05/0.06 | 0.06/0.08 | 0.05/0.06 |

- **The true map miscalibrates unphased iHS**, as it does phased iHS
  (Section 3.15). Neutral regions with a cold stretch exceed the genome's
  threshold in 18% / 43% of cases with the map and 10% / 4% without it.
  On the pedigree map power falls by 0.02–0.05.
- **XP-EHH changes little with a map.** The false-positive rates move by
  at most 0.005. Phased XP-EHH gains 0.03–0.05 at the lowest and middle
  tenths of the pedigree map. Unphased XP-EHH gains 0.05 at the middle
  tenth with 1,000 haplotypes and at most 0.02 elsewhere. Both populations share
  the map, so it scales both integrals of a locus alike.
- **Without a map, XP-EHH also marks low-recombination regions**, though
  less than iHH12 does (Table 27). 3.3–4.3% of regions with a cold stretch
  and 1.8–2.9% in the lowest tenth exceed the 1% threshold. No map setting
  removes this.
- The map read every 1 Mb changes no rate or power by more than 0.01.
- The EHH work is the same with and without a map, because the bounds
  are in base pairs.
- **On YRI against CEU (chromosome 22, 21.7–45.6 Mb, the span of the
  pedigree map)** the true map keeps 5 of the default's 10 top-1% windows
  for XP-EHH, phased and unphased. It scores 17% (phased) and 28%
  (unphased) fewer loci. At those loci an integral is zero, because many
  of the map's 10 kb steps have rate zero.
- No map setting met criterion 1 for unphased iHS. For XP-EHH, the true
  map raised power by more than 0.02 at two of the five map classes and
  failed criterion 4 (5 of 10 kept).

### 3.27 Window size and the critical value

This experiment compared window summaries of 50, 100, 250 and 500 kb, each with
`--crit-val` 2 and 2.5, against the default (100 kb, 2). The runs were
the default runs of Section 3.23 on the eight msprime panels, and nothing was simulated again. Each
2 Mb region was divided into windows as houki's window summary does
([usage.md](usage.md), Windows). A locus counts as extreme at |z| ≥ the
critical value (for iHH12, z ≥ it). Windows with fewer than 10 loci are
not ranked, and the rest are ranked within 10 groups of locus count. A
window is in the top 1% when its share of extreme loci is above its
group's 99th percentile.
Groups and percentiles came from the windows of the neutral regions. The
window grid started at a random offset per region, so that the selected
site falls anywhere within a window, and only windows wholly inside a
region were counted. Power is the share of sweep regions whose window
holding the selected site is in the top 1%. A top 1% of windows covers 1%
of the genome at every window size. The constant-size panels were the
design panels, the bottleneck panels held out. On the real genomes the
stored default outputs were normalised again with `houki norm` at each
setting.

*Table 44. Power of the window holding the selected site, at the top 1% of
windows, mean over the sweeps and the four panels of each
demography, constant size / bottleneck. The last column is the share of
neutral windows in the top 1%, over every statistic and panel.*

| kb | crit | iHS | nSL | iHH12 | unphased iHS | unphased nSL | neutral |
|---|---|---|---|---|---|---|---|
| 50 | 2 | 0.44/0.43 | 0.48/0.47 | 0.37/0.44 | 0.31/0.30 | 0.32/0.32 | 0.008–0.010 |
| 50 | 2.5 | 0.45/0.44 | 0.48/0.47 | 0.65/0.66 | 0.27/0.26 | 0.27/0.26 | 0.009–0.010 |
| **100** | **2** | 0.52/0.51 | 0.56/0.56 | 0.79/0.80 | 0.39/0.38 | 0.40/0.39 | 0.010–0.010 |
| 100 | 2.5 | 0.53/0.52 | 0.55/0.56 | 0.80/0.81 | 0.33/0.32 | 0.33/0.32 | 0.010–0.010 |
| 250 | 2 | 0.58/0.57 | 0.61/0.61 | 0.77/0.78 | 0.46/0.45 | 0.47/0.46 | 0.010–0.011 |
| 250 | 2.5 | 0.59/0.58 | 0.61/0.61 | 0.78/0.79 | 0.40/0.39 | 0.39/0.38 | 0.010–0.011 |
| 500 | 2 | 0.59/0.58 | 0.62/0.62 | 0.74/0.76 | 0.49/0.47 | 0.48/0.47 | 0.010–0.011 |
| 500 | 2.5 | 0.61/0.59 | 0.62/0.62 | 0.76/0.77 | 0.43/0.41 | 0.41/0.39 | 0.010–0.011 |

*Table 45. Real genomes: the default's top-1% windows overlapped by a
top-1% window of the setting, chicken genome / YRI chromosome 22.*

| kb | crit | iHS | nSL | iHH12 | unphased iHS | unphased nSL |
|---|---|---|---|---|---|---|
| 50 | 2 | 105/110, 4/10 | 103/110, 4/10 | 44/52, 2/5 | 100/110, 6/10 | 97/110, 2/10 |
| 50 | 2.5 | 97/110, 4/10 | 88/110, 4/10 | 36/52, 3/5 | 62/110, 4/10 | 60/110, 3/10 |
| 100 | 2.5 | 86/110, 8/10 | 81/110, 8/10 | 40/52, 4/5 | 48/110, 7/10 | 53/110, 4/10 |
| 250 | 2 | 69/110, 7/10 | 76/110, 8/10 | 38/52, 3/5 | 68/110, 5/10 | 62/110, 6/10 |
| 250 | 2.5 | 68/110, 8/10 | 74/110, 8/10 | 31/52, 3/5 | 43/110, 4/10 | 40/110, 2/10 |
| 500 | 2 | 56/110, 8/10 | 64/110, 8/10 | 29/52, 3/5 | 58/110, 6/10 | 54/110, 7/10 |
| 500 | 2.5 | 55/110, 8/10 | 66/110, 8/10 | 27/52, 3/5 | 38/110, 5/10 | 36/110, 4/10 |

- **Windows of 250 and 500 kb raise the power of iHS, nSL and the
  unphased statistics** by 0.05–0.10 on every panel. They gain most on
  complete and soft sweeps from 1% (iHS at 250 kb: +0.16 and +0.12), whose
  signal spans several 100 kb windows, and lose on the ongoing sweep at s
  0.01 (iHS −0.02 at 250 kb, −0.06 at 500 kb).
- **50 kb windows lose 0.05–0.10 for every statistic**, most on complete
  sweeps (iHS −0.22).
- **iHH12 gains nothing from another window size.** 250 and 500 kb lose
  0.01–0.05, and the ongoing sweep at s 0.01 loses 0.08 at 250 kb. At
  50 kb and critical value 2, many windows tie at the 99th percentile, and
  power falls to 0.37–0.44.
- **A critical value of 2.5 changes the power of iHS, nSL and iHH12 by at
  most 0.02.** For the unphased statistics it loses 0.06–0.07 at every
  window size, most on the ongoing sweep at s 0.01 (−0.12 for unphased iHS
  at 250 kb).
- The share of neutral windows in the top 1% is 0.008–0.011 for every
  setting.
- **On the real genomes the top windows move.** For the settings that
  met criteria 1–3, 50–69% of the default's top-1% windows on the chicken
  genome are overlapped by a top-1% window of the setting, and 5–8 of 10
  on YRI chromosome 22. A critical value of 2.5 at 100 kb keeps 74–78% of
  them for iHS, nSL and iHH12 on the chicken genome and 44–48% for the
  unphased statistics. On one chromosome each of the 10 locus-count groups
  holds about one top-1% window, so YRI chromosome 22 has 10 at every
  window size.
- Windows of 250 kb (critical value 2 for every statistic but iHH12, and
  also 2.5 for iHS and nSL) and of 500 kb at 2.5 (iHS, nSL) met criteria
  1–3. None met criterion 4.

### 3.28 Normalising per chromosome or per class

This experiment asked whether one set of genome-wide bins treats chromosomes of
different size alike. The chicken genome has five macrochromosomes, five
intermediate ones (6–10), 22 microchromosomes (11–33, without 29) and Z.
Microchromosomes recombine faster and are denser in genes. iHS was
scanned once without normalisation and then normalised by `houki norm`
three ways: over the whole genome (the default), per chromosome
(`--norm-by chrom`) and per class (`--norm-groups` with the four classes
above). XP-EHH compared two halves of the 49 birds drawn at random (25
and 24). They come from one breed, so XP-EHH has no signal here and shows
how a null spreads over the classes. The top 1% of loci was marked with
`--crit-percent 0.01`, whose cutoffs stay genome-wide under every
setting. The top 1% of windows is houki's window ranking (100 kb,
ranked within groups of similar locus count). Its baseline is each
class's share of the ranked windows, not of the loci.

*Table 46. iHS on the chicken genome, per chromosome class: share
of loci, of the top-1% loci and of the top-1% windows, in %, normalised
over the genome / per chromosome / per class.*

| class | loci | top-1% loci | windows | top-1% windows |
|---|---|---|---|---|
| macro | 62.5 | 64.9/60.8/62.5 | 58.9 | 71.8/70.9/69.1 |
| intermediate | 15.0 | 7.7/15.7/15.6 | 14.2 | 1.8/15.5/13.6 |
| micro | 19.0 | 26.1/20.3/18.9 | 19.3 | 19.1/9.1/13.6 |
| Z | 3.6 | 1.4/3.2/3.0 | 7.7 | 7.3/4.5/3.6 |
| n | 11.27 M | 112,686 | 10,294 | 110 |

*Table 47. XP-EHH between two random halves of the birds, as
Table 46.*

| class | loci | top-1% loci | windows | top-1% windows |
|---|---|---|---|---|
| macro | 62.4 | 60.7/62.4/62.7 | 58.8 | 55.0/57.7/57.3 |
| intermediate | 15.1 | 11.4/15.0/14.4 | 14.2 | 8.2/10.9/11.8 |
| micro | 19.1 | 25.7/20.7/20.9 | 19.3 | 32.3/28.6/25.9 |
| Z | 3.4 | 2.3/1.9/2.0 | 7.7 | 4.5/2.7/5.0 |
| n | 12.15 M | 121,520 | 10,313 | 220 |

- **Genome-wide bins put iHS's top loci on the microchromosomes.** They
  hold 19.0% of the loci and 26.1% of the top 1%. The intermediate
  chromosomes hold 15.0% and 7.7%, and 2 of the 110 top windows.
- **Per chromosome or per class, iHS's top loci follow the loci.** Each
  class's share of the top 1% is within 1.7 points of its share of the
  loci per chromosome, and within 0.6 points per class.
- **The top windows move with the loci, but macrochromosomes keep more
  than their share.** The intermediate class gains 15 windows per
  chromosome and 13 per class. Microchromosomes fall from 21 windows to
  10 and 15, below their 19.3% of the ranked windows. Macrochromosomes
  hold 69–72% of the top windows under every setting, against 59% of the
  ranked windows. With 110 windows, one window is 0.9 points.
- **The XP-EHH null is uneven over the classes too.** Genome-wide, the
  microchromosomes hold 25.7% of the top loci and 32.3% of the top
  windows, against 19.1% of the loci. Per chromosome and per class, the
  top loci come within 2 points of the locus shares, while the
  microchromosomes still hold 26–29% of the top windows.
- **Per chromosome, small chromosomes lose loci.** 247 iHS loci on
  chromosomes 30 and 32 fall in frequency bins of fewer than 20 loci and
  are not normalised. Per class, none is lost. XP-EHH, with one bin per
  group, loses none either way.
- The genome-wide cutoffs move little: |z| from 2.78 to 2.74 (lower) and
  from 2.39 to 2.36 (upper) for iHS.

The same outputs set the threshold of the report's hint to normalise
chromosomes apart. Under one genome-wide scale, the SD of a chromosome's
normalised scores shows how well that scale fits it. Table 48 gives the
mean of |SD − 1| over the chromosomes with at least 1,000 loci, weighted
by their loci. For a human baseline with several chromosomes, iHS and
nSL were run on the 1000 Genomes YRI samples, chromosomes 13–22, and
normalised together by `houki norm`.

*Table 48. Spread of the chromosomes' SD of normalised scores:
range and loci-weighted mean of |SD − 1|.*

| data | statistic | normalised | SD range | mean \|SD − 1\| |
|---|---|---|---|---|
| chicken, 33 chr. | iHS | genome | 0.84–1.51 | 0.060 |
| | iHS | per class | 0.86–1.41 | 0.047 |
| | iHS | per chromosome | 0.99–1.00 | 0.000 |
| | XP-EHH | genome | 0.64–1.15 | 0.083 |
| YRI, chr. 13–22 | iHS | genome | 0.94–1.10 | 0.031 |
| | nSL | genome | 0.95–1.14 | 0.035 |

- Chicken's genome-wide scale fits its chromosomes about twice as
  unevenly as the human one fits chromosomes 13–22. The hint fires from
  0.05, which separates the two, and needs at least three chromosomes of
  1,000 loci.
- The share of extreme loci in the smallest, middle and largest third of
  the chicken loci (ordered by chromosome length) does not separate
  them: 1.0%, 0.9% and 1.1% for iHS. The microchromosomes' excess and the
  intermediate chromosomes' deficit fall in the same third.

### 3.29 Frequency bins of equal count

This experiment compared houki's 100 frequency bins of equal width with 100 bins
holding about as many loci each (`--bin-mode count`), for iHS and nSL.
The eight msprime panels were simulated again from their seeds (2,000 neutral
replicates and 500 per sweep), and each panel was normalised against its
neutral replicates as in Section 3.1, once per mode. Equal-count edges came from
the neutral loci's frequencies. Power is the region score of Section 2.5 at 1% FPR,
the mean over the sweeps. On the real genomes, the default outputs were
normalised again with `houki norm` in each mode.

*Table 49. Equal-width / equal-count bins: bins holding loci, and
power at 1% FPR, mean over the sweeps of each panel.*

| panel | iHS bins | iHS power | nSL bins | nSL power |
|---|---|---|---|---|
| const human 100 | 91/71 | 0.567/0.566 | 91/63 | 0.638/0.640 |
| const human 1,000 | 91/100 | 0.680/0.683 | 91/100 | 0.687/0.680 |
| const chicken 100 | 91/71 | 0.566/0.567 | 91/63 | 0.693/0.692 |
| const chicken 1,000 | 91/100 | 0.693/0.692 | 91/100 | 0.690/0.689 |
| bottleneck human 100 | 91/72 | 0.566/0.569 | 91/64 | 0.635/0.634 |
| bottleneck human 1,000 | 91/100 | 0.680/0.673 | 91/100 | 0.662/0.662 |
| bottleneck chicken 100 | 91/72 | 0.561/0.558 | 91/64 | 0.687/0.683 |
| bottleneck chicken 1,000 | 91/100 | 0.697/0.700 | 91/100 | 0.684/0.688 |

- **Equal-count bins change power by at most 0.007** on every panel and
  for both statistics, within the confidence intervals of ±0.02. The
  realised FPR is 0.0100 in both modes.
- **No locus is lost in either mode.** With the MAF filter at 0.05, every
  bin of equal width holds at least 20 neutral loci on every panel, and
  on the chicken genome and YRI chromosome 22 as well.
- **With 100 haplotypes there are fewer bins.** Frequencies are
  multiples of 1/100, and the low ones each hold more than 1% of the
  loci, so equal-count bins merge into 63–72. On the real genomes they
  are 75 (chicken, 98 haplotypes) and 78 (YRI, 240 haplotypes).
- **On YRI chromosome 22 the bins are more even**: 682–4,334 loci per
  bin, against 163–12,208 with equal width. The number of extreme iHS
  loci changes by less than 1% on both genomes.

### 3.30 Rsb against the XP statistics

This experiment compared Rsb with XP-EHH, XP-EHH `--wagh` and XP-nSL, all at houki's
defaults (Rsb with the 1 Mb reach and the gap rules), on the three
two-population models with flanks and the same replicates as Section
3.22.
Each statistic was normalised against its model's neutral replicates in
one bin, once by mean and SD and once by median and MAD (`--norm-center
median --norm-scale mad`). The region score is that of Section 3.22, the share of loci
with *z* ≥ 2 within 250 kb of the centre, since the sweep is in `--pop`.
XP-EHH, `--wagh` and XP-nSL reproduce the thresholds and power exactly
(Table 38).

*Table 50. Power at 1% FPR, 100 / 1,000 haplotypes per population,
mean over the sweeps of a model and both mutation rates. Columns as in
Table 38.*

| statistic | normalisation | `xp` | `xp`, weak | `xpmig` | `xpold` |
|---|---|---|---|---|---|
| XP-EHH | mean/SD | 0.97/0.98 | 0.37/0.38 | 0.65/0.69 | 0.94/0.96 |
|  | median/MAD | 0.97/0.98 | 0.37/0.39 | 0.65/0.69 | 0.94/0.96 |
| XP-EHH `--wagh` | mean/SD | 0.97/0.98 | 0.38/0.40 | 0.66/0.71 | 0.94/0.96 |
|  | median/MAD | 0.97/0.98 | 0.38/0.40 | 0.66/0.70 | 0.94/0.96 |
| XP-nSL | mean/SD | 0.97/0.97 | 0.36/0.34 | 0.75/0.80 | 0.94/0.97 |
|  | median/MAD | 0.97/0.97 | 0.36/0.35 | 0.75/0.80 | 0.94/0.96 |
| Rsb | mean/SD | 0.98/0.98 | 0.40/0.45 | 0.77/0.82 | 0.86/0.93 |
|  | median/MAD | 0.98/0.98 | 0.40/0.45 | 0.78/0.82 | 0.85/0.93 |

*Table 51. Power at 1% FPR per sweep, mean/SD, 100 / 1,000
haplotypes, mean over both mutation rates. The first two `xp` rows are
the weak sweeps.*

| model | s | t | XP-EHH | `--wagh` | XP-nSL | Rsb |
|---|---|---|---|---|---|---|
| `xp` | 0.0025 | 2000 | 0.38/0.41 | 0.39/0.42 | 0.37/0.37 | 0.39/0.46 |
|  | 0.005 | 1000 | 0.35/0.36 | 0.37/0.37 | 0.34/0.32 | 0.42/0.44 |
|  | 0.005 | 1500 | 0.88/0.90 | 0.89/0.90 | 0.87/0.87 | 0.90/0.92 |
|  | 0.005 | 2000 | 0.98/0.98 | 0.98/0.99 | 0.98/0.98 | 0.98/0.99 |
|  | 0.01 | 1500 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |
|  | 0.05 | 300 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |
|  | 0.05 | 1000 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |
| `xpmig` | 0.005 | 1500 | 0.70/0.72 | 0.72/0.75 | 0.74/0.78 | 0.74/0.78 |
|  | 0.01 | 1500 | 0.49/0.54 | 0.49/0.55 | 0.66/0.73 | 0.63/0.70 |
|  | 0.05 | 1000 | 0.76/0.81 | 0.76/0.82 | 0.84/0.89 | 0.95/0.98 |
| `xpold` | 0.005 | 4000 | 0.86/0.90 | 0.85/0.90 | 0.85/0.91 | 0.69/0.84 |
|  | 0.01 | 4000 | 0.97/0.99 | 0.97/0.99 | 0.97/0.99 | 0.89/0.96 |
|  | 0.05 | 3000 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |

*Table 52. Pearson correlation of Rsb with each XP statistic on the
neutral replicates, over the loci both write, range over the two
mutation rates. Spearman's is within 0.02 of it.*

| model | haplotypes | XP-EHH | `--wagh` | XP-nSL |
|---|---|---|---|---|
| `xp` | 100 | 0.73 | 0.97 | 0.72 |
|  | 1,000 | 0.81 | 0.98 | 0.77–0.79 |
| `xpmig` | 100 | 0.68–0.70 | 0.93 | 0.60–0.64 |
|  | 1,000 | 0.75–0.76 | 0.93–0.94 | 0.64–0.68 |
| `xpold` | 100 | 0.67–0.68 | 0.96–0.97 | 0.65–0.67 |
|  | 1,000 | 0.76–0.77 | 0.97–0.98 | 0.73–0.75 |

- **Rsb has the highest power with migration and on the weak sweeps, and
  the lowest after the old split.** With migration it reaches 0.77/0.82,
  against 0.65/0.69 for XP-EHH and 0.75/0.80 for XP-nSL; its gain is in
  the strong sweep (0.95/0.98 against 0.76–0.84/0.81–0.89). On `xpold` it
  reaches 0.86/0.93 against 0.94–0.96, and on the oldest weak sweep
  0.69/0.84 against 0.85–0.86/0.90–0.91.
- **Median and MAD change power by at most 0.01** for every statistic and
  model. The realised FPR is 0.0100 in both.
- **Rsb follows `--wagh` closely** (r 0.93–0.98). Both compute each
  population's homozygosity over the pairs within its core alleles. With
  XP-EHH and XP-nSL, r is 0.60–0.81, lowest with migration and at 100
  haplotypes.

### 3.31 Unphased Rsb

This experiment compared unphased Rsb (`--rsb --unphased`) with phased
Rsb on the runs and replicates of Section 3.30. Unphased Rsb groups individuals by genotype, as
unphased XP-EHH does. In each population, nEHHS is the share of the pairs
of individuals within the core's genotypes whose genotypes still agree.
Normalisation, region score and FPR are as in Section 3.30. Phased Rsb
reproduces its thresholds and power exactly. The unphased XP-EHH and XP-nSL columns
are those of Table 38.

*Table 53. Power at 1% FPR, 100 / 1,000 haplotypes per population,
mean over the sweeps of a model and both mutation rates. Columns as in
Table 38.*

| statistic | `xp` | `xp`, weak | `xpmig` | `xpold` |
|---|---|---|---|---|
| Rsb | 0.98/0.98 | 0.40/0.45 | 0.77/0.82 | 0.86/0.93 |
| Rsb unphased | 0.97/0.97 | 0.34/0.33 | 0.58/0.59 | 0.96/0.97 |
| XP-EHH unphased | 0.96/0.96 | 0.28/0.27 | 0.49/0.52 | 0.96/0.98 |
| XP-nSL unphased | 0.96/0.96 | 0.27/0.27 | 0.50/0.55 | 0.97/0.98 |

*Table 54. Power at 1% FPR per sweep, 100 / 1,000 haplotypes, mean
over both mutation rates. The first two `xp` rows are the weak sweeps.
"u" marks the unphased statistics.*

| model | s | t | Rsb | u Rsb | u XP-EHH | u XP-nSL |
|---|---|---|---|---|---|---|
| `xp` | 0.0025 | 2000 | 0.39/0.46 | 0.36/0.37 | 0.30/0.30 | 0.29/0.30 |
|  | 0.005 | 1000 | 0.42/0.44 | 0.31/0.30 | 0.25/0.23 | 0.25/0.23 |
|  | 0.005 | 1500 | 0.90/0.92 | 0.87/0.86 | 0.84/0.83 | 0.83/0.83 |
|  | 0.005 | 2000 | 0.98/0.99 | 0.99/0.98 | 0.98/0.98 | 0.98/0.98 |
|  | 0.01 | 1500 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |
|  | 0.05 | 300 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |
|  | 0.05 | 1000 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |
| `xpmig` | 0.005 | 1500 | 0.74/0.78 | 0.68/0.69 | 0.63/0.65 | 0.63/0.66 |
|  | 0.01 | 1500 | 0.63/0.70 | 0.48/0.49 | 0.42/0.43 | 0.42/0.47 |
|  | 0.05 | 1000 | 0.95/0.98 | 0.59/0.60 | 0.44/0.47 | 0.44/0.53 |
| `xpold` | 0.005 | 4000 | 0.69/0.84 | 0.89/0.93 | 0.91/0.93 | 0.91/0.94 |
|  | 0.01 | 4000 | 0.89/0.96 | 0.98/0.99 | 0.99/0.99 | 0.99/0.99 |
|  | 0.05 | 3000 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 | 1.00/1.00 |

*Table 55. Phased against unphased, each statistic on the neutral
replicates, normalised scores over the loci both write, range over
both mutation rates. Pearson r / share of the top 1% of loci.*

| model | haplotypes | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|
| `xp` | 100 | 0.86–0.87 / 0.50–0.52 | 0.87–0.88 / 0.52 | 0.83–0.85 / 0.44–0.46 |
|  | 1,000 | 0.87–0.89 / 0.51–0.55 | 0.90 / 0.59 | 0.85–0.87 / 0.47–0.50 |
| `xpmig` | 100 | 0.83–0.84 / 0.36–0.39 | 0.88 / 0.39–0.40 | 0.83–0.85 / 0.35–0.38 |
|  | 1,000 | 0.84–0.85 / 0.36–0.39 | 0.92 / 0.44–0.45 | 0.85–0.86 / 0.37–0.39 |
| `xpold` | 100 | 0.88–0.89 / 0.53–0.56 | 0.88–0.90 / 0.54–0.57 | 0.84–0.86 / 0.45–0.48 |
|  | 1,000 | 0.89–0.90 / 0.55–0.58 | 0.91 / 0.60–0.61 | 0.86–0.88 / 0.48–0.51 |

rehh's unphased rule (`scan_hh(phased = FALSE)`) counts only the
individuals homozygous at the core, each in a group of its own, and EHHS
is the share of them that stay homozygous. It was compared on a subset:
20 neutral replicates and 20 of the strongest sweep of each model, human
mutation rate, 100 haplotypes, both tools without a reach and with houki's
gap rules. houki's phased Rsb equals rehh's there (r 1.000, every top-1%
locus shared).

*Table 56. Raw Rsb of houki's and rehh's unphased rules against phased Rsb
and against each other (the subset above). Pearson r / share of the top 1% of
loci.*

| model | replicates | houki u ~ phased | rehh u ~ phased | houki u ~ rehh u |
|---|---|---|---|---|
| `xp` | neutral | 0.85 / 0.46 | 0.69 / 0.34 | 0.56 / 0.21 |
|  | s 0.05, t 300 | 0.93 / 0.61 | 0.93 / 0.51 | 0.87 / 0.37 |
| `xpmig` | neutral | 0.86 / 0.37 | 0.70 / 0.15 | 0.60 / 0.11 |
|  | s 0.05, t 1000 | 0.89 / 0.56 | 0.85 / 0.28 | 0.76 / 0.23 |
| `xpold` | neutral | 0.86 / 0.50 | 0.67 / 0.29 | 0.55 / 0.21 |
|  | s 0.05, t 3000 | 0.92 / 0.57 | 0.84 / 0.45 | 0.77 / 0.32 |

On real data, the phased and unphased statistics were run at the defaults
on 1000 Genomes chromosome 22 (YRI against CEU, 120 and 122 individuals)
and on chicken chromosomes 10 and 16, each split into two halves of 24
individuals.

*Table 57. Phased against unphased on real data, normalised scores over
the loci both write. Pearson r / share of the top 1% of loci; for
chromosome 22 also the shared top 5% of 100 kb windows (of 19). Chicken
chromosome 16 has 24 windows.*

| data | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|
| YRI–CEU chr22 | 0.83 / 0.46 | 0.88 / 0.51 | 0.83 / 0.45 |
| windows | 13 | 14 | 11 |
| chicken chr10 | 0.72 / 0.03 | 0.84 / 0.34 | 0.71 / 0.14 |
| chicken chr16 | 0.60 / 0.24 | 0.64 / 0.27 | 0.53 / 0.28 |

- **Unphased Rsb has the highest power of the unphased statistics** on the
  weak sweeps (0.34/0.33 against 0.27–0.28) and with migration (0.58/0.59
  against 0.49–0.55). On the strong `xp` sweeps and on `xpold` all three
  are within 0.01–0.02.
- **Phase matters most for Rsb with migration.** Unphased Rsb loses 0.19
  and 0.23 there, most in the strong sweep (0.95/0.98 to 0.59/0.60). On
  `xpold` it gains 0.10 and 0.04, as the unphased XP statistics do (Table
  38), and lacks phased Rsb's weakness there. It gains nothing from 1,000
  haplotypes over 100, where phased Rsb gains up to 0.07.
- **Unphased Rsb follows phased Rsb nearly as closely as the unphased XP
  statistics follow theirs.** Its r is 0.83–0.88, against 0.83–0.90 for
  XP-EHH and 0.87–0.92 for XP-nSL. The gap to XP-EHH is largest after the
  old split (0.84–0.88 against 0.88–0.90), and with migration there is
  none. The share of the top 1% follows from r: two normal scores at r
  0.85 share 45% of their top 1%.
- **houki's unphased rule is closer to phased Rsb than rehh's** on every
  model, most on neutral loci (r 0.85–0.86 against 0.67–0.70) and with
  migration. The two unphased rules correlate at r 0.55–0.87.
- **On real data, the three statistics lose about as much without phase.**
  On chromosome 22 unphased Rsb keeps r 0.83, as XP-EHH. In the chicken
  halves of 24 individuals every statistic agrees less, and XP-EHH and Rsb
  keep 3% and 14% of their top 1%.

### 3.32 Censored curves

houki does not write a locus whose curve reaches the first or last site
of its chromosome, or crosses a gap longer than `--max-gap`, before it
ends. A curve that reaches `--max-extend` is integrated up to that point,
and the locus is written. This experiment counted both kinds of locus
with iHS at the defaults of houki 1.1.0, and how they relate to the
top-1% windows.

The data were the chicken genome and YRI chromosomes 1–22: the biallelic
SNPs of the 120 unrelated YRI individuals of Table 5 at MAF ≥ 0.05, with
duplicate positions removed. Each dataset was scanned three times. The
default run was compared with `--trunc-ok --max-gap 0`, which also
writes the loci censored at a chromosome end or a gap, and with
`--max-extend 0`, which has no cap. Each run was normalised on its own,
with the default 100 kb windows.

*Table 58. Censored iHS loci and the top-1% windows. Censored: loci
written only with `--trunc-ok --max-gap 0`. Capped: loci whose score
changes without the cap. Gained and lost compare each run's top-1%
windows with the default's.*

| | chicken | YRI |
|---|---|---|
| loci, default | 11,268,552 | 8,357,942 |
| censored | 11,252 (0.10%) | 11,959 (0.14%) |
| censored at \|*z*\| ≥ 2 | 2.4% | 21.7% |
| all loci at \|*z*\| ≥ 2 | 4.5% | 4.5% |
| capped | 450 (0.004%) | 23,483 (0.28%) |
| top-1% windows, default | 110 | 247 |
| holding a censored locus | 0 | 10 |
| holding a capped locus | 0 | 18 |
| censored written: gained/lost | 2/2 | 4/4 |
| no cap: gained/lost | 0/0 | 0/0 |

- **Censored loci are rare**, 0.10% of the loci on the chicken genome
  and 0.14% on YRI.
- **On YRI they are extreme five times as often as other loci** (21.7%
  against 4.5% at \|*z*\| ≥ 2). On the chicken genome they are less often
  extreme (2.4%).
- **Writing them changes few top-1% windows**, 2 of 110 on the chicken
  genome and 4 of 247 on YRI. None of the 4 windows YRI gains holds a
  censored locus, so the change comes from the shifted normalisation.
- **On YRI, the extreme censored loci lie in windows that are already in
  the top 1% or cannot be ranked.** Of the 2,601, 338 lie in 8 windows that
  are in the top 1% either way, 689 in top-5% windows, and 406 in 133
  windows with fewer than `--min-snps` loci, next to gaps. The other
  1,168 lie in windows outside the top 5%.
- **Without the 1 Mb cap, the top-1% windows do not change.** The cap
  shortens 0.28% of the curves on YRI and 0.004% on the chicken genome.
  Without it, 66 YRI loci reach a chromosome end and are not written.

### 3.33 Missing genotypes

houki skips a row with a missing genotype in any sample it reads. This
check counted such rows in the real data with bcftools (`GT="mis"`).

*Table 59. Rows with at least one missing genotype.*

| dataset | rows | with a missing genotype |
|---|---|---|
| chicken genome | 12.8 million | 0 |
| 1000 Genomes chromosome 22, all samples | 1.07 million | 0 |

- **Neither dataset has a missing genotype.** Both were imputed during
  phasing (Section 2.4), so the rule removes no rows here. Raw genotype
  calls, which `--unphased` can read, were not tested.

## 4. Limitations

- **Simulations favour statistics without an allele contrast.**
  Recombination was uniform, and every neutral set had the true
  demography. On real genomes, regions of low recombination or few
  markers also produce long haplotypes. iHS's allele ratio cancels this,
  but iHH12 and H12 do not (Tables 22 and 27). For iHH12, the marker
  density can be corrected (Table 25), but the recombination rate cannot
  be corrected in this way (Table 27), and no correction tested removed
  its effect at every scale (Table 29). Only Sections 3.14, 3.15 and 3.26 varied the
  recombination rate, and every other experiment used a uniform rate.
- **The region score was chosen on the same simulations.** Absolute power
  is therefore slightly optimistic. Comparisons between statistics are not
  affected.
- **Regions are 2 Mb.** Strong or old sweeps can reach the region's ends.
  The cutoff study (Section 3.7) added 1 Mb on each side to avoid this.
- **Scenarios are weighted equally.** How often each kind of sweep occurs
  in nature is not modelled.
- **The cutoff study used constant size and two bottlenecks.** The recent
  one (SLiM) has no flanks (Table 17), and the one with flanks (msprime,
  Table 18) is older than every sweep. Errors were not tested with it.
- **The error model is simple.** Real errors cluster. Missing genotypes
  were counted only in imputed data, which has none (Table 59).
- **Real data are limited.** They are one chicken breed and one human
  chromosome, without recombination maps or ancestral alleles.
- **Some explanations are hypotheses.** These are why old sweeps score
  below neutral after a bottleneck, why errors help completed sweeps, and
  why high cutoffs help iHS. None was tested directly. A tail term does
  not reproduce the gain of a higher cutoff (Table 24).

## 5. Reproducibility

Every replicate's random seeds derive from its scenario name and number,
so replicates are regenerated instead of stored. Each experiment runs from
the repository after `nix develop` and `make venv`.

*Table 60. Commands for each experiment, by the section that reports it,
and its run time at 64 parallel jobs unless stated.*

- **3.1–3.4.** `make eval` (half an hour)
- **3.4–3.5.** `make eval-slim` (35 minutes)
- **3.6.** `prototype/evaluate.py run --errors`, then `score --errors`,
  `report --errors` (1.8 h)
- **3.7, Table 16.** `make eval-cutoffs` (2.4 h)
- **3.7, Table 17.** `prototype/evaluate.py run --cutoffs-dom`, then
  `score --cutoffs-dom`, `report --cutoffs-dom`, after the `slim` step of
  Section 3.4 (5 minutes)
- **3.7, Table 18.** `prototype/evaluate.py run --cutoffs-bottleneck`,
  then `score --cutoffs-bottleneck`, `report --cutoffs-bottleneck` (1.1 h)
- **3.8.** `prototype/evaluate.py analyse cutoffs-real`
- **3.9.** `prototype/evaluate.py run --thinning`, then `score
  --thinning`, `report --thinning`, after Table 16 for its comparison
  (1.4 h)
- **3.10.** `prototype/evaluate.py tshr`
- **3.11.** `bench/scale_sim.py`, `bench/scale_run.py`;
  `docs/benchmarks.md`
- **3.12.** `prototype/evaluation/shape.py run --root bench/results/shape
  --n 100` (and `--n 1000`), then `analyse` (15 minutes with Section 3.16)
- **3.13.** `prototype/evaluation/shape.py run --density --root
  bench/results/p2 --n 100` (and `--n 1000`), then
  `prototype/evaluation/density.py design`; `prototype/evaluation/density.py
  real <iHH12 output>` (1.2 h)
- **3.14.** `make eval-rmaps`, with the map of Section 2.3 unpacked into
  `data/maps/decode2010/` (17 minutes)
- **3.15.** after Section 3.14: `prototype/evaluate.py run --rmaps --gmap
  t --neutral-reps 2000 --root bench/results/p3` (and `--gmap s`), then
  `prototype/evaluation/recomb.py --gmap t` (and `s`);
  `prototype/evaluation/recomb_cov.py`,
  `prototype/evaluation/recomb_bins.py` (31 minutes)
- **3.16.** after the `run` step of Section 3.12:
  `prototype/evaluation/shape.py quantiles` with the same options
- **3.17.** `prototype/evaluation/merge.py run --root bench/results/s9 --n
  100` (and `--n 1000`), then `prototype/evaluation/merge.py table` with
  the same options, after the `slim` step of Section 3.4 (23 minutes);
  Table 32: both with `--rmaps --neutral-reps 1000`, on the map of
  Section 3.14 (1.1 h)
- **3.18, Table 33.** `prototype/tune.py profile`, then `prototype/tune.py
  sample`, with the chicken genome split by chromosome in
  `data/bench/real_chr/` (2 minutes)
- **3.18, Table 34.** `prototype/tune.py nsl`; on the real genomes
  `prototype/evaluate.py analyse nsl-real` (7 minutes)
- **3.20.** `prototype/evaluate.py run --exp x1`, then `score --exp x1`,
  `report --exp x1`; on the real genomes `prototype/evaluate.py analyse
  x1-real` (2.2 h at 80 jobs)
- **3.21.** `prototype/tune.py nsl --unphased --demography const` (and
  `bottleneck`); `prototype/evaluate.py analyse x2-real` (10 minutes at 80
  jobs)
- **3.22.** `prototype/evaluate.py slim --exp x3`, then `run`, `score`,
  `report` with `--exp x3`; `prototype/evaluate.py analyse x3-real` (3.9 h
  of forward simulation and 9.4 h of scans at 80 jobs)
- **3.23.** as Section 3.20 with `--exp x4`; `prototype/evaluate.py
  analyse x4-real` (1.3 h at 80 jobs)
- **3.24.** as Section 3.20 with `--exp x5` (1 h at 80 jobs)
- **3.25.** `prototype/tune.py profile` (3 minutes at 80 jobs)
- **3.26.** `prototype/evaluate.py run --exp x7` (with `--match const-`,
  `split-`), `slim --exp x7 --sweep-reps 300`, `run --exp x7 --match xp-
  --sweep-reps 300`, then `prototype/evaluation/recomb_x7.py`;
  `prototype/evaluate.py analyse x7-real`, all in
  `bench/results/rec/x7x8.sh` (2.6 h of forward simulation and 1.6 h of
  scans at 80 jobs)
- **3.27.** after Section 3.23: `prototype/evaluation/windows_x8.py`;
  `prototype/evaluate.py analyse x8-real` (6 minutes at 80 jobs)
- **3.28.** `prototype/evaluation/normby.py`; Table 48
  `prototype/evaluation/spread.py`, whose docstring has the YRI runs
  (4 minutes, most of it the analysis)
- **3.29.** `prototype/evaluation/bincount.py run`, then `score`
  (28 minutes at 32 jobs)
- **3.30.** `prototype/evaluate.py slim --exp x3`, then
  `prototype/evaluation/rsb.py run`, then `score` (4.4 h of forward
  simulation and 1.6 h of scans, on a machine shared with another job)
- **3.31.** after Section 3.30: `prototype/evaluation/ursb.py run`,
  `run-xp`, then `score`; `ursb.py rehh` for the rehh subset; real data:
  houki with `--xpehh --xpnsl --rsb`, with and without `--unphased`, on
  the panels of `bench/rsb_rehh.py` (at 32 jobs on a shared machine, 57
  minutes of scans for Rsb, 31 minutes for the unphased XP statistics and
  2 minutes for the rehh subset)
- **3.32.** the three houki runs in the docstring of
  `prototype/evaluation/censor.py`, then `censor.py` on their directories
  (2 minutes of scans, most of it the one-thread runs without a cap)
- **3.33.** `bcftools query -i 'GT="mis"' -f '%POS\n'` on each file

The real-genome comparisons of Sections 3.20–3.23 take 4 minutes together
at 80 jobs.

Section 3.14 needs the pedigree map. Download
`https://stdpopsim.s3.us-west-2.amazonaws.com/genetic_maps/HomSap/DeCodeSexAveraged_GRCh38.tar.gz`
(SHA-256 `431feece641a720021b1834b97867cbc9842617a11aff6cdd4138af4ac910459`)
and unpack it into `data/maps/decode2010/`.

Run Python scripts as `.venv/bin/python -I`. Results are written to
`bench/results/`, which is not versioned. The `metrics*.csv` files hold
every power value with its confidence interval, AUC and localisation, at
1% and 5% FPR.

## 6. Open questions

- **Merging more than two haplotypes.** With a uniform recombination rate,
  merging up to ten classes in the integrated statistic raises power on
  soft sweeps from 5% (Table 31). Against a genome-wide reference on a
  real map, it does not (Table 32). Whether it helps once the reference
  accounts for the local rate is not known, nor whether the number can be
  chosen for each region (as LASSI estimates the number of sweeping
  haplotypes).
- **Earlier stopping.** The distance at which EHH falls to a quantile is
  not more powerful than a higher cutoff within 25 kb of the site
  (Table 30). It was not scored over 250 kb windows or on soft sweeps from
  1%.
- **nSL's site limit.** A longer limit gains on soft sweeps and loses an
  old one (Table 34), and on real genomes it keeps most of the top windows
  at 200 sites. It was not tested with errors. Unphased nSL behaves the same
  way, also under a bottleneck (Table 37).
- **Settings that change real-genome rankings.** iHH12 with
  `--keep-low-freq` and unphased nSL with `--alt` gain power in
  simulation and on YRI chromosome 22 share almost none of the default's
  top windows (Table 39). Windows of 250 kb gain power in simulation
  (Table 44) and do not overlap 31–50% of the default's top windows on
  the chicken genome (Table 45). The true map for XP-EHH keeps half of
  them (Section 3.26). Which ranking is closer to the true sweeps is not known.
- **A genetic map with steps of zero rate.** With the pedigree map,
  XP-EHH loses 17–28% of its loci on YRI against CEU, whose integrals are
  zero (Section 3.26). A map smoothed over such steps was not tested.
- **Two-population sweeps.** Every setting detects most of the simulated
  sweeps (Table 38), so the comparison rests on two weak sweeps and on the
  held-out models.
- **The cutoff** under a recent bottleneck with flanks, and with errors.
- **Thinning for iHH12** with the cores kept at full density, on real
  genomes, and with errors.
- **H12 window size** matched to the expected sweep footprint.
- **iHH12 on real genomes.** A neutral reference that accounts for
  recombination (Tables 27 and 29) is open, for example neutral
  simulations on the genome's own map, or a covariate fitted on the data.
  So are the effect of a map estimated from linkage disequilibrium, and
  whether its sparse-region windows are sweeps (Table 26).
- **H12 and marker density.** H12 has no normalisation, and its windows are
  counted in sites, so their length in base pairs varies with the density.
- **Missing genotypes in raw calls.** Imputed data has none (Table 59),
  so how many rows unphased raw calls lose to the rule is not known. Nor
  is the effect of haplotype identity that tolerates errors.
- **Genotyping arrays.** Random thinning to a tenth of the sites keeps
  most of the power of iHS, nSL and iHH12 (Table 20). Arrays differ from
  random thinning: their sites are chosen for even spacing and common
  alleles, and they hold a fixed number of sites, from about 10,000 to
  1 million. How much power each statistic loses on such panels is not
  known. Uniform, evenly spaced and frequency-ascertained subsets of
  several sizes would answer it, in simulation and on the real genomes.

## 7. References

- Ferrer-Admetlla A et al. (2014). *Molecular Biology and Evolution*
  31:1275–1291. doi:10.1093/molbev/msu077 (nSL)
- Garud NR et al. (2015). *PLoS Genetics* 11:e1005004.
  doi:10.1371/journal.pgen.1005004 (H12)
- Kong A et al. (2010). Fine-scale recombination rate differences between
  sexes, populations and individuals. *Nature* 467:1099–1103.
  doi:10.1038/nature09525 (pedigree recombination map)
- O'Reilly PF, Birney E, Balding DJ (2008). Confounding between
  recombination and selection, and the Ped/Pop method for detecting
  selection. *Genome Research* 18:1304–1313. doi:10.1101/gr.067181.107
- Rahman A, Smith TQ, Szpiech ZA (2025). Fast and memory-efficient dynamic
  programming approach for large-scale EHH-based selection scans. *Molecular
  Biology and Evolution* 42:msaf275. doi:10.1093/molbev/msaf275 (selscan v2.1)
- Rahman A, Smith TQ, Szpiech ZA (2026). Selection scans and downstream
  analysis with selscan. *Human Population Genetics and Genomics* 6:0005.
  doi:10.47248/hpgg2606020005 (selscan v3.0)
- Rubin CJ et al. (2010). Whole-genome resequencing reveals loci under
  selection during chicken domestication. *Nature* 464:587–591. doi:10.1038/nature08832 (TSHR)
- Sabeti PC et al. (2007). *Nature* 449:913–918. doi:10.1038/nature06250
  (XP-EHH)
- Szpiech ZA, Hernandez RD (2014). selscan: an efficient multithreaded
  program to perform EHH-based scans for positive selection. *Molecular
  Biology and Evolution* 31:2824–2827. doi:10.1093/molbev/msu211
- Szpiech ZA et al. (2021). *Evolution Letters* 5:408–421.
  doi:10.1002/evl3.232 (XP-nSL)
- Szpiech ZA (2024). *Bioinformatics* 40:btae006.
  doi:10.1093/bioinformatics/btae006 (selscan 2.0, unphased statistics)
- Torres R, Szpiech ZA, Hernandez RD (2018). Human demographic history has
  amplified the effects of background selection across the genome. *PLoS
  Genetics* 14:e1007387. doi:10.1371/journal.pgen.1007387. Correction: *PLoS
  Genetics* 15:e1007898 (2019), doi:10.1371/journal.pgen.1007898. (iHH12)
- Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006). A map of recent
  positive selection in the human genome. *PLoS Biology* 4:e72.
  doi:10.1371/journal.pbio.0040072 (iHS)
