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
statistics from a VCF, with the same results and faster
(`README.md`). `docs/usage.md` describes its statistics and options,
`docs/compatibility.md` its agreement with selscan 3.2.0 and the few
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
| selscan | 3.2.0 | the rules of every statistic; agreement and runtime |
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
| replicates per panel | 2,000 neutral, 500 per sweep, where a section gives no other count |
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
imputed with Beagle 5.5. Of the 12.8 million rows, 1.9 million are indels,
and no row has fewer than three copies of its minor allele: the variants
with one or two copies are missing from the file. The human data are the
biallelic SNPs of the 1000 Genomes high-coverage phased panel (release
2022-04-22), with the individuals unrelated and trio children removed. In
neither dataset is the ancestral allele known, so allele 1 is the
alternative allele.

For the two-population comparison of Section 3.22, the 122 unrelated CEU
individuals of the same panel (244 haplotypes) were added on chromosome 22
as the reference population, with YRI as the first.

Section 3.43 uses the same YRI and CEU individuals on all 22 autosomes,
with the same filter: 8.7 million loci at MAF ≥ 0.05 in YRI and 5.9
million in CEU.

Sections 3.23, 3.36 and 3.51 also use the unfiltered genotypes of the same
birds: the 11.9 million biallelic SNPs on chromosomes 1–28 and 30–33
that passed the GATK filters, with no frequency filter. Of their genotypes, 1.2% were
missing. Beagle 5.5 phased them and imputed the missing ones, with 20
burn-in and 50 phasing iterations and no genetic map.

Section 3.37 also uses 25 red junglefowl of ENA PRJEB30270, whose genotypes
were called together with the birds' and filtered and phased in the same
way. They serve only to estimate a recombination map.

One bird is almost never heterozygous on the chicken Z chromosome. It is
probably a female whose single Z was imputed as diploid. A principal
component analysis of the chicken data shows no separate subgroups. No
pedigree is known for the birds. Some are close relatives, and some carry
long runs of homozygosity.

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
  Section 3.4. Table 134: K = 1 against K = 2 on the pedigree map, with
  intervals and the largest-*z* region score. Data: new msprime regions on
  the pedigree map segments of Section 3.14.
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
- **3.34.** Cutoffs from simulated neutral nulls, normalised like the
  data: by demography, by the amount simulated, and against real windows.
  Data: neutral chicken simulations (village history, constant size,
  commercial lines); YRI and CEU, chromosomes 1–22, with a simulated twin
  on the deCODE map.
- **3.35.** Power of every statistic under the history of domestic
  chicken: sweeps by type, age and strength, wrong neutral models, panel
  size, the reference population, commercial lines. Data: msprime and
  SLiM simulations of the village population and of commercial lines at
  three recombination rates.
- **3.36.** Power under the history of a small closed flock, by where the
  allele was selected, and that flock's genomes against its simulated
  null with genotype errors, missing calls and phasing. Data: SLiM and
  msprime simulations of the flock at two recombination rates; the
  chicken genomes of Section 2.4, unfiltered, low-quality genotypes
  masked.
- **3.37.** The flock's null on two recombination maps, read in base
  pairs and on the maps, and variants of its history. Data: SLiM and
  msprime simulations of the flock; a chicken linkage map lifted to
  GRCg6a; red junglefowl genomes; the birds of Section 3.36; YRI and CEU
  of Section 3.34.
- **3.38.** A rate floor for the genetic map (`--map-floor`): the loci and
  windows it changes, and the extreme iHS it bounds. Data: YRI and CEU on
  chromosome 22 with the pedigree map of Section 3.26; the flock's null on
  the linkage map of Section 3.37.
- **3.39.** Whether any way of reading a genetic map scores iHS better
  than base pairs do: the map, a rate floor, a constant in the integrals,
  and standardising within rate classes. Data: the simulated regions of
  Sections 3.14 and 3.15.
- **3.40.** The script that builds a simulated null for any panel
  (`scripts/simnull.py`): whether it reproduces the cutoffs of Section 3.34,
  what the panel it reads and the density it thins to do to those cutoffs,
  what its map and window options change, whether phasing the simulated
  genotypes is worth its time, whether the null fits the panel statistic by
  statistic, how much sequence a cutoff needs, and what a genome costs. Data: YRI and CEU on chromosome 22 with the deCODE map, as in
  Section 3.34; the chicken panel of Section 2.4 at three recombination
  rates.
- **3.41.** Whether settings other than the defaults find more sweeps
  under the chicken histories, and whether the best setting changes with
  the history: the reach, the gap rule, the EHH cutoff, the MAF and
  `--recommended`. Data: the lines, the village and the flock of
  Sections 3.35 and 3.36.
- **3.42.** In which unit the heavy neutral tail of unphased iHS and nSL
  ends at the same place for every panel size, whether a floor on the
  minor allele gives the two statistics power as `--maf` and as a screen
  after scoring, whether leaving out only the loci that carry the tail
  does as well, and what it does to the real panels. Data: the nulls of
  Sections 3.35 and 3.36, the village's sweeps of Section 3.35, the
  chicken panel and YRI chromosome 22 of Section 2.4.
- **3.43.** How much of iHH12's excess in sparse regions the density
  normalisation of Section 3.13 removes on a human genome, and what the
  windows it leaves at the top have in common. Data: YRI and CEU on the
  22 autosomes, the chicken panel, and the pedigree map of Section 3.14.
- **3.44.** How far the tails of the normalised scores lie from the
  standard normal that `--p-value` assumes, in neutral data and in real
  panels, how many loci `--p-adjust` then keeps, and how many with
  p-values from a simulated null. Data: the neutral
  sets and the simulated human genomes of Section 3.34, YRI and CEU on
  the 22 autosomes, and the chicken panel.
- **3.45.** Whether a run of several populations (`--pops`) writes for
  each what a run of its own writes, and what the shared parse costs a
  run of one population in instructions. Data: chromosome 19 of the 1000
  Genomes high-coverage panel with all 3,202 individuals in 26
  populations, and a simulated panel of 50 individuals.
- **3.46.** Whether another summary of a window's loci ranks windows
  better than the share that is extreme: the mean of the absolute normalised
  score, the largest score, the mean of the ten largest and a smoothed
  track; how often the share ties on real output; and what a minimum number
  of loci per window buys. Data: the msprime panels of Sections 3.1 and 3.14
  at 100 and 1,000 haplotypes, the SLiM models of Section 3.22, the chicken
  village history of Section 3.35, the chicken genome and chromosome 15 of
  the 1000 Genomes panel.
- **3.47.** Whether a bound on the shared length that iHS reads gives it
  more power: a class ratio of pair lengths truncated at 50 to 200 kb, and
  `--max-extend` at 25 to 200 kb with and without `--cutoff 0`, against iHS
  at the default and at `--cutoff 0.3` and 0.5, on regions of ±25 kb and
  ±250 kb and on three recombination maps. Data: msprime constant-size
  regions of 100 haplotypes with 1 Mb added on each side, four sweep types.
- **3.48.** Whether scores that contrast no allele classes (iHH12, the mean
  shared tract of all pairs with and without the cutoff, the per-side share
  of pairs sharing more than a length, and EHH at a fixed number of
  families) beat iHH12 on regions of varying recombination rate under three
  standardisations, at 100, 300 and 1,000 haplotypes, and what each costs in
  a PBWT walk. Data: msprime constant-size regions on the segments of the
  pedigree map and on a uniform map, five sweep types.
- **3.49.** Nucleotide diversity in windows against the per-side share of
  pairs sharing more than 25 kb on old complete sweeps, by the sweep's age,
  and the two scores on a bottleneck and on a mutation rate halved over
  200 kb. Data: msprime constant-size regions of 100 and 1,000 haplotypes on
  the segments of the pedigree map and on a uniform map, ten sweep types.
- **3.50.** Whether one pooled cutoff for a window's mean normalised score
  is as well determined as the cutoffs for the share of extreme loci and the
  largest score, what a neutral set held out of the cutoff realises at the
  nominal rate, how the three measures behave by a window's locus count, what
  the two tails of a two-population statistic reach, and what thinning the
  regions to a panel's marker spacing does to the statistics that are not its
  reason. Data: the simulated regions and panel scans of Section 3.40, with
  iHH12 normalised again as `--recommended` normalises it, one unphased run
  and one two-population run of their own.
- **3.51.** The two scores of Section 3.49 on a real genome: the rank of the
  windows at known loci, what each score's top windows are made of, their
  agreement, and the size of the pair sharing. Data: the unfiltered chicken
  genotypes, and neutral sets of Section 3.49.
- **3.52.** How many simulated regions a window cutoff that follows the
  window's locus count needs to hold the nominal rate overall and in the
  sparsest and densest tenth of the windows, six rules compared held out,
  what each marks in a panel's windows, the two tails of a two-population
  statistic, the unphased case, the whole YRI genome against a null, and
  what the rule costs in detection. Data: six simulated nulls of 100 to 500
  regions of 10 Mb, and YRI on the 22 autosomes.
- **3.53.** Power on genotyping arrays of 600 to 10 sites per Mb, by how the
  sites are chosen (at random, evenly spaced, evenly spaced and common) and
  with settings fitted to the spacing. Data: msprime regions with constant
  size and with the bottleneck, the sixteen sweeps of Table 2, and the SLiM
  sweeps with two populations, 100 and 1,000 haplotypes, human-like rates,
  2,000 neutral replicates (1,000 with two populations) and 500 a sweep.
- **3.54, Tables 211–216.** The windows of a whole genome's scan that an
  array of 600 to 10 sites per Mb keeps, by how its sites are chosen and with
  the fitted settings. Data: arrays thinned from the chicken Ixworth panel
  (discovery in the red junglefowl) and from YRI with CEU, all autosomes.
- **3.55, Tables 217–218.** Each of the fitted settings' three options set
  alone, on the random and even arrays of 60, 20 and 10 sites per Mb. Data:
  the panels and arrays of Section 3.54.
- **3.56, Tables 219–223.** nSL's site limit of 100 against 200 on arrays of
  600 to 10 sites per Mb, and against the fitted settings' limit on the
  sparse ones. Data: the panels and arrays of Section 3.54 (chicken, and YRI
  with CEU).
- **3.57, Tables 224–234.** nSL's and unphased nSL's site limits of 25 to 400
  sites with genotype errors and phase switches, 200 against 100. Data: the
  sweep types of Table 34 at constant size with the errors of Table 4 and the
  two realistic ones together, 2,000 neutral replicates and 400 a sweep.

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
constant size, 1,000 neutral replicates and 500 a sweep. Work and run time
are relative to cutoff 0.05 (ranges over four panels). Run time is one
thread, whole run.*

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
- iHH12's power moves by at most 0.05 between 0.025 and 0.1: it is highest
  at 0.1 with 100 haplotypes (0.83) and at 0.01–0.025 with 1,000 (0.86). It
  loses little up to 0.3 (0.79 / 0.79).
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
(msprime, all 16 sweeps, 1 Mb added on each side), 100 / 1,000 haplotypes,
1,000 neutral replicates and 500 a sweep. Work and run time are relative to
cutoff 0.05 (ranges over four panels). Run time is one thread, whole run.*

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
| selscan 3.2.0 | 1 | 233 s | 1.8 GiB |
| houki | 1 | 29 s | 1.8 GiB |
| houki | 22 | 3 s | 2.1 GiB |
<!-- /gen:research-table23-table -->

<!-- gen:research-table23-speed -->
- selscan takes 7.9 times as long as houki at one thread, and houki uses
  about as much memory.
<!-- /gen:research-table23-speed -->
<!-- gen:research-table23-concordance -->
- Both report the same 13,851 loci with identical allele frequencies, and
  iHS differs by at most 5 × 10⁻⁶.
<!-- /gen:research-table23-concordance -->
<!-- gen:research-table23-chicken -->
- On the chicken genome at 44 threads, one run per chromosome, iHS without
  normalisation takes 1.0 s in houki and 34.0 seconds in selscan 3.2.0 (34×,
  see `docs/benchmarks.md`). houki on the whole genome as one file, with
  normalisation, takes 1.3 s.
<!-- /gen:research-table23-chicken -->
- houki's run time grows linearly with the number of loci and of
  haplotypes. With selscan's classic engine it grows faster than linearly
  with marker density: on 1 Mb of the scaling panels at mutation rate × 0.5
  to 4, at one thread, selscan 3.1.0's run time rises as density to the
  power 1.7 (10,000 haplotypes) and 1.9 (100,000). selscan 3.2.0's default
  engine was not run on these panels. `docs/benchmarks.md` has the detailed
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

**K = 1 against K = 2 on a recombination map, with intervals.** Table 32
gives the two values of K as point estimates and with the share of loci
at *z* ≥ 2 only. This check repeated the comparison of K = 1 and K = 2
with the largest *z* of the region as a second score and with a paired
bootstrap of their difference. It reran the runs of Table 32 (the
pedigree map of Section 3.14, 100 haplotypes) on replicate numbers shifted
by 100,000, which gives new ancestry seeds, mutation seeds and map
segments: 500 neutral replicates for each of the genome-wide reference and
the lowest, middle and highest tenth of the local rate, and 200 per sweep
type and rate (713 s at 8 jobs). K = 2 equals houki's iHH12 (each side and
the sum) to the six printed decimals on the same loci, on three constant-size
replicates.
The 2,000 bootstrap resamples cover the neutral and the sweep replicates,
the same resamples for both K, and the threshold is recomputed in each; the
neutral mean and SD stay fixed. As in Table 31, iHH1K stops where EHH12
reaches 0.05 for every K, so K = 1 is not an integral cut on its own EHH or
left uncut. The thresholds at 1% FPR are 0.840 (K = 1) and 0.753 (K = 2)
for the share of loci at *z* ≥ 2, and 3.834 and 3.831 for the largest *z*;
the share of the genome-wide reference above them is 0.01 for both K.

*Table 134. K = 1 against K = 2 on the pedigree map: the share of neutral
regions of each rate class above the genome-wide 1% threshold, power by
sweep type at a middle and at a high rate, and the paired difference with its
95% interval. A hard or a soft sweep is as in Table 31.*

| region score | set | K = 1 | K = 2 | K = 1 minus K = 2 | 95% interval |
|---|---|---|---|---|---|
| `frac2` | neutral, lowest rate tenth | 0.118 | 0.148 | −0.030 | [−0.080, +0.016] |
| `frac2` | neutral, middle tenth | 0.000 | 0.002 | −0.002 | [−0.008, +0.000] |
| `frac2` | neutral, highest tenth | 0.000 | 0.000 | +0.000 | [+0.000, +0.000] |
| `frac2` | ongoing to 0.7 (s 0.01), middle rate | 0.135 | 0.210 | −0.075 | [−0.140, +0.005] |
| `frac2` | complete (s 0.05), middle rate | 0.860 | 0.920 | −0.060 | [−0.115, +0.000] |
| `frac2` | old, 2,000 generations (s 0.01), middle rate | 0.000 | 0.000 | +0.000 | [+0.000, +0.000] |
| `frac2` | soft from 1%, to 0.9, middle rate | 0.660 | 0.810 | −0.150 | [−0.265, −0.015] |
| `frac2` | soft from 1%, complete, middle rate | 0.415 | 0.560 | −0.145 | [−0.255, −0.010] |
| `frac2` | soft from 5%, to 0.9, middle rate | 0.010 | 0.030 | −0.020 | [−0.050, +0.010] |
| `frac2` | soft from 5%, complete, middle rate | 0.010 | 0.025 | −0.015 | [−0.045, +0.000] |
| `frac2` | ongoing to 0.7 (s 0.01), high rate | 0.000 | 0.000 | +0.000 | [−0.000, +0.000] |
| `frac2` | complete (s 0.05), high rate | 0.165 | 0.215 | −0.050 | [−0.105, +0.015] |
| `frac2` | old, 2,000 generations (s 0.01), high rate | 0.000 | 0.000 | +0.000 | [+0.000, +0.000] |
| `frac2` | soft from 1%, to 0.9, high rate | 0.020 | 0.035 | −0.015 | [−0.055, +0.000] |
| `frac2` | soft from 1%, complete, high rate | 0.000 | 0.015 | −0.015 | [−0.035, +0.000] |
| `frac2` | soft from 5%, to 0.9, high rate | 0.000 | 0.000 | +0.000 | [+0.000, +0.000] |
| `frac2` | soft from 5%, complete, high rate | 0.000 | 0.000 | +0.000 | [+0.000, +0.000] |
| `frac2` | mean of the seven, middle rate | 0.299 | 0.365 | −0.066 | [−0.106, −0.004] |
| `frac2` | mean of the seven, high rate | 0.026 | 0.038 | −0.011 | [−0.024, −0.001] |
| `frac2` | mean of the fourteen | 0.162 | 0.201 | −0.039 | [−0.064, −0.003] |
| `max` | neutral, lowest rate tenth | 0.130 | 0.134 | −0.004 | [−0.030, +0.026] |
| `max` | neutral, middle tenth | 0.010 | 0.012 | −0.002 | [−0.008, +0.006] |
| `max` | neutral, highest tenth | 0.002 | 0.002 | +0.000 | [−0.004, +0.000] |
| `max` | ongoing to 0.7 (s 0.01), middle rate | 0.825 | 0.790 | +0.035 | [−0.015, +0.080] |
| `max` | complete (s 0.05), middle rate | 0.970 | 0.970 | +0.000 | [+0.000, +0.000] |
| `max` | old, 2,000 generations (s 0.01), middle rate | 0.095 | 0.065 | +0.030 | [+0.000, +0.115] |
| `max` | soft from 1%, to 0.9, middle rate | 0.890 | 0.895 | −0.005 | [−0.085, +0.000] |
| `max` | soft from 1%, complete, middle rate | 0.785 | 0.845 | −0.060 | [−0.110, −0.015] |
| `max` | soft from 5%, to 0.9, middle rate | 0.070 | 0.080 | −0.010 | [−0.035, +0.015] |
| `max` | soft from 5%, complete, middle rate | 0.095 | 0.105 | −0.010 | [−0.060, +0.000] |
| `max` | ongoing to 0.7 (s 0.01), high rate | 0.130 | 0.075 | +0.055 | [+0.015, +0.095] |
| `max` | complete (s 0.05), high rate | 0.940 | 0.925 | +0.015 | [−0.015, +0.060] |
| `max` | old, 2,000 generations (s 0.01), high rate | 0.020 | 0.015 | +0.005 | [−0.005, +0.020] |
| `max` | soft from 1%, to 0.9, high rate | 0.190 | 0.270 | −0.080 | [−0.125, −0.015] |
| `max` | soft from 1%, complete, high rate | 0.165 | 0.200 | −0.035 | [−0.070, −0.005] |
| `max` | soft from 5%, to 0.9, high rate | 0.010 | 0.010 | +0.000 | [−0.010, +0.000] |
| `max` | soft from 5%, complete, high rate | 0.015 | 0.015 | +0.000 | [−0.015, +0.015] |
| `max` | mean of the seven, middle rate | 0.533 | 0.536 | −0.003 | [−0.023, +0.015] |
| `max` | mean of the seven, high rate | 0.210 | 0.216 | −0.006 | [−0.020, +0.011] |
| `max` | mean of the fourteen | 0.371 | 0.376 | −0.004 | [−0.019, +0.008] |

- Under `frac2`, K = 1 is below K = 2 on a middle-rate map (0.299 against
  0.365, −0.066 [−0.106, −0.004] in the mean of the seven sweep types), on a
  high-rate map (0.026 against 0.038, −0.011 [−0.024, −0.001]) and in the
  mean of the fourteen (−0.039 [−0.064, −0.003]). The loss at a middle rate
  is on soft sweeps from 1% (−0.150 [−0.265, −0.015] and −0.145 [−0.255,
  −0.010]), and by sweep type no other interval excludes zero.
- Under `max`, K = 1 and K = 2 are equal within the interval: 0.533 against
  0.536 at a middle rate (−0.003 [−0.023, +0.015]), 0.210 against 0.216 at a
  high rate (−0.006 [−0.020, +0.011]) and 0.371 against 0.376 in the mean of
  the fourteen (−0.004 [−0.019, +0.008]). Single sweep types differ: K = 1 is
  +0.055 [+0.015, +0.095] on an ongoing sweep at a high rate, −0.060
  [−0.110, −0.015] on a complete soft sweep from 1% at a middle rate and
  −0.080 [−0.125, −0.015] and −0.035 [−0.070, −0.005] on the two soft
  sweeps from 1% at a high rate.
- The false-positive rate in the lowest tenth of the local rate is 0.118
  (K = 1) and 0.148 (K = 2) under `frac2`, a difference of −0.030 [−0.080,
  +0.016], and 0.130 and 0.134 under `max` (−0.004 [−0.030, +0.026]). K = 1
  is no more robust to the rate than K = 2.
- `max` gives more power than `frac2` on the map for both K (0.533 and 0.536
  against 0.299 and 0.365 at a middle rate). The `frac2` thresholds are high
  (0.840 and 0.753 of all loci at *z* ≥ 2), the likely reason; this does not
  change the comparison of K.
- Not run: 1,000 haplotypes, which Table 32 covers with `frac2`, and a
  uniform-rate run on the new seeds.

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
its own neutral reference. In Sections 3.20, 3.23, 3.24 and 3.27 the
msprime panels had 2,000 neutral replicates and the SLiM `dom` model 1,000,
in Section 3.22 the SLiM models had 1,000, and in Section 3.21 the panels
had 500. Before the runs, the panels were split into design panels and
held-out panels, and four criteria were fixed.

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
Table 36, on the chicken genome's unfiltered genotypes (Section 2.4), with
the work on YRI chromosome 22 in brackets.*

| statistic | setting | EHH work | constant, human | constant, chicken | bottleneck, human | bottleneck, chicken | real |
|---|---|---|---|---|---|---|---|
| iHS | default | 1.00 | 0.57/0.68 | 0.57/0.69 | 0.57/0.68 | 0.56/0.70 | |
|  | `--alt` | 1.15 | 0.43/0.68 | 0.44/0.68 | 0.44/0.68 | 0.41/0.69 | 48/100, 9/10 (1.32) |
|  | `--keep-low-freq` | 3.59 | 0.52/0.68 | 0.54/0.70 | 0.54/0.65 | 0.53/0.70 | 82/100, 7/10 (7.05) |
| nSL | default | 1.00 | 0.64/0.69 | 0.69/0.69 | 0.64/0.66 | 0.69/0.68 | |
|  | `--alt` | 1.00 | 0.65/0.69 | 0.70/0.69 | 0.65/0.67 | 0.69/0.69 | 85/100, 7/10 (1.00) |
|  | `--keep-low-freq` | 3.54 | 0.60/0.68 | 0.65/0.67 | 0.63/0.65 | 0.62/0.68 | 88/100, 3/10 (4.65) |
| iHH12 | default | 1.00 | 0.82/0.86 | 0.79/0.85 | 0.82/0.85 | 0.82/0.84 | |
|  | `--alt` | 1.08 | 0.80/0.86 | 0.78/0.85 | 0.81/0.85 | 0.78/0.84 | 30/33, 5/5 (1.05) |
|  | `--keep-low-freq` | 3.31 | 0.85/0.88 | 0.85/0.90 | 0.84/0.88 | 0.87/0.89 | 26/33, 1/5 (12.2) |
| H12 | default | – | 0.44/0.52 | 0.54/0.56 | 0.42/0.48 | 0.52/0.56 | |
|  | `--keep-low-freq` | – | 0.39/0.60 | 0.47/0.64 | 0.38/0.60 | 0.43/0.64 | – |
| unphased iHS | default | 1.00 | 0.40/0.66 | 0.36/0.66 | 0.40/0.60 | 0.36/0.66 | |
|  | `--alt` | 1.74 | 0.24/0.59 | 0.20/0.62 | 0.21/0.55 | 0.19/0.60 | 20/100, 0/10 (1.83) |
|  | `--keep-low-freq` | 2.26 | 0.39/0.61 | 0.40/0.61 | 0.37/0.56 | 0.38/0.61 | 87/100, 8/10 (3.36) |
| unphased nSL | default | 1.00 | 0.40/0.66 | 0.37/0.66 | 0.39/0.61 | 0.39/0.65 | |
|  | `--alt` | 1.00 | 0.46/0.67 | 0.50/0.68 | 0.42/0.64 | 0.47/0.67 | 46/100, 0/10 (1.00) |
|  | `--keep-low-freq` | 3.34 | 0.39/0.62 | 0.41/0.61 | 0.38/0.57 | 0.39/0.63 | 83/100, 3/10 (2.13) |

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
  (Spearman, 0.59 on the chicken genome). iHH12 with `--keep-low-freq`
  keeps one of 5, for 12.2 times the work. On the chicken genome,
  `--keep-low-freq` keeps 79–88% of the top windows and adds 15–28% to
  the work of every statistic.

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

### 3.34 Simulated neutral nulls

A simulated null calibrates scores that houki has normalised over a
genome. The real data and the neutral simulations are each normalised over
their own loci, as `houki norm` does by default, and the simulations give
the cutoffs: the \|*z*\| a neutral locus exceeds with probability 1%, or
the share of extreme loci that a neutral 100 kb window exceeds with
probability 1%. This experiment asked whether such cutoffs depend on the
demography, how much simulation they need, and whether a simulated null
matches a real panel. It used houki 1.1.0, msprime 1.4.4, stdpopsim 0.3.0
and SLiM 5.2.

Two sets of data were used.

- **Chicken nulls.** Neutral replicates under the history of domestic
  chicken in the demographic model of Wang et al. (2021): the domestic
  lineage without gene flow (msprime, and SLiM rescaled by 10), the same
  with the model's gene flow from red junglefowl (msprime, and SLiM), and
  a constant size of 400,000 (diversity 0.0031 against the model's
  0.0034). A commercial line followed the same history, then a breed of
  300 individuals for 200 generations, then a closed line of 50 or 1,000
  individuals for 50 generations (SLiM unscaled; msprime for the older
  history). The mutation rate was 1.91 × 10⁻⁹. Recombination rates were
  2.1, 3.4 and 10 × 10⁻⁸ per bp. Panels had 100 or 200 haplotypes (the
  line 100), regions were 0.1–1.1 Mb (the line 3.0–9.5 Mb), and each set
  had 200 replicates (the line 40).
- **Human panels and their simulated twin.** The 120 unrelated YRI and
  the 122 unrelated CEU individuals of the 1000 Genomes high-coverage
  panel (Byrska-Bishop et al. 2022; Table 5), chromosomes 1–22, over the
  mapped 10 kb steps of the deCODE map (Kong et al. 2010; 2.5 Gb). The
  twin was simulated with msprime under stdpopsim's `OutOfAfrica_3G09`
  model (Gutenkunst et al. 2009; Adrion et al. 2020a), mutation rate 2.35 ×
  10⁻⁸, on the deCODE map. A simulated genome is one replicate of every
  chromosome, and three genomes were simulated. The real panel has no
  ancestral allele, so the simulated alleles were coded the same way:
  allele 1 is the allele absent from a reference haplotype, taken from
  one extra CEU individual. Three variants used the same genealogies or
  model: phase switch errors at 0.2% and 1% of heterozygous sites, and
  the real marker density (mutation rate doubled, then common sites
  thinned per 10 kb to the real panel's loci there). On chromosome 22, 30
  replicates also compared the map's mean rate and a constant size with
  YRI's mean coalescence time.

Each set was normalised over all its loci with 100 frequency bins
(iHH12: one bin). A window holds the loci of 100 kb, and windows with
fewer than 10 loci were left out (`houki norm`'s `--min-snps`). A
window's score is the share of its loci at \|*z*\| > 2 (iHH12: *z* > 2),
`houki norm`'s default cutoff, or its largest score.

*Table 60. Cutoffs of neutral loci and windows, by demography: quantiles
of normalised scores, medians over the sets. Windows at 2.1 × 10⁻⁸ per bp
and the region lengths common to the village sets (0.59 and 1.08 Mb).
Normal: \|z\| 2.58 at 1%, 3.29 at 0.1%; z 2.33 at 1%.*

| chicken demography | iHS 1% | iHS 0.1% | iHH12 1% | uiHS 0.1% | window iHS | window iHH12 |
|---|---|---|---|---|---|---|
| village, msprime | 2.59 | 3.32 | 2.91 | 5.43 | 0.11 | 0.19 |
| village, SLiM | 2.58 | 3.32 | 2.91 | 5.41 | 0.11 | 0.19 |
| gene flow, msprime | 2.58 | 3.31 | 2.91 | 5.50 | 0.11 | 0.17 |
| gene flow, SLiM | 2.59 | 3.32 | 2.92 | 5.44 | 0.12 | 0.19 |
| constant 400,000 | 2.63 | 3.53 | 2.90 | 5.29 | 0.08 | 0.10 |
| line of 1,000 | 2.56 | 3.39 | 3.31 | 4.18 | 0.51 | 1.00 |
| line of 50 | 2.48 | 3.26 | 2.99 | 3.71 | 0.49 | 1.00 |

*Table 61. Replicates a 1% cutoff needs: subsets of the 200 village
replicates (msprime, 0.59 Mb each) normalised on their own, their 1%
cutoff applied to all 200; the realised rate, 5–95% over 100 subsets.*

| replicates | Mb | iHS locus | iHH12 locus | iHS window | iHH12 window |
|---|---|---|---|---|---|
| 10 | 5.9 | 0.92–1.10% | 0.79–1.19% | 0.4–4.6% | 0.4–5.4% |
| 20 | 11.7 | 0.94–1.07% | 0.90–1.13% | 0.5–3.3% | 0.4–3.0% |
| 50 | 29.3 | 0.96–1.04% | 0.92–1.09% | 0.5–2.3% | 0.4–2.3% |
| 100 | 58.6 | 0.98–1.02% | 0.96–1.05% | 0.6–1.7% | 0.7–1.6% |

*Table 62. Real windows beyond the cutoffs of the simulated null on the
map, chromosomes 1–21 (about 24,100 real and 71,000 simulated windows).
Share: the window score at the null's 1% and 0.1% cutoffs; largest: the
largest score at its 1% cutoff.*

| panel | statistic | share, 1% | share, 0.1% | largest, 1% |
|---|---|---|---|---|
| YRI | iHS | 2.0% | 0.79% | 1.4% |
| YRI | nSL | 2.6% | 0.56% | 2.7% |
| CEU | iHS | 0.8% | 0.18% | 1.0% |
| CEU | nSL | 1.1% | 0.18% | 1.6% |
| YRI | iHH12 | – | – | 3.3% |
| CEU | iHH12 | – | – | 2.0% |

*Table 63. Real windows beyond the null's 1% cutoff of the largest
score, by variant of the null, chromosomes 1–21.*

| panel | statistic | map | switches 0.2% | switches 1% | real density |
|---|---|---|---|---|---|
| YRI | iHS | 1.4% | 2.6% | 5.5% | 1.4% |
| YRI | nSL | 2.7% | 3.4% | 6.4% | 2.1% |
| YRI | iHH12 | 3.3% | 2.9% | 1.6% | 1.0% |
| CEU | iHS | 1.0% | 2.0% | 5.0% | 1.0% |
| CEU | nSL | 1.6% | 2.3% | 4.8% | 1.3% |
| CEU | iHH12 | 2.0% | 1.3% | 0.7% | 0.5% |

*Table 64. YRI chromosome 22 (240 real windows) against 30 simulated
replicates (7,100 windows) of each null: 99% quantiles of the window
scores.*

| null | iHS share | iHS largest | nSL share | nSL largest |
|---|---|---|---|---|
| real panel | 0.34 | 4.99 | 0.30 | 5.65 |
| model on the map | 0.31 | 4.31 | 0.29 | 4.54 |
| model, mean rate | 0.24 | 3.87 | 0.25 | 4.01 |
| constant size, map | 0.33 | 4.47 | 0.31 | 4.32 |

- **Per locus, the cutoffs of phased iHS barely depend on the
  demography.** Normalised over its own loci, every chicken null has a
  1% cutoff of 2.48–2.63 and a 0.1% cutoff of 3.26–3.53, close to the
  normal 2.58 and 3.29 (Table 60), the constant size included. nSL
  behaves the same. On the human panels the simulated 1% cutoffs
  (2.53–2.70) match the real quantiles (2.53–2.67). At 0.1% the real
  quantiles are higher (YRI iHS 4.03 against 3.59, CEU iHS 4.06 against
  3.51).
- **iHH12 and the unphased statistics have heavier tails.** iHH12's 1%
  cutoff is 2.90–2.92 in the village sets and at constant size, against
  the normal 2.33, and
  3.31 in the line of 1,000. Unphased iHS reaches 5.3–5.5 at 0.1% in the
  village sets and 3.7–4.2 in the lines (Table 60), so its tail depends
  on the demography.
- **Per window, the cutoffs depend strongly on the demography.** The 1%
  cutoff of the share of extreme iHS loci is 0.11 for the village
  history, 0.08 at constant size and about 0.5 in a line. For iHH12 it is
  0.19, 0.10 and 1.00: in a line, whole windows are extreme (Table 60).
  msprime and SLiM give the same cutoffs, and the model's gene flow
  changes them little.
- **A per-locus cutoff needs little simulation, a window cutoff much
  more.** About 10 Mb of neutral sequence gives a 1% locus cutoff with a
  realised rate of 0.9–1.1%. A 1% window cutoff needs about 60 Mb (600
  windows) for 0.6–1.7% (Table 61). One replicate of human chromosome 22
  (24 Mb, both populations) took 9 s to simulate. The six simulated
  genomes (three on the map, three at the real density), with the scans
  of all four variants, took 47 minutes on 10 jobs while other runs used
  the machine.
- **On CEU, the simulated null matches the real windows.** 0.8–1.1% of
  the real windows lie beyond the null's 1% cutoff, and 0.18% beyond its
  0.1% cutoff (Table 62).
- **On YRI, twice as many real windows as expected lie beyond the 1%
  cutoff.** At the 0.1% cutoff it is six to eight times as many. The
  simulated quantiles match the real ones up to the 95% quantile of the
  window share (iHS 0.19 against 0.18), so the excess is in the extreme
  tail. It may come from selection or from features of the panel that
  the model lacks. This test cannot tell them apart.
- **The recombination map matters more than the demography.** With the
  map's mean rate, the window tails are too light (Table 64; on
  chromosome 22, 5.9% of the real windows beyond the 1% cutoff of the
  largest iHS score, against 2.9% with the map). A constant size on the
  map gives about the same cutoffs as the model.
- **Phase switch errors do not bring the null closer to these panels.**
  At 1% of heterozygous sites, they lower the null's largest iHS and nSL
  scores, and 4.8–6.4% of the real windows then exceed its cutoff (Table
  63). The panels behave like data with few switch errors.
- **For iHH12, the null needs the panel's marker density.** Real windows
  with few loci hold most extreme iHH12 scores: the rank correlation
  between a window's loci and its share is −0.44 (YRI) and −0.34 (CEU)
  on chromosomes 1–21, against −0.08 and −0.12 in the null with uniform
  density. Thinned to the real density, the null reaches −0.40 and
  −0.33, and 1.0% and 0.5% of the real windows exceed its cutoff (Table
  63), against 3.3% and 2.0% without. iHS and nSL do not depend on the
  density (rank correlations −0.02 to +0.14). Section 3.13 describes the
  same effect of density on iHH12.
- **The share of extreme iHH12 loci cannot rank windows.** Its 1% cutoff
  is 1.00 in most nulls, since iHH12 scores are extreme over whole
  windows or not at all. The largest score does rank them.
- **One chromosome is too little.** On chromosome 22 alone (240 windows),
  the CEU null looked conservative (99% quantile of the iHS share 0.46
  against 0.23); over chromosomes 1–21 it matches (0.52 against 0.49).

### 3.35 Sweeps under a chicken demography

Earlier sections simulated constant sizes and a few bottlenecks at a
human-like recombination rate. This experiment asked how the statistics
behave under the history of domestic chicken: a large village population,
chromosomes whose recombination rates differ several-fold, and closed
commercial lines. It measured power by sweep type, age and strength, what
a wrong neutral model costs, and how panel size and the reference
population matter. It used houki 1.1.0, msprime 1.4.4 and SLiM 5.2.

**Histories.**

- **Village chicken.** The domestic lineage of the demographic model of
  Wang et al. (2021), written as a demes graph: red junglefowl and
  domestic chicken split 12,377 generations ago, with gene flow between
  them, and the domestic population has had 152,156 individuals for the
  last 6,990 generations. One generation is one year, and the mutation
  rate is 1.91 × 10⁻⁹ per bp. Sweeps in one population use the domestic
  lineage without gene flow. A sweep and its null have the same history.
- **Commercial line.** A breed of 300 individuals founded from the
  village population and closed for 200 generations, then a line of 50,
  200 or 1,000 individuals founded from the breed 50 or 100 generations
  ago. SLiM simulates the breed and the line without rescaling, and
  msprime (SMC′) completes the older history. Selection starts at the
  line's founding, with s 0.02, 0.05 or 0.2: on an allele carried by 5%
  of the breed's founders that drifted until then (standing), on 5% of
  the line's founders (placed, lines of 200 only), or on one copy among
  the line's founders (hard). A run that loses the allele starts again
  from its origin. The null is the same history without selection.

**Recombination classes.** Three rates from the chicken linkage map of
Elferink et al. (2010), as sums of centimorgans over megabases: 2.1 ×
10⁻⁸ per bp (chromosomes 1–5, 64% of the genome), 3.4 × 10⁻⁸
(chromosomes 6–20, 30%) and 9.9 × 10⁻⁸ (chromosomes 21–33, 6%). They are
r/μ 11, 18 and 52 at the mutation rate above.

**Sweeps in the village population.**

- **msprime.** Sweeps that end within the domestic population's last
  epoch, at 2Ns 3,000 and 6,000 (s 0.0099 and 0.0197, the homozygote's
  advantage; the heterozygote's is half): complete, partial (to 50% and
  80%), from standing variation (1% and 5%), and complete 3,000
  generations before sampling (2Ns 6,000 only).
- **SLiM, from the present backwards.** The allele arises a set number of
  generations ago (1,500 to 12,000) and the run ends at the present,
  whatever its frequency: weak selection (2Ns 500–2,000) and sweeps of
  the domestication era. Sizes and times are divided by 10, rates
  multiplied by 10. Results are read by the allele's final frequency.
- **Two populations.** The same, with both populations and the graph's
  gene flow, the allele favoured in the domestic population only, or in
  both.

**Wrong nulls.** For the village population, a constant size of 400,000
and the village history with the gene flow from red junglefowl. For a
line, two:

- **Village null.** The village history as it is, both populations and
  the gene flow, without the breed and the line, simulated by msprime
  over the line's region. Its panel comes from the village population,
  so the statistics between populations compare that population with
  itself.
- **Constant size matched to the line's diversity.** One population whose
  size gives the line's expected nucleotide diversity, π = 0.00344 × (1 −
  1/600)²⁰⁰ × (1 − 1/2N)ᵗ for a line of N individuals founded t
  generations ago: 118,000–315,000 individuals. The diversity of the
  line's simulated nulls is 0.94–1.04 times this value. One-population
  statistics only.

Each wrong null set the bins and the 1% threshold, and the false
positive rate (FPR) is the share of the true null's regions above that
threshold.

**Regions and scores.** A region is 10 sweep reaches long, the reach
being s / (r ln 2Ns) bp, with the site in the middle. A line's reach is
1 / (r t) for a line founded t generations ago, and its region keeps
1.25 Mb between the scored zone and each end. A region's score is its
largest normalised score (\|*z*\|; iHH12 *z*; H12 its value) within a
quarter of a reach of the site. Each set of neutral replicates
normalised itself, as Section 2.5 describes, and its region scores set
the 1% threshold. A sweep set was normalised with its null's bins.
Village panels had 100 or 200 haplotypes. A line's panel had 100, 200 or
400 of its haplotypes (at most twice its size), and 100 haplotypes each
of the village population and of red junglefowl were the references of
the statistics between populations. Each set had 200 replicates, and
houki ran with its defaults. Table 75 lists the checks of the
simulation.

*Table 65. Power at 1% FPR, msprime sweeps in the village population,
200 haplotypes. Three values: r/μ 11 / 18 / 52; one where they agree.*

| 2Ns | sweep | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|---|
| 3,000 | complete | 1/1/.98 | 1 | 1 | 1/.42/.01 |
| 3,000 | to 80% | 1 | 1 | 1 | 1/1/.14 |
| 3,000 | to 50% | 1 | 1 | 1/1/.99 | 1/1/.24 |
| 3,000 | from 1% | .08/.12/.17 | .03/.07/.25 | .53/.64/.12 | .81/.17/.03 |
| 3,000 | from 5% | ~.03 | ~.02 | ~.03 | .28/.04/.01 |
| 6,000 | complete | 1 | 1 | 1 | 1/1/.01 |
| 6,000 | 3,000 gen. old | 1/1/.99 | 1 | 1 | .86/.12/.01 |
| 6,000 | from 1% | .28/.21/.28 | .07/.03/.38 | .48/.21/.10 | 1/.88/.01 |
| 6,000 | from 5% | ~.02 | ~.03 | ~.03 | .37/.25/.03 |

(2Ns 6,000 to 80% and 50%: as 3,000, H12 1/1/.98–.99. Unphased iHS and
nSL: at most 0.20 in every row at 200 haplotypes; Table 69.)

*Table 66. The cost of a wrong null: FPR at nominal 1% when another
neutral history sets the bins and the threshold, the village history
being the truth. Mean over the msprime cells (range).*

| null used | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|
| constant 400,000 | 39% (9–66%) | 57% (39–86%) | 19% (0–48%) | 63% (10–100%) |
| with gene flow | 1.4% (0–3%) | 1.0% (0–3%) | 3.6% (1–7%) | 0.9% (0–3%) |

*Table 67. Power at 1% FPR, SLiM sweeps that arose a given number of
generations ago, 200 haplotypes. Final frequency: median (10–90%) over
the three rates.*

| 2Ns | arose | final freq. | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|---|---|
| 500 | 6,990 | 0.30 (0.07–0.58) | .60/.49/.41 | .60/.55/.57 | .52/.51/.27 | .10/.02/0 |
| 500 | 9,000 | 0.84 (0.47–0.95) | .97/.89/.70 | .97/.92/.85 | .96/.93/.86 | .03/.01/0 |
| 500 | 12,000 | 0.98 (0.90–1) | .89/.72/.41 | .91/.84/.58 | .99/.99/.95 | 0/.01/0 |
| 1,000 | 3,000 | 0.09 (0.02–0.23) | .27/.27/.24 | .17/.26/.29 | .17/.11/.08 | .23/.06/.01 |
| 1,000 | 5,000 | 0.71 (0.29–0.88) | .92/.97/.89 | .91/.96/.95 | .92/.94/.82 | .69/.08/.01 |
| 1,000 | 6,990 | 0.98 (0.90–1) | 1/.97/.73 | .99/.98/.87 | 1/1/.99 | .12/.01/0 |
| 1,000 | 9,000 | ≥ 0.99, 71% fixed | .97/.95/.55 | .97/.96/.79 | 1 | 0 |
| 1,000 | 12,000 | fixed | .86/.86/.36 | .86/.89/.56 | .99/1/1 | .01/0/.01 |
| 2,000 | 3,000 | 0.84 (0.45–0.95) | 1/.97/1 | 1/.97/1 | .98/.94/.96 | .99/.80/0 |
| 2,000 | 5,000 | ≥ 0.99, 49% fixed | .99/1/.94 | 1/1/.97 | 1 | .46/.03/.01 |
| 2,000 | 6,990 | fixed | 1/.99/.93 | 1/.99/.96 | 1 | .04/0/.01 |
| 2,000 | 9,000 | fixed | .99/.99/.85 | 1/.99/.92 | 1 | 0/.01/0 |
| 2,000 | 12,000 | fixed | .96/.91/.74 | .98/.95/.83 | 1 | 0 |
| 3,000 | 9,000 | fixed | 1/1/.94 | 1/1/.98 | 1 | .01/0/.01 |
| 3,000 | 12,000 | fixed | .97/1/.79 | .99/1/.93 | 1 | 0/.01/.01 |
| 6,000 | 9,000 | fixed | .99/.99/.95 | 1/1/.98 | 1 | .08/0/0 |
| 6,000 | 12,000 | fixed | 1/.99/.90 | 1/1/.97 | 1 | 0/.01/0 |

(Fixed: in at least 99% of the replicates; 2Ns 500 arisen 12,000
generations ago fixed in 5%. The final frequency does not depend on the
rate: Kruskal–Wallis p 0.11–0.80.)

*Table 68. Power by final frequency, the SLiM sweeps with mixed
outcomes, 200 haplotypes, r/μ 11 / 18 / 52.*

| 2Ns | arose | final freq. | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|---|---|
| 500 | 6,990 | 0–0.2 | .15/.04/.07 | .14/.09/.10 | .08/.04/.01 | ~0 |
| 500 | 6,990 | 0.2–0.5 | .77/.62/.51 | .79/.71/.78 | .63/.67/.22 | .17/.01/0 |
| 500 | 6,990 | 0.5–0.8 | 1/.97/.88 | 1/.97/1 | 1/.97/.94 | .11/0/0 |
| 1,000 | 3,000 | 0–0.2 | .17/.19/.11 | .06/.17/.16 | .05/.03/.01 | .15/.03/0 |
| 1,000 | 3,000 | 0.2–0.5 | .89/.88/.75 | .82/.92/.83 | .86/.67/.33 | .75/.25/.03 |
| 1,000 | 5,000 | 0.2–0.5 | .97/.97/.81 | .94/.94/.97 | .94/.85/.42 | .77/.12/0 |
| 1,000 | 5,000 | 0.5–0.8 | 1 | 1 | 1 | .87/.09/.01 |
| 1,000 | 9,000 | fixed | .95/.97/.57 | .96/.98/.82 | 1 | 0 |

*Table 69. Unphased iHS and nSL: the 99.99% quantile of neutral \|z\|
by the minor allele's count, against phased iHS (the village null of the
2Ns 1,000 SLiM regions, r/μ 11, each normalised over its own loci).*

| statistic | haplotypes | 10–14 | 15–19 | 20–29 | 30–49 | 50+ |
|---|---|---|---|---|---|---|
| iHS | 100 | 3.8 | 3.8 | 4.0 | 4.1 | 3.9 |
| unphased iHS | 100 | 7.4 | 4.7 | 3.9 | 3.2 | 2.4 |
| unphased nSL | 100 | 6.0 | 3.9 | 3.2 | 3.0 | 2.4 |
| iHS | 200 | 4.4 | 4.0 | 4.0 | 3.7 | 3.9 |
| unphased iHS | 200 | 11.2 | 6.7 | 4.6 | 4.0 | 3.6 |
| unphased nSL | 200 | 7.5 | 6.0 | 3.9 | 3.4 | 3.7 |

(100 haplotypes, 5–9 copies: iHS 3.6, unphased iHS 9.7, unphased nSL
6.5. Phased nSL behaves as phased iHS, 3.6–4.4. Below 10 copies at 200
haplotypes is under the default MAF of 0.05.)

*Table 70. Power at 1% FPR of the statistics between populations, the
domestic population against red junglefowl, the allele favoured in the
domestic population only; 200 haplotypes from each.*

| 2Ns | arose | final freq. | XP-EHH | XP-nSL | Rsb | unphased Rsb |
|---|---|---|---|---|---|---|
| 1,000 | 3,000 | 0.08 | .04/.03/.02 | .05/.03/.02 | .09/.10/.05 | .04/.03/.02 |
| 1,000 | 6,990 | 0.97 | .99/1/.99 | .99/1/.99 | .99/1/.99 | .99/1/.99 |
| 1,000 | 12,000 | 1 | 1 | 1 | 1 | 1 |
| 3,000 | 1,500 | 0.24 | .35/.31/.18 | .33/.27/.19 | .50/.51/.47 | .24/.21/.17 |
| 3,000 | 3,000–12,000 | ≥ 0.99 | 1 | 1 | 1 | 1 |
| 6,000 | 1,500–12,000 | ≥ 0.99 | 1 | 1 | 1 | 1 |

(Unphased XP-EHH and XP-nSL: 0.98–1 where the phased statistics have 1,
0.06–0.14 on the partial sweep of 2Ns 3,000.)

*Table 71. The allele in a commercial line at s 0.2, 100 haplotypes:
frequency at the line's founding and at the present, median (10–90%)
pooled over the rates, and the share of replicates that fixed it.*

| line size | age | sweep | at founding | final freq. | fixed |
|---|---|---|---|---|---|
| 50 | 50 | standing | 0.18 (0.05–0.44) | 0.97 (0.60–1) | 42% |
| 50 | 50 | hard | 0.01 | 0.80 (0.37–1) | 12% |
| 50 | 100 | standing | 0.19 (0.06–0.44) | 1 | 97% |
| 50 | 100 | hard | 0.01 | 1.00 (0.96–1) | 86% |
| 200 | 50 | standing | 0.15 (0.03–0.41) | 0.92 (0.65–1) | 10% |
| 200 | 50 | hard | 0.0025 | 0.48 (0.14–0.77) | 0 |
| 200 | 50 | placed | 0.05 | 0.81 (0.54–0.94) | 0 |
| 200 | 100 | standing | 0.15 (0.03–0.41) | 1.00 (0.99–1) | 87% |
| 200 | 100 | hard | 0.0025 | 1.00 (0.93–1) | 47% |
| 200 | 100 | placed | 0.05 | 1.00 (0.98–1) | 76% |
| 1,000 | 50 | standing | 0.14 (0.03–0.41) | 0.93 (0.71–0.99) | 0 |
| 1,000 | 50 | hard | 0.0005 | 0.18 (0.04–0.40) | 0 |
| 1,000 | 100 | standing | 0.13 (0.03–0.46) | 1.00 (0.99–1) | 68% |
| 1,000 | 100 | hard | 0.0005 | 0.94 (0.73–0.99) | 0 |

(At s 0.02 and 0.05 the median final frequency is 0.01–0.86, and at most
37% of the replicates fixed the allele.)

*Table 72. Power at 1% FPR in a commercial line, s 0.2, one-population
statistics, 100 haplotypes; r/μ 11 / 18 / 52.*

| line size | age | sweep | iHS | nSL | iHH12 | H12 |
|---|---|---|---|---|---|---|
| 200 | 50 | standing | .17/.13/.17 | .17/.18/.18 | .47/.37/.43 | .10/.27/.19 |
| 200 | 50 | hard | .24/.16/.28 | .11/.13/.12 | .36/.32/.40 | .03/.12/.13 |
| 200 | 50 | placed | .14/.09/.17 | .08/.08/.11 | .39/.33/.48 | .08/.15/.19 |
| 200 | 100 | standing | .01 | .01/.02/.01 | .04/.10/.13 | 0/.11/.05 |
| 200 | 100 | hard | .05/.06/.03 | .04/.03/.02 | .11/.24/.32 | 0/.12/.12 |
| 200 | 100 | placed | .04/.01/.01 | .01/0/.02 | .11/.23/.19 | 0/.17/.09 |
| 1,000 | 50 | standing | .45/.49/.53 | .52/.46/.55 | .68/.73/.63 | .20/.09/.12 |
| 1,000 | 50 | hard | .04/.11/.17 | .03/.03/.07 | .08/.15/.09 | .02/.01/.02 |
| 1,000 | 100 | standing | .05/.09/.05 | .04/.19/.09 | .42/.60/.75 | .45/.47/.13 |
| 1,000 | 100 | hard | .52/.50/.50 | .34/.58/.54 | .70/.87/.92 | .48/.61/.53 |

*Table 73. Power at 1% FPR in a commercial line, s 0.2, the line
against the village population, 100 haplotypes each; r/μ 11 / 18 / 52.*

| line size | age | sweep | XP-EHH | XP-nSL | Rsb | unphased XP-EHH |
|---|---|---|---|---|---|---|
| 200 | 50 | standing | .44/.52/.44 | .27/.29/.39 | .35/.52/.32 | .50/.67/.51 |
| 200 | 50 | hard | .26/.35/.27 | .06/.04/.06 | .27/.44/.35 | .24/.29/.20 |
| 200 | 50 | placed | .29/.29/.34 | .10/.07/.10 | .33/.54/.35 | .23/.29/.26 |
| 200 | 100 | standing | .52/.59/.54 | .49/.58/.42 | .38/.48/.18 | .54/.72/.57 |
| 200 | 100 | hard | .77/.89/.84 | .46/.62/.40 | .69/.83/.53 | .84/.95/.85 |
| 200 | 100 | placed | .31/.46/.40 | .15/.27/.16 | .28/.49/.20 | .26/.47/.35 |
| 1,000 | 50 | standing | .74/.59/.51 | .64/.49/.55 | .67/.61/.62 | .62/.53/.48 |
| 1,000 | 50 | hard | .10/.05/.05 | .05/.02/.03 | .13/.12/.11 | .03/.02/.03 |
| 1,000 | 100 | standing | .79/.83/.87 | .93/.87/.88 | .79/.77/.67 | .95/.87/.91 |
| 1,000 | 100 | hard | .90/.93/.93 | .82/.81/.89 | .96/.94/.92 | .92/.87/.92 |

(Unphased XP-nSL and unphased Rsb: within 0.1 of their phased forms in
most cells. The largest differences, up to 0.41 in either direction, are
in lines of 200 founded 100 generations ago.)

*Table 74. FPR at nominal 1% of a line's neutral regions when a wrong
null sets the bins and the threshold, 100 haplotypes; r/μ 11 / 18 /
52.*

| line size | age | null used | iHS | nSL | unphased iHS |
|---|---|---|---|---|---|
| 50 | 50 | village | 0 | 0/.02/.13 | 0 |
| 50 | 100 | village | 0 | .01/.02/.02 | 0 |
| 200 | 50 | village | 0/.01/.19 | .03/.08/.63 | .04/.11/.08 |
| 200 | 100 | village | 0/0/.05 | .05/.08/.22 | .03/.02/.02 |
| 1,000 | 50 | village | .01/.02/.31 | .04/.10/.84 | .06/.11/.08 |
| 1,000 | 100 | village | .01/.03/.14 | .05/.12/.37 | .07/.02/.04 |
| 50 | 50 | constant | 0/0/.01 | .05/.14/.17 | 0 |
| 50 | 100 | constant | 0 | .02/.05/.04 | 0 |
| 200 | 50 | constant | .01/.04/.55 | .32/.63/.94 | .07/.13/.21 |
| 200 | 100 | constant | .02/.03/.35 | .22/.41/.66 | .03/.02/.04 |
| 1,000 | 50 | constant | .03/.25/.70 | .70/.68/.99 | .09/.12/.11 |
| 1,000 | 100 | constant | .14/.26/.57 | .49/.57/.93 | .07/.11/.09 |

(Every statistic between populations under the village null: 1. H12:
0.98–1 under both. iHH12: 0.95–1 in lines of 200 and 1,000, 0.76–0.95
and 0.25–0.36 in lines of 50 at ages 50 and 100, the same under both
nulls. Unphased nSL: at most 0.10.)

*Table 75. Checks of the simulation.*

| check | compared | result |
|---|---|---|
| region length | 10, 20, 40 reaches (constant size) | power equal |
| line region | the rule against twice its length | power equal |
| SLiM rescaling | q 1, 5, 10, 25, 50 against msprime | q 10: +3–7% duration, same footprint |
| rescaling, weak sweep | q 1, 5, 10, 200 replicates | power equal; frequency −0.05 at q 10 |
| line recapitation | SMC′ against Hudson, 100 pairs | FPR 1.8% at 1% (2.0% expected) |
| gene flow, shared sweep | two populations against one | one-population power equal |

**The village population.**

- **Hard and partial sweeps are found by iHS, nSL and iHH12 at every
  rate.** Every msprime sweep that ends at 50% or more, or completed up
  to 3,000 generations before sampling, has power 0.98–1 (Table 65).
- **Sweeps from standing variation are mostly missed.** From 1%, power
  is 0.03–0.38 for iHS and nSL and 0.10–0.64 for iHH12. From 5%, it is
  about the FPR for all three. H12 finds some at the lowest rate (0.81
  and 1 from 1%, 0.28 and 0.37 from 5%) (Table 65).
- **H12 loses the high-recombination class.** At r/μ 52 its power is
  0.01–0.03 for complete sweeps that iHS finds (Table 65), and about 0 in
  every SLiM cell (Table 67). Its default window of 400 sites is wider
  than the footprint there. Section 3.24 measured window sizes.
- **A constant-size null puts 9–66% of neutral village regions above its
  1% iHS threshold** (Table 66). Its thresholds are close to the village
  null's (iHS 4.6 against 4.1). The error is in the bins' means and
  standard deviations. Leaving out the gene flow from red junglefowl
  costs little (FPR 0.9–3.6%).
- **Partial sweeps are found from a frequency of about 0.2.** Below 0.2,
  iHS and nSL reach 0.04–0.19 and iHH12 at most 0.08. From 0.2 to 0.5,
  iHS and nSL reach 0.51–0.97, more for older alleles at the same
  frequency. From 0.5, power is about 1 at r/μ 11–18 (Table 68).
- **iHH12 keeps old complete sweeps, while iHS and nSL lose them with age
  and rate.** iHH12 has power 0.95–1 for every sweep that fixed, or
  nearly, up to about 10,000 generations ago, at every rate and at 100
  haplotypes. iHS falls to 0.36 and nSL to 0.56 at r/μ 52 for 2Ns 1,000
  arisen 12,000 generations ago (Table 67).
- **H12 sees only young sweeps.** Its power is high only while the sweep
  is partial or just complete. A sweep complete for more than about
  2,000 generations is invisible to it (Table 67).
- **100 haplotypes against 200.** Power is equal for iHH12 and for young
  sweeps. iHS and nSL lose most on old sweeps at high rates (2Ns 500
  arisen 12,000 generations ago, r/μ 52: iHS 0.24 against 0.41, nSL 0.30
  against 0.58).
- **Unphased iHS and nSL have almost no power in this history.** Their
  neutral scores have a heavy tail at loci whose minor allele has fewer
  than about 20 copies, at 100 and 200 haplotypes alike (Table 69), so a
  region's largest score is 10–12 against 4 for phased iHS. Section 3.42
  found on more nulls that this count does not carry over between panel
  sizes: the tail ends at a number of expected minor homozygotes, and at
  200 haplotypes the median unphased 99.99% quantile is still 1.35 (iHS)
  and 1.24 (nSL) times the phased one at 20–29 copies (Table 106). Power
  stays at or below 0.20 at 200 haplotypes. At 100 it reaches 0.47–0.52 on
  some hard and partial msprime sweeps. houki's unphased scores equal
  selscan 3.1.0's on these data (a village null, 11,335 loci, largest
  difference 5 × 10⁻⁶). Dropping loci below 20 copies (MAF 0.1 at 200
  haplotypes) gives unphased iHS 0.75 and nSL 0.88 on a young sweep (2Ns
  2,000 arisen 3,000 generations ago, r/μ 11; phased iHS 0.99), and costs
  phased iHS power on old sweeps.

**Two populations.**

- **A sweep confined to the domestic population is found by every
  statistic between populations** once it is near fixation there, at
  every rate and both panel sizes, up to 12,000 generations after it
  arose: power 0.95–1, the unphased statistics included (Table 70).
- **If the allele is favoured in red junglefowl too, the statistics
  between populations lose it.** Migrant copies then swept in red
  junglefowl as well. Power fell to 0.12–0.64 once both populations had
  swept, against 0.95–1 when the allele was neutral there. Within the
  domestic population, power did not change (within ±0.06).
- **On partial sweeps, iHS and nSL find more than the statistics between
  populations.** At a final frequency of 0.2–0.5, iHS has power 0.74–1,
  Rsb 0.26–0.84 and XP-EHH 0.10–0.51 (two sweeps, 2Ns 1,000 and 3,000).
  Rsb is the strongest of the three there, as Section 3.30 found. The
  unphased statistics between populations reach at most 0.25.
- **Gene flow from red junglefowl changes no one-population statistic.**
  At the five sweeps that both the one- and two-population simulations
  hold, power differs by at most 0.08 on average over the rates, with no
  consistent sign.
- **Gene flow keeps a favoured allele just short of fixation.** In the
  domestic population its frequency stays at 0.997–0.9999, and only 0–31%
  of replicates fix it, against 90–100% when it is favoured in both
  populations. The statistics do not notice the difference.

**Commercial lines.**

- **In a line, only strong selection is seen.** At s 0.02 and 0.05,
  power stays at or below 0.11 for every statistic, except for standing
  variants at s 0.05 in lines of 200 and 1,000 founded 100 generations
  ago (up to 0.30, nSL in a line of 1,000). At s 0.2 it reaches 0.96
  (Tables 72 and 73).
- **A line of 50 hides even strong sweeps.** At s 0.2 the allele fixed
  in 12–97% of the replicates (Table 71), yet the one-population
  statistics reach at most 0.10 and those between populations at most
  0.23. Drift alone makes the line's neutral haplotypes as long as a
  sweep's.
- **Between populations, power is highest; iHH12 comes next.** In lines
  of 1,000 founded 100 generations ago, XP-EHH, XP-nSL and Rsb reach
  0.67–0.96 on standing and hard sweeps, and unphased XP-EHH is about as
  good (Table 73). In lines of 200 of the same age they reach 0.18–0.89.
  iHH12 reaches 0.42–0.92 on the same sweeps in lines of 1,000, H12 at
  most 0.61 (Table 72).
- **iHS and nSL lose a sweep once it fixes.** Among replicates that fixed
  the allele (s 0.2, lines of 200 and 1,000), iHS has power 0–0.05 and
  nSL 0–0.13, against 0.11–0.98 for the statistics between populations.
  While the allele still segregates they reach up to 0.58: lines founded
  50 generations ago, and hard sweeps in lines of 1,000 founded 100
  generations ago (Tables 71 and 72).
- **A hard sweep from one copy is slow in a large line.** In a line of
  1,000 at s 0.2 the allele reaches a median frequency of 0.18 after 50
  generations and 0.94 after 100 (Table 71). Power follows: at most 0.17
  after 50 generations.
- **Unphased iHS and nSL have no power in a line:** at most 0.10 in every
  cell.
- **The reference population and the panel size change little on
  average.** Against red junglefowl instead of the village population,
  power differs by −0.002 on average, but by up to 0.55 in single cells,
  with either sign. 42 of 756 cell-statistic pairs differ by more than
  0.1, most of them XP-nSL and unphased XP-nSL, whose thresholds are
  close (2.62 against 2.47 in the largest case). 200 or 400 haplotypes
  instead of 100 change power by +0.000 and +0.003 on average (largest
  0.17 and 0.27).
- **The village null is no null for a line.** Under it, every statistic
  between populations has an FPR of 1, H12 0.98–1, and iHH12 0.95–1 in
  lines of 200 and 1,000. iHS and nSL range from 0 to 0.84 at 100
  haplotypes and rise with the rate and the line's size (Table 74), and
  with the panel size (iHS
  0.31, 0.44 and 0.59 at 100, 200 and 400 haplotypes in a line of 1,000
  founded 50 generations ago, r/μ 52). Unphased iHS and nSL stay at or
  below 0.11.
- **A null matched to the line's diversity is worse for iHS and nSL.**
  Their FPR is higher than under the village null in every line of 200
  and 1,000, up to 0.70 for iHS and 0.99 for nSL (Table 74). For iHH12
  and H12 the two wrong nulls give the same FPR: every line region with
  a score in the scored zone exceeds both thresholds, and the FPR is the
  share of regions with such a score. In lines of 50 founded 100
  generations ago, three quarters of the neutral regions have no iHH12
  locus within a quarter of a reach of the site.

**Checks.** Regions of 10 sweep reaches give the power of 20 and 40, and
a line's region the power of one twice as long. SLiM rescaled by 10
lengthens a sweep by 3–7% and leaves its footprint. For a weak sweep (2Ns
1,000 arisen 5,000 generations ago) power is equal at q 1, 5 and 10, and
the final frequency is 0.05 lower at q 10 (Mann–Whitney p 0.03). SMC′ in
place of the full coalescent for a line's older history leaves its null
unchanged at a twentieth of the cost (Table 75).

**Replicates.** The line results rest on 200 null replicates. With the 500
of Section 3.41, the default's power in the 24 cells of the lines at s 0.2
is lower than here in 20, by 0.056 on average and at most 0.19 (Table 104).

### 3.36 Sweeps in a small closed flock, and its genome against a simulated null

Section 3.35 modelled commercial lines bred from a large breed. This
experiment modelled a history like that of the birds of Section 2.4: a
small breed made about 90 generations ago, kept for a while as separate
strains, then crossed into one flock a few generations ago. It measured
power by where the allele was selected and what wrong nulls cost. It
then read the birds' own scans against the simulated null, with and
without the genotype errors, missing calls and phasing of the real data.
It used houki 1.1.0, msprime 1.4.4, SLiM 5.2 and Beagle 5.5.

**History.** A breed of 300 individuals was founded from the village
population of Section 3.35 90 generations ago. Twenty generations ago it
was split into four strains of 20. Four generations ago the strains were
crossed in equal parts into one flock of 155 birds per generation, of
which 35, drawn at random, breed. The sample is 49 birds of the last
generation (98 haplotypes). Mutations arise at 1.4 times the rate of
Section 3.35, which gives the birds' nucleotide diversity (0.0036 against
0.0035). The sizes and times were chosen from a grid of such histories
by the birds' diversity, Tajima's D, runs of homozygosity and linkage
disequilibrium between genotypes. Tajima's D is higher in the model than
in the birds (2.2 against 1.87); the other summaries agree within about
15%. SLiM simulates the breed, the strains and the flock without
rescaling, msprime (SMC′) the older history. Only the rates r/μ 11 and
52 were run.

**Where the allele is selected.** s is the homozygote's advantage, as in
Section 3.35, and a run that loses the allele starts again.

- **One strain.** One copy in one strain at its founding, selected with
  s 0.05, 0.2 or 0.5 until the cross and neutral after it.
- **The breed.** One copy among the breed's founders, selected with s
  0.05, 0.2 or 0.5 from then on, in every strain and in the flock.
- **The flock.** Carried by 5% of the breed's founders and neutral until
  the flock's founders are chosen, then selected with s 0.5 or 1 for
  four generations.

**Wrong nulls.** The village null and a line of 200 founded 50
generations ago (both as in Section 3.35), and a constant size of
459,424 with the birds' diversity (one-population statistics only).

**Regions.** As a line's in Section 3.35, with a reach of 1 / (20 r):
23.8 Mb at r/μ 11 and 5.0 Mb at 52. References for the statistics
between populations were 100 haplotypes each of the village population
and of red junglefowl. Each set had 200 replicates, scored and
thresholded as in Section 3.35.

**The birds' genomes.** The unfiltered genotypes of Section 2.4, with
every genotype of quality (GQ) below 20 set to missing, then phased and
imputed with Beagle as there. Masking leaves 1.07% of the genotypes at
MAF ≥ 0.05 missing (chromosome 5, 20–30 Mb). The birds have no reference
panels, so only the six one-population statistics were scanned.
Chromosomes 1–5 were read against r/μ 11 and chromosomes 21–33 against
r/μ 52. Every chromosome and every null replicate was cut into windows
of half a reach (1,190 kb and 252 kb), 1.25 Mb from the ends. A window's
score is its largest normalised score, the null's windows set the 1%
threshold, and the result is the share of the birds' windows above it.
The alleles of the birds are not polarised, so the minor allele was
coded as allele 1 in both the birds and the null; iHS and nSL change
sign exactly when the alleles are swapped, and iHH12 does not change.

**A null with the data's errors.** Each simulated genotype was set
missing with probability 1.07%, else replaced by one of the two other
genotypes with probability e. Beagle then phased and imputed the
genotypes as for the birds, and houki scanned the result. e was read off
where the raw scores of iHH12 and H12, which errors lower most, match
the birds' (Table 80). On the same stretch, the quality scores imply
0.11% wrong genotypes at MAF ≥ 0.05 before masking, 95% of them in
genotypes with GQ below 20.

*Table 76. The selected allele's frequency in the flock at sampling,
r/μ 11: median (10–90%) and the share of replicates in which it fixed.*

| selected in | s | final frequency | fixed |
|---|---|---|---|
| one strain | 0.05 | .06 (.02–.17) | 0 |
| one strain | 0.2 | .08 (.03–.20) | 0 |
| one strain | 0.5 | .13 (.04–.29) | 0 |
| the breed | 0.05 | .17 (.03–.50) | 0 |
| the breed | 0.2 | .97 (.76–1) | .42 |
| the breed | 0.5 | 1 | 1 |
| the flock | 0.5 | .22 (.05–.49) | 0 |
| the flock | 1 | .31 (.07–.62) | 0 |

(At r/μ 52 the same within 0.06, fixed 0.34 for the breed at s 0.2. In
the flock case the allele's frequency when selection starts is 0.11
(0.03–0.29).)

*Table 77. Power at 1% FPR under the history's own null, one-population
statistics. Two values: r/μ 11 / 52; one where they agree.*

| selected in | s | iHS | nSL | iHH12 | H12 | uiHS | unSL |
|---|---|---|---|---|---|---|---|
| one strain | 0.05 | .04/.03 | .02 | .02/0 | .01 | .02 | .02/.01 |
| one strain | 0.2 | .07/.02 | .04/.03 | .02/.03 | .03/.02 | .01 | .01/.02 |
| one strain | 0.5 | .04/.02 | .02/.01 | .01/.03 | .02 | .01/.02 | .02/.01 |
| the breed | 0.05 | .05/.01 | .03/.02 | .03/.01 | .03/.02 | 0/.01 | .01 |
| the breed | 0.2 | .05/.02 | .05/.17 | .28/.15 | .89/.71 | 0 | .01 |
| the breed | 0.5 | 0/.01 | .01/.02 | .04/.12 | .89/.68 | 0 | .01/0 |
| the flock | 0.5 | .04/.03 | .02/.03 | .01 | .01 | .01 | 0/.01 |
| the flock | 1 | .09/.10 | .05/.07 | .05/.06 | .03/.05 | .02/.05 | .02/.03 |

*Table 78. Power at 1% FPR under the history's own null, statistics
between populations, against the village population. r/μ 11 / 52.*

| selected in | s | XP-EHH | XP-nSL | Rsb | uXP-EHH | uXP-nSL | uRsb |
|---|---|---|---|---|---|---|---|
| one strain | 0.05–0.5 | ≤ .04 | ≤ .04 | ≤ .05 | ≤ .05 | ≤ .03 | ≤ .02 |
| the breed | 0.05 | .03/0 | .05/.01 | .03/.02 | .06/0 | .02 | .02/.01 |
| the breed | 0.2 | .75/.52 | .92/.87 | .66/.15 | .92/.81 | .90/.88 | .71/.39 |
| the breed | 0.5 | .97/.84 | 1 | .91/.36 | 1 | 1 | .96/.79 |
| the flock | 0.5–1 | ≤ .07 | ≤ .06 | ≤ .09 | ≤ .06 | ≤ .05 | ≤ .05 |

(Against red junglefowl: within 0.13 of these in every cell.)

*Table 79. FPR at nominal 1% of the history's neutral regions when a
wrong null sets the bins and the threshold. r/μ 11 / 52. Between
populations: against the village population.*

| statistic | village | line of 200 | constant size |
|---|---|---|---|
| iHS | 0 | .01 | .01/.46 |
| nSL | .01/.79 | 0/.01 | .52/1 |
| iHH12 | 1 | .03/.40 | 1 |
| H12 | 1 | 0/.01 | 1 |
| unphased iHS | .32/.26 | .08/.13 | .33/.45 |
| unphased nSL | .01 | .02 | .01/.05 |
| XP-EHH | 1 | .02/.03 | – |
| XP-nSL | 1 | 0 | – |
| Rsb | 1 | .07/.84 | – |
| unphased XP-EHH, XP-nSL | 1 | 0/.01 | – |
| unphased Rsb | 1 | .05/.08 | – |

*Table 80. Raw scores of the birds and of the null at error rate e,
r/μ 11 against chromosomes 1–5 (20 replicates; 100 at 0.03%). iHH12: the
mean; H12: the median window; SD: within ten bins of minor-allele
frequency from 0.05 to 0.5, averaged.*

| source | iHH12 | H12 | iHS SD | nSL SD | uiHS SD |
|---|---|---|---|---|---|
| birds, as phased | .06 | .23 | .40 | .26 | .66 |
| birds, GQ < 20 masked | .11 | .29 | .39 | .26 | .68 |
| null, e 0 | .49 | .33 | .25 | .24 | .58 |
| null, e 0.02% | .17 | .30 | .30 | .24 | .59 |
| null, e 0.03% | .12 | .28 | .29 | .24 | .59 |
| null, e 0.04% | .10 | .27 | .30 | .24 | .58 |
| null, e 0.08% | .05 | .22 | .30 | .24 | .57 |

(Chromosomes 21–33 against r/μ 52 at 0.03%: iHH12 .07 against .08, H12
.19 against .25, iHS SD .40 against .29.)

*Table 81. Share of the birds' windows above the null's 1% threshold.
Two values: chromosomes 1–5 (499 windows) / 21–33 (141 windows).*

| statistic | as phased, null e 0 | masked, null e 0 | masked, null e 0.03% |
|---|---|---|---|
| iHS | .70/.77 | .61/.67 | .10/.29 |
| nSL | .20/.40 | .10/.33 | .04/.18 |
| iHH12 | 0 | 0 | .03/.09 |
| H12 | 0 | .002/0 | .008/0 |
| unphased iHS | 0 | 0 | .004/.014 |
| unphased nSL | .04/.05 | .014/.007 | .018/.007 |

(The null at e 0 is the history's own null of Tables 77 and 78, without
errors or Beagle.)

**Power in the flock.**

- **Selection in one strain or in the flock alone is not found.** Every
  statistic stays at 0.10 or below, near the FPR (Tables 77 and 78). The
  cross dilutes a strain's allele to a median frequency of 0.06–0.13, and
  four generations in the flock raise a standing allele only to
  0.22–0.31 (Table 76).
- **Selection over the breed's whole history is found when strong,
  between populations and by H12.** At s 0.2, XP-nSL reaches 0.92/0.87,
  unphased XP-EHH and XP-nSL 0.81–0.92, H12 0.89/0.71 and XP-EHH
  0.75/0.52. At s 0.5 XP-nSL and unphased XP-EHH and XP-nSL reach 1
  (Tables 77 and 78). iHS and nSL stay at 0.17 or below: the allele is
  fixed or nearly so (Table 76). At s 0.05 nothing is found.
- **Rsb loses the high-recombination class.** At r/μ 52 it falls to
  0.15 and 0.36, against 0.66 and 0.91 at r/μ 11, while XP-EHH and
  XP-nSL fall far less (Table 78).
- **Power rises only above a final frequency of 0.5.** At s 0.2 in the
  breed, XP-EHH has 0.39 for frequencies 0.5–0.8, 0.78 for 0.8–1 and
  0.88 once fixed; iHS at most 0.08 in each.
- **The village and constant-size nulls are no nulls for the flock.**
  Under the village null every statistic between populations, iHH12 and
  H12 have an FPR of 1; under the constant size iHH12, H12 and nSL
  0.52–1. The line of 200 is close to 1% for most statistics, except Rsb
  (0.84) and iHH12 (0.40) at r/μ 52 (Table 79).

**The birds against the simulated null.**

- **Without errors, the null does not describe the birds.** 70% and 77%
  of the birds' windows are above its 1% iHS threshold and none above
  its iHH12 threshold (Table 81). The birds' raw iHH12 is an eighth of
  the null's, and their iHS varies 1.6 times as much (Table 80).
- **Beagle itself changes nothing.** The null phased and imputed by
  Beagle with 1.07% missing genotypes and no errors keeps the scores of
  its true phase (iHH12 0.49 against 0.51 in the history's null).
- **Masking low-quality genotypes recovers part of the haplotypes.** It
  doubles the birds' raw iHH12 (0.06 to 0.11) and raises H12, and leaves
  iHS, nSL and the unphased statistics unchanged (Table 80). Dropping in
  addition the rows outside 0.5–2 times the median depth raised iHH12 to
  0.13 and changed nothing else.
- **iHH12 and H12 each put the remaining error rate at about 0.03%,** a
  quarter of the rate the quality scores imply before masking (Table
  80). The same rate fits chromosomes 21–33.
- **With that rate, the unphased statistics and H12 are calibrated.**
  0.4–1.8% of the birds' windows are above their 1% thresholds, iHH12
  3% and 9%, nSL 4% and 18%, iHS 10% and 29% (Table 81).
- **iHS varies more in the birds than in any null.** Its SD stays at
  0.29–0.30 for every error rate from 0.02%, against 0.39–0.40 in the
  birds on both chromosome classes, while nSL's matches within 0.03
  (Table 80). nSL counts sites instead of base pairs, which makes it
  robust to differences in the recombination rate; the null's rate is
  uniform within each class.

### 3.37 The flock's excess of iHS: recombination maps and other causes

Section 3.36 left one difference between the birds and their simulated
null unexplained. iHS varies more in the birds than in the null (raw SD
0.39–0.40 against 0.29–0.30), and 10% and 29% of the birds' windows lie
above the null's 1% threshold. nSL matches far better. The null's
recombination rate was uniform within each chromosome class. This
experiment simulated the null on recombination maps of the chicken
genome and read both the null and the birds on them. It then tested
other features of the birds' history and data that might widen iHS. It
used houki 1.1.0, msprime 1.4.4, SLiM 5.2, Beagle 5.5 and pyrho 0.2.1.

**The linkage map.** The combined sex-averaged map of Elferink et al.
(2010) has 13,340 SNPs typed in 1,619 broilers of two populations. Its
positions were lifted from galGal3 to GRCg6a through galGal4, with the
UCSC chains. A marker was kept if it lay in an aligned block of exactly
one chain and stayed on its chromosome. Within each chromosome, the
longest run of markers whose cM never decreases along GRCg6a was kept.
This keeps 12,366 markers. Chromosome 16 keeps two and chromosomes
29–33 have none. Over the markers, chromosomes 1–5 have 1.9–2.6 cM/Mb
and chromosomes 21–28 have 8.6–17.1 cM/Mb. About 500 meioses inform
each marker, so 53% of the mapped bases lie between adjacent markers
without a crossover. The map was therefore read in bins of 500 kb, with
cM interpolated at the bin edges. Beyond the outermost markers each
chromosome has its mean rate.

**The rate floor.** Every 500 kb bin was raised to at least 5% of its
chromosome's mean rate, and the other bins were lowered so that each
chromosome kept its length in cM. This raised 154 of 1,895 bins.

**A map with red junglefowl's shape.** The second map takes its shape
from linkage disequilibrium in 25 red junglefowl (Section 2.4) and its
level from the linkage map. pyrho (Spence and Song 2019) estimated a map
from their 50 haplotypes, with a window of 50 and a block penalty of 50.
Its size history was the inverse coalescence rate of two red junglefowl
haplotypes in the model of Section 3.35, gene flow included. Its
mutation rate was scaled by 1.39 to match their diversity. A 100 kb
window took the chromosome's median rate if it overlapped an assembly
gap longer than 100 kb, or if it was in the top 1% of windows by SNP
count or by observed over expected heterozygosity. The map was then
binned at 100 kb, and each chromosome was scaled to the linkage map's
cM over its markers. Beyond the markers the scaled shape continues.
Chromosomes without markers (16 and 30–33) were scaled to their class's
mean rate. The same 5% floor was then applied, which raised about 1% of
the bins.

**The null on a map.** The flock's null was simulated as in Section 3.36,
with 0.03% genotype errors, 1.07% missing genotypes and Beagle, 100
replicates in each class. Each replicate ran on a stretch of a map, of
the region's length. On chromosomes 1–5 there are 84 stretches of 23.8
Mb, started every quarter of that length. On chromosomes 21–28 there are
9 stretches of 5.0 Mb, one centred on each chromosome and two on
chromosome 21. Replicate i ran on stretch i mod n, so both maps used the
same stretches. SLiM simulated the forward part on the map, and msprime
the older history on the same map. Each null was read in two ways: in
base pairs, as in Section 3.36, and with its stretch's map (`--map`).
The birds were read on the whole map in the second case. Only iHS,
iHH12 and unphased iHS use a map. The junglefowl null was simulated on
the floored map and also read without the floor.

**Other features.** Twenty replicates of the flock's null at r/μ 11 were
run for each variant of its history below. They were scanned on the true
haplotypes, without errors or Beagle. Section 3.36 found that Beagle
alone does not change the null's scores.

- **The cross.** The strains contribute 55%, 25%, 15% and 5% of the
  flock, or two strains contribute half each.
- **Drift.** The flock has 15 breeders instead of 35, or the strains
  have 10 birds instead of 20. The cross was 8 generations ago instead
  of 4, or the strains split 40 generations ago instead of 20.
- **Gene conversion.** 90% of double-strand breaks end without a
  crossover, with tracts of 300 bp on average. The crossover rate is
  unchanged. Only the forward part has it.
- **An admixed founding.** The breed was founded from K source breeds of
  N individuals each, which split from the domestic population T
  generations before the founding: (K, N, T) = (5, 300, 200), (5, 100,
  200), (5, 1,000, 500) and (2, 100, 500).
- **A selected trait.** The region holds 238 loci of an additive trait,
  one per 100 kb. Each was placed at the breed's founding at a frequency
  drawn log-uniformly from 0.02 to 0.5 (or its complement), with an
  effect of random sign whose size is normal or gamma (shape 0.2). The
  phenotype adds the genetic value of the rest of the genome and an
  environment, for a heritability of 0.3. The region holds 2.4% of the
  genetic variance, its share of the genome, or 24%. In every generation
  the best half of each population by phenotype breeds, and the flock's
  35 breeders are the best of its 155 birds.

The raw scores of Section 3.34's human scans were summarised in the same
way: YRI and CEU on chromosomes 1–22, and their simulated twins on the
deCODE map, at the real marker density and with 0.2% or 1% switch
errors.

*Table 82. iHS against the null on each map: the null's 99% window
score, the share of the birds' windows above it, and the raw SD of the
null and of the birds (as in Table 80). "Read on" is the distance iHS
integrates over, for both the null and the birds. Chromosomes 1–5
against r/μ 11, in brackets 21–33 against r/μ 52.*

| null on | read on | null 99% | birds above | null SD | birds SD |
|---|---|---|---|---|---|
| uniform rates | base pairs | 7.22 (5.50) | .10 (.29) | .29 (.29) | .39 (.40) |
| linkage map | base pairs | 7.19 (5.37) | .10 (.33) | .29 (.29) | .39 (.40) |
| linkage map | linkage map | 9.40 (5.60) | .02 (.21) | .33 (.30) | .41 (.40) |
| linkage map | linkage, floor | 6.64 (5.28) | .11 (.31) | .31 (.30) | .41 (.40) |
| junglefowl | base pairs | 6.67 (5.21) | .12 (.33) | .30 (.29) | .39 (.40) |
| junglefowl | junglefowl, floor | 6.68 (5.02) | .08 (.37) | .31 (.30) | .40 (.40) |
| junglefowl | junglefowl, no floor | 6.65 (5.00) | .08 (.37) | .31 (.30) | .40 (.40) |

(The first row is the null of Section 3.36, Table 81's last column.)

*Table 83. Share of the birds' windows above the null's 1% threshold for
the other statistics. Chromosomes 1–5 / 21–33. nSL, H12 and unphased
nSL do not use a map.*

| null, read on | nSL | iHH12 | H12 | uiHS | unSL |
|---|---|---|---|---|---|
| uniform, base pairs | .04/.18 | .03/.09 | .008/0 | .004/.014 | .018/.007 |
| linkage, base pairs | .05/.18 | .03/.09 | .06/.03 | .008/.035 | .012/.007 |
| linkage, with floor | .05/.18 | .03/.07 | .06/.03 | .012/.021 | .012/.007 |
| junglefowl, base pairs | .04/.25 | .04/.07 | .03/.03 | .006/.014 | .014/.007 |
| junglefowl, floor | .04/.25 | .01/.08 | .03/.03 | .004/.014 | .014/.007 |

*Table 84. Extreme iHS in the null by the rate the map gives at the
locus, relative to the stretch's mean rate, chromosomes 1–5. Loci below
5%: their share of the null's loci. P: the share of loci with \|z\| > 4,
among those below 5%, those at 0.5–2 times the mean, and all loci.*

| read on | loci below 5% | P there | P at 0.5–2× | P, all loci |
|---|---|---|---|---|
| linkage map | .077 | .030 | <.0001 | .0024 |
| linkage map, floor | .024 | .0017 | .0001 | .0004 |
| junglefowl, no floor | .012 | .011 | .0002 | .0003 |
| junglefowl, floor | .006 | 0 | .0002 | .0002 |

(Chromosomes 21–33 on the linkage map: .026 of loci below 5%, P .021
there, .0006 over all loci.)

*Table 85. Raw scores of the flock's null and its variants, on the true
haplotypes at r/μ 11 (20 replicates each). Mean and SD of iHS and nSL
as in Table 80; iHH12: the mean; H12: the median window.*

| history | iHS mean | iHS SD | nSL mean | nSL SD | iHH12 | H12 |
|---|---|---|---|---|---|---|
| the flock's null | .36 | .25 | .29 | .24 | .50 | .34 |
| shares .55/.25/.15/.05 | .32 | .27 | .26 | .24 | .59 | .39 |
| two strains | .28 | .25 | .23 | .23 | .73 | .45 |
| 15 breeders | .30 | .26 | .24 | .24 | .69 | .42 |
| cross 8 generations ago | .33 | .25 | .27 | .24 | .61 | .38 |
| strains of 10 | .31 | .25 | .26 | .23 | .68 | .42 |
| split 40 generations ago | .32 | .24 | .27 | .22 | .65 | .41 |
| gene conversion | .40 | .25 | .29 | .24 | .29 | .30 |
| admixed 5 × 300, 200 | .33 | .25 | .25 | .24 | .53 | .39 |
| admixed 5 × 100, 200 | .30 | .24 | .21 | .23 | .58 | .47 |
| admixed 5 × 1,000, 500 | .34 | .25 | .26 | .24 | .52 | .37 |
| admixed 2 × 100, 500 | .10 | .18 | .03 | .12 | .87 | .79 |
| trait, normal, 2.4% | .24 | .23 | .17 | .23 | .86 | .57 |
| trait, normal, 24% | .16 | .22 | .09 | .19 | 1.05 | .76 |
| trait, gamma, 2.4% | .23 | .23 | .17 | .22 | .88 | .58 |
| trait, gamma, 24% | .19 | .21 | .11 | .20 | 1.01 | .70 |
| birds, low-GQ masked | .30 | .39 | .21 | .26 | .11 | .29 |
| null, errors 0.03% | .41 | .29 | .30 | .24 | .12 | .28 |

(The last two rows have genotype errors and Beagle, chromosomes 1–5.)

**The maps.**

- **pyrho follows the linkage map in red junglefowl, not in the birds.**
  On 1 Mb bins outside masked windows, the junglefowl map agrees with the
  linkage map at Spearman 0.86, the birds' own map at 0.60. The birds'
  map totals 53,809 cM, 94% of it in 100 kb windows of more than 20 cM
  each. No such window can be real: a microchromosome holds about 50 cM
  in all. Many lie on assembly gaps or in windows of unusual SNP
  density. The junglefowl map has none.
- **ReLERNN did worse than pyrho.** ReLERNN (Adrion et al. 2020b), a
  neural network trained on simulations under the same histories, agreed
  with the linkage map at 0.80 in junglefowl and 0.45 in the birds.
- **An LD map's level follows its size history.** The junglefowl map
  totals 460 cM, 0.12 of the linkage map, so only its shape was used.
  Its ratio to the linkage map is about half as high on chromosomes
  21–28 as on 1–5 (0.06–0.11 against 0.14–0.16, outside masked bins).

**The map and iHS.**

- **Simulating the null on a map changes neither iHS's spread nor the
  birds' windows.** On either map, read in base pairs, the null's raw SD
  stays at 0.29–0.30. 10–12% of the windows on chromosomes 1–5 and 33%
  on 21–33 lie above its threshold (Table 82).
- **Reading on the linkage map seems to remove most of the excess, but
  this is an artefact.** The birds' share on chromosomes 1–5 falls to
  2%, because the null's 99% window rises from 7.19 to 9.40. Loci read
  below 5% of the mean rate are 7.7% of the null's loci, and 3.0% of
  them have \|z\| > 4, against less than 0.01% at the mean (Table 84).
  Integrating EHH over a stretch of almost no genetic distance makes iHS
  extreme. Bins of the linkage map without a crossover hold 92% of the
  null's \|z\| > 4.
- **With the floor, the excess returns.** 11% and 31% of the birds'
  windows lie above the threshold, and the birds' raw SD is 1.31 times
  the null's on chromosomes 1–5. On the junglefowl map the shares are 8%
  and 37%, and the ratio 1.29 (Table 82).
- **The floor bounds the artefact without removing it.** Loci read at
  5–20% of the mean still have \|z\| > 4 ten times as often as loci at
  the mean (0.12% against 0.01%). On the junglefowl map the floor does
  not change the windows, but without it the few loci below 5% of the
  mean have \|z\| > 4 at 1.1% (Table 84).
- **The other statistics change little.** The unphased statistics stay
  at or below 3.5% of windows, and H12 rises from 0.8% to 3–6% on
  chromosomes 1–5 (Table 83).

**Other causes.**

- **No variant widens iHS.** Its raw SD stays at 0.18–0.27, against 0.25
  for the flock's null (Table 85). Errors and Beagle raise it to 0.29,
  and the birds have 0.39.
- **More recent drift moves the means, not the spread.** Unequal or
  fewer strains, fewer breeders, a later cross and smaller strains lower
  the iHS and nSL means toward the birds'. They also raise iHH12 and
  H12, which the error rate fitted in Section 3.36 would then absorb.
  The strongest admixed founding and the trait holding 24% of the
  variance bring H12's 90% quantile to 1.
- **Gene conversion acts like genotype errors.** It lowers iHH12 from
  0.50 to 0.29 and lowers H12, and it leaves the SD unchanged.
- **The excess is broad.** In 2 Mb windows of chromosomes 1–5, normalised
  against the null, the window's mean iHS has a 5% quantile of −1.99 in
  the birds, against −0.80 in the null. The SD within a window has a
  median of 1.11, against 0.89. This SD is the same near the chromosome
  ends, where recombination is highest, as in their centres (1.10 and
  1.11). nSL behaves alike but less so (−1.73 against −0.77, and 0.97
  against 0.90).
- **No measure of call quality follows the shifted windows.** A window's
  mean score does not follow the birds' inbreeding, the mapping quality,
  the depth, the missing calls or the share of sites with excess
  heterozygosity. The windows with the lowest means are the less diverse
  ones.
- **The human panels show the same excess.** On chromosomes 1–22, YRI's
  raw iHS SD is 0.31 against 0.22 in its null on the deCODE map. The
  null at the real marker density gives 0.23, and with 0.2% or 1% switch
  errors 0.22 and 0.24. nSL has 0.24 against 0.17–0.19. In CEU the
  excess is smaller (iHS 0.29 against 0.24, nSL 0.24 against 0.21), and
  1% switch errors reach it.
- **What is left is a hypothesis.** Selection spread over the genome,
  such as background selection or many weak sweeps, or a feature of real
  data that the simulations lack, could widen iHS. Neither was tested.
  The trait tested here narrows iHS.

### 3.38 A rate floor for the genetic map

A fine genetic map has intervals that hold almost no genetic distance.
Section 3.26 found that XP-EHH loses 17–28% of its loci on YRI against CEU
when it reads the pedigree map, because their integrals come out zero, and
Section 3.37 found that iHS becomes extreme where the map gives a rate far
below the chromosome's mean. This experiment measures what a rate floor
does about both. The floor raises every interval of the map below a share
of its chromosome's mean rate to that share and scales the other intervals
so that the chromosome keeps its length in cM (`--map-floor`). It used
houki 1.1.0 with that option added, on the data of Sections 3.26 and 3.37.

On YRI against CEU, a floor at 5% raises 1,129 of the pedigree map's
2,390 intervals, and 102,794 of the 264,444 sites the scan keeps lie in
them.

*Table 86. YRI against CEU on chromosome 22 over the span of the pedigree
map (21.7–45.6 Mb), unphased iHS on YRI alone. Loci scored, the rank
correlation of the scores with the run without a map, and how many of that
run's ten top-1% windows the setting keeps. "Floor F" is the map with every
interval at least F times the chromosome's mean rate.*

| statistic | map | loci | Spearman | top 1% kept |
|---|---|---|---|---|
| XP-EHH | none | 243,842 | 1.000 | 10/10 |
| | the map | 203,554 | 0.850 | 5/10 |
| | floor 0.01 | 243,842 | 0.900 | 10/10 |
| | floor 0.05 | 243,842 | 0.923 | 10/10 |
| | floor 0.2 | 243,842 | 0.952 | 10/10 |
| unphased XP-EHH | none | 243,842 | 1.000 | 10/10 |
| | the map | 175,029 | 0.925 | 5/10 |
| | floor 0.01 | 243,842 | 0.960 | 9/10 |
| | floor 0.05 | 243,842 | 0.971 | 9/10 |
| | floor 0.2 | 243,842 | 0.983 | 10/10 |
| unphased iHS | none | 80,088 | 1.000 | 10/10 |
| | the map | 58,336 | 0.930 | 5/10 |
| | floor 0.01 | 80,088 | 0.939 | 4/10 |
| | floor 0.05 | 80,088 | 0.952 | 5/10 |
| | floor 0.2 | 80,088 | 0.970 | 8/10 |

The flock's null of Section 3.37 was read again on its stretches of the
linkage map, once with the floor of that section, which was applied when
the map was built, and once with houki's own floor at 5%. Both floors keep
each stretch's cM. They differ in what they floor against: houki takes the
mean rate of the map it reads, Section 3.37 took the chromosome's mean over
its marker span. On the 84 stretches of chromosomes 1–5 houki raises 447 of
4,032 bins and the section's floor 455, and the two place a locus within a
median 0.01% and at most 0.52% of the stretch's cM of each other.

*Table 87. Extreme iHS in the flock's null read on the linkage map, by the
rate at the locus relative to the stretch's mean, chromosomes 1–5 (100
replicates). "Rate from" is the map that classifies the locus, before or
after the floor. P: the share of loci with \|z\| > 4. The map scores 23.2
million loci and each floor 24.0 million. Table 84's first two rows are
reproduced here.*

| read on | rate from | below 5% | P there | P at 0.5–2× | P, all |
|---|---|---|---|---|---|
| the map | the map | .077 | .030 | <.0001 | .0024 |
| floored at build | the floored map | .024 | .0017 | .0001 | .0004 |
| `--map-floor 0.05` | the floored map | .044 | .0030 | .0001 | .0004 |
| `--map-floor 0.05` | before the floor | .109 | .0026 | .0001 | .0004 |

(Chromosomes 21–33 on the map: .026 of loci below 5%, P .021 there, .0006
over all loci. With the floor, classified before it: .028 of loci, P .0049
there, .0002 over all loci.)

- **The floor returns the loci a map costs.** Every floor scores every
  locus: 243,842 for XP-EHH and 80,088 for unphased iHS, against 17%, 28%
  and 27% fewer with the map alone (Table 86). The flock's null gains
  825,363 loci, 3.6% of them (Table 87). Where a whole curve lies in steps
  of rate zero its integral is zero, and no locus is written there.
- **The floor bounds the extreme iHS without removing it.** Among the
  loci the unfloored map puts below 5% of the mean rate, \|z\| > 4 falls
  from 3.0% to 0.26% on chromosomes 1–5 and from 2.1% to 0.49% on 21–33.
  Over all loci it falls from .0024 to .0004 and from .0006 to .0002.
  Those loci are still 26 and 49 times as often extreme as the loci at the
  mean rate.
- **A floor built into the map and houki's floor agree.** Both raise
  about the same bins, keep each stretch's cM and give the same share of
  extreme loci, .0004 over all loci (Table 87). Where houki's floor is
  measured against the map it reads, no interval is left below the floor,
  so its lowest class in Table 87 holds the loci at the floor itself.
- **The floor keeps more of the no-map ranking for XP-EHH than for
  unphased iHS.** XP-EHH keeps all ten top-1% windows at every floor and
  unphased XP-EHH nine or ten, against five with the map alone. Unphased
  iHS keeps four at 0.01, five at 0.05 and eight at 0.2 (Table 86). For it
  the floor returns the loci but not the ranking.
- **A higher floor moves the scores toward the run without a map.** The
  rank correlation with that run rises with the floor for every statistic,
  from 0.850 to 0.952 for XP-EHH (Table 86). A floor of 1 would give every
  interval the chromosome's mean rate, which is physical distance times a
  constant, and the statistics are ratios of integrals, so that map and no
  map give the same scores.
- **The EHH work does not change.** Every setting evaluates the same
  cores, because the limits of a curve are in base pairs.

### 3.39 Scoring iHS on a genetic map

Section 3.15 found that iHS is calibrated at every local rate when it is
read in base pairs, and miscalibrated when it reads the exact map, and
Section 3.38 found that a rate floor bounds the extreme scores a map
produces. Neither measured whether a map, read any way, finds more sweeps.
This experiment does. It regenerated the regions of Sections 3.14 and 3.15
(human rates, constant size, 1 Mb flanks, a null of 2,000 replicates and
seven sweep types of 500 for each map and size) and read each of them four
ways: in base pairs, on the replicate's exact map, and on that map with
`--map-floor` at 0.05 and at 0.2. Unphased iHS was read the first three
ways.

Three settings of the score were then computed from the integrals of the
map reading, to see whether the map's effect can be mediated after the
scan rather than in it.

- **A constant in both integrals**, log10((iHH1 + e) / (iHH0 + e)) with e a
  share of the median integral of the genome's neutral set. It bounds the
  ratio where one integral is near zero.
- **The small integrals left out**: a locus is dropped when its smaller
  integral is below 5% of its median in that neutral set.
- **Rate classes**: the score is standardised within five classes of the
  map's rate at the locus (below 0.05, 0.2, 0.5 and 2 times the uniform
  rate, and above), which is a rate-matched neutral set rather than a
  change to the score.

Scoring follows Section 3.15. Every set is normalised and thresholded on
the neutral set of its genome under the same setting, which is the uniform
map for the cold stretch and segments of the pedigree map for its tenths. A
region's score is the share of its loci within 250 kb of the selected site
with |z| ≥ 2. For a neutral set, the share of regions above the genome's
1% threshold is its false-positive rate, and for a sweep set its power.

*Table 88. Share of neutral regions above the genome's 1% threshold,
100 / 1,000 haplotypes, 2,000 regions each. Without an effect of the rate,
0.010 is expected. The pedigree map's own segments hold 0.010 by
construction, since they are the genome each tenth is scored against, and
are left out. "Floor F" is the map with every interval at least F times the
chromosome's mean rate.*

| setting | uniform | cold stretch | lowest tenth | middle tenth |
|---|---|---|---|---|
| base pairs | 0.010/0.010 | 0.008/0.021 | 0.006/0.004 | 0.007/0.006 |
| the map | 0.010/0.010 | **0.496/0.499** | **0.102/0.053** | 0.003/0.003 |
| floor 0.05 | 0.010/0.010 | **0.496/0.499** | 0.066/0.021 | 0.003/0.006 |
| floor 0.2 | 0.010/0.010 | **0.126/0.114** | 0.025/0.011 | 0.006/0.008 |
| map, constant 0.01 | 0.010/0.010 | **0.431/0.463** | 0.085/0.043 | 0.004/0.004 |
| map, constant 0.05 | 0.010/0.010 | **0.281/0.354** | 0.052/0.026 | 0.004/0.004 |
| map, constant 0.2 | 0.010/0.010 | 0.083/0.097 | 0.026/0.009 | 0.006/0.007 |
| map, small left out | 0.010/0.010 | **0.496/0.499** | 0.080/0.053 | 0.003/0.003 |
| map, rate classes | 0.010/0.010 | 0.016/0.016 | 0.067/0.025 | 0.005/0.002 |
| floor 0.05, classes | 0.010/0.010 | 0.016/0.016 | 0.042/0.019 | 0.006/0.009 |
| base pairs, classes | 0.010/0.010 | 0.031/0.034 | 0.010/0.008 | 0.008/0.006 |
| unphased, base pairs | 0.010/0.010 | 0.099/0.042 | 0.032/0.016 | 0.004/0.007 |
| unphased, the map | 0.010/0.010 | **0.181/0.431** | 0.022/0.020 | 0.005/0.011 |
| unphased, floor 0.05 | 0.010/0.010 | **0.181/0.431** | 0.030/0.022 | 0.005/0.015 |

*Table 89. Power, the mean over the seven sweep types, 100 / 1,000
haplotypes, 500 regions each. A value is not power where Table 88 holds
more than 0.1 for the same map and setting (in bold there), because the
threshold is then exceeded by neutral regions as well.*

| setting | uniform | cold stretch | lowest tenth | middle tenth |
|---|---|---|---|---|
| base pairs | 0.54/0.67 | 0.51/0.68 | 0.42/0.52 | 0.50/0.58 |
| the map | 0.54/0.67 | (0.53/0.67) | (0.32/0.40) | 0.37/0.51 |
| floor 0.05 | 0.54/0.67 | (0.53/0.67) | 0.35/0.42 | 0.43/0.55 |
| floor 0.2 | 0.54/0.67 | (0.50/0.64) | 0.39/0.46 | 0.48/0.57 |
| map, constant 0.01 | 0.54/0.66 | (0.52/0.67) | 0.32/0.40 | 0.38/0.52 |
| map, constant 0.05 | 0.54/0.66 | (0.51/0.66) | 0.35/0.42 | 0.42/0.53 |
| map, constant 0.2 | 0.51/0.66 | 0.48/0.64 | 0.36/0.43 | 0.46/0.55 |
| map, small left out | 0.54/0.67 | (0.53/0.67) | 0.33/0.40 | 0.39/0.51 |
| map, rate classes | 0.54/0.67 | 0.55/0.67 | 0.38/0.47 | 0.45/0.56 |
| floor 0.05, classes | 0.54/0.67 | 0.55/0.67 | 0.42/0.51 | 0.50/0.59 |
| base pairs, classes | 0.54/0.67 | 0.51/0.65 | 0.44/0.53 | 0.50/0.58 |
| unphased, base pairs | 0.36/0.65 | 0.38/0.58 | 0.19/0.40 | 0.21/0.52 |
| unphased, the map | 0.36/0.65 | (0.41/0.69) | 0.15/0.38 | 0.16/0.50 |
| unphased, floor 0.05 | 0.36/0.65 | (0.41/0.69) | 0.16/0.39 | 0.17/0.53 |

- **No way of reading the map scores better than base pairs.** The best
  setting, a floor at 0.05 with rate classes, reaches the power of base
  pairs (0.42/0.51 against 0.42/0.52 in the lowest tenth, 0.50/0.59 against
  0.50/0.58 in the middle) and still holds 0.042/0.019 of neutral regions
  above the threshold there against 0.006/0.004. Every other setting is
  below base pairs on power, above them on false positives, or both.
- **The map costs a fifth of the power in low-rate regions.** On the
  pedigree map's lowest tenth it falls from 0.42/0.52 to 0.32/0.40, and in
  the middle tenth from 0.50/0.58 to 0.37/0.51. The floor returns part of
  it, 0.35/0.42 at 0.05 and 0.39/0.46 at 0.2, and the higher floor returns
  more, as it moves the reading toward base pairs (Section 3.38).
- **A constant in the integrals trades false positives for power at the
  same rate the floor does.** At 0.2 it holds 0.083/0.097 of the cold
  stretch's neutral regions, close to the floor at 0.2 (0.126/0.114), and
  its power in the tenths is within 0.03 of that floor's. Leaving the small
  integrals out changes neither (0.496/0.499 of the cold stretch), because
  it drops the loci whose integrals are small, not the ones a steep curve
  next to them makes extreme.
- **Rate classes calibrate the cold stretch but not the pedigree map.**
  Standardising within five classes of the local rate brings the cold
  stretch to 0.016 from 0.496, since its loci form a class of their own,
  and leaves the lowest tenth at 0.067/0.025. The tenth's rate varies
  within the region, so a locus is classified at a rate its curve does not
  see. Base pairs with the same classes hold 0.010/0.008 there, so the
  classes do not create the calibration, the reading does.
- **The map leaves the cold stretch uncalibrated at every setting.** Half
  of its neutral regions exceed the genome's threshold with the map, a
  third with a constant at 0.05, and an eighth with a floor at 0.2. Only
  the rate classes bring it to 0.016, and they leave 15% of its loci
  unscored, in classes with too few neutral loci to standardise against.
- **Unphased iHS loses loci as well as power on the map.** It scores 70%
  of its base-pair loci at 100 haplotypes and 82% at 1,000 on the pedigree
  map, because a whole curve can lie in intervals of rate zero, and the
  floor returns all of them (Section 3.38). Its power in the tenths falls
  from 0.19/0.40 to 0.15/0.38 and from 0.21/0.52 to 0.16/0.50.
- **A long gap hides the strongest sweeps.** A curve that crosses a gap
  longer than `--max-gap` is not written, and a complete sweep at s = 0.05
  sweeps a region clear of variation. At 1,000 haplotypes in the lowest
  tenth, 177 of its 500 regions keep no locus within 250 kb of the selected
  site and power is 0.616, against 0.962 when the rule is off. The cold
  stretch loses 100 of 500 regions and 0.198 of power, and the uniform map
  1 and 0.004. The tables above keep the rule, as Sections 3.14 and 3.15
  do. Without it every setting in Table 89 gains between 0 and 0.05 of
  power, the neutral sets are unchanged, since none of them holds a gap
  that long, and the order of the settings is the same.
- The regions, the maps and the sweep types are those of Section 3.14,
  and the runs in base pairs and on the exact map reproduce its iHS
  numbers exactly.

### 3.40 A script for tail cutoffs from a simulated null

Section 3.34 built the simulated null by hand, for one human panel and one
chicken history. `scripts/simnull.py` does the same for any panel: it reads
the panel size, the marker density, the missing calls and the genotype
qualities from a VCF, simulates neutral regions with msprime under a
demography the user gives, scans them with houki as the user scanned their
own data, and reports the cutoffs. This experiment asked whether the script
reproduces Section 3.34's cutoffs on the same panels, what its options cost,
and how long a genome's worth of neutral sequence takes. It used houki
1.1.0, msprime 1.4.4, demes 0.2.3, stdpopsim 0.3.0 and Beagle 5.5.

The panels are those of Sections 3.34 and 3.36: the 120 unrelated YRI and
122 unrelated CEU individuals of the 1000 Genomes high-coverage panel on
chromosome 22, over the span of the deCODE map (21.7–45.6 Mb), and the 49
chickens of Section 2.4. The human runs used the script's `human` profile,
which holds the model of Gutenkunst et al. (2009) as demes text, and its
mutation rate of 2.35 × 10⁻⁸; the chicken runs its `chicken` profile, the
model of Wang et al. (2021) with the mutation rate 1.91 × 10⁻⁹ and one of
the three recombination rates of Elferink et al. (2010). Unless a table
says otherwise, each run simulated 10 regions of 10 Mb, the script's
defaults, and normalised them together as `houki norm` normalises a genome.
Each cutoff carries the jackknife error over its regions. A number is taken
to reproduce a stored one when the two differ by no more than twice that
error.

The script reads the panel's error process from the VCF: the mean
10^(−GQ/10) over the genotypes it reads, and the share of rows at MAF ≥ 0.05
that hold a missing genotype, which houki skips. It reads at most 200,000
rows, and where the file is indexed it takes them from twenty stretches that
hold an equal number of rows each, since coverage varies along a chromosome.
It also reads every row's position, a fast pass that needs no genotypes, so
the loci per 10 kb are exact over the whole chromosome.

Whenever iHH12 is among the statistics the script thins the simulation to
that density, because Section 3.34 found iHH12's window tails depend on it.
Thinning changes every statistic of the run, so the numbers to reproduce
from Section 3.34 are those of its thinned condition.

A cutoff is comparable only with scores measured the same way, so the human
runs appear twice. Every one of them simulates a random stretch of the
deCODE map; what differs is how the simulated regions are then scored, in
base pairs, which is the script's default, or on that stretch's map, which
`--scans-use-map` asks for. Each run is compared with the panel scanned the
same way. Section 3.34 scanned the panel in base pairs, so the base-pair
runs are the ones to read against it.

*Table 90. What the script reads from the chicken panel's unfiltered
genotypes, by chromosome, against every row of that chromosome read with
bcftools. The rates carry the error of their mean over the stretches.
Chromosome 21 holds fewer rows than the budget, so it is read whole.*

| chromosome | rows read | of | missing genotypes | rows with one | GQ error |
|---|---|---|---|---|---|
| 1 | 200,000 | 2,418,889 | 0.90% ± 0.24% | 7.87% | 0.201% ± 0.040% |
| 5 | 200,000 | 712,787 | 0.61% ± 0.17% | 6.36% | 0.159% ± 0.035% |
| 5, every row | 712,787 | 712,787 | 0.45% | 5.53% | 0.130% |
| 6 | 200,000 | 472,124 | 0.78% ± 0.35% | 7.23% | 0.180% ± 0.050% |
| 21 | 90,164 | 90,164 | 0.77% | 7.07% | 0.206% |
| 21, every row | 90,164 | 90,164 | 0.77% | 7.07% | 0.206% |

*Table 91. The human panels against Section 3.34, which simulated the whole
of chromosome 22 thirty times under the same model and map, thinned it to
the same density and scored it in base pairs. The two right-hand columns are
the same simulated regions scored in base pairs and on their stretch of the
map, each against the panel scanned the same way; the base-pair column is
the one measured as 3.34 was. Cutoffs of the normalised scores with their
jackknife error; "share" is a window's share of extreme loci and "largest"
its largest score.*

| panel | statistic | measure | 3.34 | base pairs | on the map |
|---|---|---|---|---|---|
| YRI | iHS | locus, 1% | 2.64 | 2.60 ± 0.03 | 2.73 ± 0.10 |
| | | locus, 0.1% | 3.48 | 3.50 ± 0.05 | 4.13 ± 0.20 |
| | | share, 1% | 0.29 | 0.28 ± 0.04 | 0.57 ± 0.07 |
| | | largest, 1% | 4.38 | 4.52 ± 0.04 | 5.63 ± 0.42 |
| | nSL | locus, 1% | 2.60 | 2.64 ± 0.03 | 2.64 ± 0.03 |
| | | share, 1% | 0.26 | 0.26 ± 0.02 | 0.26 ± 0.02 |
| | | largest, 1% | 4.75 | 5.28 ± 0.27 | 5.28 ± 0.27 |
| | iHH12 | locus, 1% | 3.92 | 3.28 ± 0.33 | 3.87 ± 0.16 |
| | | largest, 1% | 5.37 | 3.83 ± 0.32 | 11.52 ± 2.99 |
| CEU | iHS | locus, 1% | 2.61 | 2.68 ± 0.05 | 2.59 ± 0.04 |
| | | locus, 0.1% | 3.42 | 3.47 ± 0.05 | 3.39 ± 0.15 |
| | | share, 1% | 0.41 | 0.38 ± 0.02 | 0.37 ± 0.04 |
| | | largest, 1% | 4.02 | 4.16 ± 0.26 | 4.32 ± 0.57 |
| | nSL | locus, 1% | 2.52 | 2.52 ± 0.03 | 2.52 ± 0.03 |
| | | share, 1% | 0.41 | 0.33 ± 0.07 | 0.33 ± 0.07 |
| | | largest, 1% | 3.97 | 4.00 ± 0.07 | 4.00 ± 0.07 |
| | iHH12 | locus, 1% | 3.47 | 3.21 ± 0.34 | 3.44 ± 0.11 |
| | | largest, 1% | 4.25 | 3.40 ± 0.44 | 7.85 ± 0.92 |

*Table 92. The same YRI null read every way, with the panel read the same
way as the null. Every column is iHS: the locus cutoff, a window's share of
extreme loci, its largest score, and the share of the panel's own windows
that reach that largest score. All but the uniform-rate rows simulate along
the deCODE map, which holds no crossover over 40% of its span; "100 loci"
(`--min-snps 100` against the default of 10) and the rate floor
(`--map-floor 0.05`) are then applied to both sides of that same null. houki
takes the floor only with a map, so it has no base-pair row. The last two
rows are Section 3.34's, which scored in base pairs; its uniform-rate run is
the only one here that is not thinned.*

| the null | scored in | locus, 1% | share, 1% | largest, 1% | panel windows above |
|---|---|---|---|---|---|
| the map | base pairs | 2.60 ± 0.03 | 0.28 ± 0.04 | 4.52 ± 0.04 | 2.1% |
| | the map | 2.73 ± 0.10 | 0.57 ± 0.07 | 5.63 ± 0.42 | 8.4% |
| the map, 100 loci | base pairs | 2.60 ± 0.03 | 0.27 ± 0.04 | 4.52 ± 0.04 | 2.1% |
| | the map | 2.73 ± 0.10 | 0.58 ± 0.05 | 5.57 ± 0.36 | 8.9% |
| the map, floor 0.05 | the map | 2.47 ± 0.03 | 0.29 ± 0.07 | 3.69 ± 0.05 | 12.9% |
| a uniform rate | base pairs | 2.58 ± 0.04 | 0.22 ± 0.05 | 3.99 ± 0.09 | 4.6% |
| 3.34, the map | base pairs | 2.64 | 0.29 | 4.38 | 2.9% |
| 3.34, a uniform rate | base pairs | 2.57 | 0.24 | 3.87 | 5.9% |

*Table 93. What thinning does to iHH12, and what three changes to the way
the panel is read did about it. The chicken run is the class at 2.1 × 10⁻⁸
per bp and the human run is YRI at a uniform rate. "Stretches" spreads the
rows read over the chromosome, "density" takes the loci per 10 kb from every
row's position, and "region" draws a simulated region where the panel holds
loci. The last column drops the largest 0.01% of the raw values before
standardising, which shows how few loci set the cutoff.*

| run | iHH12 locus, 1% | share, 1% | largest, 1% | without the top 0.01% |
|---|---|---|---|---|
| chicken, as first built | 1.78 ± 0.09 | 1.000 | 39.97 ± 2.53 | 2.00 |
| chicken, stretches | 1.96 ± 0.09 | 1.000 | 45.13 ± 4.02 | 2.39 |
| chicken, density | 3.21 ± 0.37 | 0.770 | 25.41 ± 7.00 | 3.34 |
| chicken, all three | 1.54 ± 0.38 | 1.000 | 36.94 ± 20.98 | 2.44 |
| chicken, no thinning | 2.94 ± 0.04 | 0.158 | 6.41 ± 0.29 | 2.95 |
| human, as first built | 4.33 ± 0.09 | 1.000 | 9.98 ± 0.43 | 4.36 |
| human, all three | 2.82 ± 0.10 | 0.631 | 11.69 ± 6.72 | 2.85 |

*Table 94. The chicken panel against its profile, one run per recombination
class, each read on the chromosome of Table 90 for that class. The last
column is the share of the panel's own 100 kb windows that reach the null's
1% cutoff of the largest score (iHS, nSL) or of the window value (iHH12,
H12). These runs thin to the panel's density, which Table 93 shows iHH12
cannot take here.*

| class, per bp | statistic | locus, 1% | largest, 1% | panel windows above |
|---|---|---|---|---|
| 2.1 × 10⁻⁸ | iHS | 2.578 ± 0.014 | 4.21 ± 0.03 | 5.2% |
| | nSL | 2.587 ± 0.012 | 4.59 ± 0.07 | 2.8% |
| | iHH12 | 1.54 ± 0.38 | 36.94 ± 20.98 | 0% |
| | H12 | – | 0.014 ± 0.000 | 98.1% |
| 3.4 × 10⁻⁸ | iHS | 2.563 ± 0.029 | 4.38 ± 0.09 | 7.5% |
| | nSL | 2.592 ± 0.021 | 4.39 ± 0.05 | 5.6% |
| | iHH12 | 0.96 ± 0.12 | 47.62 ± 2.94 | 0% |
| | H12 | – | 0.013 ± 0.000 | 98.0% |
| 1.0 × 10⁻⁷ | iHS | 2.602 ± 0.005 | 4.91 ± 0.01 | 7.2% |
| | nSL | 2.568 ± 0.004 | 4.43 ± 0.08 | 7.4% |
| | iHH12 | 1.93 ± 0.12 | 34.26 ± 0.57 | 0% |
| | H12 | – | 0.012 ± 0.000 | 99.3% |

*Table 95. Phase, on the same regions and seeds: the true phase without
errors, the panel's genotype errors and missing calls, and the same with
Beagle 5.5 phasing and imputing them. Twenty regions of 10 Mb each, at 20 at
a time, without thinning. The chicken run is the class at 2.1 × 10⁻⁸ per bp,
with the panel's 0.20% wrong genotypes and 7.87% of rows lost.*

| panel | statistic | measure | true phase | errors | errors, Beagle |
|---|---|---|---|---|---|
| chicken | iHS | locus, 1% | 2.628 ± 0.023 | 2.578 ± 0.005 | 2.576 ± 0.008 |
| | nSL | locus, 1% | 2.569 ± 0.008 | 2.580 ± 0.006 | 2.569 ± 0.007 |
| | iHH12 | locus, 1% | 2.943 ± 0.028 | 2.935 ± 0.021 | 2.936 ± 0.024 |
| | iHH12 | share, 1% | 0.166 ± 0.004 | 0.161 ± 0.002 | 0.160 ± 0.009 |
| | H12 | window, 1% | 0.0171 ± 0.0003 | 0.0137 ± 0.0000 | 0.0137 ± 0.0004 |
| | | wall time | 132 s | 118 s | 1,238 s |
| YRI | iHS | locus, 1% | 2.518 ± 0.055 | 2.518 ± 0.055 | 2.521 ± 0.057 |
| | iHH12 | locus, 1% | 3.972 ± 0.059 | 3.972 ± 0.059 | 3.972 ± 0.057 |
| | H12 | window, 1% | 0.0915 ± 0.0016 | 0.0915 ± 0.0016 | 0.0915 ± 0.0017 |
| | | wall time | 15 s | 15 s | 289 s |

*Table 96. How much simulation a cutoff needs: nested runs of the chicken
profile at 2.1 × 10⁻⁸ per bp without thinning, each normalised on its own
regions, the first k of the same 50 regions of 10 Mb. Against Table 60's
chicken null with gene flow, which used 200 regions of 0.59 and 1.08 Mb.*

| regions | Mb | iHS locus, 1% | iHS share, 1% | iHH12 locus, 1% | iHH12 share, 1% |
|---|---|---|---|---|---|
| 5 | 50 | 2.589 ± 0.004 | 0.097 ± 0.001 | 2.918 ± 0.055 | 0.154 ± 0.006 |
| 10 | 100 | 2.586 ± 0.004 | 0.099 ± 0.001 | 2.940 ± 0.042 | 0.158 ± 0.013 |
| 20 | 200 | 2.571 ± 0.004 | 0.098 ± 0.003 | 2.936 ± 0.029 | 0.166 ± 0.008 |
| 50 | 500 | 2.577 ± 0.003 | 0.101 ± 0.001 | 2.936 ± 0.016 | 0.158 ± 0.001 |
| Table 60 | 118–216 | 2.58 | 0.11 | 2.91 | 0.17 |

*Table 97. Time and peak memory of the chicken profile, iHS only, without
thinning, measured with GNU time on a quiet machine. The estimate is the one
the run prints before it starts, from a region of the same length. The last
row grows the measured 200 Mb at one thread to a genome and is not measured.*

| sequence | threads | estimate | measured | peak memory |
|---|---|---|---|---|
| 100 Mb | 1 | 5.5 min | 6.0 min | 1.17 GB |
| 100 Mb | 40 | 33 s | 1.7 min | 0.35 GB |
| 1 Gb | 40 | 1.6 min | 4.2 min | 0.45 GB |
| 200 Mb | 1 | 11.0 min | 11.1 min | 1.16 GB |
| 1 Gb | 1 | – | 56 min, grown | – |

*Table 98. Whether the null fits the panel, statistic by statistic. The raw
measure is the quantity a score is built from, and the ratio is the panel's
median over the null's. "Windows" is the share of the panel's own windows
that reach the null's 1% cutoff of the largest score, or of the window value
for H12. The locus cutoff is the null's at 1%, against 2.58 for a normal
tail. Every run here thins to the panel's density. The two human readings are
those of Table 91, and the uniform-rate run is the one of Table 93.*

| panel | statistic | raw measure | ratio | windows | locus 1% |
|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ | iHS | iHH of both alleles | 34.2 | 5.2% | 2.58 |
| | nSL | length in sites | 4.9 | 2.8% | 2.59 |
| | iHH12 | integrated EHH12 | 45.2 | 0% | 1.54 |
| | H12 | H12 of the window | 21.8 | 98.1% | – |
| chicken, 3.4 × 10⁻⁸ | iHS | iHH of both alleles | 53.6 | 7.5% | 2.56 |
| | nSL | length in sites | 6.9 | 5.6% | 2.59 |
| | iHH12 | integrated EHH12 | 66.8 | 0% | 0.96 |
| | H12 | H12 of the window | 28.2 | 98.0% | – |
| chicken, 1.0 × 10⁻⁷ | iHS | iHH of both alleles | 64.9 | 7.2% | 2.60 |
| | nSL | length in sites | 8.8 | 7.4% | 2.57 |
| | iHH12 | integrated EHH12 | 54.8 | 0% | 1.93 |
| | H12 | H12 of the window | 16.2 | 99.3% | – |
| YRI, in base pairs | iHS | iHH of both alleles | 0.4 | 2.1% | 2.60 |
| | nSL | length in sites | 0.9 | 1.7% | 2.64 |
| | iHH12 | integrated EHH12 | 0.7 | 2.5% | 3.28 |
| YRI, on the map | iHS | iHH of both alleles | 0.6 | 8.4% | 2.73 |
| | nSL | length in sites | 0.9 | 1.7% | 2.64 |
| | iHH12 | integrated EHH12 | 1.3 | 0% | 3.87 |
| CEU, in base pairs | iHS | iHH of both alleles | 0.5 | 0.8% | 2.68 |
| | nSL | length in sites | 0.9 | 1.7% | 2.52 |
| | iHH12 | integrated EHH12 | 0.6 | 2.5% | 3.21 |
| CEU, on the map | iHS | iHH of both alleles | 0.7 | 6.2% | 2.59 |
| | nSL | length in sites | 0.9 | 1.7% | 2.52 |
| | iHH12 | integrated EHH12 | 0.9 | 0.4% | 3.44 |
| YRI, uniform rate | iHS | iHH of both alleles | 0.8 | 4.6% | 2.58 |
| | nSL | length in sites | 1.0 | 7.9% | 2.56 |
| | iHH12 | integrated EHH12 | 1.2 | 0% | 2.82 |

*Table 99. What the standardisation removes before a panel is held against
its null, for iHS and nSL. "SD" is the standard deviation of the
unstandardised score in the panel over the null's, and "shift" the distance
between their means in the null's standard deviations, each the median over
100 frequency bins that hold 20 loci on both sides. "Beyond" is the share of
the panel's loci beyond the null's locus cutoff, the panel normalised on
itself as houki normalises it. "Null's scale" is that share at 1% with the
panel standardised on the null's mean and standard deviation of each bin.
The pairs are those of Table 98.*

| panel | statistic | SD | shift | beyond 1% | beyond 0.1% | null's scale |
|---|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ | iHS | 1.72 | 0.75 | 1.11% | 0.18% | 15.7% |
| | nSL | 1.47 | 0.84 | 0.90% | 0.12% | 11.5% |
| chicken, 3.4 × 10⁻⁸ | iHS | 1.45 | 0.41 | 0.90% | 0.31% | 9.2% |
| | nSL | 1.25 | 0.46 | 0.91% | 0.25% | 5.1% |
| chicken, 1.0 × 10⁻⁷ | iHS | 1.88 | 0.99 | 1.20% | 0.13% | 23.6% |
| | nSL | 1.68 | 0.52 | 1.06% | 0.24% | 13.8% |
| YRI, in base pairs | iHS | 1.51 | 0.63 | 1.25% | 0.11% | 15.0% |
| | nSL | 1.58 | 0.39 | 0.69% | 0.10% | 13.0% |
| YRI, on the map | iHS | 1.71 | 0.49 | 2.02% | 0.82% | 7.7% |
| | nSL | 1.58 | 0.39 | 0.69% | 0.10% | 13.0% |
| CEU, in base pairs | iHS | 1.22 | 0.55 | 0.72% | 0.07% | 6.8% |
| | nSL | 1.16 | 0.52 | 1.08% | 0.09% | 6.5% |
| CEU, on the map | iHS | 1.37 | 0.56 | 1.81% | 0.60% | 8.0% |
| | nSL | 1.16 | 0.52 | 1.08% | 0.09% | 6.5% |
| YRI, uniform rate | iHS | 1.65 | 0.43 | 1.31% | 0.21% | 17.3% |
| | nSL | 1.50 | 0.34 | 0.89% | 0.17% | 11.0% |

- **Scored in base pairs the script reproduces Section 3.34.** All twelve CEU
  cutoffs are within two jackknife errors of the stored ones, and nine of
  YRI's twelve are, the three locus cutoffs at 1% among them (iHS
  2.60 ± 0.03 against 2.64, nSL 2.64 ± 0.03 against 2.60, iHH12 3.28 ± 0.33
  against 3.92), as are both window shares (iHS 0.28 ± 0.04 against 0.29, nSL
  0.26 ± 0.02 against 0.26). What is left out is iHS's largest window score
  on YRI, 4.52 ± 0.04 against 4.38, iHH12's, 3.83 ± 0.32 against 5.37, and
  nSL's locus cutoff at 0.1%, 3.80 ± 0.13 against 3.52 (Table 91).
- **Reading the scores on the map, not simulating on it, is what raises
  YRI's window measures.** Both readings are the same regions under the same
  model, map and seed, so only the scan differs. The script reads the deCODE
  map of chromosome 22 as 2,391 positions over 23.9 Mb with no crossover over
  40% of that span, and those steps are where iHS becomes extreme (Section
  3.37); Section 3.34 dropped their loci from both the real and the simulated
  data. Scored on the map YRI's iHS window share doubles to 0.57 ± 0.07 and
  its largest score rises to 5.63 ± 0.42, and five of the twelve cutoffs are
  then within two errors of the stored ones against nine in base pairs. CEU
  reads the same map and keeps ten of its twelve, and what moves there is
  iHH12's window measures (Table 91). nSL is the same in both readings to
  every digit, because it counts sites and no map can change that. For a
  user whose own scan had `--map`, a rate floor of 0.05 on both
  sides brings the share to 0.29 ± 0.07 and the largest score to 3.69 ± 0.05,
  and a uniform rate of 1.56 × 10⁻⁸ gives 0.22 ± 0.05 against the stored 0.24
  (Table 92). The script warns when a map holds such steps, and names the
  floor.
- **Thinning makes iHH12's cutoffs rest on a handful of loci, and on the
  chicken panel they are not usable.** Thinning reproduces the panel's
  spacing, holes included, and the chicken null's EHH12 decays within about
  60 bp, so a locus whose neighbours are a kilobase or more away integrates
  over tens of times the usual distance. iHH12 is standardised in one bin, so
  those loci set its standard deviation: in the chicken run 95 loci of
  958,634 carry the 1% cutoff, and dropping them moves it from 1.54 to 2.44,
  while in the same run without thinning dropping ten times as many moves it
  by 0.05 (Table 93). The cutoff then swings between 1.54 and 3.21 over runs
  that differ only in which stretches they draw, against 2.94 ± 0.04 without
  thinning, and its window maximum stays between 25 and 48 against 6.4
  (Tables 93 and 94). The panel absorbs the same spacing because its own haplotypes are
  longer: its raw iHH12 has a median of 0.057 against the null's 0.0013.
  On the human panel the three changes to the way the panel is read bring the
  cutoff to 2.82 ± 0.10 and make it insensitive to the extreme loci (2.85
  without them), so there the measure is usable again.
- **The whole null is off on the chicken panel, not only iHH12, and the
  statistics differ in what that costs them.** The median of the raw measure
  is 4.9 to 66.8 times larger in the panel than in the null for every
  statistic there, and 0.4 to 1.3 times on the human panels (Table 98).
  Nothing in the fitting panels lies above 1.3 and nothing in the misfitting
  one below 4.9, so on these two panels a factor of about two separates them,
  and no other quantity in the table does: the share of windows the null
  calls extreme for iHS is 5.2 to 7.5% on the chicken panel against 0.8 to
  8.4% on the human ones, and the locus cutoff sits at 2.52 to 2.73 on both
  sides for iHS and nSL.
- **A cutoff compares the shape of a tail, not the size of a score.** The
  panel and the null are each standardised on their own loci, so what differs
  between them in mean and spread is gone before a locus is held against a
  cutoff. Unstandardised, the panel's iHS and nSL spread 1.16 to 1.88 times
  wider than the null's within a frequency bin, and the bin means lie 0.34 to
  0.99 of the null's standard deviations apart (Table 99). Standardised on
  the null's mean and standard deviation, 5.1 to 23.6% of the panel's loci
  would lie beyond the 1% cutoff, on the human panels (6.5 to 17.3%) as on
  the chicken one. The ratio of the raw medians does not show this: it calls
  the human nulls fitting at 0.4 to 1.3 (Table 98).
- **For single loci the null says little more than a normal tail.** Scored
  in base pairs and normalised on itself, 0.69 to 1.31% of a panel's loci lie
  beyond the null's 1% cutoff and 0.07 to 0.31% beyond its 0.1% cutoff, over
  both statistics and all six pairs, and those cutoffs sit at 2.52 to 2.68
  against 2.58 for a normal tail (Tables 98 and 99). Scored on the map, iHS
  leaves 1.8 and 2.0% of the human panels' loci beyond the 1% cutoff and 0.60
  and 0.82% beyond the 0.1% one, six to eight times its rate. What the null
  adds is in the windows, where 0.8 to 8.4% of a panel's windows reach its 1%
  cutoff of the largest score for iHS and nSL (Table 98).
- **A statistic survives a misfitting null when it is a ratio.** iHS, nSL,
  XP-EHH and Rsb divide two integrals of the same kind, so a common factor
  cancels and their 1% locus cutoffs stay near the normal tail even where the
  raw measure is 65 times out (Table 98). iHH12 and H12 are absolute, so the
  misfit passes into the cutoff: iHH12's falls to 0.96 to 1.93, below the
  normal 2.33, and 98 to 99% of the panel's windows exceed the H12 cutoff.
  What the misfit costs a statistic is therefore not a property of the panel
  alone.
- **What the script reads from the VCF has to be representative, and in two
  ways.** The error rate and the missing calls are per genotype, so their
  sample must be weighted by rows: twenty stretches holding an equal number
  of rows each put chromosome 5 at 0.61% ± 0.17% of genotypes missing against
  0.45% over every row of it, and chromosome 1 at 0.90% ± 0.24% against the
  1.78% its first 15.6 Mb alone gave (Table 90). The density is per 10 kb of
  sequence, so it must be weighted by base pairs: taken from every row's
  position it gives 9,900 loci per Mb on chicken chromosome 1, against the
  9,829 the panel's own scan keeps, where the row-weighted stretches had left
  27% of the human chromosome's bins empty.
- **A higher limit on the loci a window needs changes little.** Requiring a
  hundred on both sides, against the default of ten, leaves YRI's 1% cutoff
  of the iHS share at 0.27 ± 0.04 against 0.28 ± 0.04 in base pairs and at
  0.58 ± 0.05 against 0.57 ± 0.07 on the map, with its locus cutoffs
  untouched in both readings (Table 92). Once the density is read from every
  row's position, sparse windows are no longer what raises that cutoff.
- **Without thinning the chicken cutoffs reproduce Table 60.** With 50
  regions the 1% cutoffs are iHS 2.577 ± 0.003 against 2.58 and iHH12 2.936 ±
  0.016 against 2.91 (Table 96). The window shares come out a tenth lower
  (iHS 0.101 against 0.11, iHH12 0.158 against 0.17): those regions are 10 Mb
  against 0.59 and 1.08 Mb, so fewer of their windows lie at a region's edge.
- **Five regions already give a locus cutoff.** The 1% locus cutoff of iHS
  lies between 2.571 and 2.589 over the four counts, a spread of 0.7% of the
  cutoff. Its jackknife error is 0.003 to 0.004 at every count, and the
  cutoffs at 5 and 10 regions lie 3.2 and 2.3 of their errors from the one at
  50, which is more than those errors allow. iHH12's error falls from 0.055
  to 0.016 and its window share's from 0.006 to 0.001 (Table 96). The
  script's default of ten regions of 10 Mb is enough for a locus cutoff and
  marginal for a window cutoff, which is what Table 61 found.
- **The panel's own history is not in the profile, and H12 says so.** 98%
  of the panel's windows lie above the null's 1% H12 cutoff in every
  recombination class (Table 94). The profile is the village population of
  Wang et al. (2021); the panel is a closed flock of 49 birds, whose
  haplotype sharing Section 3.36 modelled with a breed, four strains and a
  cross, and Section 3.36's Table 79 found that the village null gives H12
  and iHH12 a false-positive rate of 1 in that flock. For iHS and nSL, where
  Table 81 put 10% and 4% of the panel's windows above the flock's own null
  with errors, the village profile puts 5.2% and 2.8% at 2.1 × 10⁻⁸ per bp
  and 7.2% and 7.4% at 1.0 × 10⁻⁷ (Table 94). The windows are not
  the same: Table 81 tiles half a reach and scores the largest signal, these
  are `houki norm`'s 100 kb windows.
- **The data's errors move the cutoffs, phasing them again does not.** On
  the chicken panel, going from the true phase to the panel's
  0.20% wrong genotypes and 7.87% of rows lost lowers H12's window cutoff by
  a fifth (0.0171 to 0.0137) and iHS's locus cutoff by 0.050, both many times
  their errors. Adding Beagle moves nSL's locus cutoff by 0.011 and leaves
  iHS, iHH12 and H12 inside their errors (Table 95), for ten times the wall
  time. Phasing the simulated genotypes is a step of this evaluation, not of
  the script, which writes them phased and reads the VCF as it was scanned;
  repeating the step from the evaluation reproduces every 1% cutoff of the
  stored run within two jackknife errors and the 0.1% ones within 13%, which
  is as close as a phaser seeded from the clock allows. On YRI, whose VCF
  holds neither GQ nor a missing call, the error
  model has nothing to apply and Beagle changes no cutoff at all, as Section
  3.36 found for its null.
- **The rates still vary by a third between chromosomes.** Chromosome 1 of
  the chicken panel gives 0.201% wrong genotypes and 0.90% of genotypes
  missing, chromosome 5 gives 0.159% and 0.61%, and Section 3.36 measured
  0.11% and 0.33% at 20–30 Mb of chromosome 5 (Table 90). The error of the
  mean over the stretches read, which the run prints, covers that spread, and
  a chromosome read whole agrees with the sample exactly.
- **A chicken genome's worth of neutral sequence takes an hour on one core
  and four minutes on forty.** 1 Gb took 4.2 minutes at 40 threads and,
  grown from a measured 200 Mb, 56 minutes at one (Table 97). Peak memory is
  1.2 GB at one thread and lower when the regions run in parallel, since each
  is its own short-lived process. The chicken class at 1.0 × 10⁻⁷ per bp
  costs five times the class at 2.1 × 10⁻⁸ (5.5 minutes against 1 minute for
  100 Mb at 10 threads).
- **The time the run predicts is a lower bound, by up to 3 times.** The
  estimate is nine tenths or more of the measured time at one thread, and a
  third to four tenths of it at forty (Table 97). It measures one region of
  the length the run uses and counts the rounds of regions the run needs.
  Regions that run at the same time share the machine, which it does not
  model, and the region it measures is itself part of the run: 33 s of the
  1.7 minutes that 100 Mb took at forty threads. On a quiet machine the
  estimate is steady, the measured region taking 32.2 to 33.0 s in the four
  timed runs.
- **The two ways into the same published model agree exactly.** XP-EHH and
  Rsb on YRI against CEU give byte-identical cutoffs from the built-in
  profile and from `--stdpopsim HomSap/OutOfAfrica_3G09` at the same seed
  (locus 1% 2.746 for XP-EHH, 4.139 for Rsb), and msprime draws the same
  trees from either.

### 3.41 Scan settings across the chicken histories

Sections 3.35 and 3.36 scanned every simulated chicken history with houki's
defaults. This experiment measured whether other settings find more sweeps
under those histories, above all recent sweeps at low recombination, where
haplotypes reach beyond the default reach of 1 Mb, and whether the setting
that finds most changes from one history to another. It used houki 1.2.0
and the replicates of Sections 3.35 and 3.36: the same sweeps, and the same
nulls extended from 200 to 500 replicates, since 200 neutral regions give a
noisy 1% threshold. The default's scores equal those of Section 3.36 for
all 600 of the flock's replicates.

**Histories.** Four commercial lines of Section 3.35: lines of 200 and
1,000 founded 50 generations ago, at r/μ 11 (regions of 9.5 Mb) and 52
(3.0 Mb), each with standing sweeps from 5% at s 0.2 and 0.5. The flock
of Section 3.36 at r/μ 11 (23.8 Mb), with its two sweeps: the allele
selected in the breed at s 0.2 and in the flock at s 1. The village of
Section 3.35 at r/μ 11 (0.59 Mb), 2Ns 3,000: complete, to 50% and from 1%.
Each history has its own null. Panels hold 100 haplotypes, the flock's 98.
Every sweep has 200 replicates and every null 500.

**Settings.** The default; `--max-extend 4000000` ("4 Mb"); `--max-gap 0`
("gap 0"); both together; `--cutoff 0.1` and `0.02`; `--maf 0.1` and
`0.02`; and `--recommended`, which sets `--cutoff 0.1` for iHS,
`--max-extend-nsl 200` for nSL and density normalisation for iHH12. Each
setting scans the nulls and the sweeps alike, on the same replicates. nSL
and XP-nSL do not read `--max-extend` or `--cutoff`, and XP-EHH, XP-nSL and
Rsb do not read `--maf`. Those pairs equal the default and are not
counted. The 4 Mb reach needs 4.25 Mb of sequence beside the scored zone.
The r/μ 11 lines have that up to half a reach and the flock at every
width. The r/μ 52 lines and the village do not, so the two 4 Mb settings
were not run there.

**Statistics and read-out.** iHS, nSL and iHH12 for every history, and
XP-EHH, XP-nSL and Rsb against the village for the lines and the flock.
Power is at 1% FPR. A replicate's score is the largest normalised score
(\|z\|, or z for the one-sided statistics) within a quarter of the
history's reach of the site: 238 kb in the r/μ 11 lines, 50 kb in the r/μ
52 lines, 595 kb in the flock and 15 kb in the village. Half and one reach
are scored as well. The frequency bins and the 1% threshold come from the
history's null scanned with the same setting. Differences to the default
are paired by replicate. Their 95% intervals come from 2,000 bootstrap
rounds that draw the null's and the sweep's replicates again and refit the
bins and the threshold each round.

**Rule and predictions, fixed before the run.** A setting counts as better
for a history if a statistic gains at least 0.10 in power and its interval
excludes 0. The setting "moves" if such a gain is absent or reversed in
another history. The predictions were: P1, 4 Mb helps iHH12 and XP-EHH in
the r/μ 11 lines, by less than 0.10; P2, gap 0 matters only where the sweep
fixed; P3, the cutoff and the MAF change no history's ranking of settings;
P4, the flock's sweep at s 1 stays below 0.2 power under every setting.

*Table 101. Power of the default at 1% FPR, a quarter of a reach.*

| history | sweep | iHS | nSL | iHH12 | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|---|---|---|
| line 200, r/μ 11 | s 0.2 | 0.17 | 0.11 | 0.39 | 0.38 | 0.13 | 0.16 |
|  | s 0.5 | 0.00 | 0.00 | 0.15 | 0.60 | 0.56 | 0.39 |
| line 1000, r/μ 11 | s 0.2 | 0.45 | 0.42 | 0.68 | 0.69 | 0.62 | 0.58 |
|  | s 0.5 | 0.04 | 0.07 | 0.49 | 0.92 | 0.94 | 0.84 |
| line 200, r/μ 52 | s 0.2 | 0.15 | 0.19 | 0.39 | 0.32 | 0.39 | 0.28 |
|  | s 0.5 | 0.01 | 0.01 | 0.47 | 0.59 | 0.85 | 0.48 |
| line 1000, r/μ 52 | s 0.2 | 0.53 | 0.49 | 0.56 | 0.44 | 0.46 | 0.53 |
|  | s 0.5 | 0.17 | 0.18 | 0.74 | 0.70 | 0.82 | 0.76 |
| flock | breed, s 0.2 | 0.04 | 0.06 | 0.27 | 0.71 | 0.89 | 0.67 |
|  | flock, s 1 | 0.07 | 0.04 | 0.05 | 0.04 | 0.03 | 0.07 |
| village | complete | 1.00 | 1.00 | 1.00 |  |  |  |
|  | to 50% | 1.00 | 1.00 | 1.00 |  |  |  |
|  | from 1% | 0.06 | 0.03 | 0.63 |  |  |  |

*Table 102. Every difference to the default of at least 0.10 whose
interval excludes 0, at a quarter of a reach (with its 95% interval), at
half and at one reach, and at a quarter split by whether the allele had
fixed when the panel was sampled (replicates in brackets). –: not scored,
for want of sequence, or no replicate of that kind.*

| history | sweep | stat. | setting | ¼ reach | ½ | 1 | fixed | segr. |
|---|---|---|---|---|---|---|---|---|
| line 200, r/μ 11 | s 0.5 | iHH12 | gap 0 | +0.14 [+0.07, +0.19] | +0.14 | +0.18 | +0.11 (180) | +0.40 (20) |
| line 1000, r/μ 11 | s 0.5 | iHH12 | gap 0 | +0.32 [+0.24, +0.39] | +0.32 | +0.28 | +0.24 (125) | +0.45 (75) |
| flock | breed, s 0.2 | iHH12 | gap 0 | +0.14 [+0.09, +0.21] | +0.10 | +0.03 | +0.18 (84) | +0.10 (116) |
| line 200, r/μ 11 | s 0.5 | iHH12 | 4 Mb, gap 0 | +0.28 [+0.15, +0.44] | +0.32 | – | +0.22 (180) | +0.85 (20) |
| line 1000, r/μ 11 | s 0.5 | iHH12 | 4 Mb, gap 0 | +0.35 [+0.27, +0.44] | +0.33 | – | +0.27 (125) | +0.49 (75) |
| flock | breed, s 0.2 | XP-EHH | cutoff 0.1 | +0.15 [+0.07, +0.27] | +0.18 | +0.12 | +0.13 (84) | +0.16 (116) |
| village | from 1% | iHH12 | cutoff 0.02 | +0.15 [+0.05, +0.22] | +0.12 | +0.14 | – | – |
| line 1000, r/μ 11 | s 0.5 | iHH12 | MAF 0.02 | +0.24 [+0.19, +0.34] | +0.25 | +0.28 | +0.18 (125) | +0.33 (75) |
| flock | breed, s 0.2 | iHH12 | MAF 0.02 | +0.14 [+0.08, +0.20] | +0.10 | +0.10 | +0.07 (84) | +0.18 (116) |
| flock | breed, s 0.2 | iHH12 | 4 Mb | -0.18 [-0.26, -0.12] | -0.21 | -0.20 | -0.08 (84) | -0.25 (116) |
| flock | breed, s 0.2 | Rsb | 4 Mb | -0.53 [-0.61, -0.39] | -0.50 | -0.41 | -0.65 (84) | -0.44 (116) |
| flock | breed, s 0.2 | Rsb | 4 Mb, gap 0 | -0.53 [-0.61, -0.39] | -0.50 | -0.41 | -0.65 (84) | -0.44 (116) |
| village | from 1% | iHH12 | cutoff 0.1 | -0.15 [-0.29, -0.07] | -0.22 | -0.23 | – | – |
| line 200, r/μ 11 | s 0.2 | iHS | cutoff 0.1 | -0.10 [-0.21, -0.04] | -0.05 | -0.03 | +0.00 (17) | -0.11 (183) |
| line 1000, r/μ 11 | s 0.2 | iHH12 | MAF 0.1 | -0.20 [-0.28, -0.14] | -0.20 | -0.05 | – | -0.20 (200) |
| line 1000, r/μ 11 | s 0.5 | iHH12 | MAF 0.1 | -0.20 [-0.26, -0.14] | -0.17 | -0.09 | -0.15 (125) | -0.29 (75) |
| line 200, r/μ 52 | s 0.5 | iHH12 | MAF 0.1 | -0.11 [-0.22, -0.05] | -0.17 | -0.08 | -0.09 (175) | -0.28 (25) |
| line 1000, r/μ 52 | s 0.5 | iHH12 | MAF 0.1 | -0.13 [-0.19, -0.03] | -0.05 | -0.04 | -0.12 (124) | -0.14 (76) |
| flock | breed, s 0.2 | iHH12 | MAF 0.1 | -0.12 [-0.16, -0.05] | -0.11 | -0.07 | -0.05 (84) | -0.17 (116) |
| line 1000, r/μ 11 | s 0.2 | iHS | MAF 0.1 | -0.12 [-0.27, -0.01] | -0.18 | -0.17 | – | -0.12 (200) |
| line 1000, r/μ 52 | s 0.2 | iHS | MAF 0.1 | -0.15 [-0.22, -0.08] | -0.14 | -0.14 | – | -0.15 (200) |
| line 1000, r/μ 52 | s 0.5 | iHS | MAF 0.1 | -0.12 [-0.15, -0.06] | -0.12 | -0.11 | -0.10 (124) | -0.14 (76) |
| line 200, r/μ 52 | s 0.2 | nSL | MAF 0.1 | -0.14 [-0.18, -0.04] | -0.14 | -0.04 | +0.00 (24) | -0.15 (176) |
| line 1000, r/μ 52 | s 0.5 | nSL | MAF 0.1 | -0.12 [-0.24, -0.02] | -0.15 | -0.17 | -0.11 (124) | -0.12 (76) |
| line 1000, r/μ 11 | s 0.2 | iHS | MAF 0.02 | -0.26 [-0.45, -0.04] | -0.23 | -0.23 | – | -0.26 (200) |
| line 200, r/μ 52 | s 0.2 | nSL | MAF 0.02 | -0.11 [-0.17, -0.03] | -0.11 | +0.01 | +0.00 (24) | -0.12 (176) |
| line 1000, r/μ 52 | s 0.2 | nSL | MAF 0.02 | -0.21 [-0.36, -0.06] | -0.20 | -0.15 | – | -0.21 (200) |
| line 200, r/μ 11 | s 0.5 | iHH12 | recommended | -0.13 [-0.17, -0.03] | -0.10 | -0.10 | -0.14 (180) | -0.05 (20) |
| line 1000, r/μ 11 | s 0.5 | iHH12 | recommended | -0.12 [-0.19, -0.03] | -0.17 | -0.08 | -0.15 (125) | -0.05 (75) |
| line 200, r/μ 52 | s 0.5 | iHH12 | recommended | -0.13 [-0.18, -0.03] | -0.15 | -0.10 | -0.15 (175) | +0.00 (25) |

*Table 103. iHH12 loci per replicate within a quarter of a reach, by
default; those of them that `--max-gap 0` adds, which the gap rule drops;
and the share of replicates without a locus there, by default and with
`--max-gap 0`.*

| history | sweep | loci | lost to a gap | empty | empty, gap 0 |
|---|---|---|---|---|---|
| line 200, r/μ 11 | null | 2,813 | 21 | 0.01 | 0.00 |
|  | s 0.2 | 1,745 | 106 | 0.15 | 0.01 |
|  | s 0.5 | 599 | 313 | 0.58 | 0.06 |
| line 1000, r/μ 11 | null | 3,149 | 1 | 0.00 | 0.00 |
|  | s 0.2 | 2,038 | 16 | 0.03 | 0.00 |
|  | s 0.5 | 901 | 269 | 0.41 | 0.01 |
| line 200, r/μ 52 | null | 602 | 0 | 0.00 | 0.00 |
|  | s 0.2 | 397 | 0 | 0.01 | 0.01 |
|  | s 0.5 | 198 | 1 | 0.08 | 0.07 |
| line 1000, r/μ 52 | null | 662 | 0 | 0.00 | 0.00 |
|  | s 0.2 | 448 | 0 | 0.00 | 0.00 |
|  | s 0.5 | 255 | 0 | 0.01 | 0.01 |
| flock | null | 12,384 | 0 | 0.00 | 0.00 |
|  | breed, s 0.2 | 4,140 | 1,983 | 0.49 | 0.00 |
|  | flock, s 1 | 12,222 | 0 | 0.00 | 0.00 |
| village | null | 306 | 0 | 0.00 | 0.00 |
|  | complete | 125 | 0 | 0.00 | 0.00 |
|  | to 50% | 260 | 0 | 0.00 | 0.00 |
|  | from 1% | 282 | 0 | 0.00 | 0.00 |

*Table 104. Power of the default in four cells of Table 101 with the
threshold and bins taken from a block of the null's replicates. Replicates
0–199 are the null of Section 3.35.*

| history | sweep | stat. | all 500 | 0–199 | 200–399 | 300–499 | 3.35 |
|---|---|---|---|---|---|---|---|
| line 200, r/μ 11 | s 0.2 | Rsb | 0.16 | 0.35 | 0.25 | 0.14 | 0.35 |
| | | XP-nSL | 0.13 | 0.27 | 0.10 | 0.10 | 0.27 |
| | | iHS | 0.17 | 0.17 | 0.23 | 0.23 | 0.17 |
| line 1000, r/μ 11 | s 0.2 | nSL | 0.42 | 0.52 | 0.47 | 0.40 | 0.52 |

- **Every gain is tied to a sweep, not to a history.** Five pairs of
  statistic and setting gain at least 0.10 somewhere, and by the rule all
  five move between histories. Each gain holds at half and at one reach
  where those are scored, except gap 0 in the flock (+0.03 at one reach).
  None of them reaches 0.10 on the same history's other sweep (Table 102).
  Eight of the nine gains are on sweeps that reached high frequency: s 0.5
  in the r/μ 11 lines and the allele selected in the breed in the flock.
  All but one are for iHH12.
- **Gap 0 helps iHH12 where a sweep leaves a block without SNPs.** It gains
  0.14 and 0.32 at s 0.5 in the r/μ 11 lines and 0.14 on the flock's sweep
  from the breed (Table 102). There, by default, 41–58% of the sweep's
  replicates hold no iHH12 locus within a quarter of a reach, and 0–6% with
  gap 0 (Table 103). Where the gap rule drops no locus (the r/μ 52 lines,
  the village, the flock's sweep at s 1) gap 0 changes no power by more
  than 0.01. Within the cells where it helps, the gain is as large or
  larger where the allele still segregates: +0.40 and +0.45 against +0.11
  and +0.24 where it fixed, in the lines. iHS loses the same loci to the
  gap rule but gains at most 0.03 with gap 0.
- **4 Mb adds to gap 0 in the lines and costs power in the flock.** Alone,
  it changes iHH12 and XP-EHH in the r/μ 11 lines by −0.02 to +0.05. With
  gap 0 it raises iHH12's gain from 0.14 to 0.28 in the line of 200 and
  from 0.32 to 0.35 in the line of 1,000. On the flock's sweep from the
  breed it lowers Rsb from 0.67 to 0.14, iHH12 by 0.18 and XP-EHH by 0.13
  (interval −0.26 to 0.00). Rsb's threshold falls with it, from 4.66 to
  4.32, so the loss lies in the sweep's scores. By default every iHS, iHH12
  and Rsb locus of the flock's null is cut at 1 Mb.
- **The MAF trades one statistic against another.** `--maf 0.1` loses
  0.11–0.20 in 10 pairs of sweep and statistic, for iHS, nSL and iHH12,
  and gains 0.10 nowhere.
  `--maf 0.02` gains iHH12 0.24 at s 0.5 in the line of 1,000 at r/μ 11
  and 0.14 on the flock's sweep from the breed, and loses iHS 0.26 and nSL
  0.11 and 0.21 at s 0.2 in three lines (Table 102).
- **The cutoff matters for iHH12 in the village and XP-EHH in the flock.**
  On the village's sweep from 1%, iHH12 gains 0.15 at `--cutoff 0.02` and
  loses 0.15 at 0.1. On the flock's sweep from the breed, XP-EHH gains 0.15
  at 0.1, with its threshold at 5.76 against 2.15 by default. Elsewhere no
  cutoff moves power by 0.10 or more with an interval that excludes 0,
  except iHS at 0.1 in the line of 200 at r/μ 11 (−0.10).
- **`--recommended` gains 0.10 nowhere.** Its density normalisation of iHH12
  loses 0.12–0.13 at s 0.5 in three lines, mostly where the allele fixed
  (Table 102).
- **The flock's sweep at s 1 stays out of reach.** Its power is 0.03–0.07
  by default and at most 0.095 under any setting (iHS, `--maf 0.1`).
- **The predictions.** P1 holds: 4 Mb alone moves iHH12 and XP-EHH in the
  r/μ 11 lines by at most 0.05. Its losses in the flock were not foreseen.
  P2 holds for the histories but not within them: gap 0 matters only for
  sweeps that reach high frequency, and there it gains at least as much
  where the allele segregates. P3 fails: the MAF changes the ranking in
  the line of 1,000 at r/μ 11 and in the flock, the cutoff in the flock and
  the village. P4 holds.
- **Power against 200 null replicates came out higher.** With the null's
  first 200 replicates the evaluation gives Section 3.35's power exactly. Between
  blocks of 200 it differs by up to 0.21 (Table 104). Across the 24 cells of
  the lines at s 0.2, the default's power here is lower than Section 3.35's
  in 20, by 0.056 on average and at most 0.19. The 0.99 quantile of 200
  values (interpolated, as numpy does by default) lies near the third
  largest, at an expected level of about 98.5%; of 500 it lies near the sixth
  largest, at about 98.8%.
- **The rule makes many comparisons.** At a quarter of a reach, 333 pairs
  were compared, 46 intervals exclude 0, 9 are gains of at least 0.10 and
  21 such losses. The rule has no correction for multiple comparisons, and
  the three widths are nested, so they do not confirm each other
  independently.

### 3.42 A floor on the minor allele for unphased iHS and nSL

Section 3.35 found that the neutral scores of unphased iHS and nSL have a
heavy tail at loci whose minor allele has few copies (Table 69). This
experiment measured in which unit that tail ends at the same place for
every panel size, whether leaving such loci out with `--maf` gives the two
statistics power, how that compares with dropping the loci after scoring,
whether leaving out only the loci that carry the tail does as well, and
what such a floor does to the real panels. It used houki 1.2.0.

**Nulls.** The 66 neutral cells of Section 3.35: the village, a constant
population of 400,000 and the village with gene flow from msprime, at r/μ
11, 18 and 52 and for regions of 2Ns 3,000 and 6,000 (18 histories), and
the village from SLiM at the same rates for 2Ns 500, 1,000, 2,000, 3,000
and 6,000 (15 histories), each at 100 and 200 haplotypes. And the eight
nulls of Section 3.36 at 98 haplotypes: the flock, the line of 200, the
village in the line's layout and the constant population of 459,424, at
r/μ 11 and 52.

**Measure.** Each statistic is normalised over its own loci, in frequency
bins. A locus with c copies of the minor allele among m haplotypes is
classed three ways: by the count c, by the frequency c / m, and by
h = c² / (2m), the number of the m / 2 individuals expected to be
homozygous for the minor allele under Hardy–Weinberg proportions. Per
class, the 99.99% quantile of \|z\| is taken, where the class has at least
1,000 loci. A class's ratio is the unphased statistic's quantile over its
phased partner's in the same class (unphased iHS over iHS, unphased nSL
over nSL). A null's floor is the lowest class from which every ratio is at
most 1.2. Two panel sizes of one history agree if their floors are the
same class.

**Rescans.** The village at r/μ 11 and 2Ns 3,000 (complete, to 50% and
from 1%) and the village's SLiM sweeps at 2Ns 1,000 that arose 3,000 and
12,000 generations ago, each with its null, at 100 and 200 haplotypes: 200
replicates per sweep and 500 per null, the replicates of Section 3.35 and
their continuation. Every setting scans the same replicates. The settings
are the default (`--maf 0.05`, which keeps loci from 5 copies at 100
haplotypes and from 10 at 200) and floors at h = 1, 2 and 4, that is at
⌈√(2mh)⌉ copies: 15, 20 and 29 at 100 haplotypes and 20, 29 and 40 at 200.
A floor of c copies is passed as `--maf (c − 0.5) / m`. Each floor is also
applied as a screen: the default scan's loci under the floor are dropped
after scoring, in the null and in the sweep, before the bins are fitted.
The two differ in that `--maf` also takes the sites out of the haplotypes
the remaining loci are scored on. Power is at 1% FPR, a replicate's score
the largest \|z\| within a quarter of the reach of the site (15 kb in the
msprime regions, 6 kb in the SLiM regions), with the bins and the
threshold from the same history's null under the same setting.
Differences are paired by replicate, and their 95% intervals come from
2,000 bootstrap rounds as in Section 3.41. For every locus of the default
scans, in the nulls and the sweeps, the individuals observed to be
homozygous for the minor allele were counted from the simulated genotypes.
Two further forms use that number on the default scan, again after
scoring. "Pairs left out" drops the loci under h = 2 for which two or more
individuals are homozygous for the minor allele. "Classes apart" keeps
every locus and normalises the loci in frequency bins times the classes 0,
1, 2, 3 and 4 or more of that number. The default's scores
equal the stored ones of Section 3.35 for the 2,800 replicates both hold.

**Real panels.** The chicken panel and YRI chromosome 22 of Section 2.4
with `--unphased --ihs --nsl`, at the default and at the three floors (14,
20 and 28 copies of 98 haplotypes, 22, 31 and 44 of 240), normalised with
the defaults and cut into 100 kb windows. The observed minor homozygotes
were counted on chicken chromosome 1 and on YRI chromosome 22, leaving out
rows at a repeated position.

**Rule and predictions.** The limit of 1.2 and the predictions were fixed
before any run. The classing by h and its floor of 2 were chosen after the
nulls had been measured and before the rescans. P1: the tail ends at a
count, so every null's floor is the class 15–19 or 20–29 at 98, 100 and
200 haplotypes alike, and the phased statistics' 99.99% quantile stays
between 3.5 and 4.6 in every class from 10 copies up. P2: a floor as
`--maf` gains within 0.10 of what the screen gains. P3: the floor at h = 2
raises the power of an unphased statistic by at least 0.10 on at least one
sweep, with an interval that excludes 0, and lowers it by more than 0.05 on
none. P4: the same floor costs phased iHS power on the sweep that arose
12,000 generations ago. P5: on the chicken panel the floor at h = 2 leaves
out more than a third of the scored loci, on YRI more than a tenth. Five
more were fixed after Tables 105–116 and before the two further forms were
evaluated. P6: pairs left out gains within 0.10 of the screen at h = 2 for
both unphased statistics on every sweep. P7: it keeps at least 90% of the
default's loci. P8: on the complete sweep at 100 haplotypes it is at most
0.05 behind the screen. P9: classes apart is within 0.10 of pairs left out
on every sweep. P10: neither form moves phased iHS or nSL by more than
0.05.

*Table 105. Ratio of the unphased 99.99% quantile of neutral \|z\| to the
phased partner's, by the expected minor homozygotes h: the median over 33
nulls, with the lowest and highest.*

| statistic | hap. | h < 0.5 | 0.5–1 | 1–2 | 2–4 | 4–8 | 8+ |
|---|---|---|---|---|---|---|---|
| unphased iHS | 100 | 2.32 [1.21, 2.72] | 1.86 [1.52, 2.56] | 1.30 [1.16, 1.45] | 1.02 [0.90, 1.18] | 0.85 [0.77, 0.96] | 0.71 [0.59, 0.77] |
| unphased iHS | 200 | 2.73 [1.99, 3.22] | 1.98 [1.65, 2.37] | 1.35 [1.08, 1.52] | 1.10 [0.87, 1.26] | 0.99 [0.80, 1.09] | 0.84 [0.67, 0.93] |
| unphased nSL | 100 | 1.77 [1.40, 2.28] | 1.76 [1.44, 2.15] | 1.22 [1.05, 1.65] | 0.97 [0.81, 1.26] | 0.82 [0.75, 1.04] | 0.69 [0.58, 0.75] |
| unphased nSL | 200 | 2.24 [1.71, 2.74] | 1.83 [1.44, 2.50] | 1.25 [1.02, 1.69] | 1.00 [0.81, 1.30] | 0.96 [0.88, 1.10] | 0.87 [0.74, 0.96] |

*Table 106. The same ratio by the minor allele's count, medians over 33
nulls.*

| statistic | hap. | 10–14 | 15–19 | 20–29 | 30–49 | 50+ |
|---|---|---|---|---|---|---|
| unphased iHS | 100 | 1.86 | 1.30 | 1.02 | 0.81 | 0.67 |
| unphased iHS | 200 | 2.73 | 1.98 | 1.35 | 1.07 | 0.88 |
| unphased nSL | 100 | 1.76 | 1.22 | 0.98 | 0.77 | 0.63 |
| unphased nSL | 200 | 2.24 | 1.83 | 1.24 | 0.97 | 0.88 |

*Table 107. The same ratio by the minor allele's frequency, medians over
33 nulls. Frequencies below 0.1 are 5–9 copies at 100 haplotypes and 10–19
at 200.*

| statistic | hap. | 0.05–0.075 | 0.075–0.1 | 0.1–0.125 | 0.125–0.15 | 0.15–0.2 | 0.2–0.3 | 0.3+ |
|---|---|---|---|---|---|---|---|---|
| unphased iHS | 100 | 2.34 | 2.37 | 1.93 | 1.54 | 1.30 | 1.02 | 0.81 |
| unphased iHS | 200 | 2.73 | 1.98 | 1.41 | 1.20 | 1.07 | 0.98 | 0.82 |
| unphased nSL | 100 | 1.58 | 1.91 | 1.80 | 1.51 | 1.22 | 0.98 | 0.77 |
| unphased nSL | 200 | 2.24 | 1.83 | 1.27 | 1.09 | 1.01 | 0.96 | 0.85 |

*Table 108. Histories, of 33, whose floors at 100 and 200 haplotypes are
the same class, by the way the loci are classed and by the limit on the
ratio.*

| classed by | statistic | 1.1 | 1.2 | 1.3 | 1.4 | 1.5 |
|---|---|---|---|---|---|---|
| count | unphased iHS | 4 | 3 | 3 | 0 | 0 |
| count | unphased nSL | 5 | 2 | 0 | 2 | 2 |
| frequency | unphased iHS | 12 | 5 | 4 | 1 | 1 |
| frequency | unphased nSL | 3 | 3 | 1 | 0 | 1 |
| h | unphased iHS | 21 | 25 | 22 | 26 | 32 |
| h | unphased nSL | 28 | 23 | 31 | 28 | 24 |

*Table 109. The eight nulls at 98 haplotypes: the ratio by the minor
allele's count, and the floor.*

| null | statistic | 5–9 | 10–14 | 15–19 | 20–29 | 30–49 | floor |
|---|---|---|---|---|---|---|---|
| flock, r/μ 11 | unphased iHS | 1.70 | 1.51 | 0.74 | 0.73 | 0.79 | 15–19 |
|  | unphased nSL | 1.03 | 0.87 | 0.63 | 0.76 | 0.86 | 5–9 |
| village, line layout, r/μ 11 | unphased iHS | 2.30 | 1.77 | 1.29 | 1.07 | 0.85 | 20–29 |
|  | unphased nSL | 1.51 | 1.58 | 1.12 | 0.89 | 0.77 | 15–19 |
| line of 200, r/μ 11 | unphased iHS | 1.79 | 1.20 | 0.87 | 0.77 | 0.80 | 10–14 |
|  | unphased nSL | 1.32 | 0.96 | 0.70 | 0.80 | 0.88 | 10–14 |
| constant 459,424, r/μ 11 | unphased iHS | 1.92 | 1.68 | 1.36 | 1.12 | 0.82 | 20–29 |
|  | unphased nSL | 2.15 | 1.96 | 1.39 | 1.11 | 0.77 | 20–29 |
| flock, r/μ 52 | unphased iHS | 1.58 | 1.40 | 0.84 | 0.72 | 0.73 | 15–19 |
|  | unphased nSL | 0.95 | 0.85 | 0.61 | 0.72 | 0.85 | 5–9 |
| village, line layout, r/μ 52 | unphased iHS | 1.68 | 1.59 | 1.37 | 1.10 | 0.78 | 20–29 |
|  | unphased nSL | 2.18 | 2.07 | 1.46 | 1.15 | 0.75 | 20–29 |
| line of 200, r/μ 52 | unphased iHS | 1.50 | 1.33 | 0.98 | 0.77 | 0.78 | 15–19 |
|  | unphased nSL | 1.26 | 0.94 | 0.71 | 0.77 | 0.85 | 10–14 |
| constant 459,424, r/μ 52 | unphased iHS | 1.27 | 1.40 | 1.27 | 0.98 | 0.71 | 20–29 |
|  | unphased nSL | 1.91 | 1.98 | 1.49 | 1.11 | 0.74 | 20–29 |

*Table 110. Power at 1% FPR within a quarter of a reach: the default, the
differences of the three floors as `--maf` (h = 2 with its 95% interval),
and of the screen at h = 2. The sweeps of the SLiM village are named by
the generations since the allele arose.*

| history, hap. | sweep | statistic | default | h 1 | h 2 | h 4 | screen, h 2 |
|---|---|---|---|---|---|---|---|
| village, 100 | complete | unphased iHS | 0.17 | -0.09 | -0.05 [-0.17, +0.09] | -0.12 | +0.17 [+0.02, +0.49] |
|  |  | unphased nSL | 0.10 | -0.01 | +0.01 [-0.11, +0.12] | -0.06 | +0.42 [+0.34, +0.64] |
|  |  | iHS | 1.00 | -0.04 | -0.26 [-0.33, -0.19] | -0.80 | -0.07 [-0.12, -0.03] |
|  |  | nSL | 1.00 | -0.01 | -0.10 [-0.15, -0.05] | -0.48 | -0.06 [-0.09, -0.03] |
|  | to 50% | unphased iHS | 0.01 | +0.41 | +0.62 [+0.38, +0.85] | +0.80 | +0.74 [+0.58, +0.93] |
|  |  | unphased nSL | 0.01 | +0.55 | +0.75 [+0.57, +0.87] | +0.81 | +0.83 [+0.79, +0.94] |
|  |  | iHS | 1.00 | +0.00 | +0.00 [+0.00, +0.00] | +0.00 | +0.00 [+0.00, +0.00] |
|  |  | nSL | 1.00 | +0.00 | +0.00 [+0.00, +0.00] | +0.00 | +0.00 [+0.00, +0.00] |
|  | from 1% | unphased iHS | 0.02 | +0.01 | +0.01 [-0.03, +0.06] | +0.02 | +0.01 [-0.03, +0.07] |
|  |  | unphased nSL | 0.02 | +0.06 | +0.00 [-0.03, +0.07] | +0.01 | -0.01 [-0.03, +0.07] |
|  |  | iHS | 0.06 | +0.06 | +0.03 [-0.01, +0.16] | +0.12 | +0.03 [-0.03, +0.13] |
|  |  | nSL | 0.03 | +0.06 | +0.10 [+0.02, +0.17] | +0.15 | +0.02 [-0.03, +0.07] |
| village, 200 | complete | unphased iHS | 0.01 | +0.38 | +0.68 [+0.20, +0.79] | +0.49 | +0.69 [+0.41, +0.81] |
|  |  | unphased nSL | 0.02 | +0.59 | +0.70 [+0.54, +0.79] | +0.55 | +0.74 [+0.62, +0.83] |
|  |  | iHS | 1.00 | +0.00 | -0.04 [-0.07, -0.02] | -0.23 | -0.01 [-0.02, +0.00] |
|  |  | nSL | 1.00 | +0.00 | -0.01 [-0.04, +0.00] | -0.10 | -0.01 [-0.02, +0.00] |
|  | to 50% | unphased iHS | 0.01 | +0.51 | +0.94 [+0.48, +0.99] | +0.96 | +0.92 [+0.59, +0.97] |
|  |  | unphased nSL | 0.00 | +0.94 | +0.98 [+0.95, +1.00] | +1.00 | +0.99 [+0.95, +1.00] |
|  |  | iHS | 1.00 | +0.00 | +0.00 [+0.00, +0.00] | +0.00 | +0.00 [+0.00, +0.00] |
|  |  | nSL | 1.00 | +0.00 | +0.00 [+0.00, +0.00] | +0.00 | +0.00 [+0.00, +0.00] |
|  | from 1% | unphased iHS | 0.02 | +0.01 | +0.01 [-0.04, +0.06] | +0.04 | -0.01 [-0.05, +0.04] |
|  |  | unphased nSL | 0.04 | -0.01 | +0.01 [-0.04, +0.07] | +0.06 | -0.01 [-0.04, +0.04] |
|  |  | iHS | 0.07 | +0.01 | +0.04 [-0.01, +0.14] | +0.14 | +0.02 [+0.00, +0.07] |
|  |  | nSL | 0.01 | +0.03 | +0.06 [+0.00, +0.14] | +0.09 | +0.02 [-0.01, +0.05] |
| village, SLiM, 100 | 3,000 gen. | unphased iHS | 0.01 | +0.03 | +0.02 [+0.00, +0.07] | +0.04 | +0.03 [-0.01, +0.07] |
|  |  | unphased nSL | 0.01 | +0.03 | +0.03 [-0.01, +0.07] | +0.07 | +0.01 [-0.02, +0.05] |
|  |  | iHS | 0.24 | -0.04 | -0.03 [-0.08, +0.08] | -0.04 | -0.04 [-0.05, +0.03] |
|  |  | nSL | 0.07 | +0.10 | +0.14 [+0.07, +0.22] | +0.20 | +0.04 [-0.02, +0.15] |
|  | 12,000 gen. | unphased iHS | 0.00 | +0.00 | +0.01 [+0.00, +0.07] | +0.01 | +0.05 [+0.00, +0.11] |
|  |  | unphased nSL | 0.00 | +0.01 | +0.01 [-0.01, +0.04] | +0.01 | +0.05 [+0.01, +0.09] |
|  |  | iHS | 0.80 | -0.58 | -0.69 [-0.77, -0.48] | -0.80 | -0.40 [-0.45, -0.28] |
|  |  | nSL | 0.75 | -0.40 | -0.56 [-0.68, -0.47] | -0.72 | -0.35 [-0.46, -0.20] |
| village, SLiM, 200 | 3,000 gen. | unphased iHS | 0.01 | +0.03 | +0.06 [+0.01, +0.09] | +0.08 | +0.08 [+0.02, +0.12] |
|  |  | unphased nSL | 0.01 | +0.02 | +0.09 [+0.03, +0.14] | +0.10 | +0.07 [+0.02, +0.14] |
|  |  | iHS | 0.22 | +0.04 | +0.03 [-0.07, +0.09] | +0.01 | +0.01 [-0.07, +0.07] |
|  |  | nSL | 0.18 | -0.01 | +0.03 [-0.03, +0.11] | +0.06 | +0.01 [-0.05, +0.06] |
|  | 12,000 gen. | unphased iHS | 0.00 | +0.03 | +0.13 [+0.07, +0.18] | +0.07 | +0.21 [+0.12, +0.28] |
|  |  | unphased nSL | 0.00 | +0.08 | +0.18 [+0.11, +0.24] | +0.14 | +0.21 [+0.12, +0.29] |
|  |  | iHS | 0.84 | -0.19 | -0.47 [-0.54, -0.30] | -0.74 | -0.23 [-0.30, -0.12] |
|  |  | nSL | 0.89 | -0.23 | -0.42 [-0.52, -0.27] | -0.60 | -0.18 [-0.28, -0.12] |

*Table 111. The 1% thresholds of Tables 110 and 117: the 99% quantile of
the nulls' largest \|z\| within a quarter of a reach.*

| history, hap. | statistic | default | h 1 | h 2 | h 4 | screen, h 2 | pairs out | classes |
|---|---|---|---|---|---|---|---|---|
| village, 100 | unphased iHS | 8.39 | 4.37 | 4.11 | 3.83 | 3.70 | 5.24 | 5.04 |
|  | unphased nSL | 6.10 | 4.04 | 3.94 | 3.82 | 3.30 | 5.00 | 5.24 |
|  | iHS | 4.06 | 4.01 | 4.11 | 4.11 | 3.89 | 4.06 | 4.06 |
|  | nSL | 4.25 | 3.94 | 3.86 | 3.90 | 3.80 | 4.25 | 4.25 |
| village, 200 | unphased iHS | 9.18 | 4.72 | 4.10 | 3.98 | 4.00 | 4.90 | 5.45 |
|  | unphased nSL | 6.65 | 4.20 | 4.00 | 4.06 | 3.76 | 6.26 | 6.56 |
|  | iHS | 3.99 | 4.06 | 4.02 | 3.83 | 3.90 | 3.98 | 3.98 |
|  | nSL | 4.16 | 4.11 | 4.02 | 4.05 | 3.96 | 4.16 | 4.15 |
| village, SLiM, 100 | unphased iHS | 8.35 | 3.99 | 3.70 | 3.42 | 3.21 | 4.73 | 5.24 |
|  | unphased nSL | 5.78 | 3.77 | 3.45 | 3.21 | 3.06 | 4.58 | 4.91 |
|  | iHS | 3.72 | 4.03 | 3.82 | 4.13 | 3.68 | 3.72 | 3.71 |
|  | nSL | 4.20 | 4.07 | 3.82 | 3.58 | 3.94 | 4.20 | 4.20 |
| village, SLiM, 200 | unphased iHS | 8.82 | 4.12 | 3.66 | 3.69 | 3.40 | 4.94 | 5.23 |
|  | unphased nSL | 6.29 | 4.05 | 3.66 | 3.81 | 3.46 | 5.88 | 6.03 |
|  | iHS | 3.84 | 3.72 | 3.72 | 3.74 | 3.72 | 3.72 | 3.80 |
|  | nSL | 3.78 | 3.93 | 3.84 | 3.66 | 3.59 | 3.68 | 3.75 |

*Table 112. Unphased iHS loci per replicate within a quarter of a reach,
by default and with each floor as `--maf`, and the share of replicates
without a locus there.*

| history, hap. | cell | loci, default | h 1 | h 2 | h 4 | empty, default | h 1 | h 2 | h 4 |
|---|---|---|---|---|---|---|---|---|---|
| village, 100 | null | 306 | 188 | 148 | 93 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | complete | 125 | 45 | 30 | 14 | 0.00 | 0.00 | 0.01 | 0.15 |
|  | to 50% | 260 | 142 | 110 | 71 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | from 1% | 282 | 183 | 147 | 96 | 0.00 | 0.00 | 0.00 | 0.00 |
| village, 200 | null | 302 | 236 | 190 | 146 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | complete | 120 | 68 | 44 | 27 | 0.00 | 0.00 | 0.00 | 0.04 |
|  | to 50% | 258 | 185 | 144 | 109 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | from 1% | 283 | 227 | 187 | 147 | 0.00 | 0.00 | 0.00 | 0.00 |
| village, SLiM, 100 | null | 117 | 72 | 57 | 36 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | 3,000 gen. | 115 | 71 | 57 | 36 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | 12,000 gen. | 38 | 14 | 9 | 5 | 0.00 | 0.07 | 0.17 | 0.42 |
| village, SLiM, 200 | null | 117 | 91 | 73 | 57 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | 3,000 gen. | 116 | 89 | 72 | 56 | 0.00 | 0.00 | 0.00 | 0.00 |
|  | 12,000 gen. | 36 | 21 | 14 | 9 | 0.01 | 0.04 | 0.10 | 0.23 |

*Table 113. The nulls' default scans by the number of individuals observed
to be homozygous for the minor allele: the share of the unphased iHS loci,
the ratio of Table 105, and the share of unphased iHS loci with
\|z\| ≥ 4 (0.006% under a standard normal).*

| null, hap. | | 0 | 1 | 2 | 3 | 4 | 5–7 | 8+ |
|---|---|---|---|---|---|---|---|---|
| village, 100 | loci | 29% | 18% | 11% | 8% | 6% | 13% | 15% |
| | ratio, unphased iHS | 1.05 | 1.29 | 2.73 | 1.74 | 0.98 | 0.85 | 0.82 |
| | ratio, unphased nSL | 0.90 | 0.90 | 1.76 | 1.32 | 0.91 | 0.81 | 0.77 |
| | \|z\| ≥ 4, unphased iHS | 0.01% | 0.06% | 2.77% | 0.20% | 0.01% | 0.00% | 0.00% |
| village, 200 | loci | 17% | 15% | 10% | 7% | 6% | 12% | 33% |
| | ratio, unphased iHS | 0.86 | 0.69 | 2.82 | 1.88 | 1.17 | 0.98 | 0.90 |
| | ratio, unphased nSL | 1.19 | 1.10 | 1.87 | 1.49 | 0.96 | 0.95 | 0.92 |
| | \|z\| ≥ 4, unphased iHS | 0.00% | 0.00% | 2.86% | 0.30% | 0.02% | 0.00% | 0.00% |
| village, SLiM, 100 | loci | 29% | 18% | 11% | 8% | 6% | 13% | 15% |
| | ratio, unphased iHS | 1.06 | 1.39 | 2.58 | 1.77 | 0.84 | 0.79 | 0.75 |
| | ratio, unphased nSL | 0.91 | 0.91 | 1.69 | 1.29 | 0.80 | 0.75 | 0.73 |
| | \|z\| ≥ 4, unphased iHS | 0.02% | 0.07% | 2.72% | 0.17% | 0.00% | 0.00% | 0.00% |
| village, SLiM, 200 | loci | 17% | 15% | 10% | 7% | 6% | 12% | 33% |
| | ratio, unphased iHS | 0.86 | 0.72 | 3.10 | 1.95 | 1.05 | 0.97 | 0.94 |
| | ratio, unphased nSL | 1.18 | 1.08 | 2.06 | 1.63 | 0.96 | 0.96 | 0.94 |
| | \|z\| ≥ 4, unphased iHS | 0.00% | 0.00% | 2.77% | 0.28% | 0.00% | 0.00% | 0.00% |

*Table 114. The loci of Table 113 apart by the expected homozygotes: those
under h = 2 and those from it up, each statistic still normalised over all
its loci. Per number of observed minor homozygotes: the share of that
part's unphased iHS loci, the ratio for unphased iHS, and the share of
those loci with \|z\| ≥ 4.*

| null, hap. | part | | 0 | 1 | 2 | 3 | 4 | 5–7 | 8+ |
|---|---|---|---|---|---|---|---|---|---|
| village, 100 | h < 2 | loci | 55% | 30% | 11% | 3% | 1% | 0% | 0% |
| | | ratio | 1.05 | 1.31 | 3.04 | 2.17 | 1.57 | 0.86 | – |
| | | \|z\| ≥ 4 | 0.01% | 0.07% | 5.27% | 0.95% | 0.19% | 0.00% | – |
|  | h ≥ 2 | loci | 1% | 6% | 11% | 13% | 12% | 27% | 30% |
| | | ratio | 0.61 | 0.65 | 1.11 | 0.91 | 0.80 | 0.85 | 0.82 |
| | | \|z\| ≥ 4 | 0.00% | 0.00% | 0.02% | 0.00% | 0.00% | 0.00% | 0.00% |
| village, 200 | h < 2 | loci | 45% | 34% | 15% | 5% | 1% | 0% | 0% |
| | | ratio | 0.86 | 0.66 | 3.05 | 2.21 | 1.33 | 0.96 | – |
| | | \|z\| ≥ 4 | 0.00% | 0.00% | 5.11% | 1.12% | 0.15% | 0.00% | – |
|  | h ≥ 2 | loci | 1% | 4% | 7% | 9% | 8% | 19% | 52% |
| | | ratio | 0.73 | 0.73 | 1.21 | 1.06 | 0.99 | 0.98 | 0.90 |
| | | \|z\| ≥ 4 | 0.00% | 0.00% | 0.03% | 0.01% | 0.01% | 0.00% | 0.00% |
| village, SLiM, 100 | h < 2 | loci | 55% | 30% | 11% | 3% | 1% | 0% | 0% |
| | | ratio | 1.06 | 1.41 | 2.63 | 2.18 | 1.17 | – | – |
| | | \|z\| ≥ 4 | 0.02% | 0.09% | 5.16% | 0.80% | 0.08% | – | – |
|  | h ≥ 2 | loci | 1% | 6% | 11% | 13% | 12% | 27% | 31% |
| | | ratio | 0.56 | 0.65 | 1.07 | 0.89 | 0.78 | 0.80 | 0.75 |
| | | \|z\| ≥ 4 | 0.00% | 0.00% | 0.02% | 0.00% | 0.00% | 0.00% | 0.00% |
| village, SLiM, 200 | h < 2 | loci | 45% | 34% | 15% | 5% | 1% | 0% | 0% |
| | | ratio | 0.86 | 0.72 | 3.11 | 2.37 | 1.33 | 1.14 | – |
| | | \|z\| ≥ 4 | 0.00% | 0.00% | 4.91% | 1.07% | 0.05% | 0.00% | – |
|  | h ≥ 2 | loci | 1% | 4% | 7% | 9% | 8% | 19% | 52% |
| | | ratio | 0.69 | 0.70 | 1.24 | 0.93 | 0.90 | 0.96 | 0.94 |
| | | \|z\| ≥ 4 | 0.00% | 0.00% | 0.04% | 0.00% | 0.00% | 0.00% | 0.00% |

*Table 115. The real panels, unphased: the smallest count kept, the scored
loci, the default's loci under the floor, the share of loci with \|z\| of
at least 2, 3 and 4 (0.0455, 0.0027 and 0.00006 under a standard normal),
the rank correlation with the default's scores over the loci both score,
and the default's top 1% windows that are in the top 1% and the top 5%.*

| panel | from | stat. | loci | under | ≥ 2 | ≥ 3 | ≥ 4 | Spearman | in 1% | in 5% |
|---|---|---|---|---|---|---|---|---|---|---|
| chicken | 5 | iHS | 11,259,450 | – | 0.0318 | 0.0048 | 0.00120 | 1.000 | 110/110 | 110/110 |
|  | 5 | nSL | 11,257,899 | – | 0.0323 | 0.0028 | 0.00046 | 1.000 | 110/110 | 110/110 |
|  | 14 | iHS | 8,228,421 | 3,017,049 | 0.0260 | 0.0011 | 0.00004 | 0.963 | 58/110 | 79/110 |
|  | 14 | nSL | 8,227,818 | 3,016,065 | 0.0262 | 0.0002 | 0.00000 | 0.971 | 52/110 | 77/110 |
|  | 20 | iHS | 6,554,082 | 4,680,712 | 0.0188 | 0.0001 | 0.00000 | 0.933 | 46/110 | 63/110 |
|  | 20 | nSL | 6,554,011 | 4,679,395 | 0.0240 | 0.0001 | 0.00000 | 0.944 | 40/110 | 55/110 |
|  | 28 | iHS | 4,597,872 | 6,614,337 | 0.0246 | 0.0001 | 0.00000 | 0.867 | 26/110 | 38/110 |
|  | 28 | nSL | 4,601,353 | 6,612,774 | 0.0342 | 0.0004 | 0.00000 | 0.885 | 19/110 | 30/110 |
| YRI | 12 | iHS | 125,445 | – | 0.0421 | 0.0104 | 0.00441 | 1.000 | 10/10 | 10/10 |
|  | 12 | nSL | 125,295 | – | 0.0414 | 0.0085 | 0.00227 | 1.000 | 10/10 | 10/10 |
|  | 22 | iHS | 91,062 | 34,370 | 0.0401 | 0.0021 | 0.00014 | 0.929 | 5/10 | 6/10 |
|  | 22 | nSL | 90,858 | 34,302 | 0.0388 | 0.0011 | 0.00000 | 0.928 | 3/10 | 5/10 |
|  | 31 | iHS | 71,664 | 53,737 | 0.0361 | 0.0009 | 0.00001 | 0.883 | 2/10 | 3/10 |
|  | 31 | nSL | 71,471 | 53,651 | 0.0352 | 0.0007 | 0.00000 | 0.883 | 4/10 | 5/10 |
|  | 44 | iHS | 53,680 | 71,668 | 0.0437 | 0.0017 | 0.00002 | 0.812 | 2/10 | 3/10 |
|  | 44 | nSL | 53,474 | 71,549 | 0.0488 | 0.0022 | 0.00000 | 0.820 | 2/10 | 2/10 |

*Table 116. Individuals observed to be homozygous for the minor allele,
per locus, by the allele's count: the median with the 10% and 90%
quantiles, beside the Hardy–Weinberg expectation at the class's lowest
count. Chicken chromosome 1 (2,365,767 loci, 49 birds) and YRI chromosome
22 (902,666 loci, 120 individuals).*

| copies | chicken, loci | observed | expected | YRI, loci | observed | expected |
|---|---|---|---|---|---|---|
| 5–9 | 405,908 | 0 (0–1) | 0.13 | 44,135 | 0 (0–0) | 0.05 |
| 10–14 | 308,028 | 1 (0–2) | 0.51 | 23,578 | 0 (0–1) | 0.21 |
| 15–19 | 260,588 | 1 (0–3) | 1.15 | 16,322 | 0 (0–1) | 0.47 |
| 20–29 | 462,996 | 3 (1–5) | 2.04 | 23,012 | 1 (0–2) | 0.83 |
| 30–49 | 778,301 | 7 (4–11) | 4.59 | 25,945 | 3 (1–6) | 1.88 |
| 50+ | – | – | 12.76 | 47,506 | 13 (5–26) | 5.21 |

*Table 117. Power at 1% FPR within a quarter of a reach for the two forms
that use the observed minor homozygotes: the default, the differences of
`--maf` and of the screen at h = 2 from Table 110, and the differences of
pairs left out and of classes apart, with their 95% intervals.*

| history, hap. | sweep | statistic | default | `--maf` | screen | pairs out | classes apart |
|---|---|---|---|---|---|---|---|
| village, 100 | complete | unphased iHS | 0.17 | -0.05 | +0.17 | +0.81 [+0.70, +0.86] | +0.82 [+0.71, +0.88] |
|  |  | unphased nSL | 0.10 | +0.01 | +0.42 | +0.82 [+0.72, +0.92] | +0.82 [+0.72, +0.91] |
|  | to 50% | unphased iHS | 0.01 | +0.62 | +0.74 | +0.71 [+0.56, +0.81] | +0.85 [+0.77, +0.91] |
|  |  | unphased nSL | 0.01 | +0.75 | +0.83 | +0.57 [+0.47, +0.70] | +0.56 [+0.46, +0.67] |
|  | from 1% | unphased iHS | 0.02 | +0.01 | +0.01 | +0.01 [-0.03, +0.05] | +0.01 [-0.03, +0.06] |
|  |  | unphased nSL | 0.02 | +0.00 | -0.01 | +0.03 [-0.00, +0.12] | +0.06 [+0.01, +0.11] |
| village, 200 | complete | unphased iHS | 0.01 | +0.68 | +0.69 | +0.99 [+0.95, +1.00] | +0.99 [+0.94, +1.00] |
|  |  | unphased nSL | 0.02 | +0.70 | +0.74 | +0.82 [+0.72, +0.88] | +0.80 [+0.68, +0.87] |
|  | to 50% | unphased iHS | 0.01 | +0.94 | +0.92 | +0.80 [+0.73, +0.87] | +0.73 [+0.66, +0.86] |
|  |  | unphased nSL | 0.00 | +0.98 | +0.99 | +0.27 [+0.17, +0.36] | +0.28 [+0.20, +0.38] |
|  | from 1% | unphased iHS | 0.02 | +0.01 | -0.01 | -0.01 [-0.05, +0.02] | -0.01 [-0.05, +0.03] |
|  |  | unphased nSL | 0.04 | +0.01 | -0.01 | +0.03 [-0.02, +0.07] | +0.01 [-0.04, +0.06] |
| village, SLiM, 100 | 3,000 gen. | unphased iHS | 0.01 | +0.02 | +0.03 | +0.00 [-0.01, +0.02] | -0.01 [-0.01, +0.01] |
|  |  | unphased nSL | 0.01 | +0.03 | +0.01 | +0.03 [-0.01, +0.06] | +0.03 [-0.00, +0.07] |
|  | 12,000 gen. | unphased iHS | 0.00 | +0.01 | +0.05 | +0.42 [+0.27, +0.56] | +0.31 [+0.22, +0.53] |
|  |  | unphased nSL | 0.00 | +0.01 | +0.05 | +0.20 [+0.12, +0.25] | +0.14 [+0.08, +0.21] |
| village, SLiM, 200 | 3,000 gen. | unphased iHS | 0.01 | +0.06 | +0.08 | +0.01 [-0.02, +0.04] | +0.01 [-0.02, +0.03] |
|  |  | unphased nSL | 0.01 | +0.09 | +0.07 | +0.01 [-0.01, +0.04] | +0.02 [-0.01, +0.05] |
|  | 12,000 gen. | unphased iHS | 0.00 | +0.13 | +0.21 | +0.41 [+0.18, +0.55] | +0.40 [+0.14, +0.52] |
|  |  | unphased nSL | 0.00 | +0.18 | +0.21 | +0.02 [+0.00, +0.07] | +0.01 [+0.00, +0.04] |

- **The tail ends at a number of expected homozygotes, not at a count or
  a frequency.** By count, the median ratio falls to 1.02 and 0.98 in the
  class 20–29 at 100 haplotypes and is still 1.35 and 1.24 there at 200
  (Table 106). By frequency it is 1.30 and 1.22 at 0.15–0.2 with 100
  haplotypes and 1.07 and 1.01 with 200 (Table 107). By h the medians
  of the two sizes differ by at most 0.12 in the classes from 0.5 to 4:
  they are 1.8–2.0 at 0.5–1, 1.2–1.4 at 1–2 and 1.0–1.1 at 2–4. Below
  0.5 they are 1.8–2.7 and differ by up to 0.47 (Table 105). At
  the limit of 1.2 the two sizes have the same floor class in 48 of the 66
  pairs of history and statistic by h, in 8 by frequency and in 5 by
  count. That order holds at every limit from 1.1 to 1.5, while the
  numbers by h move between 21 and 32 of 33 (Table 108). The floor by h is
  the class 2–4 in 90 of the 132 nulls and statistics, 1–2 in 33 and 4–8
  in 9. A floor of h = 2 is a count of 2 √m and a frequency of 2 / √m:
  0.20 at 100 haplotypes and 0.14 at 200. It lies above the default
  `--maf` of 0.05 for panels of fewer than 1,600 haplotypes. The loci
  under it are 51–54% of the scored loci at 100 haplotypes and 37–40% at
  200.
- **The phased statistics have no such tail, though not all of their
  classes lie in the predicted band.** From 10 copies up, the 99.99%
  quantile of iHS is 3.26–5.66 and that of nSL 3.13–4.41 over the 66
  nulls. It lies outside 3.5–4.6 in 19 of 327 classes for iHS and in 13
  of 326 for nSL, and in 9 of 64 for the eight nulls at 98 haplotypes
  (3.37–5.82). The medians per class are 3.8–4.1 at every count.
- **In an inbred panel the tail ends lower.** In the nulls of the two
  large populations at 98 haplotypes the floor is 20–29 copies in seven of
  eight cases, as at 100 haplotypes. In the flock's nulls it is 15–19
  copies for unphased iHS, and the ratio of unphased nSL is at most 1.03
  in every class. In the line of 200 the floor is 10–14 or
  15–19 copies (Table 109).
- **The tail sits at loci with two or three individuals homozygous for
  the minor allele, and only where the allele is rare.** Classed by the
  homozygotes observed in the simulated genotypes, the ratio is 2.6–3.1
  for unphased iHS and 1.7–2.1 for unphased nSL at exactly two, 1.7–2.0
  and 1.3–1.6 at three, and 0.7–1.2 from four up. With none or one it is
  0.7–1.4 (Table 113). Under h = 2, loci with two such individuals have a
  ratio of 2.6–3.1 for unphased iHS and 4.9–5.3% of them have \|z\| ≥ 4.
  From h = 2 up, loci with two have a ratio of 1.1–1.2 and 0.02–0.04% of
  them have \|z\| ≥ 4 (Table 114). Under the floor, 85% of the loci at
  100 haplotypes and 78–79% at 200 have none or one. The loci under the floor
  with two or more are 8% of the scored loci at both sizes. A floor on the
  observed number alone is four in all four nulls and for both statistics,
  and 66% of the scored loci lie under it at 100 haplotypes and 49–50% at
  200.
- **A floor as `--maf` gives the unphased statistics power on sweeps that
  phased iHS finds easily.** By default their power is at most 0.17 and
  their 1% threshold 8.35–9.18 (iHS) and 5.78–6.65 (nSL), against
  3.72–4.25 for the phased statistics (Tables 110 and 111). With the
  floor at h = 2 the thresholds are 3.45–4.11. On the village's sweep to
  50%, power rises from 0.01 by 0.62 and 0.75 at 100 haplotypes and by
  0.94 and 0.98 at 200. On its complete sweep it rises by 0.68 and 0.70
  at 200 haplotypes. On the
  SLiM sweep that arose 12,000 generations ago it rises by 0.13 and 0.18
  at 200 haplotypes and by 0.01 at 100, and on the one that arose 3,000
  generations ago by 0.02–0.09. On the sweep from 1% no floor moves
  either statistic by more than 0.06.
- **On the complete sweep at 100 haplotypes the floor as `--maf` gains
  nothing and the screen does.** There `--maf` at h = 2 changes unphased
  iHS by −0.05 (10 of 200 replicates, interval −0.17 to +0.09) and
  unphased nSL by +0.01, while the screen gains 0.17 and 0.42. The two
  keep the same loci within a quarter of a reach, 30 per replicate against
  125 by default (Table 112), and differ in the scores: the null's
  threshold is 4.11 and 3.94 with `--maf` and 3.70 and 3.30 with the
  screen (Table 111). At half a reach `--maf` gains 0.11 and 0.32 on this
  sweep. The screen is ahead of `--maf` by more than 0.10 in 3 of the 20
  pairs of sweep and unphased statistic at h = 2, all three at 100
  haplotypes on the village's complete sweep and its sweep to 50%.
- **Leaving out only the pairs helps unphased iHS more than the floor on
  complete and old sweeps.** Pairs left out keeps 92% of the default's
  loci in every cell, where the floor keeps 48–49% at 100 haplotypes and
  62–63% at 200. For unphased iHS it gains 0.81 and 0.99 on the complete
  sweep at 100 and 200 haplotypes, against 0.17 and 0.69 for the screen
  and −0.05 and 0.68 for `--maf`, and 0.42 and 0.41 on the sweep that
  arose 12,000 generations ago, against 0.05 and 0.21 and 0.01 and 0.13.
  On the sweep to 50% it gains 0.71 and 0.80, against 0.74 and 0.92 for
  the screen (Table 117). Its threshold is 4.73–5.24, between the
  default's and the floor's (Table 111).
- **For unphased nSL it falls behind the floor on partial sweeps.** On the
  sweep to 50% pairs left out gains 0.57 at 100 haplotypes and 0.27 at
  200, where the screen gains 0.83 and 0.99, and on the sweep that arose
  12,000 generations ago 0.02 at 200 haplotypes, where the screen gains
  0.21. On the complete sweep it gains 0.82 at both sizes, against 0.42
  and 0.74. Its threshold at 200 haplotypes stays at 5.88–6.26, near the
  default's 6.29–6.65. There the loci under h = 2 without any minor
  homozygote also have a tail: 0.21–0.22% of them have \|z\| ≥ 4, against
  0.004–0.005% at 100 haplotypes.
- **Normalising the classes apart does about what leaving the pairs out
  does.** The two differ by more than 0.10 in 2 of the 20 pairs of sweep
  and unphased statistic: unphased iHS on the sweep to 50% at 100
  haplotypes (0.85 against 0.71) and on the sweep that arose 12,000
  generations ago at 100 (0.31 against 0.42).
- **Neither form changes the phased statistics.** Their power moves by at
  most 0.045, and their thresholds by at most 0.12.
- **A lower or higher floor is worse somewhere.** At h = 1 unphased iHS
  loses 0.09 on the complete sweep at 100 haplotypes, and the gains on the
  sweep to 50% are 0.41–0.94 against 0.62–0.98 at h = 2. At h = 4 the
  complete sweep loses 0.12 and 0.06 at 100 haplotypes and gains 0.49 and
  0.55 at 200, against 0.68 and 0.70 at h = 2. On that sweep 15% of the
  replicates at 100 haplotypes hold no locus within a quarter of a reach
  at h = 4 (Table 112).
- **The same floor costs the phased statistics power.** With `--maf` at
  h = 2, iHS loses 0.69 of its 0.80 and nSL 0.56 of its 0.75 on the
  sweep that arose 12,000 generations ago at 100 haplotypes, and 0.47 of
  0.84 and 0.42 of 0.89 at 200. There the loci within a quarter of a
  reach fall from 38 to 9 at 100 haplotypes, and 17% of the replicates
  have none. On the village's complete sweep iHS loses 0.26 and nSL 0.10
  at 100 haplotypes. Phased nSL gains 0.14 on the sweep that arose 3,000
  generations ago at 100 haplotypes, and 0.10 on the sweep from 1%.
- **On the real panels the floor at h = 2 leaves out 42% and 43% of the
  loci and removes the excess beyond \|z\| of 3.** The chicken panel keeps
  6.55 of 11.26 million loci and all 33 chromosomes keep at least 1,000.
  YRI keeps 71,664 of 125,445. The share of unphased iHS loci with
  \|z\| ≥ 4 falls from 0.0012 to below 0.00001 in the chicken panel and
  from 0.0044 to 0.00001 in YRI, where a standard normal has 0.00006. The
  share with \|z\| ≥ 2 falls from 0.032 to 0.019 and from 0.042 to 0.036,
  below the normal's 0.046 (Table 115). Of the default's top 1% windows,
  46 of 110 (iHS) and 40 of 110 (nSL) stay in the top 1% in the chicken
  panel, and 2 and 4 of 10 in YRI.
- **Both real panels hold more minor homozygotes than Hardy–Weinberg
  proportions give.** At 20–29 copies the median locus has 3 in the
  chicken panel, where 2.0 are expected at the class's lowest count, and 1
  in YRI, where 0.8 are expected (Table 116). At 10–14 copies a tenth of
  the chicken loci have two or more.
- **The predictions.** P1 fails in both parts: the floor's count rises
  with the panel size, and the phased quantiles leave the band in 5% of
  the classes. P2 fails on the village's sweeps at 100 haplotypes and
  holds in the other 17 pairs. P3 holds: the largest gain at h = 2 is 0.98
  (interval 0.95–1.00) and the largest loss 0.05. P4 and P5 hold. P6
  fails in both directions: pairs left out is ahead of the screen by more
  than 0.10 in 6 of the 20 pairs and behind it by more than 0.10 in 4. P7,
  P8 and P10 hold. P9 fails in 2 of 20 pairs.
- **What was not run.** No sweep was rescanned in the flock or in a line,
  so the power of a floor in an inbred panel is not measured. The two
  forms that use the observed homozygotes were applied after scoring only,
  not as a filter on the input, and not to the real panels. The floor of h = 2 was
  chosen on the nulls it is then tested on in Table 105, though not on the
  sweeps of Table 110. P3's rule compares 20 pairs of sweep and statistic
  per floor without a correction, and the quarter of a reach holds few
  loci after a complete sweep.

### 3.43 Density normalisation of iHH12 on human genomes

Section 3.13 tested iHH12 × √density on simulated regions and on the
chicken genome, where it removes the enrichment of the top windows in
sparse regions. This experiment repeated the chicken measurements on two
human panels. The 120 YRI and 122 CEU individuals of Section 2.4 were
scanned for iHH12 on each of the 22 autosomes with houki 1.2.0 at its
defaults, and `houki norm` normalised the 22 outputs of a panel together,
over all loci and with `--density-norm` at windows of ±100 kb, ±500 kb
(the default) and ±1 Mb. The chicken panel was scanned again with the same
build as a control.

Two measures were taken. The first is the ratio of houki's report: how
much more often a locus has z ≥ 2 in the sparsest tenth of the ranked
100 kb windows than in the others. It was computed from the window files,
and on YRI chromosome 22 it equals the 9.1 that the report prints. The
second is Table 26's: of the top
1% of 250 kb windows, ranked by their share of loci with z ≥ 2, the share
that lies in the sparsest 10% of windows. For the human panels the
pedigree map of Section 3.14 gives each 250 kb window a recombination
rate, the mean over its map positions. Windows with fewer than 20 of them
are left out, which keeps 9,671 of YRI's 10,928 windows and 9,668 of
CEU's 10,894.

*Table 118. The report's ratio in 100 kb windows, by normalisation: the
share of all loci with z ≥ 2, that share in the sparsest tenth of the
windows and in the others, and their ratio. YRI has 27,167 ranked
windows, CEU 27,049 and the chicken 10,300.*

| panel | normalisation | z ≥ 2 | sparsest tenth | others | ratio |
|---|---|---|---|---|---|
| YRI | all loci | 4.4% | 35.8% | 3.1% | 11.7 |
| | × √density, ±100 kb | 4.2% | 15.0% | 3.7% | 4.0 |
| | × √density, ±500 kb | 4.4% | 25.4% | 3.4% | 7.4 |
| | × √density, ±1 Mb | 4.4% | 28.6% | 3.3% | 8.6 |
| CEU | all loci | 3.9% | 26.8% | 3.1% | 8.7 |
| | × √density, ±100 kb | 3.9% | 5.4% | 3.9% | 1.4 |
| | × √density, ±500 kb | 4.0% | 15.0% | 3.6% | 4.1 |
| | × √density, ±1 Mb | 4.0% | 19.0% | 3.4% | 5.5 |
| chicken | all loci | 4.2% | 20.5% | 3.9% | 5.3 |
| | × √density, ±100 kb | 4.0% | 2.5% | 4.0% | 0.6 |
| | × √density, ±500 kb | 4.0% | 4.7% | 4.0% | 1.2 |
| | × √density, ±1 Mb | 4.1% | 6.3% | 4.0% | 1.6 |

*Table 119. The top 1% of 250 kb windows, as in Table 26: the share that
lies in the sparsest 10% of windows, the windows tied at the highest
score, the least-squares slope of ln iHH12 on ln density, and the share
in the sparsest 10% when that slope replaces the square root. The top 1%
are 109 windows in each human panel and 42 in the chicken.*

| panel | normalisation | sparsest 10% | tied | slope | with the slope |
|---|---|---|---|---|---|
| YRI | all loci | 0.83 | 119 | – | – |
| | × √density, ±100 kb | 0.39 | 32 | −0.94 | 0.03 |
| | × √density, ±500 kb | 0.58 | 43 | −0.99 | 0.28 |
| | × √density, ±1 Mb | 0.69 | 60 | −1.02 | 0.44 |
| CEU | all loci | 0.63 | 127 | – | – |
| | × √density, ±100 kb | 0.18 | 43 | −0.73 | 0.06 |
| | × √density, ±500 kb | 0.37 | 60 | −0.81 | 0.20 |
| | × √density, ±1 Mb | 0.45 | 75 | −0.86 | 0.36 |
| chicken | all loci | 0.45 | 45 | – | – |
| | × √density, ±100 kb | 0.05 | 13 | −0.46 | 0.07 |
| | × √density, ±500 kb | 0.10 | 15 | −0.42 | 0.05 |
| | × √density, ±1 Mb | 0.14 | 20 | −0.44 | 0.02 |

*Table 120. The top 1% of the 250 kb windows that have a recombination
rate (97 in each panel): the share in the sparsest 10% of those windows,
the share in the 10% with the lowest rate, the share in either, and the
median rate of the top windows in cM/Mb. The median over all windows is
0.73.*

| panel | normalisation | sparsest 10% | coldest 10% | either | rate |
|---|---|---|---|---|---|
| YRI | all loci | 0.79 | 0.77 | 0.94 | 0.057 |
| | × √density, ±100 kb | 0.41 | 0.61 | 0.74 | 0.085 |
| | × √density, ±500 kb | 0.60 | 0.72 | 0.86 | 0.066 |
| | × √density, ±1 Mb | 0.67 | 0.72 | 0.88 | 0.065 |
| CEU | all loci | 0.63 | 0.63 | 0.82 | 0.070 |
| | × √density, ±100 kb | 0.19 | 0.61 | 0.66 | 0.089 |
| | × √density, ±500 kb | 0.39 | 0.62 | 0.75 | 0.084 |
| | × √density, ±1 Mb | 0.46 | 0.61 | 0.77 | 0.089 |

- **The chicken control reproduces Section 3.13.** The share of the top
  windows in the sparsest 10% falls from 0.45 to 0.10, the tied windows
  from 45 to 15 and the slope is −0.42, as in Table 26, and the report's
  ratio falls from 5.3 to 1.2 (Tables 118 and 119).
- **On the human panels the correction removes part of the excess.** At
  the default window the report's ratio falls from 11.7 to 7.4 in YRI and
  from 8.7 to 4.1 in CEU, and the share of the top windows in the
  sparsest 10% from 0.83 to 0.58 and from 0.63 to 0.37, where no relation
  would give 0.10. A locus in the sparsest tenth of the 100 kb windows
  still has z ≥ 2 in 25.4% and 15.0% of cases, against 3.4% and 3.6%
  elsewhere.
- **A narrower window removes more.** At ±100 kb the ratio is 4.0 in YRI
  and 1.4 in CEU, and at ±1 Mb 8.6 and 5.5. In Section 3.13 a window of
  ±100 kb cost power on sweeps at ordinary density (Table 25). That was
  not measured here.
- **iHH12 falls faster with the density than a square root.** The slope
  of ln iHH12 on ln density is −0.94 to −1.02 in YRI and −0.73 to −0.86
  in CEU, against −0.42 to −0.46 in the chicken. With the fitted slope in
  place of the square root, 0.28 and 0.20 of the top windows are still in
  the sparsest 10% at ±500 kb, and 0.03 and 0.06 at ±100 kb.
- **Most of the human top windows are windows of low recombination, and
  the correction leaves them at the top.** Over all loci, 0.77 of YRI's
  and 0.63 of CEU's top windows lie in the tenth of the windows with the
  lowest rate, and their median rate is 0.057 and 0.070 cM/Mb against 0.73
  over all windows. With the correction at ±500 kb the shares are 0.72
  and 0.62, and at ±100 kb 0.61 in both (Table 120). Of the sparsest 10%
  of windows, 36% in YRI and 33% in CEU are among the coldest 10%. A
  window's mean iHH12 has a rank correlation of −0.70 and −0.68 with its
  rate and of −0.64 and −0.57 with its number of loci, and the number of
  loci one of 0.40 and 0.34 with the rate. This agrees with Section 3.14,
  where the density normalisation did not change iHH12's excess in
  simulated regions of low recombination (Table 27).
- **What was not run.** The chicken has no map of this resolution here,
  so whether its sparse windows are cold was not checked. No sweep was
  simulated at human density with a varying rate, so the power of the
  narrower window and of the fitted slope is not known. Whether the
  windows that stay at the top hold sweeps cannot be told from these data.

### 3.44 The tails of normalised scores against a normal's

`--p-value` gives each locus the p-value of its normalised score under a
standard normal, and `--p-adjust` corrects it for the number of loci. This
experiment measured how far the tails of the normalised scores are from
that normal, in neutral simulations and in real panels, and how many loci
the correction then keeps. It used houki 1.2.0.

For one set of normalised scores, three numbers were taken. The first two
are the share of loci with \|*z*\| ≥ 3 and with \|*z*\| ≥ 4 (iHH12:
*z* ≥ 3 and 4, its top tail), each divided by a standard normal's share
there: 0.27% and 0.0063% for two tails, half that for one. The third is
the number of loci whose normal p-value passes 5% after Benjamini and
Hochberg's correction over the loci of the set, per million loci.

Three sets of data were used.

- **The chicken nulls of Section 3.34.** Each neutral set was normalised
  over its own loci: 36 sets of the village's history in msprime (with
  and without gene flow, and at a constant size), 30 of the village in
  SLiM, 18 of the village with the junglefowl as the reference
  population, and 4 of the line.
- **The human panels and their simulated twins of Section 3.34,** over
  the mapped steps of the deCODE map on chromosomes 1–22: the real YRI
  and CEU genomes, and three simulated genomes for each of four
  conditions.
- **The real panels as houki scans them.** YRI and CEU on the 22
  autosomes at the defaults, XP-EHH, XP-nSL and Rsb of YRI against CEU,
  YRI unphased, and the chicken panel phased and unphased. `houki norm`
  normalised the outputs of a panel together with `--p-value two-sided`
  (iHH12: `right`) and `--p-adjust bh`. On three of them the loci with
  `logp_adj` at 5% or below were counted from the files, and they equal
  the script's count.

*Table 121. The neutral chicken sets, by history and statistic: the share
of loci beyond 3 and beyond 4 over a standard normal's, and the loci per
million that pass Benjamini–Hochberg at 5%. Median and range over the
sets. The unphased statistics are at the default `--maf`.*

| history | statistic | sets | at 3 | at 4 | BH per million |
|---|---|---|---|---|---|
| village, msprime | iHS | 36 | 1.2 (1.0–2.2) | 2.2 (0.7–12) | 0 (0–497) |
| | nSL | 36 | 1.0 (0.9–1.1) | 1.1 (0.6–2.0) | 0 (0–5) |
| | iHH12 | 36 | 6.4 (6.1–7.3) | 53 (46–75) | 3,256 (2,856–4,713) |
| | unphased iHS | 36 | 3.0 (2.7–3.3) | 49 (37–55) | 3,873 (2,882–4,515) |
| | unphased nSL | 36 | 3.0 (2.4–3.5) | 38 (27–51) | 2,994 (1,894–4,090) |
| village, SLiM | iHS | 30 | 1.0 (0.9–1.4) | 1.4 (0.3–3.2) | 0 (0–7) |
| | nSL | 30 | 1.0 (0.8–1.1) | 1.0 (0.0–2.4) | 0 (0–9) |
| | iHH12 | 30 | 6.5 (5.7–7.6) | 56 (41–96) | 3,651 (2,576–5,823) |
| | unphased iHS | 30 | 3.1 (2.7–3.4) | 48 (41–53) | 3,801 (3,380–4,494) |
| | unphased nSL | 30 | 3.2 (2.5–3.6) | 36 (29–44) | 2,883 (2,235–3,552) |
| village and junglefowl, SLiM | iHS | 18 | 1.1 (1.0–1.5) | 1.3 (0.6–3.6) | 0 (0–2) |
| | nSL | 18 | 1.0 (0.9–1.1) | 1.4 (0.8–2.0) | 0 (0–17) |
| | iHH12 | 18 | 6.5 (5.9–7.7) | 57 (44–78) | 3,622 (2,529–5,338) |
| | unphased iHS | 18 | 3.1 (2.7–3.4) | 48 (42–55) | 3,865 (3,409–4,500) |
| | unphased nSL | 18 | 3.2 (2.5–3.5) | 37 (30–46) | 2,922 (2,266–3,848) |
| | XP-EHH | 18 | 1.9 (1.6–2.1) | 6.8 (2.5–10) | 107 (0–321) |
| | XP-nSL | 18 | 1.8 (1.5–2.0) | 6.5 (2.1–9.6) | 85 (0–342) |
| | Rsb | 18 | 2.5 (2.0–2.6) | 13 (7.4–15) | 561 (100–745) |
| | unphased XP-EHH | 18 | 1.8 (1.6–2.0) | 5.1 (2.8–6.1) | 23 (0–68) |
| | unphased XP-nSL | 18 | 1.7 (1.5–1.9) | 3.6 (2.1–5.0) | 7 (0–46) |
| | unphased Rsb | 18 | 2.8 (2.6–3.0) | 17 (13–19) | 913 (523–1,159) |
| line | iHS | 4 | 0.8 (0.5–1.2) | 1.8 (0.8–4.9) | 41 (0–119) |
| | nSL | 4 | 1.1 (0.7–1.6) | 3.1 (0.7–6.3) | 28 (0–67) |
| | iHH12 | 4 | 12 (0.6–17) | 66 (0.0–183) | 10,422 (0–21,931) |
| | unphased iHS | 4 | 1.8 (1.0–2.0) | 16 (6.1–21) | 928 (77–1,356) |
| | unphased nSL | 4 | 1.1 (0.9–1.2) | 5.1 (3.4–6.3) | 115 (16–186) |
| | XP-EHH | 4 | 1.1 (0.0–3.2) | 11 (0.0–36) | 750 (0–3,048) |
| | XP-nSL | 4 | 0.7 (0.2–1.5) | 0.1 (0.0–1.5) | 0 (0–0) |
| | Rsb | 4 | 0.6 (0.6–0.6) | 0.1 (0.0–0.3) | 0 (0–0) |
| | unphased XP-EHH | 4 | 1.1 (0.0–5.9) | 0.4 (0.0–20) | 0 (0–1,411) |
| | unphased XP-nSL | 4 | 1.0 (0.3–2.8) | 0.2 (0.0–1.4) | 0 (0–0) |
| | unphased Rsb | 4 | 0.8 (0.1–1.5) | 3.7 (0.0–7.5) | 0 (0–128) |

*Table 122. The human genomes over the mapped steps, real and simulated
without selection: the same three measures, for the simulated genomes as
the median and range over three. The simulated genomes are on the map
with the true phase, with phase switch errors at 0.2% and 1% of
heterozygous sites, and at the real marker density. A real genome has
7.6 million loci in YRI and 5.2 million in CEU.*

| panel | statistic | genome | at 3 | at 4 | BH per million |
|---|---|---|---|---|---|
| YRI | iHS | real | 1.9 | 16 | 928 |
| | | simulated | 1.8 (1.7–1.8) | 5.2 (5.1–5.6) | 54 (52–57) |
| | | switches 0.2% | 1.2 (1.2–1.2) | 2.0 (1.9–2.2) | 0 (0–0) |
| | | switches 1% | 1.1 (1.0–1.2) | 1.5 (1.2–2.7) | 0 (0–0) |
| | | real density | 1.7 (1.7–1.7) | 5.2 (5.1–5.5) | 42 (36–53) |
| | nSL | real | 1.8 | 18 | 1,089 |
| | | simulated | 1.4 (1.4–1.5) | 5.7 (5.4–6.5) | 108 (88–133) |
| | | switches 0.2% | 1.4 (1.4–1.5) | 5.6 (4.8–6.1) | 51 (49–100) |
| | | switches 1% | 1.4 (1.4–1.5) | 5.5 (4.5–6.7) | 40 (24–106) |
| | | real density | 1.6 (1.5–1.6) | 6.6 (6.6–8.9) | 153 (136–343) |
| | iHH12 | real | 12 | 184 | 12,632 |
| | | simulated | 11 (11–11) | 179 (155–182) | 11,250 (10,947–11,494) |
| | | switches 0.2% | 6.3 (6.1–6.5) | 66 (63–71) | 4,017 (3,892–4,090) |
| | | switches 1% | 7.4 (7.2–7.6) | 80 (75–89) | 5,092 (5,060–5,782) |
| | | real density | 12 (12–13) | 231 (207–242) | 13,861 (13,050–15,752) |
| CEU | iHS | real | 1.6 | 17 | 998 |
| | | simulated | 1.5 (1.5–1.6) | 3.6 (3.4–4.1) | 7 (2–23) |
| | | switches 0.2% | 0.9 (0.9–1.1) | 1.1 (1.0–1.4) | 0 (0–2) |
| | | switches 1% | 0.8 (0.7–0.8) | 1.0 (0.6–1.5) | 0 (0–0) |
| | | real density | 1.4 (1.4–1.5) | 3.3 (2.8–3.5) | 15 (11–17) |
| | nSL | real | 1.1 | 5.2 | 153 |
| | | simulated | 1.0 (1.0–1.0) | 2.1 (2.0–2.5) | 13 (10–23) |
| | | switches 0.2% | 0.9 (0.9–0.9) | 1.5 (1.4–1.6) | 5 (1–9) |
| | | switches 1% | 0.7 (0.7–0.7) | 0.4 (0.4–0.8) | 0 (0–0) |
| | | real density | 1.0 (1.0–1.1) | 2.9 (2.1–3.3) | 15 (10–21) |
| | iHH12 | real | 8.4 | 116 | 7,468 |
| | | simulated | 8.9 (8.9–9.6) | 110 (88–125) | 7,105 (7,054–8,250) |
| | | switches 0.2% | 8.8 (8.7–9.3) | 108 (108–110) | 7,705 (7,325–7,952) |
| | | switches 1% | 11 (10–11) | 145 (138–148) | 10,771 (10,068–11,016) |
| | | real density | 12 (11–12) | 190 (176–192) | 12,718 (11,584–12,903) |

*Table 123. The real panels as houki normalises them: the loci written,
the share beyond 2, 3 and 4 over a standard normal's, and the loci that
pass 5% after Bonferroni and after Benjamini–Hochberg. XP is YRI against
CEU, and the unphased scans are at the default `--maf`.*

| panel | statistic | loci | at 2 | at 3 | at 4 | Bonferroni | BH |
|---|---|---|---|---|---|---|---|
| YRI | iHS | 8,676,176 | 1.0 | 2.4 | 20 | 1,161 | 10,904 |
| | nSL | 8,677,798 | 0.9 | 2.4 | 27 | 1,173 | 17,070 |
| | iHH12 | 8,683,130 | 2.0 | 12 | 185 | 10,401 | 109,133 |
| | unphased iHS | 8,684,842 | 1.0 | 3.5 | 61 | 7,061 | 46,013 |
| | unphased nSL | 8,679,892 | 1.0 | 2.7 | 33 | 22 | 22,716 |
| CEU | iHS | 5,932,909 | 0.9 | 1.7 | 18 | 1,147 | 6,623 |
| | nSL | 5,934,126 | 0.9 | 1.2 | 6.6 | 84 | 1,170 |
| | iHH12 | 5,937,373 | 1.7 | 8.6 | 120 | 5,667 | 45,738 |
| YRI, CEU | XP-EHH | 27,007,360 | 1.0 | 1.6 | 8.1 | 279 | 9,553 |
| | XP-nSL | 27,011,907 | 1.0 | 1.4 | 2.1 | 0 | 0 |
| | Rsb | 27,000,833 | 1.0 | 1.7 | 8.8 | 310 | 8,917 |
| chicken | iHS | 11,268,552 | 1.0 | 1.4 | 6.4 | 338 | 2,212 |
| | nSL | 11,271,247 | 0.9 | 1.2 | 4.0 | 85 | 681 |
| | iHH12 | 11,273,221 | 1.9 | 10 | 160 | 11,780 | 124,193 |
| | unphased iHS | 11,259,450 | 0.7 | 1.8 | 19 | 684 | 13,037 |
| | unphased nSL | 11,257,899 | 0.7 | 1.0 | 7.2 | 124 | 2,286 |

*Table 124. Loci of a genome that pass Benjamini–Hochberg at 5%, with the
normal p-value and with a p-value from a simulated null: the share of the
null's normalised scores at or beyond the locus's, (1 + k) / (1 + n). The
null is the first simulated genome of a condition, 3.9 to 7.0 million
loci. Counted on the real genome and on the two other simulated genomes of
each condition (their range). All genomes are those of Table 122.*

| panel | statistic | p-value from | real | true phase | 0.2% | 1% | real density |
|---|---|---|---|---|---|---|---|
| YRI | iHS | the normal | 7,087 | 312–342 | 1 | 0 | 250–361 |
| | | null, true phase | 2,047 | 0 | 0 | 0 | 0 |
| | | null, switches 0.2% | 4,882 | 0 | 0 | 0 | 0 |
| | | null, switches 1% | 4,748 | 87–100 | 0 | 0 | 128–131 |
| | | null, real density | 2,300 | 0 | 0 | 0 | 0 |
| | nSL | the normal | 8,332 | 534–659 | 302–312 | 147–247 | 952–1,070 |
| | | null, true phase | 1,013 | 0 | 0 | 0 | 0 |
| | | null, switches 0.2% | 1,588 | 0 | 0 | 0 | 0 |
| | | null, switches 1% | 1,932 | 0 | 0 | 0 | 0–23 |
| | | null, real density | 537 | 0 | 0 | 0 | 0 |
| | iHH12 | the normal | 96,632 | 66,094–68,314 | 23,615–24,961 | 30,761–35,353 | 96,272–109,357 |
| | | null, true phase | 0 | 0 | 0 | 0 | 314–1,090 |
| | | null, switches 0.2% | 817 | 864–3,442 | 0 | 26–52 | 3,391–5,505 |
| | | null, switches 1% | 0 | 0 | 0 | 0 | 404–1,167 |
| | | null, real density | 0 | 0 | 0 | 0 | 0 |
| CEU | iHS | the normal | 5,213 | 27–91 | 0–6 | 0 | 63–72 |
| | | null, true phase | 3,097 | 0 | 0 | 0 | 0 |
| | | null, switches 0.2% | 5,083 | 0 | 0 | 0 | 0 |
| | | null, switches 1% | 6,569 | 318–459 | 55–74 | 0–50 | 367–392 |
| | | null, real density | 2,841 | 0 | 0 | 0 | 0 |
| | nSL | the normal | 800 | 39–91 | 19–35 | 0 | 64–90 |
| | | null, true phase | 33 | 0 | 0 | 0 | 0 |
| | | null, switches 0.2% | 248 | 0 | 0 | 0 | 0 |
| | | null, switches 1% | 1,318 | 66–123 | 33–77 | 0 | 112–133 |
| | | null, real density | 82 | 0 | 0 | 0 | 0 |
| | iHH12 | the normal | 39,066 | 27,531–32,301 | 30,027–31,314 | 39,793–42,158 | 54,222–54,939 |
| | | null, true phase | 2,894 | 0–23 | 0–83 | 163–206 | 2,212–2,439 |
| | | null, switches 0.2% | 2,041 | 0 | 0 | 0–51 | 619–1,293 |
| | | null, switches 1% | 2,872 | 0 | 0 | 129–148 | 2,171–2,433 |
| | | null, real density | 1,375 | 0 | 0 | 0 | 0–442 |

- **Neutral iHS and nSL have a normal's tails where recombination is
  uniform.** In the village's sets the median share beyond 4 is 1.0–2.2
  times a normal's and the median number of loci that pass
  Benjamini–Hochberg is 0, though single sets reach 12 times and 497 per
  million (Table 121).
- **On the human map they do not.** The simulated genomes with the true
  phase have 2.1–5.7 times a normal's share beyond 4, and 7–108 loci per
  million pass, 27–659 loci of a genome. With phase switch errors the
  iHS tail shrinks to 1.0–2.0 times and that of nSL in CEU to 0.4–1.5,
  while that of nSL in YRI stays at 5.5–5.6 (Table 122).
- **The two-population statistics are heavier, Rsb most.** Neutral XP-EHH
  and XP-nSL of the village against the junglefowl have 6.5–6.8 times a
  normal's share beyond 4 and 85–107 loci per million pass. Rsb has 13
  times and 561 per million, and unphased Rsb 17 times and 913.
- **iHH12 and the unphased statistics at the default `--maf` are far from
  a normal.** Their share beyond 4 is 36–57 times a normal's in the
  village's sets (medians) and 66–231 times for iHH12 in the simulated human
  genomes, and 2,883–13,861 neutral loci per million pass
  Benjamini–Hochberg.
- **The real genomes exceed their neutral twins for iHS and nSL, and not
  for iHH12.** Over the mapped steps YRI has 16 and 18 times a normal's
  share beyond 4 where its twins have 1.5–6.6, and 928 and 1,089 loci per
  million pass where 0–153 do. CEU has 17 and 5.2 against 0.4–3.6. For
  iHH12 the real genomes, at 184 and 116, lie within their twins' 66–231
  and 108–190 (Table 122).
- **On the real panels every statistic has more loci beyond 4 than a
  normal, by 2.1 to 185 times.** Benjamini–Hochberg keeps 681 to
  17,070 loci of iHS and nSL, 45,738 to 124,193 of iHH12 and none of
  XP-nSL, whose share beyond 4 is 2.1 times a normal's (Table 123). At 2
  the shares are 0.7–1.0 times a normal's, iHH12's 1.7–2.0.
- **A limit of 10 at 4 separates most neutral iHS and nSL from the
  rest.** The medians of neutral iHS and nSL are 0.4–6.6 in every set of
  Tables 121 and 122, those of XP-EHH and XP-nSL 0.1–11, of Rsb 0.1–17,
  of unphased iHS and nSL 5.1–49 and of iHH12 53–231. Of the real panels,
  YRI's iHS and nSL, CEU's iHS, every iHH12, both of YRI's unphased
  statistics and the chicken's unphased iHS are at 10 or above. The
  chicken's iHS, nSL and unphased nSL, CEU's nSL and the three
  two-population statistics are below.
- **A p-value from a null of the same condition keeps few neutral
  loci.** With the null and the genome simulated alike, no locus of iHS
  or nSL passes Benjamini–Hochberg in 15 of the 16 pairs of panel,
  statistic and condition, and 50 pass in one of CEU's two genomes with
  switch errors of 1%. The normal p-value keeps up to 1,070 there. For
  iHH12 none passes in YRI, and in CEU up to 23, 148 and 442 pass in
  three of the four conditions, where the normal keeps 27,531 to 54,939
  (Table 124).
- **A null with lighter tails than the data keeps neutral loci, sometimes
  more than the normal.** The null with 1% switch errors has the lightest
  tails for iHS (Table 122). Applied to the genomes with the true phase
  it keeps 87–100 loci of iHS in YRI, where the normal keeps 312–342,
  and 318–459 in CEU, where the normal keeps 27–91. For iHH12 the genomes at the real density keep 314–5,505
  loci in YRI and 619–2,439 in CEU under every other null.
- **What the null keeps of a real genome depends on the null.** Of the
  7,087 loci of YRI's iHS that pass with the normal p-value, 2,047 to
  4,882 pass with a null, and against CEU's 5,213, 2,841 to 6,569. For
  nSL the counts are 537–1,932 against 8,332 and 33–1,318 against 800,
  and for iHH12 0–817 against 96,632 and 1,375–2,894 against 39,066.
- **What was not run.** No sweeps, so what the p-values keep of a real
  signal is not measured. The median and MAD in place of the mean and SD
  were not tried. The null was one genome: how the counts move with its
  size was not measured. The chicken panel has no simulated twin on a
  map, and the line has four sets.

### 3.45 Several populations in one run

`--pops` scans every population of a VCF in one run and fills the panels
of all of them from one parse of the file. This experiment checked that
each population's files equal those of a run of its own with `--pop`, on
real data and for each way the file is read, and counted what the shared
parse costs a run of one population. It used houki 1.3.0. No time was
measured.

The data are the biallelic SNPs of chromosome 19 of the 1000 Genomes
high-coverage phased panel with all 3,202 individuals, 1,380,923 rows in a
bgzip-compressed VCF with an index, and the panel's 26 populations, of 74
to 179 individuals. At the default MAF of 0.05 a population keeps 125,305
(JPT) to 206,031 (MSL) loci.

Each comparison is one run with `--pops` against one run per population
with `--pop <its samples> --out <PREFIX>.<POP>`, at the defaults and 24
threads. For each statistic the output, the normalised file and the
windows file were compared byte for byte. The log and the settings
records name the run and were not compared.

*Table 125. Files of a `--pops` run against those of one `--pop` run per
population. In the second row nSL has no bound in base pairs, so the
whole chromosome is read from its first row. In the third the read starts
within the chromosome, and each population is given about 140,000 of the
rows.*

| read | statistics | populations | files | identical |
|---|---|---|---|---|
| the whole file | iHS, nSL, iHH12 | 26 | 234 | 234 |
| chr19:20–24 Mb, by the index | iHS, nSL | CEU, CHB, YRI | 18 | 18 |
| chr19:20–24 Mb, by the index | iHS | CEU, CHB, FIN, YRI | 12 | 12 |

The parse that serves several populations is also the parse of every
other run, as the case of one. Its cost there was counted in instructions
with callgrind, at one thread, on a simulated panel of 50 individuals and
23,649 rows, against the same source without the change.

*Table 126. Instructions of a run before and after the change to the
parse. The first row is an ordinary run. The others score almost nothing
(`--ihs --max-extend 1 --no-norm`), so that the load is most of the run.
`GT:DP` is the same panel with a second FORMAT field in every genotype.*

| run | before | after | change |
|---|---|---|---|
| `--ihs --nsl`, every sample | 1,026,735,170 | 1,027,576,720 | +0.08% |
| load: every sample | 290,252,600 | 291,654,020 | +0.48% |
| load: `--region`, 4 of 10 Mb | 124,522,237 | 125,205,809 | +0.55% |
| load: `--pop`, 25 samples | 231,392,563 | 229,362,910 | −0.88% |
| load: `GT:DP`, every sample | 385,386,141 | 378,759,367 | −1.72% |
| load: `GT:DP`, `--pop` | 310,776,739 | 305,473,142 | −1.71% |

- **Every file is identical.** All 264 files of the three comparisons
  equal those of the separate runs, with the file read from its start and
  through the index.
- **A run of one population costs about as much as before.** An ordinary
  run takes 0.08% more instructions. The load alone takes about 0.5% more
  when every sample is read and 0.9% to 1.7% fewer with a sample list or a
  second FORMAT field. Two counts of the same run differ by about 0.001%.
- **Memory is the sum of the populations' panels.** At 24 threads the
  run of 26 populations peaked at 276 MiB, and the runs of one population
  at 58 to 84 MiB.
- **What was not run.** No time was measured. The test suite compares a
  `--pops` run with separate runs on two small simulated files, at one and
  four threads, with `--gzip`, `--keep-low-freq`, a region, unphased
  genotypes and standard input. On real data there was no file with
  several chromosomes, no unphased file and no `--ancestral`.

### 3.46 Scoring a window

Each `.norm` file comes with a summary in 100 kb windows, and houki ranks a
window by the share of its loci that are extreme, as `selscan norm --bp-win`
does ([usage.md](usage.md#windows)). Section 3.27 compared window sizes and
critical values at that score, and Section 3.34 found that the share
saturates for iHH12. This experiment asked whether another summary of the
same loci ranks windows better, how often the share ties on real output, and
what a minimum number of loci per window buys. It used houki 1.3.0 on the
human sets, msprime 1.4.4 and SLiM 5.2; the chicken replicates are the
stored scans of Section 3.35 (houki 1.1.0), re-scored, not simulated again.

**Candidates.** The share of loci with \|*z*\| ≥ 2 (the rank houki
writes today, the baseline), the mean of \|*z*\| over the window (the
`mean_abs_norm` column of `--layout detail`), the largest \|*z*\| (the
`score` column) and the mean of the ten largest. For iHH12, XP-EHH, XP-nSL
and Rsb the scores are one-sided (*z*), as `houki norm` ranks them. A first
round also compared a Gaussian-smoothed track over the per-locus scores,
with bandwidths of 50 and 150 kb, read as the largest value inside a window.

**Design.** The candidates were fixed before the replicates of each round
were scored, and the human replicate numbers are new, so no candidate was
chosen on the data that reports its gain. Sets: the constant-size human
panel of Section 3.1 at 100 haplotypes (2,000 neutral, 16 x 300 sweeps) and
at 1,000 haplotypes (500 neutral, 16 x 100, the unphased statistics
re-simulated on the same replicate numbers), the same panel with each
replicate on its own segment of the deCODE map of Section 3.14 (2,000
neutral, 8 x 300), the two-population SLiM models of Section 3.22 (1,000
neutral each, 11 x 300), and the chicken village history of Section 3.35
(200 replicates per cell, 100 and 200 haplotypes, three recombination
classes), one population and, against red junglefowl, XP-EHH, XP-nSL and
Rsb. Scores were normalised against each set's own neutral replicates, as
Section 2.5 describes. Windows are a fixed 100 kb grid starting at a random
offset per replicate, so the sweep falls anywhere within its window, ranked
by houki's rule (windows under `--min-snps` 10 unranked, the rest ranked
within 10 groups of locus count); a sweep is detected when the window
holding the selected site is in the top 1% or 0.1% of the neutral windows.
Regions of ±250 kb around the site were scored by both published region
scores. 95% intervals come from 1,000 bootstrap resamples of the neutral and
sweep replicates, 300 where the window ranking is rebuilt inside the
resample, paired across candidates. A candidate gains when the paired
interval excludes zero and the difference is at least 0.03.

A chicken cell's region is 10 sweep reaches long, between 96 kb and 1.1 Mb,
so most cells hold too few neutral windows for a window cutoff. The chicken
rows use the four cells with at least 1,000 ranked neutral windows (r/μ 11
and 18 at 2Ns 6,000), their realised rate at nominal 1% is 1.45% and
their 0.1% rows are left out. On the real genomes the ties were counted in
the `.windows` files of scans of the chicken genome and of 1000 Genomes
chromosome 15 (CEU, and CEU against YRI for the two-population statistics).

*Table 127. Detection of the window holding the selected site, mean over a
set's sweeps, at the top 1% / top 0.1% of windows. The last columns are the
realised rate of neutral windows at nominal 1% and the number of ranked
neutral windows the cutoffs come from.*

| set | statistic | share | mean \|z\| | largest | top 10 | rate | windows |
|---|---|---|---|---|---|---|---|
| 100 hap | iHS | 0.45/0.35 | 0.46/0.37 | 0.44/0.34 | 0.46/0.36 | 0.0101 | 36,670 |
| | nSL | 0.50/0.42 | 0.51/0.44 | 0.42/0.29 | 0.47/0.37 | 0.0100 | 37,979 |
| | iHH12 | 0.78/**0.16** | 0.82/0.73 | 0.83/0.76 | 0.82/0.76 | 0.0101 | 37,925 |
| | unph. iHS | 0.31/0.23 | **0.36**/0.23 | 0.01/0.00 | 0.06/0.00 | 0.0099 | 38,000 |
| | unph. nSL | 0.27/0.20 | **0.33**/0.24 | 0.03/0.01 | 0.08/0.02 | 0.0100 | 37,986 |
| map segments | iHS | 0.42/0.31 | 0.44/0.34 | 0.28/0.18 | 0.34/0.26 | 0.0100 | 38,000 |
| | nSL | 0.39/0.32 | 0.41/0.34 | 0.30/0.11 | 0.37/0.30 | 0.0101 | 38,000 |
| | iHH12 | **0.03**/0.00 | 0.41/0.30 | 0.44/0.33 | 0.43/0.32 | 0.0020 | 38,000 |
| 1,000 hap | iHS | 0.60 | 0.60 | 0.58 | 0.59 | 0.0105 | 8,985 |
| | nSL | 0.55 | 0.56 | 0.53 | 0.52 | 0.0101 | 9,492 |
| | iHH12 | 0.81 | 0.84 | 0.85 | 0.84 | 0.0104 | 9,489 |
| | unph. iHS | 0.47 | 0.48 | 0.32 | 0.38 | 0.0104 | 9,500 |
| | unph. nSL | 0.48 | 0.48 | 0.34 | 0.38 | 0.0104 | 9,492 |
| two pop. | XP-EHH | 0.74/0.67 | 0.76/0.67 | 0.69/0.57 | 0.69/0.58 | 0.0103 | 19,000 |
| | iHS | 0.47/0.37 | 0.51/0.37 | 0.26/0.15 | 0.33/0.18 | 0.0103 | 19,000 |
| chicken | iHS | 0.78 | 0.79 | 0.71 | 0.73 | 0.0146 | 1,115–1,959 |
| | nSL | 0.68 | 0.69 | 0.67 | 0.68 | 0.0145 | 1,115–1,959 |
| | iHH12 | 0.78 | 0.81 | 0.71 | 0.72 | 0.0144 | 1,115–1,959 |
| | unph. iHS | 0.71 | 0.72 | 0.12 | 0.30 | 0.0145 | 1,115–1,959 |
| | unph. nSL | 0.72 | 0.74 | 0.09 | 0.32 | 0.0139 | 1,115–1,959 |
| chicken, 2 pop. | XP-EHH | 0.78 | 0.69 | 0.58 | 0.62 | 0.0146 | 1,115–1,959 |
| | XP-nSL | 0.77 | 0.68 | 0.52 | 0.59 | 0.0146 | 1,115–1,959 |
| | Rsb | 0.78 | 0.65 | 0.60 | 0.69 | 0.0145 | 1,115–1,959 |

*Table 128. The paired bootstrap of Table 127 at the top 1%, each candidate
against the share. "gain" and "loss" are the decision rule (the interval
excludes zero and the difference is at least 0.03 in size).*

| set | statistic | mean \|z\| | largest | top 10 |
|---|---|---|---|---|
| 100 hap | iHS | +0.008 [+0.001, +0.016] | −0.013 | +0.004 |
| | nSL | +0.010 [+0.002, +0.019] | −0.080 loss | −0.031 loss |
| | iHH12 | +0.103 gain | +0.110 gain | +0.104 gain |
| | unph. iHS | **+0.049** [+0.030, +0.063] gain | −0.294 loss | −0.246 loss |
| | unph. nSL | **+0.055** [+0.044, +0.068] gain | −0.250 loss | −0.199 loss |
| map segments | iHS | +0.025 [+0.012, +0.039] | −0.144 loss | −0.083 loss |
| | nSL | +0.021 [+0.010, +0.032] | −0.094 loss | −0.021 |
| | iHH12 | **+0.384** [+0.324, +0.431] gain | +0.414 gain | +0.401 gain |
| 1,000 hap | iHS | +0.005 [−0.011, +0.023] | −0.006 | −0.003 |
| | nSL | +0.014 [−0.009, +0.036] | −0.019 | −0.022 |
| | iHH12 | +0.124 gain | +0.135 gain | +0.129 gain |
| | unph. iHS | +0.016 [−0.014, +0.052] | −0.147 loss | −0.087 loss |
| | unph. nSL | +0.011 [−0.019, +0.039] | −0.134 loss | −0.089 loss |
| two pop. | XP-EHH | +0.023 [+0.002, +0.044] | −0.075 loss | −0.066 loss |
| | iHS | +0.037 [+0.007, +0.062] gain | −0.216 loss | −0.146 loss |
| chicken | iHS | +0.007 [−0.008, +0.022] | −0.076 loss | −0.053 loss |
| | nSL | +0.003 [−0.004, +0.011] | −0.009 | −0.006 |
| | iHH12 | +0.028 [+0.013, +0.045] | −0.066 loss | −0.061 loss |
| | unph. iHS | +0.012 [−0.004, +0.028] | −0.594 loss | −0.390 loss |
| | unph. nSL | +0.022 [+0.006, +0.040] | −0.620 loss | −0.376 loss |
| chicken, 2 pop. | XP-EHH | **−0.090** [−0.132, −0.040] loss | −0.207 loss | −0.164 loss |
| | XP-nSL | **−0.083** [−0.131, −0.025] loss | −0.245 loss | −0.184 loss |
| | Rsb | **−0.118** [−0.163, −0.072] loss | −0.170 loss | −0.078 loss |

*Table 129. The first round: a Gaussian-smoothed track and a wider window,
detection at the top 1% of windows. The share at 250 kb is Section 3.27's
window size. The two rounds draw their grid offsets apart, so a share column
differs from Table 127 by up to 0.02.*

| set | statistic | share | track 50 kb | track 150 kb | share, 250 kb | track 150 kb, 250 kb |
|---|---|---|---|---|---|---|
| 100 hap | iHS | 0.45 | 0.49 | 0.50 | 0.52 | **0.55** |
| | nSL | 0.51 | 0.56 | 0.58 | 0.58 | **0.61** |
| | iHH12 | 0.79 | 0.83 | 0.81 | 0.76 | 0.82 |
| | unph. iHS | 0.30 | 0.41 | 0.44 | 0.37 | **0.45** |
| | unph. nSL | 0.28 | 0.40 | 0.42 | 0.34 | **0.44** |
| map segments | iHS | 0.40 | **0.46** | 0.44 | 0.42 | 0.46 |
| | nSL | 0.38 | 0.44 | 0.45 | 0.44 | **0.50** |
| | iHH12 | 0.03 | 0.42 | 0.36 | 0.08 | 0.41 |
| two pop. | XP-EHH | 0.74 | 0.79 | 0.77 | | |

*Table 130. Regions of ±250 kb around the selected site, both published
region scores, mean over a set's sweeps.*

| set | statistic | share | largest |
|---|---|---|---|
| 100 hap | iHS | 0.57 | 0.52 |
| | nSL | 0.63 | 0.49 |
| | iHH12 | 0.84 | 0.83 |
| | unph. iHS | 0.42 | 0.01 |
| | unph. nSL | 0.40 | 0.04 |
| map segments | iHS | 0.48 | 0.28 |
| | nSL | 0.50 | 0.28 |
| | iHH12 | 0.37 | 0.59 |
| 1,000 hap | iHS | 0.68 | 0.66 |
| | nSL | 0.67 | 0.61 |
| | iHH12 | 0.86 | 0.88 |
| | unph. iHS | 0.67 | 0.44 |
| | unph. nSL | 0.65 | 0.46 |
| two pop. | XP-EHH | 0.79 | 0.68 |
| chicken | iHS | 0.79 | 0.70 |
| | iHH12 | 0.78 | 0.69 |
| | unph. iHS | 0.71 | 0.02 |
| chicken, 2 pop. | XP-EHH | 0.80 | 0.56 |
| | XP-nSL | 0.78 | 0.49 |
| | Rsb | 0.82 | 0.66 |

*Table 131. A minimum number of loci per window: detection at the top 1% and,
in brackets, the realised rate of neutral windows and that rate among the
sparsest tenth of the ranked windows. The constant-size panel at 100
haplotypes and the map segments.*

| set | statistic | score | 10 loci | 20 | 30 | 50 |
|---|---|---|---|---|---|---|
| 100 hap | iHS | share | 0.45 (0.0101, 0.010) | 0.43 | 0.41 | 0.35 |
| | | mean \|z\| | 0.46 (0.0102, 0.010) | 0.44 | 0.41 | 0.36 |
| | unph. iHS | share | 0.31 (0.0099, 0.010) | 0.30 | 0.29 | 0.26 |
| | | mean \|z\| | 0.36 (0.0101, 0.010) | 0.35 | 0.33 | 0.30 |
| map segments | iHS | share | 0.42 (0.0100, 0.010) | 0.38 | 0.36 | 0.30 |
| | | mean \|z\| | 0.44 (0.0101, 0.010) | 0.40 | 0.37 | 0.31 |
| | iHH12 | share | 0.03 (0.0020, 0.000) | 0.03 | 0.03 | 0.03 |
| | | mean \|z\| | 0.41 (0.0101, 0.010) | 0.36 | 0.33 | 0.29 |

(The mean of \|*z*\| pulled towards the neutral mean by ten loci, which
holds a window of two loci back, detects within 0.01 of the plain mean on
every set.)

*Table 132. Ties of the share on real output: ranked windows, those at rank 1
and 5, the largest group of ranked windows tied at one share, the windows
whose share equals their locus-count group's 1% cutoff, and the windows at a
share of 1.00. The two-population statistics are CEU against YRI and count
their top tail.*

| panel | statistic | ranked | rank 1 | rank 5 | tied at the cutoff | at 1.00 |
|---|---|---|---|---|---|---|
| chicken | iHS | 10,294 | 110 | 410 | 0 | 1 |
| | nSL | 10,283 | 110 | 410 | 0 | 0 |
| | iHH12 | 10,300 | **52** | 247 | **1,278** (12.4%) | 279 |
| | unph. iHS | 10,305 | 110 | 410 | 0 | 0 |
| | unph. nSL | 10,292 | 110 | 409 | 0 | 0 |
| CEU chr15 | iHS | 821 | 10 | 36 | 0 | 0 |
| | nSL | 820 | 10 | 35 | 0 | 0 |
| | iHH12 | 821 | **6** | 18 | **109** (13.3%) | 28 |
| | unph. iHS | 822 | 10 | 36 | 0 | 0 |
| | unph. nSL | 821 | 10 | 36 | 0 | 0 |
| | XP-EHH | 832 | 10 | 39 | 0 | 2 |
| | XP-nSL | 837 | 10 | 39 | 0 | 0 |
| | Rsb | 832 | 10 | 39 | 0 | 0 |

*Table 133. The first round on two real genomes, as a sanity check: the rank
of the windows over a known locus (the share of ranked windows scoring
higher, lower is better) and how many of the panel's top 20 windows a
summary shares with the share. TSHR on the chicken genome (Section 3.10) and
SLC24A5 in CEU on chromosome 15.*

| panel | statistic | summary | rank of the locus' window | top 20 shared |
|---|---|---|---|---|
| chicken | iHS | share | 29.8% | 20/20 |
| | | mean \|z\| | 15.7% | 14/20 |
| | | track 150 kb | **13.8%** | 11/20 |
| | | largest | 43.8% | 0/20 |
| | nSL | share | 13.0% | 20/20 |
| | | mean \|z\| | **6.9%** | 17/20 |
| | iHH12 | share | **100%** | 20/20 |
| | | largest | 23.3% | 0/20 |
| | | track 150 kb | 26.5% | 0/20 |
| CEU chr15 | iHS | share | – (one locus) | 20/20 |
| | iHH12 | share | – (one locus) | 20/20 |

*Table 174. The chicken genome's iHH12 windows as `houki norm --win-rank`
ranks them by each measure (10,300 ranked windows), normalised over the
genome and with `--density-norm`. A saturated window has a share of 1.00.
The last group is rank 100. The last three rows take the 20 windows with the
highest mean and the 20 with the largest score.*

| | genome-wide | `--density-norm` |
|---|---|---|
| saturated windows | 279 | 149 |
| rank 1 by the share / mean / largest | 52 / 110 / 110 | 44 / 110 / 110 |
| rank 1 by the share and the mean | 44 | 39 |
| rank 1 by the share and the largest | 36 | 30 |
| rank 1 by the mean and the largest | 86 | 88 |
| saturated at rank 1, share / mean / largest | 21 / 71 / 64 | 20 / 81 / 71 |
| saturated in the last group, share / mean / largest | 176 / 82 / 100 | 0 / 0 / 9 |
| of the 20 by the mean, saturated | 20 | 20 |
| of the 20 by the largest, saturated | 20 | 19 |
| in both lists of 20 | 18 | 18 |

**Findings.**

- The share of extreme iHH12 loci cannot rank windows where its 1% cutoff
  reaches 1.00. On the constant-size panel, detection of the sweep's window
  falls from 0.78 at the top 1% of windows to 0.16 at the top 0.1%, where
  every other summary keeps 0.73 to 0.76. Where the recombination rate
  varies it is 0.03 and 0.00 against 0.41 to 0.44, and only 0.20% of neutral
  windows are above the nominal 1% cutoff, because whole windows tie at the
  cutoff and the rank is strictly above it. Section 3.34 reports the
  saturation itself; this is its cost in power.
- Under the chicken village history the same share ranks iHH12 windows as
  well as any other summary (0.78 against 0.81 for the mean). The failure
  follows the rate variation and the strict cutoff, not the statistic. Every
  summary detects that history's complete, partial and old sweeps (1.00);
  the sets differ only on its sweep from 1% standing variation, where the
  mean gains 0.18 for iHH12 (0.63 to 0.81) and the largest score loses 0.39,
  and 0.12 for unphased nSL.
- For unphased iHS and nSL at 100 haplotypes the mean of \|*z*\| is the
  best summary (+0.049 and +0.055 over the share), the largest score and the
  mean of the ten largest are useless (0.01 to 0.08 against 0.27 to 0.31),
  and in the ±250 kb region the largest score reaches 0.01 to 0.04 against
  the share's 0.40 to 0.42. At 1,000 haplotypes the share is as good as the
  mean (+0.016 and +0.011, intervals including zero) and the largest score
  loses 0.13 to 0.15 instead of 0.25 to 0.29, so this is a defect of small
  panels. Under the chicken history, at 100 and 200 haplotypes, the mean
  gains +0.012 and +0.022.
- For the two-population statistics the share is the best summary. Under the
  chicken history the mean loses 0.08 to 0.12 and the largest score 0.17 to
  0.25 for XP-EHH, XP-nSL and Rsb; on the human two-population models XP-EHH
  gains at most 0.02 from the mean.
- For iHS and nSL no summary gains by the rule on any set (−0.01 to +0.04),
  with one exception, iHS within the swept population of the two-population
  models (+0.037). The largest score loses on every set but the 1,000-
  haplotype panel.
- No summary helps soft sweeps from 5% (at most 0.14 everywhere), and all of
  them detect the chicken history's old sweeps (1.00).
- A smoothed track gains over the 100 kb share for iHS and nSL (0.45 to 0.50
  and 0.51 to 0.58 at 150 kb), but a 250 kb window gains as much (0.52 and
  0.58), and the track adds 0.03 to 0.04 on top of the wider window. For
  iHH12 under rate variation and for the unphased pair the track is not a
  window width: it adds 0.08 to 0.10 over the 250 kb share. In a region
  centred on the selected site the track gains iHS +0.023, with the interval
  [−0.005, +0.049], so the exploratory headline that a 50 kb kernel raises
  iHS's power does not reproduce; the exploratory estimate was the best of
  eleven summaries on the replicates that reported it.
- A higher `--min-snps` costs power on every set (iHS 0.45 at 10 loci, 0.35
  at 50) and buys no calibration: the realised rate stays at 1.01%, in the
  sparsest tenth of the ranked windows as well, because the simulated panels
  have an even marker density. Pulling the mean towards the neutral mean by
  ten loci changes detection by at most 0.01. What a window of few loci costs
  on real data is a density effect, measured for iHH12 in Sections 3.13 and
  3.43, not a property of the summary.
- On real output the share ties only for iHH12. On the chicken genome 1,278
  of 10,300 ranked windows (12.4%) have exactly their group's 1% cutoff, so
  52 windows are ranked 1 where 1% of them is 103; on CEU chromosome 15 it is
  109 of 821 (13.3%) and 6 windows against 8. iHS, nSL, unphased iHS and nSL,
  XP-EHH, XP-nSL and Rsb have no window tied at the cutoff and 1.07% to 1.2%
  of their ranked windows at rank 1.
- Changing the summary changes which windows a genome reports. Against the
  share, the mean keeps 14 to 17 of the top 20 windows of a real panel and a
  smoothed track 10 to 15, while the largest score and the mean of the ten
  largest keep 0 to 2. For iHH12 on the chicken genome no other summary
  keeps a single one of the top 20.
- That count for iHH12 comes from the ties and not from a different list.
  On the chicken genome 279 windows have a share of 1.00, the share cannot
  order them, and the 20 that Table 133 took as its top 20 are the ones the
  first round's sort left in front. All 20 windows with the highest mean and
  all 20 with the largest score are among the 279, and the two lists have 18
  windows in common (Table 174). As houki ranks them, the mean and the
  largest score agree on 86 of the 110 windows each puts at rank 1. The
  share puts 21 of the saturated windows at rank 1 and 176 in the last
  group, among them the window with the genome's largest score (chromosome
  5, 38.0 to 38.1 Mb, all of its 499 loci extreme, *z* up to 11.51).
- Between the mean and the largest score for iHH12, the three human sets
  give 0.82 against 0.83, 0.41 against 0.44 and 0.84 against 0.85 at the top
  1%, and the chicken history 0.81 against 0.71, where the largest score
  loses against the share by the rule and the mean does not (Table 128).
  With `--density-norm`, 9 of the 149 saturated windows of the chicken
  genome are in the last group by the largest score and none by the mean.
- A window holding fewer loci than `--min-snps` cannot be ranked by any
  summary. In CEU the 100 kb window over SLC24A5 holds one locus at
  MAF ≥ 0.05, because the sweep removed the variation, and the neighbouring
  windows reach the top 1.2% of the chromosome under every summary.
- **What was not run.** The chicken rows rest on four cells and 1,115 to
  1,959 neutral windows, so their rate at nominal 1% is 1.45% and no 0.1%
  cutoff was taken; the chicken line and flock histories of Sections 3.35
  and 3.36 were not scored at all. H12 has no normalised score and no
  windows file, so it is not in this experiment. A smoothed track was
  evaluated in the first round only, never with a break at `--max-gap`: on
  the chicken genome it smooths across 12 gaps over 200 kb.

### 3.47 Bounding the length iHS reads

iHS integrates the EHH of each allele class until it falls to the cutoff.
Section 3.7 found that a higher cutoff gains power on some sweeps, and
Section 3.16 that stopping at an EHH quantile does not within 25 kb of the
site. This experiment asked whether a bound on the length that is read does
better: a class ratio of shared lengths truncated at a bound, and houki's
own `--max-extend` at 25 to 200 kb, against iHS at the default and at
`--cutoff 0.3` and 0.5. It asked this on regions of ±25 kb and of ±250 kb
around the site, with both region scores of Section 2.5, and on three
recombination maps. It used houki 1.3.0. Nothing was pre-registered: in the
second round the bound and the region score that gain were picked after the
tables were read.

**Scores.** houki's iHS (`--ihs`) at its defaults (cutoff 0.05,
`--max-extend` 1 Mb), with `--cutoff 0.3` and `--cutoff 0.5` (first round),
and with `--max-extend` 25,000, 50,000, 100,000 and 200,000, each also with
`--cutoff 0` (second round). The class ratio is the log of the mean shared
length of the pairs of derived haplotypes over that of the pairs of
ancestral haplotypes at a core, with each pair's length bounded at 50, 100
or 200 kb (first round; 50 and 100 kb in the second). The length of a pair
is the two sides summed and then bounded, and one side is half the sum of
the distance to the last site at which the two haplotypes agree and the
distance to the first site at which they differ, as in the integral of EHH.
A third form (`side50k`) bounds each side at 50 kb and then sums. The
lengths come from a Python walk that does not apply houki's gap rules, and
each side was walked 300 kb, which is exact for these bounds. In the second
round a vectorised form was used, which equals the walk on 30 cores to
3.5e-07. At the same nominal bound houki's `--max-extend` is not the class
ratio: houki bounds each side, the ratio the sum of the two.

**Design.** Constant-size human-rate regions (Table 1 of Section 2.3) of
100 haplotypes with 1 Mb added on each side, loci at MAF ≥ 0.05, an ongoing
sweep to 0.7 (s 0.01), a complete sweep (s 0.05), an old complete sweep
(s 0.01, 2,000 generations after fixation) and a soft sweep from 5% (s 0.05,
complete), and neutral replicates. Every score was standardised in
frequency bins of the neutral replicates of its set, and a replicate's
score is the share of loci within the region with |*z*| ≥ 2 (`frac2`) or the
largest |*z*| (`max`), as in Section 2.5. The first round used the loci
within 25 kb of the site and replicate numbers shifted by 200,000; the
second, the loci within 250 kb (the ±25 kb rows are the subset within 25 kb)
and numbers shifted by 400,000. Each round has 600 neutral replicates and
300 per sweep type, and 120 replicates on each of three maps (uniform, a
tenfold hotspot at the site and a tenfold cold stretch, Section 2.3). Runs
took 515 s and 223 s (maps) at 8 jobs in the first round and 193 s and
51 s in the second. Every score keeps the loci that every houki run and the
prototype share, and none was lost. Power is at 1% FPR; the share of neutral
replicates above the threshold is 0.010 for every score in Tables 135 to
141 except the class ratio at 100 kb with `frac2` at ±25 kb in the second
round (0.008). Intervals are 95% from 4,000 paired bootstrap resamples that
recompute the threshold. A gain is a difference in mean power of at least
0.03 whose interval is above zero. Maps rest on 120 replicates, so a rate
there is good to a few hundredths; the shifts are the mean of the
standardised score of neutral loci on a map minus that on the uniform map,
in SD of the uniform null, and the rates are at the 1% threshold of the
600 neutral replicates.

*Table 135. First round, ±25 kb, `frac2`: power at 1% FPR by sweep type, the
mean over the four and the mean's difference from iHS at `--cutoff 0.3`
with its interval.*

| setting | ongoing to 0.7 | complete | old | soft from 5% | mean | mean minus iHS at 0.3 |
|---|---|---|---|---|---|---|
| iHS, default | 0.953 | 0.740 | 0.107 | 0.050 | 0.463 | +0.013 [−0.014, +0.033] |
| iHS, `--cutoff 0.3` | 0.977 | 0.610 | 0.140 | 0.073 | 0.450 | – |
| iHS, `--cutoff 0.5` | 0.883 | 0.493 | 0.093 | 0.030 | 0.375 | −0.075 [−0.112, −0.028] |
| class ratio, bound 50 kb | 0.993 | 0.740 | 0.590 | 0.040 | 0.591 | +0.141 [+0.114, +0.171] |
| class ratio, bound 100 kb | 1.000 | 0.757 | 0.363 | 0.057 | 0.544 | +0.094 [+0.056, +0.117] |
| class ratio, bound 200 kb | 0.993 | 0.757 | 0.120 | 0.040 | 0.478 | +0.028 [+0.004, +0.048] |

*Table 136. First round, ±25 kb, `max`, as Table 135.*

| setting | ongoing to 0.7 | complete | old | soft from 5% | mean | mean minus iHS at 0.3 |
|---|---|---|---|---|---|---|
| iHS, default | 0.867 | 0.163 | 0.000 | 0.023 | 0.263 | +0.023 [−0.011, +0.098] |
| iHS, `--cutoff 0.3` | 0.763 | 0.110 | 0.020 | 0.070 | 0.241 | – |
| iHS, `--cutoff 0.5` | 0.383 | 0.060 | 0.017 | 0.057 | 0.129 | −0.112 [−0.185, −0.048] |
| class ratio, bound 50 kb | 0.907 | 0.617 | 0.203 | 0.017 | 0.436 | +0.195 [+0.097, +0.256] |
| class ratio, bound 100 kb | 0.920 | 0.600 | 0.050 | 0.017 | 0.397 | +0.156 [+0.064, +0.218] |
| class ratio, bound 200 kb | 0.950 | 0.543 | 0.010 | 0.020 | 0.381 | +0.140 [+0.087, +0.191] |

*Table 137. First round, three maps: the shift of the neutral loci and the
false-positive rate of the region at the uniform 1% threshold of the 600
neutral replicates, on the uniform map, the hotspot and the cold stretch.*

| setting | shift, hotspot (SD) | shift, cold (SD) | FPR uniform, frac2 | hotspot | cold | FPR uniform, max | hotspot | cold |
|---|---|---|---|---|---|---|---|---|
| iHS, default | −0.00 | −0.14 | 0.025 | 0.025 | 0.000 | 0.008 | 0.033 | 0.000 |
| iHS, `--cutoff 0.3` | −0.32 | +0.50 | 0.050 | 0.033 | 0.108 | 0.008 | 0.033 | 0.092 |
| iHS, `--cutoff 0.5` | −0.30 | +0.42 | 0.033 | 0.017 | 0.092 | 0.025 | 0.017 | 0.050 |
| class ratio, bound 50 kb | −0.07 | −0.05 | 0.025 | 0.017 | 0.025 | 0.017 | 0.058 | 0.000 |
| class ratio, bound 100 kb | −0.09 | +0.00 | 0.033 | 0.017 | 0.000 | 0.008 | 0.050 | 0.000 |
| class ratio, bound 200 kb | −0.09 | +0.08 | 0.025 | 0.017 | 0.000 | 0.000 | 0.033 | 0.000 |

*Table 138. Second round, ±25 kb, `frac2`: power at 1% FPR by sweep type, the
mean over the four and the mean's difference from default iHS with its
interval.*

| setting | ongoing to 0.7 | complete | old | soft from 5% | mean | mean minus default iHS |
|---|---|---|---|---|---|---|
| iHS, default | 0.953 | 0.787 | 0.057 | 0.053 | 0.462 | – |
| iHS, `--cutoff 0.3` | 0.920 | 0.623 | 0.073 | 0.037 | 0.413 | −0.049 [−0.095, −0.016] |
| iHS, `--max-extend 25000` | 0.943 | 0.780 | 0.430 | 0.010 | 0.541 | +0.078 [+0.018, +0.111] |
| iHS, `--max-extend 50000` | 0.963 | 0.783 | 0.187 | 0.010 | 0.486 | +0.023 [−0.008, +0.076] |
| iHS, `--max-extend 100000` | 0.987 | 0.800 | 0.153 | 0.040 | 0.495 | +0.033 [+0.001, +0.057] |
| iHS, `--max-extend 200000` | 0.980 | 0.813 | 0.113 | 0.057 | 0.491 | +0.028 [+0.002, +0.043] |
| iHS, `--max-extend 25000`, `--cutoff 0` | 0.943 | 0.780 | 0.430 | 0.010 | 0.541 | +0.078 [+0.018, +0.111] |
| iHS, `--max-extend 50000`, `--cutoff 0` | 0.963 | 0.783 | 0.183 | 0.010 | 0.485 | +0.023 [−0.014, +0.074] |
| iHS, `--max-extend 100000`, `--cutoff 0` | 0.977 | 0.790 | 0.067 | 0.030 | 0.466 | +0.003 [−0.032, +0.044] |
| iHS, `--max-extend 200000`, `--cutoff 0` | 0.970 | 0.803 | 0.057 | 0.053 | 0.471 | +0.008 [−0.017, +0.029] |
| class ratio, bound 50 kb | 0.947 | 0.787 | 0.493 | 0.007 | 0.558 | +0.096 [+0.025, +0.139] |
| class ratio, bound 100 kb | 0.973 | 0.790 | 0.183 | 0.007 | 0.488 | +0.026 [−0.008, +0.073] |
| class ratio, each side bounded at 50 kb | 0.957 | 0.787 | 0.187 | 0.007 | 0.484 | +0.022 [−0.010, +0.078] |

*Table 139. Second round, ±25 kb, `max`, as Table 138.*

| setting | ongoing to 0.7 | complete | old | soft from 5% | mean | mean minus default iHS |
|---|---|---|---|---|---|---|
| iHS, default | 0.937 | 0.290 | 0.023 | 0.050 | 0.325 | – |
| iHS, `--cutoff 0.3` | 0.623 | 0.063 | 0.010 | 0.023 | 0.180 | −0.145 [−0.194, −0.091] |
| iHS, `--max-extend 25000` | 0.833 | 0.483 | 0.103 | 0.013 | 0.358 | +0.033 [−0.010, +0.117] |
| iHS, `--max-extend 50000` | 0.937 | 0.580 | 0.077 | 0.023 | 0.404 | +0.079 [+0.033, +0.131] |
| iHS, `--max-extend 100000` | 0.937 | 0.610 | 0.040 | 0.030 | 0.404 | +0.079 [+0.042, +0.115] |
| iHS, `--max-extend 200000` | 0.937 | 0.500 | 0.020 | 0.030 | 0.372 | +0.047 [+0.012, +0.111] |
| iHS, `--max-extend 25000`, `--cutoff 0` | 0.833 | 0.490 | 0.103 | 0.013 | 0.360 | +0.035 [−0.009, +0.117] |
| iHS, `--max-extend 50000`, `--cutoff 0` | 0.937 | 0.590 | 0.077 | 0.020 | 0.406 | +0.081 [+0.032, +0.130] |
| iHS, `--max-extend 100000`, `--cutoff 0` | 0.953 | 0.563 | 0.030 | 0.040 | 0.397 | +0.072 [+0.032, +0.108] |
| iHS, `--max-extend 200000`, `--cutoff 0` | 0.950 | 0.357 | 0.010 | 0.053 | 0.342 | +0.017 [−0.028, +0.063] |
| class ratio, bound 50 kb | 0.877 | 0.590 | 0.137 | 0.013 | 0.404 | +0.079 [+0.008, +0.139] |
| class ratio, bound 100 kb | 0.947 | 0.640 | 0.070 | 0.020 | 0.419 | +0.094 [+0.048, +0.140] |
| class ratio, each side bounded at 50 kb | 0.933 | 0.607 | 0.077 | 0.020 | 0.409 | +0.084 [+0.034, +0.134] |

*Table 140. Second round, ±250 kb, `frac2`, as Table 138.*

| setting | ongoing to 0.7 | complete | old | soft from 5% | mean | mean minus default iHS |
|---|---|---|---|---|---|---|
| iHS, default | 0.913 | 1.000 | 0.037 | 0.087 | 0.509 | – |
| iHS, `--cutoff 0.3` | 0.907 | 1.000 | 0.067 | 0.110 | 0.521 | +0.012 [−0.037, +0.050] |
| iHS, `--max-extend 25000` | 0.900 | 1.000 | 0.200 | 0.013 | 0.528 | +0.019 [−0.042, +0.072] |
| iHS, `--max-extend 50000` | 0.937 | 1.000 | 0.120 | 0.040 | 0.524 | +0.015 [−0.037, +0.057] |
| iHS, `--max-extend 100000` | 0.963 | 1.000 | 0.097 | 0.080 | 0.535 | +0.026 [−0.012, +0.058] |
| iHS, `--max-extend 200000` | 0.967 | 1.000 | 0.077 | 0.120 | 0.541 | +0.032 [+0.003, +0.058] |
| iHS, `--max-extend 25000`, `--cutoff 0` | 0.900 | 1.000 | 0.197 | 0.013 | 0.527 | +0.018 [−0.042, +0.072] |
| iHS, `--max-extend 50000`, `--cutoff 0` | 0.917 | 1.000 | 0.113 | 0.037 | 0.517 | +0.007 [−0.033, +0.057] |
| iHS, `--max-extend 100000`, `--cutoff 0` | 0.957 | 1.000 | 0.077 | 0.087 | 0.530 | +0.021 [−0.019, +0.052] |
| iHS, `--max-extend 200000`, `--cutoff 0` | 0.963 | 1.000 | 0.040 | 0.127 | 0.532 | +0.023 [−0.003, +0.047] |
| class ratio, bound 50 kb | 0.897 | 1.000 | 0.213 | 0.020 | 0.532 | +0.023 [−0.041, +0.094] |
| class ratio, bound 100 kb | 0.947 | 1.000 | 0.123 | 0.043 | 0.528 | +0.019 [−0.037, +0.062] |
| class ratio, each side bounded at 50 kb | 0.923 | 1.000 | 0.117 | 0.037 | 0.519 | +0.010 [−0.034, +0.059] |

*Table 141. Second round, ±250 kb, `max`, as Table 138.*

| setting | ongoing to 0.7 | complete | old | soft from 5% | mean | mean minus default iHS |
|---|---|---|---|---|---|---|
| iHS, default | 0.873 | 0.990 | 0.010 | 0.050 | 0.481 | – |
| iHS, `--cutoff 0.3` | 0.473 | 0.967 | 0.023 | 0.023 | 0.372 | −0.109 [−0.151, −0.038] |
| iHS, `--max-extend 25000` | 0.613 | 0.980 | 0.067 | 0.013 | 0.418 | −0.062 [−0.230, −0.001] |
| iHS, `--max-extend 50000` | 0.693 | 0.977 | 0.023 | 0.013 | 0.427 | −0.054 [−0.093, +0.008] |
| iHS, `--max-extend 100000` | 0.890 | 0.990 | 0.033 | 0.033 | 0.487 | +0.006 [−0.053, +0.031] |
| iHS, `--max-extend 200000` | 0.897 | 1.000 | 0.023 | 0.040 | 0.490 | +0.009 [−0.020, +0.026] |
| iHS, `--max-extend 25000`, `--cutoff 0` | 0.613 | 0.980 | 0.063 | 0.013 | 0.417 | −0.063 [−0.230, −0.003] |
| iHS, `--max-extend 50000`, `--cutoff 0` | 0.673 | 0.977 | 0.023 | 0.010 | 0.421 | −0.060 [−0.107, −0.004] |
| iHS, `--max-extend 100000`, `--cutoff 0` | 0.843 | 0.987 | 0.017 | 0.027 | 0.468 | −0.013 [−0.080, +0.027] |
| iHS, `--max-extend 200000`, `--cutoff 0` | 0.890 | 0.997 | 0.013 | 0.043 | 0.486 | +0.005 [−0.026, +0.027] |
| class ratio, bound 50 kb | 0.503 | 0.950 | 0.033 | 0.010 | 0.374 | −0.107 [−0.288, −0.037] |
| class ratio, bound 100 kb | 0.677 | 0.973 | 0.027 | 0.010 | 0.422 | −0.059 [−0.124, +0.000] |
| class ratio, each side bounded at 50 kb | 0.673 | 0.980 | 0.023 | 0.010 | 0.422 | −0.059 [−0.109, −0.005] |

*Table 142. Second round: the difference in mean power between a `--max-extend`
setting and the class ratio at the nearest bound, with its interval.*

| difference in mean power | ±25 kb, frac2 | ±25 kb, max | ±250 kb, frac2 | ±250 kb, max |
|---|---|---|---|---|
| `--max-extend 25000` minus bound 50 kb | −0.018 [−0.051, +0.005] | −0.046 [−0.064, +0.013] | −0.004 [−0.029, +0.013] | +0.044 [−0.045, +0.082] |
| `--max-extend 50000` minus bound 50 kb | −0.073 [−0.100, −0.013] | −0.000 [−0.036, +0.062] | −0.008 [−0.052, +0.025] | +0.053 [+0.002, +0.198] |
| `--max-extend 50000` minus bound 100 kb | −0.003 [−0.022, +0.018] | −0.015 [−0.037, +0.017] | −0.004 [−0.024, +0.011] | +0.005 [−0.034, +0.056] |
| `--max-extend 100000` minus bound 100 kb | +0.007 [−0.027, +0.022] | −0.015 [−0.055, +0.027] | +0.007 [−0.021, +0.040] | +0.065 [+0.011, +0.105] |

*Table 143. Second round, ±25 kb, three maps, as Table 137.*

| setting | shift, hotspot (SD) | shift, cold (SD) | FPR uniform, frac2 | hotspot | cold | FPR uniform, max | hotspot | cold |
|---|---|---|---|---|---|---|---|---|
| iHS, default | −0.01 | −0.16 | 0.025 | 0.000 | 0.025 | 0.017 | 0.092 | 0.000 |
| iHS, `--cutoff 0.3` | −0.33 | +0.45 | 0.008 | 0.008 | 0.042 | 0.008 | 0.000 | 0.050 |
| iHS, `--max-extend 25000` | −0.03 | −0.03 | 0.025 | 0.008 | 0.025 | 0.017 | 0.083 | 0.008 |
| iHS, `--max-extend 50000` | +0.00 | −0.07 | 0.017 | 0.000 | 0.017 | 0.042 | 0.117 | 0.008 |
| iHS, `--max-extend 100000` | −0.01 | −0.23 | 0.025 | 0.000 | 0.025 | 0.017 | 0.083 | 0.000 |
| iHS, `--max-extend 200000` | −0.02 | −0.23 | 0.025 | 0.000 | 0.025 | 0.017 | 0.067 | 0.000 |
| iHS, `--max-extend 25000`, `--cutoff 0` | −0.12 | −0.02 | 0.025 | 0.008 | 0.025 | 0.017 | 0.042 | 0.008 |
| iHS, `--max-extend 50000`, `--cutoff 0` | −0.15 | +0.01 | 0.017 | 0.000 | 0.017 | 0.033 | 0.033 | 0.008 |
| iHS, `--max-extend 100000`, `--cutoff 0` | −0.13 | +0.06 | 0.017 | 0.000 | 0.017 | 0.025 | 0.075 | 0.017 |
| iHS, `--max-extend 200000`, `--cutoff 0` | −0.10 | +0.09 | 0.017 | 0.000 | 0.017 | 0.025 | 0.083 | 0.000 |
| class ratio, bound 50 kb | −0.08 | −0.06 | 0.008 | 0.000 | 0.025 | 0.008 | 0.033 | 0.017 |
| class ratio, bound 100 kb | −0.10 | −0.02 | 0.017 | 0.000 | 0.008 | 0.017 | 0.050 | 0.008 |
| class ratio, each side bounded at 50 kb | −0.15 | +0.01 | 0.017 | 0.000 | 0.008 | 0.033 | 0.033 | 0.008 |

*Table 144. Second round, ±250 kb, three maps, as Table 137.*

| setting | shift, hotspot (SD) | shift, cold (SD) | FPR uniform, frac2 | hotspot | cold | FPR uniform, max | hotspot | cold |
|---|---|---|---|---|---|---|---|---|
| iHS, default | −0.09 | +0.00 | 0.017 | 0.017 | 0.025 | 0.042 | 0.042 | 0.000 |
| iHS, `--cutoff 0.3` | −0.07 | +0.31 | 0.008 | 0.000 | 0.233 | 0.000 | 0.000 | 0.025 |
| iHS, `--max-extend 25000` | −0.01 | −0.02 | 0.008 | 0.000 | 0.025 | 0.033 | 0.008 | 0.000 |
| iHS, `--max-extend 50000` | −0.01 | −0.05 | 0.017 | 0.008 | 0.017 | 0.033 | 0.017 | 0.000 |
| iHS, `--max-extend 100000` | −0.03 | −0.14 | 0.017 | 0.008 | 0.025 | 0.033 | 0.033 | 0.000 |
| iHS, `--max-extend 200000` | −0.07 | −0.12 | 0.017 | 0.008 | 0.033 | 0.050 | 0.050 | 0.000 |
| iHS, `--max-extend 25000`, `--cutoff 0` | −0.02 | −0.02 | 0.008 | 0.000 | 0.025 | 0.033 | 0.008 | 0.000 |
| iHS, `--max-extend 50000`, `--cutoff 0` | −0.03 | +0.00 | 0.017 | 0.008 | 0.017 | 0.033 | 0.017 | 0.000 |
| iHS, `--max-extend 100000`, `--cutoff 0` | −0.03 | +0.03 | 0.017 | 0.008 | 0.025 | 0.025 | 0.025 | 0.000 |
| iHS, `--max-extend 200000`, `--cutoff 0` | −0.04 | +0.06 | 0.017 | 0.017 | 0.025 | 0.033 | 0.033 | 0.000 |
| class ratio, bound 50 kb | −0.02 | −0.04 | 0.000 | 0.000 | 0.025 | 0.025 | 0.008 | 0.000 |
| class ratio, bound 100 kb | −0.02 | −0.01 | 0.017 | 0.008 | 0.025 | 0.033 | 0.017 | 0.000 |
| class ratio, each side bounded at 50 kb | −0.03 | +0.00 | 0.017 | 0.008 | 0.017 | 0.033 | 0.025 | 0.000 |

*Table 145. Second round, agreement per locus between a setting and a class
ratio: the first 10 neutral and the first 10 complete-sweep replicates, all
cores within 250 kb. x against y; the slope is of x on y and the residuals
are of that fit.*

| pair | loci | Pearson r | Spearman r | slope of x on y | median abs residual | max abs residual |
|---|---|---|---|---|---|---|
| `--max-extend 50000 --cutoff 0` against class ratio, bound 50 kb | 10,592 | 0.9825 | 0.9824 | 0.4986 | 0.0442 | 0.233 |
| `--max-extend 25000 --cutoff 0` against class ratio, bound 50 kb | 10,592 | 0.9942 | 0.9940 | 0.4326 | 0.0197 | 0.209 |
| `--max-extend 100000 --cutoff 0` against class ratio, bound 100 kb | 10,592 | 0.9899 | 0.9904 | 0.4768 | 0.0391 | 0.240 |
| `--max-extend 50000 --cutoff 0` against class ratio, each side bounded at 50 kb | 10,592 | 0.9999 | 0.9999 | 0.4360 | 0.0013 | 0.111 |
| `--max-extend 50000` against `--max-extend 50000 --cutoff 0` | 10,592 | 0.9991 | 0.9993 | 1.0336 | 0.0084 | 0.107 |

**Findings.**

- **First round, against iHS at `--cutoff 0.3` (±25 kb).** The class ratio
  at 50 and 100 kb gains more than 0.03 in mean power under both region
  scores: +0.141 and +0.094 under `frac2`, +0.195 and +0.156 under `max`
  (Tables 135 and 136). At 200 kb it gains under `max` (+0.140) and by
  +0.028 under `frac2`, below the 0.03 of the rule. By type the gain is on
  complete sweeps (+0.130 to +0.147 under `frac2`, +0.433 to +0.507 under
  `max`, every interval above zero) and on the old sweep, clearly at 50 kb
  (+0.450 [+0.363, +0.547] under `frac2`, +0.183 [+0.067, +0.267] under
  `max`) and at 100 kb only under `frac2` (+0.223 [+0.113, +0.290]; +0.030
  [−0.017, +0.097] under `max`). It is not on the soft sweep from 5%
  (−0.033 to −0.017 under `frac2` with intervals including zero, −0.053 to
  −0.050 under `max` with intervals below zero). On the ongoing sweep it is
  +0.017 to +0.023 under `frac2` and, under `max`, only at 200 kb
  (+0.187 [+0.097, +0.317]; +0.143 and +0.157 at 50 and 100 kb with
  intervals including zero).
- **`--cutoff 0.3` is not better than the default on these sets**
  (mean 0.450 against 0.463 under `frac2`, 0.241 against 0.263 under
  `max`), unlike Section 3.7, and `--cutoff 0.5` is worse (0.375 and
  0.129). The class ratio at 50, 100 and 200 kb beats the default under
  `frac2` (0.591, 0.544, 0.478 against 0.463).
- **Maps, first round.** On the cold stretch iHS at `--cutoff 0.3` has
  false-positive rates of 0.108 under `frac2` and 0.092 under `max`, and
  its neutral loci shift by +0.50 SD; the class ratio is at most 0.025
  under both scores on that map, with shifts of −0.05 to +0.08. On the
  hotspot the class ratio is at 0.017 under `frac2` and at 0.033 to 0.058
  under `max`, against 0.033 for iHS at `--cutoff 0.3`; iHS at the default
  has 0.033 under `max` there (Table 137). `--cutoff 0.5` has 0.092 and 0.050 on
  the cold stretch.
- **`--max-extend` reproduces most of the gain within ±25 kb.** With the
  default cutoff, `--max-extend 25000` under `frac2` (+0.078 [+0.018,
  +0.111] over default iHS; the class ratio at 50 kb +0.096) and
  `--max-extend 50000` or `100000` under `max` (+0.079 each; the class ratio
  +0.079 to +0.094) give the class ratio's gain (Tables 138 and 139).
  `--cutoff 0` adds nothing: the two cutoffs agree to 0.01 or less at 25 and
  50 kb (r = 0.999 at 50 kb) and at 100 and 200 kb `--cutoff 0` is equal or
  worse.
- **The gain by type within ±25 kb.** Under `frac2` it comes from the old
  sweep (0.057 at the default, 0.430 at `--max-extend 25000`; +0.373
  [+0.193, +0.470]) and under `max` from the complete sweep (0.290 at the
  default, 0.580 to 0.610 at 50 to 100 kb). The soft sweep from 5% stays at
  or below 0.06 under every setting, and under `frac2` the shorter bounds
  lose 0.043 there at 25 and 50 kb with intervals below zero.
- **The best setting depends on the region score:** 25 kb under `frac2`
  (0.541 against 0.462) and 50 to 100 kb under `max` (0.404 against 0.325).
  Under `frac2`, 50 kb gains only +0.023, with the interval including zero.
  This was read off the tables after they were produced.
- **Within ±250 kb no setting gains comparably.** The default's score is
  0.509 under `frac2`, and the settings lie between 0.517 and 0.541, best
  `--max-extend 200000` at +0.032 [+0.003, +0.058] (Table 140). Under
  `max`, 25 and 50 kb are below the default (−0.062 [−0.230, −0.001] and
  −0.054 [−0.093, +0.008]), mostly on the ongoing sweep (−0.260 [−0.657,
  −0.097] and −0.180 [−0.287, +0.000]), and 100 and 200 kb equal it
  (+0.006 and +0.009, Table 141). The class ratio has no gain there either:
  +0.023 [−0.041, +0.094] at 50 kb under `frac2` and −0.107 [−0.288,
  −0.037] under `max`.
- **Round one's gain over `--cutoff 0.3` replicates on new seeds:** the
  class ratio at 50 kb is +0.145 under `frac2` and +0.224 under `max` in
  the second round, against +0.141 and +0.195 in the first (±25 kb; the
  second round's figures are the differences of the means of the class ratio
  and of iHS at `--cutoff 0.3` in Tables 138 and 139).
- **houki's bound is not the class ratio's, and the closer match is half the
  bound.** With the bound applied per side in the prototype (`side50k`) it
  matches `--max-extend 50000 --cutoff 0` at r = 0.9999 per locus (median
  residual 0.0013, in log10 units; houki stops at the first site at or
  past the limit; the slope 0.436 is log10 against the natural logarithm and
  does not affect standardised scores). Against the class ratio at 50 kb
  with both sides summed, r is 0.983 at `--max-extend 50000` and 0.994 at
  `--max-extend 25000` (Table 145). The settings differ from the class ratio
  by up to −0.073 [−0.100, −0.013] (`--max-extend 50000` minus the ratio
  at 50 kb, ±25 kb, `frac2`) and by +0.065 [+0.011, +0.105] under `max` at
  ±250 kb (`--max-extend 100000` minus the ratio at 100 kb) (Table 142).
- **Maps, second round.** At ±25 kb the false-positive rates of the
  `--max-extend` settings on the hotspot are 0.033 to 0.117 under `max`
  (default 0.092) and at most 0.008 under `frac2`; on the cold stretch they
  are at most 0.025. The shifts are −0.15 to +0.09 SD, except −0.23 on the
  cold stretch at `--max-extend 100000` and `200000` with the default
  cutoff (the default run: −0.16). At ±250 kb the rates are at most 0.050
  under `max` and 0.033 under `frac2` on every map for the `--max-extend`
  settings, against 0.233 on the cold stretch for iHS at `--cutoff 0.3`
  (Tables 143 and 144).
- **Cost (indication only).** On one neutral replicate of 2,000 haplotypes
  and 4 Mb, one thread, at load average 24 to 53, the scan time reported by
  houki was 0.089, 0.086 and 0.088 s at the default and 0.063, 0.065 and
  0.067 s at `--max-extend 50000`.
- **Limits.** The first round's region is the loci within 25 kb of the
  site, not the 250 kb of Section 2.5, and 45 of its 300 complete-sweep
  replicates have no locus in the region and score 0 for every method. The
  class ratio comes from a prototype without houki's gap rules. The second
  round ran only 100 haplotypes and bounds of 25 kb and above. The
  maps have 120 replicates each.

### 3.48 Scores that contrast no allele classes, against a null that knows the local rate

iHH12, and the scores built like it, contrast no two allele classes: they
read how long haplotypes are shared among all of them. On a uniform
recombination rate these are the strongest scores of the evaluations so far,
and they are the only ones with power on old sweeps and on soft sweeps from
5%. Where the recombination rate is low they mark neutral regions as sweeps
(Table 27), so on a real genome they flag cold regions. This experiment asked whether any of them beats iHH12 as houki
ships it on a genome with a varying rate, at the 1% yardstick of Section 2.5,
and with a standardisation that a real scan can have: houki's own, one that
needs a recombination map, and one that needs none. The plan below (the
scores, the constants, the standardisations, the region and window scores,
the sets, the replicate numbers and the decision rule) was written before
any of its replicates were simulated. It used houki 1.3.0, msprime and the
PBWT of each replicate's panel.

**Scores.** At a locus the sorted order and the divergence array of one side
give, for the *M* − 1 neighbouring pairs of that order, the distance *X* from
the locus to the first site at which they differ, capped at 1 Mb (houki's
`--max-extend`). Merging from the largest *X* down gives, after *j* + 1
merges, the number *P* of pairs still identical, the number of families
*k* = *M* − *j* − 1 and so EHH(*x*) = *P*(*x*)/*C* with *C* = *M*(*M* − 1)/2.
The scores of a locus are these.

| key | definition (per side; how the sides are combined is given) |
|---|---|
| `hscan` | Σ *loss*·*X* / *C*, the mean shared tract over all pairs, with no cutoff, summed over the two sides (the integral of Section 3.17 at K = 1, uncut) |
| `hscan05` | the same with every tract cut at the largest *x* with EHH(*x*) ≥ 0.05, summed over the sides: houki's iHH12 cutoff rule |
| `ibd25`, `ibd100` | EHH(*t*), the share of pairs sharing more than *t* on one side, averaged over the sides, *t* = 25 kb and 100 kb |
| `clock` | the mean over the rungs *k* ∈ {8, 12, 20} of log[EHH(*k*)(*k* + 1)/2], summed over the sides: EHH read at a fixed number of families instead of a fixed distance |
| `clockf` | the same over the rungs {3, 5, 8, 12, 20, 32, 50, …} up to *M*/2 |
| `clockm` | the same over the rungs of `clockf` up to *M*/8 (added after the first 1,000-haplotype result, see the deviations) |
| iHH12, iHS, nSL | houki 1.3.0 at its defaults, on the same replicates |

The tract of a pair is the distance to the first differing site, with no
trapezoid and no gap rule, for every score computed here; houki's own
statistics keep theirs, and the prototype's loci are houki's loci (the
first replicate of the map null gives the 2,725 loci of houki's iHH12 and
the same 2,725). The IBD rate is taken per side, which a scan can count with
one counter per core, rather than on a two-sided tract that needs the pairwise
matrix. The thresholds *t* are those of a two-sided tract of 50 and 200 kb,
halved. The ladder {8, 12, 20} is the one whose rungs sit inside
`--cutoff 0.05`; the longer ladders need a longer reach.

**Standardisations,** each fitted on the genome's neutral replicates (the
uniform map for the uniform set, deCODE segments drawn from the whole map for
the map sets, as a scan's reference is) and applied unchanged to every
scenario.

| key | what it is | needs |
|---|---|---|
| genome-wide (`gw`) | one mean and SD over all loci, as `houki norm` does for iHH12 | nothing |
| rate-decile (`dec`) | the neutral loci binned into ten deciles of the local recombination rate (the mean rate within 150 kb of the site, as Section 3.14 classes a segment); a locus is standardised against its own decile | the genome's map: this is what neutral simulations on the genome's own map give |
| density covariate (`cov`) | a regression of the raw score on log₁₀ of the local marker density (loci within 500 kb on each side, per bp, as `--density-norm`), standardised on the residual | nothing |

`scripts/simnull.py` was not run on this grid, which needs a null for every
one of thousands of simulated regions where the script builds cutoffs for a
scanned panel. The rate-decile null is the operational form of the same idea,
and it is generous to the candidates because it uses the simulation's true
rate. iHS and nSL are standardised in frequency bins on |*z*| and have no
figure under the density covariate (their cells are empty, not zero).

**Region and window scores.** The region is ±250 kb around the site
(Section 2.5), with the share of loci at *z* ≥ 2 (`frac2`), the mean of the
ten largest *z* (`top10`), the largest (`max`) and the mean (`mean`); every
candidate is one-sided, as iHH12 is. ±25 kb was also scored. Windows are a
fixed 100 kb grid with a random offset per replicate, ranked by houki's rule
(windows under 10 loci unranked, the rest ranked within 10 groups of locus
count) at the top 1% and 0.1% of neutral windows, summarised by the share of
extreme loci (`frac_extreme`, houki's), the largest (`wmax`), the mean of the
ten largest (`wtop10`) or the mean (`wmean`).

**Sets.** Replicate numbers start at 70,000 (fresh seeds). Constant size, human
rates, the 2 Mb region with 1 Mb flanks of Section 2.3. Five sweep types: an
ongoing hard sweep to 0.7 (s 0.01), a complete hard sweep (s 0.05), an old
complete sweep (s 0.01, 2,000 generations after fixation), and soft complete
sweeps from 1% and from 5% (s 0.05). The false-positive rate is measured on
neutral replicates of the lowest rate decile against the genome's 1%
threshold, nominal 0.01. Rate classes are the lowest decile (`dlo`), a middle
one (`dmid`) and the highest (`dhi`) of the local rate.

*Table 146. The replicate sets as run. Loci per replicate are the median of
the loci kept at MAF ≥ 0.05.*

| set | panel | neutral | sweeps | loci per replicate (median) |
|---|---|---|---|---|
| `maps` | 100 | 1,000 `d`, 500 `dlo`, 500 `dhi` | 15 × 300 | ~2,700 |
| `unif` | 100 | 1,000 | 5 × 300 | ~2,700 |
| `big` | 1,000 | 800 `d`, 600 `dlo` | 5 × 400 (`dmid`) | ~2,550 |
| `bigu` | 1,000 | 400 | 5 × 150 | ~2,550 |
| `mid3` | 300 | 600 `d`, 400 `dlo` | 5 × 250 (`dmid`) | ~2,650 |
| `bigr` | 1,000 | `big`'s, plus 400 `dhi` | 10 × 200 (`dlo`, `dhi`) | ~2,550 |
| `mid3u` | 300 | 600 (uniform) | 5 × 250 | ~2,650 |

20,050 regions of 4 Mb in all (2 Mb scored, 1 Mb flanks), about 1,700 s of
wall time at twelve processes for the simulation and the scans (0.66 s a
replicate at 100 haplotypes, 0.9 s at 300 and 1.6 s at 1,000) and 700 s
more for the scoring and the bootstraps. `bigr` shares `big`'s neutral and
middle-rate chunks, so the two sets are paired.

**Decision rule.** A candidate gains over houki's iHH12, taken with its best
region score, when the paired bootstrap 95% interval of the difference in
mean power over the five sweep types excludes zero and the estimate is at
least 0.05; power is at a 1% false-positive rate against the genome's neutral
replicates. A candidate is disqualified when its false-positive rate in the
lowest rate decile exceeds 0.03 at a nominal 0.01 under the standardisation
being tested. The bootstrap resamples the genome's neutral replicates (the
threshold moves) and every sweep scenario's replicates, with the same
resample for every candidate, 1,000 resamples. The claim that these scores are
the strongest would be refuted if none beat iHH12 by 0.05 under `gw` or `cov`
on the map set, and the claim that the gain is not calibration if none beat it
under `dec` either.

**Checks.** Three random panels of 16 haplotypes and 120 sites with a planted
clade, three cores each: `hscan` equals the mean of the exact pairwise tract
matrix to 1e-9, every `ibd<t>` the exact share to 1e-12, and the pair counts
at every distance equal direct haplotype comparison; the hierarchy equals
direct comparison. `allelefree.py check` runs these.

**Deviations from the plan, all declared.**

- `scripts/simnull.py` was not run on the grid (above); `dec` stands in for it.
- The chicken history of Section 3.35 was not run: its replicates come from a
  harness with other cells, region lengths and scores, and adapting the
  scoring did not fit the budget. No result here covers a large-*Ne* history
  or a closed line.
- The headline rate class (`dmid`) was named after the first table was
  produced. It follows Section 3.14's treatment of the classes and all three
  classes are reported in full, with the mean over all fifteen map scenarios
  in Table 148.
- A third clock ladder (`clockm`, *k* ≤ *M*/8) was added after the first
  1,000-haplotype result, for a cost reason (Table 159): the full ladder
  reaches *k* = *M*/2, which at 1,000 haplotypes means walking to 1 Mb. Both
  ladders of the plan are kept in every table.
- The 1,000-haplotype map set was enlarged from 150 to 400 replicates a sweep
  type after that result, with no change to the scores, standardisations,
  region scores or rule. The replicates added (sweeps 70,150 upwards, genome
  null 70,400 upwards, lowest decile 70,300 upwards) had not been simulated
  when the first table was read, so they are a held-out confirmation set,
  scored on their own (Table 155).
- Two sets were added after that result, to answer questions it raised: the
  map set at 300 haplotypes (`mid3`) with its uniform control (`mid3u`), and
  the rate classes at 1,000 haplotypes (`bigr`).
- In the first scoring pass iHS and nSL were standardised one-sided over all
  loci instead of in frequency bins on |*z*|. Nothing was reported from that
  pass, and after the fix the baselines reproduce Section 3.14.

**Results.** The headline class on the map sets is `dmid`, sweeps at a middle
local rate: the case a genome scan mostly faces. Figures for sweeps inside the
lowest decile (`dlo`) are not power alone, since there every uncalibrated
score is above the genome's threshold without a sweep, so Section 3.14 puts
such cells in brackets and so do these tables.

*Table 147. `maps`, 100 haplotypes, ±250 kb, power at a 1% false-positive rate
against the genome's neutral replicates (any deCODE segment), with houki's own
normalisation. Mean over the five sweep types at each rate class, and the share
of neutral regions of the lowest and highest rate decile above the genome's 1%
threshold (nominal 0.01). 300 replicates a sweep, 1,000 neutral, 500 per decile;
a cell is ±0.05, a row mean ±0.03, a rate ±0.01. `dlo` power is in brackets
where the rate there exceeds 0.03.*

| score | region | dlo | dmid | dhi | FPR dlo | FPR dhi |
|---|---|---|---|---|---|---|
| H-scan (uncut) | frac2 | (0.665) | 0.234 | 0.010 | 0.102 | 0.000 |
| H-scan (uncut) | top10 | (0.863) | 0.514 | 0.203 | 0.118 | 0.000 |
| H-scan, cutoff 0.05 | frac2 | (0.850) | 0.420 | 0.082 | 0.140 | 0.000 |
| H-scan, cutoff 0.05 | top10 | (0.893) | **0.621** | 0.281 | 0.100 | 0.000 |
| IBD rate 25 kb | frac2 | (0.775) | 0.525 | 0.201 | 0.034 | 0.000 |
| IBD rate 25 kb | top10 | 0.681 | 0.591 | 0.383 | **0.024** | 0.010 |
| IBD rate 100 kb | frac2 | (0.768) | 0.501 | 0.155 | 0.128 | 0.000 |
| IBD rate 100 kb | top10 | 0.656 | 0.530 | 0.252 | 0.016 | 0.000 |
| clock {8,12,20} | frac2 | 0.433 | 0.482 | 0.419 | 0.002 | 0.010 |
| clock, full ladder | frac2 | 0.457 | 0.506 | 0.470 | 0.002 | 0.014 |
| **iHH12** | frac2 | (0.696) | 0.297 | 0.027 | 0.098 | 0.000 |
| **iHH12** | top10 | (0.791) | 0.535 | 0.231 | 0.106 | 0.000 |
| **iHS** | frac2 | 0.420 | 0.446 | 0.411 | 0.010 | 0.008 |
| **nSL** | frac2 | 0.393 | 0.433 | 0.332 | 0.014 | 0.000 |

*Table 148. `maps`, 100 haplotypes, ±250 kb: mean power over the five sweep
types at a middle rate, and the paired bootstrap difference against houki's
iHH12 with its best region score (`top10`), 1,000 resamples. The last columns
repeat it for the mean over all fifteen map scenarios. Best region score per
candidate. "FPR" is the lowest rate decile under the same standardisation.*

| standardisation | score | region | dmid | diff vs iHH12 | 95% interval | all 15 | diff | FPR |
|---|---|---|---|---|---|---|---|---|
| genome-wide | **iHH12** | top10 | 0.529 | – | – | 0.514 | – | 0.106 |
| | H-scan, cutoff 0.05 | max | 0.636 | **+0.107** | +0.067 to +0.139 | 0.608 | +0.094 | 0.088 |
| | IBD rate 25 kb | max | 0.601 | +0.072 | +0.007 to +0.126 | 0.559 | +0.046 | **0.026** |
| | IBD rate 25 kb | top10 | 0.586 | +0.057 | −0.001 to +0.109 | 0.547 | +0.033 | **0.024** |
| | H-scan (uncut) | max | 0.524 | −0.006 | −0.051 to +0.047 | 0.533 | +0.019 | 0.136 |
| | clock, full ladder | frac2 | 0.508 | −0.021 | −0.075 to +0.031 | 0.480 | −0.034 | **0.002** |
| rate-decile | **iHH12** | top10 | 0.613 | – | – | 0.551 | – | 0.050 |
| | H-scan, cutoff 0.05 | max | 0.677 | +0.064 | +0.021 to +0.105 | 0.626 | +0.075 | 0.038 |
| | H-scan (uncut) | max | 0.634 | +0.021 | −0.013 to +0.069 | 0.573 | +0.023 | 0.034 |
| | IBD rate 25 kb | max | 0.609 | −0.004 | −0.059 to +0.053 | 0.560 | +0.009 | **0.026** |
| | IBD rate 100 kb | frac2 | 0.578 | −0.035 | −0.081 to +0.021 | 0.518 | −0.033 | 0.058 |
| | clock, full ladder | frac2 | 0.533 | −0.080 | −0.127 to −0.018 | 0.491 | −0.060 | **0.006** |
| density covariate | **iHH12** | top10 | 0.533 | – | – | 0.519 | – | 0.100 |
| | H-scan, cutoff 0.05 | max | 0.636 | +0.103 | +0.063 to +0.139 | 0.607 | +0.088 | 0.088 |
| | IBD rate 25 kb | max | 0.599 | +0.066 | +0.000 to +0.123 | 0.558 | +0.039 | 0.028 |
| | clock, full ladder | frac2 | 0.482 | −0.051 | −0.105 to +0.003 | 0.451 | −0.068 | 0.002 |

*Table 149. `maps`, 100 haplotypes, sweeps at a middle rate, each score with its
best region score, by sweep type; first with houki's normalisation, then with
the rate-decile null. 300 replicates a cell, ±0.05.*

| score | region | ongoing | complete | old | soft 1% | soft 5% |
|---|---|---|---|---|---|---|
| *genome-wide* | | | | | | |
| **iHH12** | top10 | 0.777 | 0.983 | 0.027 | 0.807 | 0.083 |
| H-scan, cutoff 0.05 | top10 | 0.890 | 1.000 | 0.327 | 0.797 | 0.090 |
| IBD rate 25 kb | top10 | 0.923 | 1.000 | **0.700** | 0.310 | 0.020 |
| IBD rate 100 kb | frac2 | 0.540 | 0.990 | 0.000 | 0.893 | 0.083 |
| clock, full ladder | frac2 | 0.917 | 1.000 | 0.080 | 0.517 | 0.017 |
| **iHS** | frac2 | 0.863 | 0.953 | 0.027 | 0.343 | 0.043 |
| *rate-decile null* | | | | | | |
| **iHH12** | top10 | 0.893 | 0.983 | 0.133 | **0.897** | **0.170** |
| H-scan, cutoff 0.05 | top10 | 0.920 | 1.000 | 0.417 | 0.857 | 0.127 |
| IBD rate 25 kb | top10 | 0.930 | 1.000 | **0.703** | 0.323 | 0.027 |
| IBD rate 100 kb | frac2 | 0.753 | 0.997 | 0.003 | 0.947 | 0.190 |
| clock, full ladder | frac2 | 0.947 | 1.000 | 0.133 | 0.563 | 0.030 |

*Table 150. `unif`, 100 haplotypes, uniform rate, ±250 kb, mean over the five
sweep types and per type, with houki's normalisation. 1,000 neutral and 300 per
sweep. iHH12's best region score here is the plain mean (0.748), so the
bootstrap baseline is that.*

| score | region | mean | ongoing | complete | old | soft 1% | soft 5% | diff vs iHH12 | 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| **iHH12** | mean | 0.748 | – | – | – | – | – | – | – |
| **iHH12** | frac2 | 0.723 | 0.960 | 1.000 | 0.167 | 1.000 | 0.490 | −0.026 | −0.055 to −0.005 |
| **iHH12** | top10 | 0.737 | 0.977 | 1.000 | 0.447 | 0.993 | 0.267 | −0.009 | −0.050 to +0.027 |
| H-scan (uncut) | top10 | 0.751 | 0.960 | 1.000 | 0.633 | 0.957 | 0.203 | +0.006 | −0.046 to +0.047 |
| H-scan, cutoff 0.05 | top10 | 0.749 | 0.970 | 1.000 | 0.710 | 0.943 | 0.120 | +0.006 | −0.053 to +0.063 |
| IBD rate 100 kb | frac2 | 0.733 | 0.937 | 1.000 | 0.027 | 1.000 | **0.700** | −0.018 | −0.051 to +0.007 |
| IBD rate 25 kb | frac2 | 0.723 | 0.973 | 1.000 | 0.490 | 0.967 | 0.187 | −0.025 | −0.065 to +0.013 |
| clock, full ladder | frac2 | 0.510 | 0.907 | 1.000 | 0.070 | 0.520 | 0.053 | −0.238 | −0.288 to −0.181 |
| **iHS** | frac2 | 0.453 | 0.863 | 1.000 | 0.020 | 0.340 | 0.040 | −0.293 | −0.339 to −0.252 |
| **nSL** | frac2 | 0.481 | 0.960 | 1.000 | 0.043 | 0.357 | 0.043 | −0.266 | −0.313 to −0.225 |

*Table 151. Detection of the 100 kb window holding the selected site at the top
1% / top 0.1% of neutral windows, ranked by houki's rule. 100 haplotypes; the
map set's sweeps at a middle rate, mean over the five sweep types. The realised
share of neutral windows above the cutoff is 0.0101 to 0.0103 at 1% and 0.0009
to 0.0012 at 0.1%, except for the share of extreme loci (`frac_extreme`) and
where the share has few distinct values.*

| score | window score | uniform rate | map segments, genome-wide | map segments, rate-decile |
|---|---|---|---|---|
| **iHH12** | frac_extreme | 0.668 / 0.125 | 0.041 / 0.000 | 0.079 / 0.000 |
| **iHH12** | wmax | 0.701 / 0.600 | 0.406 / 0.310 | 0.444 / 0.298 |
| **iHH12** | wmean | 0.690 / 0.618 | 0.374 / 0.277 | 0.410 / 0.276 |
| H-scan (uncut) | wmean | 0.703 / 0.602 | 0.315 / 0.243 | 0.382 / 0.245 |
| H-scan, cutoff 0.05 | wmax | 0.705 / 0.560 | 0.493 / 0.378 | 0.506 / 0.392 |
| IBD rate 25 kb | wmean | 0.625 / 0.500 | 0.461 / 0.298 | 0.467 / 0.300 |
| IBD rate 25 kb | frac_extreme | 0.597 / 0.509 | 0.393 / 0.091 | 0.405 / 0.093 |
| IBD rate 100 kb | wmean | 0.653 / 0.593 | 0.401 / 0.301 | 0.413 / 0.326 |
| clock, full ladder | wmean | 0.450 / 0.381 | 0.391 / 0.304 | 0.391 / 0.321 |
| **iHS** | wmean | 0.386 / 0.327 | 0.329 / 0.250 | 0.337 / 0.271 |

*Table 152. `big`, 1,000 haplotypes, deCODE segments, sweeps at a middle rate,
±250 kb. The first 1,000-haplotype result (150 replicates a sweep, 400 neutral,
300 in the decile; a cell is ±0.08, a mean ±0.05): mean power over the five
sweep types, the paired bootstrap difference against iHH12 with its best region
score (`max`) and the false-positive rate in the lowest decile. The stored
scores are standardised on the enlarged reference of Table 155, so they
reproduce this table within 0.01 in power under houki's normalisation and
within 0.04 under the rate-decile null; this table is the first result as
read.*

| standardisation | score | region | mean | diff vs iHH12 | 95% interval | FPR dlo |
|---|---|---|---|---|---|---|
| genome-wide | **iHH12** | max | 0.473 | – | – | 0.077 |
| | clock, full ladder | mean | **0.655** | **+0.183** | +0.061 to +0.301 | 0.030 |
| | clock, *k* ≤ *M*/8 | mean | 0.615 | **+0.143** | +0.025 to +0.257 | **0.000** |
| | IBD rate 25 kb | top10 | 0.620 | **+0.147** | +0.023 to +0.265 | 0.013 |
| | clock {8,12,20} | mean | 0.508 | +0.035 | −0.088 to +0.160 | 0.000 |
| | H-scan, cutoff 0.05 | max | 0.513 | +0.040 | −0.033 to +0.140 | 0.037 |
| | H-scan (uncut) | max | 0.437 | −0.036 | −0.140 to +0.063 | 0.053 |
| rate-decile | **iHH12** | max | 0.572 | – | – | 0.033 |
| | clock, full ladder | mean | **0.668** | **+0.096** | +0.029 to +0.176 | 0.010 |
| | clock, *k* ≤ *M*/8 | mean | 0.645 | **+0.073** | +0.005 to +0.165 | **0.007** |
| | H-scan, cutoff 0.05 | max | 0.633 | +0.062 | +0.013 to +0.105 | 0.017 |
| | IBD rate 25 kb | top10 | 0.632 | +0.061 | −0.013 to +0.155 | 0.010 |
| | clock {8,12,20} | frac2 | 0.558 | −0.014 | −0.092 to +0.087 | 0.003 |

*Table 153. `big`, by sweep type, best region score per statistic, rate-decile
null (genome-wide in brackets where it differs by more than 0.1). The first
result, as Table 152.*

| score | region | ongoing | complete | old | soft 1% | soft 5% |
|---|---|---|---|---|---|---|
| **iHH12** | top10 | 0.853 (0.673) | 0.920 | 0.093 | 0.860 (0.720) | 0.120 |
| clock, *k* ≤ *M*/8 | frac2 | 0.987 | 1.000 | 0.080 | 0.920 | 0.107 |
| clock, full ladder | frac2 | 0.980 | 1.000 | 0.020 | 0.973 | **0.227** |
| clock {8,12,20} | frac2 | 0.987 | 1.000 | 0.327 | 0.440 | 0.013 |
| IBD rate 25 kb | top10 | 0.960 | 1.000 | **0.807** | 0.340 | 0.020 |
| H-scan, cutoff 0.05 | top10 | 0.740 | 1.000 | 0.087 | 0.600 | 0.020 |

*Table 154. `bigu`, 1,000 haplotypes, uniform rate (the control at this panel
size), mean over the five sweep types, against iHH12's best region score
(`max`, 0.761). 150 replicates a sweep.*

| score | region | mean | diff | 95% interval |
|---|---|---|---|---|
| H-scan (uncut) | top10 | **0.818** | **+0.056** | +0.021 to +0.103 |
| H-scan (uncut) | mean | 0.815 | +0.053 | −0.031 to +0.124 |
| IBD rate 100 kb | mean | 0.773 | +0.011 | −0.041 to +0.063 |
| H-scan, cutoff 0.05 | top10 | 0.786 | +0.025 | −0.027 to +0.077 |
| clock, full ladder | mean | 0.681 | −0.080 | −0.139 to −0.023 |
| clock, *k* ≤ *M*/8 | mean | 0.645 | −0.117 | −0.153 to −0.060 |
| IBD rate 25 kb | mean | 0.687 | −0.075 | −0.120 to −0.012 |
| clock {8,12,20} | mean | 0.570 | −0.191 | −0.261 to −0.121 |

*Table 155. `big` enlarged, 1,000 haplotypes, sweeps at a middle rate, ±250 kb.
"pooled" is all 400 replicates a sweep type, "held out" only the 250 that no
earlier table saw (with their own neutral sets of 400 and 300). Each candidate
with its best region score; the difference is against iHH12 with its best
(`max`).*

| standardisation | score | region | pooled | diff [95%] | FPR dlo | held out | diff [95%] | FPR dlo |
|---|---|---|---|---|---|---|---|---|
| genome-wide | **iHH12** | max | 0.479 | – | 0.072 | 0.472 | – | 0.080 |
| | clock, *k* ≤ *M*/8 | mean | **0.629** | +0.151 [+0.079, +0.222] | **0.000** | **0.634** | +0.150 [+0.074, +0.202] | **0.000** |
| | clock, full ladder | frac2 | 0.652 | +0.173 [+0.101, +0.245] | 0.015 | 0.663 | +0.178 [+0.097, +0.231] | 0.023 |
| | clock, full ladder | mean | 0.675 | +0.196 [+0.124, +0.264] | 0.037 | 0.687 | +0.199 [+0.121, +0.248] | 0.043 |
| | IBD rate 25 kb | top10 | 0.586 | +0.107 [+0.023, +0.185] | 0.015 | 0.562 | +0.065 [−0.094, +0.153] | 0.010 |
| | IBD rate 100 kb | max | 0.577 | +0.098 [+0.027, +0.159] | 0.058 | 0.586 | +0.098 [+0.026, +0.150] | 0.077 |
| | H-scan, cutoff 0.05 | max | 0.525 | +0.046 [−0.012, +0.095] | 0.067 | 0.562 | +0.064 [−0.022, +0.102] | 0.093 |
| | clock {8,12,20} | mean | 0.521 | +0.043 [−0.040, +0.117] | 0.002 | 0.517 | +0.043 [−0.045, +0.110] | 0.003 |
| rate-decile | **iHH12** | max | 0.573 | – | **0.023** | 0.567 | – | **0.017** |
| | clock, *k* ≤ *M*/8 | mean | **0.656** | **+0.083** [+0.030, +0.128] | **0.005** | **0.668** | **+0.095** [+0.026, +0.181] | **0.007** |
| | clock, full ladder | mean | 0.687 | +0.114 [+0.062, +0.154] | 0.027 | 0.695 | +0.123 [+0.057, +0.205] | 0.037 |
| | clock, full ladder | frac2 | 0.662 | +0.089 [+0.035, +0.131] | 0.010 | 0.684 | +0.108 [+0.038, +0.193] | 0.023 |
| | H-scan, cutoff 0.05 | max | 0.651 | +0.078 [+0.041, +0.112] | 0.017 | 0.661 | +0.081 [+0.040, +0.122] | 0.017 |
| | H-scan (uncut) | max | 0.632 | +0.058 [+0.011, +0.098] | 0.028 | 0.636 | +0.064 [+0.015, +0.118] | 0.030 |
| | IBD rate 25 kb | max | 0.602 | +0.029 [−0.073, +0.089] | 0.017 | 0.592 | −0.036 [−0.223, +0.109] | 0.017 |
| | clock {8,12,20} | mean | 0.560 | −0.014 [−0.068, +0.036] | 0.007 | 0.564 | −0.006 [−0.073, +0.077] | 0.010 |

*Table 156. Mean power over the five sweep types at a middle rate by panel size,
with houki's normalisation and with the rate-decile null; the difference against
iHH12 with its best region score and the false-positive rate in the lowest
decile. 100 haplotypes: 300 replicates a type; 300: 250; 1,000: 400.*

| panel | standardisation | score | region | power | diff vs iHH12 | 95% interval | FPR dlo |
|---|---|---|---|---|---|---|---|
| 100 | genome-wide | **iHH12** | top10 | 0.529 | – | – | 0.106 |
| | | clock, *k* ≤ *M*/8 | – | not run | | | |
| | | clock, full ladder | frac2 | 0.508 | −0.021 | −0.075 to +0.031 | 0.002 |
| | rate-decile | **iHH12** | top10 | 0.613 | – | – | 0.050 |
| | | clock, full ladder | frac2 | 0.533 | −0.080 | −0.127 to −0.018 | 0.006 |
| 300 | genome-wide | **iHH12** | max | 0.486 | – | – | 0.075 |
| | | clock, *k* ≤ *M*/8 | mean | 0.549 | +0.063 | −0.008 to +0.150 | 0.003 |
| | | clock, full ladder | mean | 0.619 | **+0.132** | +0.072 to +0.220 | **0.000** |
| | | IBD rate 25 kb | top10 | 0.604 | **+0.118** | +0.023 to +0.215 | 0.030 |
| | rate-decile | **iHH12** | max | 0.500 | – | – | 0.010 |
| | | clock, *k* ≤ *M*/8 | mean | 0.577 | **+0.077** | +0.014 to +0.150 | 0.013 |
| | | clock, full ladder | mean | 0.662 | **+0.162** | +0.108 to +0.230 | 0.015 |
| | | IBD rate 25 kb | top10 | 0.604 | **+0.104** | +0.006 to +0.194 | 0.030 |
| 1,000 | genome-wide | **iHH12** | max | 0.479 | – | – | 0.072 |
| | | clock, *k* ≤ *M*/8 | mean | 0.629 | **+0.151** | +0.079 to +0.222 | **0.000** |
| | rate-decile | **iHH12** | max | 0.573 | – | – | 0.023 |
| | | clock, *k* ≤ *M*/8 | mean | 0.656 | **+0.083** | +0.030 to +0.128 | 0.005 |

*Table 157. `bigr`, 1,000 haplotypes, by the local rate at the sweep, mean over
the five sweep types, each score with its best region score, rate-decile null;
the difference is against iHH12 (`max`) in the same class. 200 replicates a type
at the low and high classes, 400 at the middle.*

| score | region | lowest decile | middle | highest decile | diff at the highest |
|---|---|---|---|---|---|
| **iHH12** | max | 0.592 | 0.573 | 0.295 | – |
| clock, *k* ≤ *M*/8 | mean | 0.606 | 0.656 | **0.564** | **+0.269** [+0.218, +0.316] |
| clock, full ladder | mean | 0.691 | 0.687 | 0.596 | +0.301 [+0.239, +0.344] |
| clock {8,12,20} | mean | 0.525 | 0.560 | 0.381 | +0.086 [+0.029, +0.142] |
| IBD rate 25 kb | max | 0.655 | 0.602 | 0.384 | +0.089 [−0.009, +0.153] |
| H-scan, cutoff 0.05 | max | 0.713 | 0.652 | 0.330 | +0.035 [+0.001, +0.068] |

*Table 158. `mid3u`, 300 haplotypes, uniform rate (the control for Table 156),
600 neutral and 5 × 250 sweeps, houki's normalisation; iHH12's best region score
(`max`, 0.752) is the baseline.*

| score | region | mean | diff | 95% interval |
|---|---|---|---|---|
| H-scan (uncut) | top10 | 0.793 | +0.041 | −0.012 to +0.085 |
| IBD rate 25 kb | mean | 0.756 | +0.003 | −0.066 to +0.058 |
| H-scan, cutoff 0.05 | mean | 0.769 | +0.017 | −0.041 to +0.074 |
| clock, full ladder | mean | 0.631 | −0.121 | −0.168 to −0.066 |
| clock, *k* ≤ *M*/8 | mean | 0.583 | −0.169 | −0.225 to −0.112 |
| **iHS** | mean | 0.526 | −0.226 | −0.281 to −0.176 |

*Table 159. The reach and the work of each score in a PBWT walk, median per core
and side, 15 neutral replicates on deCODE segments (replicate numbers from
80,000, so none of the power sets' replicates is reused), loci at MAF ≥ 0.05.
"reach" is the distance the walk must cover for the score to be exact, "splits"
the family splits inside it (the work per core) and "sites" the number of sites
at which the core is visited. `cut05` is the reach of houki's own iHH12 rule and
the reference row; the clock rungs are given by *k*, and *M*/8 is 12 at 100
haplotypes, 37 at 300 and 125 at 1,000.*

| quantity | 100 hap | | | 300 hap | | | 1,000 hap | | |
|---|---|---|---|---|---|---|---|---|---|
| | reach kb | splits | sites | reach kb | splits | sites | reach kb | splits | sites |
| `cut05` (iHH12's reach) | 55.5 | 28.0 | 24.0 | 71.4 | 39.5 | 48.5 | 73.1 | 55.5 | 27.5 |
| uncut (H-scan) | 1000.0 | 99.0 | 1554.0 | 1000.0 | 299.0 | 1423.0 | 1000.0 | 999.0 | 1388.0 |
| IBD rate 25 kb | 25.0 | 14.0 | 12.5 | 25.0 | 14.0 | 13.0 | 25.0 | 17.0 | 12.0 |
| IBD rate 100 kb | 100.0 | 38.2 | 48.0 | 100.0 | 48.0 | 51.0 | 100.0 | 65.8 | 48.0 |
| clock *k* = 12 | 14.8 | 11.0 | 7.5 | 15.7 | 11.0 | 6.5 | 12.9 | 11.0 | 6.5 |
| clock *k* = 20 | 37.7 | 19.0 | 13.5 | 34.9 | 19.0 | 11.0 | 26.2 | 19.0 | 10.5 |
| clock *k* = 37 | 96.1 | 36.0 | 66.0 | 58.9 | 36.0 | 44.5 | 49.8 | 37.0 | 17.5 |
| clock *k* = 50 | 141.0 | 49.0 | 110.0 | 103.2 | 49.0 | 63.0 | 67.3 | 50.0 | 22.5 |
| clock *k* = 125 | – | – | – | 299.7 | 124.0 | 230.0 | 151.9 | 125.0 | 43.0 |
| clock *k* = 150 (*M*/2 at 300) | – | – | – | 423.5 | 149.0 | 331.0 | 214.5 | 150.0 | 51.5 |
| clock *k* = 500 (*M*/2 at 1,000) | – | – | – | – | – | – | 1000.0 | 999.0 | 1252.0 |

**Findings, with houki's own normalisation (Tables 147 to 149).**

- The harness reproduces the published numbers: iHH12's false-positive rate in
  the lowest decile is 0.098 against Section 3.14's 0.098, iHS's 0.010 against
  0.006, nSL's 0.014 against 0.022, and iHS's power at a middle rate 0.446
  against 0.50 (Table 28, seven sweep types there against five here).
- The share of extreme loci cannot be used for these scores: iHH12 and the
  H-scan reach 0.297 and 0.234 with `frac2` against 0.535 and 0.514 with
  `top10`, because `frac2` saturates (Section 3.46). Every comparison uses each
  score's best region score.
- Two candidates are more powerful than iHH12 at a middle rate, and both
  inherit its defect. The H-scan cut at houki's cutoff reaches 0.621 against
  iHH12's 0.535, but 0.100 of neutral regions of the lowest decile pass the
  genome's 1% threshold; the uncut H-scan is no more powerful than iHH12
  (0.514) and the worst calibrated (0.118).
- The per-side IBD rate at 25 kb is calibrated and at least as powerful: 0.591
  with `top10`, false-positive rate 0.024. It is the only score in Table 147
  above iHH12 at a middle rate and within the 0.03 bound. With the clock scores
  (0.419 and 0.470) it is the only one with power at a high local rate (0.383
  against iHH12's 0.231).
- The clock score is the best calibrated of the study (0.002 in the lowest
  decile, 0.010 to 0.014 in the highest) and its power is flat across rate
  classes (0.433, 0.482, 0.419 for `clock`; 0.457, 0.506, 0.470 for `clockf`).
  At 100 haplotypes it is no more powerful than iHS (0.482 against 0.446) and
  far below iHH12 at a middle rate.
- Under houki's normalisation with the 100-haplotype panel, the H-scan at the
  cutoff gains +0.107 [+0.067, +0.139] and the IBD rate at 25 kb +0.072
  [+0.007, +0.126] over iHH12 at a middle rate (Table 148). The first is
  disqualified (false-positive rate 0.088) and the second's interval includes
  zero over all fifteen map scenarios (+0.046 [−0.008, +0.093]).

**Findings, with a null that knows the local rate (Table 148).**

- A null that knows the local rate lifts iHH12 from 0.529 to 0.613 at a middle
  rate and its false-positive rate in the lowest decile from 0.106 to 0.050.
  It lifts the candidates by 0.008 (the IBD rate at 25 kb, `max`), 0.025 (the
  clock score), 0.041 (the H-scan at the cutoff) and 0.110 (the uncut H-scan,
  0.524 to 0.634, whose rate falls from 0.136 to 0.034). The two scores the
  uncalibrated reference served worst, iHH12 and the uncut H-scan, gain most:
  the gap under houki's normalisation is in part a calibration gap.
- With that null no candidate passes the rule. The only estimate above +0.05
  with an interval that excludes zero is the H-scan cut at the cutoff (+0.064
  at a middle rate, +0.075 over all fifteen scenarios), and its
  false-positive rate in the lowest decile is 0.038, above the 0.03 bound: it
  is disqualified under the standardisation being tested, as is iHH12 itself
  at 0.050.
- The density covariate does nothing for the recombination rate. iHH12's
  false-positive rate in the lowest decile is 0.100 against 0.106 without it,
  its power is unchanged (0.533 against 0.529), and every candidate's figures
  are within ±0.01 of the genome-wide ones. A covariate of marker density
  cannot stand in for a map: the mutation rate is uniform in these regions and
  a cold region is not a sparse one.
- Even the rate-decile null leaves iHH12 and the H-scan above 0.03 in the
  lowest decile (0.050 and 0.034 to 0.038).

**Findings by sweep type (Table 149) and on a uniform rate (Table 150).**

- The IBD rate at 25 kb has by far the most power on an old complete sweep
  under rate variation (the H-scan at the cutoff reaches 0.327 and 0.417 with the
  two nulls): 0.700 against iHH12's 0.027 with houki's
  normalisation, 0.703 against 0.133 with the rate-decile null (iHS 0.027 and
  0.030, nSL 0.063 and 0.063 with `frac2`). It pays on soft sweeps from 1%
  (0.310 and 0.323 against iHH12's 0.807 and 0.897) and on soft sweeps from 5%
  (0.020 and 0.027 against 0.083 and 0.170).
- No score of this evaluation detects soft sweeps from 5% under rate variation
  at 100 haplotypes: the best cell of any candidate on that type is 0.190 (the
  IBD rate at 100 kb, rate-decile null) against iHH12's 0.170, and 0.083
  against 0.083 with houki's normalisation. On a uniform rate the IBD rate at
  100 kb keeps an advantage there (0.700 against iHH12's 0.490, Table 150).
- The clock score's power sits on ongoing and complete sweeps (0.917 to 1.000)
  and it has nothing on old sweeps or soft sweeps from 5% (0.080, 0.133 and
  0.017, 0.030 under the two nulls).
- On a uniform rate nothing beats iHH12 in the mean at 100 haplotypes. The
  pair-length scores are within 0.03 of it (+0.006 for both H-scans,
  −0.018 and −0.025 for the IBD rates with `frac2`) and the clock score is
  0.238 below it (Table 150).
- The sweep-type profiles differ sharply where the means agree: the H-scan is
  worth +0.19 to +0.26 over iHH12 on an old complete sweep (0.633 and 0.710
  against 0.447) and the IBD rate at 100 kb +0.21 on a soft sweep from 5%
  (0.700 against 0.490), while losing 0.42 on old sweeps (0.027 against 0.447).
  The clock score's weakness is the same on a uniform rate as on a map: soft
  sweeps (0.520 and 0.053) and old sweeps (0.070).

**Findings on windows (Table 151).**

- The window grid repeats the region result: under rate variation with a
  rate-aware null the IBD rate by a window mean reaches 0.467, iHH12 by its
  largest score 0.444 and the IBD rate at 100 kb 0.413 (the H-scan at the
  cutoff, by its largest score, 0.506). On a uniform rate at the top 1% the
  H-scans (0.703 to 0.717 by their best summary) and iHH12 (0.701) are level,
  and the IBD rates are at 0.653 and 0.625.
- houki's default window score fails again for every allele-free score, not
  only for iHH12. At the top 0.1% the share of extreme loci gives iHH12 0.125
  on a uniform rate and 0.000 under rate variation, the uncut H-scan 0.177 on
  a uniform rate (0.000 under rate variation) and the IBD rate at 100 kb
  0.000 in both, against 0.561 to 0.618 on a uniform rate and 0.243 to 0.337
  under rate variation (genome-wide) for the other summaries of these three
  scores; iHH12's realised neutral share falls to 0.0007 and 0.0000 because
  whole windows tie at 1.00. The exception is the IBD rate at 25 kb, whose share does not
  saturate (0.509 at 0.1% on a uniform rate, 0.091 under rate variation): its
  values are a bounded rate, not an integral, so fewer of its loci are extreme
  at once.
- On the map a window mean is the best summary for the IBD rate and the clock
  score, and the largest value for iHH12 and the H-scan.

**Findings at 1,000 haplotypes (Tables 152 to 155).**

- At 1,000 haplotypes under rate variation the clock score beats iHH12 even
  with a null that knows the rate: by +0.073 (`clockm`) and +0.096 (`clockf`)
  in the first result, with intervals excluding zero, and false-positive
  rates in the lowest decile of 0.007 and 0.010 against iHH12's 0.033
  (Table 152). The lower end of the first interval is +0.005, so the effect
  is established but its size is not.
- The ladder has to scale with the panel. The pre-registered ladder {8, 12, 20}
  gains nothing at a middle rate (+0.035 and −0.014 here, intervals including
  zero): at 1,000 haplotypes those three rungs read only the first 30 kb of the
  hierarchy. It gains at the highest rate decile (+0.086 [+0.029, +0.142],
  Table 157).
- The gain is not a gain on a uniform rate: at the same panel size with a
  uniform rate the clock score is 0.080 to 0.191 below iHH12 (Table 154).
- Only the full ladder of the clock score is above iHH12 on soft sweeps from 5%
  under rate variation at 1,000 haplotypes (0.227 against 0.120; the scaled
  ladder 0.107; Table 153).
- The IBD rate at 25 kb repeats its 100-haplotype profile: +0.147 under
  houki's normalisation (false-positive rate 0.013) but only +0.061 with an
  interval including zero under the rate-aware null, and 0.807 against
  iHH12's 0.093 on old complete sweeps.
- On a uniform rate at 1,000 haplotypes the uncut H-scan gains +0.056
  [+0.021, +0.103] over iHH12, the one gain by the rule on a uniform rate. The
  same score has the worst cold-region false-positive rate of the study (0.118
  to 0.136 at 100 haplotypes, 0.053 at 1,000).
- The clock score with the scaled ladder holds on the held-out replicates
  under both nulls, with the same size: +0.151 and +0.150 under houki's
  normalisation, +0.083 and +0.095 with the rate-aware one, and a
  false-positive rate in the lowest decile of 0.000 to 0.007 against iHH12's
  0.072 and 0.023 (Table 155). By the rule it is a gain on the pooled set and
  on the confirmation set separately under both nulls. The full ladder read by
  `frac2` is too (+0.173 and +0.178 under houki's normalisation with
  false-positive rates 0.015 and 0.023, +0.089 and +0.108 under the rate-aware
  null with 0.010 and 0.023); the H-scans pass with the rate-aware null only.
- The full ladder gains more (+0.114 to +0.199) but its false-positive rate in
  the lowest decile touches or crosses the bound with its best region score
  (0.027 to 0.043), and it costs 45 times iHH12's site visits at 1,000
  haplotypes (Table 159).
  Read by the share of extreme loci it stays inside the bound (0.010 and
  0.023) and still gains +0.089 to +0.108.
- At 1,000 haplotypes the H-scan cut at the cutoff also passes the rule with a
  rate-aware null (+0.078 and +0.081, false-positive rate 0.017), where at 100
  haplotypes it was disqualified at 0.038; the uncut H-scan passes too
  (+0.058 and +0.064, false-positive rates 0.028 and 0.030). The larger panel
  narrows the gap between a region of low rate and the rest for every score,
  iHH12 included (its own rate falls from 0.050 to 0.023), so the calibration
  bound separates fewer candidates there.
- **Where the 0.03 bound decides, it decides on thin evidence.** With 600
  neutral replicates in the decile the standard error of a rate near 0.03 is
  about 0.007, and the same score moves between 0.027 and 0.043 (the full
  ladder, `mean`) between the pooled and the held-out sets. A verdict that rests
  on which side of 0.03 a score falls reads as "about the bound": it decided on
  ±0.007.

**Findings by panel size and local rate (Tables 156 to 158).**

- The crossover is between 100 and 300 haplotypes. At 100 the clock score is
  0.02 to 0.08 behind iHH12; at 300 it is 0.08 to 0.16 ahead with a rate-aware
  null and 0.06 to 0.13 ahead with houki's own; at 1,000 it is 0.08 to 0.20
  ahead. On a uniform rate at 300 haplotypes the clock score loses 0.121 to
  0.169 (Table 158) and nothing gains at all, so what crosses over is the rate
  dependence, not the statistic's power.
- The clock score's advantage is almost entirely at a high local rate. At 1,000
  haplotypes, with the rate-decile null, it is level with iHH12 where the rate
  is lowest (0.606 against 0.592), 0.083 ahead at a middle rate and 0.269
  ahead where the rate is highest (0.564 against 0.295; Table 157), because a high rate
  shortens a sweep's footprint in base pairs while leaving the number of
  families it collapses unchanged.
- The IBD rate's gain at 300 haplotypes sits exactly on the disqualification
  bound (0.030 in the lowest decile) with a lower interval end of +0.006, and
  at 1,000 haplotypes with a rate-aware null it does not gain at all.

**Cost inside the scan (Table 159).** houki's engine updates the PBWT of a site
over *M* haplotypes and then, for each active core, consumes the families that
split at that site, with the two part sizes and the distance in hand. A
score adds work by how far outward the walk must go and by how many splits and
sites lie inside that reach.

- The per-side IBD rate at 25 kb is the cheapest statistic in the study: its
  reach is 25 kb against 55.5 to 73.1 kb for iHH12's, and it visits half as
  many sites (12.5 against 24.0 at 100 haplotypes, 12.0 against 27.5 at
  1,000), because the walk stops at *t*. Per core it needs one counter and one
  comparison of the split's distance against *t*; two thresholds are two
  counters.
- The clock score at *k* ≤ *M*/8 costs about what iHH12 costs. At 300
  haplotypes it is less (44.5 site visits against 48.5, 36 splits against
  39.5, a reach of 59 kb against 71 kb); at 1,000 it is 1.6 times the site
  visits and 2.3 times the splits (43 against 27.5, 125 against 55.5). It needs
  no second pass, no sort, no map and no ancestral allele.
- The full ladder is not cheap at a large panel: at 1,000 haplotypes *k* = 500
  is reached at the 1 Mb bound after 999 splits and 1,252 site visits, 45
  times iHH12's 27.5, which makes it the uncut integral in disguise. Its extra +0.023
  over the scaled ladder (Table 152) costs that.
- The uncut H-scan is the most expensive score: its reach is the
  `--max-extend` bound and it visits 1,388 to 1,554 sites per core and side
  against iHH12's 24.0 to 48.5, because the curve is followed until every
  family is a singleton. The affordable version is the H-scan cut at the cutoff, which
  is houki's own reach and is the one disqualified at 100 haplotypes.
- Any of them would add the same shape to houki: one more accumulator per
  active core (the all-haplotype class), its own stopping rule and a
  normalisation path. iHH12's normalisation is a single bin, which these
  scores need too, so `houki norm` needs nothing new. What they need and houki
  has not got is a reference that knows the local rate.

**Cases where a candidate loses.**

- The uncut H-scan has no gain at 100 haplotypes: with its best region score
  it is −0.006 to +0.023 of iHH12, with intervals including zero (Table 148).
  Under `frac2` it reaches 0.146 to 0.251 against iHH12's 0.251 to 0.339 (it
  saturates; the stored tables). It has the worst cold-region false-positive
  rate in the study (0.118 to 0.136 at 100 haplotypes, 0.053 at 1,000 under
  houki's normalisation) and the highest cost (Table 159). At 1,000 haplotypes
  it is −0.036 under houki's normalisation (Table 152) and gains with the
  rate-decile null (+0.058 [+0.011, +0.098], false-positive rate 0.028; held
  out +0.064 [+0.015, +0.118], 0.030, Table 155) and on a uniform rate
  (+0.056).
- The H-scan cut at the cutoff is disqualified at 100 haplotypes
  (false-positive rate 0.088 to 0.100 under every standardisation, against
  the 0.03 bound) although it is the most powerful candidate there (+0.064 to
  +0.107). At 1,000 haplotypes it passes: the statement is about the panel, not
  the score.
- The IBD rate at 100 kb never gains with a rate-aware null (−0.035 to −0.059
  at 100 haplotypes, up to +0.040 at 1,000, intervals including zero) and is
  mis-calibrated under houki's normalisation (0.128 at 100 haplotypes with
  `frac2`; 0.058 and 0.077 at 1,000, pooled and held out, with `max`, against
  the IBD rate at 25 kb's 0.015 and 0.010).
- At 300 haplotypes on a uniform rate nothing gains at all: the best
  candidate is the uncut H-scan at +0.041 with an interval including zero and
  the clock score is 0.121 to 0.169 behind iHH12 (Table 158).
- The IBD rate at 25 kb loses soft sweeps: 0.31 to 0.34 on soft sweeps from 1%
  against iHH12's 0.81 to 0.90, and 0.02 to 0.03 from 5% against 0.08 to 0.17.
  With a rate-aware null its mean gain is −0.036 to +0.029 with intervals
  including zero at both panel sizes (Tables 148 and 155).
- The ladder {8, 12, 20} gains nothing at a middle rate at any panel size
  under any standardisation (−0.014 to +0.043 at 1,000 haplotypes, every
  interval including zero, Tables 152 and 155; 0.482 against iHH12's 0.535 at
  100 haplotypes), although it is the best calibrated score (0.000 to 0.010).
- The clock score on a uniform rate loses 0.08 to 0.33 at every panel size
  (100, 300 and 1,000 haplotypes), whatever the ladder, and has no power on old
  complete sweeps (0.02 to 0.08 for the ladders that gain).
- No score, iHH12 included, detects soft sweeps from 5% under rate variation
  at 100 haplotypes (every cell 0.02 to 0.19).
- At ±25 kb the share of extreme loci is unusable for the H-scan and iHH12
  (0.000 at a middle rate for every sweep type: more than 1% of neutral regions
  have every locus extreme).
- The density covariate helps nothing: every figure under it is within ±0.01
  of the genome-wide one, for the candidates and for iHH12.
- The published window score fails for the new scores too (Table 151).
- iHS and nSL reach 0.445 to 0.478 under the rate-decile null at 1,000
  haplotypes (the stored tables), against 0.619 and 0.658 for the scaled and the
  full ladder of the clock score with `frac2`.

**Answers to the plan's questions.**

- With houki's own normalisation at 100 haplotypes, on power yes and by the
  rule no: the H-scan at the cutoff (+0.094 to +0.107) and the IBD rate at
  25 kb (+0.046 to +0.072), but the first is disqualified (0.088) and the
  second's interval includes zero over all fifteen scenarios.
- With the rate-decile null at 100 haplotypes, no: the only estimate above
  +0.05 is the H-scan at the cutoff (+0.064, +0.075 over all fifteen), and it
  is disqualified at 0.038. A rate-aware null lifts iHH12 by 0.084 and the
  candidates by 0.008 to 0.110.
- With the density covariate, no, and it does nothing: no candidate's figure
  moves by more than 0.01.
- On a uniform rate, no at 100 haplotypes; at 1,000 the uncut H-scan gains
  +0.056 [+0.021, +0.103], which cannot be carried to a real genome.
- At 300 haplotypes with rate variation, yes for the clock score (+0.077 with
  the ladder *k* ≤ *M*/8 and +0.162 with the full ladder under the rate-aware
  null; +0.063 and +0.132 under houki's) and for the IBD rate at 25 kb exactly
  on the bound (+0.104, false-positive rate 0.030).
- At 1,000 haplotypes with rate variation, yes for the clock score with a
  ladder scaled to the panel, confirmed on held-out replicates, with almost
  all of the gain at a high local rate (+0.269 there, level at a low one); the
  H-scans also pass with the rate-aware null.
  It costs 1.6 times iHH12's site visits at 1,000 haplotypes and less than
  iHH12's at 300.
- Without a map, the gain is available only through the statistic, not the
  null: the clock score needs no map, no ancestral allele and no second
  population, and its advantage holds under both nulls at 300 and 1,000
  haplotypes. The H-scans pass at 1,000 haplotypes with a null that knows the
  map only. The density covariate and the rate-decile null failed to bring the
  other scores to a gain at 100 haplotypes.

So nothing in this family beats iHH12 with a proper null at 100 haplotypes.
From 300 haplotypes upwards one score does, the clock score (EHH read at a
fixed number of families), because it is rate-invariant by construction and not
because it is more powerful: on a uniform rate the same score is 0.08 to 0.19
behind, where the local rate is low it is level, and where the local rate is
high it is 0.27 ahead. The H-scan at the cutoff gains at 100 haplotypes
(+0.064 to +0.107) but is disqualified by its false-positive rate in cold
regions (0.038 to 0.088), passes at 1,000 haplotypes with the rate-aware null,
and the uncut H-scan is the most expensive score. The
IBD rate at 25 kb has power on old complete sweeps under rate variation (0.70
to 0.81 against iHH12's 0.03 to 0.13), is calibrated in cold regions (0.013 to
0.026 against iHH12's 0.072 to 0.106) and is the cheapest score.

**What was not run.** `scripts/simnull.py` on the grid: a test of its route
would scan one real panel with a map, build the null on that map and compare
the candidates' window ranks. The chicken history of Section 3.35. Sweeps at
1,000 haplotypes outside the middle rate class, so that the clock score's power
at a low and a high local rate is measured at 100 haplotypes only (0.433,
0.482, 0.419 by rate class), except Table 157. The unphased forms, genotype or
switch errors and a second population. A local-background standardisation (a
score against its own values in a window of a few Mb), which was not
pre-registered; a window wide enough to be a background also contains the
sweep. The rungs were not tuned: *k* ≤ *M*/8 came from the cost table, and *M*/4
and *M*/16 were not tried, nor rungs at fixed EHH values instead of fixed
family counts. Table 159 and Table 152 are copied from the run that produced
them; the stored scores regenerate the others (Section 5).

### 3.49 Old complete sweeps: diversity in windows against the share of long-sharing pairs

On old complete sweeps the per-side IBD rate at 25 kb (Section 3.48) and the
nucleotide diversity of windows both reach far above houki's statistics. This
experiment asked whether they carry the same signal, whether one is better, and
what each costs in false positives and on the other sweep types. It used houki
1.3.0 for iHS, nSL and iHH12. The plan below was fixed before the first
replicate ran, including the cell on which the verdict rests.

**Scores.**

- `ibd25`: at each locus (MAF ≥ 0.05, houki's loci) the share of all pairs of
  haplotypes identical for more than 25 kb on a side, the mean of the two sides
  (large = sweep).
- `pi100` and `pi50`: nucleotide diversity per bp (the sum of 2*c*(*m* − *c*)/
  (*m*(*m* − 1)) over every segregating site, with no MAF filter, divided by the
  window length) in windows of 100 and 50 kb centred every 10 kb (small =
  sweep).
- `d100` and `d50` (secondary): Tajima's D in the same windows (small = sweep; a
  window with no segregating site has none).
- `comb`: at each locus, the mean of the standard score of `ibd25` and of
  `pi100` in the window centred on the locus, re-standardised on the neutral
  loci.
- Baselines: houki's iHS, nSL (|*z*|, 100 frequency bins) and iHH12.

**Standardisation,** fitted on the set's genome-wide neutral replicates and
applied to everything: `gw` (one mean and SD, as `houki norm`) and `dec`
(within the decile of the replicate's mean local rate, as in Section 3.48). On
the uniform sets the two are the same.

**Region score,** ±250 kb around the site: `frac2` (the share of loci or windows
with a standard score of 2 or more towards a sweep), `top10` (the mean of the ten
largest), `max` and `mean`. The primary score of each, taken from the earlier
sections and fixed here: `ibd25` `top10`, `pi` and `D` `max`, `comb` `top10`,
iHH12 `top10`, iHS and nSL `frac2`; the other is reported beside it.

**Window grid.** Fixed 100 kb windows, a random offset per replicate, top 1% and
top 0.1% of neutral windows. Loci scores (`ibd25`, `comb` and the baselines) use
houki's rule (under 10 loci unranked, the rest ranked within 10 groups of locus
count), with the window mean as primary summary (iHH12: the window maximum).
`pi` and `D` rank the grid window's own value (`direct`) among all windows, with
no minimum count; their other summaries are over the centres inside the window.

**Power** is at a 1% false-positive rate, the threshold being the 99th percentile
of the genome's neutral region scores. The paired bootstrap resamples the neutral
set and each sweep set, the same resample for every score, 2,000 resamples, 95%
intervals.

**Decision rule.** One candidate (`ibd25` or `pi100`) is better than the other if
the paired difference on old complete sweeps (s 0.01, sampled 2,000 generations
after fixation, at a middle local rate on the deCODE set, 100 haplotypes) is at
least 0.05 with an interval excluding zero under both standardisations. A
candidate is disqualified, under a standardisation, if its false-positive rate
in the lowest or the highest local-rate decile exceeds 0.03 at a nominal 0.01.
`pi50`, the uniform set and 1,000 haplotypes are reported and do not change the
verdict.

**Sets.** Replicate numbers from 90,000 (the constant-size human-rate regions of
Section 3.48).

| set | panel | neutral | sweeps |
|---|---|---|---|
| `maps` (deCODE) | 100 | 1,000 any segment, 500 lowest, 500 highest decile | 300 per type at a middle rate; old also 300 at lowest and highest |
| `unif` | 100 | 1,000 | 300 per type |
| `maps1k` | 1,000 | 400 any, 300 lowest, 300 highest | 150 per type at a middle rate |
| `unif1k` | 1,000 | 400 | 150 per type |
| `stress`, `stress1k` | 100, 1,000 | 1,000 (400) each of the two below | none |

Sweep types: an ongoing hard sweep at 0.7 (s 0.01); a hard sweep just complete
(s 0.05); soft sweeps from 1% and from 5% (s 0.05, complete); old complete
sweeps, s 0.01 sampled 500, 1,000, 2,000 and 4,000 generations after fixation
and s 0.05 sampled 500 and 2,000 after (Section 2.3 has s 0.01 and 0.05 at 500
and 2,000; 1,000 and 4,000 are half and twice the main age).

**Stress tests,** uniform rate, neutral, fresh replicates from 95,000, judged
against the constant-size uniform neutral threshold. `bneck`: the harness's
bottleneck (Table 1 of Section 2.3: 1,000 diploids from 8,500 to 8,000
generations ago, 10,000 otherwise), (a) with the constant-size mean and SD and
(b) standardised on its own neutral mean and SD and cut at the constant-size
threshold, which is what a genome-wide normalisation of a bottlenecked genome
would do. `mutdip`: constant size, with the mutation rate halved over the
central 200 kb.

**What was run.** Every set as planned, about 25 minutes of simulation and scans.
`oldsweeps.py check`: `ibd25` equals the pairwise brute force on random panels,
and pi and Tajima's D equal tskit's. The IBD rate is computed by a run-length
form of the divergence array, not through the merges of Section 3.48. There are no
deviations from the plan in scores, sets or rule. Added after it: the
window summaries other than the primary ones (Table 172). The raw chunks of the
sets were deleted after scoring; they regenerate from the seeds, and the tables
rerun from the stored scores (Section 5).

*Table 160. Old complete sweeps, `maps`: 100 haplotypes, deCODE segments, middle
local rate. Power at 1% FPR, genome-wide / rate-decile standardisation, primary
region score of each. 300 replicates a row (about ±0.05).*

| sweep | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL |
|---|---|---|---|---|---|---|---|---|
| old s 0.01, 500 | 0.93 / 0.93 | 0.81 / 0.78 | 0.88 / 0.86 | 0.71 / 0.70 | 0.92 / 0.92 | 0.31 / 0.44 | 0.13 / 0.16 | 0.32 / 0.31 |
| old s 0.01, 1000 | 0.89 / 0.89 | 0.80 / 0.73 | 0.86 / 0.85 | 0.68 / 0.67 | 0.91 / 0.91 | 0.15 / 0.25 | 0.08 / 0.10 | 0.16 / 0.14 |
| old s 0.01, 2000 | 0.67 / 0.66 | 0.75 / 0.69 | 0.84 / 0.78 | 0.61 / 0.60 | 0.75 / 0.75 | 0.03 / 0.06 | 0.01 / 0.01 | 0.04 / 0.04 |
| old s 0.01, 4000 | 0.11 / 0.11 | 0.67 / 0.54 | 0.59 / 0.48 | 0.30 / 0.26 | 0.21 / 0.22 | 0.00 / 0.02 | 0.01 / 0.01 | 0.01 / 0.01 |
| old s 0.05, 500 | 1.00 / 1.00 | 0.97 / 0.97 | 0.98 / 0.98 | 0.95 / 0.95 | 1.00 / 1.00 | 1.00 / 1.00 | 0.97 / 0.97 | 0.98 / 0.98 |
| old s 0.05, 2000 | 1.00 / 1.00 | 0.97 / 0.95 | 0.98 / 0.98 | 0.92 / 0.92 | 1.00 / 1.00 | 0.67 / 0.76 | 0.37 / 0.41 | 0.61 / 0.58 |

*Table 161. The other sweep types, same set.*

| sweep | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL |
|---|---|---|---|---|---|---|---|---|
| complete | 1.00 / 1.00 | 0.98 / 0.98 | 0.98 / 0.98 | 0.95 / 0.95 | 1.00 / 1.00 | 0.98 / 0.98 | 0.96 / 0.96 | 0.99 / 0.99 |
| ongoing 0.7 | 0.92 / 0.92 | 0.17 / 0.11 | 0.17 / 0.13 | 0.20 / 0.19 | 0.89 / 0.90 | 0.68 / 0.76 | 0.89 / 0.91 | 0.94 / 0.94 |
| soft 1% | 0.28 / 0.28 | 0.10 / 0.05 | 0.10 / 0.07 | 0.03 / 0.02 | 0.27 / 0.27 | 0.78 / 0.83 | 0.32 / 0.34 | 0.30 / 0.28 |
| soft 5% | 0.04 / 0.04 | 0.03 / 0.00 | 0.02 / 0.01 | 0.00 / 0.00 | 0.04 / 0.04 | 0.07 / 0.11 | 0.08 / 0.07 | 0.04 / 0.04 |

*Table 162. 1,000 haplotypes, deCODE segments, middle rate (150 replicates a
row, about ±0.07).*

| sweep | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL |
|---|---|---|---|---|---|---|---|---|
| old s 0.01, 500 | 0.92 / 0.93 | 0.79 / 0.77 | 0.89 / 0.86 | 0.75 / 0.77 | 0.93 / 0.94 | 0.26 / 0.53 | 0.29 / 0.33 | 0.31 / 0.33 |
| old s 0.01, 1000 | 0.91 / 0.91 | 0.79 / 0.77 | 0.91 / 0.85 | 0.79 / 0.79 | 0.94 / 0.95 | 0.12 / 0.31 | 0.17 / 0.23 | 0.23 / 0.28 |
| old s 0.01, 2000 | 0.67 / 0.69 | 0.78 / 0.75 | 0.91 / 0.79 | 0.77 / 0.79 | 0.77 / 0.77 | 0.01 / 0.09 | 0.03 / 0.05 | 0.05 / 0.07 |
| old s 0.01, 4000 | 0.18 / 0.19 | 0.69 / 0.60 | 0.72 / 0.47 | 0.63 / 0.66 | 0.31 / 0.30 | 0.00 / 0.01 | 0.01 / 0.03 | 0.01 / 0.02 |
| old s 0.05, 500 | 1.00 / 1.00 | 0.99 / 0.97 | 0.99 / 0.98 | 0.97 / 0.97 | 1.00 / 1.00 | 0.99 / 0.99 | 0.97 / 0.97 | 0.98 / 0.98 |
| old s 0.05, 2000 | 1.00 / 1.00 | 0.99 / 0.97 | 0.99 / 0.97 | 0.97 / 0.97 | 1.00 / 1.00 | 0.55 / 0.85 | 0.69 / 0.79 | 0.67 / 0.73 |
| complete | 1.00 / 1.00 | 0.98 / 0.98 | 0.98 / 0.98 | 0.97 / 0.97 | 1.00 / 1.00 | 0.95 / 0.95 | 0.93 / 0.93 | 0.96 / 0.96 |
| ongoing 0.7 | 0.91 / 0.91 | 0.21 / 0.15 | 0.23 / 0.10 | 0.30 / 0.37 | 0.91 / 0.91 | 0.59 / 0.83 | 0.96 / 0.97 | 0.96 / 0.98 |
| soft 1% | 0.31 / 0.33 | 0.08 / 0.06 | 0.12 / 0.06 | 0.03 / 0.03 | 0.29 / 0.29 | 0.75 / 0.87 | 0.46 / 0.50 | 0.30 / 0.32 |
| soft 5% | 0.02 / 0.02 | 0.02 / 0.01 | 0.03 / 0.01 | 0.01 / 0.01 | 0.03 / 0.03 | 0.03 / 0.09 | 0.03 / 0.05 | 0.01 / 0.01 |

*Table 163. Uniform rate, where the two standardisations coincide: 100
haplotypes.*

| sweep | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL |
|---|---|---|---|---|---|---|---|---|
| old s 0.01, 500 | 0.94 | 0.86 | 0.90 | 0.68 | 0.96 | 0.90 | 0.14 | 0.36 |
| old s 0.01, 1000 | 0.89 | 0.82 | 0.83 | 0.68 | 0.93 | 0.78 | 0.06 | 0.20 |
| old s 0.01, 2000 | 0.59 | 0.75 | 0.79 | 0.62 | 0.72 | 0.37 | 0.04 | 0.08 |
| old s 0.01, 4000 | 0.14 | 0.64 | 0.63 | 0.53 | 0.31 | 0.06 | 0.01 | 0.01 |
| old s 0.05, 500 | 1.00 | 0.99 | 0.99 | 0.97 | 1.00 | 1.00 | 1.00 | 1.00 |
| old s 0.05, 2000 | 1.00 | 0.99 | 0.99 | 0.97 | 1.00 | 1.00 | 0.58 | 0.79 |
| complete | 1.00 | 0.99 | 1.00 | 0.98 | 1.00 | 1.00 | 0.99 | 1.00 |
| ongoing 0.7 | 0.93 | 0.21 | 0.14 | 0.22 | 0.93 | 0.98 | 0.86 | 0.96 |
| soft 1% | 0.44 | 0.09 | 0.11 | 0.01 | 0.43 | 0.98 | 0.35 | 0.40 |
| soft 5% | 0.04 | 0.04 | 0.03 | 0.01 | 0.04 | 0.27 | 0.05 | 0.06 |

*Table 164. Uniform rate, 1,000 haplotypes.*

| sweep | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL |
|---|---|---|---|---|---|---|---|---|
| old s 0.01, 500 | 0.97 | 0.90 | 0.91 | 0.81 | 0.97 | 0.96 | 0.59 | 0.57 |
| old s 0.01, 1000 | 0.93 | 0.81 | 0.89 | 0.72 | 0.95 | 0.84 | 0.42 | 0.41 |
| old s 0.01, 2000 | 0.81 | 0.82 | 0.85 | 0.75 | 0.86 | 0.61 | 0.12 | 0.13 |
| old s 0.01, 4000 | 0.19 | 0.69 | 0.69 | 0.61 | 0.28 | 0.07 | 0.05 | 0.05 |
| old s 0.05, 500 | 1.00 | 0.99 | 0.97 | 0.96 | 1.00 | 1.00 | 1.00 | 1.00 |
| old s 0.05, 2000 | 1.00 | 0.99 | 0.99 | 0.99 | 1.00 | 1.00 | 0.99 | 0.95 |
| complete | 1.00 | 1.00 | 0.99 | 0.99 | 1.00 | 1.00 | 1.00 | 1.00 |
| ongoing 0.7 | 0.96 | 0.21 | 0.13 | 0.34 | 0.95 | 0.98 | 0.97 | 0.97 |
| soft 1% | 0.53 | 0.19 | 0.11 | 0.01 | 0.43 | 1.00 | 0.56 | 0.47 |
| soft 5% | 0.03 | 0.01 | 0.02 | 0.00 | 0.03 | 0.25 | 0.11 | 0.05 |

*Table 165. Paired difference in power, `ibd25` (`top10`) minus `pi100` (`max`),
95% interval. The decision row is old s 0.01, 2,000, on `maps`.*

| sweep | maps gw | maps dec | unif | maps1k gw | maps1k dec | unif1k |
|---|---|---|---|---|---|---|
| old s 0.01, 500 | +0.12 [+0.07, +0.18] | +0.15 [+0.09, +0.21] | +0.08 [+0.03, +0.15] | +0.13 [+0.03, +0.23] | +0.16 [+0.06, +0.25] | +0.07 [+0.01, +0.16] |
| old s 0.01, 1000 | +0.09 [+0.03, +0.17] | +0.16 [+0.06, +0.22] | +0.08 [−0.00, +0.14] | +0.11 [+0.01, +0.23] | +0.14 [+0.05, +0.25] | +0.11 [+0.03, +0.21] |
| old s 0.01, 2000 | −0.08 [−0.20, +0.04] | −0.03 [−0.16, +0.09] | −0.16 [−0.26, +0.00] | −0.11 [−0.30, +0.10] | −0.06 [−0.23, +0.13] | −0.01 [−0.19, +0.09] |
| old s 0.01, 4000 | −0.56 [−0.65, −0.42] | −0.43 [−0.59, −0.28] | −0.51 [−0.58, −0.35] | −0.51 [−0.67, −0.25] | −0.41 [−0.61, −0.17] | −0.50 [−0.64, −0.32] |
| old s 0.05, 500 | +0.03 [+0.01, +0.05] | +0.03 [+0.01, +0.05] | +0.01 [+0.00, +0.02] | +0.01 [+0.00, +0.04] | +0.03 [+0.00, +0.05] | +0.01 [+0.00, +0.03] |
| old s 0.05, 2000 | +0.03 [+0.01, +0.05] | +0.04 [+0.02, +0.07] | +0.01 [+0.00, +0.02] | +0.01 [−0.01, +0.04] | +0.03 [+0.00, +0.05] | +0.01 [+0.00, +0.02] |
| complete | +0.02 [+0.00, +0.03] | +0.02 [+0.01, +0.04] | +0.01 [+0.00, +0.02] | +0.02 [+0.00, +0.05] | +0.02 [+0.00, +0.05] | +0.00 [+0.00, +0.01] |
| ongoing 0.7 | +0.75 [+0.66, +0.83] | +0.81 [+0.71, +0.87] | +0.72 [+0.65, +0.81] | +0.71 [+0.55, +0.85] | +0.77 [+0.61, +0.89] | +0.75 [+0.62, +0.86] |
| soft 1% | +0.18 [+0.09, +0.28] | +0.23 [+0.14, +0.31] | +0.35 [+0.23, +0.51] | +0.23 [+0.05, +0.44] | +0.27 [+0.11, +0.49] | +0.35 [+0.12, +0.55] |
| soft 5% | +0.01 [−0.02, +0.06] | +0.04 [−0.00, +0.08] | +0.00 [−0.02, +0.06] | +0.00 [−0.05, +0.04] | +0.01 [−0.04, +0.06] | +0.02 [−0.01, +0.05] |

*Table 166. The other region score (`frac2` for IBD, pi and iHH12; `top10` for
iHS), `maps`, genome-wide / rate-decile. The IBD rate depends on the choice, pi
does not much.*

| sweep | IBD 25 kb | pi 100 | pi 50 | iHH12 |
|---|---|---|---|---|
| old s 0.01, 500 | 0.57 / 0.63 | 0.78 / 0.79 | 0.87 / 0.86 | 0.01 / 0.04 |
| old s 0.01, 1000 | 0.49 / 0.52 | 0.75 / 0.75 | 0.84 / 0.85 | 0.00 / 0.01 |
| old s 0.01, 2000 | 0.20 / 0.23 | 0.70 / 0.69 | 0.79 / 0.78 | 0.00 / 0.00 |
| old s 0.01, 4000 | 0.01 / 0.02 | 0.62 / 0.61 | 0.54 / 0.52 | 0.00 / 0.00 |
| old s 0.05, 500 | 1.00 / 1.00 | 0.97 / 0.97 | 0.98 / 0.98 | 0.76 / 0.89 |
| old s 0.05, 2000 | 0.95 / 0.96 | 0.95 / 0.95 | 0.97 / 0.97 | 0.13 / 0.29 |
| complete | 1.00 / 1.00 | 0.99 / 0.99 | 0.98 / 0.98 | 0.90 / 0.94 |
| ongoing 0.7 | 0.85 / 0.86 | 0.15 / 0.14 | 0.13 / 0.13 | 0.08 / 0.32 |
| soft 1% | 0.59 / 0.61 | 0.07 / 0.08 | 0.07 / 0.07 | 0.48 / 0.71 |
| soft 5% | 0.03 / 0.03 | 0.00 / 0.00 | 0.01 / 0.00 | 0.01 / 0.06 |

*Table 167. Old s 0.01, 2,000 by the local rate at the sweep (`maps`, genome-wide
/ rate-decile).*

| rate | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL |
|---|---|---|---|---|---|---|---|---|
| lowest decile | 0.97 / 0.97 | 0.99 / 0.90 | 0.99 / 0.87 | 0.98 / 0.85 | 0.98 / 0.98 | 0.43 / 0.11 | 0.00 / 0.02 | 0.03 / 0.04 |
| middle | 0.67 / 0.66 | 0.75 / 0.69 | 0.84 / 0.78 | 0.61 / 0.60 | 0.75 / 0.75 | 0.03 / 0.06 | 0.01 / 0.01 | 0.04 / 0.04 |
| highest decile | 0.28 / 0.28 | 0.32 / 0.41 | 0.48 / 0.56 | 0.21 / 0.34 | 0.30 / 0.37 | 0.00 / 0.03 | 0.05 / 0.02 | 0.04 / 0.02 |

*Table 168. False-positive rate at a nominal 0.01 on neutral regions of the
lowest / highest rate decile, primary region score (500 replicates a decile at
100 haplotypes, 300 at 1,000). Bound of the rule: 0.03.*

| score | 100, gw | 100, dec | 1,000, gw | 1,000, dec |
|---|---|---|---|---|
| IBD 25 kb | 0.024 / 0.008 | 0.024 / 0.008 | 0.023 / 0.010 | 0.017 / 0.007 |
| pi 100 | 0.012 / 0.002 | 0.000 / 0.020 | 0.010 / 0.003 | 0.000 / 0.020 |
| pi 50 | 0.004 / 0.006 | 0.000 / 0.016 | 0.023 / 0.003 | 0.000 / 0.013 |
| D 100 | 0.014 / 0.004 | 0.002 / 0.014 | 0.013 / 0.010 | 0.010 / 0.030 |
| IBD+pi | 0.024 / 0.006 | 0.022 / 0.008 | 0.017 / 0.013 | 0.017 / 0.013 |
| iHH12 | 0.070 / 0.000 | 0.016 / 0.004 | 0.077 / 0.000 | 0.023 / 0.007 |
| iHS | 0.004 / 0.010 | 0.020 / 0.002 | 0.010 / 0.037 | 0.037 / 0.010 |
| nSL | 0.018 / 0.008 | 0.034 / 0.002 | 0.030 / 0.007 | 0.030 / 0.003 |

*Table 169. Stress tests: share of neutral regions above the constant-size
uniform 1% threshold, primary region score; 100 / 1,000 haplotypes. `raw`: the
constant-size mean and SD; `own`: standardised on the bottlenecked sets' own mean
and SD.*

| score | bottleneck, raw | bottleneck, own | mutation dip |
|---|---|---|---|
| IBD 25 kb | 0.014 / 0.025 | 0.005 / 0.018 | 0.084 / 0.117 |
| pi 100 | 0.151 / 0.180 | 0.003 / 0.013 | 0.647 / 0.843 |
| pi 50 | 0.102 / 0.095 | 0.000 / 0.000 | 0.461 / 0.585 |
| D 100 | 0.114 / 0.140 | 0.007 / 0.005 | 0.014 / 0.035 |
| IBD+pi | 0.032 / 0.045 | 0.008 / 0.018 | 0.204 / 0.228 |
| iHH12 | 0.016 / 0.015 | 0.007 / 0.010 | 0.075 / 0.087 |
| iHS | 0.005 / 0.020 | 0.005 / 0.020 | 0.013 / 0.013 |
| nSL | 0.011 / 0.028 | 0.011 / 0.035 | 0.016 / 0.025 |

The 100 kb window holding the dip (`mutdip`), share above the genome's 1% window threshold, primary
window score, 100 / 1,000 haplotypes: IBD 25 kb 0.057 / 0.085; pi 100 0.808 / 0.823; pi 50 0.574 / 0.593; D 100 0.008 / 0.010; IBD+pi 0.168 / 0.230; iHH12 0.048 / 0.075; iHS 0.016 / 0.013; nSL 0.009 / 0.005.

*Table 170. The two candidates per replicate (`ibd25` `top10`, `pi100` `max`;
genome-wide). r: Pearson of the region scores over replicates; rho: Spearman;
locus: the mean within-replicate correlation along the loci within ±250 kb; the
last three: the share of replicates above the 1% threshold.*

| set | sweep | r | rho | locus | both | IBD only | pi only |
|---|---|---|---|---|---|---|---|
| 100, deCODE | neutral | 0.34 | 0.32 | 0.09 | 0.003 | 0.007 | 0.007 |
| 100, deCODE | old s 0.01, 500 | 0.72 | 0.76 | 0.58 | 0.803 | 0.123 | 0.007 |
| 100, deCODE | old s 0.01, 2000 | 0.59 | 0.66 | 0.49 | 0.597 | 0.073 | 0.153 |
| 100, deCODE | old s 0.01, 4000 | 0.47 | 0.57 | 0.33 | 0.103 | 0.010 | 0.570 |
| 100, deCODE | complete | 0.50 | 0.23 | 0.65 | 0.983 | 0.017 | 0.000 |
| 100, deCODE | ongoing 0.7 | 0.41 | 0.38 | 0.45 | 0.170 | 0.747 | 0.000 |
| 100, deCODE | soft 1% | 0.48 | 0.44 | 0.17 | 0.060 | 0.223 | 0.040 |
| 100, uniform | neutral | 0.32 | 0.31 | 0.22 | 0.002 | 0.008 | 0.008 |
| 100, uniform | old s 0.01, 500 | 0.63 | 0.62 | 0.67 | 0.830 | 0.107 | 0.027 |
| 100, uniform | old s 0.01, 2000 | 0.66 | 0.69 | 0.58 | 0.547 | 0.047 | 0.203 |
| 100, uniform | old s 0.01, 4000 | 0.44 | 0.47 | 0.46 | 0.120 | 0.017 | 0.523 |
| 100, uniform | complete | 0.57 | 0.28 | 0.80 | 0.993 | 0.007 | 0.000 |
| 100, uniform | ongoing 0.7 | 0.37 | 0.35 | 0.54 | 0.203 | 0.723 | 0.003 |
| 100, uniform | soft 1% | 0.53 | 0.48 | 0.28 | 0.073 | 0.363 | 0.017 |
| 1,000, deCODE | neutral | 0.29 | 0.30 | 0.07 | 0.000 | 0.010 | 0.010 |
| 1,000, deCODE | old s 0.01, 500 | 0.76 | 0.78 | 0.59 | 0.787 | 0.133 | 0.007 |
| 1,000, deCODE | old s 0.01, 2000 | 0.62 | 0.68 | 0.49 | 0.600 | 0.067 | 0.180 |
| 1,000, deCODE | old s 0.01, 4000 | 0.46 | 0.55 | 0.36 | 0.167 | 0.013 | 0.520 |
| 1,000, deCODE | complete | 0.56 | 0.10 | 0.69 | 0.980 | 0.020 | 0.000 |
| 1,000, deCODE | ongoing 0.7 | 0.36 | 0.35 | 0.46 | 0.207 | 0.707 | 0.000 |
| 1,000, deCODE | soft 1% | 0.46 | 0.44 | 0.17 | 0.067 | 0.240 | 0.013 |
| 1,000, uniform | neutral | 0.40 | 0.39 | 0.22 | 0.000 | 0.010 | 0.010 |
| 1,000, uniform | old s 0.01, 500 | 0.65 | 0.65 | 0.69 | 0.887 | 0.087 | 0.013 |
| 1,000, uniform | old s 0.01, 2000 | 0.60 | 0.58 | 0.61 | 0.693 | 0.113 | 0.127 |
| 1,000, uniform | old s 0.01, 4000 | 0.50 | 0.47 | 0.47 | 0.187 | 0.007 | 0.507 |
| 1,000, uniform | complete | 0.57 | 0.25 | 0.77 | 1.000 | 0.000 | 0.000 |
| 1,000, uniform | ongoing 0.7 | 0.51 | 0.50 | 0.54 | 0.207 | 0.753 | 0.000 |
| 1,000, uniform | soft 1% | 0.49 | 0.47 | 0.26 | 0.147 | 0.387 | 0.040 |

*Table 171. Fixed 100 kb window grid, `maps` (100 haplotypes, middle rate,
genome-wide), top 1% / top 0.1%, primary window score (IBD, IBD+pi, iHS, nSL:
the window mean; pi, D: the window's own value; iHH12: the window maximum). `<10`
is the share of sweep windows with under 10 loci, which houki's rule leaves
unranked for the loci scores.*

| sweep | IBD 25 kb | pi 100 | pi 50 | D 100 | IBD+pi | iHH12 | iHS | nSL | <10 |
|---|---|---|---|---|---|---|---|---|---|
| old s 0.01, 500 | 0.72 / 0.57 | 0.69 / 0.48 | 0.81 / 0.66 | 0.51 / 0.35 | 0.71 / 0.54 | 0.12 / 0.06 | 0.28 / 0.10 | 0.26 / 0.10 | 0.01 |
| old s 0.01, 1000 | 0.60 / 0.43 | 0.67 / 0.46 | 0.82 / 0.64 | 0.51 / 0.29 | 0.57 / 0.41 | 0.06 / 0.01 | 0.18 / 0.05 | 0.15 / 0.04 | 0.00 |
| old s 0.01, 2000 | 0.31 / 0.16 | 0.64 / 0.40 | 0.75 / 0.58 | 0.48 / 0.21 | 0.34 / 0.16 | 0.00 / 0.00 | 0.05 / 0.01 | 0.06 / 0.01 | 0.00 |
| old s 0.01, 4000 | 0.03 / 0.00 | 0.54 / 0.24 | 0.66 / 0.25 | 0.34 / 0.04 | 0.06 / 0.01 | 0.00 / 0.00 | 0.01 / 0.00 | 0.01 / 0.00 | 0.00 |
| old s 0.05, 500 | 0.63 / 0.63 | 0.92 / 0.85 | 0.96 / 0.92 | 0.84 / 0.76 | 0.63 / 0.62 | 0.63 / 0.63 | 0.60 / 0.56 | 0.59 / 0.52 | 0.37 |
| old s 0.05, 2000 | 0.92 / 0.85 | 0.90 / 0.76 | 0.93 / 0.86 | 0.79 / 0.64 | 0.90 / 0.83 | 0.26 / 0.12 | 0.45 / 0.17 | 0.24 / 0.11 | 0.00 |
| complete | 0.50 / 0.50 | 0.96 / 0.89 | 0.98 / 0.95 | 0.83 / 0.72 | 0.50 / 0.49 | 0.49 / 0.49 | 0.46 / 0.44 | 0.45 / 0.43 | 0.50 |
| ongoing 0.7 | 0.79 / 0.64 | 0.17 / 0.05 | 0.18 / 0.06 | 0.18 / 0.03 | 0.77 / 0.59 | 0.61 / 0.39 | 0.88 / 0.78 | 0.94 / 0.85 | 0.00 |
| soft 1% | 0.43 / 0.16 | 0.09 / 0.02 | 0.09 / 0.02 | 0.01 / 0.00 | 0.34 / 0.13 | 0.76 / 0.56 | 0.25 / 0.14 | 0.21 / 0.13 | 0.00 |
| soft 5% | 0.03 / 0.01 | 0.01 / 0.00 | 0.02 / 0.00 | 0.00 / 0.00 | 0.03 / 0.00 | 0.04 / 0.01 | 0.04 / 0.02 | 0.04 / 0.01 | 0.00 |

*Table 172. Old s 0.01, 2,000: every window summary, top 1% (genome-wide).*

| score | summary | 100, deCODE | 100, uniform | 1,000, deCODE | 1,000, uniform |
|---|---|---|---|---|---|
| IBD 25 kb | frac_extreme | 0.19 | 0.38 | 0.24 | 0.43 |
| IBD 25 kb | wmax | 0.48 | 0.54 | 0.60 | 0.65 |
| IBD 25 kb | wtop10 | 0.40 | 0.50 | 0.51 | 0.67 |
| IBD 25 kb | wmean | 0.31 | 0.47 | 0.36 | 0.59 |
| pi 100 | frac_extreme | 0.71 | 0.64 | 0.75 | 0.70 |
| pi 100 | wmax | 0.75 | 0.79 | 0.76 | 0.82 |
| pi 100 | wtop10 | 0.61 | 0.70 | 0.61 | 0.76 |
| pi 100 | wmean | 0.61 | 0.70 | 0.61 | 0.76 |
| pi 100 | direct | 0.64 | 0.67 | 0.61 | 0.72 |
| pi 50 | frac_extreme | 0.75 | 0.70 | 0.83 | 0.76 |
| pi 50 | wmax | 0.86 | 0.82 | 0.89 | 0.85 |
| pi 50 | wtop10 | 0.63 | 0.68 | 0.63 | 0.76 |
| pi 50 | wmean | 0.63 | 0.68 | 0.63 | 0.76 |
| pi 50 | direct | 0.75 | 0.74 | 0.77 | 0.79 |

*Table 173. Every case on `maps` (100 haplotypes) where a candidate is below a
baseline by more than 0.02 with the interval below zero, the baseline with the
largest gap. The other sets are in the stored tables.*

| sweep | score | std | baseline | power | baseline | difference |
|---|---|---|---|---|---|---|
| old s 0.05, 500 | pi100 | gw | ihh12 | 0.97 | 1.00 | −0.03 [−0.05, −0.01] |
| old s 0.05, 500 | pi100 | dec | ihh12 | 0.97 | 1.00 | −0.03 [−0.05, −0.01] |
| old s 0.05, 500 | pi50 | gw | ihh12 | 0.98 | 1.00 | −0.02 [−0.04, −0.01] |
| old s 0.05, 500 | pi50 | dec | ihh12 | 0.98 | 1.00 | −0.02 [−0.04, −0.01] |
| ongoing 0.7 | pi100 | gw | nsl | 0.17 | 0.94 | −0.77 [−0.86, −0.71] |
| ongoing 0.7 | pi100 | dec | nsl | 0.11 | 0.94 | −0.83 [−0.89, −0.74] |
| ongoing 0.7 | pi50 | gw | nsl | 0.17 | 0.94 | −0.77 [−0.83, −0.67] |
| ongoing 0.7 | pi50 | dec | nsl | 0.13 | 0.94 | −0.81 [−0.88, −0.75] |
| ongoing 0.7 | comb | gw | nsl | 0.89 | 0.94 | −0.06 [−0.13, −0.00] |
| soft 1% | ibd25 | gw | ihh12 | 0.28 | 0.78 | −0.50 [−0.60, −0.37] |
| soft 1% | ibd25 | dec | ihh12 | 0.28 | 0.83 | −0.55 [−0.64, −0.46] |
| soft 1% | pi100 | gw | ihh12 | 0.10 | 0.78 | −0.68 [−0.77, −0.57] |
| soft 1% | pi100 | dec | ihh12 | 0.05 | 0.83 | −0.78 [−0.83, −0.70] |
| soft 1% | pi50 | gw | ihh12 | 0.10 | 0.78 | −0.68 [−0.75, −0.55] |
| soft 1% | pi50 | dec | ihh12 | 0.07 | 0.83 | −0.76 [−0.82, −0.70] |
| soft 1% | comb | gw | ihh12 | 0.27 | 0.78 | −0.51 [−0.61, −0.39] |
| soft 1% | comb | dec | ihh12 | 0.27 | 0.83 | −0.56 [−0.66, −0.47] |
| soft 5% | ibd25 | dec | ihh12 | 0.04 | 0.11 | −0.06 [−0.12, −0.01] |
| soft 5% | pi100 | dec | ihh12 | 0.00 | 0.11 | −0.10 [−0.15, −0.06] |
| soft 5% | pi50 | dec | ihh12 | 0.01 | 0.11 | −0.10 [−0.15, −0.06] |
| soft 5% | comb | dec | ihh12 | 0.04 | 0.11 | −0.07 [−0.13, −0.03] |

**Findings.**

- **The age of the sweep decides between the two** (Tables 160, 162 to 165). At
  s 0.01 the IBD rate leads at 500 and 1,000 generations (+0.07 to +0.16, most
  intervals excluding zero), the two are within the interval at 2,000
  generations, and pi leads at 4,000 (+0.41 to +0.56), where the IBD rate is at
  0.11 to 0.19. At s 0.05 both are above 0.95. On the decision row the IBD rate
  reaches 0.67 / 0.66 and pi at 100 kb 0.75 / 0.69 (genome-wide / rate-decile),
  differences of −0.08 [−0.20, +0.04] and −0.03 [−0.16, +0.09]: neither
  candidate is better by the rule, and neither is disqualified (worst
  rate-decile false-positive rate 0.024 and 0.020, Table 168).
- The cell of the rule does not carry over unchanged to the uniform rate: there
  pi is ahead by 0.16 [−0.00, +0.26] at 2,000 generations and 100 haplotypes,
  and level at 1,000.
- pi in 50 kb windows is above pi in 100 kb on the main cell (0.84 / 0.78
  against 0.75 / 0.69; +0.09, intervals excluding zero at 100 haplotypes) and
  against the IBD rate it is ahead by 0.17 [0.06, 0.30] genome-wide and 0.12
  [−0.01, +0.24] by rate decile: not a pass of the rule, and not the declared
  window.
- **The correlation is moderate** (Table 170): 0.6 to 0.8 across replicates and
  0.5 to 0.7 along the loci on old sweeps at 500 to 2,000 generations, 0.3 to 0.4
  on neutral regions (0.07 to 0.22 along the loci). On the main cell 0.60 of
  replicates are detected by both, 0.07 by the IBD rate only and 0.15 by pi
  only, each at its own 1% threshold.
- **The mean of the two standard scores does not add the powers** (Tables 160 to
  164). It equals the better one at 500 to 2,000 generations (0.75 on the main
  cell, +0.08 [−0.02, +0.17] over the IBD rate, +0.00 over pi) and loses 0.3 to
  0.46 against pi at 4,000.
- Tajima's D is below pi on old sweeps on the main cell (0.61 / 0.60) but is the
  only one of the three untouched by the mutation-rate dip.
- **Both candidates lose clearly to houki's statistics elsewhere** (Tables 161
  and 173). Soft from 1%: iHH12 0.78 / 0.83, IBD 0.28, pi 0.05 to 0.10. Ongoing
  at 0.7: nSL 0.94, IBD 0.92, pi 0.11 to 0.17. Soft from 5% is missed by
  everything on the deCODE map. pi is also 0.02 to 0.03 under iHH12 on the young
  strong old sweep (s 0.05, 500).
- **The IBD rate's result depends on the region score** (Table 166): 0.67 with
  the mean of the ten largest, 0.20 with the share of loci beyond 2. pi's does
  not to the same degree.
- **In cold and hot regions** (Tables 167 and 168) both keep their
  false-positive rate near the nominal level without a map (IBD 0.024 in the
  lowest decile; pi 0.012), where iHH12 does not (0.070). Both are weak on old
  sweeps where the rate is high (0.28 to 0.56). Thresholds rest on 1,000 (400)
  neutral replicates, so a rate near 0.02 is uncertain by about 0.01.
- **Bottleneck** (Table 169): against the constant-size threshold and its mean
  and SD, pi exceeds it in 0.095 to 0.180 of neutral regions (pi at 50 and
  100 kb) and D in 0.114 to 0.140, the IBD rate in 0.014 to 0.025. Standardised
  on the bottlenecked genome itself, every score is at or below 0.035. The
  bottleneck is old and moderate (the harness's only msprime one).
- **Mutation-rate dip** (Table 169): pi takes it for a sweep in most regions
  (0.647 and 0.843 at 100 kb, 0.461 and 0.585 at 50 kb), and the window holding
  it in 0.808 and 0.823 of replicates. The IBD rate (0.084 and 0.117) and iHH12
  (0.075 and 0.087) move a little, above the 0.03 the rule uses for rate
  deciles; fewer markers make shared stretches longer. Tajima's D is at 0.014
  and 0.035. A factor of two over 200 kb is one scenario. On real data, missing
  or unmappable stretches act on pi the same way unless windows are divided by
  callable length, which was not tested.
- **The window grid** (Tables 171 and 172) favours pi more than the region does:
  on the main cell pi is at 0.61 to 0.86 at the top 1% depending on window and
  summary, the IBD rate at 0.19 to 0.48 (its primary summary, the window mean, is
  not its best). Loci scores also lose the freshest strong sweeps there, because
  0.37 of the windows of the young strong old sweep (s 0.05, 500) and 0.50 of
  those of the just-complete sweep have under 10 loci and are unranked
  (Table 171).

**Cost.** pi: houki already counts the alleles of every row as it loads; pi is
one more addition per row into a window sum, O(sites), with no PBWT, no order
and no phase. It must see every row, the ones below the MAF too. The IBD rate
at 25 kb needs the sorted order: per core and side a walk of 25 kb, 12 to 13
sites and 14 to 17 splits, against iHH12's 24 to 48 sites and 28 to 56 splits
(Table 159), and one pair counter per core. It is cheap beside a scan that runs
anyway and costs a whole PBWT pass where none does. Neither was timed here.

**Limits.** Two sample sizes, constant population size for every sweep, no
errors, missing genotypes, ascertainment or callability mask, and sweeps from
msprime. The 1,000-haplotype sets are small (150 a sweep). The verdict is for the
pre-registered age: a different age in the decision row would have given a
different winner.

### 3.50 A cutoff for a window's mean score

`scripts/simnull.py` simulates neutral regions under a demography and reports
the cutoffs their scores reach (Section 3.40). For a window it reports three
measures: the share of its loci that are extreme, its largest score and the
mean normalised score, the last of which `houki norm --win-rank mean` ranks
windows by and `--recommended` asks for in iHH12 and in unphased iHS and nSL.
XP-EHH, XP-nSL and Rsb rank a window in each of its two tails, so they have
the three measures of the bottom tail besides, read with the sign turned so
that a larger value is the more extreme one in every measure.
Each cutoff is one quantile of the measure over the ranked windows of every
region pooled, and a window of the user's own scan gets the share of the
null's windows that reach its value as an empirical `p`. This experiment
asked whether that pooled rule is as well determined for the mean as for the
other two measures, what a neutral set held out of the cutoff realises at the
nominal rate, how the three measures behave by a window's locus count, what
the two tails of a two-population statistic reach, and what thinning the
regions to a panel's marker spacing does to the statistics that are not its
reason. It used houki 1.3.0. The stored regions
were simulated with msprime 1.4.4 and demes 0.2.3 and scanned with houki
1.1.0, as Section 3.40 reports them.

**Data.** The simulated regions and panel scans of Section 3.40: the chicken
panel of Section 2.4 under its profile at each of the three recombination
classes of Elferink et al. (2010), the 1000 Genomes YRI and CEU panels of
chromosome 22 over the span of the deCODE map under the human profile in both
readings (base pairs and `--scans-use-map`), that panel's variants with a
higher minimum of loci per window and with a rate floor, the uniform-rate
reading, the nested runs of 5, 10, 20 and 50 regions, the three ways of
treating phase, the runs of iHS alone, and the two-population null of YRI
against CEU. Every one of them has ten regions of 10 Mb unless the table says
otherwise, 5 for the two-population null and 20 for the phase and the nested
runs that say so, and each is read with the panel Section 3.40 paired it
with. Nothing there was changed. Two conditions were made anew, in this
experiment's own directory:

- **iHH12 as `--recommended` normalises it.** The preset gives iHH12
  `--density-norm` and ranks its windows by the mean, and every stored window
  file is of the plain normalisation. Copies of the stored iHH12 outputs of
  each null, the regions of a null together as the script normalises them,
  and of the matching panel were normalised again with `houki norm --ihh12
  --density-norm --win-rank mean`. That condition runs through every table as
  a row of its own.
- **One unphased case end to end,** since the preset ranks unphased iHS and
  nSL by the mean and no stored case is unphased. The chicken panel of the
  stored case at 2.1 × 10⁻⁸ per bp was scanned with `--ihs --nsl --unphased
  --recommended`, and the script was then run against that scan from its
  settings record, ten regions of 10 Mb under the same profile and rate. No
  statistic of that run depends on the marker density, so it is not thinned,
  where the stored case at the same rate is.
- **One two-population case end to end,** since the stored two-population
  null has five regions and no panel scanned against it. The YRI panel
  against CEU, chromosome 22 over the span of the deCODE map, was scanned
  with `--xpehh --xpnsl --rsb` in base pairs, and the script was then run
  against that scan from its settings record, ten regions of 10 Mb under the
  human profile with `--deme YRI,CEU` on the same map. The panel's windows
  are ranked by their share of extreme loci, houki's default, in each tail.

The panels were also ranked again by the mean (`houki norm --win-rank mean`
with the record's own options), which changes no measure, only which one the
`perc` column ranks.

**The measures.** A window's mean is the column `Window::measure` ranks it
by: `mean_abs_norm` for iHS, nSL and their unphased forms, the signed
`mean_norm` for iHH12 and for the top tail of XP-EHH and Rsb. The bottom
tail's mean is the negative of that column, its largest score the negative of
the smallest and its share the fraction below the lower cutoff, so that a
larger value is the more extreme one in every measure. houki ranks both tails
of a window together, so the two are read over the same windows. Only windows
with enough loci to be ranked are in a pool, as the script pools them, and
the windows are `houki norm`'s 100 kb windows. A window is beyond a cutoff
when it is strictly above it, and the tenths of locus count are houki's own
ten groups.

**The rule, fixed before any table was made.** The pooled cutoff for the mean
stands if its held-out rate at a nominal 1% from ten regions lies within 0.5
to 2.0% overall, and if its jackknife error at ten regions, relative to the
cutoff, is no larger than the share's on every unthinned stored null.

Cutoffs of the share and the mean are given to three decimals and of the
largest score to two, each with the jackknife error over the regions; rates
are percentages to two decimals and shares of a panel's windows to one.

*Table 175. The 1% cutoff of each measure per stored null, with its jackknife
error over the regions and the number of ranked windows the pool holds. The
number of regions and the thinning condition are in the null's name, as
Table 93 labels them: a thinned null reproduces the panel's marker spacing,
which Table 93 found iHH12's window measures depend on. "iHH12, density" is
the same regions normalised again with `--density-norm`, and ", bottom" the
same windows read in their bottom tail. Statistics as each null holds them.*

| null (regions) | statistic | windows | share | largest | mean |
|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (10, thinned) | iHS | 1,000 | 0.245 ± 0.128 | 4.21 ± 0.03 | 1.437 ± 0.463 |
|  | nSL | 1,000 | 0.200 ± 0.095 | 4.59 ± 0.07 | 1.300 ± 0.403 |
|  | iHH12 | 1,000 | 1.000 ± 0.637 | 36.94 ± 20.98 | 6.907 ± 4.786 |
|  | iHH12, density | 1,000 | 0.689 ± 0.511 | 39.76 ± 12.91 | 4.163 ± 2.811 |
| chicken, 3.4 × 10⁻⁸ (10, thinned) | iHS | 999 | 0.632 ± 0.032 | 4.38 ± 0.09 | 2.166 ± 0.042 |
|  | nSL | 999 | 0.619 ± 0.042 | 4.39 ± 0.05 | 2.182 ± 0.059 |
|  | iHH12 | 999 | 1.000 ± 0.000 | 47.62 ± 2.94 | 43.970 ± 1.972 |
|  | iHH12, density | 999 | 1.000 ± 0.000 | 43.37 ± 1.94 | 38.748 ± 3.808 |
| chicken, 1.0 × 10⁻⁷ (10, thinned) | iHS | 1,000 | 0.125 ± 0.002 | 4.91 ± 0.01 | 1.291 ± 0.013 |
|  | nSL | 1,000 | 0.200 ± 0.020 | 4.43 ± 0.08 | 1.410 ± 0.014 |
|  | iHH12 | 1,000 | 1.000 ± 0.000 | 34.26 ± 0.57 | 15.248 ± 0.638 |
|  | iHH12, density | 1,000 | 1.000 ± 0.000 | 33.42 ± 0.62 | 14.175 ± 0.565 |
| YRI, base pairs (10, thinned) | iHS | 848 | 0.284 ± 0.036 | 4.52 ± 0.04 | 1.522 ± 0.108 |
|  | nSL | 874 | 0.259 ± 0.017 | 5.28 ± 0.27 | 1.408 ± 0.077 |
|  | iHH12 | 868 | 1.000 ± 0.000 | 3.83 ± 0.32 | 3.227 ± 0.312 |
|  | iHH12, density | 868 | 1.000 ± 0.000 | 3.59 ± 0.21 | 2.993 ± 0.296 |
| YRI, map (10, thinned) | iHS | 848 | 0.566 ± 0.067 | 5.63 ± 0.42 | 2.209 ± 0.107 |
|  | nSL | 874 | 0.259 ± 0.017 | 5.28 ± 0.27 | 1.408 ± 0.077 |
|  | iHH12 | 868 | 0.377 ± 0.038 | 11.52 ± 2.99 | 2.124 ± 0.437 |
|  | iHH12, density | 868 | 0.380 ± 0.039 | 11.47 ± 1.98 | 2.095 ± 0.131 |
| YRI, base pairs, 100 loci (10, thinned) | iHS | 802 | 0.267 ± 0.037 | 4.52 ± 0.04 | 1.460 ± 0.087 |
|  | nSL | 865 | 0.259 ± 0.019 | 5.29 ± 0.29 | 1.411 ± 0.077 |
|  | iHH12 | 859 | 1.000 ± 0.000 | 3.84 ± 0.38 | 3.228 ± 0.309 |
|  | iHH12, density | 859 | 1.000 ± 0.000 | 3.59 ± 0.21 | 3.001 ± 0.298 |
| YRI, map, 100 loci (10, thinned) | iHS | 801 | 0.575 ± 0.053 | 5.57 ± 0.36 | 2.211 ± 0.138 |
|  | nSL | 865 | 0.259 ± 0.019 | 5.29 ± 0.29 | 1.411 ± 0.077 |
|  | iHH12 | 859 | 0.365 ± 0.024 | 10.64 ± 0.69 | 1.969 ± 0.087 |
|  | iHH12, density | 859 | 0.378 ± 0.042 | 10.44 ± 0.55 | 2.020 ± 0.165 |
| YRI, map, floor 0.05 (10, thinned) | iHS | 848 | 0.285 ± 0.066 | 3.69 ± 0.05 | 1.556 ± 0.199 |
|  | nSL | 874 | 0.259 ± 0.017 | 5.28 ± 0.27 | 1.408 ± 0.077 |
|  | iHH12 | 868 | 0.377 ± 0.038 | 11.83 ± 3.08 | 2.144 ± 0.471 |
|  | iHH12, density | 868 | 0.380 ± 0.023 | 11.79 ± 2.06 | 2.111 ± 0.162 |
| YRI, uniform rate (10, thinned) | iHS | 872 | 0.216 ± 0.055 | 3.99 ± 0.09 | 1.310 ± 0.120 |
|  | nSL | 874 | 0.177 ± 0.006 | 4.06 ± 0.04 | 1.218 ± 0.012 |
|  | iHH12 | 874 | 0.631 ± 0.186 | 11.69 ± 6.72 | 2.450 ± 0.487 |
|  | iHH12, density | 874 | 0.469 ± 0.044 | 8.06 ± 3.25 | 2.046 ± 0.260 |
| CEU, base pairs (10, thinned) | iHS | 822 | 0.382 ± 0.018 | 4.16 ± 0.26 | 1.691 ± 0.044 |
|  | nSL | 872 | 0.333 ± 0.072 | 4.00 ± 0.07 | 1.689 ± 0.072 |
|  | iHH12 | 853 | 1.000 ± 0.000 | 3.40 ± 0.44 | 3.068 ± 0.310 |
|  | iHH12, density | 853 | 1.000 ± 0.000 | 3.56 ± 0.35 | 3.324 ± 0.337 |
| CEU, map (10, thinned) | iHS | 822 | 0.372 ± 0.041 | 4.32 ± 0.57 | 1.824 ± 0.125 |
|  | nSL | 872 | 0.333 ± 0.072 | 4.00 ± 0.07 | 1.689 ± 0.072 |
|  | iHH12 | 853 | 0.585 ± 0.061 | 7.85 ± 0.92 | 2.367 ± 0.153 |
|  | iHH12, density | 853 | 0.549 ± 0.052 | 7.77 ± 0.39 | 2.295 ± 0.217 |
| chicken, nested (5) | iHS | 500 | 0.097 ± 0.001 | 4.40 ± 0.06 | 0.945 ± 0.004 |
|  | nSL | 500 | 0.103 ± 0.004 | 5.00 ± 0.07 | 0.965 ± 0.014 |
|  | iHH12 | 500 | 0.154 ± 0.006 | 5.83 ± 0.12 | 0.620 ± 0.059 |
|  | iHH12, density | 500 | 0.154 ± 0.004 | 5.83 ± 0.10 | 0.621 ± 0.044 |
| chicken, nested (10) | iHS | 1,000 | 0.099 ± 0.001 | 4.39 ± 0.06 | 0.947 ± 0.003 |
|  | nSL | 1,000 | 0.100 ± 0.002 | 4.88 ± 0.06 | 0.966 ± 0.007 |
|  | iHH12 | 1,000 | 0.158 ± 0.013 | 6.41 ± 0.29 | 0.659 ± 0.012 |
|  | iHH12, density | 1,000 | 0.154 ± 0.006 | 6.41 ± 0.15 | 0.625 ± 0.050 |
| chicken, nested (20) | iHS | 2,000 | 0.098 ± 0.003 | 4.52 ± 0.07 | 0.954 ± 0.008 |
|  | nSL | 2,000 | 0.103 ± 0.004 | 4.85 ± 0.04 | 0.956 ± 0.007 |
|  | iHH12 | 2,000 | 0.166 ± 0.008 | 6.35 ± 0.08 | 0.681 ± 0.019 |
|  | iHH12, density | 2,000 | 0.163 ± 0.007 | 6.33 ± 0.18 | 0.668 ± 0.037 |
| chicken, nested (50) | iHS | 5,000 | 0.101 ± 0.001 | 4.37 ± 0.01 | 0.955 ± 0.004 |
|  | nSL | 5,000 | 0.102 ± 0.001 | 4.80 ± 0.00 | 0.965 ± 0.003 |
|  | iHH12 | 5,000 | 0.158 ± 0.001 | 6.16 ± 0.04 | 0.662 ± 0.015 |
|  | iHH12, density | 5,000 | 0.156 ± 0.004 | 6.17 ± 0.09 | 0.646 ± 0.012 |
| chicken, true phase (20) | iHS | 2,000 | 0.109 ± 0.006 | 4.94 ± 0.18 | 0.980 ± 0.008 |
|  | nSL | 2,000 | 0.109 ± 0.002 | 4.73 ± 0.06 | 0.983 ± 0.008 |
|  | iHH12 | 2,000 | 0.166 ± 0.004 | 6.10 ± 0.08 | 0.682 ± 0.006 |
|  | iHH12, density | 2,000 | 0.168 ± 0.007 | 6.12 ± 0.09 | 0.666 ± 0.017 |
| chicken, errors (20) | iHS | 2,000 | 0.101 ± 0.002 | 4.38 ± 0.02 | 0.961 ± 0.004 |
|  | nSL | 2,000 | 0.103 ± 0.003 | 4.71 ± 0.03 | 0.966 ± 0.008 |
|  | iHH12 | 2,000 | 0.161 ± 0.002 | 6.08 ± 0.10 | 0.681 ± 0.014 |
|  | iHH12, density | 2,000 | 0.159 ± 0.005 | 6.09 ± 0.07 | 0.673 ± 0.018 |
| chicken, Beagle (20) | iHS | 2,000 | 0.099 ± 0.001 | 4.41 ± 0.02 | 0.958 ± 0.008 |
|  | nSL | 2,000 | 0.102 ± 0.001 | 4.83 ± 0.08 | 0.967 ± 0.005 |
|  | iHH12 | 2,000 | 0.160 ± 0.009 | 6.19 ± 0.14 | 0.651 ± 0.014 |
|  | iHH12, density | 2,000 | 0.160 ± 0.004 | 6.20 ± 0.08 | 0.642 ± 0.030 |
| chicken, Beagle again (20) | iHS | 2,000 | 0.100 ± 0.002 | 4.38 ± 0.04 | 0.955 ± 0.016 |
|  | nSL | 2,000 | 0.099 ± 0.002 | 4.84 ± 0.03 | 0.959 ± 0.011 |
|  | iHH12 | 2,000 | 0.159 ± 0.003 | 6.36 ± 0.13 | 0.710 ± 0.035 |
|  | iHH12, density | 2,000 | 0.160 ± 0.004 | 6.35 ± 0.09 | 0.689 ± 0.015 |
| chicken, iHS alone (10) | iHS | 1,000 | 0.099 ± 0.002 | 4.34 ± 0.13 | 0.958 ± 0.017 |
| chicken, iHS alone (20) | iHS | 2,000 | 0.103 ± 0.005 | 4.38 ± 0.03 | 0.962 ± 0.005 |
| chicken, iHS alone (100) | iHS | 10,000 | 0.102 ± 0.001 | 4.38 ± 0.03 | 0.970 ± 0.005 |
| YRI, map, true phase (20) | iHS | 1,942 | 0.407 ± 0.060 | 4.84 ± 0.30 | 1.851 ± 0.096 |
|  | nSL | 2,000 | 0.248 ± 0.027 | 4.77 ± 0.12 | 1.380 ± 0.029 |
|  | iHH12 | 1,973 | 0.415 ± 0.013 | 10.25 ± 0.49 | 2.031 ± 0.052 |
|  | iHH12, density | 1,973 | 0.414 ± 0.020 | 10.26 ± 0.78 | 2.059 ± 0.190 |
| YRI, map, Beagle (20) | iHS | 1,942 | 0.424 ± 0.096 | 4.92 ± 0.31 | 1.842 ± 0.098 |
|  | nSL | 2,000 | 0.248 ± 0.020 | 4.88 ± 0.16 | 1.380 ± 0.028 |
|  | iHH12 | 1,973 | 0.412 ± 0.014 | 10.19 ± 0.53 | 2.028 ± 0.058 |
|  | iHH12, density | 1,973 | 0.411 ± 0.021 | 10.25 ± 0.71 | 2.054 ± 0.180 |
| YRI against CEU (5) | XP-EHH | 464 | 0.125 ± 0.014 | 3.09 ± 0.08 | 1.074 ± 0.029 |
|  | XP-EHH, bottom | 464 | 0.449 ± 0.058 | 3.54 ± 0.08 | 1.673 ± 0.103 |
|  | Rsb | 466 | 0.012 ± 0.009 | 3.47 ± 0.47 | 0.643 ± 0.036 |
|  | Rsb, bottom | 466 | 0.518 ± 0.033 | 12.50 ± 1.17 | 2.312 ± 0.104 |

*Table 176. The same at 0.1%. Ten regions give 848 to 1,000 ranked windows, so
a 0.1% cutoff of a window measure rests on one window of the pool, which
Table 61 and Section 3.40 found and the run itself says.*

| null (regions) | statistic | windows | share | largest | mean |
|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (10, thinned) | iHS | 1,000 | 0.833 ± 0.563 | 4.68 ± 0.20 | 2.527 ± 0.980 |
|  | nSL | 1,000 | 0.786 ± 0.543 | 5.16 ± 0.39 | 2.505 ± 1.093 |
|  | iHH12 | 1,000 | 1.000 ± 0.124 | 99.24 ± 67.15 | 79.414 ± 69.201 |
|  | iHH12, density | 1,000 | 1.000 ± 0.253 | 77.08 ± 31.25 | 69.316 ± 59.135 |
| chicken, 3.4 × 10⁻⁸ (10, thinned) | iHS | 999 | 0.737 ± 0.016 | 4.95 ± 0.05 | 2.471 ± 0.166 |
|  | nSL | 999 | 0.737 ± 0.050 | 4.70 ± 0.01 | 2.566 ± 0.299 |
|  | iHH12 | 999 | 1.000 ± 0.000 | 55.98 ± 0.48 | 50.057 ± 1.090 |
|  | iHH12, density | 999 | 1.000 ± 0.000 | 54.36 ± 2.39 | 47.544 ± 0.586 |
| chicken, 1.0 × 10⁻⁷ (10, thinned) | iHS | 1,000 | 0.235 ± 0.040 | 5.11 ± 0.10 | 1.417 ± 0.030 |
|  | nSL | 1,000 | 0.262 ± 0.020 | 4.61 ± 0.04 | 1.549 ± 0.036 |
|  | iHH12 | 1,000 | 1.000 ± 0.000 | 38.78 ± 1.00 | 19.714 ± 0.691 |
|  | iHH12, density | 1,000 | 1.000 ± 0.000 | 37.65 ± 0.88 | 18.895 ± 0.559 |
| YRI, base pairs (10, thinned) | iHS | 848 | 0.385 ± 0.025 | 5.26 ± 0.14 | 1.833 ± 0.128 |
|  | nSL | 874 | 0.329 ± 0.010 | 5.90 ± 0.18 | 1.600 ± 0.018 |
|  | iHH12 | 868 | 1.000 ± 0.000 | 5.90 ± 1.09 | 4.314 ± 0.939 |
|  | iHH12, density | 868 | 1.000 ± 0.000 | 5.06 ± 0.57 | 4.118 ± 0.977 |
| YRI, map (10, thinned) | iHS | 848 | 0.698 ± 0.067 | 6.75 ± 0.56 | 2.569 ± 0.249 |
|  | nSL | 874 | 0.329 ± 0.010 | 5.90 ± 0.18 | 1.600 ± 0.018 |
|  | iHH12 | 868 | 0.621 ± 0.081 | 22.10 ± 3.67 | 3.424 ± 1.045 |
|  | iHH12, density | 868 | 0.602 ± 0.050 | 19.55 ± 2.10 | 2.895 ± 0.270 |
| YRI, base pairs, 100 loci (10, thinned) | iHS | 802 | 0.388 ± 0.040 | 5.26 ± 0.13 | 1.700 ± 0.070 |
|  | nSL | 865 | 0.329 ± 0.010 | 5.91 ± 0.18 | 1.600 ± 0.018 |
|  | iHH12 | 859 | 1.000 ± 0.000 | 5.90 ± 1.09 | 4.315 ± 0.939 |
|  | iHH12, density | 859 | 1.000 ± 0.000 | 5.06 ± 0.57 | 4.120 ± 0.978 |
| YRI, map, 100 loci (10, thinned) | iHS | 801 | 0.709 ± 0.076 | 6.77 ± 0.62 | 2.605 ± 0.273 |
|  | nSL | 865 | 0.329 ± 0.010 | 5.91 ± 0.18 | 1.600 ± 0.018 |
|  | iHH12 | 859 | 0.551 ± 0.102 | 22.10 ± 3.65 | 2.566 ± 0.139 |
|  | iHH12, density | 859 | 0.571 ± 0.115 | 19.57 ± 2.09 | 2.711 ± 0.117 |
| YRI, map, floor 0.05 (10, thinned) | iHS | 848 | 0.437 ± 0.010 | 4.30 ± 0.18 | 1.873 ± 0.068 |
|  | nSL | 874 | 0.329 ± 0.010 | 5.90 ± 0.18 | 1.600 ± 0.018 |
|  | iHH12 | 868 | 0.631 ± 0.085 | 22.73 ± 3.79 | 3.501 ± 1.094 |
|  | iHH12, density | 868 | 0.603 ± 0.052 | 20.11 ± 2.14 | 2.921 ± 0.274 |
| YRI, uniform rate (10, thinned) | iHS | 872 | 0.553 ± 0.225 | 4.28 ± 0.07 | 1.801 ± 0.100 |
|  | nSL | 874 | 0.250 ± 0.039 | 4.56 ± 0.16 | 1.373 ± 0.009 |
|  | iHH12 | 874 | 1.000 ± 0.270 | 15.71 ± 5.13 | 7.310 ± 4.578 |
|  | iHH12, density | 874 | 0.817 ± 0.179 | 14.61 ± 5.13 | 5.825 ± 2.984 |
| CEU, base pairs (10, thinned) | iHS | 822 | 0.616 ± 0.084 | 5.02 ± 0.48 | 2.088 ± 0.148 |
|  | nSL | 872 | 0.554 ± 0.044 | 4.49 ± 0.21 | 2.053 ± 0.097 |
|  | iHH12 | 853 | 1.000 ± 0.000 | 4.31 ± 0.42 | 4.088 ± 0.568 |
|  | iHH12, density | 853 | 1.000 ± 0.000 | 4.48 ± 0.51 | 4.265 ± 0.655 |
| CEU, map (10, thinned) | iHS | 822 | 0.614 ± 0.055 | 5.22 ± 0.75 | 2.066 ± 0.087 |
|  | nSL | 872 | 0.554 ± 0.044 | 4.49 ± 0.21 | 2.053 ± 0.097 |
|  | iHH12 | 853 | 0.991 ± 0.020 | 10.20 ± 0.85 | 3.537 ± 0.202 |
|  | iHH12, density | 853 | 0.905 ± 0.108 | 9.68 ± 0.52 | 3.547 ± 0.185 |
| chicken, nested (5) | iHS | 500 | 0.136 ± 0.030 | 4.89 ± 0.16 | 1.059 ± 0.073 |
|  | nSL | 500 | 0.138 ± 0.027 | 5.39 ± 0.11 | 1.063 ± 0.064 |
|  | iHH12 | 500 | 0.188 ± 0.011 | 6.51 ± 0.04 | 0.864 ± 0.078 |
|  | iHH12, density | 500 | 0.181 ± 0.008 | 6.50 ± 0.02 | 0.843 ± 0.094 |
| chicken, nested (10) | iHS | 1,000 | 0.129 ± 0.022 | 5.00 ± 0.22 | 1.037 ± 0.064 |
|  | nSL | 1,000 | 0.129 ± 0.018 | 5.49 ± 0.22 | 1.058 ± 0.059 |
|  | iHH12 | 1,000 | 0.191 ± 0.009 | 7.42 ± 0.27 | 0.848 ± 0.081 |
|  | iHH12, density | 1,000 | 0.184 ± 0.005 | 7.51 ± 0.28 | 0.854 ± 0.124 |
| chicken, nested (20) | iHS | 2,000 | 0.129 ± 0.010 | 4.94 ± 0.03 | 1.049 ± 0.009 |
|  | nSL | 2,000 | 0.136 ± 0.014 | 5.23 ± 0.04 | 1.050 ± 0.062 |
|  | iHH12 | 2,000 | 0.230 ± 0.017 | 7.30 ± 0.01 | 0.972 ± 0.134 |
|  | iHH12, density | 2,000 | 0.221 ± 0.005 | 7.39 ± 0.13 | 0.906 ± 0.064 |
| chicken, nested (50) | iHS | 5,000 | 0.136 ± 0.004 | 4.91 ± 0.30 | 1.047 ± 0.014 |
|  | nSL | 5,000 | 0.143 ± 0.014 | 5.46 ± 0.31 | 1.068 ± 0.015 |
|  | iHH12 | 5,000 | 0.241 ± 0.004 | 7.71 ± 0.02 | 1.056 ± 0.233 |
|  | iHH12, density | 5,000 | 0.238 ± 0.010 | 7.73 ± 0.13 | 1.008 ± 0.155 |
| chicken, true phase (20) | iHS | 2,000 | 0.141 ± 0.002 | 5.41 ± 0.15 | 1.071 ± 0.007 |
|  | nSL | 2,000 | 0.143 ± 0.008 | 5.50 ± 0.01 | 1.088 ± 0.061 |
|  | iHH12 | 2,000 | 0.256 ± 0.044 | 7.29 ± 0.20 | 1.026 ± 0.042 |
|  | iHH12, density | 2,000 | 0.239 ± 0.021 | 7.29 ± 0.15 | 1.035 ± 0.075 |
| chicken, errors (20) | iHS | 2,000 | 0.121 ± 0.001 | 4.79 ± 0.02 | 1.035 ± 0.011 |
|  | nSL | 2,000 | 0.126 ± 0.005 | 5.07 ± 0.03 | 1.024 ± 0.007 |
|  | iHH12 | 2,000 | 0.235 ± 0.043 | 7.81 ± 0.37 | 0.886 ± 0.033 |
|  | iHH12, density | 2,000 | 0.225 ± 0.036 | 7.72 ± 0.31 | 0.869 ± 0.020 |
| chicken, Beagle (20) | iHS | 2,000 | 0.133 ± 0.006 | 4.74 ± 0.04 | 1.045 ± 0.038 |
|  | nSL | 2,000 | 0.138 ± 0.008 | 5.18 ± 0.05 | 1.057 ± 0.037 |
|  | iHH12 | 2,000 | 0.222 ± 0.008 | 7.78 ± 0.26 | 1.039 ± 0.110 |
|  | iHH12, density | 2,000 | 0.222 ± 0.002 | 7.81 ± 0.36 | 0.994 ± 0.013 |
| chicken, Beagle again (20) | iHS | 2,000 | 0.118 ± 0.004 | 4.92 ± 0.20 | 1.010 ± 0.001 |
|  | nSL | 2,000 | 0.120 ± 0.003 | 5.29 ± 0.01 | 1.011 ± 0.016 |
|  | iHH12 | 2,000 | 0.218 ± 0.003 | 7.72 ± 0.40 | 0.881 ± 0.052 |
|  | iHH12, density | 2,000 | 0.218 ± 0.009 | 7.63 ± 0.32 | 0.866 ± 0.017 |
| chicken, iHS alone (10) | iHS | 1,000 | 0.121 ± 0.003 | 4.91 ± 0.05 | 1.019 ± 0.013 |
| chicken, iHS alone (20) | iHS | 2,000 | 0.128 ± 0.003 | 5.22 ± 0.27 | 1.063 ± 0.038 |
| chicken, iHS alone (100) | iHS | 10,000 | 0.125 ± 0.001 | 4.87 ± 0.01 | 1.034 ± 0.004 |
| YRI, map, true phase (20) | iHS | 1,942 | 0.669 ± 0.072 | 10.10 ± 2.61 | 2.501 ± 0.162 |
|  | nSL | 2,000 | 0.478 ± 0.049 | 6.18 ± 0.52 | 1.963 ± 0.096 |
|  | iHH12 | 1,973 | 0.539 ± 0.051 | 18.24 ± 0.22 | 2.875 ± 0.218 |
|  | iHH12, density | 1,973 | 0.486 ± 0.017 | 18.12 ± 1.14 | 2.901 ± 0.355 |
| YRI, map, Beagle (20) | iHS | 1,942 | 0.669 ± 0.053 | 9.97 ± 1.86 | 2.493 ± 0.075 |
|  | nSL | 2,000 | 0.478 ± 0.037 | 6.36 ± 0.74 | 1.974 ± 0.110 |
|  | iHH12 | 1,973 | 0.529 ± 0.039 | 18.24 ± 0.28 | 2.878 ± 0.248 |
|  | iHH12, density | 1,973 | 0.485 ± 0.018 | 18.11 ± 1.19 | 2.904 ± 0.385 |
| YRI against CEU (5) | XP-EHH | 464 | 0.365 ± 0.026 | 3.29 ± 0.08 | 1.878 ± 0.092 |
|  | XP-EHH, bottom | 464 | 0.903 ± 0.187 | 3.95 ± 0.25 | 2.310 ± 0.266 |
|  | Rsb | 466 | 0.141 ± 0.078 | 7.19 ± 2.61 | 1.144 ± 0.300 |
|  | Rsb, bottom | 466 | 0.769 ± 0.066 | 15.56 ± 0.86 | 2.821 ± 0.170 |

*Table 177. The nested chicken runs at 2.1 × 10⁻⁸ per bp without thinning,
each normalised on its own regions, the first k of the same 50 regions of
10 Mb: the 1% cutoff of each measure with its jackknife error. Table 96 has
the locus cutoffs of the same runs.*

| statistic | regions | share | largest | mean |
|---|---|---|---|---|
| iHS | 5 | 0.097 ± 0.001 | 4.40 ± 0.06 | 0.945 ± 0.004 |
|  | 10 | 0.099 ± 0.001 | 4.39 ± 0.06 | 0.947 ± 0.003 |
|  | 20 | 0.098 ± 0.003 | 4.52 ± 0.07 | 0.954 ± 0.008 |
|  | 50 | 0.101 ± 0.001 | 4.37 ± 0.01 | 0.955 ± 0.004 |
| nSL | 5 | 0.103 ± 0.004 | 5.00 ± 0.07 | 0.965 ± 0.014 |
|  | 10 | 0.100 ± 0.002 | 4.88 ± 0.06 | 0.966 ± 0.007 |
|  | 20 | 0.103 ± 0.004 | 4.85 ± 0.04 | 0.956 ± 0.007 |
|  | 50 | 0.102 ± 0.001 | 4.80 ± 0.00 | 0.965 ± 0.003 |
| iHH12 | 5 | 0.154 ± 0.006 | 5.83 ± 0.12 | 0.620 ± 0.059 |
|  | 10 | 0.158 ± 0.013 | 6.41 ± 0.29 | 0.659 ± 0.012 |
|  | 20 | 0.166 ± 0.008 | 6.35 ± 0.08 | 0.681 ± 0.019 |
|  | 50 | 0.158 ± 0.001 | 6.16 ± 0.04 | 0.662 ± 0.015 |
| iHH12, density | 5 | 0.154 ± 0.004 | 5.83 ± 0.10 | 0.621 ± 0.044 |
|  | 10 | 0.154 ± 0.006 | 6.41 ± 0.15 | 0.625 ± 0.050 |
|  | 20 | 0.163 ± 0.007 | 6.33 ± 0.18 | 0.668 ± 0.037 |
|  | 50 | 0.156 ± 0.004 | 6.17 ± 0.09 | 0.646 ± 0.012 |

*Table 178. Held out: the cutoff taken from ten of the 50 regions of the
largest nested run and applied to the other 40, over 40 random splits with a
fixed seed. The realised rate at the two nominal rates, overall and in the
sparsest and the densest tenth of the held-out windows by locus count, as the
mean over the splits with its range. "Mean, per group" is the alternative
that was not taken: a cutoff inside each of houki's ten groups of locus count
of the training windows, a window held against its own group's.*

| statistic | nominal | cutoff of | overall, % | sparsest tenth, % | densest tenth, % |
|---|---|---|---|---|---|
| iHS | 1.0% | share | 1.03 (0.43–2.88) | 1.79 (0.25–4.71) | 0.17 (0.00–0.76) |
|  |  | largest | 0.95 (0.53–1.62) | 1.72 (0.75–3.18) | 0.52 (0.00–1.03) |
|  |  | mean | 1.06 (0.40–1.82) | 1.93 (0.73–3.23) | 0.01 (0.00–0.25) |
|  |  | mean, per group | 1.90 (0.62–3.20) | 1.63 (0.24–5.11) | 2.05 (0.25–8.62) |
|  | 0.1% | share | 0.19 (0.00–0.65) | 0.68 (0.00–1.49) | 0.00 (0.00–0.00) |
|  |  | largest | 0.16 (0.00–0.55) | 0.31 (0.00–0.98) | 0.04 (0.00–0.52) |
|  |  | mean | 0.19 (0.00–0.73) | 0.70 (0.00–1.99) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 0.91 (0.35–1.62) | 0.89 (0.00–4.14) | 0.86 (0.00–6.01) |
| nSL | 1.0% | share | 1.07 (0.43–2.50) | 2.19 (0.75–5.11) | 0.18 (0.00–0.76) |
|  |  | largest | 1.04 (0.38–1.62) | 1.20 (0.25–1.50) | 0.87 (0.00–1.54) |
|  |  | mean | 1.04 (0.45–1.82) | 2.41 (0.75–4.19) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 1.92 (0.90–3.12) | 1.66 (0.00–6.44) | 2.01 (0.25–8.09) |
|  | 0.1% | share | 0.18 (0.00–0.60) | 0.72 (0.00–1.25) | 0.00 (0.00–0.00) |
|  |  | largest | 0.19 (0.00–0.57) | 0.39 (0.00–0.75) | 0.01 (0.00–0.25) |
|  |  | mean | 0.19 (0.00–0.60) | 0.76 (0.00–1.48) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 0.96 (0.27–1.77) | 0.92 (0.00–3.96) | 1.10 (0.25–5.74) |
| iHH12 | 1.0% | share | 1.09 (0.43–1.68) | 4.62 (0.98–7.06) | 0.15 (0.00–0.26) |
|  |  | largest | 1.12 (0.43–2.12) | 2.75 (0.98–5.47) | 0.00 (0.00–0.00) |
|  |  | mean | 1.06 (0.53–1.65) | 5.34 (2.68–8.45) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 2.11 (1.03–3.43) | 2.11 (0.00–6.13) | 2.08 (0.00–6.50) |
|  | 0.1% | share | 0.21 (0.03–0.70) | 0.96 (0.00–2.72) | 0.00 (0.00–0.00) |
|  |  | largest | 0.18 (0.00–0.60) | 0.38 (0.00–1.74) | 0.00 (0.00–0.00) |
|  |  | mean | 0.19 (0.00–0.57) | 1.16 (0.00–2.72) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 1.14 (0.27–2.73) | 1.13 (0.00–4.66) | 1.16 (0.00–5.75) |
| iHH12, density | 1.0% | share | 1.11 (0.65–2.08) | 4.51 (1.92–8.74) | 0.19 (0.00–0.26) |
|  |  | largest | 1.09 (0.40–2.08) | 2.44 (0.97–4.73) | 0.00 (0.00–0.00) |
|  |  | mean | 1.05 (0.40–1.60) | 5.18 (1.95–7.97) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 2.10 (1.07–3.40) | 2.15 (0.00–5.80) | 2.05 (0.00–6.00) |
|  | 0.1% | share | 0.19 (0.03–0.62) | 0.86 (0.00–2.47) | 0.00 (0.00–0.00) |
|  |  | largest | 0.17 (0.00–0.60) | 0.39 (0.00–1.66) | 0.00 (0.00–0.00) |
|  |  | mean | 0.18 (0.03–0.68) | 1.05 (0.00–2.96) | 0.00 (0.00–0.00) |
|  |  | mean, per group | 1.12 (0.35–2.50) | 1.08 (0.00–3.17) | 1.23 (0.00–5.75) |

*Table 179. Where a null's own exceedances lie. Of the null's windows beyond
its 1% cutoff, how many are in the sparsest tenth of its ranked windows by
locus count (k of m), and beside each measure Spearman's correlation ρ of the
locus count with that measure over the same windows. A measure that saturates
has no window strictly beyond its cutoff and, where it is constant, no
correlation. A row marked ", bottom" is the same windows read in their bottom
tail.*

| null (regions) | statistic | share | ρ | largest | ρ | mean | ρ |
|---|---|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (10, thinned) | iHS | 10 of 10 | 0.06 | 0 of 10 | 0.33 | 10 of 10 | 0.03 |
|  | nSL | 10 of 10 | 0.08 | 0 of 10 | 0.20 | 10 of 10 | 0.15 |
|  | iHH12 | 0 of 0 | −0.60 | 10 of 10 | −0.79 | 10 of 10 | −0.93 |
|  | iHH12, density | 10 of 10 | −0.57 | 10 of 10 | −0.56 | 10 of 10 | −0.61 |
| chicken, 3.4 × 10⁻⁸ (10, thinned) | iHS | 10 of 10 | 0.04 | 0 of 10 | 0.41 | 10 of 10 | −0.07 |
|  | nSL | 10 of 10 | 0.02 | 0 of 10 | 0.29 | 10 of 10 | 0.05 |
|  | iHH12 | 0 of 0 | −0.52 | 10 of 10 | −0.87 | 10 of 10 | −0.98 |
|  | iHH12, density | 0 of 0 | −0.56 | 10 of 10 | −0.70 | 10 of 10 | −0.74 |
| chicken, 1.0 × 10⁻⁷ (10, thinned) | iHS | 9 of 9 | 0.31 | 0 of 10 | 0.49 | 10 of 10 | 0.16 |
|  | nSL | 10 of 10 | 0.13 | 0 of 10 | 0.35 | 10 of 10 | 0.13 |
|  | iHH12 | 0 of 0 | −0.64 | 10 of 10 | −0.76 | 10 of 10 | −0.99 |
|  | iHH12, density | 0 of 0 | −0.64 | 10 of 10 | −0.62 | 10 of 10 | −0.80 |
| YRI, base pairs (10, thinned) | iHS | 3 of 9 | 0.13 | 0 of 9 | 0.21 | 2 of 9 | 0.12 |
|  | nSL | 3 of 9 | 0.00 | 1 of 9 | 0.05 | 2 of 9 | 0.01 |
|  | iHH12 | 0 of 0 | −0.12 | 5 of 9 | −0.15 | 3 of 9 | −0.15 |
|  | iHH12, density | 0 of 0 | −0.03 | 5 of 9 | −0.05 | 3 of 9 | −0.06 |
| YRI, map (10, thinned) | iHS | 1 of 9 | −0.00 | 2 of 9 | 0.08 | 1 of 9 | −0.06 |
|  | nSL | 3 of 9 | 0.00 | 1 of 9 | 0.05 | 2 of 9 | 0.01 |
|  | iHH12 | 4 of 9 | −0.06 | 4 of 9 | −0.09 | 5 of 9 | −0.13 |
|  | iHH12, density | 2 of 9 | −0.02 | 4 of 9 | −0.05 | 4 of 9 | −0.07 |
| YRI, base pairs, 100 loci (10, thinned) | iHS | 1 of 9 | 0.13 | 0 of 9 | 0.16 | 1 of 9 | 0.13 |
|  | nSL | 3 of 9 | 0.01 | 1 of 9 | 0.05 | 2 of 9 | 0.01 |
|  | iHH12 | 0 of 0 | −0.09 | 5 of 9 | −0.14 | 3 of 9 | −0.13 |
|  | iHH12, density | 0 of 0 | −0.03 | 5 of 9 | −0.04 | 3 of 9 | −0.06 |
| YRI, map, 100 loci (10, thinned) | iHS | 2 of 8 | −0.04 | 2 of 8 | 0.02 | 3 of 8 | −0.08 |
|  | nSL | 3 of 9 | 0.01 | 1 of 9 | 0.05 | 2 of 9 | 0.01 |
|  | iHH12 | 2 of 9 | −0.05 | 3 of 9 | −0.08 | 2 of 9 | −0.11 |
|  | iHH12, density | 1 of 9 | −0.01 | 2 of 9 | −0.04 | 2 of 9 | −0.06 |
| YRI, map, floor 0.05 (10, thinned) | iHS | 4 of 9 | 0.06 | 1 of 9 | 0.12 | 3 of 9 | 0.03 |
|  | nSL | 3 of 9 | 0.00 | 1 of 9 | 0.05 | 2 of 9 | 0.01 |
|  | iHH12 | 4 of 9 | −0.07 | 4 of 9 | −0.10 | 5 of 9 | −0.15 |
|  | iHH12, density | 2 of 9 | −0.03 | 4 of 9 | −0.06 | 4 of 9 | −0.09 |
| YRI, uniform rate (10, thinned) | iHS | 6 of 9 | 0.07 | 3 of 9 | 0.16 | 7 of 9 | 0.05 |
|  | nSL | 2 of 9 | −0.04 | 0 of 9 | 0.09 | 1 of 9 | −0.05 |
|  | iHH12 | 6 of 9 | −0.35 | 8 of 9 | −0.45 | 7 of 9 | −0.53 |
|  | iHH12, density | 4 of 9 | −0.16 | 8 of 9 | −0.21 | 3 of 9 | −0.28 |
| CEU, base pairs (10, thinned) | iHS | 0 of 9 | 0.07 | 1 of 9 | 0.13 | 0 of 9 | 0.00 |
|  | nSL | 0 of 9 | −0.03 | 0 of 9 | 0.05 | 0 of 9 | −0.02 |
|  | iHH12 | 0 of 0 | 0.08 | 0 of 9 | −0.02 | 0 of 9 | −0.01 |
|  | iHH12, density | 0 of 0 | 0.18 | 0 of 9 | 0.08 | 0 of 9 | 0.07 |
| CEU, map (10, thinned) | iHS | 3 of 9 | −0.01 | 1 of 9 | 0.07 | 3 of 9 | −0.08 |
|  | nSL | 0 of 9 | −0.03 | 0 of 9 | 0.05 | 0 of 9 | −0.02 |
|  | iHH12 | 4 of 9 | −0.10 | 0 of 9 | −0.14 | 3 of 9 | −0.15 |
|  | iHH12, density | 2 of 9 | −0.04 | 0 of 9 | −0.08 | 1 of 9 | −0.08 |
| chicken, nested (5) | iHS | 1 of 5 | −0.09 | 3 of 5 | −0.01 | 1 of 5 | −0.10 |
|  | nSL | 1 of 5 | −0.16 | 1 of 5 | −0.04 | 2 of 5 | −0.16 |
|  | iHH12 | 4 of 5 | −0.40 | 0 of 5 | −0.31 | 4 of 5 | −0.57 |
|  | iHH12, density | 4 of 5 | −0.38 | 0 of 5 | −0.30 | 4 of 5 | −0.55 |
| chicken, nested (10) | iHS | 2 of 10 | −0.09 | 4 of 10 | −0.04 | 2 of 10 | −0.10 |
|  | nSL | 3 of 10 | −0.14 | 2 of 10 | −0.05 | 3 of 10 | −0.14 |
|  | iHH12 | 3 of 10 | −0.39 | 5 of 10 | −0.32 | 4 of 10 | −0.56 |
|  | iHH12, density | 3 of 10 | −0.36 | 5 of 10 | −0.30 | 5 of 10 | −0.53 |
| chicken, nested (20) | iHS | 4 of 20 | −0.03 | 2 of 20 | −0.01 | 3 of 20 | −0.04 |
|  | nSL | 5 of 20 | −0.05 | 3 of 20 | −0.04 | 3 of 20 | −0.06 |
|  | iHH12 | 8 of 20 | −0.37 | 4 of 20 | −0.27 | 5 of 20 | −0.52 |
|  | iHH12, density | 7 of 20 | −0.35 | 4 of 20 | −0.25 | 6 of 20 | −0.49 |
| chicken, nested (50) | iHS | 9 of 50 | −0.09 | 8 of 50 | −0.03 | 8 of 50 | −0.10 |
|  | nSL | 11 of 50 | −0.13 | 6 of 50 | −0.07 | 13 of 50 | −0.14 |
|  | iHH12 | 22 of 50 | −0.41 | 12 of 50 | −0.32 | 26 of 50 | −0.58 |
|  | iHH12, density | 21 of 50 | −0.39 | 11 of 50 | −0.30 | 25 of 50 | −0.55 |
| chicken, true phase (20) | iHS | 4 of 20 | −0.05 | 1 of 20 | 0.02 | 4 of 20 | −0.08 |
|  | nSL | 3 of 20 | −0.14 | 1 of 20 | −0.09 | 4 of 20 | −0.15 |
|  | iHH12 | 7 of 20 | −0.36 | 6 of 20 | −0.27 | 6 of 20 | −0.52 |
|  | iHH12, density | 7 of 20 | −0.35 | 5 of 20 | −0.25 | 8 of 20 | −0.50 |
| chicken, errors (20) | iHS | 5 of 20 | −0.07 | 3 of 20 | −0.02 | 5 of 20 | −0.08 |
|  | nSL | 6 of 20 | −0.11 | 4 of 20 | −0.07 | 6 of 20 | −0.11 |
|  | iHH12 | 8 of 20 | −0.39 | 6 of 20 | −0.31 | 14 of 20 | −0.54 |
|  | iHH12, density | 9 of 20 | −0.37 | 6 of 20 | −0.30 | 13 of 20 | −0.51 |
| chicken, Beagle (20) | iHS | 2 of 20 | −0.10 | 3 of 20 | −0.03 | 3 of 20 | −0.11 |
|  | nSL | 3 of 20 | −0.14 | 2 of 20 | −0.03 | 4 of 20 | −0.15 |
|  | iHH12 | 11 of 20 | −0.38 | 5 of 20 | −0.27 | 10 of 20 | −0.55 |
|  | iHH12, density | 10 of 20 | −0.37 | 4 of 20 | −0.26 | 10 of 20 | −0.53 |
| chicken, Beagle again (20) | iHS | 4 of 20 | −0.08 | 3 of 20 | −0.03 | 5 of 20 | −0.09 |
|  | nSL | 5 of 20 | −0.12 | 1 of 20 | −0.06 | 7 of 20 | −0.13 |
|  | iHH12 | 10 of 20 | −0.39 | 7 of 20 | −0.32 | 14 of 20 | −0.53 |
|  | iHH12, density | 10 of 20 | −0.37 | 8 of 20 | −0.30 | 13 of 20 | −0.51 |
| chicken, iHS alone (10) | iHS | 1 of 10 | −0.12 | 0 of 10 | −0.04 | 1 of 10 | −0.11 |
| chicken, iHS alone (20) | iHS | 2 of 20 | −0.13 | 1 of 20 | −0.05 | 4 of 20 | −0.11 |
| chicken, iHS alone (100) | iHS | 21 of 100 | −0.10 | 27 of 100 | −0.03 | 20 of 100 | −0.11 |
| YRI, map, true phase (20) | iHS | 4 of 20 | −0.03 | 3 of 20 | 0.03 | 4 of 20 | −0.10 |
|  | nSL | 1 of 20 | 0.05 | 0 of 20 | 0.12 | 1 of 20 | −0.06 |
|  | iHH12 | 4 of 20 | −0.03 | 0 of 20 | 0.01 | 1 of 20 | −0.05 |
|  | iHH12, density | 3 of 19 | −0.02 | 0 of 20 | 0.03 | 1 of 20 | −0.02 |
| YRI, map, Beagle (20) | iHS | 3 of 20 | −0.04 | 3 of 20 | 0.03 | 4 of 20 | −0.10 |
|  | nSL | 1 of 20 | 0.05 | 0 of 20 | 0.12 | 1 of 20 | −0.06 |
|  | iHH12 | 4 of 20 | −0.03 | 0 of 20 | 0.01 | 1 of 20 | −0.05 |
|  | iHH12, density | 3 of 20 | −0.02 | 0 of 20 | 0.02 | 1 of 20 | −0.02 |
| YRI against CEU (5) | XP-EHH | 2 of 5 | 0.16 | 0 of 5 | 0.32 | 2 of 5 | 0.14 |
|  | XP-EHH, bottom | 3 of 5 | −0.05 | 0 of 5 | 0.02 | 3 of 5 | −0.14 |
|  | Rsb | 2 of 5 | −0.16 | 2 of 5 | 0.11 | 3 of 5 | 0.41 |
|  | Rsb, bottom | 5 of 5 | −0.50 | 0 of 5 | −0.47 | 4 of 5 | −0.41 |

*Table 180. The panels against their nulls: the share of the panel's ranked
windows beyond each 1% cutoff, and of the windows houki ranks 1 under
`--win-rank mean`, how many the script gives a `p` of 0.01 or less by the
mean. The pairs are Section 3.40's, each panel read as its null is, with one
addition: the chicken panel at 2.1 × 10⁻⁸ per bp against the nested null of
50 regions, which is not thinned where the panel's own null is.*

| null (regions) | statistic | windows | share | largest | mean | rank 1 |
|---|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (10, thinned) | iHS | 1,965 | 4.2% | 5.2% | 4.9% | 20 of 20 |
|  | nSL | 1,967 | 4.3% | 2.8% | 4.9% | 20 of 20 |
|  | iHH12 | 1,964 | 0.0% | 0.0% | 0.0% | 0 of 20 |
|  | iHH12, density | 1,964 | 4.6% | 0.0% | 0.6% | 7 of 20 |
| chicken, 3.4 × 10⁻⁸ (10, thinned) | iHS | 359 | 0.0% | 7.5% | 0.8% | 3 of 10 |
|  | nSL | 359 | 0.3% | 5.6% | 0.3% | 1 of 10 |
|  | iHH12 | 359 | 0.0% | 0.0% | 0.0% | 0 of 10 |
|  | iHH12, density | 359 | 0.0% | 0.0% | 0.0% | 0 of 10 |
| chicken, 1.0 × 10⁻⁷ (10, thinned) | iHS | 69 | 11.6% | 7.2% | 7.2% | 3 of 10 |
|  | nSL | 68 | 5.9% | 7.4% | 1.5% | 1 of 10 |
|  | iHH12 | 69 | 0.0% | 0.0% | 0.0% | 0 of 10 |
|  | iHH12, density | 69 | 0.0% | 0.0% | 0.0% | 0 of 10 |
| YRI, base pairs (10, thinned) | iHS | 240 | 2.1% | 2.5% | 2.9% | 4 of 10 |
|  | nSL | 240 | 1.7% | 2.1% | 1.7% | 3 of 10 |
|  | iHH12 | 240 | 0.0% | 3.8% | 2.1% | 1 of 10 |
|  | iHH12, density | 240 | 0.0% | 2.5% | 1.2% | 1 of 10 |
| YRI, map (10, thinned) | iHS | 238 | 0.4% | 8.4% | 1.3% | 2 of 10 |
|  | nSL | 240 | 1.7% | 2.1% | 1.7% | 3 of 10 |
|  | iHH12 | 240 | 0.8% | 0.0% | 1.2% | 1 of 10 |
|  | iHH12, density | 240 | 0.8% | 0.0% | 0.8% | 2 of 10 |
| YRI, base pairs, 100 loci (10, thinned) | iHS | 236 | 2.1% | 2.5% | 2.5% | 4 of 10 |
|  | nSL | 236 | 1.3% | 2.1% | 1.3% | 2 of 10 |
|  | iHH12 | 236 | 0.0% | 2.5% | 0.8% | 1 of 10 |
|  | iHH12, density | 236 | 0.0% | 1.3% | 0.4% | 1 of 10 |
| YRI, map, 100 loci (10, thinned) | iHS | 225 | 0.4% | 8.9% | 1.3% | 2 of 10 |
|  | nSL | 236 | 1.3% | 2.1% | 1.3% | 2 of 10 |
|  | iHH12 | 236 | 0.8% | 0.4% | 0.8% | 2 of 10 |
|  | iHH12, density | 236 | 0.8% | 0.4% | 0.8% | 2 of 10 |
| YRI, map, floor 0.05 (10, thinned) | iHS | 240 | 0.8% | 15.0% | 2.1% | 2 of 10 |
|  | nSL | 240 | 1.7% | 2.1% | 1.7% | 3 of 10 |
|  | iHH12 | 240 | 1.2% | 0.0% | 1.2% | 1 of 10 |
|  | iHH12, density | 240 | 1.2% | 0.0% | 0.8% | 2 of 10 |
| YRI, uniform rate (10, thinned) | iHS | 240 | 3.8% | 4.6% | 5.8% | 6 of 10 |
|  | nSL | 240 | 3.3% | 7.9% | 5.4% | 5 of 10 |
|  | iHH12 | 240 | 9.2% | 0.0% | 5.8% | 4 of 10 |
|  | iHH12, density | 240 | 7.9% | 0.0% | 6.2% | 4 of 10 |
| CEU, base pairs (10, thinned) | iHS | 240 | 0.4% | 0.8% | 0.4% | 1 of 10 |
|  | nSL | 240 | 1.2% | 2.1% | 0.4% | 1 of 10 |
|  | iHH12 | 240 | 0.0% | 3.3% | 1.2% | 3 of 10 |
|  | iHH12, density | 240 | 0.0% | 0.0% | 0.0% | 0 of 10 |
| CEU, map (10, thinned) | iHS | 240 | 3.8% | 7.1% | 3.8% | 5 of 10 |
|  | nSL | 240 | 1.2% | 2.1% | 0.4% | 1 of 10 |
|  | iHH12 | 240 | 0.8% | 0.4% | 1.2% | 3 of 10 |
|  | iHH12, density | 240 | 1.7% | 0.0% | 1.2% | 2 of 10 |
| chicken, nested (50) | iHS | 1,965 | 11.2% | 4.4% | 17.9% | 20 of 20 |
|  | nSL | 1,967 | 10.3% | 2.3% | 15.9% | 20 of 20 |
|  | iHH12 | 1,964 | 9.5% | 0.0% | 23.6% | 20 of 20 |
|  | iHH12, density | 1,964 | 6.7% | 0.0% | 22.0% | 20 of 20 |

*Table 181. The unphased case end to end: the chicken panel scanned with
`--ihs --nsl --unphased --recommended` and the script run against that scan.
The two cutoffs with their jackknife errors, the share of the panel's ranked
windows beyond the 1% cutoff, and the rows of `windows.tsv` the run marks as
the measure that ranks those windows.*

| statistic | measure | 1% | 0.1% | panel beyond 1% | ranked by it |
|---|---|---|---|---|---|
| unphased iHS | share | 0.071 ± 0.002 | 0.088 ± 0.008 | 13.5% | 0 of 1,965 |
|  | largest | 9.58 ± 0.32 | 11.86 ± 0.75 | 0.0% | 0 of 1,965 |
|  | mean | 0.866 ± 0.005 | 0.997 ± 0.110 | 31.2% | 1,965 of 1,965 |
| unphased nSL | share | 0.072 ± 0.002 | 0.085 ± 0.006 | 11.9% | 0 of 1,968 |
|  | largest | 7.14 ± 0.22 | 7.77 ± 0.17 | 0.1% | 0 of 1,968 |
|  | mean | 0.888 ± 0.010 | 0.961 ± 0.029 | 31.9% | 1,968 of 1,968 |

*Table 182. The two-population case end to end: the YRI panel against CEU
scanned with `--xpehh --xpnsl --rsb` and the script run against that scan, ten
regions of 10 Mb. Per statistic and tail the 1% cutoff of each measure with
its jackknife error, the share of the panel's 240 ranked windows beyond it,
and the rows of `windows.tsv` the run marks as the measure that ranks those
windows. Each pool holds the 1,000 ranked windows of the ten regions.*

| statistic | measure | 1% | panel beyond 1% | ranked by it |
|---|---|---|---|---|
| XP-EHH | share | 0.172 ± 0.013 | 4.6% | 240 of 240 |
|  | largest | 3.51 ± 0.03 | 1.7% | 0 of 240 |
|  | mean | 1.390 ± 0.032 | 2.1% | 0 of 240 |
| XP-EHH, bottom | share | 0.393 ± 0.075 | 0.4% | 240 of 240 |
|  | largest | 3.94 ± 0.13 | 1.2% | 0 of 240 |
|  | mean | 1.798 ± 0.122 | 0.0% | 0 of 240 |
| XP-nSL | share | 0.193 ± 0.035 | 3.3% | 240 of 240 |
|  | largest | 3.48 ± 0.11 | 2.9% | 0 of 240 |
|  | mean | 1.428 ± 0.030 | 1.7% | 0 of 240 |
| XP-nSL, bottom | share | 0.369 ± 0.031 | 0.4% | 240 of 240 |
|  | largest | 3.95 ± 0.14 | 1.7% | 0 of 240 |
|  | mean | 1.574 ± 0.078 | 0.4% | 0 of 240 |
| Rsb | share | 0.169 ± 0.007 | 5.4% | 240 of 240 |
|  | largest | 3.56 ± 0.10 | 5.0% | 0 of 240 |
|  | mean | 1.330 ± 0.012 | 4.6% | 0 of 240 |
| Rsb, bottom | share | 0.316 ± 0.050 | 0.0% | 240 of 240 |
|  | largest | 4.33 ± 0.03 | 0.8% | 0 of 240 |
|  | mean | 1.603 ± 0.038 | 0.0% | 0 of 240 |

*Table 183. What the thinning does to the statistics that are not its reason:
the chicken panel at 2.1 × 10⁻⁸ per bp beside its own thinned null and the
unthinned nested null, both of ten regions of 10 Mb. Per set the number of
ranked windows, the 10th, 50th and 90th percentile of their locus count, and
the 99th percentile of the window mean overall, in the sparsest tenth of that
set's windows (houki's first group of locus count) and in its denser half
(the windows with at least the median locus count). The last two columns hold
the panel against each null: how many of the panel's windows are beyond that
null's 1% cutoff of the mean, and how many of those lie in the panel's own
sparsest tenth, which holds 197 of its 1,965 windows for iHS, 198 of 1,967
for nSL and 197 of 1,964 for iHH12.*

| statistic | set | windows | loci (10th, 50th, 90th) | mean 99th | sparsest tenth | denser half | panel beyond 1% | of those sparsest |
|---|---|---|---|---|---|---|---|---|
| iHS | chicken panel | 1,965 | 430, 1,022, 1,467 | 1.939 | 1.697 | 1.915 | – | – |
|  | thinned null | 1,000 | 472, 1,005, 1,362 | 1.437 | 2.527 | 0.962 | 97 of 1,965 | 7 |
|  | unthinned null | 1,000 | 926, 974, 1,025 | 0.947 | 0.952 | 0.938 | 366 of 1,965 | 34 |
| nSL | chicken panel | 1,967 | 428, 1,021, 1,467 | 1.741 | 1.774 | 1.570 | – | – |
|  | thinned null | 1,000 | 472, 1,006, 1,362 | 1.300 | 2.505 | 0.973 | 96 of 1,967 | 16 |
|  | unthinned null | 1,000 | 924, 974, 1,025 | 0.966 | 0.975 | 0.939 | 313 of 1,967 | 39 |
| iHH12 | chicken panel | 1,964 | 431, 1,022, 1,467 | 4.263 | 4.771 | 2.459 | – | – |
|  | thinned null | 1,000 | 472, 1,006, 1,362 | 6.907 | 79.567 | 0.104 | 0 of 1,964 | 0 |
|  | unthinned null | 1,000 | 929, 974, 1,025 | 0.659 | 0.745 | 0.429 | 465 of 1,964 | 107 |

**Findings**

- **The first part of the rule holds, and the second does not hold for
  iHH12.** Held out from ten of the 50 nested regions, the mean realises
  1.06% at a nominal 1% for iHS, 1.04% for nSL, 1.06% for iHH12 and 1.05%
  for iHH12 with `--density-norm`, all inside 0.5 to 2.0% (Table 178). Its
  relative jackknife error at ten regions is no larger than the share's in
  31 of the 39 unthinned null and statistic pairs. The median relative error
  over those pairs is 1.5% of the cutoff for the mean against the share's
  3.2% for iHS, 1.0% against 3.8% for nSL, 4.4% against 5.1% for iHH12 and
  7.5% against 3.9% for iHH12 with `--density-norm`. It is no larger in all
  12 pairs of iHS and all 9 of nSL, where the mean is 0.4 to 8.3% of its
  cutoff against the share's 0.9 to 24.4%, and in 6 of 9 for iHH12 and 4 of 9
  with `--density-norm`.
  The eight pairs where it is larger are all iHH12: the three nested runs
  with `--density-norm` (7.7 to 8.0% against the share's 3.8 to 4.2%), two
  chicken phase runs plain (4.4 and 5.1% against 1.0 and 1.2%) and three
  rows of the two human phase runs (5.0 to 7.6% against 4.6 to 5.9%). So the
  second part holds for iHS and nSL, the unphased forms of which the preset
  ranks by the mean, and not for iHH12, which it also ranks that way.
- **One cutoff is not a 1% cutoff for a window of a given locus count, for
  the mean as for the share.** Held out at a nominal 1%, the mean realises
  1.93% in the sparsest tenth and 0.01% in the densest for iHS, 2.41% and
  0.00% for nSL, 5.34% and 0.00% for iHH12, 5.18% and 0.00% with
  `--density-norm`. The share is the same measure of the same defect (1.79
  and 0.17%, 2.19 and 0.18%, 4.62 and 0.15%, 4.51 and 0.19%) and the largest
  score is the flattest of the three (1.72 and 0.52%, 1.20 and 0.87%, 2.75
  and 0.00%, 2.44 and 0.00%). At a nominal 0.1% the sparsest tenth is 0.70
  to 1.16% for the mean and the densest 0.00% for every statistic
  (Table 178). The simulated regions have an even marker density, so this is
  the spread of a mean over few loci and not a property of the data.
- **A cutoff inside each group of locus count costs more than it buys at ten
  regions.** It brings both ends together (1.63 to 2.15% in the sparsest
  tenth and 2.01 to 2.08% in the densest) and lifts the overall rate to 1.90
  to 2.11% at a nominal 1% and to 0.91 to 1.14% at a nominal 0.1%, ten times
  the level (Table 178). Ten regions give 848 to 1,000 ranked windows, so a
  group holds about a hundred and its 1% quantile is its largest value.
- **In a null's own windows the exceedances sit at the sparse end, and for
  iHH12 almost all of them.** On the three thinned chicken nulls every window
  the mean puts beyond its 1% cutoff lies in the sparsest tenth, 10 of 10 for
  iHS, nSL and iHH12 alike, and so does every one of the share's where the
  share has any: for iHH12 it saturates at 1.000 and no window is strictly
  beyond it (Table 179). On the unthinned nested run of 50 regions the mean
  puts 26 of 50 of iHH12's exceedances there against 8 of 50 for iHS, where a
  tenth is the expectation, and the share puts 22 and 9. The largest score is
  the least affected of the three on the unthinned runs (12 of 50 for iHH12
  and 8 of 50 for iHS) and, on the thinned ones, puts none of iHS's or nSL's
  exceedances in the sparsest tenth and all ten of iHH12's. Nine in ten
  separates the two kinds of null for the mean and the share: on the thinned
  chicken nulls all of the windows beyond the cutoff are in the sparsest
  tenth, in each of the 19 rows of null, statistic and measure that have any,
  and on the other stored nulls at most 8 of 9 are, over the 225 rows of the
  three measures that have any.
- **The correlation of locus count and measure separates iHH12 from the
  others.** Over a null's own windows ρ of the locus count with the mean lies
  between −0.16 and +0.16 for iHS and nSL on every null and both readings of
  the human panel, and between −0.99 and −0.01 for iHH12, with −0.52 to
  −0.58 on the unthinned chicken runs and −0.93 to −0.99 on the thinned ones.
  The two-population null gives +0.14 for XP-EHH's top tail and −0.14 for its
  bottom one, and +0.41 and −0.41 for Rsb's two tails, over 464 and 466
  windows of five regions. `--density-norm` reduces the dependence
  without removing it (−0.93 to −0.61 on the thinned chicken null, −0.58 to
  −0.55 on the unthinned one, −0.53 to −0.28 on the uniform-rate human null),
  as Section 3.43 found for the scores themselves.
- **The mean is not a relabelling of the share.** Over the 48 panel and
  statistic pairs the two differ by up to 15.3 points, and by up to 4.4
  points where the null is thinned to the panel's density (Table 180): the
  chicken panel at 1.0 × 10⁻⁷ per bp has 11.6% of its windows beyond the
  share's cutoff and 7.2% beyond the mean's for iHS, and against the
  unthinned nested null 9.5% against 23.6% for iHH12. Where the mean is what
  houki ranks by, the two orders still differ: of the 20 windows the chicken
  panel has at rank 1 by the mean, all 20 have `p` at most 0.01 against the
  thinned null for iHS and nSL and none does for iHH12, whose thinned null
  Table 93 found unusable; with `--density-norm` 7 of those 20 do.
- **Thinning passes into the mean as it passes into the other two
  measures.** The thinned chicken nulls give iHH12 a 1% mean cutoff of
  6.907 ± 4.786, 43.970 ± 1.972 and 15.248 ± 0.638, against 0.659 ± 0.012 on
  the unthinned run of ten regions, and lift iHS's from 0.947 ± 0.003 to
  between 1.291 ± 0.013 and 2.166 ± 0.042 (Tables 175 and 177). Every table
  of a window measure has to name the thinning condition.
- **A `--recommended` scan gets a mean cutoff and a `p` for every ranked
  window.** In the unphased run the measure that ranks the windows is the
  mean for both statistics, and all 1,965 ranked windows of unphased iHS and
  all 1,968 of unphased nSL carry a `mean_score` row marked as the ranked
  one (Table 181). Its cutoffs are 0.866 ± 0.005 and 0.888 ± 0.010 at 1%,
  with relative errors of 0.6 and 1.1%, and 31.2% and 31.9% of the panel's
  windows lie beyond them, against 13.5 and 11.9% by the share and 0.0 and
  0.1% by the largest score. That null does not fit the panel, and the run
  says so: the median haplotype length in sites is 12.5 times larger in the
  panel than in the null for unphased nSL, far outside the factor of about
  two that Section 3.40 found separates a fitting null from a misfitting one,
  so those shares measure the misfit and not the measure.
- **The two tails of a two-population statistic reach different values.** In
  the stored null of five regions the bottom tail's 1% cutoffs are above the
  top tail's in every measure: the share 0.449 ± 0.058 against 0.125 ± 0.014
  for XP-EHH and 0.518 ± 0.033 against 0.012 ± 0.009 for Rsb, the mean
  1.673 ± 0.103 against 1.074 ± 0.029 and 2.312 ± 0.104 against
  0.643 ± 0.036, the largest score 3.54 ± 0.08 against 3.09 ± 0.08 and
  12.50 ± 1.17 against 3.47 ± 0.47 (Table 175), and the same holds at 0.1%
  (Table 176). The case of ten regions scanned against its panel has the same
  order with a smaller gap, the share 0.393 ± 0.075 against 0.172 ± 0.013 for
  XP-EHH, 0.369 ± 0.031 against 0.193 ± 0.035 for XP-nSL and 0.316 ± 0.050
  against 0.169 ± 0.007 for Rsb, and the mean 1.798 ± 0.122 against
  1.390 ± 0.032, 1.574 ± 0.078 against 1.428 ± 0.030 and 1.603 ± 0.038
  against 1.330 ± 0.012 (Table 182). Both nulls are of YRI against CEU, whose
  two sides the demography does not treat alike, so one tail's cutoff is not
  the other's and a window extreme at the bottom is held against a pool of
  its own. Where a null's own exceedances lie also differs by tail: Rsb's
  bottom tail puts 5 of 5 of the share's and 4 of 5 of the mean's in the
  sparsest tenth against 2 of 5 and 3 of 5 for its top tail (Table 179).
- **Every ranked window of a two-population scan gets a `p` in both tails.**
  The panel is ranked by the share, houki's default, and all 240 of its
  ranked windows carry a share row marked as the ranked one in each tail, 480
  rows for each of the three statistics (Table 182). Beyond the top tail's 1%
  cutoffs lie 1.7 to 5.4% of them and beyond the bottom tail's 0.0 to 1.7%,
  0.0 to 0.4% by the share and the mean. The null fits it
  by the measure Section 3.40 used: the panel's median raw measure over the
  null's is 0.9 for XP-EHH's iHH of both panels and 0.9 for Rsb's iES, so the
  null's haplotypes are if anything the longer ones, well inside the factor of
  about two that separates a fitting null from a misfitting one. XP-nSL's
  haplotype length in sites could not be compared, which the run says.
- **Thinning reproduces the panel's locus counts and makes the sparse windows
  extreme.** The thinned null's ranked windows hold 472, 1,005 and 1,362 loci
  at the 10th, 50th and 90th percentile against the chicken panel's 430,
  1,022 and 1,467, and the unthinned nested null's 926, 974 and 1,025, which
  is a tenth of that spread (Table 183). In the thinned null the 99th
  percentile of iHS's mean is 2.527 in the sparsest tenth of its windows
  against 0.962 in its denser half, 2.505 against 0.973 for nSL and 79.567
  against 0.104 for iHH12. In the panel the two ends are close, 1.697 against
  1.915 for iHS, 1.774 against 1.570 for nSL and 4.771 against 2.459 for
  iHH12. The two nulls mark different numbers of the panel's windows by the
  mean: 97 of 1,965 against the thinned null and 366 against the unthinned
  one for iHS, 96 of 1,967 and 313 for nSL, and 0 of 1,964 and 465 for
  iHH12, whose thinned cutoff of 6.907 lies above the panel's 99th percentile
  of 4.263. Of the marked windows 7 of 97 and 34 of 366 lie in the panel's
  own sparsest tenth, which holds 197 of its 1,965 windows, 16 of 96 and 39
  of 313 for nSL and 107 of 465 for iHH12, so the panel's exceedances are not
  concentrated at its sparse end where a null's own are (Table 179).
- **What the tables rest on.** Read again from the stored window files with
  the script's own functions, all 272 stored `extreme_share` and `max_score`
  window cutoffs of these nulls come back to six decimals, cutoff, error and
  pool size. The iHH12 regions of two nulls and every panel scan normalised
  again with this houki agree with the stored window files to 5.2 × 10⁻⁵ in
  every column but the ranks and the position of the largest score, and no
  panel window moves across a 1% cutoff. Ten regions normalised on their own
  and the same ten inside the run of 50 give 1% cutoffs that differ by at
  most 1.1% of the cutoff, nSL's share of extreme loci, and by at most 0.4%
  for every mean, so the nested runs measure the number of regions and not
  the normalisation.
- **What was not run.** No region was simulated again except the unphased
  case's ten and the two-population case's ten, so the cases Section 3.40
  pruned of their `sim/` trees are absent, among them the steps of Table 93
  and the uniform-rate chicken readings. The two-population statistics have
  the stored null of five regions and that one case of ten, so they appear in
  the cutoff and exceedance tables and in no held-out row, and no stored
  two-population null is read against a panel, which keeps them out of
  Table 180. XP-nSL has no stored null at all. The two tails were compared on
  one pair of populations, and nothing held a tail's cutoff against a set of
  neutral windows kept out of it. The thinning table is one panel at one
  recombination rate and the mean alone, each null of ten regions. The
  held-out table rests on one unthinned chicken null; no thinned null has 50
  regions. H12 has no normalised score and no mean, and is not in this
  experiment.

### 3.51 The two old-sweep scores on a real genome

Section 3.49 compared the share of long-sharing pairs with windowed diversity
on simulated sweeps only. This experiment asked whether either holds up on a
real genome, with its marker spacing and its missing stretches: where the
window at a known locus ranks, what each score's top windows are made of,
whether the two agree, how large the pair sharing is among related birds, and
what each score costs. It used houki 1.3.0.

**Data.** The unfiltered genotypes of the chickens (Section 2.4), phased
and imputed: 98 haplotypes, chromosomes 1–28 and 30–33, 11,943,353 rows and
9,617,271 loci at MAF ≥ 0.05, with no position on two rows. The same
genotypes before phasing, at the same positions, give the call rates and the
stretches without a row. Unlike the file of Table 5, this one holds the
variants with few copies of the minor allele, which diversity and Tajima's D
depend on: 451,297 rows with one copy, 415,825 with two and 402,644 with
three. The spectrum is nearly flat, where a constant-size population gives
1 : 1/2 : 1/3, and the median Tajima's D of a 100 kb window is 1.95, not near
zero. 671,485 rows are fixed for one allele. They add nothing to pi and are
left out of Tajima's D. The median step between rows is 39 bp. 352
stretches of 10 kb or more, chromosome ends included, hold no row, 14.6 Mb
together.

**Scores.** `ibd25`, pi and Tajima's D are those of Section 3.49. Here
`ibd25` is computed by hashing the loci within 25 kb of each core, and a
locus within 25 kb of the first or last locus of its chromosome is not
scored (7,718 loci). pi and D use every segregating row. Beside them stand
houki's iHS, nSL and iHH12 from two scans of the panel, with the defaults and
with `--recommended`, as the share of extreme loci, the mean score (of the
absolute score for iHS and nSL) and the largest score of a window.

**Windows.** 100 kb windows every 10 kb, inside the chromosome, for every
score, and 50 kb windows every 10 kb for pi and D. A second grid of 100 kb
tiles, as in houki's window files, takes for pi 50 the more extreme half. A
100 kb window is scored if it holds at least 10 loci with an `ibd25`, a 50 kb
window if it holds at least 10 loci. A rank is the number of windows strictly
more extreme, plus one, over the number scored, so 0.01 is the top 1%. A
window at a gene is the one whose centre is nearest the gene's middle.
"Fewest loci" is the tenth of the scored windows with the smallest count of
loci.

**Callable length.** Both files hold variant rows only, so a monomorphic base
that was read and a base that could not be read look the same. pi is divided
by the window's length and by two stand-ins for its callable length, neither
of them a callability mask:

- A: the window less every stretch of 10 kb or more without a row. It catches
  holes and nothing smaller.
- B: 1 kb for each 1 kb cell holding a row that is called in at least 90% of
  the birds. It takes a lack of variants for a lack of calls, so it can
  divide a real loss of diversity away.

**Known loci.** Gene coordinates are from the Ensembl annotation of GRCg6a.
Rubin et al. (2010) report a sweep at TSHR (5:40,973,083–41,021,853) in
domestic chickens, and only TSHR enters the rule. Two further genes were
named before any score was computed and are listed beside it, TBC1D1
(4:69,696,354–69,785,880) and BCO2 (24:6,140,063–6,160,981). No claim is
made here that either is swept in this breed, and no finding rests on them.

**Rule,** fixed before any score was computed. A candidate (`ibd25` or pi)
holds up on this genome if (a) the window at TSHR is in its top 1% of
windows and (b) no more than 30% of its top 1% of windows lie in the tenth
with the fewest loci. For `ibd25` the rule reads the window mean, and the
mean of the ten largest values is reported beside it. pi is judged per base
pair and per callable base pair.

**What was run.** The plan above, on the whole genome, with these additions.
The share of extreme loci of iHH12 under the defaults is 1 in 4,174 windows,
more than the 950 of a top 1%, so the comparisons with iHH12 also use its
largest score, which the plan did not name for them. What was looked at after
the tables were seen is marked *post hoc*. `ibd25` equals the values of
`oldsweeps.py` and a comparison of all pairs on four stretches of the panel,
and the tiles reproduce the counts, shares and means of houki's window files.

*Table 184. Windows of each grid.*

| grid | windows | scored | top 1% |
|---|---|---|---|
| 100 kb every 10 kb | 95,775 | 94,952 | 950 |
| 50 kb every 10 kb | 95,935 | 94,876 | 949 |
| 100 kb tiles | 9,593 | 9,507 | 96 |

*Table 185. Rank of the window at each gene, as a top share of the scored
windows (100 kb, and 50 kb where named). "TSHR best" is the best rank of any
window that touches TSHR, a choice that favours the score. "Among similar"
ranks TSHR's window within its tenth of windows by locus count. "–": a share
of 0, tied with most windows.*

| score | TSHR | TSHR best | TSHR among similar | TBC1D1 | BCO2 |
|---|---|---|---|---|---|
| `ibd25`, mean | 0.046 | 0.029 | 0.097 | 0.574 | 0.264 |
| `ibd25`, top ten | 0.050 | 0.038 | 0.113 | 0.619 | 0.262 |
| pi 100 per bp | 0.099 | 0.099 | 0.114 | 0.992 | 0.269 |
| pi 100, callable A | 0.096 | 0.096 | 0.110 | 0.992 | 0.266 |
| pi 100, callable B | 0.081 | 0.081 | 0.093 | 0.984 | 0.246 |
| pi 50 per bp | 0.140 | 0.048 | 0.374 | 0.994 | 0.251 |
| pi 50, callable A | 0.138 | 0.046 | 0.366 | 0.994 | 0.249 |
| pi 50, callable B | 0.121 | 0.033 | 0.316 | 0.987 | 0.230 |
| D 100 | 0.170 | 0.153 | 0.268 | 0.604 | 0.189 |
| D 50 | 0.749 | 0.049 | 0.741 | 0.624 | 0.170 |
| iHS share, default | 0.512 | 0.415 | 0.396 | 0.374 | 0.381 |
| iHS mean, default | 0.175 | 0.128 | 0.202 | 0.757 | 0.295 |
| iHS share, recommended | 0.668 | 0.493 | 0.508 | 0.569 | 0.302 |
| nSL share, default | 0.151 | 0.124 | 0.191 | 0.771 | 0.445 |
| nSL mean, default | 0.060 | 0.053 | 0.103 | 0.741 | 0.552 |
| nSL share, recommended | 0.119 | 0.095 | 0.160 | 0.731 | 0.290 |
| iHH12 share, default | – | 0.067 | – | – | – |
| iHH12 largest, default | 0.096 | 0.080 | 0.200 | 0.409 | 0.512 |
| iHH12 mean, recommended | 0.078 | 0.068 | 0.152 | 0.364 | 0.583 |

*Table 186. The two tiles over TSHR, rank as a top share of the 9,507 scored
tiles.*

| score | 40.9–41.0 Mb | 41.0–41.1 Mb |
|---|---|---|
| `ibd25`, mean | 0.029 | 0.196 |
| pi 100 per bp | 0.157 | 0.175 |
| pi 100, callable A | 0.154 | 0.172 |
| pi 100, callable B | 0.135 | 0.153 |
| pi 50, more extreme half | 0.182 | 0.066 |

*Table 187. What each score's top 1% of windows is made of: the share in the
tenth of windows with the fewest loci, with the fewest rows and with the
lowest call rate, and the share that holds 10 kb or more without a row.
"Regions" counts the top windows after joining those that overlap or touch.*

| score | regions | fewest loci | fewest rows | lowest call rate | 10 kb without rows | median loci |
|---|---|---|---|---|---|---|
| all 100 kb windows | – | 0.10 | 0.10 | 0.10 | 0.02 | 1,041 |
| `ibd25`, mean | 71 | 0.50 | 0.29 | 0.06 | 0.03 | 458 |
| `ibd25`, top ten | 58 | 0.55 | 0.35 | 0.10 | 0.05 | 431 |
| pi 100 per bp | 115 | 1.00 | 0.99 | 0.62 | 0.46 | 77 |
| pi 100, callable A | 108 | 1.00 | 0.99 | 0.52 | 0.26 | 82 |
| pi 100, callable B | 94 | 1.00 | 0.98 | 0.25 | 0.06 | 113 |
| D 100 | 105 | 0.73 | 0.52 | 0.32 | 0.20 | 280 |
| iHH12 largest, default | 12 | 0.50 | 0.35 | 0.04 | 0.02 | 461 |
| iHS share, recommended | 63 | 0.09 | 0.04 | 0.04 | 0.01 | 850 |
| nSL share, recommended | 90 | 0.23 | 0.14 | 0.08 | 0.03 | 722 |
| iHH12 mean, recommended | 18 | 0.26 | 0.12 | 0.01 | 0.00 | 623 |
| all 50 kb windows | – | 0.10 | 0.10 | 0.10 | 0.01 | 516 |
| pi 50 per bp | 227 | 1.00 | 0.98 | 0.66 | 0.41 | 34 |
| pi 50, callable A | 217 | 1.00 | 0.98 | 0.57 | 0.25 | 36 |
| pi 50, callable B | 168 | 1.00 | 0.95 | 0.23 | 0.03 | 54 |
| D 50 | 220 | 0.77 | 0.50 | 0.32 | 0.13 | 116 |

*Table 188. Agreement over the 100 kb windows: the share of one score's top
1% that is in the other's (0.01 by chance) and the Spearman correlation over
all scored windows.*

| pair | overlap | rho |
|---|---|---|
| `ibd25` mean and pi 100 per bp | 0.06 | 0.50 |
| `ibd25` mean and pi 100, callable A | 0.07 | 0.50 |
| `ibd25` mean and pi 100, callable B | 0.11 | 0.58 |
| `ibd25` mean and iHH12 largest, default | 0.43 | 0.91 |
| `ibd25` mean and iHH12 mean, recommended | 0.48 | 0.89 |
| pi 100 per bp and iHH12 largest, default | 0.05 | 0.50 |
| pi 100 per bp and iHH12 mean, recommended | 0.00 | 0.32 |
| `ibd25` mean and locus count | – | −0.45 |
| pi 100 per bp and locus count | – | −0.95 |

*Table 189. `ibd25` per locus on the panel and on neutral regions of Section
3.49, simulated again from its seeds (98 haplotypes of the panel; 100, over
100 replicates, in each simulated set). The last set is not one of Section
3.49: its mutation rate is four times higher.*

| | loci per Mb | median | SD | 99% | 99.9% | largest |
|---|---|---|---|---|---|---|
| panel | 10,010 | 0.155 | 0.091 | 0.470 | 0.649 | 1.000 |
| neutral, deCODE map | 1,521 | 0.094 | 0.039 | 0.213 | 0.296 | 0.428 |
| neutral, uniform | 1,525 | 0.075 | 0.022 | 0.154 | 0.205 | 0.339 |
| neutral, uniform, denser | 6,096 | 0.045 | 0.009 | 0.074 | 0.101 | 0.133 |

*Table 190. The work of each score on this genome, as counts. Nothing was
timed.*

| | `ibd25` | pi and Tajima's D |
|---|---|---|
| rows read | 11,943,353 | 11,943,353 |
| rows used | 9,617,271 loci | 11,271,868 segregating rows |
| per row | 98 haplotypes, two sides | one addition (D: one more count) |
| sites within 25 kb, per core and side | mean 298, at most 1,422 | – |
| the same, summed over cores and sides | 5.74 × 10⁹ | – |
| splits per core and side | mean 23.4 | – |
| pairs behind a value | 4,753, from group sizes | none |
| needs site order and phase | yes | no |

*Table 191. The rule.*

| candidate | (a) TSHR in the top 1% | (b) at most 30% in the fewest loci | holds up |
|---|---|---|---|
| `ibd25`, mean | no: 4,377 of 94,952 (4.6%) | no: 50% | no |
| `ibd25`, top ten | no: 4,726 (5.0%) | no: 55% | no |
| pi 100 per bp | no: 9,438 (9.9%) | no: 100% | no |
| pi 100, callable A | no: 9,151 (9.6%) | no: 100% | no |
| pi 100, callable B | no: 7,665 (8.1%) | no: 100% | no |
| pi 50 per bp / A / B | no: 14.0 / 13.8 / 12.1% | no: 100% each | no |

**Findings.**

- **Neither candidate holds up by the rule** (Table 191). No score puts any
  window touching TSHR in its top 1%, houki's own included (Table 185), so
  the outcome of part (a) does not depend on how the window is placed.
  `ibd25` comes nearest, at 0.029 for its best window. houki's own window
  files put neither tile over TSHR in their top 5% for any statistic.
- TSHR's window is well read: 1,093 rows, 519 loci, 99.7% of genotypes called
  and no stretch of 10 kb without a row. Its `ibd25` is 0.372 (median of
  windows 0.170, edge of the top 1% 0.490) and its pi 0.00157 per bp (median
  0.00365, edge 0.00038). Both lean the way a sweep would, and neither is
  extreme. This agrees with Section 3.10.
- *Post hoc:* `ibd25` has no peak at TSHR. It is 0.32 to 0.48 in every tile
  from 39.5 to 41.0 Mb, at the edge of the block of Section 3.10, and higher
  in the tile at 40.5 Mb (0.48) than in the two over the gene (0.41 and 0.25).
- **The top windows of pi are the windows with few markers** (Table 187). All
  of them lie in the tenth with the fewest loci, and the rank correlation of
  pi 100 with the locus count is −0.95 (Table 188). 62% are also in the lowest
  tenth by call rate and 46% hold 10 kb without a row: much of this is data
  that is missing, not diversity that is lost. Dividing by the callable
  length lowers both (B: 25% and 6%) and leaves the share with few loci as it
  is.
- Without the minimum of loci, 85% of the top 1% of pi 100 would be windows
  left unscored here, among them 728 that hold no row at all.
- **The top of `ibd25` is sparse but well called**: half of it in the tenth
  with the fewest loci, 6% in the lowest tenth by call rate, 3% with 10 kb
  without a row. iHH12's largest score under the defaults, without density
  normalisation, has the same share with few loci (0.50). Its mean score
  under `--recommended`, density-normalised, has 0.26. The two differ in the
  window summary as well as in the normalisation. `ibd25` was not normalised
  by density.
- **What a marker is decides part (b) for one score.** Counted as rows and
  not as loci, `ibd25`'s window mean would pass part (b) narrowly (29.5%), its
  top ten mean would not (35%), and pi would not (95% or more). The rule
  counts loci, and part (a) fails either way.
- *Post hoc:* 335 of the 950 top windows by `ibd25`'s mean lie in
  chromosome 5 from 34 to 41.1 Mb, which holds 0.7% of all windows.
- **The two candidates share few top windows** (6%, Table 188). Over the
  genome they correlate at 0.50, more than the region scores of neutral
  simulations did (rank correlation 0.30 to 0.39, Table 170). Both correlate
  with the locus count, which may explain part of it.
- **`ibd25` is close to iHH12 on this panel** (rho 0.89 and 0.91). In
  Section 3.49 the two differed most on old sweeps. 81% of `ibd25`'s top
  windows are among the 4,174 where iHH12's share of extreme loci is 1.
- Taking pi from the calls before phasing, without imputation, changes
  little: rho 0.9998 with pi from the imputed genotypes, and 91% of the top
  1% shared.
- **The pair sharing is high but has a tail** (Table 189). The median is 1.7
  to 2.1 times that of Section 3.49's neutral sets and the SD 2.3 to 4.2
  times. 0.64% of loci exceed 0.5 and 8 loci exceed 0.9. The two haplotypes of
  one bird share about as much as any two (median 0.163 against 0.155).
- The score has no one level across chromosomes: more than half of the loci
  of chromosomes 16 and 30–33 are below 0.01, and the median of chromosome 24
  is 0.30. 3.2% of all loci are below 0.01.

**What the rule cannot show.**

- It rests on one locus. That locus cannot tell a weak score from a sweep
  that left little trace in this breed: every score misses TSHR, which fits
  both. Whether the panel carries the swept haplotype was not looked up.
- No window at TSHR is in the top 1% of any score, houki's own included, so
  there is no score here that is known to find it.
- Part (b) counts against pi almost by construction. pi is a sum over
  markers, so a true sweep also lands among the sparse windows. The part
  cannot separate variants that were lost from variants that were not read.
  The call rates and the stretches without rows can in part, and they say
  many were not read.
- *Post hoc:* among the 85,456 windows outside the sparsest tenth by loci,
  TSHR's window would rank 0.013 by pi 100 (0.011 with callable B) and 0.033
  by `ibd25`. That is near the line for pi, but the filter was picked after
  the result was seen, and it would also drop strong sweeps.

**What the simulations of Section 3.49 did not show.** Both scores need a
floor on the rows or loci of a window, or holes fill the top, and a
genome-wide ranking favours sparse windows. pi needs a callable length from
outside a variant-only file (a mask or a file of all sites), rows below the
MAF, and a file that keeps the variants with few copies. `ibd25` has no full
side within 25 kb of a chromosome's end, counts a side that holds no other
locus as fully shared (286 cases, chromosome ends included), and has no rule
for gaps. 25 kb spans 298 loci a side on this panel, so genotype and phase
errors have more chances to break a shared stretch than in Section 3.49's
panels.

**Not run.** No check of the TSHR haplotype and no recombination map.
Reference gaps, depth, mappability, genotype qualities and chromosome Z were
not looked at. `ibd25` was not run with density normalisation, with a rule for
gaps, at another length than 25 kb or on a subset of less related birds, and
the effect of phasing and imputation errors on it was not measured. No second
genome was used.

### 3.52 A window cutoff by a window's locus count

Section 3.50 found that one pooled cutoff is not a 1% cutoff for a window of
a given locus count, for the mean normalised score as for the share of
extreme loci: held out, the sparsest tenth of neutral windows exceeds it
1.9 to 5.3 times as often as the nominal rate and the densest almost never,
and a cutoff inside each of houki's ten groups of locus count evens the two
ends out but leaves the overall rate at about twice the nominal one at ten
regions. This experiment asked how many simulated regions a rule that
follows the locus count needs to hold the nominal rate overall and in both
the sparsest and the densest tenth of the windows, whether standardising a
window's measure by its locus count does as well as a cutoff by group, what
each rule marks in the panel's own windows, what the two tails of a
two-population statistic realise held out, whether the null of an unphased
scan fits its panel, what the rules mark on a whole genome whose null fits,
and what a threshold that follows the locus count costs or gains in
detection. Six rules were compared (Section "The rules" below)
on six nulls of 100 to 500 regions of 10 Mb. It used houki 1.3.0, and the
regions were simulated with msprime 1.4.4 and demes 0.2.3 by
`scripts/simnull.py`, which scans every region with that houki and
normalises them together.

**Data.** Six nulls, each made against the settings record of its own panel
scan, in `bench/results/count_cutoff/`:

- **Chicken, 2.1 × 10⁻⁸ per bp, 500 regions, not thinned and thinned.** The
  chicken panel of Section 2.4 (chromosome 1), scanned with `--ihs --nsl
  --ihh12`, and the script's chicken profile at the rate of the first
  recombination class of Elferink et al. (2010), regions of 10 Mb, seed 5000.
  The two nulls are simulated from the same seeds, once with `--no-thin` and
  once thinned to the panel's marker spacing, which is the script's default
  for a run that holds iHH12. They are two nulls of one model and not the
  same regions: before it thins a region the script draws its mutations at
  twice the rate, and under the chicken profile one seed did not give one
  ancestry in every run of the script as it was (below, under "What was not
  run").
- **YRI, base pairs and map, 500 regions each.** The 1000 Genomes YRI panel
  of chromosome 22 over the span of the deCODE map, scanned with `--ihs --nsl
  --ihh12`, and the script's human profile with `--deme YRI` on that map,
  regions of 10 Mb, seed 6000. In `yri_bp` the regions are scored in base
  pairs and in `yri_map` on the map (`--scans-use-map`), the same 500
  simulated regions. Both hold iHH12, so both are thinned.
- **YRI against CEU, 300 regions.** The YRI panel against CEU scanned with
  `--xpehh --xpnsl --rsb` in base pairs, and the script's human profile with
  `--deme YRI,CEU` on the same map, seed 7000. Each statistic is read in its
  top and in its bottom tail, the bottom tail as a condition of its own.
- **YRI unphased, 100 regions.** The YRI panel scanned with `--ihs --nsl
  --unphased --recommended`, and the human profile with `--deme YRI`, seed
  8000. Neither of these two nulls is thinned.

The YRI panel was also scanned on all 22 autosomes with `--ihs --nsl
--ihh12`, one run a chromosome, and normalised as one genome with the options
of the chromosome 22 scan (27,112 to 27,167 ranked windows a statistic). It
has no null of its own: it is held against the 500 regions of the YRI null
in base pairs, which were drawn from the map of chromosome 22 and thinned to
that chromosome's marker spacing.

The four single-population nulls give iHS, nSL and iHH12, and iHH12 a second
time normalised again with `--density-norm --win-rank mean`, as
`--recommended` normalises it ("iHH12, density"). That makes sixteen
single-population null conditions. The window measures are those of Section
3.50: for each window the share of its loci that are extreme, its largest
score and its mean normalised score (`extreme_share`, `max_score`,
`mean_score`), read from the 100 kb window files of `houki norm`, and only
windows with enough loci to be ranked.

**The rules.** A set of K of a null's R regions is the training set and the
other R − K regions are the test set. A test window has locus count n and
measure value v, the training windows have locus counts `tn` and values `tv`,
N of them, and a is the nominal rate, 1% or 0.1%. Each rule says whether a
test window is marked. A window is marked beyond a cutoff only when strictly
above it.

1. **Pooled cut:** v is above the 1 − a quantile of `tv` (`np.quantile`).
   This is the cutoff `scripts/simnull.py` writes.
2. **Pooled p:** (1 + the number of `tv` at or above v) / (1 + N) is at most
   a. This is the `p` the script writes for a window.
3. **Tenth cut:** houki's ten groups of locus count are taken from `tn`
   (the upper bounds are houki's own quantiles of the sorted counts, a
   window's group the first whose bound it does not exceed), and v is above
   the 1 − a quantile of the training values in the window's group. A group
   without training windows marks nothing.
4. **Tenth p:** rule 2's formula over the training values of the window's
   group, the groups of rule 3.
5. **Neighbours:** the training windows are sorted by locus count (stable),
   m = max(1, round(0.1 N)) of them are taken, centred on the test window's
   count. With lo and hi the first and one past the last training window of
   that count, mid = (lo + hi) // 2 and start = min(max(mid − m // 2, 0),
   N − m), the formula of rule 2 is applied to the values of the windows
   start to start + m − 1 (so N is m there). Training windows of one locus
   count keep the order of their regions and, within a region, of the file.
6. **Standardised:** the training windows are sorted by locus count (stable)
   and split into 20 consecutive parts of nearly equal size. Each part has x,
   the median locus count, loc, the median value, and spread, its 0.9
   quantile less loc. If any spread is not positive the rule is rule 2 on
   the raw values and the row counts it as a fallback. Otherwise a value is
   standardised as z = (value − loc(count)) / spread(count), the two
   interpolated linearly over x and flat beyond its ends, for training and
   test windows alike, and rule 2's formula is applied to z. Windows of one
   locus count are ordered as in rule 5.

**The splits.** `numpy.random.default_rng(352)` draws, for K = 10, 20, 50,
100 and 200 in this order, 40 permutations of the R regions each. All 200
are drawn whatever R is, and a K of at least R is skipped, so the 300 regions
of the two-population null and the 100 of the unphased null read the same
stream as the 500. The first K regions of a permutation are the training
set. The same permutations serve every null with the same R, condition and
measure. For each rule, K, split and rate the share of the test windows
marked is taken overall and in each of ten groups of locus count, which are
houki's groups of the whole null's windows (`t0`, the sparsest tenth, to
`t9`, the densest), so that a group is the same set of windows for every
rule and split. The mean over the splits is reported, and for the overall
share its standard deviation over the splits (n − 1).

**The panels.** The panel's ranked windows are held against the whole null as
the training set: for each rule at 1%, the share marked overall and in the
first and the last group of locus count of the panel's own windows, and the
share of the panel's windows whose locus count is below the 1st or above the
99th percentile of the null's, where a rule that follows the locus count has
no null windows to follow. Of the panel's windows that lie strictly above the
0.99 quantile of the measure inside their own group of locus count (`rank 1`,
the quantile houki's, over the panel's own ten groups) it also counts how
many each rule marks.

**The genome.** The same against the whole null of chromosome 22 for the
ranked windows of the 22 autosomes, with the share marked in each of the ten
groups of the genome's own locus counts, and the shares of the genome's
windows below the 1st and above the 99th percentile of the null's locus
counts apart.

**Detection.** The replicates of Section 3.46 (the sets `unif`, `maps`,
`big`, `xp`, `chick` and `chickxp`, with the statistics each has) were scored
again over the 100 kb window grid exactly as Section 3.46 does. The
threshold of the top 1% and of the top 5% of a family's neutral windows is
taken twice, inside ten groups of locus count ("grouped", as houki ranks)
and over all ranked windows at once ("pooled", one group). A family whose
neutral replicates hold no ranked window is left out. A replicate is
detected when the window that holds the selected site is above its
threshold. The table gives, per set, the mean over its scenarios, each
weighted equally, of the detection under each threshold, the
share of those scenarios' replicates in which the window at the site is in
the sparsest tenth of the neutral windows' locus counts, and the false
positive rate of each threshold in the neutral windows.

**The rule, fixed before any table was made.** At a nominal 1%, a rule
**holds the level** at K regions if its mean overall rate over the splits
is within 0.8 to 1.25%, and **holds both ends** if its mean rate in the
sparsest tenth and in the densest tenth are each within 0.5 to 2.0%. A rule
that follows the locus count **works from K regions** if it holds the level
and both ends at K and at every larger K that was run, for the mean and for
the share, on all four single-population nulls and each of their conditions.
The sequence the question asks for is the smallest such K times 10 Mb. If no
rule works at 200 regions, that is the result. 0.1% is reported without a
rule. Whether a rule that works on the null also transfers to a panel cannot
be shown, since a panel's neutral windows are not known, so what can be
measured is whether the null holds windows of the panel's locus counts at all
and how the marks move.

Rates and shares are percentages to two decimals (three at 0.1%) and shares
of a panel's windows to one. Cutoffs of the share and the mean are given to
three decimals, each with the jackknife error over the regions.


*Table 192. The six nulls: per condition the number of regions and of ranked windows,
the 10th, 50th and 90th percentile of the windows' locus count, Spearman's ρ
of the locus count with the mean and with the share, and the 1% cutoff of the
share and of the mean with the jackknife error over the regions. "iHH12,
density" is iHH12 normalised again with `--density-norm`, and ", bottom" a
statistic's bottom tail.*

| null | statistic | regions | windows | loci (10th, 50th, 90th) | ρ mean | ρ share | share 1% | mean 1% |
|---|---|---|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (500) | iHS | 500 | 50,000 | 926, 975, 1,024 | −0.11 | −0.10 | 0.102 ± 0.000 | 0.963 ± 0.000 |
|  | nSL | 500 | 50,000 | 925, 975, 1,024 | −0.14 | −0.13 | 0.104 ± 0.001 | 0.970 ± 0.002 |
|  | iHH12 | 500 | 50,000 | 928, 976, 1,024 | −0.57 | −0.41 | 0.162 ± 0.001 | 0.693 ± 0.004 |
|  | iHH12, density | 500 | 50,000 | 928, 976, 1,024 | −0.54 | −0.39 | 0.160 ± 0.001 | 0.683 ± 0.014 |
| chicken, 2.1 × 10⁻⁸, thinned (500) | iHS | 500 | 49,996 | 481, 981, 1,342 | 0.07 | 0.08 | 0.139 ± 0.013 | 1.093 ± 0.026 |
|  | nSL | 500 | 49,988 | 480, 981, 1,342 | 0.21 | 0.11 | 0.123 ± 0.005 | 1.032 ± 0.021 |
|  | iHH12 | 500 | 49,996 | 482, 982, 1,343 | −0.94 | −0.75 | 0.704 ± 0.069 | 3.966 ± 0.724 |
|  | iHH12, density | 500 | 49,996 | 482, 982, 1,343 | −0.62 | −0.59 | 0.411 ± 0.034 | 2.420 ± 0.228 |
| YRI, base pairs, thinned (500) | iHS | 500 | 42,846 | 198, 305, 380 | −0.00 | 0.04 | 0.335 ± 0.009 | 1.618 ± 0.012 |
|  | nSL | 500 | 44,260 | 240, 314, 386 | −0.03 | 0.00 | 0.278 ± 0.004 | 1.453 ± 0.015 |
|  | iHH12 | 500 | 43,881 | 241, 314, 386 | −0.19 | −0.17 | 1.000 ± 0.000 | 3.389 ± 0.122 |
|  | iHH12, density | 500 | 43,881 | 241, 314, 386 | −0.10 | −0.06 | 1.000 ± 0.000 | 3.280 ± 0.077 |
| YRI, map, thinned (500) | iHS | 500 | 42,846 | 188, 303, 378 | −0.09 | −0.03 | 0.589 ± 0.013 | 2.237 ± 0.032 |
|  | nSL | 500 | 44,260 | 240, 314, 386 | −0.03 | 0.00 | 0.278 ± 0.004 | 1.453 ± 0.015 |
|  | iHH12 | 500 | 43,881 | 241, 314, 386 | −0.11 | −0.08 | 0.464 ± 0.008 | 2.443 ± 0.076 |
|  | iHH12, density | 500 | 43,881 | 241, 314, 386 | −0.05 | −0.03 | 0.412 ± 0.011 | 2.186 ± 0.028 |
| YRI against CEU (300) | XP-EHH | 300 | 30,000 | 744, 825, 914 | −0.07 | −0.06 | 0.209 ± 0.008 | 1.446 ± 0.008 |
|  | XP-EHH, bottom | 300 | 30,000 | 744, 825, 914 | 0.07 | 0.05 | 0.483 ± 0.013 | 1.880 ± 0.026 |
|  | XP-nSL | 300 | 30,000 | 745, 825, 914 | −0.04 | −0.04 | 0.221 ± 0.009 | 1.439 ± 0.017 |
|  | XP-nSL, bottom | 300 | 30,000 | 745, 825, 914 | 0.04 | 0.03 | 0.400 ± 0.013 | 1.744 ± 0.044 |
|  | Rsb | 300 | 30,000 | 741, 825, 914 | −0.10 | −0.03 | 0.204 ± 0.008 | 1.398 ± 0.045 |
|  | Rsb, bottom | 300 | 30,000 | 741, 825, 914 | 0.10 | 0.13 | 0.383 ± 0.017 | 1.695 ± 0.039 |
| YRI, unphased (100) | iHS | 100 | 10,000 | 180, 246, 320 | 0.07 | 0.03 | 0.232 ± 0.015 | 1.342 ± 0.046 |
|  | nSL | 100 | 10,000 | 179, 246, 321 | 0.00 | −0.02 | 0.215 ± 0.008 | 1.226 ± 0.023 |

*Table 193. Held out, the mean: for each rule the share of the test windows marked at a
nominal 1% by the window's mean normalised score, as overall / sparsest tenth /
densest tenth, in percent, the mean over 40 splits. K regions train and the
others test. The tenths are houki's groups of locus count of the whole null.*

| null (regions) | statistic | rule | K = 10 | K = 50 | K = 200 |
|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (500) | iHS | pooled cut | 1.10 / 2.06 / 0.39 | 1.04 / 2.00 / 0.39 | 1.02 / 1.97 / 0.38 |
|  |  | pooled p | 1.00 / 1.91 / 0.36 | 1.01 / 1.96 / 0.38 | 1.01 / 1.96 / 0.38 |
|  |  | tenth cut | 1.93 / 1.81 / 1.86 | 1.20 / 1.23 / 1.33 | 1.07 / 1.08 / 1.15 |
|  |  | tenth p | 0.64 / 0.91 / 0.33 | 0.93 / 0.99 / 0.96 | 1.00 / 1.01 / 1.07 |
|  |  | neighbours | 0.93 / 1.00 / 0.65 | 1.01 / 1.07 / 1.04 | 1.01 / 1.09 / 0.99 |
|  |  | standardised | 1.29 / 1.20 / 1.13 | 1.07 / 1.13 / 0.91 | 1.04 / 1.07 / 0.86 |
|  | nSL | pooled cut | 1.06 / 2.31 / 0.30 | 1.02 / 2.31 / 0.28 | 1.01 / 2.32 / 0.27 |
|  |  | pooled p | 0.97 / 2.13 / 0.27 | 1.00 / 2.27 / 0.27 | 1.01 / 2.31 / 0.27 |
|  |  | tenth cut | 1.88 / 1.92 / 1.85 | 1.21 / 1.25 / 1.36 | 1.06 / 1.02 / 1.09 |
|  |  | tenth p | 0.64 / 0.87 / 0.35 | 0.92 / 1.01 / 0.96 | 0.98 / 0.95 / 1.00 |
|  |  | neighbours | 0.92 / 0.91 / 0.73 | 1.01 / 1.08 / 1.04 | 0.99 / 1.04 / 0.93 |
|  |  | standardised | 1.28 / 1.38 / 1.18 | 1.07 / 1.24 / 1.00 | 1.03 / 1.19 / 0.95 |
|  | iHH12 | pooled cut | 1.12 / 6.15 / 0.02 | 1.00 / 5.65 / 0.02 | 1.03 / 5.85 / 0.02 |
|  |  | pooled p | 0.99 / 5.54 / 0.01 | 0.98 / 5.54 / 0.02 | 1.02 / 5.83 / 0.02 |
|  |  | tenth cut | 1.90 / 2.02 / 1.67 | 1.18 / 1.16 / 1.26 | 1.05 / 1.03 / 1.00 |
|  |  | tenth p | 0.62 / 0.98 / 0.27 | 0.88 / 0.97 / 0.89 | 0.98 / 0.96 / 0.92 |
|  |  | neighbours | 0.92 / 1.15 / 0.62 | 0.96 / 1.19 / 0.84 | 1.00 / 1.19 / 0.73 |
|  |  | standardised | 1.35 / 1.47 / 1.13 | 1.07 / 1.15 / 0.86 | 1.04 / 1.01 / 0.77 |
|  | iHH12, density | pooled cut | 1.12 / 5.84 / 0.01 | 0.99 / 5.25 / 0.02 | 1.03 / 5.44 / 0.02 |
|  |  | pooled p | 1.01 / 5.34 / 0.01 | 0.98 / 5.16 / 0.01 | 1.02 / 5.42 / 0.02 |
|  |  | tenth cut | 1.88 / 1.94 / 1.65 | 1.17 / 1.17 / 1.24 | 1.06 / 1.06 / 1.02 |
|  |  | tenth p | 0.63 / 0.95 / 0.24 | 0.88 / 0.96 / 0.90 | 0.98 / 1.00 / 0.93 |
|  |  | neighbours | 0.93 / 1.13 / 0.63 | 0.96 / 1.18 / 0.85 | 1.00 / 1.24 / 0.75 |
|  |  | standardised | 1.31 / 1.42 / 1.09 | 1.05 / 1.16 / 0.83 | 1.03 / 1.09 / 0.78 |
| chicken, 2.1 × 10⁻⁸, thinned (500) | iHS | pooled cut | 1.56 / 13.18 / 0.42 | 1.10 / 10.14 / 0.11 | 1.02 / 9.77 / 0.04 |
|  |  | pooled p | 1.45 / 12.44 / 0.34 | 1.08 / 10.04 / 0.10 | 1.01 / 9.69 / 0.04 |
|  |  | tenth cut | 2.47 / 7.31 / 2.05 | 1.32 / 2.44 / 1.31 | 1.08 / 1.19 / 1.08 |
|  |  | tenth p | 1.35 / 5.13 / 1.19 | 1.05 / 2.26 / 1.00 | 1.01 / 1.15 / 0.99 |
|  |  | neighbours | 1.44 / 5.19 / 1.28 | 1.14 / 2.39 / 1.13 | 1.05 / 1.39 / 1.09 |
|  |  | standardised | 1.80 / 5.92 / 1.40 | 1.17 / 3.23 / 0.89 | 1.05 / 2.60 / 0.77 |
|  | nSL | pooled cut | 1.45 / 9.40 / 0.84 | 1.05 / 8.24 / 0.35 | 1.04 / 8.54 / 0.28 |
|  |  | pooled p | 1.36 / 9.11 / 0.76 | 1.02 / 8.12 / 0.34 | 1.03 / 8.49 / 0.27 |
|  |  | tenth cut | 2.40 / 6.67 / 1.98 | 1.32 / 2.35 / 1.25 | 1.09 / 1.19 / 1.06 |
|  |  | tenth p | 1.25 / 4.70 / 1.13 | 1.05 / 2.17 / 0.93 | 1.02 / 1.14 / 0.97 |
|  |  | neighbours | 1.36 / 4.82 / 1.21 | 1.15 / 2.40 / 1.09 | 1.07 / 1.44 / 1.07 |
|  |  | standardised | 1.73 / 5.78 / 1.32 | 1.15 / 3.30 / 0.94 | 1.06 / 2.61 / 0.90 |
|  | iHH12 | pooled cut | 1.77 / 17.59 / 0.00 | 1.15 / 11.43 / 0.00 | 1.03 / 10.16 / 0.00 |
|  |  | pooled p | 1.66 / 16.50 / 0.00 | 1.13 / 11.19 / 0.00 | 1.02 / 10.10 / 0.00 |
|  |  | tenth cut | 2.49 / 8.20 / 1.61 | 1.34 / 2.92 / 1.16 | 1.07 / 1.33 / 1.06 |
|  |  | tenth p | 1.31 / 5.73 / 0.59 | 1.06 / 2.51 / 0.83 | 1.00 / 1.24 / 0.97 |
|  |  | neighbours | 1.19 / 5.48 / 0.52 | 0.94 / 2.33 / 0.61 | 0.82 / 1.13 / 0.59 |
|  |  | standardised | 1.69 / 7.58 / 0.94 | 1.18 / 4.14 / 0.64 | 1.04 / 2.88 / 0.61 |
|  | iHH12, density | pooled cut | 1.46 / 14.26 / 0.00 | 1.09 / 10.77 / 0.00 | 1.03 / 10.15 / 0.00 |
|  |  | pooled p | 1.34 / 13.12 / 0.00 | 1.07 / 10.60 / 0.00 | 1.02 / 10.08 / 0.00 |
|  |  | tenth cut | 2.36 / 5.05 / 1.66 | 1.28 / 2.17 / 1.25 | 1.05 / 1.26 / 1.01 |
|  |  | tenth p | 1.23 / 3.62 / 0.74 | 1.02 / 1.93 / 0.85 | 0.98 / 1.20 / 0.93 |
|  |  | neighbours | 1.25 / 3.60 / 0.79 | 1.04 / 1.98 / 0.80 | 0.96 / 1.27 / 0.79 |
|  |  | standardised | 1.53 / 5.50 / 0.84 | 1.12 / 4.21 / 0.64 | 1.01 / 3.83 / 0.60 |
| YRI, base pairs, thinned (500) | iHS | pooled cut | 1.10 / 5.94 / 0.67 | 1.04 / 5.93 / 0.58 | 0.99 / 5.77 / 0.52 |
|  |  | pooled p | 0.93 / 5.30 / 0.53 | 1.01 / 5.80 / 0.55 | 0.99 / 5.74 / 0.51 |
|  |  | tenth cut | 2.10 / 2.46 / 2.44 | 1.26 / 1.41 / 1.25 | 1.07 / 1.15 / 1.08 |
|  |  | tenth p | 0.04 / 0.00 / 0.00 | 0.96 / 1.11 / 1.00 | 0.98 / 1.07 / 0.97 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.99 / 1.27 / 0.98 | 1.01 / 1.31 / 0.95 |
|  |  | standardised | 1.31 / 1.56 / 1.85 | 1.10 / 0.94 / 1.22 | 1.02 / 0.81 / 1.13 |
|  | nSL | pooled cut | 1.08 / 2.32 / 0.95 | 1.01 / 2.20 / 0.88 | 1.01 / 2.20 / 0.85 |
|  |  | pooled p | 0.91 / 1.99 / 0.81 | 0.97 / 2.12 / 0.84 | 1.01 / 2.19 / 0.85 |
|  |  | tenth cut | 1.89 / 2.15 / 2.18 | 1.23 / 1.32 / 1.16 | 1.06 / 1.10 / 0.97 |
|  |  | tenth p | 0.08 / 0.07 / 0.09 | 0.93 / 0.93 / 0.92 | 0.97 / 1.02 / 0.91 |
|  |  | neighbours | 0.09 / 0.05 / 0.10 | 0.95 / 1.10 / 0.88 | 1.01 / 1.22 / 0.95 |
|  |  | standardised | 1.21 / 1.36 / 1.38 | 1.04 / 0.86 / 1.14 | 1.01 / 0.78 / 1.11 |
|  | iHH12 | pooled cut | 1.44 / 3.98 / 0.81 | 0.99 / 2.92 / 0.44 | 1.03 / 3.00 / 0.42 |
|  |  | pooled p | 1.25 / 3.53 / 0.68 | 0.96 / 2.84 / 0.41 | 1.02 / 2.99 / 0.41 |
|  |  | tenth cut | 2.67 / 3.72 / 3.31 | 1.24 / 1.14 / 1.32 | 1.09 / 1.10 / 1.02 |
|  |  | tenth p | 0.15 / 0.56 / 0.12 | 0.96 / 0.94 / 1.07 | 1.00 / 1.02 / 0.94 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.97 / 1.15 / 1.00 | 1.01 / 1.23 / 0.91 |
|  |  | standardised | 1.73 / 2.14 / 1.79 | 1.08 / 1.10 / 0.91 | 1.06 / 1.12 / 0.89 |
|  | iHH12, density | pooled cut | 1.50 / 1.78 / 1.79 | 1.00 / 1.25 / 1.20 | 1.02 / 1.29 / 1.22 |
|  |  | pooled p | 1.25 / 1.51 / 1.47 | 0.97 / 1.21 / 1.15 | 1.01 / 1.28 / 1.21 |
|  |  | tenth cut | 2.60 / 3.35 / 3.29 | 1.27 / 1.32 / 1.34 | 1.09 / 1.19 / 0.99 |
|  |  | tenth p | 0.13 / 0.37 / 0.12 | 0.98 / 0.95 / 1.07 | 1.01 / 1.09 / 0.92 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.98 / 1.07 / 1.04 | 1.00 / 1.14 / 0.96 |
|  |  | standardised | 1.61 / 1.80 / 1.72 | 1.10 / 1.15 / 1.02 | 1.05 / 1.16 / 0.94 |
| YRI, map, thinned (500) | iHS | pooled cut | 1.23 / 3.24 / 0.60 | 1.06 / 2.98 / 0.49 | 1.02 / 2.84 / 0.48 |
|  |  | pooled p | 1.06 / 2.88 / 0.50 | 1.03 / 2.90 / 0.48 | 1.01 / 2.82 / 0.48 |
|  |  | tenth cut | 2.29 / 2.40 / 2.78 | 1.23 / 1.54 / 1.21 | 1.09 / 1.14 / 1.09 |
|  |  | tenth p | 0.03 / 0.00 / 0.00 | 0.94 / 1.18 / 0.88 | 1.00 / 1.03 / 0.98 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.91 / 0.96 / 0.90 | 0.98 / 0.89 / 0.98 |
|  |  | standardised | 1.41 / 1.15 / 1.47 | 1.08 / 0.67 / 1.00 | 1.05 / 0.52 / 0.82 |
|  | nSL | pooled cut | 1.08 / 2.32 / 0.95 | 1.01 / 2.20 / 0.88 | 1.01 / 2.20 / 0.85 |
|  |  | pooled p | 0.91 / 1.99 / 0.81 | 0.97 / 2.12 / 0.84 | 1.01 / 2.19 / 0.85 |
|  |  | tenth cut | 1.89 / 2.15 / 2.18 | 1.23 / 1.32 / 1.16 | 1.06 / 1.10 / 0.97 |
|  |  | tenth p | 0.08 / 0.07 / 0.09 | 0.93 / 0.93 / 0.92 | 0.97 / 1.02 / 0.91 |
|  |  | neighbours | 0.09 / 0.05 / 0.10 | 0.95 / 1.10 / 0.88 | 1.01 / 1.22 / 0.95 |
|  |  | standardised | 1.21 / 1.36 / 1.38 | 1.04 / 0.86 / 1.14 | 1.01 / 0.78 / 1.11 |
|  | iHH12 | pooled cut | 1.34 / 8.81 / 0.06 | 0.98 / 7.80 / 0.02 | 1.01 / 8.09 / 0.02 |
|  |  | pooled p | 1.15 / 8.04 / 0.05 | 0.94 / 7.62 / 0.01 | 1.00 / 8.04 / 0.02 |
|  |  | tenth cut | 2.29 / 3.64 / 2.43 | 1.27 / 1.36 / 1.25 | 1.06 / 1.09 / 1.08 |
|  |  | tenth p | 0.04 / 0.04 / 0.05 | 0.94 / 1.03 / 0.97 | 0.97 / 1.03 / 0.98 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.93 / 1.10 / 0.86 | 0.97 / 1.14 / 0.80 |
|  |  | standardised | 1.64 / 3.75 / 1.71 | 1.09 / 2.04 / 0.88 | 1.03 / 1.95 / 0.68 |
|  | iHH12, density | pooled cut | 1.26 / 6.16 / 0.27 | 1.01 / 5.63 / 0.18 | 1.02 / 5.76 / 0.16 |
|  |  | pooled p | 1.09 / 5.70 / 0.21 | 0.97 / 5.51 / 0.17 | 1.01 / 5.72 / 0.16 |
|  |  | tenth cut | 2.24 / 3.18 / 2.54 | 1.28 / 1.36 / 1.27 | 1.07 / 1.18 / 1.08 |
|  |  | tenth p | 0.06 / 0.05 / 0.07 | 0.94 / 0.99 / 0.93 | 0.99 / 1.10 / 0.99 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.93 / 1.12 / 0.80 | 0.98 / 1.24 / 0.81 |
|  |  | standardised | 1.56 / 3.05 / 1.66 | 1.08 / 1.89 / 0.92 | 1.04 / 1.91 / 0.68 |

*Table 194. The same for the share of extreme loci.*

| null (regions) | statistic | rule | K = 10 | K = 50 | K = 200 |
|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (500) | iHS | pooled cut | 1.13 / 2.14 / 0.44 | 1.02 / 1.94 / 0.42 | 1.02 / 1.89 / 0.42 |
|  |  | pooled p | 1.05 / 2.00 / 0.41 | 1.00 / 1.89 / 0.41 | 1.02 / 1.88 / 0.42 |
|  |  | tenth cut | 1.98 / 1.87 / 1.99 | 1.21 / 1.34 / 1.31 | 1.07 / 1.05 / 1.08 |
|  |  | tenth p | 0.66 / 0.81 / 0.37 | 0.91 / 1.05 / 0.91 | 0.99 / 0.98 / 1.01 |
|  |  | neighbours | 0.96 / 0.93 / 0.62 | 1.01 / 1.10 / 0.98 | 1.01 / 1.01 / 0.93 |
|  |  | standardised | 1.28 / 1.31 / 1.01 | 1.07 / 1.08 / 0.78 | 1.03 / 1.02 / 0.80 |
|  | nSL | pooled cut | 1.06 / 2.19 / 0.39 | 1.02 / 2.13 / 0.37 | 1.01 / 2.10 / 0.36 |
|  |  | pooled p | 0.98 / 2.04 / 0.35 | 1.00 / 2.10 / 0.37 | 1.01 / 2.10 / 0.36 |
|  |  | tenth cut | 1.93 / 1.83 / 1.97 | 1.20 / 1.19 / 1.32 | 1.06 / 1.04 / 1.05 |
|  |  | tenth p | 0.66 / 0.90 / 0.36 | 0.92 / 0.99 / 0.92 | 0.98 / 0.97 / 1.00 |
|  |  | neighbours | 0.94 / 0.92 / 0.74 | 1.00 / 1.03 / 0.99 | 0.99 / 1.00 / 0.93 |
|  |  | standardised | 1.28 / 1.33 / 1.21 | 1.06 / 1.17 / 0.89 | 1.02 / 1.12 / 0.86 |
|  | iHH12 | pooled cut | 1.06 / 4.46 / 0.05 | 1.00 / 4.25 / 0.05 | 1.04 / 4.41 / 0.06 |
|  |  | pooled p | 0.95 / 4.06 / 0.04 | 0.98 / 4.19 / 0.05 | 1.03 / 4.40 / 0.06 |
|  |  | tenth cut | 1.94 / 1.87 / 1.85 | 1.18 / 1.23 / 1.26 | 1.06 / 1.07 / 1.04 |
|  |  | tenth p | 0.65 / 0.88 / 0.41 | 0.89 / 1.01 / 0.83 | 0.99 / 1.01 / 0.95 |
|  |  | neighbours | 0.97 / 1.01 / 0.76 | 0.99 / 1.25 / 0.87 | 1.02 / 1.25 / 0.78 |
|  |  | standardised | 1.22 / 0.84 / 1.48 | 1.03 / 0.74 / 1.10 | 1.03 / 0.64 / 1.14 |
|  | iHH12, density | pooled cut | 1.07 / 4.25 / 0.05 | 0.99 / 4.03 / 0.06 | 1.03 / 4.18 / 0.06 |
|  |  | pooled p | 0.93 / 3.79 / 0.04 | 0.98 / 3.99 / 0.05 | 1.03 / 4.17 / 0.06 |
|  |  | tenth cut | 1.94 / 1.86 / 1.84 | 1.17 / 1.25 / 1.27 | 1.06 / 1.08 / 1.03 |
|  |  | tenth p | 0.65 / 0.87 / 0.42 | 0.89 / 1.04 / 0.80 | 0.98 / 1.01 / 0.94 |
|  |  | neighbours | 0.97 / 1.01 / 0.79 | 0.99 / 1.25 / 0.88 | 1.02 / 1.23 / 0.80 |
|  |  | standardised | 1.25 / 0.91 / 1.48 | 1.05 / 0.74 / 1.17 | 1.03 / 0.66 / 1.18 |
| chicken, 2.1 × 10⁻⁸, thinned (500) | iHS | pooled cut | 1.53 / 11.54 / 0.64 | 1.09 / 9.44 / 0.21 | 1.03 / 9.37 / 0.11 |
|  |  | pooled p | 1.44 / 11.13 / 0.54 | 1.07 / 9.33 / 0.20 | 1.02 / 9.31 / 0.11 |
|  |  | tenth cut | 2.44 / 6.98 / 1.83 | 1.30 / 2.40 / 1.28 | 1.09 / 1.23 / 1.10 |
|  |  | tenth p | 1.28 / 4.96 / 0.97 | 1.06 / 2.23 / 0.98 | 1.01 / 1.18 / 1.02 |
|  |  | neighbours | 1.40 / 5.08 / 1.06 | 1.14 / 2.41 / 1.12 | 1.05 / 1.47 / 1.12 |
|  |  | standardised | 1.78 / 5.96 / 1.15 | 1.15 / 3.30 / 0.73 | 1.04 / 2.77 / 0.66 |
|  | nSL | pooled cut | 1.48 / 8.81 / 0.88 | 1.06 / 7.73 / 0.44 | 1.04 / 7.95 / 0.39 |
|  |  | pooled p | 1.38 / 8.44 / 0.80 | 1.04 / 7.65 / 0.42 | 1.03 / 7.93 / 0.38 |
|  |  | tenth cut | 2.35 / 6.27 / 1.80 | 1.33 / 2.41 / 1.29 | 1.09 / 1.22 / 1.05 |
|  |  | tenth p | 1.22 / 4.31 / 1.01 | 1.04 / 2.09 / 0.97 | 1.02 / 1.15 / 0.97 |
|  |  | neighbours | 1.35 / 4.49 / 1.10 | 1.14 / 2.36 / 1.10 | 1.07 / 1.51 / 1.04 |
|  |  | standardised | 1.76 / 5.76 / 1.09 | 1.14 / 3.38 / 0.80 | 1.05 / 2.77 / 0.78 |
|  | iHH12 | pooled cut | 1.64 / 16.35 / 0.00 | 1.11 / 10.93 / 0.00 | 1.02 / 10.09 / 0.00 |
|  |  | pooled p | 1.55 / 15.40 / 0.00 | 1.08 / 10.65 / 0.00 | 1.02 / 10.02 / 0.00 |
|  |  | tenth cut | 2.62 / 7.84 / 1.95 | 1.18 / 1.44 / 1.14 | 0.94 / 0.16 / 1.02 |
|  |  | tenth p | 1.34 / 5.17 / 1.08 | 0.94 / 1.32 / 0.89 | 0.87 / 0.15 / 0.94 |
|  |  | neighbours | 1.33 / 4.87 / 1.01 | 0.88 / 1.10 / 0.92 | 0.76 / 0.00 / 0.93 |
|  |  | standardised | 1.55 / 15.40 / 0.00 | 1.08 / 10.65 / 0.00 | 1.02 / 10.02 / 0.00 |
|  | iHH12, density | pooled cut | 1.55 / 15.33 / 0.00 | 1.10 / 10.85 / 0.00 | 1.01 / 9.98 / 0.00 |
|  |  | pooled p | 1.42 / 14.04 / 0.00 | 1.08 / 10.62 / 0.00 | 1.01 / 9.92 / 0.00 |
|  |  | tenth cut | 2.44 / 5.42 / 1.69 | 1.20 / 1.52 / 1.08 | 0.95 / 0.20 / 1.02 |
|  |  | tenth p | 1.18 / 3.41 / 0.72 | 0.93 / 1.37 / 0.75 | 0.88 / 0.10 / 0.94 |
|  |  | neighbours | 1.27 / 3.31 / 0.79 | 0.94 / 1.25 / 0.78 | 0.83 / 0.04 / 0.83 |
|  |  | standardised | 1.59 / 2.67 / 2.48 | 1.10 / 0.99 / 2.01 | 1.03 / 0.32 / 2.00 |
| YRI, base pairs, thinned (500) | iHS | pooled cut | 1.11 / 5.65 / 0.66 | 1.03 / 5.56 / 0.57 | 0.99 / 5.36 / 0.53 |
|  |  | pooled p | 0.95 / 5.11 / 0.55 | 1.00 / 5.45 / 0.54 | 0.98 / 5.32 / 0.53 |
|  |  | tenth cut | 2.07 / 2.46 / 2.09 | 1.25 / 1.37 / 1.26 | 1.06 / 1.10 / 1.05 |
|  |  | tenth p | 0.04 / 0.00 / 0.00 | 0.94 / 1.06 / 0.96 | 0.97 / 1.00 / 0.95 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.97 / 1.20 / 0.95 | 1.00 / 1.18 / 0.91 |
|  |  | standardised | 1.36 / 1.72 / 1.58 | 1.07 / 0.83 / 1.10 | 1.02 / 0.71 / 1.11 |
|  | nSL | pooled cut | 1.05 / 2.12 / 0.98 | 1.00 / 2.03 / 0.93 | 1.00 / 2.04 / 0.90 |
|  |  | pooled p | 0.90 / 1.83 / 0.85 | 0.97 / 1.97 / 0.90 | 0.99 / 2.03 / 0.89 |
|  |  | tenth cut | 1.90 / 2.24 / 2.22 | 1.23 / 1.26 / 1.29 | 1.06 / 1.09 / 0.98 |
|  |  | tenth p | 0.08 / 0.10 / 0.09 | 0.93 / 0.94 / 0.98 | 0.97 / 0.98 / 0.88 |
|  |  | neighbours | 0.09 / 0.06 / 0.09 | 0.95 / 1.11 / 0.96 | 0.98 / 1.16 / 0.93 |
|  |  | standardised | 1.21 / 1.30 / 1.58 | 1.05 / 0.94 / 1.28 | 1.00 / 0.83 / 1.28 |
|  | iHH12 | pooled cut | 0.29 / 0.60 / 0.21 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 |
|  |  | pooled p | 0.21 / 0.43 / 0.16 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 |
|  |  | tenth cut | 2.00 / 1.43 / 2.83 | 0.34 / 0.00 / 0.57 | 0.00 / 0.00 / 0.00 |
|  |  | tenth p | 0.08 / 0.30 / 0.13 | 0.13 / 0.00 / 0.23 | 0.00 / 0.00 / 0.00 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.13 / 0.00 / 0.18 | 0.00 / 0.00 / 0.00 |
|  |  | standardised | 0.21 / 0.43 / 0.16 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 |
|  | iHH12, density | pooled cut | 0.60 / 0.61 / 0.73 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 |
|  |  | pooled p | 0.34 / 0.35 / 0.42 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 |
|  |  | tenth cut | 2.26 / 3.00 / 2.85 | 0.34 / 0.26 / 0.27 | 0.00 / 0.00 / 0.00 |
|  |  | tenth p | 0.08 / 0.28 / 0.13 | 0.08 / 0.00 / 0.09 | 0.00 / 0.00 / 0.00 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.09 / 0.10 / 0.07 | 0.00 / 0.00 / 0.00 |
|  |  | standardised | 0.34 / 0.35 / 0.42 | 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 |
| YRI, map, thinned (500) | iHS | pooled cut | 1.23 / 3.23 / 0.68 | 1.03 / 2.87 / 0.53 | 1.02 / 2.78 / 0.51 |
|  |  | pooled p | 1.07 / 2.90 / 0.59 | 1.00 / 2.82 / 0.51 | 1.01 / 2.77 / 0.51 |
|  |  | tenth cut | 2.24 / 2.38 / 2.81 | 1.23 / 1.52 / 1.21 | 1.07 / 1.09 / 1.08 |
|  |  | tenth p | 0.03 / 0.00 / 0.00 | 0.93 / 1.14 / 0.96 | 0.99 / 1.01 / 0.99 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.93 / 1.02 / 0.93 | 0.99 / 0.90 / 1.00 |
|  |  | standardised | 1.46 / 0.82 / 1.93 | 1.08 / 0.14 / 1.38 | 1.04 / 0.01 / 1.25 |
|  | nSL | pooled cut | 1.05 / 2.12 / 0.98 | 1.00 / 2.03 / 0.93 | 1.00 / 2.04 / 0.90 |
|  |  | pooled p | 0.90 / 1.83 / 0.85 | 0.97 / 1.97 / 0.90 | 0.99 / 2.03 / 0.89 |
|  |  | tenth cut | 1.90 / 2.24 / 2.22 | 1.23 / 1.26 / 1.29 | 1.06 / 1.09 / 0.98 |
|  |  | tenth p | 0.08 / 0.10 / 0.09 | 0.93 / 0.94 / 0.98 | 0.97 / 0.98 / 0.88 |
|  |  | neighbours | 0.09 / 0.06 / 0.09 | 0.95 / 1.11 / 0.96 | 0.98 / 1.16 / 0.93 |
|  |  | standardised | 1.21 / 1.30 / 1.58 | 1.05 / 0.94 / 1.28 | 1.00 / 0.83 / 1.28 |
|  | iHH12 | pooled cut | 1.22 / 8.13 / 0.04 | 0.98 / 7.69 / 0.00 | 1.01 / 7.89 / 0.00 |
|  |  | pooled p | 1.06 / 7.50 / 0.03 | 0.95 / 7.54 / 0.00 | 1.00 / 7.86 / 0.00 |
|  |  | tenth cut | 2.14 / 2.76 / 2.12 | 1.16 / 0.31 / 1.30 | 0.95 / 0.03 / 1.06 |
|  |  | tenth p | 0.06 / 0.00 / 0.04 | 0.86 / 0.08 / 0.95 | 0.87 / 0.03 / 0.99 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.86 / 0.20 / 0.81 | 0.88 / 0.18 / 0.82 |
|  |  | standardised | 1.67 / 2.19 / 3.27 | 1.16 / 0.41 / 1.79 | 1.04 / 0.20 / 1.55 |
|  | iHH12, density | pooled cut | 1.15 / 5.52 / 0.27 | 1.03 / 5.35 / 0.18 | 1.02 / 5.39 / 0.16 |
|  |  | pooled p | 1.02 / 5.22 / 0.20 | 0.99 / 5.26 / 0.17 | 1.01 / 5.37 / 0.16 |
|  |  | tenth cut | 2.17 / 3.04 / 2.22 | 1.27 / 1.34 / 1.27 | 1.08 / 1.06 / 1.08 |
|  |  | tenth p | 0.07 / 0.05 / 0.06 | 0.94 / 0.81 / 0.97 | 0.98 / 0.87 / 1.00 |
|  |  | neighbours | 0.00 / 0.00 / 0.00 | 0.96 / 0.98 / 0.84 | 0.98 / 1.06 / 0.90 |
|  |  | standardised | 1.57 / 2.67 / 2.72 | 1.19 / 1.15 / 1.77 | 1.05 / 1.17 / 1.20 |

*Table 195. From how many regions a rule works: the smallest K at which a rule holds the
level and both ends at a nominal 1%, and at every larger K that was run, for
the mean and for the share. "–": at no K up to 200. A K of 10, 20, 50, 100 and
200 was run.*

| null (regions) | statistic | mean, pooled cut | mean, pooled p | mean, tenth cut | mean, tenth p | mean, neighbours | mean, standardised | share, pooled cut | share, pooled p | share, tenth cut | share, tenth p | share, neighbours | share, standardised |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (500) | iHS | – | – | 50 | 50 | 10 | 20 | – | – | 50 | 50 | 10 | 20 |
|  | nSL | – | – | 50 | 50 | 10 | 20 | – | – | 50 | 50 | 10 | 20 |
|  | iHH12 | – | – | 50 | 20 | 10 | 20 | – | – | 50 | 20 | 10 | 10 |
|  | iHH12, density | – | – | 50 | 20 | 10 | 20 | – | – | 50 | 20 | 10 | 10 |
| chicken, 2.1 × 10⁻⁸, thinned (500) | iHS | – | – | 100 | 100 | 100 | – | – | – | 100 | 100 | 100 | – |
|  | nSL | – | – | 100 | 100 | 100 | – | – | – | 100 | 100 | 100 | – |
|  | iHH12 | – | – | 100 | 100 | 200 | – | – | – | – | – | – | – |
|  | iHH12, density | – | – | 100 | 50 | 50 | – | – | – | – | – | – | – |
| YRI, base pairs, thinned (500) | iHS | – | – | 100 | 50 | 50 | 20 | – | – | 100 | 50 | 50 | 20 |
|  | nSL | – | – | 50 | 50 | 50 | 10 | – | – | 50 | 50 | 50 | 10 |
|  | iHH12 | – | – | 50 | 50 | 50 | 50 | – | – | – | – | – | – |
|  | iHH12, density | 20 | 10 | 100 | 50 | 50 | 50 | – | – | – | – | – | – |
| YRI, map, thinned (500) | iHS | – | – | 50 | 50 | 50 | 20 | – | – | 50 | 50 | 50 | – |
|  | nSL | – | – | 50 | 50 | 50 | 10 | – | – | 50 | 50 | 50 | 10 |
|  | iHH12 | – | – | 100 | 50 | 50 | 200 | – | – | – | – | – | – |
|  | iHH12, density | – | – | 100 | 50 | 50 | 50 | – | – | 100 | 50 | 50 | 50 |
| YRI against CEU (300) | XP-EHH | 10 | 10 | 50 | 10 | 10 | 20 | 10 | 10 | 50 | 10 | 10 | 50 |
|  | XP-EHH, bottom | – | – | 50 | 20 | 10 | 20 | – | – | 50 | 20 | 10 | – |
|  | XP-nSL | 10 | 10 | 50 | 20 | 10 | 50 | 10 | 10 | 50 | 20 | 10 | 50 |
|  | XP-nSL, bottom | – | – | 100 | 50 | 10 | 20 | – | – | 100 | 50 | 10 | 20 |
|  | Rsb | 50 | 50 | 50 | 20 | 10 | 20 | 10 | 10 | 50 | 10 | 10 | 20 |
|  | Rsb, bottom | – | – | 50 | 10 | 10 | 20 | – | – | 50 | 10 | 10 | 200 |
| YRI, unphased (100) | iHS | – | – | – | 10 | 10 | – | – | – | 50 | 10 | 10 | – |
|  | nSL | – | – | – | 20 | 10 | – | – | – | – | 20 | 10 | – |

*Table 196. The spread over the splits: for the mean at a nominal 1%, the median over the
single-population null conditions of the standard deviation over the 40
splits of the overall share marked, in percent. It is what one null of K
regions leaves a user with.*

| rule | K = 10 | K = 20 | K = 50 | K = 100 | K = 200 |
|---|---|---|---|---|---|
| pooled cut | 0.52 | 0.36 | 0.23 | 0.17 | 0.13 |
| pooled p | 0.48 | 0.33 | 0.23 | 0.17 | 0.13 |
| tenth cut | 0.57 | 0.38 | 0.23 | 0.13 | 0.11 |
| tenth p | 0.28 | 0.22 | 0.20 | 0.13 | 0.10 |
| neighbours | 0.29 | 0.24 | 0.19 | 0.12 | 0.10 |
| standardised | 0.47 | 0.35 | 0.23 | 0.14 | 0.13 |

*Table 197. Held out at a nominal 0.1%, the mean: overall / sparsest tenth, in percent
to three decimals, the mean over 40 splits.*

| null (regions) | statistic | rule | K = 50 | K = 100 | K = 200 |
|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (500) | iHS | pooled cut | 0.128 / 0.295 | 0.119 / 0.285 | 0.111 / 0.269 |
|  |  | pooled p | 0.111 / 0.260 | 0.110 / 0.263 | 0.106 / 0.254 |
|  |  | tenth cut | 0.256 / 0.247 | 0.200 / 0.225 | 0.158 / 0.153 |
|  |  | tenth p | 0.000 / 0.000 | 0.058 / 0.114 | 0.081 / 0.109 |
|  |  | neighbours | 0.000 / 0.000 | 0.101 / 0.127 | 0.106 / 0.113 |
|  |  | standardised | 0.118 / 0.130 | 0.112 / 0.118 | 0.114 / 0.121 |
|  | nSL | pooled cut | 0.124 / 0.298 | 0.117 / 0.285 | 0.117 / 0.264 |
|  |  | pooled p | 0.106 / 0.250 | 0.108 / 0.261 | 0.111 / 0.249 |
|  |  | tenth cut | 0.251 / 0.261 | 0.204 / 0.244 | 0.157 / 0.146 |
|  |  | tenth p | 0.000 / 0.000 | 0.063 / 0.137 | 0.084 / 0.091 |
|  |  | neighbours | 0.000 / 0.000 | 0.103 / 0.124 | 0.107 / 0.096 |
|  |  | standardised | 0.118 / 0.130 | 0.114 / 0.128 | 0.110 / 0.122 |
|  | iHH12 | pooled cut | 0.123 / 0.856 | 0.112 / 0.779 | 0.106 / 0.730 |
|  |  | pooled p | 0.108 / 0.753 | 0.103 / 0.718 | 0.102 / 0.703 |
|  |  | tenth cut | 0.266 / 0.309 | 0.197 / 0.209 | 0.153 / 0.161 |
|  |  | tenth p | 0.000 / 0.000 | 0.056 / 0.113 | 0.075 / 0.115 |
|  |  | neighbours | 0.000 / 0.000 | 0.096 / 0.139 | 0.098 / 0.133 |
|  |  | standardised | 0.105 / 0.095 | 0.109 / 0.082 | 0.103 / 0.059 |
|  | iHH12, density | pooled cut | 0.128 / 0.829 | 0.111 / 0.721 | 0.110 / 0.705 |
|  |  | pooled p | 0.106 / 0.700 | 0.099 / 0.649 | 0.104 / 0.673 |
|  |  | tenth cut | 0.267 / 0.314 | 0.198 / 0.217 | 0.153 / 0.155 |
|  |  | tenth p | 0.000 / 0.000 | 0.056 / 0.118 | 0.076 / 0.110 |
|  |  | neighbours | 0.000 / 0.000 | 0.094 / 0.138 | 0.099 / 0.128 |
|  |  | standardised | 0.101 / 0.092 | 0.113 / 0.100 | 0.103 / 0.081 |
| chicken, 2.1 × 10⁻⁸, thinned (500) | iHS | pooled cut | 0.238 / 2.337 | 0.088 / 0.875 | 0.118 / 1.161 |
|  |  | pooled p | 0.220 / 2.158 | 0.079 / 0.784 | 0.110 / 1.089 |
|  |  | tenth cut | 0.345 / 1.098 | 0.185 / 0.158 | 0.159 / 0.168 |
|  |  | tenth p | 0.000 / 0.000 | 0.060 / 0.073 | 0.085 / 0.119 |
|  |  | neighbours | 0.000 / 0.000 | 0.092 / 0.100 | 0.106 / 0.141 |
|  |  | standardised | 0.201 / 1.380 | 0.096 / 0.629 | 0.121 / 0.972 |
|  | nSL | pooled cut | 0.230 / 2.233 | 0.086 / 0.860 | 0.118 / 1.166 |
|  |  | pooled p | 0.209 / 2.040 | 0.075 / 0.743 | 0.107 / 1.063 |
|  |  | tenth cut | 0.337 / 1.120 | 0.182 / 0.142 | 0.163 / 0.173 |
|  |  | tenth p | 0.000 / 0.000 | 0.060 / 0.068 | 0.087 / 0.115 |
|  |  | neighbours | 0.000 / 0.000 | 0.091 / 0.112 | 0.114 / 0.153 |
|  |  | standardised | 0.196 / 1.453 | 0.089 / 0.630 | 0.114 / 0.986 |
|  | iHH12 | pooled cut | 0.270 / 2.657 | 0.088 / 0.873 | 0.121 / 1.190 |
|  |  | pooled p | 0.232 / 2.276 | 0.079 / 0.782 | 0.110 / 1.085 |
|  |  | tenth cut | 0.349 / 1.157 | 0.193 / 0.215 | 0.150 / 0.201 |
|  |  | tenth p | 0.000 / 0.000 | 0.062 / 0.131 | 0.079 / 0.105 |
|  |  | neighbours | 0.000 / 0.000 | 0.079 / 0.121 | 0.077 / 0.095 |
|  |  | standardised | 0.223 / 2.059 | 0.080 / 0.783 | 0.110 / 1.078 |
|  | iHH12, density | pooled cut | 0.206 / 2.032 | 0.087 / 0.869 | 0.122 / 1.204 |
|  |  | pooled p | 0.179 / 1.768 | 0.080 / 0.797 | 0.113 / 1.121 |
|  |  | tenth cut | 0.338 / 1.004 | 0.198 / 0.182 | 0.151 / 0.186 |
|  |  | tenth p | 0.000 / 0.000 | 0.061 / 0.121 | 0.078 / 0.110 |
|  |  | neighbours | 0.000 / 0.000 | 0.084 / 0.116 | 0.082 / 0.108 |
|  |  | standardised | 0.181 / 1.685 | 0.081 / 0.797 | 0.114 / 1.119 |
| YRI, base pairs, thinned (500) | iHS | pooled cut | 0.133 / 1.199 | 0.111 / 1.033 | 0.111 / 1.043 |
|  |  | pooled p | 0.099 / 0.917 | 0.091 / 0.847 | 0.105 / 0.982 |
|  |  | tenth cut | 0.338 / 0.382 | 0.199 / 0.246 | 0.146 / 0.160 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.052 / 0.066 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.053 / 0.067 |
|  |  | standardised | 0.114 / 0.096 | 0.089 / 0.072 | 0.089 / 0.080 |
|  | nSL | pooled cut | 0.135 / 0.235 | 0.122 / 0.198 | 0.109 / 0.190 |
|  |  | pooled p | 0.108 / 0.180 | 0.101 / 0.164 | 0.098 / 0.163 |
|  |  | tenth cut | 0.321 / 0.390 | 0.226 / 0.186 | 0.174 / 0.164 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.070 / 0.068 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.070 / 0.079 |
|  |  | standardised | 0.114 / 0.047 | 0.116 / 0.044 | 0.097 / 0.046 |
|  | iHH12 | pooled cut | 0.139 / 0.586 | 0.112 / 0.508 | 0.107 / 0.495 |
|  |  | pooled p | 0.118 / 0.507 | 0.092 / 0.429 | 0.101 / 0.469 |
|  |  | tenth cut | 0.403 / 0.471 | 0.258 / 0.334 | 0.173 / 0.208 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.074 / 0.124 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.078 / 0.151 |
|  |  | standardised | 0.150 / 0.189 | 0.123 / 0.182 | 0.107 / 0.138 |
|  | iHH12, density | pooled cut | 0.156 / 0.250 | 0.135 / 0.231 | 0.117 / 0.191 |
|  |  | pooled p | 0.129 / 0.200 | 0.116 / 0.194 | 0.108 / 0.174 |
|  |  | tenth cut | 0.405 / 0.473 | 0.264 / 0.334 | 0.174 / 0.207 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.068 / 0.077 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.070 / 0.069 |
|  |  | standardised | 0.154 / 0.192 | 0.127 / 0.167 | 0.106 / 0.136 |
| YRI, map, thinned (500) | iHS | pooled cut | 0.137 / 0.545 | 0.116 / 0.464 | 0.110 / 0.464 |
|  |  | pooled p | 0.105 / 0.428 | 0.096 / 0.398 | 0.104 / 0.432 |
|  |  | tenth cut | 0.333 / 0.430 | 0.214 / 0.226 | 0.163 / 0.188 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.064 / 0.066 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.058 / 0.060 |
|  |  | standardised | 0.122 / 0.088 | 0.110 / 0.064 | 0.109 / 0.040 |
|  | nSL | pooled cut | 0.135 / 0.235 | 0.122 / 0.198 | 0.109 / 0.190 |
|  |  | pooled p | 0.108 / 0.180 | 0.101 / 0.164 | 0.098 / 0.163 |
|  |  | tenth cut | 0.321 / 0.390 | 0.226 / 0.186 | 0.174 / 0.164 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.070 / 0.068 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.070 / 0.079 |
|  |  | standardised | 0.114 / 0.047 | 0.116 / 0.044 | 0.097 / 0.046 |
|  | iHH12 | pooled cut | 0.128 / 1.250 | 0.120 / 1.169 | 0.109 / 1.057 |
|  |  | pooled p | 0.097 / 0.944 | 0.099 / 0.969 | 0.102 / 0.991 |
|  |  | tenth cut | 0.288 / 0.305 | 0.204 / 0.232 | 0.149 / 0.145 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.056 / 0.057 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.057 / 0.078 |
|  |  | standardised | 0.109 / 0.510 | 0.104 / 0.487 | 0.101 / 0.465 |
|  | iHH12, density | pooled cut | 0.130 / 1.253 | 0.120 / 1.171 | 0.117 / 1.133 |
|  |  | pooled p | 0.095 / 0.926 | 0.101 / 0.989 | 0.108 / 1.046 |
|  |  | tenth cut | 0.291 / 0.309 | 0.208 / 0.238 | 0.152 / 0.142 |
|  |  | tenth p | 0.000 / 0.000 | 0.000 / 0.000 | 0.055 / 0.049 |
|  |  | neighbours | 0.000 / 0.000 | 0.000 / 0.000 | 0.054 / 0.049 |
|  |  | standardised | 0.105 / 0.462 | 0.103 / 0.467 | 0.107 / 0.496 |
| YRI against CEU (300) | XP-EHH | pooled cut | 0.115 / 0.165 | 0.118 / 0.152 | 0.095 / 0.089 |
|  |  | pooled p | 0.105 / 0.147 | 0.109 / 0.131 | 0.090 / 0.084 |
|  |  | tenth cut | 0.284 / 0.346 | 0.239 / 0.221 | 0.147 / 0.120 |
|  |  | tenth p | 0.000 / 0.000 | 0.058 / 0.169 | 0.074 / 0.100 |
|  |  | neighbours | 0.000 / 0.000 | 0.116 / 0.163 | 0.102 / 0.102 |
|  |  | standardised | 0.104 / 0.081 | 0.114 / 0.075 | 0.098 / 0.067 |
|  | XP-EHH, bottom | pooled cut | 0.143 / 0.109 | 0.104 / 0.110 | 0.134 / 0.105 |
|  |  | pooled p | 0.119 / 0.104 | 0.098 / 0.109 | 0.130 / 0.105 |
|  |  | tenth cut | 0.302 / 0.221 | 0.195 / 0.198 | 0.190 / 0.166 |
|  |  | tenth p | 0.000 / 0.000 | 0.046 / 0.107 | 0.099 / 0.103 |
|  |  | neighbours | 0.000 / 0.000 | 0.099 / 0.124 | 0.130 / 0.120 |
|  |  | standardised | 0.138 / 0.119 | 0.104 / 0.112 | 0.136 / 0.110 |
|  | XP-nSL | pooled cut | 0.125 / 0.124 | 0.121 / 0.086 | 0.096 / 0.067 |
|  |  | pooled p | 0.102 / 0.076 | 0.110 / 0.079 | 0.092 / 0.067 |
|  |  | tenth cut | 0.285 / 0.355 | 0.235 / 0.228 | 0.143 / 0.115 |
|  |  | tenth p | 0.000 / 0.000 | 0.054 / 0.154 | 0.069 / 0.093 |
|  |  | neighbours | 0.000 / 0.000 | 0.105 / 0.152 | 0.095 / 0.100 |
|  |  | standardised | 0.103 / 0.056 | 0.109 / 0.025 | 0.099 / 0.005 |
|  | XP-nSL, bottom | pooled cut | 0.154 / 0.069 | 0.104 / 0.075 | 0.123 / 0.066 |
|  |  | pooled p | 0.131 / 0.068 | 0.096 / 0.075 | 0.119 / 0.066 |
|  |  | tenth cut | 0.315 / 0.240 | 0.196 / 0.228 | 0.166 / 0.162 |
|  |  | tenth p | 0.000 / 0.000 | 0.049 / 0.111 | 0.096 / 0.098 |
|  |  | neighbours | 0.000 / 0.000 | 0.102 / 0.073 | 0.116 / 0.052 |
|  |  | standardised | 0.138 / 0.083 | 0.103 / 0.074 | 0.126 / 0.071 |
|  | Rsb | pooled cut | 0.114 / 0.243 | 0.124 / 0.265 | 0.099 / 0.196 |
|  |  | pooled p | 0.092 / 0.191 | 0.110 / 0.229 | 0.095 / 0.184 |
|  |  | tenth cut | 0.268 / 0.309 | 0.228 / 0.227 | 0.152 / 0.168 |
|  |  | tenth p | 0.000 / 0.000 | 0.059 / 0.140 | 0.079 / 0.119 |
|  |  | neighbours | 0.000 / 0.000 | 0.118 / 0.144 | 0.104 / 0.119 |
|  |  | standardised | 0.103 / 0.102 | 0.119 / 0.098 | 0.099 / 0.080 |
|  | Rsb, bottom | pooled cut | 0.144 / 0.110 | 0.108 / 0.107 | 0.139 / 0.107 |
|  |  | pooled p | 0.121 / 0.103 | 0.097 / 0.100 | 0.134 / 0.107 |
|  |  | tenth cut | 0.298 / 0.255 | 0.183 / 0.211 | 0.185 / 0.167 |
|  |  | tenth p | 0.000 / 0.000 | 0.047 / 0.109 | 0.095 / 0.112 |
|  |  | neighbours | 0.000 / 0.000 | 0.097 / 0.140 | 0.128 / 0.149 |
|  |  | standardised | 0.124 / 0.134 | 0.102 / 0.122 | 0.136 / 0.129 |
| YRI, unphased (100) | iHS | pooled cut | 0.150 / 0.049 | – | – |
|  |  | pooled p | 0.134 / 0.034 | – | – |
|  |  | tenth cut | 0.342 / 0.344 | – | – |
|  |  | tenth p | 0.000 / 0.000 | – | – |
|  |  | neighbours | 0.000 / 0.000 | – | – |
|  |  | standardised | 0.153 / 0.015 | – | – |
|  | nSL | pooled cut | 0.160 / 0.125 | – | – |
|  |  | pooled p | 0.141 / 0.120 | – | – |
|  |  | tenth cut | 0.314 / 0.298 | – | – |
|  |  | tenth p | 0.000 / 0.000 | – | – |
|  |  | neighbours | 0.000 / 0.000 | – | – |
|  |  | standardised | 0.138 / 0.043 | – | – |

*Table 198. The panels against the whole null as the training set, at a nominal 1%, for
the mean and the share: the panel's ranked windows, the share of them whose
locus count lies below the 1st or above the 99th percentile of the null's
("outside"), the share each rule marks overall and in the panel's own
sparsest and densest tenth, the windows strictly above the 0.99 quantile of
their measure inside their own tenth of the panel's locus counts ("rank 1")
and how many of those the rule marks.*

| null (regions) | statistic | measure | rule | windows | outside, % | marked, % | sparsest, % | densest, % | rank 1 | of those marked |
|---|---|---|---|---|---|---|---|---|---|---|
| chicken, 2.1 × 10⁻⁸ (500) | iHS | mean | pooled cut | 1,965 | 81.5 | 17.1 | 14.2 | 17.9 | 20 | 20 |
|  |  |  | pooled p | 1,965 | 81.5 | 17.1 | 14.2 | 17.9 | 20 | 20 |
|  |  |  | tenth cut | 1,965 | 81.5 | 17.9 | 12.2 | 22.4 | 20 | 20 |
|  |  |  | tenth p | 1,965 | 81.5 | 17.9 | 12.2 | 22.4 | 20 | 20 |
|  |  |  | neighbours | 1,965 | 81.5 | 17.9 | 12.2 | 22.4 | 20 | 20 |
|  |  |  | standardised | 1,965 | 81.5 | 17.7 | 11.7 | 21.9 | 20 | 20 |
|  |  | share | pooled cut | 1,965 | 81.5 | 11.2 | 5.1 | 11.7 | 20 | 20 |
|  |  |  | pooled p | 1,965 | 81.5 | 11.2 | 5.1 | 11.7 | 20 | 20 |
|  |  |  | tenth cut | 1,965 | 81.5 | 12.4 | 4.6 | 16.8 | 20 | 20 |
|  |  |  | tenth p | 1,965 | 81.5 | 12.4 | 4.6 | 16.8 | 20 | 20 |
|  |  |  | neighbours | 1,965 | 81.5 | 12.4 | 4.6 | 16.8 | 20 | 20 |
|  |  |  | standardised | 1,965 | 81.5 | 12.1 | 4.1 | 15.3 | 20 | 20 |
|  | nSL | mean | pooled cut | 1,967 | 81.2 | 15.5 | 19.2 | 14.8 | 20 | 20 |
|  |  |  | pooled p | 1,967 | 81.2 | 15.5 | 19.2 | 14.8 | 20 | 20 |
|  |  |  | tenth cut | 1,967 | 81.2 | 17.0 | 16.7 | 23.0 | 20 | 20 |
|  |  |  | tenth p | 1,967 | 81.2 | 17.0 | 16.7 | 23.0 | 20 | 20 |
|  |  |  | neighbours | 1,967 | 81.2 | 16.9 | 16.7 | 23.0 | 20 | 20 |
|  |  |  | standardised | 1,967 | 81.2 | 17.1 | 16.7 | 23.0 | 20 | 20 |
|  |  | share | pooled cut | 1,967 | 81.2 | 10.1 | 11.1 | 5.6 | 20 | 20 |
|  |  |  | pooled p | 1,967 | 81.2 | 10.1 | 11.1 | 5.6 | 20 | 20 |
|  |  |  | tenth cut | 1,967 | 81.2 | 10.2 | 9.6 | 6.1 | 20 | 20 |
|  |  |  | tenth p | 1,967 | 81.2 | 10.1 | 9.6 | 6.1 | 20 | 20 |
|  |  |  | neighbours | 1,967 | 81.2 | 10.1 | 9.6 | 6.1 | 20 | 20 |
|  |  |  | standardised | 1,967 | 81.2 | 10.1 | 9.6 | 6.1 | 20 | 20 |
|  | iHH12 | mean | pooled cut | 1,964 | 83.1 | 23.0 | 53.8 | 3.6 | 20 | 20 |
|  |  |  | pooled p | 1,964 | 83.1 | 23.0 | 53.8 | 3.6 | 20 | 20 |
|  |  |  | tenth cut | 1,964 | 83.1 | 26.4 | 48.2 | 5.6 | 20 | 20 |
|  |  |  | tenth p | 1,964 | 83.1 | 26.3 | 48.2 | 5.6 | 20 | 20 |
|  |  |  | neighbours | 1,964 | 83.1 | 26.3 | 48.2 | 5.6 | 20 | 20 |
|  |  |  | standardised | 1,964 | 83.1 | 26.0 | 46.2 | 6.1 | 20 | 20 |
|  |  | share | pooled cut | 1,964 | 83.1 | 9.5 | 34.0 | 1.0 | 6 | 6 |
|  |  |  | pooled p | 1,964 | 83.1 | 9.5 | 34.0 | 1.0 | 6 | 6 |
|  |  |  | tenth cut | 1,964 | 83.1 | 9.4 | 33.0 | 1.5 | 6 | 6 |
|  |  |  | tenth p | 1,964 | 83.1 | 9.4 | 33.0 | 1.5 | 6 | 6 |
|  |  |  | neighbours | 1,964 | 83.1 | 9.4 | 33.0 | 1.5 | 6 | 6 |
|  |  |  | standardised | 1,964 | 83.1 | 9.3 | 32.5 | 1.5 | 6 | 6 |
|  | iHH12, density | mean | pooled cut | 1,964 | 83.1 | 21.2 | 24.9 | 4.6 | 20 | 20 |
|  |  |  | pooled p | 1,964 | 83.1 | 21.2 | 24.9 | 4.6 | 20 | 20 |
|  |  |  | tenth cut | 1,964 | 83.1 | 24.4 | 21.8 | 7.7 | 20 | 20 |
|  |  |  | tenth p | 1,964 | 83.1 | 24.4 | 21.8 | 7.7 | 20 | 20 |
|  |  |  | neighbours | 1,964 | 83.1 | 24.3 | 21.8 | 7.7 | 20 | 20 |
|  |  |  | standardised | 1,964 | 83.1 | 24.6 | 20.8 | 9.2 | 20 | 20 |
|  |  | share | pooled cut | 1,964 | 83.1 | 6.7 | 8.1 | 2.0 | 2 | 2 |
|  |  |  | pooled p | 1,964 | 83.1 | 6.7 | 8.1 | 2.0 | 2 | 2 |
|  |  |  | tenth cut | 1,964 | 83.1 | 6.7 | 7.6 | 2.0 | 2 | 2 |
|  |  |  | tenth p | 1,964 | 83.1 | 6.7 | 7.6 | 2.0 | 2 | 2 |
|  |  |  | neighbours | 1,964 | 83.1 | 6.7 | 7.6 | 2.0 | 2 | 2 |
|  |  |  | standardised | 1,964 | 83.1 | 6.6 | 7.6 | 2.0 | 2 | 2 |
| chicken, 2.1 × 10⁻⁸, thinned (500) | iHS | mean | pooled cut | 1,965 | 7.1 | 10.6 | 8.1 | 7.1 | 20 | 20 |
|  |  |  | pooled p | 1,965 | 7.1 | 10.6 | 8.1 | 7.1 | 20 | 20 |
|  |  |  | tenth cut | 1,965 | 7.1 | 15.4 | 0.0 | 15.3 | 20 | 18 |
|  |  |  | tenth p | 1,965 | 7.1 | 15.3 | 0.0 | 15.3 | 20 | 18 |
|  |  |  | neighbours | 1,965 | 7.1 | 16.0 | 2.0 | 15.3 | 20 | 20 |
|  |  |  | standardised | 1,965 | 7.1 | 15.7 | 2.0 | 13.8 | 20 | 20 |
|  |  | share | pooled cut | 1,965 | 7.1 | 7.9 | 3.0 | 6.1 | 20 | 20 |
|  |  |  | pooled p | 1,965 | 7.1 | 7.9 | 3.0 | 6.1 | 20 | 20 |
|  |  |  | tenth cut | 1,965 | 7.1 | 10.4 | 0.0 | 10.7 | 20 | 18 |
|  |  |  | tenth p | 1,965 | 7.1 | 10.4 | 0.0 | 10.7 | 20 | 18 |
|  |  |  | neighbours | 1,965 | 7.1 | 10.9 | 1.0 | 10.7 | 20 | 19 |
|  |  |  | standardised | 1,965 | 7.1 | 10.4 | 1.0 | 9.2 | 20 | 19 |
|  | nSL | mean | pooled cut | 1,967 | 7.0 | 11.0 | 15.7 | 7.1 | 20 | 20 |
|  |  |  | pooled p | 1,967 | 7.0 | 11.0 | 15.7 | 7.1 | 20 | 20 |
|  |  |  | tenth cut | 1,967 | 7.0 | 13.6 | 0.5 | 13.8 | 20 | 19 |
|  |  |  | tenth p | 1,967 | 7.0 | 13.5 | 0.5 | 13.8 | 20 | 19 |
|  |  |  | neighbours | 1,967 | 7.0 | 14.2 | 3.5 | 13.8 | 20 | 19 |
|  |  |  | standardised | 1,967 | 7.0 | 13.9 | 6.6 | 11.7 | 20 | 20 |
|  |  | share | pooled cut | 1,967 | 7.0 | 7.9 | 9.6 | 3.1 | 20 | 20 |
|  |  |  | pooled p | 1,967 | 7.0 | 7.9 | 9.6 | 3.1 | 20 | 20 |
|  |  |  | tenth cut | 1,967 | 7.0 | 8.8 | 0.5 | 5.6 | 20 | 19 |
|  |  |  | tenth p | 1,967 | 7.0 | 8.7 | 0.5 | 5.1 | 20 | 19 |
|  |  |  | neighbours | 1,967 | 7.0 | 9.4 | 2.5 | 5.1 | 20 | 19 |
|  |  |  | standardised | 1,967 | 7.0 | 9.2 | 4.5 | 3.1 | 20 | 20 |
|  | iHH12 | mean | pooled cut | 1,964 | 7.1 | 1.7 | 9.6 | 0.0 | 20 | 10 |
|  |  |  | pooled p | 1,964 | 7.1 | 1.7 | 9.6 | 0.0 | 20 | 10 |
|  |  |  | tenth cut | 1,964 | 7.1 | 27.1 | 0.0 | 11.2 | 20 | 18 |
|  |  |  | tenth p | 1,964 | 7.1 | 27.0 | 0.0 | 11.2 | 20 | 18 |
|  |  |  | neighbours | 1,964 | 7.1 | 28.1 | 1.5 | 11.2 | 20 | 18 |
|  |  |  | standardised | 1,964 | 7.1 | 28.4 | 1.5 | 11.2 | 20 | 18 |
|  |  | share | pooled cut | 1,964 | 7.1 | 6.9 | 26.4 | 0.5 | 6 | 5 |
|  |  |  | pooled p | 1,964 | 7.1 | 6.9 | 26.4 | 0.5 | 6 | 5 |
|  |  |  | tenth cut | 1,964 | 7.1 | 5.8 | 0.0 | 1.5 | 6 | 6 |
|  |  |  | tenth p | 1,964 | 7.1 | 5.8 | 0.0 | 1.5 | 6 | 6 |
|  |  |  | neighbours | 1,964 | 7.1 | 6.9 | 3.0 | 1.5 | 6 | 6 |
|  |  |  | standardised | 1,964 | 7.1 | 6.9 | 26.4 | 0.5 | 6 | 5 |
|  | iHH12, density | mean | pooled cut | 1,964 | 7.1 | 3.5 | 3.6 | 2.0 | 20 | 20 |
|  |  |  | pooled p | 1,964 | 7.1 | 3.5 | 3.6 | 2.0 | 20 | 20 |
|  |  |  | tenth cut | 1,964 | 7.1 | 20.6 | 0.0 | 9.7 | 20 | 18 |
|  |  |  | tenth p | 1,964 | 7.1 | 20.5 | 0.0 | 9.7 | 20 | 18 |
|  |  |  | neighbours | 1,964 | 7.1 | 20.8 | 0.5 | 9.7 | 20 | 18 |
|  |  |  | standardised | 1,964 | 7.1 | 20.2 | 2.0 | 9.2 | 20 | 19 |
|  |  | share | pooled cut | 1,964 | 7.1 | 5.9 | 7.1 | 2.0 | 2 | 2 |
|  |  |  | pooled p | 1,964 | 7.1 | 5.9 | 7.1 | 2.0 | 2 | 2 |
|  |  |  | tenth cut | 1,964 | 7.1 | 6.1 | 0.0 | 2.0 | 2 | 2 |
|  |  |  | tenth p | 1,964 | 7.1 | 6.1 | 0.0 | 2.0 | 2 | 2 |
|  |  |  | neighbours | 1,964 | 7.1 | 6.3 | 1.5 | 2.0 | 2 | 2 |
|  |  |  | standardised | 1,964 | 7.1 | 6.5 | 3.6 | 2.0 | 2 | 2 |
| YRI, base pairs, thinned (500) | iHS | mean | pooled cut | 240 | 17.9 | 1.7 | 4.2 | 0.0 | 10 | 4 |
|  |  |  | pooled p | 240 | 17.9 | 1.7 | 4.2 | 0.0 | 10 | 4 |
|  |  |  | tenth cut | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | tenth p | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | neighbours | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | standardised | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  | share | pooled cut | 240 | 17.9 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | pooled p | 240 | 17.9 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | tenth cut | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | tenth p | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | neighbours | 240 | 17.9 | 1.7 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | standardised | 240 | 17.9 | 2.1 | 0.0 | 0.0 | 10 | 3 |
|  | nSL | mean | pooled cut | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | pooled p | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | standardised | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  | share | pooled cut | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | pooled p | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | standardised | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  | iHH12 | mean | pooled cut | 240 | 16.7 | 1.7 | 16.7 | 0.0 | 10 | 1 |
|  |  |  | pooled p | 240 | 16.7 | 1.7 | 16.7 | 0.0 | 10 | 1 |
|  |  |  | tenth cut | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  |  | tenth p | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  |  | neighbours | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  |  | standardised | 240 | 16.7 | 0.4 | 4.2 | 0.0 | 10 | 1 |
|  |  | share | pooled cut | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 4 | 0 |
|  |  |  | pooled p | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 4 | 0 |
|  |  |  | tenth cut | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 4 | 0 |
|  |  |  | tenth p | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 4 | 0 |
|  |  |  | neighbours | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 4 | 0 |
|  |  |  | standardised | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 4 | 0 |
|  | iHH12, density | mean | pooled cut | 240 | 16.7 | 1.2 | 12.5 | 0.0 | 10 | 1 |
|  |  |  | pooled p | 240 | 16.7 | 1.2 | 12.5 | 0.0 | 10 | 1 |
|  |  |  | tenth cut | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  |  | tenth p | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  |  | neighbours | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  |  | standardised | 240 | 16.7 | 0.8 | 8.3 | 0.0 | 10 | 1 |
|  |  | share | pooled cut | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 6 | 0 |
|  |  |  | pooled p | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 6 | 0 |
|  |  |  | tenth cut | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 6 | 0 |
|  |  |  | tenth p | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 6 | 0 |
|  |  |  | neighbours | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 6 | 0 |
|  |  |  | standardised | 240 | 16.7 | 0.0 | 0.0 | 0.0 | 6 | 0 |
| YRI, map, thinned (500) | iHS | mean | pooled cut | 238 | 18.1 | 1.3 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | pooled p | 238 | 18.1 | 1.3 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth cut | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | tenth p | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | neighbours | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | standardised | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  | share | pooled cut | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | pooled p | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | tenth cut | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | tenth p | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | neighbours | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | standardised | 238 | 18.1 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  | nSL | mean | pooled cut | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | pooled p | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | standardised | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  | share | pooled cut | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | pooled p | 240 | 16.7 | 1.7 | 4.2 | 0.0 | 10 | 3 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | standardised | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  | iHH12 | mean | pooled cut | 240 | 16.7 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | pooled p | 240 | 16.7 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | standardised | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  | share | pooled cut | 240 | 16.7 | 0.8 | 4.2 | 0.0 | 10 | 2 |
|  |  |  | pooled p | 240 | 16.7 | 0.8 | 4.2 | 0.0 | 10 | 2 |
|  |  |  | tenth cut | 240 | 16.7 | 2.1 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | tenth p | 240 | 16.7 | 2.1 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | neighbours | 240 | 16.7 | 2.1 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | standardised | 240 | 16.7 | 2.9 | 0.0 | 0.0 | 10 | 3 |
|  | iHH12, density | mean | pooled cut | 240 | 16.7 | 0.8 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | pooled p | 240 | 16.7 | 0.8 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  |  | standardised | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 3 |
|  |  | share | pooled cut | 240 | 16.7 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | pooled p | 240 | 16.7 | 0.4 | 0.0 | 0.0 | 10 | 1 |
|  |  |  | tenth cut | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | tenth p | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | neighbours | 240 | 16.7 | 1.2 | 0.0 | 0.0 | 10 | 2 |
|  |  |  | standardised | 240 | 16.7 | 1.7 | 0.0 | 0.0 | 10 | 3 |

*Table 199. The chicken panel at 2.1 × 10⁻⁸ per bp beside its thinned and its unthinned
null, both of 500 regions of 10 Mb: the number of ranked windows, the 10th,
50th and 90th percentile of their locus count, and the 99th percentile of the
window mean overall, in the sparsest tenth of that set's windows (houki's
first group of locus count) and in its denser half. The last two columns hold
the panel against each null: how many of the panel's windows are beyond that
null's 1% cutoff of the mean, and how many of those lie in the panel's own
sparsest tenth.*

| statistic | set | windows | loci (10th, 50th, 90th) | mean 99th | sparsest tenth | denser half | panel beyond 1% | of those sparsest |
|---|---|---|---|---|---|---|---|---|
| iHS | chicken panel | 1,965 | 430, 1,022, 1,467 | 1.939 | 1.697 | 1.915 | – | – |
|  | thinned null | 49,996 | 481, 981, 1,342 | 1.093 | 2.329 | 0.963 | 209 of 1,965 | 16 |
|  | unthinned null | 50,000 | 926, 975, 1,024 | 0.963 | 0.994 | 0.947 | 336 of 1,965 | 28 |
| nSL | chicken panel | 1,967 | 428, 1,021, 1,467 | 1.741 | 1.774 | 1.570 | – | – |
|  | thinned null | 49,988 | 480, 981, 1,342 | 1.032 | 2.250 | 0.971 | 217 of 1,967 | 31 |
|  | unthinned null | 50,000 | 925, 975, 1,024 | 0.970 | 1.002 | 0.948 | 304 of 1,967 | 38 |
| iHH12 | chicken panel | 1,964 | 431, 1,022, 1,467 | 4.263 | 4.771 | 2.459 | – | – |
|  | thinned null | 49,996 | 482, 982, 1,343 | 3.966 | 91.351 | 0.135 | 33 of 1,964 | 19 |
|  | unthinned null | 50,000 | 928, 976, 1,024 | 0.693 | 0.932 | 0.454 | 452 of 1,964 | 106 |

*Table 200. The two-population null's two tails: the share of held-out windows marked by
the pooled cutoff taken from ten of the 300 regions at the two nominal rates,
overall and in the sparsest and the densest tenth, for each measure of each
statistic and tail, the mean over 40 splits.*

| statistic | nominal | measure | overall, % | sparsest tenth, % | densest tenth, % |
|---|---|---|---|---|---|
| XP-EHH | 1.0% | share | 1.07 | 1.59 | 0.90 |
|  |  | largest | 1.08 | 0.90 | 0.99 |
|  |  | mean | 1.13 | 1.90 | 1.25 |
|  | 0.1% | share | 0.24 | 0.34 | 0.29 |
|  |  | largest | 0.19 | 0.16 | 0.15 |
|  |  | mean | 0.25 | 0.42 | 0.33 |
| XP-EHH, bottom | 1.0% | share | 1.19 | 0.78 | 2.47 |
|  |  | largest | 1.07 | 0.76 | 1.13 |
|  |  | mean | 1.17 | 0.88 | 2.32 |
|  | 0.1% | share | 0.24 | 0.16 | 0.59 |
|  |  | largest | 0.18 | 0.19 | 0.15 |
|  |  | mean | 0.21 | 0.14 | 0.52 |
| XP-nSL | 1.0% | share | 1.12 | 1.61 | 1.30 |
|  |  | largest | 1.13 | 1.05 | 1.13 |
|  |  | mean | 1.12 | 1.84 | 1.51 |
|  | 0.1% | share | 0.23 | 0.28 | 0.36 |
|  |  | largest | 0.20 | 0.20 | 0.17 |
|  |  | mean | 0.25 | 0.37 | 0.41 |
| XP-nSL, bottom | 1.0% | share | 1.16 | 0.86 | 2.17 |
|  |  | largest | 1.00 | 0.52 | 0.91 |
|  |  | mean | 1.15 | 0.90 | 2.23 |
|  | 0.1% | share | 0.24 | 0.11 | 0.56 |
|  |  | largest | 0.17 | 0.13 | 0.12 |
|  |  | mean | 0.21 | 0.10 | 0.47 |
| Rsb | 1.0% | share | 1.10 | 1.70 | 0.87 |
|  |  | largest | 1.16 | 1.35 | 1.01 |
|  |  | mean | 1.05 | 2.00 | 0.82 |
|  | 0.1% | share | 0.23 | 0.40 | 0.18 |
|  |  | largest | 0.21 | 0.24 | 0.20 |
|  |  | mean | 0.23 | 0.49 | 0.17 |
| Rsb, bottom | 1.0% | share | 1.19 | 0.78 | 2.67 |
|  |  | largest | 1.19 | 0.63 | 2.89 |
|  |  | mean | 1.21 | 0.89 | 2.57 |
|  | 0.1% | share | 0.26 | 0.18 | 0.61 |
|  |  | largest | 0.23 | 0.15 | 0.59 |
|  |  | mean | 0.24 | 0.18 | 0.60 |

*Table 201. The unphased case: the median raw measure of the panel and of the null
(the quantity the script's comparison reads) and their ratio, the 1% cutoff of
each measure with its jackknife error, the share of the panel's ranked windows
beyond it, and the rates the pooled cutoff taken from ten of the 100 regions
realises in held-out windows at a nominal 1%, overall and in the sparsest and
densest tenth.*

| statistic | measure | median, panel | median, null | ratio | 1% | panel beyond 1% | held out, % | sparsest, % | densest, % |
|---|---|---|---|---|---|---|---|---|---|
| unphased iHS | share | 0.45256 | 0.51608 | 0.9 | 0.232 ± 0.015 | 2.5% | 1.29 | 1.61 | 3.79 |
|  | largest |  |  |  | 8.09 ± 0.16 | 1.7% | 1.39 | 0.43 | 3.38 |
|  | mean |  |  |  | 1.342 ± 0.046 | 0.8% | 1.11 | 0.86 | 3.73 |
| unphased nSL | share | 0.48871 | 0.57656 | 0.8 | 0.215 ± 0.008 | 2.1% | 1.20 | 1.55 | 3.31 |
|  | largest |  |  |  | 5.62 ± 0.02 | 0.8% | 1.21 | 1.26 | 1.25 |
|  | mean |  |  |  | 1.226 ± 0.023 | 0.8% | 1.15 | 1.41 | 3.51 |

*Table 202. What a threshold that follows the locus count costs or gains in detection,
per set, statistic, score and level: the mean over every scenario of the set,
each weighted equally, of the share of replicates in which the window at the
selected site is above the threshold taken inside ten groups of locus count
("grouped") and over all windows ("pooled"), their difference (pooled less
grouped, in percentage points), the false positive rate of each (FPR) over the
family's neutral windows, and the share of the site's windows in the sparsest
tenth of the neutral windows' locus counts. `mean_abs` is the window's mean,
of \|*z*\| or of *z* for a one-sided statistic. The same per group of sweeps
is in `detection_groups.md` beside the module's other output.*

| set | statistic | score | level | scenarios | replicates | detection grouped, % | pooled, % | difference | FPR grouped, % | FPR pooled, % | site sparsest, % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| unif | iHS | share | 1% | 16 | 300 | 45.1 | 46.8 | +1.7 | 1.01 | 1.00 | 27.6 |
| unif | iHS | share | 5% | 16 | 300 | 55.6 | 57.6 | +1.9 | 4.98 | 5.00 | 27.6 |
| unif | iHS | mean_abs | 1% | 16 | 300 | 45.9 | 48.2 | +2.3 | 1.02 | 1.00 | 27.6 |
| unif | iHS | mean_abs | 5% | 16 | 300 | 57.4 | 59.7 | +2.3 | 5.01 | 5.00 | 27.6 |
| unif | nSL | share | 1% | 16 | 300 | 50.4 | 52.8 | +2.5 | 1.00 | 1.00 | 63.9 |
| unif | nSL | share | 5% | 16 | 300 | 59.8 | 62.2 | +2.4 | 5.00 | 4.99 | 63.9 |
| unif | nSL | mean_abs | 1% | 16 | 300 | 51.3 | 54.0 | +2.6 | 1.01 | 1.00 | 63.9 |
| unif | nSL | mean_abs | 5% | 16 | 300 | 60.9 | 63.7 | +2.7 | 5.01 | 5.00 | 63.9 |
| unif | iHH12 | share | 1% | 16 | 300 | 78.4 | 82.1 | +3.8 | 1.01 | 1.00 | 64.8 |
| unif | iHH12 | share | 5% | 16 | 300 | 87.6 | 90.2 | +2.5 | 5.00 | 5.00 | 64.8 |
| unif | iHH12 | mean_abs | 1% | 16 | 300 | 82.3 | 84.2 | +1.9 | 1.01 | 1.00 | 64.8 |
| unif | iHH12 | mean_abs | 5% | 16 | 300 | 89.0 | 90.4 | +1.4 | 5.01 | 5.00 | 64.8 |
| unif | unphased iHS | share | 1% | 16 | 300 | 30.6 | 30.4 | -0.2 | 0.99 | 1.00 | 68.2 |
| unif | unphased iHS | share | 5% | 16 | 300 | 39.5 | 39.4 | -0.1 | 4.97 | 4.98 | 68.2 |
| unif | unphased iHS | mean_abs | 1% | 16 | 300 | 35.7 | 35.1 | -0.6 | 1.01 | 1.00 | 68.2 |
| unif | unphased iHS | mean_abs | 5% | 16 | 300 | 48.4 | 47.3 | -1.1 | 5.01 | 5.00 | 68.2 |
| unif | unphased nSL | share | 1% | 16 | 300 | 27.4 | 28.9 | +1.4 | 1.00 | 1.00 | 63.9 |
| unif | unphased nSL | share | 5% | 16 | 300 | 35.5 | 36.2 | +0.8 | 4.97 | 4.86 | 63.9 |
| unif | unphased nSL | mean_abs | 1% | 16 | 300 | 32.9 | 35.4 | +2.5 | 1.01 | 1.00 | 63.9 |
| unif | unphased nSL | mean_abs | 5% | 16 | 300 | 44.4 | 45.5 | +1.2 | 5.01 | 5.00 | 63.9 |
| maps | iHS | share | 1% | 8 | 300 | 42.2 | 41.2 | -1.0 | 1.00 | 1.00 | 63.6 |
| maps | iHS | share | 5% | 8 | 300 | 51.0 | 49.1 | -1.9 | 5.00 | 5.00 | 63.6 |
| maps | iHS | mean_abs | 1% | 8 | 300 | 44.5 | 43.8 | -0.7 | 1.01 | 1.00 | 63.6 |
| maps | iHS | mean_abs | 5% | 8 | 300 | 56.0 | 53.7 | -2.3 | 5.01 | 5.00 | 63.6 |
| maps | nSL | share | 1% | 8 | 300 | 39.1 | 38.3 | -0.8 | 1.01 | 1.00 | 63.6 |
| maps | nSL | share | 5% | 8 | 300 | 48.3 | 47.0 | -1.3 | 4.99 | 5.00 | 63.6 |
| maps | nSL | mean_abs | 1% | 8 | 300 | 41.3 | 39.1 | -2.2 | 1.01 | 1.00 | 63.6 |
| maps | nSL | mean_abs | 5% | 8 | 300 | 49.6 | 47.8 | -1.8 | 5.01 | 5.00 | 63.6 |
| maps | iHH12 | share | 1% | 8 | 300 | 2.7 | 0.0 | -2.7 | 0.20 | 0.00 | 63.6 |
| maps | iHH12 | share | 5% | 8 | 300 | 20.8 | 62.0 | +41.2 | 4.51 | 5.00 | 63.6 |
| maps | iHH12 | mean_abs | 1% | 8 | 300 | 41.3 | 47.8 | +6.5 | 1.01 | 1.00 | 63.6 |
| maps | iHH12 | mean_abs | 5% | 8 | 300 | 54.9 | 60.7 | +5.8 | 5.01 | 5.00 | 63.6 |
| big | iHS | share | 1% | 16 | 100 | 59.7 | 59.9 | +0.2 | 1.05 | 0.99 | 24.4 |
| big | iHS | share | 5% | 16 | 100 | 69.8 | 71.2 | +1.4 | 5.05 | 5.01 | 24.4 |
| big | iHS | mean_abs | 1% | 16 | 100 | 59.7 | 60.4 | +0.7 | 1.06 | 1.00 | 24.4 |
| big | iHS | mean_abs | 5% | 16 | 100 | 69.9 | 71.3 | +1.4 | 5.05 | 5.01 | 24.4 |
| big | nSL | share | 1% | 16 | 100 | 54.6 | 57.1 | +2.6 | 1.01 | 1.00 | 65.8 |
| big | nSL | share | 5% | 16 | 100 | 63.8 | 65.9 | +2.1 | 5.03 | 5.00 | 65.8 |
| big | nSL | mean_abs | 1% | 16 | 100 | 56.3 | 58.4 | +2.1 | 1.04 | 1.00 | 65.8 |
| big | nSL | mean_abs | 5% | 16 | 100 | 65.7 | 67.0 | +1.3 | 5.04 | 5.00 | 65.8 |
| big | iHH12 | share | 1% | 16 | 100 | 81.3 | 83.2 | +1.9 | 1.04 | 1.00 | 65.8 |
| big | iHH12 | share | 5% | 16 | 100 | 88.6 | 90.2 | +1.6 | 5.05 | 5.01 | 65.8 |
| big | iHH12 | mean_abs | 1% | 16 | 100 | 84.0 | 85.1 | +1.1 | 1.04 | 1.00 | 65.8 |
| big | iHH12 | mean_abs | 5% | 16 | 100 | 90.2 | 90.8 | +0.6 | 5.06 | 5.01 | 65.8 |
| xp | XP-EHH | share | 1% | 13 | 300 | 74.3 | 74.9 | +0.6 | 1.03 | 1.00 | 53.7 |
| xp | XP-EHH | share | 5% | 13 | 300 | 80.2 | 80.4 | +0.2 | 5.02 | 5.00 | 53.7 |
| xp | XP-EHH | mean_abs | 1% | 13 | 300 | 76.3 | 76.3 | +0.0 | 1.03 | 1.00 | 53.7 |
| xp | XP-EHH | mean_abs | 5% | 13 | 300 | 83.2 | 83.3 | +0.1 | 5.02 | 5.00 | 53.7 |
| xp | iHS | share | 1% | 13 | 300 | 47.3 | 50.8 | +3.5 | 1.03 | 1.00 | 83.5 |
| xp | iHS | share | 5% | 13 | 300 | 59.3 | 62.4 | +3.1 | 4.99 | 5.00 | 83.5 |
| xp | iHS | mean_abs | 1% | 13 | 300 | 51.0 | 55.6 | +4.6 | 1.03 | 1.00 | 83.5 |
| xp | iHS | mean_abs | 5% | 13 | 300 | 63.8 | 66.7 | +3.0 | 5.02 | 5.00 | 83.5 |
| chick | iHS | share | 1% | 66 | 200 | 76.1 | 73.9 | -2.2 | 2.44 | 1.08 | 61.1 |
| chick | iHS | share | 5% | 66 | 200 | 80.5 | 80.0 | -0.5 | 5.85 | 5.05 | 61.1 |
| chick | iHS | mean_abs | 1% | 66 | 200 | 75.9 | 74.2 | -1.7 | 2.48 | 1.08 | 61.1 |
| chick | iHS | mean_abs | 5% | 66 | 200 | 80.6 | 80.0 | -0.6 | 5.89 | 5.05 | 61.1 |
| chick | nSL | share | 1% | 66 | 200 | 70.3 | 68.5 | -1.7 | 2.47 | 1.08 | 59.9 |
| chick | nSL | share | 5% | 66 | 200 | 73.3 | 73.0 | -0.4 | 5.89 | 5.05 | 59.9 |
| chick | nSL | mean_abs | 1% | 66 | 200 | 70.7 | 69.1 | -1.5 | 2.47 | 1.08 | 59.9 |
| chick | nSL | mean_abs | 5% | 66 | 200 | 73.9 | 73.7 | -0.2 | 5.92 | 5.05 | 59.9 |
| chick | iHH12 | share | 1% | 66 | 200 | 76.3 | 74.7 | -1.6 | 2.47 | 1.08 | 64.3 |
| chick | iHH12 | share | 5% | 66 | 200 | 79.9 | 79.1 | -0.8 | 5.98 | 5.05 | 64.3 |
| chick | iHH12 | mean_abs | 1% | 66 | 200 | 79.5 | 76.6 | -3.0 | 2.47 | 1.08 | 64.3 |
| chick | iHH12 | mean_abs | 5% | 66 | 200 | 83.3 | 82.1 | -1.3 | 6.00 | 5.05 | 64.3 |
| chick | unphased iHS | share | 1% | 66 | 200 | 68.3 | 66.5 | -1.7 | 2.39 | 1.08 | 64.3 |
| chick | unphased iHS | share | 5% | 66 | 200 | 72.3 | 70.8 | -1.5 | 5.94 | 5.05 | 64.3 |
| chick | unphased iHS | mean_abs | 1% | 66 | 200 | 69.6 | 67.7 | -1.9 | 2.49 | 1.08 | 64.3 |
| chick | unphased iHS | mean_abs | 5% | 66 | 200 | 74.6 | 73.3 | -1.3 | 6.01 | 5.05 | 64.3 |
| chick | unphased nSL | share | 1% | 66 | 200 | 69.3 | 67.5 | -1.8 | 2.41 | 1.08 | 62.7 |
| chick | unphased nSL | share | 5% | 66 | 200 | 73.2 | 72.1 | -1.1 | 5.92 | 5.05 | 62.7 |
| chick | unphased nSL | mean_abs | 1% | 66 | 200 | 72.0 | 69.8 | -2.2 | 2.48 | 1.08 | 62.7 |
| chick | unphased nSL | mean_abs | 5% | 66 | 200 | 77.0 | 75.8 | -1.2 | 5.98 | 5.05 | 62.7 |
| chickxp | XP-EHH | share | 1% | 60 | 200 | 67.3 | 66.1 | -1.2 | 2.89 | 1.09 | 74.6 |
| chickxp | XP-EHH | share | 5% | 60 | 200 | 71.1 | 70.5 | -0.6 | 5.94 | 5.07 | 74.6 |
| chickxp | XP-EHH | mean_abs | 1% | 60 | 200 | 60.1 | 58.1 | -2.0 | 2.89 | 1.09 | 74.6 |
| chickxp | XP-EHH | mean_abs | 5% | 60 | 200 | 63.9 | 63.2 | -0.7 | 5.94 | 5.07 | 74.6 |
| chickxp | XP-nSL | share | 1% | 60 | 200 | 66.6 | 65.1 | -1.5 | 2.89 | 1.09 | 74.6 |
| chickxp | XP-nSL | share | 5% | 60 | 200 | 70.7 | 70.3 | -0.4 | 5.91 | 5.07 | 74.6 |
| chickxp | XP-nSL | mean_abs | 1% | 60 | 200 | 59.7 | 57.7 | -1.9 | 2.89 | 1.09 | 74.6 |
| chickxp | XP-nSL | mean_abs | 5% | 60 | 200 | 63.9 | 63.2 | -0.7 | 5.94 | 5.07 | 74.6 |
| chickxp | Rsb | share | 1% | 60 | 200 | 69.8 | 67.4 | -2.5 | 2.91 | 1.09 | 74.3 |
| chickxp | Rsb | share | 5% | 60 | 200 | 74.0 | 73.0 | -0.9 | 5.91 | 5.07 | 74.3 |
| chickxp | Rsb | mean_abs | 1% | 60 | 200 | 58.7 | 56.7 | -2.0 | 2.91 | 1.09 | 74.3 |
| chickxp | Rsb | mean_abs | 5% | 60 | 200 | 63.1 | 62.2 | -0.9 | 5.91 | 5.07 | 74.3 |

*Table 203. The whole YRI genome against the null of chromosome 22 (500 regions, base
pairs, thinned), by the window's mean at a nominal 1%: the genome's ranked
windows, the share of them whose locus count is below the 1st and above the
99th percentile of the null's, the share each rule marks overall and in each
of the genome's own ten groups of locus count (`t0` the sparsest, `t9` the
densest), and how many of the windows strictly above the 0.99 quantile of the
mean inside their own group ("rank 1") the rule marks.*

| statistic | windows | below, % | above, % | rule | marked, % | t0 | t1 | t2 | t3 | t4 | t5 | t6 | t7 | t8 | t9 | rank 1 marked |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| iHS | 27,160 | 0.4 | 11.8 | pooled cut | 2.81 | 16.70 | 2.61 | 1.56 | 1.13 | 1.28 | 0.86 | 0.73 | 0.60 | 0.66 | 1.85 | 244 of 277 |
|  |  |  |  | pooled p | 2.81 | 16.70 | 2.61 | 1.56 | 1.13 | 1.28 | 0.86 | 0.73 | 0.60 | 0.66 | 1.85 | 244 of 277 |
|  |  |  |  | tenth cut | 2.34 | 10.01 | 2.32 | 2.19 | 1.65 | 1.50 | 1.24 | 0.98 | 0.82 | 0.66 | 1.96 | 259 of 277 |
|  |  |  |  | tenth p | 2.32 | 9.90 | 2.25 | 2.19 | 1.61 | 1.50 | 1.20 | 0.98 | 0.82 | 0.66 | 1.96 | 259 of 277 |
|  |  |  |  | neighbours | 2.46 | 11.22 | 2.72 | 1.97 | 1.43 | 1.50 | 1.16 | 1.02 | 0.82 | 0.66 | 1.96 | 262 of 277 |
|  |  |  |  | standardised | 2.48 | 11.00 | 2.86 | 1.93 | 1.65 | 1.46 | 1.24 | 1.02 | 0.82 | 0.77 | 1.96 | 263 of 277 |
| nSL | 27,112 | 0.6 | 10.0 | pooled cut | 3.67 | 17.21 | 4.85 | 2.79 | 2.19 | 1.76 | 1.64 | 1.58 | 1.21 | 1.43 | 1.92 | 277 of 277 |
|  |  |  |  | pooled p | 3.66 | 17.21 | 4.85 | 2.79 | 2.19 | 1.76 | 1.60 | 1.58 | 1.21 | 1.43 | 1.92 | 277 of 277 |
|  |  |  |  | tenth cut | 3.32 | 13.94 | 3.33 | 2.54 | 2.46 | 1.76 | 2.00 | 1.99 | 1.57 | 1.50 | 2.07 | 277 of 277 |
|  |  |  |  | tenth p | 3.26 | 13.91 | 3.29 | 2.39 | 2.38 | 1.76 | 1.96 | 1.99 | 1.43 | 1.43 | 2.03 | 277 of 277 |
|  |  |  |  | neighbours | 3.33 | 13.91 | 3.52 | 2.86 | 2.38 | 1.80 | 1.93 | 1.73 | 1.68 | 1.43 | 2.03 | 277 of 277 |
|  |  |  |  | standardised | 3.20 | 11.63 | 3.96 | 2.79 | 2.38 | 1.76 | 2.15 | 1.88 | 1.50 | 1.65 | 2.22 | 277 of 277 |
| iHH12 | 27,167 | 0.7 | 10.0 | pooled cut | 2.04 | 14.65 | 3.02 | 1.04 | 0.55 | 0.15 | 0.30 | 0.29 | 0.04 | 0.11 | 0.00 | 123 of 278 |
|  |  |  |  | pooled p | 2.03 | 14.58 | 3.02 | 1.04 | 0.55 | 0.15 | 0.30 | 0.29 | 0.04 | 0.11 | 0.00 | 123 of 278 |
|  |  |  |  | tenth cut | 1.02 | 6.98 | 0.63 | 0.52 | 0.47 | 0.18 | 0.53 | 0.51 | 0.07 | 0.18 | 0.04 | 113 of 278 |
|  |  |  |  | tenth p | 0.98 | 6.62 | 0.55 | 0.52 | 0.44 | 0.18 | 0.53 | 0.51 | 0.07 | 0.18 | 0.04 | 110 of 278 |
|  |  |  |  | neighbours | 1.02 | 6.62 | 0.74 | 0.78 | 0.44 | 0.18 | 0.53 | 0.51 | 0.07 | 0.18 | 0.04 | 121 of 278 |
|  |  |  |  | standardised | 0.97 | 5.42 | 1.47 | 0.74 | 0.44 | 0.18 | 0.60 | 0.51 | 0.07 | 0.15 | 0.04 | 130 of 278 |
| iHH12, density | 27,167 | 0.7 | 10.0 | pooled cut | 1.31 | 7.16 | 2.36 | 1.04 | 0.55 | 0.40 | 0.49 | 0.40 | 0.15 | 0.26 | 0.15 | 149 of 278 |
|  |  |  |  | pooled p | 1.30 | 7.09 | 2.36 | 1.04 | 0.55 | 0.40 | 0.49 | 0.40 | 0.15 | 0.26 | 0.15 | 149 of 278 |
|  |  |  |  | tenth cut | 1.14 | 6.18 | 1.66 | 0.85 | 0.51 | 0.44 | 0.64 | 0.47 | 0.19 | 0.18 | 0.15 | 149 of 278 |
|  |  |  |  | tenth p | 1.12 | 6.18 | 1.62 | 0.85 | 0.51 | 0.40 | 0.60 | 0.44 | 0.19 | 0.18 | 0.15 | 146 of 278 |
|  |  |  |  | neighbours | 1.12 | 6.18 | 1.66 | 0.92 | 0.47 | 0.40 | 0.53 | 0.47 | 0.15 | 0.18 | 0.15 | 145 of 278 |
|  |  |  |  | standardised | 1.23 | 6.40 | 2.21 | 1.04 | 0.51 | 0.37 | 0.68 | 0.51 | 0.15 | 0.18 | 0.11 | 152 of 278 |

**Findings.**

- **One pooled cutoff holds the level and never both ends.** For the mean
  its overall rate is within 0.8 to 1.25% from 10, 20 or 50 regions on in
  every single-population condition, and it holds both ends at no K in
  fifteen of the sixteen, and for the share in none (Tables 193 to 195).
  From 200
  regions the sparsest tenth of the held-out windows exceeds the mean's
  cutoff at 1.97% (iHS) and 2.32% (nSL) on the unthinned chicken null, at
  5.85% for its iHH12, at 2.20 to 5.77% for iHS and nSL of the two YRI
  nulls and up to 8.09% for their iHH12, and at 8.54 to 10.16% on the thinned
  chicken null, where 10% is every exceedance there is. The densest tenth
  exceeds it at 0.00 to 0.85%. The exception is iHH12 with `--density-norm`
  on the YRI null in base pairs (1.29% and 1.22%). The pooled `p` realises
  the pooled cutoff's overall rate to within 0.26 points at ten regions and
  0.01 at 200.
- **A `p` inside the window's own tenth of locus count works for the mean
  from 20 to 50 regions on three of the four nulls and from 100 on the
  thinned chicken null.** From 200 regions it realises 0.97 to 1.02% overall,
  0.95 to 1.24% in the sparsest tenth and 0.91 to 1.07% in the densest, on
  all sixteen conditions. It cannot mark a window before a tenth holds 99
  training windows, since its smallest value is one over the group's size
  plus one: at ten regions it marks 0.03 to 0.15% on the YRI nulls, whose
  regions give about 86 ranked windows each, and 0.62 to 0.64% on the
  unthinned chicken null, whose regions give 100.
- **On the thinned chicken null the sparse windows of a region go
  together.** There the `p` inside a tenth realises 3.62 to 5.73% in the
  sparsest tenth from ten regions and 1.93 to 2.51% from fifty, and 1.23 to
  1.35% overall from ten. A `p` of this form cannot exceed its nominal rate
  on average over windows that could be exchanged between the training and
  the test regions, so the sparse windows of one region are more alike than
  those of two. The thinning carries the panel's stretches without markers
  into every region (Section 3.40), and how extreme the windows over such a
  stretch are differs from region to region.
- **A cutoff inside each tenth needs 50 to 100 regions,** more than the `p`
  inside it. At ten regions it realises 1.88 to 2.67% overall, as Section
  3.50 found, and that excess is the quantile's: at a hundred windows the 99%
  quantile lies just under the largest, where the `p` asks a window to exceed
  all of them.
- **The tenth centred on the window ("neighbours") gains ten regions where
  the pool holds exactly a thousand windows** and nothing else. It works
  from 10 regions on the unthinned chicken null and from 50 on the YRI
  nulls, as the `p` inside a fixed tenth, and from 50 to 200 on the thinned
  chicken null, where its overall rate for plain iHH12 is 0.82% at 200.
- **Standardising the measure by its locus count works from 10 to 50 regions
  where the dependence is smooth and at no K on the thinned chicken null.**
  For the mean it works from 10 or 20 regions for iHS and nSL on three nulls
  and from 20 to 50 for iHH12 on two of them. For iHH12 on the YRI null
  scored on the map it works from 50 with `--density-norm` and only from 200
  without (1.95% in the sparsest tenth), and on the thinned chicken null it leaves 2.60 to 3.83% in the
  sparsest tenth from 200 regions for all four conditions. It is the only
  rule following the locus count that realises a rate near 0.1% from 50
  regions (0.101 to 0.154% overall on the three other nulls, Table 197), and
  on the thinned chicken null its sparsest tenth is then at 1.38 to 2.06%.
- **No rule works for iHH12's share where it saturates.** The share's 1%
  cutoff is 1.000 on the YRI null in base pairs and 0.704 on the thinned
  chicken null (Table 192), and on five conditions (iHH12 in both
  normalisations on those two nulls, and plain iHH12 on the YRI null scored
  on the map) no rule holds the level and both ends at any K. For iHS and
  nSL the share behaves as the mean does.
- **By the rule fixed beforehand no rule works,** because of those five
  conditions of the share. For the mean alone, the `p` inside a tenth and
  the cutoff inside a tenth work on all sixteen conditions from 100 regions,
  which is 1 Gb of simulated sequence, the neighbours from 200, and the
  standardised measure on twelve of the sixteen. Without the thinned chicken
  null the `p` inside a tenth works from 50 regions.
- **Following the locus count costs no stability from 50 regions on.** Over
  the splits, the overall rate of the `p` inside a tenth has a standard
  deviation of 0.20 points at 50 regions and 0.10 at 200, against 0.23 and
  0.13 for the pooled cutoff (medians over the sixteen conditions, Table
  196). Its 0.28 at ten regions is that of a rule that marks almost nothing
  on half of the nulls.
- **At 0.1% a `p` inside a tenth needs 999 windows a tenth.** It marks
  nothing before 100 chicken regions or 200 human ones, and from 200 regions
  it realises 0.052 to 0.087% overall on the sixteen conditions (Table 197).
  The pooled cutoff realises 0.106 to 0.122% overall from 200 regions and
  0.19 to 1.20% in the sparsest tenth.
- **An unthinned null does not hold the panel's locus counts, and a thinned
  one holds most of them.** Of the chicken panel's ranked windows 81.2 to
  83.1% have a locus count outside the 1st to 99th percentile of the
  unthinned null's, 7.0 to 7.1% outside the thinned null's, and of the YRI
  panel's 16.7 to 18.1% outside its thinned nulls' (Table 198). Outside
  that range a rule that follows the locus count holds a window against the
  null's nearest group, not against windows of its own count.
- **Against the thinned chicken null, following the locus count moves the
  marks from the panel's sparse windows to its dense ones and raises their
  number.** By the mean the pooled `p` marks 10.6% of the panel's windows
  for iHS, 11.0% for nSL, 1.7% for iHH12 and 3.5% for iHH12 with
  `--density-norm`, and the `p` inside a tenth 15.3%, 13.5%, 27.0% and
  20.5%. In the panel's sparsest tenth the pooled `p` marks 3.6 to 15.7% and
  the `p` inside a tenth 0.0 to 0.5%, in its densest 0.0 to 7.1% against 9.7
  to 15.3%. The null's sparse windows are far more extreme than its dense
  ones and the panel's are not (Table 199: the 99th percentile of iHS's mean
  is 2.329 in the null's sparsest tenth and 0.963 in its denser half, 1.697
  and 1.915 in the panel, and for iHH12 91.351 and 0.135 against 4.771 and
  2.459). So the pooled cutoff is set by windows the panel has no like of,
  and held against null windows of their own count the panel's dense windows
  are beyond the null in a tenth of the cases and more. Neither count is a
  calibrated one: this null does not fit this panel (Section 3.40).
- **On the YRI panel the rules cannot be told apart.** It has 240 ranked
  windows, and every rule marks one to four of them by the mean (0.4 to
  1.7%).
- **On the whole YRI genome a rule that follows the locus count marks fewer
  windows than the pooled cutoff, and the sparsest tenth still about four
  times as often as any other tenth, or more.** By the mean the pooled `p` marks 2.81% of
  the genome's windows for iHS, 3.66% for nSL, 2.03% for iHH12 and 1.30% for
  iHH12 with `--density-norm`, and the `p` inside a tenth 2.32%, 3.26%, 0.98%
  and 1.12% (Table 203). In the genome's sparsest tenth the pooled `p` marks
  16.70%, 17.21%, 14.65% and 7.16% and the `p` inside a tenth 9.90%, 13.91%,
  6.62% and 6.18%, where the other nine tenths are at 0.66 to 2.25% (iHS),
  1.43 to 3.29% (nSL), 0.04 to 0.55% (iHH12) and 0.15 to 1.62%. That tenth
  is not beyond what the null holds: 0.4 to 0.7% of the genome's windows are
  below the 1st percentile of the null's locus counts, and the 10.0 to 11.8%
  outside its range are above the 99th, in the densest tenth. So the
  genome's sparse windows are more extreme than neutral windows of the same
  locus count under this null, by every rule. Whether they are swept, lie
  where the genome recombines less than chromosome 22's map lets the null,
  or are sparse for a reason the thinning does not carry, is not told apart
  here. Of the windows houki ranks 1 by the mean, the pooled `p` marks 244 of
  277 (iHS), all 277 (nSL), 123 of 278 (iHH12) and 149 of 278, and the `p`
  inside a tenth 259, 277, 110 and 146.
- **Table 183 holds on 500 regions, and its count of marked windows was
  within the noise of ten.** The thinned null has the panel's locus counts
  (10th, 50th and 90th percentile 481, 981 and 1,342 against 430, 1,022 and
  1,467, unthinned 926, 975 and 1,024). The mean's 1% cutoff of iHS is
  1.093 ± 0.026 from the 500 thinned regions, where Table 175 has 1.437 ±
  0.463 from ten, and it marks 209 of the panel's 1,965 windows where the
  ten regions' marked 97. The unthinned null marks 336.
- **The two tails of a two-population statistic hold the level from ten
  regions and overshoot at opposite ends of the locus count.** Held out
  from ten of 300 regions, the pooled cutoff of the mean and of the share
  realises 1.05 to 1.13% in the top tail of XP-EHH, XP-nSL and Rsb and 1.15
  to 1.21% in the bottom tail, and that of the largest score 1.00 to 1.19%
  (Table 200). The top tail's sparsest tenth exceeds it at 1.59 to 2.00% and
  the bottom tail's densest at 2.17 to 2.67%. At a nominal 0.1% the rates
  are 0.17 to 0.26%. The `p` inside a tenth works for all six conditions
  from 10 to 50 regions, and the pooled cutoff for the three top tails and
  for no bottom tail (Table 195).
- **The unphased null fits its panel, and there the densest tenth
  overshoots.** The panel's median raw measure is 0.9 (iHS) and 0.8 (nSL)
  times the null's (Table 201). Held out from ten of 100 regions the pooled
  cutoff realises 1.11 to 1.39%, with 3.31 to 3.79% in the densest tenth for
  the share and the mean and 0.86 to 1.61% in the sparsest. The panel has
  0.8 to 2.5% of its 240 windows beyond the cutoffs. The `p` inside a tenth
  works from 10 (iHS) and 20 (nSL) regions.
- **In detection a threshold inside ten groups of locus count costs up to 3
  points against a pooled one where the rate is uniform, up to 6.5 for single
  statistics elsewhere, gains up to 2 for others, and costs nothing that can
  be measured on the chicken history.** By the mean at the top 1%, where
  both thresholds realise 1.00 to 1.06%, the pooled one detects more for
  iHS, nSL and iHH12 on the uniform-rate sets (+0.7 to +2.6 points), for
  iHH12 where the rate varies (+6.5) and for iHS within the swept population
  of the two-population models (+4.6). It detects as much for XP-EHH (+0.0)
  and less for iHS and nSL where the rate varies (−0.7 and −2.2) and for
  unphased iHS (−0.6) (Table 202). The window at the selected site is in
  the sparsest tenth of the neutral windows in 24 to 28% of the replicates
  for iHS on the single-population sets and in 54 to 84% for every other
  row, so most of these windows are held against the sparse neutral windows
  under one threshold and against all of them under the other. On the
  chicken sets a family has about 500 to 1,000 neutral windows, the grouped
  threshold realises 2.47 to 2.91% at a nominal 1% and 5.89 to 6.01% at 5%
  against 1.08 to 1.09% and 5.05 to 5.07%, and it detects 0.2 to 1.3 points more at
  the 5% level, which that excess of its rate can account for.
- **What was not run.** No rule was held against windows that are known to
  be neutral on a real genome, since none are known, so nothing here says
  that a rule which works on a null also works on its panel. The genome was
  held against a null of one chromosome's map and marker spacing, not
  against one drawn from every chromosome's. The groups of
  locus count were ten throughout, and the neighbours a tenth of the pool.
  The standardised measure was tried with one form, medians and upper
  spreads in twenty groups. The nulls are of two profiles, one rate class of
  the chicken and one human chromosome. The detection sets have an even
  marker density, so what a density that varies for other reasons than
  ancestry does to either threshold is not in them. A `p` inside a tenth
  was not built into `scripts/simnull.py`. The two chicken nulls cannot be
  rebuilt to the digit: msprime's SMCK model, the script's `fast` one,
  follows the order in which a split's demes are listed, and for a model
  loaded from demes that order came from Python's hash order when they were
  made. A rebuild is another draw of the same null. The human profile has
  no such split.

### 3.53 Genotyping arrays

Each replicate was scanned with all of its sites and with subsets like those
of a genotyping array. An array holds sites whose minor allele has a
frequency of 0.05 or more among 48 discovery haplotypes. With one population
these are 48 further haplotypes of the same population, simulated beside the
sample and not scanned. With two populations they are the first 48
haplotypes of the reference population, which had no sweep and is itself
scanned, as the reference of XP-EHH, XP-nSL and Rsb. An array's sites are
any of the eligible ones (random), the one nearest to the middle of each bin
of equal length (even), or the one a bin whose minor allele is the most
frequent (common). The densities are 600, 250, 60, 20 and 10 sites per Mb,
on a chicken genome of 1.05 Gb about 630,000, 260,000, 63,000, 21,000 and
10,500 sites. Even and common sites take at most one site a bin, so a bin
with no eligible site leaves the array sparser than asked: at 600 bins per
Mb, 1.7 kb apart, both reach 511 sites per Mb and at 250 bins 245, while
random sites, drawn from the whole region, reach the density asked for
(Table 204). Every array was scanned with houki's defaults and with settings
fitted to its spacing *d*, 1 Mb divided by the density: `--gap-scale` 5*d*,
at least 20 kb, `--max-gap` 20*d*, at least 200 kb, and `--max-extend-nsl`
the number of sites in 1 Mb, at most 100. From 250 sites per Mb upwards the
two are the same. Scores were normalised, and thresholds taken, from neutral
replicates with the same array and settings. Two scores are read over the
loci within 250 kb of the site, from their |z|, one-sided for iHH12, XP-EHH,
XP-nSL and Rsb: the share of those loci with a value of 2 or more, which is
0 for a replicate with no locus there, and the mean of the values, which a
replicate with no locus there does not have.

*Table 204. Sites and scored loci of the arrays, mean of the four neutral
panels of one population; the two-population panels are not in it. "Loci
near" is the number of loci of unphased iHS within 250 kb of the centre. The
other columns are the share of the sites, in %, that get a score.*

| sites | settings | sites per Mb | loci near | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|---|---|
| all | default | 3153 | 701 | 46 | 46 | 46 | 46 | 46 |
| random 600 | default | 600 | 274 | 91 | 91 | 91 | 91 | 91 |
| random 250 | default | 250 | 114 | 91 | 91 | 91 | 91 | 91 |
| random 60 | default | 60 | 27 | 91 | 89 | 91 | 91 | 91 |
| random 60 | fitted | 60 | 27 | 91 | 91 | 91 | 91 | 91 |
| random 20 | default | 20 | 6 | 44 | 0 | 53 | 63 | 25 |
| random 20 | fitted | 20 | 9 | 91 | 91 | 91 | 91 | 91 |
| random 10 | default | 10 | 0 | 2 | 0 | 3 | 10 | 0 |
| random 10 | fitted | 10 | 5 | 91 | 91 | 91 | 91 | 91 |
| even 600 | default | 511 | 232 | 91 | 91 | 91 | 91 | 91 |
| even 250 | default | 245 | 111 | 91 | 91 | 91 | 91 | 91 |
| even 60 | default | 60 | 27 | 90 | 90 | 90 | 90 | 90 |
| even 60 | fitted | 60 | 27 | 90 | 90 | 90 | 90 | 90 |
| even 20 | default | 20 | 9 | 89 | 0 | 89 | 90 | 72 |
| even 20 | fitted | 20 | 9 | 90 | 90 | 90 | 90 | 90 |
| even 10 | default | 10 | 2 | 34 | 0 | 37 | 49 | 14 |
| even 10 | fitted | 10 | 5 | 90 | 90 | 90 | 90 | 90 |
| common 600 | default | 511 | 245 | 96 | 96 | 96 | 96 | 96 |
| common 250 | default | 245 | 121 | 98 | 98 | 98 | 98 | 98 |
| common 60 | default | 60 | 30 | 100 | 100 | 100 | 100 | 100 |
| common 60 | fitted | 60 | 30 | 100 | 100 | 100 | 100 | 100 |
| common 20 | default | 20 | 10 | 100 | 0 | 100 | 100 | 83 |
| common 20 | fitted | 20 | 10 | 100 | 100 | 100 | 100 | 100 |
| common 10 | default | 10 | 5 | 100 | 0 | 100 | 100 | 82 |
| common 10 | fitted | 10 | 5 | 100 | 100 | 100 | 100 | 100 |

*Table 205. Power at 1% FPR on arrays, one population, 100 / 1,000
haplotypes, mean over the sixteen sweeps and over constant size and the
bottleneck. Score: the share of loci with |z| ≥ 2.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| all | default | 0.58/0.73 | 0.63/0.68 | 0.81/0.87 | 0.40/0.66 | 0.39/0.64 |
| random 600 | default | 0.58/0.70 | 0.59/0.66 | 0.80/0.84 | 0.39/0.62 | 0.39/0.62 |
| random 250 | default | 0.54/0.69 | 0.55/0.65 | 0.74/0.76 | 0.36/0.55 | 0.36/0.58 |
| random 60 | default | 0.35/0.44 | 0.34/0.43 | 0.36/0.40 | 0.19/0.30 | 0.20/0.32 |
| random 60 | fitted | 0.40/0.49 | 0.40/0.50 | 0.42/0.45 | 0.20/0.34 | 0.23/0.36 |
| random 20 | default | 0.05/0.06 | 0.00/0.00 | 0.03/0.04 | 0.02/0.04 | 0.02/0.01 |
| random 20 | fitted | 0.18/0.24 | 0.20/0.27 | 0.00/0.00 | 0.05/0.14 | 0.07/0.18 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.00/0.01 | 0.00/0.00 |
| random 10 | fitted | 0.06/0.10 | 0.04/0.14 | 0.00/0.00 | 0.02/0.05 | 0.03/0.06 |
| even 600 | default | 0.59/0.71 | 0.59/0.68 | 0.83/0.87 | 0.42/0.67 | 0.41/0.65 |
| even 250 | default | 0.57/0.73 | 0.57/0.69 | 0.81/0.84 | 0.43/0.63 | 0.41/0.65 |
| even 60 | default | 0.49/0.62 | 0.45/0.59 | 0.52/0.55 | 0.33/0.45 | 0.33/0.46 |
| even 60 | fitted | 0.51/0.61 | 0.48/0.60 | 0.50/0.54 | 0.33/0.45 | 0.32/0.46 |
| even 20 | default | 0.27/0.34 | 0.00/0.00 | 0.17/0.21 | 0.11/0.23 | 0.12/0.13 |
| even 20 | fitted | 0.27/0.34 | 0.26/0.34 | 0.18/0.20 | 0.12/0.23 | 0.13/0.23 |
| even 10 | default | 0.06/0.08 | 0.00/0.00 | 0.03/0.03 | 0.02/0.04 | 0.02/0.01 |
| even 10 | fitted | 0.10/0.18 | 0.11/0.18 | 0.00/0.00 | 0.03/0.08 | 0.03/0.08 |
| common 600 | default | 0.56/0.68 | 0.58/0.66 | 0.81/0.87 | 0.47/0.67 | 0.44/0.65 |
| common 250 | default | 0.56/0.67 | 0.56/0.67 | 0.82/0.86 | 0.49/0.65 | 0.46/0.65 |
| common 60 | default | 0.49/0.62 | 0.45/0.63 | 0.77/0.80 | 0.43/0.50 | 0.39/0.51 |
| common 60 | fitted | 0.50/0.63 | 0.48/0.63 | 0.78/0.80 | 0.43/0.51 | 0.42/0.51 |
| common 20 | default | 0.40/0.49 | 0.00/0.00 | 0.64/0.68 | 0.33/0.37 | 0.29/0.24 |
| common 20 | fitted | 0.41/0.50 | 0.39/0.49 | 0.62/0.66 | 0.35/0.37 | 0.31/0.37 |
| common 10 | default | 0.21/0.29 | 0.00/0.00 | 0.47/0.53 | 0.12/0.21 | 0.09/0.10 |
| common 10 | fitted | 0.22/0.29 | 0.21/0.26 | 0.46/0.51 | 0.13/0.22 | 0.11/0.22 |

*Table 206. The same with two populations, mean over the seven sweeps in the
first. iHS, nSL and iHH12 are those of the first population.*

| sites | settings | iHS | nSL | iHH12 | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|---|---|---|
| all | default | 0.64/0.78 | 0.75/0.76 | 0.79/0.80 | 0.80/0.80 | 0.79/0.79 | 0.81/0.82 |
| random 600 | default | 0.58/0.67 | 0.57/0.62 | 0.66/0.71 | 0.77/0.78 | 0.76/0.77 | 0.77/0.79 |
| random 250 | default | 0.48/0.57 | 0.46/0.55 | 0.62/0.63 | 0.73/0.74 | 0.73/0.74 | 0.75/0.76 |
| random 60 | default | 0.17/0.22 | 0.00/0.00 | 0.22/0.20 | 0.58/0.59 | 0.59/0.58 | 0.62/0.62 |
| random 60 | fitted | 0.30/0.38 | 0.28/0.35 | 0.35/0.39 | 0.60/0.58 | 0.59/0.59 | 0.62/0.60 |
| random 20 | default | 0.01/0.02 | 0.00/0.00 | 0.01/0.02 | 0.24/0.25 | 0.23/0.23 | 0.22/0.22 |
| random 20 | fitted | 0.11/0.14 | 0.09/0.13 | 0.00/0.00 | 0.40/0.34 | 0.41/0.36 | 0.40/0.37 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.01/0.02 | 0.01/0.02 | 0.01/0.01 |
| random 10 | fitted | 0.03/0.06 | 0.02/0.03 | 0.00/0.00 | 0.25/0.27 | 0.24/0.27 | 0.22/0.23 |
| even 600 | default | 0.58/0.69 | 0.59/0.68 | 0.69/0.70 | 0.77/0.77 | 0.76/0.78 | 0.79/0.80 |
| even 250 | default | 0.53/0.65 | 0.49/0.64 | 0.65/0.65 | 0.72/0.75 | 0.72/0.75 | 0.77/0.78 |
| even 60 | default | 0.23/0.28 | 0.00/0.00 | 0.28/0.25 | 0.61/0.60 | 0.61/0.60 | 0.60/0.64 |
| even 60 | fitted | 0.35/0.40 | 0.32/0.41 | 0.49/0.46 | 0.61/0.60 | 0.61/0.60 | 0.60/0.64 |
| even 20 | default | 0.02/0.02 | 0.00/0.00 | 0.03/0.02 | 0.40/0.38 | 0.40/0.38 | 0.39/0.40 |
| even 20 | fitted | 0.09/0.17 | 0.09/0.13 | 0.00/0.00 | 0.40/0.38 | 0.40/0.38 | 0.39/0.40 |
| even 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.23/0.29 | 0.24/0.30 | 0.24/0.30 |
| even 10 | fitted | 0.01/0.04 | 0.02/0.04 | 0.00/0.00 | 0.23/0.29 | 0.23/0.29 | 0.24/0.30 |
| common 600 | default | 0.59/0.71 | 0.62/0.68 | 0.70/0.73 | 0.77/0.78 | 0.77/0.78 | 0.79/0.80 |
| common 250 | default | 0.55/0.67 | 0.54/0.61 | 0.70/0.70 | 0.77/0.78 | 0.77/0.78 | 0.79/0.80 |
| common 60 | default | 0.32/0.44 | 0.20/0.37 | 0.50/0.51 | 0.68/0.70 | 0.68/0.70 | 0.74/0.73 |
| common 60 | fitted | 0.46/0.62 | 0.41/0.57 | 0.67/0.68 | 0.67/0.70 | 0.67/0.70 | 0.74/0.74 |
| common 20 | default | 0.07/0.11 | 0.00/0.00 | 0.22/0.23 | 0.58/0.54 | 0.57/0.54 | 0.57/0.59 |
| common 20 | fitted | 0.16/0.31 | 0.22/0.33 | 0.59/0.55 | 0.58/0.54 | 0.58/0.54 | 0.56/0.59 |
| common 10 | default | 0.01/0.02 | 0.00/0.00 | 0.06/0.05 | 0.43/0.43 | 0.43/0.44 | 0.42/0.44 |
| common 10 | fitted | 0.08/0.16 | 0.11/0.17 | 0.41/0.00 | 0.43/0.43 | 0.43/0.43 | 0.42/0.44 |

*Table 207. As Table 205, sparse arrays, with the mean of |z| (iHH12: of z)
as the score.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| all | default | 0.60/0.72 | 0.64/0.68 | 0.84/0.89 | 0.44/0.69 | 0.47/0.66 |
| random 60 | default | 0.39/0.46 | 0.36/0.44 | 0.38/0.41 | 0.23/0.34 | 0.25/0.38 |
| random 60 | fitted | 0.44/0.52 | 0.43/0.52 | 0.44/0.46 | 0.24/0.39 | 0.28/0.42 |
| random 20 | default | 0.05/0.07 | 0.00/0.00 | 0.03/0.04 | 0.03/0.05 | 0.02/0.01 |
| random 20 | fitted | 0.21/0.28 | 0.23/0.30 | 0.14/0.18 | 0.07/0.18 | 0.10/0.20 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.01/0.01 | 0.01/0.01 | 0.00/0.00 |
| random 10 | fitted | 0.08/0.13 | 0.08/0.15 | 0.04/0.05 | 0.02/0.09 | 0.03/0.09 |
| even 60 | default | 0.52/0.65 | 0.47/0.64 | 0.55/0.57 | 0.35/0.52 | 0.36/0.52 |
| even 60 | fitted | 0.53/0.66 | 0.50/0.64 | 0.52/0.56 | 0.36/0.52 | 0.37/0.52 |
| even 20 | default | 0.30/0.39 | 0.00/0.00 | 0.19/0.22 | 0.13/0.27 | 0.14/0.16 |
| even 20 | fitted | 0.32/0.41 | 0.32/0.40 | 0.19/0.23 | 0.14/0.27 | 0.15/0.28 |
| even 10 | default | 0.06/0.10 | 0.00/0.00 | 0.03/0.03 | 0.02/0.06 | 0.02/0.02 |
| even 10 | fitted | 0.15/0.23 | 0.14/0.22 | 0.05/0.05 | 0.03/0.13 | 0.03/0.13 |
| common 60 | default | 0.52/0.64 | 0.46/0.64 | 0.79/0.82 | 0.52/0.63 | 0.48/0.61 |
| common 60 | fitted | 0.52/0.64 | 0.49/0.64 | 0.79/0.83 | 0.53/0.63 | 0.49/0.61 |
| common 20 | default | 0.43/0.53 | 0.00/0.00 | 0.66/0.71 | 0.37/0.47 | 0.34/0.31 |
| common 20 | fitted | 0.44/0.54 | 0.43/0.53 | 0.66/0.70 | 0.38/0.48 | 0.37/0.46 |
| common 10 | default | 0.28/0.37 | 0.00/0.00 | 0.48/0.55 | 0.19/0.25 | 0.16/0.14 |
| common 10 | fitted | 0.30/0.39 | 0.29/0.38 | 0.49/0.54 | 0.21/0.26 | 0.20/0.24 |

*Table 208. As Table 206, mean over the same seven sweeps, sparse arrays,
with the mean as the score.*

| sites | settings | iHS | nSL | iHH12 | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|---|---|---|
| all | default | 0.66/0.78 | 0.74/0.77 | 0.80/0.82 | 0.78/0.79 | 0.78/0.78 | 0.79/0.80 |
| random 60 | default | 0.19/0.26 | 0.00/0.00 | 0.23/0.24 | 0.59/0.60 | 0.60/0.59 | 0.62/0.62 |
| random 60 | fitted | 0.34/0.42 | 0.31/0.39 | 0.35/0.38 | 0.59/0.60 | 0.60/0.59 | 0.62/0.61 |
| random 20 | default | 0.01/0.01 | 0.00/0.00 | 0.01/0.02 | 0.25/0.26 | 0.23/0.25 | 0.23/0.22 |
| random 20 | fitted | 0.13/0.22 | 0.12/0.15 | 0.28/0.23 | 0.42/0.39 | 0.43/0.37 | 0.40/0.39 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.02/0.03 | 0.01/0.03 | 0.02/0.02 |
| random 10 | fitted | 0.04/0.07 | 0.02/0.06 | 0.09/0.09 | 0.26/0.28 | 0.28/0.27 | 0.25/0.25 |
| even 60 | default | 0.27/0.31 | 0.00/0.00 | 0.29/0.27 | 0.63/0.62 | 0.63/0.62 | 0.64/0.64 |
| even 60 | fitted | 0.41/0.45 | 0.36/0.44 | 0.50/0.51 | 0.63/0.62 | 0.63/0.62 | 0.64/0.64 |
| even 20 | default | 0.02/0.02 | 0.00/0.00 | 0.03/0.02 | 0.43/0.41 | 0.43/0.41 | 0.42/0.41 |
| even 20 | fitted | 0.16/0.22 | 0.12/0.16 | 0.32/0.28 | 0.43/0.41 | 0.43/0.41 | 0.42/0.41 |
| even 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.01 | 0.28/0.32 | 0.27/0.32 | 0.25/0.29 |
| even 10 | fitted | 0.03/0.07 | 0.04/0.07 | 0.16/0.15 | 0.28/0.32 | 0.28/0.32 | 0.25/0.29 |
| common 60 | default | 0.37/0.47 | 0.22/0.43 | 0.51/0.53 | 0.69/0.70 | 0.69/0.70 | 0.73/0.73 |
| common 60 | fitted | 0.52/0.63 | 0.45/0.61 | 0.71/0.70 | 0.69/0.70 | 0.69/0.70 | 0.73/0.73 |
| common 20 | default | 0.10/0.13 | 0.00/0.00 | 0.21/0.21 | 0.59/0.57 | 0.59/0.57 | 0.61/0.63 |
| common 20 | fitted | 0.23/0.36 | 0.24/0.36 | 0.57/0.57 | 0.59/0.58 | 0.59/0.57 | 0.61/0.63 |
| common 10 | default | 0.01/0.04 | 0.00/0.00 | 0.06/0.05 | 0.45/0.44 | 0.47/0.43 | 0.46/0.44 |
| common 10 | fitted | 0.11/0.21 | 0.12/0.21 | 0.42/0.38 | 0.46/0.46 | 0.45/0.44 | 0.46/0.44 |

*Table 209. Power by the type of sweep, fitted settings, otherwise as Table
205.*

| sweep | sites | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| ongoing | all | 0.90/0.98 | 0.94/0.98 | 0.95/0.99 | 0.66/0.94 | 0.67/0.94 |
| ongoing | even 250 | 0.87/0.96 | 0.88/0.97 | 0.93/0.97 | 0.67/0.88 | 0.66/0.90 |
| ongoing | even 60 | 0.75/0.84 | 0.74/0.85 | 0.62/0.65 | 0.52/0.68 | 0.53/0.69 |
| ongoing | even 20 | 0.49/0.55 | 0.48/0.55 | 0.25/0.29 | 0.22/0.42 | 0.24/0.44 |
| ongoing | common 250 | 0.87/0.95 | 0.88/0.96 | 0.95/0.98 | 0.73/0.89 | 0.70/0.90 |
| ongoing | common 60 | 0.75/0.87 | 0.74/0.89 | 0.91/0.94 | 0.62/0.71 | 0.61/0.72 |
| ongoing | common 20 | 0.60/0.69 | 0.59/0.68 | 0.74/0.80 | 0.47/0.52 | 0.45/0.53 |
| complete | all | 0.66/0.83 | 0.75/0.83 | 0.87/0.95 | 0.50/0.79 | 0.51/0.80 |
| complete | even 250 | 0.63/0.77 | 0.63/0.74 | 0.89/0.93 | 0.52/0.70 | 0.49/0.69 |
| complete | even 60 | 0.54/0.60 | 0.54/0.60 | 0.63/0.66 | 0.44/0.55 | 0.42/0.54 |
| complete | even 20 | 0.25/0.35 | 0.26/0.37 | 0.30/0.33 | 0.14/0.24 | 0.14/0.25 |
| complete | common 250 | 0.61/0.75 | 0.61/0.74 | 0.91/0.94 | 0.58/0.76 | 0.53/0.74 |
| complete | common 60 | 0.56/0.66 | 0.53/0.67 | 0.88/0.91 | 0.56/0.65 | 0.52/0.63 |
| complete | common 20 | 0.48/0.57 | 0.45/0.54 | 0.68/0.70 | 0.51/0.51 | 0.43/0.50 |
| old | all | 0.41/0.61 | 0.50/0.59 | 0.66/0.77 | 0.20/0.57 | 0.21/0.60 |
| old | even 250 | 0.40/0.57 | 0.39/0.53 | 0.76/0.79 | 0.26/0.48 | 0.22/0.50 |
| old | even 60 | 0.29/0.39 | 0.28/0.39 | 0.51/0.55 | 0.19/0.31 | 0.17/0.31 |
| old | even 20 | 0.08/0.13 | 0.08/0.14 | 0.17/0.18 | 0.05/0.09 | 0.05/0.10 |
| old | common 250 | 0.39/0.55 | 0.39/0.53 | 0.75/0.80 | 0.35/0.57 | 0.28/0.56 |
| old | common 60 | 0.30/0.47 | 0.29/0.48 | 0.71/0.74 | 0.35/0.46 | 0.32/0.43 |
| old | common 20 | 0.28/0.36 | 0.26/0.34 | 0.55/0.57 | 0.33/0.36 | 0.26/0.34 |
| soft from 1% | all | 0.43/0.62 | 0.42/0.46 | 1.00/1.00 | 0.25/0.45 | 0.16/0.30 |
| soft from 1% | even 250 | 0.41/0.67 | 0.48/0.70 | 0.98/1.00 | 0.35/0.64 | 0.37/0.67 |
| soft from 1% | even 60 | 0.55/0.72 | 0.48/0.71 | 0.46/0.58 | 0.21/0.37 | 0.23/0.42 |
| soft from 1% | even 20 | 0.28/0.40 | 0.21/0.38 | 0.01/0.02 | 0.05/0.10 | 0.05/0.10 |
| soft from 1% | common 250 | 0.38/0.52 | 0.42/0.58 | 0.99/1.00 | 0.41/0.59 | 0.38/0.59 |
| soft from 1% | common 60 | 0.47/0.66 | 0.42/0.66 | 0.97/0.99 | 0.32/0.35 | 0.35/0.40 |
| soft from 1% | common 20 | 0.40/0.56 | 0.36/0.53 | 0.82/0.89 | 0.18/0.16 | 0.16/0.18 |
| soft from 5% | all | 0.08/0.19 | 0.03/0.03 | 0.42/0.50 | 0.05/0.09 | 0.04/0.02 |
| soft from 5% | even 250 | 0.09/0.34 | 0.06/0.12 | 0.27/0.31 | 0.06/0.12 | 0.06/0.12 |
| soft from 5% | even 60 | 0.11/0.27 | 0.07/0.17 | 0.03/0.03 | 0.03/0.04 | 0.03/0.05 |
| soft from 5% | even 20 | 0.05/0.08 | 0.03/0.06 | 0.01/0.01 | 0.01/0.01 | 0.02/0.01 |
| soft from 5% | common 250 | 0.08/0.15 | 0.06/0.09 | 0.35/0.43 | 0.06/0.05 | 0.06/0.06 |
| soft from 5% | common 60 | 0.10/0.16 | 0.07/0.12 | 0.21/0.25 | 0.02/0.01 | 0.04/0.02 |
| soft from 5% | common 20 | 0.07/0.12 | 0.06/0.10 | 0.10/0.13 | 0.02/0.02 | 0.01/0.02 |

*Table 210. Realised FPR of the share of extreme loci, in %, lowest and
highest over the panels: the six panels for the statistics of one
population, the two with two populations for XP-EHH, XP-nSL and Rsb. The
nominal rate is 1%, and a threshold taken from the 2,000 neutral replicates
of a panel of one population realises at most 0.95%, from the 1,000 of a
two-population panel at most 0.90%. With the mean as the score the rate is
0.95% and 0.90% wherever the threshold is finite, and 0.00 to 0.70% in the
61 combinations where it is not.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|---|---|---|---|---|
| all | default | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90 | 0.90 | 0.90 |
| random 600 | default | 0.80–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90 | 0.80–0.90 | 0.90 |
| random 250 | default | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90 | 0.90 | 0.80 |
| random 60 | default | 0.75–0.95 | 0.00–0.95 | 0.85–0.95 | 0.60–0.95 | 0.60–0.95 | 0.80–0.90 | 0.90 | 0.90 |
| random 60 | fitted | 0.70–0.95 | 0.70–0.95 | 0.80–0.95 | 0.80–0.95 | 0.80–0.95 | 0.70–0.90 | 0.80–0.90 | 0.80–0.90 |
| random 20 | default | 0.65–0.95 | 0.00 | 0.80–0.95 | 0.30–0.95 | 0.00–0.95 | 0.90 | 0.80–0.90 | 0.90 |
| random 20 | fitted | 0.50–0.95 | 0.50–0.85 | 0.00 | 0.60–0.80 | 0.60–0.95 | 0.80–0.90 | 0.80–0.90 | 0.80–0.90 |
| random 10 | default | 0.00 | 0.00 | 0.00–0.40 | 0.00–0.95 | 0.00 | 0.60–0.80 | 0.50–0.80 | 0.00–0.10 |
| random 10 | fitted | 0.60–0.95 | 0.30–0.85 | 0.00 | 0.10–0.90 | 0.00–0.80 | 0.70 | 0.70–0.90 | 0.60–0.80 |
| even 600 | default | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90 | 0.90 | 0.90 |
| even 250 | default | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90 | 0.90 | 0.90 |
| even 60 | default | 0.70–0.95 | 0.00–0.95 | 0.90–0.95 | 0.60–0.95 | 0.50–0.95 | 0.50–0.90 | 0.50–0.90 | 0.80–0.90 |
| even 60 | fitted | 0.65–0.95 | 0.80–0.95 | 0.90–0.95 | 0.70–0.95 | 0.65–0.90 | 0.50–0.90 | 0.50–0.90 | 0.80–0.90 |
| even 20 | default | 0.75–0.90 | 0.00 | 0.80–0.90 | 0.50–0.95 | 0.70–0.85 | 0.70–0.80 | 0.70–0.80 | 0.70–0.90 |
| even 20 | fitted | 0.55–0.95 | 0.60–0.95 | 0.00–0.95 | 0.45–0.95 | 0.50–0.90 | 0.70–0.80 | 0.70–0.80 | 0.70–0.90 |
| even 10 | default | 0.00–0.90 | 0.00 | 0.30–0.90 | 0.40–0.85 | 0.00–0.95 | 0.70–0.90 | 0.80 | 0.80–0.90 |
| even 10 | fitted | 0.30–0.95 | 0.30–0.95 | 0.00 | 0.25–0.90 | 0.45–0.80 | 0.70–0.90 | 0.60–0.90 | 0.80–0.90 |
| common 600 | default | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.80–0.90 | 0.90 | 0.80–0.90 |
| common 250 | default | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.90–0.95 | 0.85–0.95 | 0.80–0.90 | 0.90 | 0.90 |
| common 60 | default | 0.70–0.90 | 0.70–0.95 | 0.75–0.95 | 0.30–0.90 | 0.35–0.90 | 0.70–0.90 | 0.90 | 0.80–0.90 |
| common 60 | fitted | 0.65–0.95 | 0.65–0.95 | 0.70–0.90 | 0.30–0.90 | 0.30–0.90 | 0.70–0.90 | 0.90 | 0.90 |
| common 20 | default | 0.50–0.95 | 0.00 | 0.60–0.95 | 0.40–0.90 | 0.30–0.60 | 0.70–0.80 | 0.70–0.80 | 0.70–0.80 |
| common 20 | fitted | 0.50–0.95 | 0.55–0.90 | 0.35–0.90 | 0.20–0.80 | 0.25–0.80 | 0.70–0.90 | 0.70–0.80 | 0.50–0.70 |
| common 10 | default | 0.35–0.95 | 0.00 | 0.60–0.95 | 0.55–0.90 | 0.25–0.80 | 0.70–0.90 | 0.60–0.90 | 0.70–0.90 |
| common 10 | fitted | 0.35–0.95 | 0.25–0.95 | 0.00–0.95 | 0.60–0.80 | 0.40–0.80 | 0.70–0.90 | 0.70–0.90 | 0.60–0.80 |

- **From 250 sites per Mb upwards most of the power is kept, by the
  two-population statistics nearly all of it.** With one population iHH12
  has 0.81 / 0.87 on all sites and, at 250 per Mb, 0.74 / 0.76 on random,
  0.81 / 0.84 on even and 0.82 / 0.86 on common sites. iHS goes from 0.58 /
  0.73 to 0.54 to 0.57 / 0.67 to 0.73 and nSL from 0.63 / 0.68 to 0.55 to
  0.57 / 0.65 to 0.69 (Table 205). XP-EHH, XP-nSL and Rsb lose 0.01 to 0.08,
  each of the three least on common sites at 1,000 haplotypes and most at
  100. In the same panels the statistics of one population lose more, iHH12
  0.09 to 0.17, iHS 0.09 to 0.21 and nSL 0.12 to 0.29 (Table 206).
- **Below that the choice of sites decides. Common alleles keep the most
  for iHH12 and the unphased statistics, and at 20 sites per Mb for all.**
  At 60 per Mb with fitted settings iHH12 has 0.42 / 0.45 on random, 0.50 /
  0.54 on even and 0.78 / 0.80 on common sites, and at 20 per Mb, by the
  mean score, 0.14 / 0.18, 0.19 / 0.23 and 0.66 / 0.70 (Tables 205 and
  207). iHS at 20 per Mb has 0.18 / 0.24, 0.27 / 0.34 and 0.41 / 0.50. At
  60 and 20 per Mb with fitted settings common sites beat random ones for
  every statistic in each of the six panels (the paired bootstrap interval
  over the replicates leaves 0 out). Even sites, also with fitted settings,
  beat random ones at 60 per Mb for the five statistics of one population,
  by 0.02 to 0.15. Common sites are not always better than even ones. At 60
  per Mb with one population the difference over the four panels, by the
  share, is 0.23 to 0.32 for iHH12 and 0.04 to 0.13 for the unphased
  statistics, but -0.01 to 0.04 for iHS and -0.02 to 0.06 for nSL (by the
  mean -0.03 to 0.00 and -0.02 to 0.01). With two populations it is 0.10 /
  0.21 for iHS and 0.09 / 0.16 for nSL. At 20 per Mb with one population it
  is 0.10 or more for all five.
- **The two-population statistics are the most robust on sparse arrays that
  are not chosen for common alleles.** At 20 even sites per Mb they have
  0.38 to 0.40, iHS 0.09 / 0.17 and iHH12, by the mean, 0.32 / 0.28 (Tables
  206 and 208). On common sites iHH12 with fitted settings equals them: 0.59
  / 0.55 against 0.54 to 0.59.
- **At 10 sites per Mb little is left but on common sites.** iHH12 has 0.46
  / 0.51 there and iHS 0.22 / 0.29. On random and even sites no statistic of
  one population is above 0.18 in Table 205.
- **On sparse arrays of common sites iHH12 still sees soft sweeps from 1%,
  on even ones it does not.** 1.00 / 1.00 on all sites becomes 0.97 / 0.99
  on 60 common and 0.46 / 0.58 on 60 even sites per Mb, and 0.82 / 0.89 and
  0.01 / 0.02 at 20 (Table 209).
- **Common sites raise the power of the unphased statistics at 100
  haplotypes.** At 250 per Mb unphased iHS has 0.49 against 0.40 on all
  sites and unphased nSL 0.46 against 0.39. At 1,000 haplotypes they stay
  within 0.01 by the share, and by the mean gain about 0.02 (unphased iHS)
  and 0.04 (unphased nSL).
- **houki's defaults lose loci on sparse arrays, and power with them.** A
  curve that crosses a gap of more than 200 kb gives no score: with one
  population the defaults score 44% of the 20 random sites per Mb with iHS,
  and the fitted settings 91% (Table 204). nSL's 100 sites span 5 Mb at 20
  sites per Mb, more than the regions have on either side, and it scores
  none. With two populations, whose regions are shorter, it scores none
  from 60 even or random sites per Mb downwards. There the fitted settings
  raise iHH12 on 60 common sites per Mb from 0.50 / 0.51 to 0.67 / 0.68 and
  iHS from 0.32 / 0.44 to 0.46 / 0.62. About four fifths of that is lost
  loci: 0.133 / 0.142 of iHH12's gain of 0.164 / 0.177, and 0.113 / 0.139
  of iHS's 0.138 / 0.173, come from replicates in which the defaults keep
  fewer loci within 250 kb of the site. Nearly all of these are in the two
  sweeps of *s* = 0.05, a few in that of 0.01. The neutral panels do not
  show it, as 95% of their sites are scored with either settings. In the
  two sweeps of 0.05 the two statistics score 33 to 51% of the sites with
  the defaults and 66 to 70% with the fitted settings, and 52 to 58% of the
  replicates have no locus within 250 kb with the defaults, 7 to 12% with
  the fitted settings. A likely reason, not tested, is that sites chosen in
  the reference population are often monomorphic in the other one around a
  strong sweep, so that the gaps pass `--max-gap`. The rest of the gain
  comes from replicates with the same loci, by the weight of the longer
  gaps. It matters in the weaker, older sweeps, up to 0.15 for iHH12 at *s*
  = 0.005 and 2,000 generations. With one population the fitted settings
  change iHS and iHH12 on even and common sites of that density by 0.02 or
  less. The two-population statistics gain only on random sites, at 20 and
  10 per Mb.
- **The share of extreme loci is a coarse score on few loci.** From 250
  sites per Mb upwards 0.80 to 0.95% of the neutral replicates are above the
  threshold (Table 210). On sparse arrays ties leave it lower, so that the
  power in Tables 205 and 206 is that at a stricter rate. For iHH12 with
  fitted settings the threshold reaches 1 on 20 and 10 random and 10 even
  sites per Mb in all six panels, with two populations also on 20 even
  sites and, in the two-population panel of 1,000 haplotypes, on 10 common
  ones; unphased nSL reaches it on 10 random sites per Mb in the
  two-population panel of 100 haplotypes. No replicate can exceed a
  threshold of 1, and the power is 0.00.
- **The mean has no ties, but on the sparsest arrays it has no threshold.**
  A replicate with no locus within 250 kb of the site has no mean, and the
  threshold is the 99th percentile of the neutral replicates, so it is not
  finite only where at least 99% of them have no locus there. Every sweep
  replicate with a locus then counts, and the figure is the share of sweep
  replicates with a locus there at all. That holds in 61 combinations of
  panel, array and statistic, in which 99.3 to 100% of the neutral
  replicates have none, all of them with the defaults at 60 sites per Mb and
  below: nSL in 40 of the 61, unphased nSL in 9, iHS in 8, iHH12 and
  unphased iHS in 2 each, and by density 38 at 10 sites per Mb, 19 at 20 and
  4 at 60. In each the share is 0.004 or less, so every cell of Tables 207
  and 208 that it touches reads 0.00.
- **What was not run.** A real genome's sites, or the sites of an actual
  array. One recombination rate, which favours iHH12 (Section 3.14), and an
  effective size of 10,000. Genotype and phasing errors are left out,
  although phasing from sparse sites is less accurate. The regions are 4 and
  6 Mb long. On a whole chromosome fewer curves are cut at an end, so nSL
  with the defaults would score loci on arrays where it scores none here.
  With one population the discovery haplotypes carry the sweep too, and with
  two they are 48 haplotypes of the reference population itself, so there
  the sites were chosen in a panel that is scanned and that XP-EHH, XP-nSL
  and Rsb take as their reference. H12 is not in the comparison, as its
  window is counted in sites (Table 20).

### 3.54 Genotyping arrays on real genomes

Arrays like those of Section 3.53 were thinned from two real panels and each
array's scan was compared with the scan of all of the panel's sites
(`prototype/evaluation/arrays_real.py`). The chicken panel is the Ixworth
one, 49 samples and so 98 haplotypes, chromosomes 1–28 and 30–33, 11,943,353
sites over 959 Mb (12,448 per Mb). The discovery haplotypes are 48 of the 50
haplotypes of the red junglefowl panel, which is not scanned, and a site
that panel does not list is not eligible. The human panel is YRI of the 1000
Genomes high-coverage panel, with CEU as the reference of XP-EHH, XP-nSL and
Rsb, chromosomes 1–22, 60,349,444 sites over 2,873 Mb (21,004 per Mb). YRI
is 240 haplotypes and CEU 244. The discovery haplotypes are the first 48 of
CEU, those of its first 24 samples, and they are among the reference's
haplotypes. Sites are biallelic SNPs, a position with several rows is left
out, and a chromosome's length is its last kept site. The designs (random,
even and common), the densities (600, 250, 60, 20 and 10 sites per Mb) and
the default and fitted settings are those of Section 3.53. The run took 855
s with 6 jobs for the 54 chromosomes.

Each scan's scores are normalised over the genome. A window of 500 kb has as
its score the mean |z| of its loci (iHH12: of z). A window counts for a
statistic when the whole panel's scan keeps at least 100 loci of it there.
Two measures compare an array with the whole panel. The first is Spearman's
rank correlation of the windows' scores, over the windows in which the array
has a locus; it says nothing of the windows without one, so it is to be read
with the share of windows that have one. The second is the share of the
whole panel's top 1% of windows that the array has in its own top 1% and in
its top 5%, a window without a locus ranking last. By chance that share is
1% for the top 1% and 5% for the top 5%. The chicken panel has 1,920 to
1,924 windows and the human one 5,453 to 5,509, by statistic. "Number" is
the array's sites over the genome. The fitted settings equal the defaults at
600 and 250 sites per Mb, which have one row. `nan` means that no window had
a locus, so that no correlation exists. Tables 215 and 216 give the share of
windows in which the array keeps a locus.

**Reading rule.** A window without a locus has no score, so the rank
correlation is computed only over the windows the array still reaches: where
coverage is low it describes the windows that survive, not the genome. The
top 1% recovery counts a lost window as missed, which is why chicken iHH12 on
random sites at 20 per Mb has r 0.80 and a recovery of 0.00. At and below 20
sites per Mb the recovery columns are the measure to read, and two cells'
correlations are comparable only if their coverage is.

*Table 211. Rank correlation of the windows' scores against the whole
panel's, chicken.*

| sites | settings | number | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|---|
| random 600 | default | 576,145 | 0.71 | 0.75 | 0.89 | 0.76 | 0.76 |
| random 250 | default | 240,061 | 0.68 | 0.64 | 0.87 | 0.70 | 0.67 |
| random 60 | default | 57,614 | 0.57 | 0.40 | 0.83 | 0.58 | 0.49 |
| random 60 | fitted | 57,614 | 0.58 | 0.45 | 0.86 | 0.59 | 0.51 |
| random 20 | default | 19,203 | 0.35 | nan | 0.80 | 0.28 | nan |
| random 20 | fitted | 19,203 | 0.45 | 0.33 | 0.81 | 0.42 | 0.34 |
| random 10 | default | 9,602 | nan | nan | 0.81 | nan | nan |
| random 10 | fitted | 9,602 | 0.31 | 0.22 | 0.68 | 0.32 | 0.25 |
| even 600 | default | 552,237 | 0.72 | 0.78 | 0.89 | 0.74 | 0.78 |
| even 250 | default | 234,101 | 0.67 | 0.67 | 0.87 | 0.68 | 0.67 |
| even 60 | default | 56,882 | 0.57 | 0.46 | 0.85 | 0.58 | 0.50 |
| even 60 | fitted | 56,882 | 0.57 | 0.50 | 0.87 | 0.58 | 0.53 |
| even 20 | default | 19,034 | 0.37 | 0.23 | 0.80 | 0.37 | 0.24 |
| even 20 | fitted | 19,034 | 0.41 | 0.34 | 0.84 | 0.43 | 0.36 |
| even 10 | default | 9,526 | 0.18 | nan | 0.63 | 0.25 | nan |
| even 10 | fitted | 9,526 | 0.25 | 0.23 | 0.74 | 0.30 | 0.25 |
| common 600 | default | 552,237 | 0.64 | 0.65 | 0.89 | 0.71 | 0.72 |
| common 250 | default | 234,101 | 0.57 | 0.52 | 0.87 | 0.65 | 0.62 |
| common 60 | default | 56,882 | 0.47 | 0.34 | 0.86 | 0.57 | 0.47 |
| common 60 | fitted | 56,882 | 0.47 | 0.37 | 0.87 | 0.57 | 0.49 |
| common 20 | default | 19,034 | 0.34 | 0.23 | 0.82 | 0.40 | 0.25 |
| common 20 | fitted | 19,034 | 0.37 | 0.29 | 0.85 | 0.42 | 0.35 |
| common 10 | default | 9,526 | 0.17 | nan | 0.72 | 0.26 | nan |
| common 10 | fitted | 9,526 | 0.27 | 0.21 | 0.76 | 0.32 | 0.26 |

*Table 212. Share of the whole panel's top 1% of windows that the array has
in its top 1% / top 5%, chicken.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| random 600 | default | 0.37/0.95 | 0.53/1.00 | 0.53/0.84 | 0.53/0.58 | 0.68/0.89 |
| random 250 | default | 0.32/0.89 | 0.58/0.95 | 0.53/0.74 | 0.37/0.63 | 0.47/0.74 |
| random 60 | default | 0.21/0.89 | 0.32/0.79 | 0.37/0.47 | 0.26/0.53 | 0.32/0.63 |
| random 60 | fitted | 0.21/0.89 | 0.26/0.68 | 0.53/0.79 | 0.26/0.53 | 0.37/0.63 |
| random 20 | default | 0.05/0.05 | 0.00/0.00 | 0.00/0.00 | 0.00/0.11 | 0.00/0.00 |
| random 20 | fitted | 0.21/0.74 | 0.26/0.74 | 0.63/0.79 | 0.21/0.58 | 0.26/0.68 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 |
| random 10 | fitted | 0.21/0.53 | 0.32/0.58 | 0.37/0.63 | 0.21/0.37 | 0.26/0.53 |
| even 600 | default | 0.32/1.00 | 0.68/1.00 | 0.58/0.84 | 0.47/0.74 | 0.63/0.95 |
| even 250 | default | 0.42/0.89 | 0.47/1.00 | 0.58/0.74 | 0.47/0.68 | 0.53/0.74 |
| even 60 | default | 0.21/0.89 | 0.26/0.74 | 0.37/0.74 | 0.42/0.58 | 0.32/0.47 |
| even 60 | fitted | 0.21/0.89 | 0.32/0.79 | 0.58/0.79 | 0.42/0.58 | 0.37/0.47 |
| even 20 | default | 0.11/0.16 | 0.11/0.11 | 0.00/0.26 | 0.11/0.16 | 0.00/0.00 |
| even 20 | fitted | 0.26/0.63 | 0.32/0.63 | 0.58/0.89 | 0.26/0.47 | 0.37/0.58 |
| even 10 | default | 0.05/0.11 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 |
| even 10 | fitted | 0.21/0.68 | 0.21/0.63 | 0.37/0.74 | 0.21/0.37 | 0.26/0.32 |
| common 600 | default | 0.42/0.95 | 0.63/1.00 | 0.63/0.79 | 0.42/0.68 | 0.63/0.89 |
| common 250 | default | 0.42/1.00 | 0.42/1.00 | 0.63/0.79 | 0.37/0.63 | 0.58/0.74 |
| common 60 | default | 0.26/0.89 | 0.26/0.84 | 0.47/0.79 | 0.37/0.58 | 0.32/0.47 |
| common 60 | fitted | 0.32/0.89 | 0.42/0.84 | 0.63/0.89 | 0.37/0.58 | 0.47/0.63 |
| common 20 | default | 0.21/0.68 | 0.16/0.32 | 0.42/0.74 | 0.26/0.63 | 0.26/0.32 |
| common 20 | fitted | 0.21/0.74 | 0.16/0.74 | 0.47/0.79 | 0.26/0.63 | 0.47/0.53 |
| common 10 | default | 0.00/0.05 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 |
| common 10 | fitted | 0.11/0.47 | 0.11/0.63 | 0.42/0.84 | 0.16/0.32 | 0.26/0.53 |

*Table 213. As Table 211, human: the statistics of one population, then
those of two.*

| sites | settings | number | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|---|
| random 600 | default | 1,724,424 | 0.60 | 0.56 | 0.91 | 0.56 | 0.53 |
| random 250 | default | 718,510 | 0.49 | 0.43 | 0.88 | 0.47 | 0.41 |
| random 60 | default | 172,443 | 0.26 | 0.16 | 0.71 | 0.29 | 0.22 |
| random 60 | fitted | 172,443 | 0.26 | 0.17 | 0.74 | 0.29 | 0.23 |
| random 20 | default | 57,483 | 0.09 | 0.02 | 0.39 | 0.12 | 0.03 |
| random 20 | fitted | 57,483 | 0.13 | 0.05 | 0.53 | 0.16 | 0.14 |
| random 10 | default | 28,740 | -0.01 | nan | 0.24 | 0.00 | nan |
| random 10 | fitted | 28,740 | 0.08 | 0.02 | 0.39 | 0.09 | 0.08 |
| even 600 | default | 1,443,152 | 0.59 | 0.52 | 0.90 | 0.53 | 0.48 |
| even 250 | default | 657,431 | 0.50 | 0.41 | 0.87 | 0.47 | 0.38 |
| even 60 | default | 162,242 | 0.29 | 0.17 | 0.72 | 0.31 | 0.23 |
| even 60 | fitted | 162,242 | 0.29 | 0.17 | 0.69 | 0.31 | 0.23 |
| even 20 | default | 54,544 | 0.12 | -0.01 | 0.37 | 0.16 | 0.09 |
| even 20 | fitted | 54,544 | 0.13 | 0.01 | 0.39 | 0.17 | 0.11 |
| even 10 | default | 27,404 | 0.13 | nan | 0.27 | 0.10 | nan |
| even 10 | fitted | 27,404 | 0.08 | 0.00 | 0.19 | 0.10 | 0.06 |
| common 600 | default | 1,443,152 | 0.54 | 0.47 | 0.89 | 0.47 | 0.41 |
| common 250 | default | 657,431 | 0.39 | 0.32 | 0.85 | 0.33 | 0.23 |
| common 60 | default | 162,242 | 0.16 | 0.05 | 0.71 | 0.23 | 0.12 |
| common 60 | fitted | 162,242 | 0.17 | 0.05 | 0.70 | 0.22 | 0.12 |
| common 20 | default | 54,544 | 0.12 | 0.01 | 0.48 | 0.18 | 0.09 |
| common 20 | fitted | 54,544 | 0.13 | -0.00 | 0.50 | 0.18 | 0.10 |
| common 10 | default | 27,404 | 0.10 | nan | 0.25 | 0.11 | 0.06 |
| common 10 | fitted | 27,404 | 0.12 | -0.00 | 0.35 | 0.11 | 0.06 |

| sites | settings | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|
| random 600 | default | 0.58 | 0.56 | 0.54 |
| random 250 | default | 0.48 | 0.46 | 0.46 |
| random 60 | default | 0.24 | 0.24 | 0.24 |
| random 60 | fitted | 0.25 | 0.24 | 0.24 |
| random 20 | default | 0.11 | 0.11 | 0.10 |
| random 20 | fitted | 0.12 | 0.12 | 0.10 |
| random 10 | default | 0.07 | 0.07 | 0.05 |
| random 10 | fitted | 0.08 | 0.08 | 0.04 |
| even 600 | default | 0.57 | 0.55 | 0.51 |
| even 250 | default | 0.48 | 0.45 | 0.44 |
| even 60 | default | 0.26 | 0.25 | 0.22 |
| even 60 | fitted | 0.26 | 0.25 | 0.22 |
| even 20 | default | 0.12 | 0.13 | 0.08 |
| even 20 | fitted | 0.12 | 0.12 | 0.08 |
| even 10 | default | 0.06 | 0.07 | 0.06 |
| even 10 | fitted | 0.06 | 0.06 | 0.06 |
| common 600 | default | 0.45 | 0.41 | 0.40 |
| common 250 | default | 0.22 | 0.19 | 0.24 |
| common 60 | default | 0.03 | 0.04 | 0.05 |
| common 60 | fitted | 0.03 | 0.03 | 0.05 |
| common 20 | default | 0.03 | 0.04 | 0.02 |
| common 20 | fitted | 0.03 | 0.04 | 0.02 |
| common 10 | default | 0.04 | 0.04 | 0.03 |
| common 10 | fitted | 0.04 | 0.03 | 0.03 |

*Table 214. As Table 212, human: the statistics of one population, then
those of two.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| random 600 | default | 0.45/0.78 | 0.33/0.51 | 0.47/0.91 | 0.27/0.58 | 0.24/0.45 |
| random 250 | default | 0.22/0.47 | 0.16/0.25 | 0.36/0.75 | 0.20/0.49 | 0.15/0.29 |
| random 60 | default | 0.02/0.09 | 0.00/0.00 | 0.24/0.35 | 0.09/0.25 | 0.07/0.16 |
| random 60 | fitted | 0.07/0.15 | 0.04/0.04 | 0.25/0.58 | 0.13/0.35 | 0.07/0.24 |
| random 20 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.00/0.05 | 0.00/0.00 |
| random 20 | fitted | 0.04/0.11 | 0.04/0.05 | 0.15/0.36 | 0.05/0.18 | 0.05/0.15 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.02/0.07 | 0.00/0.00 |
| random 10 | fitted | 0.04/0.04 | 0.02/0.04 | 0.07/0.22 | 0.05/0.16 | 0.05/0.09 |
| even 600 | default | 0.44/0.78 | 0.36/0.55 | 0.36/0.91 | 0.24/0.44 | 0.20/0.36 |
| even 250 | default | 0.36/0.64 | 0.24/0.38 | 0.36/0.87 | 0.22/0.42 | 0.20/0.31 |
| even 60 | default | 0.04/0.09 | 0.04/0.05 | 0.29/0.71 | 0.09/0.25 | 0.09/0.13 |
| even 60 | fitted | 0.09/0.22 | 0.04/0.05 | 0.25/0.76 | 0.09/0.27 | 0.07/0.16 |
| even 20 | default | 0.00/0.02 | 0.00/0.00 | 0.15/0.20 | 0.04/0.15 | 0.02/0.09 |
| even 20 | fitted | 0.02/0.11 | 0.05/0.07 | 0.11/0.44 | 0.05/0.24 | 0.05/0.15 |
| even 10 | default | 0.00/0.00 | 0.00/0.00 | 0.05/0.05 | 0.00/0.05 | 0.00/0.00 |
| even 10 | fitted | 0.00/0.05 | 0.04/0.07 | 0.09/0.22 | 0.02/0.11 | 0.04/0.07 |
| common 600 | default | 0.40/0.76 | 0.36/0.56 | 0.38/0.93 | 0.20/0.45 | 0.18/0.35 |
| common 250 | default | 0.29/0.56 | 0.22/0.36 | 0.35/0.82 | 0.13/0.31 | 0.11/0.18 |
| common 60 | default | 0.07/0.18 | 0.00/0.07 | 0.18/0.64 | 0.07/0.13 | 0.09/0.13 |
| common 60 | fitted | 0.09/0.18 | 0.05/0.15 | 0.24/0.60 | 0.07/0.16 | 0.09/0.16 |
| common 20 | default | 0.05/0.09 | 0.00/0.00 | 0.13/0.42 | 0.04/0.11 | 0.02/0.02 |
| common 20 | fitted | 0.09/0.16 | 0.09/0.15 | 0.05/0.35 | 0.00/0.15 | 0.04/0.07 |
| common 10 | default | 0.02/0.05 | 0.00/0.00 | 0.00/0.05 | 0.02/0.02 | 0.00/0.04 |
| common 10 | fitted | 0.13/0.20 | 0.13/0.24 | 0.05/0.20 | 0.02/0.15 | 0.07/0.16 |

| sites | settings | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|
| random 600 | default | 0.27/0.71 | 0.24/0.56 | 0.31/0.64 |
| random 250 | default | 0.22/0.65 | 0.24/0.56 | 0.29/0.69 |
| random 60 | default | 0.18/0.45 | 0.15/0.42 | 0.15/0.40 |
| random 60 | fitted | 0.20/0.47 | 0.16/0.44 | 0.15/0.44 |
| random 20 | default | 0.09/0.15 | 0.04/0.05 | 0.02/0.09 |
| random 20 | fitted | 0.16/0.25 | 0.09/0.24 | 0.13/0.24 |
| random 10 | default | 0.00/0.00 | 0.00/0.00 | 0.00/0.02 |
| random 10 | fitted | 0.05/0.13 | 0.02/0.11 | 0.02/0.07 |
| even 600 | default | 0.27/0.64 | 0.27/0.60 | 0.18/0.64 |
| even 250 | default | 0.25/0.64 | 0.25/0.62 | 0.18/0.62 |
| even 60 | default | 0.24/0.62 | 0.24/0.53 | 0.18/0.44 |
| even 60 | fitted | 0.22/0.62 | 0.18/0.53 | 0.16/0.44 |
| even 20 | default | 0.16/0.36 | 0.15/0.31 | 0.16/0.25 |
| even 20 | fitted | 0.15/0.36 | 0.13/0.33 | 0.13/0.22 |
| even 10 | default | 0.13/0.24 | 0.09/0.20 | 0.11/0.15 |
| even 10 | fitted | 0.13/0.24 | 0.09/0.18 | 0.11/0.15 |
| common 600 | default | 0.22/0.53 | 0.22/0.51 | 0.11/0.51 |
| common 250 | default | 0.13/0.44 | 0.16/0.45 | 0.07/0.40 |
| common 60 | default | 0.09/0.24 | 0.11/0.29 | 0.07/0.22 |
| common 60 | fitted | 0.09/0.20 | 0.09/0.27 | 0.07/0.18 |
| common 20 | default | 0.11/0.22 | 0.15/0.27 | 0.05/0.15 |
| common 20 | fitted | 0.11/0.22 | 0.13/0.25 | 0.05/0.13 |
| common 10 | default | 0.05/0.20 | 0.05/0.24 | 0.04/0.11 |
| common 10 | fitted | 0.04/0.20 | 0.05/0.20 | 0.02/0.11 |

*Table 215. Share of windows in which the array keeps a locus, chicken.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| random 600 | default | 0.98 | 0.97 | 0.98 | 0.98 | 0.98 |
| random 250 | default | 0.95 | 0.93 | 0.95 | 0.96 | 0.94 |
| random 60 | default | 0.83 | 0.67 | 0.83 | 0.85 | 0.67 |
| random 60 | fitted | 0.91 | 0.85 | 0.91 | 0.93 | 0.86 |
| random 20 | default | 0.28 | 0.00 | 0.29 | 0.37 | 0.00 |
| random 20 | fitted | 0.92 | 0.88 | 0.92 | 0.92 | 0.88 |
| random 10 | default | 0.00 | 0.00 | 0.01 | 0.00 | 0.00 |
| random 10 | fitted | 0.88 | 0.86 | 0.88 | 0.89 | 0.86 |
| even 600 | default | 0.99 | 0.99 | 0.98 | 0.99 | 0.99 |
| even 250 | default | 0.98 | 0.97 | 0.98 | 0.98 | 0.98 |
| even 60 | default | 0.96 | 0.86 | 0.96 | 0.97 | 0.88 |
| even 60 | fitted | 0.96 | 0.91 | 0.96 | 0.97 | 0.92 |
| even 20 | default | 0.80 | 0.30 | 0.80 | 0.83 | 0.32 |
| even 20 | fitted | 0.95 | 0.93 | 0.96 | 0.96 | 0.93 |
| even 10 | default | 0.19 | 0.00 | 0.22 | 0.23 | 0.00 |
| even 10 | fitted | 0.94 | 0.92 | 0.94 | 0.94 | 0.92 |
| common 600 | default | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 |
| common 250 | default | 0.98 | 0.98 | 0.98 | 0.99 | 0.98 |
| common 60 | default | 0.97 | 0.88 | 0.97 | 0.97 | 0.89 |
| common 60 | fitted | 0.97 | 0.93 | 0.97 | 0.98 | 0.93 |
| common 20 | default | 0.87 | 0.46 | 0.88 | 0.88 | 0.47 |
| common 20 | fitted | 0.96 | 0.94 | 0.97 | 0.96 | 0.94 |
| common 10 | default | 0.30 | 0.00 | 0.31 | 0.34 | 0.00 |
| common 10 | fitted | 0.94 | 0.93 | 0.94 | 0.94 | 0.93 |

*Table 216. As Table 215, human: the statistics of one population, then
those of two.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| random 600 | default | 0.99 | 0.98 | 0.99 | 1.00 | 0.99 |
| random 250 | default | 0.98 | 0.96 | 0.98 | 0.99 | 0.97 |
| random 60 | default | 0.92 | 0.66 | 0.92 | 0.95 | 0.85 |
| random 60 | fitted | 0.96 | 0.91 | 0.96 | 0.97 | 0.94 |
| random 20 | default | 0.39 | 0.05 | 0.42 | 0.56 | 0.22 |
| random 20 | fitted | 0.97 | 0.94 | 0.97 | 0.97 | 0.95 |
| random 10 | default | 0.03 | 0.00 | 0.06 | 0.12 | 0.00 |
| random 10 | fitted | 0.93 | 0.91 | 0.93 | 0.93 | 0.91 |
| even 600 | default | 1.00 | 0.99 | 0.99 | 1.00 | 0.99 |
| even 250 | default | 0.99 | 0.98 | 0.99 | 1.00 | 0.98 |
| even 60 | default | 0.98 | 0.92 | 0.98 | 0.98 | 0.95 |
| even 60 | fitted | 0.99 | 0.96 | 0.99 | 0.99 | 0.97 |
| even 20 | default | 0.76 | 0.27 | 0.78 | 0.85 | 0.62 |
| even 20 | fitted | 0.98 | 0.96 | 0.98 | 0.99 | 0.97 |
| even 10 | default | 0.04 | 0.00 | 0.09 | 0.18 | 0.00 |
| even 10 | fitted | 0.97 | 0.96 | 0.97 | 0.98 | 0.96 |
| common 600 | default | 1.00 | 0.99 | 1.00 | 1.00 | 0.99 |
| common 250 | default | 0.99 | 0.98 | 0.99 | 1.00 | 0.99 |
| common 60 | default | 0.98 | 0.90 | 0.98 | 0.98 | 0.95 |
| common 60 | fitted | 0.99 | 0.96 | 0.99 | 0.99 | 0.97 |
| common 20 | default | 0.82 | 0.37 | 0.83 | 0.88 | 0.70 |
| common 20 | fitted | 0.99 | 0.97 | 0.99 | 0.99 | 0.98 |
| common 10 | default | 0.32 | 0.00 | 0.35 | 0.49 | 0.14 |
| common 10 | fitted | 0.98 | 0.97 | 0.98 | 0.98 | 0.97 |

| sites | settings | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|
| random 600 | default | 0.99 | 0.99 | 0.99 |
| random 250 | default | 0.99 | 0.99 | 0.98 |
| random 60 | default | 0.95 | 0.95 | 0.93 |
| random 60 | fitted | 0.97 | 0.97 | 0.96 |
| random 20 | default | 0.66 | 0.65 | 0.54 |
| random 20 | fitted | 0.97 | 0.96 | 0.96 |
| random 10 | default | 0.16 | 0.16 | 0.09 |
| random 10 | fitted | 0.95 | 0.94 | 0.94 |
| even 600 | default | 0.99 | 0.99 | 0.99 |
| even 250 | default | 0.99 | 0.99 | 0.99 |
| even 60 | default | 0.99 | 0.98 | 0.98 |
| even 60 | fitted | 0.99 | 0.99 | 0.99 |
| even 20 | default | 0.98 | 0.97 | 0.97 |
| even 20 | fitted | 0.99 | 0.99 | 0.99 |
| even 10 | default | 0.96 | 0.96 | 0.96 |
| even 10 | fitted | 0.98 | 0.98 | 0.98 |
| common 600 | default | 0.99 | 0.99 | 0.99 |
| common 250 | default | 0.99 | 0.99 | 0.99 |
| common 60 | default | 0.99 | 0.99 | 0.98 |
| common 60 | fitted | 0.99 | 0.99 | 0.99 |
| common 20 | default | 0.98 | 0.98 | 0.98 |
| common 20 | fitted | 0.99 | 0.99 | 0.99 |
| common 10 | default | 0.97 | 0.96 | 0.96 |
| common 10 | fitted | 0.99 | 0.99 | 0.98 |

- **iHH12 keeps the best agreement in the windows it reaches at every
  density, but its coverage falls like iHS's: it is robust in rank, not in
  reach.** On random sites its rank correlation on the human panel is 0.91
  at 600 sites per Mb, 0.71 with the defaults at 60 and 0.39 to 0.53 at 20,
  by the settings. On the chicken panel it is 0.89 at 600, 0.83 to 0.87 at
  60, and 0.80 to 0.85 at 20 over the three designs and both settings
  (Tables 211 and 213). No other statistic reaches 0.32 on the human panel
  from 60 sites per Mb down, the highest being unphased iHS at 0.31 on 60
  even sites. But iHH12's windows with a locus are, on random sites with the
  defaults, 0.29 of the chicken panel's at 20 per Mb and 0.06 of the human
  panel's at 10 (Tables 215 and 216).
- **The default settings produce almost nothing below 20 sites per Mb on
  random sites.** The share of windows with an iHS locus, random design, is
  on the chicken panel 0.98 at 600 per Mb, 0.83 at 60, 0.28 at 20 and 0.00
  at 10, and on the human one 0.99, 0.92, 0.39 and 0.03. nSL is worse: 0.67
  on the chicken and 0.66 on the human panel at 60 per Mb, 0.00 and 0.05 at
  20. This is the lost loci of Section 3.53 on real genomes.
- **What the fitted settings mostly buy on the sparse designs is coverage,
  not rank, and they recover the chicken panel more than the human one.**
  Chicken iHH12 on 10 random sites per Mb goes from loci in 0.01 of windows
  to 0.88, and its correlation falls from 0.81 to 0.68 because it is then
  measured over most of the genome instead of a hundredth of it. A
  correlation falling while coverage rises is not a loss. Human iHH12 on 20
  random sites per Mb is the same effect the other way: 0.39 to 0.53 with
  coverage 0.42 to 0.97. Chicken iHS on 20 random sites per Mb goes from
  0.35 to 0.45 and its share of the top 1% kept in the top 1% from 0.05 to
  0.21, and nSL from no loci at all to 0.33; on 10 random sites iHS goes
  from no loci to 0.31. Human iHS on 20 random sites per Mb goes from 0.09
  to 0.13 only, and on 10 even sites per Mb it falls, from 0.13 to 0.08,
  with coverage 0.04 to 0.97 (Tables 211 to 216).
- **Common sites are worse than random ones where sites are plentiful, and
  the cross-population statistics lose most.** The rank correlation on
  common sites less that on random ones, with the defaults, at 600 / 250 /
  60 sites per Mb is -0.14 / -0.26 / -0.20 for human XP-EHH, -0.14 / -0.21 /
  -0.19 for Rsb, -0.06 / -0.10 / -0.09 for human iHS and -0.07 / -0.11 /
  -0.09 for chicken iHS (differences of the unrounded correlations). Common
  sites less even ones, which have the same counts, give the same sign and
  size: -0.13 / -0.26 / -0.23 for human XP-EHH.
- **This measure favours a design that resembles the whole panel, so the
  finding on common sites does not contradict Section 3.53.** Section 3.53
  measured the power to find a sweep that was put there. This section
  measures agreement with the scan of the whole panel, whose loci include
  the rare sites that a common-site design leaves out. A design can
  therefore lose agreement and keep power. It is a limit of the measure used
  here.
- **The human panel falls away faster than the chicken one at the same sites
  per Mb.** On 60 random sites per Mb with the defaults iHS has 0.26 against
  0.57. Counted in sites, the same density is a thinner slice of the human
  panel: 2.9% of its sites at 600 per Mb against 4.8% of the chicken
  panel's, and 0.29% against 0.48% at 60. Counted in scored loci it is the
  other way round. The whole human scan keeps 8,676,176 iHS loci of 60.3
  million sites (14%) and the whole chicken scan 9,601,817 of 11.9 million
  (80%), so that at 600 random sites per Mb an array keeps 15.1% as many iHS
  loci as the whole scan on the human panel and 5.0% on the chicken one. The
  panels also differ in haplotypes, 240 of YRI against 98. This run does not
  settle the cause.
- **On the even and common designs the cross-population statistics keep
  coverage where the single-population ones collapse; on the random design
  they fall too, less far.** On the human panel, even design at 10 sites per
  Mb with the defaults, XP-EHH, XP-nSL and Rsb keep a locus in 0.96 of
  windows each, against iHS 0.04, nSL 0.00 and unphased iHS 0.18. At 20 per
  Mb the three cross-population statistics are at 0.97 or better while iHS
  is at 0.76 and nSL at 0.27. On the common design at 10 sites per Mb with
  the defaults they keep a locus in 0.97, 0.96 and 0.96 of windows, against
  iHS 0.32. On random sites with the defaults XP-EHH, XP-nSL and Rsb keep a
  locus in 0.66, 0.65 and 0.54 of windows at 20 per Mb and in 0.16, 0.16 and
  0.09 at 10, against iHS 0.39 and 0.03 (Table 216). This run does not say
  why.

Limits:

- The chicken panel's top 1% is 19 windows, so that its shares move in steps
  of about 0.05; the human panel's is 55. There is one array a design and
  not repeated draws, so a design's own sampling is not measured. The human
  panel is a correctness and performance fixture of two populations, not a
  study panel.
- A window counts as reached with one locus of the array, while the whole
  panel's scan needs 100 there. At 10 sites per Mb on random sites with the
  fitted settings, the chicken panel's covered windows hold a median of 4
  iHS loci, and over half of them hold fewer than 5.
- Sites per Mb on the human panel count the joint rows of YRI and CEU, of
  which 14% get an iHS score, against 80% of the chicken panel's sites. The
  densities of the two panels are therefore not comparable as coverage of
  scored loci.
- The random arrays are nested. One uniform number a site is drawn once per
  chromosome, so that a sparser random array is a subset of a denser one,
  and the trend over densities is one realisation.

### 3.55 Which of the fitted settings does the work

The fitted settings of Section 3.53 are three options at once. The arrays
and panels of Section 3.54 were scanned again with each option set alone
(`prototype/evaluation/arrays_real.py`), on the random and even designs at
60, 20 and 10 sites per Mb. At 20 sites per Mb the three are:

- `gap-scale`: `--gap-scale` 250,000, where the default is 20,000.
- `max-gap`: `--max-gap` 1,000,000, where the default is 200,000.
- `max-ext-nSL`: `--max-extend-nsl` 20, where the default is 100.

`--max-extend-nsl` can move only nSL, unphased nSL and XP-nSL. For every
other statistic the `max-ext-nSL` rows repeat the defaults. The run took
362 s with 6 jobs for the 54 chromosomes.

The reading was fixed before the run: a setting carries the fitted settings'
gain in coverage where it alone recovers at least two thirds of it, and it is
reported as general only where that holds on both panels. Coverage is the
share of windows in which the array keeps a locus (Tables 217 and 218).

*Table 217. Share of windows in which the array keeps a locus, by the
settings taken apart, chicken.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| random 60 | default | 0.83 | 0.67 | 0.83 | 0.85 | 0.67 |
| random 60 | gap-scale | 0.83 | 0.67 | 0.83 | 0.85 | 0.67 |
| random 60 | max-gap | 0.91 | 0.80 | 0.91 | 0.93 | 0.81 |
| random 60 | max-ext-nSL | 0.83 | 0.76 | 0.83 | 0.85 | 0.76 |
| random 60 | fitted | 0.91 | 0.85 | 0.91 | 0.93 | 0.86 |
| random 20 | default | 0.28 | 0.00 | 0.29 | 0.37 | 0.00 |
| random 20 | gap-scale | 0.28 | 0.00 | 0.29 | 0.37 | 0.00 |
| random 20 | max-gap | 0.92 | 0.67 | 0.92 | 0.92 | 0.66 |
| random 20 | max-ext-nSL | 0.28 | 0.30 | 0.29 | 0.37 | 0.30 |
| random 20 | fitted | 0.92 | 0.88 | 0.92 | 0.92 | 0.88 |
| random 10 | default | 0.00 | 0.00 | 0.01 | 0.00 | 0.00 |
| random 10 | gap-scale | 0.00 | 0.00 | 0.01 | 0.00 | 0.00 |
| random 10 | max-gap | 0.88 | 0.56 | 0.88 | 0.89 | 0.57 |
| random 10 | max-ext-nSL | 0.00 | 0.00 | 0.01 | 0.00 | 0.00 |
| random 10 | fitted | 0.88 | 0.86 | 0.88 | 0.89 | 0.86 |
| even 60 | default | 0.96 | 0.86 | 0.96 | 0.97 | 0.88 |
| even 60 | gap-scale | 0.96 | 0.86 | 0.96 | 0.97 | 0.88 |
| even 60 | max-gap | 0.96 | 0.87 | 0.96 | 0.97 | 0.88 |
| even 60 | max-ext-nSL | 0.96 | 0.91 | 0.96 | 0.97 | 0.92 |
| even 60 | fitted | 0.96 | 0.91 | 0.96 | 0.97 | 0.92 |
| even 20 | default | 0.80 | 0.30 | 0.80 | 0.83 | 0.32 |
| even 20 | gap-scale | 0.80 | 0.30 | 0.80 | 0.83 | 0.32 |
| even 20 | max-gap | 0.95 | 0.74 | 0.96 | 0.96 | 0.77 |
| even 20 | max-ext-nSL | 0.80 | 0.76 | 0.80 | 0.83 | 0.77 |
| even 20 | fitted | 0.95 | 0.93 | 0.96 | 0.96 | 0.93 |
| even 10 | default | 0.19 | 0.00 | 0.22 | 0.23 | 0.00 |
| even 10 | gap-scale | 0.19 | 0.00 | 0.22 | 0.23 | 0.00 |
| even 10 | max-gap | 0.94 | 0.61 | 0.94 | 0.94 | 0.65 |
| even 10 | max-ext-nSL | 0.19 | 0.18 | 0.22 | 0.23 | 0.18 |
| even 10 | fitted | 0.94 | 0.92 | 0.94 | 0.94 | 0.92 |

*Table 218. As Table 217, human: the statistics of one population, then
those of two.*

| sites | settings | iHS | nSL | iHH12 | unph. iHS | unph. nSL |
|---|---|---|---|---|---|---|
| random 60 | default | 0.92 | 0.66 | 0.92 | 0.95 | 0.85 |
| random 60 | gap-scale | 0.92 | 0.66 | 0.92 | 0.95 | 0.85 |
| random 60 | max-gap | 0.96 | 0.88 | 0.96 | 0.97 | 0.94 |
| random 60 | max-ext-nSL | 0.92 | 0.74 | 0.92 | 0.95 | 0.86 |
| random 60 | fitted | 0.96 | 0.91 | 0.96 | 0.97 | 0.94 |
| random 20 | default | 0.39 | 0.05 | 0.42 | 0.56 | 0.22 |
| random 20 | gap-scale | 0.39 | 0.05 | 0.42 | 0.56 | 0.22 |
| random 20 | max-gap | 0.97 | 0.89 | 0.97 | 0.97 | 0.94 |
| random 20 | max-ext-nSL | 0.39 | 0.17 | 0.42 | 0.56 | 0.23 |
| random 20 | fitted | 0.97 | 0.94 | 0.97 | 0.97 | 0.95 |
| random 10 | default | 0.03 | 0.00 | 0.06 | 0.12 | 0.00 |
| random 10 | gap-scale | 0.03 | 0.00 | 0.06 | 0.12 | 0.00 |
| random 10 | max-gap | 0.93 | 0.84 | 0.93 | 0.93 | 0.89 |
| random 10 | max-ext-nSL | 0.03 | 0.02 | 0.06 | 0.12 | 0.02 |
| random 10 | fitted | 0.93 | 0.91 | 0.93 | 0.93 | 0.91 |
| even 60 | default | 0.98 | 0.92 | 0.98 | 0.98 | 0.95 |
| even 60 | gap-scale | 0.98 | 0.92 | 0.98 | 0.98 | 0.95 |
| even 60 | max-gap | 0.99 | 0.95 | 0.99 | 0.99 | 0.97 |
| even 60 | max-ext-nSL | 0.98 | 0.93 | 0.98 | 0.98 | 0.96 |
| even 60 | fitted | 0.99 | 0.96 | 0.99 | 0.99 | 0.97 |
| even 20 | default | 0.76 | 0.27 | 0.78 | 0.85 | 0.62 |
| even 20 | gap-scale | 0.76 | 0.27 | 0.78 | 0.85 | 0.62 |
| even 20 | max-gap | 0.98 | 0.93 | 0.98 | 0.99 | 0.96 |
| even 20 | max-ext-nSL | 0.76 | 0.55 | 0.78 | 0.85 | 0.63 |
| even 20 | fitted | 0.98 | 0.96 | 0.98 | 0.99 | 0.97 |
| even 10 | default | 0.04 | 0.00 | 0.09 | 0.18 | 0.00 |
| even 10 | gap-scale | 0.04 | 0.00 | 0.09 | 0.18 | 0.00 |
| even 10 | max-gap | 0.97 | 0.91 | 0.97 | 0.98 | 0.94 |
| even 10 | max-ext-nSL | 0.04 | 0.00 | 0.09 | 0.18 | 0.00 |
| even 10 | fitted | 0.97 | 0.96 | 0.97 | 0.98 | 0.96 |

| sites | settings | XP-EHH | XP-nSL | Rsb |
|---|---|---|---|---|
| random 60 | default | 0.95 | 0.95 | 0.93 |
| random 60 | gap-scale | 0.95 | 0.95 | 0.93 |
| random 60 | max-gap | 0.97 | 0.97 | 0.96 |
| random 60 | max-ext-nSL | 0.95 | 0.95 | 0.93 |
| random 60 | fitted | 0.97 | 0.97 | 0.96 |
| random 20 | default | 0.66 | 0.65 | 0.54 |
| random 20 | gap-scale | 0.66 | 0.65 | 0.54 |
| random 20 | max-gap | 0.97 | 0.96 | 0.96 |
| random 20 | max-ext-nSL | 0.66 | 0.66 | 0.54 |
| random 20 | fitted | 0.97 | 0.96 | 0.96 |
| random 10 | default | 0.16 | 0.16 | 0.09 |
| random 10 | gap-scale | 0.16 | 0.16 | 0.09 |
| random 10 | max-gap | 0.95 | 0.94 | 0.94 |
| random 10 | max-ext-nSL | 0.16 | 0.16 | 0.09 |
| random 10 | fitted | 0.95 | 0.94 | 0.94 |
| even 60 | default | 0.99 | 0.98 | 0.98 |
| even 60 | gap-scale | 0.99 | 0.98 | 0.98 |
| even 60 | max-gap | 0.99 | 0.99 | 0.99 |
| even 60 | max-ext-nSL | 0.99 | 0.98 | 0.98 |
| even 60 | fitted | 0.99 | 0.99 | 0.99 |
| even 20 | default | 0.98 | 0.97 | 0.97 |
| even 20 | gap-scale | 0.98 | 0.97 | 0.97 |
| even 20 | max-gap | 0.99 | 0.99 | 0.99 |
| even 20 | max-ext-nSL | 0.98 | 0.97 | 0.97 |
| even 20 | fitted | 0.99 | 0.99 | 0.99 |
| even 10 | default | 0.96 | 0.96 | 0.96 |
| even 10 | gap-scale | 0.96 | 0.96 | 0.96 |
| even 10 | max-gap | 0.98 | 0.98 | 0.98 |
| even 10 | max-ext-nSL | 0.96 | 0.96 | 0.96 |
| even 10 | fitted | 0.98 | 0.98 | 0.98 |

- **`--max-gap` carries the coverage for every statistic but nSL and
  unphased nSL, where it carries most of it in all but one cell and the
  remainder comes with `--max-extend-nsl`.** Over every statistic there are
  54 cells where the fitted settings gain at least 0.05 of coverage;
  `--max-gap` alone carries two thirds of the gain in 50 of them and all of
  it in 31 (over iHS, nSL and iHH12 alone, 26 of 29 and 18). The four
  exceptions are all on the chicken panel: nSL on 10 random sites per Mb
  (0.648 of the gain), nSL on 10 even sites (0.663), unphased nSL on 10
  random sites (0.660) and nSL on 60 even sites, where `--max-gap` carries
  0.111 and `--max-extend-nsl` alone 0.91. In the other three
  `--max-extend-nsl` alone recovers none of the gain or little of it (0.000
  for nSL and unphased nSL on 10 random sites, 0.192 for nSL on 10 even
  sites), and the rest comes from the two flags together. Only for nSL on 60
  even sites does `--max-extend-nsl` carry the gain by itself. With the
  defaults, `--max-gap` alone and the fitted settings, human iHS on 20
  random sites per Mb has a locus in 0.39, 0.97 and 0.97 of windows, chicken
  iHS on 10 random sites per Mb in 0.00, 0.88 and 0.88, and human nSL on 10
  even sites per Mb in 0.00, 0.91 and 0.96 (Tables 217 and 218).
- **For iHS and nSL, `--max-gap` alone also reaches the fitted settings'
  ranking, within 0.045.** On random sites at 20 and 10 per Mb the rank
  correlation with `--max-gap` alone, against that with the fitted settings,
  is 0.43 against 0.45 and 0.30 against 0.31 for chicken iHS, 0.29 against
  0.33 and 0.23 against 0.22 for chicken nSL, 0.14 against 0.13 and 0.08
  against 0.08 for human iHS, and 0.05 against 0.05 and 0.03 against 0.02
  for human nSL. iHH12 misses the 0.045: on 20 random sites per Mb the
  chicken panel has 0.622 with `--max-gap` alone against 0.807 (rank
  correlations from `bench/results/arrays_real/agreement.csv`; those of the
  part settings are not tabled).
- **`--gap-scale` alone changes the coverage in no cell, but it does change
  the scores.** Its coverage equals the defaults' in every cell of Tables
  217 and 218. Its rank correlation or its recovery of the top 1% differs
  from the defaults' in 48 of the 60 cells of the five statistics of one
  population, over both panels. The effect on the ranking is small and
  mixed, and clearly good only for iHH12 on the chicken panel: the rank
  correlation goes from 0.832 to 0.865 on 60 random sites per Mb and from
  0.805 to 0.874 on 10, and the share of the top 1% kept in the top 1% from
  0.368 to 0.579 on 60 even sites per Mb and from 0.000 to 0.211 on 20 (from
  `bench/results/arrays_real/agreement.csv`; the part settings' ranks and
  recoveries are not tabled).
- **`--max-extend-nsl` moves only the nSL statistics, as its definition says,
  and adds to what `--max-gap` gives nSL.** On 20 random sites per Mb chicken
  nSL has a locus in 0.00 of windows with the defaults, 0.67 with `--max-gap`
  alone, 0.30 with `--max-extend-nsl` alone and 0.88 with the fitted
  settings. It carries the gain of nSL or unphased nSL in three cells only,
  all chicken and even: 0.91 of it for nSL at 60 sites per Mb, 0.73 for nSL
  at 20 and 0.73 for unphased nSL at 20.

Limits:

- The measure is that of Section 3.54, agreement with the whole panel's scan
  and not power. This says which setting restores loci and ranking, not which
  finds a sweep.
- `max-ext-nSL` repeats the defaults for the statistics it cannot move.
- The fitted settings equal the defaults at 600 and 250 sites per Mb, so
  those densities are not in this section.

### 3.56 nSL's site limit on sparse panels

`--recommended` sets nSL's limit, `--max-extend-nsl`, to 200 sites. Section
3.18 evaluated that limit on sequence data only (Table 34; the real genomes
it was compared on have median gaps between loci of 41 and 156 bp, Table 33).
Two questions:

- **Question 1.** At which densities is the limit of 200 sites no worse than
  the default of 100?
- **Question 2.** On arrays of 60, 20 and 10 sites per Mb with the fitted
  `--max-gap`, which limit should go with it: 100, 200 or that of the fitted
  settings (the number of sites in 1 Mb, at most 100)?

The panels, the arrays, the normalisation, the windows and the measures are
those of Section 3.54, on the random and even designs, with
`prototype/evaluation/arrays_real.py`. The chicken panel is one population
and has nSL and unphased nSL; the human one has XP-nSL as well. One measure
is added, `have5`, the share of windows in which the array has at least 5
loci (`have` is the share with a locus). At all five densities each array
was scanned with the defaults (limit 100) and with a limit of 200. At 60, 20
and 10 sites per Mb it was also scanned with the fitted `--max-gap` alone
(limit 100), with a limit of 200 and with the fitted settings' limit (60, 20
and 10 sites), with `--max-extend-nsl` alone at the fitted settings' value
and with all the fitted settings. The last two decide nothing here (Section
3.55 takes the fitted settings apart). The references are the whole panel's
scan with the limit of 100 and with that of 200. The run took 822 s with 6
jobs for the 54 chromosomes. It measures agreement with the whole panel's
scan, not power.

The reading was fixed before the run. A cell is a panel, design, density and
statistic. For question 1, 200 holds in a cell if, against the limit of 100
on the same array and with the whole panel's scan at 100 as the reference,
`have`, `have5` and the rank correlation each fall by at most 0.02 and the
top-1% recovery by at most one window (1/19 on chicken, 1/55 on human). It
holds at a density if it holds in all of its cells. The densities from the
lowest one at which it holds upwards form the range where it holds, provided
it holds at every denser one; a failure above a density where it holds ends
the question as open. For question 2 the fitted settings' limit is chosen at
a density if it raises `have` or `have5` over `--max-gap` alone by at least
0.02 in at least 6 cells and lowers the top-1% recovery by more than one
window in none; otherwise the limit stays at 100. If a limit of 200 beat
both others by these terms in at least 6 cells of a density, the explanation
that a longer limit crosses more gaps would be rejected there.

*Table 219. nSL's limit of 100 / of 200 sites against the whole panel's scan
with 100, chicken. `r`: Spearman's rank correlation of the windows' scores;
top 1%: the share of the whole panel's top 1% of windows that the array has
in its own. At 10 sites per Mb neither limit scores a locus; those rows are
left out. "none": no rank correlation.*

| sites | statistic | have | have5 | r | top 1% |
|---|---|---|---|---|---|
| random 600 | nSL | 0.972 / 0.956 | 0.971 / 0.956 | 0.754 / 0.677 | 0.526 / 0.421 |
| random 600 | unph. nSL | 0.976 / 0.962 | 0.975 / 0.961 | 0.762 / 0.699 | 0.684 / 0.474 |
| random 250 | nSL | 0.933 / 0.902 | 0.932 / 0.898 | 0.641 / 0.572 | 0.579 / 0.368 |
| random 250 | unph. nSL | 0.936 / 0.905 | 0.935 / 0.903 | 0.673 / 0.602 | 0.474 / 0.421 |
| random 60 | nSL | 0.669 / 0.501 | 0.661 / 0.496 | 0.399 / 0.339 | 0.316 / 0.263 |
| random 60 | unph. nSL | 0.673 / 0.509 | 0.664 / 0.502 | 0.488 / 0.416 | 0.316 / 0.368 |
| random 20 | nSL | 0.000 / 0.000 | 0.000 / 0.000 | none | 0.000 / 0.000 |
| random 20 | unph. nSL | 0.000 / 0.000 | 0.000 / 0.000 | none | 0.000 / 0.000 |
| even 600 | nSL | 0.990 / 0.979 | 0.988 / 0.977 | 0.775 / 0.719 | 0.684 / 0.579 |
| even 600 | unph. nSL | 0.992 / 0.983 | 0.990 / 0.981 | 0.779 / 0.712 | 0.632 / 0.474 |
| even 250 | nSL | 0.972 / 0.944 | 0.971 / 0.944 | 0.667 / 0.602 | 0.474 / 0.421 |
| even 250 | unph. nSL | 0.975 / 0.951 | 0.975 / 0.950 | 0.666 / 0.608 | 0.526 / 0.316 |
| even 60 | nSL | 0.862 / 0.773 | 0.854 / 0.764 | 0.457 / 0.421 | 0.263 / 0.211 |
| even 60 | unph. nSL | 0.877 / 0.792 | 0.869 / 0.782 | 0.501 / 0.443 | 0.316 / 0.316 |
| even 20 | nSL | 0.296 / 0.141 | 0.278 / 0.128 | 0.229 / 0.193 | 0.105 / 0.000 |
| even 20 | unph. nSL | 0.316 / 0.169 | 0.296 / 0.153 | 0.235 / 0.100 | 0.000 / 0.000 |

*Table 220. As Table 219, human. At 10 sites per Mb nSL and unphased nSL
score no locus under either limit and have no rows.*

| sites | statistic | have | have5 | r | top 1% |
|---|---|---|---|---|---|
| random 600 | nSL | 0.985 / 0.977 | 0.984 / 0.976 | 0.557 / 0.543 | 0.327 / 0.309 |
| random 600 | unph. nSL | 0.987 / 0.982 | 0.986 / 0.981 | 0.525 / 0.516 | 0.236 / 0.200 |
| random 600 | XP-nSL | 0.990 / 0.990 | 0.990 / 0.990 | 0.563 / 0.554 | 0.236 / 0.273 |
| random 250 | nSL | 0.959 / 0.937 | 0.958 / 0.935 | 0.427 / 0.420 | 0.164 / 0.164 |
| random 250 | unph. nSL | 0.968 / 0.962 | 0.967 / 0.961 | 0.408 / 0.403 | 0.145 / 0.127 |
| random 250 | XP-nSL | 0.985 / 0.985 | 0.984 / 0.984 | 0.458 / 0.456 | 0.236 / 0.236 |
| random 60 | nSL | 0.657 / 0.581 | 0.645 / 0.570 | 0.162 / 0.155 | 0.000 / 0.000 |
| random 60 | unph. nSL | 0.851 / 0.850 | 0.834 / 0.832 | 0.218 / 0.218 | 0.073 / 0.073 |
| random 60 | XP-nSL | 0.951 / 0.951 | 0.943 / 0.943 | 0.235 / 0.236 | 0.145 / 0.145 |
| random 20 | nSL | 0.045 / 0.045 | 0.037 / 0.037 | 0.017 / 0.017 | 0.000 / 0.000 |
| random 20 | unph. nSL | 0.219 / 0.219 | 0.166 / 0.166 | 0.031 / 0.031 | 0.000 / 0.000 |
| random 20 | XP-nSL | 0.654 / 0.654 | 0.555 / 0.555 | 0.113 / 0.113 | 0.036 / 0.036 |
| random 10 | XP-nSL | 0.156 / 0.156 | 0.088 / 0.088 | 0.072 / 0.072 | 0.000 / 0.000 |
| even 600 | nSL | 0.987 / 0.979 | 0.986 / 0.978 | 0.518 / 0.512 | 0.364 / 0.327 |
| even 600 | unph. nSL | 0.989 / 0.986 | 0.988 / 0.985 | 0.476 / 0.466 | 0.200 / 0.182 |
| even 600 | XP-nSL | 0.991 / 0.991 | 0.991 / 0.991 | 0.546 / 0.538 | 0.273 / 0.255 |
| even 250 | nSL | 0.975 / 0.964 | 0.974 / 0.962 | 0.407 / 0.407 | 0.236 / 0.273 |
| even 250 | unph. nSL | 0.981 / 0.977 | 0.980 / 0.976 | 0.383 / 0.381 | 0.200 / 0.200 |
| even 250 | XP-nSL | 0.991 / 0.990 | 0.989 / 0.989 | 0.453 / 0.453 | 0.255 / 0.255 |
| even 60 | nSL | 0.916 / 0.898 | 0.912 / 0.893 | 0.166 / 0.164 | 0.036 / 0.036 |
| even 60 | unph. nSL | 0.953 / 0.951 | 0.948 / 0.946 | 0.230 / 0.229 | 0.091 / 0.091 |
| even 60 | XP-nSL | 0.984 / 0.984 | 0.982 / 0.982 | 0.249 / 0.249 | 0.236 / 0.236 |
| even 20 | nSL | 0.266 / 0.261 | 0.236 / 0.232 | -0.013 / -0.011 | 0.000 / 0.000 |
| even 20 | unph. nSL | 0.619 / 0.619 | 0.543 / 0.543 | 0.092 / 0.092 | 0.018 / 0.018 |
| even 20 | XP-nSL | 0.972 / 0.972 | 0.964 / 0.964 | 0.127 / 0.127 | 0.145 / 0.145 |
| even 10 | XP-nSL | 0.957 / 0.957 | 0.943 / 0.943 | 0.068 / 0.068 | 0.091 / 0.091 |

*Table 221. Median distance in bp between an array's sites (the median of the
chromosomes' medians, weighted by their sites).*

| sites | chicken, random | chicken, even | human, random | human, even |
|---|---|---|---|---|
| 600 | 938 | 1,668 | 883 | 1,701 |
| 250 | 2,344 | 4,001 | 2,144 | 4,009 |
| 60 | 10,122 | 16,667 | 9,432 | 16,670 |
| 20 | 30,883 | 50,003 | 29,329 | 50,000 |
| 10 | 63,165 | 100,002 | 59,421 | 100,008 |

*Table 222. Windows reached and top-1% recovery with the fitted `--max-gap`
and nSL's limit at 100 / 200 / the fitted settings' value, against the whole
panel's scan with 100, chicken.*

| sites | statistic | have | have5 | top 1% |
|---|---|---|---|---|
| random 60 | nSL | 0.801 / 0.702 / 0.853 | 0.793 / 0.695 / 0.846 | 0.263 / 0.211 / 0.263 |
| random 60 | unph. nSL | 0.806 / 0.709 / 0.858 | 0.797 / 0.701 / 0.848 | 0.316 / 0.368 / 0.368 |
| even 60 | nSL | 0.868 / 0.783 / 0.914 | 0.860 / 0.773 / 0.905 | 0.263 / 0.211 / 0.316 |
| even 60 | unph. nSL | 0.883 / 0.801 / 0.924 | 0.875 / 0.792 / 0.917 | 0.316 / 0.316 / 0.368 |
| random 20 | nSL | 0.667 / 0.562 / 0.879 | 0.565 / 0.468 / 0.751 | 0.158 / 0.105 / 0.211 |
| random 20 | unph. nSL | 0.665 / 0.549 / 0.880 | 0.564 / 0.458 / 0.752 | 0.158 / 0.105 / 0.263 |
| even 20 | nSL | 0.745 / 0.662 / 0.929 | 0.723 / 0.643 / 0.902 | 0.211 / 0.316 / 0.316 |
| even 20 | unph. nSL | 0.772 / 0.714 / 0.933 | 0.745 / 0.689 / 0.903 | 0.211 / 0.316 / 0.368 |
| random 10 | nSL | 0.561 / 0.513 / 0.865 | 0.246 / 0.226 / 0.398 | 0.263 / 0.263 / 0.316 |
| random 10 | unph. nSL | 0.571 / 0.518 / 0.865 | 0.248 / 0.224 / 0.397 | 0.211 / 0.158 / 0.158 |
| even 10 | nSL | 0.612 / 0.594 / 0.923 | 0.283 / 0.275 / 0.414 | 0.211 / 0.263 / 0.263 |
| even 10 | unph. nSL | 0.652 / 0.622 / 0.923 | 0.300 / 0.288 / 0.413 | 0.105 / 0.105 / 0.263 |

*Table 223. As Table 222, human.*

| sites | statistic | have | have5 | top 1% |
|---|---|---|---|---|
| random 60 | nSL | 0.878 / 0.848 / 0.908 | 0.871 / 0.842 / 0.901 | 0.036 / 0.036 / 0.036 |
| random 60 | unph. nSL | 0.937 / 0.934 / 0.942 | 0.928 / 0.925 / 0.933 | 0.073 / 0.073 / 0.073 |
| random 60 | XP-nSL | 0.971 / 0.971 / 0.972 | 0.966 / 0.966 / 0.966 | 0.164 / 0.164 / 0.164 |
| even 60 | nSL | 0.947 / 0.938 / 0.957 | 0.945 / 0.935 / 0.954 | 0.036 / 0.055 / 0.036 |
| even 60 | unph. nSL | 0.966 / 0.964 / 0.969 | 0.963 / 0.961 / 0.966 | 0.091 / 0.091 / 0.091 |
| even 60 | XP-nSL | 0.988 / 0.988 / 0.988 | 0.986 / 0.986 / 0.986 | 0.182 / 0.182 / 0.182 |
| random 20 | nSL | 0.895 / 0.892 / 0.942 | 0.739 / 0.737 / 0.778 | 0.018 / 0.018 / 0.036 |
| random 20 | unph. nSL | 0.935 / 0.935 / 0.946 | 0.772 / 0.772 / 0.780 | 0.055 / 0.055 / 0.055 |
| random 20 | XP-nSL | 0.961 / 0.961 / 0.962 | 0.883 / 0.883 / 0.885 | 0.091 / 0.091 / 0.091 |
| even 20 | nSL | 0.932 / 0.932 / 0.960 | 0.885 / 0.885 / 0.912 | 0.036 / 0.036 / 0.055 |
| even 20 | unph. nSL | 0.959 / 0.959 / 0.966 | 0.911 / 0.911 / 0.918 | 0.036 / 0.036 / 0.055 |
| even 20 | XP-nSL | 0.987 / 0.987 / 0.989 | 0.979 / 0.979 / 0.980 | 0.109 / 0.109 / 0.127 |
| random 10 | nSL | 0.837 / 0.836 / 0.913 | 0.332 / 0.332 / 0.364 | 0.018 / 0.018 / 0.036 |
| random 10 | unph. nSL | 0.889 / 0.889 / 0.912 | 0.354 / 0.354 / 0.364 | 0.018 / 0.018 / 0.018 |
| random 10 | XP-nSL | 0.939 / 0.939 / 0.942 | 0.545 / 0.545 / 0.547 | 0.018 / 0.018 / 0.018 |
| even 10 | nSL | 0.906 / 0.906 / 0.960 | 0.197 / 0.197 / 0.211 | 0.036 / 0.036 / 0.036 |
| even 10 | unph. nSL | 0.945 / 0.945 / 0.960 | 0.207 / 0.207 / 0.211 | 0.036 / 0.036 / 0.018 |
| even 10 | XP-nSL | 0.979 / 0.979 / 0.984 | 0.962 / 0.962 / 0.966 | 0.091 / 0.091 / 0.091 |

- **Question 1 is open by the rule: 200 sites hold at 10 sites per Mb and
  fail at every denser one.** They hold in 10 of 10 cells at 10, 8 of 10 at
  20, 5 at 60, 5 at 250 and 4 at 600. Every failing cell is nSL or unphased
  nSL. At 600 the four chicken cells fail on the rank correlation and the
  top-1% recovery, and two human cells on the recovery alone, by two windows
  each. At 250 and at 60 the failing cells are all four of chicken's and
  human nSL on random sites, the latter on `have` and `have5` alone. At 20
  they are chicken's two on even sites (Tables 219 and 220). At 600 sites per
  Mb the four chicken cells lose, with the limit of 200, 0.056 to 0.077 of
  rank correlation against the whole scan with 100, 0.046 to 0.068 against
  the one with 200.
- **A density has 10 cells, and empty cells count as holding.** The chicken
  panel has one population and so no XP-nSL. The rule did not foresee
  either. At 10 sites per Mb, where 200 sites hold, eight of the ten cells
  score no locus under either limit, and the other two, XP-nSL, have the
  same values under both.
- **XP-nSL has the same values under both limits at 20 and 10 sites per Mb;
  at 250 and 60 they differ by at most 0.002, with the same top-1%
  recovery** (Table 220).
- **The result is the same against the whole panel's scan with a limit of
  200.** Each density has the same failing cells. For chicken nSL on 600
  random sites per Mb, for example, the rank correlation with that scan is
  0.795 with a limit of 100 on the array and 0.727 with 200.
- **The fitted settings' limit raises coverage over `--max-gap` alone in half
  of the cells or more.** It raises `have` or `have5` by 0.02 or more in 5 of
  10 cells at 60 sites per Mb, 6 at 20 and 7 at 10, and lowers the top-1%
  recovery by more than one window in none. By the rule it is chosen at 20
  and 10 sites per Mb and not at 60. The rule's 6 cells were meant as half
  of a density's cells, and 5 of 10 is half.
- **A limit of 200 with `--max-gap` beats neither other limit by the rule's
  terms in any cell** (Tables 222 and 223).

Limits:

- The measure is agreement with the whole panel's scan, not power. It does
  not say which limit finds a sweep.
- There is one array of each design, and the random arrays are nested, as in
  Section 3.54.
- The densest array tested, 600 random sites per Mb, has a median gap of
  about 0.9 kb (Table 221). Nothing between the 156 bp of Table 33 and that
  is measured.
- The top-1% recovery moves in steps of one window, 1/19 on chicken and 1/55
  on human.

### 3.57 nSL's site limit with data errors

`--recommended` sets nSL's limit, `--max-extend-nsl`, to 200 sites. Section
3.18 evaluated that limit on simulations without errors (Table 34). Two
questions, and a check of the false-positive rate:

- **Question 1.** With each kind of error, do 200 sites beat or equal 100 on
  the mean power of the seven sweep types at 1% FPR, per rates and panel
  size? It decides for phased nSL only. Unphased nSL is reported.
- **Question 2.** Under errors, do 50 sites still beat 100 on the old sweep,
  and 200 beat 100 on soft sweeps from 1% (the mean of the two)? How do errors
  move each, at 50 and at 200 sites?
- **The false-positive rate.** Each cell's cutoff is the 0.99 quantile of its
  own null, so the rate is 1% by construction. What is checked is whether that
  cutoff is stable, and what a null without phase switches gives on data with
  them.

The design is Table 34's (`prototype/tune.py nsl`): regions at constant size
with 1 Mb added on each side, human and chicken rates, 100 and 1,000
haplotypes, a neutral set and seven sweeps. These are the ongoing hard sweep
to 0.7 with *s* 0.01, the complete hard sweep with *s* 0.05, the old complete
sweep with *s* 0.01 and age 2,000, and soft sweeps from 1% and from 5% to 0.9
and to fixation. Each panel has 2,000 neutral replicates and 400 of each
sweep. The first 500 and 200 of them are those of Tables 34 and 37.

The errors are those of Section 3.6 (Table 4), injected into the simulated
panel as there, and the two realistic ones together (Table 224). They can fall
at any polymorphic site of the region and its flanks, and at no monomorphic
one. They are drawn from the scenario, the error and the replicate number. So
every limit of a replicate sees the same errors and every condition the same
genealogy, and all differences are paired by replicate. nSL ran under the six
conditions at 25, 50, 100, 200 and 400 sites. Unphased nSL ran under none,
g0.001 and g0.01. Under both (Table 224) it is read as g0.001, because phase
switches leave the genotypes, and so unphased nSL, as they were (a test of the
runner asserts this). 1,600 sites were left out: at 1,000 haplotypes they take
6.6–7.0 times the EHH work of 100 (Table 34).

The score is Table 34's. nSL is standardised in 100 frequency bins (loci in
bins of fewer than 20 are dropped) of the null with the same errors, at the
same limit, rates and panel size. A replicate's score is the share of loci
with |z| ≥ 2 within 250 kb of the site, and 0 without loci. The cutoff is the
null's 0.99 quantile, and power is the share of a sweep's replicates strictly
above it. A cell is a statistic, condition, rates and panel size. The 95%
intervals are percentile intervals from 4,000 bootstrap resamples of the
null's and each sweep's replicates, with one set of indices per panel shared
by every limit, condition and statistic. The cutoff is recomputed in each
resample and the frequency bins are not. Recomputing the bins as well, in
three cells, moves an interval's ends by at most 0.0021 and changes its width
by −2% to +5% (`bench/results/nsl_errors/audit1/bootbins_*.out`). It used a
development build after houki 1.4.0, and msprime 1.4.4.

*Table 224. Error conditions. The rates are those of Table 4; both is
g0.001+p0.01 in the run's files.*

| label | errors | kind |
|---|---|---|
| none | none | |
| g0.001 | genotype errors at 0.1% | realistic |
| p0.01 | phase switches at 1% of heterozygous sites | realistic |
| both | the errors of g0.001, then the switches of p0.01, each drawn as alone | realistic |
| g0.01 | genotype errors at 1% | stress test |
| p0.05 | phase switches at 5% | stress test |

The reading was fixed before the run. A paired difference reads as the first
of these that applies:

1. **no evidence**: both powers at or below 0.02, or both at or above 0.98;
2. **unmoved**: the region scores of the null and of the sweeps compared are
   the same at both limits in every replicate;
3. **worse**: the interval's upper end is below −0.02;
4. **slightly worse**: the upper end is below 0;
5. **beats**: the lower end is above 0;
6. **equal**: the interval lies within ±0.03;
7. **not worse**: the lower end is at −0.03 or above;
8. **open**: otherwise.

The margin of 0.03 was set above the expected half-width of the interval of
the mean of seven, about 0.02, so that "equal" can be reached. 200 sites hold
in a cell if it reads beats, equal, not worse or slightly worse. For Question
1 a statistic and condition have four cells, and the answer is the first that
applies: no evidence (fewer than three cells with evidence), no (a cell reads
worse), keeps gain (200 beats 100 in all four cells), yes (every cell with
evidence holds), or open. Requiring all four cells keeps a single cell read as
beats by chance from giving "keeps gain"; a single cell that reads worse still
gives "no". The action rule, for phased nSL: `--recommended`'s 200 stands if
Question 1 reads yes or keeps gain at each realistic condition (g0.001, p0.01,
both). A no at a realistic condition reopens it, for the user. A no under
stress only is a finding and changes nothing. Any other answer at a realistic
condition goes to the user, with the recommendation unchanged meanwhile. For
Question 2, a statistic, condition and sweep group read no evidence with fewer
than two cells with evidence, no if a cell reads worse, yes if more than half
of the cells with evidence beat, and at least two, and open otherwise. If a
condition's mean hold-out false-positive rate (the cutoff from one half of the
null, the share of the other half above it, both ways averaged) exceeded 0.02,
its answers would be open. Beside each difference under errors the tables give
the same difference minus that without errors. It decides nothing, and neither
do 400 against 100 sites at chicken rates, the ongoing sweep alone or the
nulls with switches against the clean null's cutoff.

The check passed. The clean condition, recomputed on the first 500 neutral
and 200 sweep replicates alone, matches Tables 34 and 37 exactly in all 40
rows compared (two statistics, four panels, five limits). The null's own
false-positive rate is 0.010 in every cell. The mean hold-out rate of a
statistic and condition is 0.0108 to 0.0122, the largest cell's 0.018 (nSL,
p0.01, chicken rates, 100 haplotypes, 25 sites). No cell's null has fewer than
0.005 of its replicates above its cutoff, so no cell is conservative from
ties. An independent recomputation from the stored chunks
(`bench/results/nsl_errors/audit1/analyse.py`) gives the same powers, null
and hold-out rates in all 120 nSL cells and the same 24 cells of Table 225,
its own bootstrap within 0.0016 of each interval's ends and every reading the
same. Fresh houki runs on two replicates (`audit1/fresh.py`: a neutral one at
human rates and 100 haplotypes under none, p0.01 and both, and a soft sweep at
chicken rates and 100 haplotypes under none and g0.01) are bit-identical to
the stored chunks. One replicate of the 19,200 (the complete hard sweep,
human rates, 1,000 haplotypes) keeps fewer loci at each longer limit, from a
gap or the data's end near the site. It has no loci within 250 kb at 100 to
400 sites and scores 0 there under every condition, which is negligible here.
Every table of the run is in `bench/results/nsl_errors/tables.md`, and
its powers per sweep in `power.tsv` there.

*Table 225. nSL's mean power over the seven sweep types at 1% FPR with 100
and 200 sites, their paired difference with its 95% interval and its reading,
and that difference minus the same without errors ("minus none"). Without
errors 200 sites beat 100 in every cell.*

| errors | rates | n | 100 | 200 | 200 − 100 | reading | minus none |
|---|---|---|---|---|---|---|---|
| none | human | 100 | 0.423 | 0.458 | +0.035 [+0.017, +0.052] | beats |  |
|  |  | 1,000 | 0.405 | 0.454 | +0.049 [+0.030, +0.067] | beats |  |
|  | chicken | 100 | 0.430 | 0.463 | +0.033 [+0.021, +0.058] | beats |  |
|  |  | 1,000 | 0.430 | 0.458 | +0.027 [+0.014, +0.046] | beats |  |
| g0.001 | human | 100 | 0.416 | 0.454 | +0.038 [+0.016, +0.050] | beats | +0.003 [−0.020, +0.019] |
|  |  | 1,000 | 0.409 | 0.453 | +0.043 [+0.029, +0.059] | beats | −0.006 [−0.020, +0.007] |
|  | chicken | 100 | 0.424 | 0.463 | +0.039 [+0.017, +0.059] | beats | +0.006 [−0.018, +0.021] |
|  |  | 1,000 | 0.430 | 0.461 | +0.031 [+0.014, +0.044] | beats | +0.004 [−0.012, +0.010] |
| p0.01 | human | 100 | 0.419 | 0.440 | +0.021 [+0.010, +0.041] | beats | −0.014 [−0.029, +0.011] |
|  |  | 1,000 | 0.410 | 0.444 | +0.034 [+0.019, +0.048] | beats | −0.015 [−0.032, +0.003] |
|  | chicken | 100 | 0.419 | 0.443 | +0.023 [+0.013, +0.043] | beats | −0.010 [−0.033, +0.008] |
|  |  | 1,000 | 0.429 | 0.456 | +0.027 [+0.004, +0.040] | beats | −0.000 [−0.033, +0.016] |
| both | human | 100 | 0.407 | 0.435 | +0.028 [+0.010, +0.046] | beats | −0.007 [−0.031, +0.017] |
|  |  | 1,000 | 0.406 | 0.436 | +0.030 [+0.013, +0.042] | beats | −0.020 [−0.041, −0.001] |
|  | chicken | 100 | 0.416 | 0.444 | +0.028 [+0.007, +0.043] | beats | −0.005 [−0.034, +0.012] |
|  |  | 1,000 | 0.427 | 0.454 | +0.027 [+0.005, +0.036] | beats | −0.000 [−0.033, +0.012] |
| g0.01 | human | 100 | 0.399 | 0.404 | +0.004 [−0.009, +0.022] | equal | −0.030 [−0.052, −0.007] |
|  |  | 1,000 | 0.406 | 0.422 | +0.016 [+0.008, +0.029] | beats | −0.033 [−0.051, −0.011] |
|  | chicken | 100 | 0.405 | 0.411 | +0.006 [−0.000, +0.020] | equal | −0.027 [−0.051, −0.009] |
|  |  | 1,000 | 0.432 | 0.439 | +0.006 [−0.003, +0.021] | equal | −0.021 [−0.037, −0.004] |
| p0.05 | human | 100 | 0.401 | 0.420 | +0.019 [+0.002, +0.033] | beats | −0.016 [−0.039, +0.006] |
|  |  | 1,000 | 0.396 | 0.415 | +0.018 [+0.005, +0.025] | beats | −0.031 [−0.054, −0.014] |
|  | chicken | 100 | 0.417 | 0.436 | +0.019 [+0.003, +0.036] | beats | −0.014 [−0.044, +0.005] |
|  |  | 1,000 | 0.422 | 0.442 | +0.019 [+0.009, +0.029] | beats | −0.008 [−0.031, +0.008] |

*Table 226. Question 1 by statistic and condition: the readings of the four
cells, the range of 200 − 100 over them, and the answer. No cell reads
slightly worse, open, worse, no evidence or unmoved. Unphased nSL under both
is its g0.001 cells, and decides nothing.*

| statistic | errors | kind | beats | equal | not worse | 200 − 100 | Q1 |
|---|---|---|---|---|---|---|---|
| nSL | none | | 4 | 0 | 0 | +0.027 to +0.049 | keeps gain |
| | g0.001 | realistic | 4 | 0 | 0 | +0.031 to +0.043 | keeps gain |
| | p0.01 | realistic | 4 | 0 | 0 | +0.021 to +0.034 | keeps gain |
| | both | realistic | 4 | 0 | 0 | +0.027 to +0.030 | keeps gain |
| | g0.01 | stress test | 1 | 3 | 0 | +0.004 to +0.016 | yes |
| | p0.05 | stress test | 4 | 0 | 0 | +0.018 to +0.019 | keeps gain |
| unph. nSL | none | | 2 | 1 | 1 | +0.006 to +0.034 | yes |
| | g0.001 | realistic | 3 | 1 | 0 | +0.012 to +0.039 | yes |
| | both | realistic | 3 | 1 | 0 | +0.012 to +0.039 | yes |
| | g0.01 | stress test | 1 | 3 | 0 | +0.002 to +0.011 | yes |

*Table 227. Question 2: 50 − 100 sites on the old sweep and 200 − 100 on
soft sweeps from 1%, the range over the cells with evidence, how many of them
beat, and the answer. The cells that do not beat read not worse or equal.
Unphased nSL's old sweep has no evidence at 100 haplotypes without errors
(both cells) and at human rates and 100 haplotypes with errors (power at or
below 0.02 at both limits).*

| statistic | errors | old, 50 − 100 | beats | Q2 | soft 1%, 200 − 100 | beats | Q2 |
|---|---|---|---|---|---|---|---|
| nSL | none | +0.072 to +0.087 | 4 of 4 | yes | +0.109 to +0.166 | 4 of 4 | yes |
| | g0.001 | +0.068 to +0.085 | 4 of 4 | yes | +0.113 to +0.151 | 4 of 4 | yes |
| | p0.01 | +0.062 to +0.075 | 4 of 4 | yes | +0.076 to +0.123 | 4 of 4 | yes |
| | both | +0.055 to +0.067 | 4 of 4 | yes | +0.084 to +0.104 | 4 of 4 | yes |
| | g0.01 | +0.020 to +0.080 | 3 of 4 | yes | +0.025 to +0.060 | 3 of 4 | yes |
| | p0.05 | +0.035 to +0.060 | 3 of 4 | yes | +0.051 to +0.074 | 4 of 4 | yes |
| unph. nSL | none | +0.032 to +0.050 | 1 of 2 | open | +0.027 to +0.122 | 4 of 4 | yes |
| | g0.001, both | +0.002 to +0.048 | 1 of 3 | open | +0.036 to +0.125 | 4 of 4 | yes |
| | g0.01 | −0.008 to +0.002 | 0 of 3 | open | +0.007 to +0.027 | 2 of 4 | open |

*Table 228. Power at 1% FPR on the old sweep at 50 sites / on soft sweeps
from 1% at 200 sites, by condition, rates and haplotypes.*

| statistic | errors | human, 100 | human, 1,000 | chicken, 100 | chicken, 1,000 |
|---|---|---|---|---|---|
| nSL | none | 0.125 / 0.536 | 0.122 / 0.556 | 0.150 / 0.559 | 0.188 / 0.546 |
| | g0.001 | 0.110 / 0.525 | 0.128 / 0.549 | 0.145 / 0.559 | 0.193 / 0.550 |
| | p0.01 | 0.125 / 0.489 | 0.142 / 0.509 | 0.188 / 0.477 | 0.225 / 0.509 |
| | both | 0.120 / 0.469 | 0.142 / 0.482 | 0.177 / 0.479 | 0.215 / 0.499 |
| | g0.01 | 0.083 / 0.381 | 0.138 / 0.434 | 0.138 / 0.387 | 0.235 / 0.459 |
| | p0.05 | 0.135 / 0.416 | 0.200 / 0.389 | 0.212 / 0.435 | 0.268 / 0.439 |
| unph. nSL | none | 0.013 / 0.254 | 0.147 / 0.414 | 0.015 / 0.139 | 0.203 / 0.427 |
| | g0.001, both | 0.018 / 0.240 | 0.138 / 0.401 | 0.022 / 0.138 | 0.200 / 0.415 |
| | g0.01 | 0.018 / 0.212 | 0.092 / 0.216 | 0.028 / 0.189 | 0.160 / 0.250 |

*Table 229. 400 sites against 100 at chicken rates, mean of seven, read by
Question 1's rule; it decides nothing. Columns as in Table 225. Unphased nSL
under both is as under g0.001.*

| statistic | errors | n | 100 | 400 | 400 − 100 | reading | minus none |
|---|---|---|---|---|---|---|---|
| nSL | none | 100 | 0.430 | 0.490 | +0.059 [+0.038, +0.088] | beats |  |
|  |  | 1,000 | 0.430 | 0.508 | +0.078 [+0.058, +0.100] | beats |  |
|  | g0.001 | 100 | 0.424 | 0.485 | +0.060 [+0.036, +0.091] | beats | +0.001 [−0.019, +0.030] |
|  |  | 1,000 | 0.430 | 0.500 | +0.070 [+0.049, +0.089] | beats | −0.008 [−0.020, +0.003] |
|  | p0.01 | 100 | 0.419 | 0.464 | +0.045 [+0.032, +0.068] | beats | −0.014 [−0.040, +0.014] |
|  |  | 1,000 | 0.429 | 0.466 | +0.037 [+0.019, +0.061] | beats | −0.040 [−0.062, −0.014] |
|  | both | 100 | 0.416 | 0.465 | +0.049 [+0.027, +0.059] | beats | −0.010 [−0.045, +0.007] |
|  |  | 1,000 | 0.427 | 0.465 | +0.039 [+0.017, +0.050] | beats | −0.039 [−0.066, −0.021] |
|  | g0.01 | 100 | 0.405 | 0.419 | +0.014 [+0.003, +0.026] | beats | −0.046 [−0.076, −0.023] |
|  |  | 1,000 | 0.432 | 0.445 | +0.013 [+0.001, +0.026] | beats | −0.065 [−0.086, −0.045] |
|  | p0.05 | 100 | 0.417 | 0.451 | +0.034 [+0.017, +0.054] | beats | −0.025 [−0.056, +0.004] |
|  |  | 1,000 | 0.422 | 0.456 | +0.034 [+0.022, +0.050] | beats | −0.044 [−0.069, −0.016] |
| unph. nSL | none | 100 | 0.237 | 0.231 | −0.006 [−0.032, +0.019] | open |  |
|  |  | 1,000 | 0.395 | 0.462 | +0.067 [+0.050, +0.086] | beats |  |
|  | g0.001 | 100 | 0.232 | 0.251 | +0.019 [+0.000, +0.033] | beats | +0.025 [−0.002, +0.051] |
|  |  | 1,000 | 0.395 | 0.450 | +0.055 [+0.047, +0.075] | beats | −0.012 [−0.025, +0.007] |
|  | g0.01 | 100 | 0.275 | 0.284 | +0.010 [−0.000, +0.021] | equal | +0.015 [−0.010, +0.045] |
|  |  | 1,000 | 0.367 | 0.375 | +0.008 [−0.000, +0.016] | equal | −0.059 [−0.081, −0.042] |

*Table 230. The share of the replicates of a null with phase switches that lie
above the 0.99 quantile of the null without errors, nSL, by limit. Each null
is standardised in its own frequency bins, as with a simulated null without
switches.*

| errors | rates | n | 25 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|---|---|
| p0.01 | human | 100 | 0.0095 | 0.0110 | 0.0080 | 0.0065 | 0.0085 |
| p0.01 | human | 1,000 | 0.0100 | 0.0090 | 0.0085 | 0.0080 | 0.0070 |
| p0.01 | chicken | 100 | 0.0075 | 0.0060 | 0.0075 | 0.0075 | 0.0050 |
| p0.01 | chicken | 1,000 | 0.0095 | 0.0095 | 0.0095 | 0.0075 | 0.0100 |
| p0.05 | human | 100 | 0.0055 | 0.0080 | 0.0060 | 0.0040 | 0.0035 |
| p0.05 | human | 1,000 | 0.0105 | 0.0095 | 0.0045 | 0.0050 | 0.0045 |
| p0.05 | chicken | 100 | 0.0050 | 0.0040 | 0.0040 | 0.0025 | 0.0020 |
| p0.05 | chicken | 1,000 | 0.0100 | 0.0085 | 0.0080 | 0.0060 | 0.0060 |
| both | human | 100 | 0.0065 | 0.0090 | 0.0060 | 0.0065 | 0.0075 |
| both | human | 1,000 | 0.0090 | 0.0095 | 0.0075 | 0.0080 | 0.0070 |
| both | chicken | 100 | 0.0070 | 0.0055 | 0.0055 | 0.0060 | 0.0045 |
| both | chicken | 1,000 | 0.0085 | 0.0100 | 0.0090 | 0.0075 | 0.0075 |

*Table 231. Power of nSL at 1% FPR by `--max-extend-nsl` without errors, on
2,000 neutral replicates and 400 a sweep, 100 / 1,000 haplotypes. EHH work is
relative to 100 sites under the same condition. Columns as in Table 34.*

| rates | sites | EHH work | hard | old | soft from 1% | soft from 5% | mean of seven |
|---|---|---|---|---|---|---|---|
| human | 25 | 0.41/0.31 | 0.944/0.955 | 0.168/0.203 | 0.195/0.179 | 0.018/0.010 | 0.354/0.356 |
|  | 50 | 0.66/0.56 | 0.973/0.980 | 0.125/0.122 | 0.305/0.281 | 0.036/0.018 | 0.393/0.383 |
|  | 100 | 1.00/1.00 | 0.975/0.981 | 0.045/0.050 | 0.427/0.390 | 0.056/0.020 | 0.423/0.405 |
|  | 200 | 1.41/1.74 | 0.969/0.985 | 0.028/0.035 | 0.536/0.556 | 0.084/0.030 | 0.458/0.454 |
|  | 400 | 1.84/2.92 | 0.948/0.985 | 0.015/0.022 | 0.566/0.666 | 0.105/0.073 | 0.465/0.496 |
| chicken | 25 | 0.46/0.37 | 0.960/0.959 | 0.247/0.273 | 0.209/0.216 | 0.022/0.016 | 0.376/0.379 |
|  | 50 | 0.69/0.61 | 0.976/0.972 | 0.150/0.188 | 0.305/0.306 | 0.026/0.019 | 0.395/0.397 |
|  | 100 | 1.00/1.00 | 0.985/0.991 | 0.075/0.100 | 0.440/0.434 | 0.044/0.031 | 0.430/0.430 |
|  | 200 | 1.41/1.65 | 0.986/0.994 | 0.035/0.052 | 0.559/0.546 | 0.059/0.036 | 0.463/0.458 |
|  | 400 | 1.92/2.71 | 0.981/0.994 | 0.013/0.043 | 0.639/0.688 | 0.087/0.075 | 0.490/0.508 |

*Table 232. As Table 231, with both (g0.001 and p0.01).*

| rates | sites | EHH work | hard | old | soft from 1% | soft from 5% | mean of seven |
|---|---|---|---|---|---|---|---|
| human | 25 | 0.38/0.26 | 0.939/0.954 | 0.177/0.220 | 0.200/0.189 | 0.014/0.011 | 0.355/0.361 |
|  | 50 | 0.63/0.52 | 0.961/0.979 | 0.120/0.142 | 0.290/0.275 | 0.024/0.020 | 0.381/0.384 |
|  | 100 | 1.00/1.00 | 0.971/0.984 | 0.055/0.080 | 0.385/0.379 | 0.042/0.020 | 0.407/0.406 |
|  | 200 | 1.40/1.85 | 0.969/0.988 | 0.045/0.062 | 0.469/0.482 | 0.062/0.025 | 0.435/0.436 |
|  | 400 | 1.63/3.02 | 0.964/0.985 | 0.040/0.060 | 0.514/0.538 | 0.066/0.029 | 0.447/0.452 |
| chicken | 25 | 0.38/0.27 | 0.959/0.963 | 0.247/0.287 | 0.228/0.220 | 0.030/0.018 | 0.383/0.384 |
|  | 50 | 0.63/0.52 | 0.971/0.974 | 0.177/0.215 | 0.290/0.307 | 0.030/0.020 | 0.394/0.402 |
|  | 100 | 1.00/1.00 | 0.980/0.981 | 0.110/0.160 | 0.383/0.405 | 0.038/0.028 | 0.416/0.427 |
|  | 200 | 1.47/1.84 | 0.983/0.990 | 0.080/0.125 | 0.479/0.499 | 0.051/0.037 | 0.444/0.454 |
|  | 400 | 1.88/3.07 | 0.980/0.991 | 0.065/0.095 | 0.549/0.546 | 0.065/0.044 | 0.465/0.465 |

*Table 233. As Table 231, with g0.01.*

| rates | sites | EHH work | hard | old | soft from 1% | soft from 5% | mean of seven |
|---|---|---|---|---|---|---|---|
| human | 25 | 0.37/0.25 | 0.938/0.961 | 0.142/0.198 | 0.199/0.198 | 0.020/0.015 | 0.351/0.364 |
|  | 50 | 0.64/0.51 | 0.958/0.981 | 0.083/0.138 | 0.269/0.290 | 0.035/0.018 | 0.372/0.388 |
|  | 100 | 1.00/1.00 | 0.963/0.982 | 0.062/0.090 | 0.356/0.374 | 0.048/0.020 | 0.399/0.406 |
|  | 200 | 1.27/1.90 | 0.961/0.984 | 0.045/0.072 | 0.381/0.434 | 0.048/0.024 | 0.404/0.422 |
|  | 400 | 1.32/2.83 | 0.959/0.985 | 0.045/0.077 | 0.396/0.454 | 0.051/0.022 | 0.408/0.429 |
| chicken | 25 | 0.36/0.25 | 0.958/0.969 | 0.188/0.312 | 0.225/0.246 | 0.026/0.025 | 0.372/0.399 |
|  | 50 | 0.62/0.50 | 0.979/0.984 | 0.138/0.235 | 0.290/0.325 | 0.030/0.030 | 0.391/0.416 |
|  | 100 | 1.00/1.00 | 0.981/0.991 | 0.087/0.155 | 0.354/0.414 | 0.039/0.030 | 0.405/0.432 |
|  | 200 | 1.35/1.92 | 0.979/0.992 | 0.055/0.110 | 0.387/0.459 | 0.044/0.029 | 0.411/0.439 |
|  | 400 | 1.46/3.03 | 0.981/0.992 | 0.060/0.107 | 0.405/0.478 | 0.049/0.033 | 0.419/0.445 |

*Table 234. nSL without errors, by the replicates used: (a) 500 neutral and
200 a sweep, as in Table 34; (b) 2,000 and 200; (c) 500 and 400; (d) 2,000 and
400, as in Table 231. Mean of seven at 1% FPR, the cutoff of (a) and (b), and
over four disjoint blocks of 500 neutral replicates (400 a sweep) the range of
the mean of seven and of the old sweep. From
`bench/results/nsl_errors/audit1/subsets.out` (`subsets.py`).*

| panel | sites | mean (a) / (b) / (c) / (d) | cutoff (a) / (b) | blocks: mean | blocks: old |
|---|---|---|---|---|---|
| human, 100 | 50 | 0.421 / 0.399 / 0.415 / 0.393 | 0.118 / 0.128 | 0.049 | 0.057 |
|  | 100 | 0.450 / 0.434 / 0.438 / 0.423 | 0.140 / 0.146 | 0.030 | 0.017 |
|  | 200 | 0.476 / 0.469 / 0.466 / 0.458 | 0.153 / 0.157 | 0.010 | 0.000 |
| human, 1,000 | 50 | 0.335 / 0.381 / 0.339 / 0.383 | 0.179 / 0.141 | 0.055 | 0.092 |
|  | 100 | 0.397 / 0.406 / 0.395 / 0.405 | 0.178 / 0.164 | 0.029 | 0.018 |
|  | 200 | 0.442 / 0.456 / 0.441 / 0.454 | 0.188 / 0.176 | 0.033 | 0.025 |
| chicken, 100 | 50 | 0.409 / 0.391 / 0.411 / 0.395 | 0.110 / 0.117 | 0.041 | 0.087 |
|  | 100 | 0.434 / 0.428 / 0.436 / 0.430 | 0.125 / 0.129 | 0.029 | 0.048 |
|  | 200 | 0.491 / 0.464 / 0.485 / 0.463 | 0.129 / 0.140 | 0.033 | 0.030 |
| chicken, 1,000 | 50 | 0.399 / 0.399 / 0.397 / 0.397 | 0.121 / 0.122 | 0.031 | 0.068 |
|  | 100 | 0.435 / 0.431 / 0.435 / 0.430 | 0.127 / 0.134 | 0.035 | 0.070 |
|  | 200 | 0.452 / 0.454 / 0.456 / 0.458 | 0.149 / 0.153 | 0.015 | 0.007 |

- **At every realistic condition 200 sites beat 100 in all four cells, so
  Question 1 reads "keeps gain", and by the action rule fixed before the run
  `--recommended`'s 200 stands.** On the mean of seven at 1% FPR, 200 − 100 is
  +0.031 to +0.043 with g0.001, +0.021 to +0.034 with p0.01 and +0.027 to
  +0.030 with both, against +0.027 to +0.049 without errors. Under stress,
  Question 1 reads "keeps gain" with p0.05 (+0.018 to +0.019) and "yes" with
  g0.01, where one cell beats and three are equal (+0.004 to +0.016) (Tables
  225 and 226). Some cells beat narrowly: the lower ends are +0.004 with p0.01
  and +0.005 with both at chicken rates and 1,000 haplotypes, and +0.002,
  +0.003 and +0.005 with p0.05. One such cell read as equal would turn its condition's
  answer into "yes", and the action would be the same.
- **1% genotype errors shrink the gain.** With g0.01 the difference minus
  that without errors is −0.033 to −0.021, every interval below 0. At the
  realistic conditions it is −0.020 to +0.006, with one interval below 0
  (both, human rates, 1,000 haplotypes: −0.020 [−0.041, −0.001]). With p0.05
  it is −0.031 to −0.008, with one interval below 0 (Table 225). With g0.01 at
  100 haplotypes, 400 sites take 1.32 and 1.46 times the EHH work of 100,
  against 1.84 and 1.92 without errors (Tables 231 and 233).
- **Unphased nSL reads "yes" under every condition and agrees with Table 37 in
  direction; it decides nothing.** At 1,000 haplotypes 200 sites beat 100
  without errors and with g0.001 (+0.031 to +0.039) and are equal with g0.01
  (+0.005 and +0.007). At 100 haplotypes 200 − 100 is +0.002 to +0.024, read
  as equal in three cells, not worse in one and beats in two (Table 226; the
  cells are in `tables.md`).
- **Question 2 reads "yes" for phased nSL under every condition.** 50 sites
  beat 100 on the old sweep in 22 of 24 cells (+0.020 to +0.087 over all 24).
  The other two, at human rates and 100 haplotypes with g0.01 and with p0.05,
  are not worse. 200 sites beat 100 on soft sweeps from 1% in 23 of 24 cells
  (+0.025 to +0.166 over all 24), and the other (g0.01, human rates, 100
  haplotypes) is not worse (Table 227). The difference minus that without
  errors has its interval wholly below 0 in 3 of the 20 cells with errors on
  the old sweep (g0.01, human rates, 100 haplotypes; both and p0.05, chicken
  rates, 1,000 haplotypes), and in 9 of 20 on soft sweeps from 1% (every cell
  with g0.01 and with p0.05, and both at human rates and 1,000 haplotypes).
  These cells are in `tables.md`. For unphased nSL the old sweep reads open
  under every condition: at most one cell with evidence beats, and with g0.01
  none (−0.008 to +0.002). Its soft sweeps from 1% read yes except with g0.01,
  open, where two of four cells beat.
- **At 100 sites, phase switches and 1% genotype errors raise the old
  sweep's power, and they lower that of soft sweeps from 1% at 200 sites, the
  direction Section 3.6 reports for iHS and iHH12. 0.1% genotype errors move
  either little.** At 100 sites the old sweep has 0.045 to 0.100 without
  errors, 0.055 to 0.160 with p0.01 or both, 0.062 to 0.155 with g0.01 and
  0.100 to 0.230 with p0.05, so 50 − 100 narrows, as the cells with intervals
  below 0 above show (Tables 231 to 233; p0.01 and p0.05 are in `tables.md`).
  At 50 sites it has 0.122 to 0.188 without errors, 0.110 to 0.193 with
  g0.001, 0.125 to 0.225 with p0.01, 0.120 to 0.215 with both, 0.083 to 0.235
  with g0.01 and 0.135 to 0.268 with p0.05. There g0.001 lowers it at human
  rates and 100 haplotypes (0.110 against 0.125), and g0.01 at 100 haplotypes
  at both rates (0.083 against 0.125, 0.138 against 0.150). On soft sweeps from
  1% at 200 sites power is 0.536 to 0.559 without errors, 0.525 to 0.559 with
  g0.001, 0.469 to 0.509 with p0.01 or both, and 0.381 to 0.459 under stress
  (Table 228).
- **At chicken rates 400 sites beat 100 in every phased cell.** 400 − 100 is
  +0.059 and +0.078 without errors, +0.037 to +0.070 at the realistic
  conditions, +0.034 with p0.05 and +0.013 to +0.014 with g0.01. The
  difference minus that without errors is −0.046 and −0.065 with g0.01, and at
  1,000 haplotypes −0.044 to −0.039 with switches, all with intervals below 0
  (Table 229). 400 against 200 was not read. With g0.01 the mean of seven is
  0.411 / 0.439 at 200 sites and 0.419 / 0.445 at 400 (Table 233). For
  unphased nSL, 400 sites beat 100 at 1,000 haplotypes without errors and with
  g0.001 (+0.067, +0.055) and are equal with g0.01. At 100 haplotypes they are
  open without errors (−0.006), beat with g0.001 (+0.019) and are equal with
  g0.01.
- **On the ongoing hard sweep (0.7, *s* 0.01), no phased cell reads worse or
  slightly worse at 200 sites against 100.** 16 of 24 cells are equal, two
  not worse (chicken rates, 1,000 haplotypes, with p0.01 and with both:
  +0.017) and three have no evidence (the same panel under none, g0.001 and
  g0.01, power 0.983 to 0.990). The three open cells are at human rates and
  100 haplotypes, without errors (−0.015), with g0.001 (−0.012) and with p0.01
  (−0.020). Unphased nSL's cells at human rates and 100 haplotypes are open
  under every condition (−0.045 to −0.012). These cells are in `tables.md`.
- **Against a null without phase switches, a null with them is at or below
  1% in 58 of 60 cells (point estimates), lowest with p0.05 at 200 to 400
  sites and 100 haplotypes.** The share of a switched null's replicates above
  the clean null's cutoff is 0.0050 to 0.0110 with p0.01, 0.0045 to 0.0100
  with both and 0.0020 to 0.0105 with p0.05. The two cells above 0.010 are
  0.0105 and 0.0110; there are no intervals. At 100 haplotypes with p0.05 and
  200 or 400 sites it is 0.0020 to 0.0040 (Table 230). `scripts/simnull.py`
  injects no phase switches (it injects genotype errors and missing calls), so
  its null is of this kind, though with genotype errors, which the reference
  null of Table 230 lacks.
- **Genotype errors add loci and phase switches do not.** At 100 sites a null
  replicate's region keeps 1.005 to 1.007 times the loci of no errors with
  g0.001 and 1.054 to 1.078 times with g0.01, the larger ratios at 100
  haplotypes. With switches alone it keeps the same loci. Without errors it
  keeps 2,952 to 3,049 loci at human rates and 11,792 to 12,153 at chicken
  rates.
- **The null's size moves single-panel powers, most at short limits.**
  Without errors, the full 2,000 / 400 replicates differ from Table 34 by up
  to 0.091 on a sweep group (soft sweeps from 1%, human rates, 1,000
  haplotypes, 50 sites) and 0.049 on the mean of seven, and from Table 37 by
  up to 0.061 on unphased nSL's mean (`power.tsv` against the stored tables).
  The first 500 / 200 replicates reproduce both tables exactly. The shift
  comes from the null, not the sweeps (Table 234). 1,500 more neutral
  replicates with the same 200 per sweep move the mean of seven by up to
  +0.046 (human rates, 1,000 haplotypes, 50 sites: the old sweep from 0.050 to
  0.115, soft sweeps from 1% from 0.190 to 0.282). 200 more per sweep with the
  same 500 neutral move it by at most 0.012. The first 500 neutral replicates
  of that panel have a heavy upper tail: their cutoff at 50 sites is 0.179,
  against 0.136 to 0.143 in the other three blocks of 500. Across four
  disjoint blocks of 500 neutral replicates, with the 400 per sweep fixed, a
  cell's mean of seven spans 0.010 to 0.055, its old sweep up to 0.092 and its
  soft sweeps from 1% up to 0.100, the most at short limits. Question 2's
  "still" compares with Table 34, where 50 − 100 on the old sweep at human
  rates and 1,000 haplotypes was +0.01. Here it is +0.072, and the difference
  comes from the null.
- **The run took 11,787 s at 40 jobs.** It ran 3,840 chunks of five
  replicates, 19,200 replicates with 45 houki runs each (30 of nSL and 15 of
  unphased nSL), and its largest process held 1.3 GB (sampled each minute).
  The tables took 3 min 14 s.

Limits:

- Only constant size was run with errors. The bottleneck panels of Table 37
  and the real genomes were not.
- The errors are uniform and independent, as in Section 3.6. Real errors
  cluster.
- The frequency bins are not refitted in the bootstrap. Refitting them moves
  an interval's ends by at most 0.0021 and its width by −2% to +5%, in the
  three cells measured.
- 400 sites were compared with 100 only, and at chicken rates only. 1,600
  sites were not run.
- The panels are sequence data. The sparse arrays of Section 3.56 were not
  run with errors.

## 4. Limitations

- **Simulations favour statistics without an allele contrast.** In most
  experiments, recombination was uniform and every neutral set had the true
  demography. Wrong nulls were tested on purpose in Sections 3.34 to 3.36
  (Tables 64, 66, 74 and 79). On real genomes, regions of low recombination
  or few markers also produce long haplotypes. iHS's allele ratio cancels
  this, but iHH12 and H12 do not (Tables 22 and 27). For iHH12, the marker
  density can be corrected (Table 25), but the recombination rate cannot be
  corrected in this way (Table 27), and no correction tested removed its
  effect at every scale (Table 29). Rates that vary along a region were
  simulated only in Sections 3.13 (one set with a hotspot), 3.14, 3.15,
  3.17, 3.26, 3.34 (the human twin), 3.37 to 3.40, 3.44 (the twins of
  Section 3.34), 3.47 (three maps of 120 replicates), 3.48 and 3.49 (segments
  of the pedigree map). Elsewhere the rate was uniform within a region, with
  several rates in Sections 3.34 to 3.36, 3.40 to 3.42 and 3.44 (the
  chicken sets).
- **The region score was chosen on the same simulations.** Absolute power
  is therefore slightly optimistic. Comparisons between statistics are not
  affected.
- **Regions are 2 Mb.** Strong or old sweeps can reach the region's ends.
  The cutoff study (Section 3.7) added 1 Mb on each side to avoid this.
- **Nulls of 500 replicates are noisy.** Single-panel powers from 500 neutral
  replicates can be off by about 0.05 on a mean of seven and 0.09 on one sweep
  group at short limits (Section 3.57, Table 234). Of the 32 recommendations
  and cited findings of `docs/setup.md`, 31 rest on margins outside that
  noise, on a null of 1,000 replicates or more, on an interval that resamples
  the null, or on no null (a margin counted as within the noise below about
  0.03 on a mean or 0.06 on one sweep group, with a null of 500 or fewer and
  no such interval). The one within it is unphased nSL's limit of 100: at 200
  sites criterion 1 of Section 3.19 failed on the ongoing sweep (*s* 0.01, at
  0.7; human rates, 100 haplotypes) by 0.005, against 500 neutral replicates
  (Section 3.21), and in Section 3.57's condition without errors, against
  2,000, that sweep reads −0.030 [−0.092, +0.013], open. Criterion 4 fails
  there in any case: 200 sites keep 6 of the 10 top-1% windows of YRI
  chromosome 22 (Section 3.21).
- **Scenarios are weighted equally.** How often each kind of sweep occurs
  in nature is not modelled.
- **The cutoff study used constant size and two bottlenecks.** The recent
  one (SLiM) has no flanks (Table 17), and the one with flanks (msprime,
  Table 18) is older than every sweep. Errors were not tested with it.
  Section 3.41 also tried cutoffs of 0.02 and 0.1 under the chicken
  histories of the lines, the flock and the village.
- **The error model is simple.** Real errors cluster. Missing genotypes
  were counted only in imputed data, which has none (Table 59).
- **Real data are limited.** They are one chicken breed and two human
  populations, without ancestral alleles. The human map is from
  parent–offspring pairs at 10 kb. The chicken linkage map is too sparse
  below about 1 Mb and was lifted from an older assembly.
- **Two real datasets were compared with a simulated null.** Sections 3.34
  and 3.44 used the human panels, Sections 3.36 and 3.37 the chicken panel,
  and Section 3.40 both. The demography of the flock's null (Sections 3.36
  and 3.37) was fitted to a few summaries. Its maps are a linkage map of
  broilers with 500 kb bins and the shape of a red junglefowl map estimated
  from linkage disequilibrium. Its genotype errors were modelled as
  uniform, at one rate fitted to iHH12 and H12.
- **Two chicken demographies were simulated.** Section 3.35 used one model
  (Wang et al. 2021) and one breed history behind its lines (300
  individuals for 200 generations), with selection only from a line's
  founding. Section 3.36 added one flock history on the same model. Both
  used uniform recombination within each rate class, except for the
  flock's null on two maps in Section 3.37.
- **Some explanations are hypotheses.** These are why old sweeps score
  below neutral after a bottleneck, why errors help completed sweeps, and
  why high cutoffs help iHS. None was tested directly. A tail term does
  not reproduce the gain of a higher cutoff (Table 24).

## 5. Reproducibility

Every replicate's random seeds derive from its scenario name and number,
so replicates are regenerated instead of stored. Each experiment runs from
the repository after `nix develop` and `make venv`.

*Table 100. Commands for each experiment, by the section that reports it,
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
  analyse x4-real` (1.3 h at 80 jobs) for YRI, and `analyse
  x4-real-unfiltered --root bench/results/rec/x4` (5 minutes) for the
  chicken genome, on the unfiltered genotypes of Section 2.4 after `nix
  run .#beagle -- gt=ixworth.filtered.vcf.gz out=ixworth.phased burnin=20
  iterations=50` (1 hour at 32 threads)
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
- **3.34.** Tables 60 and 61: after the chicken grids `village`,
  `village_slim`, `village_xp_shared` (200 replicates) and `linepilot`
  (40) of `prototype/evaluation/chicken/e27.py` (`python -m
  prototype.evaluation.chicken.e27 run <root> <houki> <jobs> <replicates>
  <grid>`), `python -m prototype.evaluation.simnull stored` (2 minutes).
  Tables 62–64: the YRI and CEU individuals of each chromosome, as for
  chromosome 22 (`bcftools view -S <samples> -m2 -M2 -v snps`); then
  `simnull real bench/results/simnull/genome <houki> 6 1-22`, `simnull
  run bench/results/simnull/genome <houki> 10 3 1-22 map,thin`, `simnull
  eval bench/results/simnull/genome 1-22` (9 minutes of real scans, 47
  minutes of simulation and scans at 10 jobs); Table 64 the same with
  the root `bench/results/simnull/chr22`, `run ... 8 30 22
  map,flat,const,thin` and `eval ... 22` (8 minutes)
- **3.35.** `python -m prototype.evaluation.chicken.e27 run <root> <houki>
  <jobs> 200 <grid>`, then `e27 eval <root> <grid>`, for the grids
  `village`, `village_slim`, `village_xp`, `village_xp_shared`,
  `slimcheck`, `qcheck`, `recapcheck` (100 replicates), `line`,
  `line_village` and `line_const`. Before `eval` of `line`, link the
  directories in `raw/` of `line_village` and `line_const` into the line's
  `raw/`. Tables: `prototype/evaluation/chicken/e27_village_tables.py
  <root of the grids>`, `e27_xp_tables.py`, `e27_line_tables.py <line
  eval.json>` and `python -m prototype.evaluation.chicken.e27_minor_count
  <village_slim root>` (about 95 hours of runs at 16–44 jobs, several
  grids at once, 34 h of them the line grid, then 5 h for the line's
  `eval`)
- **3.36.** The grid: `e27 run <root> <houki> 44 200 ixworth`, `e27 eval
  <root> ixworth`, then `prototype/evaluation/chicken/e27_ixworth_tables.py
  <eval.json>` (13 h at 44 jobs, `eval` 1.5 h). The birds: `bcftools
  +setGT ixworth.filtered.vcf.gz -Oz -o gq20.vcf.gz -- -t q -n . -i
  'FMT/GQ<20'`, Beagle as in Section 3.23, then `python -m
  prototype.evaluation.chicken.e27_panel scan <houki> <phased VCF> <out> 44`
  (2 minutes) and `e27_panel eval <root> <out>`. The null with errors:
  `e27_panel errnull <errroot> <houki> 11 <e> 0.0107 2000 2019 40` for e
  0, 0.0002, 0.0004, 0.0006 and 0.0008, the same with 2000 2099 at e
  0.0003 for r/μ 11 and 52, then `e27_panel summary <errroot> <out>` and
  `e27_panel eval <root> <out> <errroot> 0.0003` (about 2 h at 40 jobs;
  Beagle takes 7 minutes per replicate)
- **3.37.** In `prototype/evaluation/chicken/`. The linkage map:
  Additional files 1 and 2 of Elferink et al. (2010) as CSV and the UCSC
  chains `galGal3ToGalGal4` and `galGal4ToGalGal6` in `data/maps/`, then
  `chicken_map.py build data/maps`, `stretches data/maps` and `floor
  data/maps <span> <out> 0.05` (seconds). The junglefowl map: `python -m
  prototype.evaluation.chicken.e27_pyrho --pop rjf table <out> 40`, then
  `optimize <out> <phased VCF> 50 50 40` (under 1.5 h at 40 threads),
  `chicken_map.py masks <phased VCF> <out>` (2 minutes), `pyrho data/maps
  <out> <out>/hetwin.tsv <out>/gaps.tsv <span> <map> 100000 0.05`, and
  `compare data/maps <out>/opt_p50_w50 <out>/hetwin.tsv <out>/gaps.tsv`
  for the agreement with the linkage map. The null: with
  `E27_MAP_DIR=<stretches>`, `python -m
  prototype.evaluation.chicken.e27_panel errnull <root> <houki> 11 0.0003
  0.0107 2000 2099 40 map` and the same for 52 (1 h at 2 × 40 jobs), then
  `e27_mapnull rescan <root> <rescan> <houki> 40` (minutes); the birds
  with `--map` and the genome map; then `e27_panel summary` and `e27_panel
  eval none <out> <root or rescan> 0.0003`, and `e27_mapnull artefact
  <rescan> <root>`. The variants: `e27_variants run <root> <houki> 8`,
  then `e27_variants summary <root>` (about 2 h per eight variants at 8
  jobs)

- **3.38.** `python -m prototype.evaluation.mapfloor real <root> <houki>
  <the map of Section 3.26>` (3 minutes at 8 threads); then, on the mapped
  null of Section 3.37, `e27_mapnull rescan <null> <rescan> <houki> 40
  --map-floor 0.05`, `mapfloor asread <rescan> <as read> 0.05` and
  `e27_mapnull artefact <as read> <null>` (20 minutes); the two floors with
  `mapfloor stretches <out> <houki> 100` (2 minutes)
- **3.39.** `python -m prototype.evaluation.mapscore run <root> <houki> 40`,
  then `mapscore eval <root>` (22 minutes at 40 jobs, `eval` 3 minutes).
  For the runs without the gap rule, the same with `--max-gap 0` and a root
  of its own. Needs the pedigree map, as Section 3.14 does.
- **3.40.** `python -m prototype.evaluation.simnull_eval cases` lists the
  cases; then `scan <root> <houki> <name> 8` for each panel scan, `run
  <root> <houki> <name> 20` for each null, `time <root> <houki> <name> 40`
  for the four that are timed, and `facts <root>`, `predict <root> <houki>`
  `fit <root>`, `spread <root>`, `outliers <root>` and `eval <root>` for the tables (about
  1.5 h at 20 jobs, half of it Beagle; the timed runs want a quiet machine). The cases whose names begin
  with `v2_` are the ones the tables report, after the fixes to what the
  script reads from the VCF, the `v4_time_` cases are the timed runs of
  Table 97, and the `spread_`, `dens_` and `fixed_` cases are the steps of
  Table 93. Needs the deCODE map of Section 3.26 and, for
  the chicken panel, the unfiltered genotypes of Section 2.4.
- **3.41.** `python -m prototype.evaluation.chicken.settings_axis run <root>
  <houki> 22 --reps 200 --null-reps 500 --chunk 1`, then `settings_axis
  cost <root> --jobs 22`, `settings_axis check <root> <root of Section
  3.36's grid>` (the default's scores against that grid) and
  `settings_axis eval <root> --jobs 6` (`eval.md`, `eval.json`). About
  1.0 million core-seconds (12.8 h at 22 jobs) and 177 GB of scores; the
  largest worker held 8.5 GB.
- **3.42.** `python -m prototype.evaluation.chicken.minor_count stored
  <out> <root of Section 3.35's village grid> <root of its SLiM grid>` for
  Tables 105–108 and `minor_count stored <out> <root of Section 3.36's
  grid> --grid ixworth` for Table 109 (`stored.md`, `stored.json`; ten
  minutes together). Then `minor_count run <root> <houki> 8 --reps 200
  --null-reps 500`, `minor_count cost <root> --jobs 8`, `minor_count check
  <root> <root of a grid of Section 3.35>`, `minor_count homs <root> 8`
  (the homozygotes of the sweeps' loci, 1.1 h at 8 jobs, no scan) and
  `minor_count eval <root> --jobs 4` for Tables 110–114 and 117
  (`eval.md`, `eval.json`). The run took 74,286 core-seconds (2.6 h at 8
  jobs) and 1.9 GB of scores, and its largest worker held 0.5 GB. `minor_count real <out> <houki>` writes Table 115
  (`real.md`) and `minor_count homozygotes <out> <vcf> --chrom <name>`
  Table 116, both with bcftools.
- **3.43.** Per panel and autosome `houki --ihh12 --no-norm --pop <the
  panel's samples> --out <dir>/chr<N> <VCF>`, and for the chicken one
  such scan of its VCF. Then `prototype/evaluation/density.py norms <out>
  <houki> <dir>/chr*.ihh12.out` for Table 118, `density.py real
  <dir>/chr*.ihh12.out` for Table 119 and `density.py cold
  data/maps/decode2010 <dir>/chr*.ihh12.out` for Table 120. The 44 human
  scans take three minutes at four jobs of eight threads, and the three
  steps a few minutes per panel.
- **3.44.** `python -m prototype.evaluation.tails stored <root of Section
  3.35's grids>` for Table 121 and `tails genome <root of Section 3.34's
  genomes>` for Table 122 and `tails empirical <the same root>` for Table
  124 (a few minutes each). For Table 123 the scans
  of Section 3.43 with `--ihs --nsl --ihh12`, and per autosome `houki
  --xpehh --xpnsl --rsb --pop <YRI> --ref-pop <CEU> --no-norm` and `houki
  --unphased --ihs --nsl --pop <YRI> --no-norm`, the chicken VCF with
  `--ihs --nsl` phased and with `--unphased`. Then per panel and
  statistic `houki norm --<statistic> --p-value two-sided --p-adjust bh
  --files <outputs>` (iHH12: `right`) and `tails real <label> <the .norm
  files>`. The scans take a minute at four jobs of eight threads and the
  normalisations eight minutes.
- **3.45.** Table 125: `houki --ihs --nsl --ihh12 <chr19 VCF> --pops
  <samples and populations> --out multi/m`, per population `houki --ihs
  --nsl --ihh12 <chr19 VCF> --pop <its samples> --out sep/m.<POP>`, and
  `cmp` of every file but the logs and the settings records. The region
  rows add `--region chr19:20000000-24000000` and `--only`. The input is
  the pooled chromosome 19 of `bench/scenarios.py prepare`. The 26
  separate runs take about five minutes at 24 threads on a busy machine.
  Table 126: `valgrind --tool=callgrind houki <panel> --ihs --max-extend 1
  --threads 1 --no-norm --out /dev/null` with the options of each row, on
  `data/bench/small.vcf`, for a build of each source.

- **3.46.** `python -I prototype/evaluation/winrank.py simulate <houki>`
  for the 1,000-haplotype set with the unphased statistics (90 seconds at 8
  jobs), then `winrank.py run unif maps big big5 xp chick chickxp` (5
  minutes at 8 jobs) and `winrank.py table`. The human sets re-score the
  stored chunks of the window study in
  `bench/results/power1226/windows/raw/`, which `sim.py` beside them writes
  from the harness of Section 3.1; the chicken sets re-score the `village`
  and `village_xp` grids of Section 3.35 under `bench/results/e27/`. The
  real scans are `houki --ihs --nsl --ihh12` on the chicken genome and on
  chromosome 15 with `--pop CEU`, the same with `--unphased`, and `houki
  --xpehh --xpnsl --rsb --pop CEU --ref-pop YRI` on chromosome 15 (seconds
  each at 8 threads); then `winrank.py ties <label> <the .windows files>`
  for each panel. Tables 129 and 133 come from the first round, whose
  scripts are beside its results. Table 174 is `houki norm --ihh12
  --win-rank <measure>` on the chicken genome's iHH12 output for each of the
  three measures, with and without `--density-norm`, then `winrank.py tops
  <share> <mean> <top>` on the three `.windows` files.
- **3.17, Table 134.** `python -I prototype/evaluation/mergecheck.py run
  --root bench/results/power1226/checks/a`, then `mergecheck.py table` with
  the same root (713 s at 8 jobs). `mergecheck.py check <houki>` compares K = 2
  with houki's iHH12 and K = 1, 2 and 3 with H1, H12 and H123 on one
  replicate. It reruns `merge.py --rmaps` for K = 1 and 2 on replicate
  numbers shifted by 100,000. The table regenerates from the stored chunks.
- **3.47.** `python -I prototype/evaluation/maxextend.py run b --houki <houki>
  --jobs 8 --neutral-reps 600 --sweep-reps 300` and `run b --maps --map-reps
  120 --chunk 20` (515 s and 223 s at 8 jobs), then `maxextend.py table b`
  for Tables 135 to 137; `run ext` and `run ext --maps` (193 s and 51 s),
  then `maxextend.py table ext` for Tables 138 to 145. `maxextend.py check
  --houki <houki>` compares the vectorised class ratio with the pair walk
  on one replicate. Both tables regenerate from the stored chunks. The scan
  times of that section are houki's `--timing` line on one simulated
  replicate of 2,000 haplotypes and 4 Mb at three repeats, and no script
  reproduces them.
- **3.48.** For each set (`unif maps big bigu mid3 mid3u bigr`; `bigr` links
  the neutral and middle-rate chunks of `big`): `python -I
  prototype/evaluation/allelefree.py run SET --jobs 12 --houki <houki>`
  (about 1,700 s of simulation and scans at 12 jobs for all sets, and 700 s
  of scoring), then `allelefree.py table` for the per-set tables, `holdout`
  for the held-out half of Table 155, `cost` for Table 159 and `check` for the
  brute-force checks. Tables 147 to 151, 154 to 158 and both columns of
  Table 155 regenerate from the stored scores and bootstrap draws (`table`
  and `holdout`). The raw chunks of `unif`, `mid3` and `mid3u` were deleted,
  so `run` for those three sets simulates them again. Tables 152 and 153 (the
  first 1,000-haplotype result) are not regenerated from the stored scores,
  which are standardised on a reference of 800 neutral replicates where those
  tables used 400: `allelefree.py holdout --part discovery` on the stored
  scores reproduces Table 152 within 0.01 in power under houki's
  normalisation and within 0.04 under the rate-decile null. Table 159 is not
  stored, and `allelefree.py cost` runs it again (15 neutral replicates for
  each panel size).
- **3.49.** For each of `maps unif stress maps1k unif1k stress1k`: `python -I
  prototype/evaluation/oldsweeps.py run SET --jobs 8 --houki <houki>` (about
  25 minutes for all six), then `oldsweeps.py table --out <dir>` for
  Tables 160 to 173 (`results.md`), the full tables (`tables.md`) and the
  window table (`win.csv`). `oldsweeps.py check` compares the IBD rate with
  the pairwise brute force and pi and Tajima's D with tskit's. The raw
  chunks were deleted after scoring, so `run` simulates the sets again; the
  tables regenerate exactly from the stored scores.
- **3.50.** `python -I prototype/evaluation/winmean_null.py renorm <houki>`
  normalises the stored iHH12 outputs again with `--density-norm --win-rank
  mean` and ranks the panels by the mean, `unphased <houki>` scans the
  chicken panel with `--ihs --nsl --unphased --recommended` and runs
  `scripts/simnull.py` against that scan, and `twopop <houki>` scans the YRI
  panel against CEU with `--xpehh --xpnsl --rsb` and runs the script against
  that scan. Then one command per table:
  `cutoffs` and `cutoffs --rate 0.001` for Tables 175 and 176, `regions`,
  `heldout`, `sparsest`, `panels`, `unphased-table` and `twopop-table` for
  Tables 177 to 182, `thin` for Table 183,
  `rule` for the two parts of the decision rule and the median relative error
  per statistic, and `check` for what the
  tables rest on. Each writes its table as Markdown and its numbers as CSV
  into `bench/results/winmean_null/`. It reads the cases of Section 3.40
  under `bench/results/simnull_script/`, which must still hold their `sim/`
  trees, and needs the chicken panel and the 1000 Genomes panel of
  Section 2.4.
- **3.51.** `python -I prototype/evaluation/oldsweeps_real.py --root
  bench/results/oldsweeps_real STEP`, on the unfiltered genotypes of Section
  2.4, with `STEP` in turn `extract --phased data/ixworth.phased.vcf.gz
  --calls data/ixworth.filtered.vcf.gz`, `ibd`, `scan --phased
  data/ixworth.phased.vcf.gz --houki <houki>`, `windows`, `analyse`, `extra`,
  `check --calls data/ixworth.filtered.vcf.gz` and `sim`. The tables are
  written to `tables/` under the root: `scored.tsv` (Table 184), `loci_*.tsv`
  (185, 186), `top_*.tsv` (187), `overlap_*.tsv` and `spearman_*.tsv` (188),
  `ibd25_distribution.tsv` and `sim_ibd25.tsv` (189), `cost.tsv` and
  `rows.tsv` (190) and `loci_*.tsv` with `top_slide*.tsv` (191). The other
  files there hold the numbers of the text.
- **3.52.** `python3 -I prototype/evaluation/count_cutoff.py COMMAND`, from
  the repository root in `nix develop`. `null NAME <houki>` makes one of the
  six nulls end to end (`chicken_plain`, `chicken_thin`, `yri_bp`, `yri_map`,
  `twopop`, `unphased_yri`: the panel's scan, then `scripts/simnull.py`
  against its settings record), and `density NAME <houki>` normalises iHH12
  of a single-population null and its panel again with `--density-norm`.
  Then `heldout --jobs N` (every rule, split and rate: Tables 193 to 197 and
  200 rest on it), `works` (Table 195), `tables` (193, 194, 196, 197, 200),
  `nulls` (192), `panels` (198), `thin` (199), `unphased` (201), `detection
  --jobs N` (202, from the stored replicates of Section 3.46), `genome
  <houki>` and `genome-table` (203: the YRI panel on the 22 autosomes, then
  its windows against the `yri_bp` null) and `check` for what the tables
  rest on. Each writes its table as Markdown and its
  numbers as CSV into `bench/results/count_cutoff/`. The four nulls of 500
  regions take about 70 GB together, most of it the regions' scans. It
  needs the chicken panel and the 1000 Genomes panel of Section 2.4 and the
  deCODE map of Section 3.26.
- **3.53.** `python -I prototype/evaluation/arrays.py run <houki> --jobs N
  --sweeps 500`, then `score --jobs N` and `tables`, which prints Tables 204
  to 210. `run` goes on where it stopped, takes about 75 minutes at 34 jobs
  and needs the cached SLiM runs of Section 2.3. Results go to
  `bench/results/arrays/`.
- **3.54, Tables 211–216.** `python -I
  prototype/evaluation/arrays_real.py run <houki> --jobs 6`, then `tables`,
  which prints the tables and writes `agreement.csv`. Results go to
  `bench/results/arrays_real/`. It needs the chicken and 1000 Genomes panels
  and bcftools. `run` goes on where it stopped and took 855 s with 6 jobs for
  the 54 chromosomes.
- **3.55, Tables 217–218.** The commands of Section 3.54, whose `run` also
  scans the settings set alone and whose `tables` prints these tables.
  Adding those 972 variant scans (18 on each of the 54 chromosomes) to the
  run of Section 3.54 took 362 s with 6 jobs.
- **3.56, Tables 219–223.** `ARRAYS_REAL_OUT=bench/results/nsl_sparse
  python -I prototype/evaluation/arrays_real.py run <houki> --jobs 6
  --nsl-limit`, then the same with `tables-nsl`, which writes
  `tables_nsl.md`. It needs the chicken and 1000 Genomes panels and bcftools,
  and takes 14 minutes with the full scans and arrays of Section 3.54 already
  in the directory.
- **3.57, Tables 224–234.** `prototype/tune.py nsl-errors --jobs 40`, then
  `prototype/tune.py nsl-errors-table`, which writes `tables.md` and
  `power.tsv` into `bench/results/nsl_errors/` (3.3 h at 40 jobs, the tables 3
  minutes). Table 234 is `bench/results/nsl_errors/audit1/subsets.py`.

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
  haplotypes). On the pedigree map K = 1 is no more robust to the rate than
  K = 2, and under the share of extreme loci it is 0.066 below it at a middle
  rate, equal under the largest score (Table 134). For K = 1 with a cutoff on
  its own EHH, a null that knows the rate leaves a gain at 100 haplotypes that
  the false-positive rate in cold regions disqualifies, and at 1,000
  haplotypes one that passes (Section 3.48).
- **Earlier stopping.** The distance at which EHH falls to a quantile is
  not more powerful than a higher cutoff within 25 kb of the site
  (Table 30). A bound on the shared length gains within 25 kb, as a class
  ratio of truncated pair lengths and as `--max-extend` at 25 to 100 kb, and
  does not within 250 kb, where the best setting gains 0.032 (Tables 138 to
  141). Which of the two regions a scan should be judged on, and whether a
  bound gains at 1,000 haplotypes, with errors or on soft sweeps from 1%, is
  not known. It was not scored on a genome-wide map beyond three maps of 120
  replicates.
- **nSL's site limit.** A longer limit gains on soft sweeps and loses an
  old one (Table 34), and on real genomes it keeps most of the top windows
  at 200 sites. Unphased nSL behaves the same way, also under a bottleneck
  (Table 37). For phased nSL, with realistic genotype errors and phase
  switches 200 sites still beat 100 in every cell, and with 1% genotype errors
  they gain less (Section 3.57, Tables 225 and 226). Unphased nSL under 0.1%
  genotype errors beats in 3 of 4 cells and is equal in the fourth. Errors
  were run at constant size only.
- **Settings that change real-genome rankings.** iHH12 with
  `--keep-low-freq` and unphased nSL with `--alt` gain power in
  simulation and on YRI chromosome 22 share almost none of the default's
  top windows (Table 39). Windows of 250 kb gain power in simulation
  (Table 44) and do not overlap 31–50% of the default's top windows on
  the chicken genome (Table 45). The true map for XP-EHH keeps half of
  them (Section 3.26). Which ranking is closer to the true sweeps is not known.
- **A genetic map with steps of zero rate.** A rate floor returns the loci
  whose integral is zero and bounds the extreme iHS of such steps
  (Section 3.38). What it does to the false-positive rates of the
  simulated map classes (Table 42) was not measured.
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
  In simulation a reference matched on the rate in ten classes lifts iHH12's
  power at a middle rate from 0.529 to 0.613 and halves its false-positive
  rate in the lowest tenth (0.106 to 0.050, still above 0.03), and a
  covariate of marker density does nothing (Table 148, Section 3.48). So are
  the effect of a map estimated from linkage disequilibrium, and whether its
  sparse-region windows are sweeps (Table 26).
- **H12 and marker density.** H12 has no normalisation, and its windows are
  counted in sites, so their length in base pairs varies with the density.
- **Missing genotypes in raw calls.** Imputed data has none (Table 59),
  so how many rows unphased raw calls lose to the rule is not known. Nor
  is the effect of haplotype identity that tolerates errors.
- **Extreme windows on YRI.** Six to eight times as many real windows
  as expected lie beyond a simulated null's 0.1% cutoff (Table 62),
  against 1.8 times on CEU. Whether they are sweeps or features the
  model lacks, such as structure in the panel or background selection,
  is not known.
- **iHS's excess on real genomes.** The chicken flock's raw iHS varies
  1.3 times as much as its simulated null's, and YRI's 1.4 times
  (Section 3.37). Neither the recombination map, genotype or switch
  errors, marker density, the flock's history nor a selected trait
  explains it. Whether selection spread over the genome, such as
  background selection, does is not known.
- **Simulated nulls for small populations.** The window cutoffs of a
  commercial line differ most from the village history (Table 60), but
  no real line was compared with its simulated null.
- **Genotyping arrays on real genomes.** In simulation, power below about 250
  sites per Mb depends on how an array's sites were chosen (Section 3.53).
  Not known is what the sites of actual arrays keep of a real genome's scan,
  how much phasing from few sites costs, and what a recombination rate that
  varies along the genome changes.
- **EHH read at a fixed number of families.** In simulation this score
  (`clock` of Section 3.48) beats iHH12 against a reference that knows the
  local rate from 300 haplotypes upwards (Tables 155 to 157), almost all of it
  where the rate is high, with a ladder of rungs scaled to the panel, and it
  is behind on a uniform rate. It is not in houki. It was not run on a real
  genome, with errors, unphased, on the chicken histories or with the
  rungs tuned, and its power at a low and a high local rate was measured at
  100 haplotypes (Table 147) and 1,000 (Table 157), not at 300.
- **Old sweeps.** The per-side share of pairs sharing more than 25 kb and
  windowed diversity are equal on old complete sweeps at 2,000 generations
  and differ on either side of that age: the pairs ahead at 500 and 1,000
  generations, diversity ahead at 4,000 (Tables 160 to 165). Diversity takes
  a mutation rate halved over 200 kb for a sweep (Table 169). On a real
  genome neither puts the one established locus in its top 1% of windows, and
  nor does any statistic of houki (Section 3.51). Which score would find an
  old sweep there is not known, since one locus was all that could be
  tested. Also
  open are pi with a callability mask or from a file of all sites, the share
  of pairs normalised by marker density, with a rule for gaps, at other
  lengths or on less related birds, and what genotype and phase errors do to
  either score.
- **How to rank a window.** The mean of the absolute normalised score ranks
  windows of unphased iHS and nSL better than the share of extreme loci at
  100 haplotypes and no better at 1,000, and it ranks the two-population
  statistics worse under the chicken history (Section 3.46). Whether one
  summary fits every statistic and panel, and where the panel size turns
  the gain around, is not known. For iHH12, whether the mean or the largest
  score is the better replacement for the share is open: they are within
  0.03 of each other on every set, the largest score localises the site
  three times more closely, and the mean keeps more of a real genome's top
  windows. A smoothed track gains as much as a wider window for iHS and nSL
  and more for the unphased pair, but it was never measured with a break at
  `--max-gap`, which a genome needs.
- **A longer reach in the flock.** With `--max-extend 4000000`, Rsb's
  power on the flock's sweep from the breed falls from 0.67 to 0.14 while
  its threshold falls too (Table 102, Section 3.41). Which part of the
  score changes, the flock's integral or the village's, was not measured.
- **A window cutoff by locus count on a real genome.** One cutoff for every
  window is not a 1% cutoff for a window of a given locus count (Section
  3.50). On simulated nulls a `p` taken inside the window's own tenth of
  locus count holds the level and both ends for a window's mean from 20 to
  100 regions of 10 Mb, the most where the null is thinned to a panel with
  stretches without markers, and no rule does for iHH12's share where it
  saturates (Section 3.52). Whether such a rule holds on a real genome is not
  known. Against the chicken panel it marks more windows than the pooled
  cutoff and marks them among the dense windows, because the null's sparse
  windows are unlike the panel's. On the whole YRI genome it marks fewer
  windows than the pooled cutoff, and its sparsest tenth of windows still at
  6 to 14% against 0.04 to 3.3% in the others, inside the null's range of
  locus counts: whether those windows are swept, recombine less than the
  null's one chromosome, or are sparse for a reason the thinning does not
  carry is open, and a null drawn from every chromosome's map was not made.
  Not tried either: another number of groups than ten, and what
  would give a `p` of 0.1% before a group holds a thousand windows, for which
  the standardised measure is the only candidate and fails on the thinned
  chicken null.
- **Which null a window cutoff of iHS and nSL should come from in a run that
  holds iHH12.** The thinning such a run applies for iHH12's sake reaches
  every statistic. The thinned null reproduces the chicken panel's locus
  counts, which the unthinned one does not, and in it the sparsest tenth of
  the neutral windows is far more extreme than the denser half, which the
  panel's own windows are not. From 500 regions each the two mark 209 and 336
  of the panel's 1,965 windows by the mean (Section 3.52, Table 199; 97 and
  366 from ten regions, Section 3.50). Which of the two realises 1% on the
  panel's own neutral windows was not measured, since the panel's neutral
  windows are not known. What makes the sparse windows of the thinned null
  extreme, and differently so from region to region, was not taken apart.
- **Unphased scores that rest on two or three individuals.** The heavy
  neutral tail of unphased iHS and nSL sits at rare alleles for which two
  or three individuals are homozygous, about 8% of the scored loci
  (Table 114, Section 3.42). Leaving out only those loci after scoring
  gives unphased iHS more power than a floor on the frequency on complete
  and old sweeps, and unphased nSL less on partial sweeps, where a second
  tail remains at loci without any such individual at 200 haplotypes
  (Table 117). Where that second tail comes from is not known. Neither
  rule was tried as a filter on the input, on the real panels or in an
  inbred panel.

## 7. References

- Adrion JR et al. (2020a). A community-maintained standard library of
  population genetic models. *eLife* 9:e54967. doi:10.7554/eLife.54967
  (stdpopsim)
- Adrion JR, Galloway JG, Kern AD (2020b). Predicting the landscape of
  recombination using deep learning. *Molecular Biology and Evolution*
  37:1790–1808. doi:10.1093/molbev/msaa038 (ReLERNN)
- Byrska-Bishop M et al. (2022). High-coverage whole-genome sequencing of
  the expanded 1000 Genomes Project cohort including 602 trios. *Cell*
  185:3426–3440. doi:10.1016/j.cell.2022.08.004
- Elferink MG, van As P, Veenendaal T, Crooijmans RPMA, Groenen MAM
  (2010). Regional differences in recombination hotspots between two
  chicken populations. *BMC Genetics* 11:11. doi:10.1186/1471-2156-11-11
  (linkage map)
- Ferrer-Admetlla A et al. (2014). *Molecular Biology and Evolution*
  31:1275–1291. doi:10.1093/molbev/msu077 (nSL)
- Garud NR et al. (2015). *PLoS Genetics* 11:e1005004.
  doi:10.1371/journal.pgen.1005004 (H12)
- Gutenkunst RN et al. (2009). Inferring the joint demographic history of
  multiple populations from multidimensional SNP frequency data. *PLoS
  Genetics* 5:e1000695. doi:10.1371/journal.pgen.1000695
  (`OutOfAfrica_3G09`)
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
- Spence JP, Song YS (2019). Inference and analysis of population-specific
  fine-scale recombination maps across 26 diverse human populations.
  *Science Advances* 5:eaaw9206. doi:10.1126/sciadv.aaw9206 (pyrho)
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
- Wang MS et al. (2021). Large-scale genomic analysis reveals the genetic
  cost of chicken domestication. *BMC Biology* 19:118.
  doi:10.1186/s12915-021-01052-x (the demographic model of domestic
  chicken and red junglefowl)
