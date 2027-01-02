# Setting houki up for your data

Start every new dataset the same way.

1. **Run with the defaults** and read the report houki prints (see "Read
   the first run's report" below).
2. **Apply the recommendations** in the table below that fit your data.
   `--recommended` applies a fixed set of them, evaluated on sequence data.
3. **Try a few values** of the settings that depend on your data, and
   check what each change does to your candidate list (see "Trying
   settings on your own data" at the end).

[workflow.md](workflow.md) puts this step in the order of a whole scan.

houki is fast, so trying several settings costs little. A whole genome
typically takes seconds to minutes ([benchmarks.md](benchmarks.md)).
Several runs with different values tell you more about your data than any
single default, and a candidate that stays at the top across reasonable
settings deserves more trust than one that appears under one setting
only.

The defaults are the conventional values of published scans, so a run
with them can be compared with earlier work
([compatibility.md](compatibility.md)). They were set on human data.
Several of them are lengths in base pairs or counts of sites, and their
effect depends on marker density, the number of haplotypes and how far
linkage reaches. [research.md](research.md) has the evidence for each
recommendation, and the tables named on this page are its tables.
[usage.md](usage.md) lists every option.

## Recommendations

| Setting | Statistic | Default | Recommended |
|---|---|---|---|
| [`--cutoff`](#the-ehh-cutoff---cutoff) | iHS | 0.05 | 0.1 |
| [`--cutoff`](#the-ehh-cutoff---cutoff) | iHH12 | 0.05 | 0.05 |
| [`--max-extend-nsl`](#nsls-limit-in-sites---max-extend-nsl) | nSL | 100 | 200 |
| [`--density-norm`](#ihh12-and-marker-density---density-norm) | iHH12 | off | on |
| [`--win-rank`](#window-rank---win-rank) | iHH12 | share | mean |
| [`--win-rank`](#window-rank---win-rank) | unphased iHS, nSL | share | mean |
| [`--win-rank`](#window-rank---win-rank) | other statistics | share | share |
| [`--map`](#a-genetic-map---map) | iHS, XP-EHH | none | none |
| [`--map-floor`](#a-genetic-map---map) | with `--map` | off | see section |
| [normalisation](#frequency-bins---bins) | iHS, nSL | per run | whole genome |
| [`--h12-window`](#h12-windows---h12-window---h12-step) | H12 | 400 sites | see section |
| [`--max-extend`](#how-far-a-curve-may-run---max-extend) | all | 1 Mb | 1 Mb |
| [`--gap-scale`](#gaps---gap-scale---max-gap) | all | 20 kb | 20 kb |
| [`--max-gap`](#gaps---gap-scale---max-gap) | all | 200 kb | 200 kb |
| [`--cutoff`](#the-ehh-cutoff---cutoff) | unphased, XP | 0.05 | 0.05 |
| [`--max-extend-nsl`](#nsls-limit-in-sites---max-extend-nsl) | unphased, XP | 100 | 100 |
| [`--maf`](#rare-alleles-in-unphased-scans---maf) | unphased iHS, nSL | 0.05 | see section |
| [`--alt` and others](#other-options---alt---keep-low-freq---wagh---trunc-ok) | all | off | off |
| [`--winsize`](#windows---winsize---crit-val) | all | 100 kb | 100 kb |
| [`--crit-val`](#windows---winsize---crit-val) | all | 2 | 2 |

Each setting links to its section below, which explains why. In short:

- A cutoff of 0.1 for iHS saves work and keeps about 90% of the top
  windows. Between cutoffs of 0.025 and 0.1, iHH12's power moves by at
  most 0.05, and which is best depends on the panel size, so keep 0.05.
- nSL gains power with a limit of 200 sites on sequence data, mostly on
  soft sweeps. On dense data, also try 400. On genotyping arrays of 600 to
  20 sites per Mb, 200 agrees less with the whole panel's scan than 100.
  At 20 and 10 sites per Mb with the suggested `--max-gap`, a limit of the
  number of sites in 1 Mb reaches more windows than 100.
- Without `--density-norm`, about half of iHH12's top windows sit in the
  sparsest tenth of the genome.
- A fine genetic map miscalibrates iHS (also unphased iHS). XP-EHH gains
  little from one and loses loci.
- Small regions leave frequency bins short, so normalise over the whole
  genome.
- H12's window is counted in sites, so its length in bp follows marker
  density. Choose a window a few times your LD decay distance.
- Unphased iHS and nSL lose power to rare alleles in panels of fewer than
  1,600 haplotypes. The report names the `--maf` that leaves those loci out.
- Windows of iHH12 rank better by their mean score than by their share of
  extreme loci, which ties over whole groups of windows. Unphased iHS and
  nSL rank better by their mean score in small panels.
- The other rows change few loci on typical data, lose power, or move the
  top windows of real genomes without a reliable gain.

`--recommended` applies five rows of the table, each to its own
statistic: `--cutoff 0.1` for iHS, `--max-extend-nsl 200` for nSL,
`--density-norm` and `--win-rank mean` for iHH12, and `--win-rank mean`
for unphased iHS and nSL. It does not apply the normalisation row, which
depends on how the run is split, or the rows that say "see section". iHS
then runs at cutoff 0.1 while iHH12 keeps 0.05 in the same run.

```
houki --ihs --nsl --ihh12 --recommended data.vcf.gz --out scan
```

Some rows set the normalisation. When a run is split and normalised with
`houki norm`, give `--recommended` to both
([usage.md](usage.md#splitting-a-run-with-houki-norm)).

An option given on the command line overrides the preset for every
statistic, so `--recommended --cutoff 0.05` keeps 0.05 for iHS too. The
report lists what the preset changed.

```
  recommended    iHS --cutoff 0.1, nSL --max-extend-nsl 200, iHH12 --density-norm, iHH12 --win-rank mean
```

The other rows depend on the data and are left to you.

iHH12 and H12 also score regions of low recombination as sweeps, and
houki does not correct for this yet (see ["The local recombination
rate"](#the-local-recombination-rate)). Report the settings you used. Each
run writes them to `<PREFIX>.settings.json`.

## Read the first run's report

Run the statistics once with the defaults and read what houki reports on
stderr and in `<PREFIX>.log`. Here is the report for a chicken genome.

```
houki --ihs --nsl data.vcf.gz --out first
```

```
houki 1.4.0
  statistics    iHS, nSL
  input         data.vcf.gz
  output        first.*  (log: first.log)
  threads       44 (default: the physical cores)

Input
  rows read             12,820,250
    duplicate position     664,007  dropped
    bad genotype                 0  dropped
    MAF below 0.05         876,439  dropped
  loci kept             11,279,804  on 33 chromosomes, 98 haplotypes
  spacing                    41 bp  median between loci
    gaps over 20 kb            442  each counted as that long (--gap-scale)
    gaps over 200 kb            12  a locus whose curve crosses one is not written (--max-gap)
  nSL reach                ~4.1 kb  --max-extend-nsl 100 sites at this spacing

Results
           scored     written  not written  normalised  extreme  top 1% windows
  iHS  11,279,804  11,268,552       11,252  11,268,552  505,232             110
  nSL  11,279,804  11,271,247        8,557  11,271,247  440,275             110

  not written: EHH had not decayed at a chromosome end or the curve crossed a
    gap over --max-gap, or iHH was 0 (per chromosome in the log)
  normalised: 100 frequency bins. Loci in bins of fewer than 20 are left out
  extreme: |z| ≥ 2 (--crit-val 2)
  top 1% windows: 100 kb windows, ranked with at least 10 loci

  most extreme window
    iHS    Z:5,600,001-5,700,000, 185 of 185 loci beyond the cutoffs, peak 3.04 at 5,663,447
    nSL    Z:5,600,001-5,700,000, 183 of 185 loci beyond the cutoffs, peak 3.12 at 5,663,447

Check
  · The SD of normalised iHS scores differs between chromosomes (0.84 to 1.51
      over 33 chromosomes, 0.060 from 1 on average), so some are extreme more
      often.
    --norm-by chrom or --norm-groups standardise them apart (usage.md,
      Normalisation).
  · The SD of normalised nSL scores differs between chromosomes (0.86 to 1.44
      over 33 chromosomes, 0.051 from 1 on average), so some are extreme more
      often.
    --norm-by chrom or --norm-groups standardise them apart (usage.md,
      Normalisation).

Time and memory
  load           0.23 s
  scan           1.44 s  iHS + nSL in one pass, 599 chunks
  normalise      1.38 s  bins, normalised files, windows
  total          3.10 s
  peak memory  1.07 GiB

Sign: iHS and nSL above 0 mean the derived allele (1) has the longer
  haplotypes. rehh and Voight et al. (2006) use the opposite sign
```

Look at four parts of it.

- **Rows dropped** (Input). Rows at duplicate positions and rows with bad
  genotypes are dropped and counted. If the count is large, look at the
  VCF before any tuning.
- **Spacing** (Input). The median distance between loci tells you how far
  the limits counted in sites reach (the nSL reach row), and how often the
  limits in base pairs act (the gaps rows). After the MAF filter, human
  sequence data have about 150 bp between loci and a chicken genome about
  40 bp (Table 33).
- **Not written** (Results). A locus is not written when its EHH has not
  decayed by the end of the chromosome, or when its curve crosses a gap
  over `--max-gap`. Many such loci on a short scaffold or a small region
  mean the sequence is too short for the statistic there. They do not
  mean a setting is wrong. The log has the count per chromosome.
- **Check.** Anything that needs a look is listed here, warnings (`!`)
  before hints (`·`). Two hints point out a default this guide advises
  changing, when the data show that it matters. One is iHH12 without
  `--density-norm`, when its loci in the sparsest tenth of the windows are
  extreme at least twice as often as the others. The other is iHH12 windows
  ranked by their share of extreme loci, when at least 5% of the ranked
  windows tie at the cutoff of the top 1%, so that the top 1% is short. None
  of these appears with `--recommended` or when you set the option yourself.
  The default `--maf` in an unphased scan of iHS or nSL gets a warning, when
  the scan scores [rare alleles](#rare-alleles-in-unphased-scans---maf). It
  appears also with `--recommended`, but not when you set `--maf`. Each message
  says what happened and then, on its own line, what to do about it. This
  run has two hints because its chromosomes differ in how far the scores
  spread.

## The settings in detail

### The EHH cutoff (`--cutoff`)

**Default 0.05. Recommended: 0.1 for iHS; 0.05 for iHH12, unphased iHS,
XP-EHH and XP-nSL.**

*What it does.* A curve is integrated until its EHH (for iHH12, its
EHH12) falls to the cutoff. A higher cutoff ends curves earlier. That
means less work, and less of the long, noisy tail in each integral. nSL
has no cutoff, and its curves end at `--max-extend-nsl`.

*When it matters.* For iHS. In simulation, iHS gains power up to a cutoff
of 0.2–0.4, mostly on soft and old sweeps. At 0.3 it needs only 22–41% of
the EHH work (Table 16). On real genomes, a cutoff of 0.1 keeps about 90%
of the top-1% windows of 0.05 and saves 17–24% of the EHH work. A cutoff
of 0.3 replaces about half of the list (Table 19). Real data cannot show
which list is closer to the truth.

*What to do.* Keep 0.05 to compare with published scans. 0.1 saves work
and refines the candidate list without replacing it. In simulated
chicken histories it lowered iHS's power once, by 0.10 (95% interval 0.04
to 0.21), on the sweep at *s* 0.2 in the line of 200 founders, one of 333
comparisons made without a correction for multiple testing (Table 102). Treat 0.2 and above as a different analysis. For
iHH12, keep 0.05. From 0.025 to 0.1 its power moves by at most 0.05: at
100 haplotypes it is highest at 0.1 (0.83, against 0.82 at 0.05), at 1,000
at 0.025 (0.86, against 0.84). It falls on soft sweeps at higher cutoffs
(Table 16). Run time falls less than the EHH work, because reading the
file and sorting the haplotypes take the same time at any cutoff.

Keep 0.05 for unphased iHS, XP-EHH and XP-nSL as well. Unphased iHS loses
power above 0.1 and gains none below it (Table 36). XP-EHH and XP-nSL,
phased or unphased, lose power above 0.05 on sweeps with migration, by up
to 0.30 at 0.3. A cutoff of 0.025 gains up to 0.08 there, for 1.1–1.6
times the EHH work, but at most 0.02 on the design model (Table 38).

### How far a curve may run (`--max-extend`)

**Default 1 Mb. Recommended: the default.**

*What it does.* iHS, XP-EHH and iHH12 curves stop this far from their
locus, even if EHH is still above the cutoff.

*When it matters.* Rarely. It changes 0.004% of the iHS loci on a chicken
genome and 0.32% on human chromosome 22. It changes no iHH12 locus on
either (Table 33). Curves reach the cutoff long before the limit, so
lowering it saves nothing.

Many curves reach it when haplotypes are very long, for example after a
recent strong bottleneck or in inbred lines. A longer limit did not help
there. In a simulated chicken flock where the limit cut every neutral iHS,
iHH12 and Rsb curve, 4 Mb lowered the power on one sweep from 0.67 to 0.14
for Rsb and by 0.18 for iHH12, and in simulated inbred lines it brought no
reliable gain (Table 102, Section 3.41 of [research.md](research.md)).

*What to do.* Keep the default, also when many curves reach it. To see how
many do, run one chromosome with `--max-extend 0` (no limit, one thread)
and count the loci whose values differ.

### nSL's limit in sites (`--max-extend-nsl`)

**Default 100 sites. Recommended: 200 for nSL on sequence data, on dense
data also try 400; for nSL on arrays, 100, and at 20 and 10 sites per Mb
the number of sites in 1 Mb with the suggested `--max-gap`; 100 for
unphased nSL and XP-nSL.**

*What it does.* nSL and XP-nSL count distance in sites, and a curve stops
this many sites from its locus.

*When it matters.* Always. It is the one limit that ends nearly every
curve, over 99% of them on a chicken genome and on human chromosome 22
(Table 33). The report's nSL reach row says how far 100 sites reach. That
is about 4 kb at 40 bp between loci and 16 kb at 156 bp. With the
default, nSL looks only at the nearest few kb on dense data.

*What to do.* Keep 100 to compare with published scans. In simulation, a
longer limit has more power at human and at chicken density, mostly on
soft sweeps. 200 sites raise the mean power from 0.40–0.45 to 0.44–0.49,
for 1.4–1.7 times the EHH work, and 400 sites reach 0.50–0.52 at chicken
density (Table 34). Sweeps that ended long ago are detected only with
short limits. On real genomes, 200 sites keep 92 of 110 top-1% windows of
100 sites on the chicken genome and 8 of 10 on human chromosome 22. 400
sites keep 78 and 8 (Section 3.18).

The limit of 200 sites was evaluated on sequence data. Section 3.56 of
[research.md](research.md) compared limits on arrays thinned from a
chicken and a human panel, by how well an array's windows agree with the
whole panel's scan. It did not measure power. On arrays of 600 to 20 sites
per Mb, 200 sites agree less than 100 in 2 to 6 of each density's 10 cells
(a panel, a design of array and a statistic), by the share of windows with
a locus, the rank correlation or the top-1% windows recovered (Tables 219
and 220). Keep 100 there, not 200. At 20 and 10 sites per Mb with the
`--max-gap` the report suggests ([gaps](#gaps---gap-scale---max-gap)), a
limit of the number of sites in 1 Mb (20 or 10) gives more windows a locus
than 100, and in no cell loses more than one of the top-1% windows
(Tables 222 and 223). At 60 sites per Mb it gains in only 5 of 10 cells,
and 100 stays.
`--recommended` sets 200, so give `--max-extend-nsl` with the limit you
want: an option given on the command line takes precedence over
`--recommended`.

For unphased nSL, keep 100. A longer limit gains power only at 1,000
haplotypes and loses on an ongoing sweep at 100. At 200 sites, it keeps 6
of 10 top windows on human chromosome 22 (Table 37). For XP-nSL, keep 100
as well. Longer limits lose power on sweeps with migration, and for
unphased XP-nSL they change nothing (Table 38).

### Gaps (`--gap-scale`, `--max-gap`)

**Defaults 20 kb and 200 kb. Recommended: the defaults; on sparse loci, a
longer `--max-gap`.**

*What they do.* A step over a gap longer than `--gap-scale` counts as
`--gap-scale` long, so a stretch without markers does not add a large
area to the integral. For every statistic but H12, a locus whose curve
crosses a gap longer than `--max-gap` before it ends is not written.

*When they matter.* Where markers are sparse or the assembly has gaps.
The report's gaps rows count the gaps over each limit. `--gap-scale`
changes 1.5% of the iHS loci of a chicken genome and 2.2% of human
chromosome 22. On the chicken Z chromosome, whose loci are half as dense,
it changes 14% (Table 33). `--max-gap` drops 0.04% of the iHH12 loci of
a chicken genome and 0.03% of those of human chromosome 22 (Table 33).
For unphased iHS, `--gap-scale` changes 0.7% of the loci and
`--max-extend` none (Table 41).

A sweep is the one case where `--max-gap` can cost a whole signal. A
complete sweep can leave a region with almost no variation, and so a gap
longer than the limit. In simulated sweeps of that kind at a low rate, 177
of 500 regions kept no locus within 250 kb of the selected site, and power
fell from 0.96 to 0.62 (Section 3.39 of [research.md](research.md)). The
run says how many loci sit next to such a gap when they are more than a
hundredth of a statistic's loci.

On sparse loci, long gaps come from the spacing alone. Where 20 times the
mean spacing between loci, rounded to two figures, is more than
`--max-gap`, that message suggests that length as `--max-gap`, and not
`0`. The factor is that of the settings evaluated on genotyping arrays,
which set `--max-gap` to 20 times the mean spacing, and 200 kb at least
(Section 3.53). Most of what those settings gain in windows with a locus
comes from `--max-gap` (Section 3.55).

The same happens to iHH12. In three simulated chicken histories with
strong sweeps, 41–58% of the regions with a sweep kept no iHH12 locus near
the selected site, and `--max-gap 0` raised iHH12's power by 0.14–0.32
(Tables 102 and 103). There, it changed the power of iHS, nSL and the XP
statistics by at most 0.03.

*What to do.* Keep the defaults for a first scan, and take the suggested
`--max-gap` where the report gives one. If you scan iHH12 and
the report counts gaps over `--max-gap`, scan iHH12 a second time with
`--max-gap 0` and compare the top windows. For a window that is new in the
second scan, check whether it lies next to a gap.

If the report shows thousands of gaps over `--gap-scale` per chromosome,
the data are sparse for an EHH statistic, as with array data or
low-coverage regions. Expect scores there to depend on the limit, and
check whether your top windows sit next to gaps. If a top window or many
loci sit next to a long gap, look at what the gap is: an assembly gap, a
region no one could genotype, or a sweep that cleared the variation. `0`
turns either option off.

### iHH12 and marker density (`--density-norm`)

**Default off. Recommended: on, for a genome scan with iHH12.**

*What it does.* iHH12 is standardised over all loci at once. With
`--density-norm`, houki standardises iHH12 × √(local marker density)
instead. The density is counted within `--density-window` (default
500 kb) on each side.

*When it matters.* When marker density varies along the genome. iHH12 is
larger where markers are sparse, so a single genome-wide mean and standard
deviation mark sparse regions as extreme. On a chicken genome, 45% of the
top-1% windows lie in the sparsest tenth of the genome, and 10% with the
correction (Table 26). In simulation, the correction keeps the
false-positive rate at 0.2–2.4% at every density (Table 25).

On a human genome it removes only part of that excess. In two human
panels, 58% and 37% of the top-1% windows stayed in the sparsest tenth,
down from 83% and 63% (Table 119). Most of those windows lie where
recombination is rare, which the correction does not change
(Table 120, and [the local recombination rate](#the-local-recombination-rate)
below).

The correction can weaken a strong sweep, because the sweep itself removes
markers around its site. In simulated chicken lines with even marker
density, it lowered iHH12's power on strong sweeps by 0.12–0.13 in three
of four lines (Table 102).

*What to do.* Turn it on and compare both `.norm` files. A window that is
extreme only without the correction usually lies in a sparse region. That
can be a strong sweep or only a stretch with few markers. Keep
`--density-window` at 500 kb or more. A narrow window measures the density
at the sweep itself and removes part of its signal.

### The local recombination rate

**No setting corrects for it. Recommended: prefer iHS and nSL; check
iHH12 and H12 peaks against a recombination map.**

*What happens.* Haplotypes are long where recombination is rare, so
iHH12 and H12 score regions of low recombination as sweeps. For iHH12,
neutral regions in the lowest tenth of the human pedigree map exceed a
genome-wide 1% threshold in 10–12% of cases, and regions with a 300 kb
cold stretch in 92–100% (Table 27). `--density-norm` does not change
this. iHS compares the two alleles at the same place, so the rate cancels
out and iHS is calibrated at every local rate (Table 27).

*What to do.* If you have a recombination map, look up the local rate at
each iHH12 and H12 peak, and treat peaks in cold regions with caution.
Using a genetic map in the calculation does not fix this (see the next
section).

### A genetic map (`--map`)

**Default none. Recommended: none for iHS, unphased iHS and XP-EHH; for
iHH12 only with care.**

*What it does.* With a map, iHS, XP-EHH and iHH12 integrate EHH over
genetic distance, in the map's units, instead of base pairs.
`--max-extend`, `--gap-scale` and `--max-gap` stay in base pairs.

*When it matters, and what goes wrong.* A map looks like the natural
correction for a varying recombination rate, but it is not a safe one
(Table 29).

- **A fine map and iHS.** With the exact map at 10 kb steps, 5–10% of
  neutral regions in the lowest tenth of the rate, and half of those with
  a cold stretch, exceed the genome's iHS threshold, compared with
  0.4–2.1% without a map. Steps of zero rate make the two alleles'
  integrals more variable. Without a map, iHS needs no correction.
  Unphased iHS behaves the same way (Table 42).
- **A fine map and XP-EHH.** Both populations share the map, so it
  changes XP-EHH little: false positives move by at most 0.005 and power
  rises by 0.03–0.05 where the rate is low or average (Tables 42 and 43).
  On human chromosome 22 with the pedigree map, 17–28% of the loci drop
  out, because the map's steps of zero rate make an integral zero. 5 of
  the 10 top windows stay. Without a map, XP-EHH slightly favours
  low-recombination regions (2–4% of them above a 1% threshold), and a map
  does not change that.
- **A fine map and iHH12.** It removes the false positives in low-rate
  regions and creates new ones in high-rate regions (8–9% in the highest
  tenth), where few markers per unit of genetic distance lengthen the
  haplotypes.
- **A coarse map.** At 1 Mb steps iHS is unchanged, and iHH12 improves
  only where the low-rate stretch is longer than the map's step.
- **A rate floor (`--map-floor`).** It raises the map's lowest intervals,
  which is where both problems come from. Every locus a fine map costs is
  scored again, and the extreme iHS it produces is bounded, from 3.0% of
  the lowest-rate loci above \|z\| > 4 to 0.26% (Tables 86 and 87). For
  XP-EHH all ten of the top windows of a run without a map come back. The
  floor does not calibrate iHS: half of the neutral regions with a cold
  stretch still exceed the genome's threshold at a floor of 0.05, and an
  eighth at 0.2 (Table 88).
- **Reading the map another way.** A constant added to both integrals, the
  smallest integrals left out, and standardising within classes of the
  local rate were all measured against base pairs. None finds more sweeps.
  The best of them reaches the power of base pairs and still marks seven
  times as many neutral low-rate regions with 100 haplotypes and almost
  five times as many with 1,000 (Tables 88 and 89).
- **A map estimated from linkage disequilibrium.** Such a map is itself
  lowered at sweeps, because a sweep increases linkage disequilibrium.
  Using it divides part of the signal away. A pedigree or cross-based map
  does not have this problem, but it is usually coarser.

*What to do.* For iHS, unphased iHS, nSL and XP-EHH, use no map. For
iHH12, use one only if you compare both runs and understand where they
differ. A map smoothed to about 1 Mb does the least harm. Use a map to
reproduce a scan that used one. Where you must read a fine map, add
`--map-floor 0.05` so that no locus is lost to an interval without genetic
distance, and keep reading the low-rate regions with the same caution as
without it. [usage.md](usage.md#genetic-map) describes the format, and the
run reports how many loci were placed between map positions or beyond its
ends.

### Rare alleles in unphased scans (`--maf`)

**Default 0.05. Recommended for unphased iHS and nSL with fewer than 1,600
haplotypes: the value the report names, about 2 / √(haplotypes).**

*What happens.* Unphased iHS and nSL score loci whose minor allele has few
copies with a heavy tail. The largest scores of a neutral region are then
one and a half to two times those of the phased statistics, and a sweep
has to exceed them (Section 3.42 of [research.md](research.md)). The power
of the unphased statistics rises with the size of the panel. It is well below
that of the phased statistics at 100 haplotypes and close to it at 1,000
(Section 3.4 of [research.md](research.md)). A run without `--maf` counts
the scored loci with fewer copies than 2 × √(haplotypes), rounded up, and
names the `--maf` that leaves them out: 0.2 at 100 haplotypes and 0.145 at
200. From 1,600 haplotypes up, the default already does.

*What it costs.* The floor leaves out about half the loci at 100 haplotypes
and over a third at 200. It helps most for sweeps at intermediate
frequency. Where a completed sweep has left few loci, in a panel of 100
haplotypes, it gained nothing. The same value lowers the power of phased
iHS and nSL on old sweeps.

*What to do.* For a scan of unphased iHS or nSL, pass the `--maf` the
report names. In a panel of fewer than 16 haplotypes no `--maf` leaves
those loci out, and the warning says so. The unphased statistics between two
populations do not read `--maf`.

### Frequency bins (`--bins`)

**Default 100 bins. Recommended: normalise over the whole genome.**

iHS and nSL are standardised within bins of the derived-allele frequency,
and bins with fewer than 20 loci are left out. With 98 or 240 haplotypes
and a whole genome or a large chromosome, no bin is that small. On the two
smallest chicken chromosomes, 30 and 32, up to 11 of 89 bins are
(Table 33), and normalising each chromosome apart leaves 247 of their iHS
loci out (Section 3.28). On a single small region, bins do run short.

*What to do.* Normalise the whole genome together, in one run or by
joining separate runs with `houki norm`. Use fewer bins (`--bins 20`) only
when the whole dataset is small. The log lists the loci in each bin.

### H12 windows (`--h12-window`, `--h12-step`)

**Defaults 400 and 50 sites. Recommended: a window a few times your LD
decay distance; state it.**

H12's windows are counted in sites, so their length in base pairs follows
the marker density. 400 sites are about 16 kb at 40 bp between loci and
60 kb at 150 bp. Garud et al. (2015) chose the window so that linkage
disequilibrium decays within it under neutrality. With markers thinned to
a quarter and the window scaled down by the same factor, so that it spans
the same length, H12 has slightly more power than at full density. With
the window left at 400 sites, it loses power (Table 20). H12 has no
normalisation, and like iHH12 it is raised by a low recombination rate
(Table 27).

In simulation, windows of 100–200 sites raise the mean power over the
sweeps of most panels, by up to 0.12, but lose up to 0.67 on soft sweeps
from 5%. Windows of 800 sites and more lose power everywhere (Table 40).

*What to do.* Choose a window that spans a few times the distance at
which your data's linkage disequilibrium has decayed, and state it.

### Windows (`--winsize`, `--crit-val`)

**Defaults 100 kb and 2. Recommended: the defaults.**

The window summary ranks windows by their share of extreme loci, those
with |score| ≥ `--crit-val`. Neither option changes a score, only how the
scores are summarised.

| window | iHS | nSL | iHH12 | unphased iHS |
|---|---|---|---|---|
| 50 kb | 0.44 | 0.48 | 0.37 | 0.31 |
| 100 kb | 0.52 | 0.56 | 0.79 | 0.39 |
| 250 kb | 0.58 | 0.61 | 0.77 | 0.46 |
| 500 kb | 0.59 | 0.62 | 0.74 | 0.49 |

*Power of the window holding a simulated sweep, top 1% of windows,
critical value 2 (Table 44).*

- Windows of 250–500 kb catch more of a sweep whose signal spans several
  100 kb windows, but lose on young sweeps with a narrow footprint. On the
  chicken genome, they overlap only 50–69% of the 100 kb top windows, and
  they place a candidate less precisely (Table 45).
- 50 kb windows lose power for every statistic.
- A critical value of 2.5 changes the power of iHS, nSL and iHH12 by at
  most 0.02 and lowers that of the unphased statistics by 0.06–0.07.

*What to do.* Keep the defaults to compare with other scans. If your
sweeps are expected to be old or strong, also look at 250 kb windows and
report both. The top 1% is a rank, not a rate: for the score a neutral
window reaches with a given probability, see [null.md](null.md).

### Window rank (`--win-rank`)

**Default `share`. Recommended: `mean` for iHH12 and for unphased iHS and
nSL, `share` for the rest.**

The window summary ranks a window by the share of its loci that are extreme.
`--win-rank mean` ranks it by the mean of their normalised scores instead
(of their sizes for iHS and nSL, and the signed scores for iHH12), and
`--win-rank top` by the largest. The columns of the window file stay the
same, and `--layout detail` has the values (`mean_abs_norm`, `mean_norm`,
`score`). The report and the settings record name the measure.

| set | statistic | share | mean | top |
|---|---|---|---|---|
| 100 haplotypes | iHH12, top 1% | 0.78 | 0.82 | 0.83 |
| | iHH12, top 0.1% | 0.16 | 0.73 | 0.76 |
| | unphased iHS | 0.31 | 0.36 | 0.01 |
| | unphased nSL | 0.27 | 0.33 | 0.03 |
| 1,000 haplotypes | unphased iHS | 0.47 | 0.48 | 0.32 |
| | unphased nSL | 0.48 | 0.48 | 0.34 |
| map segments | iHH12, top 1% | 0.03 | 0.41 | 0.44 |
| chicken history | iHH12, top 1% | 0.78 | 0.81 | 0.71 |

*Power of the window holding a simulated sweep (Table 127).*

- iHH12 has loci that are extreme over whole windows or not at all, so the
  share reaches 1.00 and whole groups of windows tie at the cutoff of the
  top 1%. On a chicken genome 1,278 of 10,300 ranked windows tie there and
  52 are ranked 1, where 1% would be 103. The mean and the largest score do
  not tie, so either gives the top 1% its size and lets the top 0.1% be
  used. Where the recombination rate varies, only these two rank iHH12
  windows at all (Table 127).
- For iHH12 the mean and the largest score are within 0.03 of each other on
  the human panels. Under the chicken history the mean keeps the power of
  the share and the largest score loses 0.07 (Table 128), so the mean is
  the one recommended.
- Unphased iHS and nSL gain from the mean in small panels (0.05 and 0.06 at
  100 haplotypes) and nothing at 1,000, so the gain depends on the panel and
  no count of a run says which one it is. The largest score ranks them far
  worse.
- iHS and nSL gain 0.04 at most from any summary, and the mean ranks
  XP-EHH, XP-nSL and Rsb 0.08 to 0.12 worse under the chicken history
  (Table 128), so those keep the share.
- The top windows of a real genome change with the measure. For iHS and nSL
  the mean keeps 14 to 17 of the share's top 20 windows (Table 133). For
  iHH12 the share cannot name a top 20: on a chicken genome 279 windows tie
  at a share of 1.00. The 20 windows with the highest mean are all among
  them, and 18 of those are also among the 20 with the largest score
  (Table 174). A scan compared with another one has to say which measure
  ranked it.
- A window near `--min-snps` is ranked against windows as thin as itself, so
  its rank is a weak statement. A larger `--min-snps` loses power under every
  measure (iHS 0.45 at 10 loci, 0.35 at 50) and does not make the top 1%
  more exact, so keep the default.

*What to do.* Use `--recommended`, or rank iHH12 windows by `mean`, and
unphased iHS and nSL windows too when the panel has a few hundred haplotypes
or fewer. State the measure with the windows you report.
[null.md](null.md#step-4-the-output) gives a cutoff for each of the three.

### Other options (`--alt`, `--keep-low-freq`, `--wagh`, `--trunc-ok`)

**Default off. Recommended: off.**

- `--alt` lowers the power of iHS and unphased iHS, most at 100
  haplotypes. It changes the power of nSL, iHH12 and the two-population
  statistics by at most 0.03 on average. For unphased nSL it raises power
  in simulation, but on human chromosome 22 none of the 10 top windows
  stays in the top 1% (Table 39).
- `--keep-low-freq` raises iHH12's power in simulation by 0.02–0.06, for
  3.3 times the EHH work. On human chromosome 22, one of 5 top windows
  stays, for 12 times the work (Table 39). For the other statistics, it
  changes the mean power by −0.03 to +0.01.
- `--wagh` changes the power of XP-EHH and XP-nSL by at most 0.03
  (Table 38).
- `--trunc-ok` adds the loci near chromosome ends, under 0.2% of all
  (Table 41).

## Trying settings on your own data

Real data have no known answer, so no setting can be shown to be better
on them. What you can measure is whether a change refines your candidate
list or replaces it. Runs are cheap, so compare a few values of each
setting that matters for your data.

```
houki --ihs data.vcf.gz --out base
houki --ihs data.vcf.gz --cutoff 0.1 --out changed
```

Each run writes `<PREFIX>.ihs.out.100bins.norm.100kb.windows`. Its
`perc` column ranks the windows, with 1 for the top 1% and 5 for the top
5%. Join the two files on `chr` and `start`. Then count how many of the
base run's windows with `perc` = 1 also have `perc` = 1, or 1 or 5, in the
changed run. In the evaluations here, a change that kept about 90% of the
top 1%, with nearly all of the rest still in the top 5%, was a refinement.
Examples are cutoff 0.1 and an nSL limit of 200. A change that kept half
was a different analysis, as with cutoff 0.3. Either way, report the
setting you used.

`prototype/evaluate.py analyse cutoffs-real` and `analyse nsl-real` do
this comparison for the datasets of [research.md](research.md), and can be
adapted.
