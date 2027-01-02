# Usage

This page describes every option of houki and every file it writes. For
a first run, start with the quickstart in the [README](../README.md).
`houki -h` prints a short help and `houki --help` a long one. The
differences from selscan are listed in [compatibility.md](compatibility.md).

## Input

The input is one VCF, plain or bgzip-compressed, given as the only
positional argument. `-` reads standard input.

```sh
houki --ihs data.vcf.gz
bcftools view -r 1 data.bcf | houki --ihs -
```

The VCF may hold several chromosomes, each in one block of rows sorted by
position. Standard input can be read only once, so a run that reads the
file twice needs a file: iHS or nSL together with XP-EHH, XP-nSL or Rsb.

**Genotypes** must be phased and biallelic, so `0|0`, `0|1`, `1|0` or
`1|1`. Other FORMAT fields after the genotype are ignored. With
`--unphased`, houki also reads `0/1`. A row with any other genotype
(missing, haploid, multiallelic or malformed) is skipped and counted, and
the report names the first row of each kind. With `--strict`, houki stops
at the first such row instead. When at least half of the rows are dropped
because a genotype is unphased, the report warns and names `--unphased`.

**Duplicate positions.** When a position occurs on more than one row, all
of its rows are dropped.

**Derived allele.** houki takes allele 1 as the derived allele. That is
ALT, unless `--ancestral` reads the ancestral allele from `INFO/AA`.

```
#CHROM  POS       ID  REF  ALT  QUAL  FILTER  INFO
22      16050075  .   A    G    .     PASS    AA=G
```

Here AA is ALT, so the alleles are swapped and G becomes allele 0. A site
whose AA is missing, unknown (`.`, `-`, `N`) or neither REF nor ALT is
skipped. Case is ignored, and only the part before a `|` is read, since
1000 Genomes writes values like `AA=a|||`.

## Statistics

Choose at least one statistic. Without one, houki prints its help and
exits with status 2. Each statistic writes `<PREFIX>.<statistic>.out`, and
every run writes `<PREFIX>.log` and `<PREFIX>.settings.json`
(["What a run reports"](#what-a-run-reports)).

| Flag | Statistic | Normalised |
|---|---|---|
| `--ihs` | iHS (Voight et al. 2006) | per frequency bin |
| `--nsl` | nSL (Ferrer-Admetlla et al. 2014) | per frequency bin |
| `--ihh12` | iHH12 (Torres et al. 2018) | one bin, top tail |
| `--h12` | H1, H12, H123, H2/H1 (Garud et al. 2015) | no |
| `--xpehh` | XP-EHH (Sabeti et al. 2007) | one bin |
| `--xpnsl` | XP-nSL (Szpiech et al. 2021) | one bin |
| `--rsb` | Rsb (Tang et al. 2007) | one bin |

iHS, nSL, iHH12 and H12 use the samples in `--pop` and the sites at MAF ≥
`--maf`. XP-EHH, XP-nSL and Rsb compare `--pop` with `--ref-pop` and use
the sites that are polymorphic in both populations together.

nSL and XP-nSL are iHS and XP-EHH with distance counted in sites instead
of base pairs. iHH12 is iHS's integral over all haplotypes, with the two
most common haplotypes counted as one. H12 is computed in windows of
sites (`--h12-window`, `--h12-step`).

Rsb follows rehh's rules. In each population, nEHHS at a site is the
share of the pairs within the core's alleles that agree from the core to
that site. A population's curve ends once its nEHHS is at or below
`--cutoff`, and INES is the area above `--cutoff`. Rsb is ln(INES of
`--pop` / INES of `--ref-pop`).

`--unphased` turns `--ihs`, `--nsl`, `--xpehh` and `--xpnsl` into their
unphased versions (Szpiech 2024), which group individuals by genotype. It
also turns `--rsb` into unphased Rsb: nEHHS is then the share of the pairs
of individuals within the core's genotypes whose genotypes agree from the
core to that site. It cannot be combined with `--ihh12` or `--h12`.
Unphased iHS and nSL skip a site where more than 1 − `--maf` of the
individuals are heterozygous, which is above 95% at the default. The
unphased XP statistics and Rsb skip a site where every individual has the
same genotype.

`--ihs --nsl` share one pass over the data, and so do `--xpehh`,
`--xpnsl` and `--rsb`, any two or all three. That is faster than
separate runs but uses more memory
([benchmarks.md](benchmarks.md#statistics)). `--separate-passes` scans
each statistic on its own, with the same output. iHH12 and H12 always take a
pass of their own, and with `--unphased` so do iHS and nSL.

## Populations

`--pop FILE` names the samples to study, one per line.

```
# YRI.txt
NA18486
NA18488
NA18489
```

Blank lines and lines starting with `#` are skipped, and only the first
word of a line is read.

Without `--pop`, iHS, nSL, iHH12 and H12 use every sample in the VCF. With
it, they use only the listed samples, exactly as if the VCF had been cut
down to them first with `bcftools view -S`. The MAF filter is computed
over those samples alone, and a bad genotype in any other sample does not
cause a row to be skipped.

`--xpehh`, `--xpnsl` and `--rsb` compare two populations and need both
`--pop` and `--ref-pop`. No sample may be in both.

```sh
houki --ihs --xpehh all.vcf.gz --pop YRI.txt --ref-pop CEU.txt --out yri
# yri.ihs.out: iHS within YRI
# yri.xpehh.out: YRI against CEU
```

### Several populations in one run

`--pops FILE` scans every population of a VCF in one run. The file names
a sample and its population on each line.

```
# pops.txt
NA18486  YRI
NA18488  YRI
NA12878  CEU
```

Blank lines and lines starting with `#` are skipped, and words after the
second are not read. A sample can be listed once. Samples of the VCF that
the file does not list are not read.

```sh
houki --ihs --nsl all.vcf.gz --pops pops.txt --out scan/all
# scan/all.YRI.ihs.out, scan/all.YRI.nsl.out and their normalised files
# scan/all.CEU.ihs.out, scan/all.CEU.nsl.out and their normalised files
# scan/all.log
```

The VCF is read once. Each population is then filtered, scanned and
normalised on its own, so its files are byte for byte those of a run with
`--pop`, that population's samples and `--out <PREFIX>.<POP>`. The
populations are scanned in the order in which the file first names them,
and `--only YRI,CEU` scans some of them.

A population's name becomes part of file names. It cannot contain `/` or
`\`, start with a dot or end in `.out` or `.gz`, and two names cannot
differ only in case.

`--pops` takes the statistics of one population. `--xpehh`, `--xpnsl` and
`--rsb` need `--pop` and `--ref-pop`. The panels of all populations are
held in memory from the load until each one has been scanned.

## Options

### Input and filters

**`--maf <MAF>`** (default `0.05`) drops sites with a lower minor allele
frequency, for iHS, nSL, iHH12 and H12.

**`--keep-low-freq`** keeps the sites below `--maf` in the panel. Curves
extend across them and H12's windows count them, but no locus is written
at them.

**`--pop <FILE>`** and **`--ref-pop <FILE>`** choose the populations (see
above). By default, all samples are used.

**`--pops <FILE>`** scans each population of the file in the same run, and
**`--only <NAME,...>`** some of them (see
[above](#several-populations-in-one-run)).

**`--ancestral`** takes the derived allele from `INFO/AA` (see above).

**`--unphased`** reads unphased genotypes, with `--ihs`, `--nsl`,
`--xpehh`, `--xpnsl` or `--rsb`.

**`--strict`** stops at the first bad genotype instead of skipping its
row.

**`--chrom <NAME>`** reads only the named chromosomes. Repeat it, or
write `A,B`.

**`--region <CHR:START-END>`** scores only this region. Regions are
1-based and inclusive. The option can be repeated, with one region per
chromosome. `CHR:START-` runs to the end of the chromosome, and
`{NAME}:...` quotes a name that contains a colon. A region has exactly the
loci of a whole-chromosome run, because houki also reads the sites around
it that a curve can reach. For nSL and XP-nSL, that is the whole
chromosome.

**`--no-index`** ignores the VCF's index (see [Index](#index)).

**`--map <FILE>`** reads a genetic map (see [Genetic map](#genetic-map)).

### Output and threads

**`--out <PREFIX>`** (default `houki`) is the prefix of every file
written. When one statistic runs, a name that ends in `.out` or `.out.gz`
is used as the output file itself. `--out /dev/null` discards every output
and writes no log. A prefix needs a file name, so `--out results/` is an
error, and so is an `--out` that would write onto the VCF, the map or a
sample list.

**`--gzip`** compresses the outputs in bgzip format: the statistics'
files as `.out.gz`, and the normalised files and the window files with
`.gz` after their names, as in `.ihs.out.100bins.norm.gz` and
`.ihs.out.100bins.norm.100kb.windows.gz`. They can be read with `zcat`.
The `.out.gz` and normalised files can be indexed with
`tabix -s1 -b3 -e3 -S1`, the window files with `tabix -s1 -b2 -e3 -S1`.

**`--layout <detail|plain>`** (default `detail`) chooses the columns.
`plain` writes only the standard ones (see [Outputs](#outputs)).

**`--threads <N>`** (default: the physical cores) sets the number of
threads. The output is the same at any count. houki counts physical
cores, because hyperthreads add little
([benchmarks.md](benchmarks.md#threads)).

**`--team <K>`** sets how many threads share one scan on panels of 100,000
haplotypes and more. By default, houki chooses per panel, and `1` turns the
split off. The threads of a team wait for one another at every step. On a
machine where other jobs already keep every CPU busy, the team keeps
waiting for whichever of its threads the system has paused, and the scan
becomes several times slower. In that case, run with `--team 1`.

```
houki --ihs big.vcf.gz --threads 44 --team 1
```

**`--separate-passes`** gives each statistic its own pass (see
[Statistics](#statistics)).

**`--recommended`** applies the settings that
[setup.md](setup.md#recommendations) recommends for each statistic. It
sets iHS `--cutoff 0.1`, nSL `--max-extend-nsl 200`, iHH12
`--density-norm` and `--win-rank mean`, and unphased iHS and nSL
`--win-rank mean`. It leaves the other statistics at the defaults, so iHS
and iHH12 can use different cutoffs in the same run. An option given on
the command line overrides the preset for every statistic. The report's
header lists what the preset changed, and the log lists every value per
statistic.

**`--timing`** adds a machine-readable TIMING line to stderr.

### Haplotype curves

These options control how far each EHH curve runs from its core locus and
how it is integrated.

| Option | Default | Used by |
|---|---|---|
| `--cutoff <X>` | `0.05` | iHS, iHH12, XP-EHH, XP-nSL, Rsb |
| `--max-extend <BP>` | `1000000` | iHS, iHH12, XP-EHH, Rsb |
| `--max-extend-nsl <SITES>` | `100` | nSL, XP-nSL |
| `--gap-scale <BP>` | `20000` | all but H12 |
| `--max-gap <BP>` | `200000` | all but H12 |
| `--trunc-ok` | off | all but H12 |
| `--alt` | off | all but H12 and Rsb |
| `--wagh` | off | XP-EHH, XP-nSL |
| `--h12-window <SITES>` | `400` | H12 |
| `--h12-step <SITES>` | `50` | H12 |

**`--cutoff`** ends a curve once EHH has decayed to this value.

- For iHS, an allele whose EHH reaches the cutoff adds nothing more, and
  the curve ends once both alleles have reached it.
- For XP-EHH and XP-nSL, the curve ends once the pooled EHH of both
  populations reaches it.
- For iHH12, the curve ends once EHH12 reaches it.
- For Rsb, each population's curve ends once its nEHHS reaches it, and
  INES counts only the area above it.
- nSL has no cutoff. Its curves run to `--max-extend-nsl`.

**`--max-extend`** stops a curve at the first site at least this many bp
from its core, and the locus is still written. It takes a whole number of
bp. `0` means unlimited and runs on one thread.
**`--max-extend-nsl`** is the same limit in sites, for nSL and XP-nSL.

**`--gap-scale`** counts a step over a longer gap as only this long. For
nSL, each step's weight is reduced in proportion. `0` turns it off.

**`--max-gap`** drops a locus whose curve crosses a gap longer than this.
A curve that has already ended is not affected. `0` turns it off. When more
than a hundredth of a statistic's loci are lost next to such gaps, the
report says so and suggests `0`, or on sparse loci a longer value
([setup.md](setup.md#gaps---gap-scale---max-gap)).

**`--trunc-ok`** writes the loci whose curve reaches the first or last site
of the chromosome before it ends, integrated up to that site. Without it,
they are not written. A curve that crosses a gap over `--max-gap` is still
skipped.

**`--alt`** computes EHH as the sum of the squared frequencies of the
haplotypes that agree from the core on (genotype sequences with
`--unphased`), instead of the share of pairs that agree. A class whose
haplotypes are all distinct then keeps EHH 1/n instead of 0. A class of
fewer than 1/cutoff haplotypes (20 at the default cutoff) therefore never
decays to the cutoff. Its curve ends only at `--max-extend`, at a
chromosome's end or once every haplotype is distinct.

**`--wagh`** computes each population's EHH over the pairs within its core
alleles instead of all its pairs, so it starts at 1 at the core (Wagh et
al. 2012). The pooled EHH that `--cutoff` tests still uses all pairs.
`--wagh` works on phased data only, and not together with `--alt`.

### Genetic map

Without a map, distances are physical, in Mb. `--map FILE` gives a
genetic map with one site per line, in the columns `CHR ID CM BP`.

```
16  .  0.000  503759
16  .  0.412  612004
16  .  0.951  780320
```

iHH is then integrated over genetic distance, in the map's units. The
limits `--max-extend`, `--gap-scale`, `--max-gap` and the reach around a
`--region` stay in base pairs. A site listed in the map takes its CM.
Other sites are placed by linear interpolation between map positions, or
beyond the map's ends at the rate of the nearest interval. The report says
how many sites were placed each way. nSL counts sites and does not use the
map.

A fine map can hold intervals with almost no genetic distance. A curve
that lies in them is integrated over nothing, so iHS becomes extreme
there and an XP-EHH integral can come out zero, which costs the locus.
The run says how many loci it loses that way.

**`--map-floor F`** raises every interval of the map below F times its
chromosome's mean rate to that rate, and scales the other intervals so
that the chromosome keeps its length in cM. F is above 0 and below 1, and
the option needs `--map`. A chromosome with fewer than two map positions,
or no span in cM, is left as it is. The report says how many intervals
were raised and how many sites lie in them. The floor is off by default.

### Index

With `--chrom` or `--region` on a bgzip-compressed VCF, houki uses an
index beside the file if there is one, first `FILE.vcf.gz.tbi` and then
`FILE.vcf.gz.csi`. You can make one with bcftools.

```sh
bcftools index -t FILE.vcf.gz
```

houki then starts reading at the region instead of at the top of the
file. A region near the end of a large file loads several times faster
([benchmarks.md](benchmarks.md#reading-a-region)).

Reading from the region instead of the top changes three things.

- **`id` counts from the first site read**, not from the chromosome's
  first site. Join outputs on `chr` and `pos` instead of `id`. The other
  columns are identical. When the whole chromosome is read anyway, `id` is
  identical too. That is so with `--chrom`, with `--max-extend 0`, and in
  a region for nSL and XP-nSL, phased or unphased, whose reach counts
  sites. A run's other one-population statistics share nSL's read, and its
  other two-population statistics share XP-nSL's.
- **The filter counts** in the report cover only the rows read.
- **Rows before the region are not checked**, so an unsorted file or bad
  genotypes there go unnoticed.

`--no-index` ignores the index and reads the file from the top. houki also
reads from the top, and says so in the report, when there is no index,
when the index is older than the VCF, or when the input is not bgzip
(plain gzip, uncompressed, or standard input).

## Outputs

Every output is tab-separated text with a header line and six decimals. A
run prints the same digits at any number of threads. Without a genetic
map, the integrals of every statistic but iHH12 are summed in whole
numbers and rounded once. An integral often lies exactly halfway between
two six-decimal values, because it is a simple fraction of whole base
pairs, and there its last digit can differ by one unit from the output of
a program that adds the same terms in floating point
([compatibility.md](compatibility.md#what-differs)).
These are the first lines of a `.ihs.out`.

```
chr  id  pos     freq      ihh1      ihh0      ihs        ihh1_left  ihh1_right  ihh0_left  ihh0_right
16   33  503930  0.244898  0.006733  0.003344  0.303894   0.001054   0.005679    0.000784   0.002560
16   40  504012  0.704082  0.004034  0.005202  -0.110451  0.000813   0.003221    0.000627   0.004575
```

Each file has standard columns, and `--layout detail` (the default) adds
more after them. The lines starting with `+` are the added columns.

```
.ihs.out, .nsl.out            chr id pos freq ihh1 ihh0 ihs        (nsl in .nsl.out)
                              + ihh1_left ihh1_right ihh0_left ihh0_right
unphased .ihs.out, .nsl.out   chr id pos freq ihh1 ihh0 ihs        (nsl in .nsl.out)
                              + hom2_ihh hom2_cihh hom0_ihh hom0_cihh
.ihh12.out                    chr id pos freq ihh12
                              + ihh12_left ihh12_right
.xpehh.out                    chr id pos gpos p1 ihh1 p2 ihh2 xpehh
                              + ihh1_left ihh1_right ihh2_left ihh2_right
.xpnsl.out                    chr id pos gpos p1 sL1 p2 sL2 xpnsl
                              + sL1_left sL1_right sL2_left sL2_right
.rsb.out                      chr id pos p1 p2 ines1 ines2 rsb
                              + ines1_left ines1_right ines2_left ines2_right
.h12.out                      chr start end haplotypes h1 h12 h123 h2_h1
```

| Column | Meaning |
|---|---|
| `id` | the locus's index among the chromosome's loci (see [Index](#index)) |
| `freq` | frequency of allele 1 |
| `p1`, `p2` | frequency of allele 1 in `--pop` and in `--ref-pop` |
| `gpos` | position in Mb, or in the map's units with `--map` |
| `ihh1`, `ihh0` | iHH of allele 1 and of allele 0 |
| `ihs`, `nsl` | log10(ihh1 / ihh0), before normalisation |
| `xpehh`, `xpnsl` | log10(ihh1 / ihh2), before normalisation |
| `ines1`, `ines2` | INES in `--pop` and in `--ref-pop` |
| `rsb` | ln(ines1 / ines2), before normalisation |
| `start`, `end` | first and last position of an H12 window |
| `haplotypes` | distinct haplotypes in the window |

The `_left` and `_right` columns split an integral into the parts on each
side of the core. In the unphased files, `ihh1` and `ihh0` are log10(iHH /
ciHH) of the two homozygotes, and `ihs` is the first if it is larger, or
else minus the second.

**Sign.** iHS and nSL above 0 mean that the derived allele has the longer
haplotypes. rehh and Voight et al. (2006) use the opposite sign. XP-EHH
and XP-nSL above 0 mean longer haplotypes in `--pop`, and so does Rsb, as
in rehh.

### Normalisation

By default, each run also normalises its scores over all chromosomes of
the run together, and writes a `.norm` file beside each `.out`.

| Statistic | File | Normalised |
|---|---|---|
| iHS, nSL | `.ihs.out.100bins.norm` | per allele-frequency bin |
| iHH12 | `.ihh12.out.norm` | over all loci, top tail only |
| XP-EHH, XP-nSL, Rsb | `.xpehh.out.norm` | over all loci |

```
chr  id  pos     freq      ihh1      ihh0      ihs        norm_ihs  crit
16   33  503930  0.244898  0.006733  0.003344  0.303894   0.154308  0
```

Each `.norm` file has the standard columns, then the normalised score
(`norm_ihs`, `norm_nsl` and so on) and `crit`. `crit` is 1 where the score
is extreme, meaning |score| ≥ `--crit-val` or in the `--crit-percent`
tails. For the XP statistics and Rsb, it is -1 at the bottom tail. `norm_ihs` is
the value usually called iHS. Loci in frequency bins of fewer than 20 loci
are left out. For iHH12, only the top tail counts as extreme.

Normalising a genome against itself ranks its windows but does not say how
often a neutral genome produces such a window.
[null.md](null.md) builds a reference for that from simulated neutral data.

**`--density-norm`** (iHH12 only) standardises iHH12 × √density instead of
iHH12 and writes `.ihh12.out.density.norm`. iHH12 is larger where markers
are sparse, so a single genome-wide normalisation marks sparse regions as
extreme. The product is nearly independent of marker density
([research.md](research.md), 3.13). The density of a locus is the number
of loci within `--density-window` bp on each side, per bp.

| Option | Default | Effect |
|---|---|---|
| `--no-norm` | off | write only the `.out` files |
| `--bins <N>` | `100` | number of frequency bins |
| `--bin-width <W>` | | bins of this width, e.g. `0.025` |
| `--bin-mode <M>` | `width` | `width` or `count` (see below) |
| `--crit-val <X>` | `2` | extreme at \|score\| ≥ X |
| `--crit-percent <P>` | | the most extreme fraction P is extreme |
| `--density-norm` | off | iHH12 × √density (see above) |
| `--density-window <BP>` | `500000` | half-width of the density window |
| `--norm-center <C>` | `mean` | `mean` or `median` of each bin |
| `--norm-scale <S>` | `sd` | `sd` or `mad` of each bin |
| `--p-value <TAIL>` | | add `logp`: `two-sided`, `right`, `left` |
| `--p-adjust <M>` | | add `logp_adj`: `bonferroni` or `bh` |
| `--norm-by <BY>` | `genome` | `genome` or `chrom` (see below) |
| `--norm-groups <FILE>` | | normalise groups of chromosomes |

`--crit-percent` counts both tails and takes 0 < P < 1.

**Centre and scale.** By default, each bin's scores are standardised by
their mean and sample standard deviation. `--norm-center median` and
`--norm-scale mad` use the median and the median absolute deviation from
the median instead, which a few extreme scores move less. The MAD is
multiplied by 1.4826, as in R's `mad`, so that it equals the standard
deviation of normal scores. The two options can be combined freely and
apply to every statistic. The log lists each bin's centre and scale.

**P-values.** `--p-value` adds a column `logp` after `crit`: −log10 of
the p-value of the normalised score under a standard normal, as rehh
computes it. `two-sided` is 2 P(Z ≥ |z|), `right` is P(Z ≥ z) and `left`
is P(Z ≤ z). `--p-adjust` adds `logp_adj`, the same p-value adjusted for
the number of loci in the `.norm` (in all files, for `houki norm`):
`bonferroni` multiplies it by that number, and `bh` applies Benjamini and
Hochberg's (1995) false discovery rate procedure, as R's `p.adjust`.
Both are capped at p = 1, that is `logp_adj` ≥ 0. `crit` and the windows
do not depend on these columns. iHH12's scores are skewed and only their
top tail is extreme, so its normal p-values are approximate; the report
says so when they are asked for. For every statistic the standard normal
is an assumption. Normalised scores often have heavier tails than it, so
extreme loci then get p-values that are too small, and `logp_adj` keeps
more loci than its nominal rate suggests. This also happens without
selection. In simulated neutral genomes iHH12, Rsb and unphased iHS and
nSL usually have such tails, and iHS and nSL have them where the
recombination rate varies (Tables 121 and 122 of
[research.md](research.md)). When p-values are asked for and at least ten
times as many loci lie beyond 4 as a standard normal has there, the report
gives the count under Check. Read the p-values then as a ranking, not as
probabilities.

**Equal-count bins.** iHS and nSL are binned by frequency into bins of
equal width by default. `--bin-mode count` places the `--bins` edges at
quantiles of the loci's frequencies instead, so that each bin holds
about as many loci. Loci of one frequency always share a bin, so a
frequency held by many loci can leave fewer bins than asked for. The
file keeps its name (`.100bins.norm`), and the log lists each bin's
upper edge.

**By chromosome or group.** By default, all loci of a run share one set
of bins. `--norm-by chrom` gives each chromosome its own bins, centre and
scale, so a chromosome is normalised as if it had been run alone.
`--norm-groups FILE` pools chromosomes instead: the file has two columns,
chromosome and group, separated by tabs or spaces, and lines starting
with `#` are skipped. Small chromosomes then share bins, for example
chicken's microchromosomes, which alone hold too few loci per bin
([research.md](research.md), 3.28).
Chromosomes the file does not list are normalised together as one more
group, with a warning. The `--crit-percent` cutoffs, the window ranks and
the number of tests in `--p-adjust` stay over all loci. The log lists the
bins of every group. When one set of bins fits the chromosomes unevenly,
the report suggests these options: it compares the SD of each
chromosome's normalised scores, which should be near 1, over the
chromosomes with at least 1,000 loci.

```
# chromosome  group
1   macro
2   macro
11  micro
12  micro
```

### Windows

Each `.norm` file comes with a summary in 100 kb windows, written to
`<norm file>.100kb.windows`. A window length that is not whole kilobases
is named in base pairs, as in `.500bp.windows`.

```
chr  start   end     n_snps  frac_extreme  perc  score
16   600001  700000  368     0.029891      100   2.813541
16   700001  800000  321     0.218069      1     5.083164
```

| Column | Meaning |
|---|---|
| `n_snps` | loci in the window |
| `frac_extreme` | share of them that are extreme |
| `perc` | rank among windows with a similar number of loci |
| `score` | largest \|normalised score\| |

In `perc`, 1 means the top 1%, 5 the top 5% and 100 the rest. -1 means
the window has too few loci to be ranked. For iHH12, `score` is the
largest score, not the largest absolute value, and the peak is its locus.

The XP statistics and Rsb have one set of columns per tail instead: `frac_top`,
`frac_bottom`, `perc_top`, `perc_bottom`, `top_score` and `bottom_score`.
For the one-population statistics, `--layout detail` adds the count of
extreme loci, the positive and negative shares with their ranks, the mean,
the standard deviation, the mean absolute value, the minimum and maximum of
the normalised score, and the position of the peak. The peak is the locus
of `score`: the first one, in position order, among those whose score
prints as it does. For the XP statistics and Rsb, it adds the count of
extreme loci in each tail (`n_top`, `n_bottom`), the mean, the standard
deviation and the mean absolute value of the normalised score, and the
position of the peak, the locus of the largest \|normalised score\|.

| Option | Default | Effect |
|---|---|---|
| `--no-windows` | off | no window files |
| `--winsize <BP>` | `100000` | window length |
| `--win-step <BP>` | `--winsize` | distance between window starts |
| `--win-offset <BP>` | `0` | the first window starts at 1 + this |
| `--min-snps <N>` | `10` | fewer loci: listed, not ranked |
| `--qbins <N>` | `10` | groups of locus count for ranking |
| `--win-crit <X>` | `crit` | extreme in windows at \|score\| ≥ X |
| `--win-rank <MEASURE>` | `share` | what ranks a window: `share`, `mean` or `top` |

A `--win-step` smaller than `--winsize` gives overlapping windows. Windows
are ranked within `--qbins` groups of similar locus count. By default, a
locus counts as extreme in windows when its `crit` is set.

`--win-rank` sets the number that `perc` ranks. `share` ranks the share of
extreme loci. `mean` ranks the mean of the normalised scores of the
window's loci, and `top` their largest. For iHS and nSL, in the unphased
scans too, `mean` and `top` take the size of the scores, so they are
`mean_abs_norm` and `score`. For iHH12 they take the scores themselves, the
signed mean and the largest score. XP-EHH, XP-nSL and Rsb rank each tail
apart: the top tail by the mean or the largest of the scores, the bottom
tail by the negative of the mean or of the smallest. For the one-population
statistics, the positive and negative ranks of `--layout detail` follow the
same rule, with the negative one taken from the negative of the mean or of
the smallest score.

The columns of the window file do not change, only which number `perc`
ranks, and the file name does not either, so two runs that differ only in
`--win-rank` overwrite each other's files. `--layout detail` has the values in the
same row: `mean_abs_norm`, `mean_norm`, `max_norm`, `min_norm` and
`score`, and for the XP statistics and Rsb `mean_norm`, `top_score` and
`bottom_score`. The settings record names the measure (`windows.win_rank`), and so does
the report. A window with fewer than `--min-snps` loci is not ranked under
any measure, and the ranking within `--qbins` groups of locus count is the
same. `--win-rank` is one setting for the run, applied to every statistic in
it, and `--recommended` sets it for some of them
([setup.md](setup.md#window-rank---win-rank)). It cannot be combined with
`--no-windows`. [null.md](null.md#step-4-the-output) gives a cutoff from
simulated neutral data for each of the three measures.

### Splitting a run with `houki norm`

Normalisation needs the scores of the whole genome. To split a run across
machines, run each part with `--no-norm`, then normalise the outputs
together.

```sh
houki --ihs genome.vcf.gz --chrom 1 --no-norm --out chr1    # one per machine
houki --ihs genome.vcf.gz --chrom 2 --no-norm --out chr2
houki norm --ihs --files chr1.ihs.out chr2.ihs.out          # chrN.ihs.out.100bins.norm
```

`houki norm` takes one of `--ihs`, `--nsl`, `--xpehh`, `--xpnsl`, `--rsb`
and `--ihh12`, plus the normalisation and window options above and
`--recommended`. It reads houki's and selscan's `.out` files, plain or
gzip-compressed, and writes its log to `<first normalised file>.log` unless
`--log` names another file. It reads scores printed with six decimals, so
its normalised scores match a single run's up to the sixth decimal, and up
to the fifth for iHH12 with `--density-norm`.

Part of what `--recommended` sets belongs to the normalisation, so a split
run of a scan with `--recommended` gives the option to `houki norm` too.

```sh
houki --ihh12 genome.vcf.gz --chrom 1 --recommended --no-norm --out chr1
houki --ihh12 genome.vcf.gz --chrom 2 --recommended --no-norm --out chr2
houki norm --ihh12 --recommended --files chr1.ihh12.out chr2.ihh12.out
```

`houki norm` then uses `--density-norm` and `--win-rank mean` for iHH12,
and `--win-rank mean` for unphased iHS and nSL. An option given on the
command line overrides its entry. The outputs of unphased iHS and nSL look
like the phased ones, so `houki norm` learns which they are from the
settings records beside the inputs. Without them it applies nothing to iHS
and nSL, and says so.

In each file, a chromosome's rows must form one block sorted by position,
as houki writes them. `--no-windows` reads them in any order. A row whose
score or frequency is `inf` or `nan` is left out and counted in the
report. A file can be given only once, and a `.norm` file is not an input.

The parts must be scanned with the same settings. `houki norm` reads the
[settings record](#the-settings-record) beside each of its inputs, warns
when two of them differ, names the inputs that have none when others do,
and writes a record of its own that holds the scan's settings and the
normalisation together.

## Exit status

- **0** means the run finished. Warnings, such as a chromosome that is not
  in the VCF or no sites to score, are listed in the report's Check
  section.
- **1** means a file could not be read or written. Examples are a missing
  VCF, `--pop` or `--map` file, input that is not a VCF, a bad row under
  `--strict`, or an output directory that does not exist.
- **2** means a usage error, such as a missing or conflicting option or a
  value out of range. For a run without a statistic, houki also prints the
  help.
- **101** means houki itself failed, which is a bug. The message names the
  place in the source.

Every error message starts with `error:`. An empty VCF, or one with a
header and no rows, is not an error. The run reports that it found no
sites.

## What a run reports

Each run prints a report on stderr and writes a fuller one to
`<PREFIX>.log`. This is the report for one chicken chromosome.

```
houki 1.4.0
  statistics    iHS, nSL, iHH12, H12
  input         chr16.vcf
  output        ex.*  (log: ex.log)
  threads       4

Input
  rows read              20,056
    duplicate position    1,093  dropped
    bad genotype              0  dropped
    MAF below 0.05        1,324  dropped
  loci kept              17,639  on 1 chromosome, 98 haplotypes
  spacing                 18 bp  median between loci
    gaps over 20 kb           6  each counted as that long (--gap-scale)
    gaps over 200 kb          0  a locus whose curve crosses one is not written (--max-gap)
  nSL reach             ~1.8 kb  --max-extend-nsl 100 sites at this spacing

Results
         scored      written  not written  normalised  extreme  top 1% windows
  iHS    17,639       17,514          125      17,514      818              10
  nSL    17,639       17,439          200      17,439      700              10
  iHH12  17,639       17,572           67      17,572      908              10
  H12         -  345 windows            -           -        -               -
  ...

  most extreme window
    iHS      16:700,001-800,000, 70 of 321 loci beyond the cutoffs, peak 5.08 at 781,174
    ...

Time and memory
  ...
  total          0.16 s
  peak memory  12.2 MiB

Sign: iHS and nSL above 0 mean the derived allele (1) has the longer
  haplotypes. rehh and Voight et al. (2006) use the opposite sign
```

**Input** shows why rows were dropped and how the loci are spaced. The
spacing lines compare the data with the limits that are counted in bp or
in sites. **Results** counts the loci per statistic and shows the most
extreme window. A **Check** section appears only when there are warnings
(`!`) or hints (`·`). Each of them says what happened and then, on its own
line, what to do about it. Some hints point out defaults that
[setup.md](setup.md) advises changing, when the data show that they
matter. With `--recommended`, none of those hints appears. An unphased iHS
or nSL scan at the default `--maf` gets a warning about
[rare alleles](setup.md#rare-alleles-in-unphased-scans---maf).
[setup.md](setup.md) explains how to read the report for a new dataset.

The log adds the command line, every parameter, per-chromosome counts,
the normalisation bins and finer timings. It is written as the run goes,
so a run that stops on an error still leaves a log that says why.

A run with `--pops` prints one Input table with a row for each population
and one Results table for each statistic. The Input block of each
population, its most extreme windows and its chunks are in the log. The
populations are scanned together, so the scan has one time for all.
A warning or hint that several populations raise with the same text
appears once. It names those populations, unless all of them raised it.

### The settings record

Every run that finishes also writes `<PREFIX>.settings.json`, the run's
settings as JSON, and `houki norm` writes `<normalised file>.settings.json`.
A program that needs to know how a file was made reads this file. The log is
written to be read by people.

```json
{
  "houki": "1.4.0",
  "format": 1,
  "command": "scan",
  "input": { "vcf": "flock.vcf.gz", "pop": null, "regions": [] },
  "output": { "out": "scan/flock", "gzip": false, "layout": "detail" },
  "run": { "threads": 8, "team": null, "separate_passes": false },
  "statistics": {
    "ihs": {
      "scan": { "maf": 0.01, "cutoff": 0.1, "max_extend": 1000000 },
      "scan_args": ["--maf", "0.01", "--recommended"],
      "norm": { "bins": 100, "crit_val": 2, "norm_center": "mean" },
      "windows": { "winsize": 100000, "min_snps": 10, "qbins": 10, "win_rank": "share" },
      "norm_args": ["--bins", "100", "--crit-val", "2"],
      "files": [{ "out": "scan/flock.ihs.out", "norm": "...", "windows": "..." }]
    }
  }
}
```

The example leaves out most keys. A real record names every setting.

- **Each statistic has its own entry**, with defaults and `--recommended`
  applied, so two statistics of one run can hold different values.
- **`scan`, `norm` and `windows` decide the scores.** A setting has the name
  of its option, and a statistic lists only the settings it reads. `norm`
  and `windows` are `null` where nothing was normalised. `input`, `output`
  and `run` say where the data came from and how the run ran.
- **`scan_args`** are the scoring options the command line gave, and
  **`norm_args`** the options that make `houki norm` normalise other files
  the same way.
- **`houki norm` carries the scan's settings over** from the record beside
  each input, so a normalised file has one complete record however it was
  made. Where an input has no record, `scan` is `null`. Inputs that were
  scanned with different settings or on different samples are reported
  under Check, and so are the inputs without a record when others have one.
- **A run with `--pops` writes one record for each population**,
  `<PREFIX>.<POP>.settings.json`. Under `input` it has `pops`, the file,
  and `population`, the name, and `pop` is `null`. Its `output.out` is
  `<PREFIX>.<POP>`.
- **`files`** names the files the run wrote. A file it did not write is
  `null`, for example the output of a statistic with no sites to score.
- **`format`** is the version of this layout. It goes up only when a program
  written for the old layout would misread the new one.
