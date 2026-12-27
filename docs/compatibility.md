# selscan compatibility

houki follows selscan v3.2.0 for iHS (`--ihs`, `--ihs-detail`, `--pmap`),
nSL, XP-EHH, XP-nSL, iHH12, unphased iHS and nSL, and their normalisation
(`selscan norm`). This page shows how to get selscan's files from houki,
lists every place where the two tools differ, and describes what houki
adds, including Rsb, which follows rehh.

For every statistic and its normalisation, houki and selscan 3.2.0 write
the same loci, with the same values to the precision both tools print.
selscan has two engines, `--algorithm pbwt` (its default) and `--algorithm
classic`, and houki agrees with both.
<!-- gen:compat-run -->
The real-data comparisons below were run with houki 1.3.0 and selscan v3.2.0
(`bench/compat.py run`, then `report`).
<!-- /gen:compat-run -->

## Reproducing a selscan run

Options with the same name mean the same thing in both tools. These are
`--maf`, `--cutoff`, `--max-extend`, `--gap-scale`, `--threads`, `--bins`,
`--crit-val` and `--crit-percent`. Each example below gives the selscan
command first and the houki command that writes the same file second.

For the XP statistics, houki reads both populations from one file,
`x.vcf`, and `A.txt` and `B.txt` list their samples. To make that file
from two, join them with `bcftools merge`. To go the other way, cut one
population out with `bcftools view -S`.

**iHS**

```sh
selscan --ihs --pmap --vcf x.vcf --out p

houki --ihs x.vcf --out p --layout plain --no-norm
```

**iHS with left and right iHH**

```sh
selscan --ihs --ihs-detail --pmap --vcf x.vcf --out p

houki --ihs x.vcf --out p --no-norm
```

**iHS, normalised, with windows**

```sh
selscan --ihs --pmap --vcf x.vcf --out p
selscan norm --ihs --bp-win --files p.ihs.out

houki --ihs x.vcf --out p --layout plain
```

**iHS with a genetic map**

```sh
selscan --ihs --map m.map --vcf x.vcf --out p

houki --ihs x.vcf --map m.map --out p --layout plain --no-norm
```

**iHS over several chromosomes, normalised together**

```sh
selscan --ihs --pmap --vcf c1.vcf --out c1
selscan --ihs --pmap --vcf c2.vcf --out c2
selscan norm --ihs --bp-win --files c1.ihs.out c2.ihs.out

houki --ihs c1.vcf --out c1 --layout plain --no-norm
houki --ihs c2.vcf --out c2 --layout plain --no-norm
houki norm --ihs --layout plain --files c1.ihs.out c2.ihs.out
```

**nSL, normalised, with windows**

```sh
selscan --nsl --vcf x.vcf --out p
selscan norm --nsl --bp-win --files p.nsl.out

houki --nsl x.vcf --out p --layout plain
```

**iHH12, normalised, with windows**

```sh
selscan --ihh12 --pmap --vcf x.vcf --out p
selscan norm --ihh12 --bp-win --files p.ihh12.out

houki --ihh12 x.vcf --out p --layout plain
```

**XP-EHH, normalised, with windows**

```sh
selscan --xpehh --pmap --vcf A.vcf --vcf-ref B.vcf --out p
selscan norm --xpehh --bp-win --files p.xpehh.out

houki --xpehh x.vcf --pop A.txt --ref-pop B.txt --out p --layout plain
```

**XP-nSL, normalised, with windows**

```sh
selscan --xpnsl --vcf A.vcf --vcf-ref B.vcf --out p
selscan norm --xpnsl --bp-win --files p.xpnsl.out

houki --xpnsl x.vcf --pop A.txt --ref-pop B.txt --out p --layout plain
```

**Unphased iHS**

```sh
selscan --ihs --unphased --pmap --vcf x.vcf --out p

houki --ihs --unphased x.vcf --out p --layout plain --no-norm
```

**Unphased nSL**

```sh
selscan --nsl --unphased --vcf x.vcf --out p

houki --nsl --unphased x.vcf --out p --layout plain --no-norm
```

**Unphased XP-EHH**

```sh
selscan --xpehh --unphased --pmap --vcf A.vcf --vcf-ref B.vcf --out p

houki --xpehh --unphased x.vcf --pop A.txt --ref-pop B.txt --out p --layout plain --no-norm
```

**Unphased XP-nSL**

```sh
selscan --xpnsl --unphased --vcf A.vcf --vcf-ref B.vcf --out p

houki --xpnsl --unphased x.vcf --pop A.txt --ref-pop B.txt --out p --layout plain --no-norm
```

**Curves that reach a chromosome's end**

```sh
selscan --ihs --trunc-ok --pmap --vcf x.vcf --out p

houki --ihs --trunc-ok x.vcf --out p --layout plain --no-norm
```

**Homozygosity from squared frequencies (selscan writes `p.ihs.alt.out`, houki `p.ihs.out`)**

```sh
selscan --ihs --alt --pmap --vcf x.vcf --out p

houki --ihs --alt x.vcf --out p --layout plain --no-norm
```

**Sites below the MAF kept for the curves**

```sh
selscan --ihs --keep-low-freq --pmap --vcf x.vcf --out p

houki --ihs --keep-low-freq x.vcf --out p --layout plain --no-norm
```

**XP-EHH with EHH over the pairs within the core's alleles**

```sh
selscan --xpehh --wagh --pmap --vcf A.vcf --vcf-ref B.vcf --out p

houki --xpehh --wagh x.vcf --pop A.txt --ref-pop B.txt --out p --layout plain --no-norm
```

## Rules

houki follows selscan's code for every statistic. Distances are in Mb, as
with `--pmap`, and scores are `log10(ihh1/ihh0)`. Sites below the MAF are
removed from the panel, and every row at a repeated position is removed
before the MAF filter. The rules come from these files of selscan 3.2.0.
The lines are those of its classic engine, which states each rule in one
loop.

| Statistic | selscan source |
|---|---|
| iHS, nSL | `src/stats/ihs.cpp:470-768` (phased), `73-428` (unphased) |
| iHH12 | `src/stats/ihh12.cpp:150-271` |
| XP-EHH, XP-nSL | `src/stats/xpihh.cpp:354-590` (phased), `74-349` (unphased) |
| Normalisation and windows | `src/norm.cpp` |
| Reading the VCF | `src/selscan-data.cpp` |

## What differs

- **Command line.** The VCF is a positional argument (`houki --ihs
  x.vcf`) instead of `--vcf x.vcf`, and `--pmap` is implied. When one
  statistic runs, a `--out` that ends in `.out` names the output file
  itself.
- **Decimals.** houki writes six decimals and selscan six significant
  digits, so the files are not byte-identical. Compare the values instead,
  for example with `prototype/compare.py`.
- **File names with `--alt`.** selscan adds `.alt` to the name
  (`p.ihs.alt.out`) and houki does not (`p.ihs.out`). The log records
  `--alt`.
- **`--wagh` where it has no effect.** With `--alt`, selscan uses `--alt`
  and ignores `--wagh`. Without XP-EHH or XP-nSL, it warns and ignores
  `--wagh`. houki refuses both commands.
- **Log.** houki writes one `<PREFIX>.log` per run, where selscan writes
  `<PREFIX>.ihs.log`, or `<PREFIX>.multi.log` for several statistics.
  `houki norm` logs to `<first normalised file>.log`, and `selscan norm`
  to `norm.log`.
- **Settings record.** houki also writes `<PREFIX>.settings.json`, every
  setting of the run as JSON, and `houki norm` writes one beside its
  normalised file ([usage.md](usage.md#the-settings-record)). selscan
  writes its parameters into the log only.
- **Bad genotypes.** selscan stops at the first genotype that is not
  phased and biallelic. With `--filter-vcf` it skips that site instead,
  and also any site whose REF or ALT is not a single base. houki skips the
  row and counts it, or stops with `--strict`. selscan ignores genotype
  fields beyond the header's samples, while houki skips such a row.
- **Negative limits.** selscan treats a negative `--max-extend` or
  `--max-extend-nsl` as unlimited, and houki refuses it. In both tools,
  `0` means unlimited.
- **XP input.** houki reads one VCF and two sample lists (`--pop` and
  `--ref-pop`) instead of two VCFs.
- **Genetic map.** selscan needs one map line per VCF row, in the same
  order. houki matches map lines to sites by chromosome and position, so a
  selscan map gives the same positions and a sparse map works too. A site
  that the map lacks is placed linearly between its neighbours, or beyond
  the ends at the rate of the nearest interval.
- **The last digit of an integral.** houki sums the integrals of iHS, nSL,
  XP-EHH, XP-nSL and Rsb in whole numbers and rounds once, where selscan
  adds one term per step in floating point. The values agree to the
  precision both print. An integral is a simple fraction of whole base
  pairs, though, and about one in a thousand lies exactly halfway between
  two six-decimal values. There each tool prints one of the two
  neighbours, and they need not print the same one. A score moves with
  that only where it lies halfway itself, which is by chance. Outputs of
  houki up to 1.3.0, which also added step by step, differ from later ones
  in the same way: about 8 printed integrals in 10,000 by one unit of the
  sixth decimal, and 2 scores among 18 million loci on the test panels.
  Along a genetic map (`--map`) and for iHH12, houki adds step by step as
  before.
- **Normalisation precision.** A houki run normalises the scores at full
  precision. selscan, and also `houki norm`, normalise the six decimals in
  the file. A locus exactly at a cutoff, or a window peak tied at six
  decimals (`peak_pos`), can therefore differ.
- **Windows over several chromosomes.** houki makes windows on each
  chromosome, while selscan stops with an error.

## Additional features

None of these changes the output of a run that does not use them.

- **Several chromosomes in one VCF.** Each is scanned on its own, and
  all are normalised together. With selscan, this takes one file and one
  run per chromosome, then `selscan norm --files`.
- **Samples (`--pop`).** Only the listed samples are used. With selscan,
  cut the VCF with `bcftools view -S`, which gives byte-identical output.
- **Several populations (`--pops`).** Every population of a file is
  scanned in one run, each as with `--pop`. With selscan, this takes one
  cut VCF and one run per population.
- **Regions (`--region`).** A region is scored exactly as in a
  whole-chromosome run. With selscan, you would cut the VCF with
  `bcftools view -r`, which changes the loci near the cut. With an index,
  reading starts at the region, and `id` counts from the first site read
  ([usage.md](usage.md#index)).
- **Polarisation (`--ancestral`)** from `INFO/AA`. selscan always treats
  ALT as derived, as houki does without the option.
- **H12 (`--h12`).** selscan does not have it. houki's H12 matches
  scikit-allel's `moving_garud_h`.
- **Density normalisation for iHH12 (`--density-norm`).** It is written
  to a separate `.density.norm` file.
- **A preset (`--recommended`)** applies the settings that
  [setup.md](setup.md) recommends for each statistic, so that iHS and
  iHH12 can use different cutoffs in the same run. With selscan, this
  takes one run per statistic with its own options.
- **Detail columns.** The left and right integrals are available for
  every statistic, not only iHS. There are also extra window columns,
  `--win-step` for overlapping windows, `--win-crit` for a window
  threshold of its own and `--win-rank` for ranking windows by the mean or
  the largest of their scores. The default, `--win-rank share`, ranks
  windows by their share of extreme loci as selscan does.
- **Rsb (`--rsb`).** selscan does not have it. houki follows rehh
  3.2.3; see [Rsb and rehh](#rsb-and-rehh) below.
- **Centre, scale and p-values of the normalisation.** `--norm-center
  median`, `--norm-scale mad`, `--p-value` and `--p-adjust` apply to
  every statistic, in a run and in `houki norm`. The p-value columns come
  after `crit`, so the columns selscan writes keep their places.
- **Grouping and equal-count bins.** `--norm-by chrom` and
  `--norm-groups` normalise chromosomes or groups of them on their own.
  `--bin-mode count` makes frequency bins that hold about as many loci
  each. selscan always uses one set of equal-width bins for the whole
  input, as houki does by default.
- **Compressed output (`--gzip`).** `houki norm` reads it too.
- **A run report** on stderr and a fuller log. They give the version, the
  command line, every parameter, the filter counts, the loci not written
  per chromosome, timings, peak memory, and warnings and hints where a
  default acts on the data. The settings are also written as JSON, for
  programs to read.

## Rsb and rehh

Rsb has no selscan reference. houki follows rehh 3.2.3 (`scan_hh` with
its defaults, then `ines2rsb`), with the rules cited by file and line in
`src/integrate/rsb.rs`. It differs where houki's shared options or
conventions apply.

| Rule | rehh | houki | rehh's rule in houki |
|---|---|---|---|
| Step length | bp | Mb, or map units | Rsb is unchanged |
| Reach | none | 1 Mb | `--max-extend 0` |
| Long gaps | not capped | 20 kb cap | `--gap-scale 0` |
| Gap limit | none | 200 kb | `--max-gap 0` |
| Monomorphic sites | kept | dropped | none |
| Missing data | per marker | row skipped | none |
| Centre | median | mean | `--norm-center median` |
| p-values | always | optional | `--p-value two-sided` |

With rehh's rules set on both sides, the two tools write the same loci,
and every INES and Rsb agrees to the six decimals houki prints. This holds
on the test panel, on 1000 Genomes chr22 (YRI against CEU) and on two
chicken chromosomes, with the gap rules on and off (`bench/rsb_rehh.py`).
On those three real panels, the 1 Mb reach changed no locus, because each
population's curve falls to the cutoff well within it.

INES in houki is rehh's INES divided by 10⁶ without a map, so Rsb is the
same. A site monomorphic in both populations is not a locus in either
tool, but rehh keeps it as a marker that a curve can cross or end at. It
changes the INES of the loci whose curves reach it. Remove such sites
from rehh's input to get houki's values. Rows with missing genotypes,
which houki skips, need the same treatment.

**Rsb as rehh computes it.** Give rehh the sites houki keeps, and turn
off houki's reach and gap rules:

```r
scan_hh(pop1, polarized = FALSE)   # and the same for pop2
ines2rsb(scan1, scan2)
```

```sh
houki --rsb x.vcf --pop A.txt --ref-pop B.txt --out p \
    --max-extend 0 --gap-scale 0 --max-gap 0 \
    --norm-center median --p-value two-sided
```

`ines1` × 10⁶ is rehh's INES of the first population. In `p.rsb.out.norm`,
`norm_rsb` is rehh's RSB and `logp` its LOGPVALUE.
Beyond |z| ≈ 38, rehh's p-value underflows to 0 and rehh writes the
largest finite −log10 p plus 1, while houki computes −log10 p directly.

**Unphased Rsb** (`--rsb --unphased`) has no reference. It uses the
genotype groups of unphased XP-EHH: in each population, nEHHS at a site is
the share of the pairs of individuals within the core's genotypes whose
genotypes agree from the core to that site. The integration and every
other rule are those of phased Rsb. A site where every individual of both
populations has one genotype is not a locus, as for unphased XP-EHH.

rehh's unphased rule (`scan_hh(phased = FALSE)`) is a different statistic.
It counts only the individuals homozygous at the core, and an individual
leaves its group once it becomes heterozygous, so EHHS is the share of them
still homozygous over the whole stretch. On simulated neutral panels of 100
haplotypes per population, the two unphased rules correlate at r
0.55–0.60, and houki's follows phased Rsb more closely than rehh's does
(r 0.85–0.86 against 0.67–0.70). See
[research.md](research.md#331-unphased-rsb), Section 3.31.

## Not implemented

houki does not read hap, thap or tped input. It also lacks the
single-locus curves `--ehh` and `--ehh12`, `--pi` and `--multi-param`.
From `selscan norm`, it lacks `--first`, `--log-input`,
`--fine-percentile` and the gene annotation (`--gene-bed` and the
permutation test).

<details>
<summary>Implementation conventions shared with selscan</summary>

The papers leave some choices open. selscan 3.2.0 settles them, and houki
follows selscan. These choices explain most differences from rehh,
scikit-allel and other implementations.

- **iHS.** Each allele's iHH grows only while its own EHH at the previous
  site is above `--cutoff`. After that it stays frozen, and the curve ends
  when both alleles are frozen (`stats/ihs.cpp:470-768`).
- **Sequence ends.** The cutoff is tested before the end of the
  chromosome. A locus whose EHH decays at the last site is therefore
  written, and one that reaches the end first is not.
- **Reach and gaps.** A curve stops at the first site at least
  `--max-extend` bp from its core (compared in whole bp), and the locus is
  still written. A locus whose curve crosses a gap over `--max-gap` before
  it ends is not written. A step of *g* bp counts as `min(1, gap_scale /
  g)` of its length, or of one site for nSL.
- **nSL.** There is no EHH cutoff and no freezing. A curve ends once every
  haplotype is distinct, or `--max-extend-nsl` sites out.
- **iHH12.** There is one curve over all haplotypes, which ends once EHH12
  is at or below the cutoff (`stats/ihh12.cpp:150-271`). Loci with the
  value 0 are written.
- **XP-EHH and XP-nSL.** Each population's EHH is not split by the core
  allele and is never frozen, but it stops being integrated once all its
  samples are distinct. A curve stops once the pooled EHH of the two
  populations reaches the cutoff. Sites that are monomorphic in both
  populations together are dropped, and there is no MAF filter
  (`stats/xpihh.cpp`).
- **Unphased iHS and nSL.** Each homozygous class is compared with the EHH
  of everyone else (cEHH), which starts at 1 and is never frozen. A class
  of fewer than two individuals adds half of its first step and nothing
  more (`stats/ihs.cpp:73-428`). Unphased XP-EHH and XP-nSL group each
  population's individuals the same way (`stats/xpihh.cpp:74-349`). gensel
  does not score a core with a class of fewer than two members, so on
  unphased data it writes fewer loci than selscan and houki.
- **Normalisation.** Frequency bins are left-closed with a tolerance of
  10⁻⁶ × bins, and bins of fewer than 20 loci are left out. The XP
  statistics and iHH12 use a single bin. `--crit-percent` takes linear
  quantiles (`norm.cpp`).

</details>

## Verification

houki is compared with selscan 3.2.0 on real data (`bench/compat.py`) and
on the committed fixtures (`tests/concordance.rs`), at default settings.
In every comparison both tools write the same loci with identical
frequencies, and the values agree to the precision both print.

| Statistic | Data | Loci |
|---|---|---:|
| iHS | chicken genome | 11,268,552 |
| iHS with a genetic map | chicken chr16 | 17,514 |
| iHS with a genetic map | chicken chr10 | 240,065 |
| nSL | chicken chr16 | 17,439 |
| nSL | chicken chr22 | 32,945 |
| nSL | chicken chr10 | 239,960 |
| nSL | YRI chr22 | 125,102 |
| nSL, normalised | chicken genome | 11,271,247 |
| nSL, normalised, windows | chicken chr10 | 239,960 |
| nSL, normalised, windows | YRI chr22 | 125,102 |
| XP-EHH, normalised, windows | YRI against CEU, chr22 | 405,304 |
| XP-nSL, normalised, windows | YRI against CEU, chr22 | 405,364 |
| iHH12, normalised, windows | chicken chr10 | 240,087 |
| iHH12, normalised, windows | YRI chr22 | 125,411 |
| H12 (against scikit-allel) | chicken genome | 225,349 windows |
| H12 (against scikit-allel) | YRI chr22 | 2,503 windows |

For iHH12 and unphased iHS and nSL, every locus was compared. iHH12 was
also compared with the gap scale turned off in both tools, which is
`--gap-scale 0` in houki and `--gap-scale 1000000000` in selscan. YRI
chr22 is from the 1000 Genomes panel.

<!-- gen:compat-checks -->
| Statistic | Data | selscan loci | houki loci | Agreeing |
|---|---|---:|---:|---:|
| iHH12 | chicken chr16 | 17,572 | 17,572 | 100% |
| iHH12 | chicken chr10 | 240,087 | 240,087 | 100% |
| iHH12 | YRI chr22 | 125,411 | 125,411 | 100% |
| iHH12, gap scale off | chicken chr16 | 17,572 | 17,572 | 100% |
| iHH12, gap scale off | chicken chr10 | 240,087 | 240,087 | 100% |
| iHH12, gap scale off | YRI chr22 | 125,411 | 125,411 | 100% |
| unphased iHS | chicken chr10 | 239,688 | 239,688 | 100% |
| unphased iHS | YRI chr22 | 125,445 | 125,445 | 100% |
| unphased nSL | chicken chr16 | 17,232 | 17,232 | 100% |
| unphased nSL | chicken chr10 | 239,604 | 239,604 | 100% |
| unphased nSL | YRI chr22 | 125,295 | 125,295 | 100% |
<!-- /gen:compat-checks -->
