# A scan from start to finish

The order to work in, from a VCF to a list of candidates you can defend.
Each step says what to do and links the page that explains it.

## 1. Prepare the VCF

houki reads one VCF, plain or bgzip-compressed. Its genotypes must be phased
and biallelic, and each chromosome must sit in one block of rows sorted by
position. Rows it cannot read are skipped and counted, so a file that is
nearly right still runs, and the report says what was lost.

```sh
bcftools view -m2 -M2 -v snps flock.raw.vcf.gz -Oz -o flock.vcf.gz
bcftools index flock.vcf.gz
```

The index is optional. With it a run on `--chrom` or `--region` starts
reading at the region instead of at the top of the file. Step 5 also uses
it, to sample rows from along the whole chromosome instead of from its
start.
[usage.md](usage.md#input) describes what houki accepts and what it does
with a row it cannot read.

## 2. Settle the settings

Run once with the defaults and read the report. It names the panel it
built, the rows it dropped and the settings whose values your data argues
against, each with the option to change. Then apply what fits.

```sh
houki --ihs flock.vcf.gz --out first
```

The defaults are the conventional values of published scans, and they were
set on human data. [setup.md](setup.md) goes through every setting that
depends on marker density, panel size or how far linkage reaches, and
`--recommended` applies a fixed set of recommendations, evaluated on
sequence data.

## 3. Scan

Ask for every statistic you want in one run. The VCF is read once for all
of them, and some also share a scan pass (`--ihs` with `--nsl`, and
`--xpehh`, `--xpnsl` and `--rsb`). One run with several statistics is
therefore cheaper than one run each
([benchmarks.md](benchmarks.md#statistics)).

```sh
mkdir scan
houki --ihs --nsl --ihh12 --h12 flock.vcf.gz --maf 0.01 --out scan/flock
```

Here `--maf 0.01` stands for whatever step 2 settled. The run leaves
`scan/flock.settings.json` beside its output, the run's settings as JSON for
programs to read ([usage.md](usage.md#the-settings-record)). Step 5 follows
that record, since a cutoff is comparable only with scores measured the same
way. [usage.md](usage.md#statistics) lists the statistics and what each
needs.

## 4. Normalisation

A run normalises its own scores, over the whole genome it read, and writes
the normalised files beside the raw ones. There is nothing to do here
unless you split the run, in which case normalise the parts together.

```sh
houki norm --ihs --files scan/chr1.ihs.out scan/chr2.ihs.out
```

If the parts were scanned with `--recommended`, give `houki norm` the option
too.

[usage.md](usage.md#normalisation) covers the frequency bins and the window
summary, and [Splitting a run](usage.md#splitting-a-run-with-houki-norm)
the command above.

## 5. Cutoffs from a simulated null

Normalisation ranks your loci against each other, so the top 1% is always
1% of them, whatever the data holds. To see how often neutral data gives a
window as extreme as yours, simulate neutral data and scan it the way you
scanned your own. The simulation needs a demography, a mutation rate and a
recombination rate or map.

```sh
scripts/simnull.py --vcf flock.vcf.gz --demes flock.yaml --mu 1.91e-9 \
    --rec 2.1e-8 --scan-output scan/ --out null/
```

The script takes the statistics and their options from the record in
`scan/`. [null.md](null.md) is the walkthrough. It also covers the built-in
profiles for chicken and human, which need neither the file nor the mutation
rate.

## 6. Read the results

Start with the report the run printed, then the files.

- The **report's Check section** lists every warning and what to do about
  it. A warning is tied to something the run counted, so it is worth
  reading before the scores.
- The **`.out` files** hold one row per locus, raw and normalised, and the
  **window files** summarise them.
  [usage.md](usage.md#outputs) has every column.
- The **window summary** ranks windows by the share of extreme loci they
  hold, which is what most published scans report, or with `--win-rank` by
  the mean or the largest of their scores ([usage.md](usage.md#windows)).
- The **null's cutoffs** from step 5 say which of those windows stand out
  against the simulated neutral data and not only against their neighbours.
  Its `windows.tsv` gives each window a `p`. Read the rows whose `ranked` is
  `yes`, which hold the measure your windows were ranked by
  ([null.md](null.md#step-4-the-output)).

A candidate that stays at the top across reasonable settings deserves more
trust than one that appears under a single setting, and houki is fast
enough that trying several costs little.

## Going further

- [compatibility.md](compatibility.md) gives the command that reproduces an
  earlier selscan run, for comparing with published results.
- [research.md](research.md) holds the evidence behind the
  recommendations, the power measurements and the limits of each statistic.
- [benchmarks.md](benchmarks.md) has the timings and the memory each run
  needs.
