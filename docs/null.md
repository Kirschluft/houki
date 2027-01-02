# Cutoffs from a simulated null

houki normalises a genome's scores against the genome itself, and its window
summary marks the most extreme windows among those with a similar number of
loci, about 1% of them on a whole genome. That ranking is enough to pick
candidates. But it is relative to the genome, so it marks windows even where
there is no selection, and it cannot say how often a window that extreme
turns up without it.

`scripts/simnull.py` gives a reference for that. It simulates neutral regions
with msprime under a demography you give it, scans and normalises them with
houki exactly as you scanned your own data, and reports the score a neutral
locus or window reaches with probability 1% or 0.1%. With your own scan's
output it also places each of your windows against the null's.

Read the result for what it is. Both sides are normalised on themselves, so
what is compared are normalised scores. A difference in the mean or the
spread of the raw scores between your data and the model is removed before
anything is compared, and a cutoff does not measure a score in absolute
terms.

- **For single loci the null adds little.** The cutoffs of iHS and nSL come
  out close to those of a normal distribution, 2.58 at 1%.
- **The gain is in the windows,** where the null says how often neutral data
  gathers extreme loci in one window.
- **A window's `p` is its rank against the model you gave,** not a calibrated
  probability. It moves with the demography and the recombination rates, and
  an excess of extreme windows mixes selection with whatever the model lacks.

[research.md](research.md#340-a-script-for-tail-cutoffs-from-a-simulated-null)
has the measurements.

This page is step 5 of [workflow.md](workflow.md), which puts it in the
order of a whole scan.

The script needs msprime, demes and numpy, and stdpopsim for `--stdpopsim`.
`nix develop` provides all four. `simnull.py -h` lists the options and
`simnull.py --help` explains each of them.

## Step 1: scan your own data

Run houki as you normally would, into a directory of its own.

```sh
mkdir scan
houki --ihs --nsl --ihh12 flock.vcf.gz --maf 0.01 --out scan/flock
```

Beside its output the run leaves `scan/flock.settings.json`, the
[settings record](usage.md#the-settings-record): every setting the run used,
listed per statistic. The simulated data has to be scanned with the same
settings, and that record is what the next step follows.
[usage.md](usage.md) describes every option and output, and
[setup.md](setup.md) the settings that depend on the data.

## Step 2: run the script on the same VCF

Give the script the VCF, the directory of your scan (`--scan-output`), and
what the simulation itself needs: a demography (`--demes`), a mutation rate
(`--mu`) and a recombination rate (`--rec`) or map (`--map`). The script
runs houki itself, so houki has to be on your `PATH` or be given with
`--houki PATH`.

```sh
simnull.py --vcf flock.vcf.gz --demes flock.yaml --mu 1.91e-9 --rec 2.1e-8 \
    --scan-output scan/ --out null/
```

`flock.yaml` is the demography, written as a
[demes](https://popsim-consortium.github.io/demes-spec) model. Here it is
one population of 100,000 that fell to 5,000 two hundred generations ago.

```yaml
time_units: generations
demes:
  - name: flock
    epochs:
      - {start_size: 100000, end_time: 200}
      - {start_size: 5000, end_time: 0}
```

The statistics and every scoring, filter and normalisation option come from
the record, so nothing of your houki command is typed twice. What the record
cannot give stays with you.

| your houki run | the script |
|---|---|
| the VCF | `--vcf` |
| `--pop`, `--ref-pop` | `--pop`, `--ref-pop` |
| `--map` | `--map`. The simulated regions are then scanned on that map too |
| the statistics, the options, the normalisation | from `--scan-output` |

`--population NAME` picks one population where the `--scan-output` directory
holds the scans of several, as a `--pops` run writes them. The population's
samples are then read from the `--pops` file, so no `--pop` is needed.

`--stats` picks among the statistics of your scan, and `--houki-args "..."`
adds options to the record's or replaces them. Without `--scan-output`, or
for output of a houki that wrote no record, name both yourself:
`--stats ihs,nsl,ihh12 --houki-args "--maf 0.01"`.

**The demography** comes from exactly one of three options. `--demes FILE`
takes any demes YAML model, `--stdpopsim SPECIES/MODEL` any published model
(`--stdpopsim list` prints them), and `--profile NAME` one of the two
[built-in profiles](#the-built-in-profiles). The script infers no demography.
SMC++, MSMC2 and Relate estimate one from your own data and write demes YAML.
A model with several demes needs `--deme` to name the one your panel comes
from, and for the XP statistics the reference population after a comma.

**The mutation rate,** `--mu`, per site per generation. A demes file holds
none, so `--demes` always needs it. A stdpopsim model and a profile bring
their own, which `--mu` replaces.

**The recombination rate,** either `--rec` for a uniform rate or `--map` for
a genetic map in houki's format. A rate that varies along the genome shapes
the haplotype lengths of the neutral regions, so a map makes them more like
real ones.

Scoring is a separate choice. A scan measures distance in base pairs or on
the map, and a cutoff is comparable only with scores measured the same way.
So the script follows your own scan: if its record says it had `--map`, the
simulated regions are scanned on the map too. Without a record,
`--scans-use-map` does the same. [setup.md](setup.md#a-genetic-map---map)
suggests base pairs for iHS, unphased iHS and XP-EHH, because a fine map
costs loci and makes iHS extreme in stretches of almost no recombination.

**The model of the coalescent,** `--model fast` or `exact`. `fast`
approximates the coalescent with recombination and is far quicker, and
`exact` is the full coalescent. In msprime's terms they are `SMCK(1)` (the
SMC′ of the literature) and `hudson`.

### The built-in profiles

A profile is a demography and its mutation rate written into the script, so
that you need neither a file nor `--mu`. It is only a convenience for the
two species it covers: any species works through `--demes` or `--stdpopsim`.

| profile | model | demes | sampled | mutation rate |
|---|---|---|---|---|
| `chicken` | Wang et al. 2021 | GGS, DOM | DOM | 1.91 × 10⁻⁹ |
| `human` | Gutenkunst et al. 2009 | YRI, CEU, CHB | give `--deme` | 2.35 × 10⁻⁸ |

The chicken profile is the red junglefowl (GGS) and the domestic chicken
(DOM) with the gene flow between them, fitted to village and indigenous
chickens, so the stronger bottleneck of a commercial line is not in it. The
human profile is the out-of-Africa model that stdpopsim holds as
`HomSap/OutOfAfrica_3G09`.

Neither profile sets a recombination rate, so `--rec` or `--map` stays with
you. For the chicken, Elferink et al. (2010) give 2.1 × 10⁻⁸ for chromosomes
1 to 5, 3.4 × 10⁻⁸ for 6 to 20 and 9.9 × 10⁻⁸ for 21 to 33. For the human,
1.0 × 10⁻⁸ or a map such as deCODE's.

With the chicken profile the command of this step is shorter:

```sh
simnull.py --vcf flock.vcf.gz --profile chicken --rec 2.1e-8 \
    --scan-output scan/ --out null-chicken/
```

It writes to a directory of its own because a directory holds one null: a
run with another demography into `null/` stops and says so.

## Step 3: what the script reads from the VCF

The panel's size, its marker density, the rows it loses to missing calls and
its genotype error rate all come from the VCF, so that the simulated regions
look like the data. It reads the genotypes of at most 200,000 rows of the
chromosome. When the VCF has a `.tbi` or `.csi` index beside it and the
chromosome has more rows than that, they are taken from twenty stretches
spread along it, with an equal number of rows each, and the script also
reads the position of every row, which is fast because it needs no
genotypes. Without an index, they are the chromosome's first rows. The run
prints what it found and how much the rates vary between the stretches.

- **The error rate** is the mean 10^(−GQ/10) over the genotypes it reads.
  Each simulated genotype is then called as another genotype with that
  probability.
- **The missing calls** become lost rows, since houki skips a row that holds
  one and nothing here imputes. The default is the share of rows that hold a
  missing genotype, counted among the rows that pass your scan's `--maf`.
- **The density** is the loci per 10 kb. When the statistics include iHH12
  the simulation is thinned to it, because that statistic's window tails
  depend on the density.

The script phases nothing: phase and impute your own data beforehand, as you
did before you scanned it. A VCF that is already phased and imputed holds no
missing call and usually no GQ. Compute the error rate from the calls before
phasing, as the mean 10^(−GQ/10), and pass it as `--error-rate`.

## Step 4: the output

`cutoffs.tsv` holds one row per statistic, level and measure.

| column | meaning |
|---|---|
| `statistic`, `level`, `measure` | what the cutoff is for: a locus score or a window measure |
| `rate` | the probability, 0.01 or 0.001 |
| `cutoff` | the score a neutral locus or window reaches with that probability |
| `se` | the jackknife error of the cutoff over the regions |
| `n` | the number of values behind it |

A locus of your own scan counts as extreme when its |z| reaches the locus
cutoff, and a window when its measure reaches the window cutoff. A window has
three measures, one for each way houki can rank windows, and for a statistic
of two populations it has them in each of its two tails.

| `measure` | what it is | `--win-rank` |
|---|---|---|
| `extreme_share` | the share of its loci beyond `--crit-val` | `share` |
| `mean_score` | the mean of its scores | `mean` |
| `max_score` | its largest score | `top` |

For iHS and nSL the mean and the largest score are taken of the sizes of the
scores, for iHH12 of the scores with their sign. XP-EHH, XP-nSL and Rsb rank
a window in each of its two tails, so the three measures above describe the
top tail and three more the bottom one: `extreme_share_bottom`, the share of
the window's loci below the lower cutoff, `max_score_bottom`, its smallest
score, and `mean_score_bottom`, the mean. The two scores are read with their
sign turned, so that a larger value is the more extreme one in every measure,
as houki's own ranking has it. H12 has one measure, `h12`. A share's cutoff
can be 1, and more neutral windows may then reach it than the rate says. A
window's `p` counts all of them.

`windows.tsv`, written with `--scan-output`, places every ranked window of
your own scan against the null, in one row per measure. `p` is the share of
neutral windows that reach its value, and `ranked` is `yes` in the rows of
the measure your scan ranked its windows by, for a statistic of two
populations in those of both its tails. Those are the rows to read.
After `--recommended` they are the `mean_score` rows for iHH12 and for
unphased iHS and nSL, and the `extreme_share` rows for the other statistics.
Windows overlap and are correlated, so `p` is not corrected for multiple
testing.

houki's own rank of a window, `perc`, and this `p` answer different
questions. `perc` ranks a window among the windows of your genome with a
similar number of loci, so some windows are always ranked 1. `p` places it
among all neutral windows, whatever their number of loci. A window ranked 1
therefore need not have a small `p`.

The mean needs the default `--layout detail` in your own scan. Where the mean
ranks your windows and their file does not hold it, the run prints the
`houki norm` command that writes the file again.

A scan that was split into parts, by chromosome or by region, is read
whole. Every part in the directory that was scanned and normalised with the
same settings counts, whether one `houki norm` normalised the parts together
or each run normalised its own. The run's first lines say how many parts it
found. The same data scanned twice under two names counts once, by its
newer scan. A part with other settings is left out, and the run names it
before it simulates anything.

With `--scan-output` the run also compares the settings records of both
sides when it is done, statistic by statistic: the scan, the normalisation
and the windows. They agree unless `--houki-args` changed something or a
setting cannot be repeated on simulated regions, such as a groups file, and
each difference is named with its two values and what to give. A file that
was normalised by a separate `houki norm` is compared the same way, since
its record carries the scan's settings. The parts of a split scan count as
a difference when each run normalised its own, because the simulated
regions are normalised together. The run then prints the `houki norm`
command that normalises the parts together.

It also compares the scale of both sides. For every statistic the run prints
the median of the raw measure, the quantity the score is built from, on your
panel and on the null, and their ratio. A ratio above three means the null's
haplotypes are far shorter than your panel's, so the demography does not
fit. The run says so, and what that costs each statistic.

`params.json` holds every setting, so `--params` repeats the run. Under
`beyond_cutoff` it counts the neutral windows beyond each 1% window cutoff
and how many of those are among the tenth with the fewest loci.
`simnull.log` holds what the run printed.

A later call into the same output directory costs no simulation as long as
the scoring options are the same. It reuses the regions already there,
normalises them as your scan is normalised now and writes the comparison
again, so you can change the bins or the windows of your own scan and
repeat only this step. The call stops instead when the demography file, the
map or a sample list has changed since the regions were simulated, or when
houki is another version, because the regions would no longer be the ones
the settings describe.

```sh
simnull.py --params null/params.json --out null/ --scan-output scan/
```

## What it costs

The default run is ten regions of 10 Mb. Under the chicken profile that
takes minutes, and a chicken genome's worth of neutral sequence about an hour
on one core or a few minutes on forty.
[research.md](research.md#340-a-script-for-tail-cutoffs-from-a-simulated-null)
has the measurements and the machine. `--threads` sets how many regions run
at once, and the run prints an estimate before it starts. A region costs more
at a high recombination rate, and `--model exact` costs far more than the
default.

## Limits

These come from the evaluation in
[research.md](research.md#340-a-script-for-tail-cutoffs-from-a-simulated-null),
which compared the script's cutoffs with two real panels.

- **A locus cutoff needs little sequence, a window cutoff much more.** Five
  regions of 10 Mb already give a stable 1% locus cutoff. A window cutoff is
  still moving at ten. The run says when too few values sit beyond a
  cutoff.
- **A window cutoff is one number for every locus count.** Among neutral
  windows the ones with the fewest loci pass it more often than the nominal
  rate and the ones with the most almost never, for the mean as for the
  share. The run warns when nearly every neutral window beyond a cutoff is
  one of the sparsest, as thinning to a panel with long gaps between markers
  can make them. The `p` of a window with many loci then says little
  ([Section 3.50](research.md#350-a-cutoff-for-a-windows-mean-score)).
- **iHH12 and H12 need a demography whose haplotype lengths fit the panel.**
  They are absolute measures, so a null whose haplotypes are far shorter than
  the panel's carries that difference straight into the cutoff. iHS, nSL,
  XP-EHH and Rsb divide two integrals of the same kind, so a common factor
  cancels and their cutoffs survive. With `--scan-output` the run compares
  the raw measures of both sides and warns where the null's is far below the
  panel's.
- **Thinning reproduces the panel's spacing, gaps without markers
  included.** Where the null's haplotypes are much shorter than the panel's,
  the few loci next to such a gap then set iHH12's cutoff. `--no-thin` turns
  it off. The other statistics of the run are thinned with iHH12, and a run
  of their own without it (`--stats`, another `--out`) gives them an
  unthinned null.
- **A genetic map with stretches of almost no recombination raises the window
  measures.** The simulated haplotypes always carry this, and the scores
  carry it only when the scan is on the map. `--map-floor` limits what such a
  stretch does to the scores. It is an option of your own houki scan, valid
  only with `--map`, and the script takes it over from the record.

## References

- msprime: Baumdicker et al. 2022, *Genetics* 220:iyab229.
- demes: Gower et al. 2022, *Genetics* 222:iyac131, and the
  [format](https://popsim-consortium.github.io/demes-spec).
- stdpopsim: Adrion et al. 2020, *eLife* 9:e54967; Lauterbur et al. 2023,
  *eLife* 12:RP84874.
- The chicken profile: Wang et al. 2021, *BMC Biology* 19:118, with the
  recombination classes of Elferink et al. 2010, *BMC Genetics* 11:11.
- The human profile: Gutenkunst et al. 2009, *PLoS Genetics* 5:e1000695.
- The deCODE map: Kong et al. 2010, *Nature* 467:1099.
