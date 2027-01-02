# Changelog

All notable changes to houki are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions
follow [Semantic Versioning](https://semver.org/).

## [1.4.1] - 2027-01-02

### Changed

- The report no longer has a hint on nSL's site limit.
- Where 20 times the mean spacing between loci, rounded to two figures, is
  more than `--max-gap`, the hint on loci lost next to long gaps suggests
  that length as `--max-gap`, and not `0`. For nSL and unphased nSL with a
  limit above 100 sites, it also says that the default of 100 keeps more
  loci.
- iHS, alone or with nSL, scans an input of 400,000 haplotypes and more on
  teams of threads where a scan by groups of haplotypes would have at most
  half as many tasks as threads and leave at least 11 threads without one.
  That is mostly a short input, such as 1 Mb at 22 threads or 2 Mb at 44,
  and with a small cache also a longer one. A team takes 11 threads, or more
  where there are too few tasks for a team each: two tasks on 44 threads make
  two teams of 22. The report gives idle threads as the reason for these teams.
  The teams of unphased statistics and H12 still take every thread where there
  are fewer than 11. Other inputs of iHS and nSL are now always scanned by
  groups. The outputs are unchanged.

  Some inputs that 1.4.0 scanned on teams are slower by groups. Measured
  for iHS with nSL on simulated panels, most with one genotype in 1,000
  flipped: 1,000,000 haplotypes and more take 15 to 37% longer than 1.4.0
  on 2 Mb at 22 threads and on 3 to 4 Mb at 44, and 1 to 9% on 3 Mb at 22.
  280,000 haplotypes on 1 Mb take 19% longer at 22 threads and 47% at 44
  (0.1 and 0.2 s). With one in 3,000 flipped, 2,000,000 haplotypes on 4 Mb
  take 21% longer at 44 threads (1.6 s). The groups can also hold about 1.7
  times the memory (5.3 GB against 3.3 GB at 2,000,000 haplotypes on 4 Mb
  at 44 threads).

  At 33 and 40 threads, where the rule also takes teams on 2 Mb, two of 36
  timed cells are 10% slower than 1.4.0 (0.1 s each): 1,000,000 haplotypes
  on 1 Mb at 33 threads with one cell in 1,000 flipped, and 400,000 on 2 Mb
  at 40 threads with one in 10,000. On 2 Mb with one cell in 33,000 flipped
  the teams take 1.18 to 1.71 times the groups' time, which the gain on the
  other panels of that length pays for.

### Fixed

- `--density-window` is accepted where `--recommended` turns on iHH12's
  `--density-norm`, in a scan and in `houki norm`. It was refused unless
  `--density-norm` was given as well.

## [1.4.0] - 2026-12-28

### Added

- `houki norm --recommended` applies the entries of the preset that belong
  to the normalisation: `--density-norm` and `--win-rank mean` for iHH12,
  and `--win-rank mean` for unphased iHS and nSL, which it recognises from
  the settings records beside the inputs. The report lists what was applied.
  Where the records say the scan had `--recommended` and `houki norm` lacks
  one of its entries, a hint names it.
- `--win-rank share|mean|top` sets what ranks a window: the share of its
  loci that are extreme (the default), the mean of their scores, or the
  largest score. The window file keeps its columns and only `perc`, `perc_pos`
  and `perc_neg` (`perc_top` and `perc_bottom` for XP-EHH, XP-nSL and Rsb)
  change. `houki norm` takes the option too, and the settings record names
  the measure under `windows.win_rank` and in `norm_args`.
- `--recommended` ranks the windows of iHH12 and of unphased iHS and nSL by
  `--win-rank mean`. The report lists them with the other entries of the
  preset.
- A hint for iHH12: when at least 5% of the ranked windows tie at the cutoff
  of the top 1%, the report says how many windows are ranked 1 and points to
  `--win-rank mean`. It does not appear with `--recommended` or when the
  option is given.
- `scripts/simnull.py` gives a cutoff and a `p` for a window's mean score
  (`mean_score`), the measure of `--win-rank mean`. `windows.tsv` has a new
  last column, `ranked`, which is `yes` in the rows of the measure that
  ranked the windows of the scan.
- `scripts/simnull.py` gives the bottom tail of XP-EHH, XP-nSL and Rsb three
  window measures of its own, `extreme_share_bottom`, `max_score_bottom` and
  `mean_score_bottom`, each with its cutoffs and its `p`, the two scores with
  their sign turned so that a larger value is the more extreme one.
- `scripts/simnull.py` warns when nearly every neutral window beyond a 1%
  window cutoff is among the tenth with the fewest loci, and `params.json`
  holds the counts. It also says when a settings record names a statistic
  it has no null for.

### Speed

[docs/benchmarks.md](docs/benchmarks.md) has the times of this version on
every benchmark, measured again after the changes below. The page calls
them 1.3.0, the number the code still had when they were taken.

- On x86-64 processors with AVX2 the scan's step from one site to the next
  takes eight haplotypes at a time, for every statistic and with any number
  of threads. Other processors keep the previous step. The output is
  unchanged.
- iHH12, XP-EHH, XP-nSL and Rsb scan groups of haplotypes on wide panels,
  as iHS and nSL did, and groups are used from 2,000 haplotypes on in place
  of 10,000. The outputs are unchanged.
- iHH12 keeps track of each locus's largest families with less work, and
  XP-EHH, XP-nSL, Rsb and unphased iHS and nSL do less per change of a
  curve. The outputs are unchanged.
- H12 groups the haplotypes of a window by labels of runs of sites when
  its windows start at least 30 sites apart, as they do by default. On
  wide panels this is several times faster and takes more memory, since
  every thread then groups windows of its own (at 1,000,000 haplotypes
  about 100 MB more at 8 threads and 1.3 GB more at 44). The output is
  unchanged.
- iHS, nSL, XP-EHH, XP-nSL, Rsb and unphased iHS and nSL sum their
  integrals in whole numbers: every split adds its own share of the area,
  and one division at the end of a curve gives the result. Narrow panels
  gain most.
- Bgzip files load faster. The fields before a row's genotypes are found
  by a search, which matters most where INFO is long. In a table of about
  500 samples or more, blocks whose genotypes are all `0|0`, `0|1`, `1|0`
  or `1|1` are read without writing out their text. The outputs are
  unchanged.
- With `--pops`, the chunks of every population are scanned from one
  queue, so many small populations use all threads. Every panel now stays
  in memory until the last population is scanned, and the log has one
  scan time for all populations.
- A scan by groups of haplotypes holds up to 16 MB of alleles whatever the
  panel's width, so it keeps its groups on long curves. A sweep of 20,000
  haplotypes with a reach of 5 Mb scans in less than half the time. On
  very long curves that is up to about 700 MB at 44 tasks.
- Normalisation counts the extreme loci while it writes the rows.
- `scripts/simnull.py` computes the errors of its cutoffs from one sort of
  the pooled values, so the last step of a run with many regions no longer
  takes longer than its scans. The cutoffs and errors are unchanged.
- On x86-64 a build from a checkout starts every loop at a multiple of 64
  bytes (`.cargo/config.toml`), and so do the release binaries. The scan
  by groups of haplotypes has loops of about 34 bytes, and where a build
  happened to put them across a cache line, it scanned 1,000,000
  haplotypes up to an eighth slower. A build that sets `RUSTFLAGS` has to
  add `-C llvm-args=-align-loops=64` itself
  ([README](README.md#install)).

### Output

- The printed integrals of iHS, nSL, XP-EHH, XP-nSL, Rsb and unphased iHS
  and nSL (`ihh1`, `ihh0`, `ihh2`, `sL1`, `sL2`, `ines1`, `ines2`,
  `hom0_ihh`, `hom2_ihh`, their complements and their left and right
  parts) can differ from 1.3.0 by one unit of the sixth decimal where the
  integral lies exactly halfway between two printed values. Such values
  are common, because positions are whole base pairs: about one printed
  integral in a thousand, and more for unphased iHS. The value printed
  there no longer depends on threads, `--team` or which statistics run
  together.
- A score can move by one unit of the sixth decimal where it lies within
  about 1e-12 of such a halfway point, which was 2 loci among 18 million
  on our panels. The new digit is the exact score's. A value that prints
  as zero can change its sign, which 56 XP-nSL scores among 1.3 million
  and one class score of unphased nSL did. No normalised score changes.
- The integrals along a genetic map (`--map`), iHH12 and H12 are
  unchanged.
- A window's `peak_pos` is the first locus, in position order, among those
  whose score is equal as printed (six decimals). Before, the unrounded
  scores decided between loci that print alike, so the position named a
  locus whose score a reader of the `.norm` file could not tell from the
  first. Only `peak_pos` moves, in the runs and in `houki norm`.

### Fixed

- A run split into scans with `--recommended --no-norm` and `houki norm`
  lost the preset's normalisation without a word. iHH12 was standardised
  without `--density-norm` into `.norm` in place of `.density.norm`.
  `houki norm --recommended` keeps it.
- `houki norm` no longer skips its warnings about inputs scanned with
  different settings or on different samples when one input has no settings
  record. It compares the inputs that have one, and the report names those
  that do not.
- The report's "nSL reach" no longer wraps around for a huge
  `--max-extend-nsl`.
- `houki norm` starts the windows of a scan made with `--region` at the
  region, as the scan does, when the settings record lies beside the input.
  Before, they began with empty windows from position 1.
- `scripts/simnull.py` read the largest score of a window as a size for
  iHH12, XP-EHH, XP-nSL and Rsb, so in `windows.tsv` a window whose scores
  are all below zero got the `p` of a window that far above it. It now takes
  the score with its sign.
- `--recommended` in `--houki-args` of `scripts/simnull.py`, given without a
  settings record, now reaches the normalisation of the simulated regions.
  Before, only their scans had it.
- `scripts/simnull.py` reuses the regions in `--out` when `--houki-args`
  differs only in options that `houki norm` alone reads, such as
  `--win-rank`, and normalises them again. Before, it stopped.
- `scripts/simnull.py` names the `houki norm` command that writes a missing
  window file, writes no `windows.tsv` when no statistic has one, and removes
  the `windows.tsv` an earlier run left in `--out`. It names the parts of a
  split scan that have no window file while others have one, and says when
  `--no-windows` in `--houki-args` leaves the null without windows.
- `scripts/simnull.py` says why the raw measures of your panel and of the
  null could not be compared.
- `scripts/simnull.py` simulates the same regions from the same `--seed` for
  a model with a population split that `--demes` or `--profile` gives it,
  the chicken profile among them. Before, two runs could differ under
  `--model fast`.

## [1.3.0] - 2026-12-26

### Populations

- `--pops FILE` scans every population of a VCF in one run. The file names
  a sample and its population on each line, and the VCF is read once. Each
  population gets the files a run with `--pop` and `--out <PREFIX>.<POP>`
  writes, byte for byte, and its own settings record. `--only NAME,...`
  scans some of the populations.
- `houki norm` warns when the files it normalises together were scanned
  on different samples.

### Speed

- A VCF loads with less work, most of all a wide one at one thread. Rows
  whose genotypes are all `0|0`, `0|1`, `1|0` or `1|1` are parsed 32
  fields at a time. With `--pop`, `--ref-pop` or `--pops` a row is read
  once and each set of samples takes its columns from that. At one thread
  a bgzip file is inflated block by block into the buffer its rows are
  parsed from, as at more threads. The output is unchanged.
- Bgzip blocks are inflated by a decoder of houki's own, written for
  genotype tables, where most of the text repeats the four bytes before
  it. A wide table inflates in less than half the time. Each block's
  length and checksum are checked as before, and a block the decoder
  refuses is read again by the library it replaces, so errors read as
  they did.
- On several threads a bgzip file is parsed as it is inflated, a block
  at a time, in place of inflating a whole batch of rows to text first.
  Wide panels load in about half the time on many threads and hold less
  memory while they load. The load starts at most one thread per physical
  core, as the scan does, since more made it slower.
- The scan does less work per site. A split is applied only to the loci
  whose curves are still being integrated, and what it costs a run of
  neighbouring loci is worked out once. Small panels gain most. The
  outputs are unchanged.
- On panels of 10,000 haplotypes and more, iHS and nSL scan groups of
  haplotypes that no locus still being integrated can tell apart. A site
  then costs about the count of its rarer allele, not the number of
  haplotypes, and wide simulated panels scan several times faster. Where a
  panel has too many groups for that to pay, the scan goes on as before.
  The outputs are unchanged.
- Scores and frequencies are written with less work, so runs that write many
  rows are faster. The outputs are unchanged.
- With more than one thread, the statistics of a pass are normalised at
  once, within `--threads`, so normalisation takes less time.

### Fixed

- With `--pop`, `--ref-pop` or `--pops`, a row with a tab inside the
  genotype of a sample that is not read is rejected for its field count,
  as it is when every sample is read. Before, such a row was scored.
- A bgzip file that holds a plain gzip member, or bytes after its last
  block, is an error at one thread too. Before, one thread read it and
  more threads stopped.
- A score of negative zero is written as `0.000000`. Before, unphased iHS
  and nSL printed `-0.000000` at loci where both integrals are 0, which is
  every locus of a panel of two individuals.
- `houki norm` stops when the rows of a chromosome are not sorted by
  position or come in two blocks. Before, such loci were counted in
  windows that do not hold them, and nothing said so. `--no-windows` reads
  them in any order.
- `houki norm` leaves out a row whose score or frequency is `inf` or
  `nan`, and warns with their number. Before, one such row turned every
  score of its frequency bin into NaN.
- A frequency bin whose scores have no spread (all the same, or a MAD of
  0) is not written, in a scan and in `houki norm`, and the report counts
  its loci. Before, its scores were NaN or infinite.
- `houki norm` makes windows for a score file whose first row has an empty
  chromosome name. Before, it panicked.
- `houki norm` refuses a file given twice, a file that is already
  normalised, and a `--log` that names an input. A pattern that also
  matched a `.norm` file used to replace that file before failing.
- A bgzip file that ends without bgzip's end-of-file block is an error.
  Before, a file cut at a block boundary (an interrupted copy or download)
  was scored up to the cut, with exit 0.
- A VCF without genotype columns is an error. Before, it was scored as 0
  haplotypes, and `--h12` panicked on it.
- With `--unphased`, XP-EHH, XP-nSL and Rsb need at least two samples in
  each population and say so. Before, a population of one individual gave
  rows of NaN.
- `--out` that would write onto the VCF, the map or a sample list is
  refused. Before, the input was replaced by results.
- Standard input with statistics that need two reads of the file (iHS or
  nSL together with XP-EHH, XP-nSL or Rsb) is refused. Before, the second
  read found nothing and its statistics were silently left out.
- A panic ends the run at once with status 101. Before, a panic in a scan
  worker could leave the run waiting for ever.
- A run goes on when standard error is closed or its reader has gone, and
  writes its log and outputs. Before, the first line of the report ended it.
- Options are checked when the run starts: `--bins` and `--qbins` from 1
  to 1,000,000, `--bin-width` from 0.000001 to 1, `--crit-val` and
  `--win-crit` above 0, and `--gap-scale` 0 or more. Before, a tiny
  `--bin-width` panicked, a huge `--bins` ran out of memory after the scan,
  and a `--crit-val` or `--gap-scale` that was negative or not a number was
  taken without a word.
- `--max-extend-nsl` with the largest number a machine holds gives the
  same scores at every thread count. Before, the reach wrapped to 0 above
  one thread.
- `--out` without a file name (empty, or ending in `/`) is refused.
  Before, it wrote hidden files such as `.ihs.out`.
- The settings record lists only the files its run wrote. Before, it named
  every file the run could have written, so after a run that scored
  nothing it described an earlier run's outputs. When a run fails after
  it has replaced outputs, the earlier run's record is removed, and a run
  that writes nothing says when a file of that name on disk is older.
- A `--map` error names the map once, and a first line of the map is a
  header only when neither its CM nor its BP is a number. Before, a bad
  line was reported as `m.map: m.map, line 2`, and a first line with one bad
  number was skipped without a word.
- The report names window lengths that are not whole kilobases in base
  pairs, and for iHH12 takes its best window and that window's position from
  the highest score. Before, 500 bp windows were "0 kb windows", and with no
  extreme locus the window shown could be the one with the most negative
  score.
- In an iHH12 windows file, `peak_pos` is the position of the locus that
  `score` reports, the highest score. Before, it was the locus with the
  largest absolute score, which is another one in many windows. The column
  is part of `--layout detail`, the default, so the windows files of an
  iHH12 scan differ from 1.2.0's in that column.
- The log's `timings` lines name the statistic they time. Before, a
  statistic that could not be scored shifted the names of those after it.
- Gzip and bgzip input is inflated and checksummed with the processor's
  vector instructions where it has them. Before, the build left their
  detection out, and every release read compressed files with the portable
  code, which is slower. The output is unchanged.

### Reports

- With `--p-value`, the report says under Check when the normalised scores
  have a far heavier tail than the standard normal the p-values assume:
  the loci beyond 4, and how many times a normal's share they are. It
  appears from ten times on, in a scan and in `houki norm`. The outputs
  are unchanged.
- An unphased iHS or nSL scan without `--maf` warns under Check when it
  scores loci with so few copies of the minor allele that in a small panel
  they lower the power of the two statistics. The warning counts those loci
  and names the `--maf` that leaves them out, if one does. The outputs and
  the defaults are unchanged.
- When at least half of a file's rows are dropped as unphased, the report
  warns and names `--unphased`. The exit status stays 0.
- The report, the error messages and the help are reworded into plain
  sentences. The outputs and the settings record are unchanged.

### Compatibility

- houki is checked against selscan v3.2.0, with each of its two engines.
  Every statistic and its normalisation agree to the printed digit, as
  with v3.1.0.

### Benchmarks

- The comparison includes gensel and tidygensel 0.1.4 and both engines of
  selscan v3.2.0, and four more cases: all individuals of one chromosome,
  many populations in one run, two populations, and how far a curve
  reaches ([docs/benchmarks.md](docs/benchmarks.md)).
- houki's times on that page were measured again with the changes under
  "Speed".
- "Load and scan" on that page is measured again and has gensel and both
  engines of selscan. It is generated from the records of `bench/phases.py`,
  which `make refresh` now runs as its stage `phases`.
- The README's table of ratios has gensel beside selscan and a row for all
  individuals of one chromosome.
- `bench/comparisons.json` lists every case and tool the docs compare.
  `bench/docgen.py collect` stops when one of them has no record any more,
  and `make check` fails when the list and the figures disagree.

### Changed

- A windows file whose `--winsize` or `--win-step` is not whole kilobases
  carries the length in base pairs: `.500bp.windows`, `.1500bp.1kbstep.windows`.
  Before, 500 bp was named `.0kb.windows`. Whole kilobases keep their names.

### Tools

- `scripts/simnull.py` reads the files of one population and stops where
  `--scan-output` holds the scans of several, which it used to read as
  parts of one scan. `--population NAME` picks one population of a
  `--pops` run and takes its samples from the `--pops` file.
- `scripts/simnull.py` reads a scan that was split into parts, by chromosome
  or by region, as one scan. Every part's windows get a `p` in
  `windows.tsv`, and the check of the null's scale uses the loci of all
  parts. Before, only one part was read, and nothing said so. A part scanned
  or normalised with other settings is left out and named when the run
  starts, and the same data scanned twice counts once. Parts that were each
  normalised by their own run are reported as a difference from the null,
  with the `houki norm` command that normalises them together. The command
  names only the options that differ from houki's defaults.
- In `--houki-args` of `scripts/simnull.py`, an option right after
  `--density-norm` keeps its value when the simulated regions are
  normalised. Before, the value was lost there and the script stopped with
  an error from `houki norm`.
- With `--params`, `scripts/simnull.py` lets every option on the command
  line win, as its help says. Before, `--no-thin` and an abbreviated option
  were ignored without a word, and `--map`, `--rec` or a new demography
  clashed with the saved one. A mutation rate that came from the saved
  model is not carried over to a new one.
- `scripts/simnull.py` records the contents of the demography, map and
  sample files and houki's version, and stops when one has changed since
  the regions in `--out` were simulated. Before, it compared only the
  files' names and reused or resumed the old regions.
- Ordinary mistakes in `scripts/simnull.py` give one line that names the
  option: houki not found, a file that does not exist or is not what the
  option needs, and numbers out of range for `--seed`, `--samples`,
  `--length` and `--replicates`. Before, most ended in a Python traceback.

## [1.2.0] - 2026-12-20

### Statistics

- `--map-floor F` raises every interval of a genetic map below F times its
  chromosome's mean rate to that rate and scales the other intervals, so
  the chromosome keeps its length in cM. It needs `--map` and is off by
  default. A fine map can hold intervals with almost no genetic distance,
  where iHS becomes extreme and an XP-EHH integral can come out zero. The
  floor scores those loci again and bounds the extreme scores.

### Reports

- A run on a map without a floor says how many loci it loses to an
  integral of zero, and a run with one says how many intervals were
  raised.
- Every statistic now says when more than a hundredth of its loci sit next
  to a gap over `--max-gap`, which a sweep can leave behind.
- Each warning and hint states what happened and then what to do about it,
  on a line of its own.
- Every run writes `<PREFIX>.settings.json`: the run's settings as JSON,
  per statistic, after defaults and `--recommended` are applied.
  `houki norm` writes one beside its normalised file and carries the scan's
  settings over from its inputs' records, so a normalised file has one
  complete record. It warns when its inputs were scanned with different
  settings.
- The log's parameters are printed from that record, one line per
  statistic for the scan, the normalisation and the windows.
- A hint about small frequency bins under `--norm-by chrom` no longer
  breaks its sentence in two.
- In the help, `--no-norm` is listed with the normalisation, and
  `houki norm` lists `--layout`, `--log` and `--threads` with its own
  options. `--crit-val` and `--win-crit` no longer name iHS alone, and
  `houki norm --log` states its default for every statistic.

### Tools

- `scripts/simnull.py` builds tail cutoffs from simulated neutral data: it
  simulates neutral regions with msprime under a demography you give it,
  scans them with houki as you scanned your own data, and reports the score
  a neutral locus or window reaches with probability 1% or 0.1%. With the
  directory of your own scan it takes the statistics and every option from
  the scan's settings record, places each of your windows against the null
  and checks that both sides were scanned alike. Any species works
  through a demes model or stdpopsim, and chicken and human are built in.
  [docs/null.md](docs/null.md) describes it.

### Documentation

- [docs/workflow.md](docs/workflow.md) is the order to work in, from
  preparing the VCF to reading the candidates, with the page for each step
  linked from it.

### Install

- The Linux release binaries are linked statically. They no longer need
  glibc 2.35 or newer and run on older distributions and on musl-based
  ones such as Alpine. On x86_64, output and speed are as before.
- `nix build` labels the package with houki's version instead of 0.1.0.

## [1.1.0] - 2026-12-04

### Statistics

- Rsb (Tang et al. 2007) of `--pop` against `--ref-pop` (`--rsb`), by
  rehh 3.2.3's rules, normalised genome-wide. `houki norm --rsb`
  normalises split runs. With rehh's settings it writes rehh's loci and
  values, which a test checks against a rehh reference. With `--xpehh` or
  `--xpnsl` it shares their pass over the data.
- Unphased Rsb (`--rsb --unphased`): individuals grouped by genotype, as
  unphased XP-EHH groups them. It shares a pass with unphased XP-EHH and
  XP-nSL.

### Normalisation

- `--norm-center median` and `--norm-scale mad` standardise each bin by
  its median and MAD instead of its mean and SD, for every statistic.
- `--p-value` adds `logp`, the −log10 normal p-value of the normalised
  score (two-sided, right or left), and `--p-adjust` adds `logp_adj`,
  adjusted by Bonferroni or Benjamini–Hochberg.
- `--bin-mode count` makes iHS and nSL frequency bins that hold about
  as many loci each, instead of bins of equal width.
- `--norm-by chrom` normalises each chromosome alone, and
  `--norm-groups FILE` normalises groups of chromosomes, such as macro-
  and microchromosomes, each alone. The report suggests them when the
  chromosomes' normalised scores spread unevenly.

## [1.0.0] - 2026-11-28

The first release.

### Statistics

- iHS and nSL, normalised by allele-frequency bin, as in selscan v3.1.0
  (`--pmap`) and `selscan norm`.
- XP-EHH and XP-nSL of `--pop` against `--ref-pop`, normalised
  genome-wide.
- iHH12, normalised genome-wide. With `--density-norm`, it is normalised
  by local marker density instead.
- H1, H12, H123 and H2/H1 in windows of sites, as in scikit-allel's
  `moving_garud_h`.
- iHS, nSL, XP-EHH and XP-nSL from unphased genotypes (`--unphased`), as
  in selscan's `--unphased`.
- `houki norm`, which normalises the outputs of separate runs together.
- Window summaries of the normalised scores.

### Input and output

- Input is a plain or bgzip VCF with one or more chromosomes. Rows at
  duplicate positions are dropped, as selscan does, and unsorted or split
  chromosomes are rejected. Bad genotypes are skipped and counted, or stop
  the run with `--strict`.
- `--chrom` and `--region` select what is read. With a `.tbi` or `.csi`
  index beside a bgzip VCF, reading starts at the region, and `--no-index`
  reads from the start instead.
- `--map` reads a genetic map in selscan's format, and `--ancestral`
  polarises sites by `INFO/AA`.
- `--maf`, `--max-extend`, `--gap-scale`, `--max-gap` and the other
  selscan settings are supported, including `--trunc-ok`, `--alt` and
  `--wagh`. `--keep-low-freq` keeps the sites below `--maf` in the panel
  without writing loci at them.
- Output comes in selscan's columns (`--layout plain`) or with the left
  and right parts of each integral (`--layout detail`, the default).
  `--gzip` writes BGZF.
- Each run prints a report on stderr and writes it to `<PREFIX>.log`. The
  report always describes the spacing of the loci, and it gives hints
  when the data show that a default the setup guide
  ([docs/setup.md](docs/setup.md)) advises changing has an effect.
- `--recommended` applies the setup guide's recommendations for each
  statistic, and options given on the command line override it. The guide
  covers every option that changes a score, for every statistic.
- houki is multithreaded. `--threads N` keeps at most N CPUs busy in
  every phase, and the default is the number of physical cores.

### Compatibility

- houki matches selscan v3.1.0 for every statistic and its normalisation.
  The remaining differences are listed in
  [docs/compatibility.md](docs/compatibility.md).
