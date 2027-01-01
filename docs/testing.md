# Testing and benchmarking

This page describes how houki is tested, how to tell whether a change is
faster, and how the benchmark numbers in the README and these docs are
measured again.

## Environment

```sh
nix develop      # Rust, Python with msprime and numpy, profilers
make venv        # .venv: the devshell's packages plus scikit-allel
make selscan     # selscan v3.2.0 into vendor/
```

Scripts use `.venv/bin/python` when it exists.

## Tests

```sh
make check          # fmt, clippy -D warnings, the tests, the docs checks (a few minutes)
make test           # tests only: Rust (release; unit tests in debug), Python oracles, bench and evaluation self-tests
make test-spin      # the unit tests with spinning team members; before a release, on a quiet machine
make test-counters  # the counters build as well; after a scan change
make test-trace     # the trace build as well
make hooks          # pre-commit hook running the same gates
```

Each area below lists what its tests check and where they are.

**Reading the VCF** (`src/input/vcf.rs`, `src/textio.rs`)

- Parsing and the MAF filter, and `--keep-low-freq`'s cores at the same
  bound (`src/panel.rs`).
- Plain, gzip and bgzip input. The fast path equals field-by-field
  parsing.
- Parallel parsing equals serial parsing, for bgzip blocks and for plain
  files read in ranges of 1 byte to 1 MiB. An early error stops the
  parallel parse.
- Parallel BGZF decoding is byte-identical at 1–8 threads. CRC and
  truncation errors are caught, and plain gzip and standard input fall
  back to one reader.

**Filtering and selecting rows** (`src/input/filter.rs`, `vcf.rs`,
`region.rs`)

- Duplicate positions are dropped, and chromosomes become separate panels.
  Unsorted or split input is rejected.
- Bad genotypes are skipped and counted, or stop the run under `--strict`.
  Each row is counted once.
- `--chrom` stops reading after the last chromosome asked for. `--region`
  keeps its flank and one site beyond. `--pop` reads the listed samples
  and names what is wrong. The region syntax is parsed correctly.

**Index** (`src/input/index.rs`, `vcf.rs`). Offsets bound the records
from a position on, a read through the index gives the same panels as a
read from the start, and bad indexes are named.

**Genetic map and `--ancestral`** (`src/input/map.rs`, `ancestral.rs`,
`filter.rs`). Sites are placed exactly between and beyond map positions,
and bad maps are rejected. AA is read, and sites are flipped or dropped.

**PBWT** (`src/pbwt.rs`, `src/pass.rs`, and `prototype/pbwt_ehh_proto.py`
in Python). The column update equals sorting by reversed prefix, for binary
and ternary alphabets. The step with AVX2 equals the plain one for every
alphabet at widths around every multiple of 8 and 64, whole and in a team's
blocks, and every statistic gives the same result with either.

**Pair counts** (`src/families.rs`, `src/incremental/`,
`prototype/incremental_proto.py`). Families and pair counts equal grouping
by alleles, with no overflow at 100,000 haplotypes. Every incremental
engine (by allele, by population, largest families, genotypes) equals a
brute force at every step. The scan over groups equals the plain one at
every step for every rule that has it, and every phased statistic over
groups equals its brute force.

**Integration rules** (`src/integrate/ihs.rs`, `nsl.rs`,
`src/schedule.rs`). Hand-computed iHH, `--max-extend` (including a site
exactly that many bp away, which ends the curve of every EHH statistic,
whole and chunked), gap scaling, a single derived copy, and nSL's step.

**Each statistic** (each statistic's file in `src/integrate/`, brute
forces in `src/testutil.rs`). The scan equals a brute force on random
panels, for iHS, nSL, iHS and nSL together, XP-EHH, iHH12 and the
unphased statistics. The brute forces count in exact fractions, and the
scan equals them bit for bit every way a panel can be scanned: whole
columns with either PBWT pass, groups of haplotypes to the end and left on
the way, chunks on several threads, and teams. Lazy integration equals
eager integration up to rounding (`src/scan/eager.rs`).

**Chunks and threads** (`src/schedule.rs`). Chunked scans equal whole
scans for every statistic, with and without a map, and the shared queue
equals separate scans. The overlaps follow from each reach. How many tasks
run at once, and on which teams, is checked at the measured points.

**Teams** (`src/team.rs`, `src/incremental/top.rs`). Every statistic on
teams of 2–64 threads equals one thread bit for bit, whole and chunked.
In the tests, team members yield at once instead of spinning as they do
in a run, and the tests with the largest teams run one at a time, which
keeps them short on a machine with few cores or other work. `make
test-spin` runs the unit tests with spinning team members. The team's recount of iHH12's largest families equals the whole
recount.

**H12** (`src/garud.rs`). The statistics of counts, window groups equal to
a brute force, and teams equal to one thread on every window. The groups
by labels equal those by the PBWT for steps that do and do not divide the
window, and for blocks over 64 sites.

**Normalisation and windows** (`src/post/`). Left-closed bins on decimal
edges, bin widths, `--crit-percent` quantiles, and density scores equal to
a brute force. Windows tile from 1, slide, and are ranked within
locus-count bins, by the share of extreme loci, the mean score or the
largest score (`--win-rank`), and the ranks equal a brute force in Python
(`prototype/evaluation/winrank.py`, `test_winrank.py`). The extreme rate of
the sparsest windows is compared with the rest, and so is the share of
windows that tie at the top-1% cutoff. `houki norm` shares one set of bins over files, with gzip
in and out.

**Output** (`src/output.rs`). Output names from `--out`, ordered writing
at any thread count, and a BGZF round trip.

**Agreement with the references** (`tests/concordance.rs`). Every
statistic, its normalisation and its windows are compared with committed
selscan outputs, also with `--keep-low-freq`, with `--wagh`, under a grid
of options and on a genetic map. H12 is compared with scikit-allel, and
Rsb and its normalisation with rehh. Two
chromosomes, unsorted input, haplotype order and the thread count are
covered too.

**Goldens** (`tests/golden.rs`). The output on the committed fixtures, at
1 and 4 threads, with every field within 1e-12 relative, and the windows of
a score file whose share ties, ranked by each `--win-rank` measure.

**Command line** (`tests/cli.rs`), described below.

**Work counters and trace** (`tests/counters.rs`, `tests/trace.rs`). They
are absent from the default build and deterministic. PBWT updates and
family splits stay within their bounds, and the trace agrees with the
counters.

**Evaluation scripts** (`prototype/evaluation/test_*.py`). Scenarios,
runner, metrics (against `houki norm`), work, errors, SLiM, and the shape
and merge screens.

**Docs** (`bench/docgen.py check`, `scripts/check_doc_links.py`).
Generated numbers match `docs/data/results.json`, every comparison listed
in `bench/comparisons.json` has its figures, and links to code lines point
at their definitions.

`tests/cli.rs` runs the binary as a user would.

- **No statistic, or no arguments.** Help goes to stderr, the exit status
  is 2, and no file is written.
- **No VCF.** The parser names the missing argument.
- **Errors.** Each error case exits with 1 (a file) or 2 (usage) and an
  `error:` message.
- **`--out`.** The prefix is `houki` by default. A prefix and a file name
  give identical files, and `/dev/null` works.
- **Option rules.** The parser checks the populations, and the help
  separates shared and iHS options.
- **Several statistics in one run.** iHS with nSL, XP-EHH with XP-nSL,
  iHS with XP-EHH, iHH12 beside iHS and nSL, H12 beside iHS, and Rsb
  beside XP-EHH and XP-nSL each equal their own runs.
- **Threads.** The output is the same at any count, and the default is the
  number of physical cores.
- **Input.** `-` reads standard input, and `--pop` equals a VCF cut to its
  samples. `--chrom` names chromosomes it cannot find. Bad genotypes are
  reported, or stop the run under `--strict`.
- **Regions.** `--region` gives exactly the loci of the whole run, for iHS
  and nSL.
- **Options with an effect.** `--ancestral` flips exactly the sites whose
  AA is ALT, and `--map` changes only the integral. `--gzip`, `--layout
  plain` and `--density-norm` are covered too.
- **Normalisation.** Windows are written by default, and their options
  work. XP-EHH and Rsb are normalised genome-wide. Split runs normalised
  together equal one run. `houki norm` and its options work, and an
  unreadable file is named. The median, MAD and p-value columns are the
  same from a run and from `houki norm`.
- **`--recommended`.** It equals the explicit options per statistic, with
  iHS and iHH12 at different cutoffs in one run. An option given on the
  command line overrides it, and the report lists what it applied.
- **Report and log.** The spacing line names the limits in use. A default
  that the setup guide advises changing gets a hint, except under
  `--recommended` or when the option is given. The default `--maf` in an
  unphased iHS or nSL scan that scores rare alleles gets a warning, also
  under `--recommended`. The sign convention is stated, and the log records
  the run.
- **Unphased.** Slashes are read, and the standard columns are written.
- **`--trace-chunks`.** It writes one row per direction of each chunk, and
  the chunks tile the panel. The output is unchanged, and the option is
  hidden from the help.

Each module tests its own layer. Shared support for the unit tests is in
`src/testutil.rs`, with deterministic random columns and panels, panels
built through the VCF parser, and the brute-force statistics. The
integration tests share `tests/common/mod.rs`. A new statistic adds its
brute-force definition to `src/testutil.rs` and tests its integrator
against it. The p-values are checked against values of R's `pnorm`, and
their adjustment against a direct implementation of R's `p.adjust`.

`tests/concordance.rs` sets how close the agreement with the references
must be.

- **iHS against selscan.** Spearman and Pearson correlation ≥ 0.99 over at
  least 98% shared loci, and exact frequencies.
- **nSL, XP-EHH, XP-nSL, iHH12, unphased iHS and nSL against selscan.**
  Every value within the six significant digits selscan prints.
- **Normalised scores against `selscan norm`.** Within 6 × 10⁻⁶, or
  2 × 10⁻⁵ when a run normalises its own full-precision scores.
- **Window files against `selscan norm --bp-win`.** Identical counts and
  ranks.
- **H12 against scikit-allel.** Within 5 × 10⁻⁷.
- **Rsb against rehh.** The same loci, and INES, Rsb, the normalised
  score and the p-value within the six decimals houki prints.

The references are made by selscan, scikit-allel and rehh, never by houki
([tests/fixtures/README.md](../tests/fixtures/README.md)).

## Fuzzing

`fuzz/` holds [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz) targets
for everything that reads a file or a string a user supplies. It is a crate
of its own (nightly Rust, libFuzzer), and `make check` does not build or
run it. `make check-fuzz` checks on stable Rust that the targets still
compile against the library, and CI runs it.

- [`vcf`](../fuzz/fuzz_targets/vcf.rs) reads VCF text under each filter.
  One thread and three threads on 64-byte blocks must give the same panels,
  or both must fail.
- [`vcf_file`](../fuzz/fuzz_targets/vcf_file.rs) reads a `.vcf.gz` and the
  `.tbi` or `.csi` beside it, covering gzip and BGZF decoding, the index
  and seeking to a region.
- [`inflate`](../fuzz/fuzz_targets/inflate.rs) inflates any bytes as a
  DEFLATE stream. houki's decoder and flate2 must give the same text, or
  both must refuse.
- [`blocks`](../fuzz/fuzz_targets/blocks.rs) writes a table and the
  matches of its BGZF blocks at once. Blocks read as text, blocks read
  straight into bits and the plain text must give the same panels, or the
  same error.
- [`region`](../fuzz/fuzz_targets/region.rs) reads `--region` strings. A
  region that parses must be written and read back the same.
- [`norm`](../fuzz/fuzz_targets/norm.rs) runs `houki norm` over a score
  file of each statistic.
- [`cli`](../fuzz/fuzz_targets/cli.rs) checks command lines built from
  houki's own options, edge-case values and any text, up to the run's
  spec, as `houki` does before it writes a file. It must end in an error
  or a spec, never a panic.

```sh
cargo +nightly fuzz run vcf fuzz/corpus/vcf fuzz/seeds/vcf -- -max_total_time=1800 -max_len=4096
```

The starting inputs in `fuzz/seeds/` are committed. The growing corpus and
any crashing input (`fuzz/artifacts/`) are not. Each problem that fuzzing
found is fixed and kept as a unit test.

- Whether a bad row after the last region failed the run depended on where
  blocks were cut
  ([`an_unreadable_row_counts_only_if_reading_reaches_it`](../src/input/vcf.rs#L2682)).
- A corrupt BGZF block asked for gigabytes of memory
  ([`parallel_bgzf_rejects_damage`](../src/textio.rs#L1356)).
- An index's sequence count sized an allocation
  ([`bad_indexes_are_named`](../src/input/index.rs#L302)).
- `{}` parsed as a region with an empty name
  ([`parses_regions`](../src/input/region.rs#L107)).
- A position near the top of `u64` overflowed the density window
  ([`density_scores_equal_the_brute_force`](../src/post/norm.rs#L1560)).
- A score file whose first row has an empty chromosome name panicked in
  the windows
  ([`windows_take_an_empty_chromosome_name`](../src/post/files.rs#L694)).

## Golden outputs

The goldens pin houki's own output field by field and reject any change
beyond 1e-12 relative. They catch changes that the comparison with the
references, printed to six digits, would let through.

```sh
make test            # the committed fixtures: tiny and twochrom
make golden          # the large local panels, 1e-12 relative
make golden-exact    # the same, byte for byte; before a release
make golden-units    # the same, for a change of rounding (see below)
make golden-write    # adopt current output for the local panels
make golden-commit   # rewrite the committed fixture goldens
```

The committed goldens live in `tests/fixtures/`, cover iHS and run on every
`make check`. The local ones are too large to commit, so they are written to
`out/golden/`, and a panel that is absent is skipped instead of failing.
They compare iHS without normalisation on `dense`, `mid`, `cohort`, `long`,
`wide`, `chr10` and the chicken genome. On `dense`, `mid`, `cohort` and
`chr10` they also run four sets of statistics with normalisation, and on
`wide` the first two:

| Set | houki options |
|---|---|
| `one` | `--ihs --nsl --ihh12 --h12` |
| `unph` | `--ihs --nsl --unphased` |
| `xp` | `--xpehh --xpnsl --rsb` |
| `uxp` | `--xpehh --xpnsl --rsb --unphased` |

The two-population sets compare the first half of the panel's samples with
the rest. A set's golden is every output of its run, with the normalised and
windows files, and the list of files must match as well as their contents. A
set without a golden is skipped.

A comparison fails when houki fails on a panel, and when nothing was
compared at all (`bench/golden_test.py`, part of `make test-bench`, tests
the gate itself).
`bench/run.py` generates the simulated panels with fixed seeds from
`bench/cases.json` the first time a `make bench*` target needs them, so a
fresh clone can write its own goldens. `bench/wide_panel.py
data/bench/wide.vcf` writes `wide`, whose 400,000 haplotypes on 0.3 Mb are
scanned on teams of threads on 36 or more cores. `chr10` and the genome are the
chicken data (see "Real data" below). `make golden GOLDEN=chr10` restricts
any of these targets to one case.

A golden records what houki produces, which is not necessarily what is
correct. When a change is meant to move the output, rewrite the goldens in
the same commit and explain the difference.

### A change of rounding

Some changes keep every value and still move printed digits. An integral
is a simple fraction of whole base pairs, so about one printed integral in
a thousand lies exactly halfway between two six-decimal values, and a
change in how it is summed or rounded can print the other neighbour there.
Every gate above fails on that, as it must: six printed decimals leave no
room between "the same text" and "one unit apart".

`make golden-units` is the gate for such a change. It is run before the
goldens are rewritten and passes only where

- the loci, the headers and every whole number are the same (a `crit` flag,
  a count or a rank that moved fails),
- a cell in a column of integrals (iHH, sL, iES and their left and right
  parts) differs by at most one unit of its last decimal,
- and every other cell is the same text.

It prints how many cells of each column moved. A score lies halfway only
by chance, about once in a million loci, so a score that moved fails
first. Work the cell out, and when it is explained, name its column:

```sh
make golden-units                         # integrals only
make golden-units ALSO=ihs,xpnsl          # and these columns, by one unit or
                                          # in the sign of a printed zero
make golden-units ALSO=norm_ihs,peak_pos  # a peak may then name another locus
                                          # whose score prints within one unit
```

A named column may move in at most one row in 100,000 (and in three),
since a value that is off by a billionth already moves a score in a
thousand. `FREELY=freq` lifts that limit for a column. It is meant for a
change in how numbers are printed, which moves every column of simple
fractions.

In the files of unphased iHS and nSL the columns `ihh1` and `ihh0` hold
the scores of the two homozygous classes. A column with an integral's name
that holds a negative value is treated as a score for that reason.

The gate says that nothing moved by more than rounding. It cannot say that
the values are right, since a value that is wrong by less than a printed
unit moves cells by one unit too. That is what the brute forces are for,
which count in exact fractions and which the scan has to equal bit for bit
(`make check`). A change of rounding needs both, then `make golden-write`
and `make golden-commit` in the same commit, with the counts in its
message. `bench/goldencmp.py --units OLD NEW` compares any two files in the
same way.

## Counting the work

Wall time cannot separate a cheaper scan from a quieter machine, and it
says nothing about how much of the work was redundant. A `counters` build
counts the work itself and prints it alongside `--timing`.

```sh
cargo build --release --features counters
./target/release/houki --ihs panel.vcf --out /dev/null --threads 1 --timing
COUNTERS pbwt_updates=300244 core_site_evals=10308408 families_walked=12031883 core_reads=895297
```

- `pbwt_updates` counts column updates, one per site per direction per
  chunk. At one thread on one chromosome, this is exactly twice the site
  count. The excess at more threads is overlap scanned again by another
  chunk.
- `core_site_evals` counts the (core, site) pairs whose EHH was evaluated.
- `families_walked` counts iterations of the block-sum loop, summed over
  those pairs.
- `core_reads` counts the times an integrator was given a core's pairs.
  Where the engine sums the integrals, that is at the core's first site
  and where a curve ends.

The counts are exact and the same on every machine, so `make bench-work`
uses them as the gate for a refactor. It counts iHS alone and then the four
sets of statistics of the goldens (see "Golden outputs"). The counters do not
cover H12's windows. The feature is off by default and costs the default
build nothing.

## Is this change faster?

`bench/run.py` measures how fast houki is against a fixed baseline.
`bench/quick.py` answers the question asked of every optimisation, which is
whether one binary is faster than another, on a shared machine where runs
spread by 10%.

```sh
git worktree add /tmp/old <commit>       # the binary to compare against,
(cd /tmp/old && cargo build --release)   # built from its own commit
cp /tmp/old/target/release/houki out/bin.old
# ...change, rebuild...
bench/quick.py out/bin.old target/release/houki
```

Build the reference from its own commit instead of copying
`target/release` during an experiment.

`bench/quick.py` runs both binaries in pairs, interleaved, on three cases.
`dense` at 1 thread measures the cost per site, `cohort` at 88 threads the
overlap and scheduling, and `real_mix` at 88 threads five chicken
chromosomes with duplicate positions and chromosome boundaries. It times
the scan phase from `--timing` instead of the wall time, pins
single-threaded runs with `taskset`, and compares every run's output byte
for byte with the other binary and with `out/golden/`.

A change is reported only when the bootstrap 95% confidence interval of
the paired ratio excludes 1.0 **and** the median gain is at least 2%.
Anything else counts as no effect. `make test-bench`, part of `make
check`, tests this decision rule.

Where the code lands in the binary moves single-thread cycles even when
the instruction count is unchanged. A refactor of the scan is therefore
judged by pinned instructions first and cycles second.

| Measure | Bound |
|---|---|
| instructions, pinned, one thread | at most +0.3% |
| cycles (`bench/grid.py cycles`) | at most +1.5% |

Instructions are counted with `perf stat -e instructions:u`. If they rise
past the bound, the change costs work, and `perf annotate` shows where. If
cycles rise past theirs, annotate the phase that moved, even when the
instructions are equal. A change within both bounds is accepted, and any
cycle difference is recorded with the gate as layout.

The bounds come from an A/A control on houki 0.1.0 with chicken iHS and
XP-EHH, in which one commit was built with functions aligned to 32 and 128
bytes and with aligned loops. Instructions agreed to 1e-7 across those
builds. Cycles moved by up to 0.75%, in the same direction for every
statistic, and every build's five runs had a range of their own. Neither a
common sign across statistics nor disjoint ranges can therefore tell a
real change from layout.

Compare instruction counts only between builds with the same flags. On
x86-64 every build starts its loops at multiples of 64 bytes
(`.cargo/config.toml`), so that no short loop ends across a cache line:
the scan by groups of haplotypes has loops of about 34 bytes, and a build
that happened to put them across a line scanned 1,000,000 haplotypes an
eighth slower. `make check` reads the binary to see that the loops are
where they should be (`scripts/check_layout.py`), and so do CI and the
release workflow. The alignment costs 0.7–1.5% more instructions, for the
padding, and a build still moves cycles by about 0.5% with its layout. A
build with `RUSTFLAGS=" "`, in its own `--target-dir`, leaves the loops
where they fall and gives a second layout sample when the changed phase
itself moved.

For other statistics, panels, thread counts or team sizes, `bench/grid.py`
runs any binaries over a grid of them, round-robin. It reports each
setting's median and range, its speedup against one thread, and a verdict,
where a difference within 3% or with overlapping ranges counts as none.
`bench/grid.py cycles` compares pinned one-thread cycles (`perf stat -e
cycles:u`), the measure for a refactor of the scan.

```sh
bench/grid.py run --out teams --bin old=out/bin.old --bin new=target/release/houki \
  --sets m1-1,chicken --stats ihs,xp,ihh12 --threads 1,22,44 --repeats 10
bench/grid.py report teams
bench/grid.py cycles --out step2 --bin old=out/bin.old --bin new=target/release/houki
```

### Waiting for a quiet machine

`bench/run.py` and `bench/quick.py` both start by checking the 1-minute
load average every 15 s (`bench/machine.py`). They begin measuring only
when it is below `--max-load` (8), and give up after `--wait-load`
(600 s). **A benchmark that prints nothing for minutes is waiting, not
stuck.** `--force` measures anyway.

Two benchmarks in a row usually wait, because the many-thread cases keep
the load high for minutes.

Every bench script also starts each timed run only once earlier output is
on disk (`sync`, `flush_disk` in `bench/machine.py`). A run that writes
gigabytes to hard drives while the output of the run before it is still
being written takes about twice as long.

## Benchmarks

The repeat counts keep each target within its time budget while still
giving the minimum enough runs to be stable. `bench` takes under a second,
`bench-standard` about 90 s and `bench-large` about 10 min. `make baseline`
raises every case to at least seven repeats (about 21 min). A baseline is
recorded once, and every later comparison is measured against its minimum
and its spread.

```sh
make bench            # fast tier, seconds
make bench-standard   # + 10 Mb and 100 Mb panels, minutes
make bench-large      # + 2,000 and 10,000 haplotypes, 2.1M loci
make bench-real VCF=x.vcf.gz   # a real panel of your own
make baseline         # adopt standard tier as bench/baseline.json
```

```sh
make bench-work       # work counters against bench/work.json; any machine
```

Results are compared with `bench/baseline.json`. A case fails when wall
time rises by more than 10% or thread scaling worsens by more than 15%.
Update the baseline only for intended changes, and say why in the commit.

Peak memory varies by several percent between runs of the same binary.
Peak RSS is therefore checked on the **minimum** across repeats, like wall
time. It fails only when the increase is also larger than the spread
between the best and the worst repeat that the baseline recorded for that
case (`maxrss_mib_worst`).

### What is comparable between machines

Wall time and peak RSS depend on the machine, so `baseline.json` is only
meaningful on the same hardware. `compare.py` notices a different
processor model or core count, prints the differences and does not fail.

The work counters do not depend on the machine. They are a deterministic
function of the panel, the thread count and the parameters, so
`bench/work.json` is committed and checked for exact equality on any
machine.

```
tiny   t=1  pbwt_updates=5470     core_site_evals=105852    families_walked=110435
tiny   t=4  pbwt_updates=10438    core_site_evals=105852    families_walked=110435
```

EHH work does not depend on the thread count. Each reported core belongs
to exactly one chunk, and overlap sites get no core work, so only
`pbwt_updates` grows with threads. This is why the output is byte-identical
at any thread count, and `make test-counters` checks it.

This makes the gate for a refactor. When the output is byte-identical
(`make golden`) and the work exactly equal (`make bench-work`), only the
timing remains to be judged.

The panels come from `bench/cases.json` with fixed seeds and are cached in
`data/bench/`.

| Tier | Cases |
|---|---|
| `fast` | 40 haplotypes, 2 Mb |
| `standard` | 100 haplotypes, 10 Mb and 100 Mb |
| `large` | 2,000 and 10,000 haplotypes, 2.1M loci |
| `real` | the VCF given to `make bench-real` |

Cohort size and marker count have separate cases, because a change can
help one and hurt the other.

Each case records the minimum wall time, the peak RSS (minimum and worst
over the repeats), and the `--timing` phases, which are not checked.

```
TIMING load=0.0016 scan=0.0317 write=0.0009 total=0.0342
```

The rows are formatted and written during the scan, so `scan` includes
them, and `write` is only the closing of the files.

## Refreshing the benchmarks and the docs

The other tools' versions are pinned in one file, `bench/tools.json`. It
holds selscan's tag, hapbin's commit and rehh's CRAN version. `flake.nix`
reads hapbin and rehh from it, and `make tools` builds selscan into
`vendor/selscan-<version>`, with `vendor/selscan` pointing at it. Every
bench script takes selscan's path and every version from there
(`bench/pins.py`), and each result records the version that actually ran,
as reported by the tool itself. houki's version label adds a fingerprint of
its output on the committed fixture, so its timings are measured again
whenever its output changes. To time again a change that makes houki
faster without changing its output, set `houki.timing` in
`bench/tools.json` to a new value, such as the date of the change.

`make refresh` runs everything the docs report again, in stages that can
resume (`bench/refresh.py --help`). The stages are the selscan and rehh
fixtures,
`make test`, the real-data comparison of every statistic
(`bench/compat.py`), the tool comparison (`bench/tools.py`), the simulated
panels (`bench/headtohead.py`), the cases of `bench/scenarios.py`, load and
scan apart (`bench/phases.py`), the 1M-haplotype panel, the
chromosome-scale panels, houki alone on the chicken genome, houki per
statistic set, the one-command reproduction, the figures and the docs. Timed jobs wait for a
quiet machine and run one at a time. Results are kept per tool and
version, so a stage skips every job that already has a record for the
versions that would run. A full run takes hours, with selscan on the 1M
panel the longest job, so run it detached.

The measured numbers in `README.md` and `docs/` sit between
`<!-- gen:NAME -->` and `<!-- /gen:NAME -->` markers. `bench/docgen.py
collect` gathers them from `bench/results/` into the committed
`docs/data/results.json`, and `make docs` rewrites the blocks from that
file. Edit the text around a block, never inside it. `make check` and CI
run `bench/docgen.py check`, which fails when a block and `results.json`
disagree.

`bench/comparisons.json` lists every case the docs compare tools on, and
the tools each case has figures for. `collect` writes it. When a tool of
the list has no record for a case, `collect` stops and names what is
missing, so a tool or a case does not leave the docs because a run failed
or a stage was left out. Run the missing jobs, or pass `--drop` to take
them out on purpose. The list then loses those lines, and its diff shows
it. `check` fails when the list and `results.json` disagree.

### The chromosome-scale panels

Stage `large` times houki on panels of 1,000,000 haplotypes. When selscan
is among the tools being refreshed, it also runs selscan on the 250 Mb
panel at 44 threads, which takes about 4.5 hours. `bench/scale_sim.py`
makes the panels with msprime, using the model of the 1M panel, and they
are not committed. This makes the 250 Mb chromosome, 74 GB of bgzip, in
about an hour.

```sh
.venv/bin/python -I bench/scale_sim.py --sizes 1000000 --length 250 --jobs 32
```

This makes the 22 autosomes at their GRCh38 lengths, one file per
chromosome under `data/bench/scale/genome_m1000000/`, about 0.9 TB and 21
million rows in total. Expect it to take half a day and to keep the
machine busy. An interrupted run resumes at the first missing chromosome.

```sh
setsid nohup .venv/bin/python -I bench/scale_sim.py --genome --sizes 1000000 \
    --jobs 32 --parallel 4 > bench/results/large/sim_genome.log 2>&1 &
```

The stage skips a missing panel and keeps one record per file, so the
genome's 22 runs resume too. The docs show the genome once every
chromosome has a record. houki holds one chromosome's panel in memory,
about 45 GB for the longest at 1M haplotypes.

### Another machine, and cold reads

Every published timing comes from one workstation whose file-system cache
holds most files after their first read. `bench/portable.py` measures
houki on any Linux machine, with or without dropping the page cache, and
records the disk the data is on. It needs only the Python standard
library, not nix.

On the other machine, install Rust 1.88 or newer and run `cargo build
--release`. For the ratio to selscan, also install git, make, a C++
compiler and zlib, then run `make tools`. Copy the sets that fit from
`data/bench/`, keeping the same paths below a directory of your choice.
Each set is optional.

| Set | Files | Size | houki's memory |
|---|---|---|---|
| `chicken` | `real.vcf.gz` | 0.2 GB | 1 GiB |
| `vs` | `tools/chicken_chr*/sites.vcf.gz` | 2.4 GB | under 1 GiB |
| `m1-10` | `scale/m1000000_l10_u1.vcf.gz` | 2.9 GB | 2 GiB |
| `m1-30` | `scale/m1000000_l30_u1.vcf.gz` | 8.3 GB | 6 GiB |
| `m1-100` | `scale/m1000000_l100_u1.vcf.gz` | 29.7 GB | ~18 GiB |

Then run it once per disk. Each run's results go to
`bench/results/portable/<label>.json`, which you copy back.

```sh
python3 bench/portable.py run --label nvme --data /path/on/nvme --cold
python3 bench/portable.py run --label hdd  --data /path/on/hdd  --cold
python3 bench/portable.py report bench/results/portable/*.json
```

`--cold` drops the page cache before each job through `sudo`, which asks
for the password, and runs each job again warm right after. The thread
counts default to 1, half and all of the physical cores (`--threads`). A
panel that would need more than 85% of the memory is skipped. At 1M
haplotypes, a one-thread run of `m1-100` takes about an hour, twice per
disk with `--cold`. `--threads 14,28` leaves it out.

On a ZFS machine like the workstation, `drop_caches` may leave ZFS's own
cache (the ARC) full. The script records the ARC's size before and after
each drop and warns when it barely shrank, since those runs are then not
cold.

When more threads gain little on a machine, `python3 bench/portable.py
diagnose --label <label> --data <dir>` adds measurements that separate the
causes, in the same results file. It reads warm only and takes about 30 to
40 minutes on a 24-core desktop. It measures memory copy bandwidth and
independent `gzip -dc` processes at 1 to all cores, `m1-10` at 2 to 16
threads, and the chicken genome at 8, 16 and all cores, three times each.
On an Intel CPU with performance and efficiency cores, it also pins both
sets to each kind of core. `report` prints these below the other jobs.

### A new version of another tool

1. Edit its entry in `bench/tools.json`. For gensel, tidygensel, hapbin or
   rehh, update the hash too (nix reports the right one on the first `nix
   develop`).
2. In `nix develop`, run `make refresh TOOLS=selscan,selscan-classic` (or
   `gensel,tidygensel`, `hapbin`, `rehh`), detached. Only those tools' jobs
   run again, plus houki's where its output has changed. For selscan and
   rehh, the fixtures are regenerated first and `make test` checks houki
   against them. selscan-classic is selscan with `--algorithm classic`. Its
   jobs on the largest panels take hours and run only when the stage is
   named: `make refresh TOOLS=selscan-classic STAGES=classic,figures,docs`.
3. Review what changed: `git diff tests/fixtures` (selscan and rehh), the
   summary at the end of the log in `bench/results/refresh/`, and
   `report.txt` in the new `bench/results/compat/` directory, which says
   whether houki still agrees with selscan on every statistic.
4. Review `git diff README.md docs`. Prose outside the generated blocks
   that describes a result (for example "every value within printing") may
   need a hand edit when a result changes.
5. Commit the pin, the fixtures, `docs/data/results.json`,
   `bench/comparisons.json`, the docs and the figures together.

## Real data

The real panels are public but large, so they are not committed. The
scripts look for them under `data/bench/`, and a target skips any panel
whose data is absent.

- **Chicken**, 49 birds on 33 chromosomes (ENA
  [PRJEB89160](https://www.ebi.ac.uk/ena/browser/view/PRJEB89160)), in
  `real.vcf.gz` and as one file per chromosome in `real_chr/`. The
  goldens, `bench/quick.py`, `bench/compat.py` and `bench/tools.py` use
  it.
- **1000 Genomes, YRI**, in `1kGP/`, used by `bench/compat.py` and
  `bench/tools.py`.

`bench/rsb_rehh.py` compares Rsb with rehh on chr22 (YRI against CEU) and
on chicken chr16 and chr10. It uses the XP inputs that `bench/compat.py`
prepares, so run that first.

To time houki on any other VCF of your own, run

```sh
make bench-real VCF=/data/chr2.phased.vcf.gz
```
