# houki

**What this is.** A command-line program, in Rust, that reads a VCF of
genotypes and writes tables of haplotype-based selection statistics: iHS,
nSL, XP-EHH, XP-nSL, Rsb, iHH12, H12 and unphased iHS/nSL/XP, normalised as
`selscan norm` does. It is a PBWT-based reimplementation, checked
line by line against selscan v3.2.0 (`--pmap`), rehh for Rsb, and
scikit-allel, and timed against selscan, gensel, hapbin and rehh. The work is algorithmic (data structures, cache behaviour,
threading, numerical agreement), not biological.

**The data.** Everything is simulated (msprime and SLiM,
`docs/simulation.md`, `prototype/evaluation/`) or public: chicken whole
genomes (ENA PRJEB89160) and the 1000 Genomes high-coverage panel (YRI,
CEU), the latter as a correctness and performance fixture only. No
private or restricted data. Real data lives in `data/bench/` (not
committed): `real.vcf.gz`, `real_chr/`, `1kGP/`.

**State and history.** The latest "Session handoff" in `plans/roadmap.md`
says where things stand and what comes next; `notes/record.md` holds the
decisions and dead ends. Both are on disk only, not in the repository.
Read them before proposing work.

## Map

- Library in `src/` (`lib.rs` lists the modules). `run.rs` drives a run:
  the reads, the passes and what the report says of them. Input in
  `input/`, on the bgzip decoder of `inflate.rs` and `inflate/` and the
  file reading and writing of `textio.rs`. The scan in `pbwt.rs` and
  `pass.rs` (a column step, plain and AVX2), `incremental/` (the pair
  counts, `grouped.rs` for wide panels), `integrate/` (one file per
  statistic), `scan/`, `schedule.rs` (which engine, how many threads) and
  `team.rs` (several threads on one scan). H12 is apart in `garud.rs`.
  Then `output.rs` and `fixed6.rs` (the rows), `post/` (normalisation,
  `houki norm`, windows), `runlog.rs` (the report) and `settings.rs` (the
  settings record, which programs read in place of the log).
  `counters.rs` and `trace.rs` are the work counters behind the features
  of those names. `docs/algorithm.md` explains the layers.
- CLI in `src/main.rs`. Its `RECOMMENDED` table must match the table in
  `docs/setup.md`.
- Test support: `src/testutil.rs` (brute forces of every statistic) and
  `tests/common/`.
- `scripts/simnull.py` builds cutoffs from a simulated null
  (`docs/null.md`). It takes a scan's settings from the settings record.
  Its evaluation is `prototype/evaluation/simnull_eval.py`, that of its
  window cutoffs `prototype/evaluation/winmean_null.py` and, by a window's
  locus count, `prototype/evaluation/count_cutoff.py`, and `make test-eval`
  runs the self-tests of all four.
- Docs: `README.md` and `docs/` (workflow, usage, setup, null,
  compatibility, benchmarks, research, testing, simulation, algorithm),
  `THIRD_PARTY.md`, `CHANGELOG.md`. Measured numbers sit in generated blocks
  (`bench/docgen.py`, `docs/data/results.json`; `make docs` writes them,
  `make check` checks them). Never edit inside a generated block.

## Rules

- Never push, tag, publish or rewrite history unless asked. Releases are
  the user's decision.
- Nothing new goes into the README or `docs/` until it has passed an
  evaluation and the user agrees it ships. Every evaluation is written up
  in `docs/research.md` (numbered tables, 1% FPR headline, findings, not
  recommendations).
- Docs are for people and describe the current state. Plain sentences,
  no history, no "as in selscan" outside `docs/compatibility.md`. Link
  `docs/benchmarks.md` instead of repeating numbers. Cite versions, not
  dates or commit hashes. Keep tables narrow enough not to wrap on GitHub.
- `docs/research.md` is the evidence the other pages link to, and mostly
  agents read it. Keep it exact and complete. Readability passes are for
  the pages people read.
- A program reads a run's settings from `<PREFIX>.settings.json`, never
  from a log.
- Defaults stay selscan's. Recommendations go through `--recommended` and
  the report's hints.
- Python dependencies go into `flake.nix`. No heavy crates.
- No extensive optimisation or benchmarking unless something urgent or
  insightful comes up.
- Say **rows** for VCF lines and **loci** for what the scan keeps.

## Workflow

- A feature is built on its own `dev/<name>` branch in a git worktree
  beside the repository, with `data`, `out`, `vendor` and `bench/results`
  linked in (the goldens are in `out/`), and reaches main as one squash
  commit when the user says so.
- `nix develop` provides the toolchain, selscan's build dependencies, GNU
  time and bcftools.
- Run `make check` before every commit. It rebuilds `target/release`, so
  while a detached run uses that binary, build in another
  `CARGO_TARGET_DIR`.
- Gates by intent (`docs/testing.md`): `make golden` / `golden-exact` for
  output (`golden-units` for a change of rounding), `make bench-work`
  (exact work counters) for refactors, `bench/quick.py OLD NEW` for speed.
  Build reference binaries from their own commit, in a worktree.
- Timing: never two timed jobs at once and never compile during timing.
  The bench scripts wait for a quiet machine, so silence for minutes is
  normal. Detach long runs (`setsid nohup`, log to `bench/results/`, end
  with a marker) and wait on a PID, never on `pgrep -f`.
- A rounding change cannot pass a 1e-12 check on six decimals. Gate it
  with `make golden-units` (only integrals may move, by one unit; name a
  score's column with `ALSO=` once its moved cells are worked out), keep
  the brute forces exact, then rewrite the goldens in the same commit.
- A new statistic: rules from the reference's source (file and lines), a
  brute force, the integrator, chunked equal to whole, fixture and
  concordance test, real data, then normalisation, each step its own
  commit.
- Fixtures stay small (gzip, only the columns a test reads).
- selscan comparisons key by position: dedupe first, and check real data,
  since simulated panels have no duplicate positions and one chromosome.
