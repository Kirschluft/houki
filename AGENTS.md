# houki

**What this is.** A command-line program, in Rust, that reads a VCF of
genotypes and writes tables of haplotype-based selection statistics: iHS,
nSL, XP-EHH, XP-nSL, iHH12, H12 and unphased iHS/nSL/XP, normalised as
`selscan norm` does. It is a faster, PBWT-based reimplementation, checked
line by line against selscan v3.1.0 (`--pmap`) and scikit-allel. The work
is algorithmic (data structures, cache behaviour, threading, numerical
agreement), not biological.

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

- Library in `src/` (`lib.rs` lists the modules). Input in `input/`, the
  scan in `pbwt.rs`, `incremental/`, `integrate/` (one file per
  statistic), `scan/` and `schedule.rs`; then `output.rs`, `post/`
  (normalisation, `houki norm`, windows) and `runlog.rs` (the report).
  `docs/algorithm.md` explains the layers.
- CLI in `src/main.rs`. Its `RECOMMENDED` table must match the table in
  `docs/setup.md`.
- Test support: `src/testutil.rs` (brute forces of every statistic) and
  `tests/common/`.
- Docs: `README.md` and `docs/` (usage, setup, compatibility, benchmarks,
  research, testing, simulation, algorithm), `THIRD_PARTY.md`,
  `CHANGELOG.md`. Measured numbers sit in generated blocks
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
- Defaults stay selscan's. Recommendations go through `--recommended` and
  the report's hints.
- Python dependencies go into `flake.nix`. No heavy crates.
- No extensive optimisation or benchmarking unless something urgent or
  insightful comes up.
- Say **rows** for VCF lines and **loci** for what the scan keeps.

## Workflow

- `nix develop` provides the toolchain, selscan's build dependencies, GNU
  time, heaptrack and bcftools.
- Run `make check` before every commit. It rebuilds `target/release`, so
  while a detached run uses that binary, build in another
  `CARGO_TARGET_DIR`.
- Gates by intent (`docs/testing.md`): `make golden` / `golden-exact` for
  output, `make bench-work` (exact work counters) for refactors,
  `bench/quick.py OLD NEW` for speed. Build reference binaries from their
  own commit, in a worktree.
- Timing: never two timed jobs at once and never compile during timing.
  The bench scripts wait for a quiet machine, so silence for minutes is
  normal. Detach long runs (`setsid nohup`, log to `bench/results/`, end
  with a marker) and wait on a PID, never on `pgrep -f`.
- A rounding change cannot pass a 1e-12 check on six decimals. Compare
  unrounded values, then rewrite the goldens in the same commit.
- A new statistic: rules from the reference's source (file and lines), a
  brute force, the integrator, chunked equal to whole, fixture and
  concordance test, real data, then normalisation, each step its own
  commit.
- Fixtures stay small (gzip, only the columns a test reads).
- selscan comparisons key by position: dedupe first, and check real data,
  since simulated panels have no duplicate positions and one chromosome.
