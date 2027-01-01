# houki development tasks.
#
# The fast gates take a few minutes and should pass before every commit:
#     make check
#
# Larger benchmarks take tens of minutes and are run deliberately, after any
# change to the scan, the data layout or the threading policy:
#     make bench-large
#
# See docs/testing.md.

CARGO    ?= cargo
PY       ?= python3
VENV_PY  := $(CURDIR)/.venv/bin/python
BIN      := target/release/houki
# The other tools' versions: bench/tools.json (one pin file).
SELSCAN_VERSION := $(shell $(PY) -c 'import json; print(json.load(open("bench/tools.json"))["selscan"]["version"])')
SELSCAN_TAG     := $(shell $(PY) -c 'import json; print(json.load(open("bench/tools.json"))["selscan"]["tag"])')
SELSCAN_DIR     := vendor/selscan-$(SELSCAN_VERSION)
SELSCAN         := $(SELSCAN_DIR)/src/selscan
RESULTS  := bench/results

.PHONY: all build check check-layout check-fuzz test test-rust test-spin test-oracle test-bench test-eval test-slim eval eval-slim eval-errors eval-cutoffs eval-rmaps fmt fmt-check lint lint-strict \
        test-counters test-trace golden golden-exact golden-units golden-write golden-commit \
        bench bench-work bench-work-write bench-standard bench-large bench-real baseline simgenome \
        panels selscan tools refresh docs docs-check venv hooks clean distclean help

all: build

help:
	@sed -n 's/^## //p' $(MAKEFILE_LIST)

## build          compile the release binary
build:
	$(CARGO) build --release

## check          fmt check, strict lint, the fast test suite and the generated docs (pre-commit gate)
# The evaluation scripts' self-tests run only when prototype/,
# scripts/simnull.py or the sources that define what they read of houki
# changed since they last passed (EVAL_STAMP); `make test` always runs them.
# EVAL_STAMP is defined here: make expands a rule's prerequisites as it reads
# the rule, so a later definition left check without it.
EVAL_STAMP := target/test-eval.stamp
check: fmt-check lint-strict test-rust check-layout test-oracle test-bench $(EVAL_STAMP) docs-check

## test           fast correctness suite: Rust tests, the oracle, the A/B decision rule, the evaluation scripts
test: test-rust test-oracle test-bench test-eval

## test-rust      unit tests, selscan concordance on the fixture, determinism, invariance,
##                in release; the unit tests again in debug (overflow checks)
test-rust:
	$(CARGO) test --release
	$(CARGO) test --lib

## check-layout   the loops of the scan by groups start at multiples of 64 bytes in
##                target/release/houki, as .cargo/config.toml asks (x86-64 only)
check-layout: build
	$(PY) -I scripts/check_layout.py target/release/houki

## test-spin      the unit tests with team members spinning at barriers, as in a run;
##                before a release, on a quiet machine (spinning teams oversubscribe a busy one)
test-spin:
	HOUKI_TEST_SPIN=1 $(CARGO) test --release --lib

## test-oracle    PBWT family identity and incremental pair sums against brute force
test-oracle:
	$(PY) -I prototype/pbwt_ehh_proto.py
	$(PY) -I prototype/incremental_proto.py

## check-fuzz     the fuzz targets still compile against the library (not in check: a
##                second build of houki; CI runs it)
check-fuzz:
	$(CARGO) check --manifest-path fuzz/Cargo.toml

## test-bench     the A/B comparison's decision rule, the golden gate's own checks, the
##                readers of bench/scenarios.py and the list of comparisons the docs
##                keep (no binary is run)
test-bench:
	$(PY) -I bench/quick_test.py
	$(PY) -I bench/golden_test.py
	$(PY) -I bench/scenarios_test.py
	$(PY) -I bench/docgen_test.py

# The scripts also read houki through its help, its settings record and its
# output columns, so a change to the files that define those runs them too.
$(EVAL_STAMP): $(wildcard prototype/*.py prototype/evaluation/*.py prototype/evaluation/*.slim \
                         prototype/evaluation/chicken/*.py prototype/evaluation/chicken/*.slim) \
              scripts/simnull.py src/main.rs src/settings.rs src/output.rs \
              src/post/norm.rs src/post/files.rs src/post/windows.rs
	$(MAKE) test-eval
	@mkdir -p $(dir $@) && touch $@

## test-eval      the evaluation scripts of docs/research.md: scenarios, runner, metrics, work (prototype/evaluation/)
test-eval:
	$(PY) -I prototype/evaluation/test_tables.py
	$(PY) -I prototype/evaluation/test_scenarios.py
	$(PY) -I prototype/evaluation/test_run.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_metrics.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_work.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_errors.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_slim.py
	$(PY) -I prototype/evaluation/chicken/test_e27.py
	$(PY) -I prototype/evaluation/chicken/test_settings_axis.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/chicken/test_minor_count.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/chicken/test_chicken_map.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_shape.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_merge.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_simnull.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_simnull_eval.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_winmean_null.py
	$(PY) -I prototype/evaluation/test_count_cutoff.py
	$(PY) -I prototype/evaluation/test_mapfloor.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_mapscore.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_density.py
	$(PY) -I prototype/evaluation/test_tails.py
	$(PY) -I prototype/evaluation/test_winrank.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_mergecheck.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_maxextend.py
	$(PY) -I prototype/evaluation/test_allelefree.py
	$(PY) -I prototype/evaluation/test_oldsweeps.py
	$(PY) -I prototype/evaluation/test_oldsweeps_real.py
	$(PY) -I prototype/evaluation/test_arrays.py $(CURDIR)/target/release/houki
	$(PY) -I prototype/evaluation/test_arrays_real.py

## eval           docs/research.md 3.1–3.4, msprime: simulate + scan, metrics, work, plot, report
#
# Every replicate is a function of its scenario name and number (seeded), so
# this reproduces bench/results/stats/ from scratch; each stage resumes or
# rewrites its own outputs. Needs the counters build and the devshell
# (valgrind). About 45 min on the Xeon at 64 jobs, most of it `run`.
EVAL_PY = $(VENV_PY) -I prototype/evaluate.py
eval:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(EVAL_PY) run --jobs 64
	$(EVAL_PY) score
	$(EVAL_PY) work
	$(EVAL_PY) plot
	$(EVAL_PY) report

## eval-slim      docs/research.md 3.4–3.5, SLiM: forward runs, scan, metrics (after eval's build)
eval-slim:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(EVAL_PY) slim --jobs 64
	$(EVAL_PY) run --slim --jobs 64
	$(EVAL_PY) score --slim
	$(EVAL_PY) report --slim

## eval-errors    docs/research.md 3.6: error injection on the constant-size panels
eval-errors:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(EVAL_PY) run --errors --jobs 64
	$(EVAL_PY) score --errors
	$(EVAL_PY) report --errors

## eval-cutoffs   docs/research.md 3.7: EHH cutoff sweep on the constant-size panels
eval-cutoffs:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(EVAL_PY) run --cutoffs --jobs 64
	$(EVAL_PY) score --cutoffs
	$(EVAL_PY) report --cutoffs

## eval-rmaps     docs/research.md 3.14: recombination maps (needs data/maps/decode2010/, docs/research.md 2.3)
eval-rmaps:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(EVAL_PY) run --rmaps --neutral-reps 2000 --jobs 64 --root bench/results/p3
	$(VENV_PY) -I prototype/evaluation/recomb.py --root bench/results/p3

## test-slim      the SLiM path with two short forward runs (10-35 s; not in check)
test-slim:
	$(PY) -I prototype/evaluation/test_slim.py --forward

## test-trace     the work-trace build (src/trace.rs); own target dir, as for test-counters
test-trace:
	$(CARGO) test --release --features trace --target-dir target/trace

## test-counters  the counters build; run it when the scan changes
#
# Not part of `check`: switching the feature set invalidates the build cache,
# so running both configurations would rebuild twice on every commit and turn a
# two-second gate into half a minute. `check` still covers the default build's
# side of tests/counters.rs -- that no counters are reported at all. Built in
# target/counters, as bench-work: in target/release it replaced the shipped
# binary with a counting one, which an A/B then measured (+4% instructions).
test-counters:
	$(CARGO) test --release --features counters --target-dir target/counters

fmt:
	$(CARGO) fmt

fmt-check:
	$(CARGO) fmt --check

## lint           report clippy lints without failing; skipped if clippy is absent
lint:
	@if $(CARGO) clippy --version >/dev/null 2>&1; then \
	    $(CARGO) clippy --release --all-targets; \
	else \
	    echo "clippy not installed; skipping (available in the nix devshell)"; \
	fi

## lint-strict    fail on any clippy lint; this is what `check` runs
lint-strict:
	$(CARGO) clippy --release --all-targets -- -D warnings

# Golden outputs. The committed fixtures are checked by `make test`; these
# targets cover the large local panels, which are too big to commit. See the
# header of bench/golden.sh.

## golden         compare the large local panels with out/golden/ (1e-12 relative)
golden: build
	bench/golden.sh check $(GOLDEN)

## golden-exact   the same, byte for byte (the gate for a change meant to keep the output)
golden-exact: build
	bench/golden.sh exact $(GOLDEN)

## golden-units   the same, allowing what a change of rounding moves in the integrals:
##                one unit of the last decimal. ALSO=ihs,norm_ihs allows a few cells
##                of further columns, once they are explained (docs/testing.md)
ALSO ?=
FREELY ?=
golden-units: build
	ALSO=$(ALSO) FREELY=$(FREELY) bench/golden.sh units $(GOLDEN)

## golden-write   adopt current output as the local goldens in out/golden/
golden-write: build
	bench/golden.sh write $(GOLDEN)

## golden-commit  rewrite the committed fixture goldens in tests/fixtures/
golden-commit: build
	bench/golden.sh commit

## bench-work     work counters against bench/work.json; machine-agnostic
#
# Wall time and RSS belong to a machine; the counters do not, so this gate is
# exact and valid anywhere. It is the gate for a refactor.
bench-work:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(PY) -I bench/work.py check

## bench-work-write adopt current counts as bench/work.json
bench-work-write:
	$(CARGO) build --release --features counters --target-dir target/counters
	$(PY) -I bench/work.py write

## bench          fast-tier benchmark, compared against the baseline
bench: build
	@mkdir -p $(RESULTS)
	$(PY) -I bench/run.py --tier fast --out $(RESULTS)/fast.json
	$(PY) -I bench/compare.py $(RESULTS)/fast.json

## bench-standard standard-tier benchmark (~90 s)
bench-standard: build
	@mkdir -p $(RESULTS)
	$(PY) -I bench/run.py --tier standard --out $(RESULTS)/standard.json
	$(PY) -I bench/compare.py $(RESULTS)/standard.json

## bench-large    full benchmark including biobank-scale panels (~10 min)
bench-large: build
	@mkdir -p $(RESULTS)
	$(PY) -I bench/run.py --tier large --out $(RESULTS)/large.json
	$(PY) -I bench/compare.py $(RESULTS)/large.json

## bench-real     benchmark a real panel of your own: make bench-real VCF=path
bench-real: build
	@test -n "$(VCF)" || { echo "usage: make bench-real VCF=path/to/file.vcf.gz"; exit 2; }
	@mkdir -p $(RESULTS)
	HOUKI_WGS_VCF=$(VCF) $(PY) -I bench/run.py --tier real --out $(RESULTS)/real.json
	$(PY) -I bench/compare.py $(RESULTS)/real.json

## baseline       re-record bench/baseline.json over every tier (~21 min)
#
# Every tier, not just standard: --update replaces the baseline wholesale, so
# recording a narrower tier would silently drop the cases it does not run.
baseline: build
	@mkdir -p $(RESULTS)
	$(PY) -I bench/run.py --tier all --min-repeats 7 \
	    --out $(RESULTS)/baseline_new.json
	$(PY) -I bench/compare.py $(RESULTS)/baseline_new.json --update

## panels         the size ladder of docs/simulation.md (small, mid, large); the bench panels come from bench/run.py
panels: venv
	$(VENV_PY) prototype/simulate.py --all

## simgenome      the simulated multi-chromosome design genome for scheduling
simgenome:
	$(PY) prototype/simulate.py --genome data/bench/simgenome.vcf --seed 42
	bgzip -f -@ 16 data/bench/simgenome.vcf

## venv           create .venv with msprime, pyslim, numpy and scikit-allel (in nix develop)
#
# msprime, pyslim, scipy and numpy come from the devshell's Python (pip's numpy
# wheel needs a libstdc++ the nix Python does not see). The venv points at one
# Python store path: when the devshell's Python changes, move .venv away and
# run this again. scikit-allel is not in nixpkgs and
# its PyPI wheel is a py3-none-any without the compiled `allel.opt` modules, so
# it is built from the source distribution against that numpy.
venv:
	@test -x $(VENV_PY) || ( \
	    $(PY) -m venv --system-site-packages .venv && \
	    $(VENV_PY) -m pip install --quiet 'cython<3.3' setuptools setuptools_scm wheel && \
	    $(VENV_PY) -m pip install --quiet --no-cache-dir --no-deps --no-build-isolation \
	        --no-binary :all: scikit-allel==1.3.13 )
	@$(VENV_PY) -c "import msprime, pyslim, numpy, allel, allel.opt.model; \
	    print('msprime', msprime.__version__, '| pyslim', pyslim.__version__, \
	          '| numpy', numpy.__version__, \
	          '| allel', allel.__version__)"

## tools          build the pinned selscan (bench/tools.json) into vendor/selscan-<version> (network once)
#
# vendor/selscan points at the pinned version, for the commands in
# tests/fixtures/README.md. gensel, tidygensel, hapbin and rehh come from the
# flake, which reads the same pin file. selscan is built as its own Makefile
# builds it: NIX_HARDENING_ENABLE is emptied, so the devshell's compiler
# wrapper adds none of nixpkgs' hardening flags (the flake builds gensel and
# tidygensel without them too).
tools: $(SELSCAN)
	@ln -sfn selscan-$(SELSCAN_VERSION) vendor/selscan
selscan: tools
$(SELSCAN):
	@test -d $(SELSCAN_DIR) || \
	    git -c advice.detachedHead=false clone --depth 1 --branch $(SELSCAN_TAG) \
	        https://github.com/szpiech/selscan.git $(SELSCAN_DIR)
	NIX_HARDENING_ENABLE= $(MAKE) -C $(SELSCAN_DIR)/src
	@$(SELSCAN) --version

## refresh        re-run every comparison and benchmark against the pinned tools, then the docs
#
# `make refresh TOOLS=selscan` after a new selscan in bench/tools.json: only
# that tool's jobs (and houki's, where houki's output changed) run again.
# selscan-classic is selscan with `--algorithm classic`, and tidygensel the R
# package around gensel's kernel. Stages resume; STAGES=... picks some
# (bench/refresh.py --help). Hours: run it detached (docs/testing.md).
TOOLS  ?= selscan,selscan-classic,gensel,tidygensel,hapbin,rehh
STAGES ?=
refresh: build tools
	$(PY) -I bench/refresh.py --tools $(TOOLS) $(if $(STAGES),--stages $(STAGES))

## docs           rewrite the generated blocks of README and docs/ from docs/data/results.json
docs:
	$(PY) -I bench/docgen.py write

## docs-check     the generated blocks match docs/data/results.json (in check and CI)
docs-check:
	$(PY) -I bench/docgen.py check
	$(PY) -I scripts/check_doc_links.py

## hooks          install the pre-commit hook that runs the fast gates
hooks:
	@mkdir -p .git/hooks
	@cp scripts/hooks/pre-commit .git/hooks/pre-commit
	@chmod +x .git/hooks/pre-commit
	@echo "installed .git/hooks/pre-commit (bypass once with: git commit --no-verify)"

## clean          remove the build (target/)
#
# Nothing else: bench/results/ holds the only copy of the benchmark records
# and evaluation runs, data/ the downloaded and simulated panels, and out/
# the local goldens. None of them is rebuilt by a command, so no target
# removes them.
clean:
	$(CARGO) clean

## distclean      also remove the venv
distclean: clean
	rm -rf .venv
