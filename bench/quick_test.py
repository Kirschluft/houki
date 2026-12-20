#!/usr/bin/env python3
"""Tests for bench/quick.py's statistics and verdict.

The A/B comparison decides whether a change is kept, so the decision rule is the part
that must not be wrong. These are pure functions over synthetic paired samples:
no binary is run, so they belong in the fast gate (`make check`).

The empirical check is separate: run on real binaries, the comparison must
report a known difference (LTO on or off) and call a binary against itself
"no effect".

It also checks that the scripts that must run without pandas do.

    python3 -I bench/quick_test.py
"""

import os
import pathlib
import random
import subprocess
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import quick  # noqa: E402

MIN_GAIN = 0.02


def check(name: str, got, want) -> None:
    assert got == want, f"{name}: got {got!r}, want {want!r}"


def close(name: str, got: float, want: float, tol: float = 1e-9) -> None:
    assert abs(got - want) <= tol, f"{name}: got {got!r}, want {want!r}"


def test_median_and_quartiles() -> None:
    close("median odd", quick.median([3.0, 1.0, 2.0]), 2.0)
    close("median even", quick.median([1.0, 2.0, 3.0, 4.0]), 2.5)
    q1, q3 = quick.quartiles([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0])
    close("q1", q1, 2.5)
    close("q3", q3, 6.5)


def test_paired_ratios_are_new_over_old() -> None:
    # Ratio below 1 must mean the new binary is faster, because every verdict
    # downstream reads the sign that way.
    ratios = quick.paired_ratios([2.0, 4.0], [1.0, 1.0])
    check("ratios", ratios, [0.5, 0.25])


def test_bootstrap_ci_is_deterministic() -> None:
    # Two people reading the same numbers must reach the same verdict, so the
    # resampling is seeded. Only repeatability is required: with few distinct
    # ratios the percentiles land on the same values whatever the seed, so a
    # different seed is not required to move them.
    ratios = [0.9, 0.92, 0.88, 0.91, 0.95, 0.89]
    check(
        "same seed",
        quick.bootstrap_ci(ratios, seed=7),
        quick.bootstrap_ci(ratios, seed=7),
    )


def test_bootstrap_ci_brackets_the_median() -> None:
    ratios = [0.90, 0.91, 0.89, 0.92, 0.88, 0.91, 0.90, 0.89]
    lo, hi = quick.bootstrap_ci(ratios, seed=1)
    point = quick.median(ratios)
    assert lo <= point <= hi, f"CI [{lo}, {hi}] excludes the median {point}"
    assert hi < 1.0, f"a 10% speedup must give hi < 1, got {hi}"


def test_a_against_itself_is_no_effect() -> None:
    # The same binary twice: paired times differ only by noise, so the CI must
    # straddle 1.0. This is the comparison's own false-positive check.
    rng = random.Random(11)
    a = [10.0 * (1 + rng.gauss(0, 0.03)) for _ in range(16)]
    b = [10.0 * (1 + rng.gauss(0, 0.03)) for _ in range(16)]
    ratios = quick.paired_ratios(a, b)
    ci = quick.bootstrap_ci(ratios, seed=3)
    check(
        "A vs A",
        quick.verdict(quick.median(ratios), ci, MIN_GAIN),
        "no effect",
    )


def test_clear_speedup_is_reported() -> None:
    rng = random.Random(12)
    a = [10.0 * (1 + rng.gauss(0, 0.02)) for _ in range(16)]
    b = [8.0 * (1 + rng.gauss(0, 0.02)) for _ in range(16)]
    ratios = quick.paired_ratios(a, b)
    ci = quick.bootstrap_ci(ratios, seed=3)
    check("20% faster", quick.verdict(quick.median(ratios), ci, MIN_GAIN), "faster")


def test_clear_slowdown_is_reported() -> None:
    rng = random.Random(13)
    a = [10.0 * (1 + rng.gauss(0, 0.02)) for _ in range(16)]
    b = [12.0 * (1 + rng.gauss(0, 0.02)) for _ in range(16)]
    ratios = quick.paired_ratios(a, b)
    ci = quick.bootstrap_ci(ratios, seed=3)
    check("20% slower", quick.verdict(quick.median(ratios), ci, MIN_GAIN), "slower")


def test_tiny_but_certain_difference_is_no_effect() -> None:
    # A consistent 1% with almost no noise: the CI excludes 1.0, yet the gain
    # is below the threshold. Reporting it would mean chasing changes too small
    # to matter on a machine with 10% spread. Both conditions must hold.
    a = [10.0] * 20
    b = [9.9] * 20
    ratios = quick.paired_ratios(a, b)
    ci = quick.bootstrap_ci(ratios, seed=3)
    assert ci[1] < 1.0, f"a noiseless 1% must exclude 1.0, got {ci}"
    check("1% faster", quick.verdict(quick.median(ratios), ci, MIN_GAIN), "no effect")


def test_large_but_uncertain_difference_is_no_effect() -> None:
    # The mirror case: a big median gain that the noise cannot support.
    ratios = [0.5, 1.6, 0.6, 1.5, 0.55, 1.7, 0.45, 1.4]
    ci = quick.bootstrap_ci(ratios, seed=3)
    assert ci[0] < 1.0 < ci[1], f"CI should straddle 1.0, got {ci}"
    check("noisy", quick.verdict(quick.median(ratios), ci, MIN_GAIN), "no effect")


def test_parse_timing_reads_the_scan_phase() -> None:
    stderr = (
        "houki: 40 haplotypes, 2735 loci after MAF 0.05 on 1 chromosome (0.00s load)\n"
        "TIMING load=0.1334 scan=11.8602 write=0.0866 total=12.0803\n"
        "houki: wrote 149051 loci in 12.08s total (1 thread, 1 chunk)\n"
    )
    phases = quick.parse_timing(stderr)
    close("scan", phases["scan"], 11.8602)
    close("load", phases["load"], 0.1334)


def test_parse_timing_requires_the_line() -> None:
    try:
        quick.parse_timing("houki: wrote 0 loci\n")
    except ValueError:
        return
    raise AssertionError("missing TIMING line was accepted")


def test_the_gates_load_without_pandas() -> None:
    # docgen.py runs in CI and simnull.py on users' machines, both without
    # pandas. docgen.py and refresh.py import compat.py, which uses it.
    here = pathlib.Path(__file__).resolve().parent
    code = ("import sys; sys.modules['pandas'] = None; sys.path[:0] = sys.argv[1:]; "
            "import compat, docgen, goldencmp, quick, refresh, simnull, work")
    r = subprocess.run([sys.executable, "-I", "-c", code, str(here), str(here.parent / "scripts")],
                       # Given a directory, compat.py runs no binary to name one.
                       env={**os.environ, "COMPAT_DIR": os.devnull}, capture_output=True, text=True)
    check("imports without pandas", (r.returncode, r.stderr), (0, ""))


def main() -> int:
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
    print(f"OK: {len(tests)} quick.py tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
