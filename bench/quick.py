#!/usr/bin/env python3
"""Quick A/B benchmark: is this change faster, and can we tell?

Three repeats cannot resolve a few percent on a shared 88-thread Xeon where
run-to-run spread reaches 10% (AGENTS.md). This runs two binaries paired and
interleaved over a handful of cases and reports a bootstrap confidence
interval on the paired ratio, so that "no effect" is a real answer rather than
the absence of one.

    make build
    cp target/release/houki out/bin.old      # the binary to compare against
    ...make the change, rebuild...
    bench/quick.py out/bin.old target/release/houki

Reads the scan phase from --timing, not wall time, so load and write costs do
not dilute a change to the scan. The scan phase includes formatting and
writing the rows (streaming output, November 2026); against an older binary
compare totals instead. Byte-compares every run's output, against the
other binary and against out/golden/ when a golden is there: a speedup that
changes the output is not a speedup.

A change is called only when the CI excludes 1.0 *and* the median gain is at
least --min-gain (2% by default). Both conditions, because a noiseless 1% is
not worth chasing on this machine and a noisy 40% is not a measurement.

The decision rule is tested in bench/quick_test.py, which runs in `make check`.
"""

import argparse
import filecmp
import json
import os
import pathlib
import random
import shutil
import statistics
import subprocess
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import houki_cli  # noqa: E402
import machine  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
PANELS = ROOT / "data" / "bench"
GOLDEN = ROOT / "out" / "golden"
WORK = ROOT / "out" / "quick"

# The chromosomes concatenated into the real multi-chromosome case. Small, and
# between them they carry duplicate positions and a chromosome boundary, which
# is where the input handling went wrong before 5706fd4 and where no simulated
# panel can reach.
REAL_MIX = ["chr10", "chr16", "chr22", "chr32", "chrZ"]

# name: (panel, max_extend, threads)
#
# Dense at one thread is per-site cost, cohort at
# 88 is overlap and scheduling on a short panel, real_mix is input handling and
# many chromosomes. Each is seconds, so 12 paired runs fit in a coffee break.
CASES = {
    "dense": ("dense.vcf", 1_000_000, 1),
    "cohort": ("cohort.vcf", 1_000_000, 88),
    "real_mix": ("real_mix.vcf", 1_000_000, 88),
}


# -- statistics ---------------------------------------------------------------
#
# Pure functions, tested in bench/quick_test.py.


def median(xs: list[float]) -> float:
    return statistics.median(xs)


def quartiles(xs: list[float]) -> tuple[float, float]:
    """Lower and upper quartile, by the same halving rule as the median."""
    s = sorted(xs)
    half = len(s) // 2
    lower = s[:half]
    upper = s[half + 1 :] if len(s) % 2 else s[half:]
    return statistics.median(lower), statistics.median(upper)


def paired_ratios(old: list[float], new: list[float]) -> list[float]:
    """Per-pair new/old. Below 1.0 means the new binary is faster."""
    assert len(old) == len(new), "unpaired samples"
    return [n / o for o, n in zip(old, new)]


def bootstrap_ci(
    ratios: list[float],
    *,
    resamples: int = 10_000,
    seed: int = 0,
    level: float = 0.95,
) -> tuple[float, float]:
    """Percentile bootstrap CI for the median paired ratio.

    Pairs are resampled, not the two time series separately: the pairing is
    what cancels the drift in machine load that interleaving sets up.
    """
    rng = random.Random(seed)
    n = len(ratios)
    meds = sorted(
        statistics.median([ratios[rng.randrange(n)] for _ in range(n)])
        for _ in range(resamples)
    )
    tail = (1.0 - level) / 2.0
    lo = meds[int(tail * resamples)]
    hi = meds[min(int((1.0 - tail) * resamples), resamples - 1)]
    return lo, hi


def verdict(point: float, ci: tuple[float, float], min_gain: float) -> str:
    """"faster", "slower" or "no effect" for a median ratio and its CI."""
    lo, hi = ci
    if not (hi < 1.0 or lo > 1.0):
        return "no effect"
    gain = 1.0 - point
    if abs(gain) < min_gain:
        return "no effect"
    return "faster" if gain > 0 else "slower"


def parse_timing(stderr: str) -> dict[str, float]:
    """Phase seconds from houki's TIMING line; --timing must be passed."""
    for line in stderr.splitlines():
        if line.startswith("TIMING "):
            out = {}
            for field in line[len("TIMING ") :].split():
                key, _, value = field.partition("=")
                try:
                    out[key] = float(value)
                except ValueError:
                    pass
            if out:
                return out
    raise ValueError("no TIMING line in output; was --timing passed?")


# -- running ------------------------------------------------------------------


def ensure_real_mix() -> pathlib.Path | None:
    """Concatenate the real chromosomes into one panel, cached on disk.

    Returns None when the chicken splits are absent, so the comparison still runs
    its simulated cases on a machine without the real data.
    """
    target = PANELS / "real_mix.vcf"
    if target.exists() and target.stat().st_size > 0:
        return target

    parts = [PANELS / "real_chr" / f"{c}.vcf" for c in REAL_MIX]
    missing = [p for p in parts if not p.exists()]
    if missing:
        return None

    print(f"  building {target.name} from {', '.join(REAL_MIX)}...", flush=True)
    tmp = target.with_suffix(".vcf.partial")
    dups = 0
    with tmp.open("w") as out:
        for i, part in enumerate(parts):
            previous = None
            with part.open() as fh:
                for line in fh:
                    if line.startswith("#"):
                        # One header, from the first chromosome only.
                        if i == 0:
                            out.write(line)
                        continue
                    pos = line.split("\t", 2)[1]
                    if pos == previous:
                        dups += 1
                    previous = pos
                    out.write(line)
    tmp.rename(target)
    print(
        f"  {target.name}: {target.stat().st_size / 1e6:.0f} MB, "
        f"{len(parts)} chromosomes, {dups} duplicated positions",
        flush=True,
    )
    return target


def resolve(name: str) -> tuple[pathlib.Path, int, int] | None:
    panel, max_extend, threads = CASES[name]
    if name == "real_mix":
        path = ensure_real_mix()
        if path is None:
            return None
    else:
        path = PANELS / panel
        if not path.exists():
            return None
    return path, max_extend, threads


def run_once(
    binary: pathlib.Path,
    panel: pathlib.Path,
    out: pathlib.Path,
    max_extend: int,
    threads: int,
    pin_cpu: int | None,
) -> float:
    """One run; returns the scan phase in seconds."""
    cmd = []
    # Pin single-threaded runs: migration between cores costs more than the
    # changes being measured.
    if threads == 1 and pin_cpu is not None:
        cmd += ["taskset", "-c", str(pin_cpu)]
    cmd += [
        str(binary),
        *houki_cli.ihs_flags(binary),
        *houki_cli.vcf_args(binary, panel),
        *houki_cli.no_norm_flags(binary),
        "--out", str(out),
        "--max-extend", str(max_extend),
        "--threads", str(threads),
        "--timing",
    ]
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        sys.exit(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr}")
    return parse_timing(r.stderr)["scan"]


def compare_outputs(name: str, a: pathlib.Path, b: pathlib.Path) -> list[str]:
    """Byte-compare the pair, and each against the golden when there is one."""
    problems = []
    if not filecmp.cmp(a, b, shallow=False):
        problems.append(f"{name}: the two binaries produced different output")
    golden = GOLDEN / f"{name}.ihs.out"
    if golden.exists():
        for label, path in (("old", a), ("new", b)):
            if not filecmp.cmp(golden, path, shallow=False):
                problems.append(f"{name}: {label} differs from {golden}")
    return problems


def measure_case(
    name: str,
    old: pathlib.Path,
    new: pathlib.Path,
    args: argparse.Namespace,
) -> dict | None:
    resolved = resolve(name)
    if resolved is None:
        print(f"{name}: skipped, no panel", flush=True)
        return None
    panel, max_extend, threads = resolved

    out_old = WORK / f"{name}.old.ihs.out"
    out_new = WORK / f"{name}.new.ihs.out"
    pin = args.pin_cpu if shutil.which("taskset") else None
    if threads == 1 and pin is None:
        print(f"  {name}: taskset not found, running unpinned", flush=True)

    print(f"{name}: {threads} thread(s), {args.runs} paired runs", flush=True)
    for _ in range(args.warmup):
        run_once(old, panel, out_old, max_extend, threads, pin)
        run_once(new, panel, out_new, max_extend, threads, pin)

    times: dict[str, list[float]] = {"old": [], "new": []}
    problems: list[str] = []
    for i in range(args.runs):
        # Alternate which binary goes first, so a drift in machine load over
        # the run does not land on one of them.
        order = [("old", old, out_old), ("new", new, out_new)]
        if i % 2:
            order.reverse()
        for label, binary, out in order:
            times[label].append(
                run_once(binary, panel, out, max_extend, threads, pin)
            )
        problems += compare_outputs(name, out_old, out_new)

    ratios = paired_ratios(times["old"], times["new"])
    point = median(ratios)
    ci = bootstrap_ci(ratios, seed=args.seed)
    call = verdict(point, ci, args.min_gain)

    for label in ("old", "new"):
        q1, q3 = quartiles(times[label])
        print(
            f"  {label}: median {median(times[label]):8.4f} s"
            f"  IQR [{q1:.4f}, {q3:.4f}]"
        )
    gain = (1.0 - point) * 100.0
    print(
        f"  ratio new/old {point:.4f}  95% CI [{ci[0]:.4f}, {ci[1]:.4f}]"
        f"  -> {call.upper()}"
        + (f" by {abs(gain):.1f}%" if call != "no effect" else "")
    )
    for p in dict.fromkeys(problems):
        print(f"  OUTPUT MISMATCH {p}", file=sys.stderr)

    return {
        "case": name,
        "threads": threads,
        "runs": args.runs,
        "old_median": median(times["old"]),
        "new_median": median(times["new"]),
        "ratio": point,
        "ci": list(ci),
        "verdict": call,
        "times": times,
        "problems": sorted(set(problems)),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="paired A/B benchmark of two houki binaries"
    )
    ap.add_argument("old", type=pathlib.Path, help="binary to compare against")
    ap.add_argument("new", type=pathlib.Path, help="binary under test")
    ap.add_argument(
        "--cases",
        default="dense,cohort,real_mix",
        help=f"comma-separated; available: {','.join(CASES)}",
    )
    ap.add_argument("--runs", type=int, default=12, help="paired runs per case")
    ap.add_argument("--warmup", type=int, default=1, help="discarded runs per binary")
    ap.add_argument(
        "--min-gain",
        type=float,
        default=0.02,
        help="smallest median gain worth reporting",
    )
    ap.add_argument("--pin-cpu", type=int, default=4, help="core for 1-thread runs")
    ap.add_argument("--seed", type=int, default=0, help="bootstrap seed")
    ap.add_argument("--out", type=pathlib.Path, help="write results as JSON")
    machine.add_arguments(ap)
    a = ap.parse_args()

    for b in (a.old, a.new):
        if not os.access(b, os.X_OK):
            sys.exit(f"not executable: {b}")
    if a.old.resolve() == a.new.resolve():
        print("note: comparing a binary with itself; expect 'no effect'")

    load = machine.wait_for_quiet(a)
    print(f"load average {load:.2f}; scan phase from --timing", flush=True)

    names = [n.strip() for n in a.cases.split(",") if n.strip()]
    for n in names:
        if n not in CASES:
            sys.exit(f"no such case: {n} (have {','.join(CASES)})")

    WORK.mkdir(parents=True, exist_ok=True)
    results = [r for n in names if (r := measure_case(n, a.old, a.new, a)) is not None]
    if not results:
        sys.exit("no case ran")

    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(
            json.dumps(
                {"old": str(a.old), "new": str(a.new), "results": results}, indent=1
            )
            + "\n"
        )
        print(f"wrote {a.out}")

    mismatched = [r["case"] for r in results if r["problems"]]
    if mismatched:
        print(
            f"OUTPUT CHANGED on {', '.join(mismatched)}: the comparison is void",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
