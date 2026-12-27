#!/usr/bin/env python3
"""Machine-agnostic regression gate: how much work the scan does.

Wall time and peak RSS belong to a machine, not to houki, so `bench/baseline.json`
can only be compared against itself on the same hardware. The work counters
cannot drift that way: `pbwt_updates`, `core_site_evals`, `families_walked` and
`core_reads` (src/counters.rs) are a deterministic function of the panel, the thread count and the parameters.
The same binary gives the same integers on any machine, so they can be
committed and gated on *exact equality* -- no margin, no noise, no baseline to
re-record when the hardware changes.

That makes this the gate for a refactor: the output stays byte-identical
(`make golden`) and the work stays equal (this), so the only thing left to
argue about is the clock.

Each case runs iHS without normalisation, under the panel's name, and then four
sets of statistics with it, under "<panel> <set>", so that every statistic's
scan is counted: one population (iHS, nSL, iHH12, H12), unphased (iHS, nSL),
two populations (XP-EHH, XP-nSL, Rsb) and the two populations unphased. The two
populations are the first and second halves of the panel's samples. A set that
counts nothing is an error.

The cases use the committed fixtures, so this runs anywhere the repository is
checked out, with no panel generation and no real data. Larger panels are
included when they happen to be on disk.

    make bench-work              compare against bench/work.json
    bench/work.py check          the same
    bench/work.py write          adopt current counts (explain why in the commit)

Needs a counters build, which `make bench-work` produces in its own target
directory so that switching features does not invalidate the default build's
cache.
"""

import argparse
import gzip
import json
import pathlib
import subprocess
import sys
import tempfile


ROOT = pathlib.Path(__file__).resolve().parent.parent
FIXTURES = ROOT / "tests" / "fixtures"
PANELS = ROOT / "data" / "bench"
BASELINE = ROOT / "bench" / "work.json"
DEFAULT_BIN = ROOT / "target" / "counters" / "release" / "houki"

# name: (panel, max_extend, [thread counts])
#
# The fixtures come first and are always present. Thread counts matter because
# chunking changes the work: one thread is the irreducible cost, four shows the
# overlap that threading pays for. Both are small counts on purpose -- the
# numbers must be reproducible on a laptop, not just on an 88-thread Xeon.
CASES = [
    ("tiny", FIXTURES / "tiny.vcf", 200_000, [1, 4]),
    ("twochrom", FIXTURES / "twochrom.vcf", 200_000, [1, 4]),
    ("small", PANELS / "small.vcf", 1_000_000, [1, 4]),
    ("dense", PANELS / "dense.vcf", 1_000_000, [1, 4]),
]


# The statistics run on each panel after iHS alone. "{A}" and "{B}" stand for
# the sample lists of sample_halves. The same sets as in bench/golden.sh.
SETS = {
    "one": ["--ihs", "--nsl", "--ihh12", "--h12"],
    "unph": ["--ihs", "--nsl", "--unphased"],
    "xp": ["--xpehh", "--xpnsl", "--rsb", "--pop", "{A}", "--ref-pop", "{B}"],
    "uxp": ["--xpehh", "--xpnsl", "--rsb", "--unphased", "--pop", "{A}", "--ref-pop", "{B}"],
}


def sample_halves(panel: pathlib.Path, directory: pathlib.Path) -> dict:
    """Write the first half of the VCF's samples (rounded down) and the rest
    to two files in `directory`, and return their paths as "A" and "B"."""
    with panel.open("rb") as fh:
        opener = gzip.open if fh.read(2) == b"\x1f\x8b" else open
    with opener(panel, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                break
        else:
            sys.exit(f"no #CHROM line in {panel}")
    half = len(samples) // 2
    paths = {}
    for pop, names in (("A", samples[:half]), ("B", samples[half:])):
        paths[pop] = directory / f"{panel.name}.{pop}"
        paths[pop].write_text("".join(f"{n}\n" for n in names))
    return paths


def counters(
    binary: pathlib.Path, panel: pathlib.Path, args: list[str], max_extend: int, threads: int
) -> dict:
    cmd = [
        str(binary),
        *args,
        str(panel),
        "--out", "/dev/null",
        "--max-extend", str(max_extend),
        "--threads", str(threads),
        "--timing",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr}")
    for line in r.stderr.splitlines():
        if line.startswith("COUNTERS "):
            return {
                k: int(v)
                for k, _, v in (f.partition("=") for f in line.split()[1:])
            }
    sys.exit(
        f"no COUNTERS line from {binary}.\n"
        "Build it with: cargo build --release --features counters "
        "--target-dir target/counters"
    )


def collect(binary: pathlib.Path) -> dict:
    out: dict[str, dict] = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, panel, max_extend, threads in CASES:
            if not panel.exists():
                print(f"  {name}: skipped, no {panel}")
                continue
            pops = sample_halves(panel, pathlib.Path(tmp))
            runs = [(name, ["--ihs", "--no-norm"])] + [
                (f"{name} {key}", [a.format(**pops) for a in args]) for key, args in SETS.items()
            ]
            for case, args in runs:
                out[case] = {}
                for t in threads:
                    counts = counters(binary, panel, args, max_extend, t)
                    if case != name and not any(counts.values()):
                        sys.exit(f"{case} t={t}: the set counts nothing")
                    out[case][str(t)] = counts
                    print(
                        f"  {case} t={t}: "
                        + " ".join(f"{k}={v}" for k, v in counts.items())
                    )
    if not out:
        sys.exit("no case ran")
    return out


def compare(old: dict, new: dict) -> int:
    failures = []
    for name, cases in sorted(new.items()):
        ref = old.get(name)
        if ref is None:
            print(f"skipped: {name} is not in the baseline")
            continue
        for threads, counts in sorted(cases.items(), key=lambda kv: int(kv[0])):
            want = ref.get(threads)
            if want is None:
                print(f"skipped: {name} t={threads} is not in the baseline")
                continue
            for key, value in counts.items():
                expected = want.get(key)
                if expected is None:
                    print(f"skipped: {name} t={threads} {key} is not in the baseline")
                elif expected != value:
                    d = (value - expected) / max(expected, 1)
                    failures.append(
                        f"{name} t={threads}: {key} {expected} -> {value} ({d:+.2%})"
                    )
            if not failures:
                print(f"  {name} t={threads}: unchanged")

    if failures:
        print(f"\nWORK CHANGED: {len(failures)} counter(s) differ")
        for f in failures:
            print(f"  - {f}")
        print(
            "\nThe scan is doing a different amount of work. For a refactor that\n"
            "is a defect. For an intended change, adopt it with\n"
            "`bench/work.py write` and say in the commit what moved and why."
        )
        return 1
    print("\nwork unchanged")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=("check", "write"), nargs="?", default="check")
    ap.add_argument("--bin", type=pathlib.Path, default=DEFAULT_BIN)
    ap.add_argument("--baseline", type=pathlib.Path, default=BASELINE)
    a = ap.parse_args()

    if not a.bin.exists():
        sys.exit(
            f"no {a.bin}; build it with: cargo build --release "
            "--features counters --target-dir target/counters"
        )

    counts = collect(a.bin)

    if a.command == "write":
        a.baseline.write_text(json.dumps({"cases": counts}, indent=1, sort_keys=True) + "\n")
        print(f"\nwrote {a.baseline}; review the diff before committing")
        return 0

    if not a.baseline.exists():
        print(f"\nno baseline at {a.baseline}; create it with: bench/work.py write")
        return 0

    print()
    return compare(json.loads(a.baseline.read_text())["cases"], counts)


if __name__ == "__main__":
    sys.exit(main())
