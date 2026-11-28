"""Compare a benchmark run against the committed baseline and gate on regression.

Exits non-zero if any measured case is slower or uses more memory than the
baseline by more than the allowed margin, or if thread scaling has degraded.
Cases absent from either side are reported but do not fail the comparison, so
adding a case does not require regenerating the baseline first.

Usage:
    python3 bench/compare.py bench/results/run.json
    python3 bench/compare.py bench/results/run.json --baseline bench/baseline.json
    python3 bench/compare.py bench/results/run.json --update
"""

from __future__ import annotations

import argparse
import json
import pathlib
import shutil
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

# Margins. Wall time on a shared machine is noisy, so the runtime margin is
# generous.
#
# Peak RSS was assumed nearly deterministic. It is not: thread stacks and
# allocator arenas depend on how the workers happen to overlap, and on dense at
# 8 threads one binary spanned 19.5-25.5 MiB over eight runs (31%). So the RSS
# margin below is a floor, not the test -- a case is only failed when the
# change also exceeds the spread the baseline itself observed across its
# repeats. That self-calibrates per case and needs no guessed constant; with a
# single repeat there is no spread to observe and the floor applies alone.
WALL_MARGIN = 0.10
RSS_MARGIN = 0.05
SCALING_MARGIN = 0.15


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("results", type=pathlib.Path)
    ap.add_argument("--baseline", type=pathlib.Path,
                    default=ROOT / "bench" / "baseline.json")
    ap.add_argument("--update", action="store_true",
                    help="replace the baseline with these results")
    ap.add_argument("--wall-margin", type=float, default=WALL_MARGIN)
    ap.add_argument("--rss-margin", type=float, default=RSS_MARGIN)
    args = ap.parse_args()

    new = json.loads(args.results.read_text())

    if args.update:
        args.baseline.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(args.results, args.baseline)
        print(f"baseline updated from {args.results}")
        return 0

    if not args.baseline.exists():
        print(f"no baseline at {args.baseline}; "
              f"create one with: python3 bench/compare.py {args.results} --update")
        return 0

    old = json.loads(args.baseline.read_text())
    print(f"baseline {old['meta'].get('git','?')} "
          f"({old['meta'].get('timestamp','?')})  vs  "
          f"current {new['meta'].get('git','?')}")

    # Seconds and MiB are properties of a machine, not of houki. A baseline
    # recorded elsewhere still prints -- the numbers are worth seeing -- but it
    # cannot fail a build, because any difference may be the hardware. Work
    # counters are the portable gate: see bench/work.py.
    gate = True
    om, nm = old.get("meta", {}), new.get("meta", {})
    if (om.get("cpu"), om.get("cpus")) != (nm.get("cpu"), nm.get("cpus")):
        gate = False
        print(
            f"\nNOTE baseline is from {om.get('cpu','?')} "
            f"({om.get('cpus','?')} cpus); this is {nm.get('cpu','?')} "
            f"({nm.get('cpus','?')} cpus).\n"
            "     Differences below are reported but cannot fail: wall time and\n"
            "     RSS are not comparable across machines. Record a baseline here\n"
            "     with --update, or gate on work instead (make bench-work)."
        )
    print()

    failures: list[str] = []
    skipped: list[str] = []

    for name, cur in sorted(new["cases"].items()):
        ref = old["cases"].get(name)
        if ref is None:
            skipped.append(f"{name}: not in baseline")
            continue

        for threads, curm in sorted(cur["threads"].items(), key=lambda kv: int(kv[0])):
            refm = ref["threads"].get(threads)
            if refm is None:
                skipped.append(f"{name} threads={threads}: not in baseline")
                continue

            dw = (curm["wall"] - refm["wall"]) / refm["wall"]
            dr = (curm["maxrss_mib"] - refm["maxrss_mib"]) / max(refm["maxrss_mib"], 1e-9)
            flag = ""
            if dw > args.wall_margin and gate:
                failures.append(
                    f"{name} threads={threads}: wall {refm['wall']:.3f}s -> "
                    f"{curm['wall']:.3f}s ({dw:+.1%})")
                flag += " SLOWER"
            # The baseline's own min-to-worst spread over its repeats, as an
            # estimate of what this case's RSS does when nothing changes.
            spread = (
                refm.get("maxrss_mib_worst", refm["maxrss_mib"]) - refm["maxrss_mib"]
            ) / max(refm["maxrss_mib"], 1e-9)
            if dr > max(args.rss_margin, spread) and gate:
                failures.append(
                    f"{name} threads={threads}: rss {refm['maxrss_mib']:.1f} -> "
                    f"{curm['maxrss_mib']:.1f} MiB ({dr:+.1%}, "
                    f"baseline spread {spread:+.1%})")
                flag += " MORE MEMORY"

            print(f"{name:10s} t={threads:<3} "
                  f"wall {curm['wall']:8.3f}s ({dw:+6.1%})  "
                  f"rss {curm['maxrss_mib']:7.1f} MiB ({dr:+6.1%}){flag}")

            # Phase-level detail, reported for diagnosis rather than gated:
            # a phase can shift between load, scan and write without the total
            # moving, and that is worth seeing.
            for phase, value in sorted(curm.get("phases", {}).items()):
                prev = refm.get("phases", {}).get(phase)
                if prev:
                    d = (value - prev) / max(prev, 1e-9)
                    print(f"           {phase:>12s} {value:8.3f}s ({d:+6.1%})")

        if "scaling" in cur and "scaling" in ref:
            for threads, got in sorted(cur["scaling"].items(), key=lambda kv: int(kv[0])):
                want = ref["scaling"].get(threads)
                if want and want > 1.0 and got < want * (1 - SCALING_MARGIN) and gate:
                    failures.append(
                        f"{name} threads={threads}: scaling {want:.2f}x -> {got:.2f}x")

    print()
    for note in skipped:
        print(f"skipped: {note}")

    if failures:
        print(f"\nREGRESSION: {len(failures)} check(s) failed")
        for f in failures:
            print(f"  - {f}")
        return 1

    print("\nno regression" if gate else "\nreported only: baseline is from another machine")
    return 0


if __name__ == "__main__":
    sys.exit(main())
