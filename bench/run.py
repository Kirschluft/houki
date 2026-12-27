"""Run the benchmark cases and record runtime, peak memory and phase timings.

Panels are generated on demand from the parameters in cases.json with a fixed
seed, so results are reproducible without committing large VCFs. Generation is
cached: an existing panel of the right name is reused.

Usage:
    python3 bench/run.py --tier fast
    python3 bench/run.py --tier standard --out bench/results/mine.json
    python3 bench/run.py --tier large --case long

Each measurement reports the minimum wall time over the repeats, which is the
most stable estimator on a shared machine, and the maximum RSS over the
repeats. Phase timings come from houki's --timing flag.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import platform
import resource
import shutil
import subprocess
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import machine  # noqa: E402
import pins  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
BIN = ROOT / "target" / "release" / "houki"
PANELS = ROOT / "data" / "bench"
SIMULATE = ROOT / "prototype" / "simulate.py"


def venv_python() -> str:
    cand = ROOT / ".venv" / "bin" / "python"
    return str(cand) if cand.exists() else sys.executable


def ensure_panel(case: dict) -> pathlib.Path | None:
    """Locate or generate a case's panel; None means the case should be skipped.

    A case with 'vcf_env' points at a panel supplied from outside the
    repository -- real data, too large to commit. Absence is not an error: the
    case is skipped so that the rest of the suite still runs.
    """
    if "vcf_env" in case:
        raw = os.environ.get(case["vcf_env"])
        if not raw:
            print(f"  skipped: ${case['vcf_env']} is not set", flush=True)
            return None
        path = pathlib.Path(raw).expanduser()
        if not path.exists():
            print(f"  skipped: {path} does not exist", flush=True)
            return None
        return path

    PANELS.mkdir(parents=True, exist_ok=True)
    target = PANELS / f"{case['name']}.vcf"
    if target.exists() and target.stat().st_size > 0:
        return target

    print(f"  generating {target.name} "
          f"({case['haplotypes']} hap, {case['length']/1e6:.0f} Mb)...",
          flush=True)
    tmpdir = PANELS / f".gen_{case['name']}"
    tmpdir.mkdir(exist_ok=True)
    cmd = [
        venv_python(), str(SIMULATE),
        "--haplotypes", str(case["haplotypes"]),
        "--length", str(float(case["length"])),
        "--which", "sweep",
        "--seed", str(case["seed"]),
        "--outdir", str(tmpdir),
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"panel generation failed for {case['name']}:\n{r.stderr}")
    produced = list(tmpdir.glob("*.vcf"))
    if len(produced) != 1:
        sys.exit(f"expected one VCF from generation, got {produced}")
    produced[0].rename(target)
    shutil.rmtree(tmpdir, ignore_errors=True)
    return target


def measure(cmd: list[str]) -> dict:
    """Run cmd once, returning wall seconds, peak RSS and parsed phase timings."""
    machine.flush_disk()
    t0 = time.monotonic()
    proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    stderr = proc.stderr.read().decode() if proc.stderr else ""
    _, status, usage = os.wait4(proc.pid, 0)
    wall = time.monotonic() - t0
    code = os.waitstatus_to_exitcode(status)
    if code != 0:
        sys.exit(f"command failed ({code}): {' '.join(cmd)}\n{stderr}")

    phases = {}
    for line in stderr.splitlines():
        if line.startswith("TIMING "):
            for field in line[len("TIMING "):].split():
                key, _, value = field.partition("=")
                try:
                    phases[key] = float(value)
                except ValueError:
                    pass
    return {
        "wall": wall,
        "maxrss_mib": usage.ru_maxrss / 1024,
        "user": usage.ru_utime,
        "sys": usage.ru_stime,
        "phases": phases,
    }


def cpu_model() -> str:
    """The processor's model name: what a timing belongs to. Not the host
    name, which says nothing about the hardware and names a machine."""
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", default="fast",
                    choices=("fast", "standard", "large", "real", "all"))
    ap.add_argument("--case", action="append",
                    help="run only these cases, by name")
    ap.add_argument("--out", type=pathlib.Path,
                    help="write results JSON here")
    ap.add_argument("--cases", type=pathlib.Path,
                    default=ROOT / "bench" / "cases.json")
    ap.add_argument("--min-repeats", type=int, default=0,
                    help="raise any case below this many repeats; never lowers "
                         "a case's own count. Used when recording a baseline, "
                         "where a good spread estimate matters more than speed")
    machine.add_arguments(ap)
    args = ap.parse_args()

    if not BIN.exists():
        sys.exit("target/release/houki not found; run: cargo build --release")

    load = machine.wait_for_quiet(args)
    print(f"load average {load:.2f}", flush=True)

    spec = json.loads(args.cases.read_text())
    defaults = spec.get("defaults", {})
    tiers = {"fast": ["fast"],
             "standard": ["fast", "standard"],
             "large": ["fast", "standard", "large"],
             "real": ["real"],
             "all": ["fast", "standard", "large", "real"]}[args.tier]

    selected = [c for c in spec["cases"] if c["tier"] in tiers]
    if args.case:
        selected = [c for c in selected if c["name"] in set(args.case)]
    if not selected:
        sys.exit("no cases selected")

    results = {
        "meta": {
            "tier": args.tier,
            "cpu": cpu_model(),
            "cpus": os.cpu_count(),
            "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "git": subprocess.run(
                ["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
                capture_output=True, text=True).stdout.strip() or "unknown",
            # houki's version label (bench/pins.py): `make refresh` records
            # the baseline again when it differs from the binary's.
            "houki": pins.run_version("houki"),
        },
        "cases": {},
    }

    for case in selected:
        print(f"[{case['tier']}] {case['name']}", flush=True)
        panel = ensure_panel(case)
        if panel is None:
            continue
        repeats = max(case.get("repeats", defaults.get("repeats", 3)),
                      args.min_repeats)
        entry = {"panel_bytes": panel.stat().st_size, "threads": {}}

        for threads in case["threads"]:
            cmd = [
                str(BIN),
                "--ihs",
                str(panel),
                "--no-norm",
                "--out", os.devnull,
                "--maf", str(case.get("maf", defaults.get("maf", 0.05))),
                "--cutoff", str(case.get("cutoff", defaults.get("cutoff", 0.05))),
                "--max-extend", str(case["max_extend"]),
                "--threads", str(threads),
                "--timing",
            ]
            runs = [measure(cmd) for _ in range(repeats)]
            best = min(runs, key=lambda r: r["wall"])
            # Minimum of both, for the same reason: it is the run least
            # contaminated by whatever else the machine was doing. Peak RSS
            # looked deterministic but is not -- thread stacks and allocator
            # arenas depend on how the workers overlap, and on dense at 8
            # threads the same binary spans 19.5-25.5 MiB over eight runs
            # (31%). The maximum of that is noise; the minimum is a property
            # of the build. The maximum is kept for information.
            entry["threads"][str(threads)] = {
                "wall": round(min(r["wall"] for r in runs), 4),
                "maxrss_mib": round(min(r["maxrss_mib"] for r in runs), 1),
                "maxrss_mib_worst": round(max(r["maxrss_mib"] for r in runs), 1),
                "repeats": repeats,
                "phases": {k: round(v, 4) for k, v in best["phases"].items()},
            }
            print(f"    threads={threads:<3} "
                  f"wall={entry['threads'][str(threads)]['wall']:8.3f}s  "
                  f"rss={entry['threads'][str(threads)]['maxrss_mib']:8.1f} MiB",
                  flush=True)

        # Thread scaling, relative to the lowest thread count measured.
        counts = sorted(int(t) for t in entry["threads"])
        if len(counts) > 1:
            base = entry["threads"][str(counts[0])]["wall"]
            entry["scaling"] = {
                str(c): round(base / entry["threads"][str(c)]["wall"], 3)
                for c in counts
            }
            print(f"    scaling: {entry['scaling']}", flush=True)

        results["cases"][case["name"]] = entry

    text = json.dumps(results, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text)
        print(f"wrote {args.out}")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
