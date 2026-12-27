#!/usr/bin/env python3
"""Scaling benchmark on the panels from bench/scale_sim.py: the crossed
sites x M grid (results: docs/benchmarks.md, "One million haplotypes").

Cells are m<M>_l<Mb>_u<scale>: the M axis at l10_u1, a length axis (rho
fixed) and a density axis (L fixed). The two site axes separate the cost
model's two terms, `c1.M` and `c2.rho.D(M)`, at each M.

Phases, in the order they are run:

  c  work counters, 1 thread, every cell, iHS and nSL separately. Exact, machine-agnostic, no quiet
     machine needed: `pbwt_updates` is n, `core_site_evals` is n.rho.D_eff.
     Needs the counters build (`cargo build --release --features counters
     --target-dir target/counters`).
  a  houki timing, REPEATS repeats, at 1 and 22 threads (and 44 where the
     chromosome is long enough to chunk for it, L >= 30 Mb; at 10 Mb 44 was
     identical to 22 in the M-axis run).
  d  per-statistic houki timing at 1 thread, 2 repeats, to fit the model's
     constants against the phase c counters (phase a's pass is shared).
  b  selscan at 1 thread on a 1 Mb slice, no repeats, with houki on the same
     slice for the ratio. Density axis only, M <= 100k (the 1M slice took
     28.6 min at mu x1).

One timed job at a time, GNU time -v for wall, CPU and peak RSS. Results
append to <out>/scale.json (phases a, b) and <out>/scale_work.json (phase c)
after every run, so an interrupted run resumes.

    .venv/bin/python -I bench/scale_run.py --phase c
    .venv/bin/python -I bench/scale_run.py --phase ab [--repeats 3]
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import subprocess
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

import machine  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parent.parent
HOUKI = str(REPO / "target/release/houki")
COUNTERS_BIN = str(REPO / "target/counters/release/houki")
SELSCAN = str(REPO / "vendor/selscan/src/selscan")
GTIME = "/usr/bin/time"
SLICE_BP = 1_000_000
SIZES = (10_000, 100_000, 1_000_000)


def fmt(x: float) -> str:
    return f"{x:g}"


def cell(m: int, length_mb: float, mu_scale: float) -> str:
    return f"m{m}_l{fmt(length_mb)}_u{fmt(mu_scale)}"


# The grid: (M, L in Mb, mu scale). 1M x 100 Mb is deliberately absent
# (~4.5 h to write, ~23 GB retained).
GRID = (
    [(m, 10, 1) for m in SIZES]                                   # M axis
    + [(m, 30, 1) for m in SIZES] + [(m, 100, 1) for m in (10_000, 100_000)]
    + [(m, 10, u) for u in (0.5, 2, 4) for m in SIZES]            # density axis
)
# selscan on 1 Mb slices: density axis only, M <= 100k.
SELSCAN_CELLS = [(10_000, 10, u) for u in (0.5, 1, 2, 4)] + [(100_000, 10, u) for u in (1, 4)]


def threads_for(length_mb: float) -> tuple[int, ...]:
    """44 only where the chromosome gives enough chunks to use it."""
    return (1, 22, 44) if length_mb >= 30 else (1, 22)


def timed(cmd, log):
    machine.flush_disk()
    r = subprocess.run([GTIME, "-v", *cmd], capture_output=True, text=True)
    err = r.stderr
    log.write(f"\n$ {' '.join(cmd)}\n{err}")
    log.flush()

    def grab(pat, cast=float):
        m = re.search(pat, err)
        return cast(m.group(1)) if m else None

    el = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", err)
    wall = None
    if el:
        parts = [float(p) for p in el.group(1).split(":")]
        wall = parts[0] * 60 + parts[1] if len(parts) == 2 else parts[0] * 3600 + parts[1] * 60 + parts[2]
    t = re.search(r"TIMING load=([\d.]+) scan=([\d.]+) write=([\d.]+) total=([\d.]+)", err)
    c = re.search(r"COUNTERS (.+)", err)
    out = {
        "rc": r.returncode,
        "wall_s": wall,
        "user_s": grab(r"User time \(seconds\): ([\d.]+)"),
        "sys_s": grab(r"System time \(seconds\): ([\d.]+)"),
        "maxrss_mib": round(grab(r"Maximum resident set size \(kbytes\): (\d+)") / 1024, 1),
        "stages": dict(zip(("load", "scan", "write", "total"), map(float, t.groups()))) if t else None,
    }
    if c:
        out["counters"] = {k: int(v) for k, _, v in (f.partition("=") for f in c.group(1).split())}
    return out


def slice_vcf(src: pathlib.Path, dst: pathlib.Path, log) -> pathlib.Path:
    """The first SLICE_BP of a panel, bgzipped, for the selscan ladder."""
    if dst.exists():
        return dst
    tmp = dst.with_suffix(".tmp.gz")
    cmd = f"bcftools view -r 1:1-{SLICE_BP} -Oz -o {tmp} --threads 8 {src}"
    log.write(f"\n$ {cmd}\n")
    log.flush()
    if subprocess.run(["bash", "-c", f"bcftools index -f -t {src} 2>/dev/null; {cmd}"]).returncode != 0:
        raise SystemExit(f"slicing {src} failed")
    tmp.rename(dst)
    return dst


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--phase", default="ab", help="any of c (counters), a (houki), d (per-statistic houki), b (selscan)")
    ap.add_argument("--cells", nargs="*", help="limit to these cell names")
    ap.add_argument("--panels", type=pathlib.Path, default=REPO / "data/bench/scale")
    ap.add_argument("--out", type=pathlib.Path, default=REPO / "bench/results/scale")
    ap.add_argument("--max-load", type=float, default=8.0)
    ap.add_argument("--wait-load", type=float, default=1800.0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--threads", type=int, nargs="*",
                    help="phase a: these thread counts instead of each cell's default")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    log = open(a.out / "scale.log", "a")
    log.write(f"\n===== {time.strftime('%F %T')} phase={a.phase} repeats={a.repeats}\n")

    grid = [g for g in GRID if not a.cells or cell(*g) in a.cells]
    missing = [cell(*g) for g in grid if not (a.panels / f"{cell(*g)}.vcf.gz").exists()]
    if missing:
        print(f"panels not generated, skipped: {' '.join(missing)}", flush=True)
    grid = [g for g in grid if cell(*g) not in missing]

    if "c" in a.phase:
        wpath = a.out / "scale_work.json"
        work = json.loads(wpath.read_text()) if wpath.exists() else {}
        # One statistic per run: iHS carries the decay term, nSL does not
        # (its curves end at a fixed site count), so the model's control
        # only reads if the two are not summed in one shared pass.
        for stat in ("ihs", "nsl"):
            for m, length_mb, u in grid:
                name = cell(m, length_mb, u)
                key = f"{stat}/{name}"
                if key in work:
                    continue
                work[key] = timed([COUNTERS_BIN, f"--{stat}", "--threads", "1", "--timing",
                                   "--no-norm", str(a.panels / f"{name}.vcf.gz"),
                                   "--out", str(a.out / f"w_{stat}_{name}")], log)
                print(f"counters {key}", work[key].get("counters"), flush=True)
                wpath.write_text(json.dumps(work, indent=1))

    jpath = a.out / "scale.json"
    res = json.loads(jpath.read_text()) if jpath.exists() else {}

    # Phase c is untimed; the rest must not share the machine.
    if set(a.phase) & {"a", "b", "d"}:
        load = machine.wait_for_quiet(a)
        log.write(f"load average at start: {load:.2f}\n")

    if "a" in a.phase:
        for m, length_mb, u in grid:
            name = cell(m, length_mb, u)
            vcf = a.panels / f"{name}.vcf.gz"
            for t in a.threads or threads_for(length_mb):
                for i in range(a.repeats):
                    key = f"houki/{name}/t{t}/{i}"
                    if key in res:
                        continue
                    res[key] = timed([HOUKI, "--ihs", "--nsl", "--threads", str(t), "--timing",
                                      str(vcf), "--out", str(a.out / f"h_{name}_t{t}")], log)
                    print(key, res[key], flush=True)
                    jpath.write_text(json.dumps(res, indent=1))

    if "d" in a.phase:
        # Per-statistic 1-thread timing, for the model fit: phase a's shared
        # iHS+nSL pass cannot be split after the fact, and the counters are
        # per statistic. Two repeats; the spread at 1 thread is small.
        for stat in ("ihs", "nsl"):
            for m, length_mb, u in grid:
                name = cell(m, length_mb, u)
                for i in range(min(a.repeats, 2)):
                    key = f"houki-{stat}/{name}/t1/{i}"
                    if key in res:
                        continue
                    res[key] = timed([HOUKI, f"--{stat}", "--threads", "1", "--timing",
                                      "--no-norm", str(a.panels / f"{name}.vcf.gz"),
                                      "--out", str(a.out / f"d_{stat}_{name}")], log)
                    print(key, res[key]["stages"], flush=True)
                    jpath.write_text(json.dumps(res, indent=1))

    if "b" in a.phase:
        for m, length_mb, u in SELSCAN_CELLS:
            name = cell(m, length_mb, u)
            if a.cells and name not in a.cells:
                continue
            src = a.panels / f"{name}.vcf.gz"
            if not src.exists():
                continue
            key = f"selscan/{name}slice/t1/0"
            if key in res:
                continue
            sl = slice_vcf(src, a.out / f"s_{name}_1mb.vcf.gz", log)
            res[key] = timed([SELSCAN, "--ihs", "--pmap", "--vcf", str(sl), "--threads", "1",
                              "--maf", "0.05", "--cutoff", "0.05",
                              "--out", str(a.out / f"s_{name}")], log)
            print(key, res[key], flush=True)
            jpath.write_text(json.dumps(res, indent=1))
            # houki on the same slice, same threads, for the ratio.
            key = f"houki/{name}slice/t1/0"
            res[key] = timed([HOUKI, "--ihs", "--threads", "1", "--timing", str(sl),
                              "--out", str(a.out / f"hs_{name}")], log)
            print(key, res[key], flush=True)
            jpath.write_text(json.dumps(res, indent=1))

    print("DONE", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
