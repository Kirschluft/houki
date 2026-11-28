"""Work: what each reference statistic costs, machine-independently.

Two measures:

- Instructions (callgrind; repeat to ~1e-5 relative, not exactly): per statistic on the first REPS
  neutral replicates of every (demography, rates, size), one thread, the
  same flags as the runner but `--out /dev/null`. A genome scan is mostly
  neutral sequence, so the null is what a scan pays for. Each panel also
  gets a load baseline, `--ihs --region 1:<end>- --max-extend 1`: every row
  read, parsed and filtered, almost nothing scored. Scan instructions = the
  statistic's run minus that baseline (formatting the output is in the scan,
  as in `--timing`).
- Counters (every replicate, from the runner's chunks): pbwt_updates,
  core_site_evals, families_walked per statistic, and houki's own seconds
  (load-dependent). H12 has no counters yet; its instructions stand in.

Outputs: <root>/work_instructions.csv, <root>/work_counters.csv.
"""

from __future__ import annotations

import csv
import glob
import pathlib
import re
import subprocess
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import run as R
from . import scenarios as S

REPS = 5
LOAD = "load"
LOAD_FLAGS = ["--ihs", "--region", f"1:{S.LENGTH}-", "--max-extend", "1"]


def instructions(valgrind: str, binary: str, flags: list[str], vcf: bytes) -> int:
    cmd = [
        valgrind, "--tool=callgrind", "--callgrind-out-file=/dev/null",
        binary, *flags, "-", "--threads", "1", "--no-norm", "--out", "/dev/null",
    ]
    r = subprocess.run(cmd, input=vcf, capture_output=True)
    m = re.search(rb"Collected : (\d+)", r.stderr)
    if r.returncode != 0 or not m:
        raise RuntimeError(f"{' '.join(cmd)} failed:\n{r.stderr.decode()[-2000:]}")
    return int(m.group(1))


def measure(valgrind: str, binary: str, name: str, rep: int) -> list[dict]:
    sc = S.by_name(name)
    ts = S.simulate(sc, rep)
    vcf = R.vcf_bytes(ts)
    runs = {LOAD: LOAD_FLAGS, **{st: R.STATS[st][0] for st in R.stats_for(sc)}}
    base = {"null": name, "rep": rep, "sites": ts.num_sites}
    return [
        {**base, "stat": st, "instructions": instructions(valgrind, binary, flags, vcf)}
        for st, flags in runs.items()
    ]


def measure_all(valgrind: str, binary: str, root: pathlib.Path, jobs: int, reps: int = REPS) -> pathlib.Path:
    nulls = [sc.name for sc in S.grid() if sc.is_neutral]
    tasks = [(n, r) for n in nulls for r in range(reps)]
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(measure, valgrind, binary, n, r) for n, r in tasks]
        for f in futs:
            rows.extend(f.result())
    load = {(r["null"], r["rep"]): r["instructions"] for r in rows if r["stat"] == LOAD}
    for r in rows:
        r["scan_instructions"] = r["instructions"] - load[(r["null"], r["rep"])] if r["stat"] != LOAD else 0
    out = root / "work_instructions.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return out


def counters_of(root: pathlib.Path, name: str) -> list[dict]:
    stats = R.stats_for(S.by_name(name))
    keys = [f"{st}.{k}" for st in stats for k in (*R.COUNTERS, "seconds")]
    acc: dict[str, list] = {k: [] for k in keys}
    sites = []
    for p in sorted(glob.glob(str(root / "raw" / name / "r*.npz"))):
        with np.load(p) as z:  # reads only the keys asked for
            for k in keys:
                acc[k].append(z[k])
            sites.append(z["sites"])
    s = np.concatenate(sites)
    rows = []
    for st in stats:
        row = {"scenario": name, "stat": st, "reps": len(s), "sites": float(s.mean())}
        for k in (*R.COUNTERS, "seconds"):
            row[k] = float(np.concatenate(acc[f"{st}.{k}"]).mean())
        rows.append(row)
    return rows


def counters_all(root: pathlib.Path, jobs: int) -> pathlib.Path:
    names = [sc.name for sc in S.grid()]
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for part in ex.map(counters_of, [root] * len(names), names):
            rows.extend(part)
    out = root / "work_counters.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return out
