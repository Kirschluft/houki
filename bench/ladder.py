#!/usr/bin/env python3
"""Thread ladder: houki's wall time must not rise when threads are added.

    bench/ladder.py run [--label xeon] [--sets m1-10,cohort,dense,chicken]
                        [--threads 1,2,4,8,16,22,44,88] [--repeats 3]
                        [--stat-args "--ihs --nsl"]
    bench/ladder.py check [--label xeon] [--tolerance 0.03]
    bench/ladder.py report [--label xeon]

`run` times `houki --ihs --nsl <set> --no-norm --threads T` (or the
statistics of --stat-args) for every set and
thread count, the counts interleaved within each repeat so that a drift of
the machine does not favour one count. Each run records wall time, user and
system CPU time, peak RSS, page faults and context switches (the child's own
rusage) and houki's load and scan seconds from its log. Results go to
bench/results/ladder/<label>.json after every run; a rerun adds the repeats
still missing. Like the other bench scripts it waits for a quiet machine
(load below --max-load) before each run.

`check` fails (exit 1) where a set's median wall time at more threads exceeds
the median at the next lower count by more than the largest of the two
counts' spreads (max - min of the repeats), --tolerance of the median and
--floor seconds (process and thread start-up on runs of a few tens of ms):
more threads must never be slower. `report` prints the table.

Sets (paths relative to --data, default data/bench):
  m1-10    scale/m1000000_l10_u1.vcf.gz: 1M haplotypes, 10 Mb, bgzip (load-heavy)
  m1-1     quick/m1_l1.vcf.gz: m1-10's first Mb (bcftools view -r 1:1-1000000 -Oz),
           a quick check of the same load
  m100k-10 scale/m100000_l10_u1.vcf.gz: 100,000 haplotypes, 10 Mb, bgzip
  cohort   cohort.vcf: 10,000 haplotypes, 5 Mb, plain text
  dense    dense.vcf: 100 haplotypes, 100 Mb, plain text (scan-heavy)
  chicken  real.vcf.gz: the chicken genome, 98 haplotypes, bgzip
  human22  tools/human_chr22/sites.vcf.gz: 1000 Genomes YRI chr22, bgzip
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
import pins  # noqa: E402
from refresh import houki_phases  # noqa: E402

REPO = pins.REPO
OUT = REPO / "bench/results/ladder"
SETS = {"m1-10": "scale/m1000000_l10_u1.vcf.gz", "m1-1": "quick/m1_l1.vcf.gz",
        "m600k-1": "quick/m600k_l1.vcf.gz",
        "m100k-10": "scale/m100000_l10_u1.vcf.gz", "cohort": "cohort.vcf",
        "dense": "dense.vcf", "chicken": "real.vcf.gz",
        "human22": "tools/human_chr22/sites.vcf.gz"}
FIELDS = ("wall", "user", "sys", "maxrss_mib", "minflt", "majflt", "nvcsw", "nivcsw",
          "load", "scan")


def timed(cmd: list) -> dict:
    """One child's wall time and its own rusage (os.wait4)."""
    machine.flush_disk()
    t0 = time.perf_counter()
    p = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    err = p.stderr.read()
    _, status, ru = os.wait4(p.pid, 0)
    r = {"wall": round(time.perf_counter() - t0, 3), "user": round(ru.ru_utime, 2),
         "sys": round(ru.ru_stime, 2), "maxrss_mib": round(ru.ru_maxrss / 1024, 1),
         "minflt": ru.ru_minflt, "majflt": ru.ru_majflt, "nvcsw": ru.ru_nvcsw,
         "nivcsw": ru.ru_nivcsw, "rc": os.waitstatus_to_exitcode(status)}
    if r["rc"]:
        r["stderr"] = err.decode(errors="replace")[-1500:]
    return r


def ints(s: str) -> list[int]:
    return [int(x) for x in s.split(",") if x]


def run(a) -> int:
    data = Path(a.data).resolve()
    houki = a.houki or pins.houki_bin()
    path = OUT / f"{a.label}.json"
    db = json.loads(path.read_text()) if path.exists() else {}
    db.setdefault("meta", {}).update(label=a.label, host=pins.host(),
                                      houki=pins._first_line([houki, "--version"]),
                                      houki_label=pins.run_version("houki"))
    runs = db.setdefault("runs", {})
    out = REPO / "out/ladder/run"
    out.parent.mkdir(parents=True, exist_ok=True)
    cpus = os.cpu_count() or 1
    threads = [t for t in ints(a.threads) if t <= cpus]
    sets = [s for s in a.sets.split(",") if s]
    for s in sets:
        if s not in SETS:
            sys.exit(f"unknown set {s}; known: {', '.join(SETS)}")
        if not (data / SETS[s]).exists():
            sys.exit(f"{s}: {data / SETS[s]} missing")

    def save():
        OUT.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(db, indent=1))
        tmp.replace(path)

    for rep in range(a.repeats):
        for s in sets:
            for t in threads:
                done = runs.setdefault(s, {}).setdefault(str(t), [])
                if len(done) > rep:
                    continue
                machine.wait_for_quiet(a)
                cmd = [houki, *a.stat_args.split(), data / SETS[s], "--no-norm",
                       "--threads", t, "--out", out]
                r = timed(cmd)
                r.update({k: v for k, v in houki_phases(Path(f"{out}.log")).items()
                          if k in ("load", "scan")})
                r["date"] = datetime.datetime.now().isoformat(timespec="seconds")
                r["loadavg"] = round(os.getloadavg()[0], 2)
                done.append(r)
                save()
                print(f"{s:8} {t:3d} threads, repeat {rep + 1}: wall {r['wall']:8.2f} s "
                      f"(load {r.get('load', 0):.2f}, scan {r.get('scan', 0):.2f}), "
                      f"user {r['user']:.0f} s, sys {r['sys']:.0f} s, "
                      f"faults {r['minflt']:,}, csw {r['nvcsw']:,}/{r['nivcsw']:,}"
                      + (f", rc {r['rc']}" if r["rc"] else ""), flush=True)
    print(f"DONE: {path.relative_to(REPO)}", flush=True)
    return 0


def summary(db: dict) -> dict:
    """Per set and thread count: the median and spread of each field."""
    out = {}
    for s, by_t in db.get("runs", {}).items():
        for t, rs in sorted(by_t.items(), key=lambda kv: int(kv[0])):
            rs = [r for r in rs if not r.get("rc")]
            if not rs:
                continue
            row = {"n": len(rs)}
            for f in FIELDS:
                v = [r[f] for r in rs if f in r]
                if v:
                    row[f] = statistics.median(v)
                    row[f + "_spread"] = max(v) - min(v)
            out.setdefault(s, {})[int(t)] = row
    return out


def report(a) -> int:
    db = json.loads((OUT / f"{a.label}.json").read_text())
    print(f"{db['meta'].get('houki')} on {db['meta'].get('host', {}).get('cpu', '?')}")
    for s, by_t in summary(db).items():
        print(f"\n{s}: median of the repeats (spread of wall time)")
        print(f"{'threads':>7} {'n':>2} {'wall':>9} {'spread':>7} {'load':>8} {'scan':>8} "
              f"{'user':>8} {'sys':>8} {'faults':>12} {'vol. csw':>10} {'invol.':>9} {'RSS MiB':>8}")
        for t, r in by_t.items():
            print(f"{t:7d} {r['n']:2d} {r['wall']:9.2f} {r['wall_spread']:7.2f} "
                  f"{r.get('load', float('nan')):8.2f} {r.get('scan', float('nan')):8.2f} "
                  f"{r['user']:8.1f} {r['sys']:8.1f} {r['minflt']:12,.0f} {r['nvcsw']:10,.0f} "
                  f"{r['nivcsw']:9,.0f} {r['maxrss_mib']:8.0f}")
    return 0


def check(a) -> int:
    db = json.loads((OUT / f"{a.label}.json").read_text())
    bad = []
    for s, by_t in summary(db).items():
        ts = sorted(by_t)
        for lo, hi in zip(ts, ts[1:]):
            a_, b_ = by_t[lo], by_t[hi]
            allow = max(a_["wall_spread"], b_["wall_spread"], a.tolerance * a_["wall"], a.floor)
            if b_["wall"] > a_["wall"] + allow:
                bad.append(f"{s}: {hi} threads {b_['wall']:.3f} s > {lo} threads "
                           f"{a_['wall']:.3f} s (+{b_['wall'] - a_['wall']:.3f} s, allowed {allow:.3f} s)")
    for line in bad:
        print("RISE " + line)
    print("ladder ok: wall time never rises with threads" if not bad else
          f"{len(bad)} rise(s): more threads were slower")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--label", default="xeon")
    r.add_argument("--data", default=str(REPO / "data/bench"))
    r.add_argument("--houki")
    r.add_argument("--sets", default="m1-10,cohort,dense,chicken")
    r.add_argument("--threads", default="1,2,4,8,16,22,44,88")
    r.add_argument("--repeats", type=int, default=3)
    r.add_argument("--stat-args", default="--ihs --nsl",
                   help="the statistics and their options (e.g. --ihh12)")
    machine.add_arguments(r)
    for name in ("check", "report"):
        p = sub.add_parser(name)
        p.add_argument("--label", default="xeon")
        if name == "check":
            p.add_argument("--tolerance", type=float, default=0.03)
            p.add_argument("--floor", type=float, default=0.02)
    a = ap.parse_args()
    return {"run": run, "check": check, "report": report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
