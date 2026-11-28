#!/usr/bin/env python3
"""Load and scan apart, per tool: houki, selscan, hapbin and rehh on iHS.

    bench/phases.py run    [--units chicken_chr10,...] [--threads 1,44] [--wide-44 sim_m1000000]
                           [--repeats 3 --repeat-under 30] [--max-load 8 --wait-load 7200]
    bench/phases.py report

A small standalone measurement beside bench/tools.py: the same prepared
inputs (data/bench/tools/<unit>/) and the same settings, but its own
records (bench/results/phases/phases.json) and outputs, so the comparison
pipeline (runs.json, docgen) is untouched. Each tool's own timers split the
wall time:

  houki    --timing: `TIMING load= scan= write=`; load is decompress, parse,
           filter and pack; scan includes formatting and writing
  selscan  its log's `Input file loaded in X s` (selscan-data.cpp:1359) and
           `Program took Y s`; scan = Y - X, including writing
  hapbin   `Calculations took X ms` (calcnompiselect.hpp:48-58: after the
           haplotypes and the map are loaded, before writing); load is
           wall - X, so it also holds writing and process start and exit.
           Its input is IMPUTE text, already decompressed (the conversion
           from the VCF is not in its time). Also run once on its own binary
           format (`hapbinconv`, timed) for its best-case load.
  rehh     not rerun: data2haplohh (read) and scan_hh (scan) are timed inside
           R by bench/tools.py and taken from runs.json.

Floor: `zcat VCF > /dev/null`, decompression alone, one thread.
Jobs under --repeat-under seconds run --repeats times; the fastest is kept.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
import pins  # noqa: E402
import tools  # noqa: E402

RESULTS = tools.REPO / "bench/results/phases"
OUT = RESULTS / "out"
DB = RESULTS / "phases.json"
UNITS = ["chicken_chr10", "human_chr22", "sim_m100000"]
WIDE_44 = ["sim_m1000000"]


def secs(pat: str, text: str, scale: float = 1.0) -> float:
    m = re.search(pat, text)
    if not m:
        raise RuntimeError(f"no match for {pat!r}")
    return float(m.group(1)) * scale


def houki(unit: str, t: int) -> tuple[list[str], dict, callable]:
    d = tools.WORK / unit
    out = OUT / f"houki.{unit}.t{t}"
    cmd = [tools.HOUKI, "--ihs", str(d / "sites.vcf.gz"), "--no-norm", "--threads", str(t),
           "--out", str(out), "--timing"]

    def split(res, err):
        return {"load": secs(r"TIMING load=([\d.]+)", err), "scan": secs(r"TIMING .*scan=([\d.]+)", err)}
    return cmd, {}, split


def selscan(unit: str, t: int):
    d = tools.WORK / unit
    out = OUT / f"selscan.{unit}.t{t}"
    cmd = [tools.SELSCAN, "--ihs", "--pmap", "--vcf", str(d / "sites.vcf.gz"), "--threads", str(t),
           "--out", str(out)]

    def split(res, err):
        log = Path(f"{out}.ihs.log").read_text()
        load = secs(r"Input file loaded in ([\d.]+) s", log)
        return {"load": load, "scan": secs(r"Program took ([\d.]+) seconds", log) - load}
    return cmd, {}, split


def hapbin(unit: str, t: int, binary: bool = False):
    d = tools.WORK / unit
    hap = RESULTS / "hapbin" / f"{unit}.hapbin" if binary else d / "sites.hap"
    out = OUT / f"hapbin{'-bin' if binary else ''}.{unit}.t{t}.txt"
    cmd = ["ihsbin", "--hap", str(hap), "--map", str(d / "sites.map"), "--out", str(out),
           "--cutoff", "0.05", "--minmaf", "0.05", "--scale", "20000", "--max-extend", "1000000",
           "--binom"]

    def split(res, err):
        scan = secs(r"Calculations took ([\d.]+)ms", res["stdout"], 1e-3)
        return {"load": max(res["wall"] - scan, 0.0), "scan": scan}
    return cmd, {"OMP_NUM_THREADS": str(t)}, split


def timed(cmd, env, timeout):
    """tools.timed, keeping stdout (hapbin prints its timer there)."""
    import subprocess as sp
    p = sp.Popen([tools.TIME, "-v", *cmd], stdout=sp.PIPE, stderr=sp.PIPE, text=True,
                 env={**os.environ, **(env or {})}, start_new_session=True)
    try:
        out, err = p.communicate(timeout=timeout)
    except sp.TimeoutExpired:
        os.killpg(p.pid, 9)
        p.communicate()
        raise tools.Timeout(f"{cmd[0]} stopped after {timeout:.0f} s")
    if p.returncode != 0:
        raise RuntimeError(f"{cmd} failed ({p.returncode}):\n{err[-3000:]}")
    res = tools.parse_time(err)
    res["stdout"] = out
    return res, err


def load_db() -> dict:
    return json.loads(DB.read_text()) if DB.exists() else {"runs": {}}


def save_db(db: dict) -> None:
    tmp = DB.with_suffix(".tmp")
    tmp.write_text(json.dumps(db, indent=1))
    tmp.replace(DB)


def measure(a, db, key: str, cmd, env, split) -> None:
    best = None
    for i in range(a.repeats):
        machine.wait_for_quiet(a)
        res, err = timed(cmd, env, a.timeout or None)
        res.update(split(res, err))
        res.pop("stdout", None)
        if best is None or res["wall"] < best["wall"]:
            best = res
        if res["wall"] >= a.repeat_under:
            break
    best["started"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    best["version"] = pins.run_version(key.split("/")[1].removesuffix("-bin"))
    db["runs"][key] = best
    save_db(db)
    print(f"{key}: wall {best['wall']:.2f} s, load {best['load']:.2f} s, scan {best['scan']:.2f} s",
          flush=True)


def run(a) -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(exist_ok=True)
    (RESULTS / "hapbin").mkdir(exist_ok=True)
    db = load_db()
    cpu = [ln.split(":", 1)[1].strip() for ln in open("/proc/cpuinfo") if ln.startswith("model name")]
    db["machine"] = {"cpu": cpu[0] if cpu else "", "threads": os.cpu_count()}
    jobs = [(u, t) for u in a.units for t in a.threads] + [(u, 44) for u in a.wide_44]
    for unit in dict.fromkeys(u for u, _ in jobs):
        vcf = tools.WORK / unit / "sites.vcf.gz"
        machine.wait_for_quiet(a)
        r = tools.timed_shell(f"zcat {vcf} > /dev/null")
        db["runs"][f"{unit}/zcat/1"] = r
        print(f"{unit}/zcat/1: {r['wall']:.2f} s", flush=True)
        binf = RESULTS / "hapbin" / f"{unit}.hapbin"
        machine.wait_for_quiet(a)
        r = tools.timed_shell(f"hapbinconv --hap {tools.WORK / unit / 'sites.hap'} --out {binf}")
        db["runs"][f"{unit}/hapbinconv/1"] = r
        save_db(db)
        print(f"{unit}/hapbinconv/1: {r['wall']:.2f} s", flush=True)
    for unit, t in jobs:
        for tool, make in (("houki", houki), ("selscan", selscan), ("hapbin", hapbin)):
            try:
                measure(a, db, f"{unit}/{tool}/{t}", *make(unit, t))
            except (RuntimeError, tools.Timeout) as e:
                print(f"{unit}/{tool}/{t}: {e}", flush=True)
        if t == 44:
            try:
                measure(a, db, f"{unit}/hapbin-bin/{t}", *hapbin(unit, t, binary=True))
            except (RuntimeError, tools.Timeout) as e:
                print(f"{unit}/hapbin-bin/{t}: {e}", flush=True)
    print("PHASES DONE", datetime.datetime.now().isoformat(timespec="seconds"), flush=True)


def fmt(v) -> str:
    if v is None:
        return ""
    return (f"{v:,.0f} s" if v >= 100 else f"{v:.1f} s" if v >= 10 else f"{v:.2f} s" if v >= 1
            else f"{v:.3f} s")


def report(a) -> None:
    db = load_db()["runs"]
    rehh = tools.load_db()["runs"]
    keys = sorted({tuple(k.split("/")[::2]) for k in db if k.split("/")[1] in ("houki", "selscan")},
                  key=lambda x: (x[0], int(x[1])))
    print("| Input | Threads | zcat | Tool | Load | Scan | Wall |")
    print("|---|---:|---:|---|---:|---:|---:|")
    for unit, t in keys:
        z = db.get(f"{unit}/zcat/1", {}).get("wall")
        first = True
        for tool in ("houki", "selscan", "hapbin", "hapbin-bin", "rehh"):
            if tool == "rehh":
                vs = rehh.get(f"{unit}/rehh/{t}") or {}
                r = vs[max(vs)] if vs else None
                r = r if r and "read" in r else None
                r = r and {"wall": r["wall"], "load": r["read"], "scan": r["scan"]}
            else:
                r = db.get(f"{unit}/{tool}/{t}")
            if not r:
                continue
            name = {"hapbin-bin": "hapbin (binary input)"}.get(tool, tool)
            print(f"| {unit if first else ''} | {t if first else ''} | {fmt(z) if first else ''} | "
                  f"{name} | {fmt(r['load'])} | {fmt(r['scan'])} | {fmt(r['wall'])} |")
            first = False
    conv = {k.split("/")[0]: v["wall"] for k, v in db.items() if "/hapbinconv/" in k}
    if conv:
        print("\nhapbinconv (IMPUTE text to hapbin's binary): "
              + ", ".join(f"{u} {fmt(w)}" for u, w in conv.items()))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("run", "report"))
    ap.add_argument("--units", type=lambda s: s.split(","), default=UNITS)
    ap.add_argument("--threads", type=lambda s: [int(x) for x in s.split(",")], default=[1, 44])
    ap.add_argument("--wide-44", type=lambda s: [x for x in s.split(",") if x], default=WIDE_44)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--repeat-under", type=float, default=30)
    ap.add_argument("--timeout", type=float, default=10800)
    ap.add_argument("--max-load", type=float, default=8)
    ap.add_argument("--wait-load", type=float, default=7200)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else report(a)


if __name__ == "__main__":
    main()
