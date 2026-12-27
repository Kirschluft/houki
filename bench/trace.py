#!/usr/bin/env python3
"""Collect and read houki's work trace and chunk timeline.

    bench/trace.py collect [--panels dense,mid,chr10] [--held-out]
    bench/trace.py report  [--panels ...]

`collect` builds the trace binary (`--features trace`, target/trace) and runs
it at one thread on each panel, so the per-site histograms are not mixed with
chunk overlap; then it runs the default binary at 88 threads with
`--trace-chunks`, since timings must come from the shipped code. Results go to
bench/results/trace/<panel>.{ihs.trace.tsv,chunks.tsv,log}.

`report` prints, per panel, what the traces say about the scan's work: the
families walked against the splits that could replace them (the incremental engine), the sites at
which a core's EHH moves at all (lazy integration; docs/algorithm.md), how extensions end,
and how busy the workers are.

Not overfitting: panels are DESIGN (look at them while designing a change) or
HELD_OUT (only to judge a finished one). `collect` refuses a held-out panel
unless --held-out is given, and `report` labels every panel with its set.
"""

import argparse
import math
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data/bench"
OUT = ROOT / "bench/results/trace"
TRACE_BIN = ROOT / "target/trace/release/houki"
PLAIN_BIN = ROOT / "target/release/houki"

# name: (vcf, max-extend bp). Fixed before looking at any of them.
DESIGN = {
    "dense": (DATA / "dense.vcf", 1_000_000),
    "mid": (DATA / "mid.vcf", 1_000_000),
    "chr10": (DATA / "real_chr/chr10.vcf", 1_000_000),
    # The scheduling design panel (make simgenome).
    "simgenome": (DATA / "simgenome.vcf.gz", 1_000_000),
}
HELD_OUT = {
    "cohort": (DATA / "cohort.vcf", 1_000_000),
    "long": (DATA / "long.vcf", 1_000_000),
    "real_mix": (DATA / "real_mix.vcf", 1_000_000),
    "yri22": (DATA / "1kGP/YRI.chr22.snps.vcf.gz", 1_000_000),
}


def panel(name):
    if name in DESIGN:
        return DESIGN[name], "design"
    if name in HELD_OUT:
        return HELD_OUT[name], "held-out"
    sys.exit(f"unknown panel {name}; design: {', '.join(DESIGN)}; held out: {', '.join(HELD_OUT)}")


# -- reading -------------------------------------------------------------------


def read_trace(path):
    """{quantity: {"buckets": [(lo, hi, count)], "n", "sum", "max"}}, {stop: count}."""
    sections = path.read_text().split("\n\n")
    hist = {}
    for line in sections[0].splitlines()[1:]:
        q, lo, hi, c = line.split("\t")
        hist.setdefault(q, {"buckets": []})["buckets"].append((int(lo), int(hi), int(c)))
    for line in sections[1].splitlines()[1:]:
        q, n, s, mx = line.split("\t")
        h = hist.setdefault(q, {"buckets": []})
        h.update(n=int(n), sum=int(s), max=int(mx))
    stops = {}
    for line in sections[2].splitlines()[1:]:
        if line:
            k, v = line.split("\t")
            stops[k] = int(v)
    return hist, stops


def read_chunks(path):
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        f = dict(zip(head, line.split("\t")))
        rows.append({k: (v if k in ("chrom", "side") else float(v)) for k, v in f.items()})
    return rows


def mean(h):
    return h["sum"] / h["n"] if h.get("n") else float("nan")


def quantile(h, q):
    """The log2 bucket holding quantile q, as 'lo-hi'."""
    total = sum(c for _, _, c in h["buckets"])
    seen = 0
    for lo, hi, c in h["buckets"]:
        seen += c
        if seen >= q * total:
            return f"{lo}" if lo == hi else f"{lo}-{hi}"
    return "?"


def haplotypes(log):
    for line in log.read_text().splitlines():
        # "  loci kept   2,735  on 1 chromosome, 40 haplotypes"
        if line.strip().startswith("loci kept") and line.endswith(" haplotypes"):
            return int(line.split()[-2].replace(",", ""))
    return None


# -- collect ---------------------------------------------------------------------


def run(cmd, log):
    os.sync()  # start from a flushed disk (bench/machine.py, flush_disk)
    with open(log, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        sys.exit(f"failed ({r.returncode}): {' '.join(map(str, cmd))}; see {log}")


def collect(names, held_out):
    for name in names:
        (vcf, _), kind = panel(name)
        if kind == "held-out" and not held_out:
            sys.exit(f"{name} is held out: pass --held-out to collect it, and only to judge "
                     "a finished change (bench/trace.py, 'Not overfitting')")
        if not vcf.exists():
            sys.exit(f"{vcf} missing")
    OUT.mkdir(parents=True, exist_ok=True)
    subprocess.run(["cargo", "build", "--release", "--features", "trace",
                    "--target-dir", str(ROOT / "target/trace")], check=True, cwd=ROOT)
    subprocess.run(["cargo", "build", "--release"], check=True, cwd=ROOT)
    for name in names:
        (vcf, max_extend), kind = panel(name)
        common = ["--ihs", str(vcf), "--no-norm", "--max-extend", str(max_extend)]
        print(f"{name} ({kind}): work trace at 1 thread", flush=True)
        run([TRACE_BIN, *common, "--threads", "1", "--out", OUT / name], OUT / f"{name}.log")
        print(f"{name} ({kind}): chunk timeline at 88 threads", flush=True)
        run([PLAIN_BIN, *common, "--threads", "88", "--out", os.devnull,
             "--trace-chunks", OUT / f"{name}.chunks.tsv"], OUT / f"{name}.chunks.log")


# -- report ----------------------------------------------------------------------


def report(names):
    for name in names:
        _, kind = panel(name)
        tpath = OUT / f"{name}.ihs.trace.tsv"
        if not tpath.exists():
            print(f"{name}: no trace (run collect)\n")
            continue
        h, stops = read_trace(tpath)
        m = haplotypes(OUT / f"{name}.log")
        cores = h["ext_sites"]["n"]
        evals = h["families_walked"]["n"]
        visits = h["families_walked"]["sum"]
        splits = h["splits"]["sum"]
        changed = h["changed_sites"]["sum"]
        print(f"== {name} [{kind}]  m = {m}, {cores // 2} loci, one thread")
        print(f"  (core, site) evaluations {evals:.3e}, family visits {visits:.3e} "
              f"({visits / evals:.1f} per evaluation)")
        print(f"  splits {splits:.3e}: visits / splits = {visits / max(splits, 1):.0f}; "
              f"per core-direction mean {mean(h['splits']):.1f}, max {h['splits']['max']} "
              f"(bound m - 2 = {m - 2 if m else '?'})")
        print(f"  sites where EHH moves {changed:.3e} of {evals:.3e} evaluated "
              f"({changed / evals:.1%}; lazy integration skips the rest)")
        e = h["ext_sites"]
        print(f"  extension, sites: mean {mean(e):.0f}, median {quantile(e, .5)}, "
              f"p90 {quantile(e, .9)}, max {e['max']}; kb: mean {mean(h['ext_kb']):.0f}, "
              f"median {quantile(h['ext_kb'], .5)}")
        total = sum(stops.values())
        print("  stops: " + ", ".join(f"{k} {v / total:.1%}" for k, v in stops.items()))
        a, du = h["active_cores"], h["done_unretired"]
        print(f"  per site: active cores mean {mean(a):.0f} (max {a['max']}), of them done "
              f"but not retired {mean(du):.0f} ({mean(du) / mean(a):.1%}); change boundaries "
              f"mean {mean(h['change_boundaries']):.1f} (m = {m})")
        freqs = [h.get(f"ext_sites_freq{i}") for i in range(10)]
        print("  mean extension by derived frequency decile: " + " ".join(
            f"{mean(f):.0f}" if f and f.get("n") else "-" for f in freqs))
        cpath = OUT / f"{name}.chunks.tsv"
        if cpath.exists():
            rows = read_chunks(cpath)
            wall = max(r["end"] for r in rows)
            busy = sum(r["end"] - r["start"] for r in rows)
            workers = len({r["thread"] for r in rows})
            last = {}
            for r in rows:
                last[r["thread"]] = max(last.get(r["thread"], 0), r["end"])
            tail = wall - min(last.values())
            dur = sorted(r["end"] - r["start"] for r in rows)
            work = sum(r["sites"] for r in rows)
            cores_ = sum(r["cores"] for r in rows if r["side"] == "right")
            print(f"  88 threads: {len(rows)} tasks (chunk directions) on {workers} workers, busy {busy / (workers * wall):.1%} "
                  f"of {wall:.2f} s, tail {tail:.2f} s; task time median {dur[len(dur) // 2] * 1e3:.1f} ms, "
                  f"max {dur[-1] * 1e3:.1f} ms; range per core {work / cores_:.2f} sites (both ways; "
                  "the scan stops earlier once its cores decay)")
        print()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["collect", "report"])
    ap.add_argument("--panels", default=",".join(DESIGN))
    ap.add_argument("--held-out", action="store_true",
                    help="allow held-out panels (only to judge a finished change)")
    a = ap.parse_args()
    names = [n for n in a.panels.split(",") if n]
    if a.command == "collect":
        collect(names, a.held_out)
    else:
        report(names)


if __name__ == "__main__":
    main()
