#!/usr/bin/env python3
"""A/B grids: houki binaries x statistics x sets x threads (x team), and
pinned one-thread cycles.

    bench/grid.py run --out NAME [--bin old=PATH --bin new=PATH]
                      [--sets m1-1,chicken] [--stats ihs,xp]
                      [--threads 1,22,44] [--team auto] [--repeats 5]
    bench/grid.py report NAME [--field scan]
    bench/grid.py cycles --out NAME [--bin old=PATH --bin new=PATH]
                         [--sets m1-1,chicken] [--stats ihs] [--repeats 5]

`run` times every configuration (binary, statistic, set, threads, team) once
per round, round-robin, so that a drift of the machine favours none, each
after waiting for a quiet machine. A row records wall, user, system, peak
RSS and houki's load and scan seconds (`--timing`). Results go to
bench/results/grid/NAME.tsv and a rerun appends.

`report` prints, per set, statistic and thread count, each binary:team's
median and range, the speedup against the same binary's one-thread median,
and a verdict against the best: 'best', '~' (within 3%, or the ranges
overlap) or the ratio to the best.

`cycles` runs each binary at one thread pinned to one CPU (`taskset`) under
`perf stat -e cycles:u`, interleaved, and reports the median cycles ratio to
the first binary and whether the outputs match. Run it in `nix develop`
(perf) with perf_event_paranoid <= 2.

Statistics: ihs (--ihs --nsl), ihs1, nsl, xp (--xpehh --xpnsl, the
samples split in halves), ihh12, h12, unph (--ihs --nsl --unphased).
Sets: those of bench/ladder.py.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import os
import re
import statistics as st
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
from ladder import SETS  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "bench/results/grid"
DATA = REPO / "data/bench"
STATS = {
    "ihs": ["--ihs", "--nsl"],
    "ihs1": ["--ihs"],
    "nsl": ["--nsl"],
    "xp": ["--xpehh", "--xpnsl"],
    "ihh12": ["--ihh12"],
    "h12": ["--h12"],
    "unph": ["--ihs", "--nsl", "--unphased"],
}
FIELDS = ["set", "stat", "bin", "threads", "team", "round", "wall", "user", "sys",
          "maxrss_mib", "load", "scan", "rc"]


def samples(vcf: Path) -> list[str]:
    """The sample names of a VCF's #CHROM line (plain or gzip/bgzip)."""
    opener = gzip.open if vcf.read_bytes()[:2] == b"\x1f\x8b" else open
    with opener(vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    sys.exit(f"{vcf}: no #CHROM line")


def pops(name: str) -> list[str]:
    """--pop and --ref-pop files splitting the set's samples in halves."""
    p1, p2 = OUT / "pops" / f"{name}.pop1", OUT / "pops" / f"{name}.pop2"
    if not p1.exists():
        names = samples(DATA / SETS[name])
        p1.parent.mkdir(parents=True, exist_ok=True)
        half = len(names) // 2
        p1.write_text("\n".join(names[:half]) + "\n")
        p2.write_text("\n".join(names[half:]) + "\n")
    return ["--pop", str(p1), "--ref-pop", str(p2)]


def args_for(stat: str, name: str) -> list[str]:
    a = list(STATS[stat])
    return a + pops(name) if stat == "xp" else a


def bins(specs: list[str]) -> dict[str, str]:
    out = {}
    for s in specs or ["head=target/release/houki"]:
        k, _, v = s.partition("=")
        out[k] = v
    return out


def ints(s: str) -> list[int]:
    return [int(x) for x in s.split(",") if x]


def timed(cmd: list) -> dict:
    """One run's wall time, its own rusage (os.wait4), and houki's load and
    scan seconds from `--timing` on stderr."""
    machine.flush_disk()
    t0 = time.perf_counter()
    p = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    err = p.stderr.read().decode(errors="replace")
    _, status, ru = os.wait4(p.pid, 0)
    r = {"wall": round(time.perf_counter() - t0, 3), "user": round(ru.ru_utime, 2),
         "sys": round(ru.ru_stime, 2), "maxrss_mib": round(ru.ru_maxrss / 1024, 1),
         "rc": os.waitstatus_to_exitcode(status), "stderr": err[-1500:]}
    for k in ("load", "scan"):
        m = re.search(rf"TIMING .*\b{k}=([0-9.]+)", err)
        r[k] = float(m.group(1)) if m else ""
    return r


def fresh(tmp: str) -> Path:
    """An empty directory for one run's output, under `tmp`."""
    d = Path(tempfile.mkdtemp(dir=tmp))
    return d / "o"


def run(a) -> int:
    path = OUT / f"{a.out}.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    new = not path.exists()
    configs = [(s, st_, b, t) for s in a.sets.split(",") for st_ in a.stats.split(",")
               for b in bins(a.bin) for t in ints(a.threads)]
    with tempfile.TemporaryDirectory() as tmp, open(path, "a", newline="") as f:
        w = csv.DictWriter(f, FIELDS, delimiter="\t")
        if new:
            w.writeheader()
        for rnd in range(1, a.repeats + 1):
            for s, stat, b, t in configs:
                machine.wait_for_quiet(a)
                team = [] if a.team == "auto" else ["--team", a.team]
                out = fresh(tmp)
                cmd = [bins(a.bin)[b], *args_for(stat, s), DATA / SETS[s], "--no-norm",
                       "--threads", t, *team, "--timing", "--out", out]
                r = timed(cmd)
                w.writerow({"set": s, "stat": stat, "bin": b, "threads": t, "team": a.team,
                            "round": rnd, "wall": r["wall"], "user": r["user"], "sys": r["sys"],
                            "maxrss_mib": r["maxrss_mib"], "load": r["load"],
                            "scan": r["scan"], "rc": r["rc"]})
                f.flush()
                if r["rc"]:
                    print(f"{b} {stat} {s} {t}: exit {r['rc']}\n{r['stderr']}", file=sys.stderr)
            print(f"round {rnd} of {a.repeats} done", flush=True)
    print(f"DONE: {path.relative_to(REPO)}")
    return 0


def report(a) -> int:
    rows = list(csv.DictReader(open(OUT / f"{a.name}.tsv"), delimiter="\t"))
    g = collections.defaultdict(list)
    for r in rows:
        if r["rc"] != "0" or not r[a.field]:
            continue
        g[(r["set"], r["stat"], int(r["threads"]), f"{r['bin']}:{r['team']}")].append(float(r[a.field]))
    one = {(k[0], k[1], k[3]): st.median(v) for k, v in g.items() if k[2] == 1}
    for s, stat, t in sorted({k[:3] for k in g}):
        cells = {k[3]: v for k, v in g.items() if k[:3] == (s, stat, t)}
        best = min(cells, key=lambda k: st.median(cells[k]))
        print(f"{s} {stat} {t} threads ({a.field}):")
        for k in sorted(cells):
            v, bv = cells[k], cells[best]
            ratio = st.median(v) / st.median(bv)
            overlap = min(v) <= max(bv) and min(bv) <= max(v)
            verdict = "best" if k == best else ("~" if ratio < 1.03 or overlap else f"x{ratio:.2f}")
            base = one.get((s, stat, k))
            sp = f"  {base / st.median(v):5.1f}x of 1 thread" if base and t > 1 else ""
            print(f"  {k:>14}: {st.median(v):8.3f} [{min(v):.3f}-{max(v):.3f}] n={len(v)}  {verdict}{sp}")
    return 0


def digest(out: Path) -> str:
    h = hashlib.md5()
    for p in sorted(out.parent.glob(out.name + ".*.out")):
        h.update(p.read_bytes())
    return h.hexdigest()[:8]


def cycles(a) -> int:
    path = OUT / f"{a.out}.cycles.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    bs = bins(a.bin)
    res = collections.defaultdict(list)
    with tempfile.TemporaryDirectory() as tmp, open(path, "a") as f:
        for rnd in range(1, a.repeats + 1):
            for s in a.sets.split(","):
                for stat in a.stats.split(","):
                    for b, exe in bs.items():
                        machine.wait_for_quiet(a)
                        out = fresh(tmp)
                        cmd = ["taskset", "-c", str(a.cpu), "perf", "stat", "-x,", "-e", "cycles:u",
                               exe, *args_for(stat, s), DATA / SETS[s], "--no-norm",
                               "--threads", "1", "--out", out]
                        p = subprocess.run([str(c) for c in cmd], capture_output=True, text=True,
                                           env={**os.environ, "LC_ALL": "C"})
                        line = next((x for x in p.stderr.splitlines() if "cycles" in x), "")
                        n = int(line.split(",")[0]) if line[:1].isdigit() else 0
                        d = digest(out)
                        res[(s, stat, b)].append((n, d))
                        f.write(f"{s}\t{stat}\t{b}\t{rnd}\t{n}\t{d}\n")
                        f.flush()
            print(f"round {rnd} of {a.repeats} done", flush=True)
    first = next(iter(bs))
    for s in a.sets.split(","):
        for stat in a.stats.split(","):
            base = st.median(n for n, _ in res[(s, stat, first)])
            for b in bs:
                ns = [n for n, _ in res[(s, stat, b)]]
                same = len({d for _, d in res[(s, stat, b)]} | {d for _, d in res[(s, stat, first)]}) == 1
                print(f"{s} {stat} {b}: {st.median(ns) / 1e9:.2f} G cycles "
                      f"[{min(ns) / 1e9:.2f}-{max(ns) / 1e9:.2f}], {st.median(ns) / base:.4f} of {first}, "
                      f"output {'identical' if same else 'DIFFERS'}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("run", "cycles"):
        r = sub.add_parser(name)
        r.add_argument("--out", required=True)
        r.add_argument("--bin", action="append", help="NAME=PATH, repeatable")
        r.add_argument("--sets", default="m1-1,chicken")
        r.add_argument("--stats", default="ihs")
        r.add_argument("--repeats", type=int, default=5)
        machine.add_arguments(r)
        if name == "run":
            r.add_argument("--threads", default="1,22,44")
            r.add_argument("--team", default="auto")
        else:
            r.add_argument("--cpu", type=int, default=5)
    rp = sub.add_parser("report")
    rp.add_argument("name")
    rp.add_argument("--field", default="scan")
    a = ap.parse_args()
    return {"run": run, "report": report, "cycles": cycles}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
