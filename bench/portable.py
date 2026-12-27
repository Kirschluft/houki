#!/usr/bin/env python3
"""houki (and selscan, for the ratio) on another machine: smaller panels,
cold and warm reads, the disk the data is on. Python standard library only;
no nix, no GNU time.

    python3 bench/portable.py run --label nvme --data /mnt/nvme/houki-data
    python3 bench/portable.py run --label hdd --data /mnt/hdd/houki-data --cold
    python3 bench/portable.py report bench/results/portable/*.json
    python3 bench/portable.py diagnose --label nvme --data /mnt/nvme/houki-data

Build first (`cargo build --release`): both commands record the binary's
hash and the checkout, and refuse a binary older than src/ or a results
file recorded with another binary (use a new --label).

`--data` is a copy of data/bench/ (default: the repository's) holding any of
the sets below; a set whose files are missing is skipped. Each job runs once
per thread count; with `--cold` the page cache is dropped first
(`--drop-cmd`, needs root through sudo) and the job then runs again warm, so
each cold record has a warm twin. Results go to
bench/results/portable/<label>.json after every job, and a rerun skips what
is recorded. A panel whose estimated memory exceeds 85% of the machine's is
skipped with a note.

Sets (paths relative to --data):
  chicken   real.vcf.gz: the chicken genome as one file (98 haplotypes)
  m1-10     scale/m1000000_l10_u1.vcf.gz: 1M haplotypes, 10 Mb (2.9 GB, ~2 GiB RAM)
  m1-30     scale/m1000000_l30_u1.vcf.gz: 1M haplotypes, 30 Mb (8.3 GB, ~6 GiB RAM)
  m1-100    scale/m1000000_l100_u1.vcf.gz: 1M haplotypes, 100 Mb (~30 GB, ~18 GiB RAM)
  vs        tools/chicken_chr*/sites.vcf.gz: houki and selscan on the chicken
            chromosomes of the tool comparison, summed (largest thread count)

`diagnose` (warm reads only, ~30-40 min on a 24-core desktop) asks why
threads gain little on a machine, and records under `diag/` in the same file:
  memcpy    memory bandwidth from N processes copying 256 MiB buffers
            (bytearray slices are memmove), N = 1, 2, 4, ... all cores:
            where it stops growing, a memory-bound load or scan stops too
  inflate   N independent `gzip -dc` of the first 64 MB of the m1-10 file:
            how decompression alone scales, with no shared state
  ladder    m1-10 at 2, 4, 8 and 16 threads besides `run`'s 1, half and all
            cores (one run each), and the chicken genome at 8, 16 and all
            cores, --repeats times each (the spread of single runs)
  pinned    on a hybrid CPU (Linux lists /sys/devices/cpu_core and cpu_atom):
            m1-10 and chicken on the performance cores only (one logical CPU
            per core, then both hyperthreads) and on the efficiency cores
            only, each with as many threads as CPUs (taskset)
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pins  # noqa: E402
from refresh import houki_phases  # noqa: E402

REPO = pins.REPO
OUT = REPO / "bench/results/portable"
SETS = {"chicken": "real.vcf.gz", "m1-10": "scale/m1000000_l10_u1.vcf.gz",
        "m1-30": "scale/m1000000_l30_u1.vcf.gz", "m1-100": "scale/m1000000_l100_u1.vcf.gz"}
# Peak RSS per byte of bgzip VCF at 1M haplotypes (the 250 Mb panel: 43.8 GiB / 74.0 GB).
RSS_PER_BYTE = 43.8 * 2**30 / 74.0e9
DROP = "sudo sh -c 'sync; echo 3 > /proc/sys/vm/drop_caches'"


def meminfo() -> dict:
    out = {}
    try:
        for line in open("/proc/meminfo"):
            k, v = line.split(":", 1)
            out[k] = int(v.split()[0]) * 1024
    except OSError:
        pass
    return out


def arc_bytes() -> int | None:
    """ZFS's read cache (ARC), which drop_caches may not empty."""
    try:
        for line in open("/proc/spl/kstat/zfs/arcstats"):
            t = line.split()
            if t and t[0] == "size":
                return int(t[2])
    except OSError:
        return None
    return None


def disk(path: Path) -> dict:
    """The file system and block device a file is on, and whether it spins."""
    info = {}
    try:
        src = subprocess.run(["findmnt", "-n", "-o", "SOURCE,FSTYPE,TARGET", "-T", str(path)],
                             capture_output=True, text=True).stdout.split()
        info.update(source=src[0], fstype=src[1], mount=src[2])
        if src[1] == "zfs":
            pool = src[0].split("/")[0]
            st = subprocess.run(["zpool", "status", "-P", pool], capture_output=True, text=True).stdout
            devs = sorted(set(re.findall(r"(/dev/\S+)", st)))
        else:
            devs = [src[0]]
        rows = []
        for d in devs[:12]:
            r = subprocess.run(["lsblk", "-lndso", "NAME,ROTA,TRAN,MODEL", d], capture_output=True,
                               text=True).stdout.strip().splitlines()
            rows += [x.split(None, 3) for x in r[-1:]]  # -s lists parents last: the disk
        info["devices"] = [{"name": r[0], "rotational": r[1] == "1", "tran": r[2] if len(r) > 2 else "",
                            "model": r[3] if len(r) > 3 else ""} for r in rows if r]
        rot = {d["rotational"] for d in info["devices"]}
        info["kind"] = "hdd" if rot == {True} else "ssd" if rot == {False} else "mixed" if rot else "?"
    except (OSError, IndexError):
        pass
    return info


def running() -> int | None:
    """Processes running right now (Linux /proc/stat procs_running, this one
    included): above 1 before a job, something else was using a CPU."""
    try:
        for line in Path("/proc/stat").read_text().splitlines():
            if line.startswith("procs_running "):
                return int(line.split()[1])
    except OSError:
        pass
    return None


def timed(cmd: list) -> dict:
    """Wall, CPU and peak RSS of one child (os.wait4: its own rusage), and
    the processes running just before it started."""
    busy = running()
    os.sync()  # start from a flushed disk (bench/machine.py, flush_disk)
    t0 = time.perf_counter()
    p = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    err = p.stderr.read()
    _, status, ru = os.wait4(p.pid, 0)
    wall = time.perf_counter() - t0
    rc = os.waitstatus_to_exitcode(status)
    rss = ru.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    r = {"wall": round(wall, 3), "cpu": round(ru.ru_utime + ru.ru_stime, 2),
         "maxrss_mib": round(rss / 2**20, 1), "rc": rc, "running_before": busy}
    if rc != 0:
        r["stderr"] = err.decode(errors="replace")[-1500:]
    return r


def drop(cmd: str) -> dict:
    before = (meminfo().get("Cached"), arc_bytes())
    rc = subprocess.run(cmd, shell=True).returncode
    after = (meminfo().get("Cached"), arc_bytes())
    out = {"drop_rc": rc, "cached_before": before[0], "cached_after": after[0]}
    if before[1] is not None:
        out.update(arc_before=before[1], arc_after=after[1])
        if after[1] > 0.5 * before[1] and before[1] > 4 << 30:
            print(f"  warning: ZFS ARC still {after[1] / 2**30:.0f} GiB after the drop; "
                  "these reads may not be cold", flush=True)
    return out


def binary(houki: str, db: dict, allow_stale: bool) -> dict:
    """Which houki a run uses: a hash of the binary, its build time, and the
    checkout (git describe). Stops if the binary is older than a file of
    src/ or Cargo.* (a checkout updated without `cargo build --release`), or
    if `db` holds jobs of another or an unrecorded binary."""
    import hashlib

    b = Path(houki)
    sha = hashlib.sha256(b.read_bytes()).hexdigest()[:16]
    built = datetime.datetime.fromtimestamp(b.stat().st_mtime).isoformat(timespec="seconds")
    info = {"houki_sha256": sha, "houki_built": built}
    git = shutil.which("git")
    if git:
        r = subprocess.run([git, "-C", str(REPO), "describe", "--always", "--dirty"],
                           capture_output=True, text=True)
        if r.returncode == 0:
            info["checkout"] = r.stdout.strip()
    # Newest source file: a pull or checkout touches the files it changes,
    # a commit does not (a binary built and then committed stays current).
    srcs = [*(REPO / "src").rglob("*.rs"), REPO / "Cargo.toml", REPO / "Cargo.lock"]
    newest = max((f for f in srcs if f.exists()), key=lambda f: f.stat().st_mtime, default=None)
    if newest is not None and b.stat().st_mtime < newest.stat().st_mtime and not allow_stale:
        when = datetime.datetime.fromtimestamp(newest.stat().st_mtime).isoformat(timespec="seconds")
        raise SystemExit(f"{b} was built {built}, before {newest.relative_to(REPO)} changed ({when}): "
                         "run `cargo build --release` first (or --allow-stale)")
    old = db.get("meta", {}).get("houki_sha256")
    if db.get("jobs") and old != sha:
        raise SystemExit(f"{db['meta'].get('label')}: recorded with "
                         f"{'another houki (' + old + ')' if old else 'an unrecorded houki'}; "
                         "a rerun would skip its jobs: use a new --label")
    return info


def run(a) -> int:
    data = Path(a.data).resolve()
    houki = a.houki or pins.houki_bin()
    threads = [int(t) for t in a.threads.split(",")]
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{a.label}.json"
    db = json.loads(path.read_text()) if path.exists() else {}
    db.setdefault("meta", {}).update(
        label=a.label, host=pins.host(), os=platform.platform(), data=str(data),
        houki=pins._first_line([houki, "--version"]), houki_label=pins.run_version("houki"),
        **binary(houki, db, a.allow_stale))
    jobs = db.setdefault("jobs", {})

    def save():
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(db, indent=1))
        tmp.replace(path)

    save()
    total = meminfo().get("MemTotal", 0)
    states = ["cold", "warm"] if a.cold else ["warm"]
    log = REPO / "out/portable/houki"
    log.parent.mkdir(parents=True, exist_ok=True)
    sets = a.sets.split(",")

    def where(f: Path) -> str:
        """The disk kind of the file's real location (symlinks followed),
        recorded once per location in meta.disks."""
        d = disk(f.resolve())
        k = d.get("source", "?")
        db["meta"].setdefault("disks", {})[k] = d
        return f"{d.get('kind', '?')} ({k})"

    def job(key: str, cmd: list, files: list[Path], houki_log: Path | None):
        for st in states:
            k = f"{key}/{st}"
            if k in jobs:
                continue
            extra = drop(a.drop_cmd) if st == "cold" else {}
            print(f"{k} ...", flush=True)
            r = timed(cmd)
            if houki_log:
                r.update(houki_phases(houki_log))
            r.update(extra, cache=st, date=datetime.date.today().isoformat(),
                     vcf_bytes=sum(f.stat().st_size for f in files), disk=where(files[0]))
            jobs[k] = r
            save()
            print(f"  {r['wall']:.2f} s, {r['maxrss_mib']:.0f} MiB" + (f", rc {r['rc']}" if r["rc"] else ""),
                  flush=True)

    for name in [s for s in sets if s in SETS]:
        f = data / SETS[name]
        if not f.exists():
            print(f"{name}: {f} missing, skipped", flush=True)
            continue
        if name.startswith("m1-") and total and f.stat().st_size * RSS_PER_BYTE > 0.85 * total:
            print(f"{name}: needs ~{f.stat().st_size * RSS_PER_BYTE / 2**30:.0f} GiB, "
                  f"more than 85% of {total / 2**30:.0f} GiB; skipped", flush=True)
            jobs.setdefault(f"{name}/skipped", {"reason": "memory", "need_gib": f.stat().st_size * RSS_PER_BYTE / 2**30})
            save()
            continue
        for t in threads:
            job(f"{name}/houki-ihs-nsl/{t}", [houki, "--ihs", "--nsl", f, "--no-norm", "--threads", t,
                                               "--out", log], [f], Path(f"{log}.log"))

    if "vs" in sets:
        chroms = sorted((data / "tools").glob("chicken_chr*/sites.vcf.gz"))
        t = max(threads)
        if not chroms:
            print("vs: no tools/chicken_chr*/sites.vcf.gz, skipped", flush=True)
        else:
            sel = a.selscan or pins.selscan_bin()
            for tool in ("houki", "selscan"):
                if tool == "selscan" and not Path(sel).exists():
                    print(f"vs: no selscan at {sel} (`make tools`), skipped", flush=True)
                    continue
                key = f"vs/{tool}-ihs/{t}"
                for st in states:
                    k = f"{key}/{st}"
                    if k in jobs:
                        continue
                    extra = drop(a.drop_cmd) if st == "cold" else {}
                    print(f"{k} ({len(chroms)} chromosomes) ...", flush=True)
                    per = []
                    for c in chroms:
                        o = REPO / f"out/portable/{tool}-{c.parent.name}"
                        cmd = ([houki, "--ihs", c, "--no-norm", "--threads", t, "--out", o] if tool == "houki" else
                               [sel, "--ihs", "--pmap", "--vcf", c, "--threads", t, "--out", o])
                        per.append(timed(cmd))
                    jobs[k] = {"wall": round(sum(r["wall"] for r in per), 2),
                               "cpu": round(sum(r["cpu"] for r in per), 1),
                               "maxrss_mib": max(r["maxrss_mib"] for r in per),
                               "rc": max(r["rc"] for r in per), "files": len(per), **extra, "cache": st,
                               "disk": where(chroms[0]),
                               "date": datetime.date.today().isoformat(),
                               "version": pins.run_version(tool) if tool == "selscan" else db["meta"]["houki_label"]}
                    save()
                    print(f"  {jobs[k]['wall']:.1f} s", flush=True)
    print(f"DONE: {path.relative_to(REPO)}", flush=True)
    return 0


def cpu_sets() -> dict:
    """Performance and efficiency CPUs of a hybrid Intel CPU (Linux), and one
    logical CPU per physical performance core; empty on other machines."""
    def parse(txt: str) -> list[int]:
        out = []
        for part in txt.strip().split(","):
            if "-" in part:
                lo, hi = part.split("-")
                out += range(int(lo), int(hi) + 1)
            elif part:
                out.append(int(part))
        return out
    sets = {}
    for name, kind in (("cpu_core", "p"), ("cpu_atom", "e")):
        f = Path(f"/sys/devices/{name}/cpus")
        if f.exists():
            sets[kind] = parse(f.read_text())
    if "p" in sets:
        seen, one = set(), []
        for c in sets["p"]:
            sib = Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
            key = sib.read_text().strip() if sib.exists() else str(c)
            if key not in seen:
                seen.add(key)
                one.append(c)
        sets["p1"] = one
    return sets


def _copy(mib: int, rounds: int, q) -> None:
    a = bytearray(mib << 20)
    b = bytearray(mib << 20)
    b[:] = a  # touch both before timing
    t0 = time.perf_counter()
    for _ in range(rounds):
        b[:] = a
    q.put(rounds * (mib << 20) * 2 / (time.perf_counter() - t0))  # read + write


def memcpy(n: int, mib: int = 256, rounds: int = 8) -> float:
    """Copy bandwidth (GB/s, read + write) summed over n processes."""
    import multiprocessing as mp
    q = mp.Queue()
    ps = [mp.Process(target=_copy, args=(mib, rounds, q)) for _ in range(n)]
    for p in ps:
        p.start()
    rates = [q.get() for _ in ps]
    for p in ps:
        p.join()
    return round(sum(rates) / 1e9, 2)


def inflate(f: Path, n: int, nbytes: int = 64 << 20) -> dict:
    """n independent gzip -dc of the first nbytes of f (BGZF blocks are gzip
    members; gzip's complaint about the cut tail is ignored). Wall, and the
    decompressed GB/s summed over the n."""
    cmd = f"head -c {nbytes} '{f}' | gzip -dc 2>/dev/null | wc -c"
    t0 = time.perf_counter()
    ps = [subprocess.Popen(["sh", "-c", cmd], stdout=subprocess.PIPE, text=True) for _ in range(n)]
    out = [int(p.communicate()[0].strip() or 0) for p in ps]
    wall = time.perf_counter() - t0
    return {"wall": round(wall, 2), "gb_per_s": round(sum(out) / wall / 1e9, 2), "procs": n}


def diagnose(a) -> int:
    data = Path(a.data).resolve()
    houki = a.houki or pins.houki_bin()
    path = OUT / f"{a.label}.json"
    OUT.mkdir(parents=True, exist_ok=True)
    db = json.loads(path.read_text()) if path.exists() else {}
    host = pins.host()
    cores = host.get("cores") or os.cpu_count() or 1
    cs = cpu_sets()
    db.setdefault("meta", {}).update(label=a.label, host=host, os=platform.platform(),
                                      houki=pins._first_line([houki, "--version"]),
                                      houki_label=pins.run_version("houki"), cpu_sets=cs,
                                      **binary(houki, db, a.allow_stale))
    jobs = db.setdefault("jobs", {})
    log = REPO / "out/portable/diag"
    log.parent.mkdir(parents=True, exist_ok=True)
    today = datetime.date.today().isoformat()

    def save():
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(db, indent=1))
        tmp.replace(path)

    def houki_job(key: str, f: Path, t: int, cpus: list[int] | None = None, repeats: int = 1):
        if key in jobs:
            return
        runs = []
        for _ in range(repeats):
            cmd = [houki, "--ihs", "--nsl", f, "--no-norm", "--threads", t, "--out", log]
            if cpus:
                cmd = ["taskset", "-c", ",".join(map(str, cpus)), *cmd]
            print(f"{key} ...", flush=True)
            r = timed(cmd)
            r.update(houki_phases(Path(f"{log}.log")))
            runs.append(r)
            print(f"  {r['wall']:.2f} s (load {r.get('load', 0):.2f}, scan {r.get('scan', 0):.2f}), "
                  f"cpu {r['cpu']:.0f} s" + (f", rc {r['rc']}" if r["rc"] else ""), flush=True)
        best = min(runs, key=lambda r: r["wall"])
        jobs[key] = {**best, "cache": "warm", "cpus": cpus or [], "date": today,
                     "walls": [r["wall"] for r in runs],
                     "running_before": [r["running_before"] for r in runs]}
        save()

    ns = sorted({n for n in (1, 2, 4, 8, 16, 24, 32, cores) if n <= cores})
    for n in ns:
        k = f"diag/memcpy/{n}"
        if k not in jobs:
            jobs[k] = {"gb_per_s": memcpy(n), "procs": n, "date": today}
            save()
            print(f"{k}: {jobs[k]['gb_per_s']} GB/s", flush=True)
    m1 = data / SETS["m1-10"]
    chicken = data / SETS["chicken"]
    if m1.exists():
        for n in ns:
            k = f"diag/inflate/{n}"
            if k not in jobs:
                jobs[k] = {**inflate(m1, n), "date": today}
                save()
                print(f"{k}: {jobs[k]['gb_per_s']} GB/s", flush=True)
        for t in (2, 4, 8, 16):
            if t < cores and t not in (cores // 2,):
                houki_job(f"diag/m1-10/ladder/{t}", m1, t)
    else:
        print(f"m1-10: {m1} missing; its jobs skipped", flush=True)
    if chicken.exists():
        for t in sorted({8, 16, cores}):
            if t <= cores:
                houki_job(f"diag/chicken/ladder/{t}", chicken, t, repeats=a.repeats)
    pinned = [(k, cs[k]) for k in ("p1", "p", "e") if cs.get(k)]
    if not pinned:
        print("not a hybrid CPU (no /sys/devices/cpu_core): pinned runs skipped", flush=True)
    for name, cpus in pinned:
        if m1.exists():
            houki_job(f"diag/m1-10/pinned-{name}/{len(cpus)}", m1, len(cpus), cpus)
        if chicken.exists():
            houki_job(f"diag/chicken/pinned-{name}/{len(cpus)}", chicken, len(cpus), cpus, a.repeats)
    print(f"DONE: {path.relative_to(REPO)}", flush=True)
    return 0


def report_diag(db: dict) -> None:
    d = {k: v for k, v in db["jobs"].items() if k.startswith("diag/")}
    if not d:
        return
    cs = db["meta"].get("cpu_sets", {})
    if cs:
        print("cpu sets: " + "; ".join(f"{k} {len(v)} CPUs" for k, v in cs.items()))
    for kind in ("memcpy", "inflate"):
        rows = sorted((v["procs"], v["gb_per_s"]) for k, v in d.items() if k.startswith(f"diag/{kind}/"))
        if rows:
            print(f"{kind} GB/s by processes: " + ", ".join(f"{n}: {g}" for n, g in rows))
    print(f"{'job':40} {'wall':>9} {'load':>8} {'scan':>8} {'cpu':>8}  walls")
    for k, r in d.items():
        if "cpu" in r:
            print(f"{k[5:]:40} {r['wall']:8.2f}s {r.get('load', float('nan')):7.2f}s "
                  f"{r.get('scan', float('nan')):7.2f}s {r['cpu']:7.0f}s  {r.get('walls', '')}")


def report(a) -> int:
    for p in a.files:
        db = json.loads(Path(p).read_text())
        m = db["meta"]
        h = m["host"]
        print(f"\n{m['label']}: {h['cpu']}, {h['cores']} cores / {h['logical_cpus']} threads, "
              f"{h['mem_gib']} GiB; {m['houki']}")
        for src, d in m.get("disks", {}).items():
            print(f"  {src}: {d.get('kind')} {d.get('fstype')}, "
                  + ", ".join(f"{x['name']} {x['model']}".strip() for x in d.get("devices", [])))
        print(f"{'job':40} {'cache':5} {'wall':>10} {'load':>9} {'scan':>9} {'peak':>10}  disk")
        for k, r in db["jobs"].items():
            if k.startswith("diag/"):
                continue
            if "wall" not in r:
                print(f"{k:40} {r.get('reason', '')}")
                continue
            print(f"{k.rsplit('/', 1)[0]:40} {r['cache']:5} {r['wall']:9.2f}s "
                  f"{r.get('load', float('nan')):8.2f}s {r.get('scan', float('nan')):8.2f}s "
                  f"{r['maxrss_mib']:8.0f}Mi  {r.get('disk', '')}" + (f" rc {r['rc']}" if r.get("rc") else ""))
        vs = {k.split("/")[1].split("-")[0] + "/" + k.split("/")[-1]: r["wall"]
              for k, r in db["jobs"].items() if k.startswith("vs/") and "wall" in r}
        for st in ("cold", "warm"):
            if f"houki/{st}" in vs and f"selscan/{st}" in vs:
                print(f"selscan / houki on the chicken chromosomes ({st}): "
                      f"{vs[f'selscan/{st}'] / vs[f'houki/{st}']:.0f}x")
        report_diag(db)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--label", required=True, help="names the results file, e.g. nvme, hdd, xeon-cold")
    r.add_argument("--data", default=str(REPO / "data/bench"), help="a copy of data/bench/")
    r.add_argument("--sets", default="chicken,m1-10,m1-30,m1-100,vs")
    r.add_argument("--threads", default=",".join(map(str, sorted({1, max(1, (pins.host().get('cores') or 2) // 2),
                                                                 pins.host().get('cores') or 1}))),
                   help="default: 1, half and all of the physical cores")
    r.add_argument("--cold", action="store_true", help="drop the page cache before each job (sudo)")
    r.add_argument("--drop-cmd", default=DROP)
    r.add_argument("--houki", default="")
    r.add_argument("--allow-stale", action="store_true", help="run a binary older than src/")
    r.add_argument("--selscan", default="")
    dg = sub.add_parser("diagnose")
    dg.add_argument("--label", required=True, help="the results file to add to, e.g. nvme")
    dg.add_argument("--data", default=str(REPO / "data/bench"), help="a copy of data/bench/")
    dg.add_argument("--repeats", type=int, default=3, help="runs of each chicken job")
    dg.add_argument("--houki", default="")
    dg.add_argument("--allow-stale", action="store_true", help="run a binary older than src/")
    rp = sub.add_parser("report")
    rp.add_argument("files", nargs="+")
    a = ap.parse_args()
    return {"run": run, "diagnose": diagnose, "report": report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
