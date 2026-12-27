"""Per-thread CPU time and finish time of a houki run, sampled from /proc/<pid>/task/*/schedstat.

usage: threadprof.py VCF THREADS
Needs no perf privileges.
With one chunk per thread, a worker's CPU time is that chunk's cost, so the spread is the load imbalance.
"""
import os, subprocess, sys, time, statistics

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

vcf, t = sys.argv[1], sys.argv[2]
os.sync()  # start from a flushed disk (bench/machine.py, flush_disk)
p = subprocess.Popen([f"{REPO}/target/release/houki", "--ihs", "--no-norm", vcf,
                      "--out", f"{REPO}/out/prof.out", "--threads", t, "--timing"],
                     stderr=subprocess.PIPE, text=True)
t0 = time.monotonic()
seen = {}  # tid -> [first_seen, last_seen, cpu_ns]
while p.poll() is None:
    now = time.monotonic() - t0
    try:
        tids = os.listdir(f"/proc/{p.pid}/task")
    except FileNotFoundError:
        break
    for tid in tids:
        try:
            ns = int(open(f"/proc/{p.pid}/task/{tid}/schedstat").read().split()[0])
        except (FileNotFoundError, ProcessLookupError, ValueError):
            continue
        s = seen.setdefault(tid, [now, now, 0])
        s[1], s[2] = now, ns
    time.sleep(0.01)
err = p.communicate()[1]
wall = time.monotonic() - t0
main_tid = str(p.pid)
workers = [v for k, v in seen.items() if k != main_tid and v[2] > 0]
cpu = sorted(w[2] / 1e9 for w in workers)
start = min(w[0] for w in workers)
ends = sorted(w[1] for w in workers)
timing = [l.strip() for l in err.splitlines() if l.startswith("TIMING") or l.startswith("  scan ")]
print(f"{os.path.basename(vcf)} T={t} wall={wall:.2f}s workers={len(workers)} | " + " | ".join(timing))
print(f"  worker CPU s: min={cpu[0]:.2f} median={statistics.median(cpu):.2f} max={cpu[-1]:.2f} "
      f"max/median={cpu[-1] / statistics.median(cpu):.2f}")
span = ends[-1] - start
print(f"  scan span {span:.2f}s; workers finished by: 50%={ends[len(ends)//2]-start:.2f}s "
      f"90%={ends[int(len(ends)*0.9)]-start:.2f}s last={span:.2f}s; "
      f"busy fraction={sum(cpu) / (len(workers) * span):.2f}")
