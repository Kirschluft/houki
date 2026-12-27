"""Run selscan and houki on the same panels; record wall time, CPU time and peak RSS via GNU time -v.

usage: headtohead.py RESULTS.json PLAN.json
PLAN: [[name, vcf, max_extend, [threads], [tools]], ...]; tools are "houki", "selscan" (its
default engine) and "selscan-classic" (--algorithm classic, from 3.2.0 on).
The houki binary is $HOUKI if set, else target/release/houki; selscan is
$SELSCAN, else the version pinned in bench/tools.json. Each record carries
the tool's version as read at run time and the date. Finished keys are
skipped on rerun, so an interrupted run resumes; keep one RESULTS file per
selscan version (`make refresh` uses bench/results/h2h/selscan-<version>.json).
"""
import datetime, json, os, re, shutil, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
import pins  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# GNU time (in the devshell); the shell builtin has no -v.
TIME = shutil.which("time") or "/usr/bin/time"
SELSCAN = pins.selscan_bin()
HOUKI = pins.houki_bin()
OUTDIR = f"{REPO}/out/headtohead"


def timed(cmd):
    machine.flush_disk()
    r = subprocess.run([TIME, "-v"] + cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd} failed:\n{r.stderr[-2000:]}")
    h, mi, s = re.search(r"Elapsed \(wall clock\) time.*: (?:(\d+):)?(\d+):([\d.]+)", r.stderr).groups()
    grab = lambda pat: float(re.search(pat, r.stderr).group(1))
    return {
        "wall": int(h or 0) * 3600 + int(mi) * 60 + float(s),
        "cpu": grab(r"User time \(seconds\): ([\d.]+)") + grab(r"System time \(seconds\): ([\d.]+)"),
        "maxrss_mib": round(grab(r"Maximum resident set size \(kbytes\): (\d+)") / 1024, 1),
    }


def command(tool, name, vcf, max_extend, t):
    if tool in pins.SELSCAN_ENGINE:
        return [SELSCAN, "--ihs", "--ihs-detail", "--pmap", *pins.SELSCAN_ENGINE[tool], "--vcf", vcf,
                "--out", f"{OUTDIR}/{name}.{tool}.t{t}", "--threads", str(t),
                "--max-extend", str(max_extend), "--maf", "0.05", "--cutoff", "0.05"]
    return [HOUKI, "--ihs", vcf, "--no-norm", "--out", f"{OUTDIR}/{name}.t{t}.houki.out", "--threads", str(t),
            "--max-extend", str(max_extend)]


class Quiet:
    """Wait for a load under 8, up to an hour (the 88-thread cases leave it high for minutes)."""
    max_load, wait_load, force = 8.0, 3600.0, False


def main():
    out_json, plan = sys.argv[1], json.load(open(sys.argv[2]))
    results = json.load(open(out_json)) if os.path.exists(out_json) else {}
    os.makedirs(OUTDIR, exist_ok=True)
    version = {}
    for name, vcf, max_extend, threads, tools in plan:
        for t in threads:
            for tool in tools:
                key = f"{name}/{tool}/{t}"
                if key in results:
                    continue
                if tool not in version:
                    version[tool] = pins.run_version(tool)
                machine.wait_for_quiet(Quiet)
                results[key] = timed(command(tool, name, vcf, max_extend, t))
                results[key].update(version=version[tool], date=datetime.date.today().isoformat())
                print(key, results[key], flush=True)
                os.makedirs(os.path.dirname(os.path.abspath(out_json)), exist_ok=True)
                json.dump(results, open(out_json, "w"), indent=1)


main()
