#!/usr/bin/env python3
"""Re-run every comparison and benchmark the docs report, against the tool
versions pinned in bench/tools.json, then regenerate the docs' numbers.

    make refresh [TOOLS=selscan] [STAGES=tools,docs]
    python3 bench/refresh.py [--tools selscan,hapbin,rehh] [--stages ...] [--list]

Stages, in order (each resumes: the scripts it calls skip every job that
already has a record for the versions that would run):

  fixtures  regenerate the selscan references in tests/fixtures/
            (bench/regen_fixtures.sh) and rehh's (bench/regen_rehh.R);
            the diff is for review
  test      `make test`
  compat    every statistic against selscan on real data (bench/compat.py)
  tools     the tool comparison (bench/tools.py): chicken and YRI at 1 and
            44 threads, the chicken chr10 thread ladder, the simulated
            haplotype ladder at 1, 8, 22 and 44 threads
  h2h       selscan on the simulated panels dense, mid, cohort, long at
            1/22/44/88 threads (bench/headtohead.py; houki's side is
            bench/baseline.json)
  m1        the 1,000,000-haplotype panel: selscan --ihs at one thread over
            the whole chromosome (hours), houki at 1 and 22 threads
  large     houki alone on the chromosome-scale simulated panels, where they
            exist (bench/scale_sim.py): 1,000,000 haplotypes on 250 Mb at
            44, 22 and 1 threads, and on the 22 autosomes (--genome; one
            file per chromosome, summed) at 44 threads; one run each.
            With selscan named: selscan --ihs on the 250 Mb panel at 44
            threads (hours), and its concordance with houki
  houki     houki alone: the chicken genome as one file, and the thread
            ladder of the figures (bench/plots.py measure)
  stats     houki alone, each statistic and the combinations that share or
            add passes: chicken chr10 at one thread, the chicken genome at
            44 threads (--no-norm, five runs each)
  reproduce scripts/reproduce.sh on 1000 Genomes chr22 at 44 threads
  figures   docs/figures/ (bench/plots.py draw)
  docs      docs/data/results.json from bench/results/, then the generated
            blocks of README.md and docs/ (bench/docgen.py)

`--tools` names the other tools whose versions are new (default: all
three); houki's jobs run wherever its version label (its output
fingerprint) has no record yet. Stages that concern none of the named tools
and have nothing new for houki finish at once. Timed jobs wait for a quiet
machine and run one at a time. At the end a summary says what was run, what
failed, and whether houki still agrees with selscan.

Inputs are the bench panels (data/bench/, not committed): the chicken
panel and its per-chromosome splits, the 1000 Genomes YRI cuts, the
simulated panels and the 1M panel (bench/scale_sim.py).
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import statistics
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pins  # noqa: E402

REPO = pins.REPO
RES = REPO / "bench/results"
PY = sys.executable
STAGES = ("fixtures", "test", "compat", "tools", "h2h", "m1", "large", "houki", "stats", "reproduce", "figures",
          "docs")
SIM_PANELS = ("dense", "mid", "cohort", "long")
M1_PANEL = REPO / "data/bench/scale/m1000000_l10_u1.vcf.gz"
GENOME = REPO / "data/bench/real.vcf.gz"
# The chromosome-scale panels of stage `large`: name -> (VCFs, [(statistics, threads)]).
LARGE = {
    "chr250": (lambda: [p for p in [REPO / "data/bench/scale/m1000000_l250_u1.vcf.gz"] if p.exists()],
               [(("--ihs", "--nsl"), 44), (("--ihs", "--nsl"), 22), (("--ihs",), 1)]),
    "genome": (lambda: sorted((REPO / "data/bench/scale/genome_m1000000").glob("chr*.vcf.gz"),
                              key=lambda p: int(p.name[3:].split(".")[0])),
               [(("--ihs", "--nsl"), 44)]),
}
QUIET = ["--max-load", "8", "--wait-load", "7200"]
log_lines: list[str] = []


def say(msg: str) -> None:
    line = f"[{datetime.datetime.now():%H:%M:%S}] {msg}"
    log_lines.append(line)
    print(line, flush=True)


def sh(cmd: list[str], env: dict | None = None, out: Path | None = None, check: bool = True) -> int:
    say("$ " + " ".join(str(c) for c in cmd))
    with open(out, "w") if out else open(os.devnull, "w") as fh:
        r = subprocess.run([str(c) for c in cmd], cwd=REPO, env={**os.environ, **(env or {})},
                           stdout=fh if out else None)
    if check and r.returncode != 0:
        raise SystemExit(f"refresh: failed ({r.returncode}): {' '.join(str(c) for c in cmd)}")
    return r.returncode


# -- timing helpers ------------------------------------------------------------


class Quiet:
    max_load, wait_load, force = 8.0, 7200.0, False


def gtime(cmd: list[str]) -> tuple[dict, str]:
    import machine
    machine.wait_for_quiet(Quiet)
    import shutil
    t = shutil.which("time") or "/usr/bin/time"
    r = subprocess.run([t, "-v", *map(str, cmd)], capture_output=True, text=True, cwd=REPO)
    if r.returncode != 0:
        raise SystemExit(f"refresh: failed: {' '.join(map(str, cmd))}\n{r.stderr[-2000:]}")
    e = r.stderr
    el = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", e).group(1)
    wall = sum(float(x) * 60 ** k for k, x in enumerate(reversed(el.split(":"))))
    g = lambda p: float(re.search(p, e).group(1))  # noqa: E731
    return ({"wall": wall, "cpu": g(r"User time \(seconds\): ([\d.]+)") + g(r"System time \(seconds\): ([\d.]+)"),
             "maxrss_mib": round(g(r"Maximum resident set size \(kbytes\): (\d+)") / 1024, 1)}, e)


def houki_phases(log: Path) -> dict:
    """load and scan seconds (the passes summed) from houki's <out>.log, and
    the rows read and loci kept ("Input")."""
    out = {}
    if log.exists():
        for line in log.read_text().splitlines():
            m = re.match(r"\s+(rows read|loci kept)\s+([\d,]+)", line)
            if m:
                out["rows" if m.group(1) == "rows read" else "loci"] = int(m.group(2).replace(",", ""))
            # "0.45 s", or past a minute "4 min 12 s"
            m = re.match(r"\s+(load|scan|normalise|total)\s+(?:(\d+) min )?([\d.]+) s", line)
            if m:  # one scan line per pass: summed
                x = 60 * int(m.group(2) or 0) + float(m.group(3))
                out[m.group(1)] = out.get(m.group(1), 0) + x if m.group(1) == "scan" else x
    return out


def load(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def save(path: Path, d: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(d, indent=1))
    tmp.replace(path)


def repeat(db: dict, path: Path, key: str, cmd: list[str], n: int, log: Path | None = None,
           version: str = "") -> None:
    """n timed runs of `cmd` into db[key]["runs"], resuming."""
    rec = db.setdefault(key, {"cmd": " ".join(map(str, cmd)), "runs": []})
    while len(rec["runs"]) < n:
        r, _ = gtime(cmd)
        if log:
            r.update(houki_phases(log))
        r["date"] = datetime.date.today().isoformat()
        if version:
            r["version"] = version
        rec["runs"].append(r)
        save(path, db)
        say(f"  {key}: {r['wall']:.2f} s, {r['maxrss_mib']} MiB")


# -- stages --------------------------------------------------------------------


def st_fixtures(a) -> None:
    if "selscan" not in a.tools and "rehh" not in a.tools:
        return say("fixtures: neither selscan nor rehh named, skipped")
    if "selscan" in a.tools:
        sh(["sh", "bench/regen_fixtures.sh"])
    if "rehh" in a.tools:
        sh(["Rscript", "bench/regen_rehh.R", "tests/fixtures/tiny.vcf",
            "tests/fixtures/tiny.rehh.rsb.tsv.gz"])
    diff = subprocess.run(["git", "diff", "--stat", "--", "tests/fixtures"], cwd=REPO,
                          capture_output=True, text=True).stdout.strip()
    say("fixtures: " + (f"CHANGED, review before committing:\n{diff}" if diff else "unchanged"))


def st_test(a) -> None:
    sh(["make", "test"])


def st_compat(a) -> None:
    sh([PY, "-I", "bench/compat.py", "run", *QUIET])
    import compat
    rep = compat.W / "report.txt"
    sh([PY, "-I", "bench/compat.py", "report"], out=rep)
    s = compat.summary()
    say(f"compat: {compat.W.relative_to(REPO)}; report in report.txt; failed jobs: {s['failed'] or 'none'}")


def st_tools(a) -> None:
    tools = ",".join(["houki", *[t for t in a.tools if t != "houki"]])
    base = [PY, "-I", "bench/tools.py", "run", "--tools", tools, *QUIET]
    # Runs under 30 s are repeated (best of three): many of houki's last
    # well under a second, where one run on a shared machine is noise.
    rep = ["--repeats", "3", "--repeat-under", "30"]
    sh(base + ["--sets", "chicken,human", "--threads", "1,44", *rep])
    sh(base + ["--sets", "chicken", "--units", "chicken_chr10", "--threads", "2,4,8,16,22,32,64,88", *rep])
    sims = ",".join(f"m{m}" for m in (10, 20, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 25000,
                                      50000, 100000, 250000, 500000, 1000000))
    sh(base + ["--sets", "sim", "--threads", "1", "--one-thread", sims, "--repeats", "3",
               "--repeat-under", "30", "--timeout", "10800"])
    # The same ladder at more threads (README lead, docs/figures/haplotypes).
    for t in ("44", "22", "8"):
        sh(base + ["--sets", "sim", "--threads", t, "--one-thread", sims, "--repeats", "3",
                   "--repeat-under", "30", "--timeout", "10800"])


def st_h2h(a) -> None:
    if "selscan" not in a.tools:
        return say("h2h: selscan not named, skipped")
    v = pins.run_version("selscan")
    plan = [[n, str(REPO / f"data/bench/{n}.vcf"), 1000000, [1, 22, 44, 88], ["selscan"]]
            for n in SIM_PANELS]
    p = RES / "h2h" / "plan.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(plan, indent=1))
    sh([PY, "-I", "bench/headtohead.py", str(RES / "h2h" / f"selscan-{v}.json"), str(p)])


def st_m1(a) -> None:
    d = RES / "m1"
    out = REPO / "out/m1"
    out.mkdir(parents=True, exist_ok=True)
    if "selscan" in a.tools:
        v = pins.run_version("selscan")
        p = d / f"selscan-{v}.json"
        db = load(p)
        if "ihs/1" not in db:
            say(f"m1: selscan {v} --ihs over the 1M panel at one thread (hours)")
            r, err = gtime([pins.selscan_bin(), "--ihs", "--pmap", "--maf", "0.05", "--cutoff", "0.05",
                            "--vcf", M1_PANEL, "--threads", "1", "--out", out / f"selscan-{v}"])
            r.update(date=datetime.date.today().isoformat(), version=v)
            r["loci"] = sum(1 for _ in open(out / f"selscan-{v}.ihs.out")) - 1
            db["ihs/1"] = r
            save(p, db)
            say(f"  selscan 1M: {r['wall']:.0f} s, {r['maxrss_mib'] / 1024:.1f} GiB")
    v = pins.run_version("houki")
    p = d / f"houki-{v}.json"
    db = load(p)
    h = pins.houki_bin()
    o = out / "houki"
    for key, flags, t, n in (("ihs/1", ["--ihs"], 1, 2), ("ihs,nsl/1", ["--ihs", "--nsl"], 1, 3),
                             ("ihs,nsl/22", ["--ihs", "--nsl"], 22, 3)):
        repeat(db, p, key, [h, *flags, M1_PANEL, "--no-norm", "--threads", str(t), "--out", o], n,
               log=Path(f"{o}.log"), version=v)
    sv = pins.run_version("selscan")
    sel = out / f"selscan-{sv}.ihs.out"
    if sel.exists() and (db.get("concordance") or {}).get("selscan_version") != sv:
        db["concordance"] = m1_concordance(Path(f"{o}.ihs.out"), sel)
        db["concordance"].update(selscan_version=sv, date=datetime.date.today().isoformat())
        save(p, db)
    say(f"m1 concordance: {db.get('concordance')}")


def m1_concordance(houki_out: Path, selscan_out: Path) -> dict:
    """houki's iHS output against selscan's on the 1M panel, by position."""
    def read(path):
        with open(path) as f:
            head = f.readline().split()
            ix = {k: i for i, k in enumerate(head)}
            if "pos" not in ix:  # selscan's plain layout: id pos freq ihh1 ihh0 ihs
                f.seek(0)
                ix = {"pos": 1, "freq": 2, "ihh1": 3, "ihh0": 4, "ihs": 5}
            return {int(t[ix["pos"]]): (float(t[ix["freq"]]), float(t[ix["ihh1"]]), float(t[ix["ihh0"]]),
                                        float(t[ix["ihs"]])) for t in (ln.split() for ln in f)}
    h, s = read(houki_out), read(selscan_out)
    shared = h.keys() & s.keys()
    rel = lambda a, b: abs(a - b) / abs(b) if b else abs(a - b)  # noqa: E731
    lo, hi = min(h), max(h)
    only = sorted(h.keys() - s.keys())
    return {"selscan": len(s), "houki": len(h), "shared": len(shared),
            "selscan_only": len(s.keys() - h.keys()), "houki_only": len(only),
            "houki_only_far_from_ends": sum(min(p - lo, hi - p) > 1_000_000 for p in only),
            "freq_differs": sum(abs(h[k][0] - s[k][0]) > 1e-6 for k in shared),
            "ihh_rel_max": max((max(rel(h[k][1], s[k][1]), rel(h[k][2], s[k][2])) for k in shared), default=0),
            "ihs_abs_max": max((abs(h[k][3] - s[k][3]) for k in shared), default=0)}


def st_large(a) -> None:
    """houki on the chromosome-scale panels: one run per job and file, kept
    per file so that the 22-chromosome genome resumes where it stopped."""
    v = pins.run_version("houki")
    p = RES / "large" / f"houki-{v}.json"
    db = load(p)
    h = pins.houki_bin()
    (REPO / "out/large").mkdir(parents=True, exist_ok=True)
    for name, (files, jobs) in LARGE.items():
        o = REPO / f"out/large/refresh-{name}"
        vcfs = files()
        if not vcfs:
            say(f"large: {name}: no panel (bench/scale_sim.py), skipped")
            continue
        for flags, t in jobs:
            key = f"{name}/{','.join(f.lstrip('-') for f in flags)}/{t}"
            rec = db.setdefault(key, {"cmd": f"houki {' '.join(flags)} <vcf> --no-norm --threads {t}",
                                      "files": {}})
            for vcf in vcfs:
                stem = vcf.name.removesuffix(".vcf.gz")
                if stem in rec["files"]:
                    continue
                r, _ = gtime([h, *flags, vcf, "--no-norm", "--threads", str(t), "--out", o])
                r.update(houki_phases(Path(f"{o}.log")))
                r.update(date=datetime.date.today().isoformat(), version=v, vcf_bytes=vcf.stat().st_size)
                rec["files"][stem] = r
                save(p, db)
                say(f"  {key} {stem}: {r['wall']:.0f} s, {r['maxrss_mib'] / 1024:.1f} GiB")
    if "selscan" in a.tools:
        large_selscan(v, h)


def large_selscan(hv: str, h: str) -> None:
    """selscan --ihs on the 250 Mb panel at 44 threads, and houki's iHS
    against it, by position."""
    vcfs = LARGE["chr250"][0]()
    if not vcfs:
        return
    vcf = vcfs[0]
    sv = pins.run_version("selscan")
    p = RES / "large" / f"selscan-{sv}.json"
    db = load(p)
    so = REPO / f"out/large/selscan-{sv}-chr250"
    if "chr250/ihs/44" not in db:
        say(f"large: selscan {sv} --ihs on the 250 Mb panel at 44 threads (hours)")
        r, _ = gtime([pins.selscan_bin(), "--ihs", "--pmap", "--maf", "0.05", "--cutoff", "0.05",
                      "--vcf", vcf, "--threads", "44", "--out", so])
        r.update(date=datetime.date.today().isoformat(), version=sv,
                 loci=sum(1 for _ in open(f"{so}.ihs.out")) - 1)
        db["chr250/ihs/44"] = r
        save(p, db)
        say(f"  selscan chr250: {r['wall']:.0f} s, {r['maxrss_mib'] / 1024:.1f} GiB")
    c = db.get("concordance") or {}
    if c.get("houki_version") != hv and Path(f"{so}.ihs.out").exists():
        ho = REPO / "out/large/houki-chr250-ihs"
        if not Path(f"{ho}.ihs.out").exists():  # untimed: only the output is needed
            sh([h, "--ihs", vcf, "--no-norm", "--threads", "44", "--out", ho])
        db["concordance"] = m1_concordance(Path(f"{ho}.ihs.out"), Path(f"{so}.ihs.out"))
        db["concordance"].update(houki_version=hv, date=datetime.date.today().isoformat())
        save(p, db)
    say(f"large concordance: {db.get('concordance')}")


def st_houki(a) -> None:
    v = pins.run_version("houki")
    p = RES / "houki" / f"{v}.json"
    db = load(p)
    h = pins.houki_bin()
    o = REPO / "out/refresh/genome"
    o.parent.mkdir(parents=True, exist_ok=True)
    for t in (22, 44, 88):
        repeat(db, p, f"ihs-no-norm/{t}", [h, "--ihs", GENOME, "--no-norm", "--threads", str(t),
                                            "--out", o], 5, log=Path(f"{o}.log"), version=v)
    for name, flags in (("ihs", ["--ihs"]), ("ihs,nsl", ["--ihs", "--nsl"]),
                        ("ihs,nsl,ihh12,h12", ["--ihs", "--nsl", "--ihh12", "--h12"])):
        repeat(db, p, f"defaults/{name}/44", [h, *flags, GENOME, "--threads", "44", "--out", o], 5,
               log=Path(f"{o}.log"), version=v)
    repeat(db, p, "defaults/ihs/1", [h, "--ihs", GENOME, "--threads", "1", "--out", o], 3,
           log=Path(f"{o}.log"), version=v)
    sh([PY, "-I", "bench/plots.py", "measure", *QUIET])

# Statistic sets of stage `stats`: name -> flags. XP sets get --pop/--ref-pop.
STATS = (
    ("ihs", ["--ihs"]), ("nsl", ["--nsl"]), ("ihs,nsl", ["--ihs", "--nsl"]),
    ("ihh12", ["--ihh12"]), ("h12", ["--h12"]),
    ("ihs,nsl,ihh12,h12", ["--ihs", "--nsl", "--ihh12", "--h12"]),
    ("xpehh", ["--xpehh"]), ("xpnsl", ["--xpnsl"]), ("rsb", ["--rsb"]),
    ("xpehh,xpnsl", ["--xpehh", "--xpnsl"]), ("xpehh,xpnsl,rsb", ["--xpehh", "--xpnsl", "--rsb"]),
    ("xpehh,xpnsl,rsb/separate", ["--xpehh", "--xpnsl", "--rsb", "--separate-passes"]),
    ("unphased/ihs", ["--unphased", "--ihs"]), ("unphased/ihs,nsl", ["--unphased", "--ihs", "--nsl"]),
    ("unphased/rsb", ["--unphased", "--rsb"]),
    ("unphased/xpehh,xpnsl,rsb", ["--unphased", "--xpehh", "--xpnsl", "--rsb"]),
)
STATS_INPUTS = (("chr10", REPO / "data/bench/real_chr/chr10.vcf", 1), ("genome", GENOME, 44))


def two_pops(vcf: Path, out: Path) -> list[str]:
    """--pop/--ref-pop files: the first half of the VCF's samples and the rest."""
    import gzip
    with (gzip.open if vcf.suffix == ".gz" else open)(vcf, "rt") as fh:
        names = next(ln for ln in fh if ln.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
    half = len(names) // 2
    a, b = Path(f"{out}.pop.txt"), Path(f"{out}.ref.txt")
    a.write_text("\n".join(names[:half]) + "\n")
    b.write_text("\n".join(names[half:]) + "\n")
    return ["--pop", str(a), "--ref-pop", str(b)]


def st_stats(a) -> None:
    v = pins.run_version("houki")
    p = RES / "perstat" / f"houki-{v}.json"
    db = load(p)
    h = pins.houki_bin()
    o = REPO / "out/refresh/stats"
    o.parent.mkdir(parents=True, exist_ok=True)
    for unit, vcf, t in STATS_INPUTS:
        if not vcf.exists():
            say(f"stats: {vcf} missing, {unit} skipped")
            continue
        pops = two_pops(vcf, o)
        pin = ["taskset", "-c", "4"] if t == 1 else []
        for name, flags in STATS:
            xp = pops if any(f in flags for f in ("--xpehh", "--xpnsl", "--rsb")) else []
            repeat(db, p, f"{unit}/{name}/{t}",
                   [*pin, h, *flags, *xp, vcf, "--no-norm", "--threads", str(t), "--out", o], 5,
                   log=Path(f"{o}.log"), version=v)


def st_reproduce(a) -> None:
    sv, hv = pins.run_version("selscan"), pins.run_version("houki")
    out = RES / "reproduce" / f"selscan-{sv}_houki-{hv}.txt"
    # Runs for a new selscan, and for a new houki label (the docs read this
    # pair's record), but not again for the same pair.
    if "selscan" not in a.tools and out.exists():
        return say("reproduce: selscan not named and this pair is recorded, skipped")
    d = REPO / "data/bench/reproduce"
    d.mkdir(parents=True, exist_ok=True)
    src = REPO / "data/bench/1kGP/YRI.chr22.snps.vcf.gz"
    if src.exists() and not (d / src.name).exists():
        (d / src.name).symlink_to(src)
    import machine
    machine.wait_for_quiet(Quiet)
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        sh(["sh", "scripts/reproduce.sh", d, "44"],
           env={"HOUKI": pins.houki_bin(), "SELSCAN": pins.selscan_bin()}, out=out)
        meta = {"date": datetime.date.today().isoformat(), "threads": 44, "selscan": sv, "houki": hv}
        out.with_suffix(".json").write_text(json.dumps(meta, indent=1))
    say("reproduce:\n" + out.read_text())


def st_figures(a) -> None:
    sh([PY, "-I", "bench/plots.py", "draw"])


def st_docs(a) -> None:
    sh([PY, "-I", "bench/docgen.py", "collect"])
    sh([PY, "-I", "bench/docgen.py", "write"])
    diff = subprocess.run(["git", "diff", "--stat", "--", "README.md", "docs"], cwd=REPO,
                          capture_output=True, text=True).stdout.strip()
    say("docs: " + (f"changed:\n{diff}" if diff else "unchanged"))


def summary(a, t0: float) -> None:
    say(f"refresh finished in {(time.time() - t0) / 3600:.1f} h; versions "
        + ", ".join(f"{t} {pins.run_version(t)}" for t in pins.TOOLS))
    try:
        import compat
        s = compat.summary()
        say(f"compat failed jobs: {s['failed'] or 'none'} (expected: {compat.EXPECTED_FAIL})")
        rep = compat.W / "report.txt"
        if rep.exists():
            bad = [ln for ln in rep.read_text().splitlines()
                   if ("DIFFERENT" in ln or "FAILED" in ln or re.search(r"differs [1-9]", ln))
                   and ln.strip() != f"FAILED jobs: {sorted(compat.EXPECTED_FAIL)}"]
            say("compat: " + ("houki and selscan agree on every check" if not bad else
                              "REVIEW:\n" + "\n".join(bad)))
    except Exception as e:  # noqa: BLE001
        say(f"compat summary unavailable: {e}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tools", default="selscan,hapbin,rehh")
    ap.add_argument("--stages", default=",".join(STAGES))
    ap.add_argument("--list", action="store_true", help="print the stages and exit")
    a = ap.parse_args()
    if a.list:
        print("\n".join(STAGES))
        return 0
    a.tools = [t for t in a.tools.split(",") if t]
    stages = [s for s in a.stages.split(",") if s]
    for s in stages:
        if s not in STAGES:
            sys.exit(f"unknown stage {s}; one of {', '.join(STAGES)}")
    pins.check_pinned([t for t in a.tools if t in ("selscan", "hapbin", "rehh")])
    t0 = time.time()
    say(f"refresh: tools {', '.join(a.tools)}; stages {', '.join(stages)}")
    for s in STAGES:
        if s in stages:
            say(f"== {s}")
            globals()[f"st_{s}"](a)
    summary(a, t0)
    logf = RES / "refresh" / f"{datetime.datetime.now():%Y-%m-%dT%H%M}.log"
    logf.parent.mkdir(parents=True, exist_ok=True)
    logf.write_text("\n".join(log_lines) + "\n")
    print(f"log: {logf.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
