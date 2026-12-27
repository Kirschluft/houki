#!/usr/bin/env python3
"""Re-run every comparison and benchmark the docs report, against the tool
versions pinned in bench/tools.json, then regenerate the docs' numbers.

    make refresh [TOOLS=selscan] [STAGES=tools,docs]
    python3 bench/refresh.py [--tools selscan,gensel,...] [--stages ...] [--list]

Stages, in order (each resumes: the scripts it calls skip every job that
already has a record for the versions that would run):

  fixtures  regenerate the selscan references in tests/fixtures/
            (bench/regen_fixtures.sh) and rehh's (bench/regen_rehh.R);
            the diff is for review
  test      `make test`
  baseline  houki on the simulated panels, into bench/baseline.json
            (`make baseline`), when the file was recorded by another houki
  compat    every statistic against selscan on real data (bench/compat.py)
  tools     the tool comparison (bench/tools.py): chicken and YRI at 1 and
            44 threads, the chicken chr10 thread ladder, the simulated
            haplotype ladder at 1, 8, 22 and 44 threads
  h2h       selscan, with each engine named, on the simulated panels dense,
            mid, cohort, long at 1/22/44/88 threads (bench/headtohead.py;
            houki's side is bench/baseline.json)
  scenarios the cases of bench/scenarios.py: all individuals of one
            chromosome, two populations, 26 populations of one file, and
            the reach of a curve (selscan's classic engine: stage `classic`)
  phases    load and scan apart, by each tool's own timers (bench/phases.py):
            chicken chr10, YRI chr22 and 100,000 haplotypes at 1 and 44
            threads, 1,000,000 haplotypes at 44
  m1        the 1,000,000-haplotype panel: houki at 1 and 22 threads, and
            iHS by selscan, gensel and tidygensel at 1 and 22 threads, each
            under a time limit, with its agreement with houki
  large     houki alone on the chromosome-scale simulated panels, where they
            exist (bench/scale_sim.py): 1,000,000 haplotypes on 250 Mb at
            44, 22 and 1 threads, and on the 22 autosomes (--genome; one
            file per chromosome, summed) at 44 threads; one run each.
            Then iHS by selscan and gensel on the 250 Mb panel at 44
            threads, and their agreement with houki. tidygensel is left
            out: its file-backed genotypes of that panel are about 0.9 TB
  classic   selscan's classic engine where it takes hours: the cases of
            bench/scenarios.py, the 1M panel at one thread and the 250 Mb
            panel at 44. Not in the default stages, so that everything else
            is recorded first: `--stages classic,figures,docs`
  houki     houki alone: the chicken genome as one file, and the thread
            ladder of the figures (bench/plots.py measure)
  stats     houki alone, each statistic and the combinations that share or
            add passes: chicken chr10 at one thread, the chicken genome at
            44 threads (--no-norm, five runs each)
  reproduce scripts/reproduce.sh on 1000 Genomes chr22 at 44 threads
  figures   docs/figures/ (bench/plots.py draw)
  docs      docs/data/results.json from bench/results/, then the generated
            blocks of README.md and docs/ (bench/docgen.py)

`--tools` names the other tools whose versions are new (default: all).
selscan-classic is selscan's binary with `--algorithm classic` and
tidygensel the R package around gensel's kernel; each has its own records.
houki's jobs run wherever its version label (its output fingerprint) has
no record yet. Stages that concern none of the named tools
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
STAGES = ("fixtures", "test", "baseline", "compat", "tools", "h2h", "scenarios", "phases", "m1", "houki", "stats",
          "large", "classic", "reproduce", "figures", "docs")
# Run only when named: hours of selscan's classic engine.
OPTIONAL = ("classic",)
OTHERS = tuple(t for t in pins.TOOLS if t != "houki")
# Time limits of the other tools' jobs on the 1M panel and the 250 Mb panel,
# in seconds. A job over its limit is recorded as stopped and not run again.
M1_LIMIT, LARGE_LIMIT = 4 * 3600, 8 * 3600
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


class Stopped(RuntimeError):
    """A job that failed or ran past its limit, where that is recorded
    instead of ending the refresh."""


def gtime(cmd: list[str], limit: float | None = None) -> tuple[dict, str]:
    """One timed run on a quiet machine with nothing left to write to disk.
    With `limit` (seconds) a run that fails or takes longer raises Stopped;
    without it a failure ends the refresh."""
    import machine
    machine.wait_for_quiet(Quiet)
    machine.flush_disk()
    import shutil
    t = shutil.which("time") or "/usr/bin/time"
    p = subprocess.Popen([t, "-v", *map(str, cmd)], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True, cwd=REPO, start_new_session=True)
    try:
        out, err = p.communicate(timeout=limit)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, 9)
        p.communicate()
        raise Stopped(f"stopped after {limit:.0f} s")
    r = subprocess.CompletedProcess(cmd, p.returncode, out, err)
    if r.returncode != 0:
        if limit:
            raise Stopped(f"failed ({r.returncode}): {r.stderr[-500:]}")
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


def st_baseline(a) -> None:
    """bench/baseline.json, as `make baseline` records it, unless the
    current houki already recorded it."""
    base = load(REPO / "bench/baseline.json")
    v = pins.run_version("houki")
    if base.get("meta", {}).get("houki") == v:
        return say(f"baseline: recorded by houki {v}, skipped")
    new = RES / "baseline_new.json"
    sh([PY, "-I", "bench/run.py", "--tier", "all", "--min-repeats", "7", "--out", new, *QUIET])
    sh([PY, "-I", "bench/compare.py", new, "--update"])
    say(f"baseline: bench/baseline.json recorded by houki {v}; commit it with the docs")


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
    # Every job has a limit of three hours: one over it is recorded as
    # stopped and not run again.
    rep = ["--repeats", "3", "--repeat-under", "30", "--timeout", "10800"]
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
    engines = [t for t in pins.SELSCAN_ENGINE if t in a.tools]
    if not engines:
        return say("h2h: selscan not named, skipped")
    v = pins.run_version("selscan")
    for tool in engines:
        plan = [[n, str(REPO / f"data/bench/{n}.vcf"), 1000000, [1, 22, 44, 88], [tool]]
                for n in SIM_PANELS]
        p = RES / "h2h" / f"plan-{tool}.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(plan, indent=1))
        sh([PY, "-I", "bench/headtohead.py", str(RES / "h2h" / f"{tool}-{v}.json"), str(p)])


def st_scenarios(a, classic: bool = False) -> None:
    """The cases of bench/scenarios.py. selscan's classic engine takes hours
    on them and runs in stage `classic`, with a longer limit per job."""
    if classic:
        tools, limit = "houki,selscan-classic", "7200"
    else:
        tools = ",".join(["houki", *[t for t in a.tools if t in ("selscan", "gensel", "tidygensel")]])
        limit = "3600"
    sh([PY, "-I", "bench/scenarios.py", "run", "--tools", tools, "--repeats", "3", "--repeat-under", "30",
        "--timeout", limit, *QUIET])
    rep = RES / "scenarios" / "report.txt"
    sh([PY, "-I", "bench/scenarios.py", "report"], out=rep)
    say(f"scenarios: report in {rep.relative_to(REPO)}")


def st_phases(a) -> None:
    """Each tool's load and scan apart, on the inputs stage `tools` prepared.
    A job runs where its tool's version has no record yet."""
    import phases
    tools = ",".join(["houki", *[t for t in a.tools if t in phases.TOOLS]])
    sh([PY, "-I", "bench/phases.py", "run", "--tools", tools, *QUIET])


def other_ihs(tool: str, vcf: Path, t: int, out: Path) -> tuple[list, Path]:
    """One other tool's iHS over a whole simulated panel, with houki's
    settings (MAF 0.05, cutoff 0.05, physical distance), and its output."""
    if tool in pins.SELSCAN_ENGINE:
        return ([pins.selscan_bin(), "--ihs", "--pmap", *pins.SELSCAN_ENGINE[tool], "--maf", "0.05",
                 "--cutoff", "0.05", "--vcf", vcf, "--threads", str(t), "--out", out],
                Path(f"{out}.ihs.out"))
    if tool == "gensel":
        return (["gensel", "ihs", "--vcf", vcf, "--pmap", "--threads", str(t), "--out", out],
                Path(f"{out}.ihs.tsv"))
    import tools
    script = out.parent / "tidygensel_ihs.R"
    script.write_text(tools.TIDYGENSEL_R)
    return (["Rscript", script, vcf, str(t), f"{out}.tsv", REPO / "data/bench/tools/tmp"], Path(f"{out}.tsv"))


def other_job(db: dict, path: Path, key: str, tool: str, vcf: Path, t: int, out: Path, limit: float) -> None:
    """One timed run of another tool into db[key], or the record that it was
    stopped. Either way the job is not run again for this version."""
    if key in db:
        return
    v = pins.run_version(tool)
    cmd, result = other_ihs(tool, vcf, t, out)
    say(f"{tool} {v} --ihs on {vcf.name} at {t} thread{'s' if t > 1 else ''} (limit {limit / 3600:.0f} h)")
    rec = {"date": datetime.date.today().isoformat(), "version": v}
    try:
        r, err = gtime(cmd, limit)
    except Stopped as e:
        db[key] = {**rec, "stopped": str(e)}
        save(path, db)
        return say(f"  {key}: {e}")
    m = re.search(r"TIDYGENSEL read=([\d.]+) scan=([\d.]+)", err)
    if m:
        r["read"], r["scan"] = float(m.group(1)), float(m.group(2))
    import scenarios
    r["loci"] = len(scenarios.read_pairs(result, "ihs"))
    db[key] = {**r, **rec}
    save(path, db)
    say(f"  {key}: {r['wall']:.0f} s, {r['maxrss_mib'] / 1024:.1f} GiB")


def agreement_with(houki_out: Path, tool: str, result: Path) -> dict:
    """houki's iHS against another tool's over a panel, by position: the
    exact comparison for selscan's layout, the integrals for the others."""
    if tool in pins.SELSCAN_ENGINE:
        return m1_concordance(houki_out, result)
    import scenarios
    return scenarios.agree(scenarios.read_pairs(houki_out, "ihs"), scenarios.read_pairs(result, "ihs"))


def st_m1(a) -> None:
    d = RES / "m1"
    out = REPO / "out/m1"
    out.mkdir(parents=True, exist_ok=True)
    v = pins.run_version("houki")
    p = d / f"houki-{v}.json"
    db = load(p)
    h = pins.houki_bin()
    o = out / "houki"
    for key, flags, t, n in (("ihs/1", ["--ihs"], 1, 2), ("ihs,nsl/1", ["--ihs", "--nsl"], 1, 3),
                             ("ihs,nsl/22", ["--ihs", "--nsl"], 22, 3)):
        repeat(db, p, key, [h, *flags, M1_PANEL, "--no-norm", "--threads", str(t), "--out", o], n,
               log=Path(f"{o}.log"), version=v)
    ho = out / f"houki-{v}-ihs"
    for tool in [t for t in a.tools if t in ("selscan", "gensel", "tidygensel")]:
        m1_other(tool, [22, 1], h, ho, v)
    say(f"m1 concordance: {load(p).get('concordance')}")


def m1_other(tool: str, threads: list[int], h: str, ho: Path, hv: str) -> None:
    """Another tool's iHS on the 1M panel, and houki's iHS against it."""
    tv = pins.run_version(tool)
    tp = RES / "m1" / f"{tool}-{tv}.json"
    tdb = load(tp)
    result = None
    for t in threads:
        to = REPO / "out/m1" / f"{tool}-{tv}.t{t}"
        other_job(tdb, tp, f"ihs/{t}", tool, M1_PANEL, t, to, M1_LIMIT)
        if "wall" in tdb[f"ihs/{t}"] and result is None:
            result = other_ihs(tool, M1_PANEL, t, to)[1]
    if result is None or not result.exists() or (tdb.get("concordance") or {}).get("houki_version") == hv:
        return
    if not Path(f"{ho}.ihs.out").exists():  # untimed: only the output is needed
        sh([h, "--ihs", M1_PANEL, "--no-norm", "--threads", "22", "--out", ho])
    tdb["concordance"] = agreement_with(Path(f"{ho}.ihs.out"), tool, result)
    tdb["concordance"].update(houki_version=hv, date=datetime.date.today().isoformat())
    save(tp, tdb)
    say(f"m1 {tool} against houki: {tdb['concordance']}")
    if tool == "selscan":  # the docs read it from houki's record
        hp = RES / "m1" / f"houki-{hv}.json"
        hdb = load(hp)
        hdb["concordance"] = {**tdb["concordance"], "selscan_version": tv}
        save(hp, hdb)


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
    for tool in [t for t in a.tools if t in ("selscan", "gensel")]:
        large_other(tool, v, h)
    if "tidygensel" in a.tools:
        say("large: tidygensel left out (about 0.9 TB of file-backed genotypes on the 250 Mb panel)")


def large_other(tool: str, hv: str, h: str) -> None:
    """Another tool's iHS on the 250 Mb panel at 44 threads, and houki's
    iHS against it, by position."""
    vcfs = LARGE["chr250"][0]()
    if not vcfs:
        return
    vcf = vcfs[0]
    tv = pins.run_version(tool)
    p = RES / "large" / f"{tool}-{tv}.json"
    db = load(p)
    so = REPO / f"out/large/{tool}-{tv}-chr250"
    other_job(db, p, "chr250/ihs/44", tool, vcf, 44, so, LARGE_LIMIT)
    result = other_ihs(tool, vcf, 44, so)[1]
    c = db.get("concordance") or {}
    if c.get("houki_version") != hv and "wall" in db["chr250/ihs/44"] and result.exists():
        ho = REPO / "out/large/houki-chr250-ihs"
        if not Path(f"{ho}.ihs.out").exists():  # untimed: only the output is needed
            sh([h, "--ihs", vcf, "--no-norm", "--threads", "44", "--out", ho])
        db["concordance"] = agreement_with(Path(f"{ho}.ihs.out"), tool, result)
        db["concordance"].update(houki_version=hv, date=datetime.date.today().isoformat())
        save(p, db)
    say(f"large {tool} against houki: {db.get('concordance')}")


def st_classic(a) -> None:
    """selscan's classic engine on the cases of bench/scenarios.py, on the
    1M panel at one thread and on the 250 Mb panel at 44, after everything
    else."""
    st_scenarios(a, classic=True)
    v = pins.run_version("houki")
    h = pins.houki_bin()
    m1_other("selscan-classic", [1], h, REPO / "out/m1" / f"houki-{v}-ihs", v)
    large_other("selscan-classic", v, h)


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
    ap.add_argument("--tools", default=",".join(OTHERS))
    ap.add_argument("--stages", default=",".join(s for s in STAGES if s not in OPTIONAL))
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
    for t in a.tools:
        if t not in OTHERS:
            sys.exit(f"unknown tool {t}; one of {', '.join(OTHERS)}")
    pins.check_pinned(a.tools)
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
