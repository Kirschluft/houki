#!/usr/bin/env python3
"""houki against the other EHH tools on iHS: selscan (both engines), gensel,
tidygensel, hapbin and rehh.

    bench/tools.py prepare [--sets chicken,human]
    bench/tools.py run     [--sets ...] [--tools ...] [--threads 1,44] [--one-thread chr10,chr22]
                           [--units ...] [--repeats N --repeat-under S] [--timeout S]
    bench/tools.py report  [--sets ...] [--use selscan=3.0.1,...]
    bench/tools.py summary [--use ...]          # JSON for bench/docgen.py

Every tool reads the same sites: per chromosome, biallelic SNPs, every
position that occurs more than once dropped (as houki and selscan do), and
MAF >= 0.05, written as one VCF (`prepare`). hapbin reads IMPUTE haplotypes
and a map instead, made from that VCF (`prepare`, timed and reported as the
conversion). Each tool runs once per chromosome; a genome's figures are the
sums. Settings are the same where the tools have them: EHH cutoff 0.05,
gaps over 20 kb scaled, curves stopped 1 Mb from the core (rehh has no such
bound), loci whose curve reaches a chromosome end not scored.

  houki    --ihs --no-norm (unstandardised, as the others' raw output)
  selscan  --ihs --pmap (the version pinned in bench/tools.json), with its
           default engine, the PBWT from 3.2.0 on
  selscan-classic
           the same binary with --algorithm classic, the engine of every
           version before 3.2.0
  gensel   ihs --pmap --skip-missing-sites (its iHS is standardised in the
           same run)
  tidygensel
           gen_tibble(parser = "cpp", phased = TRUE, names_as_int = TRUE),
           then loci_ihs(map = "physical") with the same settings; the
           import and the scan are timed apart inside R, as rehh's, and the
           file-backed genotypes (one byte per genotype) are written to
           data/bench/tools/tmp and removed afterwards
  hapbin   ihsbin --cutoff 0.05 --minmaf 0.05 --scale 20000 --max-extend 1000000
           --binom (EHH from pairs, as the others; its default is frequency
           squared), OMP_NUM_THREADS threads (its iHS is standardised too)
  rehh     data2haplohh(polarize_vcf = FALSE), then scan_hh(limehh = 0.05,
           scalegap = 20000, lower_ehh_y_bound = 0, threads); its read and its
           scan are timed apart inside R

`run` times each job with GNU time -v, one at a time, after the machine is
quiet (bench/machine.py), and adds it to bench/results/tools/runs.json under
the tool's version as read at run time (bench/pins.py), with the date and
the machine. Records and outputs are kept per tool and version, so after a
new selscan only selscan's jobs run again; houki's version label includes a
fingerprint of its output, so houki's run again only when that changes
(or with --rerun). `summary` writes the figures docs/data/results.json
takes; `report` prints the markdown tables
of docs/benchmarks.md, "Real data": time and memory per set and thread
count, and agreement with houki (shared loci, Pearson r of ln(iHH1/iHH0),
which removes the tools' differing log bases and signs, and the median
relative difference in iHH).

The human panel (1000 Genomes, YRI) is public real input of a known size.
Nothing is inferred about the population.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import json
import math
import os
import platform
import re
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
import pins  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data/bench"
WORK = REPO / "data/bench/tools"
RESULTS = REPO / "bench/results/tools"
OUT = RESULTS / "out"
TIME = shutil.which("time") or "/usr/bin/time"
HOUKI = pins.houki_bin()
SELSCAN = pins.selscan_bin()
TOOLS = pins.TOOLS
DB = RESULTS / "runs.json"

KGP = DATA / "1kGP"
KGP_PANEL = "1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"

TIDYGENSEL_R = r"""
suppressMessages({library(tidypopgen); library(tidygensel)})
a <- commandArgs(TRUE)
n <- as.integer(a[2])
d <- tempfile("tidygensel", tmpdir = a[4])
dir.create(d, recursive = TRUE)
t0 <- proc.time()[["elapsed"]]
x <- gen_tibble(a[1], backingfile = file.path(d, "gt"), parser = "cpp", phased = TRUE,
                names_as_int = TRUE, quiet = TRUE, n_cores = n)
t1 <- proc.time()[["elapsed"]]
s <- loci_ihs(x, maf = 0.05, cutoff = 0.05, max_extend = 1e6, gap_scale = 20000,
              max_gap = 2e5, map = "physical", phased = TRUE, n_cores = n)
t2 <- proc.time()[["elapsed"]]
s <- s[!is.na(s$ihs), c("position", "ihh1", "ihh0")]
write.table(s, a[3], sep = "	", quote = FALSE, row.names = FALSE)
unlink(d, recursive = TRUE)
cat(sprintf("TIDYGENSEL read=%.3f scan=%.3f
", t1 - t0, t2 - t1), file = stderr())
"""

REHH_R = r"""
suppressMessages(library(rehh))
a <- commandArgs(TRUE)
t0 <- proc.time()[["elapsed"]]
h <- data2haplohh(hap_file = a[1], polarize_vcf = FALSE, vcf_reader = "data.table",
                  verbose = FALSE)
t1 <- proc.time()[["elapsed"]]
s <- scan_hh(h, limehh = 0.05, scalegap = 20000, lower_ehh_y_bound = 0,
             discard_integration_at_border = TRUE, threads = as.integer(a[2]))
t2 <- proc.time()[["elapsed"]]
write.table(s[, c("POSITION", "IHH_A", "IHH_D")], a[3], sep = "\t", quote = FALSE,
            row.names = FALSE)
cat(sprintf("REHH read=%.3f scan=%.3f\n", t1 - t0, t2 - t1), file = stderr())
"""


# -- the sets ------------------------------------------------------------------


def chicken_units() -> list[tuple[str, Path]]:
    """(name, source VCF) per chicken chromosome."""
    return [(f"chicken_{p.stem}", p) for p in sorted((DATA / "real_chr").glob("chr*.vcf"))]


# The empty block every complete BGZF file ends with.
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def complete(p: Path) -> bool:
    """Whether a bgzip file has been written to its end."""
    if not p.exists() or p.stat().st_size < 28:
        return False
    with open(p, "rb") as f:
        f.seek(-28, 2)
        return f.read() == BGZF_EOF


def human_units() -> list[tuple[str, Path]]:
    """(name, source panel) per 1000 Genomes chromosome downloaded so far; a
    file still being written is left for a later run. chrX is release v2
    (its file name says so)."""
    out = []
    for c in [f"chr{k}" for k in range(1, 23)] + ["chrX"]:
        p = KGP / KGP_PANEL.format(chrom=c)
        if c == "chrX":
            p = p.with_name(p.name.replace(".vcf.gz", ".v2.vcf.gz"))
        if complete(p):
            out.append((f"human_{c}", p))
    return out


def human_samples(name: str) -> Path:
    """The YRI samples a human unit keeps: the unrelated ones, and on chrX
    only the females, since males are haploid outside the PARs ("0", "1"),
    which houki and selscan skip."""
    return KGP / ("YRI.unrelated.female.txt" if name == "human_chrX" else "YRI.unrelated.txt")


SIM_PANEL = DATA / "scale/m1000000_l10_u1.vcf.gz"
SIM_SIZES = (10, 20, 50, 100, 250, 500, 1_000, 2_500, 5_000, 10_000, 25_000, 50_000, 100_000,
             250_000, 500_000, 1_000_000)


def sim_units() -> list[tuple[str, Path]]:
    """(name, source VCF) per haplotype count: the first M/2 diploid samples of
    the simulated 1M-haplotype panel (bench/scale_sim.py: msprime, one
    population), its first 1 Mb. Samples are exchangeable, so each subset is
    a sample of the same population over the same region."""
    return [(f"sim_m{m}", WORK / "sim_source" / f"m{m}.vcf.gz") for m in SIM_SIZES]


def sim_sources() -> None:
    """The 1 Mb slice, then each subset cut from the next larger one."""
    d = WORK / "sim_source"
    d.mkdir(parents=True, exist_ok=True)
    top = d / f"m{SIM_SIZES[-1]}.vcf.gz"
    if not top.exists():
        print("sim: slicing the first 1 Mb of the 1M panel", flush=True)
        sh(f"bcftools view -r 1:1-1000000 --threads 8 -Oz -o {top}.part {SIM_PANEL} && mv {top}.part {top}")
    prev = top
    for m in reversed(SIM_SIZES[:-1]):
        out = d / f"m{m}.vcf.gz"
        if not out.exists():
            names = d / f"m{m}.samples"
            names.write_text("".join(f"i{k}\n" for k in range(m // 2)))
            print(f"sim: {m:,} haplotypes", flush=True)
            sh(f"bcftools view -S {names} --threads 8 -Oz -o {out}.part {prev} && mv {out}.part {out}")
        prev = out


def units(sets: list[str]) -> list[tuple[str, Path]]:
    u = []
    if "chicken" in sets:
        u += chicken_units()
    if "human" in sets:
        u += human_units()
    if "sim" in sets:
        u += sim_units()
    return u


# -- prepare -------------------------------------------------------------------


def sh(cmd: str) -> None:
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"failed: {cmd}\n{r.stderr[-3000:]}")


def prepare_unit(name: str, src: Path) -> None:
    """The common VCF, and hapbin's haplotypes and map, of one chromosome."""
    d = WORK / name
    vcf = d / "sites.vcf.gz"
    if (d / "done").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    samples = f"-S {human_samples(name)}" if name.startswith("human") else ""
    snps = d / "snps.vcf.gz"
    sh(f"bcftools view {samples} -m2 -M2 -v snps -Oz -o {snps} {src}")
    # Every position that occurs more than once, as houki and selscan drop.
    sh(f"bcftools query -f '%CHROM\\t%POS\\n' {snps} | uniq -d > {d / 'dups.tsv'}")
    excl = f"-T ^{d / 'dups.tsv'}" if (d / "dups.tsv").stat().st_size else ""
    sh(f"bcftools index -f {snps} && bcftools view {excl} -q 0.05:minor -Oz -o {vcf} {snps}"
       f" && bcftools index -t -f {vcf}")
    snps.unlink()
    Path(str(snps) + ".csi").unlink(missing_ok=True)
    # hapbin: IMPUTE haplotypes (one row per site, alleles space-separated)
    # and a map (chrom, id, genetic position, physical position); positions
    # as selscan --pmap reads them, the genetic column in Mb.
    t = timed_shell(
        f"bcftools query -f '[%GT ]\\n' {vcf} | tr '|' ' ' | sed 's/ $//' > {d / 'sites.hap'}"
        f" && bcftools query -f '%CHROM %CHROM:%POS %POS %POS\\n' {vcf}"
        f" | awk '{{printf \"%s %s %.6f %s\\n\", $1, $2, $3 / 1e6, $4}}' > {d / 'sites.map'}")
    n = int(subprocess.run(["bash", "-c", f"wc -l < {d / 'sites.map'}"], capture_output=True,
                           text=True).stdout)
    (d / "prepare.json").write_text(json.dumps({"loci": n, "hapbin_conversion": t}, indent=1))
    (d / "done").write_text("")
    print(f"{name}: {n:,} loci; hapbin conversion {t['wall']:.1f} s", flush=True)


# -- run -----------------------------------------------------------------------


def parse_time(stderr: str) -> dict:
    h, mi, s = re.search(r"Elapsed \(wall clock\) time.*: (?:(\d+):)?(\d+):([\d.]+)", stderr).groups()
    grab = lambda pat: float(re.search(pat, stderr).group(1))  # noqa: E731
    return {
        "wall": int(h or 0) * 3600 + int(mi) * 60 + float(s),
        "cpu": grab(r"User time \(seconds\): ([\d.]+)") + grab(r"System time \(seconds\): ([\d.]+)"),
        "maxrss_mib": round(grab(r"Maximum resident set size \(kbytes\): (\d+)") / 1024, 1),
    }


class Timeout(RuntimeError):
    pass


def timed(cmd: list[str], env: dict | None = None, timeout: float | None = None) -> tuple[dict, str]:
    """GNU time -v, started from a flushed disk; past `timeout` seconds the
    whole process group is killed."""
    machine.flush_disk()
    p = subprocess.Popen([TIME, "-v", *cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         env={**os.environ, **(env or {})}, start_new_session=True)
    try:
        out, err = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, 9)
        p.communicate()
        raise Timeout(f"{cmd[0]} stopped after {timeout:.0f} s")
    r = subprocess.CompletedProcess(cmd, p.returncode, out, err)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd} failed ({r.returncode}):\n{r.stderr[-3000:]}")
    return parse_time(r.stderr), r.stderr


def timed_shell(cmd: str) -> dict:
    return timed(["bash", "-o", "pipefail", "-c", cmd])[0]


def out_dir(tool: str, version: str) -> Path:
    return OUT / f"{tool}-{version}"


def command(tool: str, name: str, t: int, version: str) -> tuple[list[str], dict, Path]:
    d = WORK / name
    out = out_dir(tool, version) / f"{name}.t{t}"
    if tool == "houki":
        return ([HOUKI, "--ihs", str(d / "sites.vcf.gz"), "--no-norm", "--threads", str(t),
                 "--out", str(out)], {}, Path(f"{out}.ihs.out"))
    if tool in pins.SELSCAN_ENGINE:
        return ([SELSCAN, "--ihs", "--pmap", *pins.SELSCAN_ENGINE[tool], "--vcf",
                 str(d / "sites.vcf.gz"), "--threads", str(t), "--out", str(out)], {},
                Path(f"{out}.ihs.out"))
    if tool == "gensel":
        return (["gensel", "ihs", "--vcf", str(d / "sites.vcf.gz"), "--pmap", "--skip-missing-sites",
                 "--threads", str(t), "--out", str(out)], {}, Path(f"{out}.ihs.tsv"))
    if tool == "hapbin":
        return (["ihsbin", "--hap", str(d / "sites.hap"), "--map", str(d / "sites.map"),
                 "--out", f"{out}.txt", "--cutoff", "0.05", "--minmaf", "0.05", "--scale",
                 "20000", "--max-extend", "1000000", "--binom"], {"OMP_NUM_THREADS": str(t)},
                Path(f"{out}.txt"))
    script = OUT / f"{tool}_ihs.R"
    script.write_text(TIDYGENSEL_R if tool == "tidygensel" else REHH_R)
    # tidygensel's backing files go beside the inputs: /tmp is memory here.
    tmp = [str(WORK / "tmp")] if tool == "tidygensel" else []
    return (["Rscript", str(script), str(d / "sites.vcf.gz"), str(t), f"{out}.tsv", *tmp], {},
            Path(f"{out}.tsv"))


def load_db(path: Path | None = None) -> dict:
    path = path or DB
    if not path.exists():
        return {"format": 2, "runs": {}}
    db = json.loads(path.read_text())
    if db.get("format") != 2:
        sys.exit(f"{path}: an old layout; run `bench/tools.py migrate` once")
    return db


def save_db(db: dict, path: Path | None = None) -> None:
    path = path or DB
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(db, indent=1))
    tmp.replace(path)


def current_versions(tools) -> dict:
    return {t: pins.run_version(t) for t in tools}


def run(a) -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = Path(a.results) if a.results else DB
    db = load_db(path)
    tools = a.tools.split(",")
    pins.check_pinned(tools)
    ver = current_versions(tools)
    print("versions:", ver, flush=True)
    for tool in tools:
        out_dir(tool, ver[tool]).mkdir(parents=True, exist_ok=True)
    todo = []
    one = set(a.one_thread.split(","))
    only = set(a.units.split(",")) if a.units else None
    for name, _ in units(a.sets.split(",")):
        if not (WORK / name / "done").exists() or (only and name not in only):
            continue
        for t in a.threads:
            if t == 1 and name.split("_", 1)[1] not in one:
                continue
            for tool in tools:
                key = f"{name}/{tool}/{t}"
                if a.rerun or ver[tool] not in db["runs"].get(key, {}):
                    todo.append((key, tool, name, t))
    print(f"{len(todo)} jobs", flush=True)
    for key, tool, name, t in todo:
        # On the sim ladder (ascending), a tool that timed out is not run on
        # larger panels at that thread count.
        if name.startswith("sim_m") and any(
                "timeout" in r.get(ver[tool], {}) for k, r in db["runs"].items()
                if k.startswith("sim_m") and k.endswith(f"/{tool}/{t}")
                and int(k.split("/")[0][5:]) < int(name[5:])):
            continue
        machine.wait_for_quiet(a)
        cmd, env, _ = command(tool, name, t, ver[tool])
        started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        stamp = {"version": ver[tool], "started": started}
        if tool == "houki":
            stamp["commit"] = pins.houki_commit()
        try:
            res, err = timed(cmd, env, a.timeout or None)
            walls = [res["wall"]]
            # Fast jobs are repeated and the fastest run kept (wall, and that
            # run's CPU and memory).
            while len(walls) < a.repeats and res["wall"] < a.repeat_under:
                machine.wait_for_quiet(a)
                r2, e2 = timed(cmd, env, a.timeout or None)
                walls.append(r2["wall"])
                if r2["wall"] < res["wall"]:
                    res, err = r2, e2
            if len(walls) > 1:
                res["walls"] = walls
        except Timeout as e:
            print(f"{key}: TIMEOUT {e}", flush=True)
            db["runs"].setdefault(key, {})[ver[tool]] = {**stamp, "timeout": a.timeout}
            save_db(db, path)
            continue
        except RuntimeError as e:
            print(f"{key}: FAILED {e}", flush=True)
            db["runs"].setdefault(key, {})[ver[tool]] = {**stamp, "failed": str(e)[-500:]}
            save_db(db, path)
            continue
        res.update(stamp)
        res["host"] = pins.host()
        m = re.search(r"(?:REHH|TIDYGENSEL) read=([\d.]+) scan=([\d.]+)", err)
        if m:
            res["read"], res["scan"] = float(m.group(1)), float(m.group(2))
        db["runs"].setdefault(key, {})[ver[tool]] = res
        save_db(db, path)
        print(f"{key}: {res['wall']:.2f} s, {res['maxrss_mib']} MiB ({ver[tool]})", flush=True)


def selection(db: dict, use: str = "") -> dict:
    """The version used per tool: given in `use` (tool=version,...), else the
    pinned one (houki: the current binary's label)."""
    want = {t: pins.pinned(t) for t in TOOLS if t != "houki"}
    want["houki"] = pins.run_version("houki")
    for part in filter(None, use.split(",")):
        t, v = part.split("=", 1)
        want[t] = v
    return want


def selected(db: dict, want: dict) -> dict:
    """{key: record} of the chosen versions (the old flat layout)."""
    out = {}
    for key, by_version in db["runs"].items():
        tool = key.split("/")[1]
        r = by_version.get(want.get(tool, ""))
        if r is not None:
            out[key] = r
    return out


# -- report --------------------------------------------------------------------


def read_ihh(tool: str, path: Path) -> dict[int, tuple[float, float]]:
    """pos -> (iHH1, iHH0) for the loci a tool scored."""
    out = {}
    if tool in ("houki", "selscan", "selscan-classic"):
        with open(path) as f:
            head = f.readline().split()
            if head[0] in ("chr", "locusID") or not head[1].isdigit():
                ix = {k: i for i, k in enumerate(head)}
                p, a, b = ix["pos"], ix["ihh1"], ix["ihh0"]
            else:  # selscan's plain layout: id pos freq ihh1 ihh0 ihs
                f.seek(0)
                p, a, b = 1, 3, 4
            for line in f:
                x = line.split()
                out[int(x[p])] = (float(x[a]), float(x[b]))
    elif tool == "hapbin":
        # Location (the map's id, CHROM:POS), iHH_0, iHH_1, iHS, Std iHS
        with open(path) as f:
            f.readline()
            for line in f:
                x = line.split("\t")
                out[int(x[0].rsplit(":", 1)[1])] = (float(x[2]), float(x[1]))
    elif tool in ("gensel", "tidygensel"):
        # gensel: name chromosome position freq ihh1 ihh0 ihs ihs_std status;
        # tidygensel's script writes position ihh1 ihh0. Both integrate over
        # Mb with a physical map, as houki without one.
        with open(path) as f:
            ix = {k: i for i, k in enumerate(f.readline().rstrip("\n").split("\t"))}
            p, a, b = ix["position"], ix["ihh1"], ix["ihh0"]
            for line in f:
                x = line.rstrip("\n").split("\t")
                if "NA" in (x[a], x[b]):
                    continue
                out[int(float(x[p]))] = (float(x[a]), float(x[b]))
    else:  # rehh: POSITION IHH_A IHH_D, A = REF (0), D = ALT (1)
        with open(path) as f:
            f.readline()
            for line in f:
                x = line.split("\t")
                if "NA" in (x[1].strip(), x[2].strip()):
                    continue
                # rehh integrates over bp; the others over Mb.
                out[int(float(x[0]))] = (float(x[2]) / 1e6, float(x[1]) / 1e6)
    return {k: v for k, v in out.items() if v[0] > 0 and v[1] > 0}


AGREE_CACHE = RESULTS / "agreement.json"


def agreement(name: str, tool: str, t: int, want: dict, cache: dict) -> dict | None:
    """Agreement of one tool's output with houki's on one unit, cached by
    both versions (outputs are kept per version)."""
    ck = f"{name}/{tool}/{t}/{want[tool]}/{want['houki']}"
    if ck in cache:
        return cache[ck]
    _, _, ref = command("houki", name, t, want["houki"])
    _, _, other = command(tool, name, t, want[tool])
    if not (ref.exists() and other.exists()):
        return None
    cache[ck] = _agreement(ref, tool, other)
    return cache[ck]


def _agreement(ref: Path, tool: str, other: Path) -> dict:
    a, b = read_ihh("houki", ref), read_ihh(tool, other)
    shared = sorted(set(a) & set(b))
    if len(shared) < 3:
        return {"houki": len(a), "tool": len(b), "shared": len(shared)}
    x = [math.log(a[p][0] / a[p][1]) for p in shared]
    y = [math.log(b[p][0] / b[p][1]) for p in shared]
    rel = [abs(b[p][i] - a[p][i]) / a[p][i] for p in shared for i in (0, 1)]
    return {"houki": len(a), "tool": len(b), "shared": len(shared),
            "r": statistics.correlation(x, y), "median_rel": statistics.median(rel),
            "within_1pct": sum(r <= 0.01 for r in rel) / len(rel)}


def _agg(parts: list) -> dict | None:
    """Agreement over a set's units; None unless every unit has it (a partial
    sum would pass for the whole set)."""
    if not parts or any(not p or "r" not in p for p in parts):
        return None
    n = sum(p["shared"] for p in parts)
    return {"loci": sum(p["tool"] for p in parts), "shared": n,
            "houki_loci": sum(p["houki"] for p in parts),
            "r": sum(p["r"] * p["shared"] for p in parts) / n,
            "median_rel": statistics.median(p["median_rel"] for p in parts),
            "within_1pct": sum(p["within_1pct"] * p["shared"] for p in parts) / n}


def local_date(stamp: str) -> str:
    """The machine's local date of a UTC start time (runs after midnight
    belong to the next day)."""
    return datetime.datetime.fromisoformat(stamp).astimezone().date().isoformat()


def summarise(db: dict, want: dict, sets: list[str]) -> dict:
    """The figures of docs/benchmarks.md's tool sections, from the chosen
    versions' records."""
    runs = selected(db, want)
    cache = json.loads(AGREE_CACHE.read_text()) if AGREE_CACHE.exists() else {}
    ok = lambda r: r and "wall" in r  # noqa: E731
    out = {"versions": want, "sets": {}}
    hosts = {json.dumps(r["host"], sort_keys=True) for r in runs.values() if "host" in r}
    if "host" in db:
        hosts.add(json.dumps(db["host"], sort_keys=True))
    out["hosts"] = [json.loads(h) for h in sorted(hosts)]
    for s in sets:
        if s == "sim":
            continue
        names = [n for n, _ in units([s]) if (WORK / n / "done").exists()]
        per_t = {}
        for t in sorted({int(k.rsplit("/", 1)[1]) for k in runs if k.startswith(s + "_")}):
            tools = {}
            for tool in TOOLS:
                got = [(n, runs.get(f"{n}/{tool}/{t}")) for n in names]
                got = [(n, r) for n, r in got if ok(r)]
                if not got:
                    continue
                tools[tool] = {"units": [n for n, _ in got],
                               "wall": sum(r["wall"] for _, r in got),
                               "cpu": sum(r["cpu"] for _, r in got),
                               "maxrss_mib": max(r["maxrss_mib"] for _, r in got),
                               "first": local_date(min(r["started"] for _, r in got)),
                               "last": local_date(max(r["started"] for _, r in got))}
                # rehh and tidygensel time their import and their scan apart
                if all("read" in r and "scan" in r for _, r in got):
                    tools[tool].update(read=sum(r["read"] for _, r in got),
                                       scan=sum(r["scan"] for _, r in got))
            if not tools or "houki" not in tools:
                continue
            measured = tools["houki"]["units"]
            prep = [json.loads((WORK / n / "prepare.json").read_text()) for n in measured]
            agree = {}
            for tool in tools:
                if tool != "houki":
                    g = _agg([agreement(n, tool, t, want, cache) for n in tools[tool]["units"]])
                    if g:
                        agree[tool] = g
            per_t[str(t)] = {"tools": tools, "units": measured,
                             "loci": sum(p["loci"] for p in prep),
                             "conversion": sum(p["hapbin_conversion"]["wall"] for p in prep),
                             "agreement": agree}
        out["sets"][s] = per_t
    if "sim" in sets:
        def ladder_at(t: int) -> dict:
            ladder = {}
            for tool in TOOLS:
                pts = []
                for m in SIM_SIZES:
                    r = runs.get(f"sim_m{m}/{tool}/{t}")
                    if not r:
                        continue
                    if "timeout" in r or "failed" in r:
                        pts.append({"m": m, "stopped": r.get("timeout") or "failed"})
                        break
                    pts.append({"m": m, "wall": r["wall"], "maxrss_mib": r["maxrss_mib"],
                                "started": local_date(r["started"])})
                if pts:
                    ladder[tool] = pts
            return ladder
        counts = sorted({int(k.rsplit("/", 1)[1]) for k in runs if k.startswith("sim_m")})
        loci = [json.loads((WORK / f"sim_m{m}" / "prepare.json").read_text())["loci"]
                for m in SIM_SIZES if (WORK / f"sim_m{m}" / "prepare.json").exists()]
        # "ladder" is the one-thread ladder; "ladders" every thread count measured.
        out["sim"] = {"ladder": ladder_at(1), "ladders": {str(t): ladder_at(t) for t in counts},
                      "loci_min": min(loci, default=0), "loci_max": max(loci, default=0)}
    threads = {}
    for tool in TOOLS:
        threads[tool] = sorted([int(k.rsplit("/", 1)[1]), r["wall"]] for k, r in runs.items()
                               if k.startswith(f"chicken_chr10/{tool}/") and ok(r))
    out["chr10_threads"] = threads
    AGREE_CACHE.write_text(json.dumps(cache, indent=1))
    return out


def report(a) -> None:
    db = load_db(Path(a.results) if a.results else None)
    sm = summarise(db, selection(db, a.use), a.sets.split(","))
    print("versions:", json.dumps(sm["versions"]))
    print("hosts:", json.dumps(sm["hosts"]))
    for s, per_t in sm["sets"].items():
        for t, d in per_t.items():
            base = d["tools"]["houki"]["wall"]
            print(f"\n### {s}, {t} thread{'s' if t != '1' else ''}\n")
            print("| tool | chromosomes | wall | CPU | peak memory | houki faster by | measured |")
            print("|---|---:|---:|---:|---:|---:|---|")
            for tool, x in d["tools"].items():
                wall = x["wall"]
                ratio = f"{wall / base:.0f}×" if tool != "houki" else ""
                w = f"{wall:,.2f}" if wall < 10 else f"{wall:,.1f}" if wall < 1000 else f"{wall:,.0f}"
                print(f"| {tool} {sm['versions'][tool]} | {len(x['units'])} | {w} s | {x['cpu']:,.1f} s | "
                      f"{x['maxrss_mib']:,.0f} MiB | {ratio} | {x['first']} |")
            print(f"\nhapbin's input conversion (not in its time): {d['conversion']:,.1f} s")
            print(f"loci in the common input: {d['loci']:,}")
            print("\n| tool | loci scored | shared with houki | r, ln(iHH1/iHH0) | iHH median rel. diff. | iHH within 1% |")
            print("|---|---:|---:|---:|---:|---:|")
            for tool, g in d["agreement"].items():
                print(f"| {tool} | {g['loci']:,} | {g['shared']:,} of {g['houki_loci']:,} | {g['r']:.4f} | "
                      f"{g['median_rel']:.1e} | {100 * g['within_1pct']:.1f}% |")
    if "sim" in sm:
        print("\n### sim, 1 thread\n")
        for tool, pts in sm["sim"]["ladder"].items():
            print(tool, ", ".join(f"{p['m']}: " + (f"{p['wall']:.2f} s" if "wall" in p else "stopped")
                                  for p in pts))


def migrate(a) -> None:
    """The one-off move from the old layout (one version per file, outputs in
    out/ by unit, tool and threads) to records and outputs per version."""
    old = json.loads(DB.read_text())
    if old.get("format") == 2:
        print("already migrated")
        return
    v301 = json.loads((RESULTS / "runs_selscan301.json").read_text())
    houki_now = pins.run_version("houki")
    houki_old = "0.1.0@" + v301["versions"]["houki"].split("(")[1].rstrip(")")
    db = {"format": 2, "host": old["host"], "runs": {}}
    label = {"selscan": "3.0.1", "houki": houki_old, "hapbin": "1.3.0", "rehh": "3.2.3"}
    for key, r in v301["runs"].items():
        tool = key.split("/")[1]
        db["runs"].setdefault(key, {})[label[tool]] = {**r, "version": label[tool]}
    # The stopped re-run (selscan 3.1.0 and houki with its rules; the same
    # output as the current binary, checked by `migrate` below).
    rerun = {k for k in old["runs"] if k.split("/")[1] in ("houki", "selscan")}
    for key in rerun:
        tool = key.split("/")[1]
        v = "3.1.0" if tool == "selscan" else houki_now
        db["runs"].setdefault(key, {})[v] = {**old["runs"][key], "version": v,
                                              **({"commit": "unreleased"} if tool == "houki" else {})}
    # Outputs: a file belongs to the version that last wrote it.
    moved = 0
    for f in sorted(OUT.glob("*.t*.*")):
        if not f.is_file():
            continue
        m = re.match(r"(.+)\.(houki|selscan|hapbin|rehh)\.t(\d+)\.(.+)$", f.name)
        if not m:
            continue
        unit, tool, t, ext = m.groups()
        key = f"{unit}/{tool}/{t}"
        v = (("3.1.0" if tool == "selscan" else houki_now) if key in rerun
             else label[tool])
        d = out_dir(tool, v)
        d.mkdir(parents=True, exist_ok=True)
        f.rename(d / f"{unit}.t{t}.{ext}")
        moved += 1
    DB.rename(RESULTS / "runs_before_migration.json")
    save_db(db)
    print(f"migrated {sum(len(v) for v in db['runs'].values())} records, moved {moved} outputs")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("prepare", "run", "report", "summary", "migrate"))
    ap.add_argument("--sets", default="chicken,human")
    ap.add_argument("--tools", default=",".join(TOOLS))
    ap.add_argument("--threads", default="1,44", type=lambda s: [int(x) for x in s.split(",")])
    ap.add_argument("--units", default="", help="only these, e.g. chicken_chr16")
    ap.add_argument("--results", default="", help="another runs.json (a trial)")
    ap.add_argument("--one-thread", default="chr10,chr22",
                    help="the units (name after the set) also run at one thread")
    ap.add_argument("--repeats", type=int, default=1, help="runs of a fast job; the fastest is kept")
    ap.add_argument("--repeat-under", type=float, default=30.0,
                    help="repeat only jobs faster than this many seconds")
    ap.add_argument("--timeout", type=float, default=0, help="stop a job after this many seconds")
    ap.add_argument("--rerun", action="store_true", help="run jobs that already have a record")
    ap.add_argument("--use", default="", help="versions to report, e.g. selscan=3.0.1 (default: pinned)")
    machine.add_arguments(ap)
    a = ap.parse_args()
    if a.cmd == "prepare":
        if "sim" in a.sets.split(","):
            sim_sources()
        for name, src in units(a.sets.split(",")):
            prepare_unit(name, src)
    elif a.cmd == "run":
        run(a)
    elif a.cmd == "migrate":
        migrate(a)
    elif a.cmd == "summary":
        db = load_db(Path(a.results) if a.results else None)
        print(json.dumps(summarise(db, selection(db, a.use), a.sets.split(",")), indent=1))
    else:
        report(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
