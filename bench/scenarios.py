#!/usr/bin/env python3
"""houki, selscan, gensel and tidygensel on cases beyond one population's iHS
per chromosome (bench/tools.py): many haplotypes of a real chromosome, two
populations, several populations of one file, and how far a curve reaches.

    bench/scenarios.py prepare [--cases ...] [--small]
    bench/scenarios.py run     [--cases ...] [--tools ...] [--threads 1,8,22,44]
                               [--repeats N --repeat-under S] [--timeout S] [--small]
    bench/scenarios.py report  [--use selscan=3.2.0,...] [--small]
    bench/scenarios.py summary [--use ...]      # JSON for bench/docgen.py

The cases follow the benchmark of Han and Manica (2026), so that the times
they publish for gensel and selscan on their machine can be set beside the
times measured here:

  pooled       iHS on 1000 Genomes chr19 with all 3,202 individuals (6,404
               haplotypes). The input has every biallelic SNP, and each tool
               applies MAF 0.05 itself.
  populations  iHS and nSL in each of the 26 populations of that file.
               Variant `vcf`: from the one file, every population in one
               run (houki --pops, gensel, tidygensel). Variant `cut`: from
               one VCF per population, cut
               beforehand, since selscan has no way to choose samples; houki
               is run on the same files. The cutting (bcftools view -S) is
               a timed job of its own, reported apart.
  xp           XP-EHH and XP-nSL on chr1, CEU against CHB (the unrelated
               samples of the phase 3 panel), on every SNP that varies in
               the two together, without a MAF filter. selscan reads one
               VCF per population, cut and timed as for `populations`, the
               others one file and two sample lists.
  sweep        iHS at one thread on a simulated hard sweep (msprime: 10 Mb,
               20,000 haplotypes, Ne 5,000, mu 1e-7, r 1e-9, s 0.25, the
               allele taken from 0.1 to 0.9 in the middle), with the curves
               stopped 50 kb to 5 Mb from the core (--max-extend).
  window       nSL at one thread on chr19:10,000,001-15,000,000 of the
               pooled input, with the curves stopped 10 to 1,000 sites from
               the core (--max-extend-nsl).

Every input holds biallelic SNPs with complete, phased genotypes, and no
position twice (every row at a repeated position is dropped, as houki and
selscan drop them). Distances are physical (--pmap). Other settings are the
tools' shared defaults: EHH cutoff 0.05, gaps over 20 kb scaled, curves that
reach a chromosome end not scored.

  houki            --no-norm (the unstandardised scores, as selscan's)
  selscan          the pinned version with its default engine (PBWT)
  selscan-classic  the same binary with --algorithm classic
  gensel           standardises in the same run
  tidygensel       the R package: the VCF is imported into a gen_tibble and
                   scanned in one R process, the two timed apart inside R.
                   Its file-backed genotypes (one byte per genotype) go to a
                   directory beside the inputs and are removed afterwards,
                   since /tmp is memory here

`run` times each job with GNU time -v, one at a time, on a quiet machine
(bench/machine.py), and keeps it in bench/results/scenarios/runs.json under
the tool's version as read at run time, as bench/tools.py does. A job that
needs several commands (26 populations, selscan's two XP statistics) is
their sum, with the largest peak memory. A job over --timeout is recorded
as stopped and not run again. `report` prints time, memory and the
agreement with houki at every shared locus: Pearson r of the log ratio of
the two integrals and their median relative difference.

`--small` does the same on small cuts of every input, into
data/bench/scenarios-small and bench/results/scenarios-small, without
waiting for a quiet machine: a rehearsal that every command runs and every
output is read, not a measurement.

The 1000 Genomes panel is public real input of a known size. Nothing is
inferred about any population.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import re
import statistics
import subprocess
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
import pins  # noqa: E402
import tools  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
KGP = tools.KGP
PED = KGP / "20130606_g1k_3202_samples_ped_population.txt"
# The 2,504 unrelated samples of phase 3 with their populations.
PHASE3 = KGP / "integrated_call_samples_v3.20130502.ALL.panel"
PHASE3_URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
              "integrated_call_samples_v3.20130502.ALL.panel")
HOUKI = pins.houki_bin()
SELSCAN = pins.selscan_bin()
TOOLS = ("houki", "selscan", "selscan-classic", "gensel", "tidygensel")
CASES = ("pooled", "populations", "xp", "sweep", "window")
SWEEP_EXTEND = (50_000, 100_000, 250_000, 500_000, 1_000_000, 2_000_000, 5_000_000)
WINDOW_EXTEND = (10, 25, 50, 100, 250, 500, 1000)
XP_POPS = ("CEU", "CHB")
# Complete, phased, biallelic SNPs.
SNPS = "bcftools view -m2 -M2 -v snps -g ^miss -p"


class Full:
    """The inputs as measured."""
    data = REPO / "data/bench/scenarios"
    results = REPO / "bench/results/scenarios"
    pooled_region = ""
    xp_region = ""
    window_region = "chr19:10000001-15000000"
    sweep = {"samples": 10_000, "length": 10_000_000}


class Small:
    """Small cuts of every input, for the rehearsal."""
    data = REPO / "data/bench/scenarios-small"
    results = REPO / "bench/results/scenarios-small"
    pooled_region = "chr19:10000001-12000000"
    xp_region = "chr1:10000001-14000000"
    window_region = "chr19:10000001-11000000"
    sweep = {"samples": 1_000, "length": 2_000_000}


S = Full  # the set in use; main() switches to Small with --small


# -- prepare -------------------------------------------------------------------


def sh(cmd: str) -> None:
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"failed: {cmd}\n{r.stderr[-3000:]}")


def count(cmd: str) -> int:
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"failed: {cmd}\n{r.stderr[-3000:]}")
    return int(r.stdout.split()[0])


def panel(chrom: str) -> Path:
    return KGP / tools.KGP_PANEL.format(chrom=chrom)


def dedupe(snps: Path, out: Path) -> None:
    """`snps` without every row at a position that occurs more than once,
    bgzipped and indexed."""
    dups = out.with_name("dups.tsv")
    sh(f"bcftools query -f '%CHROM\\t%POS\\n' {snps} | uniq -d > {dups}")
    excl = f"-T ^{dups}" if dups.stat().st_size else ""
    sh(f"bcftools index -f {snps} && bcftools view {excl} --threads 8 -Oz -o {out} {snps}"
       f" && bcftools index -t -f {out}")
    snps.unlink()
    Path(f"{snps}.csi").unlink(missing_ok=True)


def describe(d: Path, vcf: Path, **more) -> dict:
    """prepare.json: what the input holds."""
    info = {"samples": count(f"bcftools query -l {vcf} | wc -l"),
            "rows": count(f"bcftools index -n {vcf}"), **more}
    info["haplotypes"] = 2 * info["samples"]
    (d / "prepare.json").write_text(json.dumps(info, indent=1))
    (d / "done").write_text("")
    return info


def populations() -> dict[str, str]:
    """sample -> population, for the 3,202 samples of the high-coverage panel."""
    out = {}
    with open(PED) as f:
        f.readline()
        for line in f:
            x = line.split()
            out[x[1]] = x[5]
    return out


def phase3(pop: str) -> list[str]:
    """The unrelated phase 3 samples of one population."""
    if not PHASE3.exists():
        print(f"fetching {PHASE3_URL}", flush=True)
        with urllib.request.urlopen(PHASE3_URL, timeout=120) as r:
            PHASE3.write_bytes(r.read())
    return [x[0] for x in (ln.split() for ln in PHASE3.read_text().splitlines()[1:]) if x[1] == pop]


def prepare_pooled() -> None:
    d = S.data / "pooled"
    if (d / "done").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    region = f"-r {S.pooled_region}" if S.pooled_region else ""
    sh(f"{SNPS} {region} --threads 8 -Oz -o {d / 'snps.vcf.gz'} {panel('chr19')}")
    dedupe(d / "snps.vcf.gz", d / "sites.vcf.gz")
    maf = count(f"bcftools view -H -q 0.05:minor --threads 8 {d / 'sites.vcf.gz'} | wc -l")
    info = describe(d, d / "sites.vcf.gz", rows_maf=maf)
    print(f"pooled: {info['samples']:,} samples, {info['rows']:,} rows, {maf:,} at MAF 0.05", flush=True)


def prepare_populations() -> None:
    """The sample lists of the 26 populations and the two-column file gensel
    and tidygensel read. The VCF per population is cut by a timed job."""
    prepare_pooled()
    d = S.data / "populations"
    if (d / "done").exists():
        return
    (d / "pops").mkdir(parents=True, exist_ok=True)
    (d / "cut").mkdir(exist_ok=True)
    vcf = S.data / "pooled/sites.vcf.gz"
    names = subprocess.run(["bcftools", "query", "-l", str(vcf)], capture_output=True, text=True,
                           check=True).stdout.split()
    pop = populations()
    (d / "pops.txt").write_text("".join(f"{n}\t{pop[n]}\n" for n in names))
    by = {}
    for n in names:
        by.setdefault(pop[n], []).append(n)
    for p, members in sorted(by.items()):
        (d / "pops" / f"{p}.txt").write_text("\n".join(members) + "\n")
    info = describe(d, vcf, populations={p: len(m) for p, m in sorted(by.items())})
    print(f"populations: {len(by)} populations of {info['samples']:,} samples", flush=True)


def prepare_xp() -> None:
    d = S.data / "xp"
    if (d / "done").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    have = set(subprocess.run(["bcftools", "query", "-l", str(panel("chr1"))], capture_output=True,
                              text=True, check=True).stdout.split())
    lists = {p: [n for n in phase3(p) if n in have] for p in XP_POPS}
    for p, members in lists.items():
        (d / f"{p}.txt").write_text("\n".join(members) + "\n")
    (d / "both.txt").write_text("".join(f"{n}\n" for p in XP_POPS for n in lists[p]))
    (d / "pops.txt").write_text("".join(f"{n}\t{p}\n" for p in XP_POPS for n in lists[p]))
    region = f"-r {S.xp_region}" if S.xp_region else ""
    # Samples first, then the filters, each in its own bcftools: in one
    # command the filters would see the samples that are about to be dropped.
    # The first view recounts INFO/AC and AN, which -c reads.
    sh(f"bcftools view -S {d / 'both.txt'} {region} --threads 8 -Ou {panel('chr1')}"
       f" | {SNPS} -Ou | bcftools view -c 1:minor --threads 8 -Oz -o {d / 'snps.vcf.gz'}")
    dedupe(d / "snps.vcf.gz", d / "sites.vcf.gz")
    (d / "cut").mkdir(exist_ok=True)
    info = describe(d, d / "sites.vcf.gz", populations={p: len(m) for p, m in lists.items()})
    print(f"xp: {info['populations']}, {info['rows']:,} rows", flush=True)


def prepare_sweep() -> None:
    """The hard sweep, simulated with fixed seeds and written with the VCF
    writer of bench/scale_sim.py (alleles A and T, samples i0..)."""
    d = S.data / "sweep"
    if (d / "done").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    import msprime
    import scale_sim

    par = {"Ne": 5_000, "mu": 1e-7, "r": 1e-9, "s": 0.25, "start_frequency": 0.1,
           "end_frequency": 0.9, "dt": 1e-6, "seeds": [20261224, 20261225], **S.sweep}
    length = par["length"]
    sweep = msprime.SweepGenicSelection(position=length / 2, start_frequency=par["start_frequency"],
                                        end_frequency=par["end_frequency"], s=par["s"], dt=par["dt"])
    ts = msprime.sim_ancestry(samples=par["samples"], ploidy=2, sequence_length=length,
                              recombination_rate=par["r"], population_size=par["Ne"],
                              model=[sweep, msprime.StandardCoalescent()], random_seed=par["seeds"][0])
    ts = msprime.sim_mutations(ts, rate=par["mu"], random_seed=par["seeds"][1],
                               model=msprime.BinaryMutationModel())
    trees = d / "sweep.trees"
    ts.dump(trees)
    print(f"sweep: simulated {ts.num_sites:,} sites", flush=True)
    scale_sim.write_vcf(ts, trees, d / "sites.vcf.gz", threads=16, jobs=8)
    sh(f"bcftools index -t -f {d / 'sites.vcf.gz'}")
    info = describe(d, d / "sites.vcf.gz", simulation={**par, "msprime": msprime.__version__})
    print(f"sweep: {info['haplotypes']:,} haplotypes, {info['rows']:,} rows", flush=True)


def prepare_window() -> None:
    prepare_pooled()
    d = S.data / "window"
    if (d / "done").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    sh(f"bcftools view -r {S.window_region} -Oz -o {d / 'sites.vcf.gz'} {S.data / 'pooled/sites.vcf.gz'}"
       f" && bcftools index -t -f {d / 'sites.vcf.gz'}")
    info = describe(d, d / "sites.vcf.gz", region=S.window_region)
    print(f"window: {info['rows']:,} rows of {S.window_region}", flush=True)


# -- the jobs ------------------------------------------------------------------

TIDYGENSEL_R = r"""
suppressMessages({library(tidypopgen); library(tidygensel)})
a <- commandArgs(TRUE)
mode <- a[1]; n <- as.integer(a[3]); out <- a[4]
d <- tempfile("tidygensel", tmpdir = a[5])
dir.create(d, recursive = TRUE)
t0 <- proc.time()[["elapsed"]]
x <- gen_tibble(a[2], backingfile = file.path(d, "gt"), parser = "cpp", phased = TRUE,
                names_as_int = TRUE, quiet = TRUE, n_cores = n)
if (mode %in% c("pops", "xp")) {
  p <- read.table(a[6], col.names = c("id", "population"), stringsAsFactors = FALSE)
  x$population <- p$population[match(x$id, p$id)]
  x <- dplyr::group_by(x, population)
}
t1 <- proc.time()[["elapsed"]]
save <- function(s, cols, stat) {
  s <- s[s$status == "ok", intersect(c("group", "position", cols), names(s))]
  data.table::fwrite(s, paste0(out, ".", stat, ".tsv"), sep = "\t")
}
if (mode == "ihs") {
  save(loci_ihs(x, max_extend = as.numeric(a[6]), map = "physical", phased = TRUE, n_cores = n),
       c("ihh1", "ihh0"), "ihs")
} else if (mode == "nsl") {
  save(loci_nsl(x, max_extend = as.numeric(a[6]), phased = TRUE, n_cores = n), c("sl1", "sl0"), "nsl")
} else if (mode == "pops") {
  r <- loci_ehh_stats(x, ihs = stat_ihs(map = "physical"), nsl = stat_nsl(), phased = TRUE,
                      n_cores = n)
  save(r$ihs, c("ihh1", "ihh0"), "ihs")
  save(r$nsl, c("sl1", "sl0"), "nsl")
} else {
  r <- loci_ehh_stats(x, xpehh = stat_xpehh(map = "physical"), xpnsl = stat_xpnsl(), pop_a = a[7],
                      pop_b = a[8], phased = TRUE, n_cores = n)
  save(r$xpehh, c("ihh_a", "ihh_b"), "xpehh")
  save(r$xpnsl, c("sl_a", "sl_b"), "xpnsl")
}
t2 <- proc.time()[["elapsed"]]
unlink(d, recursive = TRUE)
cat(sprintf("TIDYGENSEL read=%.3f scan=%.3f\n", t1 - t0, t2 - t1), file = stderr())
"""


def variants(case: str) -> list[str]:
    return {"pooled": ["ihs"], "populations": ["vcf", "cut"], "xp": ["xpehh,xpnsl"],
            "sweep": [str(e) for e in SWEEP_EXTEND], "window": [str(k) for k in WINDOW_EXTEND]}[case]


def runs_tool(case: str, variant: str, tool: str) -> bool:
    """Whether a tool has a job in this variant. The two variants of
    `populations` differ in who can run them: only houki runs both."""
    if case == "populations":
        return tool in (("houki", "gensel", "tidygensel") if variant == "vcf"
                        else ("houki", "selscan", "selscan-classic"))
    return True


def pop_names() -> list[str]:
    return sorted(p.stem for p in (S.data / "populations/pops").glob("*.txt"))


# The variants that read one VCF per population, and who reads them.
CUT = {("populations", "cut"): ("houki", "selscan", "selscan-classic"),
       ("xp", "xpehh,xpnsl"): ("selscan", "selscan-classic")}


def cut_job(case: str) -> tuple[list[list[str]], list[Path]]:
    """The commands that cut one VCF per population, and the files."""
    d = S.data / case
    if case == "xp":
        src, lists = d / "sites.vcf.gz", {p: d / f"{p}.txt" for p in XP_POPS}
    else:
        src, lists = S.data / "pooled/sites.vcf.gz", {p: d / "pops" / f"{p}.txt" for p in pop_names()}
    outs = {p: d / "cut" / f"{p}.vcf.gz" for p in lists}
    return ([["bcftools", "view", "-S", str(lists[p]), "-Oz", "-o", str(outs[p]), str(src)] for p in lists],
            list(outs.values()))


def job(case: str, variant: str, tool: str, t: int, version: str) -> tuple[list[list[str]], dict]:
    """The commands of one job, run one after the other, and its outputs:
    {statistic or population.statistic: file}."""
    d = S.data / case
    vcf = str(d / "sites.vcf.gz")
    odir = S.results / "out" / f"{tool}-{version}"
    out = str(odir / f"{case}.{variant.replace(',', '_')}.t{t}")
    th = ["--threads", str(t)]
    engine = pins.SELSCAN_ENGINE.get(tool, [])
    rscript = S.results / "out" / "tidygensel.R"
    if tool == "tidygensel":
        rscript.parent.mkdir(parents=True, exist_ok=True)
        rscript.write_text(TIDYGENSEL_R)

    def r(mode: str, *more: str) -> list[list[str]]:
        return [["Rscript", str(rscript), mode, vcf, str(t), out, str(S.data / "tmp"), *more]]

    if case in ("pooled", "sweep"):
        ext = ["--max-extend", variant] if case == "sweep" else []
        cmds = {"houki": [[HOUKI, "--ihs", vcf, "--no-norm", *ext, *th, "--out", out]],
                "gensel": [["gensel", "ihs", "--vcf", vcf, "--pmap", *ext, *th, "--out", out]],
                "tidygensel": r("ihs", variant if case == "sweep" else "1000000")}
        sel = [[SELSCAN, "--ihs", "--pmap", *engine, "--vcf", vcf, *ext, *th, "--out", out]]
        outs = {"ihs": f"{out}.ihs.tsv" if tool in ("gensel", "tidygensel") else f"{out}.ihs.out"}
    elif case == "window":
        cmds = {"houki": [[HOUKI, "--nsl", vcf, "--no-norm", "--max-extend-nsl", variant, *th, "--out", out]],
                "gensel": [["gensel", "nsl", "--vcf", vcf, "--max-extend", variant, *th, "--out", out]],
                "tidygensel": r("nsl", variant)}
        sel = [[SELSCAN, "--nsl", *engine, "--vcf", vcf, "--max-extend-nsl", variant, *th, "--out", out]]
        outs = {"nsl": f"{out}.nsl.tsv" if tool in ("gensel", "tidygensel") else f"{out}.nsl.out"}
    elif case == "xp":
        a, b = XP_POPS
        cmds = {"houki": [[HOUKI, "--xpehh", "--xpnsl", vcf, "--pop", str(d / f"{a}.txt"), "--ref-pop",
                           str(d / f"{b}.txt"), "--no-norm", *th, "--out", out]],
                "gensel": [["gensel", "xpehh,xpnsl", "--vcf", vcf, "--pmap", "--pops", str(d / "pops.txt"),
                            "--pop-a", a, "--pop-b", b, *th, "--out", out]],
                "tidygensel": r("xp", str(d / "pops.txt"), a, b)}
        sel = [[SELSCAN, f"--{st}", "--pmap", *engine, "--vcf", str(d / "cut" / f"{a}.vcf.gz"), "--vcf-ref",
                str(d / "cut" / f"{b}.vcf.gz"), *th, "--out", out] for st in ("xpehh", "xpnsl")]
        ext = "tsv" if tool in ("gensel", "tidygensel") else "out"
        outs = {st: f"{out}.{st}.{ext}" for st in ("xpehh", "xpnsl")}
    else:  # populations
        pops = pop_names()
        src = (lambda p: str(d / "cut" / f"{p}.vcf.gz")) if variant == "cut" else (lambda p: vcf)
        vcf = str(S.data / "pooled/sites.vcf.gz")
        # houki --pops writes <out>.<population>.<statistic>.out, the names
        # of its runs on the cut files.
        each = [[HOUKI, "--ihs", "--nsl", src(p), "--no-norm", *th, "--out", f"{out}.{p}"] for p in pops]
        one = [[HOUKI, "--ihs", "--nsl", vcf, "--pops", str(d / "pops.txt"), "--no-norm", *th, "--out", out]]
        cmds = {"houki": each if variant == "cut" else one,
                "gensel": [["gensel", "ihs,nsl", "--vcf", vcf, "--pmap", "--pops", str(d / "pops.txt"),
                            *th, "--out", out]],
                "tidygensel": r("pops", str(d / "pops.txt"))}
        sel = [[SELSCAN, "--ihs", "--nsl", "--pmap", *engine, "--vcf", src(p), *th, "--out", f"{out}.{p}"]
               for p in pops]
        if tool == "tidygensel":  # one table per statistic, with a group column
            outs = {st: f"{out}.{st}.tsv" for st in ("ihs", "nsl")}
        else:
            ext = "tsv" if tool == "gensel" else "out"
            outs = {f"{p}.{st}": f"{out}.{p}.{st}.{ext}" for p in pops for st in ("ihs", "nsl")}
    cmds["selscan"] = cmds["selscan-classic"] = sel
    return cmds[tool], {k: Path(v) for k, v in outs.items()}


def timed_job(cmds: list[list[str]], timeout: float | None) -> tuple[dict, str]:
    """The commands one after the other: wall and CPU summed, the largest
    peak memory. `timeout` is for the whole job."""
    total = {"wall": 0.0, "cpu": 0.0, "maxrss_mib": 0.0}
    errs = []
    for cmd in cmds:
        left = None if not timeout else timeout - total["wall"]
        if left is not None and left <= 0:
            raise tools.Timeout(f"{cmd[0]} stopped after {timeout:.0f} s")
        res, err = tools.timed(cmd, timeout=left)
        total["wall"] += res["wall"]
        total["cpu"] += res["cpu"]
        total["maxrss_mib"] = max(total["maxrss_mib"], res["maxrss_mib"])
        errs.append(err)
    return total, "\n".join(errs)


def threads_of(case: str, a) -> list[int]:
    return [1] if case in ("sweep", "window") else a.threads


def run(a) -> None:
    db_path = S.results / "runs.json"
    S.results.mkdir(parents=True, exist_ok=True)
    db = tools.load_db(db_path)
    names = [t for t in a.tools.split(",") if t]
    pins.check_pinned(names)
    ver = tools.current_versions([*names, "bcftools"])
    print("versions:", ver, flush=True)
    for tool in names:
        (S.results / "out" / f"{tool}-{ver[tool]}").mkdir(parents=True, exist_ok=True)
    todo = []
    for case in a.cases:
        if not (S.data / case / "done").exists():
            print(f"{case}: not prepared, skipped", flush=True)
            continue
        for variant in variants(case):
            # The VCFs per population are cut first, by a job of their own,
            # when a tool that reads them is to run and they are not there.
            readers = CUT.get((case, variant), ())
            if any(t in readers for t in names):
                key = f"{case}/{variant}/bcftools/1"
                if a.rerun or ver["bcftools"] not in db["runs"].get(key, {}) or not all(
                        f.exists() for f in cut_job(case)[1]):
                    todo.append((key, case, variant, "bcftools", 1))
            for t in threads_of(case, a):
                for tool in names:
                    key = f"{case}/{variant}/{tool}/{t}"
                    if runs_tool(case, variant, tool) and (a.rerun or ver[tool] not in db["runs"].get(key, {})):
                        todo.append((key, case, variant, tool, t))
    print(f"{len(todo)} jobs", flush=True)
    for key, case, variant, tool, t in todo:
        # Along a reach ladder (ascending), a tool that was stopped is not
        # run at a longer reach.
        if case in ("sweep", "window") and any(
                "timeout" in db["runs"].get(f"{case}/{v}/{tool}/{t}", {}).get(ver[tool], {})
                for v in variants(case) if int(v) < int(variant)):
            continue
        machine.wait_for_quiet(a)
        cmds = cut_job(case)[0] if tool == "bcftools" else job(case, variant, tool, t, ver[tool])[0]
        if tool == "bcftools":
            (S.data / case / "cut").mkdir(parents=True, exist_ok=True)
        started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        stamp = {"version": ver[tool], "started": started, "commands": len(cmds)}
        if tool == "houki":
            stamp["commit"] = pins.houki_commit()
        try:
            res, err = timed_job(cmds, a.timeout or None)
            walls = [res["wall"]]
            while len(walls) < a.repeats and res["wall"] < a.repeat_under and tool != "bcftools":
                machine.wait_for_quiet(a)
                r2, e2 = timed_job(cmds, a.timeout or None)
                walls.append(r2["wall"])
                if r2["wall"] < res["wall"]:
                    res, err = r2, e2
            if len(walls) > 1:
                res["walls"] = walls
        except tools.Timeout as e:
            print(f"{key}: TIMEOUT {e}", flush=True)
            db["runs"].setdefault(key, {})[ver[tool]] = {**stamp, "timeout": a.timeout}
            tools.save_db(db, db_path)
            continue
        except RuntimeError as e:
            print(f"{key}: FAILED {e}", flush=True)
            db["runs"].setdefault(key, {})[ver[tool]] = {**stamp, "failed": str(e)[-500:]}
            tools.save_db(db, db_path)
            continue
        res.update(stamp)
        res["host"] = pins.host()
        m = re.search(r"TIDYGENSEL read=([\d.]+) scan=([\d.]+)", err)
        if m:
            res["read"], res["scan"] = float(m.group(1)), float(m.group(2))
        db["runs"].setdefault(key, {})[ver[tool]] = res
        tools.save_db(db, db_path)
        print(f"{key}: {res['wall']:.2f} s, {res['maxrss_mib']} MiB ({ver[tool]})", flush=True)


# -- agreement -----------------------------------------------------------------

# The two integrals of a locus by statistic, as each tool's header names them
# (lower case): houki and selscan first, then gensel and tidygensel.
PAIRS = {"ihs": [("ihh1", "ihh0")], "nsl": [("ihh1", "ihh0"), ("sl1", "sl0")],
         "xpehh": [("ihh1", "ihh2"), ("ihh_a", "ihh_b")], "xpnsl": [("sl1", "sl2"), ("sl_a", "sl_b")]}


def read_pairs(path: Path, stat: str, group: str | None = None) -> dict[int, tuple[float, float]]:
    """pos -> the two integrals of every locus a tool scored, both above 0.
    `group` picks one population of a table that holds several."""
    out = {}
    with open(path) as f:
        head = f.readline().split()
        low = [h.lower() for h in head]
        if "pos" in low or "position" in low:
            p = low.index("pos") if "pos" in low else low.index("position")
            a, b = next((low.index(x), low.index(y)) for x, y in PAIRS[stat] if x in low and y in low)
            g = low.index("group") if group is not None else None
        else:  # selscan without a header: id pos freq x1 x0 score
            f.seek(0)
            p, a, b, g = 1, 3, 4, None
        for line in f:
            x = line.split()
            if (g is not None and x[g] != group) or "NA" in (x[a], x[b]):
                continue
            v = (float(x[a]), float(x[b]))
            if v[0] > 0 and v[1] > 0:
                out[int(float(x[p]))] = v
    return out


def agree(a: dict, b: dict) -> dict:
    """Two tools' integrals at their shared loci (a is houki's)."""
    shared = sorted(a.keys() & b.keys())
    out = {"houki": len(a), "tool": len(b), "shared": len(shared)}
    if len(shared) < 3:
        return out
    x = [math.log(a[p][0] / a[p][1]) for p in shared]
    y = [math.log(b[p][0] / b[p][1]) for p in shared]
    rel = [abs(b[p][i] - a[p][i]) / a[p][i] for p in shared for i in (0, 1)]
    out.update(r=statistics.correlation(x, y), median_rel=statistics.median(rel),
               within_1pct=sum(v <= 0.01 for v in rel) / len(rel))
    return out


def agreement(case: str, variant: str, tool: str, t: int, want: dict, cache: dict) -> dict | None:
    """One tool's outputs of a job against houki's, summed over the job's
    statistics and populations. None unless both wrote every file."""
    ck = f"{case}/{variant}/{tool}/{t}/{want[tool]}/{want['houki']}"
    if ck in cache:
        return cache[ck]
    _, ref = job(case, variant, "houki", t, want["houki"])
    _, other = job(case, variant, tool, t, want[tool])
    if not all(p.exists() for p in [*ref.values(), *other.values()]):
        return None
    parts = []
    for key, hfile in ref.items():
        stat = key.rsplit(".", 1)[-1]
        if key in other:
            parts.append(agree(read_pairs(hfile, stat), read_pairs(other[key], stat)))
        else:  # tidygensel: one table per statistic, populations in `group`
            parts.append(agree(read_pairs(hfile, stat), read_pairs(other[stat], stat, key.rsplit(".", 1)[0])))
    n = sum(p["shared"] for p in parts)
    out = {"houki": sum(p["houki"] for p in parts), "tool": sum(p["tool"] for p in parts), "shared": n}
    if parts and all("r" in p for p in parts):
        out.update(r=min(p["r"] for p in parts), median_rel=max(p["median_rel"] for p in parts),
                   within_1pct=sum(p["within_1pct"] * p["shared"] for p in parts) / n)
    cache[ck] = out
    return out


# -- report --------------------------------------------------------------------


def selected(db: dict, want: dict) -> dict:
    """{key: record} of the chosen versions; bcftools' cuts at any version."""
    out = {}
    for key, by_version in db["runs"].items():
        tool = key.split("/")[2]
        r = by_version.get(want.get(tool, "")) if tool != "bcftools" else next(iter(by_version.values()), None)
        if r is not None:
            out[key] = r
    return out


def summarise(db: dict, want: dict) -> dict:
    """The figures of the cases, from the chosen versions' records: per case,
    variant and thread count each tool's time and memory, and its agreement
    with houki. For agreement over several files, r is the smallest and the
    median difference the largest of them."""
    runs = selected(db, want)
    cpath = S.results / "agreement.json"
    cache = json.loads(cpath.read_text()) if cpath.exists() else {}
    out = {"versions": {t: want[t] for t in TOOLS}, "cases": {}}
    for case in CASES:
        pj = S.data / case / "prepare.json"
        if not pj.exists():
            continue
        per = {}
        for variant in variants(case):
            for t in sorted({int(k.rsplit("/", 1)[1]) for k in runs if k.startswith(f"{case}/{variant}/")}):
                row = {}
                for tool in TOOLS:
                    r = runs.get(f"{case}/{variant}/{tool}/{t}")
                    if not r:
                        continue
                    if "wall" not in r:
                        row[tool] = {"stopped": r.get("timeout") or "failed"}
                        continue
                    row[tool] = {k: r[k] for k in ("wall", "cpu", "maxrss_mib", "read", "scan", "commands")
                                 if k in r}
                    row[tool]["started"] = tools.local_date(r["started"])
                    if tool != "houki" and "houki" in row and "wall" in row["houki"]:
                        g = agreement(case, variant, tool, t, want, cache)
                        if g:
                            row[tool]["agreement"] = g
                if row:
                    per.setdefault(variant, {})[str(t)] = row
        out["cases"][case] = {"input": json.loads(pj.read_text()), "runs": per}
        cut = next((runs[f"{case}/{v}/bcftools/1"] for v in variants(case)
                    if "wall" in runs.get(f"{case}/{v}/bcftools/1", {})), None)
        if cut:
            out["cases"][case]["cut"] = {k: cut[k] for k in ("wall", "cpu", "commands")}
    cpath.parent.mkdir(parents=True, exist_ok=True)
    cpath.write_text(json.dumps(cache, indent=1))
    return out


def report(a) -> None:
    db = tools.load_db(S.results / "runs.json")
    sm = summarise(db, tools.selection(db, a.use))
    print("versions:", json.dumps(sm["versions"]))
    for case, c in sm["cases"].items():
        i = c["input"]
        print(f"\n### {case}: {i['haplotypes']:,} haplotypes, {i['rows']:,} rows"
              + (f", cutting one VCF per population {c['cut']['wall']:.1f} s" if "cut" in c else ""))
        print("\n| variant | threads | tool | wall | CPU | peak memory | time over houki's "
              "| loci | shared with houki | r | median rel. diff. |")
        print("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for variant, per_t in c["runs"].items():
            for t, row in per_t.items():
                base = row.get("houki", {}).get("wall")
                for tool, x in row.items():
                    if "wall" not in x:
                        print(f"| {variant} | {t} | {tool} | stopped ({x['stopped']}) | | | | | | | |")
                        continue
                    part = f" (import {x['read']:.1f}, scan {x['scan']:.1f})" if "read" in x else ""
                    ratio = f"{x['wall'] / base:.2g}×" if base and tool != "houki" else ""
                    g = x.get("agreement") or {}
                    print(f"| {variant} | {t} | {tool} | {x['wall']:,.2f} s{part} | {x['cpu']:,.1f} s | "
                          f"{x['maxrss_mib']:,.0f} MiB | {ratio} | "
                          + (f"{g['tool']:,} | {g['shared']:,} of {g['houki']:,} | " if g else "| | ")
                          + (f"{g['r']:.6f} | {g['median_rel']:.1e} |" if "r" in g else "| |"))


def main() -> int:
    global S
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("prepare", "run", "report", "summary"))
    ap.add_argument("--cases", default=",".join(CASES), type=lambda s: [c for c in s.split(",") if c])
    ap.add_argument("--tools", default=",".join(TOOLS))
    ap.add_argument("--threads", default="1,8,22,44", type=lambda s: [int(x) for x in s.split(",")])
    ap.add_argument("--repeats", type=int, default=1, help="runs of a fast job; the fastest is kept")
    ap.add_argument("--repeat-under", type=float, default=30.0,
                    help="repeat only jobs faster than this many seconds")
    ap.add_argument("--timeout", type=float, default=3600, help="stop a job after this many seconds")
    ap.add_argument("--rerun", action="store_true", help="run jobs that already have a record")
    ap.add_argument("--use", default="", help="versions to report, e.g. selscan=3.2.0 (default: pinned)")
    ap.add_argument("--small", action="store_true", help="the rehearsal on small cuts of every input")
    machine.add_arguments(ap)
    a = ap.parse_args()
    for c in a.cases:
        if c not in CASES:
            sys.exit(f"unknown case {c}; one of {', '.join(CASES)}")
    if a.small:
        S = Small
        a.force = True
    if a.cmd == "prepare":
        for c in a.cases:
            globals()[f"prepare_{c}"]()
    elif a.cmd == "run":
        run(a)
    elif a.cmd == "summary":
        db = tools.load_db(S.results / "runs.json")
        print(json.dumps(summarise(db, tools.selection(db, a.use)), indent=1))
    else:
        report(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
