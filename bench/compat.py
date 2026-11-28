#!/usr/bin/env python3
"""The real-data figures of docs/compatibility.md: houki against selscan
(and H12 against scikit-allel), re-run on the current binary.

SELSCAN names the selscan binary (default: the version pinned in
bench/tools.json) and COMPAT_DIR the results directory (default:
bench/results/compat/selscan-<version>_houki-<label>, one per pair of
versions, bench/pins.py; a new selscan or a change in houki's output starts
a new one).

    bench/compat.py run     [--only NAME,...]   # both tools, every comparison
    bench/compat.py report  [--only NAME,...]   # the figures, per section
    bench/compat.py summary                     # JSON for bench/docgen.py

Inputs (public; not committed): the chicken panel (data/bench/real.vcf.gz and
its per-chromosome splits data/bench/real_chr/), and 1000 Genomes chr22
(data/bench/1kGP/: the high-coverage phased panel, the pedigree file, and
YRI.chr22.snps.vcf.gz, the unrelated YRI samples' biallelic SNPs). Unrelated
samples are those with no parent in the panel. Nothing is inferred about
any population; the panels are real input of a known size.

Each job runs once, timed with GNU time -v, after the machine is quiet
(bench/machine.py), and is skipped if its record is already in
bench/results/compat/runs.json. "Within printing" means within the sum of
both tools' rounding: houki prints six decimals, selscan six significant
digits.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import json
import math
import os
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
KGP = DATA / "1kGP"
CHR22 = KGP / "1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
PED = KGP / "20130606_g1k_3202_samples_ped_population.txt"
YRI22 = KGP / "YRI.chr22.snps.vcf.gz"
GENOME = DATA / "real.vcf.gz"


def versions() -> dict:
    return {"houki": pins.run_version("houki"), "selscan": pins.run_version("selscan")}


def default_dir() -> Path:
    v = versions()
    return REPO / f"bench/results/compat/selscan-{v['selscan']}_houki-{v['houki']}"


W = Path(os.environ.get("COMPAT_DIR") or default_dir())
DB = W / "runs.json"
TIME = shutil.which("time") or "/usr/bin/time"
HOUKI = pins.houki_bin()
SELSCAN = pins.selscan_bin()
VENV_PY = str(REPO / ".venv/bin/python")


def chrom_vcf(c: str) -> Path:
    return DATA / "real_chr" / f"{c}.vcf"


def chicken_chroms() -> list[str]:
    return sorted(p.stem for p in (DATA / "real_chr").glob("chr*.vcf"))


# -- running -------------------------------------------------------------------


def load_db() -> dict:
    return json.loads(DB.read_text()) if DB.exists() else {"runs": {}}


def save_db(db: dict) -> None:
    W.mkdir(parents=True, exist_ok=True)
    tmp = DB.with_suffix(".tmp")
    tmp.write_text(json.dumps(db, indent=1))
    tmp.replace(DB)


def parse_time(err: str) -> dict:
    out = {}
    for line in err.splitlines():
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            parts = line.rsplit(" ", 1)[1].split(":")
            out["wall"] = sum(float(x) * 60 ** k for k, x in enumerate(reversed(parts)))
        elif line.startswith("Maximum resident set size"):
            out["maxrss_mib"] = round(int(line.rsplit(" ", 1)[1]) / 1024, 1)
        elif line.startswith("User time"):
            out["user"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("System time"):
            out["sys"] = float(line.rsplit(" ", 1)[1])
    return out


class Runner:
    def __init__(self, args):
        self.args = args
        self.db = load_db()
        self.versions = versions()
        self.db.setdefault("versions", self.versions)
        if self.db["versions"] != self.versions:
            sys.exit(f"{W} holds results of {self.db['versions']}, not {self.versions}; "
                     "set COMPAT_DIR or remove it")
        self.db.setdefault("host", pins.host())

    def job(self, key: str, cmd: list[str], cwd: Path | None = None, timed: bool = True,
            stdout: Path | None = None) -> None:
        """Run one job unless it has a successful record (a failed one runs
        again). Timed jobs wait for a quiet machine; stderr goes to
        <W>/logs/<key>.err, stdout to `stdout`."""
        if key in self.db["runs"] and not self.db["runs"][key].get("failed"):
            return
        logs = W / "logs"
        logs.mkdir(parents=True, exist_ok=True)
        if timed:
            machine.wait_for_quiet(self.args)
            cmd = [TIME, "-v"] + cmd
        print(f"{key}: {' '.join(str(c) for c in cmd)[:200]}", flush=True)
        with open(stdout or logs / f"{key}.out", "w") as so, open(logs / f"{key}.err", "w") as se:
            r = subprocess.run([str(c) for c in cmd], cwd=cwd, stdout=so, stderr=se)
        err = (logs / f"{key}.err").read_text()
        rec = {"rc": r.returncode, "date": datetime.date.today().isoformat(), **self.versions}
        if timed:
            rec.update(parse_time(err))
        if r.returncode != 0:
            print(f"  FAILED rc={r.returncode}: {err[-800:]}", flush=True)
            rec["failed"] = True
        else:
            print(f"  {rec.get('wall', 0):.2f} s", flush=True)
        self.db["runs"][key] = rec
        save_db(self.db)


def sh(cmd: str) -> None:
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"failed: {cmd}\n{r.stderr[-3000:]}")


# -- inputs --------------------------------------------------------------------


def prepare() -> None:
    """Sample lists, the XP inputs, and the maps; each made once."""
    d = IN
    d.mkdir(parents=True, exist_ok=True)
    for pop in ("YRI", "CEU"):
        f = d / f"{pop}.txt"
        if not f.exists():
            sh(f"awk 'NR > 1 && $6 == \"{pop}\" && $3 == \"0\" && $4 == \"0\" {{ print $2 }}' {PED} > {f}")
    both = d / "both.txt"
    if not both.exists():
        sh(f"cat {d}/YRI.txt {d}/CEU.txt > {both}")
    n = sum(1 for _ in open(both))
    steps = [
        # XP-EHH: as they are, and without selscan's mishandled rows (pooled
        # count of allele 1 = samples or 2 x samples).
        ("xp.vcf.gz", f"bcftools view -S {both} -m2 -M2 -v snps -Oz -o {{o}} {CHR22}"),
        ("yri.vcf.gz", f"bcftools view -S {d}/YRI.txt -Oz -o {{o}} {d}/xp.vcf.gz"),
        ("ceu.vcf.gz", f"bcftools view -S {d}/CEU.txt -Oz -o {{o}} {d}/xp.vcf.gz"),
        ("xp_fair.vcf.gz", f"bcftools +fill-tags {d}/xp.vcf.gz -- -t AC,AN | "
                           f"bcftools view -e 'INFO/AC=={n} || INFO/AC=={2 * n}' -Oz -o {{o}}"),
        ("yri_fair.vcf.gz", f"bcftools view -S {d}/YRI.txt -Oz -o {{o}} {d}/xp_fair.vcf.gz"),
        ("ceu_fair.vcf.gz", f"bcftools view -S {d}/CEU.txt -Oz -o {{o}} {d}/xp_fair.vcf.gz"),
        # XP-nSL: also without duplicate positions and rows monomorphic in both.
        ("dups.tsv", f"bcftools query -f '%CHROM\\t%POS\\n' {d}/xp_fair.vcf.gz | uniq -d > {{o}}"),
        ("xp_clean.vcf.gz", f"bcftools +fill-tags {d}/xp_fair.vcf.gz -- -t AC,AN | "
                            f"bcftools view -T ^{d}/dups.tsv -e 'INFO/AC==0' -Oz -o {{o}}"),
        ("yri_clean.vcf.gz", f"bcftools view -S {d}/YRI.txt -Oz -o {{o}} {d}/xp_clean.vcf.gz"),
        ("ceu_clean.vcf.gz", f"bcftools view -S {d}/CEU.txt -Oz -o {{o}} {d}/xp_clean.vcf.gz"),
    ]
    for name, cmd in steps:
        o = d / name
        if not o.exists():
            print(f"prepare {name}", flush=True)
            sh(cmd.format(o=f"{o}.part") + f" && mv {o}.part {o}")
    for c in ("chr16", "chr10"):
        write_map(chrom_vcf(c), d / f"{c}.map")


def write_map(vcf: Path, out: Path) -> None:
    """selscan's map, one line per VCF row (chr, id, cM, bp), the rate varying
    smoothly between 0.2 and 5 cM/Mb (period 4 Mb) along the chromosome."""
    if out.exists():
        return
    cm, last = 0.0, None
    with open(vcf) as f, open(out, "w") as o:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split("\t", 3)
            bp = int(t[1])
            if last is not None and bp > last:
                mid = (bp + last) / 2
                rate = 0.2 + 4.8 * (0.5 + 0.5 * math.sin(2 * math.pi * mid / 4e6))
                cm += rate * (bp - last) / 1e6
            last = bp
            o.write(f"{t[0]}\t{t[0]}:{bp}\t{cm:.9f}\t{bp}\n")


# -- the comparisons -----------------------------------------------------------
#
# Each has a run function (the jobs) and a report function (the figures).

# Inputs depend on no version: one directory for every pair.
IN = REPO / "bench/results/compat/in"
H = W / "houki"
S = W / "selscan"


def run_ihs(R: Runner) -> None:
    """iHS: the chicken genome (houki in one run, selscan per chromosome)."""
    R.job("ihs.genome.houki", [HOUKI, "--ihs", GENOME, "--no-norm", "--layout", "plain",
                               "--threads", "44", "--out", H / "ihs.genome"])
    for c in chicken_chroms():
        R.job(f"ihs.{c}.selscan", [SELSCAN, "--ihs", "--pmap", "--vcf", chrom_vcf(c),
                                   "--threads", "44", "--out", S / f"ihs.{c}"])


def run_map(R: Runner) -> None:
    for c in ("chr16", "chr10"):
        m = IN / f"{c}.map"
        R.job(f"map.{c}.houki", [HOUKI, "--ihs", chrom_vcf(c), "--map", m, "--no-norm",
                                 "--layout", "plain", "--threads", "8", "--out", H / f"map.{c}"])
        R.job(f"map.{c}.selscan", [SELSCAN, "--ihs", "--map", m, "--vcf", chrom_vcf(c),
                                   "--threads", "8", "--out", S / f"map.{c}"])


NSL_SETS = {"chr16": chrom_vcf("chr16"), "chr22": chrom_vcf("chr22"),
            "chr10": chrom_vcf("chr10"), "yri22": YRI22}


def run_nsl(R: Runner) -> None:
    for c, v in NSL_SETS.items():
        R.job(f"nsl.{c}.houki", [HOUKI, "--nsl", v, "--no-norm", "--layout", "plain",
                                 "--threads", "8", "--out", H / f"nsl.{c}"])
        R.job(f"nsl.{c}.selscan", [SELSCAN, "--nsl", "--vcf", v, "--threads", "8",
                                   "--out", S / f"nsl.{c}"])


def norm_pair(R: Runner, key: str, src: Path, stat: str, opts: list[str]) -> None:
    """houki norm and selscan norm on copies of one plain output file."""
    for tool, base in (("houki", H), ("selscan", S)):
        d = base / f"norm.{key}"
        d.mkdir(parents=True, exist_ok=True)
        f = d / src.name
        if not f.exists():
            shutil.copy(src, f)
        if tool == "houki":
            cmd = [HOUKI, "norm", f"--{stat}", *opts, "--files", f.name]
        else:
            cmd = [SELSCAN, "norm", f"--{stat}", *opts, "--bp-win", "--files", f.name]
        R.job(f"norm.{key}.{tool}", cmd, cwd=d, timed=False)


def run_nsl_norm(R: Runner) -> None:
    R.job("nsl.genome.houki", [HOUKI, "--nsl", GENOME, "--no-norm", "--layout", "plain",
                               "--threads", "44", "--out", H / "nsl.genome"])
    for c in ("genome", "chr10", "yri22"):
        norm_pair(R, f"nsl.{c}", H / f"nsl.{c}.nsl.out", "nsl", ["--crit-percent", "0.01"])


def run_xp(R: Runner) -> None:
    d = IN
    for v in ("", "_fair"):
        R.job(f"xpehh{v}.houki", [HOUKI, "--xpehh", d / f"xp{v}.vcf.gz", "--pop", d / "YRI.txt",
                                  "--ref-pop", d / "CEU.txt", "--layout", "plain", "--no-norm",
                                  "--threads", "44", "--out", H / f"xpehh{v}"])
        R.job(f"xpehh{v}.selscan", [SELSCAN, "--xpehh", "--vcf", d / f"yri{v}.vcf.gz",
                                    "--vcf-ref", d / f"ceu{v}.vcf.gz", "--pmap", "--threads", "44",
                                    "--out", S / f"xpehh{v}"])
    for v, h in (("_raw", "xp"), ("_clean", "xp_clean")):
        a, b = ("yri", "ceu") if v == "_raw" else ("yri_clean", "ceu_clean")
        R.job(f"xpnsl{v}.houki", [HOUKI, "--xpnsl", d / f"{h}.vcf.gz", "--pop", d / "YRI.txt",
                                  "--ref-pop", d / "CEU.txt", "--layout", "plain", "--no-norm",
                                  "--threads", "44", "--out", H / f"xpnsl{v}"])
        R.job(f"xpnsl{v}.selscan", [SELSCAN, "--xpnsl", "--vcf", d / f"{a}.vcf.gz",
                                    "--vcf-ref", d / f"{b}.vcf.gz", "--threads", "44",
                                    "--out", S / f"xpnsl{v}"])
    # Normalisation on the loci with p1 < 1 (selscan's bin), the same file for both.
    for stat, src in (("xpehh", H / "xpehh_fair.xpehh.out"), ("xpnsl", H / "xpnsl_clean.xpnsl.out")):
        p1 = IN / f"{stat}.p1lt1.{stat}.out"
        if src.exists() and not p1.exists():
            with open(src) as f, open(p1, "w") as o:
                hdr = f.readline()
                o.write(hdr)
                ix = hdr.split().index("p1")
                for line in f:
                    if float(line.split("\t")[ix]) < 1.0:
                        o.write(line)
        if p1.exists():
            norm_pair(R, stat, p1, stat, [])


IHH12_SETS = {"chr16": chrom_vcf("chr16"), "chr10": chrom_vcf("chr10"), "yri22": YRI22}


def run_ihh12(R: Runner) -> None:
    for c, v in IHH12_SETS.items():
        R.job(f"ihh12.{c}.houki", [HOUKI, "--ihh12", v, "--no-norm", "--layout", "plain",
                                   "--threads", "8", "--out", H / f"ihh12.{c}"])
        R.job(f"ihh12.{c}.selscan", [SELSCAN, "--ihh12", "--pmap", "--vcf", v, "--threads", "8",
                                     "--out", S / f"ihh12.{c}"])
        R.job(f"ihh12.{c}.nogap.houki", [HOUKI, "--ihh12", v, "--gap-scale", "0", "--no-norm",
                                         "--layout", "plain", "--threads", "8",
                                         "--out", H / f"ihh12.{c}.nogap"])
        R.job(f"ihh12.{c}.nogap.selscan", [SELSCAN, "--ihh12", "--pmap", "--vcf", v,
                                           "--gap-scale", "1000000000", "--threads", "8",
                                           "--out", S / f"ihh12.{c}.nogap"])
    for c in ("chr10", "yri22"):
        norm_pair(R, f"ihh12.{c}", H / f"ihh12.{c}.ihh12.out", "ihh12", ["--crit-percent", "0.01"])


UNPHASED = [("chr16", "nsl"), ("chr10", "ihs"), ("chr10", "nsl"), ("yri22", "ihs"), ("yri22", "nsl")]


def run_unphased(R: Runner) -> None:
    for c, stat in UNPHASED:
        v = NSL_SETS[c]
        R.job(f"unph.{c}.{stat}.houki", [HOUKI, f"--{stat}", "--unphased", v, "--no-norm",
                                         "--layout", "plain", "--threads", "8",
                                         "--out", H / f"unph.{c}"])
        extra = ["--pmap"] if stat == "ihs" else []
        R.job(f"unph.{c}.{stat}.selscan", [SELSCAN, f"--{stat}", "--unphased", *extra, "--vcf", v,
                                           "--threads", "8", "--out", S / f"unph.{c}"])
    norm_pair(R, "unph.chr10.ihs", H / "unph.chr10.ihs.out", "ihs",
              ["--bins", "20", "--crit-percent", "0.01"])


# Unphased XP: YRI against CEU (chr22, the rows XP-nSL is compared on), and
# chicken chr16 and chr10 split into its first 24 samples and the rest.
UNPHASED_XP = ["yri22", "chr16", "chr10"]


def unphased_xp_inputs(c: str) -> tuple[Path, Path, Path, Path, Path]:
    """(houki's VCF, --pop, --ref-pop, selscan's --vcf, --vcf-ref) of set `c`."""
    d = IN
    if c == "yri22":
        return (d / "xp_clean.vcf.gz", d / "YRI.txt", d / "CEU.txt",
                d / "yri_clean.vcf.gz", d / "ceu_clean.vcf.gz")
    v = chrom_vcf(c)
    a, b = d / f"{c}.halfA.txt", d / f"{c}.halfB.txt"
    va, vb = d / f"{c}.halfA.vcf", d / f"{c}.halfB.vcf"
    # Cut by column: these VCFs declare no contigs, which bcftools -S needs.
    names = f"grep -m1 '^#CHROM' {v} | cut -f10- | tr '\\t' '\\n'"
    if not b.exists():
        sh(f"{names} | head -24 > {a} && {names} | tail -n +25 > {b}")
    for cols, out in (("1-33", va), ("1-9,34-", vb)):
        if not out.exists():
            sh(f"cut -f{cols} {v} > {out}.part && mv {out}.part {out}")
    return v, a, b, va, vb


def run_unphased_xp(R: Runner) -> None:
    for c in UNPHASED_XP:
        v, a, b, va, vb = unphased_xp_inputs(c)
        for stat in ("xpehh", "xpnsl"):
            R.job(f"uxp.{c}.{stat}.houki", [HOUKI, f"--{stat}", "--unphased", v, "--pop", a,
                                            "--ref-pop", b, "--layout", "plain", "--no-norm",
                                            "--threads", "8", "--out", H / f"uxp.{c}"])
            extra = ["--pmap"] if stat == "xpehh" else []
            R.job(f"uxp.{c}.{stat}.selscan", [SELSCAN, f"--{stat}", "--unphased", *extra,
                                              "--vcf", va, "--vcf-ref", vb, "--threads", "8",
                                              "--out", S / f"uxp.{c}"])
    # Normalisation of YRI against CEU on the loci with p1 < 1, as for XP.
    for stat in ("xpehh", "xpnsl"):
        src, p1 = H / f"uxp.yri22.{stat}.out", IN / f"uxp.{stat}.p1lt1.{stat}.out"
        if src.exists() and not p1.exists():
            with open(src) as f, open(p1, "w") as o:
                hdr = f.readline()
                o.write(hdr)
                ix = hdr.split().index("p1")
                for line in f:
                    if float(line.split("\t")[ix]) < 1.0:
                        o.write(line)
        if p1.exists():
            norm_pair(R, f"uxp.{stat}", p1, stat, [])


# --trunc-ok on chicken chr16, defaults otherwise: (name, houki and selscan
# options, XP); the XP sets compare its two halves.
TRUNC = [("ihs", ["--ihs"], ["--ihs", "--pmap"], False),
         ("nsl", ["--nsl"], ["--nsl"], False),
         ("ihh12", ["--ihh12"], ["--ihh12", "--pmap"], False),
         ("uihs", ["--ihs", "--unphased"], ["--ihs", "--unphased", "--pmap"], False),
         ("unsl", ["--nsl", "--unphased"], ["--nsl", "--unphased"], False),
         ("xpehh", ["--xpehh"], ["--xpehh", "--pmap"], True),
         ("xpnsl", ["--xpnsl"], ["--xpnsl"], True),
         ("uxpehh", ["--xpehh", "--unphased"], ["--xpehh", "--unphased", "--pmap"], True),
         ("uxpnsl", ["--xpnsl", "--unphased"], ["--xpnsl", "--unphased"], True)]


# --max-extend 50000: a reach short enough that many curves stop at it, so
# sites exactly the limit from their core are common (the test is in bp).
EXTEND = ["--max-extend", "50000"]
EXTEND_SETS = ["ihs", "ihh12", "uihs", "xpehh", "uxpehh"]


def run_flag(R: Runner, key: str, flags: list[str], sets: list[str] | None = None) -> None:
    """The statistics of TRUNC (`sets`, all by default) on chicken chr16 with
    selscan's `flags`."""
    v, a, b, va, vb = unphased_xp_inputs("chr16")
    for name, hopts, sopts, xp in TRUNC:
        if sets is not None and name not in sets:
            continue
        hin = [v, "--pop", a, "--ref-pop", b] if xp else [v]
        sin = ["--vcf", va, "--vcf-ref", vb] if xp else ["--vcf", v]
        R.job(f"{key}.{name}.houki", [HOUKI, *hopts, *hin, *flags, "--layout", "plain",
                                      "--no-norm", "--threads", "8", "--out", H / f"{key}.{name}"])
        R.job(f"{key}.{name}.selscan", [SELSCAN, *sopts, *sin, *flags, "--threads", "8",
                                        "--out", S / f"{key}.{name}"])


def run_trunc(R: Runner) -> None:
    run_flag(R, "trunc", ["--trunc-ok"])


def run_alt(R: Runner) -> None:
    run_flag(R, "alt", ["--alt"])


def run_extend(R: Runner) -> None:
    run_flag(R, "extend", EXTEND, EXTEND_SETS)


# --keep-low-freq: the statistics with a MAF filter (XP has none).
KEEP_SETS = ["ihs", "nsl", "ihh12", "uihs", "unsl"]


def run_keep(R: Runner) -> None:
    run_flag(R, "keep", ["--keep-low-freq"], KEEP_SETS)


# --wagh: XP only (selscan refuses it with --unphased).
WAGH_SETS = ["xpehh", "xpnsl"]


def run_wagh(R: Runner) -> None:
    run_flag(R, "wagh", ["--wagh"], WAGH_SETS)


def run_h12(R: Runner) -> None:
    for c, v, opts in (("yri22", YRI22, []), ("genome", GENOME, ["--threads", "44"])):
        R.job(f"h12.{c}.houki", [HOUKI, "--h12", v, *opts, "--out", H / f"h12.{c}"])
        R.job(f"h12.{c}.allel", [VENV_PY, "-I", REPO / "prototype/garud_reference.py", v,
                                 H / f"h12.{c}.h12.out"], timed=False)


def run_pop(R: Runner) -> None:
    sh(f"mkdir -p {H}/pop")
    R.job("pop.full", ["bash", "-o", "pipefail", "-c",
                       f"bcftools view -m2 -M2 -v snps {CHR22} | {HOUKI} --ihs --nsl - "
                       f"--pop {IN}/YRI.txt --threads 22 --out {H}/pop/full"])
    R.job("pop.cut", [HOUKI, "--ihs", "--nsl", YRI22, "--threads", "22", "--out", H / "pop/cut"])
    R.job("pop.houki_only", [HOUKI, "--ihs", CHR22, "--pop", IN / "YRI.txt", "--threads", "22",
                             "--no-norm", "--out", H / "pop/only"])
    R.job("pop.bcftools", ["bash", "-o", "pipefail", "-c",
                           f"bcftools view -S {IN}/YRI.txt -m2 -M2 -v snps {CHR22} > /dev/null"])


SECTIONS = {"ihs": run_ihs, "map": run_map, "nsl": run_nsl, "nsl_norm": run_nsl_norm, "xp": run_xp,
            "ihh12": run_ihh12, "unphased": run_unphased, "unphased_xp": run_unphased_xp, "trunc": run_trunc, "alt": run_alt, "extend": run_extend, "keep": run_keep, "wagh": run_wagh, "h12": run_h12, "pop": run_pop}


# -- reading and comparing -----------------------------------------------------


def table(path: Path) -> tuple[list[str], dict]:
    """Rows keyed by (chr, pos) of a tab-separated output with a header."""
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        rows = {}
        for line in f:
            t = line.rstrip("\n").split("\t")
            rows[(t[0], int(t[2]))] = t
    return hdr, rows


def half_ulp_sig(x: float) -> float:
    return 0.0 if x == 0 else 0.5 * 10 ** (math.floor(math.log10(abs(x))) - 5)


def within_printing(h: float, s: float) -> bool:
    return abs(h - s) <= 5e-7 + half_ulp_sig(s) + 1e-12


def rel(a: float, b: float) -> float:
    return abs(a - b) / abs(b) if b else (0.0 if a == 0 else math.inf)


def pearson(x: list[float], y: list[float]) -> float:
    mx, my = statistics.fmean(x), statistics.fmean(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy)


def ranks(x: list[float]) -> list[float]:
    order = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and x[order[j + 1]] == x[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def compare(hfile: Path, sfile: Path, cols: list[str], score: str | None = None) -> dict:
    """Shared loci, frequency agreement, and per-column agreement."""
    hh, hr = table(hfile)
    sh_, sr = table(sfile)
    shared = sorted(hr.keys() & sr.keys())
    out = {"houki": len(hr), "selscan": len(sr), "shared": len(shared),
           "houki_only": sorted(hr.keys() - sr.keys()), "selscan_only": len(sr.keys() - hr.keys())}
    fcol = "freq" if "freq" in hh else ("p1" if "p1" in hh else None)
    if fcol:
        hi, si = hh.index(fcol), sh_.index(fcol)
        out["freq_diff"] = sum(abs(float(hr[k][hi]) - float(sr[k][si])) > 1e-6 for k in shared)
    allin = [True] * len(shared)
    for c in cols:
        hi, si = hh.index(c), sh_.index(c)
        hv = [float(hr[k][hi]) for k in shared]
        sv = [float(sr[k][si]) for k in shared]
        ok = [within_printing(a, b) for a, b in zip(hv, sv)]
        allin = [a and b for a, b in zip(allin, ok)]
        rels = [rel(a, b) for a, b in zip(hv, sv)]
        out[c] = {"within_printing": sum(ok), "within_1pct": sum(r <= 0.01 for r in rels),
                  "median_rel": statistics.median(rels) if rels else 0.0,
                  "max_abs": max((abs(a - b) for a, b in zip(hv, sv)), default=0.0)}
    out["all_within_printing"] = sum(allin)
    if score:
        hi, si = hh.index(score), sh_.index(score)
        hv = [float(hr[k][hi]) for k in shared]
        sv = [float(sr[k][si]) for k in shared]
        out["pearson"] = pearson(hv, sv)
        out["spearman"] = pearson(ranks(hv), ranks(sv))
    return out


def ends(vcf: Path, keys: list) -> int:
    """How many of these loci lie more than 1 Mb from both ends of their
    chromosome (first and last row of the VCF)."""
    if not keys:
        return 0
    span = {}
    opener = gzip.open if str(vcf).endswith(".gz") else open
    with opener(vcf, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c, p = line.split("\t", 2)[:2]
            lo, hi = span.get(c, (int(p), int(p)))
            span[c] = (min(lo, int(p)), max(hi, int(p)))
    far = 0
    for c, p in keys:
        lo, hi = span[c]
        far += min(p - lo, hi - p) > 1_000_000
    return far


def norm_compare(key: str, stat: str) -> str:
    """houki norm against selscan norm on the same file: .norm and windows."""
    hd, sd = H / f"norm.{key}", S / f"norm.{key}"
    hn = sorted(hd.glob("*.norm"))
    sn = sorted(sd.glob("*.norm"))
    if not hn or not sn:
        return f"{key}: norm outputs missing"
    hh, hr = table(hn[0])
    sh_, sr = table(sn[0])
    shared = hr.keys() & sr.keys()
    ncol = f"norm_{stat}"
    hi, si = hh.index(ncol), sh_.index(ncol) if ncol in sh_ else len(sh_) - 2
    crit_h, crit_s = hh.index("crit"), len(sh_) - 1
    crit_diff = sum(hr[k][crit_h] != sr[k][crit_s] for k in shared)
    marked = sum(sr[k][crit_s] != "0" for k in shared)
    md = max((abs(float(hr[k][hi]) - float(sr[k][si])) for k in shared), default=0.0)
    s = (f"{key}: .norm loci selscan {len(sr):,} houki {len(hr):,} shared {len(shared):,}; "
         f"crit differs {crit_diff} ({marked:,} marked); max |norm diff| {md:.1e}")
    hw = sorted(hd.glob("*.windows"))
    sw = sorted(sd.glob("*.windows"))
    if hw and sw:
        def win(f):
            rows = [ln.rstrip("\n").split("\t") for ln in open(f)]
            return rows[0], {(r[0], r[1]): r for r in rows[1:]}
        wha, wa = win(sw[0])
        _, wb = win(hw[0])
        both = wa.keys() & wb.keys()
        diff = {}
        for j, c in enumerate(wha[3:], 3):
            n = 0
            for k in both:
                x, y = wa[k][j], wb[k][j]
                if x == "NA" or y == "NA":
                    n += x != y
                elif abs(float(x) - float(y)) > 6e-6 * abs(float(x)) + 6e-7:
                    n += 1
            diff[c] = n
        s += (f"\n  windows: selscan {len(wa)} houki {len(wb)} (houki only {len(wb.keys() - wa.keys())}); "
              f"differing per column {diff}")
    return s


def homozygous_ok(vcf: Path) -> dict:
    """(chr, pos) -> whether both homozygous classes have two or more individuals."""
    out = {}
    opener = gzip.open if str(vcf).endswith(".gz") else open
    with opener(vcf, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.rstrip("\n").split("\t")
            n0 = n2 = 0
            for g in t[9:]:
                a = g[:3]
                if a in ("0|0", "0/0"):
                    n0 += 1
                elif a in ("1|1", "1/1"):
                    n2 += 1
            out[(t[0], int(t[1]))] = n0 >= 2 and n2 >= 2
    return out


def wall(db: dict, key: str) -> str:
    r = db["runs"].get(key)
    if not r or "wall" not in r:
        return "?"
    cpu = r.get("user", 0) + r.get("sys", 0)
    return f"{r['wall']:.2f} s ({cpu:,.0f} CPU-s)"


def report(args) -> None:
    db = load_db()
    only = set(args.only.split(",")) if args.only else set(SECTIONS)
    failed = [k for k, v in db["runs"].items() if v.get("failed")]
    if failed:
        print("FAILED jobs:", failed)
    dates = sorted({v["date"] for v in db["runs"].values()})
    print(f"measured {', '.join(dates)}; houki {first(HOUKI + ' --version')}; "
          f"{first(SELSCAN + ' --version')}\n")

    if "ihs" in only:
        print("## iHS, chicken genome (houki one run; selscan per chromosome)")
        hfile = H / "ihs.genome.ihs.out"
        tmp = S / "ihs.genome.ihs.out"
        with open(tmp, "w") as o:
            o.write("chr\tid\tpos\tfreq\tihh1\tihh0\tihs\n")
            for c in chicken_chroms():
                with open(S / f"ihs.{c}.ihs.out") as f:
                    f.readline()
                    o.writelines(f)
        r = compare(hfile, tmp, ["ihh1", "ihh0", "ihs"], score="ihs")
        print(f"shared {r['shared']:,}; houki {r['houki']:,} selscan {r['selscan']:,}; "
              f"houki-only {len(r['houki_only'])} (beyond 1 Mb of an end: {ends(GENOME, r['houki_only'])}); "
              f"selscan-only {r['selscan_only']}; freq differs {r['freq_diff']}")
        print(f"Pearson {r['pearson']:.6f} Spearman {r['spearman']:.6f}; iHS within 1% "
              f"{100 * r['ihs']['within_1pct'] / r['shared']:.3f}%; iHH1/iHH0 within 1% "
              f"{r['ihh1']['within_1pct']:,} / {r['ihh0']['within_1pct']:,}")
        r10 = compare(H / "ihs.genome.ihs.out", S / "ihs.chr10.ihs.out", ["ihh1", "ihh0"])
        print(f"chr10: selscan {r10['selscan']:,} loci, shared {r10['shared']:,}; iHH1/iHH0 within 1% "
              f"{r10['ihh1']['within_1pct']:,} / {r10['ihh0']['within_1pct']:,}")
        print(f"selscan genome time (sum at 44 threads): "
              f"{sum(db['runs'][f'ihs.{c}.selscan']['wall'] for c in chicken_chroms()):,.0f} s\n")

    if "map" in only:
        print("## --map (one line per row, 0.2-5 cM/Mb)")
        for c in ("chr16", "chr10"):
            r = compare(H / f"map.{c}.ihs.out", S / f"map.{c}.ihs.out", ["ihh1", "ihh0"])
            print(f"{c}: selscan {r['selscan']:,} all in houki: {r['selscan_only'] == 0}; freq differs "
                  f"{r['freq_diff']}; within 1% {r['ihh1']['within_1pct']:,}/{r['ihh0']['within_1pct']:,} "
                  f"of {r['shared']:,}; median rel {r['ihh1']['median_rel']:.1e} / {r['ihh0']['median_rel']:.1e}; "
                  f"houki +{len(r['houki_only'])} (beyond 1 Mb of an end: {ends(chrom_vcf(c), r['houki_only'])})")
        print()

    if "nsl" in only:
        print("## nSL, defaults, 8 threads")
        for c, v in NSL_SETS.items():
            r = compare(H / f"nsl.{c}.nsl.out", S / f"nsl.{c}.nsl.out", ["ihh1", "ihh0", "nsl"])
            print(f"{c}: loci {r['selscan']:,} / {r['houki']:,} shared {r['shared']:,}; freq differs "
                  f"{r['freq_diff']}; all three within printing {r['all_within_printing']:,}")
        print()

    if "nsl_norm" in only:
        print("## nSL normalisation, --crit-percent 0.01")
        for c in ("genome", "chr10", "yri22"):
            print(norm_compare(f"nsl.{c}", "nsl"))
        print()

    if "xp" in only:
        print("## XP-EHH and XP-nSL, 1000 Genomes chr22, YRI against CEU")
        for stat, vs, cols in (("xpehh", ("", "_fair"), ["ihh1", "ihh2", "xpehh"]),
                               ("xpnsl", ("_raw", "_clean"), ["sL1", "sL2", "xpnsl"])):
            for v in vs:
                r = compare(H / f"{stat}{v}.{stat}.out", S / f"{stat}{v}.{stat}.out", cols, score=stat)
                print(f"{stat}{v or ' as is'}: loci selscan {r['selscan']:,} houki {r['houki']:,} shared "
                      f"{r['shared']:,}; all within printing {100 * r['all_within_printing'] / r['shared']:.2f}%; "
                      f"Pearson {r['pearson']:.5f}; {cols[0]} median rel {r[cols[0]]['median_rel']:.2g}; "
                      f"time selscan {wall(db, f'{stat}{v}.selscan')}, houki {wall(db, f'{stat}{v}.houki')}")
            print(norm_compare(stat, stat))
        p1 = table(H / "xpehh_fair.xpehh.out")
        ix = p1[0].index("p1")
        print(f"p1 = 1 loci in xpehh_fair: {sum(float(t[ix]) == 1.0 for t in p1[1].values()):,} "
              f"of {len(p1[1]):,}\n")

    if "ihh12" in only:
        print("## iHH12, defaults, 8 threads")
        for c, v in IHH12_SETS.items():
            r = compare(H / f"ihh12.{c}.ihh12.out", S / f"ihh12.{c}.ihh12.out", ["ihh12"])
            g = compare(H / f"ihh12.{c}.nogap.ihh12.out", S / f"ihh12.{c}.nogap.ihh12.out", ["ihh12"])
            print(f"{c}: loci {r['selscan']:,} / {r['houki']:,}; within printing "
                  f"{100 * r['ihh12']['within_printing'] / r['shared']:.1f}%, gap scale off "
                  f"{100 * g['ihh12']['within_printing'] / g['shared']:.1f}%; time "
                  f"{wall(db, f'ihh12.{c}.selscan')} / {wall(db, f'ihh12.{c}.houki')}")
        for c in ("chr10", "yri22"):
            print(norm_compare(f"ihh12.{c}", "ihh12"))
        print()

    if "unphased" in only:
        print("## Unphased, defaults, 8 threads")
        for c, stat in UNPHASED:
            r = compare(H / f"unph.{c}.{stat}.out", S / f"unph.{c}.{stat}.out", ["ihh1", "ihh0", stat],
                        score=stat)
            line = (f"{c} {stat}: all loci {r['selscan']:,} / {r['houki']:,}, Pearson {r['pearson']:.3f}, "
                    f"within printing {r['all_within_printing']:,}; time {wall(db, f'unph.{c}.{stat}.selscan')}"
                    f" / {wall(db, f'unph.{c}.{stat}.houki')}")
            if stat == "ihs":
                ok = homozygous_ok(NSL_SETS[c])
                hh, hr = table(H / f"unph.{c}.{stat}.out")
                sh_, sr = table(S / f"unph.{c}.{stat}.out")
                hk = {k for k in hr if ok.get(k)}
                sk = {k for k in sr if ok.get(k)}
                both = sorted(hk & sk)
                cols = [(hh.index(x), sh_.index(x)) for x in ("ihh1", "ihh0", stat)]
                win = sum(all(within_printing(float(hr[k][a]), float(sr[k][b])) for a, b in cols)
                          for k in both)
                small = sum(not ok.get(k, True) for k in hr)
                line += (f"\n  both classes >= 2: selscan {len(sk):,} houki {len(hk):,}, within printing "
                         f"{win:,}; houki loci with a class < 2: {small:,} of {len(hr):,} "
                         f"({100 * small / len(hr):.0f}%)")
            print(line)
        print(norm_compare("unph.chr10.ihs", "ihs"))
        print()

    if "unphased_xp" in only:
        print("## Unphased XP-EHH and XP-nSL, defaults, 8 threads")
        for c in UNPHASED_XP:
            for stat, cols in (("xpehh", ["ihh1", "ihh2", "xpehh"]), ("xpnsl", ["sL1", "sL2", "xpnsl"])):
                r = compare(H / f"uxp.{c}.{stat}.out", S / f"uxp.{c}.{stat}.out", cols, score=stat)
                print(f"{c} {stat}: loci selscan {r['selscan']:,} houki {r['houki']:,} shared "
                      f"{r['shared']:,}; all within printing {r['all_within_printing']:,}; Pearson "
                      f"{r['pearson']:.5f}; time {wall(db, f'uxp.{c}.{stat}.selscan')}"
                      f" / {wall(db, f'uxp.{c}.{stat}.houki')}")
        for stat in ("xpehh", "xpnsl"):
            print(norm_compare(f"uxp.{stat}", stat))
        print()

    for key, flag, sets in (("trunc", "--trunc-ok", None), ("alt", "--alt", None),
                            ("extend", " ".join(EXTEND), EXTEND_SETS),
                            ("keep", "--keep-low-freq", KEEP_SETS), ("wagh", "--wagh", WAGH_SETS)):
        if key not in only:
            continue
        print(f"## {flag}, chicken chr16 (XP: its two halves), defaults, 8 threads")
        for name, hopts, _, _ in TRUNC:
            if sets is not None and name not in sets:
                continue
            stat = hopts[0].lstrip("-")
            cols = {"ihs": ["ihh1", "ihh0", "ihs"], "nsl": ["ihh1", "ihh0", "nsl"], "ihh12": ["ihh12"],
                    "xpehh": ["ihh1", "ihh2", "xpehh"], "xpnsl": ["sL1", "sL2", "xpnsl"]}[stat]
            # selscan names its --alt output p.<stat>.alt.out.
            sel = S / f"{key}.{name}.{stat}{'.alt' if key == 'alt' else ''}.out"
            r = compare(H / f"{key}.{name}.{stat}.out", sel, cols,
                        score=None if stat == "ihh12" else stat)
            print(f"{name}: loci selscan {r['selscan']:,} houki {r['houki']:,} shared {r['shared']:,}; "
                  f"all within printing {r['all_within_printing']:,}")
        print()

    if "h12" in only:
        print("## H12 against scikit-allel")
        for c in ("yri22", "genome"):
            r = db["runs"].get(f"h12.{c}.allel", {})
            out = (W / "logs" / f"h12.{c}.allel.out")
            print(f"{c}: rc {r.get('rc')}; {out.read_text().strip()[-400:] if out.exists() else ''}")
        print()

    if "pop" in only:
        print("## --pop")
        for f in ("ihs.out", "nsl.out", "ihs.out.100bins.norm", "nsl.out.100bins.norm",
                  "ihs.out.100bins.norm.100kb.windows", "nsl.out.100bins.norm.100kb.windows"):
            a, b = H / f"pop/full.{f}", H / f"pop/cut.{f}"
            same = a.exists() and b.exists() and a.read_bytes() == b.read_bytes()
            print(f"{f}: {'identical' if same else 'DIFFERENT'}")
        print(f"houki --pop on the whole file: {wall(db, 'pop.houki_only')}; "
              f"bcftools -S cut: {wall(db, 'pop.bcftools')}")


# Jobs that fail by design: selscan 3.1.0's `norm --bp-win` stops on a file
# of several chromosomes (docs/compatibility.md, "What differs").
EXPECTED_FAIL = ["norm.nsl.genome.selscan"]


def summary() -> dict:
    """What docs/compatibility.md takes from a run: the versions and dates,
    failed jobs, and each timed job's wall and CPU time."""
    db = load_db()
    runs = db["runs"]
    return {
        "dir": str(W.relative_to(REPO)) if W.is_relative_to(REPO) else str(W),
        "versions": db.get("versions") or versions(),
        "host": db.get("host") or pins.host(),
        "dates": sorted({v["date"] for v in runs.values()}),
        "failed": sorted(k for k, v in runs.items() if v.get("failed")),
        "timings": {k: {"wall": v["wall"], "cpu": v.get("user", 0) + v.get("sys", 0),
                        "maxrss_mib": v.get("maxrss_mib")}
                    for k, v in runs.items() if "wall" in v},
    }


def first(cmd: str) -> str:
    r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    return (r.stdout + r.stderr).strip().splitlines()[0] if (r.stdout + r.stderr).strip() else "?"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("run", "report", "summary"))
    ap.add_argument("--only", help="comma-separated sections: " + ",".join(SECTIONS))
    machine.add_arguments(ap)
    a = ap.parse_args()
    if a.cmd == "run":
        H.mkdir(parents=True, exist_ok=True)
        S.mkdir(parents=True, exist_ok=True)
        prepare()
        R = Runner(a)
        for name, fn in SECTIONS.items():
            if not a.only or name in a.only.split(","):
                fn(R)
        print("DONE", flush=True)
    elif a.cmd == "summary":
        print(json.dumps(summary(), indent=1))
    else:
        report(a)


if __name__ == "__main__":
    main()
