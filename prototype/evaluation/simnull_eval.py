"""The user-facing simulated-null script (`scripts/simnull.py`) measured on
real panels (docs/research.md, the section after 3.39).

    python3 -m prototype.evaluation.simnull_eval scan ROOT BINARY NAME
    python3 -m prototype.evaluation.simnull_eval run ROOT BINARY NAME [THREADS]
    python3 -m prototype.evaluation.simnull_eval time ROOT BINARY NAME [THREADS]
    python3 -m prototype.evaluation.simnull_eval cases
    python3 -m prototype.evaluation.simnull_eval facts ROOT
    python3 -m prototype.evaluation.simnull_eval outliers ROOT
    python3 -m prototype.evaluation.simnull_eval fit ROOT
    python3 -m prototype.evaluation.simnull_eval spread ROOT
    python3 -m prototype.evaluation.simnull_eval predict ROOT BINARY
    python3 -m prototype.evaluation.simnull_eval eval ROOT [TITLE]

scan runs houki over a real panel, as a user scans their own data, into
ROOT/real/NAME. run calls `scripts/simnull.py` in a subprocess, exactly as
a user calls it, into ROOT/NAME, and keeps its cutoffs.tsv, windows.tsv,
params.json and simnull.log. Both stages resume: a case whose output is
already there is left alone unless its directory is removed. cases lists
the names.

eval reads every directory of ROOT that holds a cutoffs.tsv and writes
ROOT/report.md and ROOT/metrics.csv: per statistic the 1% and 0.1% cutoff
of a locus and of a window with its jackknife error, and, where the case
was given a real scan, the share of the real windows that reach the null's
cutoffs.

The cases are the human panels of Section 3.34 (YRI and CEU on chromosome
22 over the deCODE map's span), the chicken panel of Section 3.36 at each
of its recombination classes, the three ways of treating phase, and runs
that vary the number of replicates. Every case names the real scan it
compares itself with.
"""

from __future__ import annotations

import csv
import json
import pathlib
import shutil
import subprocess
import sys
import time

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "bench"))
import machine  # noqa: E402

SCRIPT = REPO / "scripts" / "simnull.py"
KGP = REPO / "data/bench/1kGP"
DECODE = REPO / "bench/results/rec/rec_real/x7/decode_chr22.map"
CHICKEN = REPO / "data/ixworth.phased.vcf.gz"
CHICKEN_RAW = REPO / "data/ixworth.filtered.vcf.gz"
LEVELS = (0.01, 0.001)

# The chicken classes of Elferink et al. (2010), as Sections 3.35 and 3.36
# use them: the rate, and the chromosome it is read on here.
CHICKEN_CLASSES = {"r21": ("2.1e-8", "1"), "r34": ("3.4e-8", "6"), "r100": ("1.0e-7", "21")}


def human_scan(pop: str, gmap: bool = False, floor: str | None = None,
               extra: list | None = None) -> dict:
    """houki on a real human panel, chromosome 22 over the map's span. The
    panel is scanned both ways, in base pairs and with --map, so that every
    null can be read against the scan measured as it is."""
    span = np.loadtxt(DECODE, usecols=3, dtype=np.int64)
    return {
        "kind": "scan",
        "vcf": str(KGP / "YRI_CEU.chr22.snps.vcf.gz"),
        "args": ["--ihs", "--nsl", "--ihh12", "--pop", str(KGP / f"{pop}.unrelated.txt"),
                 "--region", f"chr22:{span[0]}-{span[-1]}"]
        + (["--map", str(DECODE)] if gmap else [])
        + (["--map-floor", floor] if floor else []) + (extra or []),
    }


def human_null(pop: str, stats: str = "ihs,nsl,ihh12", real: str | None = None,
               reps: int = 10, seed: int = 100, extra: list | None = None,
               scans_map: bool = False) -> dict:
    """A null for a human panel. The simulation always draws its stretch from
    the map; scans_map says whether the regions are then scored on that map,
    as --scans-use-map asks, or in base pairs, which is the default."""
    return {
        "kind": "null",
        "real": real,
        "args": ["--vcf", str(KGP / "YRI_CEU.chr22.snps.vcf.gz"),
                 "--pop", str(KGP / f"{pop}.unrelated.txt"),
                 "--profile", "human", "--deme", pop,
                 "--map", str(DECODE), "--stats", stats,
                 "--replicates", str(reps), "--length", "1e7", "--seed", str(seed)]
        + (["--scans-use-map"] if scans_map else []) + (extra or []),
    }


def chicken_null(cls: str, stats: str = "ihs,nsl,ihh12,h12", real: str | None = None,
                 reps: int = 10, seed: int = 200, extra: list | None = None) -> dict:
    rate, chrom = CHICKEN_CLASSES[cls]
    return {
        "kind": "null",
        "real": real,
        # The unfiltered genotypes carry GQ and the missing calls, which the
        # script reads; the panel that was scanned is the phased one.
        "args": ["--vcf", str(CHICKEN_RAW), "--chrom", chrom,
                 "--profile", "chicken", "--rec", rate,
                 "--stats", stats,
                 "--replicates", str(reps), "--length", "1e7", "--seed", str(seed),
                 *(extra or [])],
    }


# Phasing the simulated genotypes is a step of this evaluation, not of the
# script, which writes them phased and leaves phasing and imputation to the
# user's own pipeline. Beagle 5.5 is not in the devshell, so it is run
# through the flake, as Sections 3.23 and 3.36 run it.
# seed= is given because Beagle seeds itself from the clock otherwise, and a
# run of it can then not be repeated.
BEAGLE = ("nix run " + str(REPO) + "#beagle -- gt={in} out={out} burnin=20 iterations=50 "
          "nthreads=1 seed=99 > /dev/null 2>&1")
# The three ways of treating phase: the true phase without errors, the data's
# errors and missing calls, and the same genotypes phased and imputed again.
# The last one writes the regions unphased, with the VCF's missing genotypes
# scattered one by one, since Beagle imputes them.
WAYS = {"truth": ["--error-rate", "0", "--no-thin"],
        "errors": ["--no-thin"],
        "beagle": ["--no-thin"]}


def script():
    """scripts/simnull.py as a module, for the steps this evaluation adds to
    it. The runs themselves call it as a user does, in a subprocess."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("simnull", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cases() -> dict[str, dict]:
    """Every case, by the directory it is written to."""
    out: dict[str, dict] = {}

    # The human panels of Section 3.34.
    for pop in ("YRI", "CEU"):
        out[pop.lower()] = human_scan(pop)
        out[f"{pop.lower()}_map"] = human_scan(pop, gmap=True)
        out[f"human_{pop.lower()}"] = human_null(pop, real=f"{pop.lower()}_map")
    # The deCODE map leaves 40% of chromosome 22 without a crossover, where
    # iHS becomes extreme (Section 3.37). A rate floor on both sides bounds
    # it (Section 3.38), which the script's own hint points at.
    # The same null at the map's mean rate over its steps, which is what
    # Section 3.34 calls the flat condition: it separates the map's effect
    # from the model's.
    flat = [x for x in human_null("YRI")["args"] if x not in ("--map", str(DECODE))]
    out["human_yri_flat"] = {"kind": "null", "real": "yri",
                             "args": flat + ["--rec", "1.559e-8"]}
    # A window is ranked from 10 loci (`houki norm --min-snps`). The null's
    # thinned regions hold sparse windows, whose share of extreme loci is
    # high, so the same run with a higher limit on both sides says how much
    # of the window cutoff they set.
    out["yri_min100"] = human_scan("YRI", gmap=True, extra=["--min-snps", "100"])
    out["human_yri_min100"] = human_null("YRI", real="yri_min100",
                                         extra=["--houki-args", "--min-snps 100"])
    out["yri_floor"] = human_scan("YRI", gmap=True, floor="0.05")
    out["human_yri_floor"] = human_null("YRI", real="yri_floor",
                                        extra=["--houki-args", "--map-floor 0.05"])
    # The two-population path, once from the profile and once from
    # stdpopsim: the same model, so the same cutoffs at the same seed.
    xp = ["--vcf", str(KGP / "YRI_CEU.chr22.snps.vcf.gz"),
          "--pop", str(KGP / "YRI.unrelated.txt"),
          "--ref-pop", str(KGP / "CEU.unrelated.txt"),
          "--map", str(DECODE), "--stats", "xpehh,rsb",
          "--replicates", "5", "--length", "1e7", "--seed", "300"]
    out["human_xp_profile"] = {"kind": "null", "real": None,
                               "args": xp + ["--profile", "human", "--deme", "YRI,CEU"]}
    out["human_xp_stdpopsim"] = {
        "kind": "null", "real": None,
        "args": xp + ["--stdpopsim", "HomSap/OutOfAfrica_3G09", "--deme", "YRI,CEU",
                      "--mu", "2.35e-8"]}

    # The chicken panel, one run per recombination class.
    for cls, (_, chrom) in CHICKEN_CLASSES.items():
        out[f"chicken_{cls}"] = {
            "kind": "scan", "vcf": str(CHICKEN),
            "args": ["--ihs", "--nsl", "--ihh12", "--h12", "--chrom", chrom]}
        out[f"chicken_null_{cls}"] = chicken_null(cls, real=f"chicken_{cls}")

    # True phase, the data's errors, and a phaser.
    for way, extra in WAYS.items():
        out[f"phase_chicken_{way}"] = chicken_null("r21", reps=20, seed=400, extra=extra)
        out[f"phase_human_{way}"] = human_null("YRI", stats="ihs,nsl,ihh12,h12",
                                               reps=20, seed=500, extra=extra)
        if way == "beagle":
            out[f"phase_chicken_{way}"]["phase"] = BEAGLE
            out[f"phase_human_{way}"]["phase"] = BEAGLE

    # How much simulation a cutoff needs: nested runs, each normalised on its
    # own replicates, since replicate i uses seed + i.
    for k in (5, 10, 20, 50):
        out[f"reps_chicken_k{k}"] = chicken_null("r21", reps=k, seed=600, extra=["--no-thin"])

    # The same two cases again after each change to what the script reads
    # from the VCF, to see what it does to iHH12's cutoffs: spread_* after the
    # stretches were spread over the rows, dens_* after the density was taken
    # from every row's position, fixed_* after a region was drawn where the
    # panel holds loci.
    flat_args = [x for x in human_null("YRI")["args"] if x not in ("--map", str(DECODE))]
    for tag in ("spread", "dens", "fixed"):
        out[f"{tag}_chicken_r21"] = chicken_null("r21", real="chicken_r21")
        out[f"{tag}_yri_flat"] = {"kind": "null", "real": "yri",
                                  "args": flat_args + ["--rec", "1.559e-8"]}

    # Every case whose numbers depend on what the script reads from the VCF,
    # again after the three fixes of research 3.40: the stretches spread over
    # the rows, the density from every row's position, and a region drawn
    # where the panel holds loci. The tables are rebuilt from these.
    # The phasing comparison again from the evaluation's own phasing step,
    # to show it reproduces what the script used to do itself.
    out["v3_phase_chicken_beagle"] = out["phase_chicken_beagle"]

    for name in ("human_yri", "human_ceu", "human_yri_floor", "human_yri_min100",
                 "human_yri_flat", "chicken_null_r21", "chicken_null_r34",
                 "chicken_null_r100", "phase_chicken_truth", "phase_chicken_errors",
                 "phase_chicken_beagle", "reps_chicken_k5", "reps_chicken_k10",
                 "reps_chicken_k20", "reps_chicken_k50"):
        out[f"v2_{name}"] = out[name]

    # The human cases once more, each in both readings, after the script
    # stopped giving --map to every scan of the simulated regions: a cutoff is
    # comparable only with scores measured the same way, so the base-pair
    # reading (_bp, the default) belongs beside Section 3.34, which scanned the
    # panel in base pairs, and the map reading (_map, --scans-use-map) beside a
    # panel scanned with --map. Each null is paired with the real scan measured
    # as it is. Tables 91, 92 and the human rows of 98 come from these.
    # --map-floor has no base-pair reading: houki takes it only with a map.
    out["yri_min100_bp"] = human_scan("YRI", extra=["--min-snps", "100"])
    out["v3_human_yri_bp"] = human_null("YRI", real="yri")
    out["v3_human_ceu_bp"] = human_null("CEU", real="ceu")
    out["v3_human_yri_min100_bp"] = human_null(
        "YRI", real="yri_min100_bp", extra=["--houki-args", "--min-snps 100"])
    out["v3_human_yri_map"] = human_null("YRI", real="yri_map", scans_map=True)
    out["v3_human_ceu_map"] = human_null("CEU", real="ceu_map", scans_map=True)
    out["v3_human_yri_min100_map"] = human_null(
        "YRI", real="yri_min100", scans_map=True, extra=["--houki-args", "--min-snps 100"])
    out["v3_human_yri_floor_map"] = human_null(
        "YRI", real="yri_floor", scans_map=True, extra=["--houki-args", "--map-floor 0.05"])
    # The uniform rate has no map at all, so it has one reading only.
    out["v3_human_yri_flat"] = {"kind": "null", "real": "yri",
                                "args": flat + ["--rec", "1.559e-8"]}

    # Runtime: the default run and a genome's worth of sequence.
    out["time_default_t1"] = chicken_null("r21", stats="ihs", seed=700, extra=["--no-thin"])
    out["time_default_t40"] = chicken_null("r21", stats="ihs", seed=700, extra=["--no-thin"])
    out["time_genome_t40"] = chicken_null("r21", stats="ihs", reps=100, seed=800,
                                          extra=["--no-thin"])
    out["time_200mb_t1"] = chicken_null("r21", stats="ihs", reps=20, seed=800,
                                        extra=["--no-thin"])
    # The same four with the script as it is now. The ones above were timed
    # before the fixes to what the script reads from the VCF.
    for name in ("time_default_t1", "time_default_t40", "time_genome_t40", "time_200mb_t1"):
        out["v4_" + name] = out[name]
    return out


# The numbers of Section 3.34 to reproduce, read from
# bench/results/simnull/chr22/eval.txt, the 30 replicates of chromosome 22
# under the same model and map. The script thins the simulation to the
# panel's density whenever iHH12 is asked for, and thinning changes every
# statistic of that run, so the condition to compare with is that study's
# "thin" and not its "map". Cutoffs: the 99% and 99.9% quantile of the locus
# scores, the 99% quantile of a window's share of extreme loci and of its
# largest score.
STORED = {
    "human_yri": {
        ("ihs", "locus", "score"): (2.64, 3.48),
        ("ihs", "window", "extreme_share"): (0.29, None),
        ("ihs", "window", "max_score"): (4.38, None),
        ("nsl", "locus", "score"): (2.60, 3.52),
        ("nsl", "window", "extreme_share"): (0.26, None),
        ("nsl", "window", "max_score"): (4.75, None),
        ("ihh12", "locus", "score"): (3.92, 6.04),
        ("ihh12", "window", "extreme_share"): (1.00, None),
        ("ihh12", "window", "max_score"): (5.37, None),
    },
    "human_ceu": {
        ("ihs", "locus", "score"): (2.61, 3.42),
        ("ihs", "window", "extreme_share"): (0.41, None),
        ("ihs", "window", "max_score"): (4.02, None),
        ("nsl", "locus", "score"): (2.52, 3.35),
        ("nsl", "window", "extreme_share"): (0.41, None),
        ("nsl", "window", "max_score"): (3.97, None),
        ("ihh12", "locus", "score"): (3.47, 4.87),
        ("ihh12", "window", "extreme_share"): (1.00, None),
        ("ihh12", "window", "max_score"): (4.25, None),
    },
}
STORED["human_yri_floor"] = STORED["human_yri"]
STORED["v2_human_yri"] = STORED["human_yri"]
STORED["v2_human_ceu"] = STORED["human_ceu"]
STORED["v2_human_yri_floor"] = STORED["human_yri"]
for _r in ("bp", "map"):
    STORED[f"v3_human_yri_{_r}"] = STORED["human_yri"]
    STORED[f"v3_human_ceu_{_r}"] = STORED["human_ceu"]
STORED["v3_human_yri_floor_map"] = STORED["human_yri"]
# Table 60's row "gene flow, msprime", which is the chicken profile's own
# model: the chicken null of 200 replicates at 2.1e-8 per bp, read from
# docs/research.md. Its windows come from regions of 0.59 and 1.08 Mb,
# against 10 Mb here, and it was not thinned, as these runs are not.
STORED["reps_chicken_k50"] = {
    ("ihs", "locus", "score"): (2.58, 3.31),
    ("ihs", "window", "extreme_share"): (0.11, None),
    ("ihh12", "locus", "score"): (2.91, None),
    ("ihh12", "window", "extreme_share"): (0.17, None),
}
STORED["v2_reps_chicken_k50"] = STORED["reps_chicken_k50"]
# Where each case's stored numbers come from.
STORED_FROM = {k: ("Section 3.34's chromosome 22 study, its thinned condition"
                   if "human" in k else
                   "Table 60's gene flow row, the chicken null of Section 3.34")
               for k in STORED}
# The share of the real windows that the same study put beyond the null's
# 1% cutoff, by statistic and measure.
STORED_SHARES = {
    "human_yri": {("ihs", "extreme_share"): 0.021, ("ihs", "max_score"): 0.029,
                  ("nsl", "extreme_share"): 0.017, ("nsl", "max_score"): 0.042,
                  ("ihh12", "extreme_share"): 0.000, ("ihh12", "max_score"): 0.013},
    "human_ceu": {("ihs", "extreme_share"): 0.004, ("ihs", "max_score"): 0.013,
                  ("nsl", "extreme_share"): 0.004, ("nsl", "max_score"): 0.021,
                  ("ihh12", "extreme_share"): 0.000, ("ihh12", "max_score"): 0.000},
}
STORED_SHARES["human_yri_floor"] = STORED_SHARES["human_yri"]
for _k in ("human_yri", "human_ceu", "human_yri_floor"):
    STORED_SHARES[f"v2_{_k}"] = STORED_SHARES[_k]
for _r in ("bp", "map"):
    STORED_SHARES[f"v3_human_yri_{_r}"] = STORED_SHARES["human_yri"]
    STORED_SHARES[f"v3_human_ceu_{_r}"] = STORED_SHARES["human_ceu"]
STORED_SHARES["v3_human_yri_floor_map"] = STORED_SHARES["human_yri"]


# --- the stages ---------------------------------------------------------------


def scan_case(root: pathlib.Path, binary: str, name: str, spec: dict, threads: int) -> None:
    out = root / "real" / name
    if any(out.glob("*.norm")) or any(out.glob("*h12.out")):
        print(f"{name}: already scanned", flush=True)
        return
    out.mkdir(parents=True, exist_ok=True)
    cmd = [binary, *spec["args"], spec["vcf"], "--threads", str(threads),
           "--out", str(out / "panel")]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    (out / "scan.log").write_text(" ".join(cmd) + "\n" + r.stderr)
    if r.returncode != 0:
        raise SystemExit(f"{' '.join(cmd)}:\n{r.stderr[-3000:]}")
    print(f"{name}: scanned in {time.time() - t0:.0f} s", flush=True)


def null_case(root: pathlib.Path, binary: str, name: str, spec: dict, threads: int,
              timed: bool = False) -> None:
    out = root / name
    if (out / "cutoffs.tsv").exists():
        print(f"{name}: already run", flush=True)
        return
    args = list(spec["args"])
    if spec.get("real"):
        args += ["--scan-output", str(root / "real" / spec["real"])]
    cmd = [sys.executable, str(SCRIPT), *args, "--houki", binary,
           "--threads", str(threads), "--out", str(out)]
    if timed:
        # GNU time, for the wall time and the peak memory of the whole run
        # (the script, msprime and every scan it starts).
        out.mkdir(parents=True, exist_ok=True)
        cmd = [shutil.which("time") or "/usr/bin/time", "-v",
               "-o", str(out / "time.txt")] + cmd
        machine.flush_disk()
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    out.mkdir(parents=True, exist_ok=True)
    (out / "command.txt").write_text(" ".join(cmd) + "\n")
    (out / "stderr.log").write_text(r.stderr)
    if r.returncode != 0:
        raise SystemExit(f"{' '.join(cmd)}:\n{r.stderr[-3000:]}")
    (out / "seconds.txt").write_text(f"{time.time() - t0:.1f}\n")
    print(f"{name}: {time.time() - t0:.0f} s", flush=True)


def phase_replicate(cfg: dict, rep: int, phaser: str) -> str:
    """One region written unphased, phased and imputed by `phaser`, then
    scanned: the steps the script takes, with the phasing in between."""
    S = script()
    prefix = pathlib.Path(cfg["out"]) / "sim" / f"r{rep:04d}"
    if (prefix.parent / f"r{rep:04d}.DONE").exists():
        return str(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    pos, a, b, map_text, counts = S.simulate(cfg, rep)
    (prefix.parent / f"r{rep:04d}.rows.json").write_text(json.dumps(counts) + "\n")
    names, _ = S.sample_names(cfg)
    vcf = prefix.with_suffix(".vcf")
    vcf.write_bytes(S.vcf_text(pos, a, b, names, phased=False))
    cmd = phaser.format(**{"in": str(vcf), "out": str(prefix) + ".phased"})
    subprocess.run(cmd, shell=True, check=True, capture_output=True)
    scanned = next((p for p in (pathlib.Path(f"{prefix}.phased.vcf.gz"),
                                pathlib.Path(f"{prefix}.phased.vcf")) if p.exists()), None)
    if scanned is None:
        raise SystemExit(f"{cmd}: wrote neither {prefix}.phased.vcf.gz nor .vcf")
    r = subprocess.run(S.scan_args(cfg, prefix, scanned, map_text),
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"houki failed on region {rep}:\n{r.stderr[-2000:]}")
    vcf.unlink(missing_ok=True)
    scanned.unlink(missing_ok=True)
    (prefix.parent / f"r{rep:04d}.DONE").write_text("")
    return str(prefix)


def phase_case(root: pathlib.Path, binary: str, name: str, spec: dict, threads: int) -> None:
    """A null whose regions are phased and imputed before they are scanned.
    The script resolves the settings and normalises the result; only the
    regions are made here, with the VCF's missing genotypes scattered one by
    one, since the phaser imputes them."""
    from concurrent.futures import ProcessPoolExecutor

    out = root / name
    if (out / "cutoffs.tsv").exists():
        print(f"{name}: already run", flush=True)
        return
    S = script()
    argv = [*spec["args"], "--houki", binary, "--threads", str(threads), "--out", str(out)]
    if spec.get("real"):
        argv += ["--scan-output", str(root / "real" / spec["real"])]
    cfg, chosen = S.resolve(S.parser().parse_args(argv))
    # What the script's own --missing rule no longer does: the phaser imputes,
    # so genotypes go missing one by one at the VCF's rate and no row is lost.
    cfg["missing"], cfg["missing_rows"] = cfg["facts"]["missing"], 0.0
    out.mkdir(parents=True, exist_ok=True)
    (out / "command.txt").write_text(" ".join(argv) + f"\n# phased with: {spec['phase']}\n")
    t0 = time.time()
    lines: list[str] = []

    def log(msg: str) -> None:
        lines.append(msg)
        print(msg, flush=True)

    log(f"{name}: {cfg['replicates']} regions, phased with {spec['phase'].split()[0]}")
    with ProcessPoolExecutor(threads) as ex:
        futures = [ex.submit(phase_replicate, cfg, rep, spec["phase"])
                   for rep in range(cfg["replicates"])]
        prefixes = sorted(f.result() for f in futures)
    log(f"  {time.time() - t0:.0f} s for the regions, their phasing and their scans")
    scores = S.normalise(cfg, prefixes, log)
    rows = S.cutoff_rows(cfg, scores)
    S.write_cutoffs(out / "cutoffs.tsv", rows)
    if cfg.get("scan_output"):
        S.write_windows(out / "windows.tsv", cfg, scores, log)
    (out / "params.json").write_text(json.dumps(
        {"simnull": S.VERSION, "phaser": spec["phase"],
         # Not one of the script's own settings: the share of genotypes this
         # step scattered, kept apart from the share of rows the script drops.
         "settings": {**{k: cfg[k] for k in S.SAVED},
                      "missing_genotypes": cfg["missing"]},
         "chosen": chosen, "panel": {k: v for k, v in cfg["facts"].items() if k != "density"},
         "seconds": round(time.time() - t0, 1)}, indent=1) + "\n")
    (out / "seconds.txt").write_text(f"{time.time() - t0:.1f}\n")
    (out / "simnull.log").write_text("\n".join(lines) + "\n")
    print(f"{name}: {time.time() - t0:.0f} s", flush=True)


def run_one(root: pathlib.Path, binary: str, name: str, spec: dict, threads: int,
            timed: bool = False) -> None:
    if spec["kind"] == "scan":
        scan_case(root, binary, name, spec, threads)
    elif spec.get("phase"):
        phase_case(root, binary, name, spec, threads)
    else:
        null_case(root, binary, name, spec, threads, timed)


# The timed cases, with the threads each was measured at.
TIMED = (("v4_time_default_t1", 1), ("v4_time_default_t40", 40),
         ("v4_time_genome_t40", 40), ("v4_time_200mb_t1", 1))


def predict(root: pathlib.Path, binary: str) -> None:
    """What each timed run says it will take, from a dry run of the same
    settings, beside what it took."""
    lines = ["# The time the script predicts, against what the run took", "",
             "Each line is one `--dry-run` of a timed case, which measures one region",
             "and counts the rounds of regions the run needs.", "",
             "| case | threads | estimate | measured |", "|---|---|---|---|"]
    for name, threads in TIMED:
        spec = cases()[name]
        cmd = [sys.executable, str(SCRIPT), *spec["args"], "--houki", binary,
               "--threads", str(threads), "--out", str(root / "dry" / name), "--dry-run"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f"{' '.join(cmd)}:\n{r.stderr[-2000:]}")
        said = next(ln.split("at least ")[1].split(" for ")[0]
                    for ln in r.stderr.splitlines() if "estimated time" in ln)
        took = (root / name / "seconds.txt")
        lines.append(f"| {name} | {threads} | {said} | "
                     + (f"{float(took.read_text()):.0f} s |" if took.exists() else "not run |"))
    (root / "predictions.md").write_text("\n".join(lines) + "\n")
    print((root / "predictions.md").read_text())


# The raw measure behind each statistic, as its output file holds it: the
# columns to add up, and whether the measure is a length in base pairs, in
# sites, or a frequency. A ratio of two integrals (iHS, nSL, XP-EHH, Rsb) is
# summarised by their sum, since the ratio itself cancels the scale.
RAW = {"ihs": ((4, 5), "iHH of both alleles"),
       "nsl": ((4, 5), "haplotype length in sites"),
       "ihh12": ((4,), "integrated EHH12"),
       "h12": ((5,), "H12 of the window"),
       "xpehh": ((5, 7), "iHH of both panels"),
       "rsb": ((5, 6), "iES of both panels")}
# Which null to read against which panel scan.
FIT_PAIRS = (("chicken, 2.1e-8 per bp", "v2_chicken_null_r21", "real/chicken_r21"),
             ("chicken, 3.4e-8 per bp", "v2_chicken_null_r34", "real/chicken_r34"),
             ("chicken, 1.0e-7 per bp", "v2_chicken_null_r100", "real/chicken_r100"),
             ("YRI, in base pairs", "v3_human_yri_bp", "real/yri"),
             ("YRI, on the map", "v3_human_yri_map", "real/yri_map"),
             ("CEU, in base pairs", "v3_human_ceu_bp", "real/ceu"),
             ("CEU, on the map", "v3_human_ceu_map", "real/ceu_map"),
             ("YRI, uniform rate", "v3_human_yri_flat", "real/yri"))
NORMAL = {0.01: 2.58, 0.001: 3.29}  # |z| of the normal distribution


def raw_median(files: list, stat: str):
    """The median of a statistic's raw measure over the files given."""
    cols, _ = RAW[stat]
    parts = []
    for f in files:
        a = np.loadtxt(f, skiprows=1, usecols=cols, ndmin=2)
        parts.append(a.sum(axis=1) if len(cols) > 1 else a[:, 0])
    if not parts:
        return None
    v = np.concatenate(parts)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if len(v) else None


def fit(root: pathlib.Path) -> None:
    """Does the null fit the panel, statistic by statistic? The scores are
    standardised against each side's own loci, so what a cutoff carries over
    is the shape of the raw measure, not its scale: this compares the median
    of the raw measure on both sides, beside the share of the panel's windows
    the null calls extreme and the null's locus cutoff against the normal."""
    import glob

    cut = {}
    for case in {c[1] for c in FIT_PAIRS}:
        f = root / case / "cutoffs.tsv"
        if f.exists():
            cut[case] = read_cutoffs(f)
    shares: dict = {}
    if (root / "windows.csv").exists():
        for r in csv.reader(open(root / "windows.csv")):
            if r[0] != "case":
                shares[(r[0], r[1], r[2], r[3])] = float(r[5])
    lines = ["# Does the null fit the panel, for every statistic", "",
             "`null` and `panel` are the medians of the raw measure, the quantity the",
             "scores are built from, and `ratio` is the panel's over the null's. `windows`",
             "is the share of the panel's own windows that reach the null's 1% cutoff of",
             "the largest score, or of the window value for H12. `locus 1%` is the null's",
             "1% locus cutoff, against 2.58 for a normal tail.", "",
             "| panel | statistic | raw measure | null | panel | ratio | windows | locus 1% |",
             "|---|---|---|---|---|---|---|---|"]
    for label, null, real in FIT_PAIRS:
        for stat in ("ihs", "nsl", "ihh12", "h12"):
            n = raw_median(sorted(glob.glob(str(root / null / "sim" / f"*.{stat}.out"))), stat)
            r = raw_median(sorted(glob.glob(str(root / real / f"panel.{stat}.out"))), stat)
            if n is None or r is None:
                continue
            key = (null, stat, "h12" if stat == "h12" else "max_score", "0.01")
            share = shares.get(key)
            q = cut.get(null, {}).get((stat, "locus", "score", 0.01))
            lines.append(
                f"| {label} | {stat} | {RAW[stat][1]} | {n:.5g} | {r:.5g} | {r / n:.1f} | "
                + (f"{share:.1%} | " if share is not None else "- | ")
                + (f"{q[0]:.2f} |" if q else "- |"))
    # The XP pair has a null but no stored scan of the two panels together.
    for stat in ("xpehh", "rsb"):
        n = raw_median(sorted(glob.glob(str(root / "human_xp_profile" / "sim" / f"*.{stat}.out"))),
                       stat)
        q = read_cutoffs(root / "human_xp_profile" / "cutoffs.tsv").get(
            (stat, "locus", "score", 0.01)) if (root / "human_xp_profile" /
                                                "cutoffs.tsv").exists() else None
        if n is not None:
            lines.append(f"| YRI against CEU | {stat} | {RAW[stat][1]} | {n:.5g} | - | - | - | "
                         + (f"{q[0]:.2f} |" if q else "- |"))
    lines += ["", "No scan of YRI against CEU is stored here, so the two XP statistics have a",
              "null but nothing to compare it with."]
    (root / "fit.md").write_text("\n".join(lines) + "\n")
    print((root / "fit.md").read_text())


def bin_moments(freq, x, bins: int = 100, least: int = 20):
    """The frequency bin of every locus, and the mean and the standard
    deviation of x in each bin, NaN where a bin holds fewer than `least`."""
    b = np.minimum((np.asarray(freq) * bins).astype(int), bins - 1)
    mean, sd = np.full(bins, np.nan), np.full(bins, np.nan)
    for i in range(bins):
        v = x[b == i]
        if len(v) >= least:
            mean[i], sd[i] = v.mean(), v.std()
    return b, mean, sd


def spread(root: pathlib.Path) -> None:
    """What the standardisation removes before a panel is held against its
    null. The unstandardised score of iHS and nSL, per frequency bin, on both
    sides: the ratio of the standard deviations, and the share of the panel's
    loci beyond the null's locus cutoffs when the panel is standardised on
    itself, as houki does, and when it is standardised on the null's mean and
    standard deviation."""
    import glob

    lines = ["# What the standardisation removes", "",
             "`sd ratio` is the standard deviation of the unstandardised score in the",
             "panel over the null's, the median over 100 frequency bins that hold 20",
             "loci on both sides. `shift` is the difference of the bin means in the",
             "null's standard deviations, the median of its size. `1%` and `0.1%` are",
             "the shares of the panel's loci beyond the null's locus cutoffs, the panel",
             "normalised on itself. `1%, null's scale` is the same share with the panel",
             "standardised on the null's mean and standard deviation of each bin.", "",
             "| panel | statistic | sd ratio | shift | 1% | 0.1% | 1%, null's scale |",
             "|---|---|---|---|---|---|---|"]
    for label, null, real in FIT_PAIRS:
        cut = read_cutoffs(root / null / "cutoffs.tsv")
        for stat in ("ihs", "nsl"):
            sims = sorted(glob.glob(str(root / null / "sim" / f"*.{stat}.out")))
            norm = glob.glob(str(root / real / f"panel.{stat}.out.*norm"))
            if not sims or not norm:
                continue
            n = np.concatenate([np.loadtxt(f, skiprows=1, usecols=(3, 6), ndmin=2)
                                for f in sims])
            r = np.loadtxt(norm[0], skiprows=1, usecols=(3, 6, 7), ndmin=2)
            _, mean_n, sd_n = bin_moments(n[:, 0], n[:, 1])
            b, mean_r, sd_r = bin_moments(r[:, 0], r[:, 1])
            ok = np.isfinite(sd_n) & np.isfinite(sd_r)
            on_null = np.abs((r[:, 1] - mean_n[b]) / sd_n[b])[ok[b]]
            own = np.abs(r[:, 2])
            c1 = cut[(stat, "locus", "score", 0.01)][0]
            c01 = cut[(stat, "locus", "score", 0.001)][0]
            lines.append(
                f"| {label} | {stat} | {np.median((sd_r / sd_n)[ok]):.2f} | "
                f"{np.median((np.abs(mean_r - mean_n) / sd_n)[ok]):.2f} | "
                f"{np.mean(own > c1):.2%} | {np.mean(own > c01):.3%} | "
                f"{np.mean(on_null > c1):.1%} |")
    (root / "spread.md").write_text("\n".join(lines) + "\n")
    print((root / "spread.md").read_text())


def outliers(root: pathlib.Path) -> None:
    """How few loci set iHH12's cutoff: the one-bin standardisation with the
    largest raw values left out, for the thinned runs and for one without
    thinning."""
    import glob

    lines = ["# How few loci set iHH12's cutoff", "",
             "The 1% and 0.1% cutoff of the one-bin standardisation with the largest raw",
             "values dropped before the mean and the standard deviation are taken. A run",
             "whose cutoff moves when a ten-thousandth of its loci go rests on those loci.",
             "", "| case | loci | none | top 0.01% | top 0.1% | top 1% |", "|---|---|---|---|---|---|"]
    for case in ("chicken_null_r21", "spread_chicken_r21", "dens_chicken_r21",
                 "fixed_chicken_r21", "v2_chicken_null_r21", "reps_chicken_k10",
                 "v2_reps_chicken_k10", "human_yri_flat", "fixed_yri_flat"):
        files = sorted(glob.glob(str(root / case / "sim" / "*.ihh12.out")))
        if not files:
            continue
        v = np.concatenate([np.loadtxt(f, skiprows=1, usecols=(4,)) for f in files])
        cells = []
        for drop in (0.0, 0.0001, 0.001, 0.01):
            k = int(len(v) * drop)
            w = np.sort(v)[:len(v) - k] if k else v
            z = (v - w.mean()) / w.std()
            cells.append(f"{np.quantile(z, .99):.2f}")
        lines.append(f"| {case} | {len(v)} | " + " | ".join(cells) + " |")
    (root / "outliers.md").write_text("\n".join(lines) + "\n")
    print((root / "outliers.md").read_text())


def facts(root: pathlib.Path) -> None:
    """What the script reads from the chicken panel, chromosome by
    chromosome: the rates of its error process come from the first rows of
    one chromosome, and both vary along the genome."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("simnull", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lines = ["# What the script reads from the chicken panel", "",
             f"`{CHICKEN_RAW.name}`, the unfiltered genotypes, which carry GQ and the",
             "missing calls. Each row is what `vcf_facts` returns for that chromosome:",
             "at most 200,000 rows, from twenty stretches that hold an equal number of",
             "rows each where the file is indexed. The error rate and the missing share",
             "carry the error of their mean over those stretches. The density is per 10 kb",
             "of the whole chromosome, from every row's position.", "",
             "| chromosome | rows read | of | stretches | missing genotypes |"
             " rows with one | GQ error | bins | loci per bin | empty bins |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    import statistics
    for chrom in ("1", "5", "6", "21"):
        f = mod.vcf_facts(str(CHICKEN_RAW), None, chrom)
        d = f["density"]
        lines.append(
            f"| {chrom} | {f['rows_read']} | {f['rows_total']} | {f['stretches']} | "
            f"{f['missing']:.3%} ± {f['missing_se']:.3%} | {f['missing_rows']:.2%} | "
            f"{f['gq_error']:.3%} ± {f['gq_error_se']:.3%} | {len(d)} | "
            f"{statistics.median(d):.0f} | {f['empty_bins']:.1%} |")
    # The whole chromosome, straight from bcftools, for the chromosomes that
    # are cheap enough to read in full.
    lines += ["", "Every row of the whole chromosome, from bcftools, for comparison:", "",
              "| chromosome | rows | missing genotypes | rows with one | GQ error |",
              "|---|---|---|---|---|"]
    for chrom in ("21", "5"):
        q = subprocess.run(["bcftools", "query", "-r", chrom, "-f", "[%GT,%GQ\\t]\\n",
                            str(CHICKEN_RAW)], capture_output=True, text=True, check=True)
        tot = mis = gq_n = rows = crow = crowmis = 0
        err = 0.0
        for line in q.stdout.splitlines():
            rows += 1
            cells = [c for c in line.split("\t") if c]
            alt = call = rmis = 0
            for c in cells:
                gt, _, g = c.partition(",")
                if "." in gt:
                    rmis += 1
                    continue
                a2 = gt.replace("|", "/").split("/")
                alt += sum(x == "1" for x in a2)
                call += len(a2)
                if g not in (".", ""):
                    err += 10.0 ** (-float(g) / 10.0)
                    gq_n += 1
            tot += len(cells)
            mis += rmis
            if call and 0.05 <= alt / call <= 0.95:
                crow += 1
                crowmis += 1 if rmis else 0
        lines.append(f"| {chrom} | {rows} | {mis / tot:.3%} | {crowmis / max(crow, 1):.2%} | "
                     f"{err / max(gq_n, 1):.3%} |")
    (root / "facts.md").write_text("\n".join(lines) + "\n")
    print((root / "facts.md").read_text())


# --- reading the output back ---------------------------------------------------


def read_cutoffs(path: pathlib.Path) -> dict:
    """cutoffs.tsv as {(statistic, level, measure, rate): (cutoff, se, n)}."""
    out = {}
    for line in path.read_text().splitlines():
        if line.startswith("#") or line.startswith("statistic"):
            continue
        f = line.split("\t")
        out[(f[0], f[1], f[2], float(f[3]))] = (float(f[4]), float(f[5]), int(f[6]))
    return out


def read_windows(path: pathlib.Path) -> dict:
    """windows.tsv as {(statistic, measure): p of every real window}."""
    out: dict[tuple[str, str], list[float]] = {}
    for line in path.read_text().splitlines():
        if line.startswith("#") or line.startswith("statistic"):
            continue
        f = line.split("\t")
        out.setdefault((f[0], f[5]), []).append(float(f[7]))
    return out


def evaluate(root: pathlib.Path, title: str = "simnull.py on real panels") -> None:
    found = sorted(p.parent for p in root.glob("*/cutoffs.tsv"))
    if not found:
        raise SystemExit(f"no case with a cutoffs.tsv under {root}")
    lines = [f"# {title}", ""]
    rows = [("case", "statistic", "level", "measure", "rate", "cutoff", "se", "n")]
    shares = [("case", "statistic", "measure", "rate", "windows", "above")]
    for case in found:
        seconds = ((case / "seconds.txt").read_text().strip()
                   if (case / "seconds.txt").exists() else "?")
        params = json.loads((case / "params.json").read_text())
        s = params["settings"]
        # A phasing case scatters missing genotypes. Older ones spell that
        # share `missing`. Every other case drops whole rows and has none.
        genotypes = s.get("missing_genotypes", s.get("missing"))
        # The phaser is a setting of this evaluation, not of the script, so a
        # case written since --phaser went carries it beside the settings.
        phaser = params.get("phaser") or s.get("phaser")
        lines += [f"## {case.name}", "",
                  f"{s['replicates']} regions of {float(s['length']) / 1e6:g} Mb, model "
                  f"{s['model']}, seed {s['seed']}, {seconds} s",
                  f"errors {s['error_rate']:.3g}, "
                  f"missing {s.get('missing_rows') or 0:.3g} of rows"
                  + (f" and {genotypes:.3g} of genotypes" if genotypes else "")
                  + f", thinning {s['thin']}, "
                  f"phaser {'yes' if phaser else 'no'}", "",
                  "| statistic | measure | 1% cutoff | 0.1% cutoff | values |",
                  "|---|---|---|---|---|"]
        cut = read_cutoffs(case / "cutoffs.tsv")
        keys = sorted({(k[0], k[1], k[2]) for k in cut})
        for stat, level, measure in keys:
            cells = []
            for rate in LEVELS:
                q, se, n = cut.get((stat, level, measure, rate), (float("nan"),) * 2 + (0,))
                cells.append(f"{q:.3f} ± {se:.3f}")
                rows.append((case.name, stat, level, measure, rate, f"{q:.6f}", f"{se:.6f}", n))
            n = cut[(stat, level, measure, LEVELS[0])][2]
            lines.append(f"| {stat} | {level} {measure} | {cells[0]} | {cells[1]} | {n} |")
        lines.append("")
        stored = STORED.get(case.name)
        if stored:
            lines += [f"Against {STORED_FROM[case.name]}:", "",
                      "| statistic | measure | rate | stored | new | error | within 2 errors |",
                      "|---|---|---|---|---|---|---|"]
            for key, values in sorted(stored.items()):
                for rate, want in zip(LEVELS, values):
                    if want is None:
                        continue
                    q, se, _ = cut[(*key, rate)]
                    ok = "yes" if abs(q - want) <= 2 * se else "no"
                    lines.append(f"| {key[0]} | {key[1]} {key[2]} | {rate:g} | {want:.2f} | "
                                 f"{q:.2f} | {se:.2f} | {ok} |")
                    rows.append((case.name, key[0], f"stored {key[1]}", key[2], rate,
                                 f"{want:.6f}", "", 0))
            lines.append("")
        if (case / "windows.tsv").exists():
            w = read_windows(case / "windows.tsv")
            head = "| statistic | measure | windows | above 1% | above 0.1% |"
            rule = "|---|---|---|---|---|"
            if case.name in STORED_SHARES:
                head, rule = head + " 3.34 above 1% |", rule + "---|"
            lines += ["Real windows that reach the null's cutoff:", "", head, rule]
            for (stat, measure), ps in sorted(w.items()):
                p = np.array(ps)
                a1, a01 = float((p <= 0.01).mean()), float((p <= 0.001).mean())
                was = STORED_SHARES.get(case.name, {}).get((stat, measure))
                lines.append(f"| {stat} | {measure} | {len(p)} | {a1:.3%} | {a01:.3%} |"
                             + (f" {was:.1%} |" if was is not None else ""))
                shares.append((case.name, stat, measure, 0.01, len(p), f"{a1:.5f}"))
                shares.append((case.name, stat, measure, 0.001, len(p), f"{a01:.5f}"))
            lines.append("")
    (root / "report.md").write_text("\n".join(lines) + "\n")
    with open(root / "metrics.csv", "w") as fh:
        for r in rows:
            fh.write(",".join(str(x) for x in r) + "\n")
    with open(root / "windows.csv", "w") as fh:
        for r in shares:
            fh.write(",".join(str(x) for x in r) + "\n")
    print((root / "report.md").read_text())


def main(argv: list[str]) -> None:
    cmd = argv[0]
    if cmd == "cases":
        for name, spec in cases().items():
            print(f"{name}\t{spec['kind']}")
        return
    if cmd == "fit":
        fit(pathlib.Path(argv[1]))
        return
    if cmd == "outliers":
        outliers(pathlib.Path(argv[1]))
        return
    if cmd == "spread":
        spread(pathlib.Path(argv[1]))
        return
    if cmd == "facts":
        facts(pathlib.Path(argv[1]))
        return
    if cmd == "predict":
        predict(pathlib.Path(argv[1]), argv[2])
        return
    if cmd == "eval":
        evaluate(pathlib.Path(argv[1]), *argv[2:3])
        return
    root, binary, name = pathlib.Path(argv[1]), argv[2], argv[3]
    threads = int(argv[4]) if len(argv) > 4 else 1
    every = cases()
    if name not in every:
        raise SystemExit(f"no case {name}; `cases` lists them")
    spec = every[name]
    if cmd == "scan" and spec["kind"] != "scan":
        raise SystemExit(f"{name} is not a scan")
    if cmd in ("run", "time") and spec["kind"] != "null":
        raise SystemExit(f"{name} is a scan: use `scan`")
    run_one(root, binary, name, spec, threads, timed=cmd == "time")


if __name__ == "__main__":
    main(sys.argv[1:])
