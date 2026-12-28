#!/usr/bin/env python3
"""Tail cutoffs for houki's statistics from neutral simulations.

houki normalises a genome's scores against the genome itself, which always
leaves about 1% of windows in the top 1%. This script simulates neutral data
under a demography you give it, scans the simulations with houki exactly as
you scanned your own data, and reports the score a neutral locus or window
reaches with probability 1% or 0.1%. Given the directory of your own scan, it
takes the statistics and their options from the settings records houki left
there, and it also reports, for every window, the share of neutral windows
that score as high.

Run `simnull.py --help` for the options, their defaults and where the
defaults come from.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import pathlib
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import textwrap
import time

VERSION = "0.1"

# Mutation rates with their sources, for the message when --mu is missing.
MU_EXAMPLES = (
    "chicken 1.91e-9 per site per generation (Wang et al. 2021, generation "
    "time 1 year, the chicken profile's rate), human 1.29e-8 (Jonsson et al. "
    "2017) or 2.35e-8, the rate Gutenkunst et al. (2009) fitted their model "
    "with (stdpopsim's HomSap/OutOfAfrica_3G09 and the human profile)"
)

# Recombination rates, for the message when neither --rec nor --map is
# given. Chicken: the profile's chromosome classes (Elferink et al. 2010, as
# used in docs/research.md 3.34). Neither profile carries a rate of its own.
REC_EXAMPLES = (
    "chicken 2.1e-8 (chromosomes 1-5), 3.4e-8 (6-10) and 1.0e-7 "
    "(microchromosomes), human 1.0e-8 or a map such as deCODE's (Kong et al. 2010)"
)

# Built-in demographies. Each profile carries its demes model as text, so
# that this script needs no other file. mu is per site per generation.
PROFILES: dict[str, dict] = {
    "chicken": {
        "deme": "DOM",
        "mu": 1.91e-9,
        "about": (
            "domestic chicken and red junglefowl after Wang et al. (2021); "
            "the domestic deme DOM, with the model's gene flow. Evaluated in "
            "docs/research.md 3.34 and 3.35."
        ),
        "demes": """
description: >-
  Red junglefowl (G. g. spadiceus, GGS) and domestic chicken (DOM), after
  Wang et al. 2021, BMC Biology 19:118, doi 10.1186/s12915-021-01052-x.
  Recent history (split, sizes, migration): their dadi model 3, Additional
  file 1 Table S3 (point estimates; pop1 = GGS, pop2 = DOM). Older history:
  their PSMC curve for GGS, Additional file 1 Fig. S2, read off the plot by
  eye. Their scaling: mu 1.91e-9 per site per year, generation time 1 year.
  Village and indigenous chickens only: the stronger bottleneck of
  commercial lines is not in this model.
doi:
  - 10.1186/s12915-021-01052-x
time_units: years
generation_time: 1
demes:
  - name: ANC
    epochs:
      - {start_size: 310000, end_time: 1500000}
      - {start_size: 400000, end_time: 700000}
      - {start_size: 650000, end_time: 400000}
      - {start_size: 870000, end_time: 100000}
      - {start_size: 600000, end_time: 50000}
      - {start_size: 300000, end_time: 30000}
      - {start_size: 137774, end_time: 12377}
  - name: GGS
    ancestors: [ANC]
    epochs:
      - {start_size: 256927, end_time: 10279}
      - {start_size: 154433, end_time: 0}
  - name: DOM
    ancestors: [ANC]
    epochs:
      - {start_size: 51687, end_time: 6990}
      - {start_size: 152156, end_time: 0}
migrations:
  - {source: DOM, dest: GGS, rate: 4.62e-7, start_time: 12377, end_time: 10279}
  - {source: GGS, dest: DOM, rate: 1.81e-7, start_time: 12377, end_time: 10279}
  - {source: DOM, dest: GGS, rate: 1.49e-6, start_time: 10279, end_time: 6990}
  - {source: GGS, dest: DOM, rate: 1.46e-6, start_time: 10279, end_time: 6990}
  - {source: DOM, dest: GGS, rate: 8.97e-6, start_time: 6990, end_time: 0}
  - {source: GGS, dest: DOM, rate: 1.74e-5, start_time: 6990, end_time: 0}
""",
    },
    "human": {
        # No default deme: the panel may be any of the three.
        "deme": None,
        "mu": 2.35e-8,
        "about": (
            "the out-of-Africa model of Gutenkunst et al. (2009) with YRI, CEU and CHB, "
            "as stdpopsim's HomSap/OutOfAfrica_3G09 (Adrion et al. 2020), mutation rate "
            "2.35e-8 as in both. Evaluated in docs/research.md 3.34."
        ),
        "demes": """
description: >-
  The three-population out-of-Africa model of Gutenkunst et al. 2009, PLoS
  Genetics 5:e1000695, doi 10.1371/journal.pgen.1000695: YRI, CEU and CHB of
  the 1000 Genomes Project. The same numbers as stdpopsim's
  HomSap/OutOfAfrica_3G09 (Adrion et al. 2020), whose times are in
  generations of 25 years. CEU and CHB grow exponentially after their split,
  at 0.4% and 0.55% per generation. Mutation rate 2.35e-8 per site per
  generation, as the model was fitted with.
doi:
  - 10.1371/journal.pgen.1000695
time_units: generations
demes:
  - name: YRI
    epochs:
      - {start_size: 7300, end_time: 8800}
      - {start_size: 12300, end_time: 0}
  - name: CEU
    ancestors: [YRI]
    start_time: 5600
    epochs:
      - {start_size: 2100, end_time: 848}
      - {start_size: 1000, end_size: 29725.343546388514, end_time: 0}
  - name: CHB
    ancestors: [CEU]
    start_time: 848
    epochs:
      - {start_size: 510, end_size: 54090.331077946525, end_time: 0}
migrations:
  - {demes: [YRI, CEU], rate: 2.5e-4, start_time: 5600, end_time: 848}
  - {demes: [YRI, CEU], rate: 3.0e-5, start_time: 848, end_time: 0}
  - {demes: [YRI, CHB], rate: 1.9e-5}
  - {demes: [CEU, CHB], rate: 9.6e-5}
""",
    },
}

# The statistics this script can calibrate. flags: how houki is asked for
# them; norm: the flag `houki norm` takes, or None for a statistic that has
# windows of its own and no normalisation; score: the column that ranks a
# locus; sided: whether the tail is one-sided (the score itself) or
# two-sided (its absolute value).
STATS: dict[str, dict] = {
    "ihs": {"flags": ["--ihs"], "norm": "--ihs", "score": "norm_ihs", "sided": 2},
    "nsl": {"flags": ["--nsl"], "norm": "--nsl", "score": "norm_nsl", "sided": 2},
    "ihh12": {"flags": ["--ihh12"], "norm": "--ihh12", "score": "norm_ihh12", "sided": 1},
    "xpehh": {"flags": ["--xpehh"], "norm": "--xpehh", "score": "norm_xpehh", "sided": 2},
    "xpnsl": {"flags": ["--xpnsl"], "norm": "--xpnsl", "score": "norm_xpnsl", "sided": 2},
    "rsb": {"flags": ["--rsb"], "norm": "--rsb", "score": "norm_rsb", "sided": 2},
    "h12": {"flags": ["--h12"], "norm": None, "score": "h12", "sided": 1},
}
TWO_POP = ("xpehh", "xpnsl", "rsb")
# The statistics normalised in frequency bins. The others have one bin of
# every locus.
BINNED = ("ihs", "nsl")
# Statistics whose windows the real panel's marker density changes, so the
# simulation is thinned to that density by default (docs/research.md 3.34).
DENSITY_STATS = ("ihh12",)

# Options that belong to this script, not to --houki-args: the scans of the
# simulated data must use this script's own files and samples.
RESERVED = {
    "--pop": "--pop", "--ref-pop": "--ref-pop", "--out": "(the script names the files)",
    "--map": "--map", "--threads": "--threads", "--no-norm": "(the script normalises)",
    "--vcf": "--vcf", "--chrom": "(the simulated regions have one chromosome)",
    "--region": "(the simulated regions have one chromosome)",
}

# --model: fast is msprime.SMCK(1), exact its hudson model. Older params.json
# files carry msprime's names, which still load.
MODELS = ("fast", "exact")
OLD_MODELS = {"smck": "fast", "hudson": "exact"}

BIN = 10_000  # the bin for the marker density read from the VCF
DEFAULT_MAF = 0.05  # houki's own --maf, which --houki-args may change
LEVELS = (0.01, 0.001)  # the tail probabilities reported
# When a 1% window cutoff counts as set by the windows with the fewest loci:
# this many windows beyond it, this share of them in the sparsest tenth
# (docs/research.md 3.50, Table 179). The tenth takes in every window that
# ties with its last one, and where that makes it more than SPARSE_MOST of
# the windows it is no tenth, so nothing is said.
SPARSE_LEAST, SPARSE_SHARE, SPARSE_MOST = 5, 0.9, 0.25


def eprint(*a) -> None:
    print(*a, file=sys.stderr, flush=True)


def listed(names: list[str]) -> str:
    """Names in a sentence: `a`, `a and b`, `a, b and c`."""
    return ", ".join(names[:-1]) + (" and " if names[:-1] else "") + names[-1]


class Fail(Exception):
    """An error with advice: printed as `simnull.py: <message>`."""


def need(name: str):
    """A module this script needs, with advice when it is missing."""
    import importlib

    try:
        return importlib.import_module(name)
    except ImportError:
        raise Fail(f"Python cannot import {name}. This script needs msprime, demes, numpy and, "
                   "for --stdpopsim, stdpopsim: `pip install msprime demes stdpopsim numpy`, or "
                   "run it in houki's development shell (`nix develop`)") from None


def existing(option: str, path: str) -> None:
    """Stop where a file the user names is not there."""
    if not pathlib.Path(path).exists():
        raise Fail(f"{option} {path}: no such file")
    if pathlib.Path(path).is_dir():
        raise Fail(f"{option} {path}: a directory, not a file")


# --- the command line ---------------------------------------------------------


EPILOG_SHORT = """
example
    simnull.py --vcf flock.vcf.gz --profile chicken --rec 2.1e-8 \\
        --scan-output scan/ --out null/

`simnull.py --help` explains every option and what the output means.
"""

EPILOG_LONG = """
examples
  Scan your own data with houki first. Then the least this script needs is
  the same VCF, a demography, the directory your scan wrote and an output
  directory. houki leaves a settings record beside its output, and the script
  takes the statistics and every scoring, filter and normalisation option
  from it, so the simulated regions are read as your own data was. Everything
  else is defaulted and printed before the run.

    simnull.py --vcf flock.vcf.gz --profile chicken --rec 2.1e-8 \\
        --scan-output scan/ --out null/

  --stats picks among the statistics of your scan, and --houki-args adds
  options to its own or replaces them. A scan on a genetic map needs the map
  here too:

    simnull.py --vcf yri.chr22.vcf.gz --pop yri.txt \\
        --stdpopsim HomSap/OutOfAfrica_3G09 --deme YRI --map decode.map \\
        --stats ihs,ihh12 --scan-output scan/ --out null/ --threads 8

  Without a scan, name the statistics and the options yourself:

    simnull.py --vcf flock.vcf.gz --profile chicken --rec 2.1e-8 \\
        --stats ihs,nsl --houki-args "--maf 0.01" --out null/

  Adding your own scan later costs no simulation. With the same --out the
  regions already there are reused, and only the comparison is written:

    simnull.py --params null/params.json --out null/ --scan-output scan/

the output
  cutoffs.tsv holds one row per statistic, level and measure: the score a
  neutral locus or window reaches with probability `rate`, with `se`, the
  jackknife error of that cutoff over the regions, and `n`, the values behind
  it. A locus of your own scan counts as extreme when its |z| reaches the
  locus cutoff, and a window when its measure reaches the window cutoff;
  `extreme_share` is a window's share of loci beyond houki's --crit-val,
  `max_score` its largest score and `mean_score` the mean of its scores.
  XP-EHH, XP-nSL and Rsb rank a window in each tail, so they have the same
  three of the bottom tail as `extreme_share_bottom`, `max_score_bottom` and
  `mean_score_bottom`, the two scores with their sign turned, so that a
  larger value is the more extreme one in every measure.

  windows.tsv, written with --scan-output, places every window of your own
  scan against the null: `p` is the share of neutral windows that reach its
  value, as (1 + as high) / (1 + null windows), and `ranked` is yes in the
  rows of the measure houki ranked your windows by. Windows overlap and are
  correlated, so p is not corrected for multiple testing.

  params.json holds every setting, so `--params` repeats the run. Under
  `beyond_cutoff` it counts the neutral windows beyond each 1% window cutoff
  and how many of those are among the tenth with the fewest loci. simnull.log
  holds what the run printed.

references
  msprime            Baumdicker et al. 2022, Genetics 220:iyab229
  demes              Gower et al. 2022, Bioinformatics 38:2273 (the YAML
                     format: https://popsim-consortium.github.io/demes-spec)
  stdpopsim          Adrion et al. 2020, eLife 9:e54967; Lauterbur et al.
                     2023, eLife 12:RP84874 (published models and maps)
  a demography       this script does not infer one. SMC++ (Terhorst et al.
                     2017), MSMC2 (Schiffels and Wang 2020) or Relate
                     (Speidel et al. 2019) estimate one from your own data
                     and can write demes YAML.
  the chicken model  Wang et al. 2021, BMC Biology 19:118
  the human model    Gutenkunst et al. 2009, PLoS Genetics 5:e1000695
  the defaults       docs/research.md, sections 3.13, 3.34 and 3.40
"""


class _ShowHelp(argparse.Action):
    """-h prints the short page, --help the long one, as houki does."""

    def __init__(self, option_strings, dest, long=False, **kw):
        super().__init__(option_strings, dest, nargs=0, **kw)
        self.long = long

    def __call__(self, p, namespace, values, option_string=None):
        print(parser(long=self.long).format_help())
        p.exit()


def fill(text: str) -> str:
    return textwrap.fill(text, 76)


def parser(long: bool = False) -> argparse.ArgumentParser:
    """The command line. Every option carries a short help and, where it
    needs one, a longer explanation; -h prints the short texts and --help the
    long ones, so that the two cannot drift apart."""
    p = argparse.ArgumentParser(
        prog="simnull.py", add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=textwrap.dedent(__doc__.split("\n\n", 1)[1].split("\nRun `")[0]).strip(),
        epilog=EPILOG_LONG if long else EPILOG_SHORT,
    )

    def opt(group, *names, short: str, full: str = "", **kw):
        group.add_argument(*names, help=(full or short) if long else short, **kw)

    g = p.add_argument_group("help")
    g.add_argument("-h", action=_ShowHelp, long=False, help="this short page")
    g.add_argument("--help", action=_ShowHelp, long=True,
                   help="the long page: every option explained, with the output and examples")
    g.add_argument("--version", action="version", version=f"simnull.py {VERSION}")

    g = p.add_argument_group("input")
    opt(g, "--vcf", metavar="FILE",
        short="the VCF you scanned",
        full="the VCF you scanned. Its samples, marker density, missing calls and GQ set the "
             "defaults below, so give the file your own houki run read, not a subset of it")
    opt(g, "--pop", metavar="FILE",
        short="sample list of the population studied [default: all]",
        full="sample list of the population studied, one name per line, as houki's --pop "
             "[default: every sample in the VCF]")
    opt(g, "--ref-pop", metavar="FILE",
        short="sample list of the reference population",
        full="sample list of the reference population, for XP-EHH, XP-nSL and Rsb")
    opt(g, "--chrom", metavar="NAME",
        short="the chromosome read [default: the first with rows]",
        full="the chromosome whose density, missing calls and GQ are read [default: the first "
             "in the VCF that has rows]. The rates come from stretches spread along it, and "
             "they differ between chromosomes, so pick one that is typical of your data")
    opt(g, "--scan-output", metavar="DIR",
        short="the directory your own houki scan wrote; gives its settings",
        full="the directory your own houki scan wrote: its .norm and .windows files and its "
             "settings records (*.settings.json). The statistics and every scoring, filter "
             "and normalisation option are taken from the records, so the simulated regions "
             "are read as your own data was. With it the script also writes windows.tsv: for "
             "each of your windows, the share of neutral windows that score as high. A scan "
             "split into parts, by chromosome or region, is read whole. It "
             "compares the settings of both sides afterwards and warns where they differ, and "
             "the median raw measure of both sides, warning where the null's haplotypes are "
             "far shorter than your panel's")
    opt(g, "--population", metavar="NAME",
        short="the population of a --pops run to read in --scan-output",
        full="the population whose files and settings records are read in --scan-output, by "
             "the name a houki --pops run gave it. Needed where the directory holds the scans "
             "of several populations, which are never read as parts of one scan. Separate "
             "runs with their own --pop files have no such name and need one directory each. "
             "Without --pop the population's samples are those the --pops file gives it")
    opt(g, "--pops", metavar="FILE",
        short="samples and their populations [default: as your scan read them]",
        full="the file that maps samples to populations, as given to houki --pops: a sample "
             "and its population per line. With --population the population's samples are "
             "read from it, listed in --out and used as --pop is [default: the file your "
             "scan's settings record names]")
    opt(g, "--houki", metavar="PATH", default="houki",
        short="the houki binary [default: %(default)s]",
        full="the houki binary [default: %(default)s, from PATH]")
    opt(g, "--houki-args", metavar='"..."', default="",
        short='scan options to add, for example "--maf 0.01 --unphased"',
        full="options for every scan of the simulated data (for example \"--cutoff 0.05 "
             "--unphased\"). With --scan-output they come after the ones of your scan's "
             "settings record and replace those they name, and without it they are all the "
             "scans get. Not the input, --out, --pop, --ref-pop, --map or --threads: those "
             "are this script's own options. The ones `houki norm` also understands are "
             "passed to it as well, so that both sides are normalised alike")

    g = p.add_argument_group(
        "demography (exactly one)",
        fill("Any species works through --demes or --stdpopsim. A profile is only a model "
             "written into this script, so that you need no file for it. It is not a default.")
        if long else "any species through --demes or --stdpopsim; a profile is a convenience")
    opt(g, "--demes", metavar="FILE", short="a demes YAML model")
    opt(g, "--stdpopsim", metavar="SPECIES/MODEL",
        short="a published model, for example HomSap/OutOfAfrica_3G09",
        full="a published model, for example HomSap/OutOfAfrica_3G09; --stdpopsim list prints "
             "what is available")
    opt(g, "--profile", metavar="NAME", choices=sorted(PROFILES),
        short="a built-in model: " + ", ".join(sorted(PROFILES)),
        full="a model written into this script: chicken (Wang et al. 2021, the domestic deme "
             "DOM) or human (Gutenkunst et al. 2009, the demes YRI, CEU and CHB, as "
             "stdpopsim's HomSap/OutOfAfrica_3G09)")
    opt(g, "--deme", metavar="NAME",
        short="the deme to sample, or two for the XP statistics",
        full="the deme to sample, or two separated by a comma for the XP statistics (the second "
             "is the reference population) [default: DOM for the chicken profile, or the "
             "model's only deme. The human profile and models with several demes need it]")
    opt(g, "--mu", metavar="RATE", type=float,
        short="mutation rate per site per generation",
        full="mutation rate per site per generation; needed unless the model carries one. "
             + MU_EXAMPLES)

    g = p.add_argument_group("recombination (exactly one)")
    opt(g, "--rec", metavar="RATE", type=float,
        short="a uniform rate per site per generation",
        full="a uniform recombination rate per site per generation. " + REC_EXAMPLES)
    opt(g, "--map", metavar="FILE",
        short="a genetic map in houki's format (CHR ID CM BP)",
        full="a genetic map in houki's format (CHR ID CM BP). The simulation recombines along "
             "it, and a rate that varies along the genome is what shapes the haplotype lengths "
             "of the neutral regions, so a map makes them more like real ones. Whether a scan "
             "then measures distance on the map or in base pairs is a separate choice of "
             "scoring, which --scans-use-map makes")
    opt(g, "--scans-use-map", action="store_true", default=None,
        short="scan the regions on the map, as your own scan did [default: base pairs]",
        full="your own scan was run with --map, so the simulated regions are scanned on the map "
             "too. It needs --map FILE, the map they recombine along. Give it exactly when your "
             "own houki command had --map, because a cutoff is only comparable with scores "
             "measured the same way [default: off, the regions are scanned in base pairs]. "
             "Reading a fine map costs loci and makes iHS extreme where "
             "the map holds stretches of almost no recombination, which is why houki's own "
             "guide suggests base pairs for iHS, unphased iHS and XP-EHH: see the map section "
             "of docs/setup.md and research.md 3.26 and 3.37 to 3.39")

    g = p.add_argument_group("simulation")
    opt(g, "--replicates", metavar="N", type=int, default=10,
        short="neutral regions to simulate [default: %(default)s]",
        full="neutral regions to simulate [default: %(default)s; with --length that is 100 Mb, "
             "which research.md 3.34 found enough for a 1%% window cutoff]")
    opt(g, "--length", metavar="BP", type=float, default=10e6,
        short="length of each region [default: 1e7]",
        full="length of each region [default: 1e7; 10 Mb gives a 1%% locus cutoff on its own "
             "(research.md 3.34), and a window cutoff wants more]")
    opt(g, "--model", choices=MODELS, default="fast",
        short="the coalescent msprime simulates [default: %(default)s]",
        full="how msprime simulates the ancestry. fast approximates the coalescent with "
             "recombination and is far quicker; exact is the full coalescent. In msprime's "
             "terms they are SMCK(1), the SMC' of the literature, and hudson [default: "
             "%(default)s. One region of 1 Mb under the built-in chicken profile with 49 "
             "individuals took 1.7 s with fast and 27.9 s with exact here, and 10 Mb took 31 s "
             "with fast while exact was stopped after 6 minutes. Under "
             "HomSap/OutOfAfrica_3G09 with 120 individuals both took 0.3 s for 10 Mb. "
             "research.md 3.35 found a null unchanged by the approximation (Table 75, a "
             "closed line's older history)]")
    opt(g, "--seed", metavar="N", type=int, default=1,
        short="the first seed; region i uses seed + i [default: %(default)s]")
    opt(g, "--threads", metavar="N", type=int, default=1,
        short="regions simulated and scanned at once [default: %(default)s]")
    opt(g, "--samples", metavar="N[,M]",
        short="individuals to simulate [default: as many as --pop has]",
        full="individuals to simulate [default: as many as the VCF's --pop has]")

    g = p.add_argument_group(
        "the data's errors",
        fill("The simulation is read as your own data was: give the VCF you scanned. A VCF "
             "that is already phased and imputed holds no missing call and usually no GQ, so "
             "read the error rate off the unphased calls, as the mean 10^(-GQ/10) over their "
             "genotypes, and pass it as --error-rate. This script phases nothing: phase and "
             "impute your own data beforehand, as you did before you scanned it.")
        if long else "read from the VCF unless given")
    opt(g, "--error-rate", metavar="P", type=float,
        short="share of genotypes called wrong [default: from GQ]",
        full="share of genotypes called as another genotype, drawn uniformly [default: the "
             "mean 10^(-GQ/10) of the VCF's genotypes, or 0 where it has no GQ]. Research.md "
             "3.36 found that this rate is what moves iHH12 and H12 most")
    opt(g, "--missing", metavar="P", type=float,
        short="share of rows dropped for a missing genotype [default: the VCF's]",
        full="share of rows dropped for a missing genotype, which is what houki does with such "
             "a row [default: the share of the VCF's rows at the scan's own --maf (0.05 unless "
             "--houki-args gives another) that hold one]. "
             "Nothing here imputes, so what the simulation loses is rows and not single "
             "genotypes: the same genotype rate scattered over a large panel would empty far "
             "more rows than the data loses")
    opt(g, "--thin", dest="thin", action="store_true", default=None,
        short="match the VCF's loci per 10 kb [default: on for " + ", ".join(DENSITY_STATS) + "]",
        full="keep, per 10 kb, at most as many common loci as the VCF has there [default: on "
             "when the statistics include " + ", ".join(DENSITY_STATS) + ", whose window tails "
             "depend on the marker density (research.md 3.34)]. Thinning reproduces the "
             "panel's spacing, holes included, and research.md 3.40 found that iHH12's cutoffs "
             "then rest on a few loci unless the demography gives haplotypes as long as the "
             "panel's")
    opt(g, "--no-thin", dest="thin", action="store_false", short="never thin")
    opt(g, "--mu-factor", metavar="X", type=float, default=2.0,
        short="mutation rate times this while thinning [default: %(default)s]",
        full="mutation rate times this while thinning, so that there is something to thin "
             "[default: %(default)s]")

    g = p.add_argument_group("output")
    opt(g, "--stats", metavar="LIST",
        short="the statistics, comma separated: " + ", ".join(STATS),
        full="the statistics, comma separated: " + ", ".join(STATS)
             + " [default: every statistic in --scan-output]")
    opt(g, "--out", metavar="DIR",
        short="where the output goes",
        full="where cutoffs.tsv, windows.tsv, params.json and simnull.log are written. A "
             "directory that already holds regions simulated with the same settings, the same "
             "demography, map and sample files and the same houki is reused, so adding "
             "--scan-output later costs no simulation")
    opt(g, "--params", metavar="FILE",
        short="read every setting from an earlier params.json",
        full="read every setting from an earlier run's params.json; later options on the "
             "command line still win")
    opt(g, "--pilot-seconds", metavar="N", type=float, default=300.0,
        short="how long a pilot region may take [default: %(default)s]",
        full="how long the short pilot region may take before the run stops with advice "
             "[default: %(default)s]. The pilot also measures a region of the run's own length "
             "when that fits in this budget, which makes the estimate far closer")
    opt(g, "--keep-vcf", action="store_true",
        short="keep each simulated VCF [default: deleted]",
        full="keep each simulated VCF [default: deleted after its scan]")
    opt(g, "--dry-run", action="store_true",
        short="print the settings and the estimated time, then stop",
        full="print the settings, where each came from and the estimated time, then stop")
    return p


# Settings that params.json carries, and that --params restores. --missing is
# carried as missing_rows, the share of rows it resolved to.
SAVED = ("vcf", "pop", "ref_pop", "chrom", "houki_args", "demes", "stdpopsim", "profile", "deme",
         "mu", "rec", "map", "replicates", "length", "model", "seed", "samples", "error_rate",
         "missing_rows", "thin", "mu_factor", "stats", "pilot_seconds",
         "scans_use_map", "norm_args", "population", "pops")


def given_options(argv: list[str]) -> set:
    """The dests of the options on the command line, abbreviated or not.
    argparse writes a default only where the attribute is missing, so what
    still holds the mark after parsing was not given."""
    unset = object()
    p = parser()
    ns = argparse.Namespace(**{a.dest: unset for a in p._actions})
    p.parse_args(argv, ns)
    return {k for k, v in vars(ns).items() if v is not unset}


def from_params(args: argparse.Namespace, argv: list[str]) -> argparse.Namespace:
    """Fill the settings of params.json in, except the ones given here."""
    given = given_options(argv)
    # What is given also rules out the saved settings that exclude it.
    skip = set(given)
    # A list of your own and the pops file exclude each other.
    if "pop" in given:
        skip.add("pops")
    if "pops" in given:
        skip.add("pop")
    if "rec" in given:
        skip |= {"map", "scans_use_map"}
    if "map" in given:
        skip.add("rec")
    if given & {"demes", "stdpopsim", "profile"}:
        # A deme's name belongs to the model it was chosen in.
        skip |= {"demes", "stdpopsim", "profile", "deme"}
    existing("--params", args.params)
    try:
        saved = json.loads(pathlib.Path(args.params).read_text())
    except ValueError as e:
        raise Fail(f"--params {args.params}: not a JSON file ({e})") from None
    if not isinstance(saved, dict) or not isinstance(saved.get("settings", {}), dict):
        raise Fail(f"--params {args.params}: not a params.json of this script")
    if saved.get("settings", {}).get("phaser"):
        raise Fail(f"{args.params} is from a run that phased the simulated genotypes itself, "
                   "which this script no longer does. Phase and impute your data beforehand, "
                   "then remove \"phaser\" from the file")
    settings = saved.get("settings", {})
    # A population chooses among the files of --scan-output, which is not
    # saved, so without one it is restored only for its samples in --pops.
    samples_from_pops = "pops" in given or ("pop" not in given and bool(settings.get("pops")))
    if "scan_output" not in given and not samples_from_pops:
        skip.add("population")
    args.population_saved = "population" not in skip and bool(settings.get("population"))
    # Where the file's mutation rate came from. A settings.json does not say.
    chosen = saved.get("chosen")
    source = chosen.get("mu") if isinstance(chosen, dict) else None
    # A rate the user did not give belongs to the model it came with.
    if "chosen" in saved and source != "--mu" and given & {"demes", "stdpopsim", "profile"}:
        skip.add("mu")
    if "mu" not in skip:
        args.mu_source = source
    for key, value in settings.items():
        if key in SAVED and key not in skip:
            if key == "model":
                value = OLD_MODELS.get(value, value)
            setattr(args, key, value)
    if (settings and "scans_use_map" not in settings and "scans_use_map" not in given
            and settings.get("map") and args.map is not None):
        # Before the scans could be read in base pairs they always read the
        # map, so a file from then is reproduced that way.
        args.scans_use_map = "params"
    return args


# --- what the VCF says --------------------------------------------------------


MAX_ROWS = 200_000  # rows read from the VCF for the facts below
STRETCHES = 20  # stretches they are read from, spread along the chromosome


def have(cmd: str) -> bool:
    return shutil.which(cmd) is not None


def bcftools_read(path: str, *args: str) -> str:
    """What `bcftools ARGS path` prints about the --vcf."""
    r = subprocess.run(["bcftools", *args, path], capture_output=True, text=True)
    if r.returncode != 0:
        said = r.stderr.strip().splitlines()
        raise Fail(f"--vcf {path}: bcftools could not read it: "
                   + (said[0] if said else f"exit {r.returncode}"))
    return r.stdout


def vcf_samples(path: str) -> list[str]:
    return bcftools_read(path, "query", "-l").split()


def vcf_chroms(path: str) -> list[str]:
    """The chromosomes that hold rows: from the index where there is one,
    else from the rows themselves. The header's contigs are not used, since a
    VCF cut to one chromosome usually keeps the whole list."""
    if any(pathlib.Path(path + ext).exists() for ext in (".tbi", ".csi")):
        r = subprocess.run(["bcftools", "index", "-s", path], capture_output=True, text=True)
        names = [ln.split("\t")[0] for ln in r.stdout.splitlines()
                 if len(ln.split("\t")) == 3 and ln.split("\t")[2] != "0"]
        if names:
            return names
    names = list(dict.fromkeys(bcftools_read(path, "query", "-f", "%CHROM\n").split()))
    if not names:
        raise Fail(f"{path} holds no rows")
    return names


def vcf_rows(path: str, chrom: str) -> int:
    """The rows the index counts on `chrom`, or 0 where there is no index."""
    if not any(pathlib.Path(path + ext).exists() for ext in (".tbi", ".csi")):
        return 0
    r = subprocess.run(["bcftools", "index", "-s", path], capture_output=True, text=True)
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if len(f) == 3 and f[0] == chrom and f[2].isdigit():
            return int(f[2])
    return 0


def has_format(path: str, tag: str) -> bool:
    return f"##FORMAT=<ID={tag}," in bcftools_read(path, "view", "-h")


def row_positions(path: str, chrom: str) -> list:
    """Every row's position on `chrom`. Only the positions are read, which is
    a fast pass even on a long chromosome, and they say where the rows are so
    that a sample of them can be spread over the rows rather than over the
    base pairs."""
    return [int(x) for x in bcftools_read(path, "query", "-r", chrom, "-f", "%POS\n").split()]


def chrom_length(path: str, chrom: str) -> int:
    """The chromosome's length, from the header's contig line, else from the
    last row the index can reach."""
    for line in bcftools_read(path, "view", "-h").splitlines():
        if line.startswith("##contig=") and f"ID={chrom}," in line + ",":
            for field in line.split("<", 1)[-1].rstrip(">").split(","):
                if field.startswith("length="):
                    return int(field.split("=")[1])
    last = bcftools_read(path, "query", "-f", "%POS\n", "-r", chrom).split()
    return int(last[-1]) if last else 0


def read_rows(path: str, pop: str | None, region: str | None, chrom: str, gq: bool, limit: int,
              indexed: bool, maf: float = DEFAULT_MAF):
    """Up to `limit` rows of a region (or of the whole chromosome): their
    positions, whether each is common (at `maf`, the scan's own threshold) and
    complete, and the counts behind the missing share and the error rate."""
    fmt = "%POS[\t%GT,%GQ]\n" if gq else "%POS[\t%GT]\n"
    args = ["bcftools", "query", "-f", fmt]
    if pop:
        args += ["-S", pop]
    args += (["-r", region] if region else ["-r" if indexed else "-t", chrom]) + [path]
    pos, common, whole = [], [], []
    miss = calls = gq_n = n_read = 0
    gq_sum = 0.0
    with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            if n_read >= limit:
                proc.terminate()
                break
            n_read += 1
            f = line.rstrip("\n").split("\t")
            at, alt, tot, row_miss = int(f[0]), 0, 0, 0
            for cell in f[1:]:
                gt, _, q = cell.partition(",")
                if "." in gt:
                    row_miss += 1
                    continue
                calls += 1
                a = gt.replace("|", "/").split("/")
                alt += sum(x == "1" for x in a)
                tot += len(a)
                if q not in (".", ""):
                    try:
                        gq_sum += 10.0 ** (-float(q) / 10.0)
                        gq_n += 1
                    except ValueError:
                        pass
            miss += row_miss
            if tot and maf <= alt / tot <= 1 - maf:
                pos.append(at)
                common.append(at)
                whole.append(row_miss == 0)
        err = proc.stderr.read()
    return {"pos": pos, "whole": whole, "rows": n_read, "miss": miss, "calls": calls,
            "gq_sum": gq_sum, "gq_n": gq_n, "err": err}


def bin_counts(pos: list, whole: list, np) -> tuple:
    """A stretch's loci per BIN, as two vectors: every common locus, and only
    the rows without a missing genotype. The last bin is dropped, since the
    reading can stop inside it."""
    if not pos:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    a = np.array(pos, dtype=np.int64)
    w = np.array(whole, dtype=bool)
    b = a // BIN - a[0] // BIN
    n = int(b[-1]) + 1
    all_bins = np.bincount(b, minlength=n)
    full_bins = np.bincount(b[w], minlength=n)
    if n > 1:  # the reading stopped somewhere inside the last bin
        all_bins, full_bins = all_bins[:-1], full_bins[:-1]
    return all_bins, full_bins


def vcf_facts(path: str, pop: str | None, chrom: str, stretches: int = STRETCHES,
              maf: float = DEFAULT_MAF) -> dict:
    """The panel's facts, from at most MAX_ROWS rows of `chrom`: the loci per
    10 kb at MAF >= `maf` (all of them, and only the rows without a missing
    genotype, which are the ones houki keeps), the share of missing
    genotypes, the share of those rows that hold one, and the mean error rate
    GQ implies (10^(-GQ/10)), where the VCF has GQ.

    With an index the rows come from `stretches` stretches spread evenly along
    the chromosome, since coverage, density and missing calls vary along it.
    The density counts only the bins that were read, so the space between the
    stretches never looks empty. Without an index the first rows are read."""
    np = need("numpy")

    gq = has_format(path, "GQ")
    indexed = any(pathlib.Path(path + ext).exists() for ext in (".tbi", ".csi"))
    length = chrom_length(path, chrom) if indexed else 0
    total = vcf_rows(path, chrom) if indexed else 0
    regions: list[str | None] = [None]
    at: list[int] = []
    budget = MAX_ROWS
    if indexed and total > MAX_ROWS and stretches > 1:
        # The stretches hold an equal number of rows each and are spread over
        # the rows, not over the base pairs: a stretch of a given width holds
        # far fewer rows where the panel is sparse, and such places carry more
        # of the missing calls, so equal widths would weight them too heavily.
        at = row_positions(path, chrom)
        budget = max(MAX_ROWS // stretches, 1)
        step = max(len(at) // stretches, 1)
        regions = []
        for i in range(stretches):
            lo = i * step
            hi = min(lo + budget - 1, len(at) - 1)
            if lo >= len(at):
                break
            regions.append(f"{chrom}:{at[lo]}-{at[hi]}")
    parts = [read_rows(path, pop, r, chrom, gq, budget, indexed, maf) for r in regions]
    pos = [x for part in parts for x in part["pos"]]
    rows_read = sum(part["rows"] for part in parts)
    miss = sum(part["miss"] for part in parts)
    calls = sum(part["calls"] for part in parts)
    gq_n = sum(part["gq_n"] for part in parts)
    gq_sum = sum(part["gq_sum"] for part in parts)
    whole = [x for part in parts for x in part["whole"]]
    if not pos and not calls:
        said = " ".join(part["err"].strip() for part in parts if part["err"].strip())
        raise Fail(f"no usable rows on {chrom} in {path}; is --chrom right?"
                   + (f" bcftools said: {said}" if said else ""))
    # The density is per 10 kb of sequence, so it must be weighted by base
    # pairs, while the rates above are weighted by rows. Every row's position
    # is already known, so the rows per bin are exact over the whole
    # chromosome; the share of them that the panel keeps comes from the
    # stretches that were read.
    if at:
        rows_in_bin = np.bincount(np.array(at, dtype=np.int64) // BIN)
        share = len(pos) / max(rows_read, 1)
        share_full = sum(1 for x in whole if x) / max(rows_read, 1)
        density = np.rint(rows_in_bin * share).astype(np.int64)
        density_complete = np.rint(rows_in_bin * share_full).astype(np.int64)
    else:
        dens, dens_full = [], []
        for part in parts:
            a, b = bin_counts(part["pos"], part["whole"], np)
            dens.append(a)
            dens_full.append(b)
        density = np.concatenate(dens) if dens else np.zeros(0, np.int64)
        density_complete = np.concatenate(dens_full) if dens_full else np.zeros(0, np.int64)
    at = np.array(pos, dtype=np.int64)
    kept = np.array(whole, dtype=bool)
    # How far the rates vary between the stretches: the error of their mean,
    # which says how much of the chromosome the sample has pinned down.
    def spread(values: list) -> float:
        v = np.array([x for x in values if x is not None], dtype=float)
        return float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else 0.0

    per_missing = [part["miss"] / max(part["miss"] + part["calls"], 1) for part in parts
                   if part["rows"]]
    per_gq = [part["gq_sum"] / part["gq_n"] for part in parts if part["gq_n"]]
    return {
        "samples": vcf_samples(path),
        "rows_read": rows_read,
        "rows_total": vcf_rows(path, chrom),
        "stretches": len(parts) if regions[0] else 1,
        "chrom_length": length,
        "first_bp": int(at[0]) if len(at) else 0,
        "last_bp": int(at[-1]) if len(at) else 0,
        "common_loci": int(len(at)),
        "span_bp": int(density.size) * BIN,
        "density": density.tolist(),
        "empty_bins": float((density == 0).mean()) if density.size else 0.0,
        "density_complete": density_complete.tolist(),
        "missing": miss / max(miss + calls, 1),
        "missing_se": spread(per_missing),
        "missing_rows": float(1 - kept.mean()) if len(kept) else 0.0,
        "gq_error": (gq_sum / gq_n) if gq_n else None,
        "gq_error_se": spread(per_gq),
    }


def pop_size(path: str | None, samples: list[str]) -> int:
    if path is None:
        return len(samples)
    names = [ln.split()[0] for ln in pathlib.Path(path).read_text().splitlines()
             if ln.strip() and not ln.startswith("#")]
    known = [n for n in names if n in samples]
    if not known:
        raise Fail(f"none of the {len(names)} samples of {path} is in the VCF")
    return len(known)


def pops_samples(path: str, population: str) -> list[str]:
    """The samples a --pops file gives a population, in the file's order: a
    sample and its population per line, as houki reads it."""
    samples, names = [], []
    for number, line in enumerate(pathlib.Path(path).read_text().splitlines(), 1):
        words = line.split()
        if not words or line.startswith("#"):
            continue
        if len(words) < 2:
            raise Fail(f"--pops {path}, line {number}: a sample without a population")
        names.append(words[1])
        if words[1] == population:
            samples.append(words[0])
    if not samples:
        raise Fail(f"--pops {path}: no population {population}; it has "
                   + (", ".join(sorted(set(names))) or "none"))
    return samples


def population_samples(args: argparse.Namespace, records: list) -> list[str]:
    """The samples of --population where no --pop lists them, from --pops or
    else from the file the newest record of that population names, which
    args.pops is then set to."""
    population = args.population
    if args.pops is None:
        args.pops = next((inp["pops"] for inp in (rec.get("input") or {} for _, rec in records)
                          if inp.get("population") == population and inp.get("pops")), None)
        ask = "give --pops FILE or --pop FILE with the samples"
        if args.pops is None:
            raise Fail(f"--population {population}: no settings record names a --pops file; "
                       + ask)
        if not pathlib.Path(args.pops).is_file():
            raise Fail(f"--population {population}: the --pops file of your scan, {args.pops}, "
                       f"is not there; {ask}")
    samples = pops_samples(args.pops, population)
    if not set(samples) & set(vcf_samples(args.vcf)):
        raise Fail(f"--pops {args.pops}: none of the samples of population {population} is in "
                   "the VCF")
    return samples


# --- the demography and the recombination -------------------------------------


def from_demes(graph):
    """msprime's demography of a demes graph, with the demes of every split
    in the model's own order of populations. msprime lists them in the order
    of a Python set, which changes from one interpreter to the next, and the
    trees of its SMCK model follow that order, so a seed would not repeat."""
    msprime = need("msprime")

    dem = msprime.Demography.from_demes(graph)
    for event in dem.events:
        if isinstance(event, msprime.demography.PopulationSplit):
            event.derived = sorted(event.derived, key=lambda d: dem[d].id)
    return dem


def load_demography(p: dict) -> tuple:
    """(msprime.Demography, the demes it holds, mu, how each was chosen)."""
    msprime = need("msprime")

    chosen = {}
    sources = [k for k in ("demes", "stdpopsim", "profile") if p.get(k)]
    if len(sources) != 1:
        raise Fail("give exactly one demography: --demes FILE, --stdpopsim SPECIES/MODEL or "
                   "--profile NAME (" + ", ".join(sorted(PROFILES)) + ")")
    mu = p.get("mu")
    if p.get("profile"):
        demes = need("demes")

        prof = PROFILES[p["profile"]]
        graph = demes.loads(prof["demes"])
        dem = from_demes(graph)
        chosen["demography"] = f"--profile {p['profile']}: {prof['about']}"
        if mu is None:
            mu, chosen["mu"] = prof["mu"], f"the {p['profile']} profile's rate"
    elif p.get("demes"):
        demes = need("demes")

        try:
            graph = demes.load(p["demes"])
            dem = from_demes(graph)
        except Exception as e:  # the libraries raise many kinds
            raise Fail(f"--demes {p['demes']}: not a demes model ({type(e).__name__}: "
                       f"{' '.join(str(e).split())})") from None
        chosen["demography"] = f"--demes {p['demes']}: {len(graph.demes)} demes, " \
                               f"time in {graph.time_units}"
    else:
        stdpopsim = need("stdpopsim")

        try:
            species_id, model_id = p["stdpopsim"].split("/")
        except ValueError:
            raise Fail("--stdpopsim takes SPECIES/MODEL, for example HomSap/OutOfAfrica_3G09; "
                       "--stdpopsim list prints what is available") from None
        try:
            species = stdpopsim.get_species(species_id)
            model = species.get_demographic_model(model_id)
        except Exception as e:
            raise Fail(f"stdpopsim has no {p['stdpopsim']}: {e}. --stdpopsim list prints what is "
                       "available") from None
        dem = model.model
        chosen["demography"] = f"--stdpopsim {p['stdpopsim']}: {model.description}"
        if mu is None:
            mu = model.mutation_rate or species.genome.mean_mutation_rate
            chosen["mu"] = ("the model's mutation rate" if model.mutation_rate
                            else f"{species_id}'s mean mutation rate (stdpopsim)")
    if mu is None:
        raise Fail("--mu is missing and the model carries no mutation rate. Give --mu: "
                   + MU_EXAMPLES)
    if "mu" not in chosen:
        chosen["mu"] = "--mu"
    return dem, [d.name for d in dem.populations], mu, chosen


def which_demes(p: dict, names: list[str], stats: list[str]) -> list[str]:
    """The one or two demes to sample."""
    two = [s for s in stats if s in TWO_POP]
    if p.get("deme"):
        want = [x.strip() for x in str(p["deme"]).split(",") if x.strip()]
    elif p.get("profile") and PROFILES[p["profile"]]["deme"]:
        want = [PROFILES[p["profile"]]["deme"]]
    elif len(names) == 1:
        want = list(names)
    else:
        raise Fail(f"--deme is missing: the model has {', '.join(names)}. Name the deme your panel "
                   "comes from" + (", and the reference population after a comma" if two else ""))
    for name in want:
        if name not in names:
            raise Fail(f"the model has no deme {name}; it has {', '.join(names)}")
    if two and len(want) != 2:
        raise Fail(f"{', '.join(two)} compare two populations: give --deme STUDIED,REFERENCE")
    if not two and len(want) > 1:
        raise Fail("--deme takes two demes only for " + ", ".join(TWO_POP))
    return want


def read_map(path: str) -> tuple:
    """A houki map (CHR ID CM BP) as (bp, cM) of its longest chromosome."""
    np = need("numpy")

    per: dict[str, list] = {}
    for line in pathlib.Path(path).read_text().splitlines():
        f = line.split()
        if len(f) != 4 or f[0].startswith("#"):
            continue
        try:
            cm, bp = float(f[2]), int(f[3])
        except ValueError:
            continue  # a header line
        per.setdefault(f[0], []).append((bp, cm))
    if not per:
        raise Fail(f"{path} holds no map positions; houki's format is CHR ID CM BP per line")
    name = max(per, key=lambda c: len(per[c]))
    a = np.array(sorted(per[name]), dtype=float)
    return name, a[:, 0].astype(np.int64), a[:, 1]


def map_flat_share(bp, cm) -> float:
    """The share of the map's span in intervals of no genetic distance."""
    np = need("numpy")

    dx = np.diff(bp).astype(float)
    return float(dx[np.diff(cm) <= 0].sum() / dx.sum()) if len(dx) else 0.0


def map_stretch(bp, cm, start: int, length: int):
    """The map over [start, start + length) as (msprime RateMap, houki map
    text with positions 1..length)."""
    msprime = need("msprime")
    np = need("numpy")

    end = start + length
    inner = (bp > start) & (bp < end)
    xs = np.concatenate([[start], bp[inner], [end]]).astype(np.int64)
    ys = np.interp(xs, bp, cm)
    ys = ys - ys[0]
    pos = (xs - start + 1).astype(np.int64)
    rate = np.diff(ys) / 100.0 / np.diff(xs)
    rmap = msprime.RateMap(position=[float(x) for x in (pos - 1)], rate=[float(r) for r in rate])
    text = "".join(f"1\t.\t{y:.6f}\t{x}\n" for x, y in zip(pos, ys))
    return rmap, text


# --- the observation model ----------------------------------------------------


def inject_errors(a, b, rate: float, missing: float, rng):
    """Each genotype wrong with probability `rate` (one of the two other
    genotypes, as in docs/research.md 3.36) and missing with probability
    `missing`. Phase is kept where a genotype is unchanged; a new
    heterozygote takes a random orientation. a, b: the two haplotypes of
    every individual, sites x individuals. Missing genotypes are -1."""
    np = need("numpy")

    dose = (a + b).astype(np.int8)
    u = rng.random(dose.shape)
    hit = (u >= missing) & (u < missing + rate)
    gone = u < missing
    shift = rng.integers(1, 3, size=dose.shape)
    new = np.where(hit, (dose + shift) % 3, dose)
    het = new == 1
    first = rng.random(dose.shape) < 0.5
    out_a, out_b = a.copy(), b.copy()
    out_a[hit] = np.where(new == 2, 1, np.where(het & first, 1, 0))[hit]
    out_b[hit] = np.where(new == 2, 1, np.where(het & ~first, 1, 0))[hit]
    out_a[gone] = -1
    out_b[gone] = -1
    return out_a, out_b


def pick_stretch(counts, nbin: int, rng, maf: float = DEFAULT_MAF) -> int:
    """The bin of the panel's density that a simulated region starts at,
    drawn in proportion to the loci the region would cover. A chromosome
    holds sequence with no locus at all, an arm or a centromere, and a region
    drawn there would be thinned away to nothing."""
    np = need("numpy")

    reach = min(nbin, len(counts))
    # The loci in the region that starts at each bin, the last ones wrapping
    # round, as the thinning itself wraps.
    doubled = np.r_[counts, counts[:reach]]
    rolling = np.cumsum(np.r_[0, doubled])
    weight = (rolling[reach:reach + len(counts)] - rolling[:len(counts)]).astype(float)
    if weight.sum() <= 0:
        raise Fail(f"every 10 kb bin of the panel's density holds no locus at MAF >= {maf:g}, so "
                   "thinning would leave nothing to scan. Check --chrom, or give --no-thin")
    return int(rng.choice(len(counts), p=weight / weight.sum()))


def thin_to_density(pos, g, density: list, rng, maf: float = DEFAULT_MAF):
    """Keep, per 10 kb bin, at most as many common rows (MAF >= `maf`) as the
    VCF has loci in a stretch of `density`; rare rows stay, since houki drops
    them by --maf. The stretch is drawn in proportion to the loci it holds."""
    np = need("numpy")

    f = g.mean(axis=1)
    common = (f >= maf) & (f <= 1 - maf)
    keep = ~common
    b = (pos // BIN).astype(np.int64)
    nbin = int(b.max()) + 1
    counts = np.asarray(density, dtype=np.int64)
    if len(counts) == 0:
        return np.ones(len(pos), bool)
    start = pick_stretch(counts, nbin, rng, maf)
    want = np.resize(np.roll(counts, -start), nbin)
    rows = np.flatnonzero(common)
    order = rows[np.lexsort((rng.random(len(rows)), b[rows]))]  # by bin, random within
    bb = b[order]
    rank = np.arange(len(order)) - np.searchsorted(bb, bb, side="left")
    keep[order[rank < want[bb]]] = True
    return keep


def vcf_text(pos, a, b, names: list[str], phased: bool) -> bytes:
    """One chromosome named 1; a, b are the haplotypes per individual
    (sites x individuals), -1 meaning a missing genotype."""
    np = need("numpy")

    head = ("##fileformat=VCFv4.2\n##contig=<ID=1>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(names) + "\n").encode()
    sep = ord("|") if phased else ord("/")
    body = np.empty((a.shape[0], 4 * a.shape[1]), dtype=np.uint8)
    body[:, 0::4] = np.where(a < 0, ord("."), a + ord("0"))
    body[:, 1::4] = sep
    body[:, 2::4] = np.where(b < 0, ord("."), b + ord("0"))
    body[:, 3::4] = ord("\t")
    body[:, -1] = ord("\n")
    rows = [b"1\t%d\t.\tA\tT\t.\tPASS\t.\tGT\t" % p + body[i].tobytes()
            for i, p in enumerate(pos)]
    return head + b"".join(rows)


# --- one replicate ------------------------------------------------------------


def sample_names(cfg: dict) -> tuple[list[str], list[list[str]]]:
    """The simulated samples, and one list per deme."""
    names, per = [], []
    for deme, n in zip(cfg["demes_sampled"], cfg["sample_counts"]):
        group = [f"{deme}_{i}" for i in range(n)]
        names += group
        per.append(group)
    return names, per


def write_pop_files(cfg: dict) -> list[pathlib.Path]:
    """The sample lists the scans need for the XP statistics, beside the
    output; written once, atomically, since the replicates share them."""
    out = pathlib.Path(cfg["out"])
    out.mkdir(parents=True, exist_ok=True)
    _, per = sample_names(cfg)
    paths = []
    for i, group in enumerate(per, 1):
        path = out / f"pop{i}.txt"
        if not path.exists():
            tmp = out / f"pop{i}.{os.getpid()}.tmp"
            tmp.write_text("".join(f"{s}\n" for s in group))
            tmp.replace(path)
        paths.append(path)
    return paths


def simulate(cfg: dict, rep: int):
    """One neutral region: (positions, haplotype a, haplotype b, the houki
    map of its stretch or None, row counts). The row counts are the rows at
    the scan's own MAF before the data's errors and how many of them houki
    will skip for a missing genotype."""
    msprime = need("msprime")
    np = need("numpy")

    dem, _, mu, _ = load_demography(cfg)
    seed = cfg["seed"] + rep
    length = int(cfg["length"])
    rate, map_text = cfg.get("rec"), None
    if cfg.get("map"):
        name, bp, cm = read_map(cfg["map"])
        span = int(bp[-1] - bp[0])
        if span < length:
            raise Fail(f"the map of {name} spans {span / 1e6:.1f} Mb, less than --length "
                       f"{length / 1e6:.1f} Mb; lower --length")
        offset = int(np.random.default_rng(seed).integers(0, span - length + 1))
        rate, map_text = map_stretch(bp, cm, int(bp[0]) + offset, length)
    samples = dict(zip(cfg["demes_sampled"], cfg["sample_counts"]))
    # fast is msprime.SMCK(1), the SMC-K approximation at k = 1, which
    # docs/research.md 3.35 calls SMC' and the chicken simulations used
    # (prototype/evaluation/chicken/e27.py); exact is msprime's hudson model.
    kind = OLD_MODELS.get(cfg["model"], cfg["model"])
    model = msprime.SMCK(1) if kind == "fast" else "hudson"
    ts = msprime.sim_ancestry(samples, demography=dem, sequence_length=length,
                              recombination_rate=rate, model=model, random_seed=seed)
    factor = cfg["mu_factor"] if cfg["thin"] else 1.0
    ts = msprime.sim_mutations(ts, rate=mu * factor, random_seed=seed,
                               model=msprime.BinaryMutationModel())
    rng = np.random.default_rng(seed)
    g = ts.genotype_matrix().astype(np.int8)
    pos = np.floor(ts.tables.sites.position).astype(np.int64) + 1
    # Rows at a repeated position are dropped, as houki drops them.
    _, first, counts = np.unique(pos, return_index=True, return_counts=True)
    keep = np.zeros(len(pos), bool)
    keep[first[counts == 1]] = True
    g, pos = g[keep], pos[keep]
    # The sample order of sim_ancestry follows the samples dict.
    order = np.concatenate([ts.samples(population=dem[d].id) for d in cfg["demes_sampled"]])
    g = g[:, order]
    maf = cfg.get("maf", DEFAULT_MAF)
    if cfg["thin"]:
        ok = thin_to_density(pos, g, cfg["density"], rng, maf)
        g, pos = g[ok], pos[ok]
    f = g.mean(axis=1)
    common = (f >= maf) & (f <= 1 - maf)
    # Rows lost to missing calls: dropped at the VCF's share (resolve()
    # explains the rule). When thinning, the density already counts only the
    # rows houki keeps, so nothing is dropped here.
    dropped = np.zeros(len(pos), bool)
    p_rows = cfg.get("missing_rows") or 0.0
    if p_rows and not cfg["thin"]:
        dropped = rng.random(len(pos)) < p_rows
    a, b = g[:, 0::2].copy(), g[:, 1::2].copy()
    if cfg["error_rate"] or cfg["missing"]:
        a, b = inject_errors(a, b, cfg["error_rate"], cfg["missing"], rng)
    gapped = dropped | (a < 0).any(axis=1)
    counts = {"common_rows": int(common.sum()), "lost_to_missing": int((common & gapped).sum())}
    a, b, pos = a[~dropped], b[~dropped], pos[~dropped]
    # Monomorphic rows carry no information and houki drops them.
    with np.errstate(invalid="ignore"):
        alt = (a == 1).sum(axis=1) + (b == 1).sum(axis=1)
        called = (a >= 0).sum(axis=1) + (b >= 0).sum(axis=1)
    poly = (alt > 0) & (alt < called)
    return pos[poly], a[poly], b[poly], map_text, counts


def scan_args(cfg: dict, prefix: pathlib.Path, scanned: pathlib.Path, map_text) -> list:
    """The houki command that scans one simulated region, with the map of its
    stretch and the sample lists the XP statistics need."""
    args = [cfg["houki"]]
    for st in cfg["stats"]:
        args += STATS[st]["flags"]
    args += [str(scanned), "--threads", "1", "--no-norm", "--out", str(prefix)]
    if map_text is not None and cfg.get("scans_use_map"):
        gmap = prefix.parent / f"{prefix.name}.map"
        gmap.write_text(map_text)
        args += ["--map", str(gmap)]
    if len(cfg["demes_sampled"]) == 2:
        pops = write_pop_files(cfg)
        args += ["--pop", str(pops[0]), "--ref-pop", str(pops[1])]
    return args + cfg["houki_args_list"]


def run_replicate(cfg: dict, rep: int) -> str:
    """Simulate, observe and scan one replicate; returns its prefix."""
    out = pathlib.Path(cfg["out"])
    prefix = out / "sim" / f"r{rep:04d}"
    if (prefix.parent / f"r{rep:04d}.DONE").exists():
        return str(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    pos, a, b, map_text, counts = simulate(cfg, rep)
    (prefix.parent / f"r{rep:04d}.rows.json").write_text(json.dumps(counts) + "\n")
    names, _ = sample_names(cfg)
    vcf = prefix.with_suffix(".vcf")
    vcf.write_bytes(vcf_text(pos, a, b, names, phased=True))
    args = scan_args(cfg, prefix, vcf, map_text)
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0:
        raise Fail(f"houki failed on replicate {rep} "
                   f"({' '.join(args[:2])} ...):\n{r.stderr.strip()}")
    if not cfg["keep_vcf"]:
        vcf.unlink(missing_ok=True)
    (prefix.parent / f"r{rep:04d}.DONE").write_text("")
    return str(prefix)


# --- the scores of the null ---------------------------------------------------


def houki_help(houki: str, sub: list[str]) -> dict:
    """The long options a houki command takes, read from its own --help: each
    with whether it takes a value, and its default: the value the help names
    on a line of its own, the name of another option whose value it is, or
    None where the help does neither."""
    try:
        r = subprocess.run([houki, *sub, "--help"], capture_output=True, text=True)
    except FileNotFoundError:
        raise Fail(f"houki was not found at {houki}; --houki PATH names it") from None
    except OSError as e:
        raise Fail(f"cannot run {houki} ({e.strerror}); --houki PATH names the houki "
                   "binary") from None
    if r.returncode != 0:
        raise Fail(f"cannot run {houki}: {(r.stderr or r.stdout).strip().splitlines()[:1]}. "
                   "Give --houki PATH.")
    opts: dict = {}
    name = None
    for line in (r.stdout + r.stderr).splitlines():
        s = line.strip()
        # A description is indented further than the options, and can start
        # with an option's name itself.
        if not s.startswith("-") or len(line) - len(line.lstrip()) >= 10:
            default = re.fullmatch(r"\[default: (.*)\]|.*\[default: (--[\w-]+).*\]", s)
            if name and default:
                opts[name] = (opts[name][0], default[1] or default[2])
            continue
        for part in s.split("  ")[0].split(", "):
            part = part.strip()
            if part.startswith("--"):
                name = part.split()[0].split("=")[0]
                opts[name] = (len(part.split()) > 1 or "=" in part, None)
    return opts


def houki_options(houki: str, sub: list[str]) -> dict:
    """The long options a houki command takes, each with whether it takes a
    value."""
    return {name: takes for name, (takes, _) in houki_help(houki, sub).items()}


def arg_words(raw) -> list[str]:
    """--houki-args as a list of words, given either way."""
    return raw.split() if isinstance(raw, str) else list(raw or [])


def scan_maf(raw) -> float:
    """The --maf of the scan being calibrated, read from --houki-args. It
    decides everywhere which rows the panel and the simulated regions keep, so
    it is read before the VCF is."""
    words = arg_words(raw)
    said = None
    for i, a in enumerate(words):
        if a == "--maf" and i + 1 < len(words):
            said = words[i + 1]
        elif a.startswith("--maf="):
            said = a.split("=", 1)[1]
    if said is None:
        return DEFAULT_MAF
    try:
        maf = float(said)
    except ValueError:
        raise Fail(f"--houki-args has --maf {said}, which is not a number. houki takes a "
                   "fraction between 0 and 0.5")
    if not 0.0 <= maf <= 0.5:
        raise Fail(f"--houki-args has --maf {maf:g}. houki takes a fraction between 0 and 0.5")
    return maf


def split_args(houki: str, raw: str) -> tuple[list[str], list[str]]:
    """The user's scan options, split into the ones every scan gets and the
    ones `houki norm` also understands."""
    args = raw.split() if isinstance(raw, str) else list(raw)
    for a in args:
        name = a.split("=")[0]
        if name in RESERVED:
            raise Fail(f"{name} does not belong in --houki-args: give this script's "
                       f"{RESERVED[name]} instead")
    scan = houki_options(houki, [])
    norm = houki_options(houki, ["norm"])
    keep: list[str] = []
    i = 0
    while i < len(args):
        a = args[i]
        name = a.split("=")[0]
        takes = scan.get(name, False) and "=" not in a
        if name in norm:
            keep.append(a)
            if takes and i + 1 < len(args):
                keep.append(args[i + 1])
        i += 1 + (1 if takes and i + 1 < len(args) else 0)
    # This script reads the window columns of the detail layout, so the
    # regions are always normalised in it. The scans still get --layout.
    # --recommended is expanded for each statistic (`stat_norm_args`), and
    # the scans get it.
    return args, drop_args(keep, {"--layout", "--recommended"}, norm)


# Options of the normalisation that belong to some statistics only, and
# whether a value follows them. A scan takes them beside any statistic and
# applies them where they belong, but `houki norm` runs on one statistic and
# refuses the ones that are not its own.
NORM_ARG_STATS = {"--bins": (BINNED, True), "--bin-width": (BINNED, True),
                  "--density-norm": (("ihh12",), False),
                  "--density-window": (("ihh12",), True)}


def norm_args(args: list[str], stat: str) -> list[str]:
    """The normalisation options `houki norm` gets for one statistic: those of
    the scan, without the ones that belong to other statistics."""
    out: list[str] = []
    i = 0
    while i < len(args):
        name = args[i].split("=")[0]
        stats, takes = NORM_ARG_STATS.get(name, ((stat,), False))
        n = 2 if takes and "=" not in args[i] else 1
        if stat in stats:
            out += args[i:i + n]
        i += n
    return out


# What --recommended sets for a statistic's normalisation, which the script
# gives `houki norm` as options of their own: the entries of RECOMMENDED in
# src/main.rs that belong to the normalisation, keyed as houki keys them
# (iHS and nSL by whether the scan is unphased). Keep the two in step; the
# self-test derives this table from houki itself.
RECOMMENDED_NORM = {
    "ihh12": ["--density-norm", "--win-rank", "mean"],
    "unphased_ihs": ["--win-rank", "mean"],
    "unphased_nsl": ["--win-rank", "mean"],
}


def recommended_norm_args(stat: str, unphased: bool) -> list[str]:
    """The normalisation options --recommended sets for one statistic."""
    key = f"unphased_{stat}" if unphased and stat in ("ihs", "nsl") else stat
    return list(RECOMMENDED_NORM.get(key, []))


def stat_norm_args(cfg: dict, stat: str) -> list[str]:
    """The options `houki norm` gets for one statistic: those of your scan's
    record, then the ones given here. Where no record speaks for the
    statistic, --recommended stands for the options houki's preset sets, and
    an option given beside it wins, as in houki. A record carries the preset
    already, houki having applied it to the scan."""
    takes = cfg.get("norm_takes") or {}
    record = (cfg.get("norm_args") or {}).get(stat)
    given = norm_args(cfg.get("norm_args_list") or [], stat)
    if record is None and "--recommended" in (cfg.get("houki_args_list") or []):
        unphased = "--unphased" in cfg["houki_args_list"]
        given = merge_args(recommended_norm_args(stat, unphased), given, takes)
    args = merge_args(record or [], given, takes)
    if "--no-windows" in args:
        # houki refuses the two together, and without windows there is
        # nothing to rank.
        args = drop_args(args, {"--win-rank"}, takes)
    return args


# The measure of each --win-rank, under the name both files give it.
RANKED_BY = {"share": "extreme_share", "mean": "mean_score", "top": "max_score"}
# How the run names each measure, the default last.
RANK_SAID = (("mean", "by their mean score"), ("top", "by their largest score"),
             ("share", "by their share of extreme loci"))


def window_rank(cfg: dict, stat: str) -> str | None:
    """Which measure the windows of one statistic are ranked by, `share`,
    `mean` or `top`, as the scan's record says or else the options given
    here. None where there are no ranked windows: H12, whose windows are its
    own, and a normalisation without them."""
    if not STATS[stat]["norm"]:
        return None
    args = stat_norm_args(cfg, stat)
    if "--no-windows" in args:
        return None
    words = " ".join(args).replace("=", " ").split()
    if "--win-rank" not in words:
        return "share"
    return words[len(words) - words[::-1].index("--win-rank")]


def ranked_measure(cfg: dict, stat: str) -> str | None:
    """The measure the windows of your own scan are ranked by for one
    statistic, by the name cutoffs.tsv and windows.tsv give it. The scan's
    record decides where there is one: an option given here ranks the
    simulated regions another way, not the scan."""
    if not STATS[stat]["norm"]:
        return "h12"  # H12's windows have one measure and no other rank
    rank = window_rank(cfg, stat)
    if cfg.get("scan_output"):
        entry = record_entry(cfg["scan_output"], stat, cfg.get("population")) or {}
        if entry.get("windows"):
            rank = part_settings(entry, "windows")["win_rank"]
    return RANKED_BY.get(rank) if rank else None


def ranks_them(ranked: str | None, measure: str) -> bool:
    """Whether a row of `measure` is of the measure that ranks the windows of
    your own scan. houki ranks both tails of a two-population statistic by the
    same one, so both of its rows are."""
    return measure in (ranked, BOTTOM.get(ranked))


def table(path: pathlib.Path) -> tuple[list[str], list[list[str]]]:
    """A tab-separated table: its header and its rows, comments skipped."""
    lines = [ln for ln in path.read_text().splitlines() if ln and not ln.startswith("#")]
    head = lines[0].split("\t") if lines else []
    return head, [ln.split("\t") for ln in lines[1:]]


def column(path: pathlib.Path, names: tuple[str, ...]):
    """The first of `names` the file has, as a float array."""
    np = need("numpy")

    head, rows = table(path)
    for n in names:
        if n in head:
            k = head.index(n)
            return np.array([float(r[k]) for r in rows if len(r) > k], dtype=float)
    raise Fail(f"{path} has none of the columns {', '.join(names)}; it has {', '.join(head)}")


def locus_scores(path: pathlib.Path, stat: str):
    np = need("numpy")

    x = column(path, (STATS[stat]["score"],))
    x = x[np.isfinite(x)]
    return x if STATS[stat]["sided"] == 1 else np.abs(x)


def window_class(stat: str) -> str:
    """Which columns of a window file a statistic is ranked by, as
    `Window::measure` in src/post/windows.rs ranks it: two populations have a
    top tail of their own, a one-sided statistic is read as it is scored, and
    the others by the sizes of their scores."""
    if stat in TWO_POP:
        return "two_populations"
    return "one_sided" if STATS[stat]["sided"] == 1 else "two_tailed"


# What a window is scored by: the column of the .windows file (or of H12's
# own output) per class of statistic. XP-EHH, XP-nSL and Rsb rank a window in
# each of its two tails, so they have the three measures of the bottom tail
# besides. Larger is more extreme in every measure, as `Window::measure` has
# it, so no size is ever taken here.
MEASURES = {
    "extreme_share": {"two_tailed": "frac_extreme", "one_sided": "frac_extreme",
                      "two_populations": "frac_top"},
    "max_score": {"two_tailed": "score", "one_sided": "score",
                  "two_populations": "top_score"},
    "mean_score": {"two_tailed": "mean_abs_norm", "one_sided": "mean_norm",
                   "two_populations": "mean_norm"},
    "extreme_share_bottom": {"two_populations": "frac_bottom"},
    "max_score_bottom": {"two_populations": "bottom_score"},
    "mean_score_bottom": {"two_populations": "mean_norm"},
    "h12": {"one_sided": "h12"},
}
# The measures read as the negative of their column: the bottom tail's
# smallest score and its mean, which are the more extreme the lower they are.
NEGATED = ("max_score_bottom", "mean_score_bottom")
# The bottom tail's name of a measure, for the two-population statistics.
BOTTOM = {"extreme_share": "extreme_share_bottom", "max_score": "max_score_bottom",
          "mean_score": "mean_score_bottom"}
# The column that says whether a window was ranked, which is negative where
# it holds too few loci. The XP statistics name theirs after the tail, and
# houki ranks both tails of a window together (`write_xp_window` in
# src/post/windows.rs), so a window is either in both or in neither.
RANK = ("perc", "perc_top", "perc_bottom")


def window_measures(stat: str) -> tuple:
    """The measures of a statistic's windows, by the name both files give
    them: H12's own value, or the three of a window and, for two populations,
    the three of its bottom tail after them."""
    if STATS[stat]["norm"] is None:
        return ("h12",)
    cls = window_class(stat)
    return tuple(m for m, where in MEASURES.items() if m != "h12" and cls in where)


def window_values(path: pathlib.Path, stat: str) -> dict:
    """A window file's measures, over the windows with enough loci to be
    ranked: the share of extreme loci, the largest score and the mean for a
    normalised statistic, each tail's own for two populations, the h12 value
    for H12. `missing` names the measures whose column the file does not
    have, which the plain layout leaves out. `n_snps` holds the windows'
    locus counts, which H12's have not."""
    np = need("numpy")

    head, rows = table(path)
    idx = {n: i for i, n in enumerate(head)}
    want = window_measures(stat)
    # A window with too few loci carries no score and is left out, as
    # `houki norm --min-snps` leaves it out of the ranking.
    ranks = [idx[n] for n in RANK if n in idx]
    ranked = [r for r in rows if all(float(r[k]) >= 0 for k in ranks)]
    out: dict = {"rows": ranked, "index": idx, "n": len(ranked), "missing": []}
    if "n_snps" in idx:
        out["n_snps"] = np.array([int(r[idx["n_snps"]]) for r in ranked], dtype=int)
    for measure in want:
        name = MEASURES[measure].get(window_class(stat))
        if name is None or name not in idx:
            out["missing"].append(measure)
            continue
        values = np.array([float(r[idx[name]]) for r in ranked], dtype=float)
        out[measure] = -values if measure in NEGATED else values
    return out


def leave_one_out(parts: list, rate: float):
    """np.quantile(pooled values without parts[i], 1 - rate) for every i, from
    one sort of the pool and one of each part."""
    np = need("numpy")

    pool = np.sort(np.concatenate(parts))
    nans = np.isnan(pool).sum()
    loo = np.empty(len(parts))
    for i, part in enumerate(parts):
        part = np.sort(part)
        m = len(pool) - len(part)
        if nans > np.isnan(part).sum():
            loo[i] = np.nan
            continue

        def kth(k):
            # The smallest pooled value that k + 1 of the other parts' values
            # do not exceed.
            lo, hi = 0, len(pool) - 1
            while lo < hi:
                mid = (lo + hi) // 2
                v = pool[mid]
                if pool.searchsorted(v, "right") - part.searchsorted(v, "right") > k:
                    hi = mid
                else:
                    lo = mid + 1
            return pool[lo]

        at = (m - 1) * (1 - rate)
        k = int(at)
        a, b, t = kth(k), kth(min(k + 1, m - 1)), at - k
        # numpy's _lerp, which works from the nearer end, to the same float.
        loo[i] = a + (b - a) * t if t < 0.5 else b - (b - a) * (1 - t)
    return loo


def cutoff(parts: list, rate: float) -> tuple[float, float, int]:
    """The 1 - rate quantile of the pooled values, with the jackknife error
    over the replicates."""
    np = need("numpy")

    parts = [np.asarray(p, dtype=float) for p in parts if len(p)]
    if not parts:
        return float("nan"), float("nan"), 0
    x = np.concatenate(parts)
    q = float(np.quantile(x, 1 - rate))
    se = float("nan")
    if len(parts) > 1:
        loo = leave_one_out(parts, rate)
        k = len(parts)
        se = float(np.sqrt((k - 1) / k * ((loo - loo.mean()) ** 2).sum()))
    return q, se, len(x)


def sparsest_tenth(counts):
    """Which of these windows are among the tenth with the fewest loci: the
    first of the ten groups of locus count houki ranks windows in (`rank` in
    src/post/windows.rs), with every window that ties with the last of them."""
    np = need("numpy")

    n = np.asarray(counts, dtype=float)
    if not len(n):
        return np.zeros(0, dtype=bool)
    # houki's own quantile (src/post/norm.rs), step for step.
    x = np.sort(n)
    at = 0.1 * (len(x) - 1)
    k = int(at)
    bound = x[-1] if k >= len(x) - 1 else (1 - (at - k)) * x[k] + (at - k) * x[k + 1]
    return n <= bound


def beyond_cutoff(counts: list, values: list, rate: float) -> dict:
    """Of a null's windows, given per region by their locus counts and one
    measure: how many are strictly beyond the measure's cutoff, and how many
    of those are among the tenth with the fewest loci. `tenth` is the number
    of windows in that tenth, of `windows` in all."""
    np = need("numpy")

    if not sum(map(len, values)):
        return {"beyond": 0, "sparsest": 0, "tenth": 0, "windows": 0}
    beyond = np.concatenate(values) > cutoff(values, rate)[0]
    few = sparsest_tenth(np.concatenate(counts))
    return {"beyond": int(beyond.sum()), "sparsest": int((beyond & few).sum()),
            "tenth": int(few.sum()), "windows": len(few)}


def windows_beyond(cfg: dict, scores: dict) -> dict:
    """`beyond_cutoff` of the 1% cutoffs, per statistic and window measure.
    H12's windows span a number of sites and have no locus count, so H12 is
    left out."""
    out: dict = {}
    for st in cfg["stats"]:
        wins = [w for w in scores[st]["window"] if "n_snps" in w]
        for measure in MEASURES:
            having = [w for w in wins if measure in w]
            if having:
                out.setdefault(st, {})[measure] = beyond_cutoff(
                    [w["n_snps"] for w in having], [w[measure] for w in having], 0.01)
    return out


def thinning_advice(cfg: dict, st: str) -> str:
    """What to do about the thinning, for one statistic. Where the regions
    were thinned for the sake of another statistic of the run, this one is
    thinned with it and a run of its own gives it an unthinned null."""
    if not cfg["thin"]:
        return 'See docs/null.md, "Limits".'
    reason = [s for s in cfg.get("stats") or [] if s in DENSITY_STATS]
    if cfg["thin_by_stats"] and st not in DENSITY_STATS:
        return (f"The regions were thinned because {listed(reason)} depends on the marker "
                f"density, and {st} is thinned with it. A null of {st} without it, which "
                '--stats and another --out give, is not thinned (docs/null.md, "Limits").')
    return ("The regions were thinned, which carries the panel's stretches without markers into "
            "every one of them. --no-thin with another --out leaves them out "
            '(docs/null.md, "Limits").')


def set_by_the_sparsest(cfg: dict, st: str, counts: dict) -> str | None:
    """What to say where the windows with the fewest loci set a statistic's 1%
    window cutoffs, or None."""
    found = [f"{measure} ({c['sparsest']} of {c['beyond']})" for measure, c in counts.items()
             if c["beyond"] >= SPARSE_LEAST and c["sparsest"] >= SPARSE_SHARE * c["beyond"]
             and c["tenth"] <= SPARSE_MOST * c["windows"]]
    if not found:
        return None
    return (f"  ! {st}: nearly every neutral window beyond the 1% cutoff of {listed(found)} is "
            "among the tenth with the fewest loci. Those windows set the cutoff, so a window with "
            "many loci almost never reaches it whatever its scores, and its p says little.\n      "
            + thinning_advice(cfg, st))


def normalise(cfg: dict, prefixes: list[str], log) -> dict:
    """`houki norm` over every replicate together, as a genome is normalised:
    per statistic the locus scores and window values of each replicate."""
    out: dict[str, dict] = {}
    for st in cfg["stats"]:
        spec = STATS[st]
        files = [f"{p}.{st}.out" for p in prefixes]
        missing = [f for f in files if not pathlib.Path(f).exists()]
        if missing:
            raise Fail(f"houki wrote no {st} output for {len(missing)} replicates, "
                       f"for example {missing[0]}")
        if spec["norm"]:
            # An earlier call into this directory may have normalised with
            # other bins or windows, and its files would be read in place of
            # this call's: everything derived from an output goes first.
            for f in files:
                for old in pathlib.Path(f).parent.glob(pathlib.Path(f).name + ".*"):
                    old.unlink()
            args = [cfg["houki"], "norm", spec["norm"], "--files", *files,
                    "--threads", str(cfg["threads"]), *stat_norm_args(cfg, st)]
            r = subprocess.run(args, capture_output=True, text=True)
            if r.returncode != 0:
                raise Fail(f"houki norm failed for {st}:\n{r.stderr.strip()}")
            log(f"  {st}: normalised {len(files)} replicates together")
        per_locus, per_window = [], []
        for f in files:
            d = pathlib.Path(f).parent
            name = pathlib.Path(f).name
            if spec["norm"]:
                norms = sorted(d.glob(name + "*norm"))
                if not norms:
                    raise Fail(f"houki norm wrote no .norm file beside {f}")
                per_locus.append(locus_scores(norms[0], st))
                wins = sorted(d.glob(norms[0].name + "*windows"))
            else:
                wins = [pathlib.Path(f)]  # H12 writes its windows itself
            if wins:
                per_window.append(window_values(wins[0], st))
        out[st] = {"locus": per_locus, "window": per_window}
    return out


def cutoff_rows(cfg: dict, scores: dict) -> list[tuple]:
    rows = []
    for st in cfg["stats"]:
        for rate in LEVELS:
            if scores[st]["locus"]:
                q, se, n = cutoff(scores[st]["locus"], rate)
                rows.append((st, "locus", "score", rate, q, se, n))
            for measure in MEASURES:
                parts = [w[measure] for w in scores[st]["window"] if measure in w]
                if parts:
                    q, se, n = cutoff(parts, rate)
                    rows.append((st, "window", measure, rate, q, se, n))
    return rows


def noisy(rows: list[tuple]) -> list[str]:
    """What to say of the cutoffs with too few values beyond them, once per
    statistic, level and rate: the measures of a window share their pool."""
    groups: dict = {}
    for st, level, measure, rate, _, _, n in rows:
        if n * rate < 6:
            groups.setdefault((st, level, rate, n), []).append(measure)
    out = []
    for (st, level, rate, n), measures in groups.items():
        named = listed(measures) if len(measures) <= 3 else f"all {len(measures)} measures"
        few = (f"  ! {st} {level}{',' if len(measures) > 3 else ''} {named}: {n} values put only "
               f"{n * rate:.1f} beyond")
        need_n = f"About {math.ceil(6 / rate)} are needed (research.md 3.34)"
        out.append(f"{few} the {rate:g} cutoff, so it is noisy. {need_n}, so raise --replicates "
                   "or --length" if len(measures) == 1 else
                   f"{few} each {rate:g} cutoff, so they are noisy. {need_n}, so raise "
                   "--replicates or --length")
    return out


def write_cutoffs(path: pathlib.Path, rows: list[tuple]) -> None:
    with open(path, "w") as fh:
        fh.write("# the score a neutral locus or window reaches with probability `rate`,\n"
                 "# from this script's simulations; se is the jackknife error over replicates\n")
        fh.write("statistic\tlevel\tmeasure\trate\tcutoff\tse\tn\n")
        for st, level, measure, rate, q, se, n in rows:
            fh.write(f"{st}\t{level}\t{measure}\t{rate:g}\t{q:.6f}\t{se:.6f}\t{n}\n")


def record_parts(d: pathlib.Path, rec: dict, stat: str) -> list:
    """The files one settings record names for a statistic, as far as they
    are in `d`: per part its output's name, the .norm file and the .windows
    file, or for a statistic that is not normalised the output alone, which
    holds its windows."""
    parts = []
    for f in (rec["statistics"].get(stat) or {}).get("files", []):
        norm, wins, out = (d / pathlib.Path(f[k]).name if f.get(k) else None
                           for k in ("norm", "windows", "out"))
        if STATS[stat]["norm"]:
            if norm and norm.exists():
                parts.append((out.name if out else norm.name, norm,
                              wins if wins and wins.exists() else None))
        elif out and out.exists():
            parts.append((out.name, None, out))
    return parts


# What a scan record's `input` holds besides the data that was read: settings
# that change no score.
NOT_DATA = {"strict", "no_index"}


def scan_inputs(records: list, stat: str) -> dict:
    """The data behind each output of a statistic, by the output's name: the
    `input` of the scan's record that names it, which holds the VCF, the
    population files, the map and the regions. Two outputs with the same
    data and the same settings are the same scan."""
    data: dict = {}
    for _, rec in records:
        if rec.get("command") != "scan":
            continue
        key = json.dumps({k: v for k, v in (rec.get("input") or {}).items()
                          if k not in NOT_DATA}, sort_keys=True)
        for f in (rec["statistics"].get(stat) or {}).get("files", []):
            if f.get("out"):
                data.setdefault(pathlib.Path(f["out"]).name, key)
    return data


# What a scan record's `input` says of the samples it read. A --pops run
# writes a record per population, with `pops` and `population`.
SAMPLE_KEYS = ("pop", "ref_pop", "pops", "population")


def output_samples(records: list) -> dict:
    """The samples behind each scan output, by the output's name, as a tuple
    of SAMPLE_KEYS. `houki norm` records none, so a normalised file is known
    by the output it was made from."""
    samples: dict = {}
    for _, rec in records:
        if rec.get("command") != "scan":
            continue
        of = tuple((rec.get("input") or {}).get(k) for k in SAMPLE_KEYS)
        for entry in rec["statistics"].values():
            for f in entry.get("files", []):
                if f.get("out"):
                    samples.setdefault(pathlib.Path(f["out"]).name, of)
    return samples


def check_population(root, population: str, samples: dict) -> None:
    """Fail where no record in `root` is of the population asked for."""
    names = sorted({of[3] for of in samples.values() if of[3]})
    if population in names:
        return
    others = sorted({sample_label(of) for of in samples.values()})
    found = ("the populations " + ", ".join(names) if names else
             "no population names, only " + (", ".join(others) or "files without a record"))
    how = (". --population cannot choose among runs with their own sample lists: give one "
           "directory per run" if not names and len(others) > 1 else "")
    raise Fail(f"--population {population}: no scan of that population in {root}, which "
               f"holds {found}{how}")


def sample_label(of: tuple) -> str:
    """A sample set in a message: its population, else its sample lists."""
    pop, ref_pop, _, population = of
    if population:
        return population
    said = " ".join(f"{option} {pathlib.Path(path).name}" for option, path in
                    (("--pop", pop), ("--ref-pop", ref_pop)) if path)
    return said or "all samples"


def sample_records(d: pathlib.Path, stat: str, population: str | None) -> list:
    """The records of `d` to read for a statistic. Runs that read different
    samples are not parts of one scan, so where the statistic's files come
    from several sample sets, only the files of --population are kept."""
    records = scan_records(d)
    samples = output_samples(records)
    if population is not None:
        check_population(d, population, samples)

    def of(f: dict):
        return samples.get(pathlib.Path(f.get("out") or "").name)

    sets = set()
    for _, rec in records:
        for name, _, _ in record_parts(d, rec, stat):
            if name in samples:
                sets.add(samples[name])
    if population is not None and not any(s[3] == population for s in sets):
        found = ", ".join(sorted({sample_label(s) for s in sets})) or "none"
        raise Fail(f"--population {population}: no {stat} scan of that population in {d}; "
                   f"those found are of: {found}")
    if len(sets) < 2:
        return records
    if population is None:
        labels = ", ".join(sorted({sample_label(s) for s in sets}))
        how = ("Give --population NAME for a --pops run, or one directory per population"
               if any(s[3] for s in sets) else
               "--population cannot choose among them: give one directory per run")
        raise Fail(f"--scan-output {d} holds {stat} scans of several populations: {labels}. "
                   f"{how}")
    kept = []
    for path, rec in records:
        entry = rec["statistics"].get(stat)
        if not entry:
            continue
        files = [f for f in entry.get("files", []) if (of(f) or ("",) * 4)[3] == population]
        if files:
            kept.append((path, {**rec, "statistics": {**rec["statistics"],
                                                      stat: {**entry, "files": files}}}))
    return kept


def scan_parts(root: str, stat: str, population: str | None = None) -> dict:
    """Your own scan of one statistic, found in `root`: `parts` as (.norm,
    .windows) each, `outs`, the name of the output behind each part,
    `left_out`, the outputs that were not read, and `runs`, the number of
    normalisations the parts come from.

    The newest settings record that names a file of the statistic leads, so
    that a directory which holds an earlier normalisation too is read by its
    latest. A scan split into parts, by chromosome or region, is read whole:
    every part that record names, and every part an older record names with
    the same settings. The same data scanned twice with the same settings,
    under two names, counts once, by its newest. An output scored with other
    settings is left out and returned by name, unless a part already read
    covers it: its own output after a second normalisation, or its data
    after a second scan. Without a record, the first file of the kind.
    Only files of one sample set are read (sample_records)."""
    d = pathlib.Path(root)
    if not d.is_dir():
        raise Fail(f"--scan-output {root} is not a directory; give the directory your own "
                   "houki scan wrote")
    records = sample_records(d, stat, population)
    data = scan_inputs(records, stat)
    lead, parts, other, runs = None, [], [], 0
    seen, read = set(), set()  # the outputs read, and the data behind them
    for _, rec in records:
        mine = record_parts(d, rec, stat)
        if not mine:
            continue
        scored = [part_settings(rec["statistics"][stat], k) for k in SCORED]
        if lead is None:
            lead = scored
        if scored != lead:
            other += [name for name, _, _ in mine]
            continue
        before = len(parts)
        for name, norm, wins in mine:
            if name in seen or data.get(name, name) in read:
                continue
            seen.add(name)
            read.add(data.get(name, name))
            parts.append((name, norm, wins))
        # A record is one normalisation: of every part it names, or of the
        # one scan that wrote it.
        runs += len(parts) > before
    if parts:
        parts.sort(key=lambda part: str(part[1] or part[2]))
        left = sorted({name for name in other
                       if name not in seen and data.get(name, name) not in read})
        return {"parts": [part[1:] for part in parts], "outs": [part[0] for part in parts],
                "left_out": left, "runs": runs}
    if STATS[stat]["norm"]:
        norms = sorted(p for p in d.glob(f"*{stat}*norm") if p.suffix == ".norm")
        if not norms:
            raise Fail(f"no {stat} .norm file in {root}. Run your scan without --no-norm, or "
                       f"normalise its output with `houki norm {STATS[stat]['norm']} --files ...`")
        wins = sorted(d.glob(norms[0].name + "*windows"))
        return {"parts": [(norms[0], wins[0] if wins else None)], "outs": [], "left_out": [],
                "runs": 1}
    outs = sorted(d.glob(f"*{stat}.out*"))
    if not outs:
        raise Fail(f"no {stat} output in {root}")
    return {"parts": [(None, outs[0])], "outs": [], "left_out": [], "runs": 1}


def scan_files(root: str, stat: str, population: str | None = None) -> list:
    """(.norm, .windows) of every part of your own scan of a statistic. A
    statistic that is not normalised has (None, its output)."""
    return scan_parts(root, stat, population)["parts"]


# --- houki's settings records --------------------------------------------------
#
# Every houki run writes `<PREFIX>.settings.json`, and `houki norm` one beside
# its normalised file: what the run used, as data, each statistic's own
# (docs/usage.md, "The settings record"). This script reads those and never a
# log.

RECORD_FORMAT = 1
# The parts of a statistic's entry that decide its scores.
SCORED = ("scan", "norm", "windows")
# Settings that are compared through another one: a groups file is a path of
# your own, and `norm_by` already says that there are groups.
NOT_COMPARED = {"norm_groups"}
# Options that exclude each other in houki: one given here replaces the other
# from your scan's record.
RIVALS = {"--bins": "--bin-width", "--bin-width": "--bins", "--crit-val": "--crit-percent",
          "--crit-percent": "--crit-val", "--norm-by": "--norm-groups",
          "--norm-groups": "--norm-by"}


def scan_records(root) -> list:
    """Every settings record houki wrote into a directory, the newest first."""
    out = []
    for path in pathlib.Path(root).glob("*.settings.json"):
        try:
            rec = json.loads(path.read_text())
        except (OSError, ValueError):
            continue
        if (isinstance(rec, dict) and rec.get("format") == RECORD_FORMAT
                and isinstance(rec.get("statistics"), dict)):
            out.append((path, rec))
    return sorted(out, key=lambda pr: pr[0].stat().st_mtime, reverse=True)


def record_entry(root, stat: str, population: str | None = None):
    """The settings of one statistic of your own scan: its entry in the record
    that names the file this script reads for it, the normalised file or, for a
    statistic without one, the output. None where no record names that file.
    A scan in parts is spoken for by its first, since the parts read have the
    same settings."""
    norm, other = scan_files(root, stat, population)[0]
    kind, name = ("norm", norm.name) if norm else ("out", other.name)
    for _, rec in sample_records(pathlib.Path(root), stat, population):
        entry = rec["statistics"].get(stat)
        if entry and any(pathlib.Path(f.get(kind) or "").name == name
                         for f in entry.get("files", [])):
            return entry
    return None


def sim_entry(prefixes: list, stat: str):
    """The same for the simulated regions: the record of their joint
    normalisation, which carries the scan's settings, or the first region's
    own record for a statistic that is not normalised."""
    if not prefixes:
        return None
    first = pathlib.Path(prefixes[0])
    if STATS[stat]["norm"]:
        norms = sorted(first.parent.glob(f"{first.name}.{stat}.out*norm"))
        path = pathlib.Path(f"{norms[0]}.settings.json") if norms else None
    else:
        path = pathlib.Path(f"{first}.settings.json")
    if path is None or not path.exists():
        return None
    return json.loads(path.read_text()).get("statistics", {}).get(stat)


def drop_args(args: list, names: set, takes: dict) -> list:
    """`args` without the options in `names`, each with its value."""
    out: list = []
    i = 0
    while i < len(args):
        name = args[i].split("=")[0]
        n = 2 if takes.get(name) and "=" not in args[i] else 1
        if name not in names:
            out += args[i:i + n]
        i += n
    return out


def without_defaults(args: list, houki: str) -> list:
    """`args` of `houki norm` without the options set to houki's own default,
    which means the same to it. An option given twice stays, and so does one
    whose default the help does not print."""
    options = houki_help(houki, ["norm"])
    given = []
    i = 0
    while i < len(args):
        name, eq, value = args[i].partition("=")
        n = 2 if options.get(name, (False, None))[0] and not eq else 1
        given.append((name, value if eq else " ".join(args[i + 1:i + n]), args[i:i + n]))
        i += n
    names = [name for name, _, _ in given]
    values = {name: value for name, value, _ in given}

    def default(name: str):
        d = options.get(name, (False, None))[1]
        return values.get(d, default(d)) if d and d.startswith("--") else d

    return [word for name, value, words in given
            if names.count(name) > 1 or value != default(name) for word in words]


def merge_args(base: list, extra: list, takes: dict) -> list:
    """The options of your scan's record with the ones given here after them.
    An option given here replaces the record's, and its rival too."""
    named = {a.split("=")[0] for a in extra if a.startswith("--")}
    named |= {RIVALS[n] for n in named if n in RIVALS}
    return drop_args(base, named, takes) + list(extra)


def shown(value) -> str:
    """A setting's value in a message."""
    if value is None:
        return "unset"
    if isinstance(value, bool):
        return "on" if value else "off"
    return f"{value:g}" if isinstance(value, float) else str(value)


# What an older houki did where its record has no such key: 1.3.0 ranked a
# window by the share and wrote no `win_rank`.
WINDOW_DEFAULTS = {"win_rank": "share"}


def key_option(key: str) -> str:
    """The option a setting of the record is given by, which is named after
    it. `distance` is no option at all: it says how the scan measured
    distance."""
    return "--" + key.replace("_", "-")


def part_settings(entry: dict, part: str) -> dict:
    """One part of a statistic's entry, with the settings an older houki left
    out filled in as it behaved, so that two records of the same settings
    agree."""
    said = dict(entry.get(part) or {})
    if part == "windows" and said:
        for key, value in WINDOW_DEFAULTS.items():
            said.setdefault(key, value)
    return said


def remedy(key: str, mine) -> str:
    """What to give this script so that the simulated regions are read as
    your scan was, for one setting."""
    option = key_option(key)
    if key == "distance":
        return ("give --map FILE and --scans-use-map" if mine == "genetic"
                else "leave --scans-use-map out")
    if key == "norm_by" and mine == "groups":
        return ("a groups file names your own chromosomes, which the simulated regions do "
                "not have: normalise your scan by genome or by chromosome to compare it")
    if isinstance(mine, bool):
        return (f'--houki-args "{option}"' if mine
                else f"leave {option} out of --houki-args")
    if mine is None:
        return f"leave {option} out of --houki-args"
    return f'--houki-args "{option} {shown(mine)}"'


def normalised_apart(cfg: dict, st: str):
    """What to say where the parts of your own scan were normalised by more
    than one run, or None. The simulated regions are normalised together, so
    such a scan is not read as they are, although every setting agrees."""
    found = scan_parts(cfg["scan_output"], st, cfg.get("population"))
    if not STATS[st]["norm"] or found["runs"] < 2:
        return None
    root = pathlib.Path(cfg["scan_output"])
    outs = [root / name for name in found["outs"]]
    entry = record_entry(cfg["scan_output"], st, cfg.get("population")) or {}
    if all(f.exists() for f in outs):
        houki = cfg.get("houki") or "houki"
        how = ("normalise the parts together, then run this script again, which keeps "
               "its regions.\n      "
               + shlex.join([houki, "norm", STATS[st]["norm"], "--files", *map(str, outs),
                             *without_defaults(entry.get("norm_args") or [], houki)]))
    else:
        how = (f"normalise the outputs of every part in one `houki norm {STATS[st]['norm']} "
               "--files ...`, then run this script again, which keeps its regions")
    return (f"  ! {st}: your scan's {len(outs)} parts were normalised in {found['runs']} runs, "
            "each on its own loci, and the simulated regions in one. The cutoffs are then not "
            f"comparable with your scores.\n      Read both sides alike: {how}")


def no_mean_column(cfg: dict, st: str) -> bool:
    """Whether a window file of your own scan lacks the column a window's
    mean is read from, as `houki norm --layout plain` writes them."""
    if not cfg.get("scan_output") or not STATS[st]["norm"]:
        return False
    wins = [w for _, w in scan_files(cfg["scan_output"], st, cfg.get("population"))
            if w is not None]
    return any("mean_score" in window_values(w, st)["missing"] for w in wins)


def without_the_mean(cfg: dict, st: str) -> str | None:
    """What to say where your scan ranks its windows by their mean and its
    window file holds no mean, or None. The windows then get no p for the
    measure they are ranked by, so it is a warning, and the command that
    writes the file again carries every option of your own normalisation."""
    if ranked_measure(cfg, st) != "mean_score" or not no_mean_column(cfg, st):
        return None
    found = scan_parts(cfg["scan_output"], st, cfg.get("population"))
    outs = [pathlib.Path(cfg["scan_output"]) / name for name in found["outs"]]
    entry = record_entry(cfg["scan_output"], st, cfg.get("population")) or {}
    houki = cfg.get("houki") or "houki"
    takes = cfg.get("norm_takes") or {}
    said = (f"  ! {st}: your scan ranks its windows by their mean, and its window file holds "
            "no mean, which `houki norm --layout plain` leaves out, so those windows get no p "
            "for the measure that ranks them.")
    if not outs or entry.get("norm_args") is None:
        how = ("Normalise its output again in the detail layout, which is the default, with "
               "the options of your own normalisation, which no settings record here gives.\n"
               f"      {houki} norm {STATS[st]['norm']} --files ...")
    elif all(f.exists() for f in outs):
        how = ("This command writes the file again with it.\n      "
               + shlex.join([houki, "norm", STATS[st]["norm"], "--files", *map(str, outs),
                             *without_defaults(drop_args(entry["norm_args"], {"--layout"},
                                                         takes), houki)]))
    else:
        how = (f"The scores the windows are made from are not in {cfg['scan_output']} either, "
               "so scan again without --layout plain.")
    return said + f" {how}\n      Then run this script again. It keeps its regions."


def compare_settings(cfg: dict, prefixes: list, log) -> None:
    """The settings of your own scan against those of the simulated regions,
    statistic by statistic, from the records of both. A difference is a
    warning, not a stop: only you know which side is right."""
    agree = 0
    quiet = True
    for st in cfg["stats"]:
        apart = normalised_apart(cfg, st)
        if apart:
            log(apart)
            quiet = False
        mine = record_entry(cfg["scan_output"], st, cfg.get("population"))
        theirs = sim_entry(prefixes, st)
        if mine is None or theirs is None:
            whose = (f"your own {st} file in {cfg['scan_output']}" if mine is None
                     else f"the simulated regions' {st}")
            log(f"  {st}: the settings could not be compared, because {whose} has no settings "
                "record (*.settings.json). houki writes one with every run")
            quiet = False
            continue
        for part in SCORED:
            a, b = mine.get(part), theirs.get(part)
            if part == "scan" and (a is None or b is None):
                whose = "your own" if a is None else "the simulated regions'"
                log(f"  {st}: the scan settings of {whose} file are not known, because the "
                    "output it was normalised from has no settings record beside it. Only the "
                    "normalisation is compared")
                quiet = False
                continue
            a, b = part_settings(mine, part), part_settings(theirs, part)
            for key in list(a) + [k for k in b if k not in a]:
                if key in NOT_COMPARED:
                    continue
                if a.get(key) == b.get(key):
                    agree += 1
                    continue
                quiet = False
                option = key if key == "distance" else key_option(key)
                log(f"  ! {st}: your scan has {option} {shown(a.get(key))} and the simulated "
                    f"regions {shown(b.get(key))}. The cutoffs are then not comparable with "
                    f"your scores.\n      Read both sides alike: {remedy(key, a.get(key))}")
    if quiet:
        log(f"  your own scan and the simulated ones agree on {agree} settings")


# The raw measure behind each statistic, the quantity its score is built
# from: the columns of the output to add up, what they hold, and whether the
# score divides two integrals of the same kind, so that a factor common to
# both cancels (docs/research.md 3.40).
RAW = {
    "ihs": (("ihh1", "ihh0"), "iHH of both alleles", True),
    "nsl": (("ihh1", "ihh0"), "haplotype length in sites", True),
    "ihh12": (("ihh12",), "integrated EHH12", False),
    "xpehh": (("ihh1", "ihh2"), "iHH of both panels", True),
    "xpnsl": (("ihh1", "ihh2"), "haplotype length in sites of both panels", True),
    "rsb": (("ines1", "ines2"), "iES of both panels", True),
    "h12": (("h12",), "H12 of the window", False),
}
# The factor above which the panel's raw measure is far enough above the
# null's to warn. Measured, the two panels whose null fits reach 1.3 and the
# panel whose null does not starts at 4.9 (docs/research.md 3.40): 3 lies in
# that gap, well above every fitting ratio and well below every misfit.
FIT_RATIO = 3.0


def raw_median(paths: list, stat: str):
    """The median of a statistic's raw measure over the files given, or None
    where they hold no usable row."""
    np = need("numpy")

    cols = RAW[stat][0]
    values: list = []
    for path in paths:
        head, rows = table(path)
        if not all(c in head for c in cols):
            return None
        k = [head.index(c) for c in cols]
        values += [sum(float(r[i]) for i in k) for r in rows if len(r) > max(k)]
    v = np.array(values, dtype=float)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if len(v) else None


def compare_fit(cfg: dict, prefixes: list, log) -> None:
    """Does the null's scale fit the panel's? Both sides are standardised
    against their own loci, so what a cutoff carries over is the shape of the
    raw measure, not its scale: a panel whose measure is far above the null's
    was given a demography whose haplotypes are far shorter than its own. That
    is a warning, not a stop."""
    if not cfg.get("scan_output"):
        return
    for st in cfg["stats"]:
        _, measure, cancels = RAW[st]
        files_read = scan_files(cfg["scan_output"], st, cfg.get("population"))
        mine = [norm or wins for norm, wins in files_read]
        files = []
        for p in prefixes:
            out = pathlib.Path(f"{p}.{st}.out")
            if STATS[st]["norm"]:
                files += sorted(out.parent.glob(out.name + "*norm"))
            elif out.exists():
                files.append(out)
        panel = raw_median(mine, st)
        null = raw_median(files, st)
        if panel is None or null is None or null <= 0:
            columns = " and ".join(RAW[st][0])
            if panel is None or null is None:
                side = "your panel's" if panel is None else "the simulated regions'"
                reason = (f"{side} files hold no value of it (no column {columns}, or no row "
                          "with a number in it)")
            else:
                reason = f"its median in the null is {null:g}, so there is no factor to it"
            log(f"  {st}: the {measure} of both sides could not be compared, because {reason}")
            continue
        ratio = panel / null
        said = (f"{st}: the median {measure} is {panel:.5g} in your panel and {null:.5g} "
                f"in the null, a factor of {ratio:.1f}")
        if ratio <= FIT_RATIO:
            log("  " + said)
            continue
        cost = ("The score divides two integrals of the same kind, so the factor cancels "
                "and the locus cutoff still holds") if cancels else \
               ("The score is an absolute measure, so the factor passes into the cutoff, "
                "which is then too low for your scores")
        log(f"  ! {said}: the null's haplotypes are far shorter than the panel's."
            f"\n      {cost} (research.md 3.40)."
            "\n      Fit the null's haplotype lengths to the panel's: its demography"
            " (--profile,\n      --demes or --stdpopsim) and its mutation and"
            " recombination rates.")


def what_writes_windows(cfg: dict, st: str) -> str:
    """What to do where no part of your own scan of a statistic has a window
    file."""
    found = scan_parts(cfg["scan_output"], st, cfg.get("population"))
    outs = [pathlib.Path(cfg["scan_output"]) / name for name in found["outs"]]
    entry = record_entry(cfg["scan_output"], st, cfg.get("population")) or {}
    houki = cfg.get("houki") or "houki"
    if outs and entry.get("norm_args") is not None and all(f.exists() for f in outs):
        args = drop_args(entry["norm_args"], {"--no-windows"}, cfg.get("norm_takes") or {})
        return ("This command writes one, and a further run of this script reads it.\n      "
                + shlex.join([houki, "norm", STATS[st]["norm"], "--files", *map(str, outs),
                              *without_defaults(args, houki)]))
    return (f"`houki norm {STATS[st]['norm']} --files ...` on its outputs, without "
            "--no-windows, writes one")


def write_windows(path: pathlib.Path, cfg: dict, scores: dict, log) -> bool:
    """Every window of your own scan with the share of neutral windows that
    score as high (the empirical p of the simulated null)."""
    np = need("numpy")

    stats = cfg["stats"]
    # H12 writes its windows itself, so --no-windows leaves it those.
    no_null = ([st for st in stats if STATS[st]["norm"]]
               if "--no-windows" in (cfg.get("houki_args_list") or []) else [])
    if no_null:
        stats = [st for st in stats if st not in no_null]
        log(f"  {listed(no_null)}: no window of your scan gets a p, because the null has no "
            "windows: --no-windows reached the scans of its regions"
            + ("" if stats else f", and {path.name} is not written")
            + ". Run again without it in --houki-args, which keeps the regions.")
        if not stats:
            return False
    found = {}
    for st in stats:
        read = scan_parts(cfg["scan_output"], st, cfg.get("population"))
        found[st] = [w for _, w in read["parts"] if w is not None]
        if not found[st]:
            log(f"  {st}: no window file in --scan-output, skipped. "
                + what_writes_windows(cfg, st))
        elif len(found[st]) < len(read["parts"]):
            without = [name for name, (_, w) in zip(read["outs"], read["parts"]) if w is None]
            named = (listed(without) if len(without) <= 3
                     else f"{', '.join(without[:3])} and {len(without) - 3} more")
            log(f"  {st}: no window file for {len(without)} of the {len(read['parts'])} parts "
                f"of your scan ({named}), so {path.name} does not hold their windows. "
                + what_writes_windows(cfg, st))
    if not any(found.values()):
        log(f"  {path.name} is not written, because no statistic has a window file")
        return False
    with open(path, "w") as fh:
        fh.write("# p is the share of the null's windows that reach this window's value,\n"
                 "# as (1 + as high) / (1 + null windows). Windows overlap and are\n"
                 "# correlated, so p is not corrected for multiple testing.\n"
                 "# ranked is yes in the rows of the measure that ranks the windows of\n"
                 "# your own scan.\n")
        fh.write("statistic\tchr\tstart\tend\tn_snps\tmeasure\tvalue\tp\tranked\n")
        for st, wins in found.items():
            if not wins:
                continue
            reals = [window_values(part, st) for part in wins]
            ranked = ranked_measure(cfg, st)
            # A file without the mean's column is spoken of here unless the
            # windows are ranked by the mean, which `describe` warns about.
            if ranked != "mean_score" and any("mean_score" in real["missing"] for real in reals):
                log(f"  {st}: no mean_score rows, because your window file holds no mean "
                    "(`houki norm --layout plain` leaves it out)")
            pools = {}
            for measure in MEASURES:
                null = [w[measure] for w in scores[st]["window"] if measure in w]
                if null:
                    pools[measure] = np.sort(np.concatenate(null))
            # A scan in parts has one window file per part, and each window
            # is placed against the same null.
            for real in reals:
                idx = real["index"]
                for measure, pool in pools.items():
                    if measure not in real:
                        continue
                    for row, value in zip(real["rows"], real[measure]):
                        above = len(pool) - int(np.searchsorted(pool, value, side="left"))
                        p = (1 + above) / (1 + len(pool))
                        chrom = row[idx["chr"]] if "chr" in idx else "."
                        start = row[idx["start"]] if "start" in idx else "."
                        end = row[idx["end"]] if "end" in idx else "."
                        n = row[idx["n_snps"]] if "n_snps" in idx else "."
                        fh.write(f"{st}\t{chrom}\t{start}\t{end}\t{n}\t{measure}\t"
                                 f"{value:.6f}\t{p:.6g}\t"
                                 + ("yes" if ranks_them(ranked, measure) else "no") + "\n")
    return True


# --- putting the settings together --------------------------------------------


def resolve(args: argparse.Namespace) -> tuple[dict, dict]:
    """Every setting the run needs, and where each came from."""
    if not args.out:
        raise Fail("--out is missing: name a directory for cutoffs.tsv and the rest")
    # Your own scan's settings records, where --scan-output holds them: they
    # name the statistics and give every option, so nothing is typed twice.
    records = scan_records(args.scan_output) if args.scan_output else []
    unknown: list = []  # statistics of the records that have no null here
    population = args.population
    if args.pops is not None and args.pop is None and population is None:
        raise Fail("--pops is read for one of its populations, so it needs --population NAME")
    if args.pops is not None and args.pop is not None:
        raise Fail("--pops and --pop both name samples: give one of them")
    if (population is not None and not args.scan_output
            and not getattr(args, "population_saved", False)):
        raise Fail("--population chooses among the files of your own scan, so it needs "
                   "--scan-output DIR")
    if not args.stats and records:
        samples = output_samples(records)
        if population is not None:
            check_population(args.scan_output, population, samples)
        named = [s for _, rec in records for s, entry in rec["statistics"].items()
                 if population is None or any(
                     samples.get(pathlib.Path(f.get("out") or "").name, ("",) * 4)[3]
                     == population for f in entry.get("files", []))]
        args.stats = [s for s in STATS if s in named]
        unknown = [s for s in dict.fromkeys(named) if s not in STATS]
    if not args.stats:
        raise Fail("--stats is missing: name the statistics to calibrate, comma separated ("
                   + ", ".join(STATS) + "), or give --scan-output DIR, the directory of your "
                   "own scan, whose settings records name them")
    given = args.stats if isinstance(args.stats, list) else str(args.stats).split(",")
    stats = [s.strip() for s in given if s.strip()]
    for s in stats:
        if s not in STATS:
            raise Fail(f"no statistic {s}; this script calibrates " + ", ".join(STATS))
    if not args.vcf:
        raise Fail("--vcf is missing: the VCF you scanned sets the panel size and the density, "
                   "the missing calls and the error rate of the simulations")
    if not have("bcftools"):
        raise Fail("bcftools is not on PATH; it reads the VCF's samples, density, missing calls "
                   "and GQ")
    if (args.rec is None) == (args.map is None):
        raise Fail("give exactly one of --rec RATE and --map FILE. " + REC_EXAMPLES)
    if args.scans_use_map is True and args.map is None:
        raise Fail("--scans-use-map scores the simulated regions on a genetic map, so it needs "
                   "--map FILE. With --rec the regions are scanned in base pairs, which is what "
                   "to compare a cutoff with if your own scan had no --map")
    for option, path in (("--vcf", args.vcf), ("--map", args.map), ("--demes", args.demes),
                         ("--pop", args.pop), ("--ref-pop", args.ref_pop),
                         ("--pops", args.pops)):
        if path is not None:
            existing(option, path)
    if not 1 <= args.length < math.inf:
        raise Fail(f"--length {args.length:g}: give a region's length in bp, at least 1")
    if args.replicates < 1:
        raise Fail(f"--replicates {args.replicates}: give a number of regions, at least 1")
    limit = 2 ** 32 - args.replicates
    if not 1 <= args.seed <= limit:
        raise Fail(f"--seed {args.seed}: give a whole number from 1 to {limit}. Region i is "
                   "simulated with seed + i, and msprime takes seeds below 2^32")
    counts = None
    if args.samples:
        words = str(args.samples).split(",")
        if not all(re.fullmatch(r"\s*0*[1-9]\d*\s*", w) for w in words):
            raise Fail(f"--samples {args.samples}: give a number of individuals from 1 up, or "
                       "two separated by a comma")
        counts = [int(w) for w in words]
    chosen: dict[str, str] = {}
    own = arg_words(args.houki_args)
    takes = houki_options(args.houki, [])
    norm_takes = houki_options(args.houki, ["norm"])
    from_record: list = []
    norm_by_stat = dict(getattr(args, "norm_args", None) or {})
    if records:
        entries = {s: record_entry(args.scan_output, s, population) for s in stats}
        given: list = []
        for s, e in entries.items():
            if e and e.get("scan") is not None and e.get("scan_args") not in [None] + given:
                given.append(e["scan_args"])
        if len(given) > 1:
            raise Fail("the statistics in --scan-output were scanned with different options ("
                       + " against ".join('"' + " ".join(g) + '"' for g in given)
                       + "). One run of this script scans every region once: run it once for "
                       "each group of statistics, with --stats")
        from_record = list(given[0]) if given else []
        norm_by_stat = {s: drop_args(e["norm_args"], {"--norm-groups"}, norm_takes)
                        for s, e in entries.items() if e and e.get("norm_args") is not None}
        on_map = any(e and (e.get("scan") or {}).get("distance") == "genetic"
                     for e in entries.values())
        if on_map and args.map is None:
            raise Fail("your own scan measured distance on a genetic map, as its settings "
                       "record says, so the simulated regions have to be read on one too. Give "
                       "--map FILE in place of --rec")
        if on_map and args.scans_use_map is None:
            args.scans_use_map = True
            chosen["scans_use_map"] = "your own scan had --map, as its settings record says"
    if not args.scans_use_map:
        # houki takes a floor only with a map.
        from_record = drop_args(from_record, {"--map-floor"}, takes)
    args.houki_args = " ".join(merge_args(from_record, own, takes))
    chrom = args.chrom or vcf_chroms(args.vcf)[0]
    chosen["chromosome"] = ("--chrom" if args.chrom else
                            f"the first chromosome of the VCF that has rows ({chrom})")
    maf = scan_maf(args.houki_args)
    listed = None
    if population is not None and args.pop is None:
        if args.scan_output:
            check_population(args.scan_output, population, output_samples(records))
        listed = population_samples(args, records)
    # bcftools reads the samples from a file. The copy in --out is written
    # with the run's other output, so that a dry run writes nothing.
    with tempfile.TemporaryDirectory() as tmp:
        pop_file = args.pop
        if listed is not None:
            pop_file = os.path.join(tmp, "samples.txt")
            pathlib.Path(pop_file).write_text("".join(f"{s}\n" for s in listed))
        facts = vcf_facts(args.vcf, pop_file, chrom, maf=maf)
        n = pop_size(pop_file, facts["samples"])
    cfg = {k: getattr(args, k, None) for k in SAVED}
    cfg["maf"] = maf
    cfg["pop_samples"] = listed
    if listed is not None:
        chosen["population"] = f"{n} samples of population {population} in {args.pops}"
    cfg.update(chrom=chrom, out=str(args.out), scan_output=args.scan_output, houki=args.houki,
               pilot_seconds=float(args.pilot_seconds),
               keep_vcf=args.keep_vcf, threads=max(1, args.threads), stats=stats,
               length=int(args.length), replicates=int(args.replicates))
    cfg["inputs"] = fingerprints(cfg)
    dem, demes_in_model, mu, how = load_demography(cfg)
    chosen.update(how)
    # A rate restored from --params keeps its origin, for the next params.json.
    chosen["mu"] = getattr(args, "mu_source", None) or chosen["mu"]
    cfg["mu"] = mu
    sampled = which_demes(cfg, demes_in_model, stats)
    cfg["demes_sampled"] = sampled
    if counts:
        chosen["samples"] = "--samples"
    else:
        counts = [n] * len(sampled)
        chosen["samples"] = (f"the {n} samples of --pop" if args.pop
                             else f"the {n} samples of population {population}" if listed
                             else f"the VCF's {n} samples")
        if len(sampled) == 2 and args.ref_pop:
            counts[1] = pop_size(args.ref_pop, facts["samples"])
            chosen["samples"] += ", the reference from --ref-pop"
    if len(counts) != len(sampled):
        raise Fail(f"--samples gives {len(counts)} counts for {len(sampled)} demes")
    cfg["sample_counts"] = counts
    # Whether the statistics asked for the thinning, not you.
    cfg["thin_by_stats"] = cfg["thin"] is None and any(s in DENSITY_STATS for s in stats)
    if cfg["thin"] is None:
        cfg["thin"] = any(s in DENSITY_STATS for s in stats)
        chosen["thin"] = (f"on, because {', '.join(s for s in stats if s in DENSITY_STATS)} "
                          "depends on the marker density (research.md 3.34)"
                          if cfg["thin"] else "off, no statistic depends on the density")
    else:
        chosen["thin"] = "--thin" if cfg["thin"] else "--no-thin"
    if cfg["error_rate"] is None:
        cfg["error_rate"] = facts["gq_error"] or 0.0
        chosen["error_rate"] = (
            "the mean 10^(-GQ/10) of the VCF's genotypes"
            + (f", which varies by {facts['gq_error_se']:.3g} between the stretches read"
               if facts.get("gq_error_se") else "")
            if facts["gq_error"] else "0: the VCF has no GQ")
    else:
        chosen["error_rate"] = "--error-rate"
    # Missing calls. houki skips a row that holds one, and nothing here
    # imputes, so what the simulation loses is rows, not single genotypes:
    # the VCF's genotype rate scattered uniformly would empty far more rows
    # in a large panel (a row survives with probability (1 - p)^n). The share
    # of rows is therefore what --missing means, and what it defaults to.
    cfg["missing"] = 0.0
    if args.missing is not None:
        cfg["missing_rows"] = float(args.missing)
        chosen["missing"] = "--missing: that share of rows is dropped, as houki drops them"
    elif cfg["missing_rows"] is not None:
        chosen["missing"] = "--params: that share of rows is dropped, as houki drops them"
    else:
        cfg["missing_rows"] = facts["missing_rows"]
        chosen["missing"] = (
            f"the VCF has {facts['missing']:.3g} of its genotypes missing"
            + (f" (varying by {facts['missing_se']:.2g} between the stretches read)"
               if facts.get("missing_se") else "")
            + f", and {facts['missing_rows']:.2%} of its rows at MAF >= {maf:g} hold one. houki "
            "skips those rows, so the same share of simulated rows is dropped")
    # The density to thin to: with rows dropped for missing calls, the rows
    # houki keeps, which already lack them, and no rows are dropped besides.
    if cfg["thin"]:
        if "--keep-low-freq" in arg_words(cfg["houki_args"]):
            raise Fail("--houki-args has --keep-low-freq, which leaves the sites below --maf in "
                       "the panel, while the density this script thins to counts only the rows "
                       "houki scores, so it cannot represent such a panel. Give --no-thin")
        rows_mode = cfg["missing_rows"] > 0
        cfg["density"] = facts["density_complete"] if rows_mode else facts["density"]
        chosen["thin"] += f". It counts the loci at MAF >= {maf:g}"
        if rows_mode:
            chosen["thin"] += (", and thins to the VCF's rows without a missing genotype, in "
                               "place of dropping rows")
    else:
        cfg["density"] = []
    if cfg["scans_use_map"] == "params":
        cfg["scans_use_map"] = True
        chosen["scans_use_map"] = ("--params from a run made before the scans could be read in "
                                   "base pairs, which scanned on the map")
    elif cfg["scans_use_map"]:
        chosen.setdefault("scans_use_map", "--scans-use-map")
    else:
        cfg["scans_use_map"] = False
    if cfg.get("map"):
        name, bp, cm = read_map(cfg["map"])
        flat = map_flat_share(bp, cm)
        chosen["map"] = (f"the map {cfg['map']}: {len(bp)} positions on {name} over "
                         f"{(bp[-1] - bp[0]) / 1e6:.1f} Mb, {flat:.1%} of it without a crossover")
        cfg["map_flat"] = flat
    if cfg.get("scan_output"):
        read = {st: scan_parts(cfg["scan_output"], st, population) for st in stats}
        found = sum(1 for r in read.values() for part in r["parts"] for f in part if f)
        split = [f"{st} in {len(r['parts'])} parts" for st, r in read.items()
                 if len(r["parts"]) > 1]
        chosen["scan_output"] = (f"--scan-output {cfg['scan_output']}: {found} files of "
                                 "your own scan" + "".join(", " + s for s in split)
                                 + (f", population {population}" if population else ""))
        cfg["scan_left_out"] = {st: r["left_out"] for st, r in read.items() if r["left_out"]}
    cfg["houki_args_list"], cfg["norm_args_list"] = split_args(args.houki, cfg["houki_args"])
    cfg["norm_args"], cfg["norm_takes"] = norm_by_stat, norm_takes
    where = ("" if not records else
             "  [your scan's settings record]" if not own else
             "  [your scan's settings record, then --houki-args]")
    chosen["scan"] = ("houki " + " ".join(cfg["houki_args_list"]) + where
                      if cfg["houki_args_list"] else
                      "houki's defaults" + (where or " (no --houki-args)"))
    cfg["facts"] = facts
    cfg["unknown_stats"] = unknown
    return cfg, chosen


def describe(cfg: dict, chosen: dict) -> list[str]:
    mb = cfg["length"] * cfg["replicates"] / 1e6
    lines = [
        f"simnull.py {VERSION}: a neutral null for " + ", ".join(cfg["stats"]),
        f"  demography     {chosen['demography']}",
        f"  sampled        " + ", ".join(f"{d} ({n} individuals)" for d, n in
                                         zip(cfg["demes_sampled"], cfg["sample_counts"]))
        + f"  [{chosen['samples']}]",
        f"  mutation rate  {cfg['mu']:.3g} per site per generation  [{chosen['mu']}]",
        ("  recombination  " + chosen.get("map", "") + ", a random stretch of it per region"
         if cfg.get("map") else f"  recombination  {cfg['rec']:.3g} per site per generation"),
        "  scans read     " + ("the map, as your own scan did  ["
                               + chosen.get("scans_use_map", "--scans-use-map") + "]"
                               if cfg["scans_use_map"] else
                               "base pairs; give --scans-use-map if your own scan had --map"),
        f"  simulation     {cfg['replicates']} regions of {cfg['length'] / 1e6:.3g} Mb "
        f"({mb:.0f} Mb), {cfg['model']}, seed {cfg['seed']}, {cfg['threads']} at a time",
        f"  errors         {cfg['error_rate']:.4g} of genotypes  [{chosen['error_rate']}]",
        f"  missing        {cfg['missing_rows']:.2%} of rows  [{chosen['missing']}]",
        f"  thinning       {chosen['thin']}",
        f"  scans          {chosen['scan']}",
        f"  panel read     {cfg['facts']['rows_read']} rows of {cfg['chrom']} "
        f"[{chosen['chromosome']}]"
        + (f" in {cfg['facts']['stretches']} stretches spread along it"
           if cfg["facts"]["stretches"] > 1 else " from its start")
        + f", of {cfg['facts']['rows_total'] or cfg['facts']['rows_read']}; "
        f"{cfg['facts']['common_loci']} loci at MAF >= {cfg.get('maf', DEFAULT_MAF):g} over "
        f"{cfg['facts']['span_bp'] / 1e6:.1f} Mb of bins",
    ]
    ranks = [(said, [st for st in cfg["stats"] if window_rank(cfg, st) == rank])
             for rank, said in RANK_SAID]
    groups = [f"{said} for {', '.join(names)}" for said, names in ranks if names]
    if groups:
        lines.append("  windows        ranked " + ", ".join(groups))
    total = cfg["facts"].get("rows_total") or 0
    if cfg["facts"]["stretches"] == 1 and total > cfg["facts"]["rows_read"]:
        lines.append(
            f"  ! the rates above come from the first {cfg['facts']['rows_read']} of "
            f"{total} rows of {cfg['chrom']}, which is where the reading stops. Coverage, "
            "density and missing calls vary along a chromosome. Index the VCF "
            "(`bcftools index`) and the same rows are read from stretches spread along it "
            "instead.")
    if chosen.get("population"):
        lines.append(f"  population     {chosen['population']}")
    if chosen.get("scan_output"):
        lines.append(f"  your own scan  {chosen['scan_output']}")
    for st, left in (cfg.get("scan_left_out") or {}).items():
        names = ", ".join(left[:3]) + (f" and {len(left) - 3} more" if len(left) > 3 else "")
        lines.append(
            f"  ! {st}: {names} in --scan-output "
            + ("was" if len(left) == 1 else "were")
            + " scored with other settings than the newest part, so "
            + ("it is" if len(left) == 1 else "they are")
            + " not read and "
            + ("its" if len(left) == 1 else "their")
            + " windows get no p. Scan and normalise every part alike, or give each "
              "set of settings a directory of its own.")
    if cfg.get("unknown_stats"):
        names = cfg["unknown_stats"]
        lines.append(f"  ! your scan's settings records name {listed(names)}, which this script "
                     f"has no null for, so {'it is' if len(names) == 1 else 'they are'} left out.")
    for st in cfg["stats"]:
        said = without_the_mean(cfg, st)
        if said:
            lines.append(said)
    empty = cfg["facts"].get("empty_bins") or 0.0
    if cfg["thin"] and empty > 0.05:
        lines.append(
            f"  ! {empty:.0%} of {cfg['chrom']}'s 10 kb bins hold no locus at MAF >= "
            f"{cfg.get('maf', DEFAULT_MAF):g}, and "
            "thinning puts that much empty sequence into every simulated region. iHH12 becomes "
            "extreme next to such a hole (docs/research.md 3.13 and 3.40). If your own scan "
            "covered only the dense part of the chromosome, give --chrom one without a long "
            "empty arm, or --no-thin.")
    if cfg.get("map_flat", 0.0) > 0.01:
        # Only a scan that reads the map carries the flat stretch into the
        # scores, so only then is the line a warning.
        said = (f"{cfg['map_flat']:.0%} of the map holds no crossover. The simulation gives such "
                "a stretch long haplotypes, which is what a real map does. ")
        lines.append(
            "  ! " + said
            + "The scans integrate EHH over no genetic distance there, where iHS becomes "
              "extreme (docs/research.md 3.37). A houki that has --map-floor can be given it "
              "in --houki-args, and it belongs on both scans, your own and these, so that the "
              "two sides measure alike."
            if cfg["scans_use_map"] else
            "  " + said
            + "Nothing of it reaches the scores, which are measured in base pairs. A houki "
              "that has --map-floor bounds the stretch in the scoring instead, and needs a "
              "map to read one, so it takes --scans-use-map and belongs on both scans, your "
              "own and these.")
    return lines


def rows_lost(cfg: dict, files: list, where: str, log) -> None:
    """Say how many simulated rows at the scan's own MAF houki skips for a
    missing genotype, as counted in the replicates' row files."""
    maf = cfg.get("maf", DEFAULT_MAF)
    common = lost = 0
    for f in files:
        if pathlib.Path(f).exists():
            c = json.loads(pathlib.Path(f).read_text())
            common, lost = common + c["common_rows"], lost + c["lost_to_missing"]
    if lost:
        log(f"  missing calls: {where} lost {lost} of {common} rows at MAF >= {maf:g} "
            f"({lost / common:.2%}), which houki skips")
    elif cfg["thin"] and cfg.get("missing_rows"):
        log(f"  missing calls: thinned to the VCF's rows without one, "
            f"{cfg['missing_rows']:.2%} fewer than its rows at MAF >= {maf:g}")


def one_region(cfg: dict, length: int, limit: float, log) -> float:
    """One region of `length`, in a process of its own, so that a demography
    msprime cannot finish is caught here instead of hanging the run. Returns
    the seconds it took."""
    import multiprocessing
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        small = {**cfg, "out": d, "length": length, "keep_vcf": False,
                 "density": cfg["density"], "replicates": 1}
        t0 = time.time()
        proc = multiprocessing.Process(target=run_replicate, args=(small, 0))
        proc.start()
        proc.join(limit)
        if proc.is_alive():
            proc.terminate()
            proc.join()
            raise Fail(
                f"the pilot region of {length / 1e6:g} Mb did not finish in {limit:g} s. "
                "msprime runs forever when the demes sampled can neither reach a common "
                "ancestor nor exchange migrants, and it is slow when the sizes are very "
                "large: check the model, or raise --pilot-seconds if it is simply heavy")
        if proc.exitcode != 0:
            raise Fail(f"the pilot region failed (exit {proc.exitcode}); the messages above say "
                       "why")
        took = time.time() - t0
        rows_lost(cfg, [pathlib.Path(d) / "sim" / "r0000.rows.json"], "the pilot", log)
    return took


def pilot(cfg: dict, log) -> float:
    """The run's time, from one region. A short region comes first, since it
    also catches a model msprime cannot finish; if it leaves room in
    --pilot-seconds, a region of the real length follows, because a region
    costs more per Mb than a short one."""
    limit = cfg.get("pilot_seconds") or 300.0
    length = min(int(1e6), cfg["length"])
    took = one_region(cfg, length, limit, log)
    log(f"  one region of {length / 1e6:g} Mb took {took:.1f} s "
        f"(simulation and scan, one thread)")
    if length < cfg["length"] and took * cfg["length"] / length < 0.5 * limit:
        length = int(cfg["length"])
        took = one_region(cfg, length, limit, log)
        log(f"  one region of {length / 1e6:g} Mb, the length of the run's, took {took:.1f} s")
    # The run takes as many rounds as it has regions per thread, and each
    # round costs one region, not a share of the total.
    rounds = math.ceil(cfg["replicates"] / cfg["threads"])
    total = took * cfg["length"] / length * rounds
    shown = f"{total:.0f} s" if total < 120 else f"{total / 60:.1f} min"
    log(f"  estimated time at least {shown} for {cfg['replicates']} regions at "
        f"{cfg['threads']} at a time, which is {rounds} after the other, plus normalisation")
    if length < cfg["length"]:
        log(f"  (the estimate grows {length / 1e6:g} Mb to {cfg['length'] / 1e6:g} Mb in "
            "proportion, and a region costs more per Mb than a short one)")
    if cfg["threads"] > 1:
        log("  (regions that run at the same time share the machine, so each takes longer than "
            "the one measured here)")
    return total


# Settings that decide the regions and their scans. --scan-output only adds
# the comparison afterwards, so a run may be reused with or without it, and
# the output directory is not a setting of the regions.
REGION_SETTINGS = tuple(k for k in SAVED
                        if k not in ("pilot_seconds", "norm_args", "population"))


def written_settings(cfg: dict) -> dict:
    return {k: cfg[k] for k in SAVED}


# The settings that name a file the regions depend on. The VCF can be many GB,
# so it is compared by its path alone.
INPUT_FILES = ("demes", "map", "pop", "ref_pop", "pops")


def scan_only(houki: str, raw) -> list[str]:
    """--houki-args without the options `houki norm` alone reads, which decide
    nothing about the regions or their scans. --layout, --recommended, --log,
    --threads and the statistics are read by the scans too, so they stay."""
    takes = houki_options(houki, ["norm"])
    scans = {"--layout", "--recommended", "--log", "--threads",
             *(flag for st in STATS.values() for flag in st["flags"])}
    return drop_args(arg_words(raw), set(takes) - scans, takes)


def fingerprints(cfg: dict) -> dict:
    """What a run's inputs held: the sha256 of every file among INPUT_FILES
    that was given, and houki's version."""
    out = {}
    for key in INPUT_FILES:
        if cfg.get(key) and pathlib.Path(cfg[key]).is_file():
            digest = hashlib.sha256()
            with open(cfg[key], "rb") as f:
                while chunk := f.read(1 << 20):
                    digest.update(chunk)
            out[key] = digest.hexdigest()
    # Another population of the same pops file is another set of samples.
    listed = cfg.get("pop_samples")
    if listed:
        out["population_samples"] = hashlib.sha256("\n".join(listed).encode()).hexdigest()
    r = subprocess.run([cfg["houki"], "--version"], capture_output=True, text=True)
    out["houki"] = (r.stdout.strip().splitlines() or [""])[0]
    return out


def reusable(out: pathlib.Path, cfg: dict, log) -> bool:
    """Whether `out` already holds regions this run can use. The settings a
    run writes before it starts say what its regions are; the same settings
    mean the regions can be normalised again without simulating. Different
    ones stop the run, since mixing them would compare unlike regions."""
    saved = out / "settings.json"
    done = sorted((out / "sim").glob("r[0-9]*.DONE")) if (out / "sim").is_dir() else []
    if not saved.exists():
        if done:
            raise Fail(f"{out} holds {len(done)} simulated regions but no settings.json that says "
                       "how they were made. Write this run to another --out")
        return False
    record = json.loads(saved.read_text())
    was = record.get("settings", {})
    now = written_settings(cfg)
    differ = [k for k in REGION_SETTINGS if was.get(k) != now.get(k)]
    # The regions are normalised again by every run.
    if "houki_args" in differ and (scan_only(cfg["houki"], was.get("houki_args"))
                                   == scan_only(cfg["houki"], now.get("houki_args"))):
        differ.remove("houki_args")
    if differ:
        raise Fail(
            f"{out} holds regions simulated with other settings ("
            + ", ".join(f"{k}: {was.get(k)!r} against {now.get(k)!r}" for k in differ)
            + "). Write this run to another --out, or keep the old settings with "
              f"--params {saved.parent / 'params.json'}")
    if "inputs" not in record:
        log(f"  the regions in {out} are from before the input files were recorded, so whether "
            "the files changed since cannot be checked")
    else:
        old, new = record["inputs"], cfg["inputs"]
        changed = [k for k in old if k in new and old[k] != new[k]]
        said = []
        files = [str(cfg[k]) for k in INPUT_FILES if k in changed]
        if files:
            said.append("simulated with another " + " and ".join(files) + ": "
                        + ("the file has" if len(files) == 1 else "the files have")
                        + " changed since")
        if "population_samples" in changed:
            said.append("simulated for other samples: the list this run takes from the pops "
                        "file has changed since")
        if "houki" in changed:
            said.append(f"scanned with {old['houki']}, and this is {new['houki']}")
        if said:
            raise Fail(f"{out} holds regions " + "; and ".join(said)
                       + ". Write this run to another --out")
    if len(done) < cfg["replicates"]:
        return False
    log(f"reusing the {len(done)} regions already in {out}")
    return True


def main(argv: list[str]) -> int:
    if not argv:  # as houki does: the short page, and not a success
        print(parser().format_help())
        return 2
    # argparse takes a value that begins with a dash for the next option, so
    # `--houki-args "--unphased"` would be refused: hand it over as one word.
    argv = list(argv)
    for i in range(len(argv) - 1):
        if argv[i] == "--houki-args" and argv[i + 1].startswith("-"):
            argv[i:i + 2] = [f"--houki-args={argv[i + 1]}"]
            break
    args = parser().parse_args(argv)
    if args.stdpopsim == "list":
        stdpopsim = need("stdpopsim")

        for sp in stdpopsim.all_species():
            for m in sp.demographic_models:
                print(f"{sp.id}/{m.id}\t{m.description}")
        return 0
    if args.params:
        args = from_params(args, argv)
    cfg, chosen = resolve(args)
    out = pathlib.Path(cfg["out"])
    lines: list[str] = []

    def log(msg: str) -> None:
        lines.append(msg)
        eprint(msg)

    for line in describe(cfg, chosen):
        log(line)
    reuse = out.is_dir() and reusable(out, cfg, log)
    if not reuse:
        log("timing")
        pilot(cfg, log)
    if args.dry_run:
        log("--dry-run: nothing simulated")
        return 0
    out.mkdir(parents=True, exist_ok=True)
    if cfg.get("pop_samples"):
        name = cfg["population"].replace(os.sep, "_")
        (out / f"population.{name}.txt").write_text(
            "".join(f"{s}\n" for s in cfg["pop_samples"]))
    (out / "settings.json").write_text(json.dumps(
        {"simnull": VERSION, "settings": written_settings(cfg), "inputs": cfg["inputs"],
         "finished": False}, indent=1) + "\n")
    t0 = time.time()
    if reuse:
        prefixes = sorted(str(p.parent / p.name[:-5]) for p in
                          sorted((out / "sim").glob("r[0-9]*.DONE"))[:cfg["replicates"]])
    else:
        log(f"simulating {cfg['replicates']} regions")
        prefixes = sorted(run_pool(cfg, log))
        log(f"  {time.time() - t0:.0f} s for the regions and their scans")
        rows_lost(cfg, [f"{p}.rows.json" for p in prefixes], "the regions", log)
    # An earlier run's table would be read as this normalisation's.
    (out / "windows.tsv").unlink(missing_ok=True)
    log("normalising every region together, as houki norm does over a genome")
    scores = normalise(cfg, prefixes, log)
    rows = cutoff_rows(cfg, scores)
    write_cutoffs(out / "cutoffs.tsv", rows)
    for st, level, measure, rate, q, se, n in rows:
        if rate == 0.01:
            log(f"  {st} {level} {measure}: 1% cutoff {q:.3f} +- {se:.3f} over {n}")
    for line in noisy(rows):
        log(line)
    beyond = windows_beyond(cfg, scores)
    for st, counts in beyond.items():
        said = set_by_the_sparsest(cfg, st, counts)
        if said:
            log(said)
    wrote_windows = False
    if cfg.get("scan_output"):
        log("comparing your own windows with the null")
        compare_settings(cfg, prefixes, log)
        compare_fit(cfg, prefixes, log)
        wrote_windows = write_windows(out / "windows.tsv", cfg, scores, log)
    (out / "params.json").write_text(json.dumps(
        {"simnull": VERSION, "settings": written_settings(cfg), "inputs": cfg["inputs"],
         "chosen": chosen, "panel": {k: v for k, v in cfg["facts"].items() if k != "density"},
         "beyond_cutoff": beyond,
         "seconds": round(time.time() - t0, 1)}, indent=1) + "\n")
    (out / "settings.json").write_text(json.dumps(
        {"simnull": VERSION, "settings": written_settings(cfg), "inputs": cfg["inputs"],
         "finished": True}, indent=1) + "\n")
    log(f"wrote {out}/cutoffs.tsv, params.json"
        + (", windows.tsv" if wrote_windows else "") + " and simnull.log")
    (out / "simnull.log").write_text("\n".join(lines) + "\n")
    return 0


def run_pool(cfg: dict, log) -> list[str]:
    from concurrent.futures import ProcessPoolExecutor, as_completed

    if cfg["threads"] == 1:
        done = []
        for rep in range(cfg["replicates"]):
            done.append(run_replicate(cfg, rep))
            log(f"  {len(done)}/{cfg['replicates']}")
        return done
    done = []
    with ProcessPoolExecutor(cfg["threads"]) as ex:
        futures = [ex.submit(run_replicate, cfg, rep) for rep in range(cfg["replicates"])]
        for f in as_completed(futures):
            done.append(f.result())
            log(f"  {len(done)}/{cfg['replicates']}")
    return done


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except Fail as e:
        eprint(f"simnull.py: {e}")
        sys.exit(2)
    except KeyboardInterrupt:
        sys.exit(130)
