"""Scenarios: the grid of simulated regions and how each replicate is made.

A replicate is a deterministic function of (scenario, replicate number): the
seeds come from the scenario's name, so nothing simulated needs storing. A
2 Mb region at 1,000 haplotypes takes about 0.05 s to simulate (measured
2026-11-06), less than the scan of it; the runner regenerates replicates on
demand, and can regenerate the tree sequences (e.g. for their true TMRCAs).

Every region is 2 Mb with the selected site in the centre (sweep or not, the
"selected site" of a neutral replicate is the same position, so detection
and localisation are scored identically). The scenarios are described in
docs/research.md 2.3.

msprime models a sweep only in one population whose size is constant while
the sweep runs (`SweepGenicSelection` docstring). So the msprime bottleneck
ends before the oldest sweep starts: the oldest is a complete sweep at
s = 0.01 that ended 2,000 generations ago and took about 2,000 (logistic:
ln((2N - 1)^2) / s = 1,981), and the bottleneck is at 8,000-8,500. The
logistic estimate is only typical: the drift phase from one copy varies, and
with the bottleneck at 5,000, 18 of 500 replicates of that sweep reached it
(msprime refuses them); none of 500 did at 6,000, 8,000 or later (measured
2026-11-06). A sweep
during the bottleneck, sweeps in one of two populations and soft sweeps from
recurrent mutation are SLiM's (a later step).

`s` is msprime's: genic, heterozygote fitness 1 + s. discoal's s is twice
it. 2Ns = 200 and 1,000 at N = 10,000.
"""

from __future__ import annotations

import dataclasses
import functools
import os
import pathlib
import zlib

N = 10_000
LENGTH = 2_000_000
SITE = LENGTH // 2  # the selected site: the sweep's position, for every scenario
# VCF positions are 1-based and tskit's 0-based (a site at 0 occurs): every
# position is written shifted by one, so the selected site is at SITE + 1 in
# houki's output.
SITE_VCF = SITE + 1
RECOMBINATION = 1e-8
# Mutation rates. "human": the usual 1.25e-8. "chicken": four times that, as the
# design genome (prototype/simulate.py), which puts sites per bp near the
# chicken panel's. The recombination rate is the same for both, so the two
# differ in markers per unit of LD: the density axis.
MUTATION = {"human": 1.25e-8, "chicken": 5e-8}

# Bottleneck (generations ago, size): present size N until 8,000, then 1,000
# for 500 generations, then N again. Older than every sweep (module docstring).
BOTTLENECK_START = 8_000
BOTTLENECK_END = 8_500
BOTTLENECK_SIZE = 1_000

DEMOGRAPHIES = ("const", "bottleneck")
# SLiM models (prototype/evaluation/slim.py): a sweep during a bottleneck, in one
# of two populations, from recurrent mutation. Forward runs are cached under
# <root>/slim/, root = $S0_ROOT or bench/results/stats.
SLIM_MODELS = ("dom", "xp", "rec", "xpmig", "xpold")
XP_MODELS = ("xp", "xpmig", "xpold")
# msprime's two populations (research.md 3.26): neutral only (msprime has no
# sweep in a model of several populations), the demography of SLiM's xp: two of
# N split SPLIT generations ago from one of N.
XP_MSPRIME = ("split",)
SPLIT = 2_001
STATS_ROOT = pathlib.Path(
    os.environ.get("S0_ROOT", pathlib.Path(__file__).resolve().parents[2] / "bench/results/stats"))
RATES = ("human", "chicken")
SIZES = (100, 1_000)
COMPLETE = 1.0  # end frequency of a complete sweep (simulated as 1 - 1/2N)


@dataclasses.dataclass(frozen=True)
class Scenario:
    demography: str  # "const", "bottleneck"; SLiM: "dom", "xp", "rec"
    rates: str  # "human" or "chicken"
    n_hap: int  # haplotypes (xp: per population)
    kind: str  # "neutral", "hard" (one copy), "soft" (from start_freq), "recurrent" (SLiM)
    end_freq: float | None = None  # COMPLETE for a complete sweep (msprime)
    s: float | None = None
    age: int = 0  # generations since the sweep ended (msprime)
    start_freq: float | None = None  # soft sweeps only
    t_intro: int = 0  # SLiM: generations ago the allele arose (rec: began to)
    theta: float | None = None  # SLiM rec: 4 N mu_b, beneficial mutation at the site
    errors: str = ""  # injected errors, "g<rate>" or "p<rate>" (errors.py)
    cutoff: float | None = None  # houki --cutoff (None: the default, 0.05)
    flank: int = 0  # bp simulated on each side; loci kept only in the central LENGTH
    thin: str = ""  # thinning: "r<f>" keeps each VCF row with probability f; "m<maf>" runs houki at --maf
    rmap: str = ""  # the recombination map, one of RMAPS ("": uniform, no suffix)
    gmap: str = ""  # houki --map, one of GMAPS ("": none, distances in bp)
    opts: str = ""  # houki options, a key of OPTS ("": the defaults)
    exp: str = ""  # the recommendations experiment, a key of EXPERIMENTS ("": none)

    @property
    def name(self) -> str:
        return (self.clean_name + (f"-err{self.errors}" if self.errors else "")
                + (f"-c{self.cutoff:g}" if self.cutoff is not None else "")
                + (f"-t{self.thin}" if self.thin else "")
                + (f"-g{self.gmap}" if self.gmap else "")
                + (f"-o{self.opts}" if self.opts else "")
                + (f"-{self.exp}" if self.exp else ""))

    @property
    def clean_name(self) -> str:
        """The name without the error suffix: the error scenarios share the
        genealogies and mutations of their clean scenario (paired)."""
        base = f"{self.demography}-{self.rates}-n{self.n_hap}"
        rmap = f"-m{self.rmap}" if self.rmap else ""  # in the seeds: its own replicates
        if self.kind == "neutral":
            return f"{base}-neutral{rmap}"
        if self.is_slim:
            theta = f"-theta{self.theta:g}" if self.kind == "recurrent" else ""
            return f"{base}-{self.kind}-s{self.s:g}-t{self.t_intro}{theta}{rmap}"
        end = "complete" if self.end_freq == COMPLETE else f"f{self.end_freq:g}"
        start = f"-x{self.start_freq:g}" if self.kind == "soft" else ""
        age = f"-age{self.age}" if self.age else ""
        return f"{base}-{self.kind}{start}-{end}-s{self.s:g}{age}{rmap}"

    @property
    def is_neutral(self) -> bool:
        return self.kind == "neutral"

    @property
    def is_slim(self) -> bool:
        return self.demography in SLIM_MODELS

    @property
    def is_xp(self) -> bool:
        return self.demography in XP_MODELS + XP_MSPRIME

    def null(self) -> "Scenario":
        """The neutral scenario this one is normalised and judged against."""
        return Scenario(self.demography, self.rates, self.n_hap, "neutral", errors=self.errors,
                        cutoff=self.cutoff, flank=self.flank, thin=self.thin, rmap=self.rmap, gmap=self.gmap,
                        opts=self.opts, exp=self.exp)

    def seeds(self, rep: int) -> tuple[int, int]:
        """(ancestry, mutation) seeds of replicate `rep`; stable across runs and
        machines, and different for every scenario."""
        import numpy as np

        ss = np.random.SeedSequence([zlib.crc32(self.clean_name.encode()), rep])
        a, m = ss.generate_state(2)
        # msprime seeds must be in [1, 2^32).
        return int(a) or 1, int(m) or 1


def sweeps(demography: str, rates: str, n_hap: int) -> list[Scenario]:
    """The starting grid of sweeps for one (demography, rates, size)."""
    out = []
    base = (demography, rates, n_hap)
    for s in (0.01, 0.05):
        for f in (0.5, 0.7, 0.9):  # ongoing: still rising at sampling time
            out.append(Scenario(*base, "hard", end_freq=f, s=s))
        for age in (0, 500, 2_000):  # complete, sampled `age` generations later
            out.append(Scenario(*base, "hard", end_freq=COMPLETE, s=s, age=age))
    for x0 in (0.01, 0.05):  # standing variation, one origin (msprime's form)
        for f in (0.9, COMPLETE):
            out.append(Scenario(*base, "soft", end_freq=f, s=0.05, start_freq=x0))
    return out


def grid() -> list[Scenario]:
    """Every msprime scenario: per (demography, rates, size) one neutral null
    and the sweeps."""
    out = []
    for d in DEMOGRAPHIES:
        for r in RATES:
            for n in SIZES:
                out.append(Scenario(d, r, n, "neutral"))
                out.extend(sweeps(d, r, n))
    return out


def slim_sweeps(model: str, rates: str, n_hap: int) -> list[Scenario]:
    base = (model, rates, n_hap)
    if model == "dom":
        # From the bottleneck's start (2,000 ago) at s 0.01 and 0.05, and a
        # recent one (250 ago) at s 0.05.
        return [Scenario(*base, "hard", s=0.01, t_intro=2000),
                Scenario(*base, "hard", s=0.05, t_intro=2000),
                Scenario(*base, "hard", s=0.05, t_intro=250)]
    if model == "xp":
        # In population 1 after the split 2,001 ago: mostly complete by now at
        # s 0.01 from 1,500 ago and s 0.05 from 1,000 ago; ongoing at s 0.05
        # from 300 ago (the final frequency is recorded per replicate).
        # Weak selection (added after the first set saturated, 2026-11-06):
        # s 0.005 from 1,500 and 2,000 ago, mostly partial by now.
        return [Scenario(*base, "hard", s=0.01, t_intro=1500),
                Scenario(*base, "hard", s=0.05, t_intro=300),
                Scenario(*base, "hard", s=0.05, t_intro=1000),
                Scenario(*base, "hard", s=0.005, t_intro=1500),
                Scenario(*base, "hard", s=0.005, t_intro=2000)]
    if model == "xpmig":
        # A noisier reference: smaller (2,000) and exchanging migrants.
        return [Scenario(*base, "hard", s=0.005, t_intro=1500),
                Scenario(*base, "hard", s=0.01, t_intro=1500),
                Scenario(*base, "hard", s=0.05, t_intro=1000)]
    if model == "xpold":
        # Split 4,001 ago: sweeps that fixed long before the present.
        return [Scenario(*base, "hard", s=0.005, t_intro=4000),
                Scenario(*base, "hard", s=0.01, t_intro=4000),
                Scenario(*base, "hard", s=0.05, t_intro=3000)]
    if model == "rec":
        # Mutation starts 500 ago (slim.REC_T; the null runs as long).
        return [Scenario(*base, "recurrent", s=0.05, t_intro=500, theta=th) for th in (1, 5)]
    raise ValueError(model)


def slim_grid() -> list[Scenario]:
    """Every SLiM scenario: per (model, rates, size) a null and the sweeps."""
    out = []
    for m in SLIM_MODELS:
        for r in RATES:
            for n in SIZES:
                out.append(Scenario(m, r, n, "neutral"))
                out.extend(slim_sweeps(m, r, n))
    return out


# Errors (research.md 3.6): genotype errors (a genotype redrawn as one of the other two) at 0.1%
# and 1%, phase switches (the two haplotypes swap from a heterozygous site on)
# at 1% and 5% of heterozygous sites; on the constant-size msprime panels.
ERRORS = ("g0.001", "g0.01", "p0.01", "p0.05")


def errors_grid() -> list[Scenario]:
    """The constant-size msprime scenarios again, with errors injected into
    the same replicates (each level judged against its own null)."""
    return [dataclasses.replace(sc, errors=e) for e in ERRORS
            for sc in grid() if sc.demography == "const"]


# The cutoff sweep (research.md 3.7): the EHH cutoff of iHS, nSL and iHH12, on the same
# replicates (paired, as the error levels). At low cutoffs most iHS curves
# reach the ends of a 2 Mb region and their loci are dropped (0.01: 395 of
# 1,774 kept in a trial), so the sweep simulates FLANK more on each side (=
# --max-extend) and keeps the loci of the central 2 Mb only, shifted to the
# usual coordinates; 0.05 is rerun on the same long region.
CUTOFFS = (0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)
FLANK = 1_000_000


def cutoff_grid() -> list[Scenario]:
    """The constant-size msprime scenarios at each cutoff, with flanks."""
    return [dataclasses.replace(sc, cutoff=c, flank=FLANK) for c in CUTOFFS
            for sc in grid() if sc.demography == "const"]


# The cutoffs (research.md 3.7) beyond constant size, on the SLiM
# `dom` scenarios (a sweep during a bottleneck), reading the stored
# forward runs (STATS_ROOT). No flank: the forward runs are 2 Mb, so a locus
# whose curve reaches an end is dropped (loci kept per replicate show it);
# edge losses only grow below 0.05, which is why 0.01 and 0.025 are left out.
FEW_CUTOFFS = (0.05, 0.1, 0.2, 0.3)


def cutoff_dom_grid() -> list[Scenario]:
    """The SLiM `dom` scenarios at each cutoff in FEW_CUTOFFS, flank 0."""
    return [dataclasses.replace(sc, cutoff=c) for c in FEW_CUTOFFS
            for sc in slim_grid() if sc.demography == "dom"]


# The msprime bottleneck scenarios at the same cutoffs, with the flanks (so loci kept stay flat across cutoffs).
def cutoff_bottleneck_grid() -> list[Scenario]:
    """The msprime bottleneck scenarios at each cutoff in FEW_CUTOFFS, with flanks."""
    return [dataclasses.replace(sc, cutoff=c, flank=FLANK) for c in FEW_CUTOFFS
            for sc in grid() if sc.demography == "bottleneck"]


# Marker thinning (research.md 3.9) on the constant-size panels with
# the flanks, cutoff at the default. "r<f>": each VCF row kept with
# probability f, nested across levels (one uniform per row, seeded by the
# unthinned scenario: r0.1 is a subset of r0.25 of r0.5); "r1" is the
# baseline and reproduces stats_w0b's -c0.05 replicates. "m0.1": --maf 0.1.
THIN = ("r1", "r0.5", "r0.25", "r0.1", "m0.1")


def thin_fraction(spec: str) -> float | None:
    """f of a random thinning spec ("r0.25" -> 0.25); None otherwise."""
    return float(spec[1:]) if spec.startswith("r") else None


def thinning_grid() -> list[Scenario]:
    """The constant-size msprime scenarios at each thinning level, with flanks."""
    return [dataclasses.replace(sc, flank=FLANK, thin=t) for t in THIN
            for sc in grid() if sc.demography == "const"]


# Recombination-rate variation (research.md 3.14). Human
# rates, constant size, the flanks, the default cutoff; seven sweeps.
# Synthetic maps on the uniform rate: "u" uniform (the reference, on the same
# binary), "cold" a tenth of the rate over COLD bp centred on the site (low
# stretches reach ~300 kb in the human pedigree map: O'Reilly et al. 2008),
# "hot" ten times the rate over HOTSPOT bp from the site.
# Real maps: a segment of the deCODE pedigree map (Kong et al. 2010, sex-
# averaged, lifted to GRCh38 by stdpopsim; data/maps/decode2010/, 10 kb
# steps) centred on the site, a new segment for every replicate: "d" any
# candidate segment (the genome: neutral only), "dlo" / "dmid" / "dhi" a
# segment whose mean rate within RATE_HALF of the site is in the lowest
# tenth, the middle tenth or the highest tenth of all candidates.
RMAPS_SYNTHETIC = ("u", "cold", "hot")
RMAPS_REAL = ("d", "dlo", "dmid", "dhi")
RMAPS = RMAPS_SYNTHETIC + RMAPS_REAL
COLD, COLD_FACTOR = 300_000, 0.1
HOTSPOT, HOTSPOT_FACTOR = 20_000, 10.0
RATE_HALF = 150_000
RMAP_QUANTILES = {"d": (0.0, 1.0), "dlo": (0.0, 0.1), "dmid": (0.45, 0.55), "dhi": (0.9, 1.0)}
MAP_DIR = pathlib.Path(__file__).resolve().parents[2] / "data/maps/decode2010"
MAP_STEP = 100_000  # candidate centres, bp apart
MAP_MAX_GAP = 20_000  # a candidate segment has no map interval longer than this


# Maps given to houki (research.md 3.15): the same replicates again (paired: the map given to houki is not in the
# seeds) with houki --map, so that iHH is integrated over genetic distance:
# "t" the true map of the replicate, "s" the true map read every GMAP_COARSE
# bp only (a map that does not resolve a stretch shorter than that).
GMAPS = ("t", "s")
GMAP_COARSE = 1_000_000


def rmap_sweeps(n_hap: int, rmap: str, gmap: str = "") -> list[Scenario]:
    base = lambda **kw: Scenario("const", "human", n_hap, flank=FLANK, rmap=rmap, gmap=gmap, **kw)  # noqa: E731
    out = []
    for s in (0.01, 0.05):
        out.append(base(kind="hard", end_freq=0.7, s=s))
        out.append(base(kind="hard", end_freq=COMPLETE, s=s))
        out.append(base(kind="hard", end_freq=COMPLETE, s=s, age=2000))
    out.append(base(kind="soft", end_freq=COMPLETE, s=0.05, start_freq=0.05))
    return out


def rmap_grid(gmap: str = "") -> list[Scenario]:
    """Per size and map a null and seven sweeps; "d" is a null only."""
    out = []
    for n in SIZES:
        for m in RMAPS:
            out.append(Scenario("const", "human", n, "neutral", flank=FLANK, rmap=m, gmap=gmap))
            if m != "d":
                out.extend(rmap_sweeps(n, m, gmap))
    return out


def genetic_map(sc: Scenario, rep: int) -> str:
    """The text of houki's --map file (CHR ID CM BP) of replicate `rep`,
    in the VCF's coordinates (1-based, with the flanks): the cumulative cM of
    the replicate's rate map at its break points ("t"), or every GMAP_COARSE
    bp ("s"); houki places sites linearly between them."""
    import numpy as np

    length = LENGTH + 2 * sc.flank
    rm = rate_map(sc, rep)
    if sc.gmap == "s":
        x = np.arange(0, length + 1, GMAP_COARSE, dtype=float)
    elif sc.gmap == "t":
        x = np.array([0.0, length]) if rm is None else np.asarray(rm.position)
    else:
        raise ValueError(f"unknown gmap {sc.gmap!r}")
    cm = x * RECOMBINATION * 100 if rm is None else rm.get_cumulative_mass(x) * 100
    return "".join(f"1\t.\t{c:.9f}\t{int(p) + 1}\n" for p, c in zip(x, cm))


@functools.lru_cache(maxsize=1)
def decode_map():
    """The map and its candidate segments: ([(pos, rate cM/Mb) per chromosome],
    candidates (chromosome index, centre, mean cM/Mb within RATE_HALF) sorted
    by that rate). A candidate is a centre on a MAP_STEP grid whose segment
    of LENGTH + 2 FLANK lies inside the map and crosses no gap."""
    import numpy as np

    files = sorted(MAP_DIR.glob("genetic_map_Hg38_chr*.txt"),
                   key=lambda p: int(p.stem.rsplit("chr", 1)[1]))
    if len(files) != 22:
        raise FileNotFoundError(f"{MAP_DIR}: 22 genetic_map_Hg38_chr*.txt expected (docs/research.md, section 5)")
    half = (LENGTH + 2 * FLANK) // 2
    chroms, cands = [], []
    for k, f in enumerate(files):
        a = np.loadtxt(f, skiprows=1, usecols=(1, 2))
        pos, rate = a[:, 0].astype(np.int64), a[:, 1]
        chroms.append((pos, rate))
        step = np.diff(pos)
        cm = np.concatenate([[0.0], np.cumsum(step * rate[:-1]) / 1e6])
        gaps = np.concatenate([[0], np.cumsum(step > MAP_MAX_GAP)])
        c = np.arange(pos[0] + half, pos[-1] - half, MAP_STEP)
        lo = np.searchsorted(pos, c - half, "right") - 1
        hi = np.searchsorted(pos, c + half, "left")
        c = c[gaps[hi] == gaps[lo]]
        r = (np.interp(c + RATE_HALF, pos, cm) - np.interp(c - RATE_HALF, pos, cm)) / (2 * RATE_HALF / 1e6)
        cands.append(np.column_stack([np.full(len(c), k), c, r]))
    cands = np.concatenate(cands)
    return chroms, cands[np.argsort(cands[:, 2], kind="stable")]


def segment(rmap: str, rep: int) -> tuple[int, int, float]:
    """(chromosome index, centre, mean cM/Mb within RATE_HALF) of replicate
    `rep` on a real map: one uniform per replicate picks within the map's
    quantile range, so the sweeps and the null of a map share segments."""
    import numpy as np

    _, cands = decode_map()
    qlo, qhi = RMAP_QUANTILES[rmap]
    u = np.random.default_rng(np.random.SeedSequence([zlib.crc32(b"p3-segment"), rep])).random()
    i = min(int((qlo + u * (qhi - qlo)) * len(cands)), len(cands) - 1)
    k, c, r = cands[i]
    return int(k), int(c), float(r)


def rate_map(sc: Scenario, rep: int):
    """The msprime RateMap of replicate `rep` (None: uniform)."""
    import msprime
    import numpy as np

    length = LENGTH + 2 * sc.flank
    site = SITE + sc.flank
    if sc.rmap in ("", "u"):
        return None
    if sc.rmap == "cold":
        return msprime.RateMap(position=[0, site - COLD // 2, site + COLD // 2, length],
                               rate=[RECOMBINATION, COLD_FACTOR * RECOMBINATION, RECOMBINATION])
    if sc.rmap == "hot":
        return msprime.RateMap(position=[0, site, site + HOTSPOT, length],
                               rate=[RECOMBINATION, HOTSPOT_FACTOR * RECOMBINATION, RECOMBINATION])
    if sc.flank != FLANK:
        raise ValueError("the real maps need the 1 Mb flanks (candidate segments are that long)")
    k, c, _ = segment(sc.rmap, rep)
    pos, rate = decode_map()[0][k]
    start = c - site
    lo = np.searchsorted(pos, start, "right") - 1
    hi = np.searchsorted(pos, start + length, "left")
    edges = np.clip(pos[lo:hi + 1] - start, 0, length).astype(float)
    return msprime.RateMap(position=edges, rate=rate[lo:hi] * 1e-8)


# The recommendations experiments (research.md 3.19-3.26): one
# scenario set each, every setting judged against its own null, on the same
# replicates (`opts` and `exp` are not in the seeds). The default setting is
# the one without `opts` (and, for a cutoff grid, cutoff None = 0.05).
# OPTS: houki's options for a key (the H12 step is an eighth of the window, as
# the defaults 400 and 50).
H12_WINDOWS = (100, 200, 800, 1_600)  # and the default, 400
NSL_LIMITS = (50, 200, 400, 800)  # and the default, 100
OPTS = {"alt": ["--alt"], "klf": ["--keep-low-freq"], "wagh": ["--wagh"],
        **{f"me{k}": ["--max-extend-nsl", str(k)] for k in NSL_LIMITS},
        **{f"w{k}": ["--h12-window", str(k), "--h12-step", str(k // 8)] for k in H12_WINDOWS}}
REC_CUTOFFS = (0.025, 0.1, 0.2, 0.3)  # and the default, 0.05


def _variants(scs, cutoffs=(), opts=(), exp=""):
    """Each scenario at the default and at every cutoff and option key."""
    out = []
    for sc in scs:
        out.append(dataclasses.replace(sc, exp=exp))
        out += [dataclasses.replace(sc, exp=exp, cutoff=c) for c in cutoffs]
        out += [dataclasses.replace(sc, exp=exp, opts=o) for o in opts]
    return out


def x1_grid() -> list[Scenario]:
    """research.md 3.20, unphased iHS by cutoff: the constant-size and
    bottleneck msprime panels with flanks, and SLiM dom without (FEW_CUTOFFS),
    as in 3.7."""
    flanked = [dataclasses.replace(sc, flank=FLANK) for sc in grid()]
    dom = [sc for sc in slim_grid() if sc.demography == "dom"]
    return (_variants(flanked, REC_CUTOFFS, exp="x1")
            + _variants(dom, [c for c in FEW_CUTOFFS if c != 0.05], exp="x1"))


# x3 only: weaker sweeps on the design model, as xp's own five reach power
# 1.0 (three of them) or 0.8-0.95 at every setting (pilot, 2026-11-27). In a
# 25-replicate pilot these two reached 0.15-0.36 (phased) at the default;
# s 0.0025 from 1,500 ago (median frequency 0.2) did not exceed the FPR.
X3_WEAK = ((0.005, 1000), (0.0025, 2000))  # (s, t_intro)


def x3_grid() -> list[Scenario]:
    """research.md 3.22, the two-population statistics: SLiM xp, xpmig and
    xpold with 1 Mb flanks, by cutoff, XP-nSL's limit, --wagh and --alt; xp
    also with the X3_WEAK sweeps."""
    weak = [Scenario("xp", r, n, "hard", s=s, t_intro=t) for r in RATES for n in SIZES
            for s, t in X3_WEAK]
    xp = [dataclasses.replace(sc, flank=FLANK) for sc in slim_grid() + weak if sc.is_xp]
    return _variants(xp, REC_CUTOFFS, ["alt", "wagh"] + [f"me{k}" for k in NSL_LIMITS], exp="x3")


def x4_grid() -> list[Scenario]:
    """research.md 3.23, --alt and --keep-low-freq: the msprime panels, no
    flanks."""
    return _variants(grid(), (), ["alt", "klf"], exp="x4")


def x5_grid() -> list[Scenario]:
    """research.md 3.24, H12's window: the msprime panels and SLiM dom, no
    flanks."""
    dom = [sc for sc in slim_grid() if sc.demography == "dom"]
    return _variants(grid() + dom, (), [f"w{k}" for k in H12_WINDOWS], exp="x5")


# research.md 3.26, --map for XP-EHH and unphased iHS: 3.14's maps (rmap_grid),
# each without a map given to houki and with GMAPS (3.15). Unphased iHS on
# 3.14's msprime regions; XP-EHH (phased and unphased) neutral on msprime's two
# populations (false positives at each map, 2,000 regions as 3.14), and
# X3_WEAK's sweeps on SLiM xp with the map (power: xp's other sweeps are
# detected at every setting), judged against SLiM nulls on the uniform map
# and on any deCODE segment. 1 Mb flanks throughout (the real maps need them).
X7_GMAPS = ("", *GMAPS)


def x7_grid() -> list[Scenario]:
    out = []
    for g in X7_GMAPS:
        out += [dataclasses.replace(sc, exp="x7") for sc in rmap_grid(g)]
        for n in SIZES:
            for m in RMAPS:
                out.append(Scenario("split", "human", n, "neutral", flank=FLANK, rmap=m, gmap=g, exp="x7"))
                if m in ("u", "d"):
                    out.append(Scenario("xp", "human", n, "neutral", flank=FLANK, rmap=m, gmap=g, exp="x7"))
                if m != "d":
                    out += [Scenario("xp", "human", n, "hard", s=s_, t_intro=t, flank=FLANK, rmap=m, gmap=g, exp="x7")
                            for s_, t in X3_WEAK]
    return out


EXPERIMENTS = {"x1": x1_grid, "x3": x3_grid, "x4": x4_grid, "x5": x5_grid, "x7": x7_grid}


def all_scenarios() -> list[Scenario]:
    return (grid() + slim_grid() + errors_grid() + cutoff_grid() + cutoff_dom_grid()
            + cutoff_bottleneck_grid() + thinning_grid() + rmap_grid()
            + [sc for g in GMAPS for sc in rmap_grid(g)]
            + [sc for f in EXPERIMENTS.values() for sc in f()])


def pool(slim: bool = False, errors: bool = False, cutoffs: bool = False,
         cutoffs_dom: bool = False, cutoffs_bottleneck: bool = False, thinning: bool = False,
         rmaps: bool = False, gmap: str = "", exp: str = "") -> list[Scenario]:
    """The scenario set a pipeline step works on."""
    if exp:
        return EXPERIMENTS[exp]()
    if rmaps:
        return rmap_grid(gmap)
    if thinning:
        return thinning_grid()
    if cutoffs_bottleneck:
        return cutoff_bottleneck_grid()
    if cutoffs_dom:
        return cutoff_dom_grid()
    if slim:
        return slim_grid()
    if errors:
        return errors_grid()
    return cutoff_grid() if cutoffs else grid()


@functools.lru_cache(maxsize=1)
def _by_name() -> dict[str, Scenario]:
    return {sc.name: sc for sc in all_scenarios()}


def by_name(name: str) -> Scenario:
    try:
        return _by_name()[name]
    except KeyError:
        raise KeyError(f"no scenario {name!r}") from None


def demography(sc: Scenario):
    import msprime

    dem = msprime.Demography()
    dem.add_population(name="pop", initial_size=N)
    if sc.demography == "bottleneck":
        dem.add_population_parameters_change(
            time=BOTTLENECK_START, initial_size=BOTTLENECK_SIZE, population="pop"
        )
        dem.add_population_parameters_change(
            time=BOTTLENECK_END, initial_size=N, population="pop"
        )
    elif sc.demography == "split":
        dem = msprime.Demography()
        dem.add_population(name="A", initial_size=N)
        dem.add_population(name="B", initial_size=N)
        dem.add_population(name="anc", initial_size=N)
        dem.add_population_split(time=SPLIT, derived=["A", "B"], ancestral="anc")
    elif sc.demography != "const":
        raise ValueError(f"unknown demography {sc.demography!r}")
    return dem


def models(sc: Scenario) -> list | None:
    """msprime's model list, backwards in time: the neutral time since the
    sweep ended, the sweep, then the standard coalescent."""
    import msprime

    if sc.is_neutral:
        return None
    end = 1 - 1 / (2 * N) if sc.end_freq == COMPLETE else sc.end_freq
    start = sc.start_freq if sc.kind == "soft" else 1 / (2 * N)
    out = []
    if sc.age:
        out.append(msprime.StandardCoalescent(duration=sc.age))
    out.append(
        msprime.SweepGenicSelection(
            position=SITE + sc.flank, start_frequency=start, end_frequency=end, s=sc.s, dt=1e-6
        )
    )
    out.append(msprime.StandardCoalescent())
    return out


def simulate(sc: Scenario, rep: int):
    """Replicate `rep` of `sc` as a tskit tree sequence (0 = ancestral)."""
    if sc.is_slim:
        return simulate_slim(sc, rep)
    import msprime

    seed_a, seed_m = sc.seeds(rep)
    kw = {}
    m = models(sc)
    if m is not None:
        kw["model"] = m
    rmap = rate_map(sc, rep)
    if sc.demography in XP_MSPRIME:
        if not sc.is_neutral:
            raise ValueError(f"{sc.name}: msprime sweeps need one population")
        # Individuals of A first, then B, as sample_names() and the SLiM xp panels.
        samples = [msprime.SampleSet(sc.n_hap // 2, population=p, ploidy=2) for p in ("A", "B")]
    else:
        samples = sc.n_hap // 2
    ts = msprime.sim_ancestry(
        samples=samples,
        ploidy=2,
        sequence_length=LENGTH + 2 * sc.flank,
        recombination_rate=RECOMBINATION if rmap is None else rmap,
        demography=demography(sc),
        random_seed=seed_a,
        **kw,
    )
    # Binary: selscan and houki take 0/1 only; 0 is the ancestral allele, so
    # every site is polarised, as iHS's sign and frequency bins assume.
    return msprime.sim_mutations(
        ts,
        rate=MUTATION[sc.rates],
        random_seed=seed_m,
        model=msprime.BinaryMutationModel(),
    )


def simulate_slim(sc: Scenario, rep: int):
    """Replicate `rep` of a SLiM scenario: the cached forward run (slim.py),
    its first n_hap / 2 individuals of each population, neutral mutations at
    the scenario's rate. Individuals 0..n/2-1 are population 1 (xp's sweep)."""
    import msprime
    import numpy as np

    from . import slim

    full = slim.load(STATS_ROOT, sc, rep)
    k = sc.n_hap // 2
    inds = list(range(k))
    if sc.is_xp:
        inds += list(range(slim.SAMPLE, slim.SAMPLE + k))
    nodes = np.array([u for i in inds for u in (2 * i, 2 * i + 1)], dtype=np.int32)
    ts = full.simplify(nodes, keep_input_roots=False)
    _, seed_m = sc.seeds(rep)
    return msprime.sim_mutations(
        ts, rate=MUTATION[sc.rates], random_seed=seed_m, model=msprime.BinaryMutationModel())


def sample_names(sc: Scenario) -> tuple[list[str], list[str]]:
    """VCF sample names of the two populations of an xp scenario (A: the sweep,
    houki's --pop; B: --ref-pop); one population otherwise (B empty)."""
    k = sc.n_hap // 2
    if sc.is_xp:
        return [f"A{i}" for i in range(k)], [f"B{i}" for i in range(k)]
    return [f"I{i}" for i in range(k)], []


def vcf_to(ts, fh, names: list[str] | None = None) -> None:
    """Phased VCF of `ts` into the text stream `fh`, positions 1-based."""
    import numpy as np

    ts.write_vcf(
        fh, contig_id="1", individual_names=names,
        position_transform=lambda x: 1 + np.rint(np.asarray(x)).astype(np.int64),
    )


def write_vcf(ts, path: pathlib.Path) -> int:
    """Phased VCF of `ts` at `path`; returns the number of sites."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        vcf_to(ts, fh)
    return ts.num_sites
