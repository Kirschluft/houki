"""Sweeps and nulls at large Ne, regions sized to the sweep's reach.

A cell is set by Ne, theta per bp (4 Ne mu), r/mu, 2Ns and the panel size;
mu, r and s follow. The sweep's reach in bp is s / (r ln 2Ns), and a region
is k reaches long with the selected site in the centre (k = 10 from the
region-length pilot). Its rho, 4 Ne r k reach = 2 k 2Ns / ln 2Ns, depends on
2Ns and k only, so a cell costs the same at every Ne and every r. A neutral
replicate of a cell has the same length (its null).

Ne is the size the sweep runs at: the constant size, or the present size of
a history. A history other than "const" replaces the constant size by a
size history (HISTORIES) and keeps Ne for sizing the region:
- village: the domestic chicken lineage of demes/chicken_wang2021.yaml (DOM,
  then its ancestor), without gene flow: msprime models a sweep in one
  population of constant size only, so a sweep and its age must end within
  the last epoch (LAST_EPOCH generations; `fits`).
- const400k: constant 400,000 (pi 0.0031, the value Wang et al. report;
  the village history's is 0.0034): a misspecified null.
- village_gf: the full two-population model with gene flow, sampled in DOM:
  the null the village cells drop (neutral only).

Sweeps: hard (start_freq 0: one new copy) or soft (start_freq f: msprime
starts the sweep at frequency f, from lineages without the allele's earlier
history: a sweep from standing variation in shape, not its neutral phase),
complete (end_freq 1) or partial, and aged (age generations of neutral
coalescent since the sweep ended). s is msprime's, as its docstring says:
homozygote 1 + s, heterozygote 1 + s/2, so the allele grows at rate s/2.
Checked 2026-12-08 against the duration of a sweep conditioned on fixation,
2 (ln(2N s_h) + 0.577) / s_h at heterozygote advantage s_h: at N 1e4,
s 0.01, msprime's TMRCA at the site 1,870-2,160 (s_h 0.005: 2,073; SLiM at
s_h 0.005: 2,341; at s_h 0.01: theory 1,175, SLiM 1,278); at N 152k, 2Ns
3,000, msprime ~3,180 against 3,200 (s_h = s/2) and 1,741 (s_h = s). So
2Ns, the reach and the duration below use the homozygote s: the reach in
bp is about twice the footprint's, and k 10 is ~20 footprint widths.
SLiM gets the same s (SEL = s, h 0.5).

SLiM cells (q > 0; e27.slim) are rescaled by q: sizes and times divided by
q; s, r, mu and migration multiplied, so 2Ns, 4Nr and 4Nmu stay. q 10
(SLIM_Q) from the rescaling check: sweeps 3-7% longer than unscaled,
footprints equal. With t_intro the allele arises that long ago and the run
ends at the present whatever its frequency (present mode): the final
frequency is recorded, and the evaluation reports power by it. The null of
such a cell is SLiM's neutral run over NULL_INTRO generations at SLIM_Q,
one per region length, whatever the cell's own origin and q.
- village_xp: both populations of the demes file with its gene flow, the
  sweep in DOM, n_hap haplotypes from each (SLiM, present mode only).
- line: a commercial line (research.md 3.35). A breed founded from DOM with
  BREED_N individuals BREED_T + t_line generations ago, closed, then the
  line founded from it with Ne individuals t_line generations ago. SLiM
  runs both unscaled (q 1), the allele arising at the line's founding;
  the recapitation puts the breed's founders into DOM and adds LINE_REF
  haplotypes each of DOM and GGS at the present (the XP references). Its
  region is sized by the time selection has had, reach 1 / (r t_line).
- village_line: a line's misspecified null (`Cell.null("village")`): the
  whole demes graph with its gene flow, no breed and no line, the line's
  panel sampled from DOM beside the same references, over the line's
  region (msprime, neutral only). What scanning a commercial line with a
  village chicken's null costs.
- const_line: a line's second misspecified null (`Cell.null("const")`):
  a constant size with the line's expected diversity (line_const_size),
  the line's panel only, over the line's region (msprime, neutral only).
  What a size estimated from diversity, without the history, costs.

- ixworth: the Bonn Ixworth flock (research.md 3.36): the breed
  founded IX_T generations ago at IX_NB, four strains of IX_NS from
  IX_T_SPLIT generations ago, crossed in equal parts IX_T_X generations
  ago into the Bonn flock (IX_N2C birds per generation, IX_N2 of them
  breeding: drift of IX_N2), 49 birds of the last generation sampled; mutations at IX_C x
  mu (the diversity scale fitted to the birds), r at mu's rate. SLiM
  unscaled from the founding (e27_ixworth.slim), recapitated as a line, with
  the line's references. Region sized as a line of t_line IX_T_SPLIT. Cases
  (where the allele is selected): "strain", a new copy in the first strain at
  its founding, selected there only, neutral after the cross; "breed", a new
  copy at the founding, selected everywhere; "bonn", standing on IX_F0 of
  the founders' haplosomes, neutral until the Bonn founders are chosen
  (their parents' generation counts, as the founders were picked on
  performance), then selected. Misspecified nulls: village (village_line),
  a line of IX_LINE_NULL, a constant size with the panel's pi (const_line).

Positions in the VCF are 1-based (tskit's + 1), as in scenarios.py, so the
selected site is at length // 2 + 1. Replicates are deterministic: seeds
come from the cell's name and the replicate number.

Run:
    python -m prototype.evaluation.chicken.e27 run  ROOT BINARY JOBS [REPS [GRID]]
    python -m prototype.evaluation.chicken.e27 eval ROOT [GRID]
    python -m prototype.evaluation.chicken.e27 cells [GRID]
GRID is a key of GRIDS: pilot (default), village, slimcheck, village_slim,
village_xp, village_xp_shared, qcheck, recapcheck, linepilot, line,
line_village, line_const, ixworth_pilot or ixworth.
"""

from __future__ import annotations

import dataclasses
import functools
import json
import math
import os
import pathlib
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from .. import metrics as M
from .. import run as R
from .. import scenarios as S

STATS = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")
PILOT_STATS = ("ihs", "nsl")
REACH_MULTS = (0.25, 0.5, 1.0)  # score half-widths, in reaches
FPR = 0.01

# Chicken (research.md 3.35): mu per site per generation, g = 1 year,
# as Wang et al. 2021 scale their model.
MU_CHICKEN = 1.91e-9
DEMES = pathlib.Path(__file__).resolve().parent / "demes" / "chicken_wang2021.yaml"
VILLAGE_NOW = 152_156  # DOM's present size in the demes file
LAST_EPOCH = 6_990  # generations: DOM's present epoch starts here
# A sweep must end, aged, before LAST_EPOCH by this factor on its
# deterministic duration. The drift phase from one copy varies: at N 152k,
# 2,000 hard complete sweeps per 2Ns (TMRCA at the site / logistic duration)
# had 99.9th percentiles 1.66, 1.76, 1.90 and maxima 1.75, 1.95, 1.92 at
# 2Ns 2,000, 3,000, 6,000 (2026-12-08); at 1.5, one of 200 replicates at
# 2Ns 2,000 met the size change.
DURATION_MARGIN = 2.5
# r/mu of the chicken recombination classes (Elferink et al. 2010, Table 1;
# research.md 3.35): GGA1-5, GGA6-20, GGA21-33 at
# 2.1e-8, 3.4e-8 and 9.9e-8.
R_CLASSES = (11, 18, 52)
SPLIT = 12_377  # generations: DOM and GGS split from ANC (demes file)
# Two-population statistics: DOM (the sweep, --pop) against GGS (--ref-pop).
XP_STATS = ("xpehh", "xpnsl", "rsb", "uxpehh", "uxpnsl", "ursb")
# A line: the XP statistics against DOM and, as <stat>_ggs,
# against GGS; the one-population ones within the line.
LINE_STATS = XP_STATS + tuple(f"{st}_ggs" for st in XP_STATS) + STATS
SLIM_Q = 10  # the SLiM grids' rescaling (rescaling check, 2026-12-08)
# A present-mode cell's null: SLiM's neutral run over this window, which
# spans DOM's size change (the older history is the coalescent's either way).
NULL_INTRO = 12_000
# The commercial line (research.md 3.35): the breed behind it, its size
# and its generations before the line.
BREED_N = 300
BREED_T = 200
# A line's XP references: haplotypes of DOM and of GGS, whatever the line's
# panel, so panel effects are the line's alone.
LINE_REF = 100
# A line's region keeps the scored zone (one reach about the site) this far
# from its edges: houki's --max-extend (1 Mb) and a margin. A real
# chromosome has no edge near a central locus, so a curve is cut at 1 Mb and
# kept; at a region's edge it would drop the locus, hence longer regions
# and not --trunc-ok.
LINE_EDGE = 1_250_000
# The flock's history, the Bonn Ixworth panel's (research.md 3.36): sizes and
# times chosen from a grid of histories by the birds' summary statistics.
IX_T = 90  # generations since the breed's founding
IX_NB = 300
IX_T_SPLIT = 20  # the four strains' founding, generations ago
IX_NS = 20
IX_T_X = 4  # the cross into the Bonn flock
IX_N2 = 35  # Bonn's breeders per generation
IX_N2C = 155  # Bonn's birds per generation (~155 chicks kept, the panel's paper)
IX_C = 1.4  # mutations at IX_C x mu: the diversity scale fitted to the birds
IX_N = 98  # the panel: 49 birds
IX_F0 = 0.05  # case "bonn": standing, as LINE_F0
IX_CASES = ("strain", "breed", "bonn")
IX_LINE_NULL = (200, 50)  # the misspecified line null's N_c and t_c
IX_PI = 0.00351  # the panel's pi (macro): the constant-size null's
IX_MISNULLS = ("village", "line", "const")
# Histories with a line's region and sample layout (the panel, then
# LINE_REF each of DOM and GGS): the line, its misspecified null, the flock.
LINE_HISTORIES = ("line", "village_line", "ixworth")
# A line's misspecified nulls (Cell.null), evaluated where present.
LINE_MISNULLS = ("village", "const")
# Histories over a line's region (1 / (r t_line) reaches): those and the
# line's constant-size null, which has the line's panel only.
LINE_REGIONS = LINE_HISTORIES + ("const_line",)
# DOM's expected diversity in the demes graph (simulated: 0.00344
# +- 0.00002).
PI_DOM = 0.00344


@dataclasses.dataclass(frozen=True)
class Cell:
    ne: int
    theta: float  # per bp, 4 Ne mu
    r_mu: float  # r / mu
    two_ns: float  # 2 Ne s (sets s; for a neutral cell, only its length)
    k: float  # region length in reaches
    n_hap: int = 200
    neutral: bool = False
    history: str = "const"
    start_freq: float = 0.0  # 0: hard (1 / 2Ne)
    end_freq: float = 1.0  # 1: complete (1 - 1 / 2Ne)
    age: int = 0  # generations since the sweep ended
    q: int = 0  # SLiM with sizes and times divided by q; 0: msprime
    t_intro: int = 0  # SLiM: the allele arises this long ago (0: freq mode)
    t_line: int = 0  # history "line": the line's generations (Ne is its size)
    # History "line": msprime's model for the recapitation; "" is Hudson,
    # "smc" SMC' (msprime.SMCK(1)). Not in the seeds: both models of a cell
    # recapitate the same forward run.
    recap: str = ""
    # History "line", standing variation: the allele is on start_freq of the
    # breed's founders and drifts until the line's founding, where selection
    # starts; without it, the copies are placed on the line's first
    # generation.
    drift: bool = False
    # History "village_xp": the allele is selected in DOM only and neutral
    # in GGS, as a domestication sweep. Without it a migrant
    # copy sweeps in GGS too (the first village_xp run: GGS fixed it in most
    # cells). Not in the seeds: both forms of a cell share the forward
    # run's seeds.
    local: bool = False
    # History "line": the panels of one simulation are nested (the first
    # n_hap / 2 of one permutation of the line's individuals): the seeds
    # leave n_hap out, and `run` simulates once for every panel of a cell.
    nested: bool = False
    # History "ixworth": where the allele is selected (IX_CASES; "" when
    # neutral) and the mutation scale (neutral mutations at mu x mu_scale;
    # r stays at mu's rate).
    case: str = ""
    mu_scale: float = 1.0
    # History "ixworth": a recombination map instead of the uniform r, the
    # name of a stretch file under MAP_DIR (chicken_map.py stretches: SLiM's
    # "end rate" lines over the cell's length). Empty: the uniform r.
    map_name: str = ""

    @property
    def mu(self) -> float:
        return self.theta / (4 * self.ne)

    @property
    def r(self) -> float:
        return self.mu * self.r_mu

    @property
    def s(self) -> float:
        return self.two_ns / (2 * self.ne)

    @property
    def reach(self) -> float:
        if self.history in LINE_REGIONS:
            # 2Ns is 2-400 there; LD around an allele selected for T
            # generations reaches ~1 / (r T).
            return 1 / (self.r * self.t_line)
        return self.s / (self.r * math.log(self.two_ns))

    @property
    def length(self) -> int:
        return int(round(self.k * self.reach / 2)) * 2

    @property
    def site(self) -> int:  # 0-based, tskit
        return self.length // 2

    @property
    def rho(self) -> float:
        return 4 * self.ne * self.r * self.length

    @property
    def kind(self) -> str:
        if self.neutral:
            out = "neutral"
        else:
            out = "hard" if self.start_freq == 0 else f"soft{self.start_freq:g}"
            if self.drift:
                out += "-drift"
            if self.case:
                out += f"-{self.case}"
            if self.end_freq != 1:
                out += f"-end{self.end_freq:g}"
            if self.age:
                out += f"-age{self.age}"
        # A SLiM null carries its q and window: not msprime's null of that name.
        return out + (f"-slim{self.q}" if self.q else "") + (f"-intro{self.t_intro}" if self.t_intro else "")

    @property
    def name(self) -> str:
        pre = "" if self.history == "const" else f"{self.history}-"
        if self.history in LINE_REGIONS:
            pre = f"{self.history}{self.t_line}-"
        return (f"{pre}ne{self.ne}-th{self.theta:g}-rm{self.r_mu:g}-2ns{self.two_ns:g}"
                f"-k{self.k:g}-n{self.n_hap}-{self.kind}" + (f"-{self.recap}" if self.recap else "")
                + ("-local" if self.local else "") + ("-nest" if self.nested else "")
                + (f"-c{self.mu_scale:g}" if self.mu_scale != 1 else "")
                + (f"-map{self.map_name}" if self.map_name else ""))

    @property
    def seed_name(self) -> str:
        """The name the seeds derive from: the cell's, without `recap` and
        `local`, and without n_hap if the panels are nested."""
        return dataclasses.replace(self, recap="", local=False,
                                   n_hap=0 if self.nested else self.n_hap).name

    def null(self, history: str | None = None) -> "Cell":
        """The neutral cell of the same length; `history` for a misspecified
        one. A SLiM cell in present mode has SLiM's null (SLIM_Q, NULL_INTRO:
        shared by every origin time and q of that length); one in freq mode,
        msprime's (SLiM has nothing to run). A line's null is the same
        history, neutral, one for every s and start frequency (2Ns 0); its
        misspecified nulls, simulated by msprime: "village" (history
        village_line) one for every N_c too, "const" (history const_line) a
        constant size with the line's expected diversity (line_const_size),
        one population, so the one-population statistics only."""
        if self.history == "ixworth":
            out = dataclasses.replace(self, neutral=True, two_ns=0.0, start_freq=0.0,
                                      end_freq=1.0, age=0, drift=False, local=False, case="")
            if history in (None, "ixworth"):
                return out
            if history == "village":
                return dataclasses.replace(out, history="village_line", ne=VILLAGE_NOW,
                                           theta=4 * VILLAGE_NOW * MU_CHICKEN, q=0, mu_scale=1.0)
            if history == "const":
                ne = round(IX_PI / (4 * MU_CHICKEN))
                return dataclasses.replace(out, history="const_line", ne=ne, theta=4 * ne * MU_CHICKEN,
                                           q=0, mu_scale=1.0)
            if history == "line":
                # A line of IX_LINE_NULL over this region: k so that the
                # lengths agree (the scores use the sweep cell's site).
                n_c, t_c = IX_LINE_NULL
                ln = line(self.r_mu, n_c, t_c, 0.0, self.n_hap).null()
                ln = dataclasses.replace(ln, k=self.length / ln.reach)
                assert ln.length == self.length, (ln.length, self.length)
                return ln
            raise ValueError(f"the flock has no misspecified null {history!r}")
        if self.history == "line":
            out = dataclasses.replace(self, neutral=True, two_ns=0.0, start_freq=0.0,
                                      end_freq=1.0, age=0, drift=False, local=False)
            if history in (None, "line"):
                return out
            if history == "village":
                return dataclasses.replace(out, history="village_line", ne=VILLAGE_NOW,
                                           theta=4 * VILLAGE_NOW * MU_CHICKEN, q=0)
            if history == "const":
                ne = line_const_size(self.ne, self.t_line)
                return dataclasses.replace(out, history="const_line", ne=ne,
                                           theta=4 * ne * MU_CHICKEN, q=0)
            raise ValueError(f"a line has no misspecified null {history!r}")
        slim = bool(self.q and self.t_intro)
        return dataclasses.replace(self, neutral=True, start_freq=0.0, end_freq=1.0, age=0,
                                   local=False, history=history or self.history, q=SLIM_Q if slim else 0,
                                   t_intro=NULL_INTRO if slim else 0)

    def seeds(self, rep: int) -> tuple[int, int]:
        ss = np.random.SeedSequence([zlib.crc32(self.seed_name.encode()), rep])
        a, m = ss.generate_state(2)
        return int(a) or 1, int(m) or 1


def line_const_size(n_c: int, t_c: int) -> int:
    """The constant size whose diversity is a line's expected one: DOM's,
    less 1 / (2N) per generation through the breed and the line (drift
    only; mutation adds ~2 mu per generation, negligible here)."""
    pi = PI_DOM * (1 - 1 / (2 * BREED_N)) ** BREED_T * (1 - 1 / (2 * n_c)) ** t_c
    return round(pi / (4 * MU_CHICKEN))


def chicken(r_mu: float, two_ns: float, n_hap: int, history: str = "village", **kw) -> Cell:
    """A cell of the village profile: present size, mu 1.91e-9, k 10."""
    return Cell(ne=VILLAGE_NOW, theta=4 * VILLAGE_NOW * MU_CHICKEN, r_mu=r_mu, two_ns=two_ns,
                k=10, n_hap=n_hap, history=history, **kw)


def line(r_mu: float, n_c: int, t_c: int, s: float, n_hap: int, **kw) -> Cell:
    """A cell of the commercial-line profile: the line's size n_c and age
    t_c, s (msprime's, homozygote), mu 1.91e-9, k 10, SLiM unscaled, SMC'
    in the recapitation (grid recapcheck: no difference to Hudson's null).
    k is the smallest integer from 10 that keeps one reach about the site
    LINE_EDGE from the region's edges."""
    reach = 1 / (MU_CHICKEN * r_mu * t_c)
    kw = {"recap": "smc", "k": max(10, math.ceil(2 * (1 + LINE_EDGE / reach)))} | kw
    return Cell(ne=n_c, theta=4 * n_c * MU_CHICKEN, r_mu=r_mu, two_ns=2 * n_c * s,
                n_hap=n_hap, history="line", q=1, t_line=t_c, **kw)


def ixworth(r_mu: float, case: str, s: float, **kw) -> Cell:
    """A cell of the flock's history: the Bonn flock's size, mu 1.91e-9
    (mutations at IX_C x mu), the region as a line's of t_line IX_T_SPLIT, SLiM
    unscaled, SMC' in the recapitation, the 49 birds."""
    reach = 1 / (MU_CHICKEN * r_mu * IX_T_SPLIT)
    if case == "bonn":
        kw = {"start_freq": IX_F0, "drift": True} | kw
    kw = {"recap": "smc", "k": max(10, math.ceil(2 * (1 + LINE_EDGE / reach))), "n_hap": IX_N,
          "mu_scale": IX_C} | kw
    return Cell(ne=IX_N2, theta=4 * IX_N2 * MU_CHICKEN, r_mu=r_mu, two_ns=2 * IX_N2 * s,
                history="ixworth", q=1, t_line=IX_T_SPLIT, case=case, **kw)


# --- histories -------------------------------------------------------------


def lineage_epochs(graph, deme: str) -> list[tuple[float, float]]:
    """(end_time, size) of every epoch from `deme` back through its single
    ancestors, youngest first; constant sizes only."""
    out = []
    d = graph[deme]
    while True:
        for e in d.epochs:
            if e.start_size != e.end_size:
                raise ValueError(f"{d.name}: size changes within an epoch")
            out.append((e.end_time, e.start_size))
        if not d.ancestors:
            break
        if len(d.ancestors) != 1:
            raise ValueError(f"{d.name}: more than one ancestor")
        d = graph[d.ancestors[0]]
    return sorted(out)


@functools.cache
def _graph():
    import demes

    return demes.load(DEMES)


def demography(c: Cell):
    """msprime Demography of a cell's history, its sampled population "pop"
    (village_gf: "DOM")."""
    import msprime

    if c.history in ("const", "const400k"):
        dem = msprime.Demography()
        dem.add_population(name="pop", initial_size=c.ne if c.history == "const" else 400_000)
        return dem
    if c.history == "village":
        ep = lineage_epochs(_graph(), "DOM")
        assert ep[0] == (0, VILLAGE_NOW) and ep[1][0] == LAST_EPOCH, ep[:2]
        dem = msprime.Demography()
        dem.add_population(name="pop", initial_size=ep[0][1])
        for t, size in ep[1:]:
            dem.add_population_parameters_change(time=t, initial_size=size, population="pop")
        return dem
    if c.history == "village_gf":
        return msprime.Demography.from_demes(_graph())
    raise ValueError(f"unknown history {c.history!r}")


def sampled(c: Cell) -> str:
    return "DOM" if c.history == "village_gf" else "pop"


def duration(c: Cell) -> float:
    """Nominal duration in generations: the logistic at rate s. msprime's
    sweeps (rate s/2, conditioned on fixation) run 1.2-1.9 times this
    (DURATION_MARGIN's measurements are against it)."""
    n2 = 2 * c.ne
    p0 = c.start_freq or 1 / n2
    p1 = 1 - 1 / n2 if c.end_freq == 1 else c.end_freq
    return (math.log(p1 / (1 - p1)) - math.log(p0 / (1 - p0))) / c.s


def fits(c: Cell) -> bool:
    """A sweep of a size history ends, aged, within its constant last epoch."""
    if c.history == "ixworth":
        # SLiM unscaled from the breed's founding, the panel in Bonn.
        return (c.q == 1 and c.t_line > 0 and c.t_intro == 0 and c.end_freq == 1 and c.age == 0
                and not c.local and not c.nested and c.recap in ("", "smc")
                and (c.case == "" if c.neutral else c.case in IX_CASES)
                and c.drift == (c.case == "bonn") and c.n_hap <= 2 * IX_N2C)
    if c.history in ("village_line", "const_line"):
        # msprime, neutral; recap is the model of the whole simulation.
        return (c.neutral and c.q == 0 and c.t_line > 0 and c.t_intro == 0 and not c.local
                and c.recap in ("", "smc"))
    if (c.recap or c.drift) and c.history != "line":
        return False  # the recapitation model and drift are the line's only
    if c.drift and not c.start_freq:
        return False  # drift needs standing variation
    if c.local and (c.history != "village_xp" or c.neutral):
        return False  # selection in one of two populations
    if c.nested and c.history != "line":
        return False  # nested panels: a line's
    if c.history == "line":
        # SLiM unscaled from the breed's founding; the line holds the panel.
        return (c.q == 1 and c.t_line > 0 and c.t_intro == 0 and c.end_freq == 1
                and c.age == 0 and c.n_hap <= 2 * c.ne)
    if c.history == "village_xp":
        return bool(c.q and 0 < c.t_intro <= SPLIT)  # SLiM, present mode, after the split
    if c.q and c.history != "village":
        return False  # SLiM: the village lineage only
    if c.q and c.t_intro:
        return c.end_freq == 1 and c.age == 0  # the present ends the run
    if c.neutral or c.history == "const":
        return True
    if c.history != "village":
        return False  # const400k and village_gf are nulls only
    return c.age + DURATION_MARGIN * duration(c) < LAST_EPOCH


# --- simulation --------------------------------------------------------------


# msprime steps a sweep in increments of dt (coalescent units) and handles
# about one event per step. Its docstring's 1/(40N) is too coarse when the
# region's rho is large: at rho 43k, 200 haplotypes, dt 1e-6 lost 45% of
# sweeps outright and 2.5e-7 exaggerated the footprint; 2.5e-8, 1e-8 and
# 2.5e-9 agree (bench/results/e27/dt*.jsonl, 2026-12-08). So dt keeps
# n_hap * rho * dt at DT_EVENTS or less.
DT_EVENTS = 0.05


def sweep_dt(c: Cell) -> float:
    return min(1 / (40 * c.ne), DT_EVENTS / (c.n_hap * c.rho))


def models(c: Cell) -> list | None:
    """msprime's model list, backwards in time: the time since the sweep
    ended, the sweep, then the standard coalescent."""
    import msprime

    if c.neutral:
        return None
    n2 = 2 * c.ne
    out = []
    if c.age:
        out.append(msprime.StandardCoalescent(duration=c.age))
    out.append(msprime.SweepGenicSelection(
        position=c.site, start_frequency=c.start_freq or 1 / n2,
        end_frequency=1 - 1 / n2 if c.end_freq == 1 else c.end_freq, s=c.s, dt=sweep_dt(c)))
    out.append(msprime.StandardCoalescent())
    return out


def simulate(c: Cell, rep: int):
    if not fits(c):
        raise ValueError(f"{c.name}: the sweep does not fit its history")
    if c.q:
        return simulate_slim(c, rep)[0]
    import msprime

    seed_a, seed_m = c.seeds(rep)
    if c.history == "village_line":
        return simulate_village_line(c, seed_a, seed_m)
    if c.history == "const_line":
        ts = msprime.sim_ancestry(samples=c.n_hap // 2, ploidy=2, population_size=c.ne,
                                  sequence_length=c.length, recombination_rate=c.r,
                                  random_seed=seed_a, model=msprime.SMCK(1) if c.recap == "smc" else None)
        return msprime.sim_mutations(ts, rate=c.mu, random_seed=seed_m,
                                     model=msprime.BinaryMutationModel())
    kw = {}
    m = models(c)
    if m is not None:
        kw["model"] = m
    if c.history == "const":
        # The pilot's path, unchanged (its replicates stay reproducible).
        kw["population_size"] = c.ne
        samples = c.n_hap // 2
    else:
        kw["demography"] = demography(c)
        samples = {sampled(c): c.n_hap // 2}
    ts = msprime.sim_ancestry(samples=samples, ploidy=2, sequence_length=c.length,
                              recombination_rate=c.r, random_seed=seed_a, **kw)
    return msprime.sim_mutations(ts, rate=c.mu, random_seed=seed_m,
                                 model=msprime.BinaryMutationModel())


SLIM_SCRIPT = pathlib.Path(__file__).resolve().parent / "e27.slim"
IX_SCRIPT = pathlib.Path(__file__).resolve().parent / "e27_ixworth.slim"
# E27_MAP_DIR: another set of the same stretches (chicken_map.py pyrho).
MAP_DIR = pathlib.Path(__import__("os").environ.get("E27_MAP_DIR") or
                       pathlib.Path(__file__).resolve().parents[3] / "data" / "maps" / "elferink2010" / "stretches")


def map_file(c: "Cell") -> pathlib.Path:
    return MAP_DIR / f"{c.map_name}.txt"


def rate_map(c: "Cell"):
    """The cell's map as an msprime RateMap (map_name), else its uniform r."""
    if not c.map_name:
        return c.r
    import msprime

    ends, rates = zip(*((int(e), float(r)) for e, r in
                        (ln.split() for ln in map_file(c).read_text().splitlines())))
    if ends[-1] != c.length - 1:
        raise ValueError(f"{map_file(c)}: ends at {ends[-1]}, the cell's length is {c.length}")
    return msprime.RateMap(position=[0, *(e + 1 for e in ends)], rate=list(rates))


def slim_args(c: Cell) -> dict:
    """e27.slim's constants for a SLiM cell (rescaled by q)."""
    if c.history == "ixworth":
        s_tick, x_tick = IX_T - IX_T_SPLIT + 1, IX_T - IX_T_X + 1
        # (INTRO, INTRO_POP, SEL_POP, SEL_FROM); a neutral run arises nothing.
        intro, intro_pop, sel_pop, sel_from = {
            "": (1, 0, -1, 1),
            "strain": (s_tick, 1, 1, s_tick),
            "breed": (1, 0, -1, 1),
            # the Bonn founders' generation is selected too (x_tick - 1)
            "bonn": (1, 0, -1, x_tick - 1)}[c.case]
        return {"SEL": 0.0 if c.neutral else c.s, "F0": c.start_freq, "L": c.length, "SITE": c.site,
                "R": c.r, "TOTAL": IX_T, "NB": IX_NB, "NS": IX_NS, "N2": IX_N2, "N2C": IX_N2C, "T_SPLIT": IX_T_SPLIT,
                "T_X": IX_T_X, "SEL_POP": sel_pop, "INTRO": intro, "INTRO_POP": intro_pop,
                "SEL_FROM": sel_from} | ({"MAPFILE": str(map_file(c))} if c.map_name else {})
    q = c.q
    ep = lineage_epochs(_graph(), "DOM")  # (end_time, size), youngest first
    a = {"SEL": 0.0 if c.neutral else c.s * q, "F0": c.start_freq, "L": c.length,
         "SITE": c.site, "R": c.r * q, "CT": [], "CN": [], "INTRO": 1, "SEL_FROM": 1,
         "N1": 0, "CT1": [], "CN1": [], "MT": [1], "M01": [0.0], "M10": [0.0],
         "LOCAL": int(c.local)}
    if c.history == "line":
        # Tick 1's offspring are the breed's first generation; from tick
        # BREED_T + 1 on the line's, the allele arising in the first of them.
        total = BREED_T + c.t_line
        # A drifting allele arises in the breed's founders (tick 1).
        return a | {"MODE": "present", "TOTAL": total, "END_FREQ": 1.0, "AGE": 0, "MAXT": total,
                    "N0": BREED_N, "CT": [BREED_T + 1], "CN": [c.ne],
                    "INTRO": 1 if c.drift else BREED_T + 1, "SEL_FROM": BREED_T + 1}
    if c.history == "village_xp":
        total = round(c.t_intro / q)
        ggs = lineage_epochs(_graph(), "GGS")
        a["N1"] = round(size_at(ggs, c.t_intro - 0.5) / q)
        for i in range(1, len(ggs)):
            if ggs[i][0] < c.t_intro:
                a["CT1"].append(total - round(ggs[i][0] / q) + 1)
                a["CN1"].append(round(ggs[i - 1][1] / q))
        m01, m10 = migration_at(c.t_intro - 0.5)
        a |= {"M01": [m01 * q], "M10": [m10 * q]}
        for t in migration_times():
            if t < c.t_intro:
                m01, m10 = migration_at(t - 0.5)
                a["MT"].append(total - round(t / q) + 1)
                a["M01"].append(m01 * q)
                a["M10"].append(m10 * q)
    if c.t_intro:
        total = round(c.t_intro / q)
        a |= {"MODE": "present", "TOTAL": total, "END_FREQ": 1.0, "AGE": 0, "MAXT": total,
              "N0": round(size_at(ep, c.t_intro - 0.5) / q)}
        # Forward past an epoch's end_time, the next younger size applies; an
        # origin at an end_time starts in the younger epoch (hence - 0.5:
        # the size of the first generation simulated, as for migration).
        for i in range(1, len(ep)):
            t = ep[i][0]
            if t < c.t_intro:
                a["CT"].append(total - round(t / q) + 1)
                a["CN"].append(round(ep[i - 1][1] / q))
    else:
        if c.neutral:
            raise ValueError(f"{c.name}: freq mode needs a sweep")
        a |= {"MODE": "freq", "TOTAL": 0, "END_FREQ": c.end_freq, "AGE": round(c.age / q),
              "MAXT": (LAST_EPOCH - c.age) // q, "N0": round(ep[0][1] / q)}
    return a


def size_at(ep: list[tuple[float, float]], t: float) -> float:
    return [size for end, size in ep if end <= t][-1]


def migration_at(t: float) -> tuple[float, float]:
    """Forward migration rates t generations ago: (fraction of DOM's
    parents from GGS, of GGS's from DOM)."""
    m = {}
    for mg in _graph().migrations:
        if mg.end_time <= t < mg.start_time:
            m[(mg.source, mg.dest)] = mg.rate
    return m.get(("GGS", "DOM"), 0.0), m.get(("DOM", "GGS"), 0.0)


def migration_times() -> list[float]:
    """Times at which a migration rate changes (0 excluded)."""
    return sorted({t for mg in _graph().migrations for t in (mg.start_time, mg.end_time) if t > 0})


def xp_demography(ts, q: int):
    """The older history of a two-population SLiM run (p0 DOM, p1 GGS) at
    scale q: sizes and migration from the root's time back to the split,
    then ANC. msprime's migration is backwards: a DOM lineage moves to GGS
    at the forward rate of GGS parents in DOM."""
    import msprime

    dem = msprime.Demography.from_tree_sequence(ts)
    dom_ggs_history(dem, "p0", "p1", float(ts.max_root_time), q)
    dem.sort_events()
    return dem


def dom_ggs_history(dem, dom: str, ggs: str, top: float, q: int) -> None:
    """Adds DOM's and GGS's history from time `top` on (scale q) to `dem`,
    whose populations `dom` and `ggs` stand for them: sizes, migration,
    then the split from ANC (added). msprime's migration is backwards: a
    DOM lineage moves to GGS at the forward rate of GGS parents in DOM."""
    g = _graph()
    for name, deme in ((dom, "DOM"), (ggs, "GGS")):
        lin = lineage_epochs(g, deme)
        dem[name].initial_size = size_at(lin, top * q) / q
        for t, size in lin[1:]:
            if top < t / q < SPLIT / q:
                dem.add_population_parameters_change(time=t / q, initial_size=size / q, population=name)
    m01, m10 = migration_at(top * q + 0.5)
    dem.set_migration_rate(source=dom, dest=ggs, rate=m01 * q)
    dem.set_migration_rate(source=ggs, dest=dom, rate=m10 * q)
    for t in migration_times():
        if top < t / q <= SPLIT / q:
            m01, m10 = migration_at(t + 0.5)
            dem.add_migration_rate_change(time=t / q, rate=m01 * q, source=dom, dest=ggs)
            dem.add_migration_rate_change(time=t / q, rate=m10 * q, source=ggs, dest=dom)
    anc = lineage_epochs(g, "ANC")
    dem.add_population(name="ANC", initial_size=size_at(anc, SPLIT) / q, initially_active=False)
    dem.add_population_split(time=SPLIT / q, derived=[dom, ggs], ancestral="ANC")
    for t, size in anc[1:]:
        dem.add_population_parameters_change(time=t / q, initial_size=size / q, population="ANC")


def line_demography(top: float, slim_pops: tuple[str, ...] = ("p0",)):
    """The recapitation of a line run (unscaled): SLiM's p0 holds the line
    and the breed back to their founders at `top`, which were a sample of
    DOM; DOM and GGS carry the present-day reference samples, with the
    graph's history from the present on. The flock's run has more SLiM
    populations (`slim_pops`, in table order): only p0 holds lineages at
    `top`, the others are placeholders."""
    import msprime

    dem = msprime.Demography()
    dem.add_population(name="p0", initial_size=BREED_N)
    for name in slim_pops[1:]:
        dem.add_population(name=name, initial_size=1)
    # Active from the present on: it holds samples, and the line joins it.
    dem.add_population(name="DOM", initial_size=1, initially_active=True)
    dem.add_population(name="GGS", initial_size=1)
    dom_ggs_history(dem, "DOM", "GGS", 0.0, 1)
    # Just older than the founders' nodes, so that their lineages are moved
    # (as pyslim.recapitate places its split).
    dem.add_population_split(time=float(np.nextafter(top, 2 * top)), derived=["p0"],
                             ancestral="DOM")
    dem.sort_events()
    return dem


def add_references(ts, n_hap: int = LINE_REF):
    """A line run's tables with populations DOM and GGS and n_hap sample
    nodes in each at time 0, for the recapitation to simulate. Returns the
    tables and the new nodes (DOM's, then GGS's)."""
    import pyslim
    import tskit

    t = ts.dump_tables()
    new = []
    for name in ("DOM", "GGS"):
        md = pyslim.default_slim_metadata("population") | {"name": name, "slim_id": t.populations.num_rows}
        pop = t.populations.add_row(metadata=md)
        new += [t.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, population=pop) for _ in range(n_hap)]
    return t, np.array(new, dtype=np.int32)


def slim_seeds(c: Cell, rep: int) -> tuple[int, int, int, int]:
    """Seeds of a SLiM replicate: the forward run, the recapitation, the
    sample and the mutations."""
    ss = np.random.SeedSequence([zlib.crc32(c.seed_name.encode()), rep, 27])
    return tuple(int(x % (2**31)) or 1 for x in ss.generate_state(4, np.uint64))


def forward(c: Cell, rep: int, slim: str = "slim"):
    """SLiM's run of a replicate (e27.slim) as SLiM writes it. Returns (ts,
    SLiM's FREQ, TICKS, RESTARTS and RESPONSE)."""
    import subprocess
    import tempfile

    import tskit

    a = slim_args(c)

    def lit(v):
        if isinstance(v, str):
            return f"'{v}'"
        if isinstance(v, list):
            return "c(" + ", ".join(str(x) for x in v) + ")" if v else "integer(0)"
        return repr(v)

    with tempfile.TemporaryDirectory() as d:
        out, state = pathlib.Path(d) / "out.trees", pathlib.Path(d) / "state.trees"
        cmd = [slim, "-s", str(slim_seeds(c, rep)[0])]
        for k, v in (a | {"OUT": str(out), "STATE": str(state)}).items():
            cmd += ["-d", f"{k}={lit(v)}"]
        cmd.append(str(IX_SCRIPT if c.history == "ixworth" else SLIM_SCRIPT))
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"{c.name} r{rep}: {' '.join(cmd)}\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        info = dict(line.split(" ", 1) for line in r.stdout.splitlines()
                    if line.startswith(("FREQ ", "FREQ0 ", "TICKS ", "RESTARTS ", "RESPONSE ")))
        ts = tskit.load(out)
    return ts, info


def simulate_village_line(c: Cell, seed_a: int, seed_m: int):
    """A line's misspecified null: the demes graph as it is (DOM and GGS,
    gene flow), n_hap haplotypes of DOM in the line's place, then LINE_REF
    each of DOM and GGS, as a line replicate orders them."""
    import msprime

    samples = [msprime.SampleSet((c.n_hap + LINE_REF) // 2, population="DOM", ploidy=2),
               msprime.SampleSet(LINE_REF // 2, population="GGS", ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=msprime.Demography.from_demes(_graph()),
                              sequence_length=c.length, recombination_rate=c.r, random_seed=seed_a,
                              model=msprime.SMCK(1) if c.recap == "smc" else None)
    return msprime.sim_mutations(ts, rate=c.mu, random_seed=seed_m, model=msprime.BinaryMutationModel())


def simulate_slim(c: Cell, rep: int, slim: str = "slim"):
    """A SLiM cell's replicate: the forward run (e27.slim), recapitated with
    the rest of the lineage's history at the same scale, n_hap / 2 living
    individuals, neutral mutations at mu q. Returns (ts, SLiM's FREQ, TICKS
    and RESTARTS)."""
    import warnings

    import msprime
    import pyslim

    from .. import slim as SL

    q = c.q
    _, s_recap, s_sample, s_mut = slim_seeds(c, rep)
    ts, info = forward(c, rep, slim)
    if c.history in ("line", "ixworth"):
        return recapitate_line(c, ts, s_recap, s_sample, s_mut), info
    # The older history, at the same scale: the size at the root's time,
    # then the changes before it (times from the present).
    if c.history == "village_xp":
        dem = xp_demography(ts, q)
    else:
        ep = lineage_epochs(_graph(), "DOM")
        top = float(ts.max_root_time)
        dem = msprime.Demography.from_tree_sequence(ts)
        for p in dem.populations:
            p.initial_size = size_at(ep, top * q) / q
        for t, size in ep[1:]:
            if t / q > top:
                dem.add_population_parameters_change(time=t / q, initial_size=size / q, population="p0")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", msprime.TimeUnitsMismatchWarning)
        ts = pyslim.recapitate(ts, demography=dem, recombination_rate=c.r * q, random_seed=s_recap)
    rng = np.random.default_rng(s_sample)
    alive = pyslim.individuals_alive_at(ts, 0)
    pops = (0, 1) if c.history == "village_xp" else (0,)  # DOM first, then GGS
    keep = np.concatenate([rng.choice(alive[ts.individual_populations[alive] == p], c.n_hap // 2,
                                      replace=False) for p in pops])
    ts = SL.bare_sample(ts, keep)
    ts = msprime.sim_mutations(ts, rate=c.mu * q, random_seed=s_mut,
                               model=msprime.BinaryMutationModel())
    return ts, info


def recapitate_line(c: Cell, ts, s_recap: int, s_sample: int, s_mut: int):
    """A line run's tree sequence, recapitated with DOM's and GGS's samples
    (line_demography), as n_hap haplotypes of the line, then LINE_REF each of DOM and GGS
    in that order, with neutral mutations."""
    import warnings

    import msprime
    import pyslim

    from .. import slim as SL

    if c.recap not in ("", "smc"):
        raise ValueError(f"unknown recapitation model {c.recap!r}")
    top = float(ts.max_root_time)
    slim_pops = tuple(p.metadata["name"] for p in ts.populations())
    tables, refs = add_references(ts)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", msprime.TimeUnitsMismatchWarning)
        ts = msprime.sim_ancestry(initial_state=tables, demography=line_demography(top, slim_pops),
                                  recombination_rate=rate_map(c), random_seed=s_recap,
                                  model=msprime.SMCK(1) if c.recap == "smc" else None)
    rng = np.random.default_rng(s_sample)
    alive = pyslim.individuals_alive_at(ts, 0)
    # The panel's population: the line (p0), or the Bonn flock (p5).
    line_alive = alive[ts.individual_populations[alive] == (5 if c.history == "ixworth" else 0)]
    if c.nested:
        keep = rng.permutation(line_alive)[: c.n_hap // 2]  # panel n: the first n / 2
    else:
        keep = rng.choice(line_alive, c.n_hap // 2, replace=False)
    nodes = np.concatenate([ts.individual(i).nodes for i in keep] + [refs])
    ts = SL.bare_nodes(ts, nodes)
    return msprime.sim_mutations(ts, rate=c.mu * c.mu_scale, random_seed=s_mut,
                                 model=msprime.BinaryMutationModel())


def simulate_replicate(c: Cell, rep: int):
    """A replicate's tree sequence, SLiM's info and the seconds it took."""
    t0 = time.perf_counter()
    info = {}
    if c.q:
        if not fits(c):
            raise ValueError(f"{c.name}: the sweep does not fit its history")
        ts, info = simulate_slim(c, rep)
    else:
        ts = simulate(c, rep)
    return ts, info, time.perf_counter() - t0


def line_panel(ts, n_line: int, n_hap: int):
    """A smaller panel of a nested line replicate: its first n_hap line
    haplotypes and the references, with the sites that segregate in them."""
    if n_hap == n_line:
        return ts
    sub = ts.simplify(np.r_[np.arange(n_hap), np.arange(n_line, ts.num_samples)])
    n = sub.num_samples
    fixed = [site.id for tree in sub.trees() for site in tree.sites()
             if len(site.mutations) == 1 and tree.num_samples(site.mutations[0].node) == n]
    return sub.delete_sites(fixed)


def simulated_cell(c: Cell) -> Cell:
    """The cell whose simulation a replicate of `c` scans: nested panels are
    cut from the line's largest one, so a panel's output does not depend
    on which others run with it."""
    if not c.nested:
        return c
    top = max(x for x in LINE_PANELS if x <= 2 * c.ne)
    assert c.n_hap <= top, c.name
    return dataclasses.replace(c, n_hap=top)


def run_replicate(binary: str, c: Cell, rep: int, stats=STATS) -> dict:
    top = simulated_cell(c)
    ts, info, t_sim = simulate_replicate(top, rep)
    return scan_replicate(binary, c, line_panel(ts, top.n_hap, c.n_hap), info, t_sim, stats)


def scan_replicate(binary: str, c: Cell, ts, info: dict, t_sim: float, stats=STATS,
                   flags: dict[str, list[str]] | None = None) -> dict:
    """Every statistic of `stats` on one replicate. `flags` adds options to
    the scan of a stored name, which may be <stat>@<setting> (base_stat)."""
    xp = c.history in ("village_xp", *LINE_HISTORIES)
    names = None
    if xp:
        # The sweep's population first (A: DOM, n_hap), then the references
        # (B: GGS, n_hap; a line's: B DOM and C GGS, LINE_REF each).
        groups = "ABC" if c.history in LINE_HISTORIES else "AB"
        ref = LINE_REF if c.history in LINE_HISTORIES else c.n_hap
        sizes = [c.n_hap // 2] + [ref // 2] * (len(groups) - 1)
        names = [f"{g}{i}" for g, k in zip(groups, sizes) for i in range(k)]
    vcf = R.vcf_bytes(ts, names)
    out = {"sites": ts.num_sites, "sim_seconds": t_sim,
           "freq": float(info.get("FREQ", "nan")), "freq0": float(info.get("FREQ0", "nan")),
           "restarts": int(info.get("RESTARTS", "0")),
           "ticks": int(info.get("TICKS", "0"))}
    # Segregating sites near the site: the denominator of the kept fraction
    # (a line: segregating in the line's panel; village_xp: anywhere).
    pos = ts.tables.sites.position.astype(np.int64) + 1
    near = np.abs(pos - (c.site + 1)) <= c.reach
    if c.history in LINE_REGIONS:
        g = ts.genotype_matrix(samples=np.arange(c.n_hap))
        near &= (g.min(axis=1) != g.max(axis=1))
    out["sites_near"] = int(np.sum(near))
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        extra, panel = [], {}
        if xp:
            for g in groups:
                panel[g] = pathlib.Path(d) / f"{g}.txt"
                panel[g].write_text("\n".join(x for x in names if x[0] == g) + "\n")
            extra = ["--pop", str(panel["A"])]
        for st in stats:
            # Every statistic within A; the XP ones against B, and as
            # <stat>_ggs against C.
            base = base_stat(st)
            ref = []
            if xp and R.is_xp_stat(base):
                ref = ["--ref-pop", str(panel["C" if st.endswith("_ggs") else "B"])]
            out[st] = R.one_stat(binary, base, vcf, extra + ref + (flags or {}).get(st, []), c.n_hap)
    return out


def base_stat(st: str) -> str:
    """houki's statistic behind a stored name: xpehh_ggs is xpehh against
    GGS (the line's second reference), and ihs@<setting> iHS under a
    setting (settings_axis.py)."""
    return st.partition("@")[0].removesuffix("_ggs")


def chunk_path(root: pathlib.Path, c: Cell, first: int, last: int) -> pathlib.Path:
    return root / "raw" / c.name / f"r{first:05d}-{last:05d}.npz"


def run_chunk(binary: str, cells: list[Cell], first: int, last: int, paths: list[str],
              stats=STATS) -> tuple[str, float]:
    """Replicates first..last of `cells`: one cell, or nested panels of one
    line cell, simulated once (simulated_cell)."""
    t0 = time.time()
    top = simulated_cell(cells[0])
    assert all(simulated_cell(c) == top for c in cells), [c.name for c in cells]
    rows: list[list[dict]] = [[] for _ in cells]
    for r in range(first, last):
        ts, info, t_sim = simulate_replicate(top, r)
        for c, out in zip(cells, rows):
            out.append(scan_replicate(binary, c, line_panel(ts, top.n_hap, c.n_hap), info, t_sim, stats))
    for out, path in zip(rows, paths):
        write_chunk(out, first, last, path, stats)
    return paths[0], time.time() - t0


def write_chunk(rows: list[dict], first: int, last: int, path: str, stats, extra=()) -> None:
    """`extra` names further numbers of a replicate to store, one array each."""
    a: dict[str, np.ndarray] = {
        "reps": np.arange(first, last, dtype=np.int64),
        "sites": np.array([r["sites"] for r in rows], dtype=np.int64),
        "sites_near": np.array([r["sites_near"] for r in rows], dtype=np.int64),
        "sim_seconds": np.array([r["sim_seconds"] for r in rows]),
        "freq": np.array([r["freq"] for r in rows]),
        "freq0": np.array([r["freq0"] for r in rows]),
        "restarts": np.array([r["restarts"] for r in rows], dtype=np.int64),
        "ticks": np.array([r["ticks"] for r in rows], dtype=np.int64),
    } | {k: np.array([r[k] for r in rows]) for k in extra}
    for st in stats:
        per = [r[st] for r in rows]
        a[f"{st}.offsets"] = np.concatenate([[0], np.cumsum([len(p["pos"]) for p in per])]).astype(np.int64)
        for col in R.ROW_ARRAYS:
            if col in per[0]:
                a[f"{st}.{col}"] = np.concatenate([p[col] for p in per]).astype(R.DTYPES[col])
        a[f"{st}.seconds"] = np.array([p["seconds"] for p in per])
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez(tmp, **a)
    os.replace(tmp, p)


def load(root: pathlib.Path, c: Cell) -> dict:
    paths = sorted((root / "raw" / c.name).glob("r*.npz"))
    if not paths:
        raise FileNotFoundError(c.name)
    chunks = [R.load_chunk(p) for p in paths]
    out: dict = {k: np.concatenate([ch[k] for ch in chunks])
                 for k in ("reps", "sites", "sites_near", "sim_seconds", "freq", "freq0", "restarts",
                           "ticks")
                 if k in chunks[0]}
    stats = [k[:-len(".offsets")] for k in chunks[0] if k.endswith(".offsets")]
    for st in stats:
        lens = np.concatenate([np.diff(ch[f"{st}.offsets"]) for ch in chunks])
        d = {"offsets": np.concatenate([[0], np.cumsum(lens)])}
        for col in (*R.ROW_ARRAYS, "seconds"):
            if f"{st}.{col}" in chunks[0]:
                d[col] = np.concatenate([ch[f"{st}.{col}"] for ch in chunks])
        out[st] = d
    return out


# --- grids -------------------------------------------------------------------

PILOT_K = (10, 20, 40)


def pilot_cells() -> list[Cell]:
    cells = []
    for two_ns in (1_000, 10_000):
        for r_mu in (3, 10):
            for k in PILOT_K:
                c = Cell(ne=100_000, theta=0.005, r_mu=r_mu, two_ns=two_ns, k=k)
                cells += [c, c.null()]
    return cells


def village_sweeps(r_mu: float, two_ns: float, n_hap: int) -> list[Cell]:
    """Recent local adaptation in DOM's present epoch (msprime). Weaker
    selection (2Ns < 3,000) takes too long for the epoch: SLiM's."""
    base = chicken(r_mu, two_ns, n_hap)
    out = [base,
           dataclasses.replace(base, end_freq=0.5),
           dataclasses.replace(base, end_freq=0.8),
           dataclasses.replace(base, start_freq=0.01),
           dataclasses.replace(base, start_freq=0.05)]
    if two_ns >= 6_000:
        out.append(dataclasses.replace(base, age=3_000))
    return out


VILLAGE_2NS = (3_000, 6_000)
VILLAGE_N = (100, 200)
NULL_HISTORIES = ("village", "const400k", "village_gf")


def village_cells() -> list[Cell]:
    """Every sweep cell, then per (r, 2Ns, n) the village null and the two
    misspecified nulls."""
    cells = []
    for r_mu in R_CLASSES:
        for two_ns in VILLAGE_2NS:
            for n in VILLAGE_N:
                sw = village_sweeps(r_mu, two_ns, n)
                cells += sw + [sw[0].null(h) for h in NULL_HISTORIES]
    return cells


SLIMCHECK_Q = (1, 5, 10, 25, 50)  # q 1: unscaled, ~10 min per replicate


def slimcheck_cells() -> list[Cell]:
    """SLiM's rescaling against msprime (research.md 3.35, Table 75):
    the village hard complete sweeps at r/mu 11, n 200, in SLiM at each q,
    beside msprime's sweep and null (the village grid's cells; link their raw
    dirs)."""
    cells = []
    for two_ns in VILLAGE_2NS:
        base = chicken(11, two_ns, 200)
        cells += [base, base.null()] + [dataclasses.replace(base, q=q) for q in SLIMCHECK_Q]
    return cells


# Present-mode SLiM grids: 2Ns (at DOM's present size) and the origins, in
# generations ago. An established allele follows logit p = s t / 2 -
# ln(2 N s) (N at the origin), so the origins of a 2Ns span outcomes from a
# partial sweep to one that fixed thousands of generations ago; the final
# frequencies measured are in research.md 3.35, Table 67.
# One population (DOM's lineage, no gene flow, as the msprime village cells):
# selection too weak for msprime's cells (the sweep outlasts the last
# epoch), and origins in the 51,687 epoch after domestication.
VILLAGE_SLIM = {500: (6_990, 9_000, 12_000),
                1_000: (3_000, 5_000, 6_990, 9_000, 12_000),
                2_000: (3_000, 5_000, 6_990, 9_000, 12_000),
                3_000: (9_000, 12_000),
                6_000: (9_000, 12_000)}
# DOM against GGS: origins after the split (12,377).
VILLAGE_XP = {1_000: (3_000, 6_990, 12_000),
              3_000: (1_500, 3_000, 6_990, 12_000),
              6_000: (1_500, 3_000, 6_990, 12_000)}
# The rescaling again where selection is weak (grid qcheck): one cell of
# village_slim, whose final frequency is the most sensitive to timing (mean
# 0.59), at other q. Unscaled, a replicate takes ~25 minutes (q 5: 1; q 10:
# 10 s). Link the cell's and its null's raw dirs from village_slim's root.
QCHECK = (1_000, 5_000, (1, 5))  # 2Ns, origin, q beside SLIM_Q (r/mu 11, n 200)


def present_cells(history: str, grid: dict[int, tuple[int, ...]], **kw) -> list[Cell]:
    """Per (r, 2Ns, n): the sweeps of every origin, then their shared null."""
    cells = []
    for r_mu in R_CLASSES:
        for two_ns, origins in grid.items():
            for n in VILLAGE_N:
                base = chicken(r_mu, two_ns, n, history=history, q=SLIM_Q, **kw)
                sw = [dataclasses.replace(base, t_intro=t) for t in origins]
                cells += sw + [sw[0].null()]
    return cells


def village_slim_cells() -> list[Cell]:
    return present_cells("village", VILLAGE_SLIM)


def qcheck_cells() -> list[Cell]:
    two_ns, t, qs = QCHECK
    base = chicken(R_CLASSES[0], two_ns, VILLAGE_N[-1], q=SLIM_Q, t_intro=t)
    return [base, base.null()] + [dataclasses.replace(base, q=q) for q in qs]


def village_xp_cells() -> list[Cell]:
    """DOM's sweep, neutral in GGS."""
    return present_cells("village_xp", VILLAGE_XP, local=True)


def village_xp_shared_cells() -> list[Cell]:
    """The first village_xp run: the allele selected in both populations.
    The same nulls and forward-run seeds as village_xp."""
    return present_cells("village_xp", VILLAGE_XP)


# Hudson against SMC' in the line's recapitation (grid recapcheck): line
# nulls, r/mu 11, n 100, as (N_c, t_line, k) where Hudson is affordable (rho
# in DOM 4 N_DOM k / t_line ~ 24k: ~4 minutes per replicate) and the EHH
# statistics keep loci (N_c 50 keeps none for iHS, iHH12, Rsb).
RECAPCHECK = ((1_000, 50, 2), (1_000, 100, 4), (200, 100, 4))


def recapcheck_cells() -> list[Cell]:
    cells = []
    for n_c, t_c, k in RECAPCHECK:
        base = dataclasses.replace(line(R_CLASSES[0], n_c, t_c, 0.0, 100, recap="").null(), k=k)
        cells += [base, dataclasses.replace(base, recap="smc")]
    return cells


# The line's k pilot (grid linepilot): the length rule's k against twice it,
# t_line 50, n 100, a drifting standing sweep (f0 0.05, s 0.2) and its null,
# at r/mu and N_c of both ends.
LINEPILOT = ((11, 1_000), (11, 50), (52, 1_000), (52, 50))


def linepilot_cells() -> list[Cell]:
    cells = []
    for r_mu, n_c in LINEPILOT:
        base = line(r_mu, n_c, 50, 0.2, 100, start_freq=0.05, drift=True)
        for k in (base.k, 2 * base.k):
            sw = dataclasses.replace(base, k=k)
            cells += [sw, sw.null()]
    return cells


# The commercial line (research.md 3.35): the line's size and age, r, nested
# panels of 100 / 200 / 400 haplotypes where the line holds them; per (N_c,
# t_c, r, panel) a standing variant drifting through the breed from one start
# frequency (f0 barely sets the frequency at the founding), hard sweeps from
# one copy at the founding, both at three s, and the null; the placed standing
# variant (copies put on the line's first generation) at N_c 200 as the small
# comparison.
LINE_NC = (50, 200, 1_000)
LINE_TC = (50, 100)
LINE_S = (0.02, 0.05, 0.2)
LINE_F0 = 0.05
LINE_PANELS = (100, 200, 400)
LINE_PLACED_NC = 200


def line_cells() -> list[Cell]:
    cells = []
    for r_mu in R_CLASSES:
        for t_c in LINE_TC:
            for n_c in LINE_NC:
                for n in (x for x in LINE_PANELS if x <= 2 * n_c):
                    mk = functools.partial(line, r_mu, n_c, t_c, n_hap=n, nested=True)
                    sw = [mk(s, start_freq=LINE_F0, drift=True) for s in LINE_S]
                    sw += [mk(s) for s in LINE_S]
                    if n_c == LINE_PLACED_NC:
                        sw += [mk(s, start_freq=LINE_F0) for s in LINE_S]
                    cells += sw + [sw[0].null()]
    return cells


def line_village_cells() -> list[Cell]:
    """The line's misspecified nulls (grid line_village): one per region
    (r, t_c) and panel, shared by every N_c. Run into their own root; the
    line grid's evaluation adds their rows where their raw dirs sit in its
    root (link them)."""
    return [line(r_mu, LINE_NC[-1], t_c, 0.0, n, nested=True).null("village")
            for r_mu in R_CLASSES for t_c in LINE_TC for n in LINE_PANELS]


def line_const_cells() -> list[Cell]:
    """The line's constant-size nulls (grid line_const): one per (N_c, t_c,
    r) and panel, as line_village's: own root, link into the line's."""
    return [line(r_mu, n_c, t_c, 0.0, n, nested=True).null("const")
            for r_mu in R_CLASSES for t_c in LINE_TC for n_c in LINE_NC
            for n in LINE_PANELS if n <= 2 * n_c]


# The flock's grid (research.md 3.36), all three cases: s per case, two r
# classes, per r the null and three misspecified nulls.
IX_S = {"strain": (0.05, 0.2, 0.5), "breed": (0.05, 0.2, 0.5), "bonn": (0.5, 1.0)}
IX_R = (R_CLASSES[0], R_CLASSES[-1])


def ixworth_cells() -> list[Cell]:
    cells = []
    for r_mu in IX_R:
        sw = [ixworth(r_mu, case, s) for case, ss in IX_S.items() for s in ss]
        cells += sw + [sw[0].null()] + [sw[0].null(h) for h in IX_MISNULLS]
    return cells


def ixworth_pilot_cells() -> list[Cell]:
    """One sweep per case at the largest s, r/mu 11, and every null."""
    r_mu = IX_R[0]
    sw = [ixworth(r_mu, case, max(ss)) for case, ss in IX_S.items()]
    return sw + [sw[0].null()] + [sw[0].null(h) for h in IX_MISNULLS]


GRIDS = {"pilot": (pilot_cells, PILOT_STATS), "village": (village_cells, STATS),
         "slimcheck": (slimcheck_cells, STATS), "village_slim": (village_slim_cells, STATS),
         "village_xp": (village_xp_cells, XP_STATS + STATS),
         "village_xp_shared": (village_xp_shared_cells, XP_STATS + STATS), "qcheck": (qcheck_cells, STATS),
         "recapcheck": (recapcheck_cells, LINE_STATS), "linepilot": (linepilot_cells, LINE_STATS),
         "line": (line_cells, LINE_STATS), "line_village": (line_village_cells, LINE_STATS),
         "line_const": (line_const_cells, STATS),
         "ixworth": (ixworth_cells, LINE_STATS), "ixworth_pilot": (ixworth_pilot_cells, LINE_STATS)}


def cell_stats(c: Cell, stats) -> tuple:
    """The statistics a cell can run: a constant-size null has no
    reference panel, so the one-population ones only."""
    return tuple(st for st in stats if st in STATS) if c.history == "const_line" else stats


def run(root: pathlib.Path, binary: str, jobs: int, reps: int, grid: str = "pilot",
        chunk: int = 5) -> None:
    make, stats = GRIDS[grid]
    cells = make()
    todo = [(c, f, min(f + chunk, reps)) for c in cells for f in range(0, reps, chunk)]
    # Most expensive first (rho^2), so the tail is short.
    todo.sort(key=lambda t: -t[0].rho)
    todo = [t for t in todo if not chunk_path(root, *t).exists()]
    # Nested panels of a cell share a simulation: one task per chunk.
    tasks: dict = {}
    for c, f, l in todo:
        key = (dataclasses.replace(c, n_hap=0) if c.nested else c, f, l)
        tasks.setdefault(key, []).append(c)
    root.mkdir(parents=True, exist_ok=True)
    (root / "manifest.json").write_text(json.dumps({
        "binary": binary, "reps": reps, "chunk": chunk, "grid": grid, "stats": stats,
        "cells": [dataclasses.asdict(c) | {"name": c.name, "length": c.length, "rho": c.rho,
                                           "reach": c.reach, "s": c.s, "mu": c.mu, "r": c.r}
                  for c in cells]}, indent=1))
    print(f"{len(todo)} chunks, {len(tasks)} simulations", flush=True)
    with ProcessPoolExecutor(jobs) as ex:
        futs = [ex.submit(run_chunk, binary, cs, f, l, [str(chunk_path(root, c, f, l)) for c in cs],
                          cell_stats(cs[0], stats))
                for (_, f, l), cs in tasks.items()]
        for i, fut in enumerate(as_completed(futs), 1):
            path, sec = fut.result()
            print(f"{i}/{len(tasks)} {pathlib.Path(path).parent.name} {sec:.0f}s", flush=True)
    print("DONE", flush=True)


# --- evaluation --------------------------------------------------------------


def scores(c: Cell, d: dict, x: np.ndarray, windowed: bool = False) -> dict:
    """Per replicate: the largest signal within h reaches of the site, the
    top locus's distance in reaches, and loci kept within one reach. A
    window (H12) counts where it overlaps, and sits at its centre."""
    off, pos = d["offsets"], d["pos"].astype(np.int64)
    end = d["end"].astype(np.int64) if windowed else pos
    centre = (pos + end) / 2
    site = c.site + 1
    n = len(off) - 1
    out = {f"max@{m:g}": np.zeros(n) for m in REACH_MULTS}
    out["dist"] = np.full(n, np.nan)
    out["kept_near"] = np.zeros(n)
    for i in range(n):
        sl = slice(off[i], off[i + 1])
        p, e, ctr, v = pos[sl], end[sl], centre[sl], x[sl]
        out["kept_near"][i] = (np.abs(ctr - site) <= c.reach).sum()
        good = ~np.isnan(v)
        p, e, ctr, v = p[good], e[good], ctr[good], v[good]
        if len(v) == 0:
            continue
        out["dist"][i] = abs(ctr[np.argmax(v)] - site) / c.reach
        for m in REACH_MULTS:
            sel = (e >= site - m * c.reach) & (p <= site + m * c.reach)
            if sel.any():
                out[f"max@{m:g}"][i] = v[sel].max()
    return out


def signal(st: str, null_d: dict, d: dict, n_hap: int) -> np.ndarray:
    """|z| (iHH12: z) with bins from the null; H12 as it is."""
    st = base_stat(st)
    if st in R.WINDOWED:
        return d["score"].astype(np.float64)
    bins = M.Bins(M.freq(null_d, n_hap), null_d["score"], st in M.FREQ_BINNED)
    z = bins.normalise(M.freq(d, n_hap), d["score"])
    return z if st in M.ONE_SIDED else np.abs(z)


# Final frequency of the allele, [lo, hi); the last bin is fixed.
FREQ_BINS = ((0.0, 0.2), (0.2, 0.5), (0.5, 0.8), (0.8, 1.0), (1.0, 2.0))


def power_row(c: Cell, st: str, null: dict, sw: dict, ref: dict | None = None,
              outcome: np.ndarray | None = None) -> dict:
    """Power of `sw` at 1% FPR against `null`. With `ref` (the true null),
    normalisation and threshold come from `null` and the row adds the
    actual FPR of `ref`'s replicates: what a misspecified null costs. With
    `outcome` (the allele's final frequency per replicate), the row adds
    the power within each of FREQ_BINS that has replicates."""
    win = base_stat(st) in R.WINDOWED
    zs = {"null": scores(c, null[st], signal(st, null[st], null[st], c.n_hap), win),
          "sweep": scores(c, sw[st], signal(st, null[st], sw[st], c.n_hap), win)}
    if ref is not None:
        zs["ref"] = scores(c, ref[st], signal(st, null[st], ref[st], c.n_hap), win)
    row = {"n": len(zs["sweep"]["dist"]), "n_null": len(zs["null"]["dist"]),
           "kept_near": float(np.sum(zs["sweep"]["kept_near"]) / max(1, np.sum(sw["sites_near"]))),
           "kept_near_null": float(np.sum(zs["null"]["kept_near"]) / max(1, np.sum(null["sites_near"]))),
           "median_dist_reach": float(np.nanmedian(zs["sweep"]["dist"]))}
    for m in REACH_MULTS:
        key = f"max@{m:g}"
        thr = float(np.quantile(zs["null"][key], 1 - FPR))
        kk = int((zs["sweep"][key] > thr).sum())
        lo, hi = M.wilson(kk, len(zs["sweep"][key]))
        row[f"thr@{m:g}"] = thr
        row[f"power@{m:g}"] = kk / len(zs["sweep"][key])
        row[f"ci@{m:g}"] = (round(lo, 3), round(hi, 3))
        if ref is not None:
            row[f"fpr@{m:g}"] = float((zs["ref"][key] > thr).mean())
        if outcome is not None:
            for lo, hi in FREQ_BINS:
                sel = (outcome >= lo) & (outcome < hi)
                if sel.any():
                    label = "fixed" if lo == 1 else f"{lo:g}-{hi:g}"
                    b = row.setdefault("by_freq", {}).setdefault(label, {"n": int(sel.sum())})
                    b[f"power@{m:g}"] = float((zs["sweep"][key][sel] > thr).mean())
    return row


def recap_rows(root: pathlib.Path, stats) -> list[dict]:
    """Grid recapcheck: Hudson's replicates (the truth) against SMC'
    (the null one would simulate). Per statistic: loci per replicate, the
    thresholds of each model under its own normalisation, Hudson's FPR when
    SMC' sets normalisation and threshold, and a two-sample KS p-value of
    the region maxima (Hudson normalised by SMC')."""
    from scipy.stats import ks_2samp

    rows = []
    for c in recapcheck_cells():
        if c.recap:
            continue
        hud, smc = load(root, c), load(root, dataclasses.replace(c, recap="smc"))
        for st in stats:
            row = {"cell": c.name, "n_c": c.ne, "t_line": c.t_line, "k": c.k, "stat": st,
                   "length_kb": c.length / 1000, "n": len(hud["reps"]), "n_smc": len(smc["reps"]),
                   "sim_s_hudson": float(np.median(hud["sim_seconds"])),
                   "sim_s_smc": float(np.median(smc["sim_seconds"]))}
            for name, d in (("hudson", hud), ("smc", smc)):
                per = np.diff(d[st]["offsets"])
                row[f"loci_{name}"] = float(per.mean())
                row[f"empty_{name}"] = float(np.mean(per == 0))
            if row["loci_hudson"] == 0 or row["loci_smc"] == 0:
                rows.append(row)
                continue
            win = base_stat(st) in R.WINDOWED
            own_s = scores(c, smc[st], signal(st, smc[st], smc[st], c.n_hap), win)
            own_h = scores(c, hud[st], signal(st, hud[st], hud[st], c.n_hap), win)
            h_by_s = scores(c, hud[st], signal(st, smc[st], hud[st], c.n_hap), win)
            for m in REACH_MULTS:
                key = f"max@{m:g}"
                for fpr in (0.01, 0.05):
                    thr = float(np.quantile(own_s[key], 1 - fpr))
                    row[f"thr_smc@{m:g}/{fpr:g}"] = thr
                    row[f"thr_hudson@{m:g}/{fpr:g}"] = float(np.quantile(own_h[key], 1 - fpr))
                    row[f"fpr_hudson@{m:g}/{fpr:g}"] = float(np.mean(h_by_s[key] > thr))
                row[f"ks_p@{m:g}"] = float(ks_2samp(own_s[key], h_by_s[key]).pvalue)
            rows.append(row)
    return rows


def evaluate(root: pathlib.Path, grid: str = "pilot") -> list[dict]:
    make, stats = GRIDS[grid]
    if grid == "recapcheck":
        return recap_rows(root, stats)
    rows = []
    misnull: dict[str, dict] = {}  # a line's misspecified nulls, by name
    for c in make():
        if c.neutral:
            continue
        null, sw = load(root, c.null()), load(root, c)
        mis = {}  # the misspecified nulls present in root: history -> name
        for h in {"line": LINE_MISNULLS, "ixworth": IX_MISNULLS}.get(c.history, ()):
            name = c.null(h).name
            if name not in misnull and (root / "raw" / name).is_dir():
                misnull[name] = load(root, c.null(h))
            if name in misnull:
                mis[h] = name
        for st in stats:
            base = {"cell": c.name, "history": c.history, "kind": c.kind, "two_ns": c.two_ns,
                    "r_mu": c.r_mu, "k": c.k, "n_hap": c.n_hap, "stat": st,
                    "length_kb": c.length / 1000, "rho": round(c.rho),
                    "sim_s_sweep": float(np.median(sw["sim_seconds"])),
                    "sim_s_null": float(np.median(null["sim_seconds"])),
                    "q": c.q}
            if c.q:
                # SLiM: generations from origin to the present (ticks x q).
                gens = sw["ticks"] * c.q
                base |= {"gens_median": float(np.median(gens)),
                         "gens_q": [float(x) for x in np.quantile(gens, (0.1, 0.9))],
                         "freq_mean": float(np.mean(sw["freq"])),
                         "freq_q": [float(x) for x in np.quantile(sw["freq"], (0.1, 0.5, 0.9))],
                         "fixed": float(np.mean(sw["freq"] == 1)),
                         "restarts_mean": float(np.mean(sw["restarts"]))}
            if c.history in ("line", "ixworth") and "freq0" in sw:
                # Frequency once selection starts (the line's founding).
                base["freq0_q"] = [float(x) for x in np.quantile(sw["freq0"], (0.1, 0.5, 0.9))]
            outcome = sw["freq"] if c.t_intro or c.history in ("line", "ixworth") else None
            rows.append(base | {"null": c.history} | power_row(c, st, null, sw, outcome=outcome))
            if grid == "village":
                for h in NULL_HISTORIES[1:]:
                    rows.append(base | {"null": h}
                                | power_row(c, st, load(root, c.null(h)), sw, ref=null))
            for h, name in mis.items():
                if st in misnull[name]:  # const: the one-population statistics only
                    rows.append(base | {"null": h}
                                | power_row(c, st, misnull[name], sw, ref=null, outcome=outcome))
    return rows


def main(argv: list[str]) -> None:
    cmd = argv[0]
    if cmd == "run":
        root = pathlib.Path(argv[1])
        run(root, argv[2], int(argv[3]), int(argv[4]) if len(argv) > 4 else 200,
            argv[5] if len(argv) > 5 else "pilot")
    elif cmd == "eval":
        root = pathlib.Path(argv[1])
        rows = evaluate(root, argv[2] if len(argv) > 2 else "pilot")
        (root / "eval.json").write_text(json.dumps(rows, indent=1))
        for r in rows:
            print(json.dumps(r))
    elif cmd == "cells":
        for c in GRIDS[argv[1] if len(argv) > 1 else "pilot"][0]():
            print(f"{c.name}\tL={c.length/1e3:.0f}kb\trho={c.rho:.0f}\treach={c.reach/1e3:.1f}kb"
                  f"\tdur={0 if c.neutral else duration(c):.0f}")
    else:
        raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main(sys.argv[1:])
