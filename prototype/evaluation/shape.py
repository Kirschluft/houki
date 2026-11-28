"""A brute-force walk of the EHH curves in Python, on the simulated replicates,
for the tail term (research.md 3.12), the density design (3.13), the quantile
distances (3.16) and four exploratory scores of the curve's shape (not
reported). No houki run except the one check of iHH and
iHH12 against houki (`check`).

Per replicate: the genotype matrix of `scenarios.simulate` (with the 1 Mb
flanks), filtered as houki filters a VCF (rows at a repeated position
dropped, then MAF >= 0.05; the thinning of run.thin_vcf first when asked), so the walk sees
houki's panel. Cores: the loci within CORE_HALF of the selected site.

Per core and side, one brute-force walk outward site by site keeps the
partition L of all haplotypes by their alleles beyond the core (the core
site itself not included). From it:

    all   L's families: EHH of all haplotypes, allele-agnostic, which starts
          at 1 at the core (the decay of random pairs);
    der   L's families within the derived class (core allele 1), as iHS;
    iHS   houki's rules on (L x core allele): cutoff 0.05 with the per-allele
          freeze and the joint stop, gap scale 20 kb, max-extend 1 Mb, Mb;
    iHH12 houki's rules on (L x core allele): EHH12 integrated while EHH12
          is above the cutoff (selscan 3.1.0; until 3.0.1 the EHH of all
          haplotypes), and until every haplotype is distinct; max-gap 200 kb.

Scores per core and class (all, der), oriented so that star-like is low:

    a  log(x_0.25 / x_0.5), the mean of the two sides (neutral: log 3;
       star: log 2). x_q is linear between sites, in bp.
    b  log J at q = 0.5: the two sides' partitions at the site whose EHH is
       nearest q, J = EHH_both / (EHH_left EHH_right) (neutral 4/3, star 1).
    c  log(slope x area), the mean of the sides: slope = 0.25 / x_0.75 (the
       secant to 0.75), area = the curve's area to the cutoff with iHS's
       freeze and gap scale. Predicted, hyperbola 0.75 x ln 20 = 2.25 against
       star 0.87 x 0.95 = 0.83.
    d  1 - the share of lost pairs (z o at a split of sizes z, o) that come
       from one-haplotype splits, both sides, until the class's EHH is at the
       cutoff (star: 0).

A side whose EHH does not reach q before max-extend (or the panel's end)
leaves the score NaN; `cut_*` counts them.

The tail term (research.md 3.12): for each allele's iHS curve and
for the EHH12 curve, a line through log EHH over the last K integrated
points (K in TAIL_K, the crossing point included; x is the gap-scaled
distance the integral uses), and the area of the exponential beyond the last
point, e_last / lambda, added to the side's integral: `ihs_t<K>`,
`ihh12_t<K>`. Only a curve that stopped at the cutoff gets a tail; one that
fell to 0, was cut by max-extend or the panel's end, or has no decay to fit
gets none.

Quantile distances (research.md 3.16): per allele and side, the
distance x_q at which the allele's EHH first is at or below q (q in QUANTILES),
four ways (Q_KINDS): `lin` linear between the two sites around the
crossing and `step` at the first site at or below q, both in iHS's
gap-scaled distance; `slin` and `sites` the same counted in sites, as nSL
counts. The score is log10(x_q of allele 1 / x_q of allele 0), each x_q the
sum of the two sides: `w1_<kind>_q<q>`. A side that reaches max-extend or
the panel's end before q leaves the score NaN. `wsteps_q<q>` counts the
(core, site) EHH evaluations until both alleles are at q, `steps_ihs` and
`steps_c<c>` those of iHS at the default cutoff and at the cutoffs Q_CUTS,
whose iHS is `ihs_c<c>` (the bar: iHS at cutoff 0.3, research.md 3.7).

Run: `python -I prototype/evaluation/shape.py run|check|analyse|quantiles --root bench/results/m1`.
"""

from __future__ import annotations

import argparse
import dataclasses
import math
import os
import pathlib
import sys
import time
import zlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as Mx  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

CORE_HALF = 25_000
CUTOFF = 0.05
MAX_EXTEND = 1_000_000
GAP_SCALE = 20_000
MAX_GAP = 200_000
MAF = 0.05
QS = (0.75, 0.5, 0.25, 0.1)
JQ = (0.5, 0.25)
CLASSES = ("all", "der")
SHAPES = ("a", "b", "c", "d")
TAIL_K = (3, 5, 20)
DENSITY_WINDOWS = (25_000, 100_000, 500_000, 1_000_000)  # bp each side of the core
TAIL_SCORES = tuple(f"{s}_t{k}" for s in ("ihs", "ihh12") for k in TAIL_K)
SCORES = tuple(f"{s}_{c}" for s in SHAPES for c in CLASSES) + ("ihs", "ihh12") + TAIL_SCORES
QUANTILES = (0.75, 0.5, 0.25)
Q_KINDS = ("lin", "step", "slin", "sites")
Q_CUTS = (0.3, 0.5, 0.75)  # 0.3 is the bar (research.md 3.7); 0.5 and 0.75 stop where q = 0.5, 0.75 do
Q_REGIONS = ("max", "frac2", "mean")  # of |z| over the window's cores
Q_SCORES = (("ihs",) + tuple(f"ihs_c{c:g}" for c in Q_CUTS)
             + tuple(f"w1_{k}_q{q:g}" for q in QUANTILES for k in Q_KINDS))
Q_STEPS = {"ihs": "steps_ihs", **{f"ihs_c{c:g}": f"steps_c{c:g}" for c in Q_CUTS},
            **{f"w1_{k}_q{q:g}": f"wsteps_q{q:g}" for q in QUANTILES for k in Q_KINDS}}
HOTSPOT = 20_000  # bp at ten times the rate, starting at the selected site
HOTSPOT_FACTOR = 10


def c2(x):
    return x * (x - 1) / 2.0


# --- the panel -----------------------------------------------------------------


def panel(ts, keep_rows: np.ndarray | None = None):
    """(pos, G) as houki's panel: 1-based positions; rows at a repeated
    position dropped, then MAF < 0.05 dropped. `keep_rows` thins first."""
    pos = 1 + np.rint(ts.tables.sites.position).astype(np.int64)
    G = ts.genotype_matrix().astype(np.uint8)
    if keep_rows is not None:
        pos, G = pos[keep_rows], G[keep_rows]
    dup = np.zeros(len(pos), bool)
    same = pos[1:] == pos[:-1]
    dup[1:] |= same
    dup[:-1] |= same
    pos, G = pos[~dup], G[~dup]
    m = G.shape[1]
    n1 = G.sum(1, dtype=np.int64)
    maf = np.minimum(n1, m - n1) / m
    keep = maf >= MAF
    return pos[keep], G[keep]


def thin_mask(sc: S.Scenario, rep: int, nrows: int, f: float) -> np.ndarray:
    """The thinning of run.thin_vcf on the site rows: the same generator, so
    the same rows are kept."""
    rng = np.random.default_rng(np.random.SeedSequence([zlib.crc32(sc.clean_name.encode()), rep, 7]))
    return rng.random(nrows) < f


# --- the walk ------------------------------------------------------------------


@dataclasses.dataclass
class Side:
    """Per core, one direction."""
    ihh1: np.ndarray
    ihh0: np.ndarray
    ihh12: np.ndarray
    ihh12_dropped: np.ndarray  # a gap over MAX_GAP (houki drops the locus)
    truncated: np.ndarray  # the panel ended before every curve was done
    x: dict  # (class, q) -> bp, NaN if not reached
    area: dict  # class -> Mb, iHS's freeze rule
    snap: dict  # (class, q) -> (C, M) labels at the site nearest q (-1: none)
    snap_e: dict  # (class, q) -> EHH there
    lost: dict  # class -> pairs lost at splits
    lost1: dict  # class -> of which at one-haplotype splits
    tail: dict = dataclasses.field(default_factory=dict)  # (curve, K) -> Mb; curve in 1, 0, 12
    steps12: np.ndarray | None = None  # sites the EHH12 curve integrated over
    reach12: np.ndarray | None = None  # and their extent from the core, bp
    w: dict = dataclasses.field(default_factory=dict)  # (allele, q, kind) -> x_q, NaN if not reached
    wsteps: dict = dataclasses.field(default_factory=dict)  # q -> sites until both alleles are at q
    ihh_c: dict = dataclasses.field(default_factory=dict)  # (allele, cutoff) -> iHH, Mb
    steps: dict = dataclasses.field(default_factory=dict)  # "ihs" or a cutoff -> sites iHS walked


class History:
    """The last max(TAIL_K) integrated points (x in scaled Mb, EHH) of one
    curve per core; the core itself is the first point (0, 1)."""

    def __init__(self, C: int):
        k = max(TAIL_K)
        self.x = np.full((C, k), np.nan)
        self.e = np.full((C, k), np.nan)
        self.x[:, -1] = 0.0
        self.e[:, -1] = 1.0

    def push(self, idx: np.ndarray, x: np.ndarray, e: np.ndarray) -> None:
        self.x[idx] = np.concatenate([self.x[idx, 1:], x[:, None]], 1)
        self.e[idx] = np.concatenate([self.e[idx, 1:], e[:, None]], 1)

    def tail(self, crossed: np.ndarray, K: int) -> np.ndarray:
        """e_last / lambda, lambda from least squares of log EHH on x over
        the last K points with EHH > 0; 0 where the curve did not stop at
        the cutoff, ended at 0, or the fit has no decay."""
        x, e = self.x[:, -K:], self.e[:, -K:]
        ok = np.isfinite(x) & (e > 0)
        n = ok.sum(1)
        le = np.log(np.where(ok, e, 1.0))
        xz = np.where(ok, x, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            xm, lm = xz.sum(1) / n, le.sum(1) / n
            sxx = (ok * (xz - xm[:, None]) ** 2).sum(1)
            sxy = (ok * (xz - xm[:, None]) * (le - lm[:, None])).sum(1)
            lam = -sxy / sxx
            e_last = self.e[:, -1]
            good = crossed & (n >= 2) & (lam > 0) & (e_last > 0)
            return np.where(good, e_last / lam, 0.0)


def walk(pos: np.ndarray, G: np.ndarray, cores: np.ndarray, direction: int) -> Side:
    """Every quantity of the module docstring for `cores` (panel indices),
    walking `direction` (+1 right, -1 left), vectorised over cores."""
    n, m = G.shape
    C = len(cores)
    ca = G[cores].astype(np.int64)  # (C, M) core allele
    n1 = ca.sum(1)
    n0 = m - n1
    cm = c2(m)
    L = np.zeros((C, m), np.int64)
    f = lambda: np.zeros(C)  # noqa: E731
    out = Side(f(), f(), f(), np.zeros(C, bool), np.zeros(C, bool),
               {(c, q): np.full(C, np.nan) for c in CLASSES for q in QS},
               {c: f() for c in CLASSES},
               {(c, q): np.full((C, m), -1, np.int64) for c in CLASSES for q in JQ},
               {(c, q): np.full(C, np.nan) for c in CLASSES for q in JQ},
               {c: f() for c in CLASSES}, {c: f() for c in CLASSES})
    # Previous values: EHH per class (all, der) for the shape; iHS's frozen
    # e1p/e0p; iHH12's e and e12.
    e_prev = {"all": np.ones(C), "der": np.ones(C)}
    e1p, e0p = np.ones(C), np.ones(C)
    eKp = (c2(n1) + c2(n0)) / cm
    e12p = np.ones(C)
    ihs_done = np.zeros(C, bool)
    ihh12_done = np.zeros(C, bool)
    all_done = np.zeros(C, bool)
    done = np.zeros(C, bool)
    x_prev = np.zeros(C)
    prev_site = cores.copy()
    h1, h0, h12 = History(C), History(C), History(C)
    cumd = np.zeros(C)  # the integral's x: the sum of the scaled gaps, Mb
    out.steps12, out.reach12 = np.zeros(C), np.zeros(C)
    # Quantiles: the crossings per allele, on the unfrozen EHH; iHS at more cutoffs.
    out.w = {(a, q, kd): np.full(C, np.nan) for a in (1, 0) for q in QUANTILES for kd in Q_KINDS}
    out.wsteps = {q: np.zeros(C) for q in QUANTILES}
    wp = {1: np.ones(C), 0: np.ones(C)}
    nstep = np.zeros(C)
    out.steps = {"ihs": np.zeros(C), **{c: np.zeros(C) for c in Q_CUTS}}
    out.ihh_c = {(a, c): np.zeros(C) for a in (1, 0) for c in Q_CUTS}
    cp = {(a, c): np.ones(C) for a in (1, 0) for c in Q_CUTS}
    c_done = {c: np.zeros(C, bool) for c in Q_CUTS}
    s = (cores.min() + 1) if direction > 0 else (cores.max() - 1)
    while 0 <= s < n:
        started = (cores < s) if direction > 0 else (cores > s)
        A = np.nonzero(started & ~done)[0]
        if len(A) == 0:
            if started.all():
                break
            s += direction
            continue
        k = len(A)
        LL, CA = L[A], ca[A]
        g = G[s].astype(np.int64)
        key = ((LL * 2 + CA) * 2 + g[None, :]) + (np.arange(k) * 4 * m)[:, None]
        cnt = np.bincount(key.ravel(), minlength=k * 4 * m).reshape(k, m, 2, 2).astype(np.float64)
        nl = cnt.sum(2)  # (k, M, 2): the new L families
        e = {"all": c2(nl).sum((1, 2)) / cm}
        s1 = c2(cnt[:, :, 1, :]).sum((1, 2))
        s0 = c2(cnt[:, :, 0, :]).sum((1, 2))
        nn1, nn0 = n1[A], n0[A]
        with np.errstate(invalid="ignore", divide="ignore"):
            e1 = np.where(nn1 >= 2, s1 / c2(nn1), 0.0)
            e0 = np.where(nn0 >= 2, s0 / c2(nn0), 0.0)
        e["der"] = e1
        flat = cnt.reshape(k, -1)
        top = -np.partition(-flat, 1, axis=1)[:, :2]
        eK = (s0 + s1) / cm
        e12 = (s0 + s1 + top[:, 0] * top[:, 1]) / cm
        gap = np.abs(pos[s] - pos[prev_site[A]]).astype(np.float64)
        d = np.minimum(gap, GAP_SCALE) / 1e6
        x = np.abs(pos[s] - pos[cores[A]]).astype(np.float64)
        xp = x_prev[A]
        reach = x >= MAX_EXTEND
        cumd[A] += d
        cd = cumd[A]

        # Quantiles: where each allele's EHH first is at or below q.
        nstep[A] += 1
        for q in QUANTILES:
            still = np.isnan(out.w[1, q, "step"][A]) | np.isnan(out.w[0, q, "step"][A])
            out.wsteps[q][A] += still
            for al, ec in ((1, e1), (0, e0)):
                ep = wp[al][A]
                hit = np.isnan(out.w[al, q, "step"][A]) & (ec <= q)
                with np.errstate(invalid="ignore", divide="ignore"):
                    frac = (ep - q) / (ep - ec)  # of this step, to the crossing
                for kd, v in (("lin", cd - d + frac * d), ("step", cd),
                              ("slin", nstep[A] - 1 + frac), ("sites", nstep[A])):
                    out.w[al, q, kd][A] = np.where(hit, v, out.w[al, q, kd][A])
        wp[1][A], wp[0][A] = e1, e0
        # iHS at the other cutoffs (houki's rules, as below).
        for c in Q_CUTS:
            live = ~c_done[c][A]
            out.steps[c][A] += live
            for al, ec in ((1, e1), (0, e0)):
                on = live & (cp[al, c][A] > c)
                out.ihh_c[al, c][A] += np.where(on, 0.5 * (cp[al, c][A] + ec) * d, 0.0)
                cp[al, c][A] = np.where(on, ec, cp[al, c][A])
            c_done[c][A] |= live & (((e1 <= c) & (e0 <= c)) | reach)

        # iHS (houki's rules), on the cores not yet stopped.
        live = ~ihs_done[A]
        out.steps["ihs"][A] += live
        a1 = live & (e1p[A] > CUTOFF)
        out.ihh1[A] += np.where(a1, 0.5 * (e1p[A] + e1) * d, 0.0)
        e1p[A] = np.where(a1, e1, e1p[A])
        h1.push(A[a1], cd[a1], e1[a1])
        a0 = live & (e0p[A] > CUTOFF)
        out.ihh0[A] += np.where(a0, 0.5 * (e0p[A] + e0) * d, 0.0)
        e0p[A] = np.where(a0, e0, e0p[A])
        h0.push(A[a0], cd[a0], e0[a0])
        ihs_done[A] |= live & (((e1 <= CUTOFF) & (e0 <= CUTOFF)) | reach)

        # iHH12: stop before the step once EHH12 is at the cutoff; a gap over
        # MAX_GAP drops the locus.
        live = ~ihh12_done[A]
        stop = live & (e12p[A] <= CUTOFF)
        ihh12_done[A] |= stop
        live &= ~stop
        big = live & (gap > MAX_GAP)
        out.ihh12_dropped[A] |= big
        ihh12_done[A] |= big
        live &= ~big
        out.ihh12[A] += np.where(live, 0.5 * (e12p[A] + e12) * d, 0.0)
        eKp[A] = np.where(live, eK, eKp[A])
        e12p[A] = np.where(live, e12, e12p[A])
        h12.push(A[live], cd[live], e12[live])
        out.steps12[A] += live
        out.reach12[A] = np.where(live, x, out.reach12[A])
        ihh12_done[A] |= live & (reach | (eK == 0))

        # New labels: the rank of (L, allele) within the row.
        present = nl.reshape(k, 2 * m) > 0
        rank = np.cumsum(present, 1) - 1
        Lnew = np.take_along_axis(rank, LL * 2 + g[None, :], 1)

        # Shapes, per class: crossings, area, splits, snapshots.
        split = {"all": (nl[:, :, 0], nl[:, :, 1]), "der": (cnt[:, :, 1, 0], cnt[:, :, 1, 1])}
        for c in CLASSES:
            ep, ec = e_prev[c][A], e[c]
            active = ep > CUTOFF  # the class's curve is still running
            for q in QS:
                hit = active & (ep > q) & (ec <= q)
                with np.errstate(invalid="ignore", divide="ignore"):
                    xq = xp + (ep - q) / (ep - ec) * (x - xp)
                out.x[c, q][A] = np.where(hit, xq, out.x[c, q][A])
            out.area[c][A] += np.where(active, 0.5 * (ep + ec) * d, 0.0)
            z, o = split[c]
            lost = z * o
            out.lost[c][A] += np.where(active, lost.sum(1), 0.0)
            out.lost1[c][A] += np.where(active, (lost * (np.minimum(z, o) == 1)).sum(1), 0.0)
            for q in JQ:
                hit = active & (ep > q) & (ec <= q)
                if hit.any():
                    # The site nearer q: the previous one or this one.
                    prev = ((ep - q) < (q - ec))[hit]
                    out.snap[c, q][A[hit]] = np.where(prev[:, None], LL[hit], Lnew[hit])
                    out.snap_e[c, q][A[hit]] = np.where(prev, ep[hit], ec[hit])
            e_prev[c][A] = np.where(active, ec, ep)
        all_done[A] |= (e["all"] <= CUTOFF) | reach

        L[A] = Lnew
        x_prev[A] = x
        prev_site[A] = s
        done[A] = ihs_done[A] & ihh12_done[A] & all_done[A]
        s += direction
    out.truncated = ~done
    for K in TAIL_K:
        out.tail[1, K] = h1.tail(e1p <= CUTOFF, K)
        out.tail[0, K] = h0.tail(e0p <= CUTOFF, K)
        out.tail[12, K] = h12.tail((eKp <= CUTOFF) & ~out.ihh12_dropped, K)
    return out


def joint(Ll: np.ndarray, Lr: np.ndarray, members: np.ndarray) -> float:
    """EHH of the pairs in the same family on both sides, among `members`."""
    h = np.nonzero(members)[0]
    if len(h) < 2 or (Ll[h] < 0).any() or (Lr[h] < 0).any():
        return math.nan
    key = Ll[h] * (Lr.max() + 1) + Lr[h]
    _, cnt = np.unique(key, return_counts=True)
    return c2(cnt.astype(np.float64)).sum() / c2(len(h))


def j_pred(a: float, b: float) -> float:
    """J for T exponential (EHH = 1 / (1 + s)) at side values a, b."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.float64(1.0) / (a + b - a * b)


# --- one replicate ---------------------------------------------------------------


def replicate_cores(pos: np.ndarray, G: np.ndarray, site_vcf: int) -> dict:
    """Every per-core column for the cores within CORE_HALF of site_vcf."""
    cores = np.nonzero(np.abs(pos - site_vcf) <= CORE_HALF)[0]
    m = G.shape[1]
    if len(cores) == 0:
        return {}
    R = walk(pos, G, cores, +1)
    Lf = walk(pos, G, cores, -1)
    ca = G[cores].astype(bool)
    dac = ca.sum(1)
    col: dict = {"pos": pos[cores] - (site_vcf - S.SITE_VCF), "dac": dac}
    ihh1 = R.ihh1 + Lf.ihh1
    ihh0 = R.ihh0 + Lf.ihh0
    col.update(ihh1_left=Lf.ihh1, ihh1_right=R.ihh1, ihh0_left=Lf.ihh0, ihh0_right=R.ihh0,
               ihh12_left=Lf.ihh12, ihh12_right=R.ihh12)
    with np.errstate(divide="ignore", invalid="ignore"):
        col["ihs"] = np.log10(ihh1 / ihh0)
    col["ihh12"] = R.ihh12 + Lf.ihh12
    col["ihh12"][R.ihh12_dropped | Lf.ihh12_dropped] = np.nan
    col["truncated"] = R.truncated | Lf.truncated
    # The density covariates (research.md 3.13): the panel's loci within +-w of the core (the
    # core included), and the EHH12 curve's own steps and reach.
    for w in DENSITY_WINDOWS:
        col[f"nloc_{w // 1000}k"] = (np.searchsorted(pos, pos[cores] + w, "right")
                                     - np.searchsorted(pos, pos[cores] - w, "left"))
    col["steps12"] = R.steps12 + Lf.steps12
    col["reach12"] = R.reach12 + Lf.reach12
    for K in TAIL_K:
        t1 = R.tail[1, K] + Lf.tail[1, K]
        t0 = R.tail[0, K] + Lf.tail[0, K]
        t12 = R.tail[12, K] + Lf.tail[12, K]
        col.update({f"tail1_t{K}": t1, f"tail0_t{K}": t0, f"tail12_t{K}": t12})
        with np.errstate(divide="ignore", invalid="ignore"):
            col[f"ihs_t{K}"] = np.log10((ihh1 + t1) / (ihh0 + t0))
        col[f"ihh12_t{K}"] = np.where(np.isnan(col["ihh12"]), np.nan, col["ihh12"] + t12)
    with np.errstate(divide="ignore", invalid="ignore"):
        for q in QUANTILES:
            for kd in Q_KINDS:
                col[f"w1_{kd}_q{q:g}"] = np.log10((R.w[1, q, kd] + Lf.w[1, q, kd])
                                                  / (R.w[0, q, kd] + Lf.w[0, q, kd]))
            col[f"wsteps_q{q:g}"] = R.wsteps[q] + Lf.wsteps[q]
        for c in Q_CUTS:
            col[f"ihs_c{c:g}"] = np.log10((R.ihh_c[1, c] + Lf.ihh_c[1, c])
                                          / (R.ihh_c[0, c] + Lf.ihh_c[0, c]))
            col[f"steps_c{c:g}"] = R.steps[c] + Lf.steps[c]
    col["steps_ihs"] = R.steps["ihs"] + Lf.steps["ihs"]
    for c in CLASSES:
        for q in QS:
            col[f"x{q:g}_{c}_left"] = Lf.x[c, q]
            col[f"x{q:g}_{c}_right"] = R.x[c, q]
        with np.errstate(divide="ignore", invalid="ignore"):
            a = 0.5 * (np.log(Lf.x[c, 0.25] / Lf.x[c, 0.5]) + np.log(R.x[c, 0.25] / R.x[c, 0.5]))
            sc = 0.5 * (np.log(0.25 / Lf.x[c, 0.75] * Lf.area[c] * 1e6)
                        + np.log(0.25 / R.x[c, 0.75] * R.area[c] * 1e6))
            lost = Lf.lost[c] + R.lost[c]
            d = 1.0 - (Lf.lost1[c] + R.lost1[c]) / lost
        col[f"a_{c}"] = a
        col[f"c_{c}"] = sc
        col[f"d_{c}"] = d
        col[f"cut_{c}"] = np.isnan(Lf.x[c, 0.1]) | np.isnan(R.x[c, 0.1])
        for q in JQ:
            js, jp = np.full(len(cores), np.nan), np.full(len(cores), np.nan)
            for i in range(len(cores)):
                members = np.ones(m, bool) if c == "all" else ca[i]
                eb = joint(Lf.snap[c, q][i], R.snap[c, q][i], members)
                ea, ebr = Lf.snap_e[c, q][i], R.snap_e[c, q][i]
                js[i] = eb / (ea * ebr)
                jp[i] = j_pred(ea, ebr)
            col[f"J{q:g}_{c}"] = js
            col[f"Jpred{q:g}_{c}"] = jp
            col[f"ea{q:g}_{c}"] = Lf.snap_e[c, q]
            col[f"eb{q:g}_{c}"] = R.snap_e[c, q]
        with np.errstate(divide="ignore", invalid="ignore"):
            col[f"b_{c}"] = np.log(col[f"J0.5_{c}"])
    return col


# --- scenario sets ---------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class Set:
    """A scenario as the walk runs it: the msprime scenario with 1 Mb flanks, and
    optionally thinned (f) or with the hotspot."""
    sc: S.Scenario
    thin: float = 1.0
    hotspot: bool = False

    @property
    def name(self) -> str:
        return (self.sc.name + (f"-thin{self.thin:g}" if self.thin < 1 else "")
                + ("-hotspot" if self.hotspot else ""))


def simulate_hotspot(sc: S.Scenario, rep: int):
    """A neutral replicate with ten times the recombination rate over
    HOTSPOT bp from the selected site. Seeds of its own (not paired)."""
    import msprime

    ss = np.random.SeedSequence([zlib.crc32((sc.clean_name + "-hotspot").encode()), rep])
    a, mseed = (int(v) or 1 for v in ss.generate_state(2))
    length = S.LENGTH + 2 * sc.flank
    site = S.SITE + sc.flank
    rmap = msprime.RateMap(
        position=[0, site, site + HOTSPOT, length],
        rate=[S.RECOMBINATION, HOTSPOT_FACTOR * S.RECOMBINATION, S.RECOMBINATION])
    ts = msprime.sim_ancestry(samples=sc.n_hap // 2, ploidy=2, sequence_length=length,
                              recombination_rate=rmap, demography=S.demography(sc), random_seed=a)
    return msprime.sim_mutations(ts, rate=S.MUTATION[sc.rates], random_seed=mseed,
                                 model=msprime.BinaryMutationModel())


def run_one(st: Set, rep: int) -> dict:
    ts = simulate_hotspot(st.sc, rep) if st.hotspot else S.simulate(st.sc, rep)
    keep = thin_mask(st.sc, rep, ts.num_sites, st.thin) if st.thin < 1 else None
    pos, G = panel(ts, keep)
    col = replicate_cores(pos, G, S.SITE_VCF + st.sc.flank)
    if not col:  # no polymorphic core near the site (a complete sweep can clear it)
        return {}
    col["rep"] = np.full(len(col["pos"]), rep)
    return col


def run_chunk(st: Set, reps: list[int]) -> dict:
    """The chunk's cores, concatenated; {} if no replicate has a core.
    Replicates without cores score 0 in `region` (no evidence)."""
    cols = [c for c in (run_one(st, r) for r in reps) if c]
    if not cols:
        return {}
    return {k: np.concatenate([c[k] for c in cols]) for k in cols[0]}


def sets(n_hap: int, density: bool = False) -> list[Set]:
    """The walk's scenarios: neutral, then the sweeps; at 100 also the invariance
    sets (chicken rate, thinned to 0.25, hotspot). With `density`, the density
    design's sets after them: nulls at more densities, and the sweeps
    thinned to 0.25 and (100 haplotypes) at the chicken rate."""
    f = S.FLANK
    base = lambda **kw: dataclasses.replace(S.Scenario("const", "human", n_hap, **kw), flank=f)  # noqa: E731
    out = [Set(base(kind="neutral"))]
    for s in (0.01, 0.05):
        out.append(Set(base(kind="hard", end_freq=0.7, s=s)))
        out.append(Set(base(kind="hard", end_freq=S.COMPLETE, s=s)))
        out.append(Set(base(kind="hard", end_freq=S.COMPLETE, s=s, age=2000)))
    out.append(Set(base(kind="soft", end_freq=S.COMPLETE, s=0.05, start_freq=0.05)))
    if n_hap == 100:
        neutral = out[0].sc
        out.append(Set(dataclasses.replace(neutral, rates="chicken")))
        out.append(Set(neutral, thin=0.25))
        out.append(Set(neutral, hotspot=True))
    if density:
        neutral, sweeps = out[0].sc, [s.sc for s in out[1:8]]
        if n_hap == 100:
            out += [Set(neutral, thin=0.5), Set(neutral, thin=0.1)]
            out += [Set(dataclasses.replace(sc, rates="chicken")) for sc in sweeps]
        else:
            out += [Set(dataclasses.replace(neutral, rates="chicken")), Set(neutral, thin=0.25)]
        out += [Set(sc, thin=0.25) for sc in sweeps]
    return out


def run(root: pathlib.Path, n_hap: int, neutral_reps: int, sweep_reps: int, jobs: int,
        chunk: int, density: bool = False) -> None:
    from concurrent.futures import ProcessPoolExecutor, as_completed

    root.mkdir(parents=True, exist_ok=True)
    todo = []
    for st in sets(n_hap, density):
        path = root / f"{st.name}.npz"
        if path.exists():
            continue
        n = neutral_reps if st.sc.is_neutral else sweep_reps
        todo.append((st, path, [list(range(a, min(a + chunk, n))) for a in range(0, n, chunk)]))
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = {}
        for st, path, chunks in todo:
            for ch in chunks:
                futs[ex.submit(run_chunk, st, ch)] = (st.name, ch[0])
        parts: dict = {}
        for i, fu in enumerate(as_completed(futs), 1):
            name, first = futs[fu]
            parts.setdefault(name, {})[first] = fu.result()
            print(f"[{i}/{len(futs)}] {name} r{first} ({time.time() - t0:.0f}s)", flush=True)
    for st, path, chunks in todo:
        ps = [p for p in (parts[st.name][ch[0]] for ch in chunks) if p]
        if not ps:
            raise RuntimeError(f"{st.name}: no replicate has a core within {CORE_HALF} bp")
        np.savez(path, **{k: np.concatenate([p[k] for p in ps]) for k in ps[0]})
    print(f"n{n_hap}: {len(todo)} sets in {time.time() - t0:.0f}s", flush=True)


# --- the check against houki -------------------------------------------------------


def check(binary: str, sc: S.Scenario, rep: int) -> dict:
    """Brute-force iHH1, iHH0 (each side) and iHH12 against houki on one
    replicate's cores: the largest absolute difference (houki prints six
    decimals, so at most 5e-7 if equal) and the counts."""
    from evaluation import run as R

    ts = S.simulate(sc, rep)
    pos, G = panel(ts)
    site = S.SITE_VCF + sc.flank
    col = replicate_cores(pos, G, site)
    vcf = R.vcf_bytes(ts)
    out = {"cores": len(col["pos"])}
    hpos = col["pos"] + (site - S.SITE_VCF)
    for flag, cols in (("--ihs", ("ihh1_left", "ihh1_right", "ihh0_left", "ihh0_right", "ihs")),
                       ("--ihh12", ("ihh12_left", "ihh12_right", "ihh12"))):
        text, _ = R.houki(binary, [flag], vcf)
        h = R.parse(text, ["pos", "freq", *cols])
        idx = {int(p): i for i, p in enumerate(h["pos"])}
        found = [idx.get(int(p), -1) for p in hpos]
        ok = np.array([j >= 0 for j in found])
        out[f"{flag}_matched"] = int(ok.sum())
        jj = np.array([j for j in found if j >= 0])
        assert np.allclose(h["freq"][jj] * G.shape[1], col["dac"][ok])
        for c in cols:
            mine, theirs = col[c][ok], h[c][jj]
            good = ~np.isnan(mine)
            diff = np.abs(mine[good] - theirs[good])  # houki prints six decimals
            out[c] = float(diff.max()) if len(diff) else math.nan
        # houki's panel has the same loci as the brute force's.
        inwin = np.abs(h["pos"] - site) <= CORE_HALF
        out[f"{flag}_houki_cores"] = int(inwin.sum())
    return out


# --- analysis ---------------------------------------------------------------------


def load(root: pathlib.Path, name: str) -> dict:
    with np.load(root / f"{name}.npz") as z:
        return {k: z[k] for k in z.files}


def binner(null: dict, score: str, n_hap: int) -> Mx.Bins:
    by_freq = not score.startswith("ihh12")  # iHH12 one bin, as shipped
    return Mx.Bins(null["dac"] / n_hap, null[score], by_freq)


def zscores(d: dict, score: str, bins: Mx.Bins, n_hap: int) -> np.ndarray:
    x = d[score].astype(np.float64)
    ok = np.isfinite(x)
    z = np.full(len(x), np.nan)
    z[ok] = bins.normalise(d["dac"][ok] / n_hap, x[ok])
    return z


def region(d: dict, z: np.ndarray, nrep: int, mode: str) -> np.ndarray:
    """Per replicate: the extreme over the window's cores. mode "lo": max of
    -z (star-like); "abs": max |z|; "hi": max z. No core: 0 (no evidence)."""
    v = {"lo": -z, "abs": np.abs(z), "hi": z}[mode]
    ok = ~np.isnan(v)
    m = np.full(nrep, -np.inf)
    np.maximum.at(m, d["rep"][ok], v[ok])
    return np.where(np.isfinite(m), m, 0.0)


MODE = {"ihs": "abs", "ihh12": "hi", **{s: "abs" if s.startswith("ihs") else "hi" for s in TAIL_SCORES}}


def power_table(root: pathlib.Path, n_hap: int, neutral_reps: int, sweep_reps: int,
                fpr: float = 0.01) -> list[dict]:
    null_set = sets(n_hap)[0]
    null = load(root, null_set.name)
    rows = []
    bins = {s: binner(null, s, n_hap) for s in SCORES}
    nreg = {}
    for s in SCORES:
        for mode in ((MODE[s],) if s in MODE else ("lo", "abs")):
            nreg[s, mode] = region(null, zscores(null, s, bins[s], n_hap), neutral_reps, mode)
    for st in sets(n_hap)[1:]:
        if not (root / f"{st.name}.npz").exists() or st.sc.is_neutral:
            continue
        d = load(root, st.name)
        for (s, mode), nr in nreg.items():
            r = region(d, zscores(d, s, bins[s], n_hap), sweep_reps, mode)
            thr = float(np.quantile(nr, 1 - fpr))
            k = int((r > thr).sum())
            lo, hi = Mx.wilson(k, len(r))
            rows.append(dict(scenario=st.name, score=s, mode=mode, power=k / len(r),
                             lo=lo, hi=hi, auc=Mx.auc(r, nr), n=len(r),
                             no_core=1 - len(np.unique(d["rep"])) / sweep_reps))
    return rows


def region_abs(d: dict, z: np.ndarray, nrep: int, kind: str) -> np.ndarray:
    """Per replicate, over the window's cores: the largest |z| ("max"), the
    share with |z| >= 2 ("frac2", the reference score, here within
    CORE_HALF) or the mean |z| ("mean"). No core: 0."""
    if kind == "max":
        return region(d, z, nrep, "abs")
    a = np.abs(z)
    ok = ~np.isnan(a)
    n = np.bincount(d["rep"][ok], minlength=nrep)
    w = (a[ok] >= 2.0) if kind == "frac2" else a[ok]
    return np.bincount(d["rep"][ok], weights=w, minlength=nrep) / np.maximum(n, 1)


def quantile_table(root: pathlib.Path, n_hap: int, neutral_reps: int, sweep_reps: int,
             fpr: float = 0.01) -> list[dict]:
    """Quantile distances: per region score (Q_REGIONS) and score (iHS, iHS at Q_CUTS, the
    quantile ratios), the power of each sweep set at `fpr` (z in frequency
    bins of the null), their mean, the share of neutral cores without a
    value (a curve that did not reach q), and the EHH evaluations per
    neutral core relative to iHS."""
    all_sets = sets(n_hap)
    null = load(root, all_sets[0].name)
    sweeps = [(st.name, load(root, st.name)) for st in all_sets[1:]
              if not st.sc.is_neutral and (root / f"{st.name}.npz").exists()]
    base = float(null["steps_ihs"].mean())
    rows = []
    for kind in Q_REGIONS:
        for s in Q_SCORES:
            bins = binner(null, s, n_hap)
            nr = region_abs(null, zscores(null, s, bins, n_hap), neutral_reps, kind)
            thr = float(np.quantile(nr, 1 - fpr))
            row = {"n": n_hap, "region": kind, "score": s,
                   "work": float(null[Q_STEPS[s]].mean()) / base,
                   "undefined": float(np.mean(~np.isfinite(null[s])))}
            pw = []
            for name, d in sweeps:
                r = region_abs(d, zscores(d, s, bins, n_hap), sweep_reps, kind)
                pw.append(float(np.mean(r > thr)))
                row[name.split(f"-n{n_hap}-")[1]] = pw[-1]
            rows.append({**row, "mean": float(np.mean(pw))})
    return rows


def shift_table(root: pathlib.Path, neutral_reps: int) -> list[dict]:
    """Per score: each other null against the human null, per core (mean z
    with the human bins, SD ratio) and per region (the share above the human
    1% threshold)."""
    st = sets(100)
    null = load(root, st[0].name)
    others = [s for s in st if s.sc.is_neutral and s != st[0]]
    rows = []
    for s in (*SCORES, "ihs_raw"):
        src = "ihs" if s == "ihs_raw" else s
        b = Mx.Bins(null["dac"] / 100, null[src], False) if s == "ihs_raw" else binner(null, src, 100)
        z0 = zscores(null, src, b, 100)
        mode = {"ihs_raw": "abs", **MODE}.get(s, "lo")
        thr = float(np.quantile(region(null, z0, neutral_reps, mode), 0.99))
        for o in others:
            d = load(root, o.name)
            z = zscores(d, src, b, 100)
            r = region(d, z, neutral_reps, mode)
            rows.append(dict(score=s, set=o.name, mean_z=float(np.nanmean(z)),
                             sd_ratio=float(np.nanstd(z) / np.nanstd(z0)),
                             fpr_at_human_1pct=float(np.mean(r > thr)),
                             cores=int(np.isfinite(z).sum()), cores_human=int(np.isfinite(z0).sum())))
    return rows


def values_table(root: pathlib.Path, names: list[str]) -> list[dict]:
    """Medians of the raw shape quantities, against the predictions in the module docstring."""
    rows = []
    for name in names:
        p = root / f"{name}.npz"
        if not p.exists():
            continue
        d = load(root, name)
        for c in CLASSES:
            r = {"set": name, "class": c, "cores": len(d["pos"]),
                 "cut_0.1": float(np.mean(d[f"cut_{c}"]))}
            q25 = np.concatenate([d[f"x0.25_{c}_{s}"] / d[f"x0.5_{c}_{s}"] for s in ("left", "right")])
            q10 = np.concatenate([d[f"x0.1_{c}_{s}"] / d[f"x0.5_{c}_{s}"] for s in ("left", "right")])
            r["x25/x50 median"] = float(np.nanmedian(q25))
            r["x25/x50 geomean"] = float(np.exp(np.nanmean(np.log(q25))))
            r["x10/x50 median"] = float(np.nanmedian(q10))
            for q in JQ:
                r[f"J{q:g} median"] = float(np.nanmedian(d[f"J{q:g}_{c}"]))
                r[f"Jpred{q:g} median"] = float(np.nanmedian(d[f"Jpred{q:g}_{c}"]))
            r["slope*area median"] = float(np.nanmedian(np.exp(d[f"c_{c}"])))
            r["d median"] = float(np.nanmedian(d[f"d_{c}"]))
            rows.append(r)
    return rows


def fmt_rows(rows: list[dict]) -> str:
    if not rows:
        return "(none)\n"
    keys = list(rows[0])
    out = ["\t".join(keys)]
    for r in rows:
        out.append("\t".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]) for k in keys))
    return "\n".join(out) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("run", "check", "analyse", "quantiles"))
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path("bench/results/m1"))
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--neutral-reps", type=int, default=500)
    ap.add_argument("--sweep-reps", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--chunk", type=int, default=10)
    ap.add_argument("--density", action="store_true", help="also the density design's sets (research.md 3.13)")
    ap.add_argument("--binary", default=str(pathlib.Path(__file__).resolve().parents[2] / "target/release/houki"))
    a = ap.parse_args(argv)
    if a.cmd == "run":
        run(a.root / f"n{a.n}", a.n, a.neutral_reps, a.sweep_reps, a.jobs, a.chunk, a.density)
    elif a.cmd == "check":
        for sc in sets(100)[:3]:
            print(sc.name, check(a.binary, sc.sc, 0))
    elif a.cmd == "quantiles":
        root = a.root / f"n{a.n}"
        t = quantile_table(root, a.n, a.neutral_reps, a.sweep_reps)
        (root / "w1.tsv").write_text(fmt_rows(t))
        print(fmt_rows(t))
    else:
        root = a.root / f"n{a.n}"
        t = power_table(root, a.n, a.neutral_reps, a.sweep_reps)
        (root / "power.tsv").write_text(fmt_rows(t))
        print(fmt_rows(t))
        names = [s.name for s in sets(a.n)]
        v = values_table(root, names)
        (root / "values.tsv").write_text(fmt_rows(v))
        print(fmt_rows(v))
        if a.n == 100:
            sh = shift_table(root, a.neutral_reps)
            (root / "shifts.tsv").write_text(fmt_rows(sh))
            print(fmt_rows(sh))
    return 0


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    sys.exit(main())
