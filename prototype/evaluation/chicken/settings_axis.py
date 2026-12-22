"""Do the best scan settings depend on the population's history?

Simulated sweeps under three histories (the commercial lines, the closed
flock and the village population of docs/research.md 3.35 and 3.36) and their
nulls are scanned with houki's defaults and with eight other settings. Every
setting reads the same simulated replicates, so settings are compared pair by
pair.

Cells (`cells`), all with panels of 98 or 100 haplotypes:
- lines of 200 and 1,000 founded 50 generations ago, r/mu 11 and 52, a
  standing allele selected at s 0.2 and 0.5, and the null of each line;
- the flock at r/mu 11: an allele selected in the breed at s 0.2, one
  selected in the flock at s 1, and the null;
- the village at r/mu 11 and 2Ns 3,000: a complete sweep, one to 50%, one
  from 1%, and the null.

Settings (SETTINGS): each changes one thing; "both" joins the 4 Mb reach and
no gap limit. A scan is run only where the setting changes the statistic.
`source` names the setting whose scan stands for a skipped one, and the
manifest lists them all (test_settings_axis.py runs both of every pair).
--recommended for iHH12 is another normalisation of the default scan.

The 4 Mb reach needs a region that holds it: a curve that meets the region's
end is dropped, which no real chromosome would do to a central locus. It runs
where the zone of the headline score (HEADLINE reaches about the site) lies at
least ROOM from both ends (`has_room`), which holds for the r/mu 11 lines and
the flock. In those lines the zone of one whole reach comes within 3.8 Mb of
the ends, so the 4 Mb settings are not scored there at that width. Elsewhere
the loci whose curve is cut at 1 Mb are counted instead: a further scan
without the limit (--max-extend 0) gives such a locus another score or drops
it, and every other locus is the same (as in docs/research.md 3.32). In a
region shorter than 1 Mb no curve can be cut there.

Scores: a region's score is its largest normalised score within a multiple of
a reach of the site, with bins and the 1% threshold from the null scanned
with the same setting, as e27.power_row computes it. The headline multiple is
a quarter of a reach, as in docs/research.md 3.35.

Intervals: a bootstrap over replicates, 95%, by percentiles (`boot_power`).
Each round draws the null's replicates and the sweep's replicates again, with
replacement, and uses the same draw for every setting of a statistic, so a
difference between settings is always taken on the same replicates, and a
draw of the null moves the thresholds of both settings together. The
normalisation is part of what the null decides, so each round also fits the
bins again on the drawn null replicates and normalises the null and the sweep
with them. Fixed bins would leave out the error of the bins' means and
standard deviations, which is shared by every region of a set and which
drawing regions alone cannot show. Refitting is exact and cheap because a
normalised score is linear in the raw one within a bin: the largest and smallest raw
score of each bin in the zone (Summary) give the region's score under any
bins.

Rule: a setting is better for a history if a statistic gains at least GAIN
power at one of the history's sweeps and the interval of the gain excludes 0.
The best setting moves if that gain is absent or reversed in another history
that was scanned with it. A history is one null: a line size and rate, the
flock or the village.

Run (a job is one process that simulates, or waits for one houki thread; the
two overlap only while the VCF is handed over):
    python -m prototype.evaluation.chicken.settings_axis cells
    python -m prototype.evaluation.chicken.settings_axis run ROOT BINARY JOBS
        [--reps 200] [--null-reps 500] [--chunk 5]
    python -m prototype.evaluation.chicken.settings_axis cost ROOT [--jobs 22]
        [--reps 200] [--null-reps 500]
    python -m prototype.evaluation.chicken.settings_axis check ROOT REFROOT
    python -m prototype.evaluation.chicken.settings_axis eval ROOT [--jobs 4]
        [--boots 2000]
run resumes: a chunk on disk is skipped. eval writes ROOT/eval.json and
ROOT/eval.md.
"""

from __future__ import annotations

import os

# Before numpy is imported, here and in the workers, which import this module.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import argparse  # noqa: E402
import dataclasses  # noqa: E402
import json  # noqa: E402
import pathlib  # noqa: E402
import re  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
import zlib  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402

from .. import density as D  # noqa: E402
from .. import metrics as M  # noqa: E402
from .. import run as R  # noqa: E402
from . import e27 as E  # noqa: E402

ONE_POP = ("ihs", "nsl", "ihh12")
STATS = ONE_POP + ("xpehh", "xpnsl", "rsb")  # the last three against DOM

# The options of each setting, by houki's names.
SETTINGS: dict[str, dict] = {
    "default": {},
    "reach4mb": {"max-extend": 4_000_000},
    "gap0": {"max-gap": 0},
    "both": {"max-extend": 4_000_000, "max-gap": 0},
    "cutoff0p1": {"cutoff": 0.1},
    "cutoff0p02": {"cutoff": 0.02},
    "maf0p1": {"maf": 0.1},
    "maf0p02": {"maf": 0.02},
    "recommended": {"recommended": True},
}
# A scan for counting only: no limit on a curve's reach.
UNCAPPED = "uncapped"
SCANS = SETTINGS | {UNCAPPED: {"max-extend": 0}}
# The options of SCANS a statistic reads.
READS = {"ihs": {"maf", "cutoff", "max-extend", "max-gap"},
         "nsl": {"maf", "max-gap", "max-extend-nsl"},
         "ihh12": {"maf", "cutoff", "max-extend", "max-gap"},
         "xpehh": {"cutoff", "max-extend", "max-gap"},
         "xpnsl": {"cutoff", "max-gap", "max-extend-nsl"},
         "rsb": {"cutoff", "max-extend", "max-gap"}}
# What --recommended changes in a scan. iHH12's entry is --density-norm,
# which acts after the scan (`transformed`).
RECOMMENDED = {"ihs": {"cutoff": 0.1}, "nsl": {"max-extend-nsl": 200}}
DEFAULT_REACH = 1_000_000  # --max-extend's default
DENSITY_WINDOW = 500_000  # --density-window's default

HEADLINE = 0.25  # the headline score's half-width, in reaches
ROOM = 4_250_000  # a 4 Mb curve and a margin
GAIN = 0.10
BOOTS = 2_000
BOOT_BATCH = 50
SEED = 20261221
MAX_FAILED = 5  # chunks: a run with more failures stops
# CPU seconds of one simulation, measured; they order the work.
SIM_SECONDS = {("ixworth", 11): 340, ("line", 52): 200, ("line", 11): 120, ("village", 11): 10}
COSTS = ("cpu_sim", "cpu_scan", "peak_gb")


# --- the design ----------------------------------------------------------------


def cells() -> list[E.Cell]:
    """The sweeps of each history, then its null."""
    out = []
    for r_mu in (11, 52):
        for n_c in (200, 1_000):
            sw = [E.line(r_mu, n_c, 50, s, 100, nested=True, start_freq=E.LINE_F0, drift=True)
                  for s in (0.2, 0.5)]
            out += sw + [sw[0].null()]
    sw = [E.ixworth(11, "breed", 0.2), E.ixworth(11, "bonn", 1.0)]
    out += sw + [sw[0].null()]
    base = E.chicken(11, 3_000, 100)
    out += [base, dataclasses.replace(base, end_freq=0.5), dataclasses.replace(base, start_freq=0.01),
            base.null()]
    roomy = {(c.history, c.r_mu) for c in out if has_room(c)}
    tight = {(c.history, c.r_mu) for c in out if not has_room(c)}
    assert roomy == {("line", 11), ("ixworth", 11)} and not roomy & tight, (roomy, tight)
    return out


def has_room(c: E.Cell, mult: float = HEADLINE) -> bool:
    """The zone of `mult` reaches about the site keeps ROOM to both ends."""
    return c.length / 2 - mult * c.reach >= ROOM


def history(c: E.Cell) -> str:
    return {"line": f"line of {c.ne}, r/mu {c.r_mu:g}", "ixworth": "flock"}.get(c.history, c.history)


def sweep_label(c: E.Cell) -> str:
    if c.neutral:
        return "null"
    if c.history == "line":
        return f"s {c.s:g}"
    if c.history == "ixworth":
        return f"selected in the {'flock' if c.case == 'bonn' else c.case}, s {c.s:g}"
    if c.start_freq:
        return f"from {c.start_freq:.0%}"
    return "complete" if c.end_freq == 1 else f"to {c.end_freq:.0%}"


def cell_stats(c: E.Cell) -> tuple[str, ...]:
    return STATS if c.history in E.LINE_HISTORIES else ONE_POP


def scan_options(st: str, setting: str) -> dict:
    """The options of a setting that change the scan of `st`."""
    opts = SCANS[setting]
    if "recommended" in opts:
        opts = RECOMMENDED.get(st, {})
    return {k: v for k, v in opts.items() if k in READS[st]}


def source(st: str, setting: str, c: E.Cell | None = None) -> str:
    """The setting whose scan holds the scores of `st` under `setting`: the
    first with the same options, so usually itself. In a cell whose region is
    shorter than the default reach, no limit is the default."""
    if setting == UNCAPPED and c is not None and c.length <= DEFAULT_REACH:
        return "default"
    want = scan_options(st, setting)
    return next(s for s in SCANS if scan_options(st, s) == want)


def cell_settings(c: E.Cell) -> list[str]:
    """The settings scored on a cell."""
    return [s for s in SETTINGS if "max-extend" not in SETTINGS[s] or has_room(c)]


def scans(c: E.Cell) -> dict[str, list[str]]:
    """The scans of a cell: stored name <stat>@<setting> to houki's options."""
    out = {}
    for st in cell_stats(c):
        for setting in cell_settings(c) + ([] if has_room(c) else [UNCAPPED]):
            if source(st, setting, c) == setting:
                out[f"{st}@{setting}"] = flags(setting)
    return out


def flags(setting: str) -> list[str]:
    out = []
    for k, v in SCANS[setting].items():
        out += [f"--{k}"] if v is True else [f"--{k}", str(v)]
    return out


def transformed(st: str, setting: str) -> bool:
    """iHH12 under --recommended: the default scan, standardised with the
    local marker density."""
    return st == "ihh12" and setting == "recommended"


def same_as(st: str, setting: str) -> str | None:
    """The setting that gives the same scores, for a setting not scored."""
    src = source(st, setting)
    return None if src == setting or transformed(st, setting) else src


# --- the run -------------------------------------------------------------------


def cpu_seconds() -> float:
    """User and system time of this process and of the children it waited for."""
    return sum(u.ru_utime + u.ru_stime for u in map(resource.getrusage, (resource.RUSAGE_SELF,
                                                                         resource.RUSAGE_CHILDREN)))


def peak_gb() -> float:
    """The most memory this process has held so far, plus its largest
    child's. It never falls, so a worker carries its largest replicate's on."""
    return sum(resource.getrusage(w).ru_maxrss for w in (resource.RUSAGE_SELF,
                                                         resource.RUSAGE_CHILDREN)) * 1024 / 1e9


def run_replicate(binary: str, c: E.Cell, rep: int) -> dict:
    """One simulation, then every scan of the cell on its VCF."""
    t0 = cpu_seconds()
    top = E.simulated_cell(c)
    ts, info, t_sim = E.simulate_replicate(top, rep)
    ts = E.line_panel(ts, top.n_hap, c.n_hap)
    t1 = cpu_seconds()
    todo = scans(c)
    out = E.scan_replicate(binary, c, ts, info, t_sim, tuple(todo), todo)
    return out | {"cpu_sim": t1 - t0, "cpu_scan": cpu_seconds() - t1, "peak_gb": peak_gb()}


def run_chunk(binary: str, c: E.Cell, first: int, last: int, path: str) -> None:
    rows = []
    for r in range(first, last):
        try:
            rows.append(run_replicate(binary, c, r))
        except Exception as e:
            raise RuntimeError(f"{c.name}, replicate {r}: {type(e).__name__}: {e}") from e
    E.write_chunk(rows, first, last, path, tuple(scans(c)), COSTS)


def chunks(root: pathlib.Path, c: E.Cell) -> list[tuple[int, int, pathlib.Path]]:
    """(first, last, path) of the complete chunks of a cell, in order. A
    half-written one has another name."""
    out = []
    for p in sorted((root / "raw" / c.name).glob("r*.npz")):
        if m := re.fullmatch(r"r(\d+)-(\d+)\.npz", p.name):
            out.append((int(m[1]), int(m[2]), p))
    return out


def replicates(c: E.Cell, reps: int, null_reps: int) -> int:
    return null_reps if c.neutral else reps


def plan(root: pathlib.Path, todo: list[E.Cell], reps: int, null_reps: int,
         chunk: int) -> list[tuple[E.Cell, int, int]]:
    """The chunks not on disk, the costliest simulations first."""
    out = []
    for c in todo:
        n = replicates(c, reps, null_reps)
        want = [(f, min(f + chunk, n)) for f in range(0, n, chunk)]
        have = {(f, l) for f, l, _ in chunks(root, c)}
        if bad := [x for x in have if x[0] < n and x not in want]:
            raise SystemExit(f"error: {c.name} holds replicates {sorted(bad)}, which overlap this run's "
                             "chunks; use the numbers of replicates that wrote them, or multiples of --chunk")
        out += [(c, f, l) for f, l in want if (f, l) not in have]
    return sorted(out, key=lambda t: -SIM_SECONDS.get((t[0].history, t[0].r_mu), 0))


def claim(root: pathlib.Path, binary: str, todo: list[E.Cell], chunk: int) -> None:
    """Writes the root's manifest, once. A later run must agree with it."""
    m = R.manifest(binary, {
        "chunk": chunk,
        "scans": {c.name: scans(c) for c in todo},
        "same_scan": {st: {s: source(st, s) for s in SETTINGS if source(st, s) != s} for st in STATS},
        "cells": [dataclasses.asdict(c) | {"name": c.name, "length": c.length, "reach": c.reach}
                  for c in todo]})
    root.mkdir(parents=True, exist_ok=True)
    path = root / "manifest.json"
    if not path.exists():
        with path.open("x") as f:
            f.write(json.dumps(m, indent=1) + "\n")
        return
    old = json.loads(path.read_text())
    for k in ("binary_sha256", "msprime", "chunk", "scans"):
        if old[k] != m[k]:
            raise SystemExit(f"error: {path} was written with another {k}; use another ROOT")


def run(root: pathlib.Path, binary: str, jobs: int, reps: int, null_reps: int, chunk: int,
        todo: list[E.Cell] | None = None) -> None:
    todo = todo or cells()
    claim(root, binary, todo, chunk)
    tasks = plan(root, todo, reps, null_reps, chunk)
    print(f"{len(tasks)} chunks to run, {jobs} jobs", flush=True)
    failed = []
    with ProcessPoolExecutor(jobs) as ex:
        futs = {ex.submit(run_chunk, binary, c, f, l, str(E.chunk_path(root, c, f, l))): (c, f, l)
                for c, f, l in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            c, f, l = futs[fut]
            if e := fut.exception():
                failed.append(f"{c.name} r{f:05d}-{l:05d}")
                print(f"FAILED {failed[-1]}: {e}", file=sys.stderr, flush=True)
                if len(failed) == MAX_FAILED:
                    ex.shutdown(cancel_futures=True)
                    break
            else:
                print(f"{i}/{len(tasks)} {c.name} r{f:05d}-{l:05d}", flush=True)
    if failed:
        raise SystemExit("error: chunks without a result (run again to retry them): " + ", ".join(failed))
    print("DONE", flush=True)


def cost(root: pathlib.Path, jobs: int, reps: int, null_reps: int,
         todo: list[E.Cell] | None = None) -> dict:
    """What the stored replicates took, and the whole run at that rate."""
    total = {"core_seconds": 0.0, "gb": 0.0}
    missing, peak = [], 0.0
    print("| cell | stored | simulation, CPU s | scans, CPU s | MB | replicates | core-s | GB |")
    print("|---|---|---|---|---|---|---|---|")
    for c in todo or cells():
        files = chunks(root, c)
        if not files:
            missing.append(c.name)
            continue
        a = {k: [] for k in COSTS}
        for _, _, p in files:
            with np.load(p) as z:
                for k in COSTS:
                    a[k].append(z[k])
        a = {k: np.concatenate(v) for k, v in a.items()}
        have, n = len(a["cpu_sim"]), replicates(c, reps, null_reps)
        mb = sum(p.stat().st_size for _, _, p in files) / have / 1e6
        sim, scan = a["cpu_sim"].mean(), a["cpu_scan"].mean()
        total["core_seconds"] += n * (sim + scan)
        total["gb"] += n * mb / 1e3
        peak = max(peak, a["peak_gb"].max())
        print(f"| {history(c)}, {sweep_label(c)} | {have} | {sim:.1f} | {scan:.1f} | {mb:.1f} "
              f"| {n} | {n * (sim + scan):,.0f} | {n * mb / 1e3:.1f} |")
    total["hours"] = total["core_seconds"] / jobs / 3600
    print(f"\nWhole run: {total['core_seconds']:,.0f} core-seconds, {total['hours']:.1f} h at {jobs} jobs, "
          f"{total['gb']:.0f} GB. The largest worker held {peak:.1f} GB.")
    if missing:
        print(f"Not in this sum, no replicate stored: {', '.join(missing)}")
    return total | {"missing": missing}


def check(root: pathlib.Path, ref: pathlib.Path, todo: list[E.Cell] | None = None) -> bool:
    """The default scans against e27's chunks of the same cells, replicate by
    replicate: the loci with their scores and allele counts, and the numbers
    of a replicate that both hold (older chunks lack some). True if some
    replicates were compared and all are equal."""
    compared, ok = 0, True
    for c in todo or cells():
        theirs = {r: (p, r - f) for f, l, p in chunks(ref, c) for r in range(f, l)}
        reps = differ = loci = 0
        largest, stats, numbers = 0.0, [], []
        for f, l, p in chunks(root, c):
            for r in (r for r in range(f, l) if r in theirs):
                q, j = theirs[r]
                reps += 1
                with np.load(p) as a, np.load(q) as b:
                    stats = [st for st in cell_stats(c) if f"{st}.offsets" in b.files]
                    numbers = [k for k in ("sites", "sites_near", "freq", "freq0", "ticks", "restarts")
                               if k in b.files]
                    same = all(np.array_equal(a[k][r - f], b[k][j], equal_nan=k.startswith("freq"))
                               for k in numbers)
                    for st in stats:
                        x, y = part(a, f"{st}@default", r - f), part(b, st, j)
                        same &= all(np.array_equal(x[k], y[k]) for k in x)
                        loci += len(x["pos"])
                        if np.array_equal(x["pos"], y["pos"]) and len(x["pos"]):
                            largest = max(largest, float(np.abs(x["score"] - y["score"]).max()))
                        elif not np.array_equal(x["pos"], y["pos"]):
                            largest = float("inf")  # other loci: no difference of scores to give
                differ += not same
        if reps:
            compared += reps
            ok &= not differ and bool(stats)
            print(f"{c.name}: {reps} replicates, {', '.join(stats)} ({loci:,} loci) and {', '.join(numbers)}; "
                  f"{differ} replicates differ, largest score difference {largest:g}")
    print(f"{compared} replicates compared: " + ("equal" if ok and compared else "NOT EQUAL" if compared
                                                 else "the two roots share none"))
    return ok and compared > 0


def part(z, name: str, i: int | None = None) -> dict:
    """The loci of one stored scan, of replicate i of the chunk or of all."""
    off = z[f"{name}.offsets"]
    cut = slice(None) if i is None else slice(off[i], off[i + 1])
    out = {k: z[f"{name}.{k}"][cut] for k in ("pos", "dac", "score")}
    return out if i is not None else out | {"offsets": off}


# --- scores --------------------------------------------------------------------


@dataclasses.dataclass
class Summary:
    """What the scores of one scan need, per replicate and frequency bin (one
    bin where the statistic has none): the number of loci, the sum of their
    raw scores and of the squares, and per zone (E.REACH_MULTS) the largest
    and the smallest raw score. `loci` counts the loci per zone."""

    n: np.ndarray  # (replicates, bins)
    s1: np.ndarray
    s2: np.ndarray
    hi: np.ndarray  # (zones, replicates, bins), -inf without a locus
    lo: np.ndarray  # +inf without a locus
    loci: np.ndarray  # (zones, replicates)

    @classmethod
    def join(cls, parts: list["Summary"]) -> "Summary":
        return cls(*(np.concatenate([getattr(p, f.name) for p in parts],
                                    axis=0 if f.name in ("n", "s1", "s2") else 1)
                     for f in dataclasses.fields(cls)))


def replicate_of(d: dict) -> np.ndarray:
    return np.repeat(np.arange(len(d["offsets"]) - 1), np.diff(d["offsets"]))


def zones(c: E.Cell, d: dict) -> np.ndarray:
    """(zones, loci): the locus lies within that multiple of a reach."""
    off_site = np.abs(d["pos"].astype(np.int64) - (c.site + 1))
    return np.array([off_site <= m * c.reach for m in E.REACH_MULTS])


def by_replicate(sel: np.ndarray, d: dict) -> np.ndarray:
    """(zones, replicates): how many loci of `sel` (zones, loci) each holds."""
    rep, n = replicate_of(d), len(d["offsets"]) - 1
    return np.array([np.bincount(rep[s], minlength=n) for s in sel])


def summarise(c: E.Cell, st: str, d: dict, by_density: bool = False,
              groups: tuple[np.ndarray, int] | None = None) -> Summary:
    """With `groups`, a group per locus and the number of groups, every
    frequency bin is split by group: bin k of group g is column k + bins * g."""
    edges = M.thresholds(st in M.FREQ_BINNED)
    nrep, nb = len(d["offsets"]) - 1, len(edges)
    rep, x = replicate_of(d), d["score"].astype(np.float64)
    if by_density and len(x):
        # Every replicate is a chromosome of its own. The counts are per
        # window length, which scales every score alike.
        x = x * np.sqrt(D.local_counts(rep, d["pos"].astype(np.int64), DENSITY_WINDOW))
    k = M.bin_of(M.freq(d, c.n_hap), edges)
    ok = k >= 0
    if groups is not None:
        k = k + nb * groups[0]
        nb *= groups[1]
    at = rep * nb + k
    n, s1, s2 = (np.bincount(at[ok], weights=w, minlength=nrep * nb).reshape(nrep, nb)
                 for w in (np.ones(ok.sum()), x[ok], x[ok] ** 2))
    zone = zones(c, d)
    hi = np.full((len(zone), nrep * nb), -np.inf)
    lo = np.full_like(hi, np.inf)
    for i, sel in enumerate(zone & ok):
        np.maximum.at(hi[i], at[sel], x[sel])
        np.minimum.at(lo[i], at[sel], x[sel])
    shape = (len(zone), nrep, nb)
    return Summary(n, s1, s2, hi.reshape(shape), lo.reshape(shape), by_replicate(zone, d))


def bins_of(null: Summary, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean and standard deviation per bin, (rounds, bins), of the null's
    replicates taken `weights` (rounds, replicates) times, as M.Bins. NaN
    where a bin has too few loci."""
    n, s1, s2 = (weights @ x for x in (null.n, null.s1, null.s2))
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.sqrt((s2 - s1 * s1 / n) / (n - 1))
        mean = s1 / n
    bad = n < M.MIN_PER_BIN
    return np.where(bad, np.nan, mean), np.where(bad, np.nan, sd)


def region_scores(st: str, s: Summary, zone: int, mean: np.ndarray, sd: np.ndarray) -> np.ndarray:
    """(rounds, replicates): the largest normalised score in the zone, |z| or
    the upper tail's z (M.ONE_SIDED), 0 without a locus that has one."""
    used = np.isfinite(s.hi[zone]).any(axis=0)  # bins with a locus in the zone
    mean, sd = mean[:, None, used], sd[:, None, used]
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (s.hi[zone][:, used] - mean) / sd
        if st not in M.ONE_SIDED:
            z = np.fmax(z, (mean - s.lo[zone][:, used]) / sd)
    top = np.max(np.where(np.isnan(z), -np.inf, z), axis=2, initial=-np.inf)
    return np.where(np.isneginf(top), 0.0, top)


def hits(st: str, null: Summary, sweep: Summary, zone: int) -> tuple[np.ndarray, float]:
    """Which sweep replicates score above the null's 1% threshold, and the
    threshold."""
    bins = bins_of(null, np.ones((1, len(null.n))))
    thr = float(np.quantile(region_scores(st, null, zone, *bins)[0], 1 - E.FPR))
    return region_scores(st, sweep, zone, *bins)[0] > thr, thr


def draws(c: E.Cell, n: int, boots: int) -> np.ndarray:
    """(rounds, n): the replicates of a cell each round takes. They depend on
    the cell alone, so every setting and statistic sees the same ones."""
    rng = np.random.default_rng([SEED, zlib.crc32(c.name.encode())])
    return rng.integers(n, size=(boots, n))


def boot_power(st: str, null: Summary, sweep: Summary, zone: int, null_draws: np.ndarray,
               sweep_draws: np.ndarray) -> np.ndarray:
    """Power per round, everything the null decides (bins, then threshold)
    taken from the drawn null replicates."""
    out = []
    for a in range(0, len(null_draws), BOOT_BATCH):
        i, j = null_draws[a:a + BOOT_BATCH], sweep_draws[a:a + BOOT_BATCH]
        weights = np.array([np.bincount(x, minlength=len(null.n)) for x in i], dtype=np.float64)
        bins = bins_of(null, weights)
        thr = np.quantile(np.take_along_axis(region_scores(st, null, zone, *bins), i, 1), 1 - E.FPR, axis=1)
        above = region_scores(st, sweep, zone, *bins) > thr[:, None]
        out.append(np.take_along_axis(above, j, 1).mean(axis=1))
    return np.concatenate(out)


def interval(x: np.ndarray) -> list[float]:
    return [float(v) for v in np.quantile(x, (0.025, 0.975))]


# --- loci ----------------------------------------------------------------------


def matched(d: dict, other: dict) -> tuple[np.ndarray, np.ndarray]:
    """Per locus of d: whether `other` has it, and its score there (NaN)."""
    a, b = (replicate_of(x) * 2**32 + x["pos"].astype(np.int64) for x in (d, other))
    if not len(b):
        return np.zeros(len(a), dtype=bool), np.full(len(a), np.nan)
    i = np.minimum(np.searchsorted(b, a), len(b) - 1)
    found = b[i] == a
    return found, np.where(found, other["score"][i], np.nan)


def lost_to_gap(c: E.Cell, limited: dict, free: dict) -> np.ndarray:
    """(zones, replicates): the loci written without the gap limit only. (One
    whose curve would then meet the region's end is in neither scan.)"""
    return by_replicate(zones(c, free) & ~matched(free, limited)[0], free)


def cut_at_reach(c: E.Cell, capped: dict, longer: dict) -> np.ndarray:
    """(zones, replicates): the loci of a scan whose curve its reach limit
    cut. With a longer reach the curve goes on: the score changes, or the
    locus is dropped at a gap or at the region's end."""
    found, score = matched(capped, longer)
    return by_replicate(zones(c, capped) & ~(found & (score == capped["score"])), capped)


# --- the evaluation ------------------------------------------------------------


def read_cell(root: pathlib.Path, c: E.Cell, st: str) -> tuple[dict[str, Summary], dict, np.ndarray]:
    """One statistic of a cell, a chunk at a time: the summary of every
    setting with scores of its own, the counts of lost and cut loci and the
    allele's final frequencies."""
    files = chunks(root, c)
    if not files:
        raise SystemExit(f"error: no replicates of {c.name} under {root}")
    starts, ends = [f for f, _, _ in files], [l for _, l, _ in files]
    if starts != [0] + ends[:-1]:
        raise SystemExit(f"error: {c.name} lacks replicates or holds some twice: "
                         f"{[(f, l) for f, l, _ in files]}")
    settings = [s for s in cell_settings(c) if same_as(st, s) is None]
    longer = "reach4mb" if has_room(c) else UNCAPPED
    parts: dict[str, list] = {s: [] for s in settings}
    counts: dict[str, list] = {}
    freq = []
    for _, _, p in files:
        with np.load(p) as z:
            freq.append(z["freq"])
            names = {source(st, s, c) for s in [*settings, longer]}
            d = {s: part(z, f"{st}@{s}") for s in names}
        for s in settings:
            parts[s].append(summarise(c, st, d[source(st, s)], transformed(st, s)))
        found = {("lost_to_gap", "default"): lost_to_gap(c, d["default"], d["gap0"])}
        if "both" in settings:
            found["lost_to_gap", "reach4mb"] = lost_to_gap(c, d["reach4mb"], d["both"])
        if "max-extend" in READS[st]:
            found["cut_at_1mb", "default"] = cut_at_reach(c, d["default"], d[source(st, longer, c)])
        for k, v in found.items():
            counts.setdefault(k, []).append(v)
    return ({s: Summary.join(v) for s, v in parts.items()},
            {k: np.concatenate(v, axis=1) for k, v in counts.items()}, np.concatenate(freq))


def loci_rows(c: E.Cell, st: str, summaries: dict[str, Summary], counts: dict) -> list[dict]:
    """Loci per replicate in the scored zone, by setting."""
    rows = []
    for s, x in summaries.items():
        row = {"cell": c.name, "history": history(c), "sweep": sweep_label(c), "stat": st, "setting": s,
               "n": x.loci.shape[1]}
        for i, m in enumerate(E.REACH_MULTS):
            row[f"loci@{m:g}"] = float(x.loci[i].mean())
            row[f"empty@{m:g}"] = float((x.loci[i] == 0).mean())
            for what in ("lost_to_gap", "cut_at_1mb"):
                if (what, s) in counts:
                    row[f"{what}@{m:g}"] = float(counts[what, s][i].mean())
        rows.append(row)
    return rows


def power_rows(st: str, null: E.Cell, null_sums: dict[str, Summary], c: E.Cell,
               sums: dict[str, Summary], freq: np.ndarray, boots: int) -> list[dict]:
    """Power of every setting on one sweep and its difference to the default."""
    n, n_null = len(sums["default"].n), len(null_sums["default"].n)
    i, j = draws(null, n_null, boots), draws(c, n, boots)
    # Replicates by the allele's outcome, where the simulation reports it.
    outcome = {"fixed": freq == 1, "segregating": freq < 1}
    rows = []
    base: dict = {}
    for s in sums:  # the default is the first
        row = {"cell": c.name, "history": history(c), "sweep": sweep_label(c), "stat": st, "setting": s,
               "n": n, "n_null": n_null}
        for zone, m in enumerate(E.REACH_MULTS):
            if "max-extend" in SETTINGS[s] and not has_room(c, m):
                continue
            hit, thr = hits(st, null_sums[s], sums[s], zone)
            rounds = boot_power(st, null_sums[s], sums[s], zone, i, j)
            if s == "default":
                base[m] = hit, rounds
            hit0, rounds0 = base[m]
            row |= {f"thr@{m:g}": thr, f"power@{m:g}": int(hit.sum()) / n, f"ci@{m:g}": interval(rounds),
                    f"diff@{m:g}": (int(hit.sum()) - int(hit0.sum())) / n,
                    f"diff_ci@{m:g}": interval(rounds - rounds0)}
            if m == HEADLINE:
                row["by_outcome"] = {k: {"n": int(sel.sum()), "power": float(hit[sel].mean()),
                                         "diff": float(hit[sel].mean() - hit0[sel].mean())}
                                     for k, sel in outcome.items() if sel.any()}
        rows.append(row)
    return rows


def evaluate_history(root: pathlib.Path, null: E.Cell, sweeps: list[E.Cell], st: str,
                     boots: int) -> tuple[list[dict], list[dict]]:
    null_sums, counts, _ = read_cell(root, null, st)
    loci = loci_rows(null, st, null_sums, counts)
    rows = []
    for c in sweeps:
        sums, counts, freq = read_cell(root, c, st)
        loci += loci_rows(c, st, sums, counts)
        rows += power_rows(st, null, null_sums, c, sums, freq, boots)
    return rows, loci


def apply_rule(rows: list[dict]) -> list[dict]:
    """The module's rule, per statistic and setting."""
    p, d, ci = (f"{k}@{HEADLINE:g}" for k in ("power", "diff", "diff_ci"))
    power0 = {(r["cell"], r["stat"]): r[p] for r in rows if r["setting"] == "default"}
    groups: dict = {}
    for r in rows:
        if r["setting"] != "default":
            groups.setdefault((r["stat"], r["setting"]), {}).setdefault(r["history"], []).append(r)
    out = []
    for (st, s), by in groups.items():
        better = [h for h, rs in by.items() if any(r[d] >= GAIN and r[ci][0] > 0 for r in rs)]
        worse = [h for h, rs in by.items() if any(r[d] <= -GAIN and r[ci][1] < 0 for r in rs)]
        absent = [h for h in by if h not in better and h not in worse]
        without = [h for h in by if h not in better]
        out.append({"stat": st, "setting": s, "better": better, "reversed": worse, "absent": absent,
                    # Absent for want of room: the default leaves less than GAIN.
                    "no_room": [h for h in absent
                                if all(power0[r["cell"], st] > 1 - GAIN for r in by[h])],
                    "moves": bool(better and without) if len(by) > 1 else None})
    return out


def evaluate(root: pathlib.Path, jobs: int, boots: int, todo: list[E.Cell] | None = None) -> dict:
    todo = todo or cells()
    tasks = [(null, [c for c in todo if not c.neutral and c.null() == null], st)
             for null in todo if null.neutral for st in cell_stats(null)]
    with ProcessPoolExecutor(jobs) as ex:
        parts = list(ex.map(evaluate_history, *zip(*((root, n, sw, st, boots) for n, sw, st in tasks))))
    rows = [r for p in parts for r in p[0]]
    out = {"headline": HEADLINE, "fpr": E.FPR, "boots": boots, "seed": SEED, "gain": GAIN,
           "same_as": {st: {s: same_as(st, s) for s in SETTINGS if same_as(st, s)} for st in STATS},
           "power": rows, "loci": [r for p in parts for r in p[1]], "rule": apply_rule(rows)}
    (root / "eval.json").write_text(json.dumps(out, indent=1) + "\n")
    text = tables(out)
    (root / "eval.md").write_text(text)
    print(text)
    return out


def tables(ev: dict) -> str:
    m = f"{HEADLINE:g}"
    label = {"default": "default"} | {s: " ".join(flags(s)) for s in SETTINGS if s != "default"}
    out = [f"Power at {ev['fpr']:.0%} FPR, the largest score within {m} of a reach of the site. "
           "The default's power, then each setting's difference to it, with 95% bootstrap intervals. "
           f"`*`: a gain of at least {GAIN:.2f} whose interval excludes 0. `!`: such a loss. "
           "`no locus`: no replicate of the sweep has one in the zone. `-`: not run.\n"]
    loci = {(r["cell"], r["stat"], r["setting"]): r for r in ev["loci"]}
    by_cell: dict = {}
    for r in ev["power"]:
        by_cell.setdefault(r["cell"], {})[r["stat"], r["setting"]] = r
    for cell, rs in by_cell.items():
        first = next(iter(rs.values()))
        stats = [st for st in STATS if (st, "default") in rs]
        out += [f"\n**{first['history']}, {first['sweep']}** ({first['n']} replicates, "
                f"{first['n_null']} of the null)\n",
                "| setting | " + " | ".join(stats) + " |", "|---" * (len(stats) + 1) + "|"]
        for s in SETTINGS:
            line = []
            for st in stats:
                r = rs.get((st, s))
                if r is None:
                    same = ev["same_as"][st].get(s)
                    line.append(f"= {label[same]}" if same and (st, same) in rs else "-")
                    continue
                lo, hi = r[f"ci@{m}"] if s == "default" else r[f"diff_ci@{m}"]
                if s == "default":
                    t = f"{r[f'power@{m}']:.2f} [{lo:.2f}, {hi:.2f}]"
                else:
                    x = r[f"diff@{m}"]
                    mark = " *" if x >= GAIN and lo > 0 else " !" if x <= -GAIN and hi < 0 else ""
                    t = f"{x:+.2f} [{lo:+.2f}, {hi:+.2f}]{mark}"
                line.append(t + (" (no locus)" if loci[cell, st, s][f"empty@{m}"] == 1 else ""))
            out.append(f"| {label[s]} | " + " | ".join(line) + " |")
    out += ["\n\nLoci per replicate within one reach of the site. Lost: written with --max-gap 0 only. "
            "Cut: the curve is cut at 1 Mb. Empty: the share of replicates without a locus within "
            f"{m} of a reach, by default and with --max-gap 0.\n",
            "| history | sweep | statistic | default | lost to a gap | cut at 1 Mb | empty | empty, gap 0 |",
            "|---|---|---|---|---|---|---|---|"]
    for r in ev["loci"]:
        if r["setting"] == "default":
            cut = r.get("cut_at_1mb@1")
            out.append(f"| {r['history']} | {r['sweep']} | {r['stat']} | {r['loci@1']:.1f} "
                       f"| {r['lost_to_gap@1']:.1f} | {'-' if cut is None else f'{cut:.1f}'} "
                       f"| {r[f'empty@{m}']:.2f} | {loci[r['cell'], r['stat'], 'gap0'][f'empty@{m}']:.2f} |")
    out += ["\n\nSettings better than the default for some history. Absent, no room: the default's power "
            f"there leaves less than {GAIN:.2f}.\n",
            "| statistic | setting | better | reversed | absent | of these, no room | moves |",
            "|---|---|---|---|---|---|---|"]
    found = [r for r in ev["rule"] if r["better"]]
    for r in found:
        moves = {True: "yes", False: "no", None: "one history only"}[r["moves"]]
        out.append(f"| {r['stat']} | {label[r['setting']]} | "
                   + " | ".join("; ".join(r[k]) or "-" for k in ("better", "reversed", "absent", "no_room"))
                   + f" | {moves} |")
    if not found:
        out.append("\nNone.")
    return "\n".join(out) + "\n"


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("cells", help="list the cells and their scans")
    p = {name: sub.add_parser(name, help=text) for name, text in (
        ("run", "simulate and scan the chunks not on disk"), ("cost", "CPU time and disk, and the whole run's"),
        ("check", "the default scans against e27's stored ones"), ("eval", "power, loci and the rule"))}
    for q in p.values():
        q.add_argument("root", type=pathlib.Path)
    p["run"].add_argument("binary")
    p["run"].add_argument("jobs", type=int)
    p["run"].add_argument("--chunk", type=int, default=5, help="replicates per file")
    for name in ("run", "cost"):
        p[name].add_argument("--reps", type=int, default=200, help="replicates per sweep")
        p[name].add_argument("--null-reps", type=int, default=500, help="replicates per null")
    p["cost"].add_argument("--jobs", type=int, default=22)
    p["check"].add_argument("ref", type=pathlib.Path)
    p["eval"].add_argument("--jobs", type=int, default=4)
    p["eval"].add_argument("--boots", type=int, default=BOOTS)
    a = ap.parse_args(argv)
    if a.cmd == "cells":
        for c in cells():
            print(f"{c.name}\t{history(c)}, {sweep_label(c)}\tL={c.length / 1e6:.2f}Mb\t"
                  f"reach={c.reach / 1e3:.0f}kb\t{len(scans(c))} scans\t{','.join(cell_settings(c))}")
        for st in STATS:
            print(f"{st}: " + ", ".join(f"{s} = {source(st, s)}" for s in SETTINGS if source(st, s) != s))
    elif a.cmd == "run":
        run(a.root, a.binary, a.jobs, a.reps, a.null_reps, a.chunk)
    elif a.cmd == "cost":
        cost(a.root, a.jobs, a.reps, a.null_reps)
    elif a.cmd == "check":
        return 0 if check(a.root, a.ref) else 1
    else:
        evaluate(a.root, a.jobs, a.boots)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
