"""Forward simulations with SLiM, for what msprime cannot model.

Three models (docs/research.md 2.3; the SLiM script and its
timelines: prototype/evaluation/sweeps.slim):

    dom  a domestication-like bottleneck with the sweep during it: ancestral
         N 10,000; 1,000 from 2,000 generations ago for 500; then 5,000
    xp   a split 2,001 generations ago into two populations of 10,000, the
         sweep in the first (references for XP-EHH and XP-nSL)
    xpmig  as xp, the reference 2,000 and migration 1e-4 each way
    xpold  as xp, the split 4,001 generations ago (old, fixed sweeps)
    rec  constant 10,000, the beneficial allele arising recurrently at the
         site (soft sweeps from several origins)

SLiM simulates only that recent history; msprime recapitates the older one
(ancestral N 10,000) with pyslim. Each replicate then samples SAMPLE
individuals per population (1,000 haplotypes) and keeps the simplified tree
sequence, without SLiM's mutations: the selected site is not in the VCF, as
in the msprime scenarios, and neutral mutations are added per panel
(scenarios.simulate_slim), at either rate. The 100-haplotype panels are the
first 50 individuals of each population, so one forward run serves the four
panels of its model (they share genealogies; each is analysed on its own).

Nulls are SLiM runs too (SEL 0), with the same demography, so a difference
between simulators cannot pass for power.

A scenario with a recombination map (research.md 3.26: scenarios.rate_map)
runs SLiM on that map (sweeps.slim's MAPFILE) and recapitates on it.

Cached as <root>/slim/<base>/r<rep>.trees with r<rep>.json (final frequency
of the beneficial allele in the target population, origins left, seeds).
"""

from __future__ import annotations

import json
import os
import pathlib
import subprocess
import tempfile
import zlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np

SCRIPT = pathlib.Path(__file__).resolve().parent / "sweeps.slim"
SAMPLE = 500  # individuals per population, 1,000 haplotypes
ANCESTRAL_N = 10_000
REC_T = 500  # rec: forward generations, for its sweeps and its null alike
# Earlier versions of sweeps.slim whose runs the current one reproduces
# exactly (same seeds, equal tables; checked on xp, dom and rec runs when
# xpmig and xpold were added, 2026-11-06): their caches stay valid. The next
# two differ from the current script in comments only (2026-11-07, 11-13);
# the last lacks MAPFILE, which runs without a map do not read (equal
# tables but for metadata, an xp run, 2026-11-27).
SAME_RUNS_AS = ("2418ce99f18088149479120af9f6de734395656165b67a645a745117fe5b91f2",
                "6fcda104925637ad73642e9fd207b28f4f197785a25922a3fd4f8edef3eaec35",
                "fd71fa355ddf5bea9db563f57b3fbe13c75c1a7254b5b922577d3e405801fd49",
                "eec05a3034060a20137157ae5d9d723ec382c9d92103768ace4a9dc6955011e4")


def base_name(sc) -> str:
    """The forward run a scenario reads: everything but rates and size."""
    # clean_name: the cutoff, error and option suffixes do not change the
    # run; flanks do (a longer region, the site shifted by the flank).
    parts = sc.clean_name.split("-")
    return "-".join([parts[0], *parts[3:]]) + (f"-flank{sc.flank}" if sc.flank else "")


def slim_seeds(base: str, rep: int) -> tuple[int, int, int]:
    """(SLiM, recapitation, sampling) seeds."""
    ss = np.random.SeedSequence([zlib.crc32(base.encode()), rep, 8])
    a, b, c = ss.generate_state(3, dtype=np.uint64)
    return int(a % (2**62)) or 1, int(b % (2**32)) or 1, int(c % (2**32)) or 1


def map_lines(rm) -> str:
    """sweeps.slim's MAPFILE of an msprime RateMap: "end rate" per interval,
    end its last base (0-based), intervals of length 0 left out."""
    pos = np.rint(np.asarray(rm.position)).astype(np.int64)
    out = []
    for a, b, r in zip(pos[:-1], pos[1:], np.asarray(rm.rate)):
        if b > a:
            out.append(f"{b - 1} {r:.12g}\n")
    return "".join(out)


def forward(slim: str, sc, seed: int, rep: int = 0):
    """One SLiM run of `sc`'s model: (raw tree sequence, {'FREQ': .., 'ORIGINS': ..}).
    `rep` picks the recombination map of a scenario with one (scenarios.rate_map)."""
    import tskit

    from . import scenarios as S

    with tempfile.TemporaryDirectory() as d:
        rm = S.rate_map(sc, rep) if sc.rmap else None
        mapfile = []
        if rm is not None:
            (mf := pathlib.Path(d) / "map.txt").write_text(map_lines(rm))
            mapfile = ["-d", f"MAPFILE='{mf}'"]
        raw = pathlib.Path(d) / "raw.trees"
        state = pathlib.Path(d) / "state.trees"
        sel = 2 * sc.s if sc.s else 0.0
        mu_b = sc.theta / (4 * ANCESTRAL_N) if sc.kind == "recurrent" else 0.0
        cmd = [
            slim, "-s", str(seed),
            "-d", f"MODEL='{sc.demography}'", "-d", f"SEL={sel}",
            "-d", f"T_INTRO={sc.t_intro or (REC_T if sc.demography == 'rec' else 1)}",
            "-d", f"MU_B={mu_b}",
            "-d", f"L={S.LENGTH + 2 * sc.flank}", "-d", f"SITE={S.SITE + sc.flank}",
            "-d", f"R={S.RECOMBINATION}",
            "-d", f"OUT='{raw}'", "-d", f"STATE='{state}'", *mapfile, str(SCRIPT),
        ]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"{' '.join(cmd)}\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        info = dict(line.split(" ", 1) for line in r.stdout.splitlines()
                    if line.startswith(("FREQ ", "ORIGINS ")))
        return tskit.load(raw), info


def run_one(slim: str, sc, rep: int, out_dir: pathlib.Path) -> dict:
    """One forward run of `sc`'s model, recapitated and sampled, into out_dir."""
    import msprime
    import pyslim
    import tskit

    from . import scenarios as S

    base = base_name(sc)
    out_dir.mkdir(parents=True, exist_ok=True)
    final = out_dir / f"r{rep:05d}.trees"
    # rec: an allele that arose and was lost by the present leaves no sweep;
    # such a run is redone with the next seed (counted in the json).
    for attempt in range(100):
        seed_slim, seed_recap, seed_sample = slim_seeds(base, rep + attempt * 1_000_000)
        ts, info = forward(slim, sc, seed_slim, rep)
        if sc.is_neutral or float(info.get("FREQ", "0")) > 0:
            break
    else:
        raise RuntimeError(f"{base} r{rep}: allele lost in 100 attempts")
    import warnings

    with warnings.catch_warnings():
        # SLiM's time unit is the tick, which in a Wright-Fisher model is a
        # generation, as msprime's.
        warnings.simplefilter("ignore", msprime.TimeUnitsMismatchWarning)
        rm = S.rate_map(sc, rep) if sc.rmap else None
        ts = pyslim.recapitate(ts, ancestral_Ne=ANCESTRAL_N,
                               recombination_rate=S.RECOMBINATION if rm is None else rm,
                               random_seed=seed_recap)
    rng = np.random.default_rng(seed_sample)
    alive = pyslim.individuals_alive_at(ts, 0)
    pops = (1, 2) if sc.is_xp else (0,)
    keep = []
    for p in pops:
        ind = alive[ts.individual_populations[alive] == p]
        keep.extend(rng.choice(ind, SAMPLE, replace=False))
    ts = bare_sample(ts, keep)
    tmp = final.with_suffix(".tmp")
    ts.dump(tmp)
    os.replace(tmp, final)
    meta = {"freq": float(info.get("FREQ", "nan")), "origins": int(info.get("ORIGINS", "0")),
            "attempts": attempt + 1, "seeds": [seed_slim, seed_recap, seed_sample],
            "msprime": msprime.__version__}
    (out_dir / f"r{rep:05d}.json").write_text(json.dumps(meta) + "\n")
    return meta


def bare_sample(ts, keep):
    """The individuals `keep` of a SLiM tree sequence, simplified to fresh
    tables: nodes and edges only, one diploid individual per sampled pair in
    sample order (population 1 first), no SLiM metadata and none of SLiM's
    mutations (the beneficial allele): neutral ones come per panel."""
    return bare_nodes(ts, np.concatenate([ts.individual(i).nodes for i in keep]))


def bare_nodes(ts, nodes):
    """As bare_sample, for sample nodes in pairs (each pair one diploid
    individual): nodes that need not belong to an individual, such as
    the ones msprime adds in a recapitation."""
    import tskit

    ts = ts.simplify(nodes, keep_input_roots=False)
    old = ts.tables
    t = tskit.TableCollection(sequence_length=ts.sequence_length)
    t.time_units = "generations"
    assert len(nodes) % 2 == 0
    k = len(nodes) // 2
    for _ in range(k):
        t.individuals.add_row()
    ind = np.full(old.nodes.num_rows, -1, dtype=np.int32)
    ind[: 2 * k] = np.repeat(np.arange(k, dtype=np.int32), 2)
    t.nodes.set_columns(flags=old.nodes.flags, time=old.nodes.time, individual=ind)
    t.edges.set_columns(left=old.edges.left, right=old.edges.right,
                        parent=old.edges.parent, child=old.edges.child)
    t.sort()
    ts = t.tree_sequence()
    assert ts.num_samples == 2 * k and all(ts.node(u).individual == u // 2 for u in range(2 * k))
    return ts


def cache_dir(root: pathlib.Path, sc) -> pathlib.Path:
    return root / "slim" / base_name(sc)


def load(root: pathlib.Path, sc, rep: int):
    import tskit

    return tskit.load(cache_dir(root, sc) / f"r{rep:05d}.trees")


def write_manifest(slim: str, root: pathlib.Path) -> pathlib.Path:
    """<root>/slim/MANIFEST.json: SLiM's version, the script's hash, the Python
    tools'. A cache written under another script must not be mixed in."""
    import hashlib

    import msprime
    import pyslim
    import tskit

    v = subprocess.run([slim, "-v"], capture_output=True, text=True).stdout.splitlines()[0]
    m = {"slim": v, "script_sha256": hashlib.sha256(SCRIPT.read_bytes()).hexdigest(),
         "pyslim": pyslim.__version__, "msprime": msprime.__version__,
         "tskit": tskit.__version__, "sample": SAMPLE, "ancestral_N": ANCESTRAL_N}
    out = root / "slim" / "MANIFEST.json"
    if out.exists():
        old = json.loads(out.read_text())
        if old["script_sha256"] != m["script_sha256"]:
            if old["script_sha256"] not in SAME_RUNS_AS:
                raise SystemExit(f"{out}: the cache was made by another sweeps.slim; use another --root")
            m["same_runs_as"] = sorted(set(old.get("same_runs_as", [])) | {old["script_sha256"]})
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(m, indent=2) + "\n")
    return out


def run_all(slim: str, scenarios, root: pathlib.Path, neutral_reps: int,
            sweep_reps: int, jobs: int) -> int:
    """Every forward run the scenarios need, once per base, skipping cached ones."""
    import time

    write_manifest(slim, root)

    todo = {}
    for sc in scenarios:
        n = neutral_reps if sc.is_neutral else sweep_reps
        for rep in range(n):
            if not (cache_dir(root, sc) / f"r{rep:05d}.trees").exists():
                todo[(base_name(sc), rep)] = sc
    # xp runs are the costliest (20,000 individuals): first.
    order = sorted(todo.items(), key=lambda kv: (kv[1].demography != "xpold", not kv[1].is_xp, kv[0]))
    print(f"{len(order)} forward runs, {jobs} jobs", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(run_one, slim, sc, rep, cache_dir(root, sc)) for (b, rep), sc in order]
        for i, f in enumerate(futs, 1):
            f.result()
            if i % 100 == 0 or i == len(futs):
                print(f"[{i}/{len(futs)}] {time.time() - t0:.0f}s", flush=True)
    print(f"DONE {len(order)} forward runs in {time.time() - t0:.0f}s", flush=True)
    return 0
