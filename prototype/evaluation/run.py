"""The runner: every reference statistic on every replicate, kept as arrays.

One job is a chunk of replicates of one scenario. Each replicate is simulated
(scenarios.simulate), written as VCF into memory and fed to houki on stdin
once per statistic (`--threads 1 --no-norm --out /dev/stdout --timing`); the
output is parsed straight from stdout, so nothing but the chunk's arrays
touches the disk. Statistics run one per houki call, not sharing a pass
(iHS + nSL would), so each has its own work counters.

A chunk file `<root>/raw/<scenario>/r<first>-<last>.npz` holds, per
statistic `<st>`:

    <st>.offsets   int64 (reps + 1): replicate i's loci are [off[i], off[i+1])
    <st>.pos       int32 locus position (H12: window start)
    <st>.dac       uint16 derived-allele count, round(freq * n_hap) (not H12)
    <st>.score     float32 the unnormalised statistic (H12: h12)
    h12.end, h12.h1, h12.h2_h1, h12.haplotypes   H12's other columns
    <st>.pbwt_updates, .core_site_evals, .families_walked   int64 per replicate
                   (-1 without a counters build; all 0 for H12, which has no
                   counters yet)
    <st>.seconds   float64 per replicate, houki's own TIMING total (machine-
                   and load-dependent: the counters are the work measure)

and `sites` (int64 per replicate, segregating sites in the VCF) and `reps`.
Chunks are written atomically and skipped when present, so a run resumes.
"""

from __future__ import annotations

import io
import json
import os
import pathlib
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from . import scenarios as S

# name: (houki flags, score column)
STATS = {
    "ihs": (["--ihs"], "ihs"),
    "nsl": (["--nsl"], "nsl"),
    "ihh12": (["--ihh12"], "ihh12"),
    "h12": (["--h12"], "h12"),
    # Thinning: H12 with its window and step scaled by the thinning fraction, so a
    # window spans the same bp as at full density (run_replicate adds them).
    "h12s": (["--h12"], "h12"),
    "uihs": (["--ihs", "--unphased"], "ihs"),
    "unsl": (["--nsl", "--unphased"], "nsl"),
    # Two-population scenarios (SLiM xp): population A (the sweep) against B.
    "xpehh": (["--xpehh"], "xpehh"),
    "xpnsl": (["--xpnsl"], "xpnsl"),
    "uxpehh": (["--xpehh", "--unphased"], "xpehh"),
    "uxpnsl": (["--xpnsl", "--unphased"], "xpnsl"),
    # Rsb, A against B as XP (prototype/evaluation/rsb.py).
    "rsb": (["--rsb"], "rsb"),
    # Unphased Rsb (prototype/evaluation/ursb.py).
    "ursb": (["--rsb", "--unphased"], "rsb"),
}
ONE_POP = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")
# xp: XP-EHH and XP-nSL, and the phased one-population statistics within A.
TWO_POP = ("xpehh", "xpnsl", "ihs", "nsl", "ihh12", "h12")


CUTOFF_STATS = ("ihs", "nsl", "ihh12")  # the statistics --cutoff changes


MAP_STATS = ("ihs", "ihh12")  # the statistics --map changes (nSL counts sites)
THIN_STATS = ("ihs", "nsl", "ihh12", "h12")  # plus h12s at a random thinning level
H12_WINDOW, H12_STEP = 400, 50  # houki's defaults (docs/usage.md)
WINDOWED = ("h12", "h12s")  # window rows (start, end, ...), not per-site rows


XP4 = ("xpehh", "xpnsl", "uxpehh", "uxpnsl")
UNPHASED_ONE_POP = ("ihs", "nsl", "ihh12", "uihs", "unsl")  # all but H12
# The recommendations experiments (scenarios.EXPERIMENTS): the statistics an
# option key changes; "" the default (and the cutoff variants).
REC_STATS = {
    "x1": {"": ("uihs",)},
    "x3": {"": XP4, "alt": XP4, "wagh": ("xpehh", "xpnsl"),
           **{f"me{k}": ("xpnsl", "uxpnsl") for k in S.NSL_LIMITS}},
    "x4": {"": ONE_POP, "alt": UNPHASED_ONE_POP, "klf": ONE_POP},
    "x5": {"": ("h12",), **{f"w{k}": ("h12",) for k in S.H12_WINDOWS}},
}


def is_xp_stat(st: str) -> bool:
    """Two-population statistics: --ref-pop, and p1 as the frequency."""
    st = st.removeprefix("u")
    return st == "rsb" or st.startswith("xp")


# research.md 3.26: the statistics --map changes, of those not
# evaluated with a map before.
X7_STATS = {"one": ("uihs",), "xp": ("xpehh", "uxpehh")}


def stats_for(sc: S.Scenario) -> tuple[str, ...]:
    if sc.exp == "x7":
        return X7_STATS["xp" if sc.is_xp else "one"]
    if sc.exp:
        return REC_STATS[sc.exp][sc.opts]
    if sc.thin:
        return THIN_STATS + (("h12s",) if S.thin_fraction(sc.thin) is not None else ())
    if sc.cutoff is not None:
        return CUTOFF_STATS
    if sc.gmap:
        return MAP_STATS
    if sc.rmap:
        return THIN_STATS  # recombination maps: the same four statistics
    return TWO_POP if sc.is_xp else ONE_POP


COUNTERS = ("pbwt_updates", "core_site_evals", "families_walked")


def vcf_bytes(ts, names: list[str] | None = None) -> bytes:
    buf = io.StringIO()
    S.vcf_to(ts, buf, names)
    return buf.getvalue().encode()


def thin_vcf(vcf: bytes, sc: S.Scenario, rep: int) -> tuple[bytes, int]:
    """Thinning: keep each data row with probability f (spec "r<f>"); one uniform
    per row from a generator seeded by the unthinned scenario, so the levels
    are nested. Returns (vcf, data rows kept)."""
    import zlib

    lines = vcf.split(b"\n")
    nhead = 0
    while nhead < len(lines) and lines[nhead].startswith(b"#"):
        nhead += 1
    rows = [ln for ln in lines[nhead:] if ln]
    f = S.thin_fraction(sc.thin)
    if f is None or f >= 1:
        return vcf, len(rows)
    rng = np.random.default_rng(np.random.SeedSequence([zlib.crc32(sc.clean_name.encode()), rep, 7]))
    keep = rng.random(len(rows)) < f
    kept = [r for r, k in zip(rows, keep) if k]
    return b"\n".join(lines[:nhead] + kept) + b"\n", len(kept)


def thin_flags(sc: S.Scenario, st: str) -> list[str]:
    """Thinning: --maf for an "m<maf>" level; the scaled H12 window for h12s."""
    if sc.thin.startswith("m"):
        return ["--maf", sc.thin[1:]]
    f = S.thin_fraction(sc.thin)
    if st == "h12s" and f is not None:
        return ["--h12-window", str(max(1, round(H12_WINDOW * f))),
                "--h12-step", str(max(1, round(H12_STEP * f)))]
    return []


def houki(binary: str, flags: list[str], vcf: bytes) -> tuple[str, dict]:
    """Run houki on `vcf` (stdin); returns (stdout, {counter: n, 'seconds': t})."""
    cmd = [binary, *flags, "-", "--threads", "1", "--no-norm", "--out", "/dev/stdout", "--timing"]
    r = subprocess.run(cmd, input=vcf, capture_output=True)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed:\n{r.stderr.decode()[-2000:]}")
    info = {k: -1 for k in COUNTERS}
    info["seconds"] = float("nan")
    for line in r.stderr.decode().splitlines():
        if line.startswith("COUNTERS "):
            for f in line.split()[1:]:
                k, _, v = f.partition("=")
                info[k] = int(v)
        elif line.startswith("TIMING "):
            for f in line.split()[1:]:
                k, _, v = f.partition("=")
                if k == "total":
                    info["seconds"] = float(v)
    return r.stdout.decode(), info


def parse(text: str, columns: list[str]) -> dict[str, np.ndarray]:
    """The named columns of a houki .out (header + tab-separated rows). No
    text at all: houki kept no locus and wrote no file (a line can be
    monomorphic over a whole region)."""
    if not text:
        return {c: np.empty(0) for c in columns}
    header, _, body = text.partition("\n")
    names = header.split("\t")
    idx = [names.index(c) for c in columns]
    if not body.strip():
        return {c: np.empty(0) for c in columns}
    a = np.loadtxt(io.StringIO(body), delimiter="\t", usecols=idx, ndmin=2)
    return {c: a[:, j] for j, c in enumerate(columns)}


def run_replicate(binary: str, sc: S.Scenario, rep: int, stats=None) -> dict:
    """{stat: {column arrays..., counters...}} and 'sites' for one replicate."""
    import tempfile

    stats = stats or stats_for(sc)
    ts = S.simulate(sc, rep)
    out: dict = {"sites": ts.num_sites}
    with tempfile.TemporaryDirectory() as d:
        pops: dict[str, list[str]] = {}
        if sc.is_xp:
            a, b = S.sample_names(sc)
            (pa := pathlib.Path(d) / "A.txt").write_text("\n".join(a) + "\n")
            (pb := pathlib.Path(d) / "B.txt").write_text("\n".join(b) + "\n")
            vcf = vcf_bytes(ts, a + b)
            for st in stats:
                pops[st] = ["--pop", str(pa)] + (["--ref-pop", str(pb)] if is_xp_stat(st) else [])
        else:
            vcf = vcf_bytes(ts)
            if sc.errors:
                from . import errors as E

                vcf = E.apply(vcf, ts, sc, rep)
            if sc.thin:
                vcf, out["sites"] = thin_vcf(vcf, sc, rep)
        cut = ["--cutoff", f"{sc.cutoff:g}"] if sc.cutoff is not None else []
        cut += S.OPTS[sc.opts] if sc.opts else []
        if sc.gmap:
            (pm := pathlib.Path(d) / "map.txt").write_text(S.genetic_map(sc, rep))
            cut += ["--map", str(pm)]
        for st in stats:
            extra = pops.get(st, []) + cut + (thin_flags(sc, st) if sc.thin else [])
            out[st] = one_stat(binary, st, vcf, extra, sc.n_hap)
            if sc.flank:
                out[st] = central(out[st], sc.flank)
    return out


def one_stat(binary: str, st: str, vcf: bytes, extra: list[str], n_hap: int) -> dict:
    """One statistic of one replicate: parsed columns and counters."""
    flags, col = STATS[st]
    text, info = houki(binary, flags + extra, vcf)
    if st in WINDOWED:
        c = parse(text, ["start", "end", "h12", "h1", "h2_h1", "haplotypes"])
        d = {
            "pos": c["start"], "end": c["end"], "score": c["h12"],
            "h1": c["h1"], "h2_h1": c["h2_h1"], "haplotypes": c["haplotypes"],
        }
    else:
        # XP: p1 is the frequency of allele 1 in population A.
        fcol = "p1" if is_xp_stat(st) else "freq"
        c = parse(text, ["pos", fcol, col])
        d = {"pos": c["pos"], "dac": np.rint(c[fcol] * n_hap), "score": c[col]}
    d.update(info)
    return d


ROW_ARRAYS = ("pos", "end", "dac", "score", "h1", "h2_h1", "haplotypes")


def central(d: dict, flank: int) -> dict:
    """The loci of the central LENGTH of a flanked replicate, at the usual
    coordinates (counters and seconds stay those of the whole run). An H12
    window is kept by its midpoint; every per-row array is trimmed."""
    mid = (d["pos"] + d["end"]) / 2 if "end" in d else d["pos"]
    keep = (mid > flank) & (mid <= flank + S.LENGTH)
    out = dict(d)
    for k in ROW_ARRAYS:
        if k in d:
            out[k] = d[k][keep]
    out["pos"] = out["pos"] - flank
    if "end" in out:
        out["end"] = out["end"] - flank
    return out


DTYPES = {
    "pos": np.int32, "end": np.int32, "dac": np.uint16, "score": np.float32,
    "h1": np.float32, "h2_h1": np.float32, "haplotypes": np.int32,
}


def run_chunk(binary: str, name: str, first: int, last: int, path: str) -> tuple[str, float]:
    """Replicates [first, last) of scenario `name` into the chunk file `path`."""
    t0 = time.time()
    sc = S.by_name(name)
    rows = [run_replicate(binary, sc, r) for r in range(first, last)]
    arrays: dict[str, np.ndarray] = {
        "reps": np.arange(first, last, dtype=np.int64),
        "sites": np.array([r["sites"] for r in rows], dtype=np.int64),
    }
    for st in stats_for(sc):
        per = [r[st] for r in rows]
        lens = [len(p["pos"]) for p in per]
        arrays[f"{st}.offsets"] = np.concatenate([[0], np.cumsum(lens)]).astype(np.int64)
        for col, dt in DTYPES.items():
            if col in per[0]:
                arrays[f"{st}.{col}"] = np.concatenate([p[col] for p in per]).astype(dt)
        for k in COUNTERS:
            arrays[f"{st}.{k}"] = np.array([p[k] for p in per], dtype=np.int64)
        arrays[f"{st}.seconds"] = np.array([p["seconds"] for p in per])
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez(tmp, **arrays)
    os.replace(tmp, p)
    return path, time.time() - t0


def load_chunk(path) -> dict[str, np.ndarray]:
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def chunk_path(root: pathlib.Path, name: str, first: int, last: int) -> pathlib.Path:
    return root / "raw" / name / f"r{first:05d}-{last:05d}.npz"


def plan(scenarios, neutral_reps: int, sweep_reps: int, chunk: int, root: pathlib.Path):
    """(scenario name, first, last, path) of every chunk not yet on disk,
    costliest scenarios first (most sites x haplotypes), so the tail is short."""
    todo = []
    for sc in scenarios:
        # neutral_reps None: 1,000 for SLiM (the forward runs there are), 2,000 for msprime.
        n = (neutral_reps or (1000 if sc.is_slim else 2000)) if sc.is_neutral else sweep_reps
        for first in range(0, n, chunk):
            last = min(first + chunk, n)
            p = chunk_path(root, sc.name, first, last)
            if not p.exists():
                cost = sc.n_hap * S.MUTATION[sc.rates]
                todo.append((cost, sc.name, first, last, p))
    todo.sort(key=lambda t: -t[0])
    return [(name, a, b, p) for _, name, a, b, p in todo]


def manifest(binary: str, args: dict) -> dict:
    import hashlib

    import msprime

    root = pathlib.Path(__file__).resolve().parents[2]
    head = subprocess.run(
        ["git", "-C", str(root), "describe", "--always", "--dirty"],
        capture_output=True, text=True,
    ).stdout.strip()
    sha = hashlib.sha256(pathlib.Path(binary).read_bytes()).hexdigest()
    return {
        "binary": str(binary),
        "binary_sha256": sha,
        "git": head,
        "msprime": msprime.__version__,
        "stats": {k: v[0] for k, v in STATS.items()},
        **args,
    }


def run(binary: str, scenarios, root: pathlib.Path, neutral_reps: int,
        sweep_reps: int, chunk: int, jobs: int, force: bool = False) -> int:
    root.mkdir(parents=True, exist_ok=True)
    m = manifest(binary, {"chunk": chunk})
    mpath = root / "raw" / "MANIFEST.json"
    if mpath.exists():
        old = json.loads(mpath.read_text())
        if old["binary_sha256"] != m["binary_sha256"] and not force:
            raise SystemExit(
                f"{mpath} was written by another binary ({old['git']}); "
                "use another --root, or --force to mix them"
            )
    mpath.parent.mkdir(parents=True, exist_ok=True)
    mpath.write_text(json.dumps(m, indent=2) + "\n")

    todo = plan(scenarios, neutral_reps, sweep_reps, chunk, root)
    print(f"{len(todo)} chunks to run, {jobs} jobs", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(run_chunk, binary, n, a, b, str(p)) for n, a, b, p in todo]
        for i, f in enumerate(as_completed(futs), 1):
            path, secs = f.result()
            rel = pathlib.Path(path).relative_to(root)
            print(f"[{i}/{len(todo)}] {rel} {secs:.0f}s ({time.time() - t0:.0f}s elapsed)", flush=True)
    print(f"DONE {len(todo)} chunks in {time.time() - t0:.0f}s", flush=True)
    return 0
