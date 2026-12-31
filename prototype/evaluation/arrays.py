"""Power on genotyping arrays: each replicate scanned with all of its sites and
with array-like subsets of them, by density, choice of sites and settings.

A replicate is simulated once, with DISCOVERY haplotypes beside the sample (msprime:
from the same population; SLiM `xp`: the first of population B, which had no
sweep). An array holds sites whose minor allele has a frequency of DISC_MAF or
more among those haplotypes, `density` sites per Mb over the whole region:

    random   any of them, nested: a sparser array is part of a denser one
    even     one a bin of equal length, the nearest to the bin's middle
    common   one a bin, the one with the most frequent minor allele

Each array is scanned with houki's defaults (settings `def`) and with options
fitted to its spacing (`fit`, see fitted()). Scores are normalised, and thresholds
taken, from the neutral replicates of the same panel, array and settings.

    python -I prototype/evaluation/arrays.py run HOUKI [--jobs 40] [--match S]
        [--neutral 2000] [--sweeps 250] [--stop "YYYY-MM-DD HH:MM"]
    python -I prototype/evaluation/arrays.py score [--jobs 20]
    python -I prototype/evaluation/arrays.py tables

`run` writes <OUT>/raw/<scenario>/r<first>-<last>.npz and goes on where it
stopped, `score` <OUT>/power.csv and <OUT>/pairs.csv, `tables` prints Markdown.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import datetime
import os
import pathlib
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import metrics as M  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

OUT = pathlib.Path(os.environ.get("ARRAYS_OUT", "bench/results/arrays"))
DISCOVERY = 48
DISC_MAF = 0.05
DENSITIES = (600, 250, 60, 20, 10)
DESIGNS = ("random", "even", "common")
SETTINGS = ("def", "fit")
MSPRIME_FLANK = 2_000_000
CHUNK = 25
HALF = 250_000
CRIT = 2.0
SCORES = ("share", "mean")
BOOT = 1_000
ONE = ("ihs", "nsl", "ihh12", "uihs", "unsl")
TWO = ("xpehh", "xpnsl", "rsb")
# One houki run each: (options, needs two populations, {statistic: (file, score column)}).
PASSES = (
    (["--ihs", "--nsl", "--ihh12"], False,
     {"ihs": ("ihs", "ihs"), "nsl": ("nsl", "nsl"), "ihh12": ("ihh12", "ihh12")}),
    (["--ihs", "--nsl", "--unphased"], False, {"uihs": ("ihs", "ihs"), "unsl": ("nsl", "nsl")}),
    (["--xpehh", "--xpnsl", "--rsb"], True,
     {"xpehh": ("xpehh", "xpehh"), "xpnsl": ("xpnsl", "xpnsl"), "rsb": ("rsb", "rsb")}),
)


# --- scenarios and arrays --------------------------------------------------------


def grid() -> list[S.Scenario]:
    out = [dataclasses.replace(sc, flank=MSPRIME_FLANK) for sc in S.grid() if sc.rates == "human"]
    xp = S.slim_grid() + [S.Scenario("xp", "human", n, "hard", s=s, t_intro=t) for n in S.SIZES for s, t in S.X3_WEAK]
    out += [dataclasses.replace(sc, flank=S.FLANK) for sc in xp if (sc.demography, sc.rates) == ("xp", "human")]
    seen: dict[str, S.Scenario] = {}
    for sc in out:
        seen.setdefault(sc.name, sc)
    return list(seen.values())


def variants() -> list[str]:
    """`all.def` and `<design>.<density>.<settings>`."""
    return ["all.def"] + [f"{d}.{n}.{s}" for d in DESIGNS for n in DENSITIES for s in SETTINGS]


def fitted(density: int) -> list[str]:
    """Options for an array of `density` sites per Mb: longer gaps are allowed,
    and nSL reads about 1 Mb, as iHS does, instead of 100 sites."""
    d = 1_000_000 / density
    return ["--gap-scale", str(round(max(20_000, 5 * d))), "--max-gap", str(round(max(200_000, 20 * d))),
            "--max-extend-nsl", str(min(100, max(5, density)))]


def choose(pos: np.ndarray, maf: np.ndarray, length: int, density: int, design: str, u: np.ndarray) -> np.ndarray:
    """The indices, in order, of the array's sites. `maf` is that of the
    discovery haplotypes and `u` one uniform per site."""
    ok = np.nonzero(maf >= DISC_MAF)[0]
    n = round(density * length / 1e6)
    if design == "random":
        return np.sort(ok[np.argsort(u[ok], kind="stable")[:n]])
    width = length / n
    k = np.minimum((pos[ok] / width).astype(np.int64), n - 1)
    off = np.abs(pos[ok] - (k + 0.5) * width)
    order = np.lexsort((off, k) if design == "even" else (off, -maf[ok], k))
    first = np.ones(len(order), bool)
    first[1:] = k[order][1:] != k[order][:-1]
    return np.sort(ok[order[first]])


# --- one replicate ---------------------------------------------------------------


def genotypes(sc: S.Scenario, rep: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """(positions, sample alleles, discovery alleles, region length); for `xp` the
    sample is A's haplotypes, then B's, and the discovery ones are among B's."""
    if sc.is_slim:
        ts = S.simulate(sc, rep)
    else:
        ts = S.simulate(dataclasses.replace(sc, n_hap=sc.n_hap + DISCOVERY), rep)
    g = ts.genotype_matrix().astype(np.uint8)
    pos = ts.tables.sites.position.astype(np.int64) + 1
    _, first = np.unique(pos, return_index=True)  # a VCF has whole positions
    pos, g = pos[first], g[first]
    length = int(ts.sequence_length)
    if sc.is_slim:
        return pos, g, g[:, sc.n_hap:sc.n_hap + DISCOVERY], length
    return pos, g[:, :sc.n_hap], g[:, sc.n_hap:], length


def vcf_rows(pos: np.ndarray, g: np.ndarray) -> list[bytes]:
    """One VCF row per site, two haplotypes an individual."""
    m = g.shape[1]
    cell = np.empty((len(pos), 2 * m), np.uint8)
    cell[:, 0::2] = g + 48
    cell[:, 1::4] = ord("|")
    cell[:, 3::4] = ord("\t")
    cell[:, -1] = ord("\n")
    return [b"1\t%d\t.\tA\tC\t.\tPASS\t.\tGT\t" % p + row.tobytes() for p, row in zip(pos, cell)]


def header(names: list[str], length: int) -> bytes:
    cols = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names])
    return (f"##fileformat=VCFv4.2\n##contig=<ID=1,length={length}>\n"
            f'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n{cols}\n').encode()


def read_out(path: pathlib.Path, col: str, fcol: str) -> tuple[np.ndarray, ...]:
    """(position, frequency, score) of a houki .out; empty if no locus was kept."""
    if not path.exists():
        return (np.empty(0), np.empty(0), np.empty(0))
    with path.open() as f:
        names = f.readline().split()
        body = f.read()
    if not body.strip():
        return (np.empty(0), np.empty(0), np.empty(0))
    a = np.array(body.split("\n")[:-1] if body.endswith("\n") else body.split("\n"))
    t = np.array([r.split("\t") for r in a])
    i = [names.index(c) for c in ("pos", fcol, col)]
    return tuple(t[:, j].astype(float) for j in i)


def scan(binary: str, vcf: bytes, opts: list[str], pops: list[str] | None) -> dict:
    """{statistic: (position, frequency, score)}. A panel of which houki keeps no
    row gives empty statistics; any other failure is raised."""
    out = {}
    for flags, two, cols in PASSES:
        if two and pops is None:
            continue
        who = [] if pops is None else ["--pop", pops[0]] + (["--ref-pop", pops[1]] if two else [])
        use = opts
        if "--nsl" not in flags and "--xpnsl" not in flags:
            use = [o for i, o in enumerate(opts) if o != "--max-extend-nsl" and opts[i - 1] != "--max-extend-nsl"]
        with tempfile.TemporaryDirectory() as d:
            cmd = [binary, *flags, "-", *who, *use, "--threads", "1", "--no-norm", "--out", f"{d}/x"]
            r = subprocess.run(cmd, input=vcf, capture_output=True)
            if r.returncode:
                raise RuntimeError(f"{' '.join(cmd)}: {r.stderr.decode()[-1500:]}")
            for st, (f, col) in cols.items():
                files = [p for p in pathlib.Path(d).glob("x*.out") if f".{f}." in p.name]
                if len(files) > 1:
                    raise RuntimeError(f"several files for {st}: {files}")
                out[st] = read_out(files[0] if files else pathlib.Path(d) / "none", col, "p1" if two else "freq")
    return out


def replicate(binary: str, sc: S.Scenario, rep: int) -> dict:
    """{variant: {'sites': in the central 2 Mb, statistic: arrays}}."""
    pos, g, disc, length = genotypes(sc, rep)
    f = disc.mean(axis=1)
    maf = np.minimum(f, 1 - f)
    seed = np.random.SeedSequence([*sc.seeds(rep), 11])
    u = np.random.default_rng(seed).random(len(pos))
    names = sum(S.sample_names(sc), [])
    head, rows = header(names, length), vcf_rows(pos, g)
    flank, out = sc.flank, {}
    with tempfile.TemporaryDirectory() as d:
        pops = None
        if sc.is_xp:
            pops = [f"{d}/A", f"{d}/B"]
            for p, who in zip(pops, S.sample_names(sc)):
                pathlib.Path(p).write_text("\n".join(who) + "\n")
        for v in variants():
            if v == "all.def":
                take, opts = np.arange(len(pos)), []
            else:
                design, density, setting = v.split(".")
                take = choose(pos, maf, length, int(density), design, u)
                opts = fitted(int(density)) if setting == "fit" else []
            got = scan(binary, head + b"".join([rows[i] for i in take]), opts, pops)
            p = pos[take]
            res: dict = {"sites": int(((p > flank) & (p <= flank + S.LENGTH)).sum())}
            for st, (at, fr, x) in got.items():
                keep = (at > flank) & (at <= flank + S.LENGTH)
                res[st] = (at[keep] - flank, fr[keep], x[keep])
            out[v] = res
    return out


def run_chunk(binary: str, name: str, first: int, last: int, path: str) -> tuple[str, float]:
    t0, sc = time.time(), by_name()[name]
    reps = [replicate(binary, sc, r) for r in range(first, last)]
    arrays: dict = {}
    for v in variants():
        arrays[f"{v}/sites"] = np.array([r[v]["sites"] for r in reps], np.int32)
        for st in (s for s in ONE + TWO if s in reps[0][v]):
            per = [r[v][st] for r in reps]
            arrays[f"{v}/{st}/offsets"] = np.concatenate([[0], np.cumsum([len(p[0]) for p in per])]).astype(np.int64)
            for i, (k, t) in enumerate((("pos", np.int32), ("freq", np.float32), ("score", np.float32))):
                arrays[f"{v}/{st}/{k}"] = np.concatenate([p[i] for p in per]).astype(t)
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez_compressed(tmp, **arrays)
    os.replace(tmp, p)
    return path, time.time() - t0


def by_name() -> dict[str, S.Scenario]:
    return {sc.name: sc for sc in grid()}


def available(sc: S.Scenario, want: int) -> int:
    """SLiM: no more replicates than there are cached forward runs."""
    if not sc.is_slim:
        return want
    from evaluation import slim

    n = 0
    while n < want and (slim.cache_dir(S.STATS_ROOT, sc) / f"r{n:05d}.trees").exists():
        n += 1
    return n


def cmd_run(a) -> None:
    stop = datetime.datetime.strptime(a.stop, "%Y-%m-%d %H:%M").timestamp() if a.stop else float("inf")
    todo = []
    for sc in grid():
        if a.match and a.match not in sc.name:
            continue
        n = available(sc, a.neutral if sc.is_neutral else a.sweeps)
        for first in range(0, n, CHUNK):
            last = min(n, first + CHUNK)
            p = OUT / "raw" / sc.name / f"r{first:05d}-{last:05d}.npz"
            if not p.exists():
                # All panels grow together, so that a run cut short is still whole.
                todo.append((first / max(n, 1), -sc.n_hap, sc.name, first, last, str(p)))
    todo.sort()
    print(f"{len(todo)} chunks of up to {CHUNK} replicates", flush=True)
    t0, n, it = time.time(), 0, iter(todo)
    with ProcessPoolExecutor(a.jobs) as ex:
        live = set()

        def feed():
            while len(live) < a.jobs and time.time() < stop:
                t = next(it, None)
                if t is None:
                    return
                live.add(ex.submit(run_chunk, a.houki, *t[2:]))

        feed()
        while live:
            f = next(as_completed(live))
            live.remove(f)
            _, sec = f.result()
            n += 1
            if n % 20 == 0:
                print(f"{time.time() - t0:.0f} s: {n} of {len(todo)}, the last took {sec:.0f} s", flush=True)
            feed()
    print(f"END {n} of {len(todo)} chunks, {time.time() - t0:.0f} s", flush=True)


# --- scores ----------------------------------------------------------------------


def load(name: str) -> tuple[np.ndarray, dict]:
    """(replicate numbers, {key: array or list of chunks' arrays})."""
    paths = sorted((OUT / "raw" / name).glob("r*[0-9].npz"))
    reps, out = [], {}
    for p in paths:
        a, b = map(int, p.stem[1:].split("-"))
        reps += range(a, b)
        with np.load(p) as z:
            for k in z.files:
                out.setdefault(k, []).append(z[k])
    got = {}
    for k, v in out.items():
        if k.endswith("/offsets"):
            got[k] = np.concatenate([[0], np.cumsum(np.concatenate([np.diff(x) for x in v]))])
        else:
            got[k] = np.concatenate(v)
    return np.array(reps), got


def region(z: np.ndarray, pos: np.ndarray, off: np.ndarray) -> dict[str, np.ndarray]:
    """{score: value per replicate} over the loci within HALF of the site."""
    n = len(off) - 1
    rep = np.repeat(np.arange(n), np.diff(off))
    ok = ~np.isnan(z) & (np.abs(pos - S.SITE_VCF) <= HALF)
    k = np.bincount(rep[ok], minlength=n)
    share = np.bincount(rep[ok], weights=(z[ok] >= CRIT).astype(float), minlength=n)
    total = np.bincount(rep[ok], weights=z[ok], minlength=n)
    d = np.maximum(k, 1)
    # A one-sided mean can be negative, and no locus is no evidence.
    return {"share": share / d, "mean": np.where(k > 0, total / d, -np.inf), "loci": k}


def scores(data: dict, v: str, st: str, bins: M.Bins | None) -> tuple[dict, M.Bins]:
    key = f"{v}/{st}/"
    freq, x = data[key + "freq"].astype(float), data[key + "score"]
    bins = bins or M.Bins(freq, x, st in M.FREQ_BINNED)
    z = bins.normalise(freq, x)
    z = z if st in M.ONE_SIDED else np.abs(z)
    return region(z, data[key + "pos"], data[key + "offsets"]), bins


def score_panel(null_name: str) -> tuple[list[dict], list[dict]]:
    """Rows of power.csv, and of pairs.csv: the paired difference in power
    between two arrays of one panel and settings, over all of its sweeps."""
    null = by_name()[null_name]
    _, nd = load(null_name)
    sweeps = [(sc, load(sc.name)[1]) for sc in grid() if not sc.is_neutral and sc.null() == null]
    sweeps = [(sc, d) for sc, d in sweeps if d]
    rows, hits = [], {}
    for v in variants():
        for st in (s for s in ONE + TWO if f"{v}/{s}/score" in nd):
            ns, bins = scores(nd, v, st, None)
            per_rep = np.diff(nd[f"{v}/{st}/offsets"])
            for sc, d in sweeps:
                ss, _ = scores(d, v, st, bins)
                for k in SCORES:
                    x = ns[k]
                    thr = float(np.quantile(x, 0.99, method="higher"))
                    hit = ss[k] > thr
                    hits[v, st, k, sc.name] = hit
                    lo, hi = M.wilson(int(hit.sum()), len(hit))
                    rows.append({
                        "panel": null_name, "scenario": sc.name, "group": group(sc), "variant": v, "stat": st,
                        "score": k, "power": hit.mean(), "lo": lo, "hi": hi, "threshold": thr,
                        "fpr": float((x > thr).mean()), "n": len(hit), "n_null": len(x),
                        "sites": float(nd[f"{v}/sites"].mean()), "scored": float(per_rep.mean()),
                        "loci_in_region": float(ns["loci"].mean()), "empty": float((ss["loci"] == 0).mean())})
    pairs = []
    rng = np.random.default_rng(1)
    names = [sc.name for sc, _ in sweeps]
    n = {s: len(next(h for (_, _, _, t), h in hits.items() if t == s)) for s in names}
    draws = {s: rng.integers(0, n[s], (BOOT, n[s])) for s in names}
    stats = sorted({st for _, st, _, _ in hits})

    def compare(a, b, st, k):
        mean, boot = 0.0, np.zeros(BOOT)
        for s in names:
            d = hits[a, st, k, s].astype(float) - hits[b, st, k, s]
            mean += d.mean() / len(names)
            boot += d[draws[s]].mean(axis=1) / len(names)
        lo, hi = np.quantile(boot, (0.025, 0.975))
        pairs.append({"panel": null_name, "a": a, "b": b, "stat": st, "score": k, "diff": mean, "lo": lo, "hi": hi})

    for st in stats:
        for k in SCORES:
            for dens in DENSITIES:
                for s in SETTINGS:
                    for design in DESIGNS:
                        compare(f"{design}.{dens}.{s}", "all.def", st, k)
                    for design in ("even", "common"):
                        compare(f"{design}.{dens}.{s}", f"random.{dens}.{s}", st, k)
                for design in DESIGNS:
                    compare(f"{design}.{dens}.fit", f"{design}.{dens}.def", st, k)
    return rows, pairs


def group(sc: S.Scenario) -> str:
    """The groups of research.md Table 2; every sweep of `xp` is one."""
    if sc.is_slim:
        return "two populations"
    if sc.kind == "soft":
        return f"soft from {sc.start_freq:.0%}"
    if sc.end_freq != S.COMPLETE:
        return "ongoing"
    return "old" if sc.age else "complete"


def cmd_score(a) -> None:
    names = [sc.name for sc in grid() if sc.is_neutral and (OUT / "raw" / sc.name).is_dir()]
    rows, pairs = [], []
    with ProcessPoolExecutor(a.jobs) as ex:
        for r, p in ex.map(score_panel, names):
            rows += r
            pairs += p
    for name, part in (("power", rows), ("pairs", pairs)):
        with (OUT / f"{name}.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(part[0]))
            w.writeheader()
            w.writerows(part)
    print(f"{len(rows)} rows of power, {len(pairs)} of pairs under {OUT}")


def cmd_tables(_) -> None:
    """The tables of research.md 3.53. A cell holds 100 / 1,000 haplotypes."""
    rows = list(csv.DictReader((OUT / "power.csv").open()))
    cell: dict = {}
    for r in rows:
        cell.setdefault((r["panel"], r["variant"], r["stat"], r["score"]), []).append(r)
    single = [[p for p in {r["panel"] for r in rows} if not p.startswith("xp") and f"-n{n}-" in p] for n in S.SIZES]
    double = [[p for p in {r["panel"] for r in rows} if p.startswith("xp") and f"-n{n}-" in p] for n in S.SIZES]

    def mean(panels, v, st, k, col="power", grp=None):
        x = [float(r[col]) for p in panels for r in cell[p, v, st, k] if grp in (None, r["group"])]
        return float(np.mean(x))

    def table(title, head, body):
        print(f"\n{title}\n\n| " + " | ".join(head) + " |\n|" + "---|" * len(head))
        for b in body:
            print("| " + " | ".join(b) + " |")

    def lines():
        """(variant, name of the sites, settings): `fit` where it differs from `def`."""
        yield "all.def", "all", "default"
        for d in DESIGNS:
            for n in DENSITIES:
                yield f"{d}.{n}.def", f"{d} {n}", "default"
                if fitted(n) != fitted(1_000):
                    yield f"{d}.{n}.fit", f"{d} {n}", "fitted"

    def both(sizes, v, st, k, grp=None):
        return "/".join(f"{mean(p, v, st, k, grp=grp):.2f}" for p in sizes)

    def scored(sizes, v, st):
        return f"{100 * np.mean([mean(p, v, st, 'share', 'scored') / mean(p, v, st, 'share', 'sites') for p in sizes]):.0f}"

    table("Sites and loci, one population", ["sites", "settings", "sites per Mb", "loci near", *ONE],
          [[name, s, f"{np.mean([mean(p, v, 'ihs', 'share', 'sites') for p in single]) / (S.LENGTH / 1e6):.0f}",
            f"{np.mean([mean(p, v, 'uihs', 'share', 'loci_in_region') for p in single]):.0f}",
            *(scored(single, v, st) for st in ONE)] for v, name, s in lines()])
    for k in SCORES:
        table(f"Power, one population, {k}", ["sites", "settings", *ONE],
              [[name, s, *(both(single, v, st, k) for st in ONE)] for v, name, s in lines()])
        table(f"Power, two populations, {k}", ["sites", "settings", "ihs", "nsl", "ihh12", *TWO],
              [[name, s, *(both(double, v, st, k) for st in ("ihs", "nsl", "ihh12", *TWO))] for v, name, s in lines()])
    groups = list(dict.fromkeys(r["group"] for r in rows if r["panel"] in single[0]))
    for k in SCORES:
        table(f"Power by sweep, one population, fitted settings, {k}", ["sweep", "sites", *ONE],
              [[g, v.rsplit(".", 1)[0].replace(".", " "), *(both(single, v, st, k, g) for st in ONE)] for g in groups
               for v in ["all.def"] + [f"{d}.{n}.fit" for d in ("even", "common") for n in (250, 60, 20)]])
    table("Realised FPR of the share in %, lowest and highest over the panels", ["sites", "settings", *ONE, *TWO],
          [[name, s, *("{:.2f} to {:.2f}".format(*(100 * f([float(c[0]["fpr"]) for (_, w, t, k), c in cell.items()
                                                          if (w, t, k) == (v, st, "share")]) for f in (min, max)))
                       for st in ONE + TWO)] for v, name, s in lines()])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("houki")
    p.add_argument("--jobs", type=int, default=40)
    p.add_argument("--match", default="")
    p.add_argument("--neutral", type=int, default=2000)
    p.add_argument("--sweeps", type=int, default=250)
    p.add_argument("--stop", default="")
    p.set_defaults(f=cmd_run)
    p = sub.add_parser("score")
    p.add_argument("--jobs", type=int, default=20)
    p.set_defaults(f=cmd_score)
    sub.add_parser("tables").set_defaults(f=cmd_tables)
    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
