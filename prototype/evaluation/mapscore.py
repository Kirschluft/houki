"""iHS on a genetic map: false positives and power with the map, a rate
floor and changes to the score (docs/research.md, the section on scoring
iHS on a map).

The regions of Sections 3.14 and 3.15 again (scenarios.rmap_grid: human
rates, constant size, 1 Mb flanks, a null and seven sweeps per map; the
seeds do not hold the map given to houki, so these are the same
replicates), each read four ways with both integrals kept:

    none    no map, distances in base pairs
    map     the replicate's true map (`--map`)
    f05     the map with `--map-floor 0.05`
    f20     the map with `--map-floor 0.2`

and unphased iHS read as none, map and f05. Scored as Section 3.15: every
set is normalised and thresholded on the neutral set of its genome under
the same setting, the uniform map (u) for the cold stretch, any segment of
the pedigree map (d) for its tenths; the region score is the share of loci
within 250 kb of the site with |z| >= 2. For a neutral set the share of
regions above the genome's 1% threshold is its false-positive rate, for a
sweep set its power.

Settings of the score, on the map reading unless named:

    const C   log10((iHH1 + e) / (iHH0 + e)), e = C x the median integral
              of the genome's neutral set
    drop      loci left out whose smaller integral is below 5% of its
              median in the genome's neutral set
    classes   z within five classes of the map's rate at the locus (below
              0.05, 0.2, 0.5 and 2 cM/Mb, and above), on the map and on f05

    python3 -m prototype.evaluation.mapscore run ROOT BINARY JOBS [NEUTRAL SWEEP] [--max-gap BP]
    python3 -m prototype.evaluation.mapscore eval ROOT

run writes ROOT/raw/<scenario>/r<first>-<last>.npz (resumes); eval prints
the tables and writes ROOT/report.md. --max-gap goes to every houki run (0 turns
the rule off; the default is houki's, 200 kb): a strong sweep can leave a gap
that long, and the loci whose curves cross it are not written. One ROOT holds
one such setting.
"""

from __future__ import annotations

import copy
import csv
import dataclasses
import os
import pathlib
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from . import metrics as M
from . import run as R
from . import scenarios as S

MAPS = ("u", "cold", "d", "dlo", "dmid")
GENOME = {"u": "u", "cold": "u", "d": "d", "dlo": "d", "dmid": "d"}
READINGS = {"none": [], "map": ["MAP"], "f05": ["MAP", "--map-floor", "0.05"],
            "f20": ["MAP", "--map-floor", "0.2"]}
UNPHASED = ("none", "map", "f05")
CHUNK = 100
FPR = 0.01
SCORE = "frac2@250kb"
RATE_EDGES = (0.05, 0.2, 0.5, 2.0)  # cM/Mb over the human mean, 1 cM/Mb
DROP = 0.05
CONSTS = (0.01, 0.05, 0.2)
COLS = ("pos", "dac", "score", "ihh1", "ihh0", "rel")
DTYPES = {"pos": np.int32, "dac": np.uint16, "score": np.float32, "ihh1": np.float32,
          "ihh0": np.float32, "rel": np.float32}


def grid() -> list[S.Scenario]:
    """rmap_grid's scenarios on MAPS, named without a map setting."""
    return [sc for sc in S.rmap_grid() if sc.rmap in MAPS]


def rel_rate(sc: S.Scenario, rep: int, pos: np.ndarray) -> np.ndarray:
    """The rate of the map's interval at each VCF position (flanked
    coordinates), over the uniform rate."""
    rm = S.rate_map(sc, rep)
    if rm is None:
        return np.ones(len(pos))
    k = np.clip(np.searchsorted(rm.position, pos - 1, side="right") - 1, 0, len(rm.rate) - 1)
    return np.asarray(rm.rate)[k] / S.RECOMBINATION


def read(binary: str, flags: list[str], vcf: bytes, n_hap: int, both: bool) -> dict:
    text, _ = R.houki(binary, flags, vcf)
    cols = ["pos", "freq", "ihs"] + (["ihh1", "ihh0"] if both else [])
    c = R.parse(text, cols)
    d = {"pos": c["pos"], "dac": np.rint(c["freq"] * n_hap), "score": c["ihs"]}
    if both:
        d |= {"ihh1": c["ihh1"], "ihh0": c["ihh0"]}
    return d


def run_replicate(binary: str, sc: S.Scenario, rep: int, gap: tuple[str, ...] = ()) -> dict:
    """{"ihs.<reading>" | "uihs.<reading>": columns} of one replicate, the
    central LENGTH only, at the usual coordinates. `gap`: the --max-gap flags."""
    ts = S.simulate(sc, rep)
    vcf = R.vcf_bytes(ts)
    out = {}
    with tempfile.TemporaryDirectory() as d:
        path = pathlib.Path(d) / "map.txt"
        path.write_text(S.genetic_map(dataclasses.replace(sc, gmap="t"), rep))
        for st, flags, names in (("ihs", ["--ihs"], READINGS), ("uihs", ["--ihs", "--unphased"], UNPHASED)):
            for name in names:
                extra = ["--map", str(path)] + READINGS[name][1:] if READINGS[name] else []
                r = read(binary, flags + extra + list(gap), vcf, sc.n_hap, st == "ihs")
                r["rel"] = rel_rate(sc, rep, r["pos"].astype(np.int64))
                keep = (r["pos"] > sc.flank) & (r["pos"] <= sc.flank + S.LENGTH)
                r = {k: v[keep] for k, v in r.items()}
                r["pos"] = r["pos"] - sc.flank
                out[f"{st}.{name}"] = r
    return out


def run_chunk(binary: str, name: str, first: int, last: int, path: str,
              gap: tuple[str, ...] = ()) -> tuple[str, float]:
    t0 = time.time()
    sc = S.by_name(name)
    rows = [run_replicate(binary, sc, r, gap) for r in range(first, last)]
    arrays: dict[str, np.ndarray] = {}
    for key in rows[0]:
        per = [r[key] for r in rows]
        arrays[f"{key}.offsets"] = np.concatenate([[0], np.cumsum([len(p["pos"]) for p in per])]).astype(np.int64)
        for col in COLS:
            if col in per[0]:
                arrays[f"{key}.{col}"] = np.concatenate([p[col] for p in per]).astype(DTYPES[col])
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez(tmp, **arrays)
    os.replace(tmp, p)
    return path, time.time() - t0


def run(binary: str, root: pathlib.Path, jobs: int, neutral: int, sweep: int,
        gap: tuple[str, ...] = ()) -> int:
    todo = []
    for sc in grid():
        n = neutral if sc.is_neutral else sweep
        for first in range(0, n, CHUNK):
            path = root / "raw" / sc.name / f"r{first:05d}-{min(first + CHUNK, n):05d}.npz"
            if not path.exists():
                todo.append((sc.name, first, min(first + CHUNK, n), str(path)))
    t0 = time.time()
    with ProcessPoolExecutor(jobs) as ex:
        futs = [ex.submit(run_chunk, binary, *t, gap) for t in todo]
        for i, f in enumerate(as_completed(futs), 1):
            path, dt = f.result()
            if i % 20 == 0 or i == len(futs):
                print(f"[{i}/{len(futs)}] {pathlib.Path(path).parent.name} {dt:.0f}s "
                      f"({time.time() - t0:.0f}s elapsed)", flush=True)
    return len(todo)


def load(root: pathlib.Path, sc: S.Scenario, key: str) -> dict:
    files = sorted((root / "raw" / sc.name).glob("r*.npz"))
    if not files:
        raise FileNotFoundError(root / "raw" / sc.name)
    parts = [np.load(f) for f in files]
    lens = np.concatenate([np.diff(p[f"{key}.offsets"]) for p in parts])
    d = {"offsets": np.concatenate([[0], np.cumsum(lens)])}
    for col in COLS:
        if f"{key}.{col}" in parts[0]:
            d[col] = np.concatenate([p[f"{key}.{col}"] for p in parts])
    return d


# --- the settings of the score ---------------------------------------------------


def rate_class(rel: np.ndarray) -> np.ndarray:
    return np.digitize(rel, RATE_EDGES)


class Setting:
    """One way to score: the reading it takes, the score it standardises, and
    the classes it standardises within. `fit` takes the genome's neutral set."""

    def __init__(self, label: str, reading: str, const: float = 0.0, drop: float = 0.0,
                 classes: bool = False, st: str = "ihs"):
        self.label, self.reading, self.const, self.drop, self.classes, self.st = (
            label, reading, const, drop, classes, st)

    @property
    def key(self) -> str:
        return f"{self.st}.{self.reading}"

    def raw(self, d: dict) -> np.ndarray:
        x = d["score"].astype(np.float64)
        if self.const:
            a, b = d["ihh1"].astype(np.float64), d["ihh0"].astype(np.float64)
            x = np.log10((a + self.e) / (b + self.e))
        if self.drop:
            x = np.where(np.minimum(d["ihh1"], d["ihh0"]) < self.bar, np.nan, x)
        return x

    def fit(self, null: dict, n_hap: int) -> None:
        if self.const:
            self.e = self.const * float(np.median(np.concatenate([null["ihh1"], null["ihh0"]])))
        if self.drop:
            self.bar = self.drop * float(np.median(np.minimum(null["ihh1"], null["ihh0"])))
        x, f = self.raw(null), M.freq(null, n_hap)
        cls = rate_class(null["rel"]) if self.classes else np.zeros(len(x), np.int64)
        ok = ~np.isnan(x)
        self.bins = {c: M.Bins(f[ok & (cls == c)], x[ok & (cls == c)], True) for c in np.unique(cls[ok])}

    def signal(self, d: dict, n_hap: int) -> np.ndarray:
        """|z| per locus; NaN where the locus is left out or its class has no
        neutral loci."""
        x, f = self.raw(d), M.freq(d, n_hap)
        cls = rate_class(d["rel"]) if self.classes else np.zeros(len(x), np.int64)
        z = np.full(len(x), np.nan)
        for c, b in self.bins.items():
            s = (cls == c) & ~np.isnan(x)
            z[s] = b.normalise(f[s], x[s])
        return np.abs(z)


def settings() -> list[Setting]:
    out = [Setting("no map", "none"), Setting("the map", "map"),
           Setting("floor 0.05", "f05"), Setting("floor 0.2", "f20")]
    out += [Setting(f"map, constant {c:g}", "map", const=c) for c in CONSTS]
    out += [Setting("map, small integrals left out", "map", drop=DROP),
            Setting("map, rate classes", "map", classes=True),
            Setting("floor 0.05, rate classes", "f05", classes=True),
            Setting("no map, rate classes", "none", classes=True)]
    out += [Setting("unphased, no map", "none", st="uihs"), Setting("unphased, the map", "map", st="uihs"),
            Setting("unphased, floor 0.05", "f05", st="uihs")]
    return out


def region_scores(d: dict, a: np.ndarray) -> np.ndarray:
    return M.replicate_scores("ihs", d, a)[SCORE]


def evaluate(root: pathlib.Path) -> list[dict]:
    """One row per size, setting, map and kind (neutral or the mean of the
    sweeps): the share of regions above the genome's 1% threshold, and the
    share of the no-map reading's loci the setting scores."""
    rows = []
    scs = grid()
    for n in S.SIZES:
        mine = [sc for sc in scs if sc.n_hap == n]
        nulls = {sc.rmap: sc for sc in mine if sc.is_neutral}
        base = {(st, sc.name): len(load(root, sc, f"{st}.none")["pos"])
                for st in ("ihs", "uihs") for sc in mine}
        for proto in settings():
            fitted, thr = {}, {}
            for g in ("u", "d"):
                null = load(root, nulls[g], proto.key)
                st = copy.copy(proto)
                st.fit(null, n)
                fitted[g] = st
                thr[g] = float(np.quantile(region_scores(null, st.signal(null, n)), 1 - FPR))
            for sc in mine:
                g = GENOME[sc.rmap]
                d = load(root, sc, proto.key)
                a = fitted[g].signal(d, n)
                rs = region_scores(d, a)
                rows.append({"n": n, "setting": proto.label, "map": sc.rmap,
                             "kind": "neutral" if sc.is_neutral else sc.name,
                             "rate": float(np.mean(rs > thr[g])), "reps": len(rs),
                             "kept": float((~np.isnan(a)).sum() / max(base[(proto.st, sc.name)], 1))})
    return rows


MAP_LABEL = {"u": "uniform", "cold": "cold stretch", "d": "pedigree, any segment",
             "dlo": "pedigree, lowest tenth", "dmid": "pedigree, middle tenth"}


def report(rows: list[dict]) -> str:
    sizes = sorted({r["n"] for r in rows})
    labels = list(dict.fromkeys(r["setting"] for r in rows))
    out = []

    def cell(setting, m, neutral, field="rate"):
        vals = []
        for n in sizes:
            rs = [r[field] for r in rows if r["n"] == n and r["setting"] == setting and r["map"] == m
                  and (r["kind"] == "neutral") == neutral]
            vals.append(f"{np.mean(rs):.3f}" if rs else "-")
        return "/".join(vals)

    for title, neutral, maps in (("Share of neutral regions above the genome's 1% threshold", True,
                                  ("u", "cold", "d", "dlo", "dmid")),
                                 ("Power, mean of seven sweeps", False, ("u", "cold", "dlo", "dmid"))):
        out.append(f"\n{title}, {' / '.join(str(n) for n in sizes)} haplotypes\n")
        out.append("| setting | " + " | ".join(MAP_LABEL[m] for m in maps) + " |")
        out.append("|---|" + "---|" * len(maps))
        for s in labels:
            out.append(f"| {s} | " + " | ".join(cell(s, m, neutral) for m in maps) + " |")
    out.append("\nLoci scored relative to the reading without a map (neutral sets)\n")
    maps = ("u", "cold", "d", "dlo", "dmid")
    out.append("| setting | " + " | ".join(MAP_LABEL[m] for m in maps) + " |")
    out.append("|---|" + "---|" * len(maps))
    for s in labels:
        out.append(f"| {s} | " + " | ".join(cell(s, m, True, "kept") for m in maps) + " |")
    return "\n".join(out) + "\n"


def main(argv: list[str]) -> None:
    gap: tuple[str, ...] = ()
    if "--max-gap" in argv[:-1]:
        i = argv.index("--max-gap")
        gap, argv = ("--max-gap", argv[i + 1]), argv[:i] + argv[i + 2:]
    if len(argv) in (4, 6) and argv[0] == "run":
        neutral, sweep = (int(argv[4]), int(argv[5])) if len(argv) == 6 else (2000, 500)
        print(run(argv[2], pathlib.Path(argv[1]), int(argv[3]), neutral, sweep, gap), "chunks")
        return
    if len(argv) == 2 and argv[0] == "eval":
        root = pathlib.Path(argv[1])
        rows = evaluate(root)
        text = report(rows)
        (root / "report.md").write_text(text)
        with open(root / "metrics.csv", "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")  # setting labels hold commas
            w.writerow(("n", "setting", "map", "kind", "rate", "reps", "kept"))
            for r in rows:
                w.writerow((r["n"], r["setting"], r["map"], r["kind"], f"{r['rate']:.6f}", r["reps"],
                            f"{r['kept']:.6f}"))
        print(text)
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
