"""Genotyping arrays on real genomes: which windows of a whole genome's scan an
array still names. Arrays and settings are those of arrays.py.

chicken   98 haplotypes, discovery among 48 of the red junglefowl
human     YRI, with CEU as the reference; discovery among the first 48 of CEU

    python -I prototype/evaluation/arrays_real.py run HOUKI [--jobs 6] [--nsl-limit]
    python -I prototype/evaluation/arrays_real.py tables
    python -I prototype/evaluation/arrays_real.py tables-nsl

`run` writes <OUT>/<panel>/<chromosome>.npz. Of a chromosome whose file exists it
computes only the variants the file lacks and writes the file again, whole, with
what it had; one with every variant is skipped. `tables` prints Markdown and
writes <OUT>/agreement.csv. `--nsl-limit` adds the variants of nSL's site limit
(nsl_variants()); `tables-nsl` writes <OUT>/tables_nsl.md. Needs bcftools. A job of `run`
needs up to 25 GB of memory (chromosome 1), as it holds every variant's scores
until it writes them, so set --jobs by the machine's: the first jobs are the
largest chromosomes, and six of them need about 150 GB.

A chromosome's length here is its last kept site, not the assembly's, so the
array's bins span the sites and not the telomeres. That shortens a sparse
array by the unsequenced ends.
"""

from __future__ import annotations

import argparse
import csv
import os
import pathlib
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import arrays as A  # noqa: E402
from evaluation import metrics as M  # noqa: E402

OUT = pathlib.Path(os.environ.get("ARRAYS_REAL_OUT", "bench/results/arrays_real"))
CHICKEN, RJF = "data/ixworth.phased.vcf.gz", "data/rjf.phased.vcf.gz"
KG = "data/bench/1kGP"
PANELS = {
    "chicken": [str(c) for c in [*range(1, 29), *range(30, 34)]],
    "human": [f"chr{c}" for c in range(1, 23)],
}
WINDOW = 500_000
MIN_LOCI = 100
# The fitted bundle of A.fitted() taken apart, on the sparse random and even
# designs: each setting alone. At 600 and 250 sites per Mb the bundle equals the
# defaults, and the common design is the design axis, not this one.
PARTS = {"gsc": "--gap-scale", "mgp": "--max-gap", "nex": "--max-extend-nsl"}
PART_DESIGNS = ("random", "even")
PART_DENSITIES = (60, 20, 10)
# `nex` (--max-extend-nsl) can move only nSL, unphased nSL and XP-nSL (main.rs:
# nsl(), unphased(true, ..), xpnsl()). Every pass of arrays.PASSES carries one
# of them, so arrays.scan() hands the flag to the whole pass and iHS, iHH12,
# unphased iHS, XP-EHH and Rsb ignore it: their columns of `nex` repeat `def`.
NEX_MOVES = ("nsl", "unsl", "xpnsl")
LABELS = {"def": "default", "gsc": "gap-scale", "mgp": "max-gap", "nex": "max-ext-nSL", "fit": "fitted",
          "x200": "limit 200", "mgp200": "max-gap, limit 200", "mgpk": "max-gap, fitted limit"}
# nSL's site limit (--max-extend-nsl) of 200, as `--recommended` sets it, on the
# sparse designs: `x200` alone at every density and on the full panel (`all.x200`),
# and with the bundle's --max-gap and either 200 (`mgp200`) or the bundle's limit
# (`mgpk`) at the sparse densities. Computed only with `run --nsl-limit`.
NSL_LIMIT = 200
NSL_STATS = ("nsl", "unsl", "xpnsl")
MIN_HAVE = 5  # loci for a window to count in `have5`


def part_variants() -> list[str]:
    """`<design>.<density>.<gsc|mgp|nex>`, the variants beyond those of arrays.py."""
    return [f"{d}.{n}.{s}" for d in PART_DESIGNS for n in PART_DENSITIES for s in PARTS]


def nsl_variants() -> list[str]:
    """The variants of `run --nsl-limit`: `all.x200`, `<design>.<density>.x200`
    and `<design>.<density>.<mgp200|mgpk>`."""
    return (["all.x200"] + [f"{d}.{n}.x200" for d in PART_DESIGNS for n in A.DENSITIES]
            + [f"{d}.{n}.{s}" for d in PART_DESIGNS for n in PART_DENSITIES for s in ("mgp200", "mgpk")])


def all_variants(nsl: bool = False) -> list[str]:
    return A.variants() + part_variants() + (nsl_variants() if nsl else [])


def parse(v: str) -> tuple[str, int, str]:
    """(design, density, setting) of a variant; `all.<setting>` has design `all`, density 0."""
    p = v.split(".")
    return (p[0], 0, p[1]) if p[0] == "all" else (p[0], int(p[1]), p[2])


def options(density: int, setting: str) -> list[str]:
    """Houki's options for an array of `density` sites per Mb (any for `def`, `x200`).
    A part is the bundle's flag and value for it, taken from A.fitted(); `mgp200`
    and `mgpk` are its --max-gap with limit 200 or the bundle's limit."""
    if setting == "def":
        return []
    if setting == "x200":
        return ["--max-extend-nsl", str(NSL_LIMIT)]
    bundle = A.fitted(density)

    def flag(name: str) -> list[str]:
        i = bundle.index(name)
        return bundle[i:i + 2]

    if setting == "fit":
        return bundle
    if setting == "mgp200":
        return flag("--max-gap") + ["--max-extend-nsl", str(NSL_LIMIT)]
    if setting == "mgpk":
        return flag("--max-gap") + flag("--max-extend-nsl")
    return flag(PARTS[setting])


def gap_stats(pos: np.ndarray) -> np.ndarray:
    """[median distance in bp between consecutive sites, number of sites]; the median is NaN below two sites."""
    return np.array([np.median(np.diff(pos)) if len(pos) > 1 else np.nan, len(pos)], np.float64)


def discovery_freq(body: list[bytes], other: list[bytes], d: np.ndarray) -> np.ndarray:
    """Alternate allele frequency of each row of `body` among the first A.DISCOVERY
    haplotypes of the RJF rows `other` (alleles `d`); 0 for a site the RJF lack."""
    f = dict(zip(map(key, other), d[:, :A.DISCOVERY].mean(axis=1)))
    return np.array([f.get(key(b), 0.0) for b in body])


def rows(path: str, chrom: str, samples: str | None = None) -> tuple[list[str], list[bytes], np.ndarray]:
    """(sample names, VCF rows cut to nine plain columns and GT, alleles by row and haplotype)."""
    cmd = ["bcftools", "view", "-r", chrom, "-m2", "-M2", "-v", "snps", *(["-S", samples] if samples else []), path]
    p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    r = subprocess.run(["bcftools", "annotate", "-x", "INFO,^FORMAT/GT", "-"], stdin=p1.stdout, capture_output=True)
    if p1.wait() or r.returncode:
        raise RuntimeError(f"bcftools on {path} {chrom}: {r.stderr.decode()[-500:]}")
    names, body = [], []
    for line in r.stdout.split(b"\n"):
        if line.startswith(b"#CHROM"):
            names = line.decode().split("\t")[9:]
        elif line and not line.startswith(b"#"):
            body.append(line + b"\n")
    width = 4 * len(names)
    gt = np.frombuffer(b"".join(b[-width:] for b in body), np.uint8).reshape(len(body), width)
    if not (gt[:, 1::4] == ord("|")).all():
        raise RuntimeError(f"{path} {chrom}: genotypes that are not phased and plain")
    g = np.stack([gt[:, 0::4], gt[:, 2::4]], axis=2).reshape(len(body), -1) - 48
    if g.max() > 1:
        raise RuntimeError(f"{path} {chrom}: alleles other than 0 and 1")
    return names, body, g


def key(row: bytes) -> tuple:
    c = row.split(b"\t", 5)
    return int(c[1]), c[3], c[4]


def names_of(path: str) -> list[str]:
    return [w.split()[0] for w in pathlib.Path(path).read_text().splitlines() if w.strip() and w[0] != "#"]


def load(panel: str, chrom: str):
    """(positions, rows, discovery minor allele frequency, sample names, populations)."""
    if panel == "chicken":
        names, body, _ = rows(CHICKEN, chrom)
        _, other, d = rows(RJF, chrom)
        freq, pops = discovery_freq(body, other, d), None
    else:
        names, body, g = rows(f"{KG}/YRI_CEU.{chrom}.snps.vcf.gz", chrom)
        pops = [names_of(f"{KG}/YRI.unrelated.txt"), names_of(f"{KG}/CEU.unrelated.txt")]
        i = [names.index(s) for s in pops[1][:A.DISCOVERY // 2]]
        freq = g[:, [2 * k + h for k in i for h in (0, 1)]].mean(axis=1)
    pos = np.array([key(b)[0] for b in body])
    _, first, n = np.unique(pos, return_index=True, return_counts=True)
    first = first[n == 1]  # a position with several rows is left out
    return pos[first], [body[i] for i in first], np.minimum(freq, 1 - freq)[first], names, pops


def path_of(panel: str, chrom: str) -> pathlib.Path:
    return OUT / panel / f"{chrom}.npz"


def present(path: pathlib.Path) -> set[str]:
    """The variants a chromosome's file holds: those with a `<variant>/sites`."""
    if not path.exists():
        return set()
    with np.load(path) as z:
        return {k[:-len("/sites")] for k in z.files if k.endswith("/sites")}


def missing(panel: str, chrom: str, nsl: bool = False) -> list[str]:
    have = present(path_of(panel, chrom))
    return [v for v in all_variants(nsl) if v not in have]


def scan_chromosome(binary: str, panel: str, chrom: str, nsl: bool = False) -> tuple[str, float]:
    t0 = time.time()
    dest = path_of(panel, chrom)
    todo = missing(panel, chrom, nsl)
    out: dict = {}
    if dest.exists():  # what the file has stays as it is
        with np.load(dest) as z:
            out = {k: z[k] for k in z.files}
    pos, body, maf, names, pops = load(panel, chrom)
    length = int(pos[-1])
    head = A.header(names, length).replace(b"ID=1,", f"ID={chrom},".encode())
    u = np.random.default_rng([11, PANELS[panel].index(chrom)]).random(len(pos))
    for design in A.DESIGNS:  # every array's gaps, whenever the chromosome is loaded
        for density in A.DENSITIES:
            take = A.choose(pos, maf, length, density, design, u)
            out[f"gaps/{design}.{density}"] = gap_stats(pos[take])
    with tempfile.TemporaryDirectory() as d:
        files = None
        if pops:
            files = [f"{d}/A", f"{d}/B"]
            for p, who in zip(files, pops):
                pathlib.Path(p).write_text("\n".join(who) + "\n")
        for v in todo:
            take, opts = np.arange(len(pos)), []
            design, density, setting = parse(v)
            opts = options(density, setting)
            if design != "all":
                take = A.choose(pos, maf, length, density, design, u)
            out[f"{v}/sites"] = np.array(len(take))
            for st, got in A.scan(binary, head + b"".join([body[i] for i in take]), opts, files).items():
                for k, x, t in zip(("pos", "freq", "score"), got, (np.int32, np.float32, np.float32)):
                    out[f"{v}/{st}/{k}"] = x.astype(t)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(f"{chrom}.tmp.npz")
    np.savez(tmp, **out)
    os.replace(tmp, dest)
    return f"{panel} {chrom}", time.time() - t0


def cmd_run(a) -> None:
    todo = []
    for p, cs in PANELS.items():
        for c in cs:
            if missing(p, c, a.nsl_limit):
                todo.append((p, c))
            else:
                print(f"{p} {c}: every variant is there, skipped", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(a.jobs) as ex:
        for i, f in enumerate(as_completed([ex.submit(scan_chromosome, a.houki, p, c, a.nsl_limit) for p, c in todo]), 1):
            name, sec = f.result()
            print(f"{time.time() - t0:.0f} s: {i} of {len(todo)}, {name} took {sec:.0f} s", flush=True)
    print("END", flush=True)


def chromosome_windows(d: dict) -> int:
    """The windows a chromosome takes in the genome's index: enough for the last
    locus of any scan of it, as the two-population ones can reach past iHS's."""
    return max(int(x.max(initial=0)) for k, x in d.items() if k.endswith("/pos")) // WINDOW + 2


def windows(parts: list, v: str, st: str) -> tuple[np.ndarray, np.ndarray]:
    """(mean score, loci) of every window of the genome, normalised over the genome."""
    freq = np.concatenate([z[f"{v}/{st}/freq"] for z, _ in parts]).astype(float)
    x = np.concatenate([z[f"{v}/{st}/score"] for z, _ in parts])
    z = M.Bins(freq, x, st in M.FREQ_BINNED).normalise(freq, x) if len(x) else x
    z = z if st == "ihh12" else np.abs(z)
    first = np.cumsum([0] + [n for _, n in parts])
    for p, n in parts:
        assert p[f"{v}/{st}/pos"].max(initial=0) // WINDOW < n, f"{v}/{st}: a locus past its chromosome's windows"
    at = np.concatenate([p[f"{v}/{st}/pos"] // WINDOW + first[i] for i, (p, _) in enumerate(parts)]).astype(np.int64)
    ok = ~np.isnan(z)
    n = np.bincount(at[ok], minlength=first[-1])
    return np.bincount(at[ok], weights=z[ok], minlength=first[-1]) / np.maximum(n, 1), n


def agreement(full: np.ndarray, array: np.ndarray, has: np.ndarray, has5: np.ndarray | None = None) -> dict:
    """The array's windows against the full scan's. A window without a locus ranks
    last. `has5` marks the windows with MIN_HAVE loci or more (`have5` is NaN without it)."""
    array = np.where(has, array, -np.inf)
    n = len(full)
    top = lambda x, share: set(np.argsort(-x, kind="stable")[:max(1, round(share * n))])  # noqa: E731
    want = top(full, 0.01)
    r = np.corrcoef(rankdata(full[has]), rankdata(array[has]))[0, 1] if has.sum() > 2 else float("nan")
    named = {i for i in top(array, 0.05) if has[i]}
    one = {i for i in top(array, 0.01) if has[i]}
    return {"windows": n, "have": has.mean(), "have5": has5.mean() if has5 is not None else float("nan"),
            "r": r, "top1": len(want & one) / len(want),
            "top5": len(want & named) / len(want)}


def cmd_tables(_) -> None:
    out, covered = [], []
    for panel, chroms in PANELS.items():
        parts = []
        for c in chroms:
            with np.load(OUT / panel / f"{c}.npz") as z:
                d = {k: z[k] for k in z.files}
            parts.append((d, chromosome_windows(d)))
        stats = A.ONE + (A.TWO if panel == "human" else ())
        full = {st: windows(parts, "all.def", st) for st in stats}
        variants = [v for v in A.variants()[1:] + part_variants() if all(f"{v}/sites" in d for d, _ in parts)]
        for v in variants:
            for st in stats:
                w, n = windows(parts, v, st)
                use = full[st][1] >= MIN_LOCI
                out.append({"panel": panel, "variant": v, "stat": st, **agreement(full[st][0][use], w[use], n[use] > 0, n[use] >= MIN_HAVE),
                            "sites": sum(int(d[f"{v}/sites"]) for d, _ in parts)})
        for name, col in (("Rank correlation of the windows", "r"), ("Top 1% kept in the top 1% / top 5%", "top")):
            print(f"\n{panel}: {name}\n\n| sites | settings | number | " + " | ".join(stats) + " |\n|" + "---|" * (3 + len(stats)))
            for v in A.variants()[1:]:
                design, density, s = v.split(".")
                if s == "fit" and A.fitted(int(density)) == A.fitted(1_000):
                    continue
                here = {r["stat"]: r for r in out if (r["panel"], r["variant"]) == (panel, v)}
                cells = [f"{here[st]['r']:.2f}" if col == "r" else f"{here[st]['top1']:.2f}/{here[st]['top5']:.2f}" for st in stats]
                print(f"| {design} {density} | {'fitted' if s == 'fit' else 'default'} | {here['ihs']['sites']:,} | " + " | ".join(cells) + " |")
        print("\nWindows:", {st: int((full[st][1] >= MIN_LOCI).sum()) for st in stats})
        covered.append((panel, stats, {(r["variant"], r["stat"]): r["have"] for r in out if r["panel"] == panel}))
    for panel, stats, have in covered:
        if not all((f"{d}.{n}.{s}", "ihs") in have for d in PART_DESIGNS for n in PART_DENSITIES for s in PARTS):
            continue  # a run that did not take the settings apart
        print(f"\n{panel}: Share of windows with a locus, by the settings taken apart\n\n"
              "| sites | settings | " + " | ".join(stats) + " |\n|" + "---|" * (2 + len(stats)))
        for d in PART_DESIGNS:
            for n in PART_DENSITIES:
                for s in ("def", *PARTS, "fit"):
                    print(f"| {d} {n} | {LABELS[s]} | " + " | ".join(f"{have[f'{d}.{n}.{s}', st]:.2f}" for st in stats) + " |")
    with (OUT / "agreement.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)


def weighted_median(x: np.ndarray, w: np.ndarray) -> float:
    """The smallest x with at least half of the weight at or below it; NaNs and zero weights are left out."""
    ok = ~np.isnan(x) & (w > 0)
    if not ok.any():
        return float("nan")
    x, w = x[ok], w[ok]
    o = np.argsort(x, kind="stable")
    c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, c[-1] / 2)])


def genome_gap(parts: list, design: str, density: int) -> float:
    """Genome-wide median gap of a design and density: the median of the chromosomes'
    medians, weighted by their site counts (not the median of all the gaps)."""
    k = f"gaps/{design}.{density}"
    if not all(k in d for d, _ in parts):
        return float("nan")
    g = np.array([d[k] for d, _ in parts])
    return weighted_median(g[:, 0], g[:, 1])


def cmd_tables_nsl(_) -> None:
    """<OUT>/tables_nsl.md: Table N1, the default limit against 200, each against the
    full scan with either; Table N2, the bundle's parts and the limits on sparse arrays."""
    md = ["Tables of nSL's site limit. `have`: windows with a locus, `have5`: with at least "
          f"{MIN_HAVE}; `r`: rank correlation; `top1`, `top5`: the full scan's top 1% in the array's top 1% / 5%. "
          "Gap: the genome's median distance in bp between the array's sites (the median of the "
          "chromosomes' medians, weighted by their sites).\n"]
    fmt = lambda x: f"{x:.3f}"  # noqa: E731
    for panel in PANELS:
        parts = []
        for c in PANELS[panel]:
            with np.load(OUT / panel / f"{c}.npz") as z:
                d = {k: z[k] for k in z.files}
            parts.append((d, chromosome_windows(d)))
        there = lambda v: all(f"{v}/sites" in d for d, _ in parts)  # noqa: E731
        stats = [st for st in NSL_STATS if st != "xpnsl" or panel == "human"]
        ref = {(r, st): windows(parts, r, st) for r in ("all.def", "all.x200") if there(r) for st in stats}

        def row(v, r, st):
            w, n = windows(parts, v, st)
            use = ref[r, st][1] >= MIN_LOCI
            a = agreement(ref[r, st][0][use], w[use], n[use] > 0, n[use] >= MIN_HAVE)
            return [fmt(a[k]) for k in ("have", "have5", "r", "top1", "top5")]

        tops = {(r, st): max(1, round(0.01 * (x[1] >= MIN_LOCI).sum())) for (r, st), x in ref.items()}
        head = ", ".join(f"{st} {tops[r, st]}" + (f" ({r})" if r != "all.def" else "") for (r, st) in ref)
        for st in stats:
            md += [f"### {panel}, {st}\n", f"Windows in the top 1%: {head}.\n",
                   f"Table N1: the default limit (100) and 200, {panel}, {st}\n",
                   "| sites | gap | array limit | full limit | have | have5 | r | top1 | top5 |", "|" + "---|" * 9]
            for d in PART_DESIGNS:
                for n in A.DENSITIES:
                    gap = genome_gap(parts, d, n)
                    for s, lim in (("def", 100), ("x200", NSL_LIMIT)):
                        for r, rl in (("all.def", 100), ("all.x200", NSL_LIMIT)):
                            if there(f"{d}.{n}.{s}") and (r, st) in ref:
                                md.append(f"| {d} {n} | {gap:,.0f} | {lim} | {rl} | " + " | ".join(row(f"{d}.{n}.{s}", r, st)) + " |")
            md += ["", f"Table N2: the bundle's parts and the limits on sparse arrays, against the full scan with the default limit, {panel}, {st}\n",
                   "| sites | gap | settings | have | have5 | r | top1 | top5 |", "|" + "---|" * 8]
            for d in PART_DESIGNS:
                for n in PART_DENSITIES:
                    gap = genome_gap(parts, d, n)
                    for s in ("mgp", "mgp200", "mgpk", "nex", "fit"):
                        if there(f"{d}.{n}.{s}") and ("all.def", st) in ref:
                            md.append(f"| {d} {n} | {gap:,.0f} | {LABELS[s]} | " + " | ".join(row(f"{d}.{n}.{s}", "all.def", st)) + " |")
            md.append("")
        md += [f"### {panel}, median gap by design\n", "| sites | " + " | ".join(A.DESIGNS) + " |", "|" + "---|" * 4]
        md += [f"| {n} | " + " | ".join(f"{genome_gap(parts, d, n):,.0f}" for d in A.DESIGNS) + " |" for n in A.DENSITIES] + [""]
    (OUT / "tables_nsl.md").write_text("\n".join(md))
    print(f"wrote {OUT / 'tables_nsl.md'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("houki")
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--nsl-limit", action="store_true", help="also the variants of nSL's site limit (nsl_variants())")
    p.set_defaults(f=cmd_run)
    sub.add_parser("tables").set_defaults(f=cmd_tables)
    sub.add_parser("tables-nsl").set_defaults(f=cmd_tables_nsl)
    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
