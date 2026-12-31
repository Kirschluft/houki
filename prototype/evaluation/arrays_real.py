"""Genotyping arrays on real genomes: which windows of a whole genome's scan an
array still names. Arrays and settings are those of arrays.py.

chicken   98 haplotypes, discovery among 48 of the red junglefowl
human     YRI, with CEU as the reference; discovery among the first 48 of CEU

    python -I prototype/evaluation/arrays_real.py run HOUKI [--jobs 20]
    python -I prototype/evaluation/arrays_real.py tables

`run` writes <OUT>/<panel>/<chromosome>.npz and skips those that exist, `tables`
prints Markdown and writes <OUT>/agreement.csv. Needs bcftools.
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
        f = dict(zip(map(key, other), d[:, :A.DISCOVERY].mean(axis=1)))
        freq, pops = np.array([f.get(key(b), 0.0) for b in body]), None
    else:
        names, body, g = rows(f"{KG}/YRI_CEU.{chrom}.snps.vcf.gz", chrom)
        pops = [names_of(f"{KG}/YRI.unrelated.txt"), names_of(f"{KG}/CEU.unrelated.txt")]
        i = [names.index(s) for s in pops[1][:A.DISCOVERY // 2]]
        freq = g[:, [2 * k + h for k in i for h in (0, 1)]].mean(axis=1)
    pos = np.array([key(b)[0] for b in body])
    _, first, n = np.unique(pos, return_index=True, return_counts=True)
    first = first[n == 1]  # a position with several rows is left out
    return pos[first], [body[i] for i in first], np.minimum(freq, 1 - freq)[first], names, pops


def scan_chromosome(binary: str, panel: str, chrom: str) -> tuple[str, float]:
    t0 = time.time()
    pos, body, maf, names, pops = load(panel, chrom)
    length = int(pos[-1])
    head = A.header(names, length).replace(b"ID=1,", f"ID={chrom},".encode())
    u = np.random.default_rng([11, PANELS[panel].index(chrom)]).random(len(pos))
    out: dict = {}
    with tempfile.TemporaryDirectory() as d:
        files = None
        if pops:
            files = [f"{d}/A", f"{d}/B"]
            for p, who in zip(files, pops):
                pathlib.Path(p).write_text("\n".join(who) + "\n")
        for v in A.variants():
            take, opts = np.arange(len(pos)), []
            if v != "all.def":
                design, density, setting = v.split(".")
                take = A.choose(pos, maf, length, int(density), design, u)
                opts = A.fitted(int(density)) if setting == "fit" else []
            out[f"{v}/sites"] = np.array(len(take))
            for st, got in A.scan(binary, head + b"".join([body[i] for i in take]), opts, files).items():
                for k, x, t in zip(("pos", "freq", "score"), got, (np.int32, np.float32, np.float32)):
                    out[f"{v}/{st}/{k}"] = x.astype(t)
    p = OUT / panel / f"{chrom}.npz"
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f"{chrom}.tmp.npz")
    np.savez(tmp, **out)
    os.replace(tmp, p)
    return f"{panel} {chrom}", time.time() - t0


def cmd_run(a) -> None:
    todo = [(p, c) for p, cs in PANELS.items() for c in cs if not (OUT / p / f"{c}.npz").exists()]
    t0 = time.time()
    with ProcessPoolExecutor(a.jobs) as ex:
        for i, f in enumerate(as_completed([ex.submit(scan_chromosome, a.houki, p, c) for p, c in todo]), 1):
            name, sec = f.result()
            print(f"{time.time() - t0:.0f} s: {i} of {len(todo)}, {name} took {sec:.0f} s", flush=True)
    print("END", flush=True)


def windows(parts: list, v: str, st: str) -> tuple[np.ndarray, np.ndarray]:
    """(mean score, loci) of every window of the genome, normalised over the genome."""
    freq = np.concatenate([z[f"{v}/{st}/freq"] for z, _ in parts]).astype(float)
    x = np.concatenate([z[f"{v}/{st}/score"] for z, _ in parts])
    z = M.Bins(freq, x, st in M.FREQ_BINNED).normalise(freq, x) if len(x) else x
    z = z if st == "ihh12" else np.abs(z)
    first = np.cumsum([0] + [n for _, n in parts])
    at = np.concatenate([p[f"{v}/{st}/pos"] // WINDOW + first[i] for i, (p, _) in enumerate(parts)]).astype(np.int64)
    ok = ~np.isnan(z)
    n = np.bincount(at[ok], minlength=first[-1])
    return np.bincount(at[ok], weights=z[ok], minlength=first[-1]) / np.maximum(n, 1), n


def agreement(full: np.ndarray, array: np.ndarray, has: np.ndarray) -> dict:
    """The array's windows against the full scan's. A window without a locus ranks last."""
    array = np.where(has, array, -np.inf)
    n = len(full)
    top = lambda x, share: set(np.argsort(-x, kind="stable")[:max(1, round(share * n))])  # noqa: E731
    want = top(full, 0.01)
    r = np.corrcoef(rankdata(full[has]), rankdata(array[has]))[0, 1] if has.sum() > 2 else float("nan")
    named = {i for i in top(array, 0.05) if has[i]}
    one = {i for i in top(array, 0.01) if has[i]}
    return {"windows": n, "have": has.mean(), "r": r, "top1": len(want & one) / len(want),
            "top5": len(want & named) / len(want)}


def cmd_tables(_) -> None:
    out = []
    for panel, chroms in PANELS.items():
        parts = []
        for c in chroms:
            with np.load(OUT / panel / f"{c}.npz") as z:
                d = {k: z[k] for k in z.files}
            parts.append((d, int(d["all.def/ihs/pos"].max()) // WINDOW + 2))
        # Every scan of a chromosome lies within its first and last site.
        stats = A.ONE + (A.TWO if panel == "human" else ())
        full = {st: windows(parts, "all.def", st) for st in stats}
        for v in A.variants()[1:]:
            for st in stats:
                w, n = windows(parts, v, st)
                use = full[st][1] >= MIN_LOCI
                out.append({"panel": panel, "variant": v, "stat": st, **agreement(full[st][0][use], w[use], n[use] > 0),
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
    with (OUT / "agreement.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("houki")
    p.add_argument("--jobs", type=int, default=20)
    p.set_defaults(f=cmd_run)
    sub.add_parser("tables").set_defaults(f=cmd_tables)
    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
