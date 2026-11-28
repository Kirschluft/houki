"""Real-data sanity check (research.md 3.10) on the chicken genome (`evaluate.py tshr`).

data/bench/real.vcf.gz is GRCg6a (chr1 ends at 197,606,876: GRCg6a's chr1 is
197,608,386 bp, GRCg7b's 196.4 Mb; no chr29, as GRCg6a). TSHR on GRCg6a,
Ensembl gene ENSGALG00000010572 (assembly gallus_gallus_gca000002315v5,
REST lookup 2026-11-06, release 116; the GRCg6a annotation is frozen, as in
112): chromosome 5, 40,973,083-41,021,853, + strand. Rubin et al. (2010,
Nature 464:587) report the TSHR sweep in domestic chickens.

Runs houki once (iHS, nSL, iHH12, H12; normalised; 250 kb windows, as the simulations'
reference score frac2@250kb) into <root>/tshr/, then prints:

  - the windows within 1 Mb of TSHR and their genome-wide rank, by frac2
    (iHS, nSL: |z| >= 2; iHH12: z >= 2) and, for H12, its largest window;
  - the chr5 profile from 36 to 46 Mb;
  - the top windows of each statistic, with their marker density against
    the genome's: are the hits sparse-marker regions? (No recombination map
    is at hand; marker density and window span stand in.)
"""

from __future__ import annotations

import pathlib
import subprocess

import numpy as np

CHROM, START, END = "5", 40_973_083, 41_021_853
WIN = 250_000
NEAR = 1_000_000


def run_houki(binary: str, vcf: pathlib.Path, out: pathlib.Path, threads: int) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([binary, "--ihs", "--nsl", "--ihh12", "--h12", str(vcf),
                    "--threads", str(threads), "--winsize", str(WIN), "--out", str(out)],
                   check=True)


def table(path: pathlib.Path, cols: tuple[str, ...]) -> dict:
    """Named columns of a houki output; chr as text, the rest as numbers."""
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        idx = [head.index(c) for c in cols]
        rows = [line.rstrip("\n").split("\t") for line in fh]
    out = {}
    for c, i in zip(cols, idx):
        v = [r[i] for r in rows]
        out[c] = np.array(v) if c == "chr" else np.array(v, dtype=float)
    for c in ("start", "end", "n_snps"):
        if c in out:
            out[c] = out[c].astype(np.int64)
    return out


def windows(path: pathlib.Path, col: str) -> dict:
    a = table(path, ("chr", "start", "end", "n_snps", col))
    return {"chr": a["chr"].astype(str), "start": a["start"], "end": a["end"],
            "n": a["n_snps"], "score": a[col].astype(float)}


def h12_windows(path: pathlib.Path) -> dict:
    """H12's 400-site windows binned into the 250 kb tiles by their midpoint:
    the largest H12 per tile, and the median span of the windows there."""
    a = table(path, ("chr", "start", "end", "h12"))
    chrom = a["chr"].astype(str)
    mid = (a["start"] + a["end"]) // 2
    tile = (mid - 1) // WIN
    key = np.char.add(np.char.add(chrom, ":"), tile.astype(str))
    order = np.lexsort((tile, chrom))
    out = {"chr": [], "start": [], "end": [], "n": [], "score": [], "span": []}
    k = key[order]
    cuts = np.flatnonzero(k[1:] != k[:-1]) + 1
    for g in np.split(order, cuts):
        t = tile[g[0]]
        out["chr"].append(chrom[g[0]])
        out["start"].append(t * WIN + 1)
        out["end"].append((t + 1) * WIN)
        out["n"].append(len(g))
        out["score"].append(a["h12"][g].max())
        out["span"].append(np.median(a["end"][g] - a["start"][g]))
    return {k_: np.array(v) for k_, v in out.items()}


def rank(w: dict, min_n: int = 10) -> np.ndarray:
    """Genome-wide rank of each window's score as a top fraction (0.01 = top
    1%); windows with fewer than min_n loci get nan."""
    ok = w["n"] >= min_n
    r = np.full(len(w["score"]), np.nan)
    s = w["score"][ok]
    order = np.argsort(-s, kind="stable")
    rr = np.empty(len(s))
    rr[order] = (np.arange(len(s)) + 1) / len(s)
    r[ok] = rr
    return r


def report(root: pathlib.Path, binary: str, vcf: pathlib.Path, threads: int) -> None:
    out = root / "tshr" / "chicken"
    if not pathlib.Path(f"{out}.h12.out").exists():
        run_houki(binary, vcf, out, threads)
    suffix = f".{WIN // 1000}kb.windows"
    ws = {
        "iHS": windows(pathlib.Path(f"{out}.ihs.out.100bins.norm{suffix}"), "frac_extreme"),
        "nSL": windows(pathlib.Path(f"{out}.nsl.out.100bins.norm{suffix}"), "frac_extreme"),
        "iHH12": windows(pathlib.Path(f"{out}.ihh12.out.norm{suffix}"), "frac_pos"),
        "H12": h12_windows(pathlib.Path(f"{out}.h12.out")),
    }
    print(f"TSHR {CHROM}:{START:,}-{END:,}; windows of {WIN // 1000} kb; rank = top fraction "
          "genome-wide (windows with >= 10 loci; H12: >= 10 of its windows)")
    for name, w in ws.items():
        r = rank(w)
        near = (w["chr"] == CHROM) & (w["end"] >= START - NEAR) & (w["start"] <= END + NEAR)
        best = np.flatnonzero(near)[np.nanargmin(r[near])]
        gene = np.flatnonzero((w["chr"] == CHROM) & (w["end"] >= START) & (w["start"] <= END))
        cells = ", ".join(f"{w['start'][i]:,}: {w['score'][i]:.3f} (top {r[i]:.3f})" for i in gene)
        print(f"  {name:5s} over the gene {cells}; best within 1 Mb {w['start'][best]:,}: "
              f"{w['score'][best]:.3f} (top {r[best]:.4f})")
    print("\nchr5 profile, 36-46 Mb (score, top fraction):")
    w0 = ws["iHS"]
    sel = np.flatnonzero((w0["chr"] == CHROM) & (w0["start"] >= 36_000_001) & (w0["end"] <= 46_000_000))
    print("  start (Mb)  loci   " + "   ".join(f"{n:>14s}" for n in ws))
    ranks = {n: rank(w) for n, w in ws.items()}
    for i in sel:
        cells = []
        for n, w in ws.items():
            j = np.flatnonzero((w["chr"] == CHROM) & (w["start"] == w0["start"][i]))
            cells.append(f"{w['score'][j[0]]:6.3f} ({ranks[n][j[0]]:5.3f})" if len(j) else " " * 14)
        mark = "  <- TSHR" if w0["start"][i] <= END and w0["end"][i] >= START else ""
        print(f"  {w0['start'][i] / 1e6:9.2f}  {w0['n'][i]:5d}   " + "   ".join(cells) + mark)
    print("\nTop 1% windows against the genome: median loci per window (H12: median"
          " span of its 400-site windows, kb), and the share in the sparsest 10%:")
    for name, w in ws.items():
        r = ranks[name]
        top = r <= 0.01
        dens = w["span"] if name == "H12" else w["n"]
        ok = ~np.isnan(r)
        sparse = (dens >= np.quantile(dens[ok], 0.9)) if name == "H12" else (dens <= np.quantile(dens[ok], 0.1))
        unit = (lambda x: f"{x / 1e3:.0f} kb") if name == "H12" else (lambda x: f"{x:.0f}")
        chroms = np.unique(w["chr"][top], return_counts=True)
        lead = ", ".join(f"{c}: {k}" for c, k in sorted(zip(*chroms), key=lambda t: -t[1])[:5])
        print(f"  {name:5s} top {top.sum():3d}: median {unit(np.median(dens[top]))} vs "
              f"{unit(np.median(dens[ok]))} genome-wide; sparsest 10%: "
              f"{np.mean(sparse[top]):.2f} of the top; most on chromosomes {lead}")
    print("\nTop 10 windows of each:")
    for name, w in ws.items():
        r = ranks[name]
        idx = np.argsort(np.where(np.isnan(r), 2, r))[:10]
        print(f"  {name}: " + "; ".join(f"{w['chr'][i]}:{w['start'][i] / 1e6:.2f} Mb {w['score'][i]:.2f}" for i in idx))
    diversity(vcf)
    z_females(vcf)


def _rows(vcf: pathlib.Path, chrom: str):
    """Genotype columns of one chromosome's rows (tabix-free: streams the file
    and stops after the chromosome)."""
    import gzip

    seen = False
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c, rest = line.split("\t", 1)
            if c != chrom:
                if seen:
                    return
                continue
            seen = True
            yield line.rstrip("\n").split("\t")


def diversity(vcf: pathlib.Path) -> None:
    """chr5: expected heterozygosity (sum of 2pq over every site, per kb) in
    250 kb and 25 kb tiles, each tile ranked from the lowest on chr5; the
    TSHR sweep was found as low diversity (Rubin et al. 2010)."""
    sizes = (WIN, 25_000)
    acc = {w: {} for w in sizes}
    for f in _rows(vcf, CHROM):
        pos = int(f[1])
        alleles = "".join(g[:3] for g in f[9:]).replace("|", "").replace("/", "")
        n = len(alleles)
        p = alleles.count("1") / n
        x = 2 * p * (1 - p) * n / (n - 1)
        for w in sizes:
            t = (pos - 1) // w
            acc[w][t] = acc[w].get(t, 0.0) + x
    for w, (lo, hi) in zip(sizes, ((38_000_000, 44_000_000), (40_700_000, 41_300_000))):
        tiles = np.array(sorted(acc[w]))
        h = np.array([acc[w][t] for t in tiles]) / (w / 1000)
        order = np.argsort(h)
        low = np.empty(len(h))
        low[order] = (np.arange(len(h)) + 1) / len(h)
        print(f"\nchr5 diversity in {w // 1000} kb tiles (2pq per kb, all sites; rank from the "
              f"lowest of {len(h)} tiles; chr5 median {np.median(h):.2f}):")
        for t, x, r in zip(tiles, h, low):
            if lo <= t * w < hi:
                mark = "  <- TSHR" if t * w < END and (t + 1) * w >= START else ""
                print(f"  {t * w / 1e6:7.3f} Mb  {x:5.2f}  (lowest {r:.3f}){mark}")


def z_females(vcf: pathlib.Path, every: int = 5) -> None:
    """Heterozygosity per sample on all of Z against chr5 (every `every`-th
    site): a hemizygous female (ZW) coded diploid shows almost none on Z and a
    normal value on the autosome. (The first 200,000 Z sites alone suggested
    three such samples; two were long homozygous runs, not females.)"""
    import gzip

    with gzip.open(vcf, "rt") as fh:
        names = next(line for line in fh if line.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
    het = {}
    for c in (CHROM, "Z"):
        h, n = 0, 0
        for i, f in enumerate(_rows(vcf, c)):
            if i % every:
                continue
            h = h + np.array([x[0] != x[2] for x in f[9:]], dtype=int)
            n += 1
        het[c] = h / n
    ratio = het["Z"] / het[CHROM]
    low = np.flatnonzero(ratio < 0.3)
    print(f"\nZ against chr5, heterozygous share per sample: median ratio {np.median(ratio):.2f}; "
          f"{len(low)} sample(s) below 0.3: " + ", ".join(
              f"{names[i]} ({het['Z'][i]:.3f} on Z, {het[CHROM][i]:.3f} on chr5)" for i in low)
          + " -- a hemizygous female coded diploid (two identical Z haplotypes), or Z mislabelled")
