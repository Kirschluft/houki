"""Simulated neutral nulls: how much simulation they need, and whether they
match real data (docs/research.md, Section 3.34).

Two parts:

* ``stored``: the neutral replicates of the chicken grids (e27.py; their
  roots under bench/results/e27), each set normalised over its own loci as
  houki norm does genome-wide: per-locus and per-window tails across
  demographies, and the replicates a cutoff needs.
* ``real`` / ``run`` / ``eval``: 1000 Genomes YRI and CEU (data/bench/1kGP,
  YRI_CEU.chr<c>.snps.vcf.gz, see its README) against msprime under
  stdpopsim's HomSap OutOfAfrica_3G09 (Gutenkunst et al. 2009) on the
  deCODE map's mapped 10 kb steps (data/maps/decode2010). A simulated
  genome is one replicate of each chromosome; real and simulated genomes
  are each normalised over all their loci. Simulated alleles are coded as
  the real ones: allele 1 is the allele not on a reference haplotype (one
  of an extra CEU individual), since the real panel has no ancestral
  allele.

Groups of simulations (one genealogy each; "map" gives three conditions):

  map     the map, mu 2.35e-8; also sw02 / sw10: phase switch errors at
          0.2% / 1% of heterozygous sites, on the same genealogy
  thin    the map, mu x 2, common sites thinned per 10 kb to the real
          panel's loci there (the real local marker density)
  flat    the map's mean rate over its mapped steps
  const   constant size with YRI's mean coalescence time, on the map (YRI)

  python -m prototype.evaluation.simnull stored [E27_ROOT]
  python -m prototype.evaluation.simnull real ROOT BINARY JOBS CHROMS
  python -m prototype.evaluation.simnull run ROOT BINARY JOBS REPS CHROMS GROUPS
  python -m prototype.evaluation.simnull eval ROOT CHROMS

CHROMS: "1-22" or a comma list; GROUPS: a comma list. The real panels are
scanned before ``run`` (group thin reads them).
"""
from __future__ import annotations

import pathlib
import subprocess
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from . import metrics as M
from . import run as R

KGP = pathlib.Path("data/bench/1kGP")
MAPS = pathlib.Path("data/maps/decode2010")
MU = 2.35e-8  # OutOfAfrica_3G09's
N_YRI, N_CEU = 120, 122  # diploid individuals, as the real panels
STATS = ("ihs", "nsl", "ihh12")
GROUPS = {"map": ("map", "sw02", "sw10"), "thin": ("thin",), "flat": ("flat",), "const": ("const",)}
SWITCH = {"sw02": 0.002, "sw10": 0.01}
MU_THIN = 2.0  # oversample, then thin to the real counts per 10 kb
BIN = 10_000  # the map's step, and the thinning bin
W = 100_000  # window, as houki norm's default --winsize
CRIT = 2.0  # houki norm's default --crit-val


def chroms(spec: str) -> tuple[int, ...]:
    if "-" in spec:
        a, b = spec.split("-")
        return tuple(range(int(a), int(b) + 1))
    return tuple(int(x) for x in spec.split(","))


# --- simulation and scans ------------------------------------------------------


def ratemap(c: int, flat: bool = False):
    """The deCODE map of chromosome c from its first step: RateMap (rate 0
    in the map's gaps), the first position, and the mapped steps (left,
    right) in chromosome coordinates. flat: the mean rate on every step."""
    import msprime

    a = np.loadtxt(MAPS / f"genetic_map_Hg38_chr{c}.txt", skiprows=1, usecols=(1, 2))
    a = a[np.argsort(a[:, 0])]
    p0 = int(a[0, 0])
    left = (a[:, 0] - p0).astype(np.int64)
    right = left + BIN
    r = a[:, 1] * 1e-8
    if flat:
        r = np.full(len(r), r.mean())
    edges, rates = [0], []
    for lo, hi, x in zip(left, right, r):
        if lo > edges[-1]:
            edges.append(lo)
            rates.append(0.0)  # a gap in the map
        edges.append(hi)
        rates.append(x)
    return msprime.RateMap(position=edges, rate=rates), p0, (left + p0, right + p0)


def mapped(pos: np.ndarray, spans) -> np.ndarray:
    lo, hi = spans
    i = np.searchsorted(lo, pos, side="right") - 1
    return (i >= 0) & (pos < hi[np.clip(i, 0, None)])


def vcf(pos: np.ndarray, g: np.ndarray) -> bytes:
    """Phased biallelic rows; g sites x haplotypes (0/1), pairs = individuals."""
    n = g.shape[1] // 2
    head = ("##fileformat=VCFv4.2\n##contig=<ID=22>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(f"i{i}" for i in range(n)) + "\n").encode()
    body = np.empty((g.shape[0], 4 * n), dtype=np.uint8)
    body[:, 0::4] = g[:, 0::2] + ord("0")
    body[:, 1::4] = ord("|")
    body[:, 2::4] = g[:, 1::2] + ord("0")
    body[:, 3::4] = ord("\t")
    body[:, -1] = ord("\n")
    rows = [b"22\t%d\t.\tA\tT\t.\tPASS\t.\tGT\t" % p + body[i].tobytes() for i, p in enumerate(pos)]
    return head + b"".join(rows)


def scan(binary: str, v: bytes, n_hap: int, extra=()) -> dict:
    out = {}
    for st in STATS:
        d = R.one_stat(binary, st, v, list(extra), n_hap)
        out[st] = {k: np.asarray(d[k]) for k in ("pos", "dac", "score")}
    return out


def switch_errors(g: np.ndarray, rate: float, rng) -> np.ndarray:
    """Swap an individual's two haplotypes after each switch, a switch
    falling at a heterozygous site with probability `rate`."""
    g = g.copy()
    for i in range(g.shape[1] // 2):
        a, b = g[:, 2 * i], g[:, 2 * i + 1]
        het = np.flatnonzero(a != b)
        flipped = np.cumsum(rng.random(len(het)) < rate) % 2 == 1
        idx = het[flipped]
        g[idx, 2 * i], g[idx, 2 * i + 1] = b[idx], a[idx]
    return g


def thin(pos: np.ndarray, g: np.ndarray, real_pos: np.ndarray, rng) -> np.ndarray:
    """Keep, per 10 kb bin, at most as many common rows (MAF >= 0.05) as the
    real panel has loci there; rare rows stay (houki drops them)."""
    f = g.mean(axis=1)
    common = (f >= 0.05) & (f <= 0.95)
    keep = ~common
    b = pos // BIN
    want = np.bincount(real_pos.astype(np.int64) // BIN, minlength=int(b.max()) + 1)
    rows = np.flatnonzero(common)
    order = rows[np.lexsort((rng.random(len(rows)), b[rows]))]  # by bin, random within
    bb = b[order]
    start = np.searchsorted(bb, bb, side="left")
    rank = np.arange(len(order)) - start
    keep[order[rank < want[bb]]] = True
    return keep


def real_one(binary: str, c: int, root: str) -> str:
    """houki on the real panels of chromosome c over the map's span; loci
    in the map's gaps dropped."""
    rm, p0, spans = ratemap(c)
    region = f"chr{c}:{p0}-{p0 + int(rm.sequence_length) - 1}"
    path = KGP / f"YRI_CEU.chr{c}.snps.vcf.gz"
    v = subprocess.run(["bcftools", "view", "-r", region, str(path)], capture_output=True, check=True).stdout
    res = {}
    for pop, n_hap in (("YRI", 2 * N_YRI), ("CEU", 2 * N_CEU)):
        d = scan(binary, v, n_hap, ["--pop", str(KGP / f"{pop}.unrelated.txt")])
        for st, x in d.items():
            keep = mapped(x["pos"], spans)
            for k, val in x.items():
                res[f"{pop}.alt.{st}.{k}"] = val[keep]
    p = pathlib.Path(root) / "real" / f"chr{c}.npz"
    p.parent.mkdir(parents=True, exist_ok=True)
    np.savez(p, **res)
    return str(p)


def sim_one(binary: str, group: str, c: int, rep: int, root: str) -> str:
    """One replicate of chromosome c for a group of conditions (GROUPS),
    from one genealogy; writes <root>/<condition>/chr<c>.r<rep>.npz."""
    import msprime
    import stdpopsim

    rm, p0, spans = ratemap(c, flat=group == "flat")
    model = stdpopsim.get_species("HomSap").get_demographic_model("OutOfAfrica_3G09").model
    gseed = zlib.crc32(f"{group}-{c}-{rep}".encode()) % 2**31 + 1
    if group == "const":
        t = model.debug().mean_coalescence_time({"YRI": 2})
        dem = msprime.Demography.isolated_model([t / 2])
        dem.populations[0].name = "YRI"
        samples = {"YRI": N_YRI + 1}  # one extra individual: the reference haplotype
    else:
        dem, samples = model, {"YRI": N_YRI, "CEU": N_CEU + 1}
    ts = msprime.sim_ancestry(samples, demography=dem, sequence_length=rm.sequence_length,
                              recombination_rate=rm, random_seed=gseed)
    ts = msprime.sim_mutations(ts, rate=MU * (MU_THIN if group == "thin" else 1), random_seed=gseed,
                               model=msprime.BinaryMutationModel())
    rng = np.random.default_rng(gseed)
    g = ts.genotype_matrix().astype(np.uint8)
    pos = np.floor(ts.tables.sites.position).astype(np.int64) + p0
    # Rows at a repeated position are dropped, as houki does on the real panel.
    _, first, counts = np.unique(pos, return_index=True, return_counts=True)
    keep = np.zeros(len(pos), bool)
    keep[first[counts == 1]] = True
    keep &= mapped(pos, spans)
    g, pos = g[keep], pos[keep]
    pop = {p.metadata["name"]: p.id for p in ts.populations()}
    yri = ts.samples(population=pop["YRI"])
    if "CEU" in pop:
        # The reference haplotype: one of an extra CEU individual (GRCh38 is
        # mostly not of YRI ancestry).
        ceu = ts.samples(population=pop["CEU"])
        ref, panels = ceu[-1], {"YRI": yri, "CEU": ceu[:-2]}
    else:
        ref, panels = yri[-1], {"YRI": yri[:-2]}
    real = dict(np.load(pathlib.Path(root) / "real" / f"chr{c}.npz")) if group == "thin" else None
    conds = GROUPS[group]
    res = {cond: {} for cond in conds}
    for name, nodes in panels.items():
        base = np.where((g[:, ref] == 1)[:, None], 1 - g[:, nodes], g[:, nodes]).astype(np.uint8)
        for cond in conds:
            gg = switch_errors(base, SWITCH[cond], rng) if cond in SWITCH else base
            ok = gg.min(axis=1) != gg.max(axis=1)
            if real is not None:
                ok &= thin(pos, gg, real[f"{name}.alt.ihs.pos"], rng)
            d = scan(binary, vcf(pos[ok], gg[ok]), gg.shape[1])
            for st, x in d.items():
                for k, v in x.items():
                    res[cond][f"{name}.alt.{st}.{k}"] = v
    for cond in conds:
        p = pathlib.Path(root) / cond / f"chr{c}.r{rep:02d}.npz"
        p.parent.mkdir(parents=True, exist_ok=True)
        np.savez(p, **res[cond])
    return str(p)


def pool(jobs: int, tasks: list) -> None:
    print(f"{len(tasks)} tasks", flush=True)
    with ProcessPoolExecutor(jobs) as ex:
        futs = [ex.submit(*t) for t in tasks]
        for i, f in enumerate(as_completed(futs), 1):
            print(f"{i}/{len(tasks)} {f.result()}", flush=True)
    print("DONE", flush=True)


# --- scoring -------------------------------------------------------------------


def zscores(sets: list[dict], key: str, st: str, n_hap: int) -> list:
    """Scores normalised over every set's loci together (as houki norm over
    a genome): |z| (iHH12: z), per set (pos, z)."""
    f = np.concatenate([s[f"{key}.{st}.dac"] for s in sets]) / n_hap
    x = np.concatenate([s[f"{key}.{st}.score"] for s in sets])
    b = M.Bins(f, x, st in M.FREQ_BINNED)
    out = []
    for s in sets:
        z = b.normalise(s[f"{key}.{st}.dac"] / n_hap, s[f"{key}.{st}.score"])
        z = z if st == "ihh12" else np.abs(z)
        ok = np.isfinite(z)
        out.append((s[f"{key}.{st}.pos"][ok].astype(np.int64), z[ok]))
    return out


def windows(per: list) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per 100 kb window of >= 10 loci: the share beyond CRIT, the maximum,
    the loci."""
    share, mx, cnt = [], [], []
    for pos, z in per:
        if len(pos) == 0:
            continue
        k = pos // W
        n = np.bincount(k)
        e = np.bincount(k, weights=(z > CRIT).astype(float))
        m = np.full(len(n), -np.inf)
        np.maximum.at(m, k, z)
        ok = n >= 10
        share.append(e[ok] / n[ok])
        mx.append(m[ok])
        cnt.append(n[ok])
    return np.concatenate(share), np.concatenate(mx), np.concatenate(cnt)


def evaluate(root: str, cs: tuple[int, ...]) -> None:
    from scipy.stats import spearmanr

    rootp = pathlib.Path(root)
    real = {c: dict(np.load(rootp / "real" / f"chr{c}.npz")) for c in cs}
    conds = [c for g in GROUPS.values() for c in g if (rootp / c).is_dir()]
    parts = [(cs, "all")] if cs == (22,) else [(tuple(c for c in cs if c != 22), "1-21"), ((22,), "22")]
    for part, label in parts:
        print(f"\n=== chromosomes {label}")
        for pop, n_hap in (("YRI", 2 * N_YRI), ("CEU", 2 * N_CEU)):
            for st in STATS:
                print(f"\n{pop} {st}: loci per Mb | locus q99 q99.9 | windows, share>{CRIT:g} q50 q90 q95 q99 q99.9,"
                      " max q99 | rho(loci, share)")
                rows = [("real", [real[c] for c in part], 1)]
                for cond in conds:
                    sets = [dict(np.load(p)) for c in part for p in sorted((rootp / cond).glob(f"chr{c}.r*.npz"))]
                    sets = [s for s in sets if f"{pop}.alt.{st}.pos" in s]
                    if sets:
                        rows.append((cond, sets, len(sets) // len(part)))
                mb = sum(ratemap(c)[2][1].size * BIN for c in part) / 1e6
                beyond = []
                for name, sets, reps in rows:
                    per = zscores(sets, f"{pop}.alt", st, n_hap)
                    z = np.concatenate([p[1] for p in per])
                    share, mx, cnt = windows(per)
                    if name == "real":
                        rshare, rmx = share, mx
                    else:
                        # Real windows beyond this null's 1% and 0.1% cutoffs.
                        t1, t01, m1 = np.quantile(share, .99), np.quantile(share, .999), np.quantile(mx, .99)
                        beyond.append(f"    {name:6} share > {t1:.2f}: {100 * (rshare > t1).mean():.1f}% "
                                      f"(null {100 * (share > t1).mean():.1f}%), > {t01:.2f}: "
                                      f"{100 * (rshare > t01).mean():.2f}% (null {100 * (share > t01).mean():.2f}%), "
                                      f"max > {m1:.2f}: {100 * (rmx > m1).mean():.1f}%")
                    q = np.quantile(share, (.5, .9, .95, .99, .999))
                    print(f"  {name:6} {len(z) / reps / mb:6.0f} | {np.quantile(z, .99):.2f} {np.quantile(z, .999):.2f} | "
                          f"{len(share):6} " + " ".join(f"{x:.2f}" for x in q)
                          + f", {np.quantile(mx, .99):.2f} | {spearmanr(cnt, share).statistic:+.2f}")
                print("  real windows beyond each null's cutoffs:")
                print("\n".join(beyond))


# --- the stored chicken nulls ---------------------------------------------------


def stored(root: pathlib.Path) -> None:
    """Tails of self-normalised nulls by demography, per locus and per
    window, and the replicates a 1% cutoff needs."""
    from .chicken import e27 as E

    def null_sets():
        yield "village", "msprime", [c for c in E.village_cells() if c.neutral]
        yield "village_slim", "SLiM village", [c for c in E.village_slim_cells() if c.neutral]
        yield "village_xp", "SLiM village, gene flow", [c for c in E.village_xp_shared_cells() if c.neutral]
        yield "linepilot", "line", [c for c in E.linepilot_cells() if c.neutral and c.k in (10, 15)]

    def per_rep(d, st, n):
        f = M.freq(d[st], n)
        z = M.Bins(f, d[st]["score"], st in M.FREQ_BINNED).normalise(f, d[st]["score"])
        z = z if st in ("ihh12",) else np.abs(z)
        off = d[st]["offsets"]
        out = []
        for i in range(len(off) - 1):
            p, v = d[st]["pos"][off[i]:off[i + 1]].astype(np.int64), z[off[i]:off[i + 1]]
            ok = np.isfinite(v)
            out.append((p[ok], v[ok]))
        return out

    print("Per locus (all cells) and per window (r/mu 11, 0.59 and 1.08 Mb; line: its own); medians over cells")
    for sub, label, cells in null_sets():
        rows = {}
        for c in cells:
            d = E.load(root / sub, c)
            name = (f"msprime {c.history}" if sub == "village" else
                    f"line N_c {c.ne}" if sub == "linepilot" else label)
            for st in ("ihs", "nsl", "ihh12", "uihs", "unsl"):
                if st not in d:
                    continue
                per = per_rep(d, st, c.n_hap)
                z = np.concatenate([p[1] for p in per])
                # Windows at r/mu 11 and the region lengths every village set has
                # (2Ns 3,000 and 6,000: 0.59 and 1.08 Mb); the line's own lengths.
                win = c.r_mu == 11 and (sub == "linepilot" or c.two_ns in (3_000, 6_000))
                share, mx, _ = windows(per) if win else (None, None, None)
                rows.setdefault((name, st), []).append(
                    (np.quantile(z, .99), np.quantile(z, .999),
                     np.nan if share is None else np.quantile(share, .99),
                     np.nan if mx is None else np.quantile(mx, .99)))
        for (name, st), v in sorted(rows.items()):
            a = np.array(v)
            print(f"  {name:26} {st:6} cells {len(a):3} | locus q99 {np.median(a[:, 0]):.2f} q99.9 "
                  f"{np.median(a[:, 1]):.2f} | window share q99 {np.nanmedian(a[:, 2]):.2f} max q99 "
                  f"{np.nanmedian(a[:, 3]):.2f}")
    rng = np.random.default_rng(3)
    print("\nReplicates: subsets self-normalised, their 1% cutoff applied to all; realised FPR 5-95%")
    for sub, make in (("village", E.village_cells), ("village_slim", E.village_slim_cells)):
        c = next(x for x in make() if x.neutral and x.history == "village" and x.r_mu == 11
                 and x.n_hap == 200 and x.two_ns == 3000)
        d = E.load(root / sub, c)
        n_rep = len(d["reps"])
        for st in ("ihs", "ihh12"):
            full = per_rep(d, st, c.n_hap)
            zf = np.concatenate([p[1] for p in full])
            wf = windows(full)[0]
            for k in (10, 20, 50, 100):
                fl, fw = [], []
                for _ in range(100):
                    idx = np.sort(rng.choice(n_rep, k, replace=False))
                    sub_d = {st: {"offsets": np.r_[0, np.cumsum(np.diff(d[st]["offsets"])[idx])],
                                  **{col: np.concatenate([d[st][col][d[st]["offsets"][i]:d[st]["offsets"][i + 1]]
                                                          for i in idx]) for col in ("pos", "dac", "score")}}}
                    s = per_rep(sub_d, st, c.n_hap)
                    fl.append((zf > np.quantile(np.concatenate([p[1] for p in s]), .99)).mean())
                    fw.append((wf > np.quantile(windows(s)[0], .99)).mean())
                print(f"  {sub:12} {st:6} {k:3} replicates ({k * c.length / 1e6:5.1f} Mb): locus "
                      f"{np.quantile(fl, .05) * 100:.2f}-{np.quantile(fl, .95) * 100:.2f}%, window "
                      f"{np.quantile(fw, .05) * 100:.2f}-{np.quantile(fw, .95) * 100:.2f}%")


def main(argv: list[str]) -> None:
    cmd = argv[0]
    if cmd == "stored":
        stored(pathlib.Path(argv[1] if len(argv) > 1 else "bench/results/e27"))
    elif cmd == "real":
        root, binary, jobs, cs = argv[1], argv[2], int(argv[3]), chroms(argv[4])
        pool(jobs, [(real_one, binary, c, root) for c in cs
                    if not (pathlib.Path(root) / "real" / f"chr{c}.npz").exists()])
    elif cmd == "run":
        root, binary, jobs, reps, cs = argv[1], argv[2], int(argv[3]), int(argv[4]), chroms(argv[5])
        tasks = [(sim_one, binary, g, c, r, root) for r in range(reps) for c in cs for g in argv[6].split(",")
                 if not (pathlib.Path(root) / GROUPS[g][-1] / f"chr{c}.r{r:02d}.npz").exists()]
        tasks.sort(key=lambda t: t[3])  # chromosome 1 first: the longest
        pool(jobs, tasks)
    elif cmd == "eval":
        evaluate(argv[1], chroms(argv[2]))
    else:
        raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main(sys.argv[1:])
