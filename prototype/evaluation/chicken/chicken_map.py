"""The Elferink et al. (2010) chicken linkage map, lifted to GRCg6a.

Elferink, van As, Veenendaal, Crooijmans and Groenen (2010), BMC Genetics
11:11, PMC2834597: 13,340 SNPs on 1,619 broilers of two populations, CRI-MAP;
positions on WASHUC2 (UCSC galGal3). Additional file 1 holds the positions
(sheet "Chicken_WAG"), Additional file 2 the maps (sheet "Combined
sex-average" here). Both converted to CSV with LibreOffice; the files and
UCSC's chains (galGal3ToGalGal4, galGal4ToGalGal6) live under data/maps/.

The lift is UCSC liftOver's rule for one base: a marker lifts if it lies in
an aligned block of exactly one chain; markers in no block or in several are
dropped. Markers whose lifted chromosome differs from their linkage group
are dropped. Within a chromosome the markers are put in lifted bp order, and
the largest set whose cM never decreases is kept (a longest non-decreasing
subsequence): the rest changed order between the map and GRCg6a. Every drop
is counted.

    python3 -I prototype/evaluation/chicken/chicken_map.py build data/maps
    python3 -I prototype/evaluation/chicken/chicken_map.py stretches data/maps
    python3 -I prototype/evaluation/chicken/chicken_map.py houki data/maps SPAN OUT
    python3 -I prototype/evaluation/chicken/chicken_map.py pyrho data/maps RMAPS HETWIN GAPS SPAN OUT BIN FLOOR
    python3 -I prototype/evaluation/chicken/chicken_map.py floor data/maps SPAN OUT FLOOR

stretches cuts the lifted map into the stretches profile D's null runs on
(E27 Part 2, step 5): for r/mu 11 (GGA1-5) and 52 (GGA21-28), stretches
of the null cell's length, started every quarter length within the marker
span (a micro shorter than the cell: one stretch centred on it). Rates are
taken in BIN bp bins from the cM interpolated linearly at the bin edges:
the map's resolution (about 500 informative meioses per marker) leaves 53%
of the mapped bp between markers with no crossover, so marker intervals
are mostly noise; Elferink et al. analysed 500 kb bins. Beyond the marker
span the chromosome's mean rate applies. Each stretch is written as SLiM's
"end rate" lines (end: last base, 0-based) to
elferink2010/stretches/rm<r/mu>_<i>.txt, with index.json.

pyrho builds a map from a pyrho map's shape at the linkage map's level
(step 5, option a; pyrho_map below): masked 100 kb windows filled with the
chromosome's median, BIN bp bins, each chromosome scaled to the lifted
map's cM over its marker span, every bin's rate at least FLOOR x the
chromosome's mean. It writes OUT/genome.map (houki's, for SPAN's
chromosomes), OUT/stretches (the same stretches as above, cut from the new
map; e27 reads them with E27_MAP_DIR) and OUT/summary.json. floor writes
the lifted map's genome map (houki) and its stretches with the same floor
(option b), each stretch and chromosome keeping its cM.
"""

from __future__ import annotations

import bisect
import csv
import gzip
import json
import pathlib
import sys
from dataclasses import dataclass, field


@dataclass
class Chain:
    """One chain: aligned blocks as (target start, query start, size)."""

    t_name: str
    t_start: int
    t_end: int
    q_name: str
    q_size: int
    q_strand: str
    t_blocks: list[int] = field(default_factory=list)
    q_blocks: list[int] = field(default_factory=list)
    sizes: list[int] = field(default_factory=list)

    def lift(self, pos: int) -> int | None:
        """0-based target position -> 0-based query position on the
        query's forward strand, or None outside every block."""
        if not self.t_start <= pos < self.t_end:
            return None
        i = bisect.bisect_right(self.t_blocks, pos) - 1
        if i < 0 or pos >= self.t_blocks[i] + self.sizes[i]:
            return None
        q = self.q_blocks[i] + pos - self.t_blocks[i]
        return q if self.q_strand == "+" else self.q_size - 1 - q


def read_chains(path: pathlib.Path) -> dict[str, list[Chain]]:
    """UCSC .over.chain(.gz) -> {target chromosome: [chains]}."""
    out: dict[str, list[Chain]] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    c = None
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                t_name, t_start, t_end = f[2], int(f[5]), int(f[6])
                q_name, q_size, q_strand, q_start = f[7], int(f[8]), f[9], int(f[10])
                if f[4] != "+":
                    raise ValueError(f"{path}: target strand {f[4]}")
                c = Chain(t_name, t_start, t_end, q_name, q_size, q_strand)
                c._t, c._q = t_start, q_start
                out.setdefault(t_name, []).append(c)
                continue
            size = int(f[0])
            c.t_blocks.append(c._t)
            c.q_blocks.append(c._q)
            c.sizes.append(size)
            if len(f) == 3:
                c._t += size + int(f[1])
                c._q += size + int(f[2])
    return out


def lift_point(chains: dict[str, list[Chain]], chrom: str, pos: int) -> tuple[str, int] | str:
    """(chromosome, 0-based position) in the query assembly, or the reason
    for a drop: "unmapped" or "multiple"."""
    hits = []
    for c in chains.get(chrom, ()):
        q = c.lift(pos)
        if q is not None:
            hits.append((c.q_name, q))
    if not hits:
        return "unmapped"
    if len(hits) > 1:
        return "multiple"
    return hits[0]


def longest_nondecreasing(values: list[float]) -> list[int]:
    """Indices of a longest non-decreasing subsequence of values."""
    tails: list[float] = []
    tail_idx: list[int] = []
    prev = [-1] * len(values)
    for i, v in enumerate(values):
        k = bisect.bisect_right(tails, v)
        if k == len(tails):
            tails.append(v)
            tail_idx.append(i)
        else:
            tails[k] = v
            tail_idx[k] = i
        prev[i] = tail_idx[k - 1] if k > 0 else -1
    out = []
    i = tail_idx[-1] if tail_idx else -1
    while i >= 0:
        out.append(i)
        i = prev[i]
    return out[::-1]


def read_positions(path: pathlib.Path) -> dict[str, tuple[str, int]]:
    """Additional file 1: marker -> (galGal3 chromosome without "chr", 1-based bp).
    Markers placed on a new chromosome by linkage (position 0) are left out."""
    out = {}
    with open(path, newline="", encoding="latin-1") as fh:
        rows = csv.reader(fh)
        for r in rows:
            if r and r[0] == "#":
                break
        for r in rows:
            if len(r) < 6 or not r[0].strip().isdigit():
                continue
            chrom, bp = r[2].strip(), r[4].strip()
            if not bp.isdigit() or int(bp) == 0 or chrom in ("", "unassigned"):
                continue
            out[r[1].strip()] = (chrom.removeprefix("GGA").removeprefix("GG").removeprefix("chr"), int(bp))
    return out


def read_map(path: pathlib.Path) -> list[tuple[str, str, float]]:
    """Additional file 2, one sheet: (linkage group, marker, cM) in map order."""
    out = []
    with open(path, newline="", encoding="latin-1") as fh:
        for r in csv.reader(fh):
            if len(r) >= 3 and r[0].startswith(("GGA", "GGZ", "LGE")):
                try:
                    out.append((r[0].strip(), r[1].strip(), float(r[2])))
                except ValueError:
                    continue
    return out


def build(root: pathlib.Path) -> dict:
    src = root / "elferink2010"
    pos = read_positions(src / "S1-Chicken_WAG.csv")
    gmap = read_map(src / "S2-Combined sex-average.csv")
    c34 = read_chains(root / "chains" / "galGal3ToGalGal4.over.chain.gz")
    c46 = read_chains(root / "chains" / "galGal4ToGalGal6.over.chain.gz")
    counts: dict[str, dict[str, int]] = {}
    lifted: dict[str, list[tuple[int, float, str]]] = {}
    for lg, marker, cm in gmap:
        chrom = lg.removeprefix("GGA").removeprefix("GG")
        n = counts.setdefault(lg, {})
        n["map"] = n.get("map", 0) + 1
        if not lg.startswith("GGA") or not chrom.isdigit():
            n["linkage group only"] = n.get("linkage group only", 0) + 1
            continue
        if marker not in pos:
            n["no galGal3 position"] = n.get("no galGal3 position", 0) + 1
            continue
        c3, bp = pos[marker]
        if c3 != chrom:
            n["galGal3 chromosome differs"] = n.get("galGal3 chromosome differs", 0) + 1
            continue
        step = lift_point(c34, "chr" + c3, bp - 1)
        if isinstance(step, tuple):
            step = lift_point(c46, *step)
        if isinstance(step, str):
            key = f"lift {step}"
            n[key] = n.get(key, 0) + 1
            continue
        c6, p6 = step
        if c6 != "chr" + chrom:
            n["moved chromosome"] = n.get("moved chromosome", 0) + 1
            continue
        lifted.setdefault(chrom, []).append((p6 + 1, cm, marker))
    rows, per_chrom = [], {}
    for chrom in sorted(lifted, key=int):
        pts = sorted(lifted[chrom])
        keep = [pts[i] for i in longest_nondecreasing([p[1] for p in pts])]
        n = counts["GGA" + chrom]
        n["order"] = len(pts) - len(keep)
        n["kept"] = len(keep)
        rows += [(chrom, m, cm, bp) for bp, cm, m in keep]
        if len(keep) >= 2:
            mb = (keep[-1][0] - keep[0][0]) / 1e6
            cm = keep[-1][1] - keep[0][1]
            per_chrom[chrom] = {"first_bp": keep[0][0], "last_bp": keep[-1][0], "Mb": round(mb, 2),
                                "cM": round(cm, 1), "cM_per_Mb": round(cm / mb, 2) if mb else None}
    out = root / "elferink2010" / "galgal6.map"
    with open(out, "w") as fh:
        for chrom, m, cm, bp in rows:
            fh.write(f"{chrom}\t{m}\t{cm:.3f}\t{bp}\n")
    summary = {"markers": len(gmap), "kept": len(rows), "drops": counts, "chromosomes": per_chrom}
    (root / "elferink2010" / "galgal6.summary.json").write_text(json.dumps(summary, indent=1))
    return summary


BIN = 500_000
CLASSES = {11: [str(c) for c in range(1, 6)], 52: [str(c) for c in range(21, 29)]}


def read_lifted(path: pathlib.Path) -> dict[str, tuple[list[int], list[float]]]:
    out: dict[str, tuple[list[int], list[float]]] = {}
    for ln in path.read_text().splitlines():
        c, _, cm, bp = ln.split("\t")
        b, m = out.setdefault(c, ([], []))
        b.append(int(bp))
        m.append(float(cm))
    return out


def cm_at(bp: list[int], cm: list[float]):
    """x -> cM, linear between markers, the chromosome's mean rate beyond
    the marker span."""
    mean = (cm[-1] - cm[0]) / 100 / (bp[-1] - bp[0])

    def at(x: float) -> float:
        if x <= bp[0]:
            return cm[0] - (bp[0] - x) * mean * 100
        if x >= bp[-1]:
            return cm[-1] + (x - bp[-1]) * mean * 100
        i = bisect.bisect_right(bp, x) - 1
        return cm[i] + (cm[i + 1] - cm[i]) * (x - bp[i]) / (bp[i + 1] - bp[i])

    return at


def stretch_rates(bp: list[int], cm: list[float], start: int, length: int) -> list[tuple[int, float]]:
    """(end, rate per bp) of the stretch [start, start + length), 0-based
    ends relative to the stretch, in BIN bins from start."""
    at = cm_at(bp, cm)
    out = []
    a = 0
    while a < length:
        b = min(a + BIN, length)
        out.append((b - 1, max(0.0, (at(start + b) - at(start + a)) / 100 / (b - a))))
        a = b
    return out


def stretches(root: pathlib.Path) -> dict:
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3]))
    from prototype.evaluation.chicken import e27 as E

    lifted = read_lifted(root / "elferink2010" / "galgal6.map")
    d = root / "elferink2010" / "stretches"
    d.mkdir(exist_ok=True)
    index: dict = {}
    for r_mu, chroms in CLASSES.items():
        length = E.ixworth(r_mu, "breed", 0.2).null().length
        rows = []
        for c in chroms:
            if c not in lifted:
                continue
            bp, cm = lifted[c]
            span = bp[-1] - bp[0]
            if span < length:
                starts = [max(0, (bp[0] + bp[-1]) // 2 - length // 2)]
            else:
                starts = list(range(bp[0], bp[-1] - length + 1, length // 4))
            for s0 in starts:
                rates = stretch_rates(bp, cm, s0, length)
                i = len(rows)
                (d / f"rm{r_mu}_{i:03d}.txt").write_text("".join(f"{e} {r:.6e}\n" for e, r in rates))
                tot = sum((e + 1 - (rates[k - 1][0] + 1 if k else 0)) * r for k, (e, r) in enumerate(rates))
                rows.append({"name": f"rm{r_mu}_{i:03d}", "chrom": c, "start": s0, "length": length,
                             "cM_per_Mb": round(tot / length * 1e8, 3),
                             "bins_zero": sum(r == 0 for _, r in rates)})
        index[str(r_mu)] = rows
    (d / "index.json").write_text(json.dumps(index, indent=1))
    return index


# Uniform cM/Mb where the map has no chromosome: the r classes (r/mu x mu).
CLASS_CM_MB = {**{str(c): 18 * 1.91e-9 * 1e8 for c in range(6, 21)},
               **{str(c): 52 * 1.91e-9 * 1e8 for c in range(21, 40)}}


def houki_genome(root: pathlib.Path, span: pathlib.Path, out: pathlib.Path) -> dict:
    """houki's map (CHR ID CM BP) for a VCF's chromosomes (span.tsv: chrom,
    first, last), points every BIN bp from 1 to past the last row: the
    binned lifted map, else the class's uniform rate (GGA16: the map holds
    two markers; GGA29-33 none). cM starts at 0 on each chromosome."""
    lifted = read_lifted(root / "elferink2010" / "galgal6.map")
    how = {}
    with open(out, "w") as fh:
        for ln in span.read_text().splitlines():
            c, _, last = ln.split("\t")
            end = int(last) + BIN
            xs = list(range(1, end + 1, BIN))
            if c in lifted and len(lifted[c][0]) > 10:
                at = cm_at(*lifted[c])
                ys = [at(x) for x in xs]
                how[c] = "map"
            else:
                ys = [x * CLASS_CM_MB[c] / 1e6 for x in xs]
                how[c] = f"uniform {CLASS_CM_MB[c]:.2f}"
            y0 = ys[0]
            for x, y in zip(xs, ys):
                fh.write(f"{c}\t.\t{y - y0:.5f}\t{x}\n")
    return how


def houki_stretch(name: str, out: pathlib.Path, chrom: str = "1", stretches: pathlib.Path | None = None) -> None:
    """houki's map of one null stretch (positions 1-based, as the VCF's),
    from STRETCHES (default: e27's MAP_DIR, set by E27_MAP_DIR)."""
    if stretches is None:
        from prototype.evaluation.chicken import e27 as E
        stretches = E.MAP_DIR

    cm, prev = 0.0, 0
    rows = [f"{chrom}\t.\t0.00000\t1\n"]
    for ln in (stretches / f"{name}.txt").read_text().splitlines():
        e, r = ln.split()
        e = int(e)
        cm += (e + 1 - prev) * float(r) * 100
        prev = e + 1
        rows.append(f"{chrom}\t.\t{cm:.5f}\t{e + 1}\n")
    out.write_text("".join(rows))


# --- a pyrho map's shape at the linkage map's level (step 5, option a) -------

HW_BIN = 100_000  # the masks' windows (hetwin.tsv)


def read_rmap(path: pathlib.Path) -> tuple[list[int], list[float]]:
    """pyrho's rmap (start end rate-per-bp) -> boundaries and cumulative cM."""
    pos, cum = [], [0.0]
    for ln in path.read_text().splitlines():
        a, b, r = ln.split()
        a, b = int(a), int(b)
        if not pos:
            pos.append(a)
        elif a != pos[-1]:
            raise ValueError(f"{path}: interval at {a} does not start where the last ended ({pos[-1]})")
        pos.append(b)
        cum.append(cum[-1] + (b - a) * float(r) * 100)
    return pos, cum


def interp(pos: list[int], cum: list[float], x: float) -> float:
    """Cumulative cM at x, linear within intervals, flat beyond the ends."""
    if x <= pos[0]:
        return cum[0]
    if x >= pos[-1]:
        return cum[-1]
    i = bisect.bisect_right(pos, x) - 1
    return cum[i] + (cum[i + 1] - cum[i]) * (x - pos[i]) / (pos[i + 1] - pos[i])


def read_masks(hetwin: pathlib.Path, gaps: pathlib.Path) -> tuple[dict[str, set[int]], dict[str, list]]:
    """The masks of step 5 B (genome.py): 100 kb windows in the top 1% by
    Hobs/Hexp or by SNP count, and the population's gaps."""
    rows = [ln.split("\t") for ln in hetwin.read_text().splitlines() if ln]

    def q99(v: list[float]) -> float:
        v = sorted(v)
        k = (len(v) - 1) * 0.99  # numpy's default (linear) percentile
        i = int(k)
        return v[i] + (v[min(i + 1, len(v) - 1)] - v[i]) * (k - i)

    n_hi, r_hi = q99([float(r[2]) for r in rows]), q99([float(r[5]) for r in rows])
    bad: dict[str, set[int]] = {}
    for r in rows:
        if float(r[5]) > r_hi or float(r[2]) > n_hi:
            bad.setdefault(r[0], set()).add(int(r[1]) // HW_BIN)
    gp: dict[str, list] = {}
    for ln in gaps.read_text().splitlines():
        if ln:
            c, a, b = ln.split("\t")[:3]
            gp.setdefault(c, []).append((int(a), int(b)))
    return bad, gp


GAP = 100_000  # a gap: adjacent rows further apart than this


def het_windows(rows) -> list[str]:
    """hetwin.tsv's lines from (chrom, pos, phased GTs) of biallelic SNPs:
    per 100 kb window the SNP count, observed and expected heterozygosity
    (means over the SNPs) and their ratio."""
    w: dict[tuple[str, int], list] = {}
    for c, p, gts in rows:
        a = [(g[0] == "1") + (g[2] == "1") for g in gts]
        n = len(a)
        q = sum(a) / (2 * n)
        x = w.setdefault((c, p // HW_BIN), [0, 0.0, 0.0])
        x[0] += 1
        x[1] += sum(1 for y in a if y == 1) / n
        x[2] += 2 * q * (1 - q)
    return [f"{c}\t{k * HW_BIN}\t{n}\t{h / n:.4f}\t{e / n:.4f}\t{h / e if e else 0:.3f}"
            for (c, k), (n, h, e) in sorted(w.items(), key=lambda t: (int(t[0][0]), t[0][1]))]


def gap_lines(rows) -> list[str]:
    """gaps.tsv's lines from (chrom, pos) of every row, in file order."""
    out, prev = [], (None, 0)
    for c, p in rows:
        if c == prev[0] and p - prev[1] > GAP:
            out.append(f"{c}\t{prev[1]}\t{p}\t{p - prev[1]}")
        prev = (c, p)
    return out


def masks(vcf: pathlib.Path, out: pathlib.Path) -> None:
    """OUT/hetwin.tsv and OUT/gaps.tsv of a phased VCF (read with bcftools)."""
    import subprocess

    def query(fmt: str, *extra: str):
        p = subprocess.Popen(["bcftools", "query", "-f", fmt, *extra, str(vcf)], stdout=subprocess.PIPE, text=True)
        for ln in p.stdout:
            yield ln.rstrip("\n").split("\t")
        if p.wait():
            raise RuntimeError(f"bcftools query failed on {vcf}")

    snps = ((f[0], int(f[1]), f[2:]) for f in query("%CHROM\t%POS[\t%GT]\n", "-i", 'TYPE="snp" && N_ALT=1'))
    (out / "hetwin.tsv").write_text("".join(ln + "\n" for ln in het_windows(snps)))
    every = ((f[0], int(f[1])) for f in query("%CHROM\t%POS\n"))
    (out / "gaps.tsv").write_text("".join(ln + "\n" for ln in gap_lines(every)))


def compare(root: pathlib.Path, rmaps: pathlib.Path, hetwin: pathlib.Path, gaps: pathlib.Path) -> list[str]:
    """A pyrho map against the lifted linkage map in 1 Mb bins over the
    markers, per chromosome and over the genome: total cM, the bins kept
    by the masks (read_masks: no gap, no masked 100 kb window), their
    Spearman correlation; and the share of the pyrho map's cM in 100 kb
    windows of more than 20 cM."""
    import numpy as np
    from scipy.stats import spearmanr

    lifted = read_lifted(root / "elferink2010" / "galgal6.map")
    bad, gp = read_masks(hetwin, gaps)
    out = ["chr  pyrho_cM  Elf_cM  ratio  |  kept_bins  pyrho_kept  Elf_kept  ratio_kept  median_bin_ratio  Spearman"]
    allp, alle = [], []
    for c in sorted(lifted, key=int):
        f = rmaps / f"{c}.rmap"
        if not f.exists() or len(lifted[c][0]) < 10:
            continue
        st, en, r = np.loadtxt(f, ndmin=2).T
        cum = np.concatenate([[0], np.cumsum((en - st) * r * 100)])
        pos = np.concatenate([[st[0]], en])
        eb, ec = np.array(sorted(zip(*lifted[c])), float).T
        e = np.arange(max(eb[0], pos[0]), min(eb[-1], pos[-1]), 1e6)
        p_, e_ = np.diff(np.interp(e, pos, cum)), np.diff(np.interp(e, eb, ec))
        keep = np.array([not any(x < e[i + 1] and y > e[i] for x, y in gp.get(c, []))
                         and not (set(range(int(e[i] // HW_BIN), int(e[i + 1] // HW_BIN) + 1)) & bad.get(c, set()))
                         for i in range(len(p_))])
        ok = keep & (e_ > 0)
        mr = np.median(p_[ok] / e_[ok]) if ok.any() else np.nan
        rho = spearmanr(p_[keep], e_[keep])[0] if keep.sum() >= 5 else np.nan
        pk, ek = p_[keep].sum(), e_[keep].sum()
        out.append(f"{c:>3} {p_.sum():9.1f} {e_.sum():7.1f} {p_.sum() / e_.sum():6.2f}  | {keep.sum():3d}/{len(p_):3d} "
                   f"{pk:9.1f} {ek:8.1f} {pk / ek:6.2f} {mr:8.2f} {rho:8.2f}")
        allp += list(p_[keep])
        alle += list(e_[keep])
    allp, alle = np.array(allp), np.array(alle)
    pos_ = (allp > 0) & (alle > 0)
    out.append(f"genome, kept bins: n={len(allp)} Spearman {spearmanr(allp, alle)[0]:.2f}; log-log Pearson (bins >0) "
               f"{np.corrcoef(np.log(allp[pos_]), np.log(alle[pos_]))[0, 1]:.2f}; "
               f"total ratio {allp.sum() / alle.sum():.2f}")
    tot = hot = 0.0
    for f in rmaps.glob("*.rmap"):
        st, en, r = np.loadtxt(f, ndmin=2).T
        cm = (en - st) * r * 100
        w = np.bincount((st // HW_BIN).astype(int), weights=cm)
        tot += cm.sum()
        hot += w[w > 20].sum()
    out.append(f"whole genome: {tot:.0f} cM; windows > 20 cM / 100 kb hold {hot / tot:.0%}; rest {tot - hot:.0f} cM")
    return out


@dataclass
class Binned:
    """A chromosome's map in aligned bins [k bin, (k + 1) bin): rate per bp."""

    bin: int
    rates: list[float]

    def __post_init__(self) -> None:
        self._cum = [0.0]
        for r in self.rates:
            self._cum.append(self._cum[-1] + r * self.bin)

    def at(self, x: float) -> float:
        """Cumulative cM at x (0 at x = 0; the last bin's rate beyond)."""
        k = min(int(x // self.bin), len(self.rates) - 1)
        return (self._cum[k] + (x - k * self.bin) * self.rates[k]) * 100

    def edges(self) -> list[int]:
        return [k * self.bin for k in range(len(self.rates) + 1)]


def pyrho_chrom(pos: list[int], cum: list[float], bad: set[int], gaps: list, end: int, bin_: int,
                target: tuple[int, int, float], floor: float) -> tuple[Binned, dict]:
    """One chromosome: pyrho's cM in 100 kb windows; windows outside the
    map's extent, on a gap or masked take the median of the rest; summed
    into bin_ bins; scaled so [a, b) carries cM (target); then every bin at
    least floor x the target's mean rate, the rest rescaled so [a, b) still
    carries cM (until no bin changes side)."""
    if bin_ % HW_BIN:
        raise ValueError(f"bin {bin_} is not a multiple of {HW_BIN}")
    n = -(-end // bin_) * (bin_ // HW_BIN)
    win, ok = [], []
    for k in range(n):
        a0, a1 = k * HW_BIN, (k + 1) * HW_BIN
        win.append(interp(pos, cum, a1) - interp(pos, cum, a0))
        ok.append(a0 >= pos[0] and a1 <= pos[-1] and k not in bad
                  and not any(x < a1 and y > a0 for x, y in gaps))
    kept = sorted(w for w, o in zip(win, ok) if o)
    if not kept:
        raise ValueError("no window left after masking")
    med = (kept[(len(kept) - 1) // 2] + kept[len(kept) // 2]) / 2
    win = [w if o else med for w, o in zip(win, ok)]
    per = bin_ // HW_BIN
    raw = [sum(win[i:i + per]) / 100 / bin_ for i in range(0, n, per)]
    a, b, cm = target
    fl = floor * cm / 100 / (b - a)
    low: set[int] = set()
    for _ in range(100):
        # scale the free bins so the floored map carries cm over [a, b)
        m = Binned(bin_, [0.0 if k in low else r for k, r in enumerate(raw)])
        f = Binned(bin_, [fl if k in low else 0.0 for k in range(len(raw))])
        s = (cm - (f.at(b) - f.at(a))) / (m.at(b) - m.at(a))
        rates = [fl if k in low else r * s for k, r in enumerate(raw)]
        new = {k for k, r in enumerate(rates) if r < fl} | low
        if new == low:
            break
        low = new
    else:
        raise RuntimeError("floor did not settle")
    out = Binned(bin_, rates)
    return out, {"scale": s, "windows": n, "filled": n - len(kept), "bins": len(rates), "floored": len(low),
                 "floor_cM": sum(fl - raw[k] * s for k in low) * bin_ * 100, "cM": out.at(end)}


def cut(m: Binned, start: int, length: int) -> list[tuple[int, float]]:
    """(end, rate) of the stretch [start, start + length), 0-based ends
    relative to the stretch, cut at the map's bin edges."""
    xs = [x - start for x in m.edges() if start < x < start + length] + [length]
    out, prev = [], 0
    for x in xs:
        out.append((x - 1, (m.at(start + x) - m.at(start + prev)) / 100 / (x - prev)))
        prev = x
    return out


def pyrho_map(root: pathlib.Path, rmaps: pathlib.Path, hetwin: pathlib.Path, gaps: pathlib.Path,
              span: pathlib.Path, out: pathlib.Path, bin_: int, floor: float) -> dict:
    """A pyrho rmap dir -> out/genome.map (houki's, for span.tsv's
    chromosomes), out/stretches (the Elferink stretches' names, places and
    lengths: index.json as stretches writes it) and out/summary.json. Target
    per chromosome: the lifted map's cM over its marker span (> 10
    markers), else the class's uniform rate over pyrho's extent."""
    lifted = read_lifted(root / "elferink2010" / "galgal6.map")
    bad, gp = read_masks(hetwin, gaps)
    last = {c: int(b) for c, _, b in (ln.split("\t") for ln in span.read_text().splitlines())}
    index = json.loads((root / "elferink2010" / "stretches" / "index.json").read_text())
    chroms = set(last) | {r["chrom"] for rows in index.values() for r in rows}
    maps, summary = {}, {}
    for c in sorted(chroms, key=int):
        p = rmaps / f"{c}.rmap"
        if not p.exists():
            continue
        pos, cum = read_rmap(p)
        if c in lifted and len(lifted[c][0]) > 10:
            bp, cm = lifted[c]
            target, how = (bp[0], bp[-1], cm[-1] - cm[0]), "elferink"
        else:
            target, how = (pos[0], pos[-1], CLASS_CM_MB[c] * (pos[-1] - pos[0]) / 1e6), "class"
        end = max(last.get(c, 0), pos[-1], target[1]) + bin_
        maps[c], summary[c] = pyrho_chrom(pos, cum, bad.get(c, set()), gp.get(c, []), end, bin_, target, floor)
        summary[c]["target"] = how
    with open(out / "genome.map", "w") as fh:
        for c, b in last.items():
            xs = list(range(1, b + bin_ + 1, bin_))
            if c in maps:
                ys = [maps[c].at(x) for x in xs]
            elif c in lifted and len(lifted[c][0]) > 10:
                at = cm_at(*lifted[c])
                ys = [at(x) for x in xs]
            else:
                ys = [x * CLASS_CM_MB[c] / 1e6 for x in xs]
            for x, y in zip(xs, ys):
                fh.write(f"{c}\t.\t{y - ys[0]:.5f}\t{x}\n")
    d = out / "stretches"
    d.mkdir(parents=True, exist_ok=True)
    new: dict = {}
    for k, rows in index.items():
        new[k] = []
        for r in rows:
            rates = cut(maps[r["chrom"]], r["start"], r["length"])
            (d / f"{r['name']}.txt").write_text("".join(f"{e} {x:.6e}\n" for e, x in rates))
            tot = sum((e + 1 - (rates[i - 1][0] + 1 if i else 0)) * x for i, (e, x) in enumerate(rates))
            new[k].append({**r, "cM_per_Mb": round(tot / r["length"] * 1e8, 3),
                           "bins_zero": sum(x == 0 for _, x in rates)})
    (d / "index.json").write_text(json.dumps(new, indent=1))
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def floor_rates(lengths: list[int], rates: list[float], fl: float) -> tuple[list[float], int]:
    """Every rate at least fl, the others scaled so the total (sum of
    length x rate) is kept; and how many were raised."""
    total = sum(l * r for l, r in zip(lengths, rates))
    low: set[int] = set()
    for _ in range(100):
        fixed = sum(lengths[k] * fl for k in low)
        free = sum(l * r for k, (l, r) in enumerate(zip(lengths, rates)) if k not in low)
        s = (total - fixed) / free
        out = [fl if k in low else r * s for k, r in enumerate(rates)]
        new = {k for k, r in enumerate(out) if r < fl} | low
        if new == low:
            return out, len(low)
        low = new
    raise RuntimeError("floor did not settle")


def elferink_floor(root: pathlib.Path, span: pathlib.Path, out: pathlib.Path, floor: float) -> dict:
    """Option b: the lifted map's genome map (houki_genome) and its
    stretches with every BIN bin's rate at least floor x the chromosome's
    mean over the marker span; a stretch keeps its cM, a chromosome its cM
    up to the last point. out/genome.map, out/stretches (same names)."""
    lifted = read_lifted(root / "elferink2010" / "galgal6.map")
    mean = {c: (cm[-1] - cm[0]) / 100 / (bp[-1] - bp[0]) for c, (bp, cm) in lifted.items() if len(bp) > 10}
    houki_genome(root, span, out / "genome.raw.map")
    rows: dict[str, list[tuple[int, float]]] = {}
    for ln in (out / "genome.raw.map").read_text().splitlines():
        c, _, cm, bp = ln.split("	")
        rows.setdefault(c, []).append((int(bp), float(cm)))
    raised = {"genome": 0, "genome_bins": 0, "stretches": 0, "stretch_bins": 0}
    with open(out / "genome.map", "w") as fh:
        for c, pts in rows.items():
            ys = [y for _, y in pts]
            if c in mean:
                ls = [b - a for (a, _), (b, _) in zip(pts, pts[1:])]
                rs = [(y1 - y0) / 100 / l for y0, y1, l in zip(ys, ys[1:], ls)]
                rs, n = floor_rates(ls, rs, floor * mean[c])
                raised["genome"] += n
                raised["genome_bins"] += len(rs)
                ys = [0.0]
                for l, r in zip(ls, rs):
                    ys.append(ys[-1] + l * r * 100)
            for (x, _), y in zip(pts, ys):
                fh.write(f"{c}\t.\t{y:.5f}\t{x}\n")
    src = root / "elferink2010" / "stretches"
    d = out / "stretches"
    d.mkdir(parents=True, exist_ok=True)
    index = json.loads((src / "index.json").read_text())
    for rws in index.values():
        for r in rws:
            ends, rs = zip(*((int(e), float(x)) for e, x in
                             (ln.split() for ln in (src / f"{r['name']}.txt").read_text().splitlines())))
            ls = [e + 1 - (ends[i - 1] + 1 if i else 0) for i, e in enumerate(ends)]
            rs, n = floor_rates(ls, list(rs), floor * mean[r["chrom"]])
            raised["stretches"] += n
            raised["stretch_bins"] += len(rs)
            r["bins_zero"] = sum(x == 0 for x in rs)
            (d / f"{r['name']}.txt").write_text("".join(f"{e} {x:.6e}\n" for e, x in zip(ends, rs)))
    (d / "index.json").write_text(json.dumps(index, indent=1))
    return raised


def main(argv: list[str]) -> None:
    if len(argv) == 3 and argv[0] == "masks":
        out = pathlib.Path(argv[2])
        out.mkdir(parents=True, exist_ok=True)
        masks(pathlib.Path(argv[1]), out)
        return
    if len(argv) == 5 and argv[0] == "compare":
        print("\n".join(compare(*(pathlib.Path(a) for a in argv[1:]))))
        return
    if len(argv) == 5 and argv[0] == "floor":
        out = pathlib.Path(argv[3])
        out.mkdir(parents=True, exist_ok=True)
        print(json.dumps(elferink_floor(pathlib.Path(argv[1]), pathlib.Path(argv[2]), out, float(argv[4]))))
        return
    if len(argv) == 9 and argv[0] == "pyrho":
        out = pathlib.Path(argv[6])
        out.mkdir(parents=True, exist_ok=True)
        s = pyrho_map(*(pathlib.Path(a) for a in argv[1:7]), int(argv[7]), float(argv[8]))
        print("chrom  target  scale  filled/windows  floored/bins  floor_cM  cM")
        for c, d in s.items():
            print(c, d["target"], f"{d['scale']:.3g}", f"{d['filled']}/{d['windows']}",
                  f"{d['floored']}/{d['bins']}", f"{d['floor_cM']:.2f}", f"{d['cM']:.1f}")
        return
    if len(argv) == 4 and argv[0] == "houki":
        print(json.dumps(houki_genome(pathlib.Path(argv[1]), pathlib.Path(argv[2]), pathlib.Path(argv[3]))))
        return
    if len(argv) == 2 and argv[0] == "stretches":
        for k, rows in stretches(pathlib.Path(argv[1])).items():
            v = [r["cM_per_Mb"] for r in rows]
            print(f"r/mu {k}: {len(rows)} stretches, cM/Mb {min(v):.2f}-{max(v):.2f}, "
                  f"mean {sum(v) / len(v):.2f}, zero bins {sum(r['bins_zero'] for r in rows)}")
        return
    if len(argv) != 2 or argv[0] != "build":
        sys.exit(__doc__)
    s = build(pathlib.Path(argv[1]))
    tot: dict[str, int] = {}
    for n in s["drops"].values():
        for k, v in n.items():
            tot[k] = tot.get(k, 0) + v
    print(json.dumps(tot, indent=1))
    print("chrom  Mb  cM  cM/Mb  kept")
    for c, d in s["chromosomes"].items():
        print(c, d["Mb"], d["cM"], d["cM_per_Mb"], s["drops"]["GGA" + c]["kept"])


if __name__ == "__main__":
    main(sys.argv[1:])
