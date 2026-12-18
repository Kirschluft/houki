#!/usr/bin/env python3
"""The Bonn Ixworth panel's own scan read against profile D's simulated
null (E27 Part 2, step 4; plans/post_release.md).

    python3 -m prototype.evaluation.chicken.e27_panel scan HOUKI VCF OUT THREADS
    python3 -m prototype.evaluation.chicken.e27_panel eval GRID OUT [ERRNULL RATE]
    python3 -m prototype.evaluation.chicken.e27_panel errnull ERRNULL HOUKI R_MU RATE MISSING FIRST LAST JOBS [map]
    python3 -m prototype.evaluation.chicken.e27_panel summary ERRNULL OUT

scan runs houki over the phased panel (one-population statistics: the
panel has no DOM or GGS birds, so no XP statistic) into OUT/<stat>.out,
and the rows' span per chromosome into OUT/span.tsv. eval reads the
profile D grid (GRID, the root of grid "ixworth") and writes OUT/eval.json
and a summary on stdout. With ERRNULL and RATE, the null is instead
profile D's neutral history through the data's pipeline (errnull below),
and the output eval_e<RATE x 1e5>.json.

errnull simulates replicates FIRST..LAST of profile D's null at r/mu
R_MU (the grid's cell, its seeds), writes the 49 birds' genotypes once
(ERRNULL/rm<R_MU>/truth), then per RATE: every genotype missing with
probability MISSING, else replaced by one of the two other genotypes with
probability RATE; Beagle 5.5 (`nix run .#beagle`, burnin 20, iterations
50, one thread) phases and imputes as for the panel; houki scans the
result (ERRNULL/rm<R_MU>/e<RATE x 1e5>/r<rep>/). With "map", replicate
rep runs on the Elferink map's stretch rep mod n of its class (e27
map_name; chicken_map.py stretches) instead of the uniform r, and the
stretch is noted in the replicate's directory (STRETCH). summary prints raw
scores of the panel (OUT) per chromosome class beside every error rate
under ERRNULL: the rate is read off where iHH12 and H12 match.

The grid's score is the largest signal within 0.25 reach of the site
(reach 1 / (r 20)); here every null replicate and every chromosome is
tiled into windows of that width (0.5 reach, kept LINE_EDGE from the
ends), the null's windows give the 1% threshold, and the real windows
beyond it are counted. The real alleles are REF/ALT, not ancestral, so
both sides are coded by the minor allele: frequency folded, iHS and nSL
(phased and unphased) negated where allele 1 is the major one (exact:
they change sign when the alleles swap; iHH12 does not change). Each null
is normalised by its own loci, as a user with that null would.
Chromosome classes (Elferink et al. 2010): GGA1-5 against r/mu 11,
GGA21-33 against r/mu 52, GGA6-20 (r/mu 18, not simulated) against both.
"""

import dataclasses
import json
import pathlib
import subprocess
import sys

import numpy as np

from . import e27 as E
from .. import metrics as M
from .. import run as R

STATS = ("ihs", "nsl", "ihh12", "h12", "uihs", "unsl")
SIGNED = ("ihs", "nsl", "uihs", "unsl")
KEY_M = 0.25  # half-width in reaches, the grid's headline
NULLS = (("D", None), ("village", "village"), ("line", "line"), ("const", "const"))
CLASSES = {11: [str(c) for c in range(1, 6)], 52: [str(c) for c in range(21, 34)],
           "18 vs 11": [str(c) for c in range(6, 21)], "18 vs 52": [str(c) for c in range(6, 21)]}
QUANTS = (0.5, 0.9, 0.99)


def scan(binary: str, vcf: str, out: pathlib.Path, threads: int) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for st in STATS:
        flags, _ = R.STATS[st]
        cmd = [binary, *flags, vcf, "--threads", str(threads), "--no-norm", "--out", str(out / f"{st}.out")]
        r = subprocess.run(cmd, capture_output=True, text=True)
        (out / f"{st}.log").write_text(r.stderr)
        if r.returncode != 0:
            raise RuntimeError(f"{' '.join(cmd)}:\n{r.stderr[-2000:]}")
    q = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\n", vcf], capture_output=True, text=True,
                       check=True)
    span: dict[str, list[int]] = {}
    for line in q.stdout.splitlines():
        c, p = line.split("\t")
        p = int(p)
        s = span.setdefault(c, [p, p])
        s[0], s[1] = min(s[0], p), max(s[1], p)
    (out / "span.tsv").write_text("".join(f"{c}\t{a}\t{b}\n" for c, (a, b) in span.items()))


def fold(st: str, dac: np.ndarray, score: np.ndarray, n_hap: int) -> tuple[np.ndarray, np.ndarray]:
    """Minor-allele coding: folded frequency, signed scores negated where
    allele 1 is the major one."""
    p = dac.astype(np.float64) / n_hap
    x = score.astype(np.float64)
    if st in SIGNED:
        x = np.where(p > 0.5, -x, x)
    return np.minimum(p, 1 - p), x


class Norm:
    """A null's bins (its own loci, folded) and the signal it ranks."""

    def __init__(self, st: str, null_d: dict, n_hap: int):
        self.st, self.n_hap = st, n_hap
        if st not in R.WINDOWED:
            f, x = fold(st, null_d["dac"], null_d["score"], n_hap)
            self.bins = M.Bins(f, x, st in M.FREQ_BINNED)

    def signal(self, d: dict) -> np.ndarray:
        if self.st in R.WINDOWED:
            return d["score"].astype(np.float64)
        f, x = fold(self.st, d["dac"], d["score"], self.n_hap)
        z = self.bins.normalise(f, x)
        return z if self.st in M.ONE_SIDED else np.abs(z)


def window_max(lo: np.ndarray, hi: np.ndarray, p: np.ndarray, e: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Per window [lo, hi]: the largest v of the rows overlapping it (H12:
    window rows; else loci, e = p); 0 without one, as the grid's scores."""
    good = ~np.isnan(v)
    p, e, v = p[good], e[good], v[good]
    order = np.argsort(p)
    p, e, v = p[order], e[order], v[order]
    out = np.zeros(len(lo))
    # Rows overlapping [a, b]: p <= b and e >= a. Window rows are at most a
    # few hundred kb, so search p in [a - maxlen, b] and filter.
    maxlen = int((e - p).max()) if len(p) else 0
    for i, (a, b) in enumerate(zip(lo, hi)):
        j0, j1 = np.searchsorted(p, a - maxlen), np.searchsorted(p, b, side="right")
        sel = e[j0:j1] >= a
        if sel.any():
            out[i] = v[j0:j1][sel].max()
    return out


def tiles(first: float, last: float, width: float) -> tuple[np.ndarray, np.ndarray]:
    """Windows of `width` from first to last (whole windows only), centred."""
    n = int((last - first) // width)
    if n <= 0:
        return np.empty(0), np.empty(0)
    start = first + ((last - first) - n * width) / 2
    lo = start + width * np.arange(n)
    return lo, lo + width


def null_windows(c: E.Cell, null_d: dict, sig: np.ndarray, width: float) -> np.ndarray:
    windowed = "end" in null_d
    off, pos = null_d["offsets"], null_d["pos"].astype(np.int64)
    end = null_d["end"].astype(np.int64) if windowed else pos
    lo, hi = tiles(E.LINE_EDGE, c.length - E.LINE_EDGE, width)
    out = [window_max(lo, hi, pos[off[i]:off[i + 1]], end[off[i]:off[i + 1]], sig[off[i]:off[i + 1]])
           for i in range(len(off) - 1)]
    return np.concatenate(out)


def read_real(path: pathlib.Path, st: str, n_hap: int) -> dict:
    """{chrom: {pos, end, dac, score}} of a houki .out."""
    with open(path) as fh:
        names = fh.readline().rstrip("\n").split("\t")
    win = st in R.WINDOWED
    cols = ["chr", "start", "end", "h12"] if win else ["chr", "pos", "freq", R.STATS[st][1]]
    idx = [names.index(x) for x in cols]
    chrom = np.loadtxt(path, dtype=str, skiprows=1, usecols=[idx[0]], delimiter="\t")
    a = np.loadtxt(path, skiprows=1, usecols=idx[1:], delimiter="\t")
    out = {}
    for ch in np.unique(chrom):
        s = chrom == ch
        if win:
            out[str(ch)] = {"pos": a[s, 0].astype(np.int64), "end": a[s, 1].astype(np.int64),
                            "score": a[s, 2]}
        else:
            out[str(ch)] = {"pos": a[s, 0].astype(np.int64), "dac": np.rint(a[s, 1] * n_hap),
                            "score": a[s, 2]}
    return out


def load_outs(root: pathlib.Path) -> dict:
    """The houki outputs of every finished replicate under root (r*/DONE),
    as e27.load arranges a grid cell's: {stat: {offsets, pos, ...}}."""
    reps = sorted(root.glob("r*/DONE"))
    if not reps:
        raise FileNotFoundError(root)
    out = {}
    for st in STATS:
        parts = [read_real(d.parent / f"{st}.out", st, E.IX_N).get("1") for d in reps]
        parts = [p for p in parts if p is not None]
        d = {"offsets": np.concatenate([[0], np.cumsum([len(p["pos"]) for p in parts])])}
        for k in parts[0]:
            d[k] = np.concatenate([p[k] for p in parts])
        out[st] = d
    return out


def rate_dir(rate: float) -> str:
    return f"e{round(rate * 1e5)}"


def evaluate(grid: pathlib.Path, out: pathlib.Path, errnull: pathlib.Path | None = None,
             rate: float = 0.0) -> dict:
    span = {c: (int(a), int(b)) for c, a, b in
            (ln.split("\t") for ln in (out / "span.tsv").read_text().splitlines())}
    real = {st: read_real(out / f"{st}.out", st, E.IX_N) for st in STATS}
    res: dict = {"stats": STATS, "key_m": KEY_M, "classes": {}, "real_loci": {
        st: int(sum(len(d["pos"]) for d in real[st].values())) for st in STATS}}
    for cls, chroms in CLASSES.items():
        r_mu = cls if isinstance(cls, int) else int(cls.split()[-1])
        sw = E.ixworth(r_mu, "breed", 0.2)
        width = 2 * KEY_M * sw.reach
        rows: dict = {"r_mu": r_mu, "width": width, "chroms": chroms, "nulls": {}}
        nulls = NULLS if errnull is None else (("D+errors", None),)
        for nname, h in nulls:
            nc = sw.null(h)
            try:
                nd = (E.load(grid, nc) if errnull is None
                      else load_outs(errnull / f"rm{r_mu}" / rate_dir(rate)))
            except FileNotFoundError:
                continue
            per: dict = {}
            for st in STATS:
                if st not in nd:
                    continue
                norm = Norm(st, nd[st], E.IX_N)
                nw = null_windows(nc, nd[st], norm.signal(nd[st]), width)
                thr = float(np.quantile(nw, 1 - E.FPR))
                rw, where = [], []
                for ch in chroms:
                    if ch not in real[st] or ch not in span:
                        continue
                    d = real[st][ch]
                    lo, hi = tiles(span[ch][0] + E.LINE_EDGE, span[ch][1] - E.LINE_EDGE, width)
                    if not len(lo):
                        continue
                    v = norm.signal(d)
                    m = window_max(lo, hi, d["pos"], d.get("end", d["pos"]), v)
                    rw.append(m)
                    where += [(ch, int(a), int(b), float(x)) for a, b, x in zip(lo, hi, m) if x > thr]
                rw = np.concatenate(rw) if rw else np.empty(0)
                per[st] = {
                    "thr": thr, "null_windows": int(len(nw)), "real_windows": int(len(rw)),
                    "real_empty": int((rw == 0).sum()), "beyond": int((rw > thr).sum()),
                    "share": float((rw > thr).mean()) if len(rw) else float("nan"),
                    "null_q": [float(np.quantile(nw, q)) for q in QUANTS],
                    "real_q": [float(np.quantile(rw, q)) for q in QUANTS] if len(rw) else [],
                    "where": sorted(where, key=lambda w: -w[3]),
                }
            rows["nulls"][nname] = per
        res["classes"][str(cls)] = rows
    name = "eval.json" if errnull is None else f"eval_{rate_dir(rate)}.json"
    (out / name).write_text(json.dumps(res, indent=1))
    return res


def regions(where_by_stat: dict[str, list]) -> list[tuple]:
    """Windows beyond the threshold, merged across statistics where they
    touch: (chrom, start, end, statistics)."""
    w = sorted((ch, a, b, st) for st, ws in where_by_stat.items() for ch, a, b, _ in ws)
    out: list[list] = []
    for ch, a, b, st in w:
        if out and out[-1][0] == ch and a <= out[-1][2]:
            out[-1][2] = max(out[-1][2], b)
            out[-1][3].add(st)
        else:
            out.append([ch, a, b, {st}])
    return [(ch, a, b, sorted(s)) for ch, a, b, s in out]


def summary(res: dict) -> str:
    lines = []
    for cls, rows in res["classes"].items():
        lines.append(f"\n## GGA {rows['chroms'][0]}-{rows['chroms'][-1]} against r/mu {rows['r_mu']}"
                     f" (class {cls}; windows {rows['width'] / 1e3:.0f} kb)\n")
        lines.append("| null | stat | thr | null win | real win (empty) | beyond | share |"
                     " null q50/90/99 | real q50/90/99 |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for nname, per in rows["nulls"].items():
            for st, r in per.items():
                lines.append(f"| {nname} | {st} | {r['thr']:.3f} | {r['null_windows']} | {r['real_windows']}"
                             f" ({r['real_empty']}) | {r['beyond']} | {r['share']:.3f} | "
                             + "/".join(f"{x:.2f}" for x in r["null_q"]) + " | "
                             + "/".join(f"{x:.2f}" for x in r["real_q"]) + " |")
        d = rows["nulls"].get("D", rows["nulls"].get("D+errors", {}))
        lines.append("\nRegions beyond D's threshold (merged across statistics):\n")
        for ch, a, b, sts in regions({st: r["where"] for st, r in d.items()}):
            lines.append(f"- {ch}:{a / 1e6:.2f}-{b / 1e6:.2f} Mb: {', '.join(sts)}")
    return "\n".join(lines) + "\n"


# --- profile D's null through the data's pipeline ----------------------------


def stretch(r_mu: int, rep: int) -> str:
    """The map stretch replicate rep runs on (the class's stretches in turn)."""
    rows = json.loads((E.MAP_DIR / "index.json").read_text())[str(r_mu)]
    return rows[rep % len(rows)]["name"]


def truth(root: pathlib.Path, r_mu: int, rep: int, mapped: bool = False) -> pathlib.Path:
    """The replicate's 49 birds, phased as simulated (simulated once)."""
    p = root / f"rm{r_mu}" / "truth" / f"r{rep}.vcf"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        c = E.ixworth(r_mu, "breed", 0.2).null()
        if mapped:
            c = dataclasses.replace(c, map_name=stretch(r_mu, rep))
        ts, _, _ = E.simulate_replicate(c, rep)
        ts = E.line_panel(ts, c.n_hap, c.n_hap).simplify(np.arange(c.n_hap))
        tmp = p.with_suffix(".tmp")
        tmp.write_bytes(R.vcf_bytes(ts))
        tmp.rename(p)
    return p


def with_errors(text: str, rate: float, missing: float, rng) -> str:
    """Unphased genotypes, each missing with probability `missing`, else
    replaced by one of the two others with probability `rate`."""
    rows = []
    for ln in text.splitlines():
        if ln.startswith("#"):
            rows.append(ln)
            continue
        f = ln.split("\t")
        u = rng.random(len(f) - 9)
        gts = []
        for i, g in enumerate(f[9:]):
            a = int(g[0]) + int(g[2])
            if u[i] < missing:
                gts.append("./.")
                continue
            if u[i] < missing + rate:
                a = int(rng.choice([x for x in (0, 1, 2) if x != a]))
            gts.append(("0/0", "0/1", "1/1")[a])
        rows.append("\t".join(f[:9] + gts))
    return "\n".join(rows) + "\n"


def errnull_rep(root: pathlib.Path, binary: str, r_mu: int, rate: float, missing: float, rep: int,
                mapped: bool = False) -> None:
    d = root / f"rm{r_mu}" / rate_dir(rate) / f"r{rep}"
    if (d / "DONE").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    if mapped:
        (d / "STRETCH").write_text(stretch(r_mu, rep) + "\n")
    rng = np.random.default_rng([rep, round(rate * 1e5), 7])
    (d / "in.vcf").write_text(with_errors(truth(root, r_mu, rep, mapped).read_text(), rate, missing, rng))
    env = {**__import__("os").environ, "BEAGLE_JAVA_OPTS": "-Xmx3g"}
    subprocess.run(["nix", "run", ".#beagle", "--", f"gt={d / 'in.vcf'}", f"out={d / 'phased'}",
                    "burnin=20", "iterations=50", "nthreads=1"], check=True, capture_output=True, env=env)
    for st in STATS:
        flags, _ = R.STATS[st]
        subprocess.run([binary, *flags, str(d / "phased.vcf.gz"), "--threads", "1", "--no-norm",
                        "--out", str(d / f"{st}.out")], check=True, capture_output=True)
    (d / "in.vcf").unlink()
    (d / "DONE").write_text("")


def errnull(root: pathlib.Path, binary: str, r_mu: int, rate: float, missing: float, reps: range,
            jobs: int, mapped: bool = False) -> None:
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(jobs) as ex:
        list(ex.map(truth, [root] * len(reps), [r_mu] * len(reps), reps, [mapped] * len(reps)))
        list(ex.map(errnull_rep, *zip(*[(root, binary, r_mu, rate, missing, r, mapped) for r in reps])))


EDGES = np.linspace(0.05, 0.5, 11)


def raw_summary(st: str, ds: list[dict]) -> str:
    """H12: median / 90% of the window values; iHH12: the mean; the
    others: mean / SD within ten folded-frequency bins (.05-.5),
    averaged."""
    if st == "h12":
        x = np.concatenate([d["score"] for d in ds])
        return f"{np.median(x):.3f} / {np.quantile(x, .9):.3f}"
    f, x = fold(st, np.concatenate([d["dac"] for d in ds]), np.concatenate([d["score"] for d in ds]), E.IX_N)
    ok = ~np.isnan(x) & (f >= .05)
    f, x = f[ok], x[ok]
    if st == "ihh12":
        return f"{x.mean():.3f}"
    k = np.clip(np.digitize(f, EDGES) - 1, 0, 9)
    return f"{x.mean():.3f} / {np.mean([x[k == i].std() for i in range(10)]):.3f}"


def raw_table(root: pathlib.Path, out: pathlib.Path) -> str:
    real = {st: read_real(out / f"{st}.out", st, E.IX_N) for st in STATS}
    lines = ["| source | " + " | ".join(STATS) + " |", "|---|" + "---|" * len(STATS)]
    for r_mu, chroms in ((11, range(1, 6)), (52, range(21, 34))):
        cs = [str(c) for c in chroms]
        lines.append(f"| panel GGA{cs[0]}-{cs[-1]} | "
                     + " | ".join(raw_summary(st, [real[st][c] for c in cs if c in real[st]]) for st in STATS) + " |")
        for d in sorted((root / f"rm{r_mu}").glob("e*"), key=lambda p: int(p.name[1:])):
            try:
                nd = load_outs(d)
            except FileNotFoundError:
                continue
            n = len(nd["ihs"]["offsets"]) - 1
            cells = []
            for st in STATS:
                o = nd[st]["offsets"]
                ds = [{k: v[o[i]:o[i + 1]] for k, v in nd[st].items() if k != "offsets"} for i in range(len(o) - 1)]
                cells.append(raw_summary(st, ds))
            lines.append(f"| D, r/mu {r_mu}, {int(d.name[1:]) / 1e3:.2f}% ({n}) | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def main(argv: list[str]) -> None:
    if argv[:1] == ["scan"] and len(argv) == 5:
        scan(argv[1], argv[2], pathlib.Path(argv[3]), int(argv[4]))
    elif argv[:1] == ["eval"] and len(argv) == 3:
        sys.stdout.write(summary(evaluate(pathlib.Path(argv[1]), pathlib.Path(argv[2]))))
    elif argv[:1] == ["eval"] and len(argv) == 5:
        sys.stdout.write(summary(evaluate(pathlib.Path(argv[1]), pathlib.Path(argv[2]), pathlib.Path(argv[3]),
                                          float(argv[4]))))
    elif argv[:1] == ["errnull"] and (len(argv) == 9 or (len(argv) == 10 and argv[9] == "map")):
        errnull(pathlib.Path(argv[1]), argv[2], int(argv[3]), float(argv[4]), float(argv[5]),
                range(int(argv[6]), int(argv[7]) + 1), int(argv[8]), len(argv) == 10)
    elif argv[:1] == ["summary"] and len(argv) == 3:
        sys.stdout.write(raw_table(pathlib.Path(argv[1]), pathlib.Path(argv[2])))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
