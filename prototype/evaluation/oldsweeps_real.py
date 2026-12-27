"""The two old-sweep scores of research.md 3.49, the share of long-sharing pairs
and nucleotide diversity in windows, on a real genome (research.md 3.51).

    python -I prototype/evaluation/oldsweeps_real.py --root DIR extract --phased VCF --calls VCF
    python -I prototype/evaluation/oldsweeps_real.py --root DIR ibd
    python -I prototype/evaluation/oldsweeps_real.py --root DIR scan --phased VCF --houki BIN
    python -I prototype/evaluation/oldsweeps_real.py --root DIR windows
    python -I prototype/evaluation/oldsweeps_real.py --root DIR analyse
    python -I prototype/evaluation/oldsweeps_real.py --root DIR extra
    python -I prototype/evaluation/oldsweeps_real.py --root DIR sim
    python -I prototype/evaluation/oldsweeps_real.py --root DIR check --calls VCF

The panel is 98 haplotypes. --phased is the phased and imputed VCF, --calls the
genotypes before phasing at the same positions, both indexed. Under --root:
panel/ (one npz per chromosome), houki/ (scans), sim/ and tables/.

`extract` reads the two VCFs, `ibd` scores ibd25 at every locus, `scan` runs
houki with its defaults and with --recommended, `windows` writes the window
tables of every score, `analyse` the ranks of the known loci, what the top
windows hold, how the scores agree, the spread of ibd25 and the counts of work,
`extra` what was looked at after those, `sim` the raw ibd25 of simulations of
research.md 3.49, and `check` compares ibd25 with oldsweeps.py and a brute
force, the tiles with houki's window files and AN and AC with the genotypes.

Choices, fixed before any score was computed:

- Loci are positions on one row with a minor allele frequency of at least 0.05.
  pi and D are oldsweeps.window_stats over the segregating rows.
- ibd25 is oldsweeps.py's, computed by hashing. A locus within 25 kb of the
  first or last locus of its chromosome is not scored.
- Windows lie inside the chromosome: 100 kb (50 kb for pi50) every 10 kb, and
  100 kb tiles as houki's window files. A window is scored if it holds 10 loci
  with an ibd25 score (50 kb: 10 loci).
- A rank is (windows strictly more extreme + 1) / windows. The top 1% is the
  ceil(windows / 100) most extreme, ties in genome order.
- A score holds up if the window at TSHR is in its top 1% and at most 30% of
  its top 1% lie in the tenth of windows with the fewest loci.
- Callable length A is the window less its stretches of 10 kb or more without
  a row, B is 1 kb for each 1 kb cell with a row called in 90% of samples.
  Both files hold variant rows only, so neither is a callability mask.
"""
from __future__ import annotations

import argparse
import dataclasses
import pathlib
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import allelefree as af  # noqa: E402
from evaluation import oldsweeps as O  # noqa: E402

M = 98
T = O.T
GAP = 10_000
CHROMS = [str(c) for c in list(range(1, 29)) + [30, 31, 32, 33]]
# Ensembl GRCg6a gene coordinates; only TSHR enters the rule
GENES = {"TSHR": ("5", 40_973_083, 41_021_853),
         "TBC1D1": ("4", 69_696_354, 69_785_880),
         "BCO2": ("24", 6_140_063, 6_160_981)}
GRIDS = (("slide100", 100_000, 10_000), ("slide50", 50_000, 10_000),
         ("tile100", 100_000, 100_000))
HF = {"def_ihs": ("def.ihs.out.100bins.norm", "norm_ihs"),
      "def_nsl": ("def.nsl.out.100bins.norm", "norm_nsl"),
      "def_ihh12": ("def.ihh12.out.norm", "norm_ihh12"),
      "rec_ihs": ("rec.ihs.out.100bins.norm", "norm_ihs"),
      "rec_nsl": ("rec.nsl.out.100bins.norm", "norm_nsl"),
      "rec_ihh12": ("rec.ihh12.out.density.norm", "norm_ihh12")}
# score -> (column, sign): sign * column is large = sweep
HK = {"iHS share (def)": ("def_ihs_share", 1), "iHS mean|z| (def)": ("def_ihs_mean", 1),
      "nSL share (def)": ("def_nsl_share", 1), "nSL mean|z| (def)": ("def_nsl_mean", 1),
      "iHH12 share (def)": ("def_ihh12_share", 1), "iHH12 max (def)": ("def_ihh12_max", 1),
      "iHS share (rec)": ("rec_ihs_share", 1), "nSL share (rec)": ("rec_nsl_share", 1),
      "iHH12 mean (rec)": ("rec_ihh12_mean", 1)}
S100 = {"ibd25 mean": ("ibd_mean", 1), "ibd25 top10": ("ibd_top10", 1), "pi100": ("pi", -1),
        "pi100 /callable A": ("pi_A", -1), "pi100 /callable B": ("pi_B", -1),
        "pi100 from calls": ("pi_calls", -1), "D100": ("D", -1), **HK}
S50 = {"pi50": ("pi", -1), "pi50 /callable A": ("pi_A", -1),
       "pi50 /callable B": ("pi_B", -1), "D50": ("D", -1)}
SCORES = {"slide100": S100, "slide50": S50,
          "tile100": {**S100, "pi50 (halves)": ("pi50", -1), "pi50 (halves) /A": ("pi50_A", -1)}}
# chromosome, from, to: the block of long shared haplotypes of research.md 3.10
BLOCK = ("5", 34_000_000, 41_100_000)


def write(t, root, name, **kw):
    (root / "tables").mkdir(parents=True, exist_ok=True)
    t.to_csv(root / "tables" / name, sep="\t", **{"index": False, **kw})


# --- extract -------------------------------------------------------------------

def lengths(calls):
    t = subprocess.run(["bcftools", "index", "-s", calls], capture_output=True, text=True,
                       check=True).stdout
    return {r.split("\t")[0]: (int(r.split("\t")[1]), int(r.split("\t")[2]))
            for r in t.splitlines()}


def stream(args):
    p = subprocess.Popen(args, stdout=subprocess.PIPE)
    yield from p.stdout
    assert p.wait() == 0, args


def extract_one(a):
    root, phased, calls, c, (length, nrows) = a
    n = M // 2
    pos = np.empty(nrows, np.int64)
    out = np.empty((nrows, (M + 7) // 8), np.uint8)
    lut = np.full(256, 9, np.uint8)
    lut[ord("0")], lut[ord("1")] = 0, 1
    i, buf = 0, []

    def flush(i, buf):
        k = len(buf)
        g = lut[np.frombuffer(b"".join(buf), np.uint8).reshape(k, n * 3)]
        g = np.delete(g, np.arange(1, n * 3, 3), 1)
        assert (g <= 1).all()
        out[i - k:i] = np.packbits(g, axis=1)

    for line in stream(["bcftools", "query", "-r", c, "-f", "%POS\t[%GT]\n", phased]):
        p, g = line.rstrip(b"\n").split(b"\t")
        assert len(g) == n * 3 and g[1:2] == b"|"
        pos[i] = int(p)
        i += 1
        buf.append(g)
        if len(buf) == 50_000:
            flush(i, buf)
            buf = []
    if buf:
        flush(i, buf)
    np.savez(root / "panel" / f"{c}.npz", pos=pos[:i], G=out[:i], length=length)
    f = np.loadtxt(stream(["bcftools", "query", "-r", c, "-f", "%POS\t%AN\t%AC\n", calls]),
                   dtype=np.int64, ndmin=2)
    np.savez(root / "panel" / f"{c}.filt.npz", pos=f[:, 0], an=f[:, 1], ac=f[:, 2])
    same = i == len(f) and (pos[:i] == f[:, 0]).all()
    return c, i, len(f), nrows, bool(same)


def cmd_extract(a):
    (a.root / "panel").mkdir(parents=True, exist_ok=True)
    L = lengths(a.calls)
    todo = [(a.root, a.phased, a.calls, c, L[c]) for c in sorted(a.chroms, key=lambda c: -L[c][1])]
    with ProcessPoolExecutor(a.jobs) as ex:
        for r in ex.map(extract_one, todo):
            print("chromosome {}: {} phased rows, {} call rows, same positions {}".format(
                r[0], r[1], r[2], r[4]), flush=True)
            assert r[4], r


# --- ibd25 ---------------------------------------------------------------------

def loci(root, c):
    d = np.load(root / "panel" / f"{c}.npz")
    pos, G = d["pos"], np.unpackbits(d["G"], axis=1)[:, :M]
    keep = locus_mask(pos, G.sum(1, dtype=np.int64), M)
    return pos[keep], G[keep], int(d["length"])


def locus_mask(pos, count, m):
    """Positions on one row only, with a minor allele frequency of 0.05 or more."""
    dup = np.zeros(len(pos), bool)
    s = pos[1:] == pos[:-1]
    dup[1:] |= s
    dup[:-1] |= s
    return ~dup & (np.minimum(count, m - count) / m >= 0.05)


def side(H, lo, hi):
    """Share of pairs, classes and own-sample share of the loci [lo, hi) per core:
    two haplotypes agree at every locus of the stretch iff their hashes agree."""
    n, m = len(lo), H.shape[1]
    f, k, own = np.empty(n), np.empty(n, np.int16), np.empty(n)
    iu = np.arange(m)
    for a in range(0, n, 100_000):
        W = H[hi[a:a + 100_000]] - H[lo[a:a + 100_000]]
        own[a:a + 100_000] = (W[:, 0::2] == W[:, 1::2]).mean(1)
        W.sort(axis=1)
        new = np.ones(W.shape, bool)
        new[:, 1:] = W[:, 1:] != W[:, :-1]
        start = np.maximum.accumulate(np.where(new, iu, 0), axis=1)
        f[a:a + 100_000] = (iu - start).sum(1) / (m * (m - 1) / 2)
        k[a:a + 100_000] = new.sum(1)
    return f, k, own


def pair_sharing(pos, G, t=T):
    """Both sides of every locus of G (loci x haplotypes): the share of pairs
    identical at every locus within t bp, and whether the locus has t bp of loci
    on both sides."""
    rng = np.random.default_rng(1)
    r = rng.integers(1, 2**63, len(pos), dtype=np.uint64) * np.uint64(2) + np.uint64(1)
    H = np.zeros((len(pos) + 1, G.shape[1]), np.uint64)
    np.cumsum(G * r[:, None], axis=0, dtype=np.uint64, out=H[1:])
    c = np.arange(len(pos))
    lo = np.searchsorted(pos, pos - t, "left")
    hi = np.searchsorted(pos, pos + t, "right")
    L, kl, ol = side(H, lo, c)
    R, kr, orr = side(H, c + 1, hi)
    ok = (pos - pos[0] > t) & (pos[-1] - pos > t)
    return dict(left=L, right=R, kl=kl, kr=kr, own=(ol + orr) / 2,
                sl=c - lo, sr=hi - 1 - c, ok=ok)


def ibd_one(a):
    root, c = a
    pos, G, length = loci(root, c)
    s = pair_sharing(pos, G)
    ok = s["ok"]
    np.savez(root / "panel" / f"{c}.ibd.npz", pos=pos, dac=G.sum(1), left=s["left"],
             right=s["right"], ibd=np.where(ok, (s["left"] + s["right"]) / 2, np.nan),
             own=np.where(ok, s["own"], np.nan), length=length,
             kl=s["kl"], kr=s["kr"], sl=s["sl"], sr=s["sr"])
    return c, len(pos), int(ok.sum())


def cmd_ibd(a):
    with ProcessPoolExecutor(a.jobs) as ex:
        for c, n, ok in ex.map(ibd_one, [(a.root, c) for c in a.chroms]):
            print(f"chromosome {c}: {n} loci, {ok} scored", flush=True)


# --- houki ---------------------------------------------------------------------

def cmd_scan(a):
    d = a.root / "houki"
    d.mkdir(parents=True, exist_ok=True)
    vcf = str(pathlib.Path(a.phased).resolve())
    exe = str(pathlib.Path(a.houki).resolve())
    for out, extra in (("def", []), ("rec", ["--recommended"])):
        subprocess.run([exe, "--ihs", "--nsl", "--ihh12", vcf, "--threads", str(a.threads),
                        *extra, "--out", out], cwd=d, check=True, stdout=subprocess.DEVNULL)


# --- windows -------------------------------------------------------------------

def cums(x):
    return np.concatenate([[0.0], np.cumsum(x)])


def rowless(pos, length, gap=GAP):
    """[s, e) of every stretch of `gap` bases or more without a row."""
    s = np.concatenate([[1], pos + 1])
    e = np.concatenate([pos, [length + 1]])
    g = e - s >= gap
    return s[g], e[g]


def rowless_overlap(s, e, lo, w):
    """Per window [lo, lo + w): the bases in rowless stretches, and the longest."""
    ov, mx = np.zeros(len(lo)), np.zeros(len(lo))
    for x, y in zip(s, e):
        o = np.clip(np.minimum(lo + w, y) - np.maximum(lo, x), 0, None)
        ov += o
        mx = np.maximum(mx, o)
    return ov, mx


def per_callable(pi, w, callable_bp):
    """pi per bp of the window -> pi per callable bp (nan if there is none)."""
    c = np.asarray(callable_bp, float)
    with np.errstate(all="ignore"):
        return np.where(c > 0, np.asarray(pi) * w / np.where(c > 0, c, np.nan), np.nan)


def top10_means(v, a, b):
    """Mean of the ten largest of v[a:b] per window, nan under ten values."""
    return [np.partition(v[x:y], -10)[-10:].mean() if y - x >= 10 else np.nan
            for x, y in zip(a, b)]


def windows_one(a):
    root, c, hk = a
    d = np.load(root / "panel" / f"{c}.npz")
    f = np.load(root / "panel" / f"{c}.filt.npz")
    b = np.load(root / "panel" / f"{c}.ibd.npz")
    pos, length = d["pos"], int(d["length"])
    dac = np.unpackbits(d["G"], axis=1)[:, :M].sum(1, dtype=np.int64)
    an, ac = f["an"].astype(float), f["ac"].astype(float)
    with np.errstate(all="ignore"):
        hf = cums(np.where(an > 1, 2 * ac * (an - ac) / (an * (an - 1)), 0))
    called = cums(an / M)
    s, e = rowless(pos, length)
    cell = (pos - 1) // 1000
    good = np.zeros(length // 1000 + 2)
    good[np.unique(cell[an / M >= 0.9])] = 1
    cgood = cums(good)
    ok = np.isfinite(b["ibd"])
    ipos, ibd = b["pos"][ok], b["ibd"][ok]
    ci = cums(ibd)
    seg = (dac > 0) & (dac < M)  # rows fixed for one allele are in the file
    out = {}
    for grid, w, step in GRIDS:
        lo = 1 + np.arange(0, length - w + 1, step)
        hi = lo + w
        t = {"chr": c, "start": lo, "end": hi - 1}
        i, j = np.searchsorted(pos, lo), np.searchsorted(pos, hi)
        t["rows"] = j - i
        t["loci"] = np.searchsorted(b["pos"], hi) - np.searchsorted(b["pos"], lo)
        with np.errstate(all="ignore"):
            t["callrate"] = (called[j] - called[i]) / (j - i)
        ov, mx = rowless_overlap(s, e, lo, w)
        t["rowless_bp"], t["rowless_max"] = ov, mx
        t["callA"] = w - ov
        t["callB"] = 1000 * (cgood[(hi - 1) // 1000] - cgood[(lo - 1) // 1000])
        pi, D = O.window_stats(pos[seg], dac[seg], M, lo, w)
        t["seg"] = np.searchsorted(pos[seg], hi) - np.searchsorted(pos[seg], lo)
        t["pi"], t["D"], t["pi_calls"] = pi, D, (hf[j] - hf[i]) / w
        if grid == "tile100":
            q, qa = [], []
            for k in (0, 1):
                l2 = lo + k * 50_000
                p5, _ = O.window_stats(pos, dac, M, l2, 50_000)
                q.append(p5)
                o, _ = rowless_overlap(s, e, l2, 50_000)
                qa.append(per_callable(p5, 50_000, 50_000 - o))
            t["pi50"], t["pi50_A"] = np.minimum(*q), np.fmin(*qa)
        a_, b_ = np.searchsorted(ipos, lo), np.searchsorted(ipos, hi)
        t["n_ibd"] = b_ - a_
        with np.errstate(all="ignore"):
            t["ibd_mean"] = (ci[b_] - ci[a_]) / (b_ - a_)
        t["ibd_top10"] = top10_means(ibd, a_, b_)
        if grid != "slide50":
            for k, (hp, hz, hc) in hk.items():
                x, y = np.searchsorted(hp, lo), np.searchsorted(hp, hi)
                n = y - x
                z = hz if "ihh12" in k else np.abs(hz)
                extreme = hc > 0 if "ihh12" in k else hc != 0
                t[f"{k}_n"] = n
                with np.errstate(all="ignore"):
                    t[f"{k}_share"] = np.where(n >= 10, (cums(extreme)[y] - cums(extreme)[x]) / n, np.nan)
                    t[f"{k}_mean"] = np.where(n >= 10, (cums(z)[y] - cums(z)[x]) / n, np.nan)
                t[f"{k}_max"] = [z[u:v].max() if v - u >= 10 else np.nan for u, v in zip(x, y)]
        out[grid] = pd.DataFrame(t)
    mac = np.minimum(dac, M - dac)
    mcalls = np.minimum(ac, an - ac)
    keep = locus_mask(pos, dac, M)
    counts = dict(rows=len(pos), segregating=int(seg.sum()), fixed_ref=int((dac == 0).sum()),
                  fixed_alt=int((dac == M).sum()), loci=int(keep.sum()),
                  duplicate_rows=int((np.diff(pos) == 0).sum()), bp=length,
                  rowless_stretches=len(s), rowless_bp=int((e - s).sum()))
    return (out, np.bincount(mac, minlength=50), np.bincount(mcalls.astype(int), minlength=50),
            counts, np.diff(pos), np.diff(pos[keep]))


def cmd_windows(a):
    hk = {c: {} for c in a.chroms}
    for k, (fn, col) in HF.items():
        t = pd.read_csv(a.root / "houki" / fn, sep="\t", usecols=["chr", "pos", col, "crit"],
                        dtype={"chr": str})
        for c, u in t.groupby("chr"):
            if c in hk:
                hk[c][k] = (u["pos"].to_numpy(), u[col].to_numpy(), u["crit"].to_numpy())
    with ProcessPoolExecutor(a.jobs) as ex:
        R = list(ex.map(windows_one, [(a.root, c, hk[c]) for c in a.chroms]))
    (a.root / "tables").mkdir(parents=True, exist_ok=True)
    for g, _, _ in GRIDS:
        write(pd.concat([r[0][g] for r in R]), a.root, f"win_{g}.tsv.gz", float_format="%.8g")
    write(pd.DataFrame({"minor_copies": np.arange(50), "phased_rows": sum(r[1] for r in R),
                        "filtered_rows": sum(r[2] for r in R)}), a.root, "minor_count.tsv")
    total = {k: sum(r[3][k] for r in R) for k in R[0][3]}
    total["loci_per_Mb"] = round(total["loci"] / total["bp"] * 1e6, 1)
    total["row_spacing_median"] = float(np.median(np.concatenate([r[4] for r in R])))
    total["locus_spacing_median"] = float(np.median(np.concatenate([r[5] for r in R])))
    write(pd.DataFrame(total.items(), columns=["count", "value"], dtype=object), a.root, "rows.tsv")


# --- analyse -------------------------------------------------------------------

def read_windows(root, grid):
    d = pd.read_csv(root / "tables" / f"win_{grid}.tsv.gz", sep="\t", dtype={"chr": str})
    w = 50_000 if grid == "slide50" else 100_000
    for k in "AB":
        d["pi_" + k] = per_callable(d["pi"], w, d["call" + k])
    d["ok"] = (d["loci"] if grid == "slide50" else d["n_ibd"]) >= 10
    return d


def ranking(x):
    """Of values with large = sweep: 1 + the number strictly larger, the number
    of ties (the value itself counted), and the top 1% (ties in order)."""
    r = pd.Series(x).rank(method="min", ascending=False).to_numpy()
    ties = pd.Series(x).groupby(x).transform("size").to_numpy()
    n = len(x)
    order = np.lexsort((np.arange(n), -x))
    top = np.zeros(n, bool)
    top[order[:int(np.ceil(n / 100))]] = True
    return r, ties, top


def fewest_tenth(v):
    """The tenth of the windows with the smallest v (ties in order)."""
    return pd.Series(np.asarray(v)).rank(method="first").to_numpy() <= len(v) / 10


def count_groups(loci_):
    return pd.qcut(pd.Series(np.asarray(loci_)).rank(method="first"), 10, labels=False).to_numpy()


def prep(d, scores):
    d = d[d["ok"]].reset_index(drop=True).copy()
    R, TOP = {}, {}
    grp = count_groups(d["loci"])
    for s, (c, sg) in scores.items():
        x = np.where(np.isfinite(d[c]), sg * d[c], -np.inf)
        r, ties, TOP[s] = ranking(x)
        rg = pd.Series(x).groupby(grp).rank(method="min", ascending=False, pct=True).to_numpy()
        R[s] = (x, r, ties, rg)
    return d, R, TOP


def regions(d, top):
    """The top windows after joining those that overlap or touch."""
    t = d[top].sort_values(["chr", "start"])
    new = (t["chr"] != t["chr"].shift()) | (t["start"] > t["end"].shift() + 1)
    return int(new.sum())


def loci_table(d, R, tiles):
    rows = []
    for g, (c, a, b) in GENES.items():
        i = np.flatnonzero((d["chr"] == c) & (d["end"] >= a) & (d["start"] <= b))
        if not len(i):
            continue
        mid = (a + b) / 2
        cen = (d["start"] + d["end"] + 1).to_numpy()[i] / 2
        sel = i if tiles else [i[np.argmin(np.abs(cen - mid))]]
        for s, (x, r, ti, rg) in R.items():
            for j in sel:
                rows.append((g, s, c, d["start"][j], d["end"][j], d["loci"][j], d["rows"][j],
                             round(d["callrate"][j], 4), d["callB"][j], f"{x[j]:.6g}", int(r[j]),
                             len(d), round(r[j] / len(d), 5), int(ti[j]), round(rg[j], 5),
                             round(r[i].min() / len(d), 5)))
    return pd.DataFrame(rows, columns=(
        "gene score chr start end loci rows callrate callB value(large=sweep) rank windows "
        "rank_share ties rank_in_locus_decile best_overlapping_window").split())


def comp_table(d, TOP):
    lowL, lowR, lowC = fewest_tenth(d["loci"]), fewest_tenth(d["rows"]), fewest_tenth(d["callrate"])
    g10, ga = d["rowless_max"] >= 10_000, d["rowless_bp"] > 0
    rows = [("all windows", len(d), "", *[round(x.mean(), 4) for x in (lowL, lowR, lowC, g10, ga)],
             d["loci"].median(), d["rows"].median(), round(d["callrate"].median(), 4),
             round(d["callB"].median() / 1000, 1), "")]
    for s, top in TOP.items():
        ch = d["chr"][top].value_counts()
        rows.append((s, int(top.sum()), regions(d, top),
                     *[round(x[top].mean(), 4) for x in (lowL, lowR, lowC, g10, ga)],
                     d["loci"][top].median(), d["rows"][top].median(),
                     round(d["callrate"][top].median(), 4), round(d["callB"][top].median() / 1000, 1),
                     " ".join(f"{k}:{v}" for k, v in ch.head(6).items())))
    return pd.DataFrame(rows, columns=(
        "score top regions low_loci low_rows low_callrate holds_rowless10kb touches_rowless10kb "
        "median_loci median_rows median_callrate median_callB_kb chroms").split())


def agree(d, R, TOP):
    k = list(R)
    ov = pd.DataFrame([[round((TOP[a] & TOP[b]).sum() / TOP[a].sum(), 4) for b in k] for a in k],
                      index=k, columns=k)
    rk = np.column_stack([np.where(np.isfinite(R[a][0]), R[a][0], np.nan) for a in k]
                         + [d["loci"], d["callrate"]])
    n = k + ["locus count", "call rate"]
    rho = pd.DataFrame(rk, columns=n).rank().corr().round(4)  # pairs with a missing value left out
    return ov, rho


def spread(root, chroms):
    """The distribution of ibd25, per chromosome too, and the counts of work."""
    I = [np.load(root / "panel" / f"{c}.ibd.npz") for c in chroms]
    q = [0, .01, .25, .5, .75, .9, .99, .999, 1]
    v = {"loci, mean of sides": np.concatenate([z["ibd"] for z in I]),
         "loci, two haplotypes of one bird": np.concatenate([z["own"] for z in I])}
    v = {k: x[np.isfinite(x)] for k, x in v.items()}
    d = read_windows(root, "slide100")
    d = d[d["ok"]]
    v["100 kb windows, mean"] = d["ibd_mean"].to_numpy()
    v["100 kb windows, top10"] = d["ibd_top10"].to_numpy()
    t = pd.DataFrame(
        [(k, len(x), x.mean(), x.std(), *np.quantile(x, q), (x > .5).mean(), (x > .9).mean(),
          (x >= 1).mean(), (x.max() - np.median(x)) / x.std(),
          (np.quantile(x, .99) - np.median(x)) / x.std()) for k, x in v.items()],
        columns=["what", "n", "mean", "sd"] + [f"q{x}" for x in q]
        + ["share>0.5", "share>0.9", "share=1", "max_sd_above_median", "q99_sd_above_median"])
    write(t.round(4), root, "ibd25_distribution.tsv")
    cc = pd.DataFrame([(c, len(z["ibd"]), np.nanmedian(z["ibd"]), np.nanquantile(z["ibd"], .99))
                       for c, z in zip(chroms, I)], columns=["chr", "loci", "median", "q99"])
    write(cc.round(4), root, "ibd25_by_chromosome.tsv")
    sl = np.concatenate([np.concatenate([z["sl"], z["sr"]]) for z in I])
    kl = np.concatenate([np.concatenate([z["kl"], z["kr"]]) for z in I])
    cost = pd.DataFrame(
        [("loci", len(sl) / 2), ("sites per core and side, mean", sl.mean()),
         ("sites per core and side, median", np.median(sl)),
         ("cores with no other locus within 25 kb on a side", (sl == 0).sum()),
         ("sites per core and side, max", sl.max()), ("groups at 25 kb, mean", kl.mean()),
         ("sites walked, total", sl.sum()), ("splits, total", (kl - 1).sum()),
         ("haplotype sorts x 98", len(sl) * M)], columns=["count", "value"])
    write(cost, root, "cost.tsv")
    ibd = v["loci, mean of sides"]
    write(pd.DataFrame(
        [("loci", sum(len(z["ibd"]) for z in I)), ("scored", len(ibd)),
         ("below 0.01, share", round(float((ibd < .01).mean()), 4)),
         ("above 0.9", int((ibd > .9).sum())), ("equal to 1", int((ibd == 1).sum()))],
        columns=["count", "value"], dtype=object), root, "ibd25_ends.tsv")


def cmd_analyse(a):
    scored = []
    for g, sc in SCORES.items():
        w = read_windows(a.root, g)
        d, R, TOP = prep(w, sc)
        # what a pi with no minimum of loci would rank first
        o = np.argsort(w["pi"].to_numpy(), kind="stable")[:int(np.ceil(len(w) / 100))]
        un = ~w["ok"].to_numpy()
        scored.append((g, len(w), len(d), int(np.ceil(len(d) / 100)), int(un.sum()),
                       int((un & (w["rows"] == 0)).sum()), len(o), round(un[o].mean(), 4),
                       int((w["rows"].to_numpy()[o] == 0).sum())))
        write(loci_table(d, R, g == "tile100"), a.root, f"loci_{g}.tsv")
        write(comp_table(d, TOP), a.root, f"top_{g}.tsv")
        ov, rho = agree(d, R, TOP)
        write(ov, a.root, f"overlap_{g}.tsv", index=True)
        write(rho, a.root, f"spearman_{g}.tsv", index=True)
    write(pd.DataFrame(scored, columns=(
        "grid windows scored top unscored unscored_without_row pi_top_all pi_top_unscored_share "
        "pi_top_without_row").split()), a.root, "scored.tsv")
    spread(a.root, a.chroms)


# --- extra: looked at after the tables above -----------------------------------

def cmd_extra(a):
    d, R, TOP = prep(read_windows(a.root, "slide100"), S100)
    n = len(d)
    (c, ga, gb) = GENES["TSHR"]
    near = np.flatnonzero((d["chr"] == c) & (d["end"] >= ga) & (d["start"] <= gb))
    i = near[np.argmin(np.abs((d["start"] + d["end"] + 1).to_numpy()[near] / 2 - (ga + gb) / 2))]

    cols = [("ibd_mean", 1), ("ibd_top10", 1), ("pi", -1), ("pi_A", -1), ("pi_B", -1), ("D", -1),
            ("rec_ihh12_mean", 1), ("def_ihh12_max", 1)]
    k = int(np.ceil(n / 100))
    rows = []
    for col, sg in cols:
        v = np.sort(sg * d[col].to_numpy())
        v = v[np.isfinite(v)]
        rows.append((col, sg * np.median(v), sg * v[-k], sg * v[-1], d[col][i]))
    write(pd.DataFrame(rows, columns=["column", "median", "cut_of_top_1pct", "extreme", "TSHR"]),
          a.root, "cuts.tsv", float_format="%.6g")

    w = d.iloc[i]
    write(pd.DataFrame(
        [(x, w[x], (d[x] < w[x]).mean(), d[x].quantile(.1)) for x in ("loci", "rows", "callrate")]
        + [(x, w[x], np.nan, np.nan) for x in ("rowless_bp", "rowless_max", "seg")],
        columns=["column", "TSHR", "share_of_windows_below", "lowest_tenth_cut"]),
        a.root, "tshr_window.tsv", float_format="%.6g")

    share = d["def_ihh12_share"]
    write(pd.DataFrame([("iHH12 share = 1", int((share == 1).sum())),
                        ("iHH12 share = 0", int((share == 0).sum()))],
                       columns=["value", "windows"]), a.root, "ihh12_ties.tsv")

    tie = (share == 1).to_numpy()
    block = ((d["chr"] == BLOCK[0]) & (d["start"] >= BLOCK[1]) & (d["end"] <= BLOCK[2])).to_numpy()
    rest = (d["loci"] >= d["loci"].quantile(.1)).to_numpy()
    by_name = {col: s for s, (col, _) in S100.items()}
    rows = []
    for col, sg in cols[:5]:
        top = TOP[by_name[col]]
        x = (sg * d[col]).to_numpy()
        rows.append((by_name[col], round(tie[top].mean(), 4), int(block[top].sum()),
                     round(block[top].mean(), 4), round(block.mean(), 4),
                     round((x[rest] > x[i]).sum() / rest.sum(), 4), int(rest.sum()),
                     d["loci"][top].median()))
    write(pd.DataFrame(rows, columns=(
        "score top_in_ihh12_share_1 top_in_block top_in_block_share windows_in_block_share "
        "TSHR_rank_outside_lowest_tenth windows_outside median_loci_of_top").split()),
        a.root, "posthoc.tsv")

    grp = count_groups(d["loci"])
    write(pd.DataFrame(
        [(s, *np.bincount(grp[TOP[s]], minlength=10))
         for s in ("ibd25 mean", "ibd25 top10", "pi100", "pi100 /callable B", "iHH12 mean (rec)")],
        columns=["score"] + [f"tenth{j}" for j in range(10)]), a.root, "top_by_tenth.tsv")

    t = read_windows(a.root, "tile100")
    for col, sg in (("ibd_mean", 1), ("pi", -1), ("rec_ihh12_mean", 1)):
        t["rank_" + col] = (sg * t[col]).where(t["ok"]).rank(ascending=False) / t["ok"].sum()
    t = t[(t["chr"] == "5") & (t["start"] >= 39_500_000) & (t["end"] <= 42_300_000)]
    write(t[["start", "rows", "loci", "callrate", "callB", "ibd_mean", "rank_ibd_mean", "pi",
             "rank_pi", "D", "rec_ihh12_mean", "rank_rec_ihh12_mean"]],
          a.root, "tiles_near_tshr.tsv", float_format="%.6g")

    rows = []
    for fn, _ in HF.values():
        w = pd.read_csv(a.root / "houki" / f"{fn}.100kb.windows", sep="\t", dtype={"chr": str})
        w = w[(w["chr"] == "5") & w["start"].isin([40_900_001, 41_000_001])]
        rows += [(fn, r.start, r.perc, r.perc_pos) for r in w.itertuples()]
    write(pd.DataFrame(rows, columns=["file", "start", "perc", "perc_pos"]),
          a.root, "houki_tiles.tsv")


# --- simulations of research.md 3.49 -------------------------------------------

def sim_rep(a):
    sc, r = a
    pos, G = af.panel(O.simulate(sc, r))
    c = np.flatnonzero((pos > sc.flank) & (pos <= sc.flank + O.L))
    c = c[(c > 0) & (c < len(pos) - 1)]
    v = O.ibd_scores(pos, G, c)
    p = pos[c] - sc.flank
    x = np.sort(v[np.abs(p - O.SITE) <= 250_000])
    return v, x[-10:].mean() if len(x) else np.nan, len(c)


def cmd_sim(a):
    """Raw ibd25 of simulations regenerated from their seeds (3.49 stored
    standard scores)."""
    (a.root / "sim").mkdir(parents=True, exist_ok=True)
    sets = {"maps_neutral": (O.neutral(100, "d"), 100), "unif_neutral": (O.neutral(100, "u"), 100),
            "maps_old2000": (O.sweep_types(100, "dmid")[6], 60),
            "unif_neutral_mu5e-8 (not a set of 3.49)":
                (dataclasses.replace(O.neutral(100, "u"), rates="chicken"), 40)}
    q = [0, .01, .25, .5, .75, .9, .99, .999, 1]
    lines = ["set\treplicates\tloci per Mb\tmean\tsd\t" + "\t".join(f"q{x}" for x in q)
             + "\ttop10 median\ttop10 q99"]
    with ProcessPoolExecutor(a.jobs) as ex:
        for name, (sc, n) in sets.items():
            R = list(ex.map(sim_rep, [(sc, O.BASE + i) for i in range(n)]))
            v = np.concatenate([r[0] for r in R])
            t = np.array([r[1] for r in R])
            np.savez(a.root / "sim" / f"{name.split()[0]}.npz", ibd=v, top10=t, n=[r[2] for r in R])
            lines.append("\t".join(map(str, [
                name, n, round(len(v) / n / 2, 1), round(v.mean(), 4), round(v.std(), 4),
                *np.round(np.quantile(v, q), 4), round(np.nanmedian(t), 4),
                round(np.nanquantile(t, .99), 4)])))
            print(lines[-1], flush=True)
    (a.root / "tables").mkdir(parents=True, exist_ok=True)
    (a.root / "tables" / "sim_ibd25.tsv").write_text("\n".join(lines) + "\n")


# --- checks --------------------------------------------------------------------

def check_ibd(root, chroms):
    """pair_sharing against oldsweeps.ibd_scores at every 7th core and against a
    comparison of all pairs at some of them, on four stretches."""
    rows = []
    for c, a, b in (("24", 0, 10**9), ("5", 40_400_000, 41_600_000),
                    ("5", 34_300_000, 35_500_000), ("16", 0, 10**9)):
        if c not in chroms:
            continue
        pos, G, _ = loci(root, c)
        s = (pos >= a) & (pos <= b)
        pos, G = pos[s], G[s]
        h = pair_sharing(pos, G)
        got = (h["left"] + h["right"]) / 2
        cores = np.flatnonzero(h["ok"])[::7]
        want = O.ibd_scores(pos, G, cores)
        iu = np.triu_indices(M, 1)
        worst = 0.0
        some = cores[:: max(1, len(cores) // 25)]
        for j in some:
            left = (pos < pos[j]) & (pos[j] - pos <= T)
            right = (pos > pos[j]) & (pos - pos[j] <= T)
            e = [(G[w][:, iu[0]] == G[w][:, iu[1]]).all(0).mean() for w in (left, right)]
            worst = max(worst, abs(np.mean(e) - got[j]))
        rows.append((c, int(pos[0]), int(pos[-1]), len(pos), len(cores),
                     np.abs(want - got[cores]).max(), len(some), worst))
    return pd.DataFrame(rows, columns=(
        "chr first last loci cores max_difference_to_oldsweeps brute_cores "
        "max_difference_to_brute_force").split())


def check_tiles(root):
    """The tiles against houki's own window files, window by window."""
    t = pd.read_csv(root / "tables" / "win_tile100.tsv.gz", sep="\t", dtype={"chr": str})
    rows = []
    for k, (fn, _) in HF.items():
        w = pd.read_csv(root / "houki" / f"{fn}.100kb.windows", sep="\t", dtype={"chr": str})
        m = t.merge(w, on=["chr", "start"])
        m = m[m[f"{k}_n"] >= 10]
        if "ihh12" in k:
            mean, mx = m["mean_norm"], m["max_norm"]
        else:
            mean, mx = m["mean_abs_norm"], np.maximum(m["min_norm"].abs(), m["max_norm"].abs())
        rows.append((k, len(m), *[np.abs(x - y).max() for x, y in (
            (m[f"{k}_n"], m["n_snps"]), (m[f"{k}_share"], m["frac_extreme"]),
            (m[f"{k}_mean"], mean), (m[f"{k}_max"], mx))]))
    return pd.DataFrame(rows, columns="run windows n share mean max".split())


def check_calls(calls, c="24"):
    """AN and AC of the calls file against its genotypes on one chromosome."""
    n = bad = 0
    for line in stream(["bcftools", "query", "-r", c, "-f", "%AN\t%AC\t[%GT,]\n", calls]):
        an, ac, g = line.split(b"\t")
        n += 1
        bad += g.count(b"1") != int(ac) or g.count(b"0") + g.count(b"1") != int(an)
    return pd.DataFrame([(c, n, bad)], columns=["chr", "rows", "rows_unlike_the_genotypes"])


def cmd_check(a):
    for name, t in (("ibd_check.tsv", check_ibd(a.root, a.chroms)),
                    ("tile_check.tsv", check_tiles(a.root)),
                    ("calls_check.tsv", check_calls(a.calls) if a.calls else None)):
        if t is None:
            continue
        assert len(t)
        write(t, a.root, name)
        print(t.to_string(index=False))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=pathlib.Path, required=True)
    ap.add_argument("--chroms", nargs="+", default=CHROMS)
    ap.add_argument("cmd", choices=("extract", "ibd", "scan", "windows", "analyse", "extra", "sim",
                                    "check"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--phased")
    ap.add_argument("--calls")
    ap.add_argument("--houki", default=af.BIN)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    if a.cmd in ("extract", "scan") and not a.phased or a.cmd == "extract" and not a.calls:
        ap.error(f"{a.cmd} needs --phased" + (" and --calls" if a.cmd == "extract" else ""))
    {"extract": cmd_extract, "ibd": cmd_ibd, "scan": cmd_scan, "windows": cmd_windows,
     "analyse": cmd_analyse, "extra": cmd_extra, "sim": cmd_sim, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
