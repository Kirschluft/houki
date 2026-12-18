"""Analyses quoted in docs/research.md, as reproducible scripts
(`evaluate.py analyse <name>`). Each prints what the text cites; the stored
arrays (bench/results/stats/raw/) come from `evaluate.py run`.

    trough      diversity in 100 kb windows around a sweep, against
                neutral (msprime only, 30 replicates)
    bottleneck  how often the oldest sweep reaches the msprime
                bottleneck, by bottleneck time (500 replicates each)
    unphased    unphased power at 100 haplotypes against the MAF of
                the scored loci (top10@250kb, 5% FPR)
    ihh12       where iHH12's signal sits, by distance and frequency,
                against iHS
    cutoffs-real  does a higher EHH cutoff move the top iHS
                windows on real data? Chicken genome and 1kGP YRI chr22,
                each cutoff >= 0.05 against 0.05 (houki's in-run norm and
                100 kb windows; output in <root>/../cutoffs_real/)
    nsl-real    E18's follow-up: the same for nSL's --max-extend-nsl, each
                limit against 100 sites (output in <root>/../nsl_limit_real/)
"""

from __future__ import annotations

import pathlib

import numpy as np

from . import metrics as M
from . import scenarios as S

REPO = pathlib.Path(__file__).resolve().parents[2]


def trough(root: pathlib.Path) -> None:
    import msprime

    win = np.linspace(0, S.LENGTH, 21)

    def run(models, reps=30):
        acc = np.zeros(20)
        for r in range(reps):
            kw = {} if models is None else {"model": models}
            ts = msprime.sim_ancestry(samples=50, sequence_length=S.LENGTH,
                                      recombination_rate=S.RECOMBINATION,
                                      population_size=S.N, random_seed=100 + r, **kw)
            acc += ts.diversity(windows=win, mode="branch")
        return acc / reps

    base = run(None)
    for label, end, s, start in [
        ("hard .9 s.01", 0.9, 0.01, 1 / (2 * S.N)),
        ("hard .9 s.05", 0.9, 0.05, 1 / (2 * S.N)),
        ("hard complete s.05", 1 - 1 / (2 * S.N), 0.05, 1 / (2 * S.N)),
        ("soft .02 .9 s.05", 0.9, 0.05, 0.02),
    ]:
        m = [msprime.SweepGenicSelection(position=S.SITE, start_frequency=start,
                                         end_frequency=end, s=s, dt=1e-6),
             msprime.StandardCoalescent()]
        print(f"{label:20s}", " ".join(f"{x:.2f}" for x in run(m) / base))


def bottleneck(root: pathlib.Path) -> None:
    import msprime

    sc = S.by_name("bottleneck-human-n100-hard-complete-s0.01-age2000")
    keep = (S.BOTTLENECK_START, S.BOTTLENECK_END)
    try:
        for start in (5000, 6000, 8000, 10000, 15000):
            S.BOTTLENECK_START, S.BOTTLENECK_END = start, start + 500
            fail = 0
            for r in range(500):
                try:
                    S.simulate(sc, r)
                except msprime._msprime.LibraryError:
                    fail += 1
            print(f"bottleneck at {start}: {fail}/500 replicates fail", flush=True)
    finally:
        S.BOTTLENECK_START, S.BOTTLENECK_END = keep


def unphased(root: pathlib.Path) -> None:
    null = M.load(root, "const-human-n100-neutral", stats=("uihs", "unsl"))
    for name in ("const-human-n100-hard-f0.5-s0.05", "const-human-n100-hard-f0.7-s0.01",
                 "const-human-n100-hard-complete-s0.05"):
        sw = M.load(root, name, stats=("uihs", "unsl"))
        for st in ("uihs", "unsl"):
            b = M.Bins(M.freq(null[st], 100), null[st]["score"], True)
            out = []
            for mindac in (5, 10, 20):
                def score(x):
                    a = np.abs(b.normalise(M.freq(x, 100), x["score"]))
                    d = x["dac"].astype(int)
                    a[(d < mindac) | (d > 100 - mindac)] = np.nan
                    return M.replicate_scores(st, x, a)["top10@250kb"]
                n, s = score(null[st]), score(sw[st])
                out.append(f"MAF>={mindac / 100:.2f}: {np.mean(s > np.quantile(n, 0.95)):.2f}")
            print(f"{name:40s} {st:4s} " + "  ".join(out))


def ihh12(root: pathlib.Path) -> None:
    null = M.load(root, "const-human-n100-neutral", stats=("ihs", "ihh12"))
    bins = {st: M.Bins(M.freq(null[st], 100), null[st]["score"], st in M.FREQ_BINNED)
            for st in ("ihs", "ihh12")}
    edges = [0, 50e3, 100e3, 250e3, 500e3, 1e7]
    for name in ("const-human-n100-neutral", "const-human-n100-hard-complete-s0.01-age2000",
                 "const-human-n100-hard-complete-s0.05", "const-human-n100-soft-x0.01-complete-s0.05",
                 "const-human-n100-hard-f0.7-s0.01"):
        d = null if name.endswith("neutral") else M.load(root, name, stats=("ihs", "ihh12"))
        print(f"\n{name}")
        for st in ("ihs", "ihh12"):
            x = d[st]
            a = M.signal(st, x, bins, 100)
            dist = np.abs(x["pos"].astype(np.int64) - S.SITE_VCF)
            nrep = len(x["offsets"]) - 1
            cells = []
            for lo, hi in zip(edges, edges[1:]):
                m = (dist >= lo) & (dist < hi) & ~np.isnan(a)
                cells.append(f"{a[m].mean():5.2f} ({m.sum() / nrep:4.0f}/rep, {np.mean(a[m] >= 2) * 100:4.1f}%>=2)")
            what = "|z|" if st == "ihs" else " z "
            print(f"  {st:6s} {what} at 0-50/50-100/100-250/250-500/>500 kb: " + " | ".join(cells))
        x = d["ihh12"]
        a = M.signal("ihh12", x, bins, 100)
        near = np.abs(x["pos"].astype(np.int64) - S.SITE_VCF) < 100e3
        maf = np.minimum(x["dac"], 100 - x["dac"]) / 100
        print("  ihh12 z within 100 kb by MAF 0.05-0.1/0.1-0.2/0.2-0.35/0.35-0.5: " + " | ".join(
            f"{a[near & (maf >= lo) & (maf < hi)].mean():5.2f}"
            for lo, hi in ((0.05, 0.1), (0.1, 0.2), (0.2, 0.35), (0.35, 0.51))))


REAL_PANELS = {
    "chicken": REPO / "data/bench/real.vcf.gz",
    "yri-chr22": REPO / "data/bench/1kGP/YRI.chr22.snps.vcf.gz",
}


def _read_keyed(path: pathlib.Path, value_cols: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """A houki table as (sorted int64 keys, float columns in key order). The
    key is chromosome x 1e10 + position (the `pos` or `start` column);
    chromosomes are numbered by name, so keys agree across files."""
    names = open(path).readline().rstrip("\n").split("\t")
    pcol = "pos" if "pos" in names else "start"
    chrom = np.loadtxt(path, dtype=str, delimiter="\t", skiprows=1, usecols=0, ndmin=1)
    num = np.loadtxt(path, delimiter="\t", skiprows=1, ndmin=2,
                     usecols=[names.index(pcol)] + [names.index(c) for c in value_cols])
    cid = np.array([_chrom_id(c) for c in np.unique(chrom)], dtype=np.int64)
    _, inv = np.unique(chrom, return_inverse=True)
    key = cid[inv] * 10_000_000_000 + num[:, 0].astype(np.int64)
    order = np.argsort(key, kind="stable")
    return key[order], num[order, 1:]


def _chrom_id(name: str) -> int:
    """A stable number per chromosome name (digits as themselves, others hashed
    above 1,000)."""
    return int(name) if name.isdigit() else 1_000 + sum(ord(ch) * 31 ** i for i, ch in enumerate(name)) % 100_000


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    from scipy.stats import spearmanr

    return float(spearmanr(a, b).statistic)


def _real_levels(out: pathlib.Path, stat: str, option: str, levels: list, base, label: str) -> None:
    """houki --<stat> with its in-run norm and 100 kb windows on the real
    panels at each value of `option`, every one against `base`: EHH work,
    rank correlations of the loci and of the windows, and how many of the
    base's top 1% windows stay."""
    import subprocess

    binary = str(REPO / "target/counters/release/houki")
    out.mkdir(parents=True, exist_ok=True)
    for panel, vcf in REAL_PANELS.items():
        runs = {}
        for c in levels:
            prefix = out / f"{panel}-{label[0]}{c:g}"
            stem = prefix.parent / f"{prefix.name}.{stat}.out.100bins.norm"
            if not stem.with_name(stem.name + ".100kb.windows").exists():
                r = subprocess.run([binary, f"--{stat}", option, f"{c:g}", "--threads", "8",
                                    "--timing", str(vcf), "--out", str(prefix)],
                                   capture_output=True, text=True, check=True)
                (prefix.parent / f"{prefix.name}.stderr").write_text(r.stderr)
            err = (prefix.parent / f"{prefix.name}.stderr").read_text()
            evals = next(int(f.split("=")[1]) for line in err.splitlines()
                         if line.startswith("COUNTERS ") for f in line.split()
                         if f.startswith("core_site_evals="))
            loci = _read_keyed(stem, [f"norm_{stat}"])
            win = _read_keyed(stem.with_name(stem.name + ".100kb.windows"), ["frac_extreme", "perc"])
            runs[c] = (evals, loci, win)
        e0, (lk0, lv0), (wk0, wv0) = runs[base]
        top1_0 = wk0[wv0[:, 1] == 1]
        print(f"\n{panel}: {len(lk0):,} loci, {int((wv0[:, 1] > 0).sum()):,} ranked windows, "
              f"{len(top1_0)} in the top 1% at {label} {base:g}")
        print(f"{label} | EHH work | loci | Spearman norm_{stat} | Spearman frac_extreme | "
              f"top 1% kept | {base:g}'s top 1% in top 5%")
        for c in levels:
            e, (lk, lv), (wk, wv) = runs[c]
            _, i0, i1 = np.intersect1d(lk0, lk, assume_unique=True, return_indices=True)
            rho_l = _spearman(lv0[i0, 0], lv[i1, 0])
            _, j0, j1 = np.intersect1d(wk0, wk, assume_unique=True, return_indices=True)
            ok = (wv0[j0, 1] > 0) & (wv[j1, 1] > 0)
            rho_w = _spearman(wv0[j0[ok], 0], wv[j1[ok], 0])
            top1 = wk[wv[:, 1] == 1]
            top5 = wk[(wv[:, 1] == 1) | (wv[:, 1] == 5)]
            print(f"{c:g} | {e / e0:.2f} | {len(lk):,} | {rho_l:.3f} | {rho_w:.3f} | "
                  f"{len(np.intersect1d(top1, top1_0))}/{len(top1_0)} | "
                  f"{len(np.intersect1d(top1_0, top5))}/{len(top1_0)}")


def cutoffs_real(root: pathlib.Path) -> None:
    _real_levels(root.parent / "cutoffs_real", "ihs", "--cutoff",
                 [c for c in S.CUTOFFS if c >= 0.05], 0.05, "cutoff")


def nsl_real(root: pathlib.Path) -> None:
    _real_levels(root.parent / "nsl_limit_real", "nsl", "--max-extend-nsl",
                 [50, 100, 200, 400], 100, "limit")


# The recommendations experiments on real genomes (research.md 3.19,
# criterion 4: top-1% windows kept against the default): an agreement check
# between settings, no statement about the populations. X3's pair: YRI
# against CEU on chr22 (data/bench/1kGP/README).
KGP = REPO / "data/bench/1kGP"
XP_PANELS = {"yri-ceu-chr22": (KGP / "YRI_CEU.chr22.snps.vcf.gz",
                               ["--pop", str(KGP / "YRI.unrelated.txt"),
                                "--ref-pop", str(KGP / "CEU.unrelated.txt")])}


def _norm_file(prefix: pathlib.Path, stat: str) -> pathlib.Path:
    """houki's .norm file of a run with the default normalisation."""
    tail = {"ihs": "100bins.norm", "nsl": "100bins.norm", "ihh12": "norm"}.get(stat, "norm")
    return prefix.parent / f"{prefix.name}.{stat}.out.{tail}"


def _real_settings(out: pathlib.Path, stat: str, settings: dict, panels: dict) -> None:
    """houki --<stat> with its in-run norm and 100 kb windows on each panel
    (name: (VCF, extra flags)) at each setting (label: flags; the first is
    the default), every one against the first: EHH work, loci, rank
    correlations of the loci and of the windows, and how many of the
    default's top 1% windows stay."""
    import subprocess

    binary = str(REPO / "target/counters/release/houki")
    out.mkdir(parents=True, exist_ok=True)
    base = next(iter(settings))
    for panel, (vcf, extra) in panels.items():
        runs = {}
        for label, flags in settings.items():
            prefix = out / f"{panel}-{stat}-{label}"
            norm = _norm_file(prefix, stat)
            win_path = norm.with_name(norm.name + ".100kb.windows")
            if not win_path.exists():
                r = subprocess.run([binary, f"--{stat}", *flags, *extra, "--threads", "8",
                                    "--timing", str(vcf), "--out", str(prefix)],
                                   capture_output=True, text=True, check=True)
                (prefix.parent / f"{prefix.name}.stderr").write_text(r.stderr)
            err = (prefix.parent / f"{prefix.name}.stderr").read_text()
            evals = next(int(f.split("=")[1]) for line in err.splitlines()
                         if line.startswith("COUNTERS ") for f in line.split()
                         if f.startswith("core_site_evals="))
            # XP windows rank each tail; the top one (longer haplotypes in --pop).
            wcols = ["frac_top", "perc_top"] if stat.startswith("xp") else ["frac_extreme", "perc"]
            runs[label] = (evals, _read_keyed(norm, [f"norm_{stat}"]), _read_keyed(win_path, wcols))
        e0, (lk0, lv0), (wk0, wv0) = runs[base]
        top1_0 = wk0[wv0[:, 1] == 1]
        flags = " ".join(settings[base]) or "phased"
        print(f"\n{panel} {stat} ({flags}): {len(lk0):,} loci, {int((wv0[:, 1] > 0).sum()):,} ranked windows, "
              f"{len(top1_0)} in the top 1% at {base}")
        print(f"setting | EHH work | loci | Spearman norm_{stat} | Spearman window fraction | "
              f"top 1% kept | {base}'s top 1% in top 5%")
        for label in settings:
            e, (lk, lv), (wk, wv) = runs[label]
            _, i0, i1 = np.intersect1d(lk0, lk, assume_unique=True, return_indices=True)
            _, j0, j1 = np.intersect1d(wk0, wk, assume_unique=True, return_indices=True)
            ok = (wv0[j0, 1] > 0) & (wv[j1, 1] > 0)
            top1 = wk[wv[:, 1] == 1]
            top5 = wk[(wv[:, 1] == 1) | (wv[:, 1] == 5)]
            print(f"{label} | {e / e0:.2f} | {len(lk):,} | {_spearman(lv0[i0, 0], lv[i1, 0]):.3f} | "
                  f"{_spearman(wv0[j0[ok], 0], wv[j1[ok], 0]):.3f} | "
                  f"{len(np.intersect1d(top1, top1_0))}/{len(top1_0)} | "
                  f"{len(np.intersect1d(top1_0, top5))}/{len(top1_0)}")


def _one_pop_panels() -> dict:
    return {name: (vcf, []) for name, vcf in REAL_PANELS.items()}


def x1_real(root: pathlib.Path) -> None:
    """X1: unphased iHS by cutoff."""
    _real_settings(root.parent / "rec_real" / "x1", "ihs",
                   {"default": ["--unphased"], **{f"c{c:g}": ["--unphased", "--cutoff", f"{c:g}"]
                                                  for c in S.REC_CUTOFFS}}, _one_pop_panels())


def x2_real(root: pathlib.Path) -> None:
    """X2: unphased nSL by --max-extend-nsl."""
    _real_settings(root.parent / "rec_real" / "x2", "nsl",
                   {"default": ["--unphased"], **{f"me{k}": ["--unphased", "--max-extend-nsl", str(k)]
                                                  for k in (50, 200, 400)}}, _one_pop_panels())


def x3_real(root: pathlib.Path) -> None:
    """X3: the XP statistics on YRI against CEU, chr22, phased and unphased."""
    for stat in ("xpehh", "xpnsl"):
        for unph in ([], ["--unphased"]):
            settings = {"default": unph, **{f"c{c:g}": unph + ["--cutoff", f"{c:g}"] for c in S.REC_CUTOFFS},
                        "alt": unph + ["--alt"]}
            if not unph:
                settings["wagh"] = ["--wagh"]
            if stat == "xpnsl":
                settings |= {f"me{k}": unph + ["--max-extend-nsl", str(k)] for k in S.NSL_LIMITS}
            _real_settings(root.parent / "rec_real" / ("x3u" if unph else "x3"), stat, settings, XP_PANELS)


def x4_real(root: pathlib.Path) -> None:
    """X4: --alt and --keep-low-freq for the one-population statistics."""
    for stat in ("ihs", "nsl", "ihh12"):
        for unph in ([[]] if stat == "ihh12" else [[], ["--unphased"]]):
            _real_settings(root.parent / "rec_real" / ("x4u" if unph else "x4"), stat,
                           {"default": unph, "alt": unph + ["--alt"], "klf": unph + ["--keep-low-freq"]},
                           _one_pop_panels())


# The chicken genome without the panel file's minor-count floor: the
# unfiltered VCF (PASS biallelic SNPs, no MAF filter) phased and imputed with
# Beagle 5.5 (bench/results/panel/phase.sh). For X4 only: --keep-low-freq is
# the one setting the floor touches.
UNFILTERED_CHICKEN = REPO / "data/ixworth.phased.vcf.gz"


def x4_real_unfiltered(root: pathlib.Path) -> None:
    """X4 on the unfiltered chicken genome."""
    panels = {"chicken-unfiltered": (UNFILTERED_CHICKEN, [])}
    for stat in ("ihs", "nsl", "ihh12"):
        for unph in ([[]] if stat == "ihh12" else [[], ["--unphased"]]):
            _real_settings(root.parent / "rec_real" / ("x4u" if unph else "x4"), stat,
                           {"default": unph, "alt": unph + ["--alt"], "klf": unph + ["--keep-low-freq"]},
                           panels)


def x7_real(root: pathlib.Path) -> None:
    """X7: XP-EHH, phased and unphased, on YRI against CEU, chr22, without a
    map and with the deCODE map (the E13 map, chr22, as CHR ID CM BP). Both
    score only the map's span (21.7-45.6 Mb): outside it the map would be
    extrapolated."""
    out = root.parent / "rec_real" / "x7"
    out.mkdir(parents=True, exist_ok=True)
    gmap = out / "decode_chr22.map"
    if not gmap.exists():
        a = np.loadtxt(S.MAP_DIR / "genetic_map_Hg38_chr22.txt", skiprows=1, usecols=(1, 2))
        pos, rate = a[:, 0].astype(np.int64), np.nan_to_num(a[:, 1])
        cm = np.concatenate([[0.0], np.cumsum(np.diff(pos) * rate[:-1]) / 1e6])
        gmap.write_text("".join(f"chr22\t.\t{c:.6f}\t{p}\n" for p, c in zip(pos, cm)))
    span = np.loadtxt(gmap, usecols=3, dtype=np.int64)
    region = ["--region", f"chr22:{span[0]}-{span[-1]}"]
    panels = {k: (v, x + region) for k, (v, x) in XP_PANELS.items()}
    for unph, sub in (([], "x7"), (["--unphased"], "x7u")):
        _real_settings(root.parent / "rec_real" / sub, "xpehh",
                       {"default": unph, "map": unph + ["--map", str(gmap)]}, panels)


def x8_real(root: pathlib.Path) -> None:
    """X8: window size and --crit-val on the real genomes. `houki norm` on
    X4's default outputs (rec_real/x4, x4u) at each window setting; against
    the default (100 kb, crit 2): how many of the default's top-1% windows
    overlap a top-1% window of the setting, and the share of the genome the
    top-1% windows cover."""
    import subprocess

    from . import windows_x8 as X8

    binary = str(REPO / "target/counters/release/houki")
    src = root.parent / "rec_real"
    out = src / "x8"
    tail = {"ihs": "100bins.norm", "nsl": "100bins.norm", "ihh12": "norm"}
    for sub, stats in (("x4", ("ihs", "nsl", "ihh12")), ("x4u", ("ihs", "nsl"))):
        for panel in REAL_PANELS:
            for stat in stats:
                f = src / sub / f"{panel}-{stat}-default.{stat}.out"
                tops = {}
                for w in X8.WINSIZES:
                    for c in X8.CRITS:
                        d = out / sub / f"w{w // 1000}-c{c:g}"
                        d.mkdir(parents=True, exist_ok=True)
                        link = d / f.name
                        if not link.exists():
                            link.symlink_to(f.resolve())
                        win = d / f"{f.name}.{tail[stat]}.{w // 1000}kb.windows"
                        if not win.exists():
                            subprocess.run([binary, "norm", f"--{stat}", "--files", str(link), "--winsize", str(w),
                                            "--crit-val", f"{c:g}"], capture_output=True, text=True, check=True)
                        chrom = np.loadtxt(win, dtype=str, delimiter="\t", skiprows=1, usecols=0, ndmin=1)
                        names = open(win).readline().rstrip("\n").split("\t")
                        a = np.loadtxt(win, delimiter="\t", skiprows=1, ndmin=2,
                                       usecols=[names.index(k) for k in ("start", "end", "perc")])
                        tops[(w, c)] = (chrom[a[:, 2] == 1], a[a[:, 2] == 1, :2], a[:, 1].max())
                ch0, iv0, _ = tops[(100_000, 2.0)]
                label = f"{panel} {stat}" + (" unphased" if sub == "x4u" else "")
                print(f"\n{label}: {len(iv0)} top-1% windows at 100 kb, crit 2")
                print("winsize | crit | top-1% windows | Mb covered | default's top 1% overlapped")
                for (w, c), (ch, iv, _) in tops.items():
                    kept = sum(any((ch == ch0[i]) & (iv[:, 0] <= iv0[i, 1]) & (iv[:, 1] >= iv0[i, 0]))
                               for i in range(len(iv0)))
                    cover = float((iv[:, 1] - iv[:, 0] + 1).sum()) / 1e6
                    print(f"{w // 1000} kb | {c:g} | {len(iv)} | {cover:.1f} | {kept}/{len(iv0)}")


ANALYSES = {"trough": trough, "bottleneck": bottleneck, "unphased": unphased, "ihh12": ihh12,
            "cutoffs-real": cutoffs_real, "nsl-real": nsl_real, "x1-real": x1_real,
            "x2-real": x2_real, "x3-real": x3_real, "x4-real": x4_real,
            "x4-real-unfiltered": x4_real_unfiltered,
            "x7-real": x7_real, "x8-real": x8_real}
