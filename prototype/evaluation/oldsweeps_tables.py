"""Power, false-positive rates, paired bootstrap, correlations and tables of
research.md 3.49 from scores_<set>.npz (oldsweeps.py score).

    python -I prototype/evaluation/oldsweeps.py table [--out DIR]

`main` prints every table (tables.md); `results` prints the numbered tables of
the section (results.md). Both read the scores into `D` first.
"""
import csv
import pathlib
import re
import sys
import zlib

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from evaluation import oldsweeps as ev  # noqa: E402

HERE = ev.ROOT       # where the scores are; main() sets it
OUT = ev.ROOT        # where win.csv goes

af = ev.af
B = 2000
SETS = ("maps", "unif", "stress", "maps1k", "unif1k", "stress1k")
NAMES = {"ibd25": "IBD rate 25 kb", "pi100": "pi 100 kb", "pi50": "pi 50 kb", "d100": "Tajima's D 100 kb",
         "d50": "Tajima's D 50 kb", "comb": "IBD + pi100", "ihh12": "iHH12", "ihs": "iHS", "nsl": "nSL"}
OTHER = {"top10": "frac2", "max": "frac2"}


def other(s):
    p = ev.PRIMARY[s]
    return "frac2" if p in ("top10", "max") else ("max" if s.startswith(("pi", "d1", "d5")) else "top10")


def label(name):
    base = name.split("+")[0]
    m = re.search(r"-m(dlo|dmid|dhi|d|u)", base)
    mp = m.group(1) if m else ""
    if "neutral" in base:
        t = "neutral"
    elif "soft-x0.01" in base:
        t = "soft 1%"
    elif "soft-x0.05" in base:
        t = "soft 5%"
    elif "f0.7" in base:
        t = "ongoing 0.7"
    else:
        s = re.search(r"-s([0-9.]+)", base).group(1)
        a = re.search(r"-age(\d+)", base)
        t = f"old s {s}, {a.group(1)}" if a else "complete"
    return t, mp


TYPES = ("old s 0.01, 2000", "old s 0.01, 500", "old s 0.01, 1000", "old s 0.01, 4000",
         "old s 0.05, 500", "old s 0.05, 2000", "complete", "ongoing 0.7", "soft 1%", "soft 5%")
MAIN = TYPES[0]


class Data:
    def __init__(self, s):
        z = np.load(HERE / f"scores_{s}.npz")
        self.d = {}
        for k in z.files:
            nm, sc, st, key = k.split("|")
            self.d.setdefault(nm, {}).setdefault((sc, st), {})[key] = z[k]
        self.byl = {label(n): n for n in self.d if "+" not in n}

    def stand(self, stand):
        return stand if any(("ibd25", stand) in v for v in self.d.values()) else "gw"


D: dict = {}


def load_all():
    D.clear()
    D.update({s: Data(s) for s in SETS if (HERE / f"scores_{s}.npz").exists()})
    _cache.clear()


def null_of(setname):
    nset, m = ev.NULLOF[setname]
    d = D[nset]
    return d, d.byl[("neutral", m)]


def boot_idx(tag, n):
    return np.random.default_rng([zlib.crc32(tag.encode()), 1226]).integers(0, n, (B, n))


_cache = {}


def hits(setname, name, score, stand, rs):
    """(indicator of sweep replicates above the threshold, bootstrap power)."""
    key = (setname, name, score, stand, rs)
    if key not in _cache:
        nd, nn = null_of(setname)
        st = nd.stand(stand)
        nv = nd.d[nn][(score, st)]["reg." + rs]
        v = D[setname].d[name][(score, D[setname].stand(stand) if "+own" not in name else "gw")]["reg." + rs]
        thr = np.quantile(nv, 0.99)
        thr_b = np.quantile(nv[boot_idx("null" + ev.NULLOF[setname][0], len(nv))], 0.99, axis=1)
        h = v > thr
        pb = (v[boot_idx(setname + name.split("+")[0], len(v))] > thr_b[:, None]).mean(1)
        _cache[key] = (h, pb)
    return _cache[key]


def power(setname, name, score, stand, rs=None):
    return hits(setname, name, score, stand, rs or ev.PRIMARY[score])[0].mean()


def diff(setname, name, a, b, stand, ra=None, rb=None):
    ha, pa = hits(setname, name, a, stand, ra or ev.PRIMARY[a])
    hb, pb = hits(setname, name, b, stand, rb or ev.PRIMARY[b])
    lo, hi = np.quantile(pa - pb, [0.025, 0.975])
    return ha.mean() - hb.mean(), lo, hi


def fmt(x):
    d, lo, hi = x
    return f"{d:+.3f} [{lo:+.3f}, {hi:+.3f}]"


def table(head, rows):
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for r in rows:
        print("| " + " | ".join(str(c) for c in r) + " |")
    print()


def both(setname, name, s, rs=None):
    a = power(setname, name, s, "gw", rs)
    if D[setname].stand("dec") == "gw":
        return f"{a:.3f}"
    return f"{a:.3f} / {power(setname, name, s, 'dec', rs):.3f}"


ORDER = ("ibd25", "pi100", "pi50", "comb", "d100", "d50", "ihh12", "ihs", "nsl")


def tables():
    print("## Region power by type (primary region score; maps sets: gw / dec)\n")
    for setname, m in (("maps", "dmid"), ("unif", "u"), ("maps1k", "dmid"), ("unif1k", "u")):
        d = D[setname]
        rows = []
        for t in TYPES:
            rows.append([t] + [both(setname, d.byl[(t, m)], s) for s in ORDER])
        print(f"### {setname}\n")
        table(["sweep"] + [f"{NAMES[s]} ({ev.PRIMARY[s]})" for s in ORDER], rows)
        print(f"### {setname}, the other region score\n")
        table(["sweep"] + [f"{NAMES[s]} ({other(s)})" for s in ORDER],
              [[t] + [both(setname, d.byl[(t, m)], s, other(s)) for s in ORDER] for t in TYPES])
    print("### maps, old s 0.01 2000 at the lowest and highest rate decile\n")
    table(["class"] + [NAMES[s] for s in ORDER],
          [[m] + [both("maps", D["maps"].byl[(MAIN, m)], s) for s in ORDER] for m in ("dlo", "dmid", "dhi")])

    print("## Paired differences\n")
    pairs = (("ibd25", "pi100"), ("ibd25", "pi50"), ("comb", "ibd25"), ("comb", "pi100"), ("pi50", "pi100"))
    for setname, m in (("maps", "dmid"), ("unif", "u"), ("maps1k", "dmid"), ("unif1k", "u")):
        d = D[setname]
        stands = ("gw",) if d.stand("dec") == "gw" else ev.STANDS
        print(f"### {setname}\n")
        rows = []
        for t in TYPES:
            for st in stands:
                rows.append([t, st] + [fmt(diff(setname, d.byl[(t, m)], a, b, st)) for a, b in pairs])
        table(["sweep", "std"] + [f"{a} - {b}" for a, b in pairs], rows)
    print("### decision rows with every pairing of region scores (maps, old s 0.01 2000, dmid)\n")
    rows = []
    for ra in (ev.PRIMARY["ibd25"], other("ibd25")):
        for pi in ("pi100", "pi50"):
            for rb in (ev.PRIMARY[pi], other(pi)):
                for st in ev.STANDS:
                    n = D["maps"].byl[(MAIN, "dmid")]
                    rows.append([f"ibd25 {ra}", f"{pi} {rb}", st, fmt(diff("maps", n, "ibd25", pi, st, ra, rb))])
    table(["IBD", "pi", "std", "difference"], rows)

    print("## Losses to a baseline (difference in power below -0.02 with the interval below zero)\n")
    for setname, m in (("maps", "dmid"), ("unif", "u"), ("maps1k", "dmid"), ("unif1k", "u")):
        d = D[setname]
        stands = ("gw",) if d.stand("dec") == "gw" else ev.STANDS
        rows = []
        for t in TYPES:
            for c in ("ibd25", "pi100", "pi50", "comb"):
                for st in stands:
                    for base in ("ihh12", "ihs", "nsl"):
                        x = diff(setname, d.byl[(t, m)], c, base, st)
                        if x[2] < 0 and x[0] < -0.02:
                            rows.append([t, c, base, st, f"{power(setname, d.byl[(t, m)], c, st):.3f}",
                                         f"{power(setname, d.byl[(t, m)], base, st):.3f}", fmt(x)])
        print(f"### {setname}\n")
        table(["sweep", "score", "baseline", "std", "power", "baseline power", "difference"], rows)

    print("## False-positive rate at a nominal 0.01, neutral regions by local rate\n")
    for setname in ("maps", "maps1k"):
        d = D[setname]
        rows = []
        for s in ORDER:
            r = [NAMES[s]]
            for rs in (ev.PRIMARY[s], other(s)):
                for st in ev.STANDS:
                    r.append(" / ".join(f"{power(setname, d.byl[('neutral', m)], s, st, rs):.3f}"
                                        for m in ("dlo", "dhi")))
            rows.append(r)
        print(f"### {setname} (lowest / highest decile)\n")
        table(["score", "primary, gw", "primary, dec", "other, gw", "other, dec"], rows)

    print("## Stress tests: false-positive rate against the constant-size uniform threshold\n")
    for setname in ("stress", "stress1k"):
        d = D[setname]
        names = sorted(d.d)
        bn = next(n for n in names if "bottleneck" in n and "+" not in n)
        md = next(n for n in names if "mutdip" in n)
        rows = []
        for s in ORDER:
            r = [NAMES[s]]
            for n in (bn, bn + "+own", md):
                r.append(f"{power(setname, n, s, 'gw'):.3f}")
                r.append(f"{power(setname, n, s, 'gw', other(s)):.3f}")
            rows.append(r)
        print(f"### {setname}\n")
        table(["score", "bneck raw, prim.", "other", "bneck own, prim.", "other", "mutdip, prim.", "other"], rows)

    # window grid
    wrows = []
    for setname in D:
        nd, nn = null_of(setname)
        d = D[setname]
        for s in ev.SCORES:
            for stand in ev.STANDS:
                if stand == "dec" and d.stand("dec") == "gw":
                    continue
                for ws in ("frac_extreme", "wmax", "wtop10", "wmean", "direct"):
                    if ws == "direct" and s not in ev.WIN:
                        continue
                    for q, lvl in ((0.99, "1%"), (0.999, "0.1%")):
                        z = nd.d[nn][(s, nd.stand(stand))]
                        nc, nv = z["w.n"], z["w." + ws]
                        if s in ev.WIN:
                            thr = np.quantile(nv[np.isfinite(nv)], q)
                            top = lambda c, v: v > thr  # noqa: E731
                        else:
                            rk = af.ranker(nc, nv, q)
                            top = lambda c, v: af.is_top(rk, c, v)  # noqa: E731
                        for name in d.d:
                            x = d.d[name][(s, "gw" if "+own" in name else d.stand(stand))]
                            o, sw = x["w.offsets"], x["w.site"]
                            t = top(x["w.n"], x["w." + ws])
                            ok = sw >= 0
                            idx = o[:-1][ok] + sw[ok]
                            t_, mp = label(name)
                            wrows.append({"set": setname, "scenario": name, "type": t_, "map": mp, "score": s,
                                          "stand": stand, "wscore": ws, "level": lvl, "site": float(t[idx].mean()),
                                          "all": float(t[x["w.n"] >= (0 if s in ev.WIN else 10)].mean()),
                                          "few": float((x["w.n"][idx] < 10).mean())})
    with (OUT / "win.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(wrows[0]))
        w.writeheader()
        w.writerows(wrows)
    W = {(r["set"], r["type"], r["map"], r["score"], r["stand"], r["wscore"], r["level"]): r for r in wrows
         if "+own" not in r["scenario"] and not r["set"].startswith("stress")}
    print("## Fixed 100 kb window grid (primary window score; top 1% / top 0.1%)\n")
    for setname, m in (("maps", "dmid"), ("unif", "u"), ("maps1k", "dmid"), ("unif1k", "u")):
        for st in (("gw",) if D[setname].stand("dec") == "gw" else ev.STANDS):
            rows = []
            for t in TYPES:
                rows.append([t] + [" / ".join(f"{W[(setname, t, m, s, st, ev.WPRIMARY[s], l)]['site']:.3f}"
                                              for l in ("1%", "0.1%")) for s in ORDER])
            print(f"### {setname}, {st}\n")
            table(["sweep"] + [f"{NAMES[s]} ({ev.WPRIMARY[s]})" for s in ORDER], rows)
    print("### window summaries compared, old s 0.01 2000, top 1% / 0.1%\n")
    rows = []
    for s in ORDER:
        for ws in ("frac_extreme", "wmax", "wtop10", "wmean", "direct"):
            if ws == "direct" and s not in ev.WIN:
                continue
            r = [NAMES[s], ws]
            for setname, m in (("maps", "dmid"), ("unif", "u"), ("maps1k", "dmid")):
                r.append(" / ".join(f"{W[(setname, MAIN, m, s, 'gw', ws, l)]['site']:.3f}" for l in ("1%", "0.1%")))
            rows.append(r)
    table(["score", "summary", "maps gw", "unif", "maps1k gw"], rows)
    print("Share of sweep windows with under 10 loci (unranked for loci scores), ibd25:")
    for setname, m in (("maps", "dmid"), ("maps1k", "dmid")):
        print(setname, ", ".join(f"{t}: {W[(setname, t, m, 'ibd25', 'gw', 'wmean', '1%')]['few']:.3f}" for t in TYPES))
    print()
    print("### window-grid false positives by rate class, level 1% (share of all neutral windows)\n")
    for setname in ("maps", "maps1k"):
        rows = [[NAMES[s]] + [" / ".join(f"{W[(setname, 'neutral', m, s, st, ev.WPRIMARY[s], '1%')]['all']:.3f}"
                                         for m in ("dlo", "dhi")) for st in ev.STANDS] for s in ORDER]
        print(f"#### {setname} (lowest / highest decile)\n")
        table(["score", "gw", "dec"], rows)
    print("### window-grid false positives, stress (level 1% / 0.1%; all windows ; central window)\n")
    for setname in ("stress", "stress1k"):
        rows = []
        for s in ORDER:
            r = [NAMES[s]]
            for key in (("bottleneck", False), ("bottleneck", True), ("mutdip", False)):
                sel = {l: next(x for x in wrows if x["set"] == setname and key[0] in x["scenario"]
                               and ("+own" in x["scenario"]) == key[1] and x["score"] == s
                               and x["stand"] == "gw" and x["wscore"] == ev.WPRIMARY[s] and x["level"] == l)
                       for l in ("1%", "0.1%")}
                r.append(" / ".join(f"{sel[l]['all']:.3f}" for l in sel) + " ; "
                         + " / ".join(f"{sel[l]['site']:.3f}" for l in sel))
            rows.append(r)
        print(f"#### {setname}\n")
        table(["score", "bneck raw", "bneck own", "mutdip"], rows)

    print("## Correlation of the two candidates (ibd25 top10, pi100 max)\n")
    for setname, m in (("maps", "dmid"), ("unif", "u"), ("maps1k", "dmid"), ("unif1k", "u")):
        d = D[setname]
        rows = []
        for t in ("neutral",) + TYPES:
            mm = ("d" if setname.startswith("maps") else "u") if t == "neutral" else m
            name = d.byl[(t, mm)]
            for st in (("gw",) if d.stand("dec") == "gw" else ev.STANDS):
                a = d.d[name][("ibd25", st)]["reg.top10"]
                b = d.d[name][("pi100", st)]["reg.max"]
                r = np.corrcoef(a, b)[0, 1]
                rho = np.corrcoef(rankdata(a), rankdata(b))[0, 1]
                ha = hits(setname, name, "ibd25", st, "top10")[0]
                hb = hits(setname, name, "pi100", st, "max")[0]
                lc = d.d[name][("lcor", st)]["r"]
                rows.append([t, st, f"{r:.2f}", f"{rho:.2f}", f"{lc.mean():.2f}",
                             f"{np.mean(ha & hb):.3f}", f"{np.mean(ha & ~hb):.3f}",
                             f"{np.mean(~ha & hb):.3f}", f"{np.mean(ha | hb):.3f}"])
        print(f"### {setname}\n")
        table(["sweep", "std", "Pearson", "Spearman", "within-replicate, per locus",
               "both", "IBD only", "pi only", "either"], rows)



def results():
    """The numbered tables of the section (results.md)."""
    pw = sys.modules[__name__]
    t, D, p, diff = pw.table, pw.D, pw.power, pw.diff
    W = {(r["set"], r["scenario"], r["score"], r["stand"], r["wscore"], r["level"]): r
         for r in csv.DictReader((OUT / "win.csv").open())}
    S = ("ibd25", "pi100", "pi50", "d100", "comb", "ihh12", "ihs", "nsl")
    H = ("IBD 25 kb", "pi 100", "pi 50", "D 100", "IBD+pi", "iHH12", "iHS", "nSL")
    AGES = ("old s 0.01, 500", "old s 0.01, 1000", "old s 0.01, 2000", "old s 0.01, 4000",
            "old s 0.05, 500", "old s 0.05, 2000")
    REST = ("complete", "ongoing 0.7", "soft 1%", "soft 5%")
    SETS = (("maps", "dmid", "100, deCODE"), ("unif", "u", "100, uniform"),
            ("maps1k", "dmid", "1,000, deCODE"), ("unif1k", "u", "1,000, uniform"))


    def cell(setname, name, s):
        a = f"{p(setname, name, s, 'gw'):.2f}"
        return a if D[setname].stand("dec") == "gw" else a + " / " + f"{p(setname, name, s, 'dec'):.2f}"


    def byt(setname, types, m):
        t(["sweep"] + list(H), [[x] + [cell(setname, D[setname].byl[(x, m)], s) for s in S] for x in types])


    def short(x):
        d, lo, hi = x
        return f"{d:+.2f} [{lo:+.2f}, {hi:+.2f}]"


    print("## 3. Results\n")
    print("*Table 1. Old complete sweeps, `maps`: 100 haplotypes, deCODE segments, middle local rate.\n"
          "Power at 1% FPR, genome-wide / rate-decile standardisation; primary region score of each.\n"
          "300 replicates a row (about +-0.05).*\n")
    byt("maps", AGES, "dmid")
    print("*Table 2. The other sweep types, same set.*\n")
    byt("maps", REST, "dmid")
    print("*Table 3. 1,000 haplotypes, deCODE segments, middle rate (150 replicates a row, about +-0.07).*\n")
    byt("maps1k", AGES + REST, "dmid")
    print("*Table 4. Uniform rate, where the two standardisations coincide: 100 haplotypes.*\n")
    byt("unif", AGES + REST, "u")
    print("*Table 5. Uniform rate, 1,000 haplotypes.*\n")
    byt("unif1k", AGES + REST, "u")

    print("*Table 6. Paired difference in power, IBD 25 kb (top10) minus pi 100 kb (max), 95% interval.\n"
          "The decision row is old s 0.01, 2000 on `maps`.*\n")
    rows = []
    for x in AGES + REST:
        r = [x]
        for setname, m, _ in SETS:
            n = D[setname].byl[(x, m)]
            for st in (("gw",) if D[setname].stand("dec") == "gw" else ("gw", "dec")):
                r.append(short(diff(setname, n, "ibd25", "pi100", st)))
        rows.append(r)
    t(["sweep", "maps gw", "maps dec", "unif", "maps1k gw", "maps1k dec", "unif1k"], rows)

    print("*Table 7. The other region score (`frac2` for IBD, pi and iHH12; `top10` for iHS), `maps`,\n"
          "genome-wide / rate-decile. IBD 25 kb depends on the choice; pi does not much.*\n")
    t(["sweep", "IBD 25 kb", "pi 100", "pi 50", "iHH12"],
      [[x] + [f"{p('maps', D['maps'].byl[(x, 'dmid')], s, 'gw', pw.other(s)):.2f} / "
              f"{p('maps', D['maps'].byl[(x, 'dmid')], s, 'dec', pw.other(s)):.2f}"
              for s in ("ibd25", "pi100", "pi50", "ihh12")] for x in AGES + REST])

    print("*Table 8. Old s 0.01, 2000 by the local rate at the sweep (`maps`, gw / dec).*\n")
    t(["rate"] + list(H), [[lab] + [cell("maps", D["maps"].byl[(pw.MAIN, m)], s) for s in S]
                           for m, lab in (("dlo", "lowest decile"), ("dmid", "middle"), ("dhi", "highest decile"))])

    print("*Table 9. False-positive rate at a nominal 0.01 on neutral regions of the lowest / highest\n"
          "rate decile, primary region score (500 replicates a decile at 100 haplotypes, 300 at 1,000).\n"
          "Bound of the rule: 0.03.*\n")
    rows = []
    for s, h in zip(S, H):
        r = [h]
        for setname in ("maps", "maps1k"):
            for st in ("gw", "dec"):
                r.append(" / ".join(f"{p(setname, D[setname].byl[('neutral', m)], s, st):.3f}" for m in ("dlo", "dhi")))
        rows.append(r)
    t(["score", "100, gw", "100, dec", "1,000, gw", "1,000, dec"], rows)

    print("*Table 10. Stress tests: share of neutral regions above the constant-size uniform 1% threshold,\n"
          "primary region score; 100 / 1,000 haplotypes. `raw`: constant-size mean and SD; `own`:\n"
          "standardised on the bottlenecked sets' own mean and SD.*\n")
    rows = []
    for s, h in zip(S, H):
        r = [h]
        for key, own in (("bottleneck", ""), ("bottleneck", "+own"), ("mutdip", "")):
            v = []
            for setname in ("stress", "stress1k"):
                n = next(x for x in D[setname].d if key in x and "+" not in x) + own
                v.append(f"{p(setname, n, s, 'gw'):.3f}")
            r.append(" / ".join(v))
        rows.append(r)
    t(["score", "bottleneck, raw", "bottleneck, own", "mutation dip"], rows)
    print("The 100 kb window holding the dip (`mutdip`), share above the genome's 1% window threshold, primary\n"
          "window score, 100 / 1,000 haplotypes: " + "; ".join(
              h + " " + " / ".join(
                  f"{float(next(v for k, v in W.items() if k[0] == sn and 'mutdip' in k[1] and k[2:] == (s, 'gw', pw.ev.WPRIMARY[s], '1%'))['site']):.3f}"
                  for sn in ("stress", "stress1k")) for s, h in zip(S, H)) + ".\n")

    print("*Table 11. The two candidates per replicate (`ibd25` top10, `pi100` max; genome-wide). r: Pearson\n"
          "of the region scores over replicates; rho: Spearman; locus: mean within-replicate correlation\n"
          "along the loci within +-250 kb; the last three: share of replicates above the 1% threshold.*\n")
    import numpy as np  # noqa: E402
    from scipy.stats import rankdata  # noqa: E402
    rows = []
    for setname, m, lab in SETS:
        for x in ("neutral", "old s 0.01, 500", "old s 0.01, 2000", "old s 0.01, 4000", "complete", "ongoing 0.7", "soft 1%"):
            n = D[setname].byl[(x, ("d" if setname.startswith("maps") else "u") if x == "neutral" else m)]
            a, b = D[setname].d[n][("ibd25", "gw")]["reg.top10"], D[setname].d[n][("pi100", "gw")]["reg.max"]
            ha, hb = pw.hits(setname, n, "ibd25", "gw", "top10")[0], pw.hits(setname, n, "pi100", "gw", "max")[0]
            rows.append([lab, x, f"{np.corrcoef(a, b)[0, 1]:.2f}", f"{np.corrcoef(rankdata(a), rankdata(b))[0, 1]:.2f}",
                         f"{D[setname].d[n][('lcor', 'gw')]['r'].mean():.2f}", f"{np.mean(ha & hb):.3f}",
                         f"{np.mean(ha & ~hb):.3f}", f"{np.mean(~ha & hb):.3f}"])
    t(["set", "sweep", "r", "rho", "locus", "both", "IBD only", "pi only"], rows)

    print("*Table 12. Fixed 100 kb window grid, `maps` (100 haplotypes, middle rate, genome-wide),\n"
          "top 1% / top 0.1%, primary window score (IBD, IBD+pi, iHS, nSL: window mean; pi, D: the window's\n"
          "own value; iHH12: window maximum). `<10`: share of sweep windows with under 10 loci, which houki's\n"
          "rule leaves unranked for the loci scores.*\n")
    rows = []
    for x in AGES + REST:
        n = D["maps"].byl[(x, "dmid")]
        r = [x]
        for s in S:
            r.append(" / ".join(f"{float(W[('maps', n, s, 'gw', pw.ev.WPRIMARY[s], l)]['site']):.2f}" for l in ("1%", "0.1%")))
        r.append(f"{float(W[('maps', n, 'ibd25', 'gw', 'wmean', '1%')]['few']):.2f}")
        rows.append(r)
    t(["sweep"] + list(H) + ["<10"], rows)
    print("*Table 13. Old s 0.01, 2000: every window summary, top 1% (genome-wide).*\n")
    rows = []
    for s, h in (("ibd25", "IBD 25 kb"), ("pi100", "pi 100"), ("pi50", "pi 50")):
        for ws in ("frac_extreme", "wmax", "wtop10", "wmean", "direct"):
            if (("maps", D["maps"].byl[(pw.MAIN, "dmid")], s, "gw", ws, "1%")) not in W:
                continue
            rows.append([h, ws] + [f"{float(W[(sn, D[sn].byl[(pw.MAIN, m)], s, 'gw', ws, '1%')]['site']):.2f}"
                                   for sn, m, _ in SETS])
    t(["score", "summary"] + [lab for _, _, lab in SETS], rows)

    print("*Table 14. Every case on `maps` (100 haplotypes) where a candidate is below a baseline by more than\n"
          "0.02 with the interval below zero; the baseline with the largest gap. The other sets are in\n"
          "`tables.md`.*\n")
    rows = []
    for x in AGES + REST:
        for c in ("ibd25", "pi100", "pi50", "comb"):
            for st in ("gw", "dec"):
                n = D["maps"].byl[(x, "dmid")]
                worst = min(((diff("maps", n, c, b, st), b) for b in ("ihh12", "ihs", "nsl")), key=lambda v: v[0][0])
                if worst[0][2] < 0 and worst[0][0] < -0.02:
                    rows.append([x, c, st, worst[1], f"{p('maps', n, c, st):.2f}", f"{p('maps', n, worst[1], st):.2f}",
                                 short(worst[0])])
    t(["sweep", "score", "std", "baseline", "power", "baseline", "difference"], rows)



def main(root, out):
    """tables.md, results.md and win.csv under `out`, from the scores under `root`."""
    import contextlib
    global HERE, OUT
    HERE, OUT = root, out
    out.mkdir(parents=True, exist_ok=True)
    load_all()
    with (out / "tables.md").open("w") as fh, contextlib.redirect_stdout(fh):
        tables()
    with (out / "results.md").open("w") as fh, contextlib.redirect_stdout(fh):
        results()
    print(out / "tables.md", out / "results.md", out / "win.csv")
