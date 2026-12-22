#!/usr/bin/env python3
"""Self-test of prototype/evaluation/chicken/minor_count.py, on synthetic
chunks, small runs against target/release/houki and, where
bench/results/e27/village_slim is present, on the stored null of
docs/research.md, Table 69, and of its `real` and `homozygotes` on small
files (bcftools). Runs in `make check`, under a minute.

    python3 -I prototype/evaluation/chicken/test_minor_count.py [BINARY]
"""

import collections
import contextlib
import dataclasses
import io
import json
import math
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "prototype"))

from evaluation.chicken import minor_count as C  # noqa: E402  (first: it sets the thread counts)

import numpy as np  # noqa: E402

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation.chicken import e27 as E  # noqa: E402
from evaluation.chicken import settings_axis as A  # noqa: E402
from evaluation.chicken.test_settings_axis import quiet, refused, synthetic  # noqa: E402

# A null of the village_slim grid.
CELL = E.chicken(11, 1_000, 200, q=E.SLIM_Q, t_intro=5_000).null()

# The derived count (its own frequency bin at 200 haplotypes; 188 and 183
# need the minor count taken), the loci, and the sizes a and b of unphased
# iHS's outliers. Count 3 lies under every class; then one entry per class of
# the count axis. Phased iHS has outliers of PHASED everywhere.
BINS = ((3, 100, 1, 1),
        (6, 2_000, 40, 50),
        (188, 2_000, 6, 6),
        (183, 1_000, 10, 10),
        (24, 2_000, 6, 6),
        (40, 2_000, 6.5, 6.5),
        (100, 999, 6, 6))
PHASED = 6


def scores(n: int, a: float, b: float) -> np.ndarray:
    """n scores of mean 0: +-1, eight of +-a, two of +-b and, for an odd n,
    one 0."""
    x = [1.0, -1.0] * ((n - 10) // 2) + [a, -a] * 4 + [b, -b] + [0.0] * (n % 2)
    return np.array(x)


def sd(x: np.ndarray) -> float:
    return math.sqrt(float((x * x).sum()) / (len(x) - 1))


def write(root: pathlib.Path, c: E.Cell) -> None:
    """Two chunks of one replicate each: iHS, unphased iHS and unphased nSL
    (as unphased iHS; no nSL) with BINS' loci, and 19 loci at count 30, too few
    for their bin to be normalised."""
    dac = np.concatenate([np.full(n, d) for d, n, _, _ in BINS] + [np.full(19, 30)])
    unphased = np.concatenate([scores(n, a, b) for _, n, a, b in BINS] + [np.arange(19.0)])
    phased = np.concatenate([scores(n, PHASED, PHASED) for _, n, _, _ in BINS] + [np.arange(19.0)])
    for rep in range(2):
        part = {st: {"pos": np.arange(len(dac))[rep::2], "dac": dac[rep::2], "score": x[rep::2],
                     "seconds": 0.0} for st, x in (("ihs", phased), ("uihs", unphased), ("unsl", unphased))}
        row = {k: 0 for k in ("sites", "sites_near", "sim_seconds", "freq", "freq0", "restarts", "ticks")}
        E.write_chunk([row | part], rep, rep + 1, str(E.chunk_path(root, c, rep, rep + 1)), tuple(part))


def classes_quantiles_and_floor():
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d) / "village_slim"
        write(root, CELL)
        got = C.measure(root, CELL)
    assert list(got) == ["uihs", "unsl", "ihs"]  # the chunks hold no nSL
    res = got["uihs"]
    total = sum(n for _, n, _, _ in BINS)
    assert res["scored"] == total  # the 19 loci without a z are left out
    count = res["count"]
    for (_, n, a, b), r, p in zip(BINS[1:], count["classes"], got["ihs"]["count"]["classes"]):
        s = sd(scores(n, a, b))
        assert r["loci"] == n and math.isclose(r["share"], n / total), r
        if n < C.MIN_LOCI:
            assert r["q999"] is r["q9999"] is r["frac4"] is r["ratio"] is None, r
            continue
        assert math.isclose(r["frac4"], 10 / n if a / s >= 4 else 0), (a / s, r)
        # Of 2,000 loci the 99.9% quantile is at position 1997.001: the last
        # a, 0.001 of the way to b. The 99.99% quantile lies among the b's.
        want = a + 0.001 * (b - a) if n == 2_000 else b
        assert math.isclose(r["q999"], want / s, rel_tol=1e-6), (r, want / s)
        assert math.isclose(r["q9999"], b / s, rel_tol=1e-6), (r, b / s)
        partner = PHASED / sd(scores(n, PHASED, PHASED))
        assert math.isclose(r["ratio"], b / s / partner, rel_tol=1e-6), (r, partner)
        assert "ratio" not in p
    # 10-14 is within INFLATION, but 15-19 lies above again: the floor is 20-29.
    assert [r["ratio"] <= C.INFLATION for r in count["classes"][:5]] == [False, True, False, True, True]
    # The same 20 copies on the other axes: MAF 0.1 and h 1, with count 17
    # (MAF 0.085, h 0.72) still inflated below them.
    for axis, name, lower in (("count", "20-29", 20), ("maf", "0.1-0.125", 0.1), ("hom", "1-2", 1)):
        a = res[axis]
        assert (a["floor"], a["floor_lower"], a["floor_count"], a["floor_maf"]) == (name, lower, 20, 0.1), a
        assert math.isclose(a["share_below"], 5_100 / total), (axis, a)  # count 3 among them
        alone = got["unsl"][axis]  # no phased partner
        assert alone["floor"] is alone["floor_count"] is alone["share_below"] is None
        assert [r["ratio"] for r in alone["classes"]] == [None] * len(C.AXES[axis])


def floor_needs_every_higher_class():
    assert C.floor("count", [None, 1.0, 1.1, 1.2, 0.8, None]) == ("10-14", 10)  # 5-9 has no ratio
    assert C.floor("count", [1.0, 1.0, 1.0, 1.0, 1.0, 1.3]) == (None, None)
    assert C.floor("count", [1.0, 1.0, 1.3, None, 1.0, 1.0]) == ("30-49", 30)  # 20-29 has no ratio
    assert C.floor("hom", [None] * 6) == (None, None)
    assert C.floor("count", [1.0, 1.0, 1.0, 1.0, 1.0, 1.3], inflation=1.3) == ("5-9", 5)


def class_of(mac: int, n_hap: int) -> dict:
    """The class of one locus on each axis."""
    res = C.tail(np.ones(1), np.array([mac]), n_hap)
    out = {}
    for axis, classes in C.AXES.items():
        found = [C.class_name(axis, *k) for k, r in zip(classes, res[axis]["classes"]) if r["loci"]]
        assert len(found) <= 1, (axis, found)
        out[axis] = found[0] if found else None
    return out


def axes_class_a_locus():
    assert class_of(10, 100) == {"count": "10-14", "maf": "0.1-0.125", "hom": "0.5-1"}
    assert class_of(20, 200) == {"count": "20-29", "maf": "0.1-0.125", "hom": "1-2"}
    # h puts 20 of 100 with 29 of 200, one copy above 28; MAF puts 15 of 100
    # with 30 of 200.
    assert class_of(20, 100)["hom"] == class_of(29, 200)["hom"] == "2-4" != class_of(28, 200)["hom"]
    assert class_of(15, 100)["maf"] == class_of(30, 200)["maf"] == "0.15-0.2"
    assert class_of(15, 200)["maf"] == "0.075-0.1"  # a lower end belongs to its class
    assert class_of(4, 100) == {"count": None, "maf": None, "hom": "0-0.5"}
    assert class_of(100, 200) == {"count": "50+", "maf": "0.3+", "hom": "8+"}


def floors_convert_to_counts_and_frequencies():
    assert C.floor_units("count", 20, 200) == (20, 0.1)
    assert C.floor_units("hom", 2, 100) == (20, 0.2)
    assert C.floor_units("hom", 2, 200) == (29, 0.145)
    assert C.floor_units("hom", 0, 200) == (0, 0.0)
    assert C.floor_units("maf", 0.15, 100) == (15, 0.15)
    assert C.floor_units("maf", 0.125, 98) == (13, 0.125)


def agreement_compares_panel_sizes():
    def null(of, n_hap, count, hom):
        return {"of": of, "n_hap": n_hap,
                "stats": {"uihs": {"count": {"floor": count}, "maf": {"floor": None}, "hom": {"floor": hom}}}}

    got = C.agreement([null("a", 200, "30-49", "2-4"), null("a", 100, "20-29", "2-4"),
                       null("b", 100, "20-29", "1-2"), null("b", 200, "20-29", "2-4"),
                       null("c", 98, "20-29", "2-4")])
    found = {(r["axis"], r["history"]): (r["floors"], r["agree"]) for r in got}
    assert found["count", "a"] == ({100: "20-29", 200: "30-49"}, False)
    assert found["hom", "a"] == ({100: "2-4", 200: "2-4"}, True)
    assert found["count", "b"][1] is True and found["hom", "b"][1] is False
    assert found["maf", "a"][1] is None and found["hom", "c"] == ({98: "2-4"}, None)
    assert len(got) == 9  # no unphased nSL


def summary_counts_ratios_and_agreement():
    def null(of, n_hap, hom, q=(None,) * 6):
        stats = {}
        for axis, classes in C.AXES.items():
            ratios = hom if axis == "hom" else [None] * len(classes)
            quantiles = q if axis == "count" else [None] * len(classes)
            rows = [{"loci": 0, "share": None, "q999": None, "q9999": v, "frac4": None, "ratio": r}
                    for r, v in zip(ratios, quantiles)]
            stats[axis] = {"classes": rows, "floor": C.floor(axis, ratios)[0], "floor_count": 1, "floor_maf": 0.01}
        return {"of": of, "n_hap": n_hap, "label": f"{of} {n_hap}", "stats": {"uihs": stats}}

    # a's floors are one class at 1.1 and 1.5 but not at 1.2 to 1.4; b's always
    # are; c has one size.
    nulls = [null("a", 100, [2.0, 1.15, 1.0, 1.0, 1.0, None], (9.0, 3.0, 4.0, 5.0, None, None)),
             null("a", 200, [2.0, 1.5, 1.0, 1.0, 1.0, None]),
             null("b", 100, [3.0, 1.0, 1.0, 1.0, 1.0, None], (None, 3.5, 4.6, 4.0, None, None)),
             null("b", 200, [1.6, 1.05, 1.0, 1.0, 1.0, None]),
             null("c", 100, [2.4, 1.1, 1.0, 1.0, 1.0, None])]
    got = C.summary(nulls)
    ratios = {(r["axis"], r["statistic"], r["n_hap"], r["class"]): (r["nulls"], r["median"], r["min"], r["max"])
              for r in got["ratios"]}
    assert ratios["hom", "uihs", 100, "0-0.5"] == (3, 2.4, 2.0, 3.0)
    assert ratios["hom", "uihs", 200, "0-0.5"] == (2, 1.8, 1.6, 2.0)
    assert ratios["hom", "uihs", 100, "8+"] == (0, None, None, None)
    counts = {(a["inflation"], a["axis"], a["statistic"]): (a["agree"], a["histories"]) for a in got["agreement"]}
    assert [counts[x, "hom", "uihs"] for x in C.INFLATIONS] == [(2, 2), (1, 2), (1, 2), (1, 2), (2, 2)]
    assert counts[1.2, "count", "uihs"] == counts[1.2, "hom", "unsl"] == (0, 0)
    spread = {(r["axis"], r["statistic"], r["n_hap"], r["class"]): (r["nulls"], r["median"], r["min"], r["max"])
              for r in got["quantiles"]}
    assert spread["count", "uihs", 100, "10-14"] == (2, 3.25, 3.0, 3.5)
    assert spread["count", "uihs", 100, "30-49"] == (0, None, None, None)
    band = {(b["statistic"], b["n_hap"]): (b["values"], b["outside"], b["min"], b["max"]) for b in got["band"]}
    # 9.0 is below 10 copies; 3.5 and 4.6 are inside, 3.0 and 5.0 outside.
    assert band["uihs", 100] == (6, 2, 3.0, 5.0) and band["uihs", 200] == band["ihs", 100] == (0, 0, None, None)
    md = C.table(nulls)
    assert ("| unphased iHS | 100 | 2 | 9.00 [9.00, 9.00] | 3.25 [3.00, 3.50] | 4.30 [4.00, 4.60] | "
            "4.50 [4.00, 5.00] | - | - |") in md, md
    assert "| unphased iHS | 100 | 6 | 2 | 3.00 | 5.00 |" in md, md
    order = ["## 99.99% quantile by class", "## Ratio by class", "## Agreement by inflation limit",
             "## Quantiles outside the band"]
    assert sorted(order, key=md.index) == order
    assert "## Ratio by class, over the nulls" in md and "## Agreement by inflation limit" in md
    assert ("| unphased iHS | 100 | 3 | 2.40 [2.00, 3.00] | 1.10 [1.00, 1.15] | 1.00 [1.00, 1.00] | "
            "1.00 [1.00, 1.00] | 1.00 [1.00, 1.00] | - |") in md, md
    assert "| hom | unphased iHS | 2/2 | 1/2 | 1/2 | 1/2 | 2/2 |" in md, md


def missing_z_counts_nowhere():
    z = np.r_[np.full(1_000, 5.0), np.full(10, np.nan)]
    res = C.tail(z, np.full(len(z), 7), 100)
    rows = res["count"]["classes"]
    assert res["scored"] == 1_000 and rows[0] == {
        "loci": 1_000, "share": 1.0, "q999": 5.0, "q9999": 5.0, "frac4": 1.0}
    assert rows[1]["loci"] == 0 and rows[1]["frac4"] is None
    few = C.tail(z[:999], np.full(999, 7), 100)["count"]["classes"][0]
    assert few["loci"] == 999 and few["q9999"] is few["frac4"] is None


def stored_writes_both_files():
    with tempfile.TemporaryDirectory() as d:
        root, out = pathlib.Path(d) / "village_slim", pathlib.Path(d) / "out"
        write(root, CELL)
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            C.main(["stored", str(out), str(root)])
        doc = json.loads((out / "stored.json").read_text())
        md = (out / "stored.md").read_text()
    assert doc["roots"] == [str(root)] and doc["inflation"] == C.INFLATION
    assert list(doc["axes"]) == ["count", "maf", "hom"] and doc["axes"]["count"][-1] == [50, None]
    assert len(doc["agreement"]) == 6 and all(a["agree"] is None for a in doc["agreement"])
    assert [n["name"] for n in doc["nulls"]] == [CELL.name]
    assert doc["nulls"][0]["stats"]["uihs"]["count"]["floor"] == "20-29"
    missing = [c.name for c in E.village_slim_cells() if c.neutral and c.name != CELL.name]
    assert doc["skipped"] == missing and all(name in said.getvalue() for name in missing)
    row = "| village (SLiM), r/mu 11, 2Ns 1000, 200 haplotypes | "
    assert row + "50+ | 999 |" in md and "| - | - | - | - | 20-29 (>= 20, MAF 0.1) |" in md
    assert row + "1-2 | 2,000 |" in md and "## By maf" in md
    assert "| hom | unphased iHS | village (SLiM), r/mu 11, 2Ns 1000 | 1-2 | - |" in md
    assert "**unphased nSL**" in md and "**nSL**" not in md
    assert md in said.getvalue()
    assert doc["inflations"] == list(C.INFLATIONS)
    assert list(doc["summary"]) == ["quantiles", "ratios", "agreement", "band"] and all(doc["summary"].values())


def grid_names_the_cells_of_any_root():
    with tempfile.TemporaryDirectory() as d:
        root, out = pathlib.Path(d) / "elsewhere", pathlib.Path(d) / "out"
        write(root, CELL)
        with contextlib.redirect_stdout(io.StringIO()):
            C.main(["stored", str(out), str(root), "--grid", "village_slim"])
        doc = json.loads((out / "stored.json").read_text())
    assert [n["name"] for n in doc["nulls"]] == [CELL.name]


def root_without_cells_is_refused():
    with tempfile.TemporaryDirectory() as d:
        out = pathlib.Path(d) / "out"
        for name in ("village", "elsewhere"):
            root = pathlib.Path(d) / name
            root.mkdir()
            try:
                C.main(["stored", str(out), str(root)])
            except SystemExit as e:
                assert str(root) in str(e), e
            else:
                raise AssertionError(f"{root} accepted")
        assert not out.exists()


# docs/research.md, Table 69: the classes 10-14, 15-19, 20-29, 30-49 and 50+.
TABLE69 = {100: {"uihs": (7.4, 4.7, 3.9, 3.2, 2.4), "unsl": (6.0, 3.9, 3.2, 3.0, 2.4)},
           200: {"uihs": (11.2, 6.7, 4.6, 4.0, 3.6), "unsl": (7.5, 6.0, 3.9, 3.4, 3.7)}}
# The floors of that null at 100 haplotypes.
FLOORS = {"uihs": "20-29", "unsl": "15-19"}


def stored_null_is_table_69():
    root = ROOT / "bench" / "results" / "e27" / "village_slim"
    if not root.is_dir():
        print(f"note: no {root}, Table 69 not checked")
        return
    wrong = []
    for n, want in TABLE69.items():
        got = C.measure(root, E.chicken(11, 1_000, n, q=E.SLIM_Q, t_intro=5_000).null())
        for st, res in got.items():
            q = [r["q9999"] for r in res["count"]["classes"]]
            print(f"{st} {n}: " + " ".join("-" if x is None else f"{x:.3f}" for x in q)
                  + (f", floor {res['count']['floor']}" if st in C.PARTNER else ""))
        for st in ("uihs", "unsl"):
            wrong += [(st, n, r["q9999"], w) for r, w in zip(got[st]["count"]["classes"][1:], want[st])
                      if not abs(r["q9999"] - w) <= 0.05]
        wrong += [("ihs", n, r["q9999"]) for r in got["ihs"]["count"]["classes"][1:] if not 3.5 <= r["q9999"] <= 4.6]
        if n == 100:
            wrong += [(st, n, got[st]["count"]["floor"], f) for st, f in FLOORS.items()
                      if got[st]["count"]["floor"] != f]
    assert not wrong, wrong


# --- the floor as --maf ---------------------------------------------------------


VILLAGE = E.chicken(11, 3_000, 100)


def small_null() -> E.Cell:
    return dataclasses.replace(VILLAGE.null(), k=1)  # 59 kb: a second or so


def cells_and_floors_are_the_plans():
    cs = C.cells()
    assert len(cs) == len({c.name for c in cs}) == 14 and all(E.fits(c) for c in cs)
    # The names, and so the seeds and the null pairing, of e27's cells.
    known = {c.name for c in E.village_cells() + E.village_slim_cells()}
    assert {c.name for c in cs} <= known and {c.null().name for c in cs} == {c.name for c in cs if c.neutral}
    assert collections.Counter((C.label(c.null()), C.sweep_label(c)) for c in cs) == collections.Counter(
        (f"village, r/mu 11, 2Ns 3000, {n} haplotypes", w)
        for n in (100, 200) for w in ("complete", "to 50%", "from 1%", "null")) + collections.Counter(
        (f"village (SLiM), r/mu 11, 2Ns 1000, {n} haplotypes", w)
        for n in (100, 200) for w in ("arisen 3,000", "arisen 12,000", "null"))
    flock = C.cells(flock=True)
    assert flock[:14] == cs and flock[14:] == [c for c in A.cells() if c.history == "ixworth"]
    assert len(flock) == 17
    assert {m: [C.copies(s, m) for s in C.SETTINGS] for m in (98, 100, 200)} == {
        98: [5, 14, 20, 28], 100: [5, 15, 20, 29], 200: [10, 20, 29, 40]}
    assert C.flags("default", 100) == [] and C.flags("h2", 100) == ["--maf", "0.195"]


def equal_floor_is_not_scanned_twice():
    # Of 800 haplotypes the default keeps from 40 copies, as h = 1 does.
    assert C.copies("default", 800) == C.copies("h1", 800) == 40
    assert [C.source(s, 800) for s in C.SETTINGS] == ["default", "default", "h2", "h4"]
    names = list(C.scans(dataclasses.replace(VILLAGE, n_hap=800)))
    assert len(names) == 4 * 3 and not any(n.endswith("@h1") for n in names)
    assert len(C.scans(VILLAGE)) == 4 * 4


def flags_keep_the_counts_they_name(binary):
    """houki on a panel dense enough to have loci at every count: each
    setting's scan starts at its count, and keeps loci there."""
    for n_hap in (98, 100):
        vcf = dense_vcf(n_hap)
        for s in C.SETTINGS:
            for st in ("uihs", "nsl"):
                d = R.one_stat(binary, st, vcf, C.flags(s, n_hap), n_hap)
                mac = np.minimum(d["dac"], n_hap - d["dac"]).astype(int)
                assert mac.min() == C.copies(s, n_hap), (n_hap, s, st, mac.min())


def screen_drops_loci_and_refits_the_bins():
    # Two replicates of one frequency bin (0.19 to 0.20 of 200): 25 loci of
    # each count 38 and 39, their scores around 0 and around 10.
    dac = np.tile(np.r_[np.full(25, 38), np.full(25, 39)], 2).astype(np.uint16)
    score = np.where(dac == 38, 0, 10) + np.tile([-1.0, 1.0], 50)[:100]
    d = {"offsets": np.array([0, 50, 100]), "pos": np.arange(100), "dac": dac, "score": score.astype(np.float32)}
    got = C.screen(d, 200, 39)
    assert got["offsets"].tolist() == [0, 25, 50] and (got["dac"] == 39).all()
    assert got["pos"].tolist() == [*range(25, 50), *range(75, 100)]
    # The minor count: 161 of 200 has 39 copies of the rarer allele.
    assert len(C.screen(d | {"dac": (200 - dac).astype(np.uint16)}, 200, 39)["pos"]) == 50
    c = dataclasses.replace(VILLAGE, n_hap=200)
    before, after = (A.bins_of(A.summarise(c, "uihs", x), np.ones((1, 2))) for x in (d, got))
    k = int(np.flatnonzero(np.isfinite(before[0][0]))[0])
    assert math.isclose(before[0][0, k], score.mean())
    assert math.isclose(after[0][0, k], got["score"].mean(dtype=np.float64)) and abs(after[0][0, k] - 10) < 0.1
    assert after[1][0, k] < 2 < before[1][0, k]
    # A replicate that loses every locus stays a replicate.
    assert C.screen(d, 200, 40)["offsets"].tolist() == [0, 0, 0]


def groups_split_the_bins():
    c = VILLAGE
    far = c.site + 1 + 100 * c.reach
    # Four loci of one frequency bin in two replicates; the third lies outside
    # every zone.
    d = {"offsets": np.array([0, 3, 4]), "pos": np.array([c.site + 1, c.site + 1, far, c.site + 1]),
         "dac": np.full(4, 20), "score": np.array([1.0, -2.0, 7.0, 5.0])}
    plain = A.summarise(c, "uihs", d)
    got = A.summarise(c, "uihs", d, groups=(np.array([0, 1, 1, 0]), 2))
    nb = plain.n.shape[1]
    (k,) = np.flatnonzero(plain.n[0])
    assert plain.n[:, k].tolist() == [3, 1] and plain.s1[:, k].tolist() == [6, 5]
    assert (plain.hi[0, 0, k], plain.lo[0, 0, k]) == (1, -2)
    assert got.n.shape == (2, 2 * nb) and got.hi.shape == (len(E.REACH_MULTS), 2, 2 * nb)
    assert got.n.sum() == 4
    assert got.n[:, [k, nb + k]].tolist() == [[1, 2], [1, 0]]
    assert got.s1[:, [k, nb + k]].tolist() == [[1, 5], [5, 0]]
    assert got.s2[:, [k, nb + k]].tolist() == [[1, 53], [25, 0]]
    for z in range(len(E.REACH_MULTS)):
        assert got.hi[z][:, [k, nb + k]].tolist() == [[1, -2], [5, -np.inf]]
        assert got.lo[z][:, [k, nb + k]].tolist() == [[1, -2], [5, np.inf]]
    assert np.array_equal(got.loci, plain.loci)
    assert C.hom_group(np.array([0, 1, 2, 3, 4, 40])).tolist() == [0, 1, 2, 3, 4, 4]


def homozygotes_are_counted_by_individual():
    # 3 individuals: haplotype columns 0-1, 2-3, 4-5.
    g = np.array([[1, 1, 0, 0, 0, 0],   # one homozygote of the rare allele
                  [1, 0, 1, 0, 0, 0],   # two carriers, none homozygous
                  [1, 1, 1, 1, 0, 1],   # allele 0 is the rare one: no 00 individual
                  [0, 0, 1, 1, 1, 1],   # allele 0 rare: individual 0
                  [1, 1, 1, 0, 0, 0]],  # half: allele 1
                 dtype=np.int8)
    alt, hom = C.minor_homozygotes(g)
    assert alt.tolist() == [2, 2, 5, 4, 3] and hom.tolist() == [1, 0, 0, 1, 1]
    # On a simulation, at VCF positions, against the VCF's own genotypes.
    ts = E.simulate(small_null(), 0)
    rows = [x.split("\t") for x in R.vcf_bytes(ts).decode().splitlines() if not x.startswith("#")][::7]
    pos = np.array([float(x[1]) for x in rows])
    gt = np.array([[int(a) for call in x[9:] for a in call.split("|")] for x in rows])
    alt, want = C.minor_homozygotes(gt)
    assert want.max() > 0 and np.array_equal(C.observed_homozygotes(ts, 100, pos, alt), want)
    for bad in ((pos, alt + 1), (pos + 10**9, alt)):
        try:
            C.observed_homozygotes(ts, 100, *bad)
        except ValueError:
            continue
        raise AssertionError("accepted")


def store(root, c, first, last, change=lambda name, d: None, prefix=False, seed=0, loci=60):
    """A chunk of synthetic scans, written as the run writes it; `prefix`:
    names without a setting, as e27's."""
    names = list(C.STATS) if prefix else list(C.scans(c))
    rows = []
    for r in range(first, last):
        row = {"sites": 100 + r, "sites_near": 10, "sim_seconds": 1.0, "freq": 1.0, "freq0": float("nan"),
               "restarts": 0, "ticks": 1, "cpu_sim": 2.0, "cpu_scan": 3.0, "peak_gb": 1.5}
        for name in names:
            d = synthetic(c, name, 1, [seed, r], loci=loci)
            row[name] = {k: d[k] for k in ("pos", "dac", "score")} | {"seconds": 0.1}
            change(f"{name} r{r}", row[name])
        rows.append(row)
    path = E.chunk_path(root, c, first, last)
    E.write_chunk(rows, first, last, str(path), names, () if prefix else A.COSTS)
    if prefix:
        return
    # The homozygotes: about Hardy-Weinberg's, two more at every third locus.
    arrays, hom = R.load_chunk(path), {}
    for st in C.STATS:
        mac = C.minor_count({"dac": arrays[f"{st}@default.dac"]}, c.n_hap)
        hom[f"{st}@default.hom"] = (mac * mac // (2 * c.n_hap) + 2 * (np.arange(len(mac)) % 3 == 0)).astype(np.int32)
    if c.neutral:
        np.savez(path, **arrays, **hom)
    else:
        np.savez(C.hom_path(path), **hom)


def check_finds_a_difference():
    with tempfile.TemporaryDirectory() as d:
        ours, ref = pathlib.Path(d) / "a", pathlib.Path(d) / "b"
        store(ours, VILLAGE, 0, 2)
        ok, text = quiet(C.check, ours, ref, [VILLAGE])
        assert not ok and "share none" in text
        store(ref, VILLAGE, 1, 4, prefix=True)
        ok, text = quiet(C.check, ours, ref, [VILLAGE])
        assert ok and "1 replicates compared: equal" in text and "uihs, unsl, ihs, nsl" in text, text

        def nudge(name, x):
            if name == "unsl r1":
                x["score"][3] += 0.25

        store(ref, VILLAGE, 1, 4, nudge, prefix=True)
        ok, text = quiet(C.check, ours, ref, [VILLAGE])
        assert not ok and "1 replicates differ, largest score difference 0.25" in text, text


def cost_projects_both_kinds_of_cell():
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        store(root, VILLAGE, 0, 2)
        store(root, VILLAGE.null(), 0, 1)
        other = dataclasses.replace(VILLAGE, end_freq=0.5)
        t, text = quiet(C.cost, root, 10, 200, 500, [VILLAGE, VILLAGE.null(), other])
        assert t["core_seconds"] == 700 * 5 and t["hours"] == 350 / 3600 and t["missing"] == [other.name], t
        assert "100 haplotypes, complete" in text and "100 haplotypes, null" in text


def run_resumes_and_fails_loudly(binary):
    null = small_null()
    sweep = dataclasses.replace(VILLAGE, k=1)
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d) / "root"
        quiet(C.run, root, binary, 2, 1, 3, 2, [sweep, null])
        files = A.chunks(root, null)
        assert [x[:2] for x in files] == [(0, 2), (2, 3)] and len(C.stored_files(root, sweep)) == 1
        assert len(list((root / "raw" / null.name).iterdir())) == 2  # no part left
        with np.load(files[0][2]) as z:
            before = {k: z[k] for k in z.files}
        for st in C.STATS:
            hom, dac = before[f"{st}@default.hom"], before[f"{st}@default.dac"].astype(int)
            assert len(hom) == len(dac) > 0 and (0 <= hom).all()
            assert (hom <= np.minimum(dac, 100 - dac) // 2).all() and hom.max() > 0
        with np.load(C.stored_files(root, sweep)[0]) as z:
            assert not any(k.endswith(".hom") for k in z.files) and "uihs@h4.score" in z.files
        # The sweep's homozygotes, from the replicate simulated again.
        chunk = C.stored_files(root, sweep)[0]
        _, text = quiet(C.homs, root, 2, [sweep, null])
        assert "1 chunks to run" in text and text.rstrip().endswith("DONE"), text
        side = C.hom_path(chunk)
        assert sorted(p.name for p in chunk.parent.iterdir()) == [side.name, chunk.name]
        assert A.chunks(root, sweep) == [(0, 1, chunk)] and C.chunks(root, sweep) == [chunk]
        with np.load(chunk) as z:
            stored = {k: z[k] for k in z.files}
        for st in C.STATS:
            hom = C.default_hom(sweep, chunk, st)
            mac = C.minor_count({"dac": stored[f"{st}@default.dac"]}, 100)
            assert len(hom) == len(stored[f"{st}@default.pos"])
            assert (0 <= hom).all() and (hom <= mac // 2).all()
            # Phased iHS has no locus: its curves meet the ends of 59 kb.
            assert hom.max(initial=0) > 0 or st == "ihs" and not len(hom), st
        stamp = side.stat().st_mtime_ns
        _, text = quiet(C.homs, root, 2, [sweep, null])
        assert "0 chunks to run" in text and side.stat().st_mtime_ns == stamp
        side.unlink()
        np.savez(chunk, **stored | {"uihs@default.dac": stored["uihs@default.dac"] + 1})
        said = refused(C.homs, root, 2, [sweep])
        assert f"{sweep.name}, replicate 0" in said and "allele counts" in said and not side.exists(), said
        np.savez(chunk, **stored)
        manifest = (root / "manifest.json").read_bytes()
        assert len(json.loads(manifest)["scans"]) == 17  # the flock's too
        stamp = files[1][2].stat().st_mtime_ns
        files[0][2].rename(files[0][2].with_name("part-r00000-00002.npz"))  # half-written: not a chunk
        _, text = quiet(C.run, root, binary, 2, 1, 3, 2, [sweep, null])
        assert "1 chunks to run" in text and text.rstrip().endswith("DONE")
        assert files[1][2].stat().st_mtime_ns == stamp and (root / "manifest.json").read_bytes() == manifest
        with np.load(files[0][2]) as z:
            assert set(z.files) == set(before)
            assert all(np.array_equal(z[k], before[k], equal_nan=k.startswith("freq")) for k in z.files
                       if "seconds" not in k and k not in A.COSTS)
        assert "another chunk" in refused(C.run, root, binary, 2, 1, 3, 3, [null])
        # A replicate that fails leaves no chunk, is named, and ends the run in an error.
        bad = pathlib.Path(d) / "bad"
        bad.write_text("#!/bin/sh\necho broken scan >&2\nexit 3\n")
        bad.chmod(0o755)
        root = pathlib.Path(d) / "failed"
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            try:
                C.run(root, str(bad), 2, 0, 1, 1, [null])
            except SystemExit as e:
                assert f"{null.name} r00000-00001" in str(e), e
            else:
                raise AssertionError("a failed run passed")
        assert "FAILED" in out.getvalue() and "DONE" not in out.getvalue() and not A.chunks(root, null)


def rule_is_p3():
    def row(sweep, stat, diff, lo, setting="h2", form="scan", history="x"):
        return {"history": history, "n_hap": 100, "sweep": sweep, "stat": stat, "setting": setting,
                "form": form, "diff@0.25": diff, "diff_ci@0.25": [lo, 1.0]}

    def verdict(*rows, history="all", setting="h2"):
        return next(r for r in C.apply_rule(list(rows)) if (r["setting"], r["history"]) == (setting, history))

    def holds(*rows):
        return verdict(*rows)["holds"]

    # Every sweep counts, and the one of the largest gain is named.
    gain = row("complete", "uihs", 0.10, 0.01)
    assert holds(gain) and holds(row("arisen 12,000", "unsl", 0.2, 0.1))
    v = verdict(gain, row("from 1%", "unsl", 0.30, 0.2), row("to 50%", "uihs", 0.2, 0.1))
    assert v["at"] == "x, 100 haplotypes, from 1%, unsl" and (v["largest"], v["largest_ci"]) == (0.30, [0.2, 1.0])
    # The largest gain's interval may hold 0 while a smaller gain's does not.
    v = verdict(gain, row("to 50%", "uihs", 0.4, -0.1))
    assert v["gain"] and v["largest"] == 0.4 and "to 50%" in v["at"]
    assert not holds(row("to 50%", "uihs", 0.095, 0.01)) and not holds(row("to 50%", "uihs", 0.2, 0.0))
    assert not holds(row("to 50%", "uihs", 0.0, 0.0), row("to 50%", "ihs", 0.3, 0.2))  # phased
    assert not holds(row("to 50%", "uihs", 0.0, 0.0), row("to 50%", "uihs", 0.3, 0.2, form="screen"))
    assert not holds(gain, row("complete", "unsl", -0.055, -0.2))
    assert holds(gain, row("complete", "unsl", -0.05, -0.2), row("complete", "ihs", -0.5, -0.6))
    # Per history and over all of them, for every floor.
    rows = [gain, row("complete", "uihs", -0.2, -0.3, history="y"),
            row("complete", "uihs", 0.5, 0.4, setting="h4", history="y")]
    got = C.apply_rule(rows)
    assert [(r["setting"], r["history"]) for r in got] == [
        ("h2", "x"), ("h2", "y"), ("h2", "all"), ("h4", "y"), ("h4", "all")]
    assert [r["holds"] for r in got] == [True, False, False, True, True]
    assert got[2]["losses"] == ["y, 100 haplotypes, complete, uihs"]


def evaluation_writes_both_files():
    """The whole evaluation on synthetic scans of four cells."""
    cs = [c for c in C.cells() if c.history == "village" and not c.q and c.n_hap == 100]
    assert len(cs) == 4 and cs[-1].neutral
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        for i, c in enumerate(cs):
            def change(name, x, c=c):
                if "@h2" in name and not c.neutral:  # found with this floor only
                    x["score"] += (4 * (np.abs(x["pos"] - c.site) < c.reach / 4)).astype(np.float32)

            store(root, c, 0, 10, change, seed=i, loci=400)
            store(root, c, 10, 20, change, seed=i, loci=400)
        ev, text = quiet(C.evaluate, root, 3, 50, cs)
        assert json.loads((root / "eval.json").read_text()) == ev and (root / "eval.md").read_text() in text
        # 3 sweeps x 4 statistics x (the default, 3 floors twice, 2 forms of
        # the homozygotes).
        assert len(ev["power"]) == 3 * 4 * 9 and len(ev["loci"]) == 4 * 4 * 9
        by = {(r["cell"], r["stat"], r["form"], r["setting"]): r for r in ev["power"]}
        r, x = (by[cs[1].name, "uihs", f, "h2"] for f in ("scan", "screen"))
        assert r["diff@0.25"] > 0.5 and x["to_scan@0.25"] < -0.5, (r, x)
        assert math.isclose(x["diff@0.25"] - x["to_scan@0.25"], r["diff@0.25"])
        loci = {(r["cell"], r["stat"], r["form"], r["setting"]): r["loci"] for r in ev["loci"]}
        h4, h1 = (loci[cs[1].name, "uihs", "screen", x] for x in ("h4", "h1"))
        assert h4 < h1 < loci[cs[1].name, "uihs", "scan", "default"]
        for c in cs[:-1]:
            for st in C.STATS:
                default, p3, pairs_, classes = (loci[(c.name, st) + k] for k in (
                    ("scan", "default"), ("screen", "h2"), ("pairs", "h2"), ("classes", "default")))
                assert p3 < pairs_ < default == classes, (c.name, st, p3, pairs_, default, classes)
                for k in C.HOM_FORMS:
                    y = by[(c.name, st) + k]
                    for other, key in ((("scan", "default"), "diff"), (("scan", "h2"), "to_scan"),
                                       (("screen", "h2"), "to_screen")):
                        want = y["power@0.25"] - by[(c.name, st) + other]["power@0.25"]
                        assert math.isclose(y[f"{key}@0.25"], want, abs_tol=1e-12), (k, key, y)
                    assert y["copies"] == C.copies("default", 100)
        assert cs[-1].name in {k[0] for k in loci} and all(
            (cs[-1].name, st) + k in loci for st in C.STATS for k in C.HOM_FORMS)
        assert ev["forms"] == {"pairs": 2, "hom_groups": [[0, 1], [1, 2], [2, 3], [3, 4], [4, None]], "split": 2}
        for name in ("pairs (h < 2 with >= 2 homozygotes dropped)", "classes (0, 1, 2, 3, 4+ homozygotes apart)"):
            for against in ("default", "--maf >= 20 copies (h2)", "screen >= 20 copies (h2)"):
                assert f"| {name} - {against} |" in text, (name, against)
        null = ev["homozygotes"][0]["stats"]["uihs"]
        assert [r["loci"] > 0 for r in null["observed"]["classes"]] == [True] * len(C.OBSERVED)
        assert sum(r["loci"] for r in null["observed"]["classes"]) == null["scored"]
        under, above = null["observed_under"], null["observed_from"]
        assert under["loci"] + above["loci"] == null["scored"] and under["loci"] and above["loci"]
        for sub in (under, above):
            assert sum(r["loci"] for r in sub["classes"]) == sub["loci"]
            assert "floor" not in sub and all("ratio" in r for r in sub["classes"])
        assert ([a["loci"] + b["loci"] for a, b in zip(under["classes"], above["classes"])]
                == [r["loci"] for r in null["observed"]["classes"]])
        assert ev["homozygotes"][0]["split"] == {"h": 2, "copies": C.copies(C.P3_SETTING, 100)}
        assert "| null | statistic | loci | class | loci | share | 99.99% | \\|z\\| >= 4 | ratio |\n" in text
        assert "| h < 2 |" in text and "| h >= 2 |" in text
        h2 = next(r for r in ev["rule"] if (r["setting"], r["history"]) == ("h2", "all"))
        assert h2["holds"] and h2["largest"] > 0.5 and h2["at"].startswith("village, "), h2
        assert not any(k.startswith("fpr@") for r in ev["power"] for k in r) and "FPR |" not in text
        assert f"| h2 | all | {h2['largest']:+.2f} " in text
        assert "| >= 20 copies (h2), screen - --maf |" in text
        assert "| observed | 2 |" in text and "| observed | 5-7 |" in text
        side = C.hom_path(A.chunks(root, cs[0])[0][2])
        side.rename(root / "aside")
        said = refused(C.evaluate, root, 3, 50, cs)
        assert str(side) in said and "run homs" in said, said
        (root / "aside").rename(side)
        # A missing chunk is an error, not a smaller sample.
        A.chunks(root, cs[0])[0][2].unlink()
        assert "lacks replicates" in refused(C.read_cell, root, cs[0], "uihs")


# --- real data and homozygotes ----------------------------------------------------


def vcf_text(rows, samples: int) -> str:
    """A VCF of (chromosome, position, genotype fields) rows."""
    head = ("##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n##contig=<ID=2,length=1000000>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(f"s{i}" for i in range(samples)) + "\n")
    return head + "".join(f"{c}\t{p}\t.\tA\tT\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for c, p, g in rows)


def write_scan(prefix: pathlib.Path, st: str, loci, windows) -> None:
    """The .norm file of loci (position, derived copies of 98, norm), each on
    its chromosome of CHROMS, and its window file of (start, perc) on
    chromosome 1."""
    norm = prefix.parent / f"{prefix.name}.{st}.out.100bins.norm"
    norm.write_text(f"chr\tid\tpos\tfreq\tnorm_{st}\tcrit\n"
                    + "".join(f"{CHROMS.get(p, 1)}\t.\t{p}\t{c / 98:.6f}\t{z}\t0\n" for p, c, z in loci))
    norm.with_name(norm.name + ".100kb.windows").write_text(
        "chr\tstart\tfrac_extreme\tperc\n" + "".join(f"1\t{s}\t0.5\t{p}\n" for s, p in windows))


# The default's 10 loci: |z| >= 2 at five, >= 3 at three, >= 4 at two. Minor
# copies 5, 13, 13 (85 derived), 14, 19, 20, 27, 28, 49 and 14 (84 derived):
# 3 under 14, 6 under 20, 8 under 28. An eleventh has no norm and counts in
# none of these.
BASE_LOCI = tuple(zip(range(1, 12), (5, 13, 85, 14, 19, 20, 27, 28, 49, 84, 30),
                      (0.5, -2.0, 2.5, -3.0, 4.0, -5.0, 1.0, 1.5, -0.1, 0.0, "nan")))
# Four of its loci, ranked 1, 3, 2, 4 where the default's ranks are 1, 2, 3, 4
# (Spearman 1 - 6 x 2 / (4 x 15) = 0.8), and one the default lacks.
RUN_LOCI = ((6, 20, -3.0), (4, 14, 1.0), (2, 13, 0.0), (5, 19, 2.0), (99, 30, 9.0))
# Four windows in the default's top 1%: one stays there, one falls to the top
# 5%, one below it and one is gone from the setting's windows.
BASE_WINDOWS = ((1, 1), (100_001, 1), (200_001, 1), (300_001, 1), (400_001, 5), (500_001, 100))
RUN_WINDOWS = ((1, 1), (100_001, 5), (200_001, 100), (400_001, 1), (500_001, 1))
# The chromosome of a position, 1 if absent. Scored loci on chromosomes 1 and
# 2: 7 and 3 of the default's, 3 and 2 of the run's. Chromosome 3 has only the
# locus without a norm.
CHROMS = {6: 2, 7: 2, 8: 2, 99: 2, 11: 3}


def real_reports_tails_ranks_and_windows():
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf, out = d / "panel.vcf", d / "out"
        vcf.write_text(vcf_text([], 49))
        out.mkdir()
        for s in C.SETTINGS:
            for st in ("ihs", "nsl"):
                loci, windows = (BASE_LOCI, BASE_WINDOWS) if s == "default" else (RUN_LOCI, RUN_WINDOWS)
                write_scan(out / f"p-{s}", st, loci, windows)
        said = io.StringIO()
        least, C.MIN_CHROM_LOCI = C.MIN_CHROM_LOCI, 3
        try:
            with contextlib.redirect_stdout(said):
                C.real(out, str(d / "no-such-binary"), 2, {"p": vcf})  # every run is on disk
        finally:
            C.MIN_CHROM_LOCI = least
        doc = json.loads((out / "real.json").read_text())
        md = (out / "real.md").read_text()
    panel = doc["panels"]["p"]
    assert panel["haplotypes"] == 98 and doc["normal"] == {"2": 0.0455, "3": 0.0027, "4": 0.0000633}
    assert {s: x["copies"] for s, x in panel["settings"].items()} == {"default": 5, "h1": 14, "h2": 20, "h4": 28}
    for st in ("ihs", "nsl"):
        base, h2 = (panel["settings"][s]["stats"][st] for s in ("default", "h2"))
        assert base["loci"] == 10 and base["tail"] == {"2": 0.5, "3": 0.3, "4": 0.2}, base
        assert base["below"] == {"h1": 3, "h2": 6, "h4": 8}
        assert math.isclose(base["spearman"], 1) and base["top"] == {"n": 4, "in1": 4, "in5": 4}
        assert h2["loci"] == 5 and h2["tail"] == {"2": 0.6, "3": 0.4, "4": 0.2} and "below" not in h2
        assert math.isclose(h2["spearman"], 0.8) and h2["top"] == {"n": 4, "in1": 1, "in5": 2}, h2
        assert base["chromosomes"] == {"of": 2, "enough": 2}, base
        assert h2["chromosomes"] == {"of": 2, "enough": 1}, h2
    assert "## p, 98 haplotypes" in md and md in said.getvalue()
    assert "| normal | - | - | - | - | 0.0455 | 0.0027 | 6.33e-05 | - | - | - | - |" in md
    assert "| in 5% | chr >= 3 |\n" + "|---" * 12 + "|\n" in md, md
    assert "| h2 | 20 | iHS | 5 | 6 | 0.6000 | 0.4000 | 0.2000 | 0.800 | 1/4 | 2/4 | 1/2 |" in md, md
    assert "| default | 5 | nSL | 10 | - | 0.5000 | 0.3000 | 0.2000 | 1.000 | 4/4 | 4/4 | 2/2 |" in md


def dense_vcf(n_hap: int) -> bytes:
    """2 Mb with loci at every count, and bins large enough to normalise."""
    import msprime

    ts = msprime.sim_ancestry(n_hap // 2, population_size=1e4, sequence_length=2e6,
                              recombination_rate=1e-8, random_seed=3)
    return R.vcf_bytes(msprime.sim_mutations(ts, rate=2e-8, random_seed=4, model=msprime.BinaryMutationModel()))


def real_runs_houki_and_resumes(binary):
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf, out = d / "panel.vcf", d / "out"
        vcf.write_bytes(dense_vcf(100))
        quiet(C.real, out, binary, 2, {"p": vcf})
        doc = json.loads((out / "real.json").read_text())["panels"]["p"]
        for s, x in doc["settings"].items():
            settings = json.loads((out / f"p-{s}.settings.json").read_text())
            assert x["copies"] == C.copies(s, 100) and settings, s
            for st in ("ihs", "nsl"):
                norm = C.T.read(out / f"p-{s}.{st}.out.100bins.norm", columns=("freq",))["freq"]
                mac = np.minimum(norm, 1 - norm) * 100
                assert round(mac.min()) >= x["copies"] and x["stats"][st]["loci"] == len(norm) > 0, (s, st)
        stamps = {p.name: p.stat().st_mtime_ns for p in out.glob("p-*")}
        (out / "p-h4.nsl.out.100bins.norm.100kb.windows").unlink()
        quiet(C.real, out, binary, 2, {"p": vcf})
        again = {p.name: p.stat().st_mtime_ns for p in out.glob("p-*")}
        assert again.keys() == stamps.keys()
        assert {n.split(".")[0] for n in stamps if again[n] != stamps[n]} == {"p-h4"}


def pairs(hom: int, het: int, n: int = 20, sep: str = "|") -> list[str]:
    """n genotypes: `hom` of 1|1, `het` heterozygotes, the rest 0|0."""
    return [f"1{sep}1"] * hom + [f"1{sep}0", f"0{sep}1"] * (het // 2) + [f"1{sep}0"] * (het % 2) + [
        f"0{sep}0"] * (n - hom - het)


def homozygotes_of_a_vcf():
    # 20 individuals. Minor copies and minor homozygotes per row.
    rows = [("1", 10, pairs(0, 5)),            # 5, 0
            ("1", 20, pairs(1, 4, sep="/")),   # 6, 1: unphased
            ("1", 30, pairs(2, 1)),            # 5, 2
            ("1", 40, pairs(3, 1)),            # 7, 3
            ("1", 50, pairs(16, 0)[::-1]),     # 32 of allele 1: allele 0 is rare, 8 copies, 4
            ("1", 60, pairs(0, 10)),           # 10, 0
            ("1", 70, pairs(5, 2)),            # 12, 5
            ("1", 80, pairs(8, 4)),            # tie, 20 and 20: 8
            ("1", 90, pairs(2, 0)),            # 4: under every class
            ("1", 100, pairs(0, 0)),           # monomorphic
            ("1", 110, ["./."] + pairs(3, 0, 19)),   # missing: skipped
            ("1", 120, ["2|0"] + pairs(3, 0, 19)),   # a third allele: skipped
            ("1", 130, ["1"] + pairs(3, 0, 19)),     # haploid: skipped
            ("1", 140, pairs(3, 0)),           # a duplicated position: all three dropped
            ("1", 140, pairs(3, 0)),
            ("1", 140, pairs(3, 0)),
            ("2", 10, pairs(7, 0))]            # 14, 7
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        vcf = d / "tiny.vcf"
        vcf.write_text(vcf_text(rows, 20))
        said, batch = io.StringIO(), C.BATCH
        C.BATCH = 3  # rows cross the batches
        try:
            with contextlib.redirect_stdout(said):
                C.main(["homozygotes", str(d / "out"), str(vcf)])
        finally:
            C.BATCH = batch
        doc = json.loads((d / "out" / "homozygotes.json").read_text())
        md = (d / "out" / "homozygotes.md").read_text()
        subprocess.run(["bcftools", "view", "-Oz", "-o", str(d / "tiny.vcf.gz"), str(vcf)], check=True)
        other = []
        for path in (vcf, d / "tiny.vcf.gz", d / "tiny.vcf.gz"):
            quiet(C.homozygotes, d / "two", path, "2")
            other.append(json.loads((d / "two" / "homozygotes.json").read_text()))
            if path.suffix == ".gz":
                subprocess.run(["bcftools", "index", "-f", str(path)], check=True)  # the last one seeks
        assert "no rows" in refused(C.homozygotes, d / "none", vcf, "3")
    assert (doc["chrom"], doc["haplotypes"], doc["rows"], doc["loci"]) == ("1", 40, 16, 10), doc
    assert (doc["bad_genotype"], doc["duplicate"]) == (3, 3)
    by = {r["class"]: r for r in doc["classes"]}
    assert list(by) == ["5-9", "10-14", "15-19", "20-29", "30-49", "50+"]
    # 0, 1, 2, 3, 4: the percentiles lie 0.4 and 3.6 places up.
    want = {"5-9": (5, 0.4, 2, 3.6, 25 / 80), "10-14": (2, 0.5, 2.5, 4.5, 100 / 80),
            "20-29": (1, 8, 8, 8, 400 / 80)}
    for name, r in by.items():
        got = tuple(r[k] for k in ("loci", "p10", "median", "p90", "expected"))
        if name in want:
            assert all(math.isclose(a, b) for a, b in zip(got, want[name])), (name, got)
        else:
            assert got[:4] == (0, None, None, None), (name, got)
    assert "| 5-9 | 5 | 0.4 | 2 | 3.6 | 0.31 |" in md and "| 15-19 | 0 | - | - | - | 2.81 |" in md, md
    assert md in said.getvalue()
    for doc in other:
        assert (doc["chrom"], doc["loci"], doc["classes"][1]["median"]) == ("2", 1, 7), doc


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target" / "release" / "houki")
    plain = [classes_quantiles_and_floor, floor_needs_every_higher_class, axes_class_a_locus,
             floors_convert_to_counts_and_frequencies, agreement_compares_panel_sizes,
             summary_counts_ratios_and_agreement, missing_z_counts_nowhere, stored_writes_both_files,
             grid_names_the_cells_of_any_root, root_without_cells_is_refused, stored_null_is_table_69,
             cells_and_floors_are_the_plans, equal_floor_is_not_scanned_twice,
             screen_drops_loci_and_refits_the_bins, groups_split_the_bins, homozygotes_are_counted_by_individual, check_finds_a_difference,
             cost_projects_both_kinds_of_cell, rule_is_p3, evaluation_writes_both_files,
             real_reports_tails_ranks_and_windows, homozygotes_of_a_vcf]
    real = [flags_keep_the_counts_they_name, run_resumes_and_fails_loudly, real_runs_houki_and_resumes]
    for t in plain:
        t()
    for t in real:
        t(binary)
    print(f"OK: {len(plain) + len(real)} tests of minor_count.py passed")


if __name__ == "__main__":
    main()
