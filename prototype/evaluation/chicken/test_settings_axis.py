#!/usr/bin/env python3
"""Self-test of prototype/evaluation/chicken/settings_axis.py. Runs in
`make check` against target/release/houki, under a minute.

    python3 -I prototype/evaluation/chicken/test_settings_axis.py [BINARY]
"""

import contextlib
import dataclasses
import functools
import io
import json
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "prototype"))

from evaluation.chicken import settings_axis as A  # noqa: E402  (first: it sets the thread counts)

import numpy as np  # noqa: E402

from evaluation import metrics as M  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation.chicken import e27 as E  # noqa: E402

VILLAGE = E.chicken(11, 3_000, 100)
LINE = E.line(11, 1_000, 50, 0.2, 100, nested=True, start_freq=E.LINE_F0, drift=True)


def quiet(f, *args, **kw):
    """f's result and what it printed."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        got = f(*args, **kw)
    return got, out.getvalue()


def refused(f, *args, **kw) -> str:
    """The message f stops with."""
    try:
        quiet(f, *args, **kw)
    except SystemExit as e:
        return str(e)
    raise AssertionError(f"{f.__name__} accepted {args}")


# --- the design ----------------------------------------------------------------


def cells_are_the_stored_grids():
    cs = A.cells()
    assert len(cs) == len({c.name for c in cs}) == 19 and all(E.fits(c) for c in cs)
    assert {c.n_hap for c in cs} == {98, 100}
    # The names, and so the seeds, of e27's cells: all but the lines at s 0.5.
    known = {c.name for c in E.line_cells() + E.ixworth_cells() + E.village_cells()}
    new = [c for c in cs if c.name not in known]
    assert [(c.history, round(c.s, 9)) for c in new] == [("line", 0.5)] * 4, [c.name for c in new]
    # Every sweep's null is a cell, and each history has one.
    nulls = {c.name for c in cs if c.neutral}
    assert {c.null().name for c in cs} == nulls and len(nulls) == 6
    assert len({A.history(c) for c in cs}) == 6
    assert len({(A.history(c), A.sweep_label(c)) for c in cs}) == 19


def long_reach_needs_a_long_region():
    for c in A.cells():
        long = {"reach4mb", "both"} <= set(A.cell_settings(c))
        assert long == (c.history == "ixworth" or (c.history == "line" and c.r_mu == 11)), c.name
        # Without room, the loci cut at 1 Mb are counted, where some can be.
        uncapped = {n for n in A.scans(c) if n.endswith("@uncapped")}
        want = {f"{st}@uncapped" for st in ("ihs", "ihh12", "xpehh", "rsb")}
        assert uncapped == (want if (c.history, c.r_mu) == ("line", 52) else set()), c.name
    # The line's zone keeps the room at the headline width, not at one reach.
    assert A.has_room(LINE) and A.has_room(LINE, 0.5) and not A.has_room(LINE, 1)
    flock = E.ixworth(11, "breed", 0.2)
    assert A.has_room(flock, 1)


def skipped_scans_are_listed():
    got = {st: {s: A.source(st, s) for s in A.SETTINGS if A.source(st, s) != s} for st in A.STATS}
    maf = {"maf0p1": "default", "maf0p02": "default", "recommended": "default"}
    assert got == {
        "ihs": {"recommended": "cutoff0p1"},
        "nsl": {"reach4mb": "default", "both": "gap0", "cutoff0p1": "default", "cutoff0p02": "default"},
        "ihh12": {"recommended": "default"},
        "xpehh": maf, "rsb": maf,
        "xpnsl": {"reach4mb": "default", "both": "gap0"} | maf}, got
    # iHH12 under --recommended is a score of its own on the default's scan.
    assert A.same_as("ihh12", "recommended") is None and A.same_as("ihs", "recommended") == "cutoff0p1"
    assert len(A.scans(LINE)) == 37 and len(A.scans(VILLAGE)) == 6 + 5 + 6


# --- real scans ----------------------------------------------------------------


# At 40 the curves of XP-EHH pass 1 Mb too; at 70 iHS keeps more loci.
SIZES = (40, 70)


@functools.cache
def long_haplotypes(size):
    """A replicate in a line's shape, 9.5 Mb with two gaps over 200 kb,
    simulated in a second. The panel's population has `size` individuals, so
    many curves pass 1 Mb, but not in the first 2.5 Mb, which recombine ten
    times as much."""
    import msprime

    dem = msprime.Demography()
    dem.add_population(name="A", initial_size=size)
    dem.add_population(name="B", initial_size=4_000)
    dem.add_population(name="C", initial_size=4_000)
    dem.add_population_split(time=size + 10, derived=["A", "C"], ancestral="B")
    rate = msprime.RateMap(position=[0, 2_500_000, LINE.length], rate=[10 * LINE.r, LINE.r])
    ts = msprime.sim_ancestry(
        samples=[msprime.SampleSet(n // 2, population=p) for p, n in (("A", LINE.n_hap), ("B", 100), ("C", 100))],
        demography=dem, recombination_rate=rate, random_seed=5)
    ts = msprime.sim_mutations(ts, rate=2e-8, random_seed=6, model=msprime.BinaryMutationModel())
    gaps = [(LINE.site - 2_000_000, LINE.site - 1_750_000), (LINE.site + 1_300_000, LINE.site + 1_550_000)]
    return ts.delete_intervals(gaps, simplify=False).delete_sites([])


def scan(binary, c, ts, names):
    """{name: arrays} of the given <stat>@<setting>, by the run's own path."""
    todo = {n: A.flags(n.partition("@")[2]) for n in names}
    return E.scan_replicate(binary, c, ts, {}, 0.0, tuple(todo), todo)


def equal(x, y) -> bool:
    return all(np.array_equal(x[k], y[k]) for k in ("pos", "dac", "score"))


def scans_of_every_setting(binary, ts) -> dict:
    """{<stat>@<setting>: arrays} of all pairs, skipped scans too. houki
    takes an option only with a statistic that reads it, so each setting is
    one run of all statistics, written to files."""
    got = {}
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        names = [f"{g}{i}" for g, n in (("A", LINE.n_hap // 2), ("B", 50), ("C", 50)) for i in range(n)]
        (d / "x.vcf").write_bytes(R.vcf_bytes(ts, names))
        for g in "AB":
            (d / g).write_text("".join(f"{x}\n" for x in names if x[0] == g))
        for s in A.SETTINGS:
            subprocess.run([binary, *(f"--{st}" for st in A.STATS), "--pop", d / "A", "--ref-pop", d / "B",
                            *A.flags(s), d / "x.vcf", "--threads", "4", "--no-norm", "--out", d / s],
                           check=True, capture_output=True)
            for st in A.STATS:
                freq, out = "p1" if R.is_xp_stat(st) else "freq", d / f"{s}.{st}.out"
                x = R.parse(out.read_text() if out.exists() else "", ["pos", freq, st])
                got[f"{st}@{s}"] = {"pos": x["pos"], "dac": np.rint(x[freq] * LINE.n_hap), "score": x[st]}
    return got


def skipped_scans_equal_their_source(binary):
    """Both scans of every pair that `source` calls equal. Settings that are
    scanned apart differ on one of the replicates, so the equalities are not
    those of data no option acts on."""
    own = list(A.scans(LINE))
    panels = [scans_of_every_setting(binary, long_haplotypes(size)) for size in SIZES]
    for name in panels[0]:
        st, _, s = name.partition("@")
        src = A.source(st, s)
        assert (src == s) == (name in own), name
        for got in panels:
            assert equal(got[name], got[f"{st}@{src}"]), (name, src)
        for other in A.SETTINGS:
            if A.source(st, other) != src:
                assert not all(equal(got[name], got[f"{st}@{other}"]) for got in panels), (name, other)
    # The run's own scans, one statistic at a time, are those of the files,
    # and its default is e27's scan.
    got, ts = panels[1], long_haplotypes(SIZES[1])
    some = [n for n in own if n.endswith(("@default", "@both", "@recommended"))]
    alone = scan(binary, LINE, ts, some)
    assert all(equal(alone[n], got[n]) for n in some)
    plain = E.scan_replicate(binary, LINE, ts, {}, 0.0, A.STATS)
    assert all(equal(plain[st], got[f"{st}@default"]) and len(plain[st]["pos"]) for st in A.STATS)


def settings_change_what_they_name(binary):
    """houki's own record of each scan: against the default's, only the
    setting's options differ, and for a skipped scan none."""
    import msprime

    ts = msprime.sim_mutations(msprime.sim_ancestry(10, sequence_length=1e5, recombination_rate=1e-8,
                                                    population_size=1e4, random_seed=1), rate=1e-8, random_seed=1)
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "x.vcf").write_bytes(R.vcf_bytes(ts))
        (d / "A").write_text("".join(f"tsk_{i}\n" for i in range(5)))
        (d / "B").write_text("".join(f"tsk_{i}\n" for i in range(5, 10)))
        record = {}
        for s in A.SCANS:
            subprocess.run([binary, *(f"--{st}" for st in A.STATS), "--pop", d / "A", "--ref-pop", d / "B",
                            *A.flags(s), d / "x.vcf", "--threads", "1", "--out", d / s],
                           check=True, capture_output=True)
            record[s] = json.loads((d / f"{s}.settings.json").read_text())["statistics"]
        for st in A.STATS:
            base = record["default"][st]["scan"]
            for s in A.SCANS:
                scan_ = record[s][st]["scan"]
                got = {k.replace("_", "-"): v for k, v in scan_.items() if v != base[k]}
                assert got == A.scan_options(st, s), (st, s, got)
                density = record[s][st]["norm"].get("density_norm", False)
                assert bool(density) == A.transformed(st, s), (st, s, density)


def short_region_cuts_no_curve(binary):
    """No limit equals the default where the region is under 1 Mb long, and
    not on the long replicate."""
    c = E.Cell(ne=2_000, theta=0.0008, r_mu=1, two_ns=200, k=10, n_hap=60, neutral=True)
    c = dataclasses.replace(c, k=c.k * 900_000 / c.length)
    assert 800_000 < c.length <= A.DEFAULT_REACH
    ts = E.simulate(c, 0)
    for st in ("ihs", "ihh12"):
        assert A.source(st, A.UNCAPPED, c) == "default" and A.source(st, A.UNCAPPED, LINE) == A.UNCAPPED
        got = scan(binary, c, ts, [f"{st}@default", f"{st}@uncapped"])
        assert len(got[f"{st}@default"]["pos"]) > 100 and equal(got[f"{st}@default"], got[f"{st}@uncapped"])
    stats = ("ihs", "ihh12", "xpehh", "rsb")
    cut, lost = dict.fromkeys(stats, 0), dict.fromkeys(stats, 0)
    for size in SIZES:
        got = scan(binary, LINE, long_haplotypes(size),
                   [f"{st}@{s}" for st in stats for s in ("default", "uncapped", "gap0")])
        for st in stats:
            default, uncapped, gap0 = (got[f"{st}@{s}"] | {"offsets": np.array([0, len(got[f"{st}@{s}"]["pos"])])}
                                       for s in ("default", "uncapped", "gap0"))
            cut[st] += A.cut_at_reach(LINE, default, uncapped)[-1, 0]
            lost[st] += A.lost_to_gap(LINE, default, gap0)[-1, 0]
            # Without the gap rule every locus of the default is written as it was.
            found, score = A.matched(default, gap0)
            assert found.all() and np.array_equal(score, default["score"])
    assert all(cut.values()) and all(lost.values()), (cut, lost)


def density_scores_are_houkis(binary):
    """iHH12 under --recommended normalises as houki --density-norm."""
    ts = long_haplotypes(SIZES[1])
    d = scan(binary, LINE, ts, ["ihh12@default"])["ihh12@default"]
    d["offsets"] = np.array([0, len(d["pos"])])
    s = A.summarise(LINE, "ihh12", d, by_density=True)
    mean, sd = A.bins_of(s, np.ones((1, 1)))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        (tmp / "x.vcf").write_bytes(R.vcf_bytes(ts))
        (tmp / "A").write_text("".join(f"tsk_{i}\n" for i in range(LINE.n_hap // 2)))
        subprocess.run([binary, "--ihh12", "--recommended", "--pop", tmp / "A", tmp / "x.vcf", "--threads",
                        "1", "--out", tmp / "o"], check=True, capture_output=True)
        z = np.genfromtxt(tmp / "o.ihh12.out.density.norm", names=True)
    near = np.abs(z["pos"] - (LINE.site + 1)) <= LINE.reach
    got = A.region_scores("ihh12", s, 2, mean, sd)[0, 0]
    assert abs(got - z["norm_ihh12"][near].max()) < 1e-3, (got, z["norm_ihh12"][near].max())


# --- scores and intervals ------------------------------------------------------


def synthetic(c, st, n_rep, seed, shift=0.0, share=1.0, loci=300, empty=()):
    """Random loci over the region; `share` of the replicates raised by
    `shift` within a quarter of a reach of the site."""
    rng = np.random.default_rng(seed)
    per = [0 if i in empty else int(rng.integers(loci // 2, loci)) for i in range(n_rep)]
    off = np.concatenate([[0], np.cumsum(per)])
    # (dense about the site, so that a replicate has loci in every zone)
    u = rng.uniform(-1, 1, off[-1])
    pos = np.rint(c.site + 1 + np.sign(u) * np.abs(u) ** 2 * (c.length / 2 - 1)).astype(np.int32)
    rep = np.repeat(np.arange(n_rep), per)
    dac = rng.integers(5, c.n_hap - 4, off[-1]).astype(np.uint16)
    # Means and spreads that differ by frequency, as the raw statistics' do.
    score = dac / 50 + (1 + dac / 100) * rng.standard_normal(off[-1])
    near = np.abs(pos - (c.site + 1)) <= c.reach / 4
    score += shift * near * (rep < share * n_rep)
    order = np.lexsort((pos, rep))
    return {"offsets": off, "pos": pos[order], "dac": dac[order], "score": score[order].astype(np.float32)}


def power_is_e27s():
    """Scores, threshold and power from the summaries equal e27.power_row's."""
    for st in ("ihs", "xpehh", "ihh12"):
        null = synthetic(LINE, st, 150, 1, empty=(3, 4))
        sweep = synthetic(LINE, st, 60, 2, shift=2.5, share=0.6, empty=(7,))
        near = {"sites_near": np.ones(1)}
        want = E.power_row(LINE, st, {st: null} | near, {st: sweep} | near)
        a, b = A.summarise(LINE, st, null), A.summarise(LINE, st, sweep)
        # In two pieces, as from two chunks.
        cut = null["offsets"][70]
        halves = [{"offsets": null["offsets"][:71]} | {k: null[k][:cut] for k in ("pos", "dac", "score")},
                  {"offsets": null["offsets"][70:] - cut} | {k: null[k][cut:] for k in ("pos", "dac", "score")}]
        joined = A.Summary.join([A.summarise(LINE, st, h) for h in halves])
        assert all(np.allclose(getattr(a, f), getattr(joined, f)) for f in ("n", "s1", "s2", "hi", "lo", "loci"))
        for i, m in enumerate(E.REACH_MULTS):
            hit, thr = A.hits(st, a, b, i)
            assert abs(thr - want[f"thr@{m:g}"]) < 1e-9 and hit.mean() == want[f"power@{m:g}"], (st, m)
        assert 0.2 < want["power@0.25"] < 1, want


def bootstrap_refits_the_null():
    """A round's power is the plain power on the drawn replicates, with the
    bins and the threshold of the drawn null."""
    null, sweep = synthetic(LINE, "ihs", 80, 3), synthetic(LINE, "ihs", 40, 4, shift=2.5, share=0.6)

    def take(d, idx):
        cut = [slice(d["offsets"][i], d["offsets"][i + 1]) for i in idx]
        return {"offsets": np.concatenate([[0], np.cumsum([s.stop - s.start for s in cut])])} | {
            k: np.concatenate([d[k][s] for s in cut]) for k in ("pos", "dac", "score")}

    a, b = A.summarise(LINE, "ihs", null), A.summarise(LINE, "ihs", sweep)
    i, j = A.draws(LINE.null(), 80, 60), A.draws(LINE, 40, 60)
    got = A.boot_power("ihs", a, b, 0, i, j)
    assert len(got) == 60 > A.BOOT_BATCH and got.std() > 0
    for r in (0, 1, 59):
        hit, _ = A.hits("ihs", A.summarise(LINE, "ihs", take(null, i[r])),
                        A.summarise(LINE, "ihs", take(sweep, j[r])), 0)
        assert got[r] == hit.mean(), r
    assert np.array_equal(i, A.draws(LINE.null(), 80, 60)) and not np.array_equal(i[:, :40], j)


def rows_for(null_sums, sweep_sums, boots=200, freq=None, c=LINE):
    n = len(sweep_sums["default"].n)
    freq = np.full(n, np.nan) if freq is None else freq
    return {r["setting"]: r for r in A.power_rows("ihs", c.null(), null_sums, c, sweep_sums, freq, boots)}


def differences_are_paired():
    null = {s: A.summarise(LINE, "ihs", synthetic(LINE, "ihs", 200, 5)) for s in ("default", "gap0", "cutoff0p1")}
    same = A.summarise(LINE, "ihs", synthetic(LINE, "ihs", 100, 6, shift=3, share=0.4))
    more = A.summarise(LINE, "ihs", synthetic(LINE, "ihs", 100, 6, shift=3, share=0.8))
    freq = np.where(np.arange(100) < 50, 1.0, 0.7)
    rows = rows_for(null, {"default": same, "gap0": same, "cutoff0p1": more}, freq=freq)
    for m in ("0.25", "0.5", "1"):
        assert rows["gap0"][f"diff@{m}"] == 0 and rows["gap0"][f"diff_ci@{m}"] == [0, 0]
    d = rows["cutoff0p1"]
    assert d["diff@0.25"] > 0.2 and d["diff_ci@0.25"][0] > 0, d
    assert d["diff_ci@0.25"][0] < d["diff@0.25"] < d["diff_ci@0.25"][1]
    # The gain lies in the replicates 40-79.
    out = d["by_outcome"]
    assert out["fixed"]["n"] == out["segregating"]["n"] == 50
    assert out["segregating"]["diff"] > out["fixed"]["diff"]
    # The 4 Mb settings have no score where the zone lacks the room.
    long = rows_for(null | {"reach4mb": null["default"]}, {"default": same, "reach4mb": more}, 20)["reach4mb"]
    assert "power@0.5" in long and "power@1" not in long and "diff_ci@1" not in long


def no_locus_is_no_power():
    none = {"offsets": np.zeros(31, dtype=np.int64), "pos": np.empty(0, np.int32),
            "dac": np.empty(0, np.uint16), "score": np.empty(0, np.float32)}
    some = synthetic(LINE, "ihs", 30, 8, shift=2)
    for st, dens in (("ihs", False), ("ihh12", True), ("xpehh", False)):
        e, s = A.summarise(LINE, st, none, dens), A.summarise(LINE, st, some, dens)
        for null, sweep in ((e, e), (e, s), (s, e)):
            hit, thr = A.hits(st, null, sweep, 0)
            assert not hit.any() and np.isfinite(thr)
            i = A.draws(LINE, 30, 60)
            assert not A.boot_power(st, null, sweep, 0, i, i).any()
    assert (A.lost_to_gap(LINE, none, some) == A.by_replicate(A.zones(LINE, some), some)).all()
    assert not A.lost_to_gap(LINE, some, none).any()
    rows = rows_for({"default": A.summarise(LINE, "ihs", none)}, {"default": A.summarise(LINE, "ihs", none)}, 20)
    assert rows["default"]["power@0.25"] == 0 and rows["default"]["diff_ci@0.25"] == [0, 0]


def loci_are_counted_by_position():
    s = LINE.site + 1
    q, h = int(LINE.reach / 4), int(LINE.reach)

    def table(*reps):
        return {"offsets": np.concatenate([[0], np.cumsum([len(r) for r in reps])]),
                "pos": np.array([p for r in reps for p, _ in r], np.int32),
                "score": np.array([x for r in reps for _, x in r], np.float32)}

    # The same position in two replicates is two loci.
    default = table([(s - h - 5, 1), (s, 1), (s + q - 5, 2)], [(s + 10, 3)])
    free = table([(s - h - 5, 1), (s, 1), (s + 10, 9), (s + q - 5, 2), (s + h - 5, 4)],
                 [(s + 10, 3), (s + h + 5, 1)])
    assert A.lost_to_gap(LINE, default, free).tolist() == [[1, 0], [1, 0], [2, 0]]
    # Another score, or no locus at all with the longer reach: cut.
    longer = table([(s - h - 5, 7), (s, 1.5)], [(s + 10, 3)])
    assert A.cut_at_reach(LINE, default, longer).tolist() == [[2, 0]] * 3


def rule_reads_gains_across_histories():
    def row(history, setting, diff, lo, hi, power=0.5, sweep="a"):
        return {"stat": "ihs", "cell": history + sweep, "history": history, "setting": setting,
                "power@0.25": power, "diff@0.25": diff, "diff_ci@0.25": [lo, hi]}

    def verdict(*rows):
        base = [row(r["history"], "default", 0, 0, 0, r["power@0.25"], r["cell"][-1]) for r in rows]
        return A.apply_rule(base + list(rows))[0]

    gain, none = row("x", "gap0", 0.10, 0.01, 0.2), row("y", "gap0", 0.0, 0, 0)
    v = verdict(gain, none)
    assert v["better"] == ["x"] and v["absent"] == ["y"] and v["no_room"] == [] and v["moves"] is True
    assert verdict(gain, row("y", "gap0", -0.2, -0.3, -0.1))["reversed"] == ["y"]
    assert verdict(gain, row("y", "gap0", 0.3, 0.2, 0.4))["moves"] is False
    # Below 0.10, or an interval with 0: no gain. One history: nothing to move to.
    assert verdict(row("x", "gap0", 0.095, 0.05, 0.2), none)["better"] == []
    assert verdict(row("x", "gap0", 0.2, 0.0, 0.4), none)["better"] == []
    assert verdict(gain)["moves"] is None and verdict(none, row("x", "gap0", 0, 0, 0))["moves"] is False
    # One sweep of a history is enough. No room: the default finds nearly all.
    v = verdict(row("x", "gap0", 0, 0, 0, sweep="b"), gain, row("y", "gap0", 0, 0, 0, power=0.95))
    assert v["better"] == ["x"] and v["no_room"] == ["y"] and v["moves"] is True


# --- files ---------------------------------------------------------------------


def store(root, c, first, last, change=lambda name, d: None, prefix="", seed=0, loci=60):
    """A chunk of synthetic scans, written as the run writes it; `prefix`:
    names without a setting, as e27's."""
    names = list(A.cell_stats(c)) if prefix else list(A.scans(c))
    rows = []
    for r in range(first, last):
        row = {"sites": 100 + r, "sites_near": 10, "sim_seconds": 1.0, "freq": 1.0 if r % 2 else 0.8,
               "freq0": float("nan"), "restarts": 0, "ticks": 1, "cpu_sim": 2.0, "cpu_scan": 3.0, "peak_gb": 1.5}
        for name in names:
            d = synthetic(c, name, 1, [seed, r], loci=loci)
            row[name] = {k: d[k] for k in ("pos", "dac", "score")} | {"seconds": 0.1}
            change(f"{name} r{r}", row[name])
        rows.append(row)
    E.write_chunk(rows, first, last, str(E.chunk_path(root, c, first, last)), names, () if prefix else A.COSTS)


def check_finds_any_difference():
    with tempfile.TemporaryDirectory() as d:
        ours, ref = pathlib.Path(d) / "a", pathlib.Path(d) / "b"
        store(ours, VILLAGE, 0, 2)
        ok, text = quiet(A.check, ours, ref)
        assert not ok and "share none" in text
        # Chunked otherwise, and with replicates the other root lacks.
        store(ref, VILLAGE, 1, 4, prefix="ref")
        ok, text = quiet(A.check, ours, ref)
        assert ok and "1 replicates compared: equal" in text and "ihs, nsl, ihh12" in text, text

        # A chunk of an older e27, without the allele's frequency.
        path = A.chunks(ref, VILLAGE)[0][2]
        with np.load(path) as z:
            older = {k: z[k] for k in z.files if not k.startswith("freq")}
        np.savez(path, **older)
        ok, text = quiet(A.check, ours, ref)
        assert ok and "and sites, sites_near, ticks, restarts;" in text, text
        np.savez(path, **older | {"sites": older["sites"] + 1})
        assert not quiet(A.check, ours, ref)[0]

        def nudge(name, x):
            if name == "nsl r1":
                x["score"][3] += 0.25

        store(ref, VILLAGE, 1, 4, nudge, prefix="ref")
        ok, text = quiet(A.check, ours, ref)
        assert not ok and "1 replicates differ, largest score difference 0.25" in text, text

        def drop(name, x):
            if name == "nsl r1":
                x |= {k: x[k][1:] for k in ("pos", "dac", "score")}

        store(ref, VILLAGE, 1, 4, drop, prefix="ref")
        ok, text = quiet(A.check, ours, ref)
        assert not ok and "difference inf" in text, text


def cost_projects_the_run():
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        store(root, VILLAGE, 0, 2)
        store(root, VILLAGE.null(), 0, 1)
        t, text = quiet(A.cost, root, 10, 200, 500, [VILLAGE, VILLAGE.null(), LINE])
        assert t["core_seconds"] == 700 * 5 and t["hours"] == 350 / 3600 and t["missing"] == [LINE.name], t
        size = [sum(p.stat().st_size for _, _, p in A.chunks(root, c)) for c in (VILLAGE, VILLAGE.null())]
        assert abs(t["gb"] - (100 * size[0] + 500 * size[1]) / 1e9) < 1e-9 and "no replicate stored" in text


def run_resumes_and_fails_loudly(binary):
    c = dataclasses.replace(VILLAGE.null(), k=1)  # 59 kb: a second or so
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d) / "root"
        quiet(A.run, root, binary, 2, 0, 3, 2, [c])
        files = A.chunks(root, c)
        assert [x[:2] for x in files] == [(0, 2), (2, 3)]
        manifest = (root / "manifest.json").read_bytes()
        stamps = [p.stat().st_mtime_ns for _, _, p in files]
        # Only the lost chunk is run again, to the same scores.
        with np.load(files[0][2]) as z:
            before = {k: z[k] for k in z.files}
        files[0][2].rename(files[0][2].with_name("r00000-00002.npz.tmp.npz"))  # half-written: not a chunk
        _, text = quiet(A.run, root, binary, 2, 0, 3, 2, [c])
        assert "1 chunks to run" in text and files[1][2].stat().st_mtime_ns == stamps[1]
        assert (root / "manifest.json").read_bytes() == manifest
        with np.load(files[0][2]) as z:
            assert set(z.files) == set(before)
            # (every array but the times and the memory)
            assert all(np.array_equal(z[k], before[k], equal_nan=k.startswith("freq")) for k in z.files
                       if "seconds" not in k and k not in A.COSTS)
            assert (z["cpu_sim"] > 0).all() and (z["cpu_scan"] > 0).all() and (z["peak_gb"] > 0.05).all()
        # e27 reads the chunks, setting by setting.
        data = E.load(root, c)
        assert len(data["reps"]) == 3 and set(A.scans(c)) <= set(data)
        assert E.scores(c, data["ihs@maf0p1"], E.signal("ihs@maf0p1", data["ihs@maf0p1"], data["ihs@maf0p1"],
                                                        c.n_hap))["kept_near"].sum() > 0
        # Another binary, another chunk size, replicates that split a chunk.
        other = pathlib.Path(d) / "houki"
        other.write_bytes(pathlib.Path(binary).read_bytes() + b"x")
        other.chmod(0o755)
        assert "another binary_sha256" in refused(A.run, root, str(other), 2, 0, 3, 2, [c])
        assert "another chunk" in refused(A.run, root, binary, 2, 0, 3, 3, [c])
        assert "overlap" in refused(A.run, root, binary, 2, 0, 6, 2, [c])
        # A replicate that fails leaves no chunk, is named, and ends the run in an error.
        bad = pathlib.Path(d) / "bad"
        bad.write_text("#!/bin/sh\necho broken scan >&2\nexit 3\n")
        bad.chmod(0o755)
        root = pathlib.Path(d) / "failed"
        assert f"{c.name} r00000-00001" in refused(A.run, root, str(bad), 2, 0, 1, 1, [c])
        assert not A.chunks(root, c)


def costliest_cells_run_first():
    with tempfile.TemporaryDirectory() as d:
        t = A.plan(pathlib.Path(d), A.cells(), 5, 7, 5)
        assert [c.history for c, _, _ in t[:4]] == ["ixworth"] * 4 and t[-1][0].history == "village"
        assert len(t) == 13 + 2 * 6 and sum(l - f for _, f, l in t) == 13 * 5 + 6 * 7


def evaluation_writes_both_files():
    """The whole evaluation on synthetic scans of the village cells."""
    cs = [c for c in A.cells() if c.history == "village"]
    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        for i, c in enumerate(cs):
            raised = 0 if c.neutral else 4 * i

            def change(name, x, c=c, raised=raised):
                if name.startswith("ihs@gap0"):  # found with this setting only
                    x["score"] += (raised * (np.abs(x["pos"] - c.site) < c.reach / 4)).astype(np.float32)

            store(root, c, 0, 10, change, seed=i, loci=400)
            store(root, c, 10, 20, change, seed=i, loci=400)
        ev, text = quiet(A.evaluate, root, 3, 50, cs)
        assert json.loads((root / "eval.json").read_text()) == ev and (root / "eval.md").read_text() in text
        # 3 sweeps x (8 settings of each statistic with scores of their own).
        assert len(ev["power"]) == 3 * (6 + 5 + 7) and len(ev["loci"]) == 4 * (6 + 5 + 7)
        v = next(r for r in ev["rule"] if r["stat"] == "ihs" and r["setting"] == "gap0")
        assert v["better"] == ["village"] and v["moves"] is None, v
        assert "| ihs | --max-gap 0 | village |" in text and "= --cutoff 0.1" in text, text
        # A missing chunk is an error, not a smaller sample.
        A.chunks(root, cs[0])[0][2].unlink()
        assert "lacks replicates" in refused(A.read_cell, root, cs[0], "ihs")


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target" / "release" / "houki")
    plain = [cells_are_the_stored_grids, long_reach_needs_a_long_region, skipped_scans_are_listed,
             power_is_e27s, bootstrap_refits_the_null, differences_are_paired, no_locus_is_no_power,
             loci_are_counted_by_position, rule_reads_gains_across_histories, check_finds_any_difference,
             cost_projects_the_run, costliest_cells_run_first, evaluation_writes_both_files]
    real = [settings_change_what_they_name, short_region_cuts_no_curve, density_scores_are_houkis,
            skipped_scans_equal_their_source, run_resumes_and_fails_loudly]
    for t in plain:
        t()
    for t in real:
        t(binary)
    print(f"OK: {len(plain) + len(real)} tests of settings_axis.py passed")


if __name__ == "__main__":
    main()
