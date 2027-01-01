#!/usr/bin/env python3
"""Self-test of prototype/evaluation/arrays_real.py: the genome's window index,
the agreement of an array's windows with the full scan's, and the sites `load`
keeps, on tiny arrays made here. No data, bcftools or houki. Runs in
`make test-eval`, in a few seconds.

    python3 -I prototype/evaluation/test_arrays_real.py
"""

import concurrent.futures
import contextlib
import csv
import io
import pathlib
import sys
import tempfile
import types

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import arrays as A  # noqa: E402
from evaluation import arrays_real as R  # noqa: E402

W = R.WINDOW


@contextlib.contextmanager
def replaced(**values):
    """Module globals of arrays_real, put back afterwards."""
    old = {k: getattr(R, k) for k in values}
    try:
        for k, v in values.items():
            setattr(R, k, v)
        yield
    finally:
        for k, v in old.items():
            setattr(R, k, v)


def scan_of(pos: dict, v: str = "all.def") -> dict:
    """A chromosome's .npz as a dict: {statistic: positions} of one variant."""
    out = {}
    for st, at in pos.items():
        out[f"{v}/{st}/pos"] = np.array(at, np.int32)
        out[f"{v}/{st}/freq"] = np.full(len(at), 0.5, np.float32)
        out[f"{v}/{st}/score"] = np.arange(len(at), dtype=np.float32)
    return out


def a_chromosome_takes_the_windows_of_its_last_locus_of_any_scan():
    d = scan_of({"ihs": [10, W + 1], "xpehh": [10, 4 * W + 1], "rsb": []})
    assert R.chromosome_windows(d) == 6
    d |= scan_of({"ihs": [7 * W]}, "even.10.fit")
    assert R.chromosome_windows(d) == 9, "an array's scan counts too"
    assert R.chromosome_windows(scan_of({"ihs": []})) == 2


def every_locus_is_in_a_window_of_its_own_chromosome():
    # XP-EHH's last locus of the first chromosome is three windows past iHS's.
    one = scan_of({"ihs": list(range(10, 50)), "xpehh": [*range(10, 49), 4 * W + 1]})
    two = scan_of({"ihs": list(range(10, 50)), "xpehh": list(range(10, 50))})
    parts = [(d, R.chromosome_windows(d)) for d in (one, two)]
    _, n = R.windows(parts, "all.def", "xpehh")
    assert n.tolist() == [39, 0, 0, 0, 1, 0, 40, 0]
    _, n = R.windows(parts, "all.def", "ihs")
    assert n.tolist() == [40, 0, 0, 0, 0, 0, 40, 0], "one index for every statistic"


def a_locus_outside_its_chromosome_is_refused():
    d = scan_of({"xpehh": [10, 2 * W]})
    R.windows([(d, 3)], "all.def", "xpehh")
    try:
        R.windows([(d, 2), (d, 3)], "all.def", "xpehh")
    except AssertionError as e:
        assert "past its chromosome's windows" in str(e)
    else:
        raise AssertionError("a locus past the chromosome's windows was taken")


def the_tables_index_a_genome_by_every_scan():
    # 30 windows of 30 loci a chromosome for iHS, and XP-EHH also has 30 far past them.
    near = (np.arange(900) // 30) * W + 1 + np.arange(900) % 30
    far = np.concatenate([near, 40 * W + 1 + np.arange(30)])
    rng = np.random.default_rng(1)
    with tempfile.TemporaryDirectory() as tmp:
        out = pathlib.Path(tmp)
        (out / "human").mkdir()
        for c in ("chr1", "chr2"):
            d = {}
            for v in A.variants():
                d[f"{v}/sites"] = np.array(len(far))
                for st in A.ONE + A.TWO:
                    at = far if st == "xpehh" else near
                    d |= {f"{v}/{st}/pos": at.astype(np.int32), f"{v}/{st}/freq": np.full(len(at), 0.5, np.float32),
                          f"{v}/{st}/score": rng.standard_normal(len(at)).astype(np.float32)}
            np.savez(out / "human" / f"{c}.npz", **d)
        with replaced(OUT=out, PANELS={"human": ["chr1", "chr2"]}, MIN_LOCI=30), contextlib.redirect_stdout(io.StringIO()):
            R.cmd_tables(None)
        with (out / "agreement.csv").open() as f:
            got = {(r["variant"], r["stat"]): int(r["windows"]) for r in csv.DictReader(f)}
    assert got["even.10.def", "ihs"] == 60
    assert got["even.10.def", "xpehh"] == 62


def agreement_by_hand():
    # 200 windows: the top 1% is two of them, the top 5% ten.
    full = np.arange(200, 0, -1.0)
    has = np.ones(200, bool)
    same = R.agreement(full, full.copy(), has, has)
    assert same == {"windows": 200, "have": 1.0, "have5": 1.0, "r": same["r"], "top1": 1.0, "top5": 1.0}
    assert np.isclose(same["r"], 1.0)
    assert np.isclose(R.agreement(full, -full, has)["r"], -1.0)
    # The full scan's first window is the array's first, its second the array's tenth or eleventh.
    for place, top5 in ((10, 1.0), (11, 0.5)):
        array = full.copy()
        array[1] = full[place - 1] - 0.5
        got = R.agreement(full, array, has)
        assert (got["top1"], got["top5"]) == (0.5, top5), (place, got)


def a_window_without_a_locus_ranks_last():
    full = np.arange(200, 0, -1.0)
    array, has = full.copy(), np.ones(200, bool)
    array[0], has[0] = 1e9, False  # its score is not read
    got = R.agreement(full, array, has)
    assert got["have"] == 199 / 200
    assert (got["top1"], got["top5"]) == (0.5, 0.5)
    assert np.isclose(got["r"], 1.0), "the correlation is over the windows with a locus"
    # With fewer windows holding a locus than the top 5% takes, the empty ones are not named.
    has = np.zeros(200, bool)
    has[1] = True
    got = R.agreement(full, full.copy(), has)
    assert (got["top1"], got["top5"]) == (0.5, 0.5)
    assert np.isnan(got["r"])
    got = R.agreement(full, full.copy(), np.zeros(200, bool))
    assert (got["have"], got["top1"], got["top5"]) == (0.0, 0.0, 0.0)


def a_position_with_several_rows_is_left_out():
    # Position 200 has two rows, position 400 three.
    pos = [100, 200, 200, 300, 400, 400, 400, 500]
    body = [b"1\t%d\t.\tA\t%s\tx%d\n" % (p, b"CGT"[i % 3:i % 3 + 1], i) for i, p in enumerate(pos)]
    names = [f"s{i}" for i in range(24)]
    g = np.zeros((len(pos), 48), np.uint8)
    g[0, :12] = 1
    g[3, :36] = 1
    g[7, :6] = 1
    kept = [body[0], body[3], body[7]]
    with replaced(rows=lambda path, chrom: (names, body, g), names_of=lambda path: names):
        for panel, chrom in (("chicken", "1"), ("human", "chr1")):
            at, rows, maf, got_names, _ = R.load(panel, chrom)
            assert at.tolist() == [100, 300, 500], panel
            assert rows == kept, panel
            assert maf.tolist() == [0.25, 0.25, 0.125], panel
            assert got_names == names


def the_parts_together_are_the_bundle():
    for density in (60, 20, 10):
        bundle = A.fitted(density)
        got = [x for s in R.PARTS for x in R.options(density, s)]
        assert sorted(zip(got[::2], got[1::2])) == sorted(zip(bundle[::2], bundle[1::2])), density
        assert all(len(R.options(density, s)) == 2 for s in R.PARTS)
        assert R.options(density, "fit") == bundle and R.options(density, "def") == []
    assert R.options(20, "gsc") == ["--gap-scale", "250000"]
    assert R.options(20, "mgp") == ["--max-gap", "1000000"]
    assert R.options(20, "nex") == ["--max-extend-nsl", "20"]
    for density in (600, 250):
        assert A.fitted(density) == A.fitted(1_000), "the bundle is the defaults there"


def nex_is_dropped_where_no_statistic_reads_it():
    cmds = []

    def fake(cmd, **kw):
        cmds.append(cmd)
        return types.SimpleNamespace(returncode=0, stderr=b"")

    old, passes = A.subprocess.run, A.PASSES
    A.subprocess.run = fake
    try:
        A.scan("houki", b"", R.options(20, "nex"), ["a", "b"])
        assert len(cmds) == 3
        for c in cmds:
            assert ("--max-extend-nsl" in c) == ("--nsl" in c or "--xpnsl" in c), c
        cmds.clear()
        A.PASSES = ((["--ihs", "--ihh12"], False, {"ihs": ("ihs", "ihs")}), *passes)
        A.scan("houki", b"", R.options(20, "nex"), None)
        assert "--max-extend-nsl" not in cmds[0] and "20" not in cmds[0], "a pass without nSL"
        assert "--max-extend-nsl" in cmds[1]
        for setting in ("x200", "mgp200", "mgpk"):
            cmds.clear()
            opts = R.options(20, setting)
            A.scan("houki", b"", opts, None)
            assert "--max-extend-nsl" not in cmds[0] and "200" not in cmds[0] and "20" not in cmds[0], setting
            assert ("--max-gap" in cmds[0]) == (setting != "x200"), setting
            if setting != "x200":
                assert cmds[0][cmds[0].index("--max-gap") + 1] == "1000000", "the gap stays in a pass without nSL"
            for c in cmds[1:]:
                i = c.index("--max-extend-nsl")
                assert c[i + 1] == opts[opts.index("--max-extend-nsl") + 1], setting
    finally:
        A.subprocess.run, A.PASSES = old, passes
    assert R.NEX_MOVES == ("nsl", "unsl", "xpnsl")


def the_parts_are_asked_for_at_three_densities_and_two_designs():
    extra = R.part_variants()
    assert len(extra) == len(set(extra)) == 18
    assert {v.split(".")[0] for v in extra} == {"random", "even"}
    assert {int(v.split(".")[1]) for v in extra} == {60, 20, 10}
    assert {v.split(".")[2] for v in extra} == {"gsc", "mgp", "nex"}
    assert not set(extra) & set(A.variants())
    assert R.all_variants() == A.variants() + extra
    assert all(A.fitted(int(v.split(".")[1])) != A.fitted(1_000) for v in extra)


def the_nsl_settings_take_their_values_from_the_bundle():
    assert R.NSL_LIMIT == 200
    for density in (600, 250, 60, 20, 10):
        assert R.options(density, "x200") == ["--max-extend-nsl", "200"], density
    for density in (60, 20, 10):
        bundle = A.fitted(density)
        gap = bundle[bundle.index("--max-gap"):][:2]
        k = bundle[bundle.index("--max-extend-nsl"):][:2]
        assert R.options(density, "mgp200") == gap + ["--max-extend-nsl", "200"], density
        assert R.options(density, "mgpk") == gap + k, density
        assert R.options(density, "mgpk") == R.options(density, "mgp") + R.options(density, "nex")
    assert R.options(20, "mgp200") == ["--max-gap", "1000000", "--max-extend-nsl", "200"]
    assert R.options(10, "mgpk") == ["--max-gap", "2000000", "--max-extend-nsl", "10"]
    assert R.options(60, "mgp") == R.options(60, "mgp200")[:2], "mgp and nex are as they were"


def the_nsl_variants_are_asked_for_only_by_the_option():
    extra = R.nsl_variants()
    assert len(extra) == len(set(extra)) == 1 + 10 + 12
    assert extra[0] == "all.x200"
    assert {v.split(".")[0] for v in extra[1:]} == {"random", "even"}
    assert {v for v in extra if v.endswith(".x200")} == {"all.x200"} | {f"{d}.{n}.x200" for d in ("random", "even")
                                                                        for n in A.DENSITIES}
    assert {int(v.split(".")[1]) for v in extra if v.endswith(("mgp200", "mgpk"))} == {60, 20, 10}
    assert not set(extra) & set(R.all_variants())
    assert R.all_variants() == A.variants() + R.part_variants(), "a plain run is as it was"
    assert R.all_variants(True) == R.all_variants() + extra
    assert R.parse("all.x200") == ("all", 0, "x200") and R.parse("even.20.mgpk") == ("even", 20, "mgpk")


def the_median_gap_of_a_known_array():
    assert R.gap_stats(np.array([100, 200, 500, 1000])).tolist() == [300.0, 4.0]
    assert R.gap_stats(np.array([100, 200, 500])).tolist() == [200.0, 3.0]
    g = R.gap_stats(np.array([7]))
    assert np.isnan(g[0]) and g[1] == 1
    assert R.gap_stats(np.array([], np.int64))[1] == 0
    # The genome's: the chromosomes' medians, weighted by their sites.
    assert R.weighted_median(np.array([100.0, 1000, 5000]), np.array([1.0, 1, 10])) == 5000
    assert R.weighted_median(np.array([100.0, 1000, 5000]), np.array([5.0, 5, 1])) == 1000
    assert R.weighted_median(np.array([5000.0, 100, np.nan]), np.array([1.0, 1, 9])) == 100
    assert np.isnan(R.weighted_median(np.array([np.nan]), np.array([3.0])))
    parts = [({"gaps/even.10": np.array([100.0, 5])}, 1), ({"gaps/even.10": np.array([900.0, 20])}, 1)]
    assert R.genome_gap(parts, "even", 10) == 900
    assert np.isnan(R.genome_gap(parts, "even", 20))


def have5_is_the_share_of_windows_with_five_loci():
    full = np.arange(200, 0, -1.0)
    n = np.zeros(200, int)
    n[:150], n[:40] = 5, 4
    got = R.agreement(full, full.copy(), n > 0, n >= R.MIN_HAVE)
    assert (got["have"], got["have5"]) == (0.75, 110 / 200)
    assert np.isnan(R.agreement(full, full.copy(), n > 0)["have5"])


def the_gaps_of_the_arrays_are_stored_with_the_sites():
    pos = np.arange(1, 2_000_001, 50)
    fake_load = lambda panel, chrom: (pos, [b"x"] * len(pos), np.full(len(pos), 0.5), ["s"], None)  # noqa: E731
    scan, _ = fake_scan(pos)
    with tempfile.TemporaryDirectory() as tmp:
        out = pathlib.Path(tmp)
        (out / "chicken").mkdir()
        np.savez(out / "chicken" / "1.npz", **{f"{v}/sites": np.array(5) for v in R.all_variants()})
        old_scan, A.scan = A.scan, scan
        try:
            with replaced(OUT=out, PANELS={"chicken": ["1"]}, load=fake_load):
                assert R.missing("chicken", "1") == []
                R.scan_chromosome("houki", "chicken", "1")  # nothing to scan, the gaps are written all the same
        finally:
            A.scan = old_scan
        with np.load(out / "chicken" / "1.npz") as z:
            for d in A.DESIGNS:
                for n in A.DENSITIES:
                    med, sites = z[f"gaps/{d}.{n}"]
                    assert sites == round(n * pos[-1] / 1e6), (d, n)
                    assert med > 0
            assert z["gaps/even.10"][0] > z["gaps/even.600"][0]
            assert z["random.20.nex/sites"] == 5, "a variant already there is untouched"


def the_window_mean_is_of_the_normalised_scores():
    rng = np.random.default_rng(5)
    a, b, c = rng.normal(10, 1, 30), rng.normal(0, 5, 30), rng.normal(0, 1, 10)
    # Frequency 0.2 (bin 20), 0.7 (bin 70) and 0.45 (bin 45, only 10 loci: NaN).
    freq = np.concatenate([np.full(30, 0.2), np.full(30, 0.7), np.full(10, 0.45)]).astype(np.float32)
    x = np.concatenate([a, b, c]).astype(np.float32)
    wins = np.concatenate([np.repeat([0, 1], 15), np.repeat([0, 1], 15), np.repeat([0, 1], 5)])
    pos = wins * W + 1 + np.arange(70)
    d = {}
    for st in ("ihs", "ihh12"):
        d |= {f"v/{st}/pos": pos.astype(np.int32), f"v/{st}/freq": freq, f"v/{st}/score": x}
    parts = [(d, 3)]
    z = lambda v: (v - v.mean()) / v.std(ddof=1)  # noqa: E731
    xa, xb, xc = (np.asarray(v, np.float32).astype(float) for v in (a, b, c))
    za, zb = z(xa), z(xb)
    mean, n = R.windows(parts, "v", "ihs")
    assert n.tolist() == [30, 30, 0], "the bin under 20 loci is dropped"
    want = [np.abs(np.concatenate([za[:15], zb[:15]])).mean(), np.abs(np.concatenate([za[15:], zb[15:]])).mean()]
    assert np.allclose(mean[:2], want) and mean[2] == 0
    # iHH12 has one bin over every locus and keeps its sign.
    allx = np.concatenate([xa, xb, xc])
    zall = z(allx)
    mean, n = R.windows(parts, "v", "ihh12")
    assert n.tolist() == [35, 35, 0]
    want = [zall[wins == 0].mean(), zall[wins == 1].mean()]
    assert np.allclose(mean[:2], want)
    assert (zall[wins == 0] < 0).any(), "the sample holds both signs, so |z| would differ"
    assert not np.allclose(mean[:2], [np.abs(zall[wins == 0]).mean(), np.abs(zall[wins == 1]).mean()])


def a_site_the_rjf_lack_has_frequency_zero_and_is_not_on_an_array():
    def row(pos, alt=b"C"):
        return b"1\t%d\t.\tA\t%s\t.\n" % (pos, alt)

    body = [row(100), row(200), row(300), row(400)]
    other = [row(100), row(300), row(400, b"G")]  # 400 is there with another allele
    d = np.zeros((3, 60), np.uint8)
    d[0, :24] = 1  # half of the 48 discovery haplotypes
    d[1, :48] = 1
    d[1, 48:] = 1
    d[0, 48:] = 1  # past the discovery haplotypes: not counted
    d[2, :48] = 1
    f = R.discovery_freq(body, other, d)
    assert f.tolist() == [0.5, 0.0, 1.0, 0.0]
    maf = np.minimum(f, 1 - f)
    pos = np.array([100, 200, 300, 400])
    for design in ("random", "even", "common"):
        take = A.choose(pos, maf, 1_000_000, 4, design, np.array([0.1, 0.2, 0.3, 0.4]))
        assert take.tolist() == [0], design  # only the first has a minor allele frequency of 0.05


def discovery_is_the_first_24_ceu_samples():
    yri, ceu = [f"y{i}" for i in range(30)], [f"c{i}" for i in range(30)]
    names = yri + ceu
    g = np.ones((3, 120), np.uint8)
    first = list(range(60, 108))  # haplotypes of c0..c23
    g[0, first] = 0
    g[0, first[:24]] = 1  # site 0: half of them
    g[1, :] = 1
    g[1, first] = 0  # site 1: none of the first 24 CEU, all of the rest
    g[2, first[:12]] = 0  # site 2: three quarters
    body = [b"1\t%d\t.\tA\tC\tx\n" % p for p in (100, 200, 300)]
    assert A.DISCOVERY // 2 == 24
    with replaced(rows=lambda path, chrom: (names, body, g),
                  names_of=lambda path: yri if "YRI" in path else ceu):
        _, _, maf, _, pops = R.load("human", "chr1")
    assert maf.tolist() == [0.5, 0.0, 0.25]
    assert pops == [yri, ceu]


def the_rank_correlation_is_spearmans():
    full = np.arange(200, 0, -1.0)
    has = np.ones(200, bool)
    array = np.exp(full / 20)  # monotone, far from a line
    assert np.corrcoef(full, array)[0, 1] < 0.95, "a Pearson correlation would be lower"
    assert np.isclose(R.agreement(full, array, has)["r"], 1.0)
    assert np.isclose(R.agreement(full, -array, has)["r"], -1.0)
    ties = np.repeat(np.arange(100, 0, -1.0), 2)
    assert np.isclose(R.agreement(full, ties, has)["r"], np.corrcoef(rankdata(full), rankdata(ties))[0, 1])


def the_nsl_tables_are_written():
    near = (np.arange(900) // 30) * W + 1 + np.arange(900) % 30
    rng = np.random.default_rng(2)
    with tempfile.TemporaryDirectory() as tmp:
        out = pathlib.Path(tmp)
        for panel, stats in (("human", A.ONE + A.TWO), ("chicken", A.ONE)):
            (out / panel).mkdir()
            for c in ("1", "2"):
                d = {}
                for v in R.all_variants(True):
                    d[f"{v}/sites"] = np.array(len(near))
                    for st in stats:
                        d |= {f"{v}/{st}/pos": near.astype(np.int32), f"{v}/{st}/freq": np.full(900, 0.5, np.float32),
                              f"{v}/{st}/score": rng.standard_normal(900).astype(np.float32)}
                for dsg in A.DESIGNS:
                    for n in A.DENSITIES:
                        d[f"gaps/{dsg}.{n}"] = np.array([1e6 / n, 900.0])
                np.savez(out / panel / f"{c}.npz", **d)
        with replaced(OUT=out, PANELS={"human": ["1", "2"], "chicken": ["1", "2"]}, MIN_LOCI=30), \
                contextlib.redirect_stdout(io.StringIO()):
            R.cmd_tables_nsl(None)
        text = (out / "tables_nsl.md").read_text()
    assert "### human, xpnsl" in text and "### chicken, nsl" in text and "### chicken, xpnsl" not in text
    assert "Table N1" in text and "Table N2" in text
    assert "| even 10 | 100,000 | 200 | 100 | 1.000 | 1.000 |" in text
    assert "| random 60 | 16,667 | max-gap, fitted limit | 1.000 | 1.000 |" in text
    assert "| random 600 | 1,667 | max-gap" not in text, "N2 has the sparse densities only"
    assert "Windows in the top 1%: nsl 1, unsl 1, xpnsl 1, nsl 1 (all.x200), unsl 1 (all.x200)" in text, text[:900]


def fake_scan(pos):
    calls = []

    def scan(binary, vcf, opts, pops):
        calls.append(opts)
        return {st: (pos[:3].copy(), np.full(3, 0.5), np.full(3, 7.0)) for st in A.ONE}

    return scan, calls


def resuming_computes_only_the_missing_variants():
    pos = np.arange(1, 2_000_001, 50)
    scan, calls = fake_scan(pos)
    old = {}
    for v in A.variants():
        old[f"{v}/sites"] = np.array(5)
        for st in A.ONE:
            old |= {f"{v}/{st}/pos": np.array([1, 2], np.int32), f"{v}/{st}/freq": np.full(2, 0.25, np.float32),
                    f"{v}/{st}/score": np.array([-1, -2], np.float32)}
    fake_load = lambda panel, chrom: (pos, [b"x"] * len(pos), np.full(len(pos), 0.5), ["s"], None)  # noqa: E731
    with tempfile.TemporaryDirectory() as tmp:
        out = pathlib.Path(tmp)
        with replaced(OUT=out, PANELS={"chicken": ["1", "2"]}, load=fake_load), \
                contextlib.redirect_stdout(io.StringIO()) as printed:
            (out / "chicken").mkdir()
            np.savez(out / "chicken" / "1.npz", **old)
            assert R.missing("chicken", "1") == R.part_variants()
            assert R.missing("chicken", "2") == R.all_variants(), "no file, every variant"
            old_scan, A.scan = A.scan, scan
            try:
                R.scan_chromosome("houki", "chicken", "1")
                assert len(calls) == 18
                assert sorted(map(tuple, calls)) == sorted(tuple(R.options(int(v.split(".")[1]), v.split(".")[2]))
                                                             for v in R.part_variants())
                assert R.missing("chicken", "1") == []
                with np.load(out / "chicken" / "1.npz") as z:
                    assert set(z.files) >= set(old), "nothing was dropped"
                    assert all(np.array_equal(z[k], old[k]) for k in old), "what was there is untouched"
                    assert z["random.20.nex/sites"] > 0 and z["even.10.gsc/ihs/score"].tolist() == [7, 7, 7]
                assert sorted(q.name for q in (out / "chicken").iterdir()) == ["1.npz"], "no temporary file is left"
                # Only chromosome 2 is left to do; chromosome 1 has every variant.
                done = []
                with replaced(ProcessPoolExecutor=lambda n: _Inline(done)):
                    R.cmd_run(types.SimpleNamespace(houki="houki", jobs=1, nsl_limit=False))
                assert done == [("chicken", "2", False)], done
                # With --nsl-limit both chromosomes have something to do, and exactly the new variants.
                assert R.missing("chicken", "1", True) == R.nsl_variants()
                done.clear()
                with replaced(ProcessPoolExecutor=lambda n: _Inline(done)):
                    R.cmd_run(types.SimpleNamespace(houki="houki", jobs=1, nsl_limit=True))
                assert done == [("chicken", "1", True), ("chicken", "2", True)], done
                calls.clear()
                R.scan_chromosome("houki", "chicken", "1", True)
                assert len(calls) == 23
                assert sorted(map(tuple, calls)) == sorted(tuple(R.options(*R.parse(v)[1:])) for v in R.nsl_variants())
                assert R.missing("chicken", "1", True) == [] and R.missing("chicken", "1") == []
            finally:
                A.scan = old_scan
    assert "chicken 1: every variant is there, skipped" in printed.getvalue()


class _Inline:
    """A stand-in for the process pool that only notes what it was asked."""

    def __init__(self, done):
        self.done = done

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def submit(self, f, binary, panel, chrom, nsl=False):
        self.done.append((panel, chrom, nsl))
        fut = concurrent.futures.Future()
        fut.set_result((f"{panel} {chrom}", 0.0))
        return fut


if __name__ == "__main__":
    tests = [
        a_chromosome_takes_the_windows_of_its_last_locus_of_any_scan,
        every_locus_is_in_a_window_of_its_own_chromosome,
        a_locus_outside_its_chromosome_is_refused,
        the_tables_index_a_genome_by_every_scan,
        agreement_by_hand,
        a_window_without_a_locus_ranks_last,
        a_position_with_several_rows_is_left_out,
        the_parts_together_are_the_bundle,
        nex_is_dropped_where_no_statistic_reads_it,
        the_parts_are_asked_for_at_three_densities_and_two_designs,
        the_nsl_settings_take_their_values_from_the_bundle,
        the_nsl_variants_are_asked_for_only_by_the_option,
        the_median_gap_of_a_known_array,
        have5_is_the_share_of_windows_with_five_loci,
        the_gaps_of_the_arrays_are_stored_with_the_sites,
        the_window_mean_is_of_the_normalised_scores,
        a_site_the_rjf_lack_has_frequency_zero_and_is_not_on_an_array,
        discovery_is_the_first_24_ceu_samples,
        the_rank_correlation_is_spearmans,
        the_nsl_tables_are_written,
        resuming_computes_only_the_missing_variants,
    ]
    for t in tests:
        t()
        print(f"ok {t.__name__}")
