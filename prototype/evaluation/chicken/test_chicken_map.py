#!/usr/bin/env python3
"""Self-test of the chicken maps (prototype/evaluation/chicken/chicken_map.py):
the lift, the masks, and how the null's stretches are read
(e27_mapnull.py). Runs in `make check`, in about a second.

    python3 -I prototype/evaluation/chicken/test_chicken_map.py
"""

import gzip
import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

from evaluation.chicken import chicken_map as C  # noqa: E402

# Two chains on chrA: one forward (blocks 100-149 -> 1000-1049 on chrB,
# 160-199 -> 1055-1094), one reverse (300-349 -> chrC of size 10000, query
# 500-549 on the minus strand); 600-649 lies in two chains.
CHAINS = """chain 100 chrA 1000 + 100 200 chrB 5000 + 1000 1095 1
50 10 5
40

chain 90 chrA 1000 + 300 350 chrC 10000 - 500 550 2
50

chain 80 chrA 1000 + 600 650 chrB 5000 + 2000 2050 3
50

chain 70 chrA 1000 + 600 650 chrC 10000 + 3000 3050 4
50

"""


def chains_lift_points():
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d) / "t.over.chain.gz"
        with gzip.open(p, "wt") as fh:
            fh.write(CHAINS)
        ch = C.read_chains(p)
    assert C.lift_point(ch, "chrA", 100) == ("chrB", 1000)
    assert C.lift_point(ch, "chrA", 149) == ("chrB", 1049)
    assert C.lift_point(ch, "chrA", 150) == "unmapped"  # the gap
    assert C.lift_point(ch, "chrA", 165) == ("chrB", 1060)
    # Minus strand: query 500 + 10 on the reverse strand -> 10000 - 1 - 510.
    assert C.lift_point(ch, "chrA", 310) == ("chrC", 10000 - 1 - 510)
    assert C.lift_point(ch, "chrA", 610) == "multiple"
    assert C.lift_point(ch, "chrZ", 5) == "unmapped"


def order_keeps_a_longest_monotone_run():
    v = [0.0, 1.0, 0.5, 2.0, 2.0, 1.5, 3.0]
    keep = C.longest_nondecreasing(v)
    got = [v[i] for i in keep]
    assert got == sorted(got) and len(got) == 5, got


def stretch_rates_are_binned():
    bp, cm = [1_000_000, 2_000_000, 3_000_000], [0.0, 2.0, 2.0]
    r = C.stretch_rates(bp, cm, 1_000_000, 2_000_000)
    assert [e for e, _ in r] == [499_999, 999_999, 1_499_999, 1_999_999]
    assert all(abs(x - 2e-8) < 1e-15 for _, x in r[:2]) and all(x == 0 for _, x in r[2:])
    # Beyond the span: the chromosome's mean rate (2 cM over 2 Mb).
    r = C.stretch_rates(bp, cm, 3_000_000, 500_000)
    assert abs(r[0][1] - 1e-8) < 1e-15


def pyrho_map_is_masked_scaled_and_floored():
    # pyrho's map over 0-1 Mb: 1e-9 per bp, but 1e-7 in window 3 (masked)
    # and 0 in window 5; a gap over window 8. 100 kb windows.
    with tempfile.TemporaryDirectory() as d:
        rm = pathlib.Path(d) / "1.rmap"
        rm.write_text("0\t300000\t1e-9\n300000\t400000\t1e-7\n400000\t500000\t1e-9\n"
                      "500000\t600000\t0\n600000\t1000000\t1e-9\n")
        pos, cum = C.read_rmap(rm)
    assert pos == [0, 300_000, 400_000, 500_000, 600_000, 1_000_000]
    assert abs(cum[-1] - (8e5 * 1e-9 + 1e5 * 1e-7) * 100) < 1e-12
    # Target: 2 cM over [0, 1 Mb); no floor.
    m, s = C.pyrho_chrom(pos, cum, {3}, [(800_000, 850_000)], 1_000_000, 100_000, (0, 1_000_000, 2.0), 0.0)
    assert s["filled"] == 2 and s["floored"] == 0, s  # windows 3 and 8 take the median (1e-9 x 1e5)
    assert abs(m.at(1_000_000) - 2.0) < 1e-12
    # Nine windows at the median, window 5 at 0: each median window 2/9 cM.
    assert abs(m.rates[0] * 1e5 * 100 - 2 / 9) < 1e-12 and m.rates[5] == 0
    # Floor at 50% of the mean rate (2 cM / Mb): window 5 rises to 1 cM / Mb,
    # the other nine share the remaining 1.9 cM.
    m, s = C.pyrho_chrom(pos, cum, {3}, [(800_000, 850_000)], 1_000_000, 100_000, (0, 1_000_000, 2.0), 0.5)
    assert s["floored"] == 1 and abs(m.rates[5] - 1e-8) < 1e-20, (s, m.rates)
    assert abs(m.at(1_000_000) - 2.0) < 1e-12 and abs(m.rates[0] * 1e5 * 100 - 1.9 / 9) < 1e-12
    # 500 kb bins sum the windows; a target on [200 kb, 700 kb) scales the whole map.
    m, s = C.pyrho_chrom(pos, cum, {3}, [], 1_000_000, 500_000, (200_000, 700_000, 1.0), 0.0)
    assert len(m.rates) == 2 and abs(m.at(700_000) - m.at(200_000) - 1.0) < 1e-12
    # A stretch is cut at the map's bin edges, ends 0-based relative to it.
    assert [e for e, _ in C.cut(m, 300_000, 400_000)] == [199_999, 399_999]
    assert all(abs(x - r) < 1e-20 for (_, x), r in zip(C.cut(m, 300_000, 400_000), m.rates))


def floor_keeps_the_total():
    rs, n = C.floor_rates([1, 1, 2], [0.0, 1.0, 1.0], 0.3)
    assert n == 1 and rs[0] == 0.3 and abs(sum(l * r for l, r in zip([1, 1, 2], rs)) - 3.0) < 1e-12
    # Raising one bin can push another under the floor once the rest shrink.
    rs, n = C.floor_rates([1, 1, 1], [0.0, 0.32, 2.68], 0.3)
    assert n == 2 and all(abs(a - b) < 1e-12 for a, b in zip(rs, [0.3, 0.3, 2.4])), rs


def masks_count_windows_and_gaps():
    rows = [("2", 10, ["0|1", "1|1"]), ("2", 20, ["0|1", "0|1"]), ("2", 100_010, ["0|0", "0|1"]),
            ("10", 5, ["1|1", "1|1"])]
    lines = C.het_windows(rows)
    # Chromosomes in numeric order; window 0 of chromosome 2: het (.5 + 1) / 2,
    # expected (.375 + .5) / 2; a fixed site has no expected heterozygosity.
    assert lines == ["2\t0\t2\t0.7500\t0.4375\t1.714", "2\t100000\t1\t0.5000\t0.3750\t1.333",
                     "10\t0\t1\t0.0000\t0.0000\t0.000"], lines
    every = [("1", 5), ("1", 100_006), ("1", 200_006), ("1", 300_007), ("2", 1)]
    # 100,001 apart is a gap, 100,000 is not, and a new chromosome never is.
    assert C.gap_lines(every) == ["1\t5\t100006\t100001", "1\t200006\t300007\t100001"]


def stretch_reads_alike_as_houki_map():
    import numpy as np
    from evaluation.chicken import e27_mapnull as M

    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "s.txt").write_text("99 1e-8\n199 3e-8\n")
        C.houki_stretch("s", d / "s.map", stretches=d)
        hs, hr = M.bins(d / "s.map", True)
        ss, sr = M.bins(d / "s.txt", False)
        assert list(hs) == list(ss) == [1, 101], (hs, ss)
        assert np.allclose(hr, sr) and np.allclose(sr, [1e-8, 3e-8])
        # VCF positions 1-100 are the first bin (0-based ends 0-99).
        assert list(M.rate_at(ss, sr, np.array([1, 100, 101, 200]))) == [1e-8, 1e-8, 3e-8, 3e-8]
        assert abs(M.mean_rate(ss, sr) - 2e-8) < 1e-20


def main():
    tests = [chains_lift_points, order_keeps_a_longest_monotone_run, stretch_rates_are_binned,
             pyrho_map_is_masked_scaled_and_floored, floor_keeps_the_total,
             masks_count_windows_and_gaps, stretch_reads_alike_as_houki_map]
    for t in tests:
        t()
    print(f"OK: {len(tests)} chicken map tests passed")


if __name__ == "__main__":
    main()
