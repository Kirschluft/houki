#!/usr/bin/env python3
"""Self-test of the chicken maps (prototype/evaluation/chicken/chicken_map.py):
the lift, the masks, how the null's stretches are read (e27_mapnull.py), and
houki's --map-floor against the rate floor here. Runs in `make check`, in
about a second.

    python3 -I prototype/evaluation/chicken/test_chicken_map.py [BINARY]
"""

import bisect
import gzip
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[3]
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


def masks_take_the_top_percent_by_either_measure():
    # 201 windows over two chromosomes, so that the top 1% is the two largest
    # values. Window 5 of chromosome 1 has the most SNPs, window 7 the highest
    # ratio, window 9 of chromosome 2 is second in both, the rest are equal.
    rows = {(c, k): [100, 1.0] for c, n in (("1", 101), ("2", 100)) for k in range(n)}
    rows["1", 5][0], rows["1", 7][1], rows["2", 9] = 900, 3.0, [800, 2.0]
    with tempfile.TemporaryDirectory() as d:
        hetwin, gaps = pathlib.Path(d) / "hetwin.tsv", pathlib.Path(d) / "gaps.tsv"
        hetwin.write_text("".join(f"{c}\t{k * C.HW_BIN}\t{n}\t0.3000\t0.3000\t{r:.3f}\n"
                                  for (c, k), (n, r) in rows.items()))
        gaps.write_text("1\t500\t200500\t200000\n1\t300000\t450000\t150000\n2\t7\t100008\t100001\n")
        bad, gp = C.read_masks(hetwin, gaps)
        assert bad == {"1": {5, 7}, "2": {9}}, bad
        assert gp == {"1": [(500, 200_500), (300_000, 450_000)], "2": [(7, 100_008)]}, gp
        gaps.write_text("")  # a population without a gap
        assert C.read_masks(hetwin, gaps) == (bad, {})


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


def houki_floors_a_map_as_floor_rates_does(binary):
    """houki --map-floor against floor_rates on the same map: the genetic
    position of every locus (the gpos column of XP-EHH), including loci
    beyond the map's ends."""
    f = 0.05
    # 20 kb bins from 100 to 500 kb at 1 cM/Mb, three of them flat (two in a
    # row, so that raising them pushes a third bin under the floor).
    bins = [0.02] * 20
    bins[3] = bins[8] = bins[9] = 0.0
    bins[10] = 0.0007
    points, cm = [], 0.0
    for i, step in enumerate([0.0] + bins):
        cm += step
        points.append((100_000 + 20_000 * i, cm))
    # Loci every 2 kb from 50 to 550 kb: before the map, inside it, beyond it.
    pos = list(range(50_000, 550_001, 2_000))
    # Genotypes from a small generator, so that EHH decays and every locus
    # is written; the scores do not matter here, the positions do.
    state = 12345

    def bit():
        nonlocal state
        state = (1103515245 * state + 12345) % (1 << 31)
        return (state >> 16) & 1

    rows = []
    for x in pos:
        gt = "\t".join(f"{bit()}|{bit()}" for _ in range(10))
        rows.append(f"1\t{x}\t.\tA\tT\t.\tPASS\t.\tGT\t{gt}")
    head = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(f"i{k}" for k in range(10)))
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "x.vcf").write_text(head + "\n" + "\n".join(rows) + "\n")
        (d / "m.map").write_text("".join(f"1\t.\t{y:.6f}\t{x}\n" for x, y in points))
        (d / "a.txt").write_text("".join(f"i{k}\n" for k in range(5)))
        (d / "b.txt").write_text("".join(f"i{k}\n" for k in range(5, 10)))
        subprocess.run(
            [binary, "--xpehh", str(d / "x.vcf"), "--no-norm", "--map", str(d / "m.map"),
             "--map-floor", str(f), "--pop", str(d / "a.txt"), "--ref-pop", str(d / "b.txt"),
             "--out", str(d / "o")],
            check=True, capture_output=True,
        )
        got = {}
        for ln in (d / "o.xpehh.out").read_text().splitlines()[1:]:
            c = ln.split("\t")
            got[int(c[2])] = float(c[3])
    # The same rule in Python: floor_rates on the map's own intervals.
    xs = [x for x, _ in points]
    ys = [y for _, y in points]
    ls = [b - a for a, b in zip(xs, xs[1:])]
    rs = [(b - a) / l for a, b, l in zip(ys, ys[1:], ls)]
    mean = (ys[-1] - ys[0]) / (xs[-1] - xs[0])
    rs, raised = C.floor_rates(ls, rs, f * mean)
    assert raised == 4, raised  # three flat bins and one pushed under
    out = [ys[0]]
    for l, r in zip(ls, rs):
        out.append(out[-1] + l * r)
    out[-1] = ys[-1]
    assert abs(sum(l * r for l, r in zip(ls, rs)) - (ys[-1] - ys[0])) < 1e-12
    assert len(got) > 100, len(got)
    for x, cm in got.items():
        i = min(max(bisect.bisect_left(xs, x), 1), len(xs) - 1)
        want = out[i - 1] + (out[i] - out[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1])
        assert abs(cm - want) < 2e-6, (x, cm, want)


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    houki_floors_a_map_as_floor_rates_does(binary)
    tests = [chains_lift_points, order_keeps_a_longest_monotone_run, stretch_rates_are_binned,
             pyrho_map_is_masked_scaled_and_floored, floor_keeps_the_total,
             masks_count_windows_and_gaps, masks_take_the_top_percent_by_either_measure,
             stretch_reads_alike_as_houki_map]
    for t in tests:
        t()
    print(f"OK: {len(tests) + 1} chicken map tests passed")


if __name__ == "__main__":
    main()
