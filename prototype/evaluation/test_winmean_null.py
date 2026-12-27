#!/usr/bin/env python3
"""Self-test of prototype/evaluation/winmean_null.py on window files written
by hand: which column each measure is read from, houki's groups of locus
count, the held-out rates and the cutoffs inside a group against cases worked
out by hand, the windows beyond a cutoff, a panel's windows against a null,
and the two parts of the rule. Runs in `make test-eval`, in about a second,
without houki and without a stored result.

    python3 -I prototype/evaluation/test_winmean_null.py
"""

import csv
import json
import pathlib
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import simnull_eval as E  # noqa: E402
from evaluation import winmean_null as M  # noqa: E402
from evaluation import winrank as W  # noqa: E402

DETAIL = ("chr start end n_snps frac_extreme perc score n_extreme frac_pos perc_pos frac_neg "
          "perc_neg mean_norm sd_norm mean_abs_norm min_norm max_norm peak_pos")
XP = ("chr start end n_snps frac_top frac_bottom perc_top perc_bottom top_score bottom_score "
      "n_top n_bottom mean_norm sd_norm mean_abs_norm peak_pos")


def window_file(path, rows, head=DETAIL):
    """A `.windows` file from rows that name only the columns that matter."""
    cols = head.split()
    out = ["\t".join(cols)]
    for i, r in enumerate(rows):
        full = {"chr": 1, "start": 100_000 * i + 1, "end": 100_000 * (i + 1), **r}
        out.append("\t".join(str(full.get(c, 0)) for c in cols))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n")


def null_case(root, name, stat, regions, thin=False, tail=".out.norm.100kb.windows"):
    """A stored null: its params.json and one window file per region."""
    for i, rows in enumerate(regions):
        window_file(root / name / "sim" / f"r{i:04d}.{stat}{tail}", rows)
    (root / name / "params.json").write_text(json.dumps(
        {"settings": {"replicates": len(regions), "thin": thin, "houki_args": ""}}))


def xp_null_case(root, name, stat, regions, tail=".out.norm.100kb.windows"):
    """A stored two-population null, whose windows hold both tails."""
    for i, rows in enumerate(regions):
        window_file(root / name / "sim" / f"r{i:04d}.{stat}{tail}", rows, head=XP)
    (root / name / "params.json").write_text(json.dumps(
        {"settings": {"replicates": len(regions), "thin": False, "houki_args": ""}}))


def region(n, share=0.0, top=0.0, mean=0.0):
    """One region as `regions` returns it, from lists or single numbers."""
    n = np.asarray(n)
    return {"n": n, **{k: np.broadcast_to(np.asarray(v, dtype=float), n.shape).copy()
                       for k, v in (("extreme_share", share), ("max_score", top),
                                    ("mean_score", mean))}}


def a_region_is_read_as_the_script_reads_it(d):
    """iHH12's mean is the signed column and iHS's the mean of the sizes; an
    unranked window is left out with its locus count; and a null that lost a
    region is refused."""
    row = {"n_snps": 40, "frac_extreme": 0.25, "perc": 5, "score": -1.5,
           "mean_norm": -0.5, "mean_abs_norm": 0.75}
    few = {"n_snps": 3, "perc": -1, "score": "NA", "mean_norm": "NA", "mean_abs_norm": "NA"}
    for stat, want in (("ihh12", -0.5), ("ihs", 0.75)):
        null_case(d, f"one_{stat}", stat, [[row, few], [row]])
        got = M.regions(f"one_{stat}", stat)
        assert [list(r["n"]) for r in got] == [[40], [40]], got
        assert list(got[0]["mean_score"]) == [want], got
        assert list(got[0]["extreme_share"]) == [0.25] and list(got[0]["max_score"]) == [-1.5]
    (d / "one_ihs" / "sim" / "r0001.ihs.out.norm.100kb.windows").unlink()
    try:
        M.regions("one_ihs", "ihs")
    except SystemExit as e:
        assert "1 window files" in str(e) and "2 regions" in str(e), e
    else:
        raise AssertionError("a null without one of its regions was read")


def a_bottom_condition_reads_the_other_tail(d):
    """A `_bottom` condition reads the same window files in their bottom tail
    and carries its measures under the names of the top tail's, so that a
    table reads one like the other."""
    row = {"n_snps": 40, "frac_top": 0.1, "frac_bottom": 0.4, "perc_top": 5, "perc_bottom": 1,
           "top_score": 2.5, "bottom_score": -3.5, "mean_norm": -0.75}
    few = {"n_snps": 3, "frac_top": -1, "frac_bottom": -1, "perc_top": -1, "perc_bottom": -1,
           "top_score": "NA", "bottom_score": "NA", "mean_norm": "NA"}
    xp_null_case(d, "xp", "xpehh", [[row, few], [row]])
    top = M.regions("xp", "xpehh")
    bottom = M.regions("xp", "xpehh_bottom")
    assert [list(r["n"]) for r in bottom] == [[40], [40]], bottom
    assert list(top[0]["extreme_share"]) == [0.1] and list(top[0]["max_score"]) == [2.5]
    assert list(top[0]["mean_score"]) == [-0.75]
    assert list(bottom[0]["extreme_share"]) == [0.4], bottom
    assert list(bottom[0]["max_score"]) == [3.5] and list(bottom[0]["mean_score"]) == [0.75]
    assert M.tail_of("xpehh") == "top" and M.tail_of("rsb_bottom") == "bottom"
    # Both tails are conditions of the case, the bottom one after the top.
    assert M.conditions("xp") == ["xpehh", "xpehh_bottom"], M.conditions("xp")


def the_density_condition_is_read_from_its_own_files(d):
    row = {"n_snps": 40, "perc": 5, "score": 2.0, "mean_norm": 0.5}
    null_case(d, "two", "ihh12", [[row]])
    window_file(M.renormed("two", "ihh12_density") / "r0000.ihh12.out.density.norm.100kb.windows",
                [{**row, "mean_norm": 0.25}])
    assert M.regions("two", "ihh12")[0]["mean_score"][0] == 0.5
    assert M.regions("two", "ihh12_density")[0]["mean_score"][0] == 0.25


def the_tenths_are_houkis_groups():
    """The groups of locus count are those winrank's brute force ranks in."""
    n = np.random.default_rng(1).integers(10, 60, 237)
    bounds = M.tenth_bounds(n)
    counts = sorted(float(k) for k in n)
    assert list(bounds) == [W.houki_quantile(counts, (b + 1) / 10) for b in range(10)]
    slow = [next((b for b, q in enumerate(bounds) if k <= q), 9) for k in n]
    assert list(M.tenth_of(n, bounds)) == slow
    # The script's sparsest tenth is the first of them, ties included.
    assert list(M.S.sparsest_tenth(n)) == [g == 0 for g in slow]
    # A count beyond the last bound, as held-out windows have them.
    assert list(M.tenth_of(np.array([1, 1000]), bounds)) == [0, 9]
    assert list(M.tenth_of(np.arange(1, 11), M.tenth_bounds(np.arange(1, 11)))) == list(range(10))


def the_spread_of_a_set_is_its_percentiles():
    """What Table 183 says of one set: the percentiles of its locus count, and
    the 99th percentile of the measure overall, in the sparsest tenth of its
    windows (houki's first group) and in its denser half."""
    n = np.arange(10, 110)
    v = np.arange(100.0)
    got = M.locus_spread(n, v)
    assert got["windows"] == 100
    for key, want in (("n_10", 19.9), ("n_50", 59.5), ("n_90", 99.1)):
        assert abs(got[key] - want) < 1e-9, (key, got)
    # The sparsest tenth is the ten windows of 10 to 19 loci, the denser half
    # the fifty from 60 loci on.
    for key, want in (("overall", 98.01), ("sparsest", 8.91), ("denser", 98.51)):
        assert abs(got[key] - want) < 1e-9, (key, got)


def the_held_out_rate_is_the_share_beyond():
    """Two training regions whose cutoff is their largest value but one part
    in a hundred, and a test region with one of its twenty windows beyond."""
    train = [region(np.arange(10, 110), mean=np.arange(100) / 100) for _ in range(2)]
    values = np.full(20, 0.5)
    values[0] = 5.0                           # the window with fewest loci
    test = [region(np.arange(10, 30), mean=values)]
    cut = M.S.cutoff([r["mean_score"] for r in train], 0.01)[0]
    assert 0.97 < cut < 0.99
    got = M.realised(train, test, "mean_score", 0.01)
    assert got == {"overall": 1 / 20, "sparsest": 1 / 2, "densest": 0.0}, got
    # A window at the cutoff is not beyond it.
    flat = [region(np.arange(10, 110), share=1.0)]
    assert M.realised(flat, flat, "extreme_share", 0.01)["overall"] == 0.0
    # Held-out and training regions never overlap, and every split differs.
    splits = M.splits(50, 10, 40)
    assert len(splits) == 40 and len({tuple(a) for a, _ in splits}) == 40
    for a, b in splits:
        assert len(a) == 10 and len(b) == 40 and not set(a) & set(b), (a, b)
    assert [list(a) for a, _ in splits] == [list(a) for a, _ in M.splits(50, 10, 40)]


def a_cutoff_inside_each_group_follows_the_group():
    """The mean falls with the locus count. One cutoff marks sparse windows
    only; a cutoff per group marks the one window of each group that stands
    out in it."""
    n = np.repeat(np.arange(1, 11) * 10, 100)          # ten groups of 100
    base = -n.astype(float)
    train = [region(n, mean=base)]
    test_mean = base.copy()
    test_mean[::100] += 0.5                            # one window a group
    test = [region(n, mean=test_mean)]
    one = M.realised(train, test, "mean_score", 0.01)
    assert one == {"overall": 1 / 1000, "sparsest": 1 / 100, "densest": 0.0}, one
    per = M.realised(train, test, "mean_score", 0.01, grouped=True)
    assert per == {"overall": 10 / 1000, "sparsest": 1 / 100, "densest": 1 / 100}, per


def the_sparsest_tenth_is_counted(d):
    """100 windows over two regions, two of them beyond the cutoff, one of
    those in the sparsest tenth; the rank correlation takes ties by their mean
    rank."""
    n = np.arange(10, 110)
    v = np.zeros(100)
    v[3], v[50] = 9.0, 8.0
    parts = [region(n[:50], mean=v[:50]), region(n[50:], mean=v[50:])]
    got = M.sparsest(parts, "mean_score", 0.02)
    assert (got["in_sparsest"], got["beyond"], got["tenth"]) == (1, 2, 10), got
    # The largest two ranks at ranks 4 and 51 of the locus count, the others
    # tied: worked out from the ranks.
    r = np.full(100, 49.5)
    r[3], r[50] = 100.0, 99.0
    assert abs(got["rho"] - np.corrcoef(np.arange(1, 101), r)[0, 1]) < 1e-12, got
    # A saturated measure has no window beyond and no correlation.
    flat = M.sparsest([region(n, share=1.0)], "extreme_share", 0.01)
    assert flat["beyond"] == 0 and flat["in_sparsest"] == 0 and np.isnan(flat["rho"]), flat


def a_panel_is_held_against_its_null(d):
    """Ranks and p come from the files houki and the script write: the panel's
    window file ranked by the mean, and the script's own windows.tsv."""
    null = [{"n_snps": 40, "perc": 100, "mean_norm": k / 100, "score": 1.0} for k in range(199)]
    null_case(d, "three", "ihh12", [null[:100], null[100:]])
    panel = [{"n_snps": 40, "frac_extreme": 0.1, "perc": p, "score": s, "mean_norm": m}
             for p, s, m in ((1, 3.0, 5.0), (1, 0.5, 1.5), (100, 2.0, 1.985), (100, 0.5, -3.0),
                             (-1, "NA", "NA"))]
    window_file(d / "panel" / "p.ihh12.out.norm.100kb.windows", panel)
    (d / "panel" / "p.ihh12.out.norm").write_text("")
    got = M.against_null(M.regions("three", "ihh12"), d / "panel", "ihh12", d / "w.tsv")
    assert got["windows"] == 4, got
    # The null's 1% cutoff of the mean is 1.9602: two of four windows.
    assert abs(got["mean_score"] - 0.5) < 1e-12, got
    assert abs(got["max_score"] - 0.5) < 1e-12 and got["extreme_share"] == 1.0, got
    # Two windows of rank 1; p is 1/200 for the first and (1 + 49)/200 for the other.
    assert (got["rank1"], got["rank1_small_p"], got["small_p"]) == (2, 1, 2), got


def the_rule_reads_the_unrounded_numbers():
    held = [{"condition": "ihs", "rule": "mean_score", "rate": 0.01, "overall": 0.0199},
            {"condition": "nsl", "rule": "mean_score", "rate": 0.01, "overall": 0.0201},
            {"condition": "nsl", "rule": "extreme_share", "rate": 0.01, "overall": 0.5},
            {"condition": "ihs", "rule": "mean_score", "rate": 0.001, "overall": 0.5}]
    assert [(r["condition"], r["holds"]) for r in M.part_a(held)] == [("ihs", True), ("nsl", False)]
    # Ten regions of a longer run are its first ten, a run of five is left
    # out, and the comparison is of the errors relative to their cutoffs.
    rng = np.random.default_rng(5)
    parts = [region(np.full(50, 30), share=rng.random(50), mean=10 + rng.random(50) / 10)
             for _ in range(12)]
    row = M.part_b_row(parts)
    q, se, _ = M.S.cutoff([p["mean_score"] for p in parts[:10]], 0.01)
    assert row["mean_relative"] == se / q and row["holds"] is True, row
    assert M.part_b_row(parts[:5]) is None
    # A share that is 1 in every region has no error, so any mean has more.
    full = [{**p, "extreme_share": np.ones(50)} for p in parts]
    assert M.part_b_row(full)["share_relative"] == 0.0
    assert M.part_b_row(full)["holds"] is False


def every_stored_null_is_a_declared_case():
    cases = E.cases()
    for name in [*M.NULLS, *M.SAME, *M.SAME.values()]:
        assert cases[name]["kind"] == "null", name
    assert not set(M.NULLS) & set(M.SAME) and set(M.SAME.values()) <= set(M.NULLS)
    for name, panel in M.pairs():
        assert name in M.NULLS and cases[panel]["kind"] == "scan", (name, panel)


def a_table_is_written_with_its_numbers(d):
    rows = [{"a": "x", "b": 1 / 3}, {"a": "y", "b": 2}]
    M.write("t", ["A", "B"], [["x", "0.333"], ["y", "2"]], rows)
    assert (M.OUT / "t.md").read_text() == "| A | B |\n|---|---|\n| x | 0.333 |\n| y | 2 |\n"
    back = list(csv.DictReader(open(M.OUT / "t.csv")))
    assert float(back[0]["b"]) == 1 / 3 and back[1]["a"] == "y", back


def main():
    tests = [the_tenths_are_houkis_groups, the_held_out_rate_is_the_share_beyond,
             the_spread_of_a_set_is_its_percentiles,
             a_cutoff_inside_each_group_follows_the_group, the_rule_reads_the_unrounded_numbers,
             every_stored_null_is_a_declared_case]
    in_dir = [a_region_is_read_as_the_script_reads_it, a_bottom_condition_reads_the_other_tail,
              the_density_condition_is_read_from_its_own_files, the_sparsest_tenth_is_counted,
              a_panel_is_held_against_its_null, a_table_is_written_with_its_numbers]
    for t in tests:
        t()
    for t in in_dir:
        with tempfile.TemporaryDirectory() as d:
            M.STORED = pathlib.Path(d)
            M.OUT = pathlib.Path(d) / "out"
            t(pathlib.Path(d))
    print(f"OK: {len(tests) + len(in_dir)} window mean tests passed")


if __name__ == "__main__":
    main()
