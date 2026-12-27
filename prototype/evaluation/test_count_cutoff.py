#!/usr/bin/env python3
"""Self-test of prototype/evaluation/count_cutoff.py on small arrays worked
out by hand: each of the six rules (a neighbour window at both ends of the
range and with ties, the fallback of the standardised rule, a group without
training windows), the split generator, the share marked per group of locus
count, the K from which a rule works (one that holds at 20, fails at 50 and
holds again at 100), the percent format of a table cell and the aggregation
of the detection table. Runs in `make test-eval` in about a second, without
houki and without a stored result.

    python3 -I prototype/evaluation/test_count_cutoff.py
"""

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import count_cutoff as C  # noqa: E402


def marked(rule, tn, tv, n, v, rate):
    """Which test windows a rule marks at one rate, and whether it fell back."""
    m, fallback = C.rule_marks(rule, np.asarray(tn), np.asarray(tv, dtype=float),
                               np.asarray(n), np.asarray(v, dtype=float), (rate,))
    return m[rate].tolist(), fallback


def the_pooled_rules_follow_the_training_pool():
    tn, tv = np.ones(100, dtype=int), np.arange(1.0, 101.0)
    # The 0.99 quantile of 1..100 is 99.01, and the cut is strict.
    assert marked("pooled_cut", tn, tv, [1, 1, 1], [99.0, 99.02, 50.0], 0.01)[0] == [
        False, True, False]
    # (1 + number at or above) / 101 <= 0.1 needs at most nine at or above.
    assert marked("pooled_p", tn, tv, [1, 1, 1], [91.0, 92.0, 100.5], 0.1)[0] == [
        False, True, True]
    # At 0.01 only a window above every training window has p <= 0.01.
    assert marked("pooled_p", tn, tv, [1, 1], [100.0, 100.5], 0.01)[0] == [False, True]


def the_tenth_rules_follow_the_windows_group():
    # Ten training windows: five of 10 loci, five of 20. houki's bounds are
    # 10 (groups 0 to 3), 15 and then 20, so the counts fall in groups 0
    # and 5 and a window of 15 loci falls in group 4, which has no training
    # window.
    tn = [10] * 5 + [20] * 5
    tv = [1, 2, 3, 4, 5, 10, 20, 30, 40, 50]
    n = [10, 10, 20, 20, 15]
    # Group 0: 0.99 quantile 4.96. Group 5: 49.6. An empty group marks nothing.
    assert marked("tenth_cut", tn, tv, n, [4.99, 4.9, 40.0, 49.7, 1e9], 0.01)[0] == [
        True, False, False, True, False]
    # In group 0 (five windows) p <= 0.2 needs no training window at or above.
    assert marked("tenth_p", tn, tv, n, [5.5, 5.0, 49.0, 51.0, 1e9], 0.2)[0] == [
        True, False, False, True, False]


def the_neighbour_rule_reads_the_windows_nearest_in_count():
    # Ten windows, m = 1. A count with ties (2, eight times) takes the middle
    # of the tied windows: lo 1, hi 9, mid 5, so the value at sorted index 5.
    tn = [1] + [2] * 8 + [10]
    tv = list(range(10))
    # Rate 0.5 with one neighbour: p = (1 + c) / 2 <= 0.5 needs c = 0.
    assert marked("neighbours", tn, tv, [2, 2], [5.5, 5.0], 0.5)[0] == [True, False]
    # The lowest count and one below every training count read the first
    # window, the highest and one above all of them the last.
    assert marked("neighbours", tn, tv, [1, 0, 1], [0.5, 0.5, 0.0], 0.5)[0] == [
        True, True, False]
    assert marked("neighbours", tn, tv, [10, 99, 10], [9.5, 9.5, 8.0], 0.5)[0] == [
        True, True, False]
    # Twenty windows give two neighbours; the ends keep the window inside.
    tn, tv = list(range(1, 21)), list(range(20))
    # n = 1 reads values 0 and 1, n = 20 reads 18 and 19 (start clamped to 18),
    # n = 10.5 reads 9 and 10. p = (1 + c) / 3 <= 0.5 needs c = 0.
    got = marked("neighbours", tn, tv, [1, 1, 20, 20, 20, 10.5, 10.5], [1.5, 1.0, 19.5, 19.0, 18.5,
                                                                        10.5, 10.0], 0.5)[0]
    assert got == [True, False, True, False, False, True, False]


def the_standardised_rule_follows_the_count_and_falls_back():
    # Forty windows whose value is their count: twenty groups of two give a
    # location of 2k + 0.5 and a spread of 0.4 per group, so the training z
    # is -1.25, 0 (interior) and 1.25.
    tn, tv = np.arange(40), np.arange(40.0)
    got, fb = marked("standard", tn, tv, [39, 20, 20], [39.5, 20.3, 20.6], 0.03)
    # z = 2.5, 0.75 and 1.5; only a z above 1.25 has p <= 0.03 of 41.
    assert (got, fb) == ([True, False, True], 0)
    # The pooled p on the raw values marks none of the last two.
    assert marked("pooled_p", tn, tv, [20, 20], [20.3, 20.6], 0.03)[0] == [False, False]
    # A group without spread falls back to the pooled p on the raw values.
    got, fb = marked("standard", tn, np.zeros(40), [5, 5], [1.0, 0.0], 0.03)
    assert (got, fb) == ([True, False], 1)


def the_splits_are_fixed_and_drawn_for_every_k():
    a, b = C.permutations(500), C.permutations(500)
    assert list(a) == [10, 20, 50, 100, 200]
    assert all(len(v) == 40 for v in a.values())
    assert all((x == y).all() for k in a for x, y in zip(a[k], b[k]))
    # The first draw is the seed's first permutation, and every K is drawn
    # whatever R is, so a smaller R reads the same stream.
    assert (a[10][0] == np.random.default_rng(352).permutation(500)).all()
    rng = np.random.default_rng(352)
    for k in C.KS:
        for i in range(40):
            p = rng.permutation(150)
            assert (C.permutations(150)[k][i] == p).all()
    assert sorted(a[200][3]) == list(range(500))


def a_share_marked_is_given_overall_and_per_group():
    marks = np.array([True, False, True, True, False, False])
    g = np.array([0, 0, 0, 9, 9, 9])
    r = C.shares(marks, g)
    assert r["overall"] == 0.5 and r["t0"] == 2 / 3 and r["t9"] == 1 / 3
    assert np.isnan(r["t4"])


def a_rule_works_from_the_k_after_which_it_holds_for_good():
    def row(k, overall, t0, t9):
        return {"K": k, "overall": overall, "t0": t0, "t9": t9}

    good = (0.010, 0.012, 0.008)
    bad_level = (0.02, 0.012, 0.008)
    bad_end = (0.010, 0.012, 0.0)
    rows = [row(10, *bad_end), row(20, *good), row(50, *bad_level), row(100, *good),
            row(200, *good)]
    assert C.works_from(rows) == (100, 100)
    # The ends fail where the level holds: the two differ.
    rows = [row(10, *good), row(20, *bad_end), row(50, *bad_end), row(100, *good),
            row(200, *bad_end)]
    assert C.works_from(rows) == (None, 10)
    # Bounds are inclusive: 0.8%, 1.25%, 0.5% and 2.0%.
    edge = [row(10, 0.008, 0.005, 0.02), row(20, 0.0125, 0.02, 0.005)]
    assert C.works_from(edge) == (10, 10)
    assert C.works_from([row(10, 0.0079, 0.01, 0.01)]) == (None, None)
    assert C.works_from([]) == (None, None)


def a_table_cell_is_in_percent():
    r = {"overall": 0.01234, "t0": 0.0187, "t9": 0.0002}
    assert C.cell(r, ("overall", "t0", "t9"), 2) == "1.23 / 1.87 / 0.02"
    assert C.cell(r, ("overall", "t0"), 3) == "1.234 / 1.870"
    assert C.cell(None, ("overall", "t0"), 3) == "–"
    assert C.cell({"overall": float("nan")}, ("overall",), 2) == "–"


def the_detection_rows_are_means_over_the_scenarios_of_a_group():
    def row(sc, group, g, p, fg, fp, site):
        return {"set": "unif", "stat": "ihs", "score": "share", "level": "1%", "group": group,
                "scenario": sc, "reps": 100, "power_grouped": g, "power_pooled": p,
                "fpr_grouped": fg, "fpr_pooled": fp, "site_sparsest_share": site}

    rows = [row("a", "complete", 0.2, 0.4, 0.01, 0.012, 0.1), row("b", "complete", 0.4, 0.4, 0.01,
                                                                  0.014, 0.3),
            row("c", "old", 0.1, 0.0, 0.01, 0.012, 0.2)]
    head, body, agg = C.detection_table(rows)
    by = {r["group"]: r for r in agg}
    assert by["complete"]["scenarios"] == 2
    assert abs(by["complete"]["power_grouped"] - 0.3) < 1e-12
    assert abs(by["complete"]["difference"] - 0.1) < 1e-12
    assert body[0][:5] == ["unif", "iHS", "share", "1%", "complete"]
    assert "+10.0" in body[0]           # the difference, in points
    assert len(head) == len(body[0])


def main():
    tests = [the_pooled_rules_follow_the_training_pool, the_tenth_rules_follow_the_windows_group,
             the_neighbour_rule_reads_the_windows_nearest_in_count,
             the_standardised_rule_follows_the_count_and_falls_back,
             the_splits_are_fixed_and_drawn_for_every_k,
             a_share_marked_is_given_overall_and_per_group,
             a_rule_works_from_the_k_after_which_it_holds_for_good,
             a_table_cell_is_in_percent,
             the_detection_rows_are_means_over_the_scenarios_of_a_group]
    for t in tests:
        t()
    print(f"OK: {len(tests)} count cutoff tests passed")


if __name__ == "__main__":
    main()
