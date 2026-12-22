#!/usr/bin/env python3
"""Self-test of prototype/evaluation/tails.py: the shares and their ratios to
a standard normal's, the two counts of significant loci against a brute
force, and houki's `.norm` files read as one set. Runs in `make test-eval`,
in about a second.

    python3 -I prototype/evaluation/test_tails.py
"""

import math
import pathlib
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import tails as T  # noqa: E402


def a_normal_sample_has_a_normals_tails():
    z = np.random.default_rng(1).standard_normal(2_000_000)
    for one_sided in (False, True):
        r = T.tails(z, one_sided)
        assert r["loci"] == len(z)
        # 2 pnorm(-2), 2 pnorm(-3) and 2 pnorm(-4), halved for one side.
        for level, share in ((2, 0.0455003), (3, 0.0026998), (4, 6.33425e-5)):
            want = share / (2 if one_sided else 1)
            assert abs(T.expected(level, one_sided) / want - 1) < 1e-5, (level, one_sided)
            assert abs(r[f"share {level}"] / want - 1) < (0.02, 0.06, 0.4)[level - 2], (level, r)
            assert abs(r[f"ratio {level}"] - r[f"share {level}"] / want) < 1e-4, (level, r)
        # No locus of two million passes either correction by more than chance.
        assert r["bonferroni"] <= 2 and r["bh"] <= 2, r


def counts_as_a_brute_force():
    """Bonferroni and Benjamini-Hochberg at 5% over the set, against the
    adjusted p-values written out: BH's is the smallest m p_(j) / j over the
    p-values at or above p. NaN scores are no loci."""
    rng = np.random.default_rng(2)
    z = np.r_[rng.standard_normal(500), rng.normal(0, 4, 60), np.nan, np.nan]
    for one_sided in (False, True):
        r = T.tails(z, one_sided)
        ok = z[np.isfinite(z)]
        p = [0.5 * math.erfc(v / math.sqrt(2)) if one_sided else min(1.0, math.erfc(abs(v) / math.sqrt(2)))
             for v in ok]
        m = len(p)
        order = sorted(p)
        adjusted = [min(min(1.0, m * q / (j + 1)) for j, q in enumerate(order) if q >= pi) for pi in p]
        assert r["loci"] == m == 560
        assert r["bh"] == sum(a <= T.ALPHA for a in adjusted) > 10, (r, one_sided)
        assert r["bonferroni"] == sum(m * pi <= T.ALPHA for pi in p) > 5, (r, one_sided)
        assert abs(r["bh per million"] - r["bh"] / m * 1e6) < 1e-6


def norm_files_are_one_set(d):
    head = "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\tnorm_ihs\tcrit\n"
    a, b = d / "a.norm", d / "b.norm"
    a.write_text(head + "1\tx\t10\t0.5\t1\t1\t0\t-4.5\t-1\n1\ty\t20\t0.5\t1\t1\t0\t0.25\t0\n")
    b.write_text(head + "2\tz\t5\t0.5\t1\t1\t0\t3.0\t1\n")
    st, z = T.read_norm([a, b])
    assert st == "ihs" and list(z) == [-4.5, 0.25, 3.0], (st, z)
    row = T.real("panel", [a, b])[0]
    assert row["loci"] == 3 and row["share 3"] == 2 / 3 and row["share 4"] == 1 / 3, row
    # iHH12 counts its top tail alone.
    c = d / "c.norm"
    c.write_text("chr\tid\tpos\tfreq\tihh12\tnorm_ihh12\tcrit\n1\tx\t1\t0.5\t1\t-4.5\t0\n1\ty\t2\t0.5\t1\t4.5\t1\n")
    row = T.real("panel", [c])[0]
    assert row["statistic"] == "ihh12" and row["share 4"] == 0.5, row
    # Two statistics in one set are refused.
    try:
        T.read_norm([a, c])
    except AssertionError:
        pass
    else:
        raise AssertionError("files of two statistics should be refused")


def empirical_p_counts_the_null_at_or_beyond():
    null = np.sort(np.array([0.5, 1.0, 1.0, 2.0, 3.0]))
    p = T.empirical_p(np.array([0.0, 1.0, 2.5, 3.0, 9.0]), null)
    # 5, 4, 1, 1 and 0 null scores at or beyond, of 5.
    assert np.allclose(p, [6 / 6, 5 / 6, 2 / 6, 2 / 6, 1 / 6]), p


def a_summary_is_the_median_and_the_range():
    s = T.summary([{"loci": 10, "bh": 1}, {"loci": 30, "bh": 5}, {"loci": 20, "bh": 2}])
    assert s == {"sets": 3, "loci": 20, "bh": 2.0, "bh lo": 1.0, "bh hi": 5.0}, s


def main():
    a_normal_sample_has_a_normals_tails()
    counts_as_a_brute_force()
    with tempfile.TemporaryDirectory() as t:
        norm_files_are_one_set(pathlib.Path(t))
    empirical_p_counts_the_null_at_or_beyond()
    a_summary_is_the_median_and_the_range()
    print("OK: 5 tests of tails.py passed")


if __name__ == "__main__":
    main()
