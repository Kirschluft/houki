#!/usr/bin/env python3
"""Self-test of the real-genome measures of prototype/evaluation/density.py:
the report's ratio from window files, several files read as one genome, and
the rank correlation. Runs in `make test-eval`, in about a second.

    python3 -I prototype/evaluation/test_density.py
"""

import pathlib
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import density as D  # noqa: E402

HEAD = "chr\tstart\tend\tn_snps\tfrac_extreme\tperc\tscore\tn_extreme\n"


def the_ratio_is_the_reports(d):
    """The windows of houki's own test (sparse_excess_compares_extreme_rates):
    20 windows of 2 loci and 180 of 10, one extreme locus each, so the
    sparsest tenth is extreme 5 times as often. Unranked windows (perc -1)
    do not count, and the windows may come in several files."""
    rows = [("1", k, 2 if k < 20 else 10, 0, 1) for k in range(200)]
    rows += [("1", 200 + k, 1, -1, 1) for k in range(50)]
    for parts in (1, 3):
        files = []
        for i in range(parts):
            f = d / f"w{parts}_{i}.windows"
            f.write_text(HEAD + "".join(
                f"{c}\t{k * 100 + 1}\t{k * 100 + 100}\t{n}\t0\t{perc}\tNA\t{x}\n"
                for c, k, n, perc, x in rows[i::parts]))
            files.append(f)
        r = D.sparse_ratio(files)
        assert r["ranked windows"] == 200 and r["sparse windows"] == 20, r
        assert abs(r["ratio"] - 5.0) < 1e-12, r
        assert abs(r["extreme, sparse"] - 0.5) < 1e-12 and abs(r["extreme, others"] - 0.1) < 1e-12, r


def several_files_are_one_genome(d):
    head = "chr\tid\tpos\tfreq\tihh12\tihh12_left\tihh12_right\n"
    a, b = d / "a.ihh12.out", d / "b.ihh12.out"
    a.write_text(head + "1\tx\t10\t0.5\t0.25\t0.1\t0.15\n1\ty\t20\t0.5\t0.5\t0.2\t0.3\n")
    b.write_text(head + "2\tz\t5\t0.5\t0.75\t0.3\t0.45\n")
    chrom, pos, v = D.read_ihh12([a, b])
    assert list(chrom) == ["1", "1", "2"] and list(pos) == [10, 20, 5], (chrom, pos)
    assert list(v) == [0.25, 0.5, 0.75], v


def rank_correlation():
    x = np.array([3.0, 1.0, 2.0, 5.0, 4.0])
    assert abs(D.rank_corr(x, x ** 3) - 1.0) < 1e-12
    assert abs(D.rank_corr(x, -x) + 1.0) < 1e-12
    # Ranks 0 1 2 3 against 1 0 3 2: 1 - 6 * 4 / (4 * 15) = 0.6.
    assert abs(D.rank_corr(np.array([1.0, 2.0, 3.0, 4.0]), np.array([2.0, 1.0, 4.0, 3.0])) - 0.6) < 1e-12


def main():
    with tempfile.TemporaryDirectory() as t:
        d = pathlib.Path(t)
        the_ratio_is_the_reports(d)
        several_files_are_one_genome(d)
    rank_correlation()
    print("OK: density.py's real-genome measures")


if __name__ == "__main__":
    main()
