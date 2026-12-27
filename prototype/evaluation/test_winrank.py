#!/usr/bin/env python3
"""Self-test of prototype/evaluation/winrank.py: the candidate window scores
and the region scores against a brute force, houki's ranking rule on a case
worked out by hand, the shrunk mean, and the tie counts of a `.windows` file
houki itself writes. Runs in `make test-eval`, in about a second.

    python3 -I prototype/evaluation/test_winrank.py [path to houki]
"""

import gzip
import pathlib
import random
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import winrank as W  # noqa: E402


def window_scores_are_the_brute_force():
    """Four windows of 100 bp from offset 0, loci laid by hand."""
    pos = np.array([10, 20, 30, 150, 160, 250, 395])
    x = np.array([3.0, 1.0, 0.5, 2.5, 2.0, 0.25, 9.0])
    starts, n, sc = W.window_scores(pos, x, 0, 400, winsize=100)
    assert list(starts) == [1, 101, 201, 301], starts
    assert list(n) == [3, 2, 1, 1], n
    # share of |z| >= 2, mean, max, mean of the 10 largest (all of them here)
    assert np.allclose(sc["share"], [1 / 3, 1.0, 0.0, 1.0]), sc["share"]
    assert np.allclose(sc["mean_abs"], [1.5, 2.25, 0.25, 9.0]), sc["mean_abs"]
    assert np.allclose(sc["max"], [3.0, 2.5, 0.25, 9.0]), sc["max"]
    assert np.allclose(sc["top10"], [1.5, 2.25, 0.25, 9.0]), sc["top10"]
    assert np.allclose(sc["sum_abs"], [4.5, 4.5, 0.25, 9.0]), sc["sum_abs"]
    # top10 is the mean of the ten largest where a window holds more
    many = np.arange(1, 21, dtype=float)
    _, n2, sc2 = W.window_scores(np.arange(1, 21), many, 0, 100, winsize=100)
    assert n2[0] == 20 and sc2["top10"][0] == many[-10:].mean(), sc2
    # An empty window scores 0 on every candidate, and an offset shifts the grid
    starts, n3, sc3 = W.window_scores(np.array([150]), np.array([5.0]), 50, 400, winsize=100)
    assert list(starts) == [51, 151, 251] and list(n3) == [1, 0, 0], (starts, n3)
    assert sc3["max"][1] == 0.0 and sc3["share"][1] == 0.0, sc3
    # A locus before the first window or past the last whole one is left out
    _, n4, _ = W.window_scores(np.array([10, 380]), np.array([5.0, 5.0]), 50, 400, winsize=100)
    assert list(n4) == [0, 0, 0], n4


def region_scores_are_the_published_pair():
    pos = np.array([1, 500_000, 1_000_001, 1_000_002, 1_900_000])
    x = np.array([9.0, 1.0, 3.0, 1.0, 9.0])
    r = W.region_scores(pos, x, 1_000_001)   # +-250 kb keeps the two central loci
    assert r == {"frac2": 0.5, "max": 3.0}, r
    # A locus just inside the half-width counts, one just outside does not.
    assert W.region_scores(np.array([750_001, 750_000]), np.array([3.0, 9.0]),
                           1_000_001) == {"frac2": 1.0, "max": 3.0}
    assert W.region_scores(np.array([1]), np.array([9.0]), 1_000_001) == {"frac2": 0.0, "max": 0.0}


def the_ranking_is_houkis():
    """Ten windows of 2 loci and ten of 4: two groups of locus count. In each,
    the one window with the highest score is the group's top 1%, and the
    others are not; a window under --min-snps is never ranked."""
    counts = np.array([2] * 10 + [4] * 10 + [1])
    vals = np.array([0.0] * 9 + [1.0] + [0.0] * 9 + [1.0] + [9.0])
    rk = W.ranker(counts, vals, 0.99, min_snps=2)
    top = W.is_top(rk, counts, vals, min_snps=2)
    assert list(np.nonzero(top)[0]) == [9, 19], np.nonzero(top)
    assert not top[-1], "a window under min_snps is unranked"
    # Every window tied at one value: none is strictly above the quantile.
    tied = np.ones(20)
    assert not W.is_top(W.ranker(counts[:20], tied, 0.99, 2), counts[:20], tied, 2).any()
    # With no window above the limit there is no ranking at all.
    assert W.ranker(np.array([1, 1]), np.array([1.0, 2.0]), 0.99, min_snps=10) is None
    assert not W.is_top(None, counts, vals).any()


def the_shrunk_mean_pulls_small_windows_back():
    n = np.array([2, 100])
    s = np.array([2 * 4.0, 100 * 1.0])     # both windows' loci average 4 and 1
    out = W.shrunk(n, s, m0=0.8, k=10)
    assert abs(out[0] - (8 + 8) / 12) < 1e-12 and abs(out[1] - (100 + 8) / 110) < 1e-12, out
    assert out[0] < 4.0 and out[1] > 0.98, out     # the pair of loci loses most


def tie_counts_read_a_windows_file(houki: str, d: pathlib.Path):
    """houki writes the file; the counts come back from it. Two chromosomes of
    pseudo-random haplotypes, whose homozygosity decays within a few loci, so
    that houki writes a score for most of them."""
    import random

    rng = random.Random(7)
    n_ind = 20
    rows = []
    for ch in ("1", "2"):
        for i in range(400):
            g = ["|".join(str(rng.randint(0, 1)) for _ in range(2)) for _ in range(n_ind)]
            rows.append(f"{ch}\t{1 + i * 200}\t.\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join(g))
    (d / "t.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"s{i}" for i in range(n_ind)) + "\n" + "\n".join(rows) + "\n")
    out = d / "w"
    subprocess.run([houki, "--ihs", str(d / "t.vcf"), "--out", str(out), "--winsize", "10000",
                    "--min-snps", "2", "--qbins", "2", "--threads", "1"],
                   check=True, capture_output=True)
    files = sorted(d.glob("w.ihs.out.*.windows"))
    assert files, sorted(p.name for p in d.iterdir())
    w = W.read_windows(files[0])
    assert len(w["n"]) == len(w["frac"]) == len(w["perc"]) > 0, len(w["n"])
    assert w["n"].sum() > 0, "no locus reached a window"
    row = W.tie_counts(w)
    assert row["windows"] == len(w["n"])
    assert row["ranked"] == int(((w["perc"] >= 0) & (w["n"] >= W.MIN_SNPS)).sum())
    assert 0 <= row["largest_tie"] <= max(row["ranked"], 1)
    assert row["tied_at_cutoff"] >= 0 and row["at_one"] >= 0
    # A hand-made set: every ranked window tied at a share of 1.00.
    hand = {"n": np.array([20, 20, 20, 1]), "frac": np.array([1.0, 1.0, 1.0, 0.0]),
            "perc": np.array([100, 100, 100, -1])}
    r = W.tie_counts(hand)
    assert (r["ranked"], r["largest_tie"], r["largest_tie_value"], r["at_one"]) == (3, 3, 1.0, 3), r
    assert r["tied_at_cutoff"] == 3 and abs(r["share_tied_at_cutoff"] - 1.0) < 1e-12, r



def top_lists_count_what_three_rankings_share(d: pathlib.Path):
    """Six ranked windows, three of them saturated, and one under --min-snps.
    The share ranks one saturated window first, the mean two and the largest
    score one of those and a window with a single high locus."""
    head = "chr\tstart\tend\tn_snps\tfrac_extreme\tperc\tscore\tmean_norm\n"
    #        start  n  share  top  mean, then perc under share, mean, top
    rows = [(1, 20, 1.0, 9.0, 8.0, 1, 1, 1), (101, 20, 1.0, 5.0, 4.5, 100, 1, 5),
            (201, 20, 1.0, 3.0, 2.5, 100, 5, 100), (301, 20, 0.1, 7.0, 0.5, 5, 100, 1),
            (401, 20, 0.0, 1.0, 0.0, 100, 100, 100), (501, 20, 0.0, 0.5, -0.2, 100, 100, 100),
            (601, 3, 1.0, 20.0, 20.0, -1, -1, -1)]
    by = {}
    for j, m in enumerate(("share", "mean", "top")):
        path = d / f"{m}.windows"
        path.write_text(head + "".join(
            f"1\t{s}\t{s + 99}\t{n}\t{f:.6f}\t{r[j]}\t{x:.6f}\t{mean:.6f}\n"
            for s, n, f, x, mean, *r in rows))
        by[m] = W.read_measures(path)
        assert len(by[m]) == 6 and ("1", 601) not in by[m], by[m]
    got = W.top_lists(by, k=2)
    want = {"ranked": 6, "saturated": 3, "k": 2,
            "rank1_share": 1, "saturated_rank1_share": 1, "saturated_last_share": 2,
            "rank1_mean": 2, "saturated_rank1_mean": 2, "saturated_last_mean": 0,
            "rank1_top": 2, "saturated_rank1_top": 1, "saturated_last_top": 1,
            "rank1_share_and_mean": 1, "rank1_share_and_top": 1, "rank1_mean_and_top": 1,
            "best_mean_saturated": 2, "best_top_saturated": 1, "best_mean_and_top": 1}
    assert got == want, got


HEADERS = {
    "ihs": "chr\tid\tpos\tfreq\tihh1\tihh0\tihs",
    "ihh12": "chr\tid\tpos\tfreq\tihh12",
    "xpehh": "chr\tid\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh",
    "rsb": "chr\tid\tpos\tp1\tp2\tines1\tines2\trsb",
}
SCORE_AT = {"ihs": 6, "ihh12": 4, "xpehh": 8, "rsb": 7}


def score_file(stat: str, seed: int, winsize: int) -> str:
    """A random score file of `stat` for `houki norm`: a long chromosome
    whose scores are rounded so that many windows tie, a chromosome that is
    one window, a sparse one with empty windows, windows of one locus, and
    rows that are not finite numbers or are missing (-9999), which houki
    leaves out."""
    rng = random.Random(seed)
    plain = len(HEADERS[stat].split("\t"))
    lines = [HEADERS[stat]]

    def row(chrom, pos, score):
        f = [chrom, str(len(lines)), str(pos)] + ["0.5"] * (plain - 4) + [score]
        if stat in ("ihs", "ihh12"):
            f[3] = ["0.2", "0.3", "0.5", "0.7"][rng.randrange(4)]
        lines.append("\t".join(f))

    def score(scale):
        return f"{round(rng.gauss(0, 1) * scale, 1):.6f}"

    for pos in range(1, 120 * winsize, 37):          # chromosome 1, dense
        row("1", pos, score(1.0) if rng.random() > 0.002 else score(8.0))
        if rng.random() < 0.003:
            row("1", pos, rng.choice(["nan", "inf", "-9999"]))
    for pos in range(5, winsize - 1, 211):           # chromosome 2: one window
        row("2", pos, score(1.5))
    for k in range(0, 60):                           # chromosome 3: gaps, thin windows
        if rng.random() < 0.55:
            continue
        for j in range(rng.choice([1, 1, 2, 5, 12, 40])):
            row("3", k * winsize + 1 + j * 53, score(2.0))
    return "\n".join(lines) + "\n"


def perc_columns(path: pathlib.Path):
    """(n_snps, the rank columns) of a windows file, by header name."""
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        names = ("perc", "perc_pos", "perc_neg") if "perc" in head else ("perc_top", "perc_bottom")
        at = [head.index(c) for c in names]
        rows = [line.rstrip("\n").split("\t") for line in fh]
    return ([int(r[head.index("n_snps")]) for r in rows],
            [[int(r[i]) for i in at] for r in rows])


def ranks_agree_with_houki(houki: str, d: pathlib.Path):
    """`houki norm --win-rank` writes the same ranks as the brute force of
    winrank.py, read back from the `.norm` file houki wrote, for every
    statistic class and measure, on random inputs with ties, windows of one
    locus, empty windows, rows that are not finite, three chromosomes and a
    chromosome of one window."""
    winsize = 10_000
    seen_top: dict[tuple[str, str], int] = {}
    for stat in HEADERS:
        for seed in (1, 2, 3):
            f = d / f"{stat}{seed}.out"
            f.write_text(score_file(stat, seed, winsize))
            flag = {"ihs": "--ihs", "ihh12": "--ihh12", "xpehh": "--xpehh", "rsb": "--rsb"}[stat]
            for measure in ("share", "mean", "top"):
                cmd = [houki, "norm", flag, "--files", str(f), "--winsize", str(winsize),
                       "--min-snps", "3", "--qbins", "4", "--win-rank", measure,
                       "--threads", "1"]
                if stat == "ihs":
                    cmd += ["--bins", "4"]
                subprocess.run(cmd, check=True, capture_output=True)
                norm = sorted(d.glob(f"{f.name}.*norm"))
                assert len(norm) == 1, norm
                wins = sorted(d.glob(f"{f.name}.*windows"))
                assert len(wins) == 1, wins
                z = W.read_norm(norm[0], stat)
                laid = W.lay_windows(z, winsize)
                want = W.houki_ranks(laid, stat, measure, min_snps=3, qbins=4)
                n, got = perc_columns(wins[0])
                assert n == [len(w["z"]) for w in laid], (stat, seed, measure)
                if stat in ("xpehh", "rsb"):
                    want = [r[1:] for r in want]
                assert got == want, (stat, seed, measure,
                                     [(i, a, b) for i, (a, b) in enumerate(zip(got, want)) if a != b][:5])
                seen_top[(stat, measure)] = seen_top.get((stat, measure), 0) + sum(
                    r[0] == 1 for r in got)
                for p in norm + wins + list(d.glob(f"{f.name}.*settings.json")) + list(d.glob(f"{f.name}.*log")):
                    p.unlink()
    # The comparison has teeth: every measure of every statistic ranks some
    # window first somewhere in the inputs.
    assert all(v > 0 for v in seen_top.values()), seen_top


def the_fixture_ranks_as_the_brute_force(houki: str, d: pathlib.Path):
    """tests/fixtures/winrank.ihh12.out.gz, whose share ties in half of its
    windows: the share ranks none, the mean and the largest score rank their
    own, and the committed goldens are houki's output."""
    fixtures = pathlib.Path(__file__).resolve().parent.parent.parent / "tests" / "fixtures"
    src = d / "winrank.ihh12.out.gz"
    src.write_bytes((fixtures / "winrank.ihh12.out.gz").read_bytes())
    firsts = {}
    for measure in ("share", "mean", "top"):
        subprocess.run([houki, "norm", "--ihh12", "--files", str(src), "--win-crit", "0.25",
                        "--qbins", "2", "--win-rank", measure, "--threads", "1"],
                       check=True, capture_output=True)
        out = d / "winrank.ihh12.out.norm.100kb.windows.gz"
        text = gzip.decompress(out.read_bytes()).decode()
        assert text == (fixtures / f"winrank.{measure}.windows").read_text(), measure
        (d / "w.windows").write_text(text)
        n, got = perc_columns(d / "w.windows")
        rows = W.read_norm_gz(d / "winrank.ihh12.out.norm.gz", "ihh12")
        laid = W.lay_windows(rows, 100_000)
        want = W.houki_ranks(laid, "ihh12", measure, min_snps=10, qbins=2, crit=0.25)
        assert got == want, (measure, got, want)
        firsts[measure] = [i for i, r in enumerate(got) if r[0] == 1]
    assert firsts["share"] == [], firsts
    assert len(firsts["mean"]) == 2 and len(firsts["top"]) == 2, firsts
    assert firsts["mean"] != firsts["top"], firsts


def main():
    houki = sys.argv[1] if len(sys.argv) > 1 else "target/release/houki"
    window_scores_are_the_brute_force()
    region_scores_are_the_published_pair()
    the_ranking_is_houkis()
    the_shrunk_mean_pulls_small_windows_back()
    with tempfile.TemporaryDirectory() as t:
        tie_counts_read_a_windows_file(houki, pathlib.Path(t))
    with tempfile.TemporaryDirectory() as t:
        top_lists_count_what_three_rankings_share(pathlib.Path(t))
    with tempfile.TemporaryDirectory() as t:
        ranks_agree_with_houki(houki, pathlib.Path(t))
    with tempfile.TemporaryDirectory() as t:
        the_fixture_ranks_as_the_brute_force(houki, pathlib.Path(t))
    print("OK: 8 tests of winrank.py passed")


if __name__ == "__main__":
    main()
