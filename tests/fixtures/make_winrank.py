#!/usr/bin/env python3
"""Build tests/fixtures/winrank.ihh12.out.gz, a score file for `houki norm`
that pins how a window is ranked (`--win-rank`).

Two chromosomes of ten 100 kb windows each, about 150 loci per window. Ten of
the twenty windows are high: every locus of them lies far above the others,
so that with `--win-crit 0.25` every locus of a high window is extreme and
all ten windows tie at a share of 1.00, the case where the share cannot rank.
Their level rises from window to window, so the mean separates them. One low
window holds a single very high locus: the largest score ranks it first and
the mean does not.

    python3 -I tests/fixtures/make_winrank.py

and regenerate the goldens afterwards (bench/golden.sh commit). The rows are
a function of the fixed numbers below, no random generator, so the file is
reproduced byte for byte.
"""

import gzip
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
WINDOW = 100_000


def scores():
    rows = []
    # Which windows are high: chromosome 1 windows 1, 3, 5, 7, 9 and
    # chromosome 2 windows 2, 4, 6, 8, 10 (counting from 1).
    for chrom in (1, 2):
        for w in range(10):
            high = (w % 2 == 0) == (chrom == 1)
            n = 140 + (w * 7 + chrom * 3) % 21          # 140 to 160 loci
            for j in range(n):
                pos = w * WINDOW + 1 + (j * (WINDOW - 2)) // n
                # A deterministic wobble in [0, 1): no two loci alike by much.
                wobble = ((j * 37 + w * 11 + chrom * 5) % 97) / 97.0
                if high:
                    x = 5.0 + 0.4 * w + wobble
                else:
                    x = 0.2 + 0.6 * wobble
                if chrom == 2 and w == 4 and j == 70:    # a low window with one peak
                    x = 12.0
                rows.append((chrom, pos, 0.3 + 0.001 * (j % 5), x))
    return rows


def main():
    lines = ["chr\tid\tpos\tfreq\tihh12"]
    for i, (chrom, pos, freq, x) in enumerate(scores()):
        lines.append(f"{chrom}\t{i}\t{pos}\t{freq:.6f}\t{x:.6f}")
    text = "\n".join(lines) + "\n"
    with open(HERE / "winrank.ihh12.out.gz", "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
            gz.write(text.encode())
    print(f"{len(lines) - 1} rows")


if __name__ == "__main__":
    main()
