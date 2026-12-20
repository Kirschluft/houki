#!/usr/bin/env python3
"""Self-test of the table reader (prototype/evaluation/tables.py): what pandas'
defaults would change in a table without a word. Runs in `make check`, in
about a second.

    python3 -I prototype/evaluation/test_tables.py
"""

import gzip
import io
import math
import pathlib
import random
import sys
import tempfile

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from evaluation import tables as T  # noqa: E402


def table(d, text, name="t.tsv"):
    """`text`, written with spaces for tabs, as a file."""
    p = d / name
    with (gzip.open if name.endswith(".gz") else open)(p, "wt") as fh:
        fh.write(text.replace(" ", "\t"))
    return p


def names_stay_text(d):
    want = ["1", "01", "chr1", "Z", "NA"]
    rows = "".join(f"{c} {c} {i}\n" for i, c in enumerate(want))
    for t in (T.read(table(d, "chr id pos\n" + rows)), T.read(table(d, rows), names=("chr", "id", "pos"))):
        assert list(t.chr) == list(t.id) == want and list(t.pos) == [0, 1, 2, 3, 4], t
    # All digits, so that pandas alone would read numbers.
    assert list(T.read(table(d, "chrom pos\n1 5\n02 6\n")).chrom) == ["1", "02"]


def missing_values_are_nan(d):
    # selscan and houki write NA (and -1) in a window without loci.
    t = T.read(table(d, "chr start perc score\n1 1 -1 NA\n1 100001 5 2.5\n1 200001 1 -nan\n1 300001 1 \n"))
    assert list(t.perc) == [-1, 5, 1, 1] and t.perc.dtype == "int64"
    assert list(t.score.isna()) == [True, False, True, True] and t.score[1] == 2.5
    assert math.isinf(T.read(table(d, "a\n-inf\n0.5\n")).a[0])


def numbers_are_exact(d):
    t = T.read(table(d, "chr pos\n1 248956422\n1 9007199254740993\n"))  # 2^53 + 1
    assert list(t.pos) == [248956422, 9007199254740993] and t.pos.dtype == "int64"
    rng = random.Random(1)
    text = [repr(rng.random() * 10 ** rng.randint(-12, 12)) for _ in range(2000)]
    want = [float(x) for x in text]
    assert list(T.read(table(d, "x\n" + "\n".join(text) + "\n")).x) == want
    # The test can fail: pandas' default parser is off in the last bit.
    assert list(pd.read_csv(io.StringIO("x\n" + "\n".join(text) + "\n")).x) != want


def files_of_every_kind(d):
    text = "chr start end\n1 10 20\n2 30 40\n"
    t = T.read(table(d, text))
    assert T.read(table(d, text, "t.tsv.gz")).equals(t)
    assert T.read(table(d, text.split("\n", 1)[1]), names=("chr", "start", "end")).equals(t)
    csv = d / "t.csv"
    csv.write_text(text.replace(" ", ","))
    assert T.read(csv, sep=",").equals(t)
    # Chosen columns come in the order asked for.
    t = T.read(table(d, text), columns=("end", "chr"))
    assert list(t.columns) == ["end", "chr"] and list(t.end) == [20, 40] and list(t.chr) == ["1", "2"]
    # A quote is a character, not the start of a field over several lines.
    assert list(T.read(table(d, 'id pos\n"a 1\nb" 2\n')).id) == ['"a', 'b"']
    # No rows: an empty table, from an empty file too if the names are given.
    assert len(T.read(table(d, "chr pos\n"))) == len(T.read(table(d, ""), names=("chr", "pos"))) == 0


def extra_fields_are_an_error(d):
    # pandas alone takes the first field as the row's label and shifts the rest.
    for text, names in (("1 2 3\n", ("chr", "pos")), ("chr pos\n1 2 3\n", None)):
        try:
            T.read(table(d, text), names=names)
        except ValueError as e:
            assert "more fields than the 2 columns chr, pos" in str(e), e
        else:
            raise AssertionError(f"read {text!r}")


def main():
    tests = [names_stay_text, missing_values_are_nan, numbers_are_exact, files_of_every_kind,
             extra_fields_are_an_error]
    for t in tests:
        with tempfile.TemporaryDirectory() as d:
            t(pathlib.Path(d))
    print(f"OK: {len(tests)} table reader tests passed")


if __name__ == "__main__":
    main()
