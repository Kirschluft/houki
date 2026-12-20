"""One reader for the tables the evaluation scripts load: houki's and selscan's
outputs, genetic maps, and the scripts' own .tsv and .csv files.

    read(path)                               # the first line names the columns
    read(path, names=("chr", "start", "end"))             # a file without a header
    read(path, columns=("chr", "pos", "ihs"))  # only these, in this order

pandas' defaults would change such tables silently. Here chromosome names and
IDs stay text ("01", "NA"), a float is the double Python's float() gives, and
a line with more fields than there are columns is an error.
"""

from __future__ import annotations

import csv

import pandas as pd

TEXT = ("chr", "chrom", "id")
# An empty field, the windows' NA, and NaN as C++ and Rust print it.
MISSING = ["", "NA", "nan", "-nan", "NaN"]


def read(path, names=None, columns=None, sep: str = "\t") -> pd.DataFrame:
    """The table at `path` (gzip by its .gz). TEXT columns are str. A column
    of whole numbers is int64, or float64 where a value is missing (NaN)."""
    header = None if names else 0
    names = list(names or pd.read_csv(path, sep=sep, nrows=0, quoting=csv.QUOTE_NONE).columns)
    t = pd.read_csv(path, sep=sep, header=header, names=names, usecols=columns,
                    dtype={c: str for c in names if c in TEXT},
                    na_values={c: MISSING for c in names if c not in TEXT}, keep_default_na=False,
                    float_precision="round_trip", low_memory=False, quoting=csv.QUOTE_NONE)
    if not isinstance(t.index, pd.RangeIndex):  # pandas took the first fields as row labels
        raise ValueError(f"{path}: more fields than the {len(names)} columns {', '.join(names)}")
    return t[list(columns)] if columns else t
