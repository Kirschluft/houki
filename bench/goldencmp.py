#!/usr/bin/env python3
"""Compare two houki outputs field by field.

    bench/goldencmp.py GOLDEN CURRENT [--tol 1e-12]
    bench/goldencmp.py --units [--also COLUMN,...] [--freely COLUMN,...] GOLDEN CURRENT

Same loci in the same order, same header, the same number of fields in every
row, and every numeric field within the relative tolerance. A field that is
not a finite number passes only when the other file has the same text. Exits 0 when they agree, 1 otherwise, after reporting the
largest deviation per column so that a systematic shift (a normaliser, a log
base, a distance unit) is distinguishable from one locus that moved.

--units is the gate for a change of rounding: a change that keeps every value
but prints some of them one unit of the last decimal away, as a new order of
summation does where a value lies halfway between two printed ones. Such a
change cannot pass the tolerance above, which six printed decimals turn into
"the same text". With --units a field of an integral's column (INTEGRALS
below: iHH, sL, iES and their sides) may differ from the golden by one unit
of its last printed decimal, both being fixed-decimal numbers of as many
decimals. Everything else must be the same text: the loci, every score,
every whole number (so a `crit` flag, a count or a rank that moved fails),
and any field
that is not a number. Integrals are where a change of rounding shows, since
they are simple fractions of whole base pairs and often lie exactly halfway.
A score lies there only by chance, about one in a million, so a score that
moved is first a finding: work it out, and once it is explained, allow its
column with --also (`--also ihs,norm_ihs`). A column named there may move
by one unit too, in at most SCORE_CAP of the file's rows (and in 3), and
its printed zeros may change their sign. More cells than that are no
chance: a value that is off by a billionth moves a score in a thousand.
`peak_pos` named there may also name another locus, whose normalised score
prints within one unit of the old one's size (read from the .norm file
beside CURRENT).

--freely names columns that may move by one unit in any number of cells, as
--also does without its limit. It is for a change of how a number is
printed, which moves every column that holds simple fractions (`freq`, the
shares of a windows file), and for nothing else.

An integral is never negative. A column with an integral's name that holds a
negative value somewhere in the file is therefore a score under that name, as
`ihh1` and `ihh0` are in the files of unphased iHS and nSL, where they hold
the scores of the two homozygous classes. It is treated as a score.

It reports how many cells of each column moved. That is all it can say: a
value that is wrong by less than a printed unit also moves cells by one
unit. Whether the values are right is the brute forces' part, which count in
exact fractions (`make check`).

The Rust gate (tests/golden.rs) does the same for the committed fixtures; this
one exists for the local goldens, which are too large to commit.
"""

import argparse
import itertools
import math
import pathlib
import re
import sys
from collections import Counter


def read(path: pathlib.Path) -> tuple[list[str], list[tuple[str, list[float]]]]:
    with path.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = []
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            f = line.split("\t")
            rows.append(("\t".join(f[:3]), f[3:]))
    return header, rows


def rel(a: str, b: str) -> float:
    """The relative difference of two fields, infinite when either is not a
    finite number and the two are not the same text."""
    if a == b:
        return 0.0
    try:
        x, y = float(a), float(b)
    except ValueError:
        return math.inf
    if not (math.isfinite(x) and math.isfinite(y)):
        return math.inf
    return abs(x - y) / max(abs(x), abs(y), 1e-12)


FIXED = re.compile(r"-?[0-9]+\.[0-9]+")
# The share of a file's rows in which a column named by --also may move by
# one unit (and always in 3). The integer sums moved one score in
# 1.2 million rows, where they corrected an error of 1e-12.
SCORE_CAP = 1e-5
# The columns that hold an integral, whole or one side of it.
INTEGRALS = re.compile(r"(ihh[0-9]+|sL[0-9]|ines[0-9]|hom[0-9]_c?ihh)(_left|_right)?")
WINDOWS = re.compile(r"\.[0-9]+kb\.windows$")


def units(a: str, b: str) -> int | None:
    """How many units of their last decimal two fixed-decimal fields are apart.
    None when either is not such a number, or they print another number of
    decimals."""
    if not (FIXED.fullmatch(a) and FIXED.fullmatch(b)):
        return None
    if len(a) - a.index(".") != len(b) - b.index("."):
        return None
    return abs(int(a.replace(".", "")) - int(b.replace(".", "")))


def peak_scores(norm: pathlib.Path, wanted: set[tuple[str, str]]) -> dict[tuple[str, str], str]:
    """The normalised score, as printed, of each locus (chr, pos) in `wanted`."""
    found = {}
    with norm.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        score = next(i for i, name in enumerate(header) if name.startswith("norm_"))
        chrom, pos = header.index("chr"), header.index("pos")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if (f[chrom], f[pos]) in wanted:
                found[f[chrom], f[pos]] = f[score]
    return found


def signed(path: pathlib.Path, columns: list[str]) -> set[str]:
    """Those of `columns` that hold a negative value, or a negative zero,
    somewhere in the file."""
    found = set()
    with path.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        at = [(header.index(c), c) for c in columns]
        for line in fh:
            if "-" not in line:
                continue
            f = line.split("\t")
            for i, c in at:
                if i < len(f) and f[i].startswith("-"):
                    found.add(c)
            if len(found) == len(at):
                break
    return found


def compare_units(golden: pathlib.Path, current: pathlib.Path, also: set[str],
                  freely: set[str]) -> int:
    """The --units comparison. Reads both files a line at a time, since a
    golden of a genome is hundreds of megabytes."""
    name = golden.name
    refused = Counter()
    # An example of each column's moved cells, for a column that turns out
    # to hold scores.
    example = {}
    moved, zeros, bad = Counter(), Counter(), []
    peaks = []
    rows = 0
    with golden.open() as gf, current.open() as cf:
        gh, ch = gf.readline(), cf.readline()
        if gh != ch:
            print(f"  {name}: HEADER CHANGED\n    golden  {gh.split()}\n    current {ch.split()}")
            return 1
        cols = gh.rstrip("\n").split("\t")
        for i, (gl, cl) in enumerate(itertools.zip_longest(gf, cf)):
            if gl is None or cl is None:
                print(f"  {name}: {'more' if gl is None else 'fewer'} rows than the golden "
                      f"(the golden has {'only ' if gl is None else 'more than '}{i})")
                return 1
            rows += 1
            if gl == cl:
                continue
            g, c = gl.rstrip("\n").split("\t"), cl.rstrip("\n").split("\t")
            if g[:3] != c[:3]:
                print(f"  {name}: row {i} is a different locus: {c[:3]}, golden has {g[:3]}")
                return 1
            if len(g) != len(cols) or len(c) != len(cols):
                print(f"  {name}: row {i} ({' '.join(g[:3])}) has {len(c)} fields, golden "
                      f"{len(g)}, header {len(cols)}")
                return 1
            for col, x, y in zip(cols, g, c):
                if x == y:
                    continue
                u = units(x, y)
                may = col in also or col in freely or INTEGRALS.fullmatch(col)
                if may and u in (0, 1):
                    (moved if u else zeros)[col] += 1
                    example.setdefault(col, f"{col} at {' '.join(g[:3])}: golden {x}, current {y}")
                elif may and col == "peak_pos":
                    peaks.append((g[0], g[1], x, y))
                else:
                    if not may and (u in (0, 1) or col == "peak_pos"):
                        refused[col] += 1
                    bad.append(f"{col} at {' '.join(g[:3])}: golden {x}, current {y}")

    # Scores under an integral's name: refused unless named, and limited as
    # scores are when named.
    named = [c for c in cols if (moved[c] or zeros[c]) and INTEGRALS.fullmatch(c)]
    scores = signed(golden, named) | signed(current, named) if named else set()
    for col in sorted(scores - also - freely):
        refused[col] += moved.pop(col, 0) + zeros.pop(col, 0)
        more = f"and {refused[col] - 1} more: " if refused[col] > 1 else ""
        bad.append(example[col] + f" ({more}the column holds negative values, so it holds scores)")

    # More scores than chance moves.
    cap = max(3, int(rows * SCORE_CAP))
    for col in cols:
        limited = col in also and (col in scores or not INTEGRALS.fullmatch(col))
        if limited and col != "peak_pos" and moved[col] > cap:
            bad.append(f"{example[col]} (and {moved[col] - 1} more: a change of rounding moves "
                       f"a score by chance, in at most {cap} of {rows} rows)")
            del moved[col]

    if peaks:
        norm = pathlib.Path(WINDOWS.sub("", str(current)))
        if norm == current or not norm.is_file():
            bad.append(f"peak_pos moved in {len(peaks)} windows, and there is no {norm.name} "
                       f"beside {current.name} to judge them by")
        else:
            wanted = {(ch, p) for ch, _, x, y in peaks for p in (x, y)}
            score = peak_scores(norm, wanted)
            for ch, start, x, y in peaks:
                a, b = score.get((ch, x)), score.get((ch, y))
                u = None if a is None or b is None else units(a.lstrip("-"), b.lstrip("-"))
                if u is not None and u <= 1:
                    moved["peak_pos"] += 1
                else:
                    bad.append(f"peak_pos of window {ch} {start}: golden {x} (score {a}), "
                               f"current {y} (score {b})")

    if bad:
        print(f"  {name}: {len(bad)} FIELDS MOVED by more than rounding over {rows} rows")
        for line in bad[:10]:
            print(f"    {line}")
        if len(bad) > 10:
            print(f"    ... and {len(bad) - 10} more")
        if refused:
            cells = ", ".join(f"{col} ({n})" for col, n in refused.items())
            print(f"    Of these, cells that rounding could have moved, in columns that are not "
                  f"integrals: {cells}.\n    Work them out first. Then --also "
                  f"{','.join(refused)} allows them (make golden-units ALSO=...).")
        return 1
    if not moved and not zeros:
        print(f"  {name}: {rows} rows, the same text")
        return 0
    print(f"  {name}: {rows} rows, {sum(moved.values()) + sum(zeros.values())} cells moved, "
          f"none by more than rounding")
    for col in cols:
        said = []
        if moved[col]:
            said.append(f"{moved[col]} to another locus of the same score" if col == "peak_pos"
                        else f"{moved[col]} by one unit")
        if zeros[col]:
            said.append(f"{zeros[col]} in the sign of a zero")
        if said:
            print(f"    {col}: {', '.join(said)}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("golden", type=pathlib.Path)
    ap.add_argument("current", type=pathlib.Path)
    ap.add_argument("--tol", type=float, default=1e-12)
    ap.add_argument("--units", action="store_true",
                    help="allow what a change of rounding moves in the integrals, and nothing else")
    ap.add_argument("--also", default="",
                    help="with --units: further columns that may move in a few cells, "
                         "separated by commas")
    ap.add_argument("--freely", default="",
                    help="with --units: further columns that may move in any number of cells")
    a = ap.parse_args()
    if a.units:
        return compare_units(a.golden, a.current, {c for c in a.also.split(",") if c},
                             {c for c in a.freely.split(",") if c})
    if a.also or a.freely:
        ap.error("--also and --freely go with --units")

    gh, grows = read(a.golden)
    ch, crows = read(a.current)
    name = a.golden.name.removesuffix(".out").removesuffix(".ihs")

    if gh != ch:
        print(f"  {name}: HEADER CHANGED\n    golden  {gh}\n    current {ch}")
        return 1
    if len(grows) != len(crows):
        print(f"  {name}: {len(crows)} loci, golden has {len(grows)}")
        return 1

    cols = gh[3:]
    worst = [(0.0, "")] * len(cols)
    moved = 0
    for i, ((gk, gv), (ck, cv)) in enumerate(zip(grows, crows)):
        if gk != ck:
            print(f"  {name}: row {i} is a different locus: {ck!r}, golden has {gk!r}")
            return 1
        if len(gv) != len(cols) or len(cv) != len(cols):
            print(f"  {name}: row {i} ({gk}) has {len(cv)} value fields, golden {len(gv)}, "
                  f"header {len(cols)}")
            return 1
        for j, (g, c) in enumerate(zip(gv, cv)):
            d = rel(g, c)
            if d > a.tol:
                moved += 1
            if d > worst[j][0]:
                worst[j] = (d, f"{gk} golden {g} current {c}")

    if not moved:
        print(f"  {name}: {len(grows)} loci, all fields within {a.tol:.0e}")
        return 0

    print(f"  {name}: {moved} FIELDS MOVED beyond {a.tol:.0e} over {len(grows)} loci")
    for col, (d, where) in zip(cols, worst):
        if d > a.tol:
            print(f"    {col}: max {d:.3e} at {where}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
