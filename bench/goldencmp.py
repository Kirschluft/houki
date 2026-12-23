#!/usr/bin/env python3
"""Compare two houki outputs field by field.

    bench/goldencmp.py GOLDEN CURRENT [--tol 1e-12]

Same loci in the same order, same header, the same number of fields in every
row, and every numeric field within the relative tolerance. A field that is
not a finite number passes only when the other file has the same text. Exits 0 when they agree, 1 otherwise, after reporting the
largest deviation per column so that a systematic shift (a normaliser, a log
base, a distance unit) is distinguishable from one locus that moved.

The Rust gate (tests/golden.rs) does the same for the committed fixtures; this
one exists for the local goldens, which are too large to commit.
"""

import argparse
import math
import pathlib
import sys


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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("golden", type=pathlib.Path)
    ap.add_argument("current", type=pathlib.Path)
    ap.add_argument("--tol", type=float, default=1e-12)
    a = ap.parse_args()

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
