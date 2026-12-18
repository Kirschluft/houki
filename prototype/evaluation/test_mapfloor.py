#!/usr/bin/env python3
"""Self-test of the map-floor evaluation (prototype/evaluation/mapfloor.py):
the genetic positions it reads back from houki, and the comparison of the two
floors on a made-up stretch. Runs in `make check`, in about a second.

    python3 -I prototype/evaluation/test_mapfloor.py [BINARY]
"""

import io
import json
import pathlib
import sys
import tempfile
from contextlib import redirect_stdout

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from prototype.evaluation import mapfloor as F  # noqa: E402
from prototype.evaluation.chicken import chicken_map as C  # noqa: E402

# Eight bins of 100 kb at 1 cM/Mb, two of them without a crossover.
RATES = [1e-8, 1e-8, 0.0, 1e-8, 1e-8, 0.0, 1e-8, 1e-8]


def stretch_dirs(d: pathlib.Path, floor: float) -> tuple[pathlib.Path, pathlib.Path]:
    """A raw stretch and the same stretch with chicken_map's floor."""
    raw, floored = d / "raw", d / "floored"
    ends = [100_000 * (i + 1) - 1 for i in range(len(RATES))]
    lengths = [100_000] * len(RATES)
    rs, _ = C.floor_rates(lengths, list(RATES), floor * (sum(RATES) / len(RATES)))
    for sub, rates in ((raw, RATES), (floored, rs)):
        sub.mkdir(parents=True, exist_ok=True)
        (sub / "rm11_000.txt").write_text(
            "".join(f"{e} {r:.6e}\n" for e, r in zip(ends, rates)))
        (sub / "index.json").write_text(json.dumps(
            {"11": [{"name": "rm11_000", "chrom": "1", "start": 1,
                     "length": sum(lengths), "cM_per_Mb": 1.0, "bins_zero": 2}]}))
    return raw, floored


def the_floors_are_compared_through_houki(binary):
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        raw, floored = stretch_dirs(d, 0.05)
        C.houki_stretch("rm11_000", d / "m.map", stretches=raw)
        bp, cm = F._points(d / "m.map")
        assert len(bp) == len(RATES) + 1 and abs(cm[-1] - 0.6) < 1e-9, (bp, cm)
        # houki's own placement, with and without the floor: the floor adds
        # genetic distance in the flat bins and takes it from the others.
        pos = np.arange(1, int(bp[-1]), 10_000)
        a, said = F._gpos(binary, d, pos, d / "m.map", ["--map-floor", "0.05"])
        b, _ = F._gpos(binary, d, pos, d / "m.map", [])
        assert "raised 2 of 8 intervals" in " ".join(said.split()), said
        # Without the floor the flat bins cost loci, whose integral is zero.
        assert len(a) > len(b), (len(a), len(b))
        common, i, j = np.intersect1d(a[:, 0], b[:, 0], return_indices=True)
        assert len(common) == len(b)
        assert np.abs(a[i, 1] - b[j, 1]).max() < 0.05 * cm[-1]
        # The same comparison the evaluation runs, on one stretch.
        F.STRETCHES, F.FLOORED = raw, floored
        out = io.StringIO()
        with redirect_stdout(out):
            F.stretches(d / "cmp", binary, 1)
        text = out.getvalue()
        assert "bins raised: houki 2, the script 2" in text, text
        # Both floors raise the same bins here, so the positions agree.
        worst = float(text.split("largest at a position:")[1].split()[0])
        assert worst < 1e-3, text


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    the_floors_are_compared_through_houki(binary)
    print("OK: 1 map-floor test passed")


if __name__ == "__main__":
    main()
