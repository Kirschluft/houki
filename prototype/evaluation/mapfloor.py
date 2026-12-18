"""The map's rate floor (`--map-floor`): what it does to real scans and
whether it matches the floor the chicken maps were built with
(docs/research.md, the section after 3.37).

    python3 -m prototype.evaluation.mapfloor real ROOT BINARY MAP
    python3 -m prototype.evaluation.mapfloor stretches OUT BINARY [N]
    python3 -m prototype.evaluation.mapfloor asread SCAN DST FACTOR

real: YRI against CEU on chromosome 22 over the span of the deCODE map
(21.7-45.6 Mb), and YRI alone for unphased iHS, each without a map, with
the map, and with the map at three floors. It prints the loci scored, the
rank correlations and how many of the no-map run's top 1% windows stay, as
Section 3.26 did (analyses._real_settings). MAP is the map that section
built, bench/results/rec/rec_real/x7/decode_chr22.map.

asread: a copy of a rescanned null (e27_mapnull rescan with `--map-floor`)
whose stretch.map is the map as houki floored it, so that e27_mapnull's
`artefact` classifies each locus by the rate the scan really read. The scan's
outputs are linked, not copied. The floor is the rule of GeneticMap::floored,
through chicken_map.floor_rates; the two agree (test_chicken_map.py).

stretches: houki's floor against the floor of chicken_map.py, on the
stretches of the lifted linkage map (Section 3.37). For N stretches of each
class it reads houki's genetic position at 10 kb steps, once with
`--map-floor 0.05` on the unfloored stretch and once on the stretch
chicken_map.py floored, and reports how far apart they are. The two rules
differ in what they floor against: houki takes the mean rate of the map it
is given, the script took the chromosome's mean over its marker span.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

import numpy as np

from . import analyses as A

REPO = pathlib.Path(__file__).resolve().parents[2]
FLOORS = ("0.01", "0.05", "0.2")
# The lifted linkage map's stretches, before and after the script's floor.
STRETCHES = REPO / "data/maps/elferink2010/stretches"
FLOORED = REPO / "data/maps/elferink2010/floor05/stretches"


def real(root: pathlib.Path, binary: str, gmap: pathlib.Path) -> None:
    if not gmap.exists():
        sys.exit(f"no {gmap}; run `evaluate.py analyse x7-real` first")
    span = np.loadtxt(gmap, usecols=3, dtype=np.int64)
    region = ["--region", f"chr22:{span[0]}-{span[-1]}"]
    with_map = ["--map", str(gmap)]

    def settings(base: list[str]) -> dict:
        out = {"default": base, "map": base + with_map}
        for f in FLOORS:
            out[f"floor{f}"] = base + with_map + ["--map-floor", f]
        return out

    xp = {k: (v, x + region) for k, (v, x) in A.XP_PANELS.items()}
    one = {"yri-chr22": (A.REAL_PANELS["yri-chr22"], region)}
    for unph, sub in (([], "xpehh"), (["--unphased"], "xpehh-unphased")):
        A._real_settings(root / sub, "xpehh", settings(unph), xp)
    A._real_settings(root / "ihs-unphased", "ihs", settings(["--unphased"]), one)


def _points(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    """A houki map's (bp, cM)."""
    a = np.loadtxt(path, usecols=(2, 3))
    return a[:, 1], a[:, 0]


def _gpos(binary: str, work: pathlib.Path, pos: np.ndarray, gmap: pathlib.Path,
          extra: list[str]) -> np.ndarray:
    """houki's genetic position at `pos` (the gpos column of XP-EHH), on
    `gmap` with `extra`."""
    vcf = work / "x.vcf"
    if not vcf.exists():
        n, state = 10, 12345

        def bit() -> int:
            nonlocal state
            state = (1103515245 * state + 12345) % (1 << 31)
            return (state >> 16) & 1

        head = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(f"i{k}" for k in range(n)))
        rows = [f"1\t{x}\t.\tA\tT\t.\tPASS\t.\tGT\t"
                + "\t".join(f"{bit()}|{bit()}" for _ in range(n)) for x in pos]
        vcf.write_text(head + "\n" + "\n".join(rows) + "\n")
        (work / "a.txt").write_text("".join(f"i{k}\n" for k in range(5)))
        (work / "b.txt").write_text("".join(f"i{k}\n" for k in range(5, 10)))
    out = work / "o"
    r = subprocess.run([binary, "--xpehh", str(vcf), "--no-norm", "--map", str(gmap),
                        "--pop", str(work / "a.txt"), "--ref-pop", str(work / "b.txt"),
                        "--threads", "1", "--out", str(out), *extra],
                       check=True, capture_output=True, text=True)
    a = np.loadtxt(f"{out}.xpehh.out", skiprows=1, usecols=(2, 3), ndmin=2)
    return a, r.stderr


def stretches(out: pathlib.Path, binary: str, n: int) -> None:
    import json

    from .chicken import chicken_map as C

    out.mkdir(parents=True, exist_ok=True)
    index = json.loads((STRETCHES / "index.json").read_text())
    for cls, rows in index.items():
        rows = rows[:n]
        share, worst, kept, zero, mine, theirs = [], [], [], [], [], []
        for r in rows:
            w = out / r["name"]
            w.mkdir(parents=True, exist_ok=True)
            C.houki_stretch(r["name"], w / "raw.map", stretches=STRETCHES)
            C.houki_stretch(r["name"], w / "script.map", stretches=FLOORED)
            bp, cm = _points(w / "raw.map")
            pos = np.arange(int(bp[0]), int(bp[-1]) + 1, 10_000)
            a, said = _gpos(binary, w, pos, w / "raw.map", ["--map-floor", "0.05"])
            b, _ = _gpos(binary, w, pos, w / "script.map", [])
            mine.append(int(next(ln.split()[1] for ln in said.splitlines()
                                 if ln.strip().startswith("raised "))))
            r0 = np.loadtxt(STRETCHES / f"{r['name']}.txt", usecols=1)
            r1 = np.loadtxt(FLOORED / f"{r['name']}.txt", usecols=1)
            theirs.append(int((r1 > r0 * (1 + 1e-9)).sum()))
            common, i, j = np.intersect1d(a[:, 0], b[:, 0], return_indices=True)
            d = np.abs(a[i, 1] - b[j, 1])
            total = cm[-1]
            share.append(np.median(d) / total)
            worst.append(d.max() / total)
            kept.append(abs(total - _points(w / "script.map")[1][-1]) / total)
            zero.append(r["bins_zero"])
        print(f"\nclass r/mu {cls}: {len(rows)} stretches, positions 10 kb apart, "
              f"{sum(zero)} bins without a crossover")
        print(f"  bins raised: houki {sum(mine)}, the script {sum(theirs)}")
        print("  |houki's floor - the script's|, as a share of the stretch's cM:")
        print(f"    median over positions: {np.median(share):.4f} "
              f"(worst stretch {max(share):.4f})")
        print(f"    largest at a position: {max(worst):.4f}")
        print(f"  the stretch's total cM, the two apart by at most {max(kept):.2e} of it")


def asread(scan: pathlib.Path, dst: pathlib.Path, factor: float) -> None:
    """Each replicate of `scan` again, with its map as houki floored it and
    its outputs linked."""
    from .chicken import chicken_map as C

    n = 0
    for done in sorted(scan.glob("rm*/e*/r*/DONE")):
        rep = done.parent
        d = dst / rep.relative_to(scan)
        d.mkdir(parents=True, exist_ok=True)
        bp, cm = _points(rep / "stretch.map")
        lengths = list(np.diff(bp))
        rates = list(np.diff(cm) / np.diff(bp))
        mean = (cm[-1] - cm[0]) / (bp[-1] - bp[0])
        rates, _ = C.floor_rates(lengths, rates, factor * mean)
        y = [cm[0]]
        for ln, r in zip(lengths, rates):
            y.append(y[-1] + ln * r)
        y[-1] = cm[-1]
        (d / "stretch.map").write_text(
            "".join(f"1\t.\t{c:.5f}\t{int(x)}\n" for x, c in zip(bp, y)))
        for f in rep.glob("*.out"):
            link = d / f.name
            if not link.exists():
                link.symlink_to(f.resolve())
        (d / "DONE").write_text("")
        n += 1
    print(n, "replicates")


def main(argv: list[str]) -> None:
    if len(argv) == 4 and argv[0] == "real":
        real(pathlib.Path(argv[1]), argv[2], pathlib.Path(argv[3]))
        return
    if argv and argv[0] == "stretches" and len(argv) in (3, 4):
        stretches(pathlib.Path(argv[1]), argv[2], int(argv[3]) if len(argv) > 3 else 10)
        return
    if len(argv) == 4 and argv[0] == "asread":
        asread(pathlib.Path(argv[1]), pathlib.Path(argv[2]), float(argv[3]))
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
