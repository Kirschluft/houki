"""The flock's null on a recombination map, read on the map (docs/research.md
3.37).

    python3 -m prototype.evaluation.chicken.e27_mapnull rescan SRC DST HOUKI JOBS [FLAG...]
    python3 -m prototype.evaluation.chicken.e27_mapnull artefact SCAN SRC

rescan reads every replicate of a mapped null (SRC, the ERRNULL root of
`e27_panel errnull ... map`) again with `--map`, the replicate's own stretch
as houki's map (chicken_map.houki_stretch; the stretches in E27_MAP_DIR,
the lifted linkage map's by default). iHS, iHH12 and unphased iHS read the
map; nSL, H12 and unphased nSL do not, and are linked. Any FLAG is passed
to houki as well, which is how the map is read with a rate floor of its own
(`--map-floor 0.05`). DST keeps SRC's layout, so `e27_panel summary` and
`e27_panel eval` read it.

artefact prints, per class, where the extreme iHS of a rescanned null lie:
P(|z| > 4) and the raw SD (within ten folded frequency bins, averaged) in
the linkage map's bins without a crossover against the rest, and P(|z| > 4)
by the rate read at the locus relative to its stretch's mean. z is iHS
normalised over the null's own loci (e27_panel.Norm). SCAN is a rescanned
null (each replicate with its stretch.map) or a null read in base pairs
(then the replicate's stretch in E27_MAP_DIR is the reading map); SRC holds
the replicates' STRETCH files.
"""

import pathlib
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import chicken_map as C
from . import e27 as E
from . import e27_panel as P

MAPPED = {"ihs": ["--ihs"], "ihh12": ["--ihh12"], "uihs": ["--ihs", "--unphased"]}
LINKED = ("nsl", "h12", "unsl")
# The lifted linkage map's stretches, before any floor: where it has no crossover.
ZERO = pathlib.Path(__file__).resolve().parents[3] / "data" / "maps" / "elferink2010" / "stretches"
RATES = ((0, .05), (.05, .2), (.2, .5), (.5, 2), (2, np.inf))


def rescan_one(src: pathlib.Path, dst: pathlib.Path, houki: str, extra: tuple = ()) -> None:
    if (dst / "DONE").exists():
        return
    dst.mkdir(parents=True, exist_ok=True)
    m = dst / "stretch.map"
    C.houki_stretch((src / "STRETCH").read_text().strip(), m)
    for st, flags in MAPPED.items():
        subprocess.run([houki, *flags, str(src / "phased.vcf.gz"), "--map", str(m), "--threads", "1",
                        "--no-norm", *extra, "--out", str(dst / f"{st}.out")],
                       check=True, capture_output=True)
    for st in LINKED:
        (dst / f"{st}.out").unlink(missing_ok=True)
        (dst / f"{st}.out").symlink_to((src / f"{st}.out").resolve())
    (dst / "DONE").write_text("")


def rescan(src: pathlib.Path, dst: pathlib.Path, houki: str, jobs: int, extra: tuple = ()) -> int:
    reps = sorted(p.parent for p in src.glob("rm*/e*/r*/DONE"))
    with ProcessPoolExecutor(jobs) as ex:
        list(ex.map(rescan_one, reps, [dst / r.relative_to(src) for r in reps],
                    [houki] * len(reps), [extra] * len(reps)))
    return len(reps)


def bins(path: pathlib.Path, houki: bool) -> tuple[np.ndarray, np.ndarray]:
    """(bin starts, rate per bp) in VCF coordinates (1-based), from houki's
    map or a stretch's "end rate" lines."""
    if houki:
        # Points at a bin's last base: the next bin starts one base later.
        a = np.loadtxt(path, usecols=(2, 3))
        cm, bp = a[:, 0], a[:, 1]
        return np.concatenate([bp[:1], bp[1:-1] + 1]), np.diff(cm) / 100 / np.diff(bp)
    a = np.loadtxt(path, ndmin=2)
    ends = a[:, 0].astype(np.int64)
    return np.concatenate([[1], ends[:-1] + 2]), a[:, 1]


def rate_at(starts: np.ndarray, rates: np.ndarray, pos: np.ndarray) -> np.ndarray:
    return rates[np.clip(np.searchsorted(starts, pos, side="right") - 1, 0, len(rates) - 1)]


def mean_rate(starts: np.ndarray, rates: np.ndarray) -> float:
    """The mean of equal bins (the last bin counted as wide as the others)."""
    width = np.diff(np.concatenate([starts, [starts[-1] + (starts[-1] - starts[-2])]]))
    return float((rates * width).sum() / (len(rates) * (starts[-1] - starts[-2])))


def artefact_lines(scan: pathlib.Path, src: pathlib.Path, r_mu: int) -> list[str]:
    root = scan / f"rm{r_mu}" / "e30"
    reps = sorted(root.glob("r*/DONE"))
    nd = P.load_outs(root)["ihs"]
    norm = P.Norm("ihs", nd, E.IX_N)
    z = norm.bins.normalise(*P.fold("ihs", nd["dac"], nd["score"], E.IX_N))
    f, raw = P.fold("ihs", nd["dac"], nd["score"], E.IX_N)
    zero, rel = [], []
    o = nd["offsets"]
    for i, d in enumerate(reps):
        pos = nd["pos"][o[i]:o[i + 1]]
        name = (src / d.parent.relative_to(scan) / "STRETCH").read_text().strip()
        zero.append(rate_at(*bins(ZERO / f"{name}.txt", False), pos) == 0)
        m = d.parent / "stretch.map"
        rs, rr = bins(m, True) if m.exists() else bins(E.MAP_DIR / f"{name}.txt", False)
        rel.append(rate_at(rs, rr, pos) / mean_rate(rs, rr))
    zero, rel = np.concatenate(zero), np.concatenate(rel)
    ok = ~np.isnan(z) & (f >= .05)
    k = np.clip(np.digitize(f, P.EDGES) - 1, 0, 9)

    def sd(s):
        return np.mean([raw[s & ok & (k == j)].std() for j in range(10)])

    big = ok & (np.abs(z) > 4)
    out = [f"r/mu {r_mu}: {len(reps)} reps, {ok.sum()} loci, P(|z|>4) {big.sum() / ok.sum():.4f}; "
           f"linkage map's 0-cM bins: {(zero & ok).sum() / ok.sum():.3f} of loci, "
           f"{(zero & big).sum() / max(big.sum(), 1):.2f} of |z|>4, P(|z|>4) there "
           f"{(zero & big).sum() / max((zero & ok).sum(), 1):.4f} vs {(~zero & big).sum() / (~zero & ok).sum():.4f}; "
           f"raw SD {sd(zero):.3f} vs {sd(~zero):.3f}"]
    for lo, hi in RATES:
        s = ok & (rel >= lo) & (rel < hi)
        if s.any():
            out.append(f"   read rate {lo}-{hi} x mean: {s.sum() / ok.sum():.3f} of loci, "
                       f"P(|z|>4) {(s & big).sum() / s.sum():.4f}, raw SD {sd(s):.3f}")
    return out


def main(argv: list[str]) -> None:
    if len(argv) >= 5 and argv[0] == "rescan":
        print(rescan(pathlib.Path(argv[1]), pathlib.Path(argv[2]), argv[3], int(argv[4]),
                     tuple(argv[5:])), "replicates")
        return
    if len(argv) == 3 and argv[0] == "artefact":
        for r_mu in (11, 52):
            print("\n".join(artefact_lines(pathlib.Path(argv[1]), pathlib.Path(argv[2]), r_mu)))
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
