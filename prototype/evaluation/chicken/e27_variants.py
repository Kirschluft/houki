"""Variants of the flock's history and their raw scores (docs/research.md
3.37, Table 85): which change to the flock's genealogy widens iHS?

    python3 -m prototype.evaluation.chicken.e27_variants run ROOT HOUKI JOBS [VARIANT ...]
    python3 -m prototype.evaluation.chicken.e27_variants summary ROOT

run simulates replicates 2000-2019 of the flock's null at r/mu 11 for each
variant ("D" is that null itself; the same seeds where the cell
is unchanged), and scans the true haplotypes (no errors, no Beagle) for
iHS, nSL, iHH12 and H12 into ROOT/<variant>/r<rep>/. summary prints the raw
scores as e27_panel's summary does: the mean and SD (within ten folded
frequency bins, averaged) of iHS and nSL, iHH12's mean, H12's median and 90%
quantile.

A variant changes e27's constants, e27_ixworth.slim's optional constants
(PROPS, GC, QTL_N and its companions) or, for ADM, the breed's founding:
K source breeds of N each, split from DOM T generations before the
founding (the recapitation only; SLiM's run is the flock's).
"""

import dataclasses
import os
import pathlib
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from .. import run as R
from . import e27 as E
from . import e27_panel as P

REPS = range(2000, 2020)
STATS = ("ihs", "nsl", "ihh12", "h12")
QTL = {"QTL_N": 238, "H2": 0.3, "TRUNC": 0.5}  # 1 QTL per 100 kb, the best half breeds
# name: (e27 constants, extra SLiM constants)
VARIANTS = {
    "D": ({}, {}),
    "props_unequal": ({}, {"PROPS": [0.55, 0.25, 0.15, 0.05]}),
    "props_two": ({}, {"PROPS": [0.5, 0.5, 0.0, 0.0]}),
    "n2_15": ({"IX_N2": 15}, {}),
    "tx_8": ({"IX_T_X": 8}, {}),
    "ns_10": ({"IX_NS": 10}, {}),
    "split_40": ({"IX_T_SPLIT": 40}, {}),
    "gc_9": ({}, {"GC": [0.9, 300.0]}),
    "adm5_300_200": ({}, {"ADM": (5, 300, 200)}),
    "adm5_100_200": ({}, {"ADM": (5, 100, 200)}),
    "adm5_1000_500": ({}, {"ADM": (5, 1000, 500)}),
    "adm2_100_500": ({}, {"ADM": (2, 100, 500)}),
    # The region holds its genome share of the genetic variance (23.8 Mb of
    # about 1 Gb) or ten times that.
    "qtl_norm": ({}, QTL | {"QTL_SHAPE": 0.0, "QTL_SHARE": 0.024}),
    "qtl_norm10": ({}, QTL | {"QTL_SHAPE": 0.0, "QTL_SHARE": 0.24}),
    "qtl_gamma": ({}, QTL | {"QTL_SHAPE": 0.2, "QTL_SHARE": 0.024}),
    "qtl_gamma10": ({}, QTL | {"QTL_SHAPE": 0.2, "QTL_SHARE": 0.24}),
}


def admixed_founding(k: int, n_src: int, t_src: int):
    """e27.line_demography with the breed's founders drawn from k source
    breeds of n_src, split from DOM t_src generations before the founding."""
    import msprime

    def dem_fn(top, slim_pops=("p0",)):
        dem = msprime.Demography()
        dem.add_population(name="p0", initial_size=E.BREED_N)
        for name in slim_pops[1:]:
            dem.add_population(name=name, initial_size=1)
        dem.add_population(name="DOM", initial_size=1, initially_active=True)
        dem.add_population(name="GGS", initial_size=1)
        E.dom_ggs_history(dem, "DOM", "GGS", 0.0, 1)
        srcs = [f"A{i}" for i in range(k)]
        for name in srcs:
            dem.add_population(name=name, initial_size=n_src, initially_active=False)
        dem.add_admixture(time=float(np.nextafter(top, 2 * top)), derived="p0", ancestral=srcs,
                          proportions=[1 / k] * k)
        dem.add_population_split(time=top + t_src, derived=srcs, ancestral="DOM")
        dem.sort_events()
        return dem

    return dem_fn


def setup(variant: str) -> None:
    """Patch e27 for one variant (each replicate runs in its own process)."""
    consts, extra = VARIANTS[variant]
    extra = dict(extra)
    if "ADM" in extra:
        E.line_demography = admixed_founding(*extra.pop("ADM"))
    for k, v in consts.items():
        setattr(E, k, v)
    if extra:
        orig = E.slim_args

        def patched(c):
            a = orig(c) | extra
            if "GC" in extra:  # R is then every DSB: keep the crossover rate
                a["R"] = a["R"] / (1 - extra["GC"][0])
            return a

        E.slim_args = patched


def one(root: pathlib.Path, houki: str, variant: str, rep: int) -> None:
    d = root / variant / f"r{rep}"
    if (d / "DONE").exists():
        return
    # IX_T_SPLIT sets the cell's reach and so its length:
    # keep the flock's length.
    d_len = E.ixworth(11, "breed", 0.2).null().length
    setup(variant)
    d.mkdir(parents=True, exist_ok=True)
    c = E.ixworth(11, "breed", 0.2).null()
    if c.length != d_len:
        c = dataclasses.replace(c, k=d_len / c.reach)
    assert c.length == d_len, (c.length, d_len)
    ts, _, _ = E.simulate_replicate(c, rep)
    ts = E.line_panel(ts, c.n_hap, c.n_hap).simplify(np.arange(c.n_hap))
    # SLiM's own mutations (the QTL) are not neutral sites: leave them out.
    slim_sites = sorted({m.site for m in ts.mutations() if m.metadata})
    if slim_sites:
        ts = ts.delete_sites(slim_sites)
    vcf = d / "truth.vcf"
    vcf.write_bytes(R.vcf_bytes(ts))
    for st in STATS:
        flags, _ = R.STATS[st]
        subprocess.run([houki, *flags, str(vcf), "--threads", "1", "--no-norm", "--out", str(d / f"{st}.out")],
                       check=True, capture_output=True)
    vcf.unlink()
    (d / "DONE").write_text(f"{c.length}\n")


def summary(root: pathlib.Path) -> str:
    lines = ["| variant | n | length | " + " | ".join(STATS) + " |", "|---|---|---|" + "---|" * len(STATS)]
    for v in VARIANTS:
        reps = sorted((root / v).glob("r*/DONE"))
        if not reps:
            continue
        cells = []
        for st in STATS:
            ds = [P.read_real(r.parent / f"{st}.out", st, E.IX_N).get("1") for r in reps]
            cells.append(P.raw_summary(st, [x for x in ds if x is not None]))
        lines.append(f"| {v} | {len(reps)} | {reps[0].read_text().strip()} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main(argv: list[str]) -> None:
    if len(argv) == 2 and argv[0] == "summary":
        print(summary(pathlib.Path(argv[1])))
        return
    if len(argv) < 4 or argv[0] != "run":
        sys.exit(__doc__)
    root, houki, jobs = pathlib.Path(argv[1]), argv[2], int(argv[3])
    vs = argv[4:] or list(VARIANTS)
    unknown = set(vs) - set(VARIANTS)
    if unknown:
        sys.exit(f"unknown variants: {sorted(unknown)}")
    tasks = [(v, r) for v in vs for r in REPS]
    with ProcessPoolExecutor(jobs, max_tasks_per_child=1) as ex:
        for f in [ex.submit(one, root, houki, v, r) for v, r in tasks]:
            f.result()


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    main(sys.argv[1:])
