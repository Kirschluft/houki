#!/usr/bin/env python3
"""Self-test of the scenarios (prototype/evaluation/scenarios.py). Runs in
`make check`, about a second.

    python3 -I prototype/evaluation/test_scenarios.py
"""

import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

import numpy as np  # noqa: E402

from evaluation import scenarios as S  # noqa: E402


def names_are_unique_and_parse_back():
    g = S.grid()
    names = [sc.name for sc in g]
    assert len(names) == len(set(names)), "duplicate scenario names"
    # 2 demographies x 2 rates x 2 sizes, each one null and 16 sweeps.
    assert len(g) == 8 * 17, len(g)
    for sc in g:
        assert S.by_name(sc.name) == sc
        assert sc.null().is_neutral and sc.null() in g
    assert "const-human-n100-hard-f0.9-s0.05" in names
    assert "bottleneck-chicken-n1000-hard-complete-s0.01-age2000" in names
    assert "const-human-n100-soft-x0.05-complete-s0.05" in names


def seeds_are_stable():
    # Pinned: replicates must not change when code around them does. A change
    # here changes every recorded result; do it only on purpose.
    sc = S.by_name("const-human-n100-hard-f0.9-s0.05")
    assert sc.seeds(0) == (1384782717, 506334776), sc.seeds(0)
    assert sc.seeds(0) != sc.seeds(1)
    assert sc.seeds(0) != sc.null().seeds(0)


def replicates_are_deterministic():
    sc = S.by_name("bottleneck-human-n100-hard-f0.7-s0.05")
    a, b, c = S.simulate(sc, 3), S.simulate(sc, 3), S.simulate(sc, 4)
    # Provenance records carry a timestamp; everything else must match.
    assert a.tables.equals(b.tables, ignore_provenance=True)
    assert not a.tables.equals(c.tables, ignore_provenance=True)
    assert a.num_samples == 100
    assert a.sequence_length == S.LENGTH


def sweeps_cut_diversity_at_the_site():
    # Branch diversity in 100 kb windows, mean over replicates: a hard sweep
    # to 0.9 at s = 0.05 leaves ~0.36 of neutral at the centre (measured over
    # 30 replicates, 2026-11-06); flanks stay near 1.
    win = np.linspace(0, S.LENGTH, 21)
    reps = 10

    def mean_div(sc):
        return np.mean(
            [S.simulate(sc, r).diversity(windows=win, mode="branch") for r in range(reps)],
            axis=0,
        )

    sweep = S.by_name("const-human-n100-hard-f0.9-s0.05")
    ratio = mean_div(sweep) / mean_div(sweep.null())
    centre = ratio[9:11].mean()
    flanks = np.r_[ratio[:3], ratio[-3:]].mean()
    assert centre < 0.6, ratio
    assert flanks > 0.8, ratio


def vcf_is_phased_and_sorted():
    sc = S.by_name("const-chicken-n100-neutral")
    ts = S.simulate(sc, 0)
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d) / "x.vcf"
        n = S.write_vcf(ts, p)
        rows = [line.split("\t") for line in p.read_text().splitlines() if not line.startswith("#")]
    assert n == len(rows) > 1000
    pos = [int(r[1]) for r in rows]
    assert all(a < b for a, b in zip(pos, pos[1:])), "positions not strictly increasing"
    # 1-based: tskit's 0-based positions shifted by one (a site at 0 occurs).
    assert pos == [int(x) + 1 for x in ts.tables.sites.position], "positions not shifted by one"
    assert len(rows[0]) == 9 + 50
    assert all(g in ("0|0", "0|1", "1|0", "1|1") for g in rows[0][9:])


def cutoff_bottleneck_grid():
    # The msprime bottleneck scenarios at four cutoffs, with the flanks.
    g = S.cutoff_bottleneck_grid()
    plain = [sc for sc in S.grid() if sc.demography == "bottleneck"]
    assert len(g) == len(S.FEW_CUTOFFS) * len(plain) == 272, len(g)
    assert len({sc.name for sc in g}) == len(g)
    assert all(sc.demography == "bottleneck" and sc.flank == S.FLANK
               and sc.cutoff in S.FEW_CUTOFFS for sc in g)
    assert sum(sc.is_neutral for sc in g) == 16
    assert len(S.CUTOFFS) == 8 and len(S.cutoff_grid()) == 8 * sum(sc.demography == "const" for sc in S.grid())
    assert {sc.name for sc in S.pool(cutoffs_bottleneck=True)} == {sc.name for sc in g}
    assert not {sc.name for sc in g} & {sc.name for sc in S.cutoff_grid() + S.cutoff_dom_grid()}
    by_clean = {sc.clean_name: sc for sc in plain}
    for sc in g:
        assert S.by_name(sc.name) == sc
        assert sc.name == f"{sc.clean_name}-c{sc.cutoff:g}"
        nul = sc.null()
        assert nul.cutoff == sc.cutoff and nul.flank == S.FLANK
        assert nul.demography == "bottleneck" and nul.is_neutral
        assert nul.name == f"bottleneck-{sc.rates}-n{sc.n_hap}-neutral-c{sc.cutoff:g}"
        assert sc.seeds(3) == by_clean[sc.clean_name].seeds(3)  # paired with the plain scenario


def thinning_grid():
    # Thinning: the constant-size scenarios at five levels, with the
    # flanks; the null of a thinned sweep is thinned the same way (else every
    # sweep is judged against the unthinned null, silently).
    g = S.thinning_grid()
    plain = [sc for sc in S.grid() if sc.demography == "const"]
    assert len(g) == len(S.THIN) * len(plain) == 340, len(g)
    assert len({sc.name for sc in g}) == len(g)
    assert {sc.name for sc in S.pool(thinning=True)} == {sc.name for sc in g}
    by_clean = {sc.clean_name: sc for sc in plain}
    for sc in g:
        assert S.by_name(sc.name) == sc
        assert sc.name == f"{sc.clean_name}-t{sc.thin}" and sc.flank == S.FLANK and sc.cutoff is None
        nul = sc.null()
        assert nul.thin == sc.thin and nul.flank == sc.flank and nul.is_neutral
        assert nul.name == f"const-{sc.rates}-n{sc.n_hap}-neutral-t{sc.thin}"
        assert sc.seeds(3) == by_clean[sc.clean_name].seeds(3)  # same genealogies at every level
    assert S.thin_fraction("r0.25") == 0.25 and S.thin_fraction("m0.1") is None


def rmap_grid():
    # Recombination maps: per size and map a null and seven sweeps ("d": a null
    # only); the null of a sweep is on the same map; a uniform RateMap is the
    # scalar rate, and the cold and hot maps change the rate only near the site.
    import msprime

    g = S.rmap_grid()
    assert len(g) == 2 * (6 * 8 + 1) == 98, len(g)
    assert len({sc.name for sc in g}) == len(g)
    assert {sc.name for sc in S.pool(rmaps=True)} == {sc.name for sc in g}
    for sc in g:
        assert S.by_name(sc.name) == sc
        assert sc.name.endswith(f"-m{sc.rmap}") and sc.flank == S.FLANK
        assert sc.null().rmap == sc.rmap and sc.null().is_neutral and sc.null() in g
    u = S.by_name("const-human-n100-hard-complete-s0.05-mu")
    assert S.rate_map(u, 0) is None
    length, site = S.LENGTH + 2 * u.flank, S.SITE + u.flank
    for m, lo, hi, factor in (("cold", site - 150_000, site + 150_000, 0.1), ("hot", site, site + 20_000, 10)):
        rm = S.rate_map(S.by_name(f"const-human-n100-neutral-m{m}"), 0)
        assert rm.sequence_length == length
        inside = (rm.get_cumulative_mass(hi) - rm.get_cumulative_mass(lo)) / (hi - lo)
        assert abs(inside / S.RECOMBINATION - factor) < 1e-9, (m, inside)
        assert abs(rm.get_cumulative_mass(lo) / lo / S.RECOMBINATION - 1) < 1e-9
    # A sweep on a rate map simulates (msprime's sweep model takes maps), and
    # the low rate widens its footprint: fewer trees than on the uniform map.
    cold = S.by_name("const-human-n100-hard-complete-s0.05-mcold")
    assert S.simulate(cold, 0).num_trees < S.simulate(u, 0).num_trees
    # The same replicates with a map for houki; the map file holds the
    # replicate's cumulative cM at 1-based positions.
    for gm in S.GMAPS:
        gg = S.rmap_grid(gm)
        assert [sc.name for sc in gg] == [sc.name + f"-g{gm}" for sc in g]
        assert all(S.by_name(sc.name) == sc and sc.null().gmap == gm for sc in gg)
        assert all(a.seeds(2) == b.seeds(2) for a, b in zip(g, gg))
    rows = [ln.split("\t") for ln in S.genetic_map(S.by_name(cold.name + "-gt"), 0).splitlines()]
    assert [r[3] for r in rows] == ["1", str(site - 150_000 + 1), str(site + 150_000 + 1), str(length + 1)]
    cm = [float(r[2]) for r in rows]
    assert np.allclose(cm, [0, 1.85, 1.88, 3.73]), cm  # 1 cM/Mb, 0.1 over the 300 kb
    coarse = S.genetic_map(S.by_name(cold.name + "-gs"), 0).splitlines()
    assert len(coarse) == 5 and coarse[-1].split("\t")[2:] == ["3.730000000", str(length + 1)]
    assert S.genetic_map(S.by_name(u.name + "-gt"), 0).splitlines()[-1].split("\t")[2] == "4.000000000"
    if not S.MAP_DIR.exists():
        print(f"SKIPPED: the deCODE map classes ({S.MAP_DIR} is not there; docs/research.md, section 5)")
        return
    _, cands = S.decode_map()
    assert len(cands) > 15_000 and np.all(np.diff(cands[:, 2]) >= 0)
    for m, (qlo, qhi) in S.RMAP_QUANTILES.items():
        r = np.array([S.segment(m, i)[2] for i in range(200)])
        assert np.quantile(cands[:, 2], qlo) <= r.min() and r.max() <= np.quantile(cands[:, 2], qhi), m
    assert S.segment("dlo", 5) == S.segment("dlo", 5) != S.segment("dlo", 6)
    sc = S.by_name("const-human-n100-hard-f0.7-s0.01-mdhi")
    rm = S.rate_map(sc, 4)
    assert isinstance(rm, msprime.RateMap) and rm.sequence_length == length
    got = (rm.get_cumulative_mass(site + S.RATE_HALF) - rm.get_cumulative_mass(site - S.RATE_HALF)) / (2 * S.RATE_HALF)
    assert abs(got * 1e8 - S.segment("dhi", 4)[2]) < 1e-6, got
    assert S.rate_map(sc.null(), 4).mean_rate == rm.mean_rate  # the null shares the segment
    assert S.simulate(sc, 4).sequence_length == length


def experiment_grids():
    # The recommendations sets: unique names that parse back, every setting's
    # null in its own set, and the replicates of the scenario without the
    # setting (opts and exp are not in the seeds: paired).
    import dataclasses

    # msprime: 8 panels of 17; dom: 4 panels of 4 (x1: dom at 4 settings).
    sizes = {"x1": 8 * 17 * 5 + 4 * 4 * 4, "x4": 8 * 17 * 3, "x5": (8 * 17 + 4 * 4) * 5}
    for exp, f in S.EXPERIMENTS.items():
        g = f()
        names = [sc.name for sc in g]
        assert len(names) == len(set(names)), exp
        assert all(n.endswith("-" + exp) for n in names), exp
        for sc in g:
            assert S.by_name(sc.name) == sc
            if exp != "x7":  # x7 judges against the genome's null (x7_maps)
                assert sc.null() in g and sc.null().opts == sc.opts and sc.null().cutoff == sc.cutoff
            assert not sc.opts or sc.opts in S.OPTS
            plain = dataclasses.replace(sc, opts="", exp="", cutoff=None)
            assert sc.seeds(3) == plain.seeds(3)
        if exp in sizes:
            assert len(g) == sizes[exp], (exp, len(g))
    x3 = S.x3_grid()
    # xp 5 sweeps and 2 weak ones, xpmig and xpold 3 each, plus a null each:
    # 16 per (rates, size), 64 in all, each at the default, 4 cutoffs and 6 options.
    assert len(x3) == 64 * 11, len(x3)
    assert S.by_name("xp-chicken-n100-hard-s0.0025-t2000-oalt-x3").null().name == "xp-chicken-n100-neutral-oalt-x3"
    assert all(sc.flank == S.FLANK and sc.is_xp for sc in x3)
    assert S.by_name("xp-human-n100-hard-s0.01-t1500-ome200-x3").opts == "me200"
    assert S.by_name("const-chicken-n1000-neutral-c0.1-x1").flank == S.FLANK
    assert S.by_name("dom-human-n100-neutral-c0.3-x1").flank == 0
    assert S.OPTS["w800"] == ["--h12-window", "800", "--h12-step", "100"]


def x7_maps():
    # x7: per map setting, rmap_grid's 60 one-population scenarios,
    # msprime's two populations neutral on 7 maps, SLiM xp nulls on u and d and
    # 2 sweeps on 6 maps, per size; every set's genome null (u or d) in the
    # grid.
    g = S.x7_grid()
    assert len(g) == len(S.X7_GMAPS) * (len(S.rmap_grid()) + 2 * (7 + 2 + 12)), len(g)
    names = {sc.name for sc in g}
    genome = {m: "u" for m in S.RMAPS_SYNTHETIC} | {m: "d" for m in S.RMAPS_REAL}
    for sc in g:
        null = S.Scenario(sc.demography, sc.rates, sc.n_hap, "neutral", flank=sc.flank,
                          rmap=genome[sc.rmap], gmap=sc.gmap, exp="x7")
        assert null.name in names, sc.name
    sw = S.by_name("xp-human-n100-hard-s0.005-t1000-mdlo-gt-x7")
    assert sw.is_slim and sw.is_xp and sw.rmap == "dlo" and sw.gmap == "t"
    # The map is in the SLiM run's name (its own runs), the map given to houki is not.
    from evaluation import slim as SL

    assert SL.base_name(sw) == "xp-hard-s0.005-t1000-mdlo-flank1000000"
    assert SL.base_name(S.by_name("xp-human-n1000-hard-s0.005-t1000-mdlo-x7")) == SL.base_name(sw)
    # Without a map the SLiM names stay those of the earlier runs.
    assert S.Scenario("xp", "human", 100, "hard", s=0.01, t_intro=1500).clean_name == "xp-human-n100-hard-s0.01-t1500"
    # msprime's two populations: A's individuals first, then B's.
    sp = S.by_name("split-human-n100-neutral-mhot-gs-x7")
    assert sp.is_xp and not sp.is_slim
    ts = S.simulate(sp, 0)
    pops = [ts.node(u).population for u in ts.samples()]
    a = ts.population(pops[0]).metadata["name"]
    assert a == "A" and pops[:100] == [pops[0]] * 100 and pops[100] != pops[0] and len(pops) == 200
    # SLiM's map file: one line per interval, ends 0-based, the last L - 1.
    rm = S.rate_map(sw, 7)
    lines = SL.map_lines(rm).splitlines()
    assert int(lines[-1].split()[0]) == S.LENGTH + 2 * S.FLANK - 1
    ends = [int(x.split()[0]) for x in lines]
    assert ends == sorted(set(ends))


def main():
    tests = [
        experiment_grids,
        x7_maps,
        rmap_grid,
        thinning_grid,
        cutoff_bottleneck_grid,
        names_are_unique_and_parse_back,
        seeds_are_stable,
        replicates_are_deterministic,
        sweeps_cut_diversity_at_the_site,
        vcf_is_phased_and_sorted,
    ]
    for t in tests:
        t()
    print(f"OK: {len(tests)} scenario tests passed")


if __name__ == "__main__":
    main()
