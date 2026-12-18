#!/usr/bin/env python3
"""Self-test of E27's cells (prototype/evaluation/chicken/e27.py). Runs in
`make check`, a few seconds.

    python3 -I prototype/evaluation/chicken/test_e27.py
"""

import dataclasses
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402

from evaluation.chicken import e27 as E  # noqa: E402


def cell_parameters_follow_the_axes():
    c = E.Cell(ne=100_000, theta=0.005, r_mu=3, two_ns=10_000, k=20)
    assert math.isclose(c.mu, 1.25e-8) and math.isclose(c.r, 3.75e-8) and math.isclose(c.s, 0.05)
    # rho of a region k reaches long depends on 2Ns and k only.
    assert math.isclose(c.rho, 2 * 20 * 10_000 / math.log(10_000), rel_tol=1e-4)
    d = E.Cell(ne=1_000_000, theta=0.002, r_mu=15, two_ns=10_000, k=20)
    assert math.isclose(d.rho, c.rho, rel_tol=1e-4)
    assert c.null().neutral and c.null().length == c.length and c.null().name != c.name


def sweep_dt_bounds_events_per_step():
    # The lost sweeps of 2026-12-08: dt 1e-6 at rho 43k, 200 haplotypes.
    for c in E.pilot_cells():
        dt = E.sweep_dt(c)
        assert dt <= 1 / (40 * c.ne)
        assert c.n_hap * c.rho * dt <= E.DT_EVENTS * (1 + 1e-9), c.name


def sweeps_leave_a_footprint():
    """A complete sweep cuts diversity within one reach in every replicate
    (with the old dt, long regions lost sweeps outright)."""
    c = E.Cell(ne=100_000, theta=0.005, r_mu=10, two_ns=1_000, k=10)

    def near(cell, rep):
        ts = E.simulate(cell, rep)
        pos = ts.tables.sites.position
        return np.sum(np.abs(pos - cell.site) <= cell.reach)

    neutral = np.mean([near(c.null(), r) for r in range(10)])
    ratios = np.array([near(c, r) for r in range(10)]) / neutral
    assert ratios.max() < 0.95, ratios


def village_history_follows_the_demes_file():
    c = E.chicken(11, 3_000, 200, neutral=True)
    dem = E.demography(c)
    sizes = {t: dem.debug().population_size_trajectory([t])[0][0]
             for t in (0, 6_989, 6_991, 12_376, 12_378, 200_000, 2_000_000)}
    assert sizes == {0: 152_156, 6_989: 152_156, 6_991: 51_687, 12_376: 51_687,
                     12_378: 137_774, 200_000: 870_000, 2_000_000: 310_000}, sizes
    # Expected pi (2 mu E[T2]). msprime's debug() is accurate for the one-
    # population histories but 11% low for the two-population graph (0.00305
    # against 0.00342 simulated, 2026-12-08), so that one is simulated.
    # Wang et al. report 0.0031; the graph's PSMC sizes are read by eye.
    import msprime

    pi = {h: 2 * E.MU_CHICKEN * E.demography(dataclasses.replace(c, history=h)).debug()
          .mean_coalescence_time({"pop": 2}) for h in ("village", "const400k")}
    assert abs(pi["village"] - 0.00339) < 0.00003 and abs(pi["const400k"] - 0.00306) < 0.00003, pi
    gf = E.demography(dataclasses.replace(c, history="village_gf"))
    t2 = [ts.first().tmrca(0, 1) for ts in msprime.sim_ancestry(
        {"DOM": 1}, demography=gf, num_replicates=5_000, random_seed=11)]
    assert abs(2 * E.MU_CHICKEN * np.mean(t2) - 0.00342) < 0.0001, np.mean(t2)


def village_grid_is_consistent():
    cells = E.village_cells()
    names = [c.name for c in cells]
    assert len(names) == len(set(names))
    have = set(names)
    for c in cells:
        assert E.fits(c), c.name
        if not c.neutral:
            assert c.history == "village"
            # Soft, partial and aged sweeps share the hard sweep's null.
            for h in E.NULL_HISTORIES:
                assert c.null(h).name in have and c.null(h).length == c.length
    # r/mu 11, 18, 52 are the three r classes 2.1e-8, 3.4e-8, 9.9e-8.
    assert [round(E.chicken(r, 3_000, 200).r, 10) for r in E.R_CLASSES] == [2.1e-8, 3.44e-8, 9.93e-8]


def sweeps_end_within_the_last_epoch():
    """msprime refuses a sweep that meets a size change; the grid's longest
    sweep (2Ns 3,000, hard, complete) never does. At 2Ns 2,000 one of 200
    replicates did (2026-12-08): no longer in the grid."""
    c = dataclasses.replace(E.chicken(11, 3_000, 200), k=0.05)
    for rep in range(200):
        E.simulate(c, rep)
    assert not E.fits(dataclasses.replace(c, two_ns=2_000))


def slim_constants_follow_the_history():
    c = dataclasses.replace(E.chicken(11, 3_000, 200), q=10, t_intro=10_000)
    a = E.slim_args(c)
    # 10,000 generations ago is DOM's 51,687 epoch; it ends 6,990 ago.
    assert a["MODE"] == "present" and a["TOTAL"] == 1_000 and a["N0"] == 5_169
    assert a["CT"] == [302] and a["CN"] == [15_216]
    # msprime's s (homozygote 1 + s, heterozygote 1 + s/2), times q.
    assert math.isclose(a["SEL"], c.s * 10) and math.isclose(a["R"], c.r * 10)
    # An origin at the epoch's boundary runs in the younger epoch throughout
    # (2026-12-09: it ran at 51,687, seen as too few sites in the cost table).
    b = E.slim_args(dataclasses.replace(c, t_intro=E.LAST_EPOCH))
    assert b["TOTAL"] == 699 and b["N0"] == 15_216 and b["CT"] == []
    f = E.slim_args(dataclasses.replace(c, t_intro=0, age=3_000))
    assert f["MODE"] == "freq" and f["N0"] == 15_216 and f["MAXT"] == 399 and f["AGE"] == 300
    # The null of a present-mode cell is SLiM's, one for every origin and q;
    # of a freq-mode cell, msprime's.
    null = c.null()
    assert null.q == E.SLIM_Q and null.t_intro == E.NULL_INTRO and E.fits(null)
    assert dataclasses.replace(c, q=1, t_intro=3_000).null() == null
    assert dataclasses.replace(c, t_intro=0).null().q == 0


def slim_replicates_run():
    """Short regions at q 50: a freq-mode sweep fixes within the last epoch;
    a present-mode sweep and its null run through the size change."""
    base = dataclasses.replace(E.chicken(11, 3_000, 20), k=0.5, q=50)
    ts, info = E.simulate_slim(base, 0)
    assert info["FREQ"] == "1.0" and int(info["TICKS"]) * 50 < E.LAST_EPOCH
    assert ts.num_samples == 20 and ts.num_sites > 0
    old = dataclasses.replace(base, t_intro=10_000)
    for c, ticks in ((old, 200), (old.null(), E.NULL_INTRO // E.SLIM_Q)):
        ts, info = E.simulate_slim(c, 0)
        assert int(info["TICKS"]) == ticks and ts.num_samples == 20, info


def xp_constants_and_recapitation_follow_the_graph():
    c = dataclasses.replace(E.chicken(11, 3_000, 20), history="village_xp", q=10, t_intro=10_000)
    a = E.slim_args(c)
    # 10,000 ago: GGS 154,433 (after 10,279), migration of the 10,279-6,990
    # epoch, then the last one's from 6,990 on; SLiM's rates are forward.
    assert a["N1"] == 15_443 and a["CT1"] == [] and a["MT"] == [1, 302]
    assert np.allclose(a["M01"], [1.46e-5, 1.74e-4]) and np.allclose(a["M10"], [1.49e-5, 8.97e-5])
    assert not E.fits(dataclasses.replace(c, t_intro=E.SPLIT + 1)) and not E.fits(dataclasses.replace(c, q=0))
    # The recapitation model at q 10 (from 10 generations ago) against the
    # graph: mean coalescence times x q within DOM and between DOM and GGS.
    import msprime
    import tskit

    t = tskit.TableCollection(sequence_length=1)
    t.populations.metadata_schema = tskit.MetadataSchema.permissive_json()
    for name in ("p0", "p1"):
        t.populations.add_row(metadata={"name": name})
    t.nodes.add_row(time=1, population=0, flags=tskit.NODE_IS_SAMPLE)
    ours = E.xp_demography(t.tree_sequence(), 10)
    full = msprime.Demography.from_demes(E._graph())

    def mean_t(dem, samples, q):  # two haploid samples
        return q * np.mean([ts.first().tmrca(0, 1) for ts in msprime.sim_ancestry(
            samples, ploidy=1, demography=dem, num_replicates=3_000, random_seed=5)])

    for mine, theirs in (({"p0": 2}, {"DOM": 2}), ({"p1": 2}, {"GGS": 2}),
                         ({"p0": 1, "p1": 1}, {"DOM": 1, "GGS": 1})):
        x, y = mean_t(ours, mine, 10), mean_t(full, theirs, 1)
        assert abs(x / y - 1) < 0.06, (mine, x, y)
    ts, info = E.simulate_slim(dataclasses.replace(c, k=0.5, q=50), 0)
    assert ts.num_samples == 40 and int(info["TICKS"]) == 200, info


def line_constants_follow_the_profile():
    c = E.line(11, 50, 50, 0.2, 100, start_freq=0.05)
    assert math.isclose(c.s, 0.2) and math.isclose(c.mu, E.MU_CHICKEN) and c.two_ns == 20
    # The region: k reaches of 1 / (r t_line), 9.5 Mb at r 2.1e-8 and 50
    # generations.
    assert math.isclose(c.reach, 1 / (c.r * 50)) and abs(c.length - 9_520_000) < 10_000
    a = E.slim_args(c)
    # The breed from tick 1, the line's first generation at tick 201 with
    # the allele, the present at tick 250.
    assert a["N0"] == E.BREED_N and a["CT"] == [201] and a["CN"] == [50] and a["INTRO"] == 201
    assert a["MODE"] == "present" and a["TOTAL"] == 250 and math.isclose(a["SEL"], 0.2) and a["F0"] == 0.05
    assert math.isclose(a["R"], c.r) and E.fits(c)
    # The line must hold the panel; SLiM runs it unscaled.
    assert not E.fits(dataclasses.replace(c, n_hap=200)) and not E.fits(dataclasses.replace(c, q=10))
    # One null for every s and start frequency of a (r, Ne, t_line, n).
    null = c.null()
    assert null.neutral and E.fits(null) and null.length == c.length and null.name.startswith("line50-")
    assert E.line(11, 50, 50, 0.02, 100).null() == null and E.slim_args(null)["SEL"] == 0
    assert E.line(11, 50, 100, 0.02, 100).null() != null
    # Every other grid keeps the allele at tick 1.
    assert E.slim_args(dataclasses.replace(E.chicken(11, 3_000, 20), q=10, t_intro=5_000))["INTRO"] == 1
    assert E.base_stat("xpehh_ggs") == "xpehh" and E.base_stat("uihs") == "uihs"


def line_region_keeps_the_scored_zone_off_the_edges():
    """k from 10 up, so that one reach about the site is LINE_EDGE (1 Mb
    of --max-extend and a margin) from either end."""
    ks = {}
    for r_mu in E.R_CLASSES:
        for t_c in (50, 100):
            c = E.line(r_mu, 200, t_c, 0.05, 100)
            assert c.k == int(c.k) >= 10 and c.length / 2 - c.reach >= E.LINE_EDGE - 2, c.name
            assert c.k == 10 or c.length / 2 - c.reach < E.LINE_EDGE + c.reach / 2 + 2, c.name
            ks[(r_mu, t_c)] = c.k
    # r/mu 11 at t_c 50: 0.95 Mb reaches, k 10 is plenty; r/mu 52 at 100: 0.1 Mb.
    assert ks[(11, 50)] == 10 and ks[(52, 100)] == 27, ks


def drifting_allele_is_neutral_until_the_line():
    """A line's drifting allele arises in the breed's founders and is
    neutral until the line's founding: with the same seeds its frequency
    there does not depend on s. The placed copies start at start_freq."""
    base = dataclasses.replace(E.line(52, 1_000, 50, 0.05, 40, start_freq=0.2, drift=True), k=0.1)
    strong = dataclasses.replace(base, two_ns=2 * base.ne * 0.5)
    a = E.slim_args(base)
    assert a["INTRO"] == 1 and a["SEL_FROM"] == E.BREED_T + 1 and "-drift" in base.name
    assert E.slim_args(dataclasses.replace(base, drift=False))["INTRO"] == E.BREED_T + 1
    seeds = E.slim_seeds
    try:
        E.slim_seeds = lambda c, rep: (7, 1, 2, 3)
        x, y = E.forward(base, 0)[1], E.forward(strong, 0)[1]
        placed = E.forward(dataclasses.replace(base, drift=False), 0)[1]
    finally:
        E.slim_seeds = seeds
    assert x["FREQ0"] == y["FREQ0"] and float(x["FREQ0"]) != 0.2 and x["FREQ"] != y["FREQ"], (x, y)
    assert x["TICKS"] == y["TICKS"] == "250" and float(placed["FREQ0"]) == 0.2, placed
    # Drift needs standing variation; the line's null has none.
    assert not E.fits(dataclasses.replace(base, start_freq=0.0)) and not base.null().drift
    assert not E.fits(dataclasses.replace(E.village_slim_cells()[0], drift=True))


def line_runs_and_joins_dom():
    """SLiM's breed and line against Wright-Fisher, the recapitation
    against the demes graph, then one whole replicate."""
    import msprime
    import pyslim
    import tskit

    # Forward: a pair of line haplotypes coalesces before the breed's
    # founders with probability 1 - (1 - 1/2N_c)^(t_c - 1) (1 - 1/600)^201
    # (the line's first generation has the breed as parents). Pairs at
    # loci 50 kb apart over 10 Mb, three runs.
    null = E.line(52, 50, 50, 0.2, 20).null()
    null = dataclasses.replace(null, k=10_000_000 * null.r * null.t_line)
    share = []
    for rep in range(3):
        ts, info = E.forward(null, rep)
        top = ts.max_root_time
        assert top == E.BREED_T + 50 and info["TICKS"] == "250"
        nodes = np.concatenate([ts.individual(i).nodes for i in pyslim.individuals_alive_at(ts, 0)])
        rng = np.random.default_rng(rep)
        for x in np.arange(25_000, null.length, 50_000):
            tree = ts.at(x)
            for u, v in rng.permutation(nodes)[:40].reshape(20, 2):
                m = tree.mrca(u, v)
                share.append(m != tskit.NULL and tree.time(m) < top)
    expect = 1 - (1 - 1 / 100) ** 49 * (1 - 1 / (2 * E.BREED_N)) ** 201
    assert abs(np.mean(share) - expect) < 0.04, (np.mean(share), expect)
    # Standing variation: the copies are placed in the line's first
    # generation, 49 generations before the present.
    ts, info = E.forward(E.line(52, 50, 50, 0.2, 20, start_freq=0.2), 0)
    assert {m.time for m in ts.mutations()} == {49.0}
    assert {m.metadata["mutation_list"][0]["slim_time"] for m in ts.mutations()} == {201}
    # Recapitation: the founders are a sample of DOM at their time, DOM and
    # GGS samples start at the present. Mean coalescence times against the
    # graph with the same samples.
    top = 250.0
    t = tskit.TableCollection(sequence_length=1)
    t.time_units = "generations"
    t.populations.metadata_schema = tskit.MetadataSchema.permissive_json()
    for name in ("p0", "DOM", "GGS"):
        t.populations.add_row(metadata={"name": name})
    ours = E.line_demography(top)
    full = msprime.Demography.from_demes(E._graph())

    def sims(dem, pair, n, **kw):  # pair: ((population, time), (population, time))
        if dem is full:
            kw["samples"] = [msprime.SampleSet(1, population=p, time=tt, ploidy=1) for p, tt in pair]
        else:
            tab = t.copy()
            for p, tt in pair:
                tab.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=tt, population=("p0", "DOM", "GGS").index(p))
            kw["initial_state"] = tab
        return msprime.sim_ancestry(demography=dem, num_replicates=n, random_seed=5, **kw)

    for pair in ((("p0", top), ("p0", top)), (("p0", top), ("DOM", 0)), (("p0", top), ("GGS", 0)),
                 (("DOM", 0), ("DOM", 0)), (("DOM", 0), ("GGS", 0)), (("GGS", 0), ("GGS", 0))):
        theirs = tuple(("DOM" if p == "p0" else p, tt) for p, tt in pair)
        x, y = (np.mean([ts.first().tmrca(0, 1) for ts in sims(d, pr, 3_000)])
                for d, pr in ((ours, pair), (full, theirs)))
        assert abs(x / y - 1) < 0.06, (pair, x, y)
    # Those means are ANC's (~900k generations). Which population the
    # founders join shows before the split: 5.6% of founder-DOM pairs
    # coalesce there, 0.6% of founder-GGS pairs (20,000 pairs each).
    for other, expect in (("DOM", 0.056), ("GGS", 0.006)):
        pair = (("p0", top), (other, 0))
        x = np.mean([ts.first().mrca(0, 1) != tskit.NULL
                     for ts in sims(ours, pair, 10_000, end_time=E.SPLIT)])
        assert abs(x - expect) < max(0.01, expect / 2), (pair, x)
    # A whole replicate: n_hap haplotypes each of the line, DOM and GGS.
    c = dataclasses.replace(E.line(52, 50, 50, 0.2, 20), k=0.1)
    ts, info = E.simulate_slim(c, 0)
    # The line's 20 haplotypes, then LINE_REF each of DOM and GGS.
    n = 20 + 2 * E.LINE_REF
    assert ts.num_samples == n and ts.num_individuals == n // 2 and ts.num_sites > 0, info
    assert int(info["TICKS"]) == 250


def slim_grids_are_consistent():
    for make, history in ((E.village_slim_cells, "village"), (E.village_xp_cells, "village_xp")):
        cells = make()
        names = [c.name for c in cells]
        assert len(names) == len(set(names))
        have = set(names)
        for c in cells:
            assert E.fits(c) and c.history == history and c.q and c.t_intro, c.name
            assert c.null().name in have and c.null().length == c.length
            if history == "village_xp":
                assert c.t_intro <= E.SPLIT and (c.local or c.neutral)
        assert all(c.q == E.SLIM_Q for c in cells)
    # The first village_xp run (selected in GGS too): the same nulls and seeds.
    local = [c for c in E.village_xp_cells() if not c.neutral]
    shared = [c for c in E.village_xp_shared_cells() if not c.neutral]
    assert [dataclasses.replace(c, local=False) for c in local] == shared
    assert all(c.name.endswith("-local") and c.name[:-6] == d.name and c.null() == d.null()
               and E.slim_seeds(c, 3) == E.slim_seeds(d, 3) for c, d in zip(local, shared))
    assert E.slim_args(local[0])["LOCAL"] == 1 and E.slim_args(shared[0])["LOCAL"] == 0
    assert not E.fits(dataclasses.replace(E.village_slim_cells()[0], local=True))
    # The q-check: a cell of village_slim and its null, and the cell at other q.
    q10, null, *others = E.qcheck_cells()
    slim = {c.name for c in E.village_slim_cells()}
    assert q10.name in slim and null.name in slim and [c.q for c in others] == [1, 5]
    assert all(E.fits(c) and c.null() == null and dataclasses.replace(c, q=10) == q10 for c in others)
    # Scaled, a cell keeps 2Ns, 4Nr L and 4Nmu: SLiM's constants at q 10.
    c = next(c for c in E.village_slim_cells() if c.two_ns == 1_000 and c.t_intro == 5_000 and c.q == 10)
    a = E.slim_args(c)
    assert a["N0"] == 15_216 and a["TOTAL"] == 500 and a["CT"] == []
    assert math.isclose(2 * a["N0"] * a["SEL"], 1_000, rel_tol=1e-4)
    assert math.isclose(4 * a["N0"] * a["R"] * a["L"], c.rho, rel_tol=1e-4)


def recapitation_model_keeps_the_forward_run():
    """SMC' and Hudson recapitate the same SLiM run: the model is in the
    name, not in the seeds; the line alone takes a model."""
    smc = E.line(11, 1_000, 50, 0.0, 100).null()  # SMC' by default
    c = dataclasses.replace(smc, recap="")
    assert smc.name == c.name + "-smc" and smc.seed_name == c.name == c.seed_name
    assert E.slim_seeds(smc, 3) == E.slim_seeds(c, 3) and smc.seeds(3) == c.seeds(3)
    assert E.fits(smc) and not E.fits(dataclasses.replace(E.village_slim_cells()[0], recap="smc"))
    cells = E.recapcheck_cells()
    assert len({x.name for x in cells}) == len(cells) == 2 * len(E.RECAPCHECK)
    assert all(E.fits(x) and x.neutral for x in cells)
    pilot = E.linepilot_cells()
    assert len({x.name for x in pilot}) == len(pilot) == 4 * len(E.LINEPILOT)
    assert all(E.fits(x) and x.recap == "smc" for x in pilot)
    assert {x.k for x in pilot if x.r_mu == 52} == {15, 30} and {x.k for x in pilot if x.r_mu == 11} == {10, 20}
    # A short region: both models run, and share the line's part.
    short = dataclasses.replace(E.line(52, 50, 50, 0.2, 20, recap=""), k=0.1)
    a, _ = E.simulate_slim(short, 0)
    b, _ = E.simulate_slim(dataclasses.replace(short, recap="smc"), 0)
    assert a.num_samples == b.num_samples == 20 + 2 * E.LINE_REF
    top = E.BREED_T + short.t_line  # SLiM's nodes: the line and the breed, population 0
    young = lambda ts: sorted(round(n.time, 6) for n in ts.nodes() if n.population == 0 and 0 < n.time < top)
    assert young(a) == young(b)
    # houki keeps no locus in a monomorphic panel and writes nothing.
    assert all(len(v) == 0 for v in E.R.parse("", ["pos", "freq", "ihs"]).values())


def local_sweep_stays_in_dom():
    """With selection in DOM only, migrant copies stay rare in GGS; with
    it in both, they sweep there too (the same forward-run seeds)."""
    import pyslim

    c = dataclasses.replace(E.chicken(11, 6_000, 20), history="village_xp", q=50, t_intro=6_990,
                            k=1, local=True)
    assert E.fits(c)

    def freqs(c):
        ts, info = E.forward(c, 0)
        alive = pyslim.individuals_alive_at(ts, 0)
        site = next(s for s in ts.sites() if s.mutations)
        out = []
        for p in (0, 1):
            ind = alive[ts.individual_populations[alive] == p]
            sub = ts.simplify(np.concatenate([ts.individual(i).nodes for i in ind]), filter_sites=False)
            out.append(float((next(sub.variants(left=site.position, right=site.position + 1)).genotypes > 0).mean()))
        assert math.isclose(out[0], float(info["FREQ"]), abs_tol=1e-5), (out, info)  # SLiM prints 6 digits
        return out

    (dom_l, ggs_l), (dom_s, ggs_s) = freqs(c), freqs(dataclasses.replace(c, local=False))
    assert dom_l > 0.9 and dom_s > 0.9 and ggs_l < 0.05 and ggs_s > 0.5, (dom_l, ggs_l, dom_s, ggs_s)


def line_grid_is_consistent():
    cells = E.line_cells()
    names = [c.name for c in cells]
    assert len(names) == len(set(names)) == 348  # 6 (t_c, r) x (N_c 50: 7, 200: 3 x 10, 1,000: 3 x 7)
    have = set(names)
    for c in cells:
        assert E.fits(c) and c.nested and c.recap == "smc" and c.n_hap <= 2 * c.ne, c.name
        assert c.null().name in have and c.null().nested
        assert E.slim_seeds(c, 2) == E.slim_seeds(dataclasses.replace(c, n_hap=100), 2)
    sweeps = [c for c in cells if not c.neutral]
    assert {c.start_freq for c in sweeps} == {0, E.LINE_F0}
    assert {c.ne for c in sweeps if c.start_freq and not c.drift} == {E.LINE_PLACED_NC}
    assert {(c.ne, c.n_hap) for c in cells} == {(50, 100), (200, 100), (200, 200), (200, 400),
                                                (1_000, 100), (1_000, 200), (1_000, 400)}
    # Simulations: one per cell and chunk whatever the panel.
    assert len({E.simulated_cell(c) for c in cells}) == 6 * (7 + 7 + 3 + 7)


def nested_panels_share_one_simulation():
    """run_chunk simulates nested panels once; a panel cut from it is the
    one run_replicate gives alone, its haplotypes the first of the larger
    panel's, its sites those segregating in it."""
    c400 = dataclasses.replace(E.line(52, 200, 50, 0.2, 400, nested=True), k=0.1)
    c100 = dataclasses.replace(c400, n_hap=100)
    assert E.simulated_cell(c100) == c400 and E.slim_seeds(c100, 0) == E.slim_seeds(c400, 0)
    sims, got = [], {}
    real = E.simulate_replicate, E.scan_replicate, E.write_chunk

    def sim(c, rep):
        sims.append((c.name, rep))
        return real[0](c, rep)

    def scan(binary, c, ts, info, t_sim, stats):
        return {"ts": ts, "freq": float(info["FREQ"])}

    try:
        E.simulate_replicate, E.scan_replicate = sim, scan
        E.write_chunk = lambda rows, first, last, path, stats: got.__setitem__(path, rows)
        E.run_chunk(None, [c100, c400], 0, 1, ["a", "b"])
        assert sims == [(c400.name, 0)], sims
        alone = E.run_replicate(None, c100, 0)
    finally:
        E.simulate_replicate, E.scan_replicate, E.write_chunk = real
    small, big = got["a"][0]["ts"], got["b"][0]["ts"]
    assert small.num_samples == 100 + 2 * E.LINE_REF and big.num_samples == 400 + 2 * E.LINE_REF
    assert np.array_equal(alone["ts"].tables.sites.position, small.tables.sites.position)
    assert set(small.tables.sites.position) <= set(big.tables.sites.position)
    g = small.genotype_matrix()
    assert small.num_sites > 0 and (g.min(axis=1) != g.max(axis=1)).all()
    # The first 100 haplotypes of the large panel carry the small panel's alleles.
    pos = small.tables.sites.position
    gb = big.genotype_matrix()[np.isin(big.tables.sites.position, pos)]
    keep = np.r_[np.arange(100), np.arange(400, big.num_samples)]
    assert np.array_equal(gb[:, keep], g)


def line_misspecified_null_is_the_village():
    """A line's misspecified null: the line's region and sample layout, the
    demes graph without breed or line, one for every N_c, s and start
    frequency; nested panels cut from one msprime simulation."""
    c = E.line(11, 50, 50, 0.2, 100, start_freq=0.05, drift=True, nested=True)
    mis = c.null("village")
    assert mis.neutral and E.fits(mis) and mis.history == "village_line" and mis.q == 0
    assert mis.length == c.length and mis.site == c.site and math.isclose(mis.r, c.r)
    assert math.isclose(mis.mu, E.MU_CHICKEN) and mis.recap == "smc" and mis.nested
    assert mis.name.startswith("village_line50-") and mis.name != c.null().name
    assert E.line(11, 1_000, 50, 0.02, 100, nested=True).null("village") == mis
    assert E.line(11, 1_000, 100, 0.02, 100, nested=True).null("village") != mis
    assert E.simulated_cell(mis).n_hap == 400
    assert E.simulated_cell(dataclasses.replace(mis, n_hap=200)) == E.simulated_cell(mis)
    try:
        c.null("const400k")
        raise AssertionError("a line has no const400k null")
    except ValueError:
        pass
    cells = E.line_village_cells()
    assert len({x.name for x in cells}) == len(cells) == 18
    assert len({E.simulated_cell(x) for x in cells}) == 6
    line_nulls = {x.null("village").name for x in E.line_cells() if not x.neutral}
    assert line_nulls == {x.name for x in cells}
    # A short replicate: the panel and the DOM references from DOM, then GGS.
    short = dataclasses.replace(mis, k=0.02)
    top = E.simulated_cell(short)
    ts, _, _ = E.simulate_replicate(top, 0)
    pops = {p.metadata["name"]: p.id for p in ts.populations()}
    sp = ts.tables.nodes.population[ts.samples()]
    assert ts.num_samples == 400 + 2 * E.LINE_REF and ts.num_sites > 0
    assert (sp[: 400 + E.LINE_REF] == pops["DOM"]).all() and (sp[400 + E.LINE_REF:] == pops["GGS"]).all()
    small = E.line_panel(ts, 400, 100)
    assert small.num_samples == 100 + 2 * E.LINE_REF
    g = small.genotype_matrix()
    assert (g.min(axis=1) != g.max(axis=1)).all()
    gb = ts.genotype_matrix()[np.isin(ts.tables.sites.position, small.tables.sites.position)]
    assert np.array_equal(gb[:, np.r_[np.arange(100), np.arange(400, ts.num_samples)]], g)


def line_constant_null_matches_its_diversity():
    """A line's second misspecified null: a constant size with the line's
    expected diversity, the line's panel only, over the line's region."""
    c = E.line(11, 200, 50, 0.2, 100, start_freq=0.05, drift=True, nested=True)
    mis = c.null("const")
    assert mis.neutral and E.fits(mis) and mis.history == "const_line" and mis.q == 0
    assert mis.length == c.length and mis.site == c.site and math.isclose(mis.r, c.r)
    assert math.isclose(mis.mu, E.MU_CHICKEN) and mis.name.startswith("const_line50-")
    # DOM's diversity, less 1 / 2N per generation in the breed and the line.
    pi = E.PI_DOM * (1 - 1 / 600) ** 200 * (1 - 1 / 400) ** 50
    assert abs(mis.ne - pi / (4 * E.MU_CHICKEN)) < 1 and 280_000 < mis.ne < 290_000
    assert E.line(11, 200, 50, 0.02, 100, nested=True).null("const") == mis
    assert E.line(11, 50, 50, 0.02, 100, nested=True).null("const").ne < mis.ne
    cells = E.line_const_cells()
    assert len({x.name for x in cells}) == len(cells) == 42
    assert len({E.simulated_cell(x) for x in cells}) == 18
    line_nulls = {x.null("const").name for x in E.line_cells() if not x.neutral}
    assert line_nulls == {x.name for x in cells}
    # A short replicate: the panel only, sites segregating in the cut.
    top = E.simulated_cell(dataclasses.replace(mis, k=0.02))
    ts, _, _ = E.simulate_replicate(top, 0)
    assert ts.num_samples == 400 and ts.num_populations == 1 and ts.num_sites > 0
    small = E.line_panel(ts, 400, 100)
    g = small.genotype_matrix()
    assert small.num_samples == 100 and (g.min(axis=1) != g.max(axis=1)).all()


def ixworth_grid_is_consistent():
    """Profile D's cells: every one fits, the misspecified nulls share the
    sweep's region and site, the SLiM constants place each case."""
    cells = E.ixworth_cells()
    assert len({c.name for c in cells}) == len(cells)
    for c in cells:
        assert E.fits(c), c.name
        if c.history == "ixworth" and not c.neutral:
            assert c.n_hap == E.IX_N and c.mu_scale == E.IX_C and math.isclose(c.s * 2 * E.IX_N2, c.two_ns)
            for h in E.IX_MISNULLS:
                m = c.null(h)
                assert m.length == c.length and m.site == c.site and m.mu_scale == 1, (c.name, h)
            assert c.null() in cells and all(c.null(h) in cells for h in E.IX_MISNULLS)
    s_tick, x_tick = E.IX_T - E.IX_T_SPLIT + 1, E.IX_T - E.IX_T_X + 1
    for case, expect in (("strain", (s_tick, 1, 1, s_tick, 0.0)), ("breed", (1, 0, -1, 1, 0.0)),
                         ("bonn", (1, 0, -1, x_tick - 1, E.IX_F0))):
        a = E.slim_args(E.ixworth(11, case, 0.2))
        assert (a["INTRO"], a["INTRO_POP"], a["SEL_POP"], a["SEL_FROM"], a["F0"]) == expect, case
        assert math.isclose(a["SEL"], 0.2) and math.isclose(a["R"], 11 * E.MU_CHICKEN)
    assert E.slim_args(E.ixworth(11, "breed", 0.2).null())["SEL"] == 0.0
    const = E.ixworth(11, "breed", 0.2).null("const")
    assert E.cell_stats(const, E.LINE_STATS) == tuple(st for st in E.LINE_STATS if st in E.STATS)
    assert abs(4 * const.ne * const.mu / E.IX_PI - 1) < 1e-3


def ixworth_forward_follows_the_history():
    """SLiM's profile D against msprime's discrete-time model of the same
    history (the fit's: Bonn at IX_N2, the strains, the breed): the share
    of pairs of Bonn haplotypes that coalesce after the breed's founding.
    Then the cases' alleles, and one whole replicate."""
    import msprime
    import pyslim
    import tskit

    null = dataclasses.replace(E.ixworth(52, "breed", 0.2).null(), k=1.0)
    null = dataclasses.replace(null, k=10_000_000 / null.reach)
    share = []
    for rep in range(3):
        ts, info = E.forward(null, rep)
        top = ts.max_root_time
        assert top == E.IX_T and info["TICKS"] == str(E.IX_T)
        alive = pyslim.individuals_alive_at(ts, 0)
        assert len(alive) == E.IX_N2C and set(ts.individual_populations[alive]) == {5}
        nodes = np.concatenate([ts.individual(i).nodes for i in alive])
        rng = np.random.default_rng(rep)
        for x in np.arange(25_000, null.length, 50_000):
            tree = ts.at(x)
            for u, v in rng.permutation(nodes)[:60].reshape(30, 2):
                m = tree.mrca(u, v)
                share.append(m != tskit.NULL and tree.time(m) < top)
    dem = msprime.Demography()
    dem.add_population(name="bonn", initial_size=E.IX_N2)
    strains = [f"S{i}" for i in range(4)]
    for name in strains:
        dem.add_population(name=name, initial_size=E.IX_NS, initially_active=False)
    dem.add_population(name="breed", initial_size=E.IX_NB, initially_active=False)
    dem.add_admixture(time=E.IX_T_X, derived="bonn", ancestral=strains, proportions=[0.25] * 4)
    dem.add_population_split(time=E.IX_T_SPLIT, derived=strains, ancestral="breed")
    sims = msprime.sim_ancestry(samples={"bonn": 1}, demography=dem, ploidy=2, end_time=E.IX_T,
                                model=msprime.DiscreteTimeWrightFisher(), num_replicates=20_000,
                                random_seed=3)
    expect = np.mean([t.first().num_roots == 1 for t in sims])
    # (a pair of one bird's haplotypes; SLiM's pairs are of any two)
    assert abs(np.mean(share) - expect) < 0.05, (np.mean(share), expect)
    # The cases' alleles: where and when they arise.
    small = 200_000
    for case, pop, when in (("strain", 1, E.IX_T_SPLIT - 1), ("breed", 0, E.IX_T - 1),
                            ("bonn", 0, E.IX_T - 1)):
        c = E.ixworth(52, case, 0.5)
        c = dataclasses.replace(c, k=small / c.reach)
        ts, info = E.forward(c, 0)
        muts = list(ts.mutations())
        # Simplification moves a mutation off a dropped node to the
        # descendants that carry it: its time keeps the origin, its node's
        # population only where the origin's node is kept.
        assert {m.time for m in muts} == {float(when)}, (case, {m.time for m in muts})
        kept = [m for m in muts if ts.node(m.node).time == m.time]
        assert {ts.node(m.node).population for m in kept} <= {pop}, case
        assert {m.metadata["mutation_list"][0]["slim_time"] for m in muts} == {E.IX_T - when}, case
        if case != "bonn":
            assert len(muts) == 1, (case, len(muts))
    # A whole replicate: the 49 birds, then LINE_REF each of DOM and GGS.
    c = E.ixworth(52, "strain", 0.5)
    c = dataclasses.replace(c, k=small / c.reach)
    ts, info = E.simulate_slim(c, 0)
    assert ts.num_samples == E.IX_N + 2 * E.LINE_REF and ts.num_sites > 0, info


def ixworth_map_follows_the_stretch():
    """A map stretch replaces the uniform r in SLiM and in the
    recapitation: no breakpoint where the map's rate is 0; a cell without
    a map keeps its name, seeds and SLiM constants."""
    import tempfile

    base = E.ixworth(52, "breed", 0.2).null()
    base = dataclasses.replace(base, k=200_000 / base.reach)
    assert base.length == 200_000 and "MAPFILE" not in E.slim_args(base)
    assert "-map" not in base.name and E.rate_map(base) == base.r
    old = E.MAP_DIR
    with tempfile.TemporaryDirectory() as d:
        E.MAP_DIR = pathlib.Path(d)
        try:
            (E.MAP_DIR / "t.txt").write_text(f"99999 {base.r * 4:.6e}\n199999 0.0\n")
            c = dataclasses.replace(base, map_name="t")
            assert c.name.endswith("-mapt") and c.seed_name != base.seed_name
            assert E.slim_args(c)["MAPFILE"] == str(E.MAP_DIR / "t.txt")
            assert math.isclose(E.rate_map(c).total_mass, base.r * 4 * 100_000)
            ts, info = E.simulate_slim(c, 0)
            bps = np.array(ts.breakpoints(as_array=True))
            assert bps[(bps > 0) & (bps < c.length)].max() <= 100_000, info
            assert ts.num_trees > 10, ts.num_trees
        finally:
            E.MAP_DIR = old


def ixworth_qtl_mode_selects_the_trait():
    """The selected trait of e27_ixworth.slim (QTL_N): its QTL arise in the
    breed's first generation, and truncation on a heritable trait moves the
    region's genetic value where breeding on noise (the same QTL, H2 near 0)
    leaves it to drift. Without QTL_N the run prints no RESPONSE."""
    import pyslim

    base = E.ixworth(52, "breed", 0.2).null()
    base = dataclasses.replace(base, k=200_000 / base.reach)
    ts, info = E.forward(base, 0)
    assert "RESPONSE" not in info and ts.num_mutations == 0, info
    orig = E.slim_args
    response = {}
    for h2 in (0.99, 1e-6):
        E.slim_args = lambda c, h2=h2: orig(c) | {"QTL_N": 20, "QTL_SHAPE": 0.0, "QTL_SHARE": 0.99,
                                                   "H2": h2, "TRUNC": 0.2}
        try:
            ts, info = E.forward(base, 0)
        finally:
            E.slim_args = orig
        # (a stacked mutation lists the QTL it carries again: count SLiM's ids)
        ids = {i for m in ts.mutations() for i in m.derived_state.split(",")}
        kinds = {(x["mutation_type"], x["slim_time"]) for m in ts.mutations() for x in m.metadata["mutation_list"]}
        assert 0 < len(ids) <= 20 and kinds == {(3, 1)}, (len(ids), kinds)
        assert len(pyslim.individuals_alive_at(ts, 0)) == E.IX_N2C
        response[h2] = float(info["RESPONSE"])
    # (in tick 1's genetic SDs; seeds 0-9: selected 4.4 to 8.0, noise -2.2 to 1.5)
    assert response[0.99] > 3 and abs(response[1e-6]) < 3, response


def main():
    tests = [cell_parameters_follow_the_axes, sweep_dt_bounds_events_per_step, sweeps_leave_a_footprint,
             village_history_follows_the_demes_file, village_grid_is_consistent,
             sweeps_end_within_the_last_epoch, slim_constants_follow_the_history,
             slim_replicates_run, xp_constants_and_recapitation_follow_the_graph,
             line_constants_follow_the_profile, line_runs_and_joins_dom, slim_grids_are_consistent,
             recapitation_model_keeps_the_forward_run, line_region_keeps_the_scored_zone_off_the_edges,
             drifting_allele_is_neutral_until_the_line, local_sweep_stays_in_dom,
             line_grid_is_consistent, nested_panels_share_one_simulation,
             line_misspecified_null_is_the_village, line_constant_null_matches_its_diversity,
             ixworth_grid_is_consistent, ixworth_forward_follows_the_history,
             ixworth_map_follows_the_stretch, ixworth_qtl_mode_selects_the_trait]
    for t in tests:
        t()
    print(f"OK: {len(tests)} E27 tests passed")


if __name__ == "__main__":
    main()
