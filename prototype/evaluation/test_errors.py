#!/usr/bin/env python3
"""Self-test of the error injection (prototype/evaluation/errors.py) and of the
runner of nSL's limit with errors (prototype/tune.py nsl-errors). Runs in
`make check` against target/release/houki.

    python3 -I prototype/evaluation/test_errors.py [BINARY]
"""

import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

import numpy as np  # noqa: E402

from evaluation import errors as E  # noqa: E402
from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

NAME = "const-human-n100-hard-f0.9-s0.05"


def rates_are_as_asked():
    rng = np.random.default_rng(1)
    h = (rng.random((4000, 200)) < 0.3).astype(np.int8)
    g0 = h[:, 0::2] + h[:, 1::2]
    het0 = (g0 == 1).sum()
    for rate in (0.001, 0.01):
        x = E.inject(h, f"g{rate}", np.random.default_rng(2))
        changed = np.mean((x[:, 0::2] + x[:, 1::2]) != g0)
        assert abs(changed - rate) < 0.2 * rate + 2e-4, (rate, changed)
    for rate in (0.01, 0.05):
        x = E.inject(h, f"p{rate}", np.random.default_rng(3))
        assert np.array_equal(x[:, 0::2] + x[:, 1::2], g0)  # genotypes kept
        # A switch shows as a change of relative phase between consecutive hets.
        flips = 0
        for i in range(100):
            het = np.flatnonzero(g0[:, i] == 1)
            rel = x[het, 2 * i] != h[het, 2 * i]
            flips += np.count_nonzero(rel[1:] != rel[:-1])
        assert abs(flips / het0 - rate) < 0.2 * rate, (rate, flips / het0)


def zero_rate_is_identity():
    sc = S.by_name(NAME)
    ts = S.simulate(sc, 0)
    vcf = R.vcf_bytes(ts)
    assert E.rewrite_vcf(vcf, ts.genotype_matrix()) == vcf
    assert E.rewrite_vcf(vcf, E.inject(ts.genotype_matrix(), "g0", np.random.default_rng(0))) == vcf


def paired_and_unphased_blind_to_switches(binary):
    # The error scenario has its clean scenario's replicate; phase switches
    # leave the unphased statistics exactly as they were, and change iHS.
    clean = S.by_name(NAME)
    err = S.by_name(NAME + "-errp0.05")
    assert err.seeds(3) == clean.seeds(3) and err.null().name == "const-human-n100-neutral-errp0.05"
    a = R.run_replicate(binary, clean, 0, stats=("uihs", "ihs"))
    b = R.run_replicate(binary, err, 0, stats=("uihs", "ihs"))
    assert np.array_equal(a["uihs"]["score"], b["uihs"]["score"])
    # (iHS's locus set may change too: EHH ends at other sites.)
    common, ia, ib = np.intersect1d(a["ihs"]["pos"], b["ihs"]["pos"], return_indices=True)
    assert len(common) > 10 and not np.array_equal(a["ihs"]["score"][ia], b["ihs"]["score"][ib])
    g = R.run_replicate(binary, S.by_name(NAME + "-errg0.01"), 0, stats=("uihs",))
    assert not np.array_equal(a["uihs"]["score"], g["uihs"]["score"])


def nsl_errors_runner(binary):
    # prototype/tune.py nsl-errors (bench/results/nsl_errors/NOTE.md): its clean
    # condition is `tune.py nsl`'s replicate (Tables 34 and 37) at every limit, every
    # condition changes what it should, switches leave unphased nSL as it was, the
    # combination's genotype part is g0.001's; and its reading rules.
    import dataclasses
    import tempfile

    import tune

    assert tune.NSLERR_CONDITIONS == ("none", *S.ERRORS, tune.COMBINED)
    sc = tune.nsl_sets("human", 100)[0]
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d) / "c.npz"
        tune.nslerr_chunk(binary, sc.name, "human", 100, 0, 1, str(p), (100, 200))
        z = R.load_chunk(p)
    keys = {k.rsplit(":", 1)[0] for k in z if k.count(":") == 3}
    assert keys == {f"{c}:{st}:{lim}" for st, cs in tune.NSLERR_STATS.items() for c in cs
                    for lim in (100, 200)}, keys
    for st in ("nsl", "unsl"):
        old = tune.nsl_chunk(binary, sc.name, "human", 100, [0], stat=st)
        for lim in (100, 200):
            assert np.array_equal(z[f"none:{st}:{lim}:score"], old[lim]["score"]), (st, lim)
            assert np.array_equal(z[f"none:{st}:{lim}:dac"] / 100, old[lim]["freq"]), (st, lim)
            assert np.array_equal(z[f"none:{st}:{lim}:rep"], old[lim]["rep"]), (st, lim)

    def moved(a, b):
        x, y = z[f"{a}:score"], z[f"{b}:score"]
        return len(x) != len(y) or not np.array_equal(x, y)
    assert moved("none:nsl:200", "none:nsl:100")
    for c in (*S.ERRORS, tune.COMBINED):
        assert moved(f"{c}:nsl:100", "none:nsl:100"), c
    assert moved(f"{tune.COMBINED}:nsl:100", "g0.001:nsl:100")
    for c in ("g0.001", "g0.01"):
        assert moved(f"{c}:unsl:100", "none:unsl:100"), c

    # Switches leave unphased nSL as it was (so it does not run them), and the
    # combination's genotypes are those of g0.001 (so unphased nSL reads g0.001 for it).
    ts = S.simulate(sc, 0)
    vcf = E.apply(R.vcf_bytes(ts), ts, dataclasses.replace(sc, errors="p0.05"), 0)
    u = R.central(R.one_stat(binary, "unsl", vcf, ["--max-extend-nsl", "100"], 100), sc.flank)
    keep = np.abs(u["pos"] - S.SITE_VCF) <= tune.NSL_HALF
    assert np.array_equal(u["score"][keep], z["none:unsl:100:score"])
    h = ts.genotype_matrix()
    hg = E.matrix(h, dataclasses.replace(sc, errors="g0.001"), 0)
    hc = E.matrix(h, dataclasses.replace(sc, errors=tune.COMBINED), 0)
    assert np.array_equal(hg[:, 0::2] + hg[:, 1::2], hc[:, 0::2] + hc[:, 1::2]) and not np.array_equal(hg, hc)
    assert tune.NSLERR_SAME == {("unsl", tune.COMBINED): "g0.001"}

    v = tune.nslerr_verdict
    assert [v(-0.05, -0.03), v(-0.05, -0.01), v(0.001, 0.05), v(-0.025, 0.025), v(-0.025, 0.04),
            v(-0.04, 0.01)] == ["worse", "slightly worse", "beats", "equal", "not worse", "open"]
    assert not tune.nslerr_evidence(0.0, 0.02) and not tune.nslerr_evidence(0.98, 1.0)
    assert tune.nslerr_evidence(0.0, 0.03) and tune.nslerr_evidence(0.5, 0.5)
    q1 = tune.nslerr_q1
    assert q1(["beats"] * 4) == "keeps gain" and q1(["beats", "beats", "slightly worse", "equal"]) == "yes"
    assert q1(["beats", "beats", "beats", "worse"]) == "no" and q1(["beats", "open", "beats", "beats"]) == "open"
    assert q1(["beats", "beats", "no evidence", "unmoved"]) == "no evidence"
    q2 = tune.nslerr_q2
    assert q2(["beats", "beats", "open", "no evidence"]) == "yes" and q2(["beats", "worse", "beats"]) == "no"
    assert q2(["beats", "no evidence", "unmoved", "no evidence"]) == "no evidence"
    assert q2(["beats", "open", "open", "equal"]) == "open"
    # Power: a sweep wholly above the null has power 1, at every resample.
    rng = np.random.default_rng(0)
    r0 = rng.random(500)
    rs = [r0[:200] + 2.0, r0[:200]]
    i0 = rng.integers(0, 500, (50, 500))
    iss = [rng.integers(0, 200, (50, 200)) for _ in rs]
    point, fpr, hold, boot = tune.nslerr_power(r0, rs, i0, iss)
    assert point[0] == 1.0 and (boot[:, 0] == 1.0).all() and boot.shape == (50, 2)
    assert fpr <= 0.01 and point[1] <= 0.05 and 0 <= hold <= 0.05


def synthetic_root(root, n0, ns):
    """A run of nsl-errors in miniature, without houki: the clean condition at 100
    sites, 60 loci per replicate at three frequencies; a replicate's loci depend only
    on its panel, scenario and number, and the null's replicates from 20 on are
    shifted, so the check's first 20 / 10 replicates read another cutoff."""
    import json

    import tune

    (root / "raw").mkdir(parents=True)
    (root / "raw" / "MANIFEST.json").write_text(json.dumps(
        {"git": "test", "binary_sha256": "0" * 64, "msprime": "test", "limits": [100], "conditions": ["none"],
         "neutral_reps": n0, "sweep_reps": ns}))
    for pi, (rates, n_hap) in enumerate(tune.SIMS):
        for k, sc in enumerate(tune.nsl_sets(rates, n_hap)):
            n = n0 if sc.is_neutral else ns
            for first in range(0, n, 5):
                a = {"reps": np.arange(first, first + 5), "sites": np.zeros(5, np.int64)}
                for si, st in enumerate(("nsl", "unsl")):
                    cols = {c: [] for c in ("dac", "score", "rep")}
                    for rep in range(first, first + 5):
                        g = np.random.default_rng([pi, k, si, rep])
                        shift = 0.15 * k + (1.0 if k == 0 and rep >= 20 else 0.0)
                        cols["dac"].append(g.choice([0.1, 0.2, 0.3], 60) * n_hap)
                        cols["score"].append(g.normal(shift, 1.0, 60))
                        cols["rep"].append(np.full(60, rep))
                    key = f"none:{st}:100"
                    a[f"{key}:dac"] = np.concatenate(cols["dac"]).astype(np.uint16)
                    a[f"{key}:score"] = np.concatenate(cols["score"])
                    a[f"{key}:rep"] = np.concatenate(cols["rep"]).astype(np.int32)
                    a[f"{key}:evals"] = np.full(5, 100, np.int64)
                    a[f"{key}:loci"] = np.full(5, 60, np.int64)
                p = root / "raw" / sc.name / f"r{first:05d}-{first + 5:05d}.npz"
                p.parent.mkdir(parents=True, exist_ok=True)
                np.savez(p, **a)


def nsl_errors_table_check():
    # The reproduction check of nsl-errors-table recomputes the clean condition from
    # the first replicates only: a run of 30 / 15 replicates checked on its first
    # 20 / 10 matches, row for row, the table of a run of 20 / 10.
    import tempfile

    import tune

    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        synthetic_root(d / "small", 20, 10)
        synthetic_root(d / "full", 30, 15)
        small = tune.nslerr_table(d / "small", boot=20, refs={})
        assert "INCOMPLETE" not in small and "Cells (statistic, condition, rates, haplotypes, limit) " \
            "in the data: 8 (4 nSL, 4 unphased nSL)" in small, small[:2000]
        lines = (d / "small" / "power.tsv").read_text().splitlines()
        refs = {}
        for st in ("nsl", "unsl"):
            refs[st] = d / f"{st}.tsv"
            refs[st].write_text("\n".join([lines[0]] + [ln for ln in lines[1:] if ln.split("\t")[0] == st]) + "\n")
        full = tune.nslerr_table(d / "full", boot=20, refs=refs, ref_reps=(20, 10))
        assert "Check: 8 of 8 rows exact, 0 with a sweep more than 0.01 away: PASSED" in full, full
        own = (d / "full" / "power.tsv").read_text().splitlines()
        assert [ln.split("\t")[7:14] for ln in own[1:]] != [ln.split("\t")[7:14] for ln in lines[1:]]
        short = tune.nslerr_table(d / "small", boot=20, refs=refs)  # fewer than 500 / 200: no check
        assert "FAILED, no reading" in short


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    rates_are_as_asked()
    zero_rate_is_identity()
    paired_and_unphased_blind_to_switches(binary)
    nsl_errors_runner(binary)
    nsl_errors_table_check()
    print("OK: 5 error-injection tests passed")


if __name__ == "__main__":
    main()
