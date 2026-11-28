#!/usr/bin/env python3
"""Self-test of the runner (prototype/evaluation/run.py) on a small replicate.
Runs in `make check` against target/release/houki (no counters: they read -1).

    python3 -I prototype/evaluation/test_run.py [BINARY]
"""

import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

import numpy as np  # noqa: E402

from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

NAME = "const-human-n100-hard-f0.9-s0.05"


def stdout_matches_file_output(binary):
    # The runner's parse of stdout must equal houki's own file run on the
    # same VCF, for every statistic and column.
    sc = S.by_name(NAME)
    got = R.run_replicate(binary, sc, 0)
    with tempfile.TemporaryDirectory() as d:
        vcf = pathlib.Path(d) / "x.vcf"
        assert S.write_vcf(S.simulate(sc, 0), vcf) == got["sites"]
        for st in R.stats_for(sc):
            flags, col = R.STATS[st]
            out = pathlib.Path(d) / st
            subprocess.run(
                [binary, *flags, str(vcf), "--threads", "1", "--no-norm", "--out", str(out)],
                check=True, capture_output=True,
            )
            stat = flags[0].lstrip("-")
            a = np.genfromtxt(f"{out}.{stat}.out", names=True, delimiter="\t")
            g = got[st]
            assert len(a) == len(g["pos"]) > 10, (st, len(a))
            if st == "h12":
                assert np.array_equal(a["start"], g["pos"]), st
                assert np.array_equal(a["h12"], g["score"]), st
            else:
                assert np.array_equal(a["pos"], g["pos"]), st
                assert np.array_equal(a[col], g["score"]), st
                assert np.array_equal(np.rint(a["freq"] * sc.n_hap), g["dac"]), st
                assert 0 < g["dac"].min() and g["dac"].max() < sc.n_hap, st


def chunk_round_trips(binary):
    sc = S.by_name(NAME)
    with tempfile.TemporaryDirectory() as d:
        p = R.chunk_path(pathlib.Path(d), NAME, 2, 4)
        R.run_chunk(binary, NAME, 2, 4, str(p))
        z = R.load_chunk(p)
    assert list(z["reps"]) == [2, 3]
    for i, rep in enumerate((2, 3)):
        one = R.run_replicate(binary, sc, rep)
        assert z["sites"][i] == one["sites"]
        for st in R.stats_for(sc):
            off = z[f"{st}.offsets"]
            sl = slice(off[i], off[i + 1])
            assert np.array_equal(z[f"{st}.pos"][sl], one[st]["pos"]), st
            assert np.array_equal(z[f"{st}.score"][sl], one[st]["score"].astype(np.float32)), st
            if st != "h12":
                assert np.array_equal(z[f"{st}.dac"][sl], one[st]["dac"]), st
            for k in R.COUNTERS:
                assert z[f"{st}.{k}"][i] == one[st][k], (st, k)
            assert np.isfinite(z[f"{st}.seconds"][i]), st


def flanks_and_cutoff(binary):
    # A flanked replicate keeps the central 2 Mb at the usual coordinates,
    # every locus at any cutoff, and a higher cutoff does less work.
    lo = R.run_replicate(binary, S.by_name("const-human-n100-neutral-c0.05"), 0)
    hi = R.run_replicate(binary, S.by_name("const-human-n100-neutral-c0.3"), 0)
    for st in R.CUTOFF_STATS:
        assert 0 < lo[st]["pos"].min() and lo[st]["pos"].max() <= S.LENGTH, st
        assert np.array_equal(lo[st]["pos"], hi[st]["pos"]), st
    if lo["ihs"]["core_site_evals"] >= 0:  # a counters build (else -1)
        assert hi["ihs"]["core_site_evals"] < lo["ihs"]["core_site_evals"]
        assert hi["ihh12"]["core_site_evals"] < lo["ihh12"]["core_site_evals"]


def thinning(binary):
    # Thinning is nested across levels and keeps about f of the rows;
    # r1 equals the -c0.05 replicate of the cutoff sweep for iHS, nSL and iHH12; h12s at r1
    # is h12; H12 windows of a flanked replicate are trimmed to the centre.
    import dataclasses

    base = S.by_name("const-human-n100-neutral-tr1")
    vcf = R.vcf_bytes(S.simulate(base, 0))
    rows = {}
    for f in ("1", "0.5", "0.25", "0.1"):
        sc = dataclasses.replace(base, thin="r" + f)
        out, n = R.thin_vcf(vcf, sc, 0)
        assert out.startswith(b"##") and n == out.count(b"\n") - out.count(b"\n#") - 1, f
        rows[f] = {ln for ln in out.split(b"\n") if ln and not ln.startswith(b"#")}
    full = len(rows["1"])
    assert rows["0.1"] <= rows["0.25"] <= rows["0.5"] <= rows["1"]
    for f in ("0.5", "0.25", "0.1"):
        assert abs(len(rows[f]) / full - float(f)) < 0.05, (f, len(rows[f]), full)
    a = R.run_replicate(binary, base, 0)
    b = R.run_replicate(binary, S.by_name("const-human-n100-neutral-c0.05"), 0, R.CUTOFF_STATS)
    for st in R.CUTOFF_STATS:
        for k in ("pos", "dac", "score"):
            assert np.array_equal(a[st][k], b[st][k], equal_nan=k == "score"), (st, k)
    assert a["sites"] == b["sites"]
    for k in ("pos", "end", "score", "h1", "h2_h1", "haplotypes"):
        assert np.array_equal(a["h12"][k], a["h12s"][k], equal_nan=True), k
    h = a["h12"]
    mid = (h["pos"] + h["end"]) / 2
    assert len(h["pos"]) > 0 and mid.min() > 0 and mid.max() <= S.LENGTH
    assert all(len(h[k]) == len(h["pos"]) for k in ("end", "score", "h1", "h2_h1", "haplotypes"))
    t = R.run_replicate(binary, S.by_name("const-human-n100-neutral-tr0.25"), 0)
    assert t["sites"] < 0.35 * a["sites"]
    assert len(t["ihs"]["pos"]) < len(a["ihs"]["pos"])
    m = R.run_replicate(binary, S.by_name("const-human-n100-neutral-tm0.1"), 0)
    assert "h12s" not in m and m["sites"] == a["sites"] and len(m["ihs"]["pos"]) < len(a["ihs"]["pos"])


def experiment_options(binary):
    # A recommendations setting reaches houki: on the same replicate, --alt
    # changes the scores of every statistic it applies to (not the loci of
    # iHS at this size), the H12 window is the key's, and X1 runs unphased
    # iHS at its cutoff.
    base = R.run_replicate(binary, S.by_name("const-human-n100-neutral-x4"), 0)
    alt = R.run_replicate(binary, S.by_name("const-human-n100-neutral-oalt-x4"), 0)
    assert set(alt) - {"sites"} == set(R.UNPHASED_ONE_POP)
    for st in R.UNPHASED_ONE_POP:
        assert len(alt[st]["pos"]) > 10, st
        common, i, j = np.intersect1d(base[st]["pos"], alt[st]["pos"], return_indices=True)
        assert len(common) > 10 and not np.allclose(base[st]["score"][i], alt[st]["score"][j]), st
    w = R.run_replicate(binary, S.by_name("const-human-n100-neutral-ow800-x5"), 0)["h12"]
    d = R.run_replicate(binary, S.by_name("const-human-n100-neutral-x5"), 0)["h12"]
    assert len(w["pos"]) < len(d["pos"]) / 1.5, (len(w["pos"]), len(d["pos"]))
    u = R.run_replicate(binary, S.by_name("const-human-n100-neutral-c0.2-x1"), 0)
    assert set(u) == {"sites", "uihs"} and len(u["uihs"]["pos"]) > 10
    assert 0 < u["uihs"]["pos"].min() and u["uihs"]["pos"].max() <= S.LENGTH
    assert R.is_xp_stat("uxpnsl") and R.is_xp_stat("xpehh") and not R.is_xp_stat("uihs")


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    tests = [stdout_matches_file_output, chunk_round_trips, flanks_and_cutoff, thinning, experiment_options]
    for t in tests:
        t(binary)
    print(f"OK: {len(tests)} runner tests passed")


if __name__ == "__main__":
    main()
