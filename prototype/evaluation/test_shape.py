#!/usr/bin/env python3
"""Self-test of the EHH-shape walk (prototype/evaluation/shape.py). Runs in
`make test-s0`, a few seconds.

    python3 -I prototype/evaluation/test_shape.py [BINARY]
"""

import math
import pathlib
import sys
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prototype"))

import numpy as np  # noqa: E402

from evaluation import run as R  # noqa: E402
from evaluation import scenarios as S  # noqa: E402
from evaluation import shape as H  # noqa: E402


def predictions():
    assert math.isclose(H.j_pred(0.5, 0.5), 4 / 3)
    assert math.isclose(H.j_pred(0.25, 0.25), 16 / 7)
    assert math.isclose(H.j_pred(1.0, 0.3), 1.0)


def star_genealogy():
    """Identical haplotypes, each site a private mutation of one: every pair
    has the same T. EHH is exponential in distance, so x_0.25 / x_0.5 = 2,
    J = 1, and every split loses one haplotype (d = 0)."""
    rng = np.random.default_rng(1)
    m, n = 400, 2000
    G = np.zeros((n, m), np.uint8)
    G[np.arange(n), rng.integers(0, m, n)] = 1
    pos = 1 + 1000 * np.arange(n, dtype=np.int64)  # 51 cores
    site = int(pos[n // 2])
    col = H.replicate_cores(pos, G, site)
    ratio = np.exp(col["a_all"])
    assert abs(np.nanmedian(ratio) - 2) < 0.05, np.nanmedian(ratio)
    # J's sampling error is about 4% per core at 400 haplotypes, and the
    # cores share haplotypes; neutral would be 4/3 and 16/7.
    assert abs(np.nanmedian(col["J0.5_all"]) - 1) < 0.06, np.nanmedian(col["J0.5_all"])
    assert abs(np.nanmedian(col["J0.25_all"]) - 1) < 0.1, np.nanmedian(col["J0.25_all"])
    assert np.all(col["d_all"] == 0)
    # Slope x area for an exponential: 0.25 / ln(4/3) x 0.95 = 0.83.
    assert abs(np.nanmedian(np.exp(col["c_all"])) - 0.25 / math.log(4 / 3) * 0.95) < 0.03
    # The tail term: an exponential cut at 0.05 misses 0.05 / 0.95 of its area.
    # Few points underestimate it (the last step is always a drop, so the
    # fitted decay is too steep): medians 1.02, 1.04, 1.07 for K = 3, 5, 20.
    ihh0 = col["ihh0_left"] + col["ihh0_right"]
    for K, lo, hi in ((3, 1.01, 1.04), (5, 1.02, 1.06), (20, 1.04, 1.09)):
        r = np.median((ihh0 + col[f"tail0_t{K}"]) / ihh0)
        assert lo < r < hi, (K, r)
        assert np.all(col[f"ihh12_t{K}"] >= col["ihh12"])


def ehh_by_tuples(G, core, side, members):
    """EHH of `members` at each step outward, by hashing allele tuples."""
    n = G.shape[0]
    path = range(core + 1, n) if side > 0 else range(core - 1, -1, -1)
    h = np.nonzero(members)[0]
    keys = {i: () for i in h}
    out = []
    for s in path:
        for i in h:
            keys[i] = keys[i] + (int(G[s, i]),)
        cnt = Counter(keys.values())
        out.append((s, sum(c * (c - 1) / 2 for c in cnt.values()) / (len(h) * (len(h) - 1) / 2), dict(keys)))
    return out


def walk_equals_tuples():
    """The vectorised walk (staggered cores, both sides) against hashing."""
    rng = np.random.default_rng(7)
    m, n = 30, 400
    founders = rng.integers(0, 2, (n, 4))
    G = founders[:, rng.integers(0, 4, m)].astype(np.uint8)
    G ^= (rng.random((n, m)) < 0.02).astype(np.uint8)
    pos = 1 + np.cumsum(rng.integers(50, 400, n)).astype(np.int64)
    cores = np.arange(150, 250, 7)
    for side in (+1, -1):
        w = H.walk(pos, G, cores, side)
        for i, c in enumerate(cores):
            for cls in H.CLASSES:
                members = np.ones(m, bool) if cls == "all" else G[c] == 1
                if members.sum() < 2:
                    continue
                curve = ehh_by_tuples(G, c, side, members)
                e_prev, x_prev = 1.0, 0.0
                want = {q: math.nan for q in H.QS}
                for s, e, _ in curve:
                    x = abs(pos[s] - pos[c])
                    for q in H.QS:
                        if math.isnan(want[q]) and e_prev > q >= e:
                            want[q] = x_prev + (e_prev - q) / (e_prev - e) * (x - x_prev)
                    if e <= H.CUTOFF:
                        break
                    e_prev, x_prev = e, x
                for q in H.QS:
                    got = w.x[cls, q][i]
                    assert (math.isnan(got) and math.isnan(want[q])) or math.isclose(got, want[q]), \
                        (side, c, cls, q, got, want[q])
                # The snapshot at q = 0.5 has the EHH it records.
                lab = w.snap[cls, 0.5][i]
                if lab[0] >= 0:
                    cnt = Counter(lab[members])
                    e = sum(v * (v - 1) / 2 for v in cnt.values()) / (members.sum() * (members.sum() - 1) / 2)
                    assert math.isclose(e, w.snap_e[cls, 0.5][i]), (e, w.snap_e[cls, 0.5][i])


def chunk_without_cores():
    """A replicate with no core near the site is skipped, not an error; a
    chunk without any core is empty."""
    real = H.run_one
    try:
        H.run_one = lambda st, rep: {} if rep % 2 else {"pos": np.array([5]), "rep": np.array([rep])}
        out = H.run_chunk(None, [0, 1, 2, 3])
        assert list(out["rep"]) == [0, 2], out
        H.run_one = lambda st, rep: {}
        assert H.run_chunk(None, [0, 1]) == {}
    finally:
        H.run_one = real


def thinning_matches_runner():
    sc = S.by_name("const-human-n100-neutral-tr0.25")
    ts = S.simulate(sc, 0)
    _, kept = R.thin_vcf(R.vcf_bytes(ts), sc, 0)
    assert H.thin_mask(sc, 0, ts.num_sites, 0.25).sum() == kept


def quantiles_equal_tuples():
    """The quantile distance x_q per allele (four kinds) and its step counts against hashing."""
    rng = np.random.default_rng(11)
    m, n = 30, 400
    founders = rng.integers(0, 2, (n, 4))
    G = founders[:, rng.integers(0, 4, m)].astype(np.uint8)
    G ^= (rng.random((n, m)) < 0.02).astype(np.uint8)
    pos = 1 + np.cumsum(rng.integers(50, 40_000, n)).astype(np.int64)  # some gaps over the scale
    cores = np.arange(150, 250, 7)
    seen = 0
    for side in (+1, -1):
        w = H.walk(pos, G, cores, side)
        for i, c in enumerate(cores):
            curves = {}
            for al in (1, 0):
                members = G[c] == al
                if members.sum() >= 2:
                    curves[al] = [e for _, e, _ in ehh_by_tuples(G, c, side, members)]
            if len(curves) < 2:
                continue
            want = {}
            for al, curve in curves.items():
                e_prev, cum, prev = 1.0, 0.0, c
                for k, e in enumerate(curve, 1):
                    s_ = c + side * k
                    d = min(abs(int(pos[s_]) - int(pos[prev])), H.GAP_SCALE) / 1e6
                    for q in H.QUANTILES:
                        if (al, q) not in want and e <= q:
                            frac = (e_prev - q) / (e_prev - e)
                            want[al, q] = {"lin": cum + frac * d, "step": cum + d,
                                           "slin": k - 1 + frac, "sites": k}
                    e_prev, cum, prev = e, cum + d, s_
                    if abs(int(pos[s_]) - int(pos[c])) >= H.MAX_EXTEND:
                        break  # the walk stops here: later crossings are cut
            for al in (1, 0):
                for q in H.QUANTILES:
                    for kd in H.Q_KINDS:
                        got = w.w[al, q, kd][i]
                        if (al, q) in want:
                            assert math.isclose(got, want[al, q][kd]), (side, c, al, q, kd, got)
                            seen += 1
                        else:
                            assert math.isnan(got), (side, c, al, q, kd, got)
            for q in H.QUANTILES:
                if (1, q) in want and (0, q) in want:
                    both = max(want[1, q]["sites"], want[0, q]["sites"])
                    assert w.wsteps[q][i] == both, (side, c, q, w.wsteps[q][i], both)
    assert seen > 500, seen


def ihs_at_a_cutoff_equals_houki(binary):
    """The walk's iHS at cutoff 0.3 (the quantile screen's bar) equals houki --cutoff 0.3."""
    sc = H.sets(100)[0].sc
    ts = S.simulate(sc, 0)
    pos, G = H.panel(ts)
    site = S.SITE_VCF + sc.flank
    col = H.replicate_cores(pos, G, site)
    text, _ = R.houki(binary, ["--ihs", "--cutoff", "0.3"], R.vcf_bytes(ts))
    h = R.parse(text, ["pos", "ihs"])
    theirs = dict(zip(h["pos"].astype(int), h["ihs"]))
    mine = col["ihs_c0.3"]
    hpos = col["pos"] + (site - S.SITE_VCF)
    n = 0
    for p_, v in zip(hpos, mine):
        if int(p_) in theirs and np.isfinite(v):
            assert abs(v - theirs[int(p_)]) <= 1e-6, (p_, v, theirs[int(p_)])
            n += 1
    assert n > 100, n
    # Fewer sites are walked at the higher cutoff, and fewer still to q = 0.5.
    assert col["wsteps_q0.5"].mean() < col["steps_c0.3"].mean() < col["steps_ihs"].mean()


def ihh_equals_houki(binary):
    """Brute-force iHH1, iHH0 and iHH12 equal houki's on a neutral replicate."""
    sc = H.sets(100)[0].sc
    out = H.check(binary, sc, 0)
    assert out["--ihs_matched"] == out["cores"] == out["--ihs_houki_cores"], out
    assert out["--ihh12_matched"] == out["cores"] == out["--ihh12_houki_cores"], out
    for c in ("ihh1_left", "ihh1_right", "ihh0_left", "ihh0_right", "ihs",
              "ihh12_left", "ihh12_right", "ihh12"):
        assert out[c] <= 1e-6, (c, out[c])


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    tests = [predictions, star_genealogy, walk_equals_tuples, quantiles_equal_tuples, chunk_without_cores,
             thinning_matches_runner]
    for t in tests:
        t()
    ihh_equals_houki(binary)
    ihs_at_a_cutoff_equals_houki(binary)
    print(f"OK: {len(tests) + 2} shape tests passed")


if __name__ == "__main__":
    main()
