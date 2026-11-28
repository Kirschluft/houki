#!/usr/bin/env python3
"""Self-test of the error injection (prototype/evaluation/errors.py). Runs in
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


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    rates_are_as_asked()
    zero_rate_is_identity()
    paired_and_unphased_blind_to_switches(binary)
    print("OK: 3 error-injection tests passed")


if __name__ == "__main__":
    main()
