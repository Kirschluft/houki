#!/usr/bin/env python3
"""Self-test of the map scoring evaluation (prototype/evaluation/mapscore.py):
the settings of the score on made-up loci, and one small grid end to end.
Runs in `make check`, in a few seconds.

    python3 -I prototype/evaluation/test_mapscore.py [BINARY]
"""

import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from prototype.evaluation import mapscore as X  # noqa: E402
from prototype.evaluation import scenarios as S  # noqa: E402


def loci(n: int, rng) -> dict:
    a, b = rng.lognormal(0, 0.3, n), rng.lognormal(0, 0.3, n)
    return {"offsets": np.array([0, n]), "pos": np.sort(rng.integers(1, S.LENGTH, n)),
            "dac": rng.integers(5, 95, n), "ihh1": a, "ihh0": b, "score": np.log10(a / b),
            "rel": np.where(np.arange(n) % 20 == 0, 0.0, 1.0)}


def test_settings_of_the_score():
    rng = np.random.default_rng(1)
    null = loci(200_000, rng)
    # Every twentieth locus lies where the map has no rate: one integral is tiny.
    dead = null["rel"] == 0
    null["ihh0"] = np.where(dead, null["ihh0"] * 1e-3, null["ihh0"])
    null["score"] = np.log10(null["ihh1"] / null["ihh0"])
    plain = X.Setting("the map", "map")
    plain.fit(null, 100)
    z = plain.signal(null, 100)
    assert np.mean(z[dead] > 2) > 0.5 and np.mean(z[~dead] > 2) < 0.01, "the made-up artefact"
    # A constant in both integrals pulls those loci back.
    const = X.Setting("c", "map", const=0.2)
    const.fit(null, 100)
    assert abs(const.e - 0.2 * np.median(np.concatenate([null["ihh1"], null["ihh0"]]))) < 1e-12
    assert np.mean(const.signal(null, 100)[dead] > 2) < np.mean(z[dead] > 2)
    # Leaving small integrals out removes them and nothing else.
    drop = X.Setting("d", "map", drop=X.DROP)
    drop.fit(null, 100)
    zd = drop.signal(null, 100)
    assert np.isnan(zd[dead]).all() and not np.isnan(zd[~dead]).any()
    assert abs(np.nanmean(zd > 2) - 0.0455) < 0.01
    # Within rate classes both groups are standardised on their own.
    cls = X.Setting("k", "map", classes=True)
    cls.fit(null, 100)
    zc = cls.signal(null, 100)
    assert not np.isnan(zc).any()
    assert abs(np.mean(zc[dead] > 2) - 0.0455) < 0.01 and abs(np.mean(zc[~dead] > 2) - 0.0455) < 0.01
    assert list(X.rate_class(np.array([0, 0.05, 0.3, 1, 2, 5]))) == [0, 1, 2, 3, 4, 4]


def test_rate_at_a_locus():
    sc = next(s for s in X.grid() if s.rmap == "cold" and s.is_neutral and s.n_hap == 100)
    site = S.SITE + sc.flank + 1
    # The stretch is COLD bp from the base before the site's half-width on.
    at = [1, site - S.COLD // 2 - 1, site - S.COLD // 2, site, site + S.COLD // 2 - 1, site + S.COLD // 2]
    rel = X.rel_rate(sc, 0, np.array(at))
    assert np.allclose(rel, [1, 1, S.COLD_FACTOR, S.COLD_FACTOR, S.COLD_FACTOR, 1]), rel
    u = next(s for s in X.grid() if s.rmap == "u" and s.is_neutral and s.n_hap == 100)
    assert np.allclose(X.rel_rate(u, 0, np.array([5, 500])), 1)


def test_one_replicate_and_the_tables(binary: str):
    cold = next(s for s in X.grid() if s.rmap == "cold" and s.is_neutral and s.n_hap == 100)
    r = X.run_replicate(binary, cold, 0)
    assert set(r) == {f"ihs.{k}" for k in X.READINGS} | {f"uihs.{k}" for k in X.UNPHASED}
    none, mapped, floored = r["ihs.none"], r["ihs.map"], r["ihs.f05"]
    assert 0 < none["pos"].min() and none["pos"].max() <= S.LENGTH
    assert len(mapped["pos"]) == len(none["pos"]) == len(floored["pos"])
    # The cold stretch is a tenth of the rate, above a floor of 5%: the floor
    # changes nothing there, and the map changes the scores.
    assert np.allclose(mapped["score"], floored["score"], atol=1e-5)
    assert not np.allclose(mapped["score"], none["score"], atol=1e-3)
    assert set(np.unique(mapped["rel"]).round(3)) == {S.COLD_FACTOR, 1.0}
    assert "ihh1" in none and "ihh1" not in r["uihs.none"]
    # The tables from rows of the evaluation's shape.
    rows = [{"n": 100, "setting": s, "map": m, "kind": k, "rate": 0.5, "reps": 10, "kept": 1.0}
            for s in ("no map", "the map") for m in X.MAPS for k in ("neutral", "sweep")]
    text = X.report(rows)
    assert "| no map | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 |" in text, text
    with tempfile.TemporaryDirectory() as d:
        path, _ = X.run_chunk(binary, cold.name, 0, 1, f"{d}/raw/{cold.name}/r00000-00001.npz")
        got = X.load(pathlib.Path(d), cold, "ihs.map")
        assert np.array_equal(got["pos"], mapped["pos"]) and len(got["offsets"]) == 2


if __name__ == "__main__":
    binary = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "target/release/houki")
    test_settings_of_the_score()
    test_rate_at_a_locus()
    test_one_replicate_and_the_tables(binary)
    print("OK: 3 map scoring tests passed")
