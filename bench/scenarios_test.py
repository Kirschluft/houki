#!/usr/bin/env python3
"""Tests of bench/scenarios.py that run no tool: the readers of each tool's
output, the agreement figures, and the job list.

    python3 -I bench/scenarios_test.py
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pins  # noqa: E402
import scenarios  # noqa: E402


def test_readers() -> None:
    """One locus set in every layout a tool writes: the same pairs come back."""
    want = {100: (0.25, 0.5), 200: (0.5, 0.25)}
    files = {
        # houki, detail layout
        ("ihs", "houki"): "chr\tid\tpos\tfreq\tihh1\tihh0\tihs\tihh1_left\n"
                          "1\t0\t100\t0.5\t0.25\t0.5\t-0.3\t0.1\n1\t1\t200\t0.5\t0.5\t0.25\t0.3\t0.2\n"
                          "1\t2\t300\t0.5\t0\t0.25\t0\t0\n",
        # selscan without a header: id pos freq x1 x0 score
        ("ihs", "selscan-plain"): "a\t100\t0.5\t0.25\t0.5\t-0.3\nb\t200\t0.5\t0.5\t0.25\t0.3\n",
        ("nsl", "selscan"): "chr\tid\tpos\tfreq\tihh1\tihh0\tnsl\n1\ta\t100\t0.5\t0.25\t0.5\t-0.3\n"
                            "1\tb\t200\t0.5\t0.5\t0.25\t0.3\n",
        ("nsl", "gensel"): "name\tchromosome\tposition\tfreq\tsl1\tsl0\tnsl\tnsl_std\tstatus\n"
                           "a\t1\t100\t0.5\t0.25\t0.5\t-0.3\t-1\tok\nb\t1\t200\t0.5\t0.5\t0.25\t0.3\t1\tok\n"
                           "c\t1\t300\t0.5\tNA\tNA\tNA\tNA\tedge\n",
        ("xpehh", "houki"): "chr\tid\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh\n"
                            "1\t0\t100\t0.1\t0.5\t0.25\t0.5\t0.5\t-0.3\n1\t1\t200\t0.2\t0.5\t0.5\t0.5\t0.25\t0.3\n",
        ("xpehh", "selscan"): "id\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh\n"
                              "a\t100\t0.1\t0.5\t0.25\t0.5\t0.5\t-0.3\nb\t200\t0.2\t0.5\t0.5\t0.5\t0.25\t0.3\n",
        ("xpehh", "gensel"): "name\tchromosome\tposition\tfreq_a\tfreq_b\tihh_a\tihh_b\txpehh\txpehh_std\tstatus\n"
                             "a\t1\t100\t0.5\t0.5\t0.25\t0.5\t-0.3\t-1\tok\nb\t1\t200\t0.5\t0.5\t0.5\t0.25\t0.3\t1\tok\n",
        ("xpnsl", "houki"): "chr\tid\tpos\tgpos\tp1\tsL1\tp2\tsL2\txpnsl\n"
                            "1\t0\t100\t0.1\t0.5\t0.25\t0.5\t0.5\t-0.3\n1\t1\t200\t0.2\t0.5\t0.5\t0.5\t0.25\t0.3\n",
        ("xpnsl", "tidygensel"): "position\tsl_a\tsl_b\n100\t0.25\t0.5\n200\t0.5\t0.25\n",
    }
    with tempfile.TemporaryDirectory() as tmp:
        for (stat, tool), text in files.items():
            f = Path(tmp) / f"{stat}.{tool}"
            f.write_text(text)
            assert scenarios.read_pairs(f, stat) == want, (stat, tool, scenarios.read_pairs(f, stat))
        # tidygensel's table of several populations
        f = Path(tmp) / "groups"
        f.write_text("group\tposition\tihh1\tihh0\nYRI\t100\t0.25\t0.5\nCEU\t100\t9\t9\nYRI\t200\t0.5\t0.25\n")
        assert scenarios.read_pairs(f, "ihs", "YRI") == want
        assert scenarios.read_pairs(f, "ihs", "CEU") == {100: (9.0, 9.0)}


def test_agree() -> None:
    a = {p: (1.0 + p / 10, 2.0) for p in range(10)}
    g = scenarios.agree(a, dict(a))
    assert g["shared"] == 10 and abs(g["r"] - 1) < 1e-12 and g["median_rel"] == 0 and g["within_1pct"] == 1
    b = {p: (v[0] * 1.02, v[1]) for p, v in a.items() if p != 0}
    g = scenarios.agree(a, b)
    assert (g["houki"], g["tool"], g["shared"]) == (10, 9, 9)
    assert g["within_1pct"] == 0.5 and 0.0 <= g["median_rel"] <= 0.02
    assert "r" not in scenarios.agree(a, {0: a[0]}), "too few shared loci for a correlation"


def test_jobs() -> None:
    """Every case gives every tool that runs it a command and an output."""
    for case in ("pooled", "xp", "sweep", "window"):
        for variant in scenarios.variants(case):
            for tool in scenarios.TOOLS:
                assert scenarios.runs_tool(case, variant, tool)
                cmds, outs = scenarios.job(case, variant, tool, 4, "0")
                assert cmds and outs, (case, variant, tool)
                assert all("--algorithm" in c for c in cmds) == (tool == "selscan-classic")
    assert scenarios.runs_tool("populations", "vcf", "gensel")
    assert not scenarios.runs_tool("populations", "vcf", "selscan")
    assert not scenarios.runs_tool("populations", "cut", "gensel")
    assert scenarios.runs_tool("populations", "cut", "houki") and scenarios.runs_tool("populations", "vcf", "houki")
    assert set(scenarios.TOOLS) <= set(pins.TOOLS)
    for (case, variant), readers in scenarios.CUT.items():
        assert variant in scenarios.variants(case) and set(readers) <= set(scenarios.TOOLS)


def main() -> int:
    with tempfile.TemporaryDirectory() as tmp:  # job() writes tidygensel's script under the results
        scenarios.S = type("T", (scenarios.Small,), {"results": Path(tmp) / "results", "data": Path(tmp) / "data"})
        test_jobs()
    test_readers()
    test_agree()
    print("scenarios: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
