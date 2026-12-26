#!/usr/bin/env python3
"""Tests of bench/docgen.py that read only committed files: the list of
comparisons the docs must keep, and what happens when a figure is gone.

    python3 -I bench/docgen_test.py
"""

from __future__ import annotations

import copy
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import docgen  # noqa: E402

DATA = json.loads(docgen.DATA.read_text())


def test_the_list_matches_the_figures() -> None:
    """bench/comparisons.json is what results.json compares, case by case."""
    assert docgen.read_manifest() == docgen.comparisons(DATA)


def test_every_tool_and_case_is_listed() -> None:
    """The tools and the cases the docs' sections are written for."""
    listed = docgen.read_manifest()
    for s in ("chicken", "human"):
        for t in ("1", "44"):
            assert listed[f"sets/{s}/{t}"] == list(docgen.TOOLS), (s, t)
    assert listed["chr10/44"] == list(docgen.TOOLS)
    for t in ("1", "8", "22", "44"):
        assert listed[f"sim/1000000/{t}"] == [k for k in docgen.TOOLS if k != "rehh"], t
    pbwt = ["houki", "selscan", "selscan-classic", "gensel", "tidygensel"]
    assert listed["scenarios/pooled/ihs/1"] == pbwt
    assert listed["scenarios/xp/xpehh,xpnsl/44"] == pbwt
    assert listed["scenarios/populations/vcf/44"] == ["houki", "gensel", "tidygensel"]
    for case in ("sweep", "window"):
        assert any(k.startswith(f"scenarios/{case}/") and v == pbwt for k, v in listed.items()), case
    assert listed["phases/sim_m1000000/44"] == ["houki", "selscan", "selscan-classic", "gensel", "hapbin",
                                               "hapbin-bin"]
    assert listed["m1/ihs/1"] == pbwt
    assert listed["large/chr250/ihs/44"] == ["selscan", "selscan-classic", "gensel"]


def test_a_lost_figure_is_named() -> None:
    """A tool without a record in one case, and a case without any, are
    what `collect` stops on and `check` fails on."""
    d = copy.deepcopy(DATA)
    del d["tools"]["sets"]["human"]["44"]["tools"]["gensel"]
    del d["scenarios"]["cases"]["pooled"]["runs"]["ihs"]["44"]["tidygensel"]
    del d["scenarios"]["cases"]["xp"]
    del d["phases"]["jobs"]["sim_m1000000/44"]["selscan-classic"]
    lost = docgen.lost_comparisons(docgen.read_manifest(), docgen.comparisons(d))
    assert lost["sets/human/44"] == ["gensel"]
    assert lost["scenarios/pooled/ihs/44"] == ["tidygensel"]
    assert lost["phases/sim_m1000000/44"] == ["selscan-classic"]
    assert sum(k.startswith("scenarios/xp/") for k in lost) == 4
    assert len(lost) == 7
    # A new figure is nothing lost: collect adds it to the list.
    d = copy.deepcopy(DATA)
    d["phases"]["jobs"]["sim_m1000000/44"]["rehh"] = {"wall": 1.0, "load": 0.5, "scan": 0.5}
    assert docgen.lost_comparisons(docgen.read_manifest(), docgen.comparisons(d)) == {}
    assert docgen.lost_comparisons(docgen.comparisons(d), docgen.read_manifest()) == {
        "phases/sim_m1000000/44": ["rehh"]}


def test_the_readme_names_the_other_pbwt_tools() -> None:
    """The lead table has a pair of columns for selscan and for gensel, and
    the row of all individuals of one chromosome."""
    lead = docgen.R(DATA).readme_lead()
    head = next(ln for ln in lead.splitlines() if ln.startswith("| Time over houki's"))
    assert "selscan, 1 thread" in head and "gensel, 1 thread" in head, head
    rows = [ln for ln in lead.splitlines() if ln.startswith("| ") and "haplotypes" in ln]
    assert len(rows) == 4 and all(ln.count("×") == 4 for ln in rows), rows
    assert "and gensel" in docgen.R(DATA).readme_large()


def test_a_tool_without_timers_has_only_its_wall_time() -> None:
    text = docgen.R(DATA).bench_phases()
    row = next(ln for ln in text.splitlines() if ln.startswith("| gensel"))
    assert [c.strip() for c in row.strip("|").split("|")][1:3] == ["", ""], row
    assert "gensel prints no timers" in text


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
