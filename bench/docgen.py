#!/usr/bin/env python3
"""The measured numbers in README.md and docs/, generated.

    bench/docgen.py collect [--use selscan=3.0.1,houki=LABEL] [--compat-dir DIR] [--drop]
    bench/docgen.py write
    bench/docgen.py check

Every measured table and number sits between markers in the Markdown:

    <!-- gen:NAME -->
    ...
    <!-- /gen:NAME -->

(or both on one line, for a number inside a sentence). `collect` gathers the
figures the blocks need from bench/results/ (the records `make refresh`
keeps; not committed) into docs/data/results.json, which is committed.
`write` renders every block from that file; `check` renders them and fails
if any differs from the docs, so the docs cannot drift from the committed
figures (run by `make check` and CI, without bench/results/).

`collect` takes the versions pinned in bench/tools.json (houki: the current
binary's label, bench/pins.py); `--use` picks others that have records, as
`bench/tools.py --use` does.

bench/comparisons.json lists every case the docs compare tools on and the
tools each case has figures for. `collect` stops when a tool of that list
has no record for a case any more, so a tool or a case cannot leave the
docs because a run failed or was left out; `--drop` writes the figures
anyway and takes the lost ones off the list, which then shows in its diff.
New cases and tools are added to the list as they are collected. `check`
fails when the list and results.json disagree.
"""

from __future__ import annotations

import argparse
import difflib
import json
import math
import os
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "bench/results"
DATA = REPO / "docs/data/results.json"
MANIFEST = REPO / "bench/comparisons.json"
SECOND = "nvme_final2e"  # bench/results/portable/<label>.json of the second machine
FILES = ("README.md", "docs/benchmarks.md", "docs/compatibility.md", "docs/research.md")
BLOCK = re.compile(r"(<!-- gen:([\w-]+) -->)(.*?)(<!-- /gen:\2 -->)", re.S)
# Every tool the comparison knows (bench/pins.py); a block shows those that
# docs/data/results.json has records for.
TOOLS = ("houki", "selscan", "selscan-classic", "gensel", "tidygensel", "hapbin", "rehh")
SIM_PANELS = ("dense", "mid", "cohort", "long")


# -- collect -------------------------------------------------------------------


def _median_rec(rec: dict) -> dict:
    """A repeated job: the medians of its runs, or a seeded aggregate."""
    if "median" in rec:
        return {**rec["median"], "n": rec.get("n"), "date": rec.get("date")}
    runs = rec["runs"]
    out = {k: statistics.median(r[k] for r in runs) for k in ("wall", "load", "scan", "maxrss_mib")
           if all(k in r for r in runs)}
    out.update(n=len(runs), date=max(r["date"] for r in runs))
    return out


def _min_rec(rec: dict) -> dict:
    """A repeated job: its fastest run (with that run's phases), the
    smallest peak RSS, and the slowest wall."""
    if "min" in rec:
        return {**rec["min"], "n": rec.get("n"), "max_wall": rec.get("max_wall")}
    runs = rec["runs"]
    best = min(runs, key=lambda r: r["wall"])
    out = {k: best[k] for k in ("wall", "load", "scan") if k in best}
    out.update(maxrss_mib=min(r["maxrss_mib"] for r in runs), n=len(runs),
               max_wall=max(r["wall"] for r in runs), date=max(r["date"] for r in runs))
    return out


def _parse_compat_report(path: Path) -> dict:
    """The loci counts docs/compatibility.md's tables give, from compat.py's
    report."""
    out = {"ihh12": {}, "unphased": {}}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        m = re.match(r"(\w+): loci ([\d,]+) / ([\d,]+); within printing ([\d.]+)%, "
                     r"gap scale off ([\d.]+)%", line)
        if m:
            out["ihh12"][m.group(1)] = {"selscan": int(m.group(2).replace(",", "")),
                                        "houki": int(m.group(3).replace(",", "")),
                                        "within": float(m.group(4)), "nogap": float(m.group(5))}
        m = re.match(r"(\w+) (ihs|nsl): all loci ([\d,]+) / ([\d,]+), Pearson [\d.]+, "
                     r"within printing ([\d,]+);", line)
        if m:
            s, h, w = (int(m.group(k).replace(",", "")) for k in (3, 4, 5))
            out["unphased"][f"{m.group(1)}.{m.group(2)}"] = {"selscan": s, "houki": h,
                                                            "within": 100 * w / s}
    return out


def _other_tools(d: Path, want: dict) -> dict:
    """{tool: {job: record}} of the other tools' runs on one of the panels of
    1,000,000 haplotypes (stages m1, large and classic), without the
    agreement, which the blocks take from houki's side."""
    out = {}
    for tool in TOOLS[1:]:
        p = d / f"{tool}-{want.get(tool)}.json"
        if p.exists():
            out[tool] = {k: v for k, v in json.loads(p.read_text()).items() if k != "concordance"}
    return out


def collect(a) -> None:
    import compat
    import pins
    import tools

    db = tools.load_db()
    want = tools.selection(db, a.use)
    sm = tools.summarise(db, want, ["chicken", "human", "sim"])
    for per_t in sm["sets"].values():
        for d in per_t.values():
            for x in d["tools"].values():
                x["units"] = [u.split("_", 1)[1] for u in x["units"]]
            d["units"] = [u.split("_", 1)[1] for u in d["units"]]
    out = {"_comment": "Generated by bench/docgen.py collect from bench/results/; "
                       "rendered into README.md and docs/ by bench/docgen.py write.",
           "versions": want, "pinned": {t: pins.pinned(t) for t in TOOLS if t != "houki"},
           "host": sm["hosts"][0] if sm["hosts"] else pins.host(), "tools": sm}
    out["host"].setdefault("cores", pins.host().get("cores"))

    # the cases of bench/scenarios.py, once they have records
    import scenarios
    sdb = scenarios.S.results / "runs.json"
    if sdb.exists():
        out["scenarios"] = scenarios.summarise(tools.load_db(sdb), want)

    # compat: the pinned pair's directory (or --compat-dir)
    cdir = Path(a.compat_dir) if a.compat_dir else compat.default_dir()
    cdb = json.loads((cdir / "runs.json").read_text())
    runs = cdb["runs"]
    timing = {k: {"wall": v["wall"], "cpu": v.get("user", 0) + v.get("sys", 0)}
              for k, v in runs.items() if "wall" in v}
    keep = [k for k in timing if re.match(r"(xpehh|xpnsl_raw)\.(selscan|houki)$"
                                          r"|ihh12\.\w+\.(selscan|houki)$|unph\.\w+\.\w+\.(selscan|houki)$", k)]
    out["compat"] = {"versions": cdb.get("versions"), "dates": sorted({v["date"] for v in runs.values()}),
                     "timings": {k: timing[k] for k in sorted(keep)},
                     "selscan_genome_ihs": sum(v["wall"] for k, v in timing.items()
                                               if re.match(r"ihs\.chr\w+\.selscan$", k)),
                     "loci": _parse_compat_report(cdir / "report.txt")}

    # selscan on the simulated panels; houki's side from bench/baseline.json
    h2h = json.loads((RES / "h2h" / f"selscan-{want['selscan']}.json").read_text())
    out["h2h"] = {k: {"wall": v["wall"], "maxrss_mib": v["maxrss_mib"], "date": v.get("date")}
                  for k, v in h2h.items() if k.split("/")[0] in SIM_PANELS}
    base = json.loads((REPO / "bench/baseline.json").read_text())
    out["baseline"] = {
        "meta": {k: base["meta"][k] for k in ("houki", "git", "timestamp", "cpu", "cpus") if k in base["meta"]},
        "cases": {p: {"scaling": c["scaling"],
                      "threads": {t: {"wall": r["wall"], "maxrss_mib": r["maxrss_mib"],
                                      "load": r["phases"]["load"], "total": r["phases"]["total"]}
                                  for t, r in c["threads"].items()}}
                  for p, c in base["cases"].items() if p in ("small", *SIM_PANELS)}}

    # each tool's load and scan apart (bench/phases.py): the records of the
    # versions collected, rehh's read time from the tool comparison
    pp = RES / "phases" / "phases.json"
    if pp.exists():
        ph = {"jobs": {}, "zcat": {}, "hapbinconv": {}}
        for key, r in json.loads(pp.read_text())["runs"].items():
            unit, tool, t = key.split("/")
            if tool in ("zcat", "hapbinconv"):
                ph[tool][unit] = r["wall"]
            elif r.get("version") == want.get(tool.removesuffix("-bin")):
                ph["jobs"].setdefault(f"{unit}/{t}", {})[tool] = {k: r[k] for k in ("wall", "load", "scan")}
        chosen = tools.selected(db, want)
        reads = [r["read"] for k, r in chosen.items()
                 if k.split("/")[1] == "rehh" and "/".join(k.split("/")[::2]) in ph["jobs"] and "read" in r]
        if reads:
            ph["rehh_read"] = [min(reads), max(reads)]
        out["phases"] = ph

    # the 1M panel
    m1s = json.loads((RES / "m1" / f"selscan-{want['selscan']}.json").read_text())
    m1h = json.loads((RES / "m1" / f"houki-{want['houki']}.json").read_text())
    out["m1"] = {"selscan": m1s["ihs/1"], "houki": {k: _median_rec(v) for k, v in m1h.items()
                                                    if k != "concordance" and not k.startswith("_")},
                 "concordance": m1h.get("concordance") or m1s.get("concordance"),
                 "tools": _other_tools(RES / "m1", want)}

    # houki alone on the chromosome-scale panels (stage `large`): per job,
    # the sums over its files; a panel is shown once every file has a record
    out["large"] = {}
    lp = RES / "large" / f"houki-{want['houki']}.json"
    if not lp.exists():
        # The stage takes most of a day and is not re-run for every houki:
        # its newest records stand (the block prints their dates).
        older = sorted((RES / "large").glob("houki-*.json"), key=lambda p: p.stat().st_mtime)
        lp = older[-1] if older else lp
    panels = {"chr250": [REPO / "data/bench/scale/m1000000_l250_u1.json"],
              "genome": [REPO / f"data/bench/scale/genome_m1000000/chr{k}.json" for k in range(1, 23)]}
    if lp.exists():
        for key, rec in json.loads(lp.read_text()).items():
            name = key.split("/")[0]
            metas = [json.loads(m.read_text()) for m in panels.get(name, []) if m.exists()]
            fs = list(rec["files"].values())
            if not metas or len(fs) < len(panels[name]):
                continue
            sm = {k: sum(f[k] for f in fs) for k in ("wall", "load", "scan", "rows", "loci", "vcf_bytes")
                  if all(k in f for f in fs)}
            sm.update(maxrss_mib=max(f["maxrss_mib"] for f in fs), files=len(fs),
                      date=max(f["date"] for f in fs),
                      haplotypes=metas[0]["haplotypes"], length=sum(m["length"] for m in metas))
            out["large"][key] = sm
    sp = RES / "large" / f"selscan-{want['selscan']}.json"
    if sp.exists():
        out["large_selscan"] = json.loads(sp.read_text())
    out["large_tools"] = _other_tools(RES / "large", want)

    # houki alone on the chicken genome
    hk = json.loads((RES / "houki" / f"{want['houki']}.json").read_text())
    out["houki"] = {k: _min_rec(v) for k, v in hk.items()}
    lad = RES / "figures" / f"houki-{want['houki']}.json"
    if lad.exists():
        out["houki_ladder_date"] = max(v["date"] for v in json.loads(lad.read_text()).values()
                                       if isinstance(v, dict) and "date" in v)

    # houki alone, per statistic set (stage `stats`); the newest record
    stp = sorted((RES / "perstat").glob("houki-*.json"), key=lambda p: p.stat().st_mtime)
    if stp:
        st = json.loads(stp[-1].read_text())
        out["stats"] = {"version": stp[-1].stem.removeprefix("houki-"),
                        "jobs": {k: _min_rec(v) for k, v in st.items()}}

    # the one-command reproduction
    stem = RES / "reproduce" / f"selscan-{want['selscan']}_houki-{want['houki']}"
    out["reproduce"] = {**json.loads(Path(f"{stem}.json").read_text()),
                        "text": Path(f"{stem}.txt").read_text().strip("\n")}
    out["reproduce"].pop("source", None)

    # a second machine: bench/portable.py diagnose, m1-10 only (the chicken
    # repeats on it vary several-fold between runs of one binary)
    sp2 = RES / "portable" / f"{SECOND}.json"
    if sp2.exists():
        pr = json.loads(sp2.read_text())
        out["second"] = {"host": pr["meta"]["host"], "checkout": pr["meta"].get("checkout"),
                         "jobs": {k.split("/", 2)[2]: {x: v[x] for x in ("wall", "load", "scan", "maxrss_mib", "date")}
                                  for k, v in pr["jobs"].items() if k.startswith("diag/m1-10/")}}

    have = comparisons(out)
    lost = lost_comparisons(read_manifest(), have)
    if lost and not a.drop:
        print(f"{DATA.relative_to(REPO)} is not written: {len(lost)} comparison(s) of "
              f"{MANIFEST.relative_to(REPO)} have no record for the versions collected:", file=sys.stderr)
        for case, gone in lost.items():
            print(f"  {case}: {', '.join(gone)}", file=sys.stderr)
        print("Run what is missing (`make refresh`), or pass --drop to take them out of the docs.",
              file=sys.stderr)
        sys.exit(1)
    DATA.parent.mkdir(parents=True, exist_ok=True)
    DATA.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    write_manifest(have)
    print(f"wrote {DATA.relative_to(REPO)} ({', '.join(f'{t} {v}' for t, v in want.items())})")
    for case, gone in lost.items():
        print(f"dropped from {MANIFEST.relative_to(REPO)}: {case}: {', '.join(gone)}")


# -- the comparisons the docs must keep -----------------------------------------

ORDER = (*TOOLS[:6], "hapbin-bin", *TOOLS[6:])


def comparisons(d: dict) -> dict[str, list[str]]:
    """Every case results.json compares tools on -> the tools it has a figure
    for (a run stopped at its time limit counts: the docs print it so)."""
    out: dict[str, set] = {}

    def put(case: str, tool: str) -> None:
        out.setdefault(case, set()).add(tool)
    for s, per_t in d["tools"]["sets"].items():
        for t, x in per_t.items():
            for tool in x["tools"]:
                put(f"sets/{s}/{t}", tool)
    for tool, points in d["tools"]["chr10_threads"].items():
        for t, _ in points:
            put(f"chr10/{t}", tool)
    for t, by_tool in d["tools"]["sim"]["ladders"].items():
        for tool, points in by_tool.items():
            for p in points:
                put(f"sim/{p['m']}/{t}", tool)
    for name, c in d.get("scenarios", {}).get("cases", {}).items():
        for run, per_t in c["runs"].items():
            for t, row in per_t.items():
                for tool in row:
                    put(f"scenarios/{name}/{run}/{t}", tool)
    for key in d.get("phases", {}).get("jobs", {}):
        for tool in d["phases"]["jobs"][key]:
            put(f"phases/{key}", tool)
    for key in d["h2h"]:
        panel, tool, t = key.split("/")
        put(f"h2h/{panel}/{t}", tool)
    for job in d["m1"]["houki"]:
        put(f"m1/{job}", "houki")
    for tool, jobs in d["m1"].get("tools", {}).items():
        for job in jobs:
            put(f"m1/{job}", tool)
    for job in d["large"]:
        put(f"large/{job}", "houki")
    for tool, jobs in d.get("large_tools", {}).items():
        for job in jobs:
            put(f"large/{job}", tool)
    for key in d["compat"]["timings"]:
        case, tool = key.rsplit(".", 1)
        put(f"compat/{case}", tool)
    rank = {k: i for i, k in enumerate(ORDER)}
    return {case: sorted(ts, key=lambda k: (rank.get(k, len(rank)), k)) for case, ts in sorted(out.items())}


def lost_comparisons(listed: dict, have: dict) -> dict[str, list[str]]:
    """case -> the tools the list names and `have` lacks."""
    lost = {case: [k for k in ts if k not in have.get(case, [])] for case, ts in listed.items()}
    return {case: ts for case, ts in lost.items() if ts}


def read_manifest() -> dict:
    return json.loads(MANIFEST.read_text())["cases"] if MANIFEST.exists() else {}


def write_manifest(cases: dict) -> None:
    """One case a line, so that a diff shows what came and what went."""
    lines = ",\n".join(f"  {json.dumps(case)}: {json.dumps(ts)}" for case, ts in cases.items())
    comment = ("The comparisons the docs keep: every case docs/data/results.json compares tools on, and "
               "the tools it has figures for. Written by `bench/docgen.py collect`, which stops when "
               "one of them has no record any more (--drop lets it go), and compared with "
               "results.json by `bench/docgen.py check`.")
    MANIFEST.write_text('{\n "_comment": ' + json.dumps(comment) + ',\n "cases": {\n' + lines + "\n }\n}\n")


# -- formatting ----------------------------------------------------------------


def sig3(x: float) -> str:
    """Three significant figures, whole seconds from 100: 2.23, 99.3, 1,858."""
    return f"{x:.2f}" if x < 10 else f"{x:.1f}" if x < 100 else f"{x:,.0f}"


def tsec(x: float) -> str:
    """Seconds in the tool tables: 2.23, 389.5, 1,858."""
    return f"{x:.2f}" if x < 10 else f"{x:.1f}" if x < 1000 else f"{x:,.0f}"


def cpu(x: float) -> str:
    return f"{x:,.1f}" if x < 1000 else f"{x:,.0f}"


def hsec(x: float) -> str:
    """houki on the small simulated panels: 0.066, 0.43, 3.31."""
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def sig2(x: float) -> str:
    """Two significant figures: 570, 1,200, 44."""
    if x <= 0:
        return "0"
    k = int(math.floor(math.log10(x))) - 1
    v = round(x, -k)
    return f"{v:,.0f}" if k >= 0 else f"{v:.{-k}f}"


def mem(mib: float) -> str:
    """5.5 MiB, 72 MiB, 3.3 GiB."""
    return f"{mib:.1f} MiB" if mib < 10 else f"{mib:,.0f} MiB" if mib < 1024 else f"{mib / 1024:.1f} GiB"


def e1(x: float) -> str:
    """3.4e-6, not 3.4e-06."""
    m, e = f"{x:.1e}".split("e")
    return f"{m}e{int(e)}"


def less_mem(theirs: float, ours: float, who: str = "selscan's") -> str:
    """houki's memory against another tool's, in words."""
    r = theirs / ours
    if r >= 1.5:
        return f"{r:.1f}× less than {who}"
    if r <= 1 / 1.5:
        return f"{1 / r:.1f}× more than {who}"
    return f"about the same as {who}"


def times(r: float) -> str:
    """A ratio of two times: 0.5×, 1.4×, 14×, 1,623×."""
    return f"{r:.1f}×" if r < 9.95 else f"{r:,.0f}×"


def ratio(a: float, b: float) -> str:
    return times(a / b)


def listing(parts: list[str]) -> str:
    """a, b and c."""
    return parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + f" and {parts[-1]}"


def duration(x: float) -> str:
    """2.2 seconds, 2.7 minutes, 31 minutes, 10.5 hours."""
    if x < 60:
        return f"{x:.1f} seconds"
    if x < 3600:
        m = x / 60
        return f"{m:.1f} minutes" if m < 10 else f"{m:.0f} minutes"
    return f"{x / 3600:.1f} hours"


def hms(x: float) -> str:
    """Durations: 45 s, 13.6 min, 1.7 h."""
    if x < 59.5:
        return f"{round(x)} s"
    if x < 3570:
        return f"{x / 60:.1f} min"
    return f"{x / 3600:.1f} h"


def pct(part: int, whole: int) -> str:
    """A share in percent, with as many decimals as it takes not to round to 100% (or 0%)."""
    if part == whole:
        return "100%"
    x = 100 * part / whole
    for d in range(1, 6):
        t = f"{x:.{d}f}"
        if t not in (f"{100:.{d}f}", f"{0:.{d}f}"):
            return f"{t}%"
    return f"{x:.5f}%"



def table(head: list[str], align: list[str], rows: list[list[str]]) -> str:
    line = lambda cells: "|" + "|".join(f" {c} " if c else " " for c in cells) + "|"  # noqa: E731
    return "\n".join([line(head), "|" + "|".join(align) + "|", *map(line, rows)])


def wrap(text: str, width: int = 76) -> str:
    """Fill the prose paragraphs of a block; tables, code and markers stay."""
    import textwrap
    out, code = [], False
    for para in text.split("\n\n"):
        if para.startswith("```") or code:
            code = para.count("```") % 2 == 1 if not code else para.count("```") % 2 == 0
            out.append(para)
        elif para.lstrip().startswith(("|", "<", "#")):
            out.append(para)
        elif para.startswith("- "):
            out.append(textwrap.fill(" ".join(para[2:].split()), width, initial_indent="- ",
                                     subsequent_indent="  ", break_on_hyphens=False))
        else:
            out.append(textwrap.fill(" ".join(para.split()), width, break_on_hyphens=False))
    return "\n\n".join(out)


def num(x: float) -> str:
    """A seeded whole number as written (60), else three figures."""
    return f"{x:,.0f}" if float(x).is_integer() else sig3(x)


WORDS = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"]


def cpu_name(h: dict) -> str:
    n = re.sub(r"\((R|TM)\)", "", h["cpu"]).replace("  ", " ").strip()
    cores = f"{h['cores']} cores, " if h.get("cores") else ""
    kernel = ".".join(h["kernel"].split(".")[:2])
    return f"{n} ({cores}{h['logical_cpus']} threads), {h['mem_gib']} GiB, Linux {kernel}"


def short_cpu(h: dict) -> str:
    return "Xeon" if "Xeon" in h["cpu"] else re.sub(r"\((R|TM)\)", "", h["cpu"]).strip()


# -- blocks --------------------------------------------------------------------


class R:
    """The renderers; each method is one block name with - as _."""

    def __init__(self, d: dict):
        self.d = d
        self.v = d["versions"]
        self.t = d["tools"]["sets"]
        # The tools shown: those with a record on the chicken or the human
        # set at 44 threads, in TOOLS' order.
        have = {k for s in self.t.values() for k in s.get("44", {}).get("tools", {})}
        self.tools = [k for k in TOOLS if k in have]

    def name(self, tool: str) -> str:
        """A tool with its version, as the tables' heads print it."""
        if tool == "selscan-classic":
            return f"selscan v{self.v.get(tool, self.v['selscan'])}, classic"
        return f"{tool} {'v' if tool == 'selscan' else ''}{self.v[tool]}"

    def tool(self, s: str, t: str, tool: str) -> dict | None:
        return self.t.get(s, {}).get(t, {}).get("tools", {}).get(tool)

    def wall(self, s, t, tool):
        x = self.tool(s, t, tool)
        return x["wall"] if x else None

    # README
    def readme_intro(self) -> str:
        """The two real panels of the comparison."""
        c, h = self.t["chicken"]["44"]["loci"], self.t["human"]["44"]["loci"]
        return (
            "The benchmarks use two public panels and several simulated ones "
            "([simulation.md](docs/simulation.md)).\n\n"
            "- The **chicken panel** holds the whole genomes of 49 chickens, 98 haplotypes on 33 "
            "chromosomes (ENA [PRJEB89160](https://www.ebi.ac.uk/ena/browser/view/PRJEB89160)). "
            "Of its 12.8 million rows, houki keeps 11.3 million loci at MAF 0.05, and the "
            f"comparison uses the {c / 1e6:.1f} million biallelic SNPs among them.\n\n"
            "- The **human panel** is the 1000 Genomes Project's YRI samples, 240 haplotypes "
            f"(122 on chrX) on chromosomes 1–22 and X, with {h / 1e6:.1f} million biallelic SNPs at "
            "MAF 0.05.")

    def readme_time(self) -> str:
        """houki alone on the chicken file, one and 44 threads."""
        h = self.d["houki"]
        return (
            f"On the whole chicken file, houki's iHS with normalisation takes "
            f"{h['defaults/ihs/1']['wall']:.0f} seconds on one thread and "
            f"{h['defaults/ihs/44']['wall']:.1f} seconds on 44. [docs/benchmarks.md](docs/benchmarks.md) "
            "has every timing, the machine and how to repeat them.")

    def readme_tools(self) -> str:
        rows = [[k if k == "houki" else self.name(k)]
                + [f"{sig3(w)} s" if (w := self.wall(s, "44", k)) else "" for s in ("chicken", "human")]
                for k in self.tools]
        return table(["iHS, 44 threads", "Chicken panel", "Human panel"], ["---", "---:", "---:"], rows)

    def readme_lead(self) -> str:
        """houki against the other tools that use the PBWT, by input and thread
        count: the other tool's time over houki's."""
        c10 = {k: dict(v) for k, v in self.d["tools"]["chr10_threads"].items()}
        lad = self.d["tools"]["sim"]["ladders"]
        top = max(p["m"] for p in lad["1"]["houki"])
        others = [k for k in ("selscan", "gensel") if k in self.tools]

        def sim(k, t):
            w = {x: {p["m"]: p.get("wall") for p in lad[t][x]} for x in ("houki", k)}
            return ratio(w[k][top], w["houki"][top]) if w[k].get(top) else ""

        def human(k, t):
            return ratio(self.wall("human", t, k), self.wall("human", t, "houki"))
        units = " and ".join(self.t["human"]["1"]["tools"]["houki"]["units"])
        rows = [["Chicken chr10, 98 haplotypes", *[ratio(c10[k][t], c10["houki"][t]) for k in others for t in (1, 44)]],
                ["YRI chromosomes, 240 haplotypes", *[human(k, t) for k in others for t in ("1", "44")]],
                [f"Simulated 1 Mb, {top:,} haplotypes", *[sim(k, t) for k in others for t in ("1", "44")]]]
        pooled = self.d.get("scenarios", {}).get("cases", {}).get("pooled")
        if pooled:
            runs = pooled["runs"]["ihs"]

            def cell(k, t):
                x, h = runs.get(t, {}).get(k, {}), runs.get(t, {}).get("houki", {})
                return ratio(x["wall"], h["wall"]) if "wall" in x and "wall" in h else ""
            rows.insert(2, [f"1000 Genomes chr19, {pooled['input']['haplotypes']:,} haplotypes",
                            *[cell(k, t) for k in others for t in ("1", "44")]])
        head = ["Time over houki's", *[c for k in others for c in (f"{k}, 1 thread", "44 threads")]]
        under = any(c.startswith("0.") for r in rows for c in r[1:])
        gain = c10["selscan"][1] / c10["selscan"][44]
        return (
            "How houki compares with the other tools that use the PBWT depends on the input and on the "
            "thread count.\n\n"
            + table(head, ["---", *["---:"] * (2 * len(others))], rows)
            + ("\n\nUnder 1× the other tool is the faster one. " if under else "\n\n")
            + f"The one-thread YRI figure covers {units}. On chicken chr10 selscan "
            f"{self.v['selscan']} is {times(gain)} faster at 44 threads than at one, and houki "
            f"{times(c10['houki'][1] / c10['houki'][44])} "
            "([benchmarks.md](docs/benchmarks.md#haplotypes)).")

    # docs/benchmarks.md
    def bench_measured(self) -> str:
        v = self.v
        name = {**{k: v[k] for k in self.tools}, "houki": v["houki"].split("+")[0].split("@")[0],
                "selscan": f"v{v['selscan']}"}
        if "selscan-classic" in name:
            name["selscan-classic"] = f"v{v['selscan']} with `--algorithm classic`"
        rows = [[k, name[k]] for k in self.tools]
        rows.append(["Machine", cpu_name(self.d["host"])])
        text = ("\n\nEvery figure comes from the records that `make refresh` keeps (`bench/refresh.py`,\n"
                "see [testing.md](testing.md)). A tool's records are kept until its version\nchanges.")
        return table(["Tool", "Version"], ["---", "---"], rows) + text

    def bench_summary(self) -> str:
        rows = []
        for s, label in (("chicken", "Chicken genome"), ("human", "1000 Genomes YRI")):
            base = self.wall(s, "44", "houki")
            for i, k in enumerate(TOOLS):
                w = self.wall(s, "44", k)
                if w:
                    rows.append([label if i == 0 else "", "44", k, f"{sig3(w)} s",
                                 "" if k == "houki" else ratio(w, base)])
        m1h = self.d["m1"]["houki"]["ihs/1"]["wall"]
        rows.append(["One million haplotypes", "1", "houki", f"{sig3(m1h)} s", ""])
        for k, jobs in self.m1_tools().items():
            if "ihs/1" in jobs:
                rows.append(["", "1", k, f"{sig3(jobs['ihs/1']['wall'])} s", ratio(jobs["ihs/1"]["wall"], m1h)])
        c, h = self.t["chicken"]["44"], self.t["human"]["44"]
        return (table(["Data", "Threads", "Tool", "Wall", "Time over houki's"],
                      ["---", "---:", "---", "---:", "---:"], rows)
                + f"\n\nThe chicken genome has 98 haplotypes on {len(c['units'])} chromosomes and "
                f"{c['loci'] / 1e6:.1f} million loci. The 1000 Genomes set is the YRI samples, 240 haplotypes "
                f"(122 on chrX) on chromosomes 1–22 and X, with {h['loci'] / 1e6:.1f} million loci. One million "
                "haplotypes is a simulated 10 Mb chromosome.")

    def m1_tools(self) -> dict:
        """The other tools' jobs on the 10 Mb panel of 1,000,000 haplotypes."""
        t = self.d["m1"].get("tools")
        return t if t is not None else {"selscan": {"ihs/1": self.d["m1"]["selscan"]}}

    def _tool_table(self, s: str) -> str:
        rows = []
        for t in ("44", "1"):
            d = self.t[s][t]
            base = d["tools"]["houki"]["wall"]
            label = t if t != "1" else f"1 ({' and '.join(d['units'])})"
            for i, k in enumerate(TOOLS):
                x = d["tools"].get(k)
                if not x:
                    continue
                rows.append([label if i == 0 else "", k, f"{tsec(x['wall'])} s", f"{cpu(x['cpu'])} s",
                             f"{x['maxrss_mib']:,.0f} MiB", "" if k == "houki" else ratio(x["wall"], base)])
        return table(["Threads", "Tool", "Wall", "CPU", "Peak memory", "Time over houki's"],
                     ["---", "---", "---:", "---:", "---:", "---:"], rows)

    def bench_chicken(self) -> str:
        d = self.t["chicken"]["44"]
        n = len(d["units"])
        one = self.d["houki"]["ihs-no-norm/44"]["wall"]
        return (self._tool_table("chicken") + "\n\nPeak memory is the largest over the chromosomes. "
                f"hapbin cannot read a VCF, so its\ninput was converted beforehand, which took {d['conversion']:.1f} s for the genome and is not in its\n"
                f"row. Run as one file of all {n} chromosomes instead of {n} runs, houki takes {one:.2f} s\n"
                "(\"The chicken genome as one file\", below).")

    def bench_human(self) -> str:
        d = self.t["human"]["44"]
        return (self._tool_table("human") + f"\n\nConverting the input for hapbin took {d['conversion']:.1f} s "
                f"for the {len(d['units'])} chromosomes.")

    def bench_agreement(self) -> str:
        rows = []
        for s, label in (("chicken", "Chicken genome"), ("human", "YRI, chr1–22 and X")):
            ag = self.t[s]["44"]["agreement"]
            first = True
            for k in TOOLS[1:]:
                g = ag.get(k)
                if not g:
                    continue
                rows.append([label if first else "", k, pct(g["shared"], g["houki_loci"]), f"{g['r']:.4f}",
                             pct(round(g["within_1pct"] * 1_000_000), 1_000_000), e1(g["median_rel"])])
                first = False
        return table(["Set", "Tool", "Shared loci", "r", "iHH within 1%", "Median difference"],
                     ["---", "---", "---:", "---:", "---:", "---:"], rows)

    def bench_phases(self) -> str:
        """Load and scan apart on the widest panel, by each tool's own timers."""
        ph = self.d["phases"]
        unit = "sim_m1000000"
        row = ph["jobs"][f"{unit}/44"]
        names = {"hapbin-bin": "hapbin, binary input"}
        cell = lambda x: f"{sig3(x)} s" if x is not None else ""  # noqa: E731
        rows = [[names.get(k, k), cell(row[k]["load"]), cell(row[k]["scan"]), cell(row[k]["wall"])]
                for k in ORDER if k in row]
        untimed = [k for k in ORDER if k in row and row[k]["load"] is None]
        text = ("Each tool's own timers split its run into reading the input and the scan "
                f"(`bench/phases.py`). This table is for {int(unit.split('_m')[1]):,} haplotypes (see \"Haplotypes\" "
                "below) at 44 threads."
                + (f" {listing(untimed)} prints no timers, so the table has only its wall time."
                   if untimed else "")
                + "\n\n" + table(["Tool", "Load", "Scan", "Wall"], ["---", "---:", "---:", "---:"], rows))
        s, h = row["selscan"], row["houki"]
        text += (f"\n\nDecompressing the VCF alone with `zcat` on one thread takes {sig3(ph['zcat'][unit])} s. "
                 f"houki decompresses in parallel and loads in {sig3(h['load'])} s. selscan's load takes "
                 f"{sig3(s['load'])} s, which is {100 * s['load'] / s['wall']:.0f}% of the run of its default "
                 "engine.")
        if "hapbin" in row:
            text += (" hapbin reads its input as uncompressed text, and its load time here also includes "
                     "writing the output."
                     + (f" In its own binary format (made by `hapbinconv` in {ph['hapbinconv'][unit]:.1f} s), "
                        f"the input loads in {sig3(row['hapbin-bin']['load'])} s." if "hapbin-bin" in row else ""))
        small = {key: r for key, r in ph["jobs"].items() if not key.startswith(unit)}
        loads = {k: max(r[k]["load"] for r in small.values() if k in r and r[k]["load"] is not None)
                 for k in ("houki", "selscan", "hapbin") if any(k in r for r in small.values())}
        if loads:
            most = max(loads.values())
            text += (" On chicken chr10, human chr22 and 100,000 haplotypes, at one and at 44 threads, "
                     f"{listing(list(loads))} load in "
                     + ("under a second" if most < 1 else f"at most {sig3(most)} s")
                     + (f", and rehh takes {ph['rehh_read'][0]:.0f} to {ph['rehh_read'][1]:.0f} s to read "
                        "the VCF into R." if "rehh_read" in ph else "."))
        return text

    def bench_genome(self) -> str:
        h = self.d["houki"]
        n = h["ihs-no-norm/44"].get("n", 5)
        t1 = table(["Threads", "`--ihs --no-norm`", "Peak RSS"], ["---"] * 3,
                   [[t, f"{h[f'ihs-no-norm/{t}']['wall']:.2f} s", f"{h[f'ihs-no-norm/{t}']['maxrss_mib']:,.0f} MiB"]
                    for t in ("22", "44", "88")])
        rows = []
        for key, label in (("ihs", "`--ihs`"), ("ihs,nsl", "`--ihs --nsl`"),
                           ("ihs,nsl,ihh12,h12", "`--ihs --nsl --ihh12 --h12`")):
            x = h[f"defaults/{key}/44"]
            rows.append([label, f"{x['wall']:.2f} s", f"{x['maxrss_mib']:,.0f} MiB"])
        t2 = table(["Statistics", "Wall", "Peak RSS"], ["---"] * 3, rows)
        x = h["defaults/ihs/44"]
        spread = [h[f"defaults/{k}/44"] for k in ("ihs,nsl", "ihs,nsl,ihh12,h12")]
        text = (f"Of the {x['wall']:.2f} s, loading takes {x['load']:.2f} s and the scan {x['scan']:.2f} s. The rest goes\n"
                "to normalisation and windows.")
        if all(s.get("max_wall") for s in spread):
            text += (" The runs with more statistics varied more\nbetween repeats ("
                     + " and ".join(f"{s['wall']:.2f}–{s['max_wall']:.2f} s" for s in spread)
                     + "), because the disks\nthat take their output slow down when large files are written "
                     "one after the other.")
        one = h["defaults/ihs/1"]
        text += (f" `--ihs`\nwith every default at one thread takes {one['wall']:.1f} s "
                 f"(minimum of {['zero', 'one', 'two', 'three', 'four', 'five'][one.get('n') or 3]}).")
        words = ["zero", "one", "two", "three", "four", "five", "six", "seven"]
        return ("Here houki reads the whole chicken file (`data/bench/real.vcf.gz`, 12.8 million rows\n"
                "and 11.3 million loci at MAF 0.05) and runs all 33 chromosomes at once. Times are\n"
                f"the minimum of {words[n]} runs.\n\n{t1}\n\n"
                "With every default, houki also normalises and writes window summaries in the\n"
                f"same run. These times are at 44 threads, again the minimum of {words[n]} runs.\n\n{t2}\n\n{text}")

    def bench_stats(self) -> str:
        st = self.d.get("stats")
        if not st:
            return "No records yet: `make refresh STAGES=stats`."
        j = st["jobs"]
        sets = (("ihs", "`--ihs`"), ("nsl", "`--nsl`"), ("ihs,nsl", "`--ihs --nsl`"),
                ("ihh12", "`--ihh12`"), ("h12", "`--h12`"),
                ("ihs,nsl,ihh12,h12", "`--ihs --nsl --ihh12 --h12`"),
                ("xpehh", "`--xpehh`"), ("xpnsl", "`--xpnsl`"), ("rsb", "`--rsb`"),
                ("xpehh,xpnsl", "`--xpehh --xpnsl`"), ("xpehh,xpnsl,rsb", "`--xpehh --xpnsl --rsb`"),
                ("xpehh,xpnsl,rsb/separate", "the same, `--separate-passes`"),
                ("unphased/ihs", "`--unphased --ihs`"), ("unphased/ihs,nsl", "`--unphased --ihs --nsl`"),
                ("unphased/rsb", "`--unphased --rsb`"),
                ("unphased/xpehh,xpnsl,rsb", "`--unphased --xpehh --xpnsl --rsb`"))
        rows = []
        for key, label in sets:
            a, b = j.get(f"chr10/{key}/1"), j.get(f"genome/{key}/44")
            rows.append([label, f"{a['wall']:.2f} s" if a else "", f"{b['wall']:.2f} s" if b else "",
                         f"{b['maxrss_mib']:,.0f} MiB" if b else ""])
        t = table(["Statistics", "chr10, 1 thread", "Genome, 44 threads", "Peak RSS"],
                  ["---", "---:", "---:", "---:"], rows)
        n = min(x.get("n") or 5 for x in j.values())
        words = ["zero", "one", "two", "three", "four", "five", "six", "seven"]
        w = lambda u, k, th: j[f"{u}/{k}/{th}"]["wall"]  # noqa: E731
        joint = {u: (j[f"{u}/xpehh,xpnsl,rsb/{th}"], j[f"{u}/xpehh,xpnsl,rsb/separate/{th}"])
                 for u, th in (("chr10", 1), ("genome", 44))}
        three = sum(w("chr10", k, 1) for k in ("xpehh", "xpnsl", "rsb"))
        c, g = joint["chr10"], joint["genome"]
        return ("houki ran each statistic alone and in the combinations that share a pass,\n"
                "without normalisation (`--no-norm`): on chicken chr10 at one thread, and on\n"
                "the whole chicken genome as one file at 44 threads. The XP statistics compare\n"
                f"the first 24 samples with the other 25. Times are the minimum of {words[n]} runs\n"
                f"of houki {st['version'].split('+')[0]}, and the peak RSS is the genome run's.\n\n{t}\n\n"
                "XP-EHH, XP-nSL and Rsb share one pass. On chr10 the three take "
                f"{c[0]['wall']:.2f} s together,\n{c[1]['wall']:.2f} s with `--separate-passes` "
                f"and {three:.2f} s as three runs. On the genome\nthe shared pass takes "
                f"{g[0]['wall']:.2f} s against {g[1]['wall']:.2f} s, but holds more in memory "
                f"({g[0]['maxrss_mib']:,.0f} MiB\nagainst {g[1]['maxrss_mib']:,.0f} MiB).")

    # the cases of bench/scenarios.py
    def case(self, name: str) -> dict:
        return self.d["scenarios"]["cases"][name]

    def _case_table(self, per_t: dict) -> str:
        """One case at each thread count: a row per tool."""
        rows = []
        for t, row in per_t.items():
            base = row.get("houki", {}).get("wall")
            first = True
            for k in TOOLS:
                x = row.get(k)
                if not x:
                    continue
                if "wall" in x:
                    rows.append([t if first else "", k, f"{tsec(x['wall'])} s", f"{cpu(x['cpu'])} s",
                                 mem(x["maxrss_mib"]), "" if k == "houki" or not base else ratio(x["wall"], base)])
                else:
                    rows.append([t if first else "", k, "stopped", "", "", ""])
                first = False
        return table(["Threads", "Tool", "Wall", "CPU", "Peak memory", "Time over houki's"],
                     ["---:", "---", "---:", "---:", "---:", "---:"], rows)

    def _case_loci(self, per_t: dict) -> str:
        """The agreement of every tool with houki in one case, in a sentence."""
        gs = [x["agreement"] for row in per_t.values() for x in row.values() if "agreement" in x]
        if not gs:
            return ""
        same = all(g["houki"] == g["tool"] == g["shared"] for g in gs)
        n = gs[0]["houki"]
        return (f" Every tool writes the same {n:,} loci as houki." if same else
                f" Of houki's {n:,} loci, the other tools share at least {min(g['shared'] for g in gs):,}.")

    def bench_pooled(self) -> str:
        c = self.case("pooled")
        i, runs = c["input"], c["runs"]["ihs"]
        tg = runs.get("1", {}).get("tidygensel", {})
        imp = (f" tidygensel's time includes importing the VCF ({tg['read']:.1f} s of its {tg['wall']:.1f} s "
               "at one thread)." if "read" in tg else "")
        return (f"The input is chromosome 19 of the 1000 Genomes high-coverage panel with all {i['samples']:,} "
                f"individuals: {i['haplotypes']:,} haplotypes and {i['rows']:,} biallelic SNPs, of which "
                f"{i['rows_maf']:,} have MAF 0.05 or more. Every tool computed iHS and applied the MAF "
                f"filter itself.\n\n{self._case_table(runs)}\n\n"
                + (self._case_loci(runs) + imp).strip())

    def bench_populations(self) -> str:
        c = self.case("populations")
        i = c["input"]
        sizes = sorted(i["populations"].values())
        cut = c.get("cut")
        return (f"Here iHS and nSL are computed in each of the {len(sizes)} populations of the same file "
                f"({sizes[0]} to {sizes[-1]} individuals each). houki (`--pops`), gensel and tidygensel read "
                "the one file with a list of the samples of each population, and score every population "
                f"in one run.\n\n{self._case_table(c['runs']['vcf'])}\n\n"
                "selscan reads one VCF per population. "
                + (f"Cutting the {cut['commands']} files with `bcftools view -S` took {duration(cut['wall'])} at "
                   "one thread, which is not in the table. " if cut else "")
                + "houki ran on the same files, one run per population, and each row is the sum of those runs."
                f"\n\n{self._case_table(c['runs']['cut'])}\n\n" + self._case_loci(c["runs"]["vcf"]).strip())

    def bench_xp(self) -> str:
        c = self.case("xp")
        i = c["input"]
        (a, na), (b, nb) = i["populations"].items()
        runs = c["runs"]["xpehh,xpnsl"]
        cut = c.get("cut")
        return (f"XP-EHH and XP-nSL on chromosome 1 of the same panel, {a} ({na} individuals) against {b} "
                f"({nb}), on the {i['rows']:,} biallelic SNPs that vary in the two together. No MAF filter "
                "applies. houki, gensel and tidygensel read one file and two lists of samples and compute "
                "both statistics in one run. selscan reads one VCF per population"
                + (f", cut beforehand in {cut['wall']:.0f} seconds that are not in the table," if cut else "")
                + f" and runs once per statistic, so its rows are the sum of two runs.\n\n"
                f"{self._case_table(runs)}\n\n" + self._case_loci(runs).strip())

    def _reach_table(self, runs: dict, label) -> tuple[str, list[str]]:
        """Wall time at one thread per reach; the tools stopped at a limit."""
        short = {"selscan-classic": "classic"}
        have = [k for k in TOOLS if any(k in per.get("1", {}) for per in runs.values())]
        rows, stopped = [], []
        for reach, per in runs.items():
            row = per.get("1", {})
            cells = []
            for k in have:
                x = row.get(k)
                cells.append("" if not x else sig3(x["wall"]) if "wall" in x else "stopped")
                if x and "wall" not in x and isinstance(x.get("stopped"), (int, float)):
                    stopped.append(f"{k} was stopped at its limit of {x['stopped'] / 3600:.0f} h at "
                                   f"{label(int(reach))}, and larger bounds were not run.")
            rows.append([label(int(reach)), *cells])
        return table(["Bound", *[short.get(k, k) for k in have]], ["---:"] * (1 + len(have)), rows), stopped

    def bench_reach(self) -> str:
        sw, wi = self.case("sweep"), self.case("window")
        bp = lambda x: f"{x / 1e6:g} Mb" if x >= 1e6 else f"{x / 1e3:g} kb"  # noqa: E731
        t1, s1 = self._reach_table(sw["runs"], bp)
        t2, s2 = self._reach_table(wi["runs"], lambda x: f"{x:,} sites")
        sim = sw["input"]["simulation"]
        chrom, a, b = re.fullmatch(r"(\w+):(\d+)-(\d+)", wi["input"]["region"]).groups()
        region = f"{chrom}:{int(a):,}–{int(b):,}"
        return (f"The first input is a simulated hard sweep: {sw['input']['haplotypes']:,} haplotypes on "
                f"{sim['length'] / 1e6:.0f} Mb with {sw['input']['rows']:,} rows, the selected allele taken from "
                f"{sim['start_frequency']} to {sim['end_frequency']} in the middle (`bench/scenarios.py`, msprime). "
                "iHS ran at one thread with the curves stopped 50 kb to 5 Mb from the core (`--max-extend`). "
                f"Wall time in seconds (classic is selscan's classic engine):\n\n{t1}\n\n"
                + " ".join(s1) + ("\n\n" if s1 else "")
                + f"The second input is {region} of the 1000 Genomes file above, "
                f"{wi['input']['haplotypes']:,} haplotypes and {wi['input']['rows']:,} rows. nSL ran at one thread "
                "with the curves stopped 10 to 1,000 sites from the core (`--max-extend-nsl`). Wall time in "
                f"seconds:\n\n{t2}" + ("\n\n" + " ".join(s2) if s2 else ""))

    def bench_haplotypes(self) -> str:
        lad = {k: {p["m"]: p for p in v} for k, v in self.d["tools"]["sim"]["ladder"].items()}
        rows = []
        for m in (10, 100, 1000, 10_000, 100_000, 1_000_000):
            for i, k in enumerate(TOOLS):
                p = lad.get(k, {}).get(m)
                if p and "wall" in p:
                    w = f"{sig3(p['wall'])} s" if p["wall"] > 0 else "< 0.01 s"
                    rows.append([f"{m:,}" if i == 0 else "", k, w, mem(p["maxrss_mib"])])
        out = table(["Haplotypes", "Tool", "Wall", "Peak memory"], ["---:", "---", "---:", "---:"], rows)
        notes = []
        for k in self.tools:
            stop = [p for p in lad.get(k, {}).values() if "stopped" in p]
            if stop:
                s = stop[0]["stopped"]
                lim = f"its {s / 3600:.0f} h limit" if isinstance(s, (int, float)) else "a failure"
                notes.append(f"{k} ran out of {lim} at {stop[0]['m']:,} haplotypes, so its larger sizes\n"
                             "were not run.")
        zero = [m for m, p in sorted(lad.get("houki", {}).items()) if p.get("wall") == 0]
        if zero:
            nxt = min((m for m, p in lad["houki"].items() if m > max(zero) and p.get("wall")), default=None)
            if nxt:
                notes.append(f"houki's runs under {nxt:,} haplotypes took less than GNU time's\n"
                             "resolution of 10 ms, shown as < 0.01 s.")
        top = lad.get("houki", {}).get(1_000_000)
        if top:
            vs = [f"{k} {ratio(lad[k][1_000_000]['wall'], top['wall'])}" for k in self.tools[1:]
                  if lad.get(k, {}).get(1_000_000, {}).get("wall")]
            if vs:
                notes.append("At one million haplotypes the other tools take these multiples of houki's\n"
                             "time: " + listing(vs) + ".")
        out += "\n\n" + " ".join(notes)
        # Every thread count measured: wall time, and the ratio to houki's.
        lads = {int(t): {k: {p["m"]: p for p in v} for k, v in per.items()}
                for t, per in self.d["tools"]["sim"].get("ladders", {}).items()}
        if len(lads) > 1:
            rows = []
            for m in (100_000, 1_000_000):
                for i, t in enumerate(sorted(lads)):
                    cells = []
                    for k in self.tools:
                        p = lads[t].get(k, {}).get(m)
                        cells.append(sig3(p["wall"]) if p and "wall" in p else "")
                    rows.append([f"{m:,}" if i == 0 else "", str(t)] + cells)
            short = {"selscan-classic": "classic"}
            out += ("\n\nWall time in seconds by thread count (classic is selscan's classic engine):\n\n"
                    + table(["Haplotypes", "Threads", *[short.get(k, k) for k in self.tools]],
                            ["---:"] * (2 + len(self.tools)), rows))
        return out

    def bench_simulated(self) -> str:
        b = self.d["baseline"]["cases"]
        rows = []
        size = {"dense": "100 / 100 Mb", "mid": "2,000 / 10 Mb", "cohort": "10,000 / 5 Mb",
                "long": "100 / 772 Mb"}
        for p in SIM_PANELS:
            for i, t in enumerate(("1", "22", "44", "88")):
                h = b[p]["threads"][t]
                s = self.d["h2h"].get(f"{p}/selscan/{t}")
                rows.append([p if i == 0 else "", size[p] if i == 0 else "", t, f"{hsec(h['wall'])} s",
                             f"{cpu(s['wall'])} s" if s else "", f"{sig2(s['wall'] / h['wall'])}×" if s else "",
                             f"{h['maxrss_mib']:.0f} MiB"])
        out = table(["Panel", "Haplotypes / length", "Threads", "houki", "selscan", "Ratio", "houki peak RSS"],
                    ["---"] * 7, rows)
        parts = []
        for p in SIM_PANELS:
            r = sorted(x["maxrss_mib"] for k, x in self.d["h2h"].items()
                       if k.startswith(p + "/") and k.rsplit("/", 1)[1] in ("1", "22", "44", "88"))
            if r:
                a, z = round(r[0]), round(r[-1])
                parts.append(f"{a} MiB ({p})" if a == z else f"{a}–{z} MiB ({p})")
        return out + "\n\nselscan's peak RSS on these panels is " + ", ".join(parts[:-1]) + f" and {parts[-1]}."

    def bench_m1(self) -> str:
        h = self.d["m1"]["houki"]
        other = self.m1_tools()
        c = self.d["m1"].get("concordance") or {}

        def dur(w: float) -> str:
            return f"{w:,.0f} s ({w / 3600:.1f} h)" if w >= 3600 else f"{sig3(w)} s"
        rows = []
        for key, label, t in (("ihs/1", "houki `--ihs`", "1"), ("ihs,nsl/1", "houki `--ihs --nsl`", "1"),
                              ("ihs,nsl/22", "houki `--ihs --nsl`", "22")):
            x = h[key]
            rows.append([label, t, str(x.get("n") or ""), dur(x["wall"]),
                         f"{num(x['load'])} s" if "load" in x else "", f"{num(x['scan'])} s" if "scan" in x else "",
                         mem(x["maxrss_mib"]) if x.get("maxrss_mib") else ""])
        for k, jobs in other.items():
            for t in ("1", "22"):
                x = jobs.get(f"ihs/{t}")
                if x:
                    rows.append([k, t, "1", dur(x["wall"]), f"{num(x['read'])} s" if "read" in x else "",
                                 f"{num(x['scan'])} s" if "scan" in x else "", mem(x["maxrss_mib"])])
        out = table(["", "Threads", "Runs", "Wall", "Load", "Scan", "Peak RSS"], ["---"] * 7, rows)
        i1, b1, b22 = h["ihs/1"], h["ihs,nsl/1"], h["ihs,nsl/22"]
        one = [f"{k} {ratio(j['ihs/1']['wall'], i1['wall'])}" for k, j in other.items() if "ihs/1" in j]
        many = [f"{k} {ratio(j['ihs/22']['wall'], b22['wall'])}" for k, j in other.items() if "ihs/22" in j]
        text = "At one thread the other tools take these multiples of houki's time for iHS: " + listing(one) + "."
        if many:
            text += (" At 22 threads, against houki's run of iHS and nSL together, they are "
                     + listing(many) + ".")
        s = other.get("selscan", {}).get("ihs/1")
        if s and i1.get("maxrss_mib"):
            text += (f" houki's peak RSS is {mem(i1['maxrss_mib'])}, "
                     f"{less_mem(s['maxrss_mib'], i1['maxrss_mib'])} ({mem(s['maxrss_mib'])}).")
        if i1.get("load") and b22.get("load"):
            text += (f" Loading takes {100 * i1['load'] / i1['wall']:.0f}% of houki's run at one thread and "
                     f"{100 * b22['load'] / b22['wall']:.0f}% at 22. The two one-thread rows show that "
                     "the load does not depend on the statistics.")
        if "read" in other.get("tidygensel", {}).get("ihs/1", {}):
            text += (" tidygensel's load is its import of the VCF into a file of one byte per genotype, "
                     "which is also what its memory holds.")
        conc = ""
        if c:
            conc = (f"\n\nhouki reports every one of selscan's {c['selscan']:,}\n"
                    f"loci, with identical allele frequencies. iHH agrees within selscan's printed\n"
                    f"digits ({e1(c['ihh_rel_max'])} relative at most), and iHS within {e1(c['ihs_abs_max'])}.")
            if c.get("houki_only"):
                conc += (f" houki also scores {c['houki_only']:,}\nloci that selscan discards; selscan logged "
                         "each as reaching the chromosome\nedge, and all lie within 1 Mb of an end\n"
                         "([Sequence ends](compatibility.md#sequence-ends)).")
        ns = sorted({x.get("n") for x in h.values() if x.get("n")})
        ran = [k for k in other if k != "selscan-classic"]
        classic = (" Its classic engine ran at one thread only." if "selscan-classic" in other else "")
        return ("This simulated panel has 1,000,000 haplotypes on one 10 Mb chromosome, with\n"
                "71,961 rows and 14,893 loci at MAF 0.05 (`bench/scale_sim.py`, msprime).\n"
                f"The other tools ({listing(ran)}) ran iHS once per thread "
                f"count. selscan v{self.v['selscan']} ran\n"
                f"with `--ihs --pmap --maf 0.05 --cutoff 0.05` and its default\n"
                f"`--max-extend` (1 Mb, as houki's).{classic} houki's figures are medians of "
                + " or ".join(["zero", "one", "two", "three", "four", "five"][n] for n in ns)
                + "\nruns (`bench/refresh.py`, stage `m1`). All runs were timed with GNU\n`time -v`, one job at a time."
                f"\n\n{out}\n\n{text}{conc}")

    def large(self, key: str) -> dict | None:
        return self.d.get("large", {}).get(key)

    def bench_large(self) -> str:
        """The chromosome-scale panels; one row per job."""
        rows, notes = [], []
        label = {"chr250": "250 Mb", "genome": "Genome"}
        for key, x in self.d.get("large", {}).items():
            name, stats, t = key.split("/")
            if name == "chr250" and stats == "ihs" and t == "44":
                continue  # the same pass as iHS and nSL; noted below
            shown = label[name] if not rows or rows[-1][-1] != name else ""
            rows.append([shown, "houki", {"ihs": "iHS", "ihs,nsl": "iHS, nSL"}.get(stats, stats), t, hms(x["wall"]),
                         hms(x["load"]), hms(x["scan"]), mem(x["maxrss_mib"]), name])
        if not rows:
            return "No chromosome-scale run is recorded."
        a = self.large("chr250/ihs,nsl/44")
        a22, a1, ai = self.large("chr250/ihs,nsl/22"), self.large("chr250/ihs/1"), self.large("chr250/ihs/44")
        head = (f"These panels use the model of \"One million haplotypes\" (`bench/scale_sim.py`).\n"
                f"The 250 Mb panel has {a['haplotypes']:,} haplotypes on one chromosome, with {a['rows']:,} rows, "
                f"{a['loci']:,}\nloci at MAF 0.05 and {a['vcf_bytes'] / 1e9:.0f} GB of bgzip VCF. "
                + ("houki ran at every thread count shown and the other tools at 44 threads"
                   if self.large_tools() else "Only houki ran")
                + ", once each and\nwithout normalisation.")
        g = self.large("genome/ihs,nsl/44")
        if g:
            head += (f" The genome is the 22 human autosomes at their GRCh38\nlengths, one file each, with "
                     f"{g['rows']:,} rows, {g['loci']:,} loci and {g['vcf_bytes'] / 1e12:.2f} TB in total. "
                     "Its\ntimes are summed over the files, and its peak memory is the largest of them.")
        ls = self.d.get("large_selscan", {})
        sel = ls.get("chr250/ihs/44")
        others = {k: j["chr250/ihs/44"] for k, j in self.large_tools().items() if "chr250/ihs/44" in j}
        i = next(k for k, r in enumerate(rows) if r[-1] == "chr250" and r[3] == "44") + 1
        for k, x in reversed(others.items()):
            rows.insert(i, ["", k, "iHS", "44", hms(x["wall"]), "", "", mem(x["maxrss_mib"]), "chr250"])
        tab = table(["Panel", "Tool", "Statistics", "Threads", "Wall", "Load", "Scan", "Peak RSS"],
                    ["---", "---", "---", "---:", "---:", "---:", "---:", "---:"],
                    [r[:-1] for r in rows])
        notes.append(f"Loading takes {100 * a['load'] / a['wall']:.0f}% of the 44-thread run, in which houki decompresses "
                     f"and\nparses {a['vcf_bytes'] / a['load'] / 1e6:,.0f} MB of bgzip per second ({a['rows'] * a['haplotypes'] * 2 / a['load'] / 1e9:.1f} GB of VCF text).")
        if ai:
            notes.append(f"At 44 threads, iHS alone takes as long as iHS with nSL ({hms(ai['wall'])}), because\n"
                         "both share one pass.")
        if a1:
            notes.append(f"Memory is the panel itself, one bit per haplotype and locus\n"
                         f"({a['loci'] * a['haplotypes'] / 8 / 2**30:.0f} GiB here).")
        if others:
            hi = ai or a
            notes.append("At 44 threads the other tools take these multiples of houki's time: "
                         + listing([f"{k} {ratio(x['wall'], hi['wall'])}" for k, x in others.items()])
                         + ". selscan ran as\n`selscan --ihs --pmap --maf 0.05 --cutoff 0.05`.")
        if sel:
            c = ls.get("concordance") or {}
            if c:
                got = ("all of them" if c['shared'] == c['selscan'] else f"{c['shared']:,}")
                notes.append(f"Of selscan's {c['selscan']:,} loci, houki reports {got}, with iHS "
                             f"within\n{e1(c['ihs_abs_max'])} and iHH within {e1(c['ihh_rel_max'])} relative.")
        notes.append("The 250 Mb file was read from the file-system cache, not from disk.")
        if g:
            cached, disks = a['vcf_bytes'] / a['load'], g['vcf_bytes'] / g['load']
            # Within a fifth of the cached rate, the disks do not hold the load back.
            rate = (f"houki still loaded it at the same rate\n({disks / 1e6:.0f} MB of bgzip per second), "
                    "so loading is limited by decompression and parsing,\nnot by the disks."
                    if disks >= 0.8 * cached else
                    f"There houki loaded {disks / 1e6:.0f} MB of bgzip per second,\nso the disks limit "
                    "the genome's load, not decompression and parsing.")
            notes.append(f"The genome's {g['vcf_bytes'] / 1e12:.1f} TB do not fit in that cache "
                         f"({self.d['host'].get('mem_gib', '?')} GiB of memory), so it was\nread mostly from "
                         f"hard drives in a ZFS pool. {rate} The genome takes "
                         f"{g['wall'] / a['wall']:.1f}× as long as the chromosome and has "
                         f"{g['loci'] / a['loci']:.1f}× its loci.")
        return f"{head}\n\n{tab}\n\n" + " ".join(notes)

    def large_tools(self) -> dict:
        """The other tools' jobs on the 250 Mb panel."""
        t = self.d.get("large_tools")
        if t is not None:
            return t
        ls = self.d.get("large_selscan", {})
        return {"selscan": {k: v for k, v in ls.items() if k != "concordance"}} if ls else {}

    def readme_large(self) -> str:
        """One sentence on the largest panel houki has run."""
        g, a = self.large("genome/ihs,nsl/44"), self.large("chr250/ihs,nsl/44")
        if not (g or a):
            return ""
        if g:
            what = (f"houki runs at biobank scale. On a simulated genome of {g['haplotypes']:,} haplotypes, "
                    "the 22 human\nautosomes at their "
                    f"real lengths ({g['loci'] / 1e6:.1f} million loci, {g['vcf_bytes'] / 1e12:.1f} TB of bgzip "
                    f"VCF), iHS\nand nSL take {duration(g['wall'])} at 44 threads with at most "
                    f"{mem(g['maxrss_mib'])} of memory")
        else:
            what = (f"On a simulated chromosome of {a['length'] / 1e6:.0f} Mb with {a['haplotypes']:,} "
                    f"haplotypes ({a['loci']:,} loci,\n{a['vcf_bytes'] / 1e9:.0f} GB of bgzip VCF), iHS and nSL "
                    f"take {duration(a['wall'])} at 44 threads and\n{mem(a['maxrss_mib'])} of memory")
        sel = self.d.get("large_selscan", {}).get("chr250/ihs/44")
        hi = self.large("chr250/ihs/44") or a
        gen = self.large_tools().get("gensel", {}).get("chr250/ihs/44", {})
        also = f" and gensel {ratio(gen['wall'], hi['wall'])}" if "wall" in gen else ""
        tail = (f". On one\nsimulated {a['length'] / 1e6:.0f} Mb chromosome, selscan takes {ratio(sel['wall'], hi['wall'])} "
                f"as long as houki{also}" if sel and g else
                f". selscan takes {ratio(sel['wall'], hi['wall'])} as long{also}" if sel else "")
        return f"{what}{tail}\n([docs/benchmarks.md](docs/benchmarks.md#chromosome-scale))."

    def bench_threads(self) -> str:
        b = self.d["baseline"]["cases"]
        rows = []
        for p in ("small", *SIM_PANELS):
            c = b[p]
            cells = [f"{c['threads'][t]['wall']:.3f}" if t in c["threads"] else ""
                     for t in ("1", "8", "22", "44", "88")]
            best = max(c["scaling"].values())
            t22 = c["threads"]["22"]
            rows.append([p, *cells, f"{best:.1f}×", f"{100 * t22['load'] / t22['total']:.0f}%"])
        return (table(["Panel", "1", "8", "22", "44", "88", "Speedup", "Load"], ["---"] + ["---:"] * 7, rows)
                + "\n\nThe columns 1 to 88 are thread counts, with wall time in seconds. Speedup is the best "
                "of them against one thread, and load is the share of the run spent reading the VCF at "
                "22 threads.")

    def bench_second(self) -> str:
        """m1-10 (iHS and nSL) on the second machine: the thread ladder, then pinned runs."""
        sc = self.d["second"]
        j = sc["jobs"]
        h = sc["host"]
        rows = [[f"{t}", "any", f"{j[f'ladder/{t}']['load']:.1f} s", f"{j[f'ladder/{t}']['scan']:.1f} s",
                 f"{j[f'ladder/{t}']['wall']:.1f} s"] for t in ("2", "4", "8", "16") if f"ladder/{t}" in j]
        names = {"pinned-p1": "performance cores, one thread per core",
                 "pinned-p": "performance cores, both hyperthreads", "pinned-e": "efficiency cores"}
        for k, v in j.items():
            kind, t = k.split("/")
            if kind in names:
                rows.append([t, names[kind], f"{v['load']:.1f} s", f"{v['scan']:.1f} s", f"{v['wall']:.1f} s"])
        return (f"{cpu_name(h)}.\n\n"
                + table(["Threads", "CPUs", "Load", "Scan", "Wall"], ["---"] * 5, rows))

    def bench_reproduce(self) -> str:
        r = self.d["reproduce"]
        return (f"On the {short_cpu(self.d['host'])} at {r['threads']} threads:\n\n"
                f"```\n{r['text']}\n```")

    def bench_reproduce_selscan(self) -> str:
        return f"selscan v{self.d['pinned']['selscan']}"

    # docs/compatibility.md
    def compat_run(self) -> str:
        c = self.d["compat"]
        v = c["versions"]
        return (f"The real-data comparisons below were run with houki "
                f"{v['houki'].split('+')[0]} and selscan\nv{v['selscan']} (`bench/compat.py run`, then `report`).")

    def _ct(self, key: str) -> dict:
        return self.d["compat"]["timings"].get(key, {})

    def compat_checks(self) -> str:
        """iHH12 and unphased iHS / nSL against selscan, one row per data set."""
        pct = lambda x: f"{x:.0f}%" if x in (0, 100) else f"{x:.1f}%"  # noqa: E731
        names = {"chr16": "chicken chr16", "chr10": "chicken chr10", "yri22": "YRI chr22"}
        I = self.d["compat"]["loci"]["ihh12"]
        U = self.d["compat"]["loci"]["unphased"]
        rows = []
        for label, key in (("iHH12", "within"), ("iHH12, gap scale off", "nogap")):
            rows += [[label, names[c], f"{I[c]['selscan']:,}", f"{I[c]['houki']:,}", pct(I[c][key])]
                     for c in ("chr16", "chr10", "yri22")]
        for stat, label in (("ihs", "unphased iHS"), ("nsl", "unphased nSL")):
            rows += [[label, names[c], f"{U[f'{c}.{stat}']['selscan']:,}", f"{U[f'{c}.{stat}']['houki']:,}",
                      pct(U[f"{c}.{stat}"]["within"])]
                     for c in ("chr16", "chr10", "yri22") if f"{c}.{stat}" in U]
        return table(["Statistic", "Data", "selscan loci", "houki loci", "Agreeing"],
                     ["---", "---", "---:", "---:", "---:"], rows)

    # docs/research.md
    def research_software(self) -> str:
        """The whole software table: a block inside a table row breaks it on GitHub."""
        c = self.d["compat"]
        rows = [["houki", "this repository", "all statistics; exact work counters"],
                ["selscan", c['versions']['selscan'],
                 "the rules of every statistic; agreement and runtime"],
                ["scikit-allel", "1.3.13", "reference results for H12"],
                ["msprime", "1.4.4", "coalescent simulation; neutral mutations"],
                ["SLiM", "5.2", "forward simulation"],
                ["pyslim", "1.1.1", "completing SLiM's history with msprime"]]
        return table(["software", "version", "use"], ["---"] * 3, rows)

    def research_table23(self) -> str:
        s = self.d["m1"]["selscan"]
        h = self.d["m1"]["houki"]
        i1, b1, b22 = h["ihs/1"], h["ihs,nsl/1"], h["ihs,nsl/22"]
        r1 = i1.get("maxrss_mib") or b1["maxrss_mib"]
        sw = f"{s['wall']:,.0f} s" + (f" ({s['wall'] / 3600:.1f} h)" if s["wall"] >= 3600 else "")
        rows = [[f"selscan {self.v['selscan']}", "1", sw, mem(s["maxrss_mib"])],
                ["houki", "1", f"{i1['wall']:.0f} s", mem(r1)],
                ["houki", "22", f"{b22['wall']:.0f} s", mem(b22["maxrss_mib"])]]
        hd = self.d["houki"]
        c = self.d["compat"]
        cap = (f"*Table 23. iHS on one simulated chromosome of 1,000,000 haplotypes and\n10 Mb. selscan ran once. houki's times are the median\nof {WORDS[i1.get('n') or 0]} "
               f"runs at one thread, and of {WORDS[b22.get('n') or 0]} runs at 22 threads, where iHS and nSL share one pass.*")
        r = s["maxrss_mib"] / r1
        memtxt = (f"uses {r:.0f} times less memory" if r >= 1.5 else
                  f"uses {1 / r:.0f} times more memory" if r <= 1 / 1.5 else "uses about as much memory")
        bullets = (f"- selscan takes {times(s['wall'] / i1['wall']).rstrip('×')} times as long as houki at one "
                   f"thread, and houki {memtxt}.")
        hw, sw = self.wall("chicken", "44", "houki"), self.wall("chicken", "44", "selscan")
        chick = (f"- On the chicken genome at 44 threads, one run per chromosome, iHS without\n  normalisation "
                 f"takes {hw:.1f} s in houki and {duration(sw)} in selscan {self.v['selscan']}\n  ({ratio(sw, hw)}, "
                 f"see `docs/benchmarks.md`). houki on the whole genome as one file,\n  with normalisation, takes "
                 f"{hd['defaults/ihs/44']['wall']:.1f} s.")
        c = self.d["m1"].get("concordance") or {}
        conc = ""
        if c:
            m, e = f"{c['ihs_abs_max']:.0e}".split("e")
            ihs = f"{m} × 10" + str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
            conc = (f"- Both report the same {c['selscan']:,} loci with identical allele frequencies, and iHS "
                    f"differs by at most {ihs}.")
            if c.get("houki_only"):
                conc += (f" houki reports {c['houki_only']:,} further loci near the chromosome ends, which "
                         "selscan discards (`docs/compatibility.md`, \"Sequence ends\").")
        return {"caption": cap, "table": table(["", "threads", "wall time", "peak memory"], ["---"] * 4, rows),
                "speed": bullets, "chicken": chick, "concordance": conc}

    def research_table23_caption(self):
        return self.research_table23()["caption"]

    def research_table23_table(self):
        return self.research_table23()["table"]

    def research_table23_speed(self):
        return self.research_table23()["speed"]

    def research_table23_concordance(self):
        return self.research_table23()["concordance"]

    def research_table23_chicken(self):
        return self.research_table23()["chicken"]


# -- write / check -------------------------------------------------------------


def render_file(text: str, r: R, name: str) -> str:
    def sub(m):
        fn = getattr(r, m.group(2).replace("-", "_"), None)
        if fn is None:
            raise SystemExit(f"{name}: no renderer for block {m.group(2)}")
        body = fn()
        if m.group(3).startswith("\n"):
            return f"{m.group(1)}\n{wrap(body)}\n{m.group(4)}"
        return f"{m.group(1)}{body}{m.group(4)}"
    return BLOCK.sub(sub, text)


def run_files(check: bool) -> int:
    if not DATA.exists():
        print(f"{DATA.relative_to(REPO)} is missing; run `bench/docgen.py collect`", file=sys.stderr)
        return 1
    data = json.loads(DATA.read_text())
    r = R(data)
    bad = 0
    if check:
        listed, have = read_manifest(), comparisons(data)
        gone, new = lost_comparisons(listed, have), lost_comparisons(have, listed)
        for what, d in (("has no figure in", gone), ("is not listed, but has a figure in", new)):
            for case, ts in d.items():
                print(f"{MANIFEST.relative_to(REPO)}: {case}: {', '.join(ts)} {what} "
                      f"{DATA.relative_to(REPO)}", file=sys.stderr)
        if gone or new:
            print("\nThe list of comparisons and the figures disagree; `bench/docgen.py collect` writes both.",
                  file=sys.stderr)
            return 1
    for f in FILES:
        p = REPO / f
        old = p.read_text()
        new = render_file(old, r, f)
        if new == old:
            continue
        if check:
            bad += 1
            sys.stdout.writelines(difflib.unified_diff(old.splitlines(True), new.splitlines(True),
                                                       f"a/{f}", f"b/{f}", n=1))
        else:
            p.write_text(new)
            print(f"updated {f}")
    if check and bad:
        print(f"\n{bad} file(s) differ from docs/data/results.json; run `make docs`", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("collect", "write", "check"))
    ap.add_argument("--use", default="", help="versions to collect, e.g. selscan=3.0.1 (default: pinned)")
    ap.add_argument("--compat-dir", default="", help="a bench/compat.py results directory")
    ap.add_argument("--drop", action="store_true",
                    help="collect although a comparison of bench/comparisons.json has no record any "
                         "more, and take it off that list")
    a = ap.parse_args()
    if a.cmd == "collect":
        collect(a)
        return 0
    return run_files(check=a.cmd == "check")


if __name__ == "__main__":
    sys.exit(main())
