#!/usr/bin/env python3
"""The benchmark figures of docs/benchmarks.md and the README.

    bench/plots.py measure   # houki timings the figures need beyond the others
    bench/plots.py draw      # docs/figures/<name>.svg and <name>-dark.svg

Figures, each from results the bench scripts keep (bench/results/, not
committed):

  tools        wall time and peak memory per chromosome against its loci, at
               44 threads: houki, selscan, hapbin, rehh on the chicken and
               1000 Genomes YRI chromosomes, one row each (bench/tools.py)
  haplotypes   wall time against the number of haplotypes (10 to 1M) at 1, 8,
               22 and 44 threads, peak memory at one thread, and time relative
               to houki by thread count; all four tools on the same simulated 1 Mb
               (bench/tools.py, set sim)
  threads      houki's speedup over one thread on the simulated panels and the
               chicken genome (`measure`), and all four tools' wall time on
               chicken chr10 (bench/tools.py), 1 to 88 threads
  agreement    houki's ln(iHH1/iHH0) against each tool's, chicken genome

`measure` runs houki only, one job at a time after the machine is quiet,
three repeats (minimum), and writes bench/results/figures/houki.json.
Colours: a categorical palette checked for colour-vision deficiency in both
modes; every series also has its own marker and a direct label.
"""

from __future__ import annotations

import argparse
import datetime
import functools
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import machine  # noqa: E402
import pins  # noqa: E402
import tools as toolbench  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "bench/results"
FIG_DATA = RESULTS / "figures"
OUT = REPO / "docs/figures"
HOUKI = pins.houki_bin()
# The versions drawn: the pinned ones, or PLOT_USE="selscan=3.0.1,..." (bench/tools.py --use).
USE = os.environ.get("PLOT_USE", "")
TOOLS_WORK = REPO / "data/bench/tools"
SCALE = REPO / "data/bench/scale"

THEMES = {
    "light": {"surface": "#fcfcfb", "ink": "#0b0b0b", "ink2": "#52514e", "muted": "#898781",
              "grid": "#e1e0d9", "axis": "#c3c2b7",
              "series": ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"],
              "seq": ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]},
    "dark": {"surface": "#1a1a19", "ink": "#f0efec", "ink2": "#c3c2b7", "muted": "#898781",
             "grid": "#2c2c2a", "axis": "#383835",
             "series": ["#3987e5", "#d95926", "#199e70", "#c98500", "#d55181"],
             "seq": ["#184f95", "#256abf", "#3987e5", "#86b6ef", "#cde2fb"]},
}
TOOLS = pins.TOOLS
MARKERS = ("o", "s", "^", "D", "v")
# Colour (index into a theme's series), marker and line per tool. A program
# keeps one colour: selscan's classic engine and the R package around
# gensel's kernel are their program's colour, dashed.
STYLE = {"houki": (0, "o", "-"), "selscan": (1, "s", "-"), "selscan-classic": (1, "s", (0, (4, 2))),
         "hapbin": (2, "^", "-"), "rehh": (3, "D", "-"),
         "gensel": (4, "v", "-"), "tidygensel": (4, "v", (0, (4, 2)))}
# The tools of the agreement figure: one panel per program.
AGREEMENT_TOOLS = ("selscan", "gensel", "hapbin", "rehh")


# -- measure -------------------------------------------------------------------


def gtime(cmd: list[str]) -> dict:
    machine.flush_disk()
    r = subprocess.run([machine_time(), "-v", *cmd], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"failed: {' '.join(cmd)}\n{r.stderr[-2000:]}")
    el = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", r.stderr).group(1)
    wall = sum(float(x) * 60 ** k for k, x in enumerate(reversed(el.split(":"))))
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", r.stderr).group(1)) / 1024
    return {"wall": wall, "maxrss_mib": round(rss, 1)}


def machine_time() -> str:
    import shutil
    return shutil.which("time") or "/usr/bin/time"


def houki_json(label: str) -> Path:
    """houki's thread ladder, one file per houki label (bench/pins.py)."""
    return FIG_DATA / f"houki-{label}.json"


def best_of(cmd: list[str], args, n: int = 3) -> dict:
    runs = []
    for _ in range(n):
        machine.wait_for_quiet(args)
        runs.append(gtime(cmd))
    return {"wall": min(r["wall"] for r in runs), "maxrss_mib": min(r["maxrss_mib"] for r in runs),
            "walls": [r["wall"] for r in runs], "date": datetime.date.today().isoformat()}


THREADS = (1, 2, 4, 8, 16, 22, 32, 44, 64, 88)
PANELS = ("dense", "mid", "cohort", "long")


def measure(args) -> None:
    """houki's thread ladder: the simulated panels and the chicken genome."""
    FIG_DATA.mkdir(parents=True, exist_ok=True)
    out_path = houki_json(pins.run_version("houki"))
    db = json.loads(out_path.read_text()) if out_path.exists() else {}
    tmp = FIG_DATA / "out"
    tmp.mkdir(exist_ok=True)
    inputs = {p: REPO / f"data/bench/{p}.vcf" for p in PANELS}
    inputs["chicken genome"] = REPO / "data/bench/real.vcf.gz"
    for name, vcf in inputs.items():
        for t in THREADS:
            key = f"{name}/{t}"
            if key in db:
                continue
            db[key] = best_of([HOUKI, "--ihs", str(vcf), "--no-norm", "--threads", str(t),
                               "--out", str(tmp / "run")], args)
            print(key, db[key], flush=True)
            out_path.write_text(json.dumps(db, indent=1))
    db["houki_version"] = subprocess.run([HOUKI, "--version"], capture_output=True, text=True).stdout.strip()
    out_path.write_text(json.dumps(db, indent=1))


# -- data ----------------------------------------------------------------------


def tools_data() -> list[dict]:
    """One row per chromosome and tool at 44 threads."""
    runs = tool_runs()
    rows = []
    for key, r in runs.items():
        unit, tool, t = key.split("/")
        if t != "44" or "failed" in r or "timeout" in r or not unit.startswith(("chicken", "human")):
            continue
        prep = json.loads((TOOLS_WORK / unit / "prepare.json").read_text())
        rows.append({"set": unit.split("_")[0], "unit": unit, "tool": tool, "loci": prep["loci"],
                     "wall": r["wall"], "rss": r["maxrss_mib"]})
    return rows


@functools.cache
def want() -> dict:
    return toolbench.selection(toolbench.load_db(), USE)


def tool_runs() -> dict:
    """{unit/tool/threads: record} of the versions drawn."""
    return toolbench.selected(toolbench.load_db(), want())


HAP_THREADS = (1, 8, 22, 44)


def haplotype_data() -> dict:
    """{threads: {tool: [(haplotypes, wall, rss)]}} on the sim ladder; a
    tool's series ends at its first size that failed or timed out."""
    runs = tool_runs()
    out = {}
    for t in HAP_THREADS:
        per = {}
        for tool in TOOLS:
            pts = []
            for key, r in sorted(runs.items(), key=lambda kv: int(kv[0].split("/")[0][5:])
                                 if kv[0].startswith("sim_m") else 0):
                unit, tl, th = key.split("/")
                if not unit.startswith("sim_m") or tl != tool or th != str(t):
                    continue
                if "failed" in r or "timeout" in r:
                    break
                pts.append((int(unit[5:]), r["wall"], r["maxrss_mib"]))
            if pts:
                per[tool] = pts
        if per:
            out[t] = per
    return out


def thread_data() -> tuple[dict, dict]:
    """houki's speedup per input, and each tool's wall time on chicken chr10,
    by thread count."""
    hk = json.loads(houki_json(want()["houki"]).read_text())
    speed = {}
    for name in (*PANELS, "chicken genome"):
        ts = sorted(int(k.rsplit("/", 1)[1]) for k in hk if k.rsplit("/", 1)[0] == name)
        if ts:
            speed[name] = [(t, hk[f"{name}/1"]["wall"] / hk[f"{name}/{t}"]["wall"]) for t in ts]
    runs = tool_runs()
    walls = {}
    for tool in TOOLS:
        pts = sorted((int(k.rsplit("/", 1)[1]), r["wall"]) for k, r in runs.items()
                     if k.startswith(f"chicken_chr10/{tool}/") and "wall" in r)
        walls[tool] = pts
    return speed, walls


def ratio_columns(path: Path, tool: str) -> dict:
    """position -> ln(iHH1/iHH0) from one tool's output (chicken units)."""
    out = {}
    with open(path) as f:
        hdr = f.readline().split()
        if tool in ("houki", "selscan", "selscan-classic"):
            p, a, b = hdr.index("pos"), hdr.index("ihh1"), hdr.index("ihh0")
        elif tool in ("gensel", "tidygensel"):
            p, a, b = hdr.index("position"), hdr.index("ihh1"), hdr.index("ihh0")
        elif tool == "hapbin":
            p, a, b = hdr.index("Location"), hdr.index("iHH_1"), hdr.index("iHH_0")
        else:
            p, a, b = hdr.index("POSITION"), hdr.index("IHH_D"), hdr.index("IHH_A")
        for line in f:
            t = line.split()
            try:
                x, y = float(t[a]), float(t[b])
            except ValueError:
                continue
            if x > 0 and y > 0:
                # hapbin writes chrom:pos; rehh writes round positions as 1.67e+08
                out[int(float(t[p].rsplit(":", 1)[-1]))] = math.log(x / y)
    return out


def agreement_data(cache: Path) -> dict:
    """{tool: (houki values, tool values)} over the chicken genome, cached
    per set of versions."""
    w = want()
    cache = cache.with_name(f"{cache.stem}-" + "_".join(f"{t}-{w[t]}" for t in TOOLS) + ".json")
    if cache.exists():
        return json.loads(cache.read_text())
    out = {t: ([], []) for t in AGREEMENT_TOOLS}
    for unit, _ in toolbench.chicken_units():
        _, _, h = toolbench.command("houki", unit, 44, w["houki"])
        if not h.exists():
            continue
        hv = ratio_columns(h, "houki")
        for tool in AGREEMENT_TOOLS:
            _, _, f = toolbench.command(tool, unit, 44, w[tool])
            if not f.exists():
                continue
            tv = ratio_columns(f, tool)
            for pos in hv.keys() & tv.keys():
                out[tool][0].append(round(hv[pos], 6))
                out[tool][1].append(round(tv[pos], 6))
    cache.write_text(json.dumps(out))
    return out


# -- draw ----------------------------------------------------------------------


def style(plt, th: dict) -> None:
    plt.rcParams.update({
        # A fixed salt: the same data draw the same file (reviewable diffs).
        "svg.fonttype": "none", "svg.hashsalt": "houki", "font.family": "sans-serif",
        "font.sans-serif": ["Inter", "Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "normal",
        "figure.facecolor": th["surface"], "axes.facecolor": th["surface"],
        "savefig.facecolor": th["surface"], "text.color": th["ink"],
        "axes.labelcolor": th["ink2"], "axes.edgecolor": th["axis"],
        "xtick.color": th["muted"], "ytick.color": th["muted"],
        "xtick.labelcolor": th["ink2"], "ytick.labelcolor": th["ink2"],
        "axes.grid": True, "grid.color": th["grid"], "grid.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.axisbelow": True, "legend.frameon": False, "lines.linewidth": 2,
    })


def fmt_seconds(x, _pos=None) -> str:
    if x >= 3600:
        return f"{x / 3600:.3g} h"
    if x >= 60:
        return f"{x / 60:.3g} min"
    return f"{x:.3g} s"


def fmt_mib(x, _pos=None) -> str:
    return f"{x / 1024:.3g} GiB" if x >= 1024 else f"{x:.3g} MiB"


def fmt_count(x, _pos=None) -> str:
    if x >= 1e6:
        return f"{x / 1e6:g}M"
    if x >= 1e3:
        return f"{x / 1e3:g}k"
    return f"{x:g}"


TIME_TICKS = [0.01, 0.1, 1, 10, 60, 600, 3600, 36000]
MEM_TICKS = [4, 16, 64, 256, 1024, 4096, 16384]


def label_ends(ax, ends: list, th: dict, sep: float = 0.18) -> None:
    """Direct labels at each series' last point, nudged apart vertically
    (in decades) so none overlap."""
    ends.sort(key=lambda e: e[2])
    ys = [math.log10(e[2]) for e in ends]
    for i in range(1, len(ys)):
        ys[i] = max(ys[i], ys[i - 1] + sep)
    for (tool, x, _y), ly in zip(ends, ys):
        ax.annotate(tool, (x, 10 ** ly), xytext=(8, 0), textcoords="offset points", va="center",
                    fontsize=9, color=th["ink2"], annotation_clip=False)


def draw_tools(plt, th: dict, rows: list[dict], path: Path) -> None:
    """A 2 x 2 grid: one row per dataset, wall time and peak memory; colour
    and marker per tool, chromosomes joined in order of loci, labels at the
    largest chromosome. The human chrX (fewer haplotypes) is drawn but not
    joined."""
    from matplotlib.ticker import FixedLocator, FuncFormatter
    sets = [s for s in ("chicken", "human") if any(r["set"] == s for r in rows)]
    names = {"chicken": "Chicken panel, 98 haplotypes",
             "human": "Human panel, 240 haplotypes (open marker: chrX, 122)"}
    fig = plt.figure(figsize=(9.6, 3.5 * len(sets)), layout="constrained")
    subs = fig.subfigures(len(sets), 1, squeeze=False)[:, 0]
    axes = []
    for k, (sub, s) in enumerate(zip(subs, sets)):
        sub.set_facecolor("none")
        axes.append(sub.subplots(1, 2, sharex=True))
        sub.suptitle(f"({'ab'[k]}) {names[s]}", x=0.01, ha="left", color=th["ink"], fontsize=11,
                     fontweight="bold")
    for col, (metric, fmt, ticks, what) in enumerate((("wall", fmt_seconds, TIME_TICKS, "Wall time"),
                                                     ("rss", fmt_mib, MEM_TICKS, "Peak memory"))):
        lo = min(r[metric] for r in rows) / 1.5
        hi = max(r[metric] for r in rows) * 1.5
        for row, s in enumerate(sets):
            ax = axes[row][col]
            ax.set_xscale("log")
            ax.set_yscale("log")
            ends = []
            for tool in TOOLS:
                ci, mk, ls = STYLE[tool]
                c = th["series"][ci]
                mine = [r for r in rows if r["tool"] == tool and r["set"] == s]
                line = sorted((r["loci"], r[metric]) for r in mine if not r["unit"].endswith("chrX"))
                odd = [(r["loci"], r[metric]) for r in mine if r["unit"].endswith("chrX")]
                if line:
                    x, y = zip(*line)
                    ax.plot(x, y, color=c, lw=1.1, ls=ls, alpha=0.8, marker=mk, markersize=4.5,
                            markeredgecolor=th["surface"], markeredgewidth=0.6, zorder=3)
                    ends.append([tool, x[-1], y[-1]])
                for x, y in odd:
                    ax.scatter([x], [y], s=26, marker=mk, facecolors="none", edgecolors=c,
                               linewidths=1.2, zorder=3)
            label_ends(ax, ends, th, sep=0.3)
            ax.set_ylim(lo, hi)
            ax.yaxis.set_major_locator(FixedLocator([t for t in ticks if lo <= t <= hi]))
            ax.yaxis.set_minor_locator(FixedLocator([]))
            ax.yaxis.set_major_formatter(FuncFormatter(fmt))
            xs = [r["loci"] for r in rows if r["set"] == s]
            wide = max(xs) / min(xs) > 30
            ax.xaxis.set_major_locator(FixedLocator([1e4, 1e5, 1e6] if wide else [1e5, 2e5, 5e5, 1e6]))
            ax.xaxis.set_minor_locator(FixedLocator([]))
            ax.xaxis.set_major_formatter(FuncFormatter(fmt_count))
            ax.tick_params(labelleft=True)
            ax.margins(x=0.14)
            ax.set_title(what, loc="left", color=th["ink"], fontsize=10)
            ax.set_xlabel("Loci on the chromosome (44 threads)")
    fig.savefig(path)
    plt.close(fig)


def draw_haplotypes(plt, th: dict, data: dict, path: Path) -> None:
    """Wall time against haplotypes, one panel per thread count (shared
    axes), then peak memory at one thread and each tool's time relative to
    houki's at the largest size every tool reached, by thread count."""
    from matplotlib.ticker import FixedLocator, FuncFormatter
    ts = list(data)
    fig, axes = plt.subplots(2, 3, figsize=(10.2, 6.4), constrained_layout=True)
    panels = [a for row in axes for a in row]
    walls = [p[1] for per in data.values() for pts in per.values() for p in pts if p[1] > 0]
    # GNU time counts in 10 ms steps: a run shown as 0.00 s took less than that
    floor = 0.01
    wlo, whi = min(walls + [floor]) / 1.5, max(walls) * 1.5

    def haplotype_axis(ax):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.xaxis.set_major_locator(FixedLocator([10, 1e3, 1e5]))
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.xaxis.set_major_formatter(FuncFormatter(fmt_count))
        ax.yaxis.set_minor_locator(FixedLocator([]))
        ax.set_xlabel("Haplotypes")
        ax.margins(x=0.08)

    def lines(ax, per, k, sep=0.35):
        ends = []
        for tool in TOOLS:
            ci, mk, ls = STYLE[tool]
            col = th["series"][ci]
            pts = [p for p in per.get(tool) or [] if p[k] > 0]
            below = [p for p in per.get(tool) or [] if p[k] == 0]
            if below and k == 1:
                # under the timer's resolution: drawn hollow at it, an upper bound
                x = [p[0] for p in below] + [pts[0][0]] if pts else [p[0] for p in below]
                y = [floor] * len(below) + [pts[0][k]] if pts else [floor] * len(below)
                ax.plot(x, y, color=col, lw=1.0, ls=(0, (2, 2)), zorder=3)
                ax.plot(x[:len(below)], y[:len(below)], ls="none", marker="v", markersize=4,
                        markerfacecolor=th["surface"], markeredgecolor=col,
                        markeredgewidth=0.9, zorder=4)
            if not pts:
                continue
            x = [p[0] for p in pts]
            y = [p[k] for p in pts]
            ax.plot(x, y, color=col, marker=mk, markersize=3.5, ls=ls,
                    markeredgecolor=th["surface"], markeredgewidth=0.6, lw=1.4, zorder=3)
            ends.append([tool, x[-1], y[-1]])
        label_ends(ax, ends, th, sep=sep)

    for ax, t in zip(panels, ts[:4]):
        haplotype_axis(ax)
        lines(ax, data[t], 1)
        ax.set_ylim(wlo, whi)
        ax.yaxis.set_major_locator(FixedLocator([v for v in TIME_TICKS if wlo <= v <= whi]))
        ax.yaxis.set_major_formatter(FuncFormatter(fmt_seconds))
        ax.set_title(f"Wall time, {t} thread{'s' if t > 1 else ''}", loc="left", color=th["ink"],
                     fontsize=10)
    for ax in panels[len(ts):4]:
        ax.set_visible(False)
    ax = panels[4]
    haplotype_axis(ax)
    lines(ax, data[ts[0]], 2, sep=0.25)
    mems = [p[2] for pts in data[ts[0]].values() for p in pts]
    lo, hi = min(mems) / 1.5, max(mems) * 1.5
    ax.set_ylim(lo, hi)
    ax.yaxis.set_major_locator(FixedLocator([v for v in MEM_TICKS if lo <= v <= hi]))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt_mib))
    ax.set_title(f"Peak memory, {ts[0]} thread{'s' if ts[0] > 1 else ''}", loc="left",
                 color=th["ink"], fontsize=10)
    # Ratio to houki at the largest size every tool reached at every count.
    ax = panels[5]
    common = min(max(p[0] for p in pts) for per in data.values() for pts in per.values())
    ends = []
    for tool in TOOLS[1:]:
        ci, mk, ls = STYLE[tool]
        pts = []
        for t in ts:
            mine = {p[0]: p[1] for p in data[t].get(tool) or []}
            hk = {p[0]: p[1] for p in data[t].get("houki") or []}
            if common in mine and hk.get(common):
                pts.append((t, mine[common] / hk[common]))
        if pts:
            x, y = zip(*pts)
            ax.plot(x, y, color=th["series"][ci], marker=mk, markersize=4, ls=ls,
                    markeredgecolor=th["surface"], markeredgewidth=0.6, lw=1.4, zorder=3)
            ends.append([tool, x[-1], y[-1]])
    label_ends(ax, ends, th, sep=0.12)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(FixedLocator(ts))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}"))
    ax.yaxis.set_major_locator(FixedLocator([1, 3, 10, 30, 100, 300, 1000, 3000, 10000]))
    ax.yaxis.set_minor_locator(FixedLocator([]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}×"))
    ax.set_xlabel("Threads")
    ax.set_title(f"Time relative to houki, {fmt_count(common)} haplotypes", loc="left",
                 color=th["ink"], fontsize=10)
    ax.margins(x=0.12)
    fig.supxlabel("Simulated, the same 1 Mb at every size. Hollow triangles are runs under 10 ms, "
                  "the timer's resolution, drawn at 10 ms", color=th["ink2"], fontsize=9)
    fig.savefig(path)
    plt.close(fig)


def draw_threads(plt, th: dict, data: tuple, path: Path) -> None:
    from matplotlib.ticker import FixedLocator, FuncFormatter
    speed, walls = data
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0), constrained_layout=True)
    ticks = [1, 2, 4, 8, 16, 44, 88]
    for ax in axes:  # before the tick formatters: setting a scale resets them
        ax.set_xscale("log")
        ax.set_yscale("log")
    ax = axes[0]
    ax.plot([1, 44], [1, 44], ls=(0, (3, 3)), lw=1, color=th["muted"], zorder=1)
    ax.annotate("linear", (16, 16), xytext=(-2, 8), textcoords="offset points", fontsize=8.5,
                color=th["muted"], ha="right")
    ends = []
    for i, (name, pts) in enumerate(speed.items()):
        x, y = zip(*pts)
        ax.plot(x, y, color=th["series"][i], marker=MARKERS[i], markersize=5,
                markeredgecolor=th["surface"], markeredgewidth=0.8, lw=1.6, zorder=3)
        ends.append([name, x[-1], y[-1]])
    label_ends(ax, ends, th, sep=0.07)
    ax.yaxis.set_major_locator(FixedLocator([1, 2, 4, 8, 16, 32]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}×"))
    ax.set_ylim(0.8, 50)
    ax.set_title("houki: speedup over one thread", loc="left", color=th["ink"])
    ax = axes[1]
    ends = []
    for tool in TOOLS:
        ci, mk, ls = STYLE[tool]
        pts = walls.get(tool) or []
        if not pts:
            continue
        x, y = zip(*pts)
        ax.plot(x, y, color=th["series"][ci], marker=mk, markersize=5, ls=ls,
                markeredgecolor=th["surface"], markeredgewidth=0.8, lw=1.6, zorder=3)
        ends.append([tool, x[-1], y[-1]])
    label_ends(ax, ends, th)
    allv = [w for pts in walls.values() for _, w in pts] or [1]
    lo, hi = min(allv) / 1.5, max(allv) * 1.5
    ax.set_ylim(lo, hi)
    ax.yaxis.set_major_locator(FixedLocator([t for t in TIME_TICKS if lo <= t <= hi]))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt_seconds))
    ax.set_title("Wall time, chicken chr10", loc="left", color=th["ink"])
    for ax in axes:
        ax.axvline(44, lw=1, color=th["axis"], zorder=1)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.yaxis.set_minor_locator(FixedLocator([]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}"))
        ax.set_xlim(0.85, 260)
        ax.set_xlabel("Threads (44 cores, 88 with hyperthreads)")
    fig.savefig(path)
    plt.close(fig)


def draw_agreement(plt, th: dict, data: dict, path: Path) -> None:
    from matplotlib.colors import LinearSegmentedColormap, LogNorm
    shown = [t for t in AGREEMENT_TOOLS if data.get(t) and data[t][0]]
    fig, axes = plt.subplots(1, len(shown), figsize=(3.4 * len(shown), 3.6), constrained_layout=True,
                             sharey=True, squeeze=False)
    axes = axes[0]
    cmap = LinearSegmentedColormap.from_list("seq", th["seq"])
    lim = 4.0
    for ax, tool in zip(axes, shown):
        hv, tv = data[tool]
        n = len(hv)
        mx, my = sum(tv) / n, sum(hv) / n
        sxy = sum((a - mx) * (b - my) for a, b in zip(tv, hv))
        r = sxy / math.sqrt(sum((a - mx) ** 2 for a in tv) * sum((b - my) ** 2 for b in hv))
        hb = ax.hexbin(tv, hv, gridsize=70, extent=(-lim, lim, -lim, lim), cmap=cmap,
                       mincnt=1, linewidths=0, norm=LogNorm(vmin=1, vmax=1e6))
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xlabel(f"{tool}")
        ax.set_title(f"{tool}: r = {r:.4f}, {n / 1e6:.1f}M loci", loc="left", color=th["ink"], fontsize=10)
    axes[0].set_ylabel("houki")
    cb = fig.colorbar(hb, ax=axes, shrink=0.8, pad=0.01)
    cb.set_label("Loci per cell", color=th["ink2"])
    cb.outline.set_visible(False)
    fig.suptitle("ln(iHH1 / iHH0) per locus, chicken genome", x=0.01, ha="left", color=th["ink"],
                 fontsize=11)
    fig.savefig(path)
    plt.close(fig)


def draw(args) -> None:
    import matplotlib
    matplotlib.use("svg")
    import matplotlib.pyplot as plt
    OUT.mkdir(parents=True, exist_ok=True)
    tools = tools_data() if "tools" in args.only else None
    haps = haplotype_data() if "haplotypes" in args.only else None
    threads = thread_data() if "threads" in args.only else None
    agree = agreement_data(FIG_DATA / "agreement.json") if "agreement" in args.only else None
    for mode, th in THEMES.items():
        style(plt, th)
        sfx = "" if mode == "light" else "-dark"
        if "tools" in args.only:
            draw_tools(plt, th, tools, OUT / f"tools{sfx}.svg")
        if "haplotypes" in args.only:
            draw_haplotypes(plt, th, haps, OUT / f"haplotypes{sfx}.svg")
        if "threads" in args.only:
            draw_threads(plt, th, threads, OUT / f"threads{sfx}.svg")
        if agree:
            draw_agreement(plt, th, agree, OUT / f"agreement{sfx}.svg")
    print("wrote", sorted(p.name for p in OUT.glob("*.svg")))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("measure", "draw"))
    ap.add_argument("--only", default="tools,haplotypes,threads,agreement")
    machine.add_arguments(ap)
    a = ap.parse_args()
    measure(a) if a.cmd == "measure" else draw(a)


if __name__ == "__main__":
    main()
