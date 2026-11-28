"""The pinned versions of the other tools (bench/tools.json) and the versions
actually run, read at run time.

Every bench script takes selscan's binary and every version label from here,
so a new version is one edit of bench/tools.json (docs/testing.md, "A new
version of selscan, hapbin or rehh").

houki's label is its version plus a fingerprint of its output on the
committed fixture (`output_id`): results are kept per label, so houki's
timings are re-measured when its output changes, not on every commit. A
change that makes houki faster without changing its output is re-timed by
setting `houki.timing` in bench/tools.json to the change's date, which adds
`@<date>` to the label.
"""

from __future__ import annotations

import functools
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PIN_FILE = REPO / "bench/tools.json"
TOOLS = ("houki", "selscan", "hapbin", "rehh")


@functools.cache
def pins() -> dict:
    return json.loads(PIN_FILE.read_text())


def selscan_dir(version: str | None = None) -> Path:
    return REPO / "vendor" / f"selscan-{version or pins()['selscan']['version']}"


def selscan_bin(version: str | None = None) -> str:
    """$SELSCAN, else the pinned (or given) version built by `make tools`."""
    if version is None and os.environ.get("SELSCAN"):
        return os.environ["SELSCAN"]
    return str(selscan_dir(version) / "src/selscan")


def houki_bin() -> str:
    return os.environ.get("HOUKI", str(REPO / "target/release/houki"))


def _first_line(cmd: list[str]) -> str:
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired):
        return "?"
    text = (r.stdout + r.stderr).strip()
    return text.splitlines()[0].strip() if text else "?"


@functools.cache
def output_id(houki: str | None = None) -> str:
    """A short hash of houki's output on tests/fixtures/tiny.vcf for every
    statistic the benchmarks time; it changes exactly when that output does."""
    houki = houki or houki_bin()
    h = hashlib.sha256()
    vcf = REPO / "tests/fixtures/tiny.vcf"
    with tempfile.TemporaryDirectory() as d:
        for flags in (["--ihs"], ["--nsl"], ["--ihh12"]):
            out = Path(d) / "x"
            subprocess.run([houki, *flags, str(vcf), "--max-extend", "200000", "--threads", "1",
                            "--no-norm", "--layout", "plain", "--out", str(out)],
                           check=True, capture_output=True)
            for f in sorted(Path(d).glob("x.*.out")):
                h.update(f.read_bytes())
                f.unlink()
    return h.hexdigest()[:10]


def run_version(tool: str) -> str:
    """The version of `tool` that a run would use, read from the tool itself
    where it can say (selscan --version, R's packageVersion); hapbin has no
    version flag and is the pinned commit the flake built."""
    if tool == "houki":
        v = _first_line([houki_bin(), "--version"]).replace("houki ", "")
        timing = pins().get("houki", {}).get("timing")
        return f"{v}+{output_id()}" + (f"@{timing}" if timing else "")
    if tool == "selscan":
        return _first_line([selscan_bin(), "--version"]).replace("selscan ", "")
    if tool == "hapbin":
        if not shutil.which("ihsbin"):
            return "?"
        return pins()["hapbin"]["version"]
    if tool == "rehh":
        return _first_line(["Rscript", "-e", 'cat(as.character(packageVersion("rehh")))'])
    if tool == "bcftools":
        return _first_line(["bcftools", "--version"]).replace("bcftools ", "")
    raise ValueError(tool)


def check_pinned(tools: list[str]) -> None:
    """Stop if a tool about to run is not the pinned version."""
    for t in tools:
        if t == "houki":
            continue
        want, got = pins()[t]["version"], run_version(t)
        if got != want:
            raise SystemExit(f"{t}: bench/tools.json pins {want}, but {got} would run "
                             f"(`make tools`, or `nix develop` for hapbin and rehh)")


def houki_commit() -> str:
    c = _first_line(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"])
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--", "src",
                            "Cargo.toml", "Cargo.lock"], capture_output=True, text=True).stdout
    return c + ("-modified" if dirty.strip() else "")


def host() -> dict:
    """The machine a record was made on: processor, cores, threads, memory,
    kernel."""
    cpu, cores, phys = "?", set(), None
    try:
        for line in open("/proc/cpuinfo"):
            k, _, v = line.partition(":")
            k, v = k.strip(), v.strip()
            if k == "model name" and cpu == "?":
                cpu = v
            elif k == "physical id":
                phys = v
            elif k == "core id":
                cores.add((phys, v))
    except OSError:
        cpu = platform.processor() or "?"
    return {"cpu": cpu, "cores": len(cores) or None, "logical_cpus": os.cpu_count(),
            "kernel": platform.release(),
            "mem_gib": round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30)}


def stamp(tool: str) -> dict:
    """What a result record carries about how it was made."""
    s = {"version": run_version(tool)}
    if tool == "houki":
        s["commit"] = houki_commit()
    return s
