"""E28: normalising by chromosome or group (`--norm-by`, `--norm-groups`),
research.md 3.28.

On the chicken genome, iHS and XP-EHH are scanned once without
normalisation, then normalised by `houki norm` three ways: over the whole
genome (the default), per chromosome, and per chromosome class (macro 1-5,
intermediate 6-10, micro 11-33, Z). XP-EHH compares two halves of the 49
birds drawn at random (seed 20261203): one breed, so a null. Per class it
reports the share of loci, of the top-1% loci (`--crit-percent 0.01`) and
of the top-1% windows.

    python -I prototype/evaluation/normby.py [--houki target/release/houki]
        [--vcf data/bench/real.vcf.gz] [--out bench/results/normby]
"""

from __future__ import annotations

import argparse
import pathlib
import random
import subprocess

CLASSES = ["macro", "intermediate", "micro", "Z"]
CHROMS = [str(c) for c in list(range(1, 29)) + list(range(30, 34))] + ["Z"]
SETTINGS = ["genome", "chrom", "groups"]


def klass(c: str) -> str:
    if c == "Z":
        return "Z"
    return "macro" if int(c) <= 5 else "intermediate" if int(c) <= 10 else "micro"


def prepare(vcf: str, out: pathlib.Path) -> None:
    """The groups file and the random split of the birds."""
    header = subprocess.run(
        f"zcat {vcf} | grep -m1 '^#CHROM'", shell=True, capture_output=True, text=True
    ).stdout.split()
    birds = header[9:]
    random.Random(20261203).shuffle(birds)
    half = (len(birds) + 1) // 2
    (out / "popA.txt").write_text("\n".join(sorted(birds[:half])) + "\n")
    (out / "popB.txt").write_text("\n".join(sorted(birds[half:])) + "\n")
    lines = ["# chromosome class"] + [f"{c}\t{klass(c)}" for c in CHROMS]
    (out / "groups.txt").write_text("\n".join(lines) + "\n")


def run(houki: str, vcf: str, out: pathlib.Path, threads: int) -> None:
    def call(args, log):
        with open(out / log, "w") as err:
            subprocess.run([houki, *args, "--threads", str(threads)], check=True, stderr=err)

    call(["--ihs", vcf, "--no-norm", "--out", str(out / "ihs")], "ihs.stderr")
    pops = ["--pop", str(out / "popA.txt"), "--ref-pop", str(out / "popB.txt")]
    call(["--xpehh", vcf, *pops, "--no-norm", "--out", str(out / "xp")], "xp.stderr")
    for stat, file in [("ihs", "ihs.ihs.out"), ("xpehh", "xp.xpehh.out")]:
        for g in SETTINGS:
            d = out / f"{stat}.{g}"
            d.mkdir(exist_ok=True)
            (d / file).write_bytes((out / file).read_bytes())
            opt = ["--norm-groups", str(out / "groups.txt")] if g == "groups" else ["--norm-by", g]
            args = ["norm", f"--{stat}", "--crit-percent", "0.01", *opt, "--files", str(d / file)]
            call(args, f"{stat}.{g}/stderr")


def count(path: pathlib.Path, keep) -> dict[str, int]:
    """Rows per class for which keep(fields, header) holds."""
    n = dict.fromkeys(CLASSES, 0)
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        col = {h: i for i, h in enumerate(head)}
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if keep(fields, col):
                n[klass(fields[0])] += 1
    return n


def percent(n: dict[str, int]) -> dict[str, float]:
    t = sum(n.values())
    return {k: 100 * v / t for k, v in n.items()}


def analyse(out: pathlib.Path) -> None:
    every = lambda f, c: True
    extreme = lambda f, c: f[c["crit"]] != "0"
    top_win = {
        "ihs": lambda f, c: f[c["perc"]] == "1",
        "xpehh": lambda f, c: f[c["perc_top"]] == "1" or f[c["perc_bottom"]] == "1",
    }
    for stat, file in [("ihs", "ihs.ihs.out"), ("xpehh", "xp.xpehh.out")]:
        rank_col = "perc" if stat == "ihs" else "perc_top"
        loci = count(out / file, every)
        rows = {}
        for g in SETTINGS:
            norm = next((out / f"{stat}.{g}").glob("*.norm"))
            win = norm.with_name(norm.name + ".100kb.windows")
            ranked = lambda f, c: f[c["n_snps"]] and not f[c[rank_col]] == "-1"
            rows[g] = (
                count(norm, every),
                count(norm, extreme),
                count(win, top_win[stat]),
                count(win, ranked),
            )
        print(f"\n{stat}: {sum(loci.values())} loci; written " + ", ".join(
            f"{g} {sum(rows[g][0].values())}" for g in SETTINGS))
        print("| class | loci % | top loci %: " + " / ".join(SETTINGS)
              + " | ranked windows % | top windows %: " + " / ".join(SETTINGS) + " |")
        lp = percent(loci)
        tl = {g: percent(rows[g][1]) for g in SETTINGS}
        tw = {g: percent(rows[g][2]) for g in SETTINGS}
        rw = percent(rows["genome"][3])
        for c in CLASSES:
            print(f"| {c} | {lp[c]:.1f} | " + " / ".join(f"{tl[g][c]:.1f}" for g in SETTINGS)
                  + f" | {rw[c]:.1f} | " + " / ".join(f"{tw[g][c]:.1f}" for g in SETTINGS) + " |")
        print("| top n | | " + " / ".join(str(sum(rows[g][1].values())) for g in SETTINGS)
              + f" | {sum(rows['genome'][3].values())} | " + " / ".join(str(sum(rows[g][2].values())) for g in SETTINGS) + " |")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--houki", default="target/release/houki")
    p.add_argument("--vcf", default="data/bench/real.vcf.gz")
    p.add_argument("--out", default="bench/results/normby")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--analyse-only", action="store_true")
    a = p.parse_args()
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if not a.analyse_only:
        prepare(a.vcf, out)
        run(a.houki, a.vcf, out, a.threads)
    analyse(out)


if __name__ == "__main__":
    main()
