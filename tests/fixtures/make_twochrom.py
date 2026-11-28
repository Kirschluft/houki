#!/usr/bin/env python3
"""Build tests/fixtures/twochrom.vcf from tiny.vcf.

The fixture pins the input handling fixed in commit 5706fd4, which a
single-chromosome panel cannot reach:

  * two chromosomes, whose positions both span the full simulated range, so
    the concatenated POS column is not sorted across the boundary;
  * duplicate positions on both of them, which selscan drops before the MAF
    filter and houki now drops too.

Both chromosomes are disjoint subsamples of the same simulated panel, so the
haplotypes are real coalescent output rather than hand-written rows. The
subsampling keeps the fixture small: committed fixtures stay under 1 MB
together.

Deterministic: no random numbers, so re-running reproduces the file byte for
byte. Run from the repository root:

    python3 -I tests/fixtures/make_twochrom.py

and regenerate the golden afterwards (bench/golden.sh --commit), because the
fixture's rows decide it.
"""

import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent

# Keep every STRIDE-th row; the two chromosomes start at different offsets, so
# they share no site. STRIDE 10 leaves ~357 sites each over the full 2 Mb.
STRIDE = 10
OFFSETS = {"chrA": 0, "chrB": 3}

# Every DUP_EVERY-th kept row repeats the position of the row before it, which
# is what the input handling has to notice. Both rows of such a pair are
# dropped, so this must stay well below the number of kept rows.
DUP_EVERY = 30


def main() -> int:
    text = (HERE / "tiny.vcf").read_text()
    header = [l for l in text.splitlines() if l.startswith("#")]
    body = [l for l in text.splitlines() if not l.startswith("#")]

    contig = next(i for i, l in enumerate(header) if l.startswith("##contig"))
    length = header[contig].split("length=")[1].rstrip(">")
    header[contig : contig + 1] = [
        f"##contig=<ID={chrom},length={length}>" for chrom in OFFSETS
    ]

    out = list(header)
    for chrom, offset in OFFSETS.items():
        kept = body[offset::STRIDE]
        previous = None
        for i, line in enumerate(kept):
            fields = line.split("\t")
            fields[0] = chrom
            if previous is not None and i % DUP_EVERY == 0:
                fields[1] = previous
            previous = fields[1]
            out.append("\t".join(fields))

    path = HERE / "twochrom.vcf"
    path.write_text("\n".join(out) + "\n")

    sites = len(out) - len(header)
    dups = sum(
        1
        for a, b in zip(out[len(header) :], out[len(header) + 1 :])
        if a.split("\t")[:2] == b.split("\t")[:2]
    )
    print(f"{path}: {sites} sites, {dups} duplicated positions, {path.stat().st_size} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
