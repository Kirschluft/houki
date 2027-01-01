#!/usr/bin/env python3
"""The golden panel `wide`: 400,000 haplotypes on 0.3 Mb, wide and short enough
that iHS and the unphased statistics scan it on teams of threads by default on
36 or more cores (`Schedule::of`), which no other golden panel is.

    python3 bench/wide_panel.py data/bench/wide.vcf        (seconds, 240 MB)

Made up, not a population's: each haplotype copies one of 300 random founders,
changes to another at random places, and has one allele in 1,000 flipped. The
file depends on numpy's bit generator PCG64 alone, whose stream is fixed.
"""

import sys

import numpy as np

HAPLOTYPES, SITES, STEP, FOUNDERS, SEED = 400_000, 300, 1_000, 300, 1


def main() -> None:
    bits = np.random.PCG64(SEED)
    raw = lambda n: bits.random_raw(n)  # noqa: E731  64-bit words, no distribution code
    freq = 5 + raw(SITES) % 46  # percent of the founders with allele 1
    founders = (raw(SITES * FOUNDERS).reshape(SITES, FOUNDERS) % 100 < freq[:, None]).astype(np.uint8)
    copied = (raw(HAPLOTYPES) % FOUNDERS).astype(np.int64)
    row = np.empty(2 * HAPLOTYPES, np.uint8)
    row[1::4], row[3::4] = ord("|"), ord("\t")
    row[-1] = ord("\n")
    names = "\t".join(f"S{i}" for i in range(HAPLOTYPES // 2))
    with open(sys.argv[1], "wb") as f:
        f.write(b'##fileformat=VCFv4.2\n##contig=<ID=1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}\n".encode())
        for s in range(SITES):
            word = raw(HAPLOTYPES)
            moves = np.nonzero(word % 50 == 0)[0]  # about every 50 kb
            copied[moves] = raw(len(moves)) % FOUNDERS
            flip = (word >> np.uint64(32)) % 1000 == 0
            row[0::2] = (founders[s][copied] ^ flip) + ord("0")
            f.write(f"1\t{STEP * (s + 1)}\t.\tA\tC\t.\tPASS\t.\tGT\t".encode() + row.tobytes())


if __name__ == "__main__":
    main()
