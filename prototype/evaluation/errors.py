"""Genotype and phase-switch errors injected into a simulated panel.

The clean replicate is simulated and written as a VCF as usual; the errors
then rewrite its genotype columns (same sites, same header), so an error
scenario differs from its clean scenario only by the errors (paired: same
genealogies and mutations, scenarios.Scenario.seeds). Each level has its own
null with the same errors, so power is judged at the FPR the errors leave.

    g<rate>  genotype error: each diploid genotype, with probability rate, is
             redrawn as one of the other two (0, 1, 2 copies of allele 1); a
             new heterozygote gets a random phase. Unphased statistics see it.
    p<rate>  phase switch: at each heterozygous site of an individual, with
             probability rate, its two haplotypes swap from that site on.
             Genotypes are unchanged, so unphased statistics are too.

    a+b      several specs joined by "+" ("g0.001+p0.01"): applied in order, each
             drawn as when alone, so the genotype errors of g0.001+p0.01 are
             those of g0.001.

Errors fall on the simulated (polymorphic) sites only: an error at a
monomorphic site would make a singleton, which the MAF filter drops.
"""

from __future__ import annotations

import zlib

import numpy as np

CODES = np.array(["0|0", "0|1", "1|0", "1|1"])


def rng_for(sc, rep: int) -> np.random.Generator:
    return np.random.default_rng(np.random.SeedSequence([zlib.crc32(sc.name.encode()), rep, 6]))


def inject(h: np.ndarray, spec: str, rng: np.random.Generator) -> np.ndarray:
    """h: sites x haplotypes (0/1), individual i in columns 2i and 2i+1.
    Returns a new matrix with the errors of `spec` ("g0.01", "p0.05")."""
    kind, rate = spec[0], float(spec[1:])
    a = h[:, 0::2].astype(np.int8)
    b = h[:, 1::2].astype(np.int8)
    if kind == "g":
        hit = rng.random(a.shape) < rate
        g = a + b
        new = (g + rng.integers(1, 3, size=a.shape)) % 3  # one of the other two
        phase = rng.integers(0, 2, size=a.shape)
        na = ((new == 2) | ((new == 1) & (phase == 1))).astype(np.int8)
        nb = ((new == 2) | ((new == 1) & (phase == 0))).astype(np.int8)
        a = np.where(hit, na, a)
        b = np.where(hit, nb, b)
    elif kind == "p":
        het = a != b
        switch = het & (rng.random(a.shape) < rate)
        swapped = (np.cumsum(switch, axis=0) % 2).astype(bool)
        a, b = np.where(swapped, b, a), np.where(swapped, a, b)
    else:
        raise ValueError(spec)
    out = np.empty_like(h, dtype=np.int8)
    out[:, 0::2] = a
    out[:, 1::2] = b
    return out


def rewrite_vcf(vcf: bytes, h: np.ndarray) -> bytes:
    """`vcf` (tskit's, one row per site of h) with its genotype columns
    replaced by h's."""
    lines = vcf.decode().split("\n")
    first = next(i for i, ln in enumerate(lines) if ln.startswith("#CHROM")) + 1
    rows = [ln for ln in lines[first:] if ln]
    assert len(rows) == h.shape[0], (len(rows), h.shape)
    code = CODES[2 * h[:, 0::2] + h[:, 1::2]]
    out = lines[:first]
    for ln, gt in zip(rows, code):
        fixed = ln.split("\t", 9)[:9]
        out.append("\t".join(fixed) + "\t" + "\t".join(gt))
    return ("\n".join(out) + "\n").encode()


def matrix(h: np.ndarray, sc, rep: int) -> np.ndarray:
    """h with sc.errors injected, each "+"-joined spec in order with the
    generator it has alone."""
    import dataclasses

    for spec in sc.errors.split("+"):
        h = inject(h, spec, rng_for(dataclasses.replace(sc, errors=spec), rep))
    return h


def apply(vcf: bytes, ts, sc, rep: int) -> bytes:
    """The replicate's VCF with sc.errors injected."""
    return rewrite_vcf(vcf, matrix(ts.genotype_matrix(), sc, rep))
