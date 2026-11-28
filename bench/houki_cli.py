"""How to ask a houki binary for iHS, whatever its age.

A statistic must be chosen by flag (--ihs); without one, houki prints its
help and computes nothing. Older binaries (main up to 1dd7d02, the
baseline's 9020bcc) do not know --ihs and reject it, and the A/B comparison
(bench/quick.py) and the baseline run old and new binaries with the same
arguments. So the flag is added only where the binary's --help lists it.

Likewise the input: binaries up to 62fbb92 take it as --vcf FILE, later
ones as a positional argument. And normalisation: later binaries normalise
by default, which the baseline and older binaries do not, so timed runs turn
it off where the binary can.
"""

import functools
import subprocess


@functools.cache
def ihs_flags(binary) -> list:
    """["--ihs"] if `binary` takes the flag, else [] (it computes iHS anyway)."""
    return ["--ihs"] if "--ihs" in _help(binary) else []


def no_norm_flags(binary) -> list:
    """["--no-norm"] if `binary` normalises by default, else []."""
    return ["--no-norm"] if "--no-norm" in _help(binary) else []


def vcf_args(binary, vcf) -> list:
    """The arguments that give `binary` its input VCF."""
    return ["--vcf", str(vcf)] if "--vcf" in _help(binary) else [str(vcf)]


@functools.cache
def _help(binary) -> str:
    return subprocess.run([str(binary), "--help"], capture_output=True, text=True).stdout
