# Third-party material

houki is licensed GPL-3.0-or-later ([LICENSE](LICENSE)). This file lists
what it is built from, what it is compared with, and the data its tests and
evaluations use. Versions are those of `Cargo.lock` and the development
environment (`flake.nix`).

## Rust crates

houki depends directly on `clap`, `flate2` and `itoa`, and the others come
with them. Every licence is compatible with GPL-3.0-or-later.

| Crate | Version | Licence | Used |
|---|---|---|---|
| clap, clap_builder | 4.6.7 | Apache-2.0 OR MIT | command line |
| clap_lex | 1.1.1 | Apache-2.0 OR MIT | command line |
| anstream | 1.0.0 | Apache-2.0 OR MIT | command line |
| anstyle | 1.0.14 | Apache-2.0 OR MIT | command line |
| anstyle-parse | 1.0.0 | Apache-2.0 OR MIT | command line |
| anstyle-query | 1.1.5 | Apache-2.0 OR MIT | command line |
| colorchoice | 1.0.5 | Apache-2.0 OR MIT | command line |
| is_terminal_polyfill | 1.70.2 | Apache-2.0 OR MIT | command line |
| once_cell_polyfill | 1.70.2 | Apache-2.0 OR MIT | command line |
| utf8parse | 0.2.2 | Apache-2.0 OR MIT | command line |
| strsim | 0.11.1 | MIT | command line |
| flate2 | 1.1.10 | Apache-2.0 OR MIT | reading and writing gzip |
| zlib-rs | 0.6.8 | Zlib | flate2's decompression, in Rust: gzip that is not bgzip, and a bgzip block houki's own decoder refuses |
| itoa | 1.0.18 | Apache-2.0 OR MIT | writing numbers |
| clap_derive | 4.6.7 | Apache-2.0 OR MIT | compile time only |
| heck | 0.5.0 | Apache-2.0 OR MIT | compile time only |
| proc-macro2 | 1.0.107 | Apache-2.0 OR MIT | compile time only |
| quote | 1.0.47 | Apache-2.0 OR MIT | compile time only |
| syn | 3.0.9 | Apache-2.0 OR MIT | compile time only |
| unicode-ident | 1.0.27 | (Apache-2.0 OR MIT) AND Unicode-3.0 | compile time only |
| anstyle-wincon | 3.0.11 | Apache-2.0 OR MIT | Windows only |
| windows-sys | 0.61.2 | Apache-2.0 OR MIT | Windows only |
| windows-link | 0.2.1 | Apache-2.0 OR MIT | Windows only |

The crates marked "compile time only" generate clap's argument parser
while houki is built. None of their code is in the binary.

## selscan

houki follows selscan's definitions and is compared with its output.
selscan is not part of this repository. `make selscan` downloads v3.2.0
from its GitHub repository and builds it locally. selscan is
GPL-3.0, and its `src/gzstream.h` is LGPL-2.1-or-later. houki contains no
selscan code. Its statistics follow the rules in selscan's source, and
its license, GPL-3.0-or-later, is compatible with selscan's. The
selscan outputs in `tests/fixtures/` are program output used as test
references. Cite it as Szpiech & Hernandez
(2014) and Rahman, Smith & Szpiech (2026), as listed in the README's
[references](README.md#citing-and-references).

## Test fixtures

`tests/fixtures/` holds a simulated panel and reference outputs, about
6 MB in all. None of it is third-party data.

- `tiny.vcf` was simulated by `prototype/simulate.py` (msprime), with 40
  haplotypes and seed 7.
- `twochrom.vcf` is made from `tiny.vcf` by
  `tests/fixtures/make_twochrom.py`.
- `tiny.map.gz` is a synthetic genetic map of every `tiny.vcf` site, written
  by `bench/regen_sweep.py`.
- `tiny.selscan.*` are selscan v3.2.0's outputs on `tiny.vcf`. The
  commands are in `tests/fixtures/README.md`.
- `tiny.allel.h12.w50s10.tsv.gz` is scikit-allel's `moving_garud_h`, run
  through `prototype/garud_reference.py`.
- `tiny.golden.ihs.out` and `twochrom.golden.ihs.out` are houki's own
  output, kept as regression goldens.

## Tools used in development

None of these is part of the repository or the binary. The Nix
development shell (`flake.nix`) and `.venv` provide them, and Beagle
runs on demand with `nix run .#beagle`.

| Tool | Version | Licence | Used for |
|---|---|---|---|
| msprime | 1.4.4 | GPL-3.0-or-later | coalescent simulation |
| tskit | 1.0.3 | MIT | tree sequences |
| pyslim | 1.1.1 | MIT | SLiM tree sequences |
| SLiM | 5.2 | GPL-3.0-or-later | forward simulation |
| numpy | 2.5.3 | BSD-3-Clause and others | analysis |
| scipy | 1.18.1 | BSD-3-Clause | analysis |
| matplotlib | 3.11.2 | PSF-based | figures |
| scikit-allel | 1.3.13 | MIT | reference for H12 |
| selscan | 3.2.0 | GPL-3.0 | reference and benchmarks (above) |
| gensel | 0.1.4 | GPL-3.0 | benchmarks |
| tidygensel | 0.1.4 | GPL (>= 3) | benchmarks |
| tidypopgen | 1.1.0.9027 | GPL (>= 3) | reads the VCF for tidygensel |
| hapbin | 1.3.0 | GPL-3.0-or-later | benchmarks |
| rehh | 3.2.3 | GPL (>= 2) | reference for Rsb, benchmarks |
| R | 4.6.1 | GPL-2.0-or-later | runs rehh |
| data.table | | MPL-2.0 | rehh's VCF reader |
| R.utils | | LGPL (>= 2.1) | rehh's VCF reader |
| bcftools | 1.22 | MIT | benchmark inputs |
| htslib | 1.22 | MIT | benchmark inputs |
| Beagle | 5.5 | GPL-3.0 | phasing the chicken data |
| OpenJDK | 21 | GPL-2.0 with Classpath exception | runs Beagle |

## Data

houki does not redistribute these data. They are downloaded into `data/`,
which is not part of the repository.

**Chicken panel.** Whole genomes of 49 Ixworth chickens (males, Illumina
NovaSeq 6000). The data are public in ENA study
[PRJEB89160](https://www.ebi.ac.uk/ena/browser/view/PRJEB89160). Cite
Bertram H, Jawad M, Michanski S, Tiemann I, Schmitt AO, Gultas M (2026).
Genomic analysis of the Ixworth chicken: insights into a local
dual-purpose breed. *BMC Genomics* 27:362. doi:10.1186/s12864-026-12732-9

**Human panel.** The 1000 Genomes high-coverage phased panel on GRCh38,
using YRI chromosomes 1–22 and X, and CEU chromosome 22 for XP-EHH and
XP-nSL. The data come from IGSR's `1000G_2504_high_coverage` collection,
public under the collection's data reuse statement, which asks for the
acknowledgement below. Cite Byrska-Bishop M, et al. (2022). High-coverage
whole-genome sequencing of the expanded 1000 Genomes Project cohort
including 602 trios. *Cell* 185:3426–3440. doi:10.1016/j.cell.2022.08.004

**Recombination map.** The deCODE sex-averaged map on GRCh38 (rates
only), used for the simulations in `docs/research.md`. It comes from the
stdpopsim catalogue as `DeCodeSexAveraged_GRCh38`, and deCODE asks for the
paper to be cited. Kong A, et al. (2010). Fine-scale recombination rate
differences between sexes, populations and individuals. *Nature*
467:1099–1103. doi:10.1038/nature09525

This is the acknowledgement for the human panel that the 1000 Genomes
high-coverage collection requests. These data were generated at the New York Genome
Center with funds provided by NHGRI Grants 3UM1HG008901-03S1 and
3UM1HG008901-04S2. The cell lines were obtained from the Coriell Institute
for Medical Research (the NIGMS Human Genetic Cell Repository).
