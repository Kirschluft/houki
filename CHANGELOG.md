# Changelog

All notable changes to houki are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions
follow [Semantic Versioning](https://semver.org/).

## [1.0.0] - 2026-11-28

The first release.

### Statistics

- iHS and nSL, normalised by allele-frequency bin, as in selscan v3.1.0
  (`--pmap`) and `selscan norm`.
- XP-EHH and XP-nSL of `--pop` against `--ref-pop`, normalised
  genome-wide.
- iHH12, normalised genome-wide. With `--density-norm`, it is normalised
  by local marker density instead.
- H1, H12, H123 and H2/H1 in windows of sites, as in scikit-allel's
  `moving_garud_h`.
- iHS, nSL, XP-EHH and XP-nSL from unphased genotypes (`--unphased`), as
  in selscan's `--unphased`.
- `houki norm`, which normalises the outputs of separate runs together.
- Window summaries of the normalised scores.

### Input and output

- Input is a plain or bgzip VCF with one or more chromosomes. Rows at
  duplicate positions are dropped, as selscan does, and unsorted or split
  chromosomes are rejected. Bad genotypes are skipped and counted, or stop
  the run with `--strict`.
- `--chrom` and `--region` select what is read. With a `.tbi` or `.csi`
  index beside a bgzip VCF, reading starts at the region, and `--no-index`
  reads from the start instead.
- `--map` reads a genetic map in selscan's format, and `--ancestral`
  polarises sites by `INFO/AA`.
- `--maf`, `--max-extend`, `--gap-scale`, `--max-gap` and the other
  selscan settings are supported, including `--trunc-ok`, `--alt` and
  `--wagh`. `--keep-low-freq` keeps the sites below `--maf` in the panel
  without writing loci at them.
- Output comes in selscan's columns (`--layout plain`) or with the left
  and right parts of each integral (`--layout detail`, the default).
  `--gzip` writes BGZF.
- Each run prints a report on stderr and writes it to `<PREFIX>.log`. The
  report always describes the spacing of the loci, and it gives hints
  when the data show that a default the setup guide
  ([docs/setup.md](docs/setup.md)) advises changing has an effect.
- `--recommended` applies the setup guide's recommendations for each
  statistic, and options given on the command line override it. The guide
  covers every option that changes a score, for every statistic.
- houki is multithreaded. `--threads N` keeps at most N CPUs busy in
  every phase, and the default is the number of physical cores.

### Compatibility

- houki matches selscan v3.1.0 for every statistic and its normalisation.
  The remaining differences are listed in
  [docs/compatibility.md](docs/compatibility.md).
