# Test fixtures

| File | |
|---|---|
| `tiny.vcf` | 40 haplotypes, 2 Mb, one partial sweep, 3,570 sites, seed 7; msprime 1.4.4 (the devshell's; regenerates byte-identical) |
| `twochrom.vcf` | two subsamples of `tiny.vcf`, 714 sites, 22 duplicated positions; made by `make_twochrom.py` |
| `tiny.golden.ihs.out` | houki's output on `tiny.vcf`, 2,134 loci |
| `twochrom.golden.ihs.out` | houki's output on `twochrom.vcf`, 408 loci |
| `winrank.ihh12.out.gz` | an iHH12 score file of two chromosomes, 3,016 rows, made by `make_winrank.py`: ten of its twenty 100 kb windows are high in every locus, so that their share ties at 1.00 under `--win-crit 0.25`, and one low window holds a single high locus |
| `winrank.share.windows`, `winrank.mean.windows`, `winrank.top.windows` | houki's windows for that file, `houki norm --ihh12 --win-crit 0.25 --qbins 2 --win-rank <measure>`, written by `bench/golden.sh commit` |
| `tiny.selscan.ihs.out.gz` | selscan v3.2.0 output for `tiny.vcf`, 2,134 loci: the seven plain columns of `--ihs --ihs-detail` (selscan's `--ihs` layout; the detail columns, which no test read, cut for the budget), gzipped |
| `tiny.selscan.20bins.norm.cut.gz` | selscan v3.2.0 `norm` (same binary) `--ihs --bins 20` on houki's plain output for `tiny.vcf`, 2,134 loci: its header, then pos, norm_ihs, crit, for the budget |
| `tiny.selscan.20bins.100kb.windows` | the same with `--bp-win`: selscan's 100 kb windows |
| `tiny.selscan.nsl.out.gz` | selscan v3.2.0 `--nsl` output for `tiny.vcf`, defaults, 2,535 loci (gzipped for the budget) |
| `tiny.selscan.nsl.20bins.norm.cut.gz` | selscan v3.2.0 `norm` (same binary) `--nsl --bins 20` on houki's plain nSL output for `tiny.vcf`: its header, then only pos, norm_nsl, crit (the other columns are houki's input), for the budget |
| `tiny.selscan.nsl.20bins.100kb.windows` | the same with `--bp-win` |
| `tiny.selscan.ihh12.cut.gz` | selscan v3.2.0 `--ihh12 --pmap --max-extend 200000` on `tiny.vcf`, 2,110 loci: its header, then pos, ihh12 |
| `tiny.selscan.ihh12.norm.cut.gz` | selscan v3.2.0 `norm` (same binary) `--ihh12 --bp-win --crit-percent 0.05` on houki's plain iHH12 output for `tiny.vcf`: its header, then pos, norm_ihh12, crit |
| `tiny.selscan.ihh12.100kb.windows` | the windows of the same run |
| `tiny.selscan.xpehh.out.gz` | selscan v3.2.0 `--xpehh`: the first 10 samples of `tiny.vcf` against the last 10, 3,103 loci |
| `tiny.selscan.xpehh.norm.cut.gz` | selscan v3.2.0 `norm` (same binary) `--xpehh --bp-win` on houki's plain XP-EHH output for the XP input below, p1 = 1 loci included: its header, then pos, norm_xpehh, crit |
| `tiny.selscan.xpehh.100kb.windows` | the windows of the same run |
| `tiny.selscan.xpnsl.cut.gz` | selscan v3.2.0 `--xpnsl` on the first Mb of `tiny.vcf`, first 10 against last 10 samples, defaults: its header, then pos, sL1, sL2, xpnsl |
| `tiny.selscan.unphased.ihs.cut.gz` | selscan v3.2.0 `--ihs --unphased --pmap --max-extend 200000` on `tiny.vcf` with `0/1` genotypes: its header, then pos, ihh1, ihh0 of the loci in the first Mb (the score follows from them), for the budget |
| `tiny.selscan.unphased.nsl.cut.gz` | the same with `--nsl --unphased`, defaults |
| `tiny.selscan.unphased.xp.cut.gz` | selscan v3.2.0 `--xpehh --unphased --pmap --max-extend 200000` and `--xpnsl --unphased` (defaults), the XP split below with `0/1` genotypes: pos, ihh1, ihh2, sL1, sL2 of the loci in the first Mb |
| `tiny.selscan.keep.cut.gz` | selscan v3.2.0 `--keep-low-freq` on `tiny.vcf`: `--ihs --pmap --max-extend 200000 --maf 0.1`, `--nsl --maf 0.1`, `--ihh12 --pmap --max-extend 200000`, and unphased `--ihs --pmap --max-extend 200000 --maf 0.3` on the `0/1` file; stat, pos and score of every locus (`bench/regen_fixtures.sh`) |
| `tiny.selscan.wagh.cut.gz` | selscan v3.2.0 `--wagh` on the first Mb of `tiny.vcf`, the XP split above: `--xpehh --pmap --max-extend 200000` and `--xpnsl` (defaults); stat, pos, the two populations' integrals (ihh1, ihh2 or sL1, sL2) and the score of every locus (`bench/regen_fixtures.sh`) |
| `tiny.selscan.sweep.gz` | selscan v3.2.0 on `tiny.vcf` under a grid of options: every statistic, phased and unphased (`0/1`), XP on the split above, iHS, XP-EHH and iHH12 also on `tiny.map.gz`; per case its houki arguments, columns and number of loci, then pos and those columns of every locus (`bench/regen_sweep.py`, the grid) |
| `tiny.map.gz` | a genetic map of every `tiny.vcf` site, `CHR ID CM BP`, the rate varying between 0.1 and 1.9 cM/Mb (`bench/regen_sweep.py`) |
| `tiny.allel.h12.w50s10.tsv.gz` | scikit-allel 1.3.13 `moving_garud_h` on `tiny.vcf`, every site (houki `--maf 0`), 50-site windows every 10: 353 windows, houki's columns, values to 17 digits; `prototype/garud_reference.py tests/fixtures/tiny.vcf --write ... --maf 0 --size 50 --step 10`, then `gzip -9n` |
| `tiny.rehh.rsb.tsv.gz` | rehh 3.2.3 `scan_hh` (`polarized = FALSE`) on `tiny.vcf`, the XP split below, both populations on the 3,568 sites houki keeps (2 are monomorphic in both): case, pos, both INES (bp), and `ines2rsb`'s RSB and two-sided LOGPVALUE of the loci with a finite Rsb, for its defaults (`off`), `scalegap = 2000, maxgap = 5000` (`gaps`) and `discard_integration_at_border = FALSE` (`trunc`) (`bench/regen_rehh.R`) |

Everything here is committed, so files are kept small (gzipped, only the
columns a test reads), panels are small or subsampled and real data stays
out.

`bench/regen_fixtures.sh` regenerates every selscan reference below with
the selscan pinned in `bench/tools.json` (`make refresh` runs it first
after a new selscan). The commands, one by one.

`tiny.vcf` and the iHS reference:

```sh
.venv/bin/python prototype/simulate.py \
    --haplotypes 40 --length 2e6 --which sweep --seed 7 --outdir tests/fixtures
mv tests/fixtures/custom_sweep.vcf tests/fixtures/tiny.vcf

vendor/selscan/src/selscan --ihs --ihs-detail --pmap \
    --vcf tests/fixtures/tiny.vcf --out tests/fixtures/tiny \
    --threads 1 --max-extend 200000
cut -f1-7 tests/fixtures/tiny.ihs.out | gzip -9 -n > tests/fixtures/tiny.selscan.ihs.out.gz
rm -f tests/fixtures/tiny.ihs.log
```

`--max-extend 200000` because the default 1 Mb exceeds the panel length and
nearly every locus would hit an edge.

The nSL reference uses selscan's defaults (`--max-extend-nsl 100`); its output
has no detail columns:

```sh
vendor/selscan/src/selscan --nsl --vcf tests/fixtures/tiny.vcf \
    --out /tmp/tiny --threads 1
gzip -9 -n -c /tmp/tiny.nsl.out > tests/fixtures/tiny.selscan.nsl.out.gz
```

Never regenerate the reference from houki output.

The one exception is the normalisation reference: it tests `selscan norm`'s
binning on given iHS values, so its input is houki's plain output, and only
selscan computes the normalised scores (gzipped to keep under the budget):

```sh
target/release/houki --ihs tests/fixtures/tiny.vcf --layout plain \
    --max-extend 200000 --threads 1 --no-norm --out /tmp/tiny.plain.ihs.out
selscan=$PWD/vendor/selscan/src/selscan   # v3.2.0, `make selscan`
(cd /tmp && "$selscan" norm --ihs --bins 20 --bp-win --files tiny.plain.ihs.out)
n=/tmp/tiny.plain.ihs.out.20bins.norm
(head -1 $n; tail -n +2 $n | cut -f3,8,9) | gzip -9 -n \
    > tests/fixtures/tiny.selscan.20bins.norm.cut.gz
cp /tmp/tiny.plain.ihs.out.20bins.norm.100kb.windows \
    tests/fixtures/tiny.selscan.20bins.100kb.windows
```

The XP-EHH reference: selscan reads two VCFs, here the first and the last
10 samples of `tiny.vcf` (A.txt and B.txt: their names, one per line).
`tests/concordance.rs` runs houki on `tiny.vcf` with `--pop A.txt --ref-pop
B.txt`:

```sh
grep -v "^##" tests/fixtures/tiny.vcf | cut -f1-19 > /tmp/A.vcf
grep -v "^##" tests/fixtures/tiny.vcf | cut -f1-9,20-29 > /tmp/B.vcf
grep '^#CHROM' tests/fixtures/tiny.vcf | cut -f10-19 | tr '\t' '\n' > /tmp/A.txt
grep '^#CHROM' tests/fixtures/tiny.vcf | cut -f20-29 | tr '\t' '\n' > /tmp/B.txt
vendor/selscan/src/selscan --xpehh --vcf /tmp/A.vcf --vcf-ref /tmp/B.vcf \
    --pmap --max-extend 200000 --threads 1 --out /tmp/tiny
gzip -9 -n -c /tmp/tiny.xpehh.out > tests/fixtures/tiny.selscan.xpehh.out.gz
```

The XP-EHH normalisation reference, on houki's output for that input (p1 =
1 loci included; selscan 3.2.0 normalises them in its one bin):

```sh
target/release/houki --xpehh tests/fixtures/tiny.vcf --pop /tmp/A.txt --ref-pop /tmp/B.txt \
    --max-extend 200000 --layout plain --no-norm --threads 1 --out /tmp/x.xpehh.out
(cd /tmp && "$selscan" norm --xpehh --bp-win --files x.xpehh.out)
(head -1 /tmp/x.xpehh.out.norm; tail -n +2 /tmp/x.xpehh.out.norm | cut -f3,10,11) \
    | gzip -9 -n > tests/fixtures/tiny.selscan.xpehh.norm.cut.gz
cp /tmp/x.xpehh.out.norm.100kb.windows tests/fixtures/tiny.selscan.xpehh.100kb.windows
```

The XP-nSL reference, on the first Mb only, for the budget:

```sh
awk -F'\t' '/^#/ || $2 < 1000000' /tmp/A.vcf > /tmp/A1.vcf
awk -F'\t' '/^#/ || $2 < 1000000' /tmp/B.vcf > /tmp/B1.vcf
vendor/selscan/src/selscan --xpnsl --vcf /tmp/A1.vcf --vcf-ref /tmp/B1.vcf \
    --threads 1 --out /tmp/tiny
(head -1 /tmp/tiny.xpnsl.out; tail -n +2 /tmp/tiny.xpnsl.out | cut -f3,6,8,9) \
    | gzip -9 -n > tests/fixtures/tiny.selscan.xpnsl.cut.gz
```

The nSL normalisation reference likewise, trimmed to three columns:

```sh
target/release/houki --nsl tests/fixtures/tiny.vcf --layout plain \
    --threads 1 --no-norm --out /tmp/tiny.plain.nsl.out
(cd /tmp && "$selscan" norm --nsl --bins 20 --bp-win --files tiny.plain.nsl.out)
n=/tmp/tiny.plain.nsl.out.20bins.norm
(head -1 $n; tail -n +2 $n | cut -f3,8,9) | gzip -9 -n \
    > tests/fixtures/tiny.selscan.nsl.20bins.norm.cut.gz
cp /tmp/tiny.plain.nsl.out.20bins.norm.100kb.windows \
    tests/fixtures/tiny.selscan.nsl.20bins.100kb.windows
```

The iHH12 reference, and its normalisation on houki's plain output (with
`--crit-percent 0.05`, so that crit marks some loci; at the default
`--crit-val 2` none of tiny's are marked):

```sh
vendor/selscan/src/selscan --ihh12 --vcf tests/fixtures/tiny.vcf --pmap \
    --max-extend 200000 --threads 1 --out /tmp/tiny
(head -1 /tmp/tiny.ihh12.out; tail -n +2 /tmp/tiny.ihh12.out | cut -f3,5) \
    | gzip -9 -n > tests/fixtures/tiny.selscan.ihh12.cut.gz
target/release/houki --ihh12 tests/fixtures/tiny.vcf --layout plain \
    --max-extend 200000 --threads 1 --no-norm --out /tmp/x.ihh12.out
(cd /tmp && "$selscan" norm --ihh12 --bp-win --crit-percent 0.05 --files x.ihh12.out)
(head -1 /tmp/x.ihh12.out.norm; tail -n +2 /tmp/x.ihh12.out.norm | cut -f3,6,7) \
    | gzip -9 -n > tests/fixtures/tiny.selscan.ihh12.norm.cut.gz
cp /tmp/x.ihh12.out.norm.100kb.windows tests/fixtures/tiny.selscan.ihh12.100kb.windows
```

tiny's largest gap is 6.6 kb, under the 20 kb gap scale, so this reference
does not exercise the gap scale; real data checks it.

The unphased references, from the whole file (the cut is of the output):

```sh
awk 'BEGIN{OFS="\t"} /^#/{print; next} {for(i=10;i<=NF;i++) sub(/\|/,"/",$i); print}' \
    tests/fixtures/tiny.vcf > /tmp/tiny_u.vcf
vendor/selscan/src/selscan --ihs --unphased --vcf /tmp/tiny_u.vcf --pmap \
    --max-extend 200000 --threads 1 --out /tmp/u
vendor/selscan/src/selscan --nsl --unphased --vcf /tmp/tiny_u.vcf --threads 1 --out /tmp/u
for s in ihs nsl; do
    (head -1 /tmp/u.$s.out; tail -n +2 /tmp/u.$s.out | awk -F'\t' '$3<1000000' | cut -f3,5,6) \
        | gzip -9 -n > tests/fixtures/tiny.selscan.unphased.$s.cut.gz
done
```

The Rsb reference is rehh's, from `bench/regen_rehh.R` (rehh from the
flake, pinned in `bench/tools.json`; `make refresh TOOLS=rehh` runs it). It
reads `tiny.vcf` directly, splits it as the XP references do and drops the
sites monomorphic in both populations, which houki's XP panel leaves out
and rehh would keep as markers. The small gap values make both gap rules
act on tiny, whose largest gap is 6.6 kb. Whole panel, because the first
population's curves stay above 0.05 across the first Mb:

```sh
Rscript bench/regen_rehh.R tests/fixtures/tiny.vcf tests/fixtures/tiny.rehh.rsb.tsv.gz
```

houki's plain output for the normalisation references is made with
`--no-norm`, as houki normalises by default.

## twochrom.vcf

Two chromosomes with duplicate positions, which `tiny.vcf` cannot provide and
which no simulated panel produces: it checks that duplicate positions are
dropped and that each chromosome is scanned on its own. Both chromosomes are disjoint subsamples of
`tiny.vcf`, so the haplotypes are still coalescent output.

```sh
python3 -I tests/fixtures/make_twochrom.py
make golden-commit          # the fixture's rows decide its golden
```

`tests/golden.rs` asserts the properties the fixture exists for -- two
chromosome runs, sorted within each, duplicates on both, positions restarting
on the second -- so a regeneration that loses one of them fails rather than
quietly testing nothing.

## The goldens

`*.golden.ihs.out` is houki's own output, rewritten only by
`make golden-commit` (`bench/golden.sh`). `tests/golden.rs` reproduces it at 1
and 4 threads and accepts no field moving by more than 1e-12 relative.

A golden says "this did not change", never "this is right": correctness
against selscan is `tiny.selscan.ihs.out.gz` and `tests/concordance.rs`. A change
meant to move the output rewrites the goldens in the same commit and explains
the diff.
