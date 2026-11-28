#!/bin/sh
# Regenerate every selscan reference in tests/fixtures/ with the selscan
# pinned in bench/tools.json (or $SELSCAN), as tests/fixtures/README.md
# describes each one. `make refresh` runs this first after a new selscan;
# review `git diff tests/fixtures` and run `make test`.
#
# tiny.vcf itself is not regenerated (it is msprime output; README.md).
# The normalisation references read houki's plain output, so houki must be
# built (target/release/houki, or $HOUKI). Never regenerate a reference from
# houki's output alone.
set -eu
repo=$(cd "$(dirname "$0")/.." && pwd)
cd "$repo"
selscan=${SELSCAN:-$(python3 -I -c 'import sys; sys.path.insert(0, "bench"); import pins; print(pins.selscan_bin())')}
houki=${HOUKI:-$repo/target/release/houki}
fx=$repo/tests/fixtures
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
echo "regen_fixtures: $("$selscan" --version 2>&1 | head -1), into $fx" >&2

# iHS
"$selscan" --ihs --ihs-detail --pmap --vcf "$fx/tiny.vcf" --out "$t/tiny" \
    --threads 1 --max-extend 200000 >/dev/null 2>&1
cut -f1-7 "$t/tiny.ihs.out" | gzip -9 -n >"$fx/tiny.selscan.ihs.out.gz"

# nSL, defaults
"$selscan" --nsl --vcf "$fx/tiny.vcf" --out "$t/tiny" --threads 1 >/dev/null 2>&1
gzip -9 -n -c "$t/tiny.nsl.out" >"$fx/tiny.selscan.nsl.out.gz"

# iHS normalisation, on houki's plain output
"$houki" --ihs "$fx/tiny.vcf" --layout plain --max-extend 200000 --threads 1 --no-norm \
    --out "$t/tiny.plain.ihs.out" >/dev/null 2>&1
(cd "$t" && "$selscan" norm --ihs --bins 20 --bp-win --files tiny.plain.ihs.out >/dev/null 2>&1)
n=$t/tiny.plain.ihs.out.20bins.norm
(head -1 "$n"; tail -n +2 "$n" | cut -f3,8,9) | gzip -9 -n >"$fx/tiny.selscan.20bins.norm.cut.gz"
cp "$t/tiny.plain.ihs.out.20bins.norm.100kb.windows" "$fx/tiny.selscan.20bins.100kb.windows"

# XP-EHH: the first 10 samples against the last 10
grep -v "^##" "$fx/tiny.vcf" | cut -f1-19 >"$t/A.vcf"
grep -v "^##" "$fx/tiny.vcf" | cut -f1-9,20-29 >"$t/B.vcf"
grep '^#CHROM' "$fx/tiny.vcf" | cut -f10-19 | tr '\t' '\n' >"$t/A.txt"
grep '^#CHROM' "$fx/tiny.vcf" | cut -f20-29 | tr '\t' '\n' >"$t/B.txt"
"$selscan" --xpehh --vcf "$t/A.vcf" --vcf-ref "$t/B.vcf" --pmap --max-extend 200000 \
    --threads 1 --out "$t/tiny" >/dev/null 2>&1
gzip -9 -n -c "$t/tiny.xpehh.out" >"$fx/tiny.selscan.xpehh.out.gz"

# XP-EHH normalisation, on houki's output for that input
"$houki" --xpehh "$fx/tiny.vcf" --pop "$t/A.txt" --ref-pop "$t/B.txt" --max-extend 200000 \
    --layout plain --no-norm --threads 1 --out "$t/x.xpehh.out" >/dev/null 2>&1
(cd "$t" && "$selscan" norm --xpehh --bp-win --files x.xpehh.out >/dev/null 2>&1)
(head -1 "$t/x.xpehh.out.norm"; tail -n +2 "$t/x.xpehh.out.norm" | cut -f3,10,11) |
    gzip -9 -n >"$fx/tiny.selscan.xpehh.norm.cut.gz"
cp "$t/x.xpehh.out.norm.100kb.windows" "$fx/tiny.selscan.xpehh.100kb.windows"

# XP-nSL, first Mb
awk -F'\t' '/^#/ || $2 < 1000000' "$t/A.vcf" >"$t/A1.vcf"
awk -F'\t' '/^#/ || $2 < 1000000' "$t/B.vcf" >"$t/B1.vcf"
"$selscan" --xpnsl --vcf "$t/A1.vcf" --vcf-ref "$t/B1.vcf" --threads 1 --out "$t/tiny" >/dev/null 2>&1
(head -1 "$t/tiny.xpnsl.out"; tail -n +2 "$t/tiny.xpnsl.out" | cut -f3,6,8,9) |
    gzip -9 -n >"$fx/tiny.selscan.xpnsl.cut.gz"

# nSL normalisation
"$houki" --nsl "$fx/tiny.vcf" --layout plain --threads 1 --no-norm \
    --out "$t/tiny.plain.nsl.out" >/dev/null 2>&1
(cd "$t" && "$selscan" norm --nsl --bins 20 --bp-win --files tiny.plain.nsl.out >/dev/null 2>&1)
n=$t/tiny.plain.nsl.out.20bins.norm
(head -1 "$n"; tail -n +2 "$n" | cut -f3,8,9) | gzip -9 -n >"$fx/tiny.selscan.nsl.20bins.norm.cut.gz"
cp "$t/tiny.plain.nsl.out.20bins.norm.100kb.windows" "$fx/tiny.selscan.nsl.20bins.100kb.windows"

# iHH12 and its normalisation
"$selscan" --ihh12 --vcf "$fx/tiny.vcf" --pmap --max-extend 200000 --threads 1 \
    --out "$t/tiny" >/dev/null 2>&1
(head -1 "$t/tiny.ihh12.out"; tail -n +2 "$t/tiny.ihh12.out" | cut -f3,5) |
    gzip -9 -n >"$fx/tiny.selscan.ihh12.cut.gz"
"$houki" --ihh12 "$fx/tiny.vcf" --layout plain --max-extend 200000 --threads 1 --no-norm \
    --out "$t/x.ihh12.out" >/dev/null 2>&1
(cd "$t" && "$selscan" norm --ihh12 --bp-win --crit-percent 0.05 --files x.ihh12.out >/dev/null 2>&1)
(head -1 "$t/x.ihh12.out.norm"; tail -n +2 "$t/x.ihh12.out.norm" | cut -f3,6,7) |
    gzip -9 -n >"$fx/tiny.selscan.ihh12.norm.cut.gz"
cp "$t/x.ihh12.out.norm.100kb.windows" "$fx/tiny.selscan.ihh12.100kb.windows"

# Unphased iHS and nSL
awk 'BEGIN{OFS="\t"} /^#/{print; next} {for(i=10;i<=NF;i++) sub(/\|/,"/",$i); print}' \
    "$fx/tiny.vcf" >"$t/tiny_u.vcf"
"$selscan" --ihs --unphased --vcf "$t/tiny_u.vcf" --pmap --max-extend 200000 --threads 1 \
    --out "$t/u" >/dev/null 2>&1
"$selscan" --nsl --unphased --vcf "$t/tiny_u.vcf" --threads 1 --out "$t/u" >/dev/null 2>&1
for s in ihs nsl; do
    (head -1 "$t/u.$s.out"; tail -n +2 "$t/u.$s.out" | awk -F'\t' '$3<1000000' | cut -f3,5,6) |
        gzip -9 -n >"$fx/tiny.selscan.unphased.$s.cut.gz"
done

# Unphased XP-EHH and XP-nSL: the first 10 samples against the last 10, with
# `0/1` genotypes; pos, ihh1, ihh2 (XP-EHH) and sL1, sL2 (XP-nSL) of the loci
# in the first Mb
grep -v "^##" "$t/tiny_u.vcf" | cut -f1-19 >"$t/uA.vcf"
grep -v "^##" "$t/tiny_u.vcf" | cut -f1-9,20-29 >"$t/uB.vcf"
"$selscan" --xpehh --unphased --vcf "$t/uA.vcf" --vcf-ref "$t/uB.vcf" --pmap \
    --max-extend 200000 --threads 1 --out "$t/u" >/dev/null 2>&1
"$selscan" --xpnsl --unphased --vcf "$t/uA.vcf" --vcf-ref "$t/uB.vcf" --threads 1 \
    --out "$t/u" >/dev/null 2>&1
cut -f3,6,8 "$t/u.xpehh.out" >"$t/u.xpehh.cut"
cut -f6,8 "$t/u.xpnsl.out" >"$t/u.xpnsl.cut"
paste "$t/u.xpehh.cut" "$t/u.xpnsl.cut" |
    awk -F'\t' 'NR == 1 || $1 < 1000000' | gzip -9 -n >"$fx/tiny.selscan.unphased.xp.cut.gz"
# --keep-low-freq: iHS and nSL at --maf 0.1 (cores of 2 and 3 copies stay in
# the panel, unscored), iHH12 at the default, unphased iHS at --maf 0.3 (its
# het rule then skips cores); stat, pos and score of each locus
for a in "ihs --pmap --max-extend 200000 --maf 0.1" "nsl --maf 0.1" \
    "ihh12 --pmap --max-extend 200000"; do
    set -- $a
    "$selscan" --"$@" --keep-low-freq --vcf "$fx/tiny.vcf" --threads 1 --out "$t/k" >/dev/null 2>&1
done
"$selscan" --ihs --unphased --pmap --max-extend 200000 --maf 0.3 --keep-low-freq \
    --vcf "$t/tiny_u.vcf" --threads 1 --out "$t/ku" >/dev/null 2>&1
{
    printf 'stat\tpos\tscore\n'
    tail -n +2 "$t/k.ihs.out" | awk -F'\t' -v OFS='\t' '{ print "ihs", $3, $7 }'
    tail -n +2 "$t/k.nsl.out" | awk -F'\t' -v OFS='\t' '{ print "nsl", $3, $7 }'
    tail -n +2 "$t/k.ihh12.out" | awk -F'\t' -v OFS='\t' '{ print "ihh12", $3, $5 }'
    tail -n +2 "$t/ku.ihs.out" | awk -F'\t' -v OFS='\t' '{ print "unphased_ihs", $3, $7 }'
} | gzip -9 -n >"$fx/tiny.selscan.keep.cut.gz"

# --wagh: XP-EHH (--pmap --max-extend 200000) and XP-nSL on the first Mb, the
# XP split above; stat, pos, the two populations' integrals and the score
"$selscan" --xpehh --wagh --vcf "$t/A1.vcf" --vcf-ref "$t/B1.vcf" --pmap --max-extend 200000 \
    --threads 1 --out "$t/w" >/dev/null 2>&1
"$selscan" --xpnsl --wagh --vcf "$t/A1.vcf" --vcf-ref "$t/B1.vcf" --threads 1 --out "$t/w" >/dev/null 2>&1
{
    printf 'stat\tpos\ta\tb\tscore\n'
    for s in xpehh xpnsl; do
        tail -n +2 "$t/w.$s.out" | awk -F'\t' -v OFS='\t' -v s=$s '{ print s, $3, $6, $8, $9 }'
    done
} | gzip -9 -n >"$fx/tiny.selscan.wagh.cut.gz"

# The option sweep: every statistic under a grid of options, and a map
python3 -I "$repo/bench/regen_sweep.py" "$selscan"

du -cb "$fx"/*.* | tail -1 | awk '{ printf "regen_fixtures: fixtures %d kB\n", $1 / 1000 }' >&2
