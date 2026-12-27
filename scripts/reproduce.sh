#!/bin/sh
# Reproduce the comparison with selscan on public data, from nothing:
# download 1000 Genomes chromosome 22 (NYGC 30x phased panel), cut it to the
# 120 unrelated YRI samples' biallelic SNPs, build selscan (the version
# pinned in bench/tools.json) and houki,
# run iHS with both, and print time, memory and how far the outputs agree.
#
#   scripts/reproduce.sh [DIR] [THREADS]
#
# DIR (default ./reproduce) keeps the downloads (about 450 MB), the panel and
# the outputs; a rerun skips what is already there. THREADS defaults to the
# machine's cores. Needs curl, bcftools, git, make, a C++ compiler with zlib
# (for selscan), cargo (Rust 1.88 or newer) and awk. Set HOUKI or SELSCAN to
# use binaries that are already built.
#
# The human panel is used as public real input of a known size. Nothing is
# inferred about the population. The data's terms and acknowledgement are in
# THIRD_PARTY.md.
set -eu

repo=$(cd "$(dirname "$0")/.." && pwd)
dir=${1:-reproduce}
threads=${2:-$(getconf _NPROCESSORS_ONLN)}
mkdir -p "$dir"
dir=$(cd "$dir" && pwd)

base=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
panel=1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
ped=20130606_g1k_3202_samples_ped_population.txt
vcf=$dir/YRI.chr22.snps.vcf.gz

say() { printf '%s\n' "reproduce: $*" >&2; }
need() {
    for tool in "$@"; do
        command -v "$tool" >/dev/null 2>&1 || {
            say "$tool is needed and was not found"
            exit 1
        }
    done
}
need curl bcftools awk

# 1. The data.
fetch() { # URL FILE: resumes a partial download
    [ -s "$2" ] && [ ! -e "$2.part" ] && return 0
    say "downloading $(basename "$2")"
    curl -fL --retry 3 -C - -o "$2.part" "$1"
    mv "$2.part" "$2"
}
if [ ! -s "$vcf" ]; then
    fetch "$base/working/20220422_3202_phased_SNV_INDEL_SV/$panel" "$dir/$panel"
    fetch "$base/$ped" "$dir/$ped"
    # YRI samples with no parent in the panel: relatives share long haplotypes.
    awk 'NR > 1 && $6 == "YRI" && $3 == "0" && $4 == "0" { print $2 }' \
        "$dir/$ped" >"$dir/YRI.unrelated.txt"
    say "cutting the panel to $(wc -l <"$dir/YRI.unrelated.txt" | tr -d ' ') YRI samples, biallelic SNPs"
    bcftools view -S "$dir/YRI.unrelated.txt" -m2 -M2 -v snps -Oz -o "$vcf.part" "$dir/$panel"
    mv "$vcf.part" "$vcf"
fi

# 2. The tools. selscan's version and tag come from the pin file.
pin() { # TOOL KEY: a string field of bench/tools.json
    awk -v tool="\"$1\"" -v key="\"$2\"" '
        $1 == tool ":" { in_tool = 1; next }
        in_tool && $1 == key ":" { gsub(/[",]/, "", $2); print $2; exit }
        in_tool && /^ *}/ { in_tool = 0 }' "$repo/bench/tools.json"
}
sv=$(pin selscan version)
stag=$(pin selscan tag)
selscan=${SELSCAN:-$dir/selscan-$sv/src/selscan}
if [ ! -x "$selscan" ]; then
    need git make
    say "building selscan $stag"
    [ -d "$dir/selscan-$sv" ] ||
        git -c advice.detachedHead=false clone -q --depth 1 --branch "$stag" https://github.com/szpiech/selscan.git "$dir/selscan-$sv"
    make -s -C "$dir/selscan-$sv/src" >"$dir/selscan.build.log" 2>&1 || {
        say "selscan did not build; see $dir/selscan.build.log"
        exit 1
    }
fi
houki=${HOUKI:-$repo/target/release/houki}
if [ -z "${HOUKI:-}" ]; then
    need cargo
    say "building houki"
    (cd "$repo" && cargo build --release --locked -q)
fi

# 3. The runs, one at a time. GNU time gives the peak memory where it is
# installed; without it only the wall time is reported.
gnutime=
for t in /usr/bin/time "$(command -v time 2>/dev/null || true)"; do
    if [ -n "$t" ] && "$t" -f %e true >/dev/null 2>&1; then
        gnutime=$t
        break
    fi
done
timed() { # NAME COMMAND...: writes "<seconds> <MiB or ->" to $dir/NAME.time
    name=$1
    shift
    sync # a run that starts while earlier output is still being written is slower
    start=$(date +%s)
    ${gnutime:+"$gnutime" -f '%e %M' -o "$dir/$name.time.raw"} "$@" \
        >"$dir/$name.stdout" 2>"$dir/$name.stderr" || {
        say "$name failed; see $dir/$name.stderr"
        exit 1
    }
    if [ -n "$gnutime" ]; then
        awk '{ printf "%s %.0f\n", $1, $2 / 1024 }' "$dir/$name.time.raw" >"$dir/$name.time"
    else
        echo "$(($(date +%s) - start)) -" >"$dir/$name.time"
    fi
}
say "houki, $threads threads"
timed houki "$houki" --ihs "$vcf" --no-norm --threads "$threads" --out "$dir/houki"
say "selscan, $threads threads (the slow one)"
timed selscan "$selscan" --ihs --pmap --vcf "$vcf" --threads "$threads" --out "$dir/selscan"

# 4. The table. Both write a header and one row per locus: chr id pos freq
# ihh1 ihh0 ihs (houki adds the left and right parts of each iHH).
echo
echo "1000 Genomes chr22, YRI, 240 haplotypes; iHS, unstandardised; $threads threads"
printf '%-16s %10s %12s %10s\n' tool "wall (s)" "peak (MiB)" loci
row() {
    read -r secs mib <"$dir/$1.time"
    printf '%-16s %10s %12s %10s\n' "$2" "$secs" "$mib" "$3"
}
row houki houki "$(($(wc -l <"$dir/houki.ihs.out") - 1))"
row selscan "selscan $("$selscan" --version 2>&1 | head -1 | sed 's/^selscan //')" "$(($(wc -l <"$dir/selscan.ihs.out") - 1))"
awk 'NR == FNR { h = $1; next } h > 0 { printf "\nselscan takes %.0f times as long as houki.\n", $1 / h }' \
    "$dir/houki.time" "$dir/selscan.time"
awk '
    FNR == NR { if (FNR > 1) { h1[$3] = $5; h0[$3] = $6; s[$3] = $7 } next }
    FNR > 1 {
        n++
        if (!($3 in s)) { missing++; next }
        if ($5 == 0 || $6 == 0) next
        a = h1[$3] / $5 - 1; b = h0[$3] / $6 - 1
        if (a < 0) a = -a
        if (b < 0) b = -b
        if (a <= 0.01 && b <= 0.01) close_++
        d = s[$3] - $7
        if (d < 0) d = -d
        if (d > worst) worst = d
    }
    END {
        printf "Of %d selscan loci, %d are in houki'"'"'s output; iHH1 and iHH0 are within 1%% of\n", n, n - missing
        if (n > missing)
            printf "selscan'"'"'s at %.2f%% of them; the largest difference in iHS is %.1e.\n", 100 * close_ / (n - missing), worst
    }' "$dir/houki.ihs.out" "$dir/selscan.ihs.out"
