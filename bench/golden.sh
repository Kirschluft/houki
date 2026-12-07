#!/usr/bin/env bash
#
# Golden outputs: the record of what houki currently produces.
#
# Two sets, because of the 1 MB budget on committed fixtures:
#
#   committed  tiny and twochrom, in tests/fixtures/, checked by
#              `cargo test --test golden` on every `make check`.
#   local      the benchmark panels and real data, in out/golden/, too large
#              to commit; checked on demand by `make golden` (tolerance) and
#              `make golden-exact` (bytes).
#
# Usage:
#   bench/golden.sh commit              rewrite the committed fixture goldens
#   bench/golden.sh write  [name...]    rewrite local goldens in out/golden/
#   bench/golden.sh check  [name...]    compare, 1e-12 relative per field
#   bench/golden.sh exact  [name...]    compare byte for byte
#
# With no names, every local panel that is present on disk is used; a missing
# one is skipped, not an error, so the same command works on a machine without
# the real data. The simulated panels (dense, mid, cohort, long) are generated
# by bench/run.py from bench/cases.json, with fixed seeds, the first time a
# `make bench*` target needs them; real data is described in docs/testing.md.
#
# A golden is houki's own output. It says "this did not change", never "this
# is right": that is what the selscan concordance gate is for. When a change
# is meant to move the output, rewrite the goldens in the same commit and
# explain the diff.

set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
# HOUKI=path runs another binary, such as a build for another target.
bin=${HOUKI:-$root/target/release/houki}
fixtures=$root/tests/fixtures
local_dir=$root/out/golden
work=$root/out/golden/.work

# name:vcf:max_extend:threads
#
# Threads are the count the golden is produced at. The committed goldens are
# produced at one thread and the Rust test reproduces them at four; the local
# ones are produced at 88 because that is how they are run here, and a
# single-threaded rerun of a large panel would take hours.
committed=(
    "tiny:$fixtures/tiny.vcf:200000:1"
    "twochrom:$fixtures/twochrom.vcf:200000:1"
)
locals=(
    "dense:$root/data/bench/dense.vcf:1000000:88"
    "mid:$root/data/bench/mid.vcf:1000000:88"
    "cohort:$root/data/bench/cohort.vcf:1000000:88"
    "long:$root/data/bench/long.vcf:1000000:88"
    "chr10:$root/data/bench/real_chr/chr10.vcf:1000000:88"
    "genome:$root/data/bench/real.vcf.gz:1000000:88"
)

die() { echo "golden.sh: $*" >&2; exit 1; }

# Run one case into $2, or return 1 if its panel is absent.
produce() {
    local spec=$1 out=$2
    IFS=: read -r name vcf max_extend threads <<<"$spec"
    [ -f "$vcf" ] || { echo "  $name: skipped, no $vcf"; return 1; }
    echo "  $name: $threads threads, max-extend $max_extend"
    # --ihs only where the binary knows it; older ones compute iHS anyway.
    # Likewise --vcf FILE, which later binaries take as a positional argument.
    # And --no-norm: goldens are the unstandardised output.
    local stat= input= nonorm=
    "$bin" --help | grep -q -- --ihs && stat=--ihs
    "$bin" --help | grep -q -- --vcf && input=--vcf
    "$bin" --help | grep -q -- --no-norm && nonorm=--no-norm
    "$bin" $stat $nonorm $input "$vcf" --out "$out" \
           --max-extend "$max_extend" --threads "$threads" >/dev/null
    # Binaries since 2.3 also write a run log beside the output; it is not
    # part of a golden.
    rm -f "${out%.out}.log"
}

# Keep only the named cases, or all of them when no name is given.
select_specs() {
    local -n specs=$1; shift
    if [ $# -eq 0 ]; then printf '%s\n' "${specs[@]}"; return; fi
    local spec name want found
    for want in "$@"; do
        found=
        for spec in "${specs[@]}"; do
            name=${spec%%:*}
            [ "$name" = "$want" ] && { echo "$spec"; found=1; }
        done
        [ -n "$found" ] || die "no such case: $want"
    done
}

cmd=${1:-}; shift || true
[ -x "$bin" ] || die "no $bin; run make build"
mkdir -p "$work"

case $cmd in
commit)
    [ $# -eq 0 ] || die "commit takes no names"
    for spec in "${committed[@]}"; do
        name=${spec%%:*}
        produce "$spec" "$fixtures/$name.golden.ihs.out"
    done
    echo "rewrote the committed goldens; review the diff before committing"
    ;;
write)
    mkdir -p "$local_dir"
    while read -r spec; do
        name=${spec%%:*}
        produce "$spec" "$local_dir/$name.ihs.out" || true
    done < <(select_specs locals "$@")
    ;;
check | exact)
    status=0
    while read -r spec; do
        name=${spec%%:*}
        golden=$local_dir/$name.ihs.out
        [ -f "$golden" ] || { echo "  $name: skipped, no $golden"; continue; }
        produce "$spec" "$work/$name.ihs.out" || continue
        if [ "$cmd" = exact ]; then
            if cmp -s "$golden" "$work/$name.ihs.out"; then
                echo "  $name: byte-identical"
            else
                echo "  $name: BYTES DIFFER from $golden" >&2
                status=1
            fi
        else
            "${PY:-python3}" -I "$root/bench/goldencmp.py" \
                "$golden" "$work/$name.ihs.out" || status=1
        fi
    done < <(select_specs locals "$@")
    exit $status
    ;;
*)
    sed -n '3,30p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    [ -z "$cmd" ] && exit 1
    die "unknown command: $cmd"
    ;;
esac
