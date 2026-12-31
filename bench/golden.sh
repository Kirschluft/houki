#!/usr/bin/env bash
#
# Golden outputs: the record of what houki currently produces.
#
# Two kinds, because of the 1 MB budget on committed fixtures:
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
#   bench/golden.sh units  [name...]    compare, allowing what a change of
#                                       rounding moves in the integrals
#                                       (bench/goldencmp.py --units; ALSO=a,b
#                                       and FREELY=a,b name further columns);
#                                       with no names, the committed fixtures
#                                       too
#
# With no names, every local panel that is present on disk is used; a missing
# one is skipped, not an error, so the same command works on a machine without
# the real data. A check that compared nothing fails, and so does one whose
# binary fails on a panel. The simulated panels (dense, mid, cohort, long) are generated
# by bench/run.py from bench/cases.json, with fixed seeds, the first time a
# `make bench*` target needs them, and wide, whose scan runs on teams of threads,
# by bench/wide_panel.py; real data is described in docs/testing.md.
#
# Every panel runs --ihs, and its golden is <name>.ihs.out. A local panel may
# also run sets of statistics, each with normalisation on:
#
#   one    --ihs --nsl --ihh12 --h12
#   unph   --ihs --nsl --unphased
#   xp     --xpehh --xpnsl --rsb --pop A --ref-pop B
#   uxp    --xpehh --xpnsl --rsb --unphased --pop A --ref-pop B
#
# A is the first half of the VCF's samples (rounded down) and B the rest. A set
# runs with --out <name>.<set>, and its golden is every file <name>.<set>.*
# but the run log and the settings record: the statistics' outputs, the
# normalised files and the windows files. A check of a set fails when the list
# of files differs or a file does; a set without a golden is skipped. A binary
# without --rsb predates the sets, which are then skipped.
#
# A golden is houki's own output. It says "this did not change", never "this
# is right": that is what the selscan concordance gate is for. When a change
# is meant to move the output, rewrite the goldens in the same commit and
# explain the diff. Where it is meant to move only the rounding, `units` says
# whether that is all it moved, and is run before the goldens are rewritten.

set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
# HOUKI=path runs another binary, such as a build for another target.
bin=${HOUKI:-$root/target/release/houki}
fixtures=$root/tests/fixtures
# GOLDEN_DIR and GOLDEN_SPECS (name:vcf:max_extend:threads[:sets], one per word)
# replace the local goldens' directory and panels; bench/golden_test.py uses
# them to test this script.
local_dir=${GOLDEN_DIR:-$root/out/golden}
work=$local_dir/.work

# name:vcf:max_extend:threads[:sets]
#
# sets is a comma list of the sets above; without it a panel runs iHS only, as
# long and genome do, whose sets would take too long.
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
    "dense:$root/data/bench/dense.vcf:1000000:88:one,unph,xp,uxp"
    "mid:$root/data/bench/mid.vcf:1000000:88:one,unph,xp,uxp"
    "cohort:$root/data/bench/cohort.vcf:1000000:88:one,unph,xp,uxp"
    "long:$root/data/bench/long.vcf:1000000:88"
    "wide:$root/data/bench/wide.vcf:100000:88:one,unph"
    "chr10:$root/data/bench/real_chr/chr10.vcf:1000000:88:one,unph,xp,uxp"
    "genome:$root/data/bench/real.vcf.gz:1000000:88"
)
[ -z "${GOLDEN_SPECS:-}" ] || read -r -a locals <<<"$GOLDEN_SPECS"

die() { echo "golden.sh: $*" >&2; exit 1; }

# Run one case into $2. Returns 1 if its panel is absent and 2 if the binary
# failed or wrote nothing. Callers test the status, so `set -e` is off in
# here and every step is checked by hand.
produce() {
    local spec=$1 out=$2 name vcf max_extend threads sets
    IFS=: read -r name vcf max_extend threads sets <<<"$spec"
    [ -f "$vcf" ] || { echo "  $name: skipped, no $vcf"; return 1; }
    echo "  $name: $threads threads, max-extend $max_extend"
    # An output left by an earlier run must not stand in for this one.
    rm -f "$out"
    # --ihs only where the binary knows it; older ones compute iHS anyway.
    # Likewise --vcf FILE, which later binaries take as a positional argument.
    # And --no-norm: goldens are the unstandardised output.
    local help stat= input= nonorm=
    help=$("$bin" --help) || { echo "  $name: FAILED, $bin --help" >&2; return 2; }
    grep -q -- --ihs <<<"$help" && stat=--ihs
    grep -q -- --vcf <<<"$help" && input=--vcf
    grep -q -- --no-norm <<<"$help" && nonorm=--no-norm
    if ! "$bin" $stat $nonorm $input "$vcf" --out "$out" \
           --max-extend "$max_extend" --threads "$threads" >/dev/null; then
        echo "  $name: FAILED, $bin exited with an error" >&2
        return 2
    fi
    [ -s "$out" ] || { echo "  $name: FAILED, $bin wrote no $out" >&2; return 2; }
    # Later binaries also write a run log and a settings record beside the
    # output; neither is part of a golden.
    rm -f "${out%.out}.log" "${out%.out}.settings.json"
    return 0
}

# The arguments of set $1, without the sample lists, into set_args.
set_args_of() {
    case $1 in
    one) set_args=(--ihs --nsl --ihh12 --h12) ;;
    unph) set_args=(--ihs --nsl --unphased) ;;
    xp) set_args=(--xpehh --xpnsl --rsb) ;;
    uxp) set_args=(--xpehh --xpnsl --rsb --unphased) ;;
    *) die "no such set: $1" ;;
    esac
}

# The golden files of the set with prefix $2 in directory $1, one name per line.
set_files() {
    local f
    for f in "$1/$2".*; do
        [ -e "$f" ] || continue
        case $f in
        *.log | *.settings.json) ;;
        *) echo "${f#"$1/"}" ;;
        esac
    done
}

# Write the two sample lists of VCF $1 (plain or gzip) to $2.A and $2.B: the
# first half of its samples, rounded down, and the rest.
sample_halves() {
    rm -f "$2.A" "$2.B"
    # Not a pipeline: awk stops at the header, and gzip's broken pipe would
    # fail it under pipefail.
    awk -F'\t' -v a="$2.A" -v b="$2.B" '
        /^#CHROM/ {
            sub(/\r$/, "")
            half = int((NF - 9) / 2)
            for (i = 10; i <= NF; i++) print $i > (i - 9 <= half ? a : b)
            exit
        }' < <(gzip -cdf "$1" 2>/dev/null)
    [ -s "$2.A" ] && [ -s "$2.B" ]
}

# Whether the binary can run the sets of panel $1: 0 yes, 1 it predates them,
# 2 it failed.
sets_supported() {
    local help
    help=$("$bin" --help) || { echo "  $1: FAILED, $bin --help" >&2; return 2; }
    grep -q -- --rsb <<<"$help" && return 0
    echo "  $1: sets skipped, $bin has no --rsb"
    return 1
}

# Run set $2 of case $1 into directory $3. Returns 2 if the binary failed or
# wrote no .out file; the caller has checked that the panel is there.
produce_set() {
    local spec=$1 set=$2 dir=$3 name vcf max_extend threads sets
    IFS=: read -r name vcf max_extend threads sets <<<"$spec"
    local prefix=$dir/$name.$set pops=$work/$name.pop set_args f wrote=
    set_args_of "$set"
    # A file left by an earlier run must not stand in for this one.
    rm -f "$prefix".*
    case $set in
    xp | uxp)
        sample_halves "$vcf" "$pops" ||
            { echo "  $name $set: FAILED, fewer than two samples in $vcf" >&2; return 2; }
        set_args+=(--pop "$pops.A" --ref-pop "$pops.B")
        ;;
    esac
    if ! "$bin" "${set_args[@]}" "$vcf" --out "$prefix" \
           --max-extend "$max_extend" --threads "$threads" >/dev/null; then
        echo "  $name $set: FAILED, $bin exited with an error" >&2
        return 2
    fi
    rm -f "$prefix.log" "$prefix.settings.json"
    for f in "$prefix".*.out; do
        [ -s "$f" ] && wrote=1
    done
    [ -n "$wrote" ] || { echo "  $name $set: FAILED, $bin wrote no $prefix.*.out" >&2; return 2; }
    return 0
}

# Compare the files of set $2 of panel $1 in $work with its golden, by $cmd.
compare_set() {
    local name=$1 set=$2 f report n=0 bad=0
    local golden current
    golden=$(set_files "$local_dir" "$name.$set")
    current=$(set_files "$work" "$name.$set")
    while read -r f; do
        [ -n "$f" ] || continue
        if [ ! -f "$work/$f" ]; then
            echo "  $name $set: MISSING $f, which has a golden" >&2
            bad=1
            continue
        fi
        n=$((n + 1))
        if [ "$cmd" = exact ]; then
            cmp -s "$local_dir/$f" "$work/$f" ||
                { echo "  $name $set: BYTES DIFFER from $local_dir/$f" >&2; bad=1; }
        elif ! report=$("${PY:-python3}" -I "$root/bench/goldencmp.py" $units \
                            "$local_dir/$f" "$work/$f"); then
            echo "$report"
            echo "  $name $set: DIFFERS from $local_dir/$f" >&2
            bad=1
        elif [ -n "$units" ]; then
            echo "$report"
        fi
    done <<<"$golden"
    while read -r f; do
        [ -n "$f" ] || continue
        [ -f "$local_dir/$f" ] ||
            { echo "  $name $set: EXTRA $f, which has no golden" >&2; bad=1; }
    done <<<"$current"
    [ $bad -eq 0 ] || return 1
    if [ "$cmd" = exact ]; then
        echo "  $name $set: $n files byte-identical"
    elif [ -n "$units" ]; then
        echo "  $name $set: $n files within rounding"
    else
        echo "  $name $set: $n files within tolerance"
    fi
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

# The windows of tests/fixtures/winrank.ihh12.out.gz (tests/fixtures/make_winrank.py)
# under each --win-rank measure, into $2 (a directory): winrank.<measure>.windows.
# The file is normalised as one bin of every locus, so a score file stands in
# for a scan; tests/golden.rs reads the same goldens.
produce_winrank() {
    local measure out=$1 d=$work/winrank
    for measure in share mean top; do
        rm -rf "$d"; mkdir -p "$d"
        cp "$fixtures/winrank.ihh12.out.gz" "$d/"
        "$bin" norm --ihh12 --files "$d/winrank.ihh12.out.gz" --win-crit 0.25 --qbins 2 \
            --win-rank "$measure" --threads 1 >/dev/null ||
            die "houki norm failed on the winrank fixture ($measure)"
        gzip -cd "$d/winrank.ihh12.out.norm.100kb.windows.gz" >"$out/winrank.$measure.windows"
    done
}

cmd=${1:-}; shift || true
[ -x "$bin" ] || die "no $bin; run make build"
mkdir -p "$work"
# goldencmp.py's option for `units`, empty for the other commands.
units=
[ "$cmd" != units ] || units="--units --also=${ALSO:-} --freely=${FREELY:-}"

case $cmd in
commit)
    [ $# -eq 0 ] || die "commit takes no names"
    for spec in "${committed[@]}"; do
        name=${spec%%:*}
        produce "$spec" "$fixtures/$name.golden.ihs.out" || die "$name was not rewritten"
    done
    produce_winrank "$fixtures"
    echo "rewrote the committed goldens; review the diff before committing"
    ;;
write)
    mkdir -p "$local_dir"
    status=0
    while read -r spec; do
        IFS=: read -r name vcf _ _ sets <<<"$spec"
        rc=0; produce "$spec" "$local_dir/$name.ihs.out" || rc=$?
        [ $rc -le 1 ] || status=1
        # produce has reported an absent panel.
        [ -n "$sets" ] && [ -f "$vcf" ] || continue
        rc=0; sets_supported "$name" || rc=$?
        [ $rc -ne 2 ] || status=1
        [ $rc -eq 0 ] || continue
        for set in ${sets//,/ }; do
            if produce_set "$spec" "$set" "$local_dir"; then
                echo "  $name $set: wrote $(set_files "$local_dir" "$name.$set" | wc -l) files"
            else
                # Part of a set must not be taken for its golden.
                rm -f "$local_dir/$name.$set".*
                status=1
            fi
        done
    done < <(select_specs locals "$@")
    exit $status
    ;;
check | exact | units)
    status=0 compared=0
    # The committed fixtures as well, for `units` over everything: they are
    # compared with tests/fixtures/ as it is, so before `commit` rewrites it.
    if [ "$cmd" = units ] && [ $# -eq 0 ] && [ -z "${GOLDEN_SPECS:-}" ]; then
        for spec in "${committed[@]}"; do
            name=${spec%%:*}
            compared=$((compared + 1))
            if produce "$spec" "$work/$name.golden.ihs.out"; then
                "${PY:-python3}" -I "$root/bench/goldencmp.py" $units \
                    "$fixtures/$name.golden.ihs.out" "$work/$name.golden.ihs.out" || status=1
            else
                status=1
            fi
        done
    fi
    while read -r spec; do
        IFS=: read -r name vcf _ _ sets <<<"$spec"
        golden=$local_dir/$name.ihs.out
        if [ ! -f "$golden" ]; then
            echo "  $name: skipped, no $golden"
        else
            rc=0; produce "$spec" "$work/$name.ihs.out" || rc=$?
            if [ $rc -ne 1 ]; then
                compared=$((compared + 1))
                if [ $rc -ne 0 ]; then
                    status=1
                elif [ "$cmd" != exact ]; then
                    "${PY:-python3}" -I "$root/bench/goldencmp.py" $units \
                        "$golden" "$work/$name.ihs.out" || status=1
                elif cmp -s "$golden" "$work/$name.ihs.out"; then
                    echo "  $name: byte-identical"
                else
                    echo "  $name: BYTES DIFFER from $golden" >&2
                    status=1
                fi
            fi
        fi

        [ -n "$sets" ] || continue
        supported=
        for set in ${sets//,/ }; do
            set_args_of "$set"
            if [ -z "$(set_files "$local_dir" "$name.$set")" ]; then
                echo "  $name $set: skipped, no $local_dir/$name.$set.*"
                continue
            fi
            [ -f "$vcf" ] || { echo "  $name $set: skipped, no $vcf"; continue; }
            if [ -z "$supported" ]; then
                supported=0; sets_supported "$name" || supported=$?
                [ "$supported" -ne 2 ] || status=1
            fi
            [ "$supported" -eq 0 ] || break
            compared=$((compared + 1))
            produce_set "$spec" "$set" "$work" || { status=1; continue; }
            compare_set "$name" "$set" || status=1
        done
    done < <(select_specs locals "$@")
    if [ $compared -eq 0 ]; then
        echo "golden.sh: nothing was compared: no panel with a golden in $local_dir" >&2
        exit 1
    fi
    exit $status
    ;;
*)
    sed -n '3,51p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    [ -z "$cmd" ] && exit 1
    die "unknown command: $cmd"
    ;;
esac
