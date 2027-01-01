#!/bin/sh
# R8 of PLAN.md: the binary's record that ran away on 21 December, with today's filter and with the repair. From the top of the repository:
#
#     sh verification/cce-rounding-0.20/binary.sh RECORD DIR JOBS
#
# RECORD is the output of `verification/orbiting-binary/runs/binary_r1_cce_long.toml`. Six runs of one thread each, JOBS at a time, then
# the judge. Runs that are there are not repeated. It needs no graphics card.
set -eu
record=$1
dir=$2
jobs=$3
mkdir -p "$dir"
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
cargo build --release -p roemer-core --example new_checks_b
program=${CARGO_TARGET_DIR:-target}/release/examples/new_checks_b
sha256sum "$record" > "$dir/record.sha256"
# the long ones first
for l in 24 20 16; do
    for form in replace remove; do echo "$l $form"; done
done | xargs -P "$jobs" -L 1 sh -c '
    out=$2/binary_l$3_$4.csv
    [ -s "$out" ] && exit 0
    nice -n 15 "$0" binary "$1" 30 "$3" 14 80 200 "$4" > "$out.part" && mv "$out.part" "$out"
' "$program" "$record" "$dir"
python3 -I "$(dirname "$0")/judge_binary.py" "$dir" | tee "$dir/verdict.txt"
