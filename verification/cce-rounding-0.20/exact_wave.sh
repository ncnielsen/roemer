#!/bin/sh
# R5 of PLAN.md: check 10 of `new-checks-0.16b` with today's filter and with the repair. From the top of the repository:
#
#     sh verification/cce-rounding-0.20/exact_wave.sh DIR JOBS
#
# 20 runs of one thread each, JOBS at a time; then the judge of that check, unchanged, on both sets, and the comparison of the two. Runs
# that are there are not repeated. It needs no graphics card.
set -eu
dir=$1
jobs=$2
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$dir/today/check10" "$dir/repair/check10"
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
cargo build --release -p roemer-core --example new_checks_b
program=${CARGO_TARGET_DIR:-target}/release/examples/new_checks_b
# the long ones first
for l in 16 14 12 10 8; do
    for a in 0.01 0.1; do echo "$a $l replace today"; echo "$a $l remove repair"; done
done | xargs -P "$jobs" -L 1 sh -c '
    out=$1/$5/check10/a$2_l$3.csv
    [ -s "$out" ] && exit 0
    nice -n 19 "$0" robinson "$2" "$3" 0.01 2.5 "$4" > "$out.part" && mv "$out.part" "$out"
' "$program" "$dir"
python3 -I "$here/judge_exact_wave.py" "$dir" | tee "$dir/verdict.txt"
