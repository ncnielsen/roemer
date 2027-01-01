#!/bin/sh
# The switches of PLAN.md, from the top of the repository:
#
#     sh verification/cce-rounding-0.20/switches.sh DIR JOBS
#
# 24 runs of one thread each, JOBS at a time, 2 to 10 minutes each on a processor of its own. Runs that are there are not repeated.
# Then the judge. It needs no graphics card.
#
# It needs the program of commit f2090d50, the only one with the switches. Later ones have the filter as `replace` (W0) and `remove` (W5).
set -eu
dir=$1
jobs=$2
mkdir -p "$dir"
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
cargo build --release -p roemer-core --example new_checks_b
program=${CARGO_TARGET_DIR:-target}/release/examples/new_checks_b
for l in 16 24; do "$program" round-trip $l > "$dir/round_trip_l$l.csv"; done
# the long ones first
for step in 0.005 0.01 0.02; do
    for switch in w0 w1 w2 w3 w4 w5 w6 w7; do echo "$switch $step"; done
done | xargs -P "$jobs" -L 1 sh -c '
    out=$1/$2_$3.csv
    [ -s "$out" ] && exit 0
    nice -n 19 "$0" robinson 0.01 16 "$3" 2.5 "$2" > "$out.part" && mv "$out.part" "$out"
' "$program" "$dir"
python3 -I "$(dirname "$0")/judge.py" "$dir" | tee "$dir/verdict.txt"
