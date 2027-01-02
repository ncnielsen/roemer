#!/bin/sh
# Gate B of PLAN_BOXES.md, from the top of the repository:
#
#     sh verification/sixth-order-0.20/gate_b.sh b1 DIR JOBS     cost of a step, then the hole on boxes, then the verdict of B1 and B2
#     sh verification/sixth-order-0.20/gate_b.sh b3 DIR JOBS     the gauge wave through boxes, only after B1 and B2 are met
#
# The cost is measured once, before the runs, with all threads: nothing else may run then. JOBS runs go at a time and share the threads
# (all of the computer's, or THREADS). Every run saves its state every 15 minutes, and the same line goes on with what was stopped. It needs
# no graphics card, at most 4 GB of memory a run and 1.5 GB of disk.
set -eu
which=$1
dir=$2
jobs=$3
threads=${THREADS:-$(nproc)}
mkdir -p "$dir"
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
cargo build --release -p roemer-core --example sixth_order_hole
program=${CARGO_TARGET_DIR:-target}/release/examples/sixth_order_hole
if [ ! -s "$dir/cost.txt" ]; then
    RAYON_NUM_THREADS=$threads "$program" cost-boxes 10 12 > "$dir/cost.part"
    mv "$dir/cost.part" "$dir/cost.txt"
fi
cost=$(sed -n 's/^# median \([0-9.]*\),.*/\1/p' "$dir/cost.txt")
export RAYON_NUM_THREADS=$(((threads + jobs - 1) / jobs))

# the long ones first
case $which in
b1) printf '%s\n' "boxes 15 6 6" "boxes 15 4 4" "boxes 10 6 6" "boxes 10 4 6" "boxes 10 6 4" "boxes 10 4 4" ;;
b3) printf '%s\n' "wave 64 6 6" "wave 64 4 4" "wave 32 6 6" "wave 32 4 4" ;;
*)
    echo "b1 or b3" >&2
    exit 2
    ;;
esac | xargs -P "$jobs" -L 1 sh -c 'nice -n 10 "$0" "$2" "$3" "$4" "$5" "$1" >> "$1/log_$2_$3_$4_$5.txt"' "$program" "$dir"
"$program" judge-boxes "$which" "$dir" "$cost" | tee "$dir/verdict_$which.txt"
