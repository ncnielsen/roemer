#!/bin/sh
# Gate A of PLAN_BOXES.md, from the top of the repository:
#
#     sh verification/sixth-order-0.20/gate_a.sh a1 DIR     cost of a step, then the runs of A1 and A2, then their verdict
#     sh verification/sixth-order-0.20/gate_a.sh a3 DIR     the long run of A3, only after A1 and A2 are met
#     sh verification/sixth-order-0.20/gate_a.sh a4 DIR     the finest spacing, only after A1, A2 and A3 are met
#
# The cost is measured once, before the runs: nothing else may run then. A stopped run goes on from its last row when the same
# line is given again. RAYON_NUM_THREADS sets the threads.
set -eu
which=$1
dir=$2
mkdir -p "$dir"
cargo build --release -p roemer-core --example sixth_order_hole
program=${CARGO_TARGET_DIR:-target}/release/examples/sixth_order_hole
cost() { sed -n 's/^# median \([0-9.]*\),.*/\1/p' "$dir/cost.txt"; }
run() { nice -n 10 "$program" cube "$1" "$2" "$3" "$dir" >> "$dir/log.txt"; }

case $which in
a1)
    if [ ! -s "$dir/cost.txt" ]; then
        "$program" cost 10 12 > "$dir/cost.part"
        mv "$dir/cost.part" "$dir/cost.txt"
    fi
    for per_mass in 10 15; do
        run $per_mass 4 10
        run $per_mass 6 10
    done
    ;;
a3) run 10 6 100 ;;
a4)
    run 20 4 10
    run 20 6 10
    ;;
*)
    echo "a1, a3 or a4" >&2
    exit 2
    ;;
esac
"$program" judge "$which" "$dir" "$(cost)" | tee "$dir/verdict_$which.txt"
