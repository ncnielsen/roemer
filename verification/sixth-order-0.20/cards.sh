#!/bin/sh
# C3 and C4 of PLAN_BOXES.md on a real graphics card, from the top of the repository:
#
#     sh verification/sixth-order-0.20/cards.sh DIR [hip]
#
# C3: the card gives the processor's bits, on one grid, on boxes, and from run files straight and resumed on the other device. C4: the time
# of a step, 12 pairs on three levels of 129 points. Nothing else may use the card. It needs about 9 GB on the card and 6 GB of memory. `hip` is for an
# AMD card. Without a card it ends with an error.
set -eu
dir=$1
features=${2:+--features $2}
mkdir -p "$dir"
export NR_REQUIRE_GPU=1
{
    cargo test --release -p roemer-gpu $features --lib gh::tests -- --nocapture --test-threads=1
    cargo test --release -p roemer-gpu $features --test run_files_on_both_devices gh_run_file -- --nocapture --test-threads=1
} > "$dir/c3.txt" 2>&1 || {
    tail -n 40 "$dir/c3.txt"
    echo "C3: missed, or no card"
    exit 1
}
if grep -i "skipped" "$dir/c3.txt"; then
    echo "C3: not judged"
    exit 1
fi
grep "^test result" "$dir/c3.txt"
echo "C3: met"
cargo run --release -p roemer-gpu $features --example gh_sixth_speed -- 129 12 | tee "$dir/c4.txt"
