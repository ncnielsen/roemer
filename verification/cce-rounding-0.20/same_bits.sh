#!/bin/sh
# R9 of PLAN.md: with the option off, every step of the extraction gives the same bits as before. From the top of the repository:
#
#     sh verification/cce-rounding-0.20/same_bits.sh DIR JOBS
#
# Builds the branch's start (91443e7d) and the present commit in DIR, each with one added line that prints a hash of every number a step
# gives. Runs the tests of the extraction that both have, each by itself with one thread, and the exact wave, JOBS at a time, and compares
# the hashes. It needs no graphics card. DIR must be an absolute path outside the repository.
set -eu
dir=$1
jobs=$2
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$dir"
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1 CARGO_TARGET_DIR="$dir/target"
for tree in base now; do
    [ $tree = base ] && commit=91443e7d || commit=HEAD
    rm -rf "${dir:?}/$tree"
    mkdir -p "$dir/$tree" "$dir/out_$tree"
    git archive $commit | tar x -C "$dir/$tree"
    python3 -I "$here/hash_steps.py" "$dir/$tree"
    (cd "$dir/$tree" && cargo build --release -p roemer-core --example new_checks_b)
    cp "$CARGO_TARGET_DIR/release/examples/new_checks_b" "$dir/example_$tree"
    program=$(cd "$dir/$tree" && cargo test --release -p roemer-core --lib --no-run 2>&1 | sed -n 's/.*Executable.*(\(.*\))$/\1/p')
    cp "$program" "$dir/tests_$tree"
    "$dir/tests_$tree" cce:: --list | sed -n 's/: test$//p' | sort > "$dir/list_$tree"
done
comm -12 "$dir/list_base" "$dir/list_now" > "$dir/list"
{ echo example; cat "$dir/list"; } | while read -r name; do echo "base $name"; echo "now $name"; done | xargs -P "$jobs" -L 1 sh -c '
    cd "$0/$1/solver"
    out=$0/out_$1/$2
    if [ "$2" = example ]; then nice -n 19 "$0/example_$1" robinson 0.01 10 0.01 1 > "$out" 2>&1
    else nice -n 19 "$0/tests_$1" "$2" --exact --nocapture --test-threads=1 > "$out" 2>&1; fi || echo "ENDED WITH AN ERROR" >> "$out"
' "$dir"
python3 -I "$here/judge_bits.py" "$dir" | tee "$dir/verdict.txt"
