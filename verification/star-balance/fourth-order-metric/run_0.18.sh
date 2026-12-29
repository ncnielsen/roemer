#!/bin/sh
# The processor's runs of PLAN_0.18.md, one after another; the results go to results_0.18/. judge_0.18.py reads them.
#   THREADS=4 ./run_0.18.sh            what a laptop does
#   THREADS=32 ./run_0.18.sh fine      the finer ones, for a larger computer
set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here/../../.."
export RAYON_NUM_THREADS="${THREADS:-4}" CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
cargo build --release -q -p roemer-core --example star_coupling
out="$here/results_0.18"
mkdir -p "$out"
go() { name=$1; shift; [ -s "$out/$name.txt" ] || { nice target/release/examples/star_coupling "$@" > "$out/.$name" && mv "$out/.$name" "$out/$name.txt"; }; }
if [ "$1" = fine ]; then
    for w in mean fourth_order; do
        go "puncture_0.03125_$w" puncture $w 0.03125 10
        go "magnetised_0.5_$w" run magnetised $w wenoz 0.5 100
    done
    exit
fi
for s in force stress hole rates; do go $s $s; done
for w in mean fourth_order; do
    for s in mc wenoz; do for h in 0.5 0.25 0.125; do go "michel_${s}_${h}_$w" michel $w $s $h; done; done
    go "rest-fixed_1.0_$w" run rest-fixed $w wenoz 1.0 100
    go "puncture_0.125_$w" puncture $w 0.125 10
    go "rest_1.0_$w" run rest $w wenoz 1.0 50
    go "magnetised_1.0_$w" run magnetised $w wenoz 1.0 25
    go "puncture_0.0625_$w" puncture $w 0.0625 10
    go "magnetised_0.75_$w" run magnetised $w wenoz 0.75 25
done
go cost cost
