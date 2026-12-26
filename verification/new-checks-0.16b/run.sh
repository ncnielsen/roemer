#!/bin/bash
# run.sh CHECK FOLDER: the runs of one check of PLAN.md (3, 4, 7 or 10), then its judge. FOLDER lies outside the repository.
# Refuses if the plan, the judge, the run files or the solver differ from the last commit: criteria first (decision D81).
# Checks 4 and 7 need the graphics card, 3 and 10 hide it and use every processor core (JOBS=N: N cores).
# A run whose result is there is not repeated. ROEMER=/path/to/roemer: the released program for check 7.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd)
[ $# = 2 ] || { echo "usage: run.sh 3|4|7|10 FOLDER"; exit 2; }
check=$1; mkdir -p "$2/check$1"; folder=$(cd "$2" && pwd); out=$folder/check$check
case $folder/ in "$top"/*) echo "the folder must lie outside the repository"; exit 2;; esac
exec 9> "$out/lock"; flock -n 9 || { echo "check $check is already running in $folder"; exit 2; }
changed=$(git -C "$top" status --porcelain -- verification/new-checks-0.16b solver gpu Cargo.toml Cargo.lock)
[ -z "$changed" ] || { echo "not committed, so nothing is run:"; echo "$changed"; exit 2; }
state=$(git -C "$top" rev-parse HEAD:verification/new-checks-0.16b HEAD:solver HEAD:gpu HEAD:Cargo.lock | tr '\n' ' ')
if [ -f "$out/state" ]; then [ "$(cat "$out/state")" = "$state" ] || { echo "$out belongs to another state of the code or the criteria"; exit 2; }
else echo "$state" > "$out/state"; git -C "$top" log -1 --format='%H %cI' > "$out/commit"; fi
program() {                                    # program PACKAGE EXAMPLE: builds an example
  (cd "$top" && nice -n 19 cargo build --release -j 4 -p "$1" --example "$2" >&2)
  bin=${CARGO_TARGET_DIR:-$top/target}/release/examples/$2
}
keep() { "${@:2}" > "$1.part" && mv "$1.part" "$1"; }        # a file appears only when its run has ended
date -Is >> "$out/started"
case $check in
  3) export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=; cores=${JOBS:-$(nproc)}
     program numerical-relativity new_checks_b; pids=()
     for a in 0.01 0.1; do for rho in 1 2 3; do
       f=$out/axis_a${a}_rho$rho.csv; [ -f "$f" ] || RAYON_NUM_THREADS=1 keep "$f" nice -n 19 "$bin" axis z4c $a $rho 100 1 & pids+=($!)
       threads=$((rho == 3 ? cores / 3 : rho == 2 ? cores / 8 : 1)); [ $threads -ge 1 ] || threads=1
       f=$out/diagonal_a${a}_rho$rho.csv; [ -f "$f" ] || RAYON_NUM_THREADS=$threads keep "$f" nice -n 19 "$bin" diagonal z4c $a $rho 100 1 & pids+=($!)
     done; done
     for p in "${pids[@]}"; do wait "$p"; done ;;
  4) program numerical-relativity-gpu new_checks_flow
     for run in "A 0 100" "C 11.39 100" "F 5.7 100" "D 11.39 150"; do read -r name b0 cells <<< "$run"
       [ -f "$out/$name.csv" ] || keep "$out/$name.csv" "$bin" "$b0" "$cells" 100 5
     done ;;
  7) program numerical-relativity new_checks_b; roemer=${ROEMER:-roemer}; "$roemer" --version > "$out/version"
     for name in low medium high; do
       [ -f "$out/$name.csv" ] && continue
       "$roemer" run "$here/runs/trumpet_$name.toml" --out "$out/runs"
       keep "$out/$name.csv" "$bin" trumpet "$out/runs" trumpet_$name
     done ;;
  10) export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=; export RAYON_NUM_THREADS=${JOBS:-$(nproc)}
     program numerical-relativity new_checks_b
     for a in 0.01 0.1; do for l in 8 10 12 14 16; do f=$out/a${a}_l$l.csv
       [ -f "$f" ] || keep "$f" nice -n 19 "$bin" robinson $a $l 0.01 2.5
     done; done ;;
  *) echo "no such check here: $check"; exit 2 ;;
esac
date -Is >> "$out/ended"
python3 -I "$here/judge.py" "$check" "$folder" | tee "$out/verdict.txt"
