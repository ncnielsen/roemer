#!/bin/bash
# run.sh CHECK FOLDER: the runs of one check of PLAN.md (1, 2, 8 or 9), then its judge. FOLDER lies outside the repository.
# Refuses if the plan, the judge, the run files or the solver differ from the last commit: criteria first (decision D81).
# Check 1 needs RECORD=/path/to/head_on_waves_far.h5 (13 December 2026); check 9 needs the graphics card, the others hide it.
# A run whose result is there is not repeated. ROEMER=/path/to/roemer: the released program for check 9.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd)
[ $# = 2 ] || { echo "usage: run.sh 1|2|8|9 FOLDER"; exit 2; }
check=$1; mkdir -p "$2/check$1"; folder=$(cd "$2" && pwd); out=$folder/check$check
case $folder/ in "$top"/*) echo "the folder must lie outside the repository"; exit 2;; esac
exec 9> "$out/lock"; flock -n 9 || { echo "check $check is already running in $folder"; exit 2; }
changed=$(git -C "$top" status --porcelain -- verification/new-checks-0.16 solver gpu Cargo.toml Cargo.lock)
[ -z "$changed" ] || { echo "not committed, so nothing is run:"; echo "$changed"; exit 2; }
state=$(git -C "$top" rev-parse HEAD:verification/new-checks-0.16 HEAD:solver HEAD:gpu HEAD:Cargo.lock | tr '\n' ' ')
if [ -f "$out/state" ]; then [ "$(cat "$out/state")" = "$state" ] || { echo "$out belongs to another state of the code or the criteria"; exit 2; }
else echo "$state" > "$out/state"; git -C "$top" log -1 --format='%H %cI' > "$out/commit"; fi
program() {                                    # builds the example of the solver
  (cd "$top" && nice -n 19 cargo build --release -j 4 -p numerical-relativity --example new_checks >&2)
  bin=${CARGO_TARGET_DIR:-$top/target}/release/examples/new_checks
}
keep() { "${@:2}" > "$1.part" && mv "$1.part" "$1"; }        # a file appears only when its run has ended
date -Is >> "$out/started"
case $check in
  1) export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
     [ -f "${RECORD:-}" ] || { echo "set RECORD to head_on_waves_far.h5"; exit 2; }
     sha256sum "$RECORD" > "$out/record.sha256"; program; keep "$out/waves.csv" "$bin" series "$RECORD" waves ;;
  2) export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
     program; [ -f "$out/laws.csv" ] || keep "$out/laws.csv" nice -n 19 "$bin" laws mpa1 h4 eng ms1 ;;
  8) export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
     program; pids=()
     for a in 0.01 0.1; do for rho in 1 2 4; do f=$out/a${a}_rho$rho.csv
       [ -f "$f" ] || { keep "$f" nice -n 19 "$bin" gauge $a $rho 1000 10 & pids+=($!); }
     done; done
     for p in ${pids[@]+"${pids[@]}"}; do wait "$p"; done ;;
  9) program; roemer=${ROEMER:-roemer}; "$roemer" --version > "$out/version"
     for name in a05_h010 a00_h010 a05_h0067; do
       [ -f "$out/$name.csv" ] && continue
       "$roemer" run "$here/runs/sgb_weak_$name.toml" --out "$out/runs"
       keep "$out/$name.csv" "$bin" series "$out/runs/sgb_weak_$name.h5" horizon
     done ;;
  *) echo "no such check here: $check"; exit 2 ;;
esac
date -Is >> "$out/ended"
python3 -I "$here/judge.py" "$check" "$folder" | tee "$out/verdict.txt"
