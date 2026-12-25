#!/bin/bash
# run.sh CHECK FOLDER: the runs of one check of PLAN.md (5 or 6), then its judge. FOLDER lies outside the repository.
# Refuses if the plan, the judge, the run files or the solver differ from the last commit: criteria first (decision D81).
# Both need the graphics card.
# A run whose result is there is not repeated. ROEMER=/path/to/roemer: the released program for check 6.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd)
[ $# = 2 ] || { echo "usage: run.sh 5|6 FOLDER"; exit 2; }
check=$1; mkdir -p "$2/check$1"; folder=$(cd "$2" && pwd); out=$folder/check$check
case $folder/ in "$top"/*) echo "the folder must lie outside the repository"; exit 2;; esac
exec 9> "$out/lock"; flock -n 9 || { echo "check $check is already running in $folder"; exit 2; }
changed=$(git -C "$top" status --porcelain -- verification/new-checks-0.16c solver gpu Cargo.toml Cargo.lock)
[ -z "$changed" ] || { echo "not committed, so nothing is run:"; echo "$changed"; exit 2; }
state=$(git -C "$top" rev-parse HEAD:verification/new-checks-0.16c HEAD:solver HEAD:gpu HEAD:Cargo.lock | tr '\n' ' ')
if [ -f "$out/state" ]; then [ "$(cat "$out/state")" = "$state" ] || { echo "$out belongs to another state of the code or the criteria"; exit 2; }
else echo "$state" > "$out/state"; git -C "$top" log -1 --format='%H %cI' > "$out/commit"; fi
program() {                                    # program PACKAGE EXAMPLE: builds an example
  (cd "$top" && nice -n 19 cargo build --release -j 4 -p "$1" --example "$2" >&2)
  bin=${CARGO_TARGET_DIR:-$top/target}/release/examples/$2
}
keep() { "${@:2}" > "$1.part" && mv "$1.part" "$1"; }        # a file appears only when its run has ended
date -Is >> "$out/started"
case $check in
  5) program numerical-relativity-gpu new_checks_spin
     for run in "low 41 0.2" "medium 61 0.13333333333333333" "high 81 0.1"; do read -r name points spacing <<< "$run"
       [ -f "$out/$name.csv" ] || keep "$out/$name.csv" "$bin" spin "$points" "$spacing" 1000 10
     done ;;
  6) program numerical-relativity-gpu new_checks_spin; roemer=${ROEMER:-roemer}; "$roemer" --version > "$out/version"
     keep "$out/star.csv" "$bin" star 0.05
     for name in low medium high; do
       [ -f "$out/$name.csv" ] && continue
       # a run that breaks down is a result (criterion 6a); any other failure is not, and ends this script
       "$roemer" run "$here/runs/moving_star_$name.toml" --out "$out/runs" 2>&1 | tee "$out/$name.log" || grep -qi -E "non-finite|not finite" "$out/$name.log"
       keep "$out/$name.csv" "$bin" moving "$out/runs/moving_star_$name.h5"
     done ;;
  *) echo "no such check here: $check"; exit 2 ;;
esac
date -Is >> "$out/ended"
python3 -I "$here/judge.py" "$check" "$folder" | tee "$out/verdict.txt"
