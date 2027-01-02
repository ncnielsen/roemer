#!/bin/bash
# run_hole.sh COMMIT FOLDER CORES: part D of PLAN.md, the spinning hole, on the processor. Long: call it in the background.
#   COMMIT  the state of the repository that is built, once, in a worktree of its own (FOLDER/source)
#   FOLDER  outside the repository. FOLDER/edge/check5/{low,medium,high}.csv: the new edge. FOLDER/control/check5/low.csv: control D0
#   CORES   as for taskset, e.g. 0-11; each core one thread
# The plan's stopping rule: first the 45-point grid with the new edge and the control beside it, half the threads each. Only if the coarse
# grid meets 5a and 5b the 67-point and then the 89-point grid follow, with all threads.
# Called again it goes on: a finished run is not repeated, an interrupted one starts from its saved state.
# One line per run and event in FOLDER/status. Ends with 0 if the check passed, 1 if it failed, 2 if there is no verdict.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd)
[ $# = 3 ] || { echo "usage: run_hole.sh COMMIT FOLDER CORES"; exit 2; }
commit=$(git -C "$top" rev-parse --verify "$1^{commit}"); mkdir -p "$2"; folder=$(cd "$2" && pwd)
case $folder/ in "$top"/*) echo "the folder must lie outside the repository"; exit 2;; esac
exec 9> "$folder/lock"; flock -n 9 || { echo "already running in $folder"; exit 2; }
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
say() { echo "$(date '+%F %H:%M:%S') $*" | tee -a "$folder/status"; }

python3 -I -c 'import numpy' || { echo "the judge needs Python with numpy"; exit 2; }
cores=()                                       # the list of cores, one by one
for part in ${3//,/ }; do
  [[ $part =~ ^[0-9]+(-[0-9]+)?$ ]] || { echo "CORES: a list like 0-11 or 0,2,4-7"; exit 2; }
  mapfile -t -O ${#cores[@]} cores < <(seq "${part%-*}" "${part#*-}")
done
half=$(( ${#cores[@]} / 2 )); [ $half -ge 1 ] || { echo "CORES: at least two"; exit 2; }
list() { local IFS=,; echo "$*"; }
all=$(list "${cores[@]}"); one=$(list "${cores[@]:0:half}"); two=$(list "${cores[@]:half}")

if [ -f "$folder/commit" ]; then
  [ "$(cat "$folder/commit")" = "$commit" ] || { echo "$folder belongs to $(cat "$folder/commit")"; exit 2; }
else echo "$commit" > "$folder/commit"; fi
source=$folder/source; program=$folder/harmonic_edge_spin
if [ ! -x "$program" ]; then
  [ -d "$source" ] || git -C "$top" worktree add --detach "$source" "$commit"
  say "building $commit"
  (cd "$source/solver" && CARGO_TARGET_DIR=$folder/target taskset -c "$all" nice -n 19 cargo build --release -j ${#cores[@]} --example harmonic_edge_spin) > "$folder/build.log" 2>&1 \
    || { say "the build failed: $folder/build.log"; exit 2; }
  cp "$folder/target/release/examples/harmonic_edge_spin" "$program.new"; mv "$program.new" "$program"
fi
judge=$source/verification/new-checks-0.16c/judge.py

run() {                                        # run NAME CORES FILE POINTS SPACING EDGE
  local name=$1 on=$2 out=$3; shift 3
  [ -f "$out" ] && { say "$name: finished before"; return 0; }
  mkdir -p "$(dirname "$out")"; say "$name: begins or goes on, cores $on"
  RAYON_NUM_THREADS=$(tr ',' '\n' <<< "$on" | wc -l) taskset -c "$on" nice -n 19 "$program" "$1" "$2" 1000 10 "$3" 0.10 "$out" >> "${out%.csv}.log" 2>&1 &
  # a signal to this script reaches the program; its last saved state stays
  local pid=$!; trap "kill $pid 2> /dev/null; say '$name: stopped'; exit 2" INT TERM
  if wait $pid; then say "$name: ended, $(tail -n 1 "$out" | cut -c 1-120)"
  else say "$name: no result, see ${out%.csv}.log"; return 2; fi
}

new=$folder/edge/check5
run "45 points, new edge" "$one" "$new/low.csv" 45 0.2 constraint_preserving & a=$!
run "45 points, control D0" "$two" "$folder/control/check5/low.csv" 45 0.2 fixed & b=$!
trap 'kill $a $b 2> /dev/null; wait; exit 2' INT TERM
ok=0; wait $a || ok=2; wait $b || ok=2; [ $ok = 0 ] || exit 2

# 5a and 5b for one grid, with the judge's own functions: 0 met, 1 missed
word() {
  python3 -I - "$judge" "$1" "$2" <<'PY'
import importlib.util
import sys

spec = importlib.util.spec_from_file_location("judge", sys.argv[1])
judge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(judge)
d, stopped = judge.table(sys.argv[2])
met = judge.complete(d, stopped, 1000, ("constraint", "metric_error"))
print(f"{sys.argv[3]}: 5a", "met" if met else f"MISSED, ends at {d['t'][-1]:.0f}M", end="")
if met:
    growth = judge.mean(d, "constraint", judge.LATE) / judge.mean(d, "constraint", judge.EARLY) - 1
    met = growth <= 0.01
    print(f", 5b {'met' if met else 'MISSED'}: the constraint error changes by {100 * growth:+.2f} %", end="")
print()
sys.exit(0 if met else 1)
PY
}
say "$(word "$folder/control/check5/low.csv" "control D0 (not judged)" || true)"
code=0; line=$(word "$new/low.csv" "coarse grid") || code=$?
say "$line"
[ $code -le 1 ] && [ -n "$line" ] || { say "no verdict on the coarse grid"; exit 2; }
if [ $code = 1 ]; then say "the check has failed; by the plan the other two grids are not run"; exit 1; fi

run "67 points, new edge" "$all" "$new/medium.csv" 67 0.13333333333333333 constraint_preserving
run "89 points, new edge" "$all" "$new/high.csv" 89 0.1 constraint_preserving
code=0; python3 -I "$judge" 5 "$folder/edge" > "$folder/verdict.txt" || code=$?
cat "$folder/verdict.txt"; say "$(tail -n 1 "$folder/verdict.txt")"
exit $code
