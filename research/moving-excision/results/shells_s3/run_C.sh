#!/bin/bash
# Step C of docs/decision_s3_e3.md on the 32-thread machine, processor only: the control E5, then shell and box (E6), by the marks of
# docs/plan_shells_s3_rest.md, with M/24 added to E6 by the Author before any of these runs. The smallest grid first; stops at the first result that settles the matter.
#   bash run_C.sh <repository, with this branch checked out> [threads per run, default 16] [threads for M/16, M/20 and M/24 of E6, which run alone; default the same]
# The program is built from commit d6fbf85e, whose code ran E3, in a working copy of its own beside the repository. Finished runs are skipped, an interrupted one starts over.
# Exit 0: all runs done, read the judge's last lines. 3: the control did not fail (rule H5). 4: E6 is not stable, or its kick does not fade. 1 or 2: something broke; no verdict.
set -euo pipefail
ROOT=$(cd "${1:?the repository}" && pwd); TH=${2:-16}; LONE=${3:-$TH}
CODE=d6fbf85e
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
E=$ROOT/research/moving-excision; R=$E/results/shells_s3/runs; W=$ROOT-s3-$CODE
[ -f "$E/tools/shell_s3_gate.py" ] || { echo "no tools/shell_s3_gate.py in $E: is the branch checked out?"; exit 1; }
[ -d "$W" ] || git -C "$ROOT" worktree add --detach "$W" "$CODE"
[ "$(git -C "$W" rev-parse HEAD)" = "$(git -C "$ROOT" rev-parse "$CODE^{commit}")" ] && [ -z "$(git -C "$W" status --porcelain --untracked-files=no)" ] || { echo "$W is not a clean copy of $CODE"; exit 1; }
(cd "$W" && RUSTFLAGS="-C target-cpu=native" cargo build --release -p moving-excision --example shells_gh)
B=$W/target/release/examples/shells_gh
say() { echo "== $(date '+%d %b %H:%M') $*"; }
run() { # test, cells per M, threads
  local f=$R/$1_w1_n$2.csv
  if grep -q "^# completed\|^# stopped" "$f" 2>/dev/null; then say "$1 M/$2 is there already"; return; fi
  say "$1 M/$2 starts, $3 threads"
  RAYON_NUM_THREADS=$3 nice -n 19 "$B" "$1" w1 "$2" 100 "$R"
}
gate() { # wanted answer, exit code and words if it is the other one, runs
  local want=$1 code=$2 words=$3 rc=0; shift 3
  python3 "$E/tools/shell_s3_gate.py" "$want" "${@/#/$R/}" || rc=$?
  [ $rc = 0 ] && return
  [ $rc = 1 ] && { say "STOP: $words"; exit "$code"; }
  say "STOP: a run is missing or unfinished; no verdict"; exit 2
}
both() { # two runs side by side
  run "$1" "$2" "$TH" & local a=$!
  run "$3" "$4" "$TH" & local b=$!
  local rc=0; wait $a || rc=1; wait $b || rc=1
  [ $rc = 0 ] || { say "STOP: a run broke; no verdict"; exit 1; }
}
both e5 16 e5 12
gate fails 3 "the control E5 does not fail on both grids. The tests cannot tell good from bad (rule H5). E6 is not started." e5_w1_n12.csv e5_w1_n16.csv
say "E5 fails on both grids, as it must"
both e6k 12 e6s 12
gate holds 4 "E6 misses a mark on M/12. Finer grids are not started." e6k_w1_n12.csv e6s_w1_n12.csv
run e6 16 "$LONE"
gate holds 4 "E6 is not stable on M/16. M/20 is not started." e6_w1_n16.csv
run e6 20 "$LONE"
gate holds 4 "E6 is not stable on M/20. M/24 is not started." e6_w1_n20.csv
run e6 24 "$LONE"
gate holds 4 "E6 is not stable on M/24." e6_w1_n24.csv
say "all runs done; the orders:"
python3 "$E/tools/shell_s3_judge.py" | sed -n '/^## e5/,$p'
