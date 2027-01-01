#!/bin/bash
# The judged runs of docs/plan_shells_s3_motion.md on the 32-thread machine, processor only. They wait for the Author's decision on W2 (note 1 of the plan).
#   bash run_motion.sh <repository, with this branch checked out> [threads, default all] [minutes between saved states, default 30]
# Coarse first, by the plan's stopping rules. The program is built from commit CODE in a working copy of its own beside the repository. Finished runs are
# skipped; after an interruption the same command goes on from the last saved state (runs/*.state, up to 1.5 GB each, removed when a run ends).
# Exit 0: all runs that the rules allow are done; the judge's answers are in the last lines. 3: a control does not fail (rule G4). 4: stopped by G3. 1 or 2: something broke.
set -euo pipefail
ROOT=$(cd "${1:?the repository}" && pwd); TH=${2:-$(nproc)}; MIN=${3:-30}
CODE=06960da0
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
E=$ROOT/research/moving-excision; R=$E/results/shells_s3_motion/runs; W=$ROOT-s3m-$CODE; J=$E/tools/shell_s3_motion_judge.py
[ -f "$J" ] || { echo "no $J: is the branch checked out?"; exit 1; }
[ -d "$W" ] || git -C "$ROOT" worktree add --detach "$W" "$CODE"
[ "$(git -C "$W" rev-parse HEAD)" = "$(git -C "$ROOT" rev-parse "$CODE^{commit}")" ] && [ -z "$(git -C "$W" status --porcelain --untracked-files=no)" ] || { echo "$W is not a clean copy of $CODE"; exit 1; }
(cd "$W" && RUSTFLAGS="-C target-cpu=native" CARGO_TARGET_DIR="$W/target" cargo build --release -p moving-excision --example shells_gh_motion)
B=$W/target/release/examples/shells_gh_motion
mkdir -p "$R"
say() { echo "== $(date '+%d %b %H:%M') $*"; }
run() { # test, speed, cells per M, end, [threads]
  say "$1 v = $2 M/$3 to $4M"
  RAYON_NUM_THREADS=${5:-$TH} nice -n 19 "$B" "$1" w2 "$2" "$3" "$4" "$R" "$MIN" || { say "STOP: the run broke; no verdict"; exit 1; }
}
four() { # several small runs side by side, each "test speed n end"
  local p=(); for x in "$@"; do run $x $(( TH > 4 ? TH / 4 : 1 )) & p+=($!); done
  for i in "${p[@]}"; do wait "$i" || exit 1; done
}
gate() { # rule, speed, n: 0 yes, 1 no
  local rc=0; python3 "$J" "$R" gate "$@" || rc=$?
  [ $rc -le 1 ] || { say "STOP: a run is missing or unfinished; no verdict"; exit 2; }
  return $rc
}

say "W2 at rest"
four "f2 0 12 100" "f2 0 16 100"
for n in 12 16; do gate f2 0 $n || { say "STOP: W2 is not stable at rest, shell alone"; exit 4; }; done
for n in 12 16; do run f5 0 $n 100; gate f5 0 $n || { say "STOP: W2 is not stable at rest, shell and box"; exit 4; }; done

say "F2 and the controls a and b"
four "f2 0.1 12 100" "f2 0.3 12 100" "f2 0.5 12 100" "f3a 0.5 12 100"
four "f2 0.1 16 100" "f2 0.3 16 100" "f2 0.5 16 100" "f3a 0.5 16 100"
four "f3b 0.5 12 100" "f3b 0.5 16 100"
four "f2 0.1 24 100" "f2 0.3 24 100" "f2 0.5 24 100"
speeds=
for v in 0.1 0.3 0.5; do
  bad=0; for n in 12 16 24; do gate f2 $v $n || bad=$((bad + 1)); done
  [ $bad -lt 2 ] || { say "rule G3: $v and higher are not run with the box"; break; }
  speeds="$speeds $v"
done
[ -n "$speeds" ] || { say "STOP: F2 is unstable at 0.1"; exit 4; }
gate f3a 0.5 16 || { say "STOP (rule G4): control a does not fail"; exit 3; }
for n in 12 16; do gate f3b 0.5 $n || { say "STOP (rule G4): control b does not fail on M/$n"; exit 3; }; done

h=1 # F4 goes on
for n in 12 16 24; do
  if [ $h = 1 ]; then run f4 0.1 $n 50; gate f4 0.1 $n || { h=0; say "rule G5: F4 misses a criterion on M/$n; finer grids are not run"; }; fi
  next=
  for v in $speeds; do
    t=f5; [ "$v$n" = 0.512 ] && t=f5k
    run $t $v $n 100
    if gate f5 $v $n; then next="$next $v"; else say "rule G5: C1's second point is missed at $v on M/$n; finer grids are not run"; fi
    [ $t = f5 ] || gate kick $v $n || say "the extra criterion, the kick, is missed"
  done
  speeds=$next
  if [ $n = 16 ] && [[ "$speeds" == *0.5* ]]; then
    for k in 12 16; do run f3c 0.5 $k 50; done
    gate f3c 0.5 16 || { say "STOP (rule G4): control c does not fail"; exit 3; }
  fi
done
say "the answers:"
python3 "$J" "$R"
ANSWER=$(python3 "$J" "$R" | sed -n "/^## Orders, F5.*v = 0.5/,/^$/p")
if [[ "$speeds" == *0.5* && "$ANSWER" == *"at least 3: MET"* ]]; then
  run f6 0.5 12 100; gate f6 0.5 12 || say "F6 misses its criterion"
fi
say "done"
