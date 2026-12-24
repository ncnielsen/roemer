#!/bin/bash
# run.sh FOLDER [PROCESSES]: every run of jobs.txt once, on the processor only, one thread each (PLAN.md). FOLDER lies outside the repository.
# Safe to repeat: a run that has ended is not started again, one that was stopped starts afresh; two calls at the same time are refused.
# It refuses if the plan, the judge, the list of runs or the solver differs from the last commit: the marks must be committed before the runs (decision D81).
# Then: python3 judge.py FOLDER
set -e
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd); n=${2:-4}
[ -n "$1" ] || { echo "usage: run.sh FOLDER [PROCESSES]"; exit 1; }
mkdir -p "$1"; cd "$1"; folder=$(pwd)
exec 9> lock; flock -n 9 || { echo "another run.sh works in $folder"; exit 1; }
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
files="verification/new-checks-0.15/PLAN.md verification/new-checks-0.15/judge.py verification/new-checks-0.15/jobs.txt verification/new-checks-0.15/run.sh"
changed=$(git -C "$top" status --porcelain -- $files verification/ten-checks/scripts/diagnosis/lapse_reference.py solver Cargo.toml Cargo.lock)
[ -z "$changed" ] || { echo "not committed, so nothing is run:"; echo "$changed"; exit 1; }
# the code and the marks that a judged folder belongs to
state=$(for p in solver Cargo.lock $files verification/ten-checks/scripts/diagnosis/lapse_reference.py; do git -C "$top" rev-parse "HEAD:$p"; done | tr '\n' ' ')
if [ -f state ]; then
  [ "$(cat state)" = "$state" ] || { echo "$folder holds runs of another state of the code or the marks ($(cat commit)); use a new folder"; exit 1; }
else
  (cd "$top" && nice -n 19 cargo build --release -j "$n" -p numerical-relativity --example ten_checks_testbeds --example ten_checks_diagnosis)
  bin=${CARGO_TARGET_DIR:-$top/target}/release/examples
  cp "$bin/ten_checks_testbeds" tb; cp "$bin/ten_checks_diagnosis" dg; sha256sum tb dg > programs.sha256
  git -C "$top" log -1 --format='%H %cI' > commit; date -Is > started; echo "$state" > state
fi
sha256sum -c --quiet programs.sha256
export REF="$top/verification/ten-checks/scripts/diagnosis/lapse_reference.py"
xargs -P "$n" -L 1 bash -c '
  set=$0; program=$1; settings=$2; shift 2; mkdir -p "$set"; args="$*"
  [ "$program" = ref ] && f=$set/ref_${args// /_}.csv || f=$set/${args// /_}.csv
  [ -f "$f" ] && exit 0
  [ "$settings" = - ] || export ${settings//,/ }
  if [ "$program" = ref ]; then run=(python3 "$REF"); else run=("./$program"); fi
  if nice -n 19 "${run[@]}" "$@" > "$f.part" 2> "$f.err"; then mv "$f.part" "$f"; [ -s "$f.err" ] || rm "$f.err"; else echo "stopped: $f"; exit 1; fi' < "$here/jobs.txt" 9>&-
date -Is > ended; echo "all runs of jobs.txt have ended: python3 $here/judge.py $folder"
