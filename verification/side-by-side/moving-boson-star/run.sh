#!/bin/bash
# run.sh CACTUS PYTHON FOLDER gate|low|medium|high|usual     CACTUS: the program; PYTHON: one with numpy, scipy and h5py; THREADS (16)
# One process, since the reader wants whole boxes. HOURS: the watchdog, three times the estimate of PLAN.md, section 7. A stopped run goes on from its saved state.
set -euo pipefail
[ $# = 4 ] || { sed -n 2,3p "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); cactus=$(realpath "$1"); py=$2; mkdir -p "$3"; cd "$3"
export OMP_NUM_THREADS=${THREADS:-16}
one() { # NAME GRID KIND HOURS
  cp "$here/runs/$1.par" .; [ "$2" = - ] || { [ -f "given_$2.h5" ] || { cp "$here/runs/write_$2.par" .; "$cactus" "write_$2.par" > "write_$2.log" 2>&1; "$py" "$here/tools/fill.py" "$3" "write_$2" "part_$2.h5"; mv "part_$2.h5" "given_$2.h5"; }; }
  echo "$1 start $(date '+%F %T')" >> status; code=0; timeout "$4h" "$cactus" "$1.par" >> "$1.log" 2>&1 || code=$?
  echo "$1 exit $code $(date '+%F %T')" >> status; "$py" "$here/tools/read_run.py" "$1" "$1.csv"
}
case $4 in
  gate) one trial low moving 1; one rest rest rest 1; "$py" "$here/tools/judge.py" gate . ;;
  low) one low low moving 7 ;; medium) one medium medium moving 17 ;; high) one high high moving 36 ;; usual) one usual low moving 7 ;;
  *) echo "which run?"; exit 2 ;;
esac
