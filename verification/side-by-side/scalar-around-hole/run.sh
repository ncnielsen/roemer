#!/bin/bash
# run.sh PROGRAM FOLDER NAME...     PROGRAM: Main_KerrBH4dST...ex; NAME: gate, a00_coarse, a05_coarse, a00_fine, a05_fine, a05_coarse_6th; RANKS (16), HOURS (12): the watchdog
# As root in a container, OpenMPI also wants OMPI_ALLOW_RUN_AS_ROOT=1 and OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1.
# Runs one after the other, each in its own folder, then reads the horizon. A run that was stopped goes on from its newest saved state.
set -euo pipefail
[ $# -ge 3 ] || { sed -n 2,4p "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); program=$(realpath "$1"); mkdir -p "$2"; cd "$2"; shift 2
export OMP_NUM_THREADS=1
for n in "$@"; do
  mkdir -p "$n"; more=(); saved=$(ls -t "$n"/hdf5/chk_*.3d.hdf5 2>/dev/null | sed -n 1p || true)
  [ -z "$saved" ] || more=("restart_file=$(basename "$saved")")
  cp "$here/runs/$n.txt" "$n/"; echo "$n start $(date '+%F %T')" >> status; code=0
  (cd "$n" && timeout "${HOURS:-12}h" mpirun -n "${RANKS:-16}" "$program" "$n.txt" "${more[@]}" >> run.log 2>&1) || code=$?
  echo "$n exit $code $(date '+%F %T')" >> status; [ $code = 0 ] || exit $code
  python3 "$here/tools/read_run.py" "$n" "$n.csv"
done
[ "$*" != gate ] || python3 "$here/tools/judge.py" gate .
