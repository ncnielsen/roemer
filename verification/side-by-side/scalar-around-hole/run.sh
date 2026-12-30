#!/bin/bash
# run.sh PROGRAM FOLDER NAME...     PROGRAM: Main_KerrBH4dST...ex; NAME: gate, a00_coarse, a05_coarse, a00_fine, a05_fine, a05_coarse_6th; RANKS (16), HOURS (12): the watchdog
# As root in a container, OpenMPI also wants OMPI_ALLOW_RUN_AS_ROOT=1 and OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1.
# Runs one after the other, each in its own folder, then reads the horizon. A run that was stopped goes on from its newest saved state.
# A run is stopped as broken down once the norm of its Hamiltonian constraint exceeds 0.01 (PLAN.md, section 11); it is then not taken up again.
set -euo pipefail
[ $# -ge 3 ] || { sed -n 2,5p "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); program=$(realpath "$1"); mkdir -p "$2"; cd "$2"; shift 2
export OMP_NUM_THREADS=1
broken() { awk '$1 !~ /^#/ && NF > 1 && ($2 ~ /nan|inf/ || $2 + 0 > 0.01) { b = 1 } END { exit !b }' "$1/data/diagnostic_norms.dat" 2>/dev/null; }
for n in "$@"; do
  mkdir -p "$n"; [ ! -e "$n/BROKEN" ] || { echo "$n broke down before; use a new folder"; exit 1; }
  more=(); saved=$(ls -t "$n"/hdf5/chk_*.3d.hdf5 2>/dev/null | sed -n 1p || true)
  [ -z "$saved" ] || more=("restart_file=$(basename "$saved")")
  cp "$here/runs/$n.txt" "$n/"; echo "$n start $(date '+%F %T')" >> status; code=0
  (cd "$n" && exec timeout "${HOURS:-12}h" mpirun -n "${RANKS:-16}" "$program" "$n.txt" "${more[@]}" >> run.log 2>&1) & w=$!
  while kill -0 $w 2>/dev/null; do
    sleep "${POLL:-20}"
    if broken "$n"; then touch "$n/BROKEN"; kill $w 2>/dev/null || true; break; fi
  done
  wait $w || code=$?
  if broken "$n"; then touch "$n/BROKEN"; echo "$n BROKE DOWN, constraint above 0.01, $(date '+%F %T')" >> status; exit 1; fi
  echo "$n exit $code $(date '+%F %T')" >> status; [ $code = 0 ] || exit $code
  python3 "$here/tools/read_run.py" "$n" "$n.csv"
done
[ "$*" != gate ] || python3 "$here/tools/judge.py" gate .
