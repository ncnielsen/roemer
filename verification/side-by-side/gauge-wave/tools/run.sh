#!/bin/bash
# Both codes, both amplitudes, three spacings: run.sh FOLDER (empty). ROEMER = our program, OTHER = the other code's start script.
set -u
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1" && cd "$1" || exit 1
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= THREADS=${THREADS:-2} RAYON_NUM_THREADS=${THREADS:-2}
for rho in 1 2 4; do
  for c in "0.01 100" "0.1 60"; do
    set -- $c
    w=w_$1_$rho
    [ -e "$w.done" ] && continue
    python3 "$here/inputs.py" "$1" $rho "$2" > "$w.par"
    timeout 12h "$OTHER" "$w.par" > "$w.log" 2>&1; a=$?
    nice -n 19 timeout 12h "$ROEMER" testbed "gauge-wave-$1" --rho $rho --t-end "$2" --every 1 --ko 0.02 --kappa1 0.02 --gauge puncture-ch --scheme z4c --out ours > "ours_$1_$rho.log" 2>&1; b=$?
    echo "$w theirs exit $a ours exit $b $(date '+%F %T')" >> status
    [ $a$b = 00 ] && touch "$w.done"
  done
done
