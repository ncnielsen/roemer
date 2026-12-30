#!/bin/bash
# The other code's runs of ../PLAN.md, coarse first: run.sh IMAGE_FOLDER THREADS         IMAGE_FOLDER holds in.sh (runs a command inside the image) and work/moving/<run>/in.yaml
# Nothing is deleted; a run with a log is not repeated. A file work/moving/STOP ends the list after the run in hand.
cd "$1" || exit 1; N=$2; W=work/moving; export CUDA_VISIBLE_DEVICES=
for g in coarse fine; do for q in damped harmonic; do for v in rest v1 v05 v02; do n=${q}_${v}_$g
  [ -e $W/STOP ] && { echo "STOPPED $(date '+%F %T')" >> $W/status; exit 0; }
  [ -e "$W/$n/log" ] && continue
  bash in.sh bash -c "cd /work/moving/$n; EvolveGhSingleBlackHole --input-file in.yaml --check-options > options.log 2>&1" || { echo "$n: a setting is not accepted, see options.log" >> $W/status; exit 1; }
  for try in 1 2 3 4 5 6; do   # as for the spinning hole: the program sometimes stops with a memory error in the first second; only then it is started again
    t=$(date +%s); nice -n 19 timeout 6h bash in.sh bash -c "cd /work/moving/$n; EvolveGhSingleBlackHole +p$N --input-file in.yaml > log 2>&1"; e=$?
    { [ $e = 0 ] || grep -q "Simulation time" "$W/$n/log" || [ $(( $(date +%s) - t )) -gt 60 ]; } && break
    mv "$W/$n/log" "$W/$n/log.start$try"
  done
  echo "$n exit $e start $try $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status
done; done; done; echo "ALL $(date '+%F %T')" >> $W/status
