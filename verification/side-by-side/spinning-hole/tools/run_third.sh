#!/bin/bash
# The two third runs of ../PLAN.md, section 12: run_third.sh IMAGE_FOLDER THREADS. IMAGE_FOLDER holds in.sh (runs a command inside SpECTRE's image) and work/runs/<run>/in.yaml
cd "$1" || exit 1; N=$2; W=work/runs; export CUDA_VISIBLE_DEVICES=
for g in third; do for r in A B; do n=${r}_$g
  [ -e $W/STOP ] && { echo "STOPPED $(date '+%F %T')" >> $W/status; exit 0; }
  for try in 1 2 3 4 5 6; do   # the program sometimes stops with a memory error in the first second, before anything is computed; only then it is started again
    t=$(date +%s); nice -n 19 timeout 20h bash in.sh bash -c "cd /work/runs/$n; EvolveGhSingleBlackHole +p$N --input-file in.yaml > log 2>&1"; e=$?
    { [ $e = 0 ] || grep -q "Simulation time" $W/$n/log || [ $(( $(date +%s) - t )) -gt 60 ]; } && break
    mv $W/$n/log $W/$n/log.start$try
  done
  echo "$n exit $e start $try $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status
done; done; echo "ALL_THIRD $(date '+%F %T')" >> $W/status
