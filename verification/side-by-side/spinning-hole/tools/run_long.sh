#!/bin/bash
# B on to 1500M (../PLAN.md, section 14): run_long.sh IMAGE_FOLDER ORBIT_FOLDER THREADS. The 11-point grid after GR-Athena++'s coarse grid, whose next start waits for ORBIT_FOLDER/HOLD; the 9-point grid after its last one.
cd "$1" || exit 1; O=$2; N=$3; W=work/runs; export CUDA_VISIBLE_DEVICES=
one() { n=$1
  for try in $(seq 40); do   # started again only after the memory error of the first second, before anything is computed
    rm -f $W/$n/*.h5
    t=$(date +%s); nice -n 19 timeout 24h bash in.sh bash -c "cd /work/runs/$n; EvolveGhSingleBlackHole +p$N --input-file in.yaml > log 2>&1"; e=$?
    { [ $e = 0 ] || grep -q "Simulation time" $W/$n/log || [ $(( $(date +%s) - t )) -gt 60 ]; } && break
    mv $W/$n/log $W/$n/log.start$try
  done
  echo "$n exit $e start $try $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status; }
until grep -q "^coarse theirs exit" $O/status; do sleep 30; done
[ -e $W/STOP ] || one B_third_long
rm -f $O/HOLD
until grep -q "^ALL" $O/status; do sleep 60; done
[ -e $W/STOP ] || one B_fine_long
echo "END_LONG $(date '+%F %T')" >> $W/status
