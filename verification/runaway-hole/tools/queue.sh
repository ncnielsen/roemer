#!/bin/bash
# Runs the lines "NAME|ENV" of ~/runs/runaway/jobs.txt, at most $1 (6) at once, 2 threads each, nice 19, 3 h at most; new lines may be added while it runs; the line STOP ends it.
B=~/runs/runaway; R=~/git/tensor-ic-runaway/verification/runaway-hole/runs; cd $B; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=2; k=0
while :; do
  k=$((k+1)); while [ "$(wc -l < jobs.txt)" -lt $k ]; do sleep 5; done
  J=$(sed -n ${k}p jobs.txt); [ "$J" = STOP ] && break; N=${J%%|*}; E=${J#*|}; [ "$E" = "$J" ] && E=
  while [ "$(jobs -rp | wc -l)" -ge ${1:-6} ]; do sleep 5; done
  ( rm -f diag/$N.txt; env ROEMER_DIAG=$B/diag/$N.txt ROEMER_DIAG_EVERY=0.5 $E timeout 10800 nice -n 19 ./roemer run $R/$N.toml --out $B/out/$N > logs/$N.log 2>&1; echo "$(date +%T) $N exit $?" >> status ) &
done; wait
