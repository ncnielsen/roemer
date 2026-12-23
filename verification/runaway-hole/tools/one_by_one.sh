#!/bin/bash
# one_by_one.sh MAX NAME[=ENV]...: starts each run when fewer than MAX runs of this study are going; no list that can shift under it.
B=~/runs/runaway; R=~/git/tensor-ic-runaway/verification/runaway-hole/runs; M=$1; shift; cd $B; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=2
for J in "$@"; do N=${J%%=*}; E=${J#*=}; [ "$E" = "$J" ] && E=
  while [ "$(ps -eo args | grep -c '^[.]/roemer run .*runaway-hole/runs/')" -ge $M ]; do sleep 10; done
  rm -f diag/$N.txt; env ROEMER_DIAG=$B/diag/$N.txt ROEMER_DIAG_EVERY=0.5 $E setsid nohup timeout 21600 nice -n 19 ./roemer run $R/$N.toml --out $B/out/$N > logs/$N.log 2>&1 < /dev/null & sleep 5
done
