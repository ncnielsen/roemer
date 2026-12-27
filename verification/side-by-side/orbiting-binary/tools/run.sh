#!/bin/bash
# GR-Athena++ on the known orbiting binary, coarse then medium (side-by-side/orbiting-binary/PLAN.md); waits for the third runs of the spinning hole. A file HOLD here stops the next start.
R=~/runs/side_by_side/orbit; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= OMP_NUM_THREADS=16
until grep -q "^END_THIRD\|^STOPPED" ~/other-codes/spectre_gh/work/runs/status; do sleep 60; done
for n in coarse medium; do
  while [ -e $R/HOLD ]; do sleep 60; done
  cd $R/$n; echo "$n start $(date '+%F %T')" >> $R/status
  nice -n 19 timeout 60h ~/other-codes/build_punct/bin/athena -i t.inp > theirs.log 2>&1; echo "$n theirs exit $? $(date '+%F %T')" >> $R/status
done; echo "ALL $(date '+%F %T')" >> $R/status
