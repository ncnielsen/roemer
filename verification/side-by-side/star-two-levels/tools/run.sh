#!/bin/bash
# The runs of ../PLAN.md, coarse first: run.sh FOLDER THREADS (processor only, lowest priority)
cd "$1" || exit 1; N=$2; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= OMP_NUM_THREADS=$N
A=${ATHENA:-$HOME/other-codes/build_cx/bin/athena}
for h in 1 0.75 0.5 0.375; do for k in mc wenoz own; do r=${k}_$h
  (cd $r && nice -n 19 timeout 6h "$A" -i t.inp mesh/num_threads=$N > log 2>&1); echo "$r exit $? $(date '+%F %T')" >> status
done; done; echo "ALL $(date '+%F %T')" >> status
