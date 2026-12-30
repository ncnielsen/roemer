#!/bin/bash
# The other code's runs of ../PLAN.md, coarse first: run.sh IMAGE_FOLDER JOBS          IMAGE_FOLDER/in.sh runs a command inside the image (as for the spinning hole);
# IMAGE_FOLDER/work/gauge holds the folders that inputs.py made. JOBS runs at a time, each on one core. Nothing is deleted; a run with a log is not repeated.
cd "$1" || exit 1
export CUDA_VISIBLE_DEVICES= W=work/gauge
one() {
  n=$1; [ -e "$W/$n/log" ] && exit 0; [ -e $W/STOP ] && exit 0
  bash in.sh bash -c "cd /work/gauge/$n; EvolveGhNoBlackHole1D --input-file in.yaml --check-options > options.log 2>&1" || { echo "$n: a setting is not accepted" >> $W/status; exit 0; }
  t=$(date +%s); nice -n 19 timeout 6h bash in.sh bash -c "cd /work/gauge/$n; EvolveGhNoBlackHole1D +p1 --input-file in.yaml > log 2>&1"; e=$?
  echo "$n exit $e $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status
}
export -f one
for rho in 1 2 4; do for a in 0.1 0.01; do for p in 6 4; do echo "p${p}_a${a}_rho$rho"; done; done; done | xargs -P "$2" -I{} bash -c 'one {}'
