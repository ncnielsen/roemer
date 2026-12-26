#!/bin/bash
# The third run of A again, after run_third.sh (process $1): its six starts of 22:09 all stopped with the memory error in the first second. Up to 40 starts, else as run_third.sh
cd /home/ncn/other-codes/spectre_gh || exit 1; N=12; W=work/runs; n=A_third; export CUDA_VISIBLE_DEVICES=
while [ "$(ps -o args= -p $1)" = "bash run_third.sh /home/ncn/other-codes/spectre_gh 12" ]; do sleep 20; done
[ -e $W/STOP ] && { echo "STOPPED $(date '+%F %T')" >> $W/status; exit 0; }
for try in $(seq 7 46); do
  t=$(date +%s); nice -n 19 timeout 20h bash in.sh bash -c "cd /work/runs/$n; EvolveGhSingleBlackHole +p$N --input-file in.yaml > log 2>&1"; e=$?
  { [ $e = 0 ] || grep -q "Simulation time" $W/$n/log || [ $(( $(date +%s) - t )) -gt 60 ]; } && break
  mv $W/$n/log $W/$n/log.start$try
done
echo "$n again exit $e start $try $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status; echo "END_THIRD $(date '+%F %T')" >> $W/status
