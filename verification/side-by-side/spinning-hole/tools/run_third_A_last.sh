#!/bin/bash
# The third run of A, put behind GR-Athena++ on the known binary (PLAN.md, section 13): waits for its ALL. Else as run_third_A.sh
cd /home/ncn/other-codes/spectre_gh || exit 1; N=12; W=work/runs; n=A_third; export CUDA_VISIBLE_DEVICES=
until grep -q "^ALL" ~/runs/side_by_side/orbit/status; do sleep 60; done
[ -e $W/STOP ] && { echo "STOPPED $(date '+%F %T')" >> $W/status; exit 0; }
for try in $(seq 10 49); do
  t=$(date +%s); nice -n 19 timeout 20h bash in.sh bash -c "cd /work/runs/$n; EvolveGhSingleBlackHole +p$N --input-file in.yaml > log 2>&1"; e=$?
  { [ $e = 0 ] || grep -q "Simulation time" $W/$n/log || [ $(( $(date +%s) - t )) -gt 60 ]; } && break
  mv $W/$n/log $W/$n/log.start$try
done
echo "$n last exit $e start $try $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status; echo "END_LAST $(date '+%F %T')" >> $W/status
