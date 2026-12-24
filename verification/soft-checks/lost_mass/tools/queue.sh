#!/bin/bash
# waits for 13:00 or for the end of the release suites, then runs queue.txt one thread per run, at most 4 at a time
cd ~/runs/lostmass; mkdir -p out logs
export RAYON_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
suites() { ps -eo args | grep -E "(^|/| )(suite\.sh|before_merge_015\.sh)( |$)" | grep -qv grep; }
while [ "$(date +%s)" -lt "$(date -d '2026-12-24 13:00' +%s)" ] && suites; do sleep 60; done
echo "start $(date)" >> queue.log
RF=~/git/tensor-ic-lostmass/verification/soft-checks/lost_mass/runs
while read -r name args; do
  [ -z "$name" ] && continue
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do sleep 10; done
  case $name in
    t-*) nice -n 19 timeout 12h ./lost_mass out/$name ck=60 t=100 $args > logs/$name.log 2>&1 & ;;
    *) nice -n 19 timeout 12h ./roemer run --out out $RF/$name.toml > logs/$name.log 2>&1 & ;;
  esac
  echo "$(date +%T) $name pid $! $args" >> queue.log
done < ${1:-queue.txt}
wait; echo "end $(date)" >> queue.log
