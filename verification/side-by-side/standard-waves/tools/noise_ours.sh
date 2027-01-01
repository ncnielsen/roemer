#!/bin/bash
# Roemer's runs of ../PLAN.md, section 12: noise_ours.sh PROGRAM OUT
P=$1 O=$2; mkdir -p "$O"
for s in 1 2 3; do for r in 1 2; do for i in off on; do
  e=(env NOISE_ADM=$s); [ $i = on ] && e+=(IMPOSE=1)
  echo "RAYON_NUM_THREADS=1 ${e[*]} $P robust-stability $r ccz4 0 0 0.5 1000 specified 1 > $O/long_${r}_${s}_$i.csv"
  echo "RAYON_NUM_THREADS=1 ${e[*]} $P robust-stability $r ccz4 0 0 0.1 10 specified 0.1 > $O/short_${r}_${s}_$i.csv"
done; done; done | xargs -P "${JOBS:-4}" -I{} sh -c '{}'
