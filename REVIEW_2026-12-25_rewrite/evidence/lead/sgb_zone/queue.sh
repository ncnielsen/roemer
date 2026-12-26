#!/bin/bash
S=<SCRATCH>; cd $S/areas/lead/sgb_zone
until [ -f $S/areas/lead/outer_edge/bc_2.done ] || [ -f $S/areas/lead/outer_edge/bc_3.done ]; do sleep 10; done
for z in near far; do RAYON_NUM_THREADS=1 nice -n 8 $S/target_probe/release/roemer run zone_$z.toml > zone_$z.log 2>&1 & done; wait
