#!/bin/bash
export RAYON_NUM_THREADS=1
T="nice -n 10 timeout 420 <SCRATCH>/areas/eos-mhd/bin_tests tests"
for m in 2 4 9; do $T $m alfven field_loop blob > <SCRATCH>/areas/eos-mhd/t$m.txt 2>&1; done
$T 9 brio > <SCRATCH>/areas/eos-mhd/t9b.txt 2>&1
for m in 3 5 6 7 8; do $T $m field_loop blob zero_field d_ye_with > <SCRATCH>/areas/eos-mhd/t${m}flat.txt 2>&1; done
echo done > <SCRATCH>/areas/eos-mhd/lane2.done
