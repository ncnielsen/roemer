#!/bin/bash
export RAYON_NUM_THREADS=1
T="nice -n 10 timeout 300 <SCRATCH>/areas/eos-mhd/bin_tests tests"
for m in 7 8 5 6; do $T $m a_magnetised_tov a_failed > <SCRATCH>/areas/eos-mhd/t$m.txt 2>&1; done
$T 0 a_failed the_magnetised_recovery_after m1_exchange leakage > <SCRATCH>/areas/eos-mhd/t0c.txt 2>&1
echo done > <SCRATCH>/areas/eos-mhd/lane1.done
