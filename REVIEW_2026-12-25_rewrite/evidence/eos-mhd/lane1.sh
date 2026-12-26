#!/bin/bash
export RAYON_NUM_THREADS=1
T="nice -n 10 timeout 420 <SCRATCH>/areas/eos-mhd/bin_tests tests"
$T 0 a_magnetised_star_from d_ye_with the_magnetic_prol a_magnetised_hot m1_exchange leakage a_failed the_magnetised_recovery_after > <SCRATCH>/areas/eos-mhd/t0b.txt 2>&1
for m in 3 5 6 7 8; do $T $m a_magnetised_tov a_magnetised_star_from a_failed > <SCRATCH>/areas/eos-mhd/t$m.txt 2>&1; done
echo done > <SCRATCH>/areas/eos-mhd/lane1.done
