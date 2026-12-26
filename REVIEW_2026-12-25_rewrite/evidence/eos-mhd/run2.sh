#!/bin/bash
export RAYON_NUM_THREADS=1
while pgrep -f "probe-eos-mhd tests 0" > /dev/null; do sleep 3; done
for m in 1 2 3 4 5 6 7 8 9; do nice -n 10 timeout 600 <SCRATCH>/areas/eos-mhd/target/release/probe-eos-mhd tests $m > <SCRATCH>/areas/eos-mhd/out_tests$m.txt 2>&1; echo "exit $?" >> <SCRATCH>/areas/eos-mhd/out_tests$m.txt; done
