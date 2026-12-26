#!/bin/bash
# after a build: the three short probes
export RAYON_NUM_THREADS=1
P=<SCRATCH>/areas/eos-mhd/target/release/probe-eos-mhd
nice -n 10 timeout 170 $P outer > <SCRATCH>/areas/eos-mhd/out_outer.txt 2>&1; echo "outer exit $?" >> <SCRATCH>/areas/eos-mhd/out_outer.txt
nice -n 10 timeout 100 $P table <SCRATCH>/areas/eos-mhd/tables > <SCRATCH>/areas/eos-mhd/out_table.txt 2>&1; echo "table exit $?" >> <SCRATCH>/areas/eos-mhd/out_table.txt
nice -n 10 timeout 100 $P nan > <SCRATCH>/areas/eos-mhd/out_nan.txt 2>&1; echo "nan exit $?" >> <SCRATCH>/areas/eos-mhd/out_nan.txt
