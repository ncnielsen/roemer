#!/bin/bash
# a test of the emulated card with the kernels as NVIDIA's compiler made them:  run.sh TEST-PROGRAM TEST [COUNTS]
cd <REPO>/gpu
export PATH=<SCRATCH>/areas/lead/ptx/bin:$PATH TMPDIR=<SCRATCH>/areas/lead/ptx/tmp2 NR_EMULATE_THREADS=1 RAYON_NUM_THREADS=1
[ -n "$3" ] && export PTX_COUNTS=$3
nice "$1" --exact "$2" --nocapture --test-threads 1
