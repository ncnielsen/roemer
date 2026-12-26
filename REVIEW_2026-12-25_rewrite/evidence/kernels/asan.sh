#!/bin/bash
# asan.sh <log> <program> [args]: the emulated kernels built with -fsanitize=address,undefined
log=$1; shift
export TMPDIR=<SCRATCH>/areas/kernels/tmp_asan NR_EMULATE_THREADS=1 RAYON_NUM_THREADS=2 NR_EMULATE_FLAGS="-fsanitize=address,undefined -fsanitize-recover=address -g1"
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=0:symbolize=1:print_legend=0 UBSAN_OPTIONS=print_stacktrace=0
LD_PRELOAD=/usr/lib/x86_64-linux-gnu/libasan.so.8 nice "$@" > $log 2>&1
