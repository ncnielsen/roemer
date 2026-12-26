#!/bin/bash
cd "$(dirname "$0")"; R=$1
while pgrep -f "r1_cpu.toml" >/dev/null; do sleep 5; done
RAYON_NUM_THREADS=1 PROF_OUT=stars.prof LD_PRELOAD=./prof.so nice -n 12 $R run --out out_stars stars_cpu.toml > stars.log 2>&1
