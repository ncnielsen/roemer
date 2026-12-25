#!/bin/bash
# run_noise.sh FOLDER [PROCESSES]: test (c) of PLAN.md, one thread each: the lines of noise_jobs.txt with the evolved and the metric's Gamma, without and with the
# algebraic constraints imposed. FOLDER/bin_tb: target/release/examples/ten_checks_testbeds. A run that is there already is not started again. Then, for each set:
#   python3 ../ten-checks/scripts/judge.py FOLDER/SET        (the lines of row 1 for z4c)
here=$(cd "$(dirname "$0")" && pwd); cd "$1" || exit 1
export RAYON_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
for set in evolved from_metric evolved_imposed from_metric_imposed; do mkdir -p $set; sed "s/^/$set /" "$here/noise_jobs.txt"; done |
  xargs -P "${2:-2}" -L 1 sh -c 'case $0 in from*) export RICCI=1;; esac; case $0 in *imposed) export IMPOSE=1;; esac
    f=$0/$(echo "$*" | tr " " _).csv; [ -f $f ] || { nice -n 19 ./bin_tb "$@" > $f.part 2> $f.err && mv $f.part $f; }'
