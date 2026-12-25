#!/bin/bash
# run.sh JOBFILE : each line = arguments of ten_checks_diagnosis; 3 at a time
cd "$ROOT"; export RAYON_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
xargs -P 3 -L 1 sh -c 'f=out/$(echo "$*" | tr " " _).csv; [ -f "$f" ] || { timeout 20000 nice -n 19 ./ten_checks_diagnosis "$@" > "$f.part" 2> "$f.err" && mv "$f.part" "$f" && rm -f "$f.err"; }' x < $1
