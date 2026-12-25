#!/bin/bash
# run_second.sh FOLDER [PROCESSES]: every line of jobs_second.txt once, with the algebraic constraints imposed, one thread each.
# FOLDER/bin_tb: target/release/examples/ten_checks_testbeds. A run that is there already is not started again. Then:
#   python3 ../ten-checks/scripts/judge.py FOLDER/out > judge_second.txt
here=$(cd "$(dirname "$0")" && pwd); cd "$1" || exit 1; mkdir -p out
export IMPOSE=1 RAYON_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
cut -d' ' -f2- "$here/jobs_second.txt" | xargs -P "${2:-4}" -L 1 sh -c 'f=out/$(echo "$0 $*" | tr " " _).csv; [ -f $f ] || { timeout 36000 nice -n 19 ./bin_tb "$0" "$@" > $f.part 2> $f.err && mv $f.part $f; }'
echo "ended $(date +%T)" > out/ALLDONE
