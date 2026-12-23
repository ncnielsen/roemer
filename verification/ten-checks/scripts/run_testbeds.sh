#!/bin/bash
# FULL TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [EVERY]
# needs ./bin_tb = target/release/examples/ten_checks_testbeds, ./jobs.txt = testbed_jobs.txt, ./out
cd "${1:-.}" || exit 1; mkdir -p out; export RAYON_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
xargs -P 4 -L 1 sh -c 'f=out/$(echo "$*" | tr " " _); [ "$0" = 1 ] && { export FULL=1; f=${f}_full; }; f=$f.csv; [ -f $f ] || { timeout 36000 nice -n 19 ./bin_tb "$@" > $f.part 2> $f.err && mv $f.part $f; }' < jobs.txt
echo done > out/ALLDONE
