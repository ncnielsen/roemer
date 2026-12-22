#!/bin/sh
# Stage 2b: the M/24 shell runs (to 50M), run only if E1c passes the stationary measures (README, "Runs").
cd "$(dirname "$0")/../../../.."
BIN=target-s2bn/release/examples/stage2b
R=research/moving-excision/results/stage2b
export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
for v in 0.3 0; do echo "e1c $v 24 50 $R/runs 0.5"; done | xargs -P 2 -L 1 sh -c "$BIN \"\$@\" 2>> $R/log.txt" sh
