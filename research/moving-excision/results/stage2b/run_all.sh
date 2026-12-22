#!/bin/sh
# Stage 2b runs (README, "Runs"): the stationary field (exact reference) for E1c on M/16 (200M moving, 100M at rest) and
# M/24 (30M) and for E4 on M/12, M/16 (200M) and M/24 (30M); then the shell runs (to 50M) on M/12 and M/16 for E1c and E4. The M/24 shell
# runs are in run_shell24.sh (only if E1c passes the stationary measures). Three single-threaded runs at a time, CPU
# only; binaries built with RUSTFLAGS="-C target-cpu=native" into target-s2bn. Runs stopping at error > 1e3 end early.
cd "$(dirname "$0")/../../../.."
BIN=target-s2bn/release/examples/stage2b
R=research/moving-excision/results/stage2b
export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
{
  echo "e1c 0.3 24 30 $R/runs_stationary 0"
  echo "e1c 0.3 16 200 $R/runs_stationary 0"
  echo "e1c 0 24 30 $R/runs_stationary 0"
  for v in 0.3 0; do echo "e4 $v 24 30 $R/runs_stationary 0"; for n in 16 12; do echo "e4 $v $n 200 $R/runs_stationary 0"; done; done
  echo "e1c 0 16 100 $R/runs_stationary 0"
  for n in 16 12; do for v in 0.3 0; do for c in e1c e4; do echo "$c $v $n 50 $R/runs 0.5"; done; done; done
} | xargs -P 3 -L 1 sh -c "$BIN \"\$@\" 2>> $R/log.txt" sh
