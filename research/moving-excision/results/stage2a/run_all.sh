#!/bin/sh
# Stage 2a, set 2: the stationary field alone (shell amplitude 0, exact reference at every time) for E1q, E1c, E3,
# then the shell runs for E1q and E3 (E1c matched E1q to three digits in set 1), and a sanity check of the staircase
# code on Schwarzschild with the sphere inside the per-axis outflow cube. Both motions, three grids; three
# single-threaded runs at a time (3 threads in all), CPU only.
cd "$(dirname "$0")/../../../.."
BIN=target-s2a/release/examples/stage2a
R=research/moving-excision/results/stage2a
export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
{
  for n in 12 9 6; do for v in 0.3 0; do for c in e1q e1c e3; do echo "$c $v $n 200 $R/runs_stationary 0.1 1.3 0.7 0"; done; done; done
  for n in 12 9 6; do for v in 0.3 0; do for c in e1q e3; do echo "$c $v $n 200 $R/runs"; done; done; done
  for n in 6 9 12; do echo "e3 0 $n 50 $R/runs_e3check 0.1 0.6 0 0"; done
} | xargs -P 3 -L 1 sh -c "$BIN \"\$@\" 2>> $R/log_set2.txt" sh
