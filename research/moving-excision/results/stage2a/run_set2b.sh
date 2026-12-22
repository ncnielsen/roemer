#!/bin/sh
# Stage 2a, set 2 (continued): the shell runs for E1c (the candidate after the stationary runs) and E3, and the
# staircase sanity check on Schwarzschild (sphere of radius 0.6M, inside the per-axis outflow cube). The shell runs
# for E1q were dropped: E1q's error did not converge on the stationary field (see README). Three single-threaded runs
# at a time, CPU only. Waits for the stationary run still going (PID given as $1) before using its thread.
cd "$(dirname "$0")/../../../.."
BIN=target-s2a/release/examples/stage2a
R=research/moving-excision/results/stage2a
export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
while kill -0 "$1" 2>/dev/null; do sleep 10; done
{
  for n in 12 9 6; do for v in 0.3 0; do echo "e1c $v $n 200 $R/runs"; done; done
  echo "e3 0 12 200 $R/runs"
  for n in 9 6; do for v in 0.3 0; do echo "e3 $v $n 200 $R/runs"; done; done
  for n in 6 9 12; do echo "e3 0 $n 50 $R/runs_e3check 0.1 0.6 0 0"; done
} | xargs -P 3 -L 1 sh -c "$BIN \"\$@\" 2>> $R/log_set2.txt" sh
