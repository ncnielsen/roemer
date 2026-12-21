#!/bin/sh
# Stage 2b design trials of E4 (before the predictions): every variant of the normal-line fill, the stationary field
# alone (exact reference), h = M/12, to 10M, at rest and moving; E1 for comparison. Three single-threaded runs at a
# time, CPU only. Built with RUSTFLAGS="-C target-cpu=native" into target-s2bn (speed only; the arithmetic is unchanged).
cd "$(dirname "$0")/../../../.."
BIN=target-s2bn/release/examples/stage2b
R=research/moving-excision/results/stage2b
export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
for v in 0 0.3; do for c in e4 e4q e4l e4-bl e4q-bl e4l-bl e4arc e4arcq e4arcl e4arc0 e1c e1q e1l; do echo "$c $v 12 10 $R/trials 0"; done; done \
  | xargs -P 3 -L 1 sh -c "$BIN \"\$@\" 2>> $R/log_trials.txt" sh
