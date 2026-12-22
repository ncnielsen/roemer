#!/bin/sh
# Stage 2c judged runs (README, "Runs"), for the 32-thread machine. Every judged closure on M/12, M/16, M/24 at v = 0
# and v = 0.3, the stationary field (runs_stationary/) and the shell (runs/), to T_END (default 200M on every grid);
# E1c moving as a reference. At rest F3' never acts and E5h is E5, so the at-rest runs are e1c-f3 and e5 only.
# Runs that blow up stop (max error > 1e3 or energy-like norm > max(1, 1000 E(0))) and free their slot.
#
#   sh research/moving-excision/results/stage2c/run_all.sh [THREADS] [THREADS_PER_RUN] [T_END]
#
# THREADS (default 24) in all, THREADS_PER_RUN (default 1; rayon threads of one run), so THREADS / THREADS_PER_RUN runs
# at a time, longest first; nice -n 19; CPU only. The binary is built with RUSTFLAGS="-C target-cpu=native" into
# target-s2c (the arithmetic is unchanged by the flag, stage 2b).
set -e
cd "$(dirname "$0")/../../../.."
THREADS=${1:-24}
PER=${2:-1}
T_END=${3:-200}
P=$((THREADS / PER))
[ "$P" -ge 1 ] || P=1
R=research/moving-excision/results/stage2c
export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=$PER
RUSTFLAGS="-C target-cpu=native" CARGO_TARGET_DIR=target-s2c nice -n 19 cargo build --release -p moving-excision --example stage2c
BIN=target-s2c/release/examples/stage2c
mkdir -p $R/runs_stationary $R/runs
echo "stage 2c run_all: $(date '+%Y-%m-%d %H:%M') THREADS=$THREADS PER=$PER T_END=$T_END $(git rev-parse --short HEAD)" >> $R/log.txt
{
  # longest first: M/24, then M/16, then M/12; moving before at rest; stationary before shell
  for n in 24 16 12; do
    for kind in stationary shell; do
      if [ $kind = stationary ]; then out=$R/runs_stationary; amp=0; else out=$R/runs; amp=0.5; fi
      for c in e5h e5h-f3 e1c e1c-f3 e5 e5-f3; do echo "$c 0.3 $n $T_END $out $amp"; done
      for c in e1c-f3 e5; do echo "$c 0 $n $T_END $out $amp"; done
    done
  done
} | xargs -P "$P" -L 1 sh -c "nice -n 19 $BIN \"\$@\" 2>> $R/log.txt" sh
echo "stage 2c run_all: done $(date '+%Y-%m-%d %H:%M')" >> $R/log.txt
