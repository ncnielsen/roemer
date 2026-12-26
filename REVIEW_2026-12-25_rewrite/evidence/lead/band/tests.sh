#!/bin/bash
# the trees of the emulated card with the border interpolated once per step of the parent: is every bit the processor's?   tests.sh PROGRAM TEST...
B=$(realpath $1); shift; cd "$(dirname "$0")/ws/gpu"
for t in "$@"; do s=$SECONDS
  if RAYON_NUM_THREADS=1 NR_EMULATE_THREADS=1 RUST_BACKTRACE=0 nice -n 5 "$B" --exact $t --test-threads 1 --nocapture > ../../t.$$.log 2>&1; then r="equal bits"; else r="FAILS: $(grep -am1 panicked -A1 ../../t.$$.log | tr '\n' ' ' | cut -c1-300)"; fi
  grep -aq "1 passed" ../../t.$$.log || r="$r (nothing passed)"
  echo "$t: $r ($((SECONDS-s)) s)"; grep -a "values differ\|differ" ../../t.$$.log | cut -c1-200 | tail -2
done
