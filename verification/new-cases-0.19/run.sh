#!/bin/bash
# run.sh FOLDER: the runs of PLAN.md with the programs in $BIN (cargo build --release --examples)
cd "$1" || exit 1; export RAYON_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
T=$BIN/ten_checks_testbeds
"$BIN/shock_tube_shell" 400 5 10 1 0.1 > shock.csv
"$BIN/ten_checks_gh_damping" 10 40 > damping.csv
{ for s in z4c ccz4; do for r in 1 3; do echo linear-wave $r $s 0.4 1 0.2 1000 specified; done; done
  for r in 3 5; do echo shifted-gauge-wave-0.01 $r ccz4 1 1 0.25 1000 specified; echo shifted-gauge-wave-0.01 $r z4c 1 1 0.25 10 specified; done; } |
xargs -P "${JOBS:-2}" -L 1 sh -c 'f=$(echo "$0 $*" | tr " " _); nice -n 19 '"$T"' "$0" "$@" > $f.part && mv $f.part $f.csv'
echo END > done
