#!/bin/bash
# Everything of ../PLAN.md: run.sh RESULTS FOLDER           (one core, minutes)
#   RESULTS = verification/orbiting-binary/results (binary_r1.h5, binary_r1f.h5), ROEMER = our program, PY = python with h5py and scipy, KUIBIT = python of the other tool's own environment
set -eu
results=$(realpath "$1"); here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$2"; cd "$2"
"$PY" -B "$here/record.py" made-up sim_made-up
"$KUIBIT" -B "$here/theirs.py" sim_made-up - 0.0674 made-up
for r in r1:0.0674 r1f:0.0659; do                                              # coarse first; the cut-off is the one that ours chose by itself
  w=${r#*:}; r=${r%:*}
  for o in 1 2; do "$ROEMER" waves "$results/binary_$r.h5" --mass 1.01 --order $o --omega0 "$w" --out "ours_${r}_o$o.csv" > "ours_${r}_o$o.txt"; done
  "$PY" -B "$here/record.py" "$results/binary_$r.h5" "sim_$r"
  "$KUIBIT" -B "$here/theirs.py" "sim_$r" "ours_${r}_o1.csv" "$w" "$r"
done
"$PY" -B "$here/judge.py" . | tee judge.txt
