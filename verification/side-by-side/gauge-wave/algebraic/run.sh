#!/bin/bash
# The eight runs of PLAN.md, two at a time on one thread each: run.sh PROGRAM FOLDER
set -u
here=$(cd "$(dirname "$0")" && pwd)
[ -z "$(git -C "$here" status --porcelain -- "$here" "$here/../../../../solver")" ] || { echo "refused: not committed"; exit 1; }
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1 PROGRAM=$1 OUT=$2
mkdir -p "$OUT"
one() { f=$OUT/$1_$2_$3.csv; nice -n 19 "$PROGRAM" "$1" 0.1 $(($2 / 50)) "$3" 200 0.25 > "$f.part" && mv "$f.part" "$f"; echo "$1 $2 $3 exit $? $(date '+%F %T')" >> "$OUT/status"; }
export -f one
for n in 100 200; do for s in z4c bssn; do for i in 0 1; do echo "$s $n $i"; done; done; done | xargs -P 2 -L 1 bash -c 'one $0 $1 $2'
