#!/bin/bash
# The runs of PLAN.md, two at a time on one thread each: run.sh FOLDER_OF_PROGRAMS FOLDER KNOWN (the folder of states of the other code)
set -u
here=$(cd "$(dirname "$0")" && pwd)
[ -z "$(git -C "$here" status --porcelain -- "$here" "$here/../../../../solver")" ] || { echo "refused: not committed"; exit 1; }
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PROGRAM=$1/gauge_wave_phi OUT=$2
mkdir -p "$OUT"
one() { f=$OUT/$1.csv; shift; nice -n 19 "$PROGRAM" run "$@" > "$f.part" && mv "$f.part" "$f"; echo "$* exit $? $(date '+%F %T')" >> "$OUT/status"; }
export -f one
for s in z4c bssn; do
    nice -n 19 "$1/gauge_wave_algebraic" $s 0.1 2 0 3 0.25 > "$OUT/solver_$s.csv"
    one short_$s $s 0.1 2 chi 0 3 0.25
    one order_${s}_200 $s 0.1 4 phi 0 1 1
    one order_${s}_400 $s 0.1 8 phi 0 1 1
done
python3 "$here/step.py" "$PROGRAM" "$3" "$OUT" > "$OUT/step.txt"
for n in 100 200; do for s in z4c bssn; do
    echo "${s}_${n}_0 $s 0.1 $((n / 50)) chi 0 200 0.25"
    echo "${s}_${n}_1 $s 0.1 $((n / 50)) phi 0 200 0.25"
    [ $s = z4c ] || echo "${s}_${n}_trace $s 0.1 $((n / 50)) phi 1 200 0.25"
done; done | xargs -P 2 -L 1 bash -c 'one "$0" "$@"'
{ python3 "$here/checks.py" "$OUT"; echo; echo "judge.py of ../algebraic: on = phi, off = chi"; python3 "$here/../algebraic/judge.py" "$OUT"; } > "$OUT/table.txt"
