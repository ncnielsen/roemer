#!/bin/sh
# All runs of PLAN.md, one after the other; a run whose result is there is left alone. `sh run.sh PROGRAM [THREADS [LIST]]`, PROGRAM the example star_metric.
# The last lines of the plan's table (T) are run on their own: `PROGRAM cost`.
set -u
cd "$(dirname "$0")" || exit 1
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS="${2:-3}"
mkdir -p results
for s in force rates stress hole; do
    [ -s "results/$s.txt" ] || { nice -n 10 "$1" $s > "results/$s.part" && mv "results/$s.part" "results/$s.txt"; }
done
one() { # case scheme h t
    for way in mean four_point from_points; do
        o="results/$1_$2_$3_$way"
        [ "$1 $3 $way" = "points-fixed 0.5 from_points" ] && continue # (the four-cell option there: PLAN.md)
        grep -qs '^RESULT' "$o.txt" && continue
        nice -n 10 "$PROGRAM" run "$1" "$way" "$2" "$3" "$4" > "$o.txt" 2> "$o.err"
        [ -s "$o.err" ] || rm -f "$o.err"
        date "+%H:%M:%S $o"
    done
}
PROGRAM="$1"
while read -r c h t; do
    for s in mc wenoz; do one "$c" "$s" "$h" "$t"; done
done < "${3:-runs.txt}"
