#!/bin/bash
# Runs every star of the plan once, three at a time, and joins the lines of each table for judge.py.
# Usage: run.sh PROGRAM OUTPUT_FOLDER [TABLE...]   (PROGRAM: target/release/examples/blind_stars_2)
set -u
prog=$(realpath "$1"); mkdir -p "$2"; out=$(realpath "$2"); shift 2
tables=${*:-B1 B2 A3 A2 A1 C1 C2}
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1 PROCA_FAMILY=$out/proca_family.csv
one() { # program, folder, table, star
    [ -e "$2/$4.csv" ] && { echo "$4 was run before; not again"; return; }
    nice "$1" "$3" "$4" > "$2/$4.csv" 2> "$2/$4.log"; echo "$(date +%T) $4 ended with $?"
}
export -f one
# the family of Proca stars is computed by the first of them, so C2 goes alone and before C1
case " $tables " in *" C"*) [ -e "$PROCA_FAMILY" ] || one "$prog" "$out" C2 C2-star;; esac
for t in $tables; do for s in $("$prog" list "$t"); do echo "$t $s"; done; done | grep -v '^C2 ' | xargs -P 3 -L 1 bash -c 'one "$0" "$1" "$2" "$3"' "$prog" "$out"
for t in $tables; do
    { echo "star,quantity,printed,unit,ours,difference,half_step"
      for s in $("$prog" list "$t"); do grep "^$s," "$out/$s.csv"; done
      awk -F, '/^# returned/{r+=$2; w+=$4; n++} END{if (n) print "# returned," r ",no_solution," w}' $("$prog" list "$t" | sed "s|.*|$out/&.csv|"); } > "$out/$t.csv"
done
