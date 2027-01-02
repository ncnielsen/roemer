#!/bin/bash
# The search for a method: first batch.  Finished runs are skipped, interrupted ones go on.
#   ./run_candidates.sh THREADS FOLDER candidates   coarse runs; fine and long ones if those pass
#   ./run_candidates.sh THREADS FOLDER spacing      the unchanged method at h = 0.05 and 0.04
cd "$(dirname "$0")" || exit 1
threads=${1:?threads}
out=${2:?folder}
part=${3:?candidates or spacing}
python=${PYTHON:-python3}
mkdir -p "$out"

say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" | tee -a "$out/status.txt"; }

run() {
    local name=$1; shift
    if [[ -e $out/$name.csv.done ]]; then say "$name skipped"; return; fi
    if "$python" field.py "$@" --threads "$threads" --out "$out/$name.csv" >> "$out/$name.log" 2>&1
    then say "$name $(head -1 "$out/$name.csv.done")"
    else say "$name FAILED, see $out/$name.log"; fi
}

# with W = 1 the zones are gone, so F is the same run as A
same() {
    [[ -e $out/$2.csv.done && ! -e $out/$1.csv.done ]] || return 0
    cp "$out/$2.csv" "$out/$1.csv"; cp "$out/$2.csv.done" "$out/$1.csv.done"
    say "$1 is the same run as $2"
}

zone1="--r1 1.3 --r2 1.7"
zone2="--r1 1.0 --r2 1.4"
coarse="--N 65 --h 0.1"
fine="--N 97 --h 1/15"
A="--a 0.6 --rc 1.05 $zone1"
C="--a 0.5 --rc 1.05 $zone1"
E="--a 0.6 --rc 0.95 $zone1"
F="--a 0.6 --rc 1.05 $zone2"

K1="--form q --advection lopsided"
K2="--form q --advection lopsided --window off"
C1="--sigma-inside 2"
C2="--form q"

# shellcheck disable=SC2086
if [[ $part == candidates ]]; then
    for c in C1 C2; do
        run ${c}_A $A $coarse ${!c}
        run ${c}_F $F $coarse ${!c}
    done
    for c in K1 K2; do
        run ${c}_A $A $coarse ${!c}
        run ${c}_C $C $coarse ${!c}
        run ${c}_E $E $coarse ${!c}
        [[ $c == K2 ]] && same K2_F K2_A
        run ${c}_F $F $coarse ${!c}
        run ${c}_A_half $A $coarse --aside 0.5 ${!c}
        [[ $c == K2 ]] && same K2_F_half K2_A_half
        run ${c}_F_half $F $coarse --aside 0.5 ${!c}
    done
    for c in K1 K2; do
        if "$python" gate.py "$out" $c coarse; then
            run ${c}_A_long $A $coarse --tend 300.8 ${!c}
            run ${c}_B $A $fine ${!c}
            run ${c}_D $C $fine ${!c}
            run ${c}_B_half $A $fine --aside 0.5 ${!c}
            [[ $c == K2 ]] && same K2_F_fine_half K2_B_half
            run ${c}_F_fine_half $F $fine --aside 0.5 ${!c}
            "$python" gate.py "$out" $c all
        fi
    done
    "$python" judge.py "$out"
elif [[ $part == spacing ]]; then
    run U_A_0.05 $A --N 129 --h 0.05
    run U_F_0.05 $F --N 129 --h 0.05
    run U_A_0.04 $A --N 161 --h 0.04
    run U_F_0.04 $F --N 161 --h 0.04
    "$python" judge.py "$out"
else
    echo "unknown part $part"; exit 1
fi
