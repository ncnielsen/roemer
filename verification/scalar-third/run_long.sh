#!/bin/bash
# The long test of K2, and the runs that look for the source of the late oscillation.
#   ./run_long.sh THREADS FOLDER
cd "$(dirname "$0")" || exit 1
threads=${1:?threads}
out=${2:?folder}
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

A="--a 0.6 --rc 1.05 --h 0.1 --window off"
K2="--form q --advection lopsided"

# shellcheck disable=SC2086
{
run L_settled $A $K2 --N 65 --boxes 7 --start settled --watch --tend 600
run G_control $A --N 65 --boxes 7 --start settled --watch --tend 600 --sigma 0
run O_8boxes $A $K2 --N 65 --boxes 8 --every 3.2 --tend 300.8
run O_wide $A $K2 --N 129 --boxes 6 --tend 300.8
}
"$python" judge_long.py "$out"
