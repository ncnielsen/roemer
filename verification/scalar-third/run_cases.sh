#!/bin/bash
# Run the named cases A-F, then the switch runs.  Finished cases are skipped;
# a case that was interrupted goes on from its saved state.
#   ./run_cases.sh THREADS [FOLDER] [PATTERN]
# PATTERN is a shell pattern for the names, e.g. '[AB]' for A and B only.
# CHECK=1 only sets each case up (no time steps) in FOLDER.check.
cd "$(dirname "$0")" || exit 1
threads=${1:?threads}
out=${2:-results}
[[ -n $CHECK ]] && out=$out.check      # so that a check never marks a case as finished
pattern=${3:-*}
python=${PYTHON:-python3}
mkdir -p "$out"

say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" | tee -a "$out/status.txt"; }

run() {
    local name=$1; shift
    # shellcheck disable=SC2053
    [[ $name == $pattern ]] || return 0
    if [[ -e $out/$name.csv.done ]]; then
        say "$name skipped, $(head -1 "$out/$name.csv.done")"
        return 0
    fi
    local extra=()
    [[ -n $CHECK ]] && extra=(--tend 0)
    if "$python" field.py "$@" "${extra[@]}" --threads "$threads" --out "$out/$name.csv" \
        >> "$out/$name.log" 2>&1; then
        say "$name $(head -1 "$out/$name.csv.done")"
    else
        say "$name FAILED, see $out/$name.log"
    fi
}

zone1="--r1 1.3 --r2 1.7"
zone2="--r1 1.0 --r2 1.4"
coarse="--N 65 --h 0.1"
fine="--N 97 --h 1/15"
A="--a 0.6 --rc 1.05 $zone1 $coarse"
F="--a 0.6 --rc 1.05 $zone2 $coarse"

# shellcheck disable=SC2086
{
run A $A
run B --a 0.6 --rc 1.05 $zone1 $fine
run C --a 0.5 --rc 1.05 $zone1 $coarse
run D --a 0.5 --rc 1.05 $zone1 $fine
run E --a 0.6 --rc 0.95 $zone1 $coarse
run F $F
for c in A F; do
    run ${c}_no_dissipation ${!c} --sigma 0
    run ${c}_no_shift_term ${!c} --shift-term off
    run ${c}_no_cut_out ${!c} --inside fill
    run ${c}_exact_gamma ${!c} --gamma exact
    run ${c}_direction_B ${!c} --direction B
    run ${c}_half_aside ${!c} --aside 0.5
    run ${c}_corners_copy ${!c} --corners lack
    run ${c}_corners_read ${!c} --corners read
done
# with W = 1 throughout the zone is gone, so A and F are the same run
run AF_no_window $A --window off
# the full-length form of test 3: no spin, everything smooth
run T3_full --a 0 --rc 1.05 $zone1 $coarse --inside fill --gamma exact
}
