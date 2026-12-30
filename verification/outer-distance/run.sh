#!/bin/sh
# The runs of PLAN.md, one after another. A run that is complete is not done again; one that was interrupted goes on from its saved state.
#   run.sh FOLDER PROBLEM...      star wave hole; blind-star blind-wave; long-star long-blind-star long-hole long-spin long-pair
# FOLDER lies outside the repository. Build first, with everything committed:
#   cargo build --release -p roemer && cargo build --release -p roemer-core --example outer_distance_wave
# SECONDS_ALLOWED: no further run begins once the runs in FOLDER have taken this long together (FOLDER/seconds holds the sum).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
bin=${CARGO_TARGET_DIR:-$here/../../target}/release
out=$1
shift
mkdir -p "$out"

one() {    # problem/name, command...
    run=$1
    shift
    [ -e "$out/$run.done" ] && return 0
    used=$(cat "$out/seconds" 2>/dev/null || echo 0)
    if [ "$used" -ge "${SECONDS_ALLOWED:-1000000000}" ]; then
        echo "$run: not begun, $used s are used"
        return 0
    fi
    echo "$(date '+%F %T') $run"
    start=$(date +%s)
    ok=1
    "$@" >> "$out/$run.txt" 2>&1 || ok=0
    took=$(($(date +%s) - start))
    echo $((used + took)) > "$out/seconds"
    if [ $ok = 1 ]; then echo "$took s" > "$out/$run.done"; else echo "  failed after $took s: $out/$run.txt"; fi
}

for problem in "$@"; do
    mkdir -p "$out/$problem"
    case $problem in
        wave | blind-wave)
            # kind, levels, width, end time; far has the edge at 64 or 32
            if [ "$problem" = wave ]; then set -- "far cubed 5 2.0 34.6" "4 k 1 2.0 8.0" "8 k 2 2.0 16.0" "16 k 3 2.0 34.6"; else set -- "far cubed 4 3.0 17.3" "8 k 2 3.0 17.3"; fi
            for each in "$@"; do
                # shellcheck disable=SC2086
                set -- $each
                if [ "$1" = far ]; then kinds=cubed; else kinds="rate sommerfeld cubed"; fi
                for kind in $kinds; do
                    if [ "$1" = far ]; then name=far; else name=${kind}_$1; fi
                    one "$problem/$name" "$bin/examples/outer_distance_wave" "$kind" "$3" "$4" "$5" "$out/$problem/$name.csv"
                done
            done
            ;;
        *)
            for file in "$here/runs/$problem"/far.toml "$here/runs/$problem"/*_*.toml; do
                name=$(basename "$file" .toml)
                one "$problem/$name" "$bin/roemer" run "$file" --out "$out/$problem"
            done
            ;;
    esac
done
