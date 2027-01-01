#!/bin/sh
# The long checks of PLAN.md. Build and commit first; FOLDER lies outside the repository. A run that is complete is not done again.
#   run.sh tests FOLDER    N, W, V: tests of roemer-core marked `ignored`        (32 threads)
#   run.sh hole  FOLDER    H on 41 points, one run after another; with times, for K  (32 threads)
#   run.sh card  FOLDER    H on 61 points, and B                                 (graphics card; AMD: FEATURES="--features hip")
set -eu
here=$(cd "$(dirname "$0")" && pwd)
top=$here/../..
bin=${CARGO_TARGET_DIR:-$top/target}/release
out=$2
mkdir -p "$out"
runs() {
    cargo build --release -p roemer ${FEATURES:-}
    for name in "$@"; do
        [ -e "$out/$name.done" ] && continue
        echo "$(date '+%F %T') $name"
        "$bin/roemer" run "$here/runs/$name.toml" --out "$out" > "$out/$name.txt" 2>&1 || { echo "  failed: $out/$name.txt"; continue; }
        date '+%F %T' > "$out/$name.done"
    done
}
cd "$top"
case $1 in
    tests)
        for t in noise_at_the_harmonic_edge a_wave_leaves_the_harmonic_edge a_violation_meets_the_harmonic_edge; do
            cargo test --release -p roemer-core --test harmonic_edge "$t" -- --ignored --nocapture 2>&1 | tee "$out/$t.txt"
        done ;;
    hole) runs held_41_double new_41_double held_41 new_41 new_41_half ;;
    card)
        cargo test --release -p roemer-gpu ${FEATURES:-} --lib gh::tests 2>&1 | tee "$out/bits.txt"
        runs held_61 new_61 ;;
    *) echo "run.sh tests|hole|card FOLDER"; exit 1 ;;
esac
