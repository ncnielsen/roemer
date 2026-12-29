#!/bin/sh
# The runs of runs/ on one card, one after another. A run that is complete is not done again; one that was interrupted goes on.
#   run.sh FOLDER PART...        PART: star-near star-far hole-near hole-far-cubed pair; none: all, the cheap ones first
# FOLDER lies outside the repository. Build first, with everything committed (AMD: add --features hip):
#   cargo build --release -p roemer && cargo build --release -p roemer-gpu --example stationary_trumpet
set -eu
here=$(cd "$(dirname "$0")" && pwd)
bin=${CARGO_TARGET_DIR:-$here/../../target}/release
out=$1
shift
[ $# -gt 0 ] || set -- star-near star-far hole-near hole-far-cubed pair
for part in "$@"; do
    mkdir -p "$out/$part"
    for file in "$here/runs/$part"/*.toml; do
        name=$(basename "$file" .toml)
        [ -e "$out/$part/$name.done" ] && continue
        echo "$(date '+%F %T') $part/$name"
        case $part in
            hole-*) "$bin/examples/stationary_trumpet" run "$file" "$out/$part" ;;
            *) "$bin/roemer" run "$file" --out "$out/$part" ;;
        esac > "$out/$part/$name.txt" 2>&1 || { echo "  failed: $out/$part/$name.txt"; continue; }
        date '+%F %T' > "$out/$part/$name.done"
    done
done
