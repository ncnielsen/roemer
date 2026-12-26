#!/bin/bash
# blind_sigw.sh [check]: the four cosmology runs of PLAN.md, each once, one after the other on the RTX 4090. It waits for nothing: the card's
# queue calls it when the card is free. It does not judge. "check" tests program and run files, uses no card and starts nothing.
# FOLDER (~/runs/blind_sigw) gets NAME.h5, NAME.log and `status`. The second-order reference at N = 192 runs beside it on 4 threads and may
# end after this script. A run that was begun is never begun again.
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd)
roemer=${ROEMER:-$HOME/runs/queue3/roemer_015rc}; folder=${FOLDER:-$HOME/runs/blind_sigw}
say() { echo "$(date '+%F %T') $*" | tee -a "$folder/status"; }
die() { say "NOT STARTED: $*"; exit 1; }
mkdir -p "$folder" || exit 1
runs="sigw_n256_a1e-2 sigw_n256_a4e-3 sigw_n192_a1e-2 sigw_n256_a2e-3"     # judged, judged, reported, reported

version=$("$roemer" --version 2>&1) || die "no program: $version"
case $version in *"git commit 71238d3d"*-modified*) die "the program has changes: $version";; *"git commit 71238d3d"*) ;; *) die "the program must be 71238d3d: $version";; esac
changed=$(git -C "$top" status --porcelain -- verification/blind-cosmology verification/scalar-induced-gw/reference solver Cargo.toml Cargo.lock) || die "no repository at $top"
[ -z "$changed" ] || die "not committed: $changed"
for r in $runs; do out=$("$roemer" check "$here/runs/$r.toml" 2>&1) || die "$out"; done
if [ "$1" = check ]; then echo "in order: $version"; exit 0; fi

exec 9> "$folder/lock"; flock -n 9 || die "another call works in $folder"
{ echo "$version"; sha256sum "$roemer"; git -C "$top" log -1 --format='plan %H %cI'; } >> "$folder/program"

if [ ! -e "$folder/second_order_n192.begun" ]; then
  touch "$folder/second_order_n192.begun"
  (
    export CUDA_VISIBLE_DEVICES= RAYON_NUM_THREADS=4 CARGO_TARGET_DIR=$folder/target
    say "second_order_n192 begins (processor, 4 threads)"; cd "$top" || exit
    nice -n 19 cargo build -j 4 --release -p numerical-relativity --example sigw_second_order > "$folder/second_order_n192.log" 2>&1 &&
      nice -n 19 timeout 24h "$folder/target/release/examples/sigw_second_order" 192 1 > "$folder/second_order_n192.part" 2>> "$folder/second_order_n192.log"
    code=$?; [ $code = 0 ] && mv "$folder/second_order_n192.part" "$folder/second_order_n192.csv"
    say "second_order_n192 ended, code $code"
  ) 9>&- > /dev/null &
fi

for r in $runs; do
  if [ -e "$folder/$r.begun" ]; then say "$r was begun before: not repeated"; continue; fi
  touch "$folder/$r.begun"; say "$r begins"; began=$SECONDS
  timeout 4h "$roemer" run --out "$folder" "$here/runs/$r.toml" > "$folder/$r.log" 2>&1
  say "$r ended, code $? (124: cut off after 4 h), $((SECONDS - began)) s"
done
say "all runs on the card have ended; not judged"
