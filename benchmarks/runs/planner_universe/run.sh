#!/bin/bash
# What the planner says of a universe's step against the card: ./run.sh OUTPUT-FOLDER, on a card with nothing else on it; a few minutes, most of it the start data
# with the program built. The criteria are D1 and D2 of ../direct_copies/PLAN.md: the time within 15 % on one card, the memory at most
# 2 % + 0.7 GB more than said.
set -e
cd "$(dirname "$0")"; o=$(realpath -m "${1:?the folder for the results}"); mkdir -p "$o"; rm -f "$o/results.jsonl"
[ -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)" ] || { echo "another program uses the card"; exit 1; }
c=$(git rev-parse --short HEAD); r=$(git rev-parse --show-toplevel)
(cd "$r" && cargo build --release -p numerical-relativity-gpu --example matter_speed)
p=${CARGO_TARGET_DIR:-$r/target}/release/examples/matter_speed
for n in 192 256; do timeout 300 "$p" universe_n$n.toml --ways 1 --steps 6 --commit "$c" --out "$o/results.jsonl"; done
python3 - "$o/results.jsonl" <<'P'
import json, sys
ok = True
for r in map(json.loads, open(sys.argv[1])):
    if "failed" in r:
        ok = False; print(r["file"], "FAILED:", r["failed"]); continue
    t, held, said = r["predicted_step_s"] / r["counted_s"] - 1, r["memory_driver"][0] / 1e9, r["memory_estimated"][0] / 1e9
    d1, d2 = abs(t) <= 0.15, held - said <= 0.02 * said + 0.7
    ok &= d1 and d2
    print(f"{r['file']}: D1 {r['predicted_step_s']:.3f} s said, {r['counted_s']:.3f} s measured ({100 * t:+.0f} %): {'met' if d1 else 'MISSED'}; "
          f"D2 {said:.2f} GB said, {held:.2f} GB held ({held - said:+.2f}): {'met' if d2 else 'MISSED'}")
sys.exit(not ok)
P
