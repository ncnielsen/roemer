#!/usr/bin/env bash
# Night 1 of plan_multi_gpu.md (4n): what a coarse step takes on one RTX 4090, phase by phase. R1 first, on the present
# tree and in blocks (the extrapolation's test), then A, then the phases of B that fit the card (in blocks only).
#
#   benchmarks/runs/multi_gpu/night1.sh FOLDER            # logs and times.jsonl go there
#   END="today 05:45" benchmarks/runs/multi_gpu/night1.sh FOLDER   # starts no phase that is not expected to be done by then
#   QUICK=1 PROGRAM=target/release/examples/decomposition_speed benchmarks/runs/multi_gpu/night1.sh FOLDER   # tiny boxes, to try the script
#
# PROGRAM: a program built before (else it is built here, from crates already on this machine: nothing is fetched).
# Every phase is a process of its own with a time limit; one that fails is noted and the next one runs. Nothing else on
# this machine is stopped: if a computation runs on the card, the script refuses to start
# (BUSY_OK=1 starts it all the same, e.g. if the driver counts a program of the desktop).
# Exit status: 0 if every phase ran (or was refused because it does not fit), 1 if not, 2 if nothing was started.
set -uo pipefail
[ $# -eq 1 ] || { sed -n '2,14s/^# \{0,1\}//p' "$0"; exit 2; }
mkdir -p "$1" || exit 2
out=$(cd "$1" && pwd)
cd "$(dirname "$0")/../../.." || exit 2
log="$out/night1.log"
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" | tee -a "$log"; }

commit=$(git rev-parse HEAD 2>/dev/null || echo unknown)
git diff --quiet HEAD 2>/dev/null || commit="$commit with changes"
end=""
if [ -n "${END:-}" ]; then end=$(date -d "$END" +%s) || exit 2; fi
say "commit $commit"

watch=""
if command -v nvidia-smi >/dev/null && [ -z "${QUICK:-}" ]; then
    busy=$(nvidia-smi --query-compute-apps=pid,process_name --format=csv,noheader 2>/dev/null)
    if [ -n "$busy" ] && [ -z "${BUSY_OK:-}" ]; then
        say "something computes on the card, so nothing was started: $busy"
        exit 2
    fi
    nvidia-smi --query-gpu=name,driver_version,memory.total,memory.used --format=csv >> "$log" 2>&1
fi

program=${PROGRAM:-}
if [ -z "$program" ]; then
    say "building"
    if ! timeout -k 30 45m cargo build --offline --release -p numerical-relativity-gpu --example decomposition_speed > "$out/build.log" 2>&1; then
        say "the build failed: $out/build.log"
        exit 2
    fi
    program="${CARGO_TARGET_DIR:-target}/release/examples/decomposition_speed"
fi
[ -x "$program" ] || { say "no program $program"; exit 2; }

if command -v nvidia-smi >/dev/null && [ -z "${QUICK:-}" ]; then
    nvidia-smi --query-gpu=timestamp,clocks.sm,power.draw,temperature.gpu,memory.used,clocks_throttle_reasons.active --format=csv -l 5 > "$out/card.csv" 2>/dev/null &
    watch=$!
    trap 'kill "$watch" 2>/dev/null' EXIT
    trap 'exit 1' INT TERM
fi

touch "$out/times.jsonl"
failed=0
# phase LAYOUT MERGED PATHS EXPECTED_MINUTES LIMIT_MINUTES
phase() {
    local name="$1_$2" status
    if [ -n "$end" ] && [ $(($(date +%s) + 60 * $4)) -gt "$end" ]; then
        say "$name: left out, it would not be done by $END"
        failed=1
        return
    fi
    say "$name: about $4 min"
    timeout -k 30 "$5m" "$program" --layout "$1" --phases "$2" --paths "$3" --commit "$commit" --out "$out/times.jsonl" > "$out/$name.log" 2>&1
    status=$?
    grep -E '^  (one|blocks|the two)|^Error' "$out/$name.log" | tee -a "$log"
    [ $status -eq 124 ] && say "$name: stopped after $5 min"
    [ $status -eq 0 ] || { say "$name: exit status $status, see $out/$name.log"; failed=1; }
}
result() { python3 -B benchmarks/tools/decomposition_time.py "$out/times.jsonl" 2>&1 | tee "$out/result.txt"; }

if [ -n "${QUICK:-}" ]; then
    phase tiny 0 one,blocks 1 10
else
    # minutes: four coarse steps per path (one of them in parts), calculated from the constants of S0, and the setting up
    for k in 0 1 2 3; do phase R1 $k one,blocks 2 15; done
    say "R1 is done:"
    result | tee -a "$log"
    set -- 3 3 3 4 5 7 11
    for k in 0 1 2 3 4 5 6; do phase A $k one,blocks "$1" $((3 * $1 + 5)); shift; done
    # the present tree needs 30 GB and more for B
    set -- 4 5 6 7 10 16
    for k in 0 1 2 3 4 5; do phase B $k blocks "$1" $((3 * $1 + 5)); shift; done
fi
say "done:"
result | tee -a "$log"
exit $failed
