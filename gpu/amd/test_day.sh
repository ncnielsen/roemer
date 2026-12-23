#!/bin/bash
# The GPU suite on a computer with an AMD card, for a computer that is free only for some hours at a time.
#
#   gpu/amd/test_day.sh check          the computer: driver, kernel module, ROCm, card, disk, memory (seconds)
#   gpu/amd/test_day.sh short          the check, then the short tests (one of every kind of kernel)
#   gpu/amd/test_day.sh                the check, the short tests, then every GPU test and golden run
#   gpu/amd/test_day.sh summary        what is done so far; runs nothing
#
#   UNTIL=05:45 gpu/amd/test_day.sh    stops by itself at that time (the test then running is run again next time)
#
# Every test is a process of its own and its result is written when it ends. Stop at any time (Ctrl-C, a closed
# terminal, a power cut) and start the same command again: it goes on with the tests that have no result yet. Passed
# and failed tests are not repeated; RETRY=1 runs the failed ones again. The results belong to one commit, card and
# ROCm version: with another of these the suite starts afresh, in a folder of its own.
#
# Results: ~/roemer-amd/<commit>_<card>_<rocm>/ (another place with NR_AMD_RESULTS): one line per test in results.tsv,
# each test's output in logs/, and one summary_<time>.md per session. Nothing is installed or changed on the computer;
# gpu/amd/README.md says what must be there. TEST_LIMIT (default 5400) is the longest one test may take, in seconds.
#
# NR_AMD_TRIAL=1 tries the script without a card (the kernels emulated on the processor); FILTER=<text> takes only the
# tests whose name contains the text.
set -uo pipefail
cd "$(dirname "$0")/../.."
root=$PWD
what=${1:-all}
case $what in check|short|all|summary) ;; *) sed -n '2,24p' "$0"; exit 2 ;; esac
feature=hip; [ -n "${NR_AMD_TRIAL:-}" ] && feature=emulate
command -v cargo >/dev/null || { [ -f "$HOME/.cargo/env" ] && . "$HOME/.cargo/env"; }

bad=0
ok() { echo "ok      $*"; }
no() { echo "MISSING $*"; bad=1; }

# --- the card: the KFD topology lists every GPU the compute driver offers ---
card=none; card_mb=0; gpus=0
for n in /sys/class/kfd/kfd/topology/nodes/*/properties; do
    [ -r "$n" ] || continue
    v=$(awk '$1=="gfx_target_version"{print $2}' "$n"); [ "${v:-0}" -gt 0 ] || continue
    gpus=$((gpus + 1))
    g=$(printf 'gfx%d%x%x' $((v / 10000)) $((v / 100 % 100)) $((v % 100)))
    mb=0
    for b in "$(dirname "$n")"/mem_banks/*/properties; do
        [ -r "$b" ] && mb=$((mb + $(awk '$1=="heap_type"{h=$2} $1=="size_in_bytes"{s=$2} END{print (h==1||h==2) ? int(s/1048576) : 0}' "$b")))
    done
    # the card with the most memory: a processor's built-in graphics are listed too
    if [ "$mb" -ge "$card_mb" ]; then
        card=$g; card_mb=$mb; uid=$(awk '$1=="unique_id"{print $2}' "$n")
    fi
done
if [ "$gpus" -gt 1 ] && [ -n "${uid:-}" ] && [ "$uid" != 0 ] && [ -z "${ROCR_VISIBLE_DEVICES:-}" ]; then
    export ROCR_VISIBLE_DEVICES="GPU-$(printf '%016x' "$uid")"
fi

# --- ROCm: where the HIP runtime is, and its version from the file's name ---
rocm=none; rocm_dir=
for d in ${ROCM_PATH:+"$ROCM_PATH/lib"} /opt/rocm/lib $(ls -d /opt/rocm/core-*/lib 2>/dev/null | sort -rV) /usr/lib/x86_64-linux-gnu; do
    f=$(ls "$d"/libamdhip64.so.*.* 2>/dev/null | head -1)
    if [ -n "$f" ]; then rocm=${f##*.so.}; rocm_dir=$d; break; fi
done
if [ -n "$rocm_dir" ]; then export LD_LIBRARY_PATH="$rocm_dir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"; fi

commit=$(git rev-parse --short=10 HEAD)
[ -n "$(git status --porcelain --untracked-files=no)" ] && commit=${commit}-changed
[ $feature = emulate ] && card=emulated
base=${NR_AMD_RESULTS:-$HOME/roemer-amd}
out=$base/${commit}_${card}_${rocm}
results=$out/results.tsv
session=$(date +%Y%m%d_%H%M%S)
sfile=$out/summary_$session.md
began=$(date +%s)

check() {
    echo "== The computer, $(date '+%d %B %Y %H:%M')"
    ok "$(. /etc/os-release; echo "$PRETTY_NAME"), kernel $(uname -r), $(nproc) threads"
    if [ $feature = hip ]; then
        if [ -d /sys/module/amdgpu ]; then ok "kernel module amdgpu $(cat /sys/module/amdgpu/version 2>/dev/null || echo "of the kernel")"; else no "kernel module amdgpu is not loaded"; fi
        if [ -r /dev/kfd ] && [ -w /dev/kfd ]; then ok "/dev/kfd can be opened"; else no "/dev/kfd: not there, or no access (sudo usermod -aG render,video $(id -un), then log in again)"; fi
        local r=0 f; for f in /dev/dri/renderD*; do [ -w "$f" ] && r=1; done
        if [ $r = 1 ]; then ok "a render node can be opened"; else no "no render node can be opened (groups render and video)"; fi
        if [ "$card" != none ]; then ok "card $card, $card_mb MB${ROCR_VISIBLE_DEVICES:+, chosen among $gpus with ROCR_VISIBLE_DEVICES=$ROCR_VISIBLE_DEVICES}"; else no "the compute driver lists no GPU"; fi
        if [ "$rocm" != none ]; then ok "HIP runtime $rocm in $rocm_dir"; else no "libamdhip64 not found (gpu/amd/README.md)"; fi
        if [ -n "$rocm_dir" ] && ls "$rocm_dir"/libhiprtc.so* >/dev/null 2>&1; then ok "hipRTC in $rocm_dir"; else no "libhiprtc not found (gpu/amd/README.md)"; fi
    fi
    local gb; gb=$(df -Pk "$root" | awk 'NR==2{print int($4/1048576)}')
    if [ "$gb" -ge 15 ]; then ok "$gb GB free for the build"; else no "only $gb GB free for the build, 15 needed"; fi
    ok "results in $out$([ -d "$out" ] && echo " (from an earlier session)")"
    gb=$(awk '/MemTotal/{print int($2/1048576)}' /proc/meminfo)
    if [ "$gb" -ge 12 ]; then ok "$gb GB of memory"; else no "only $gb GB of memory, 12 needed"; fi
    if command -v cargo >/dev/null; then ok "$(cargo --version)"; else no "cargo (Rust): https://rustup.rs"; fi
    if command -v cc >/dev/null && command -v g++ >/dev/null; then ok "$(cc --version | head -1)"; else no "a C and C++ compiler (sudo apt install build-essential)"; fi
    ok "commit $commit"
}

count() { awk -F'\t' -v s="$1" '$1==s' "$results" | wc -l; }

summary() {
    local names=$out/tests.txt todo=unknown
    [ -s "$names" ] && todo=$(($(wc -l < "$names") - $(wc -l < "$results")))
    {
        echo "# GPU tests on $card, session of $(date -d "@$began" '+%d %B %Y %H:%M') to $(date +%H:%M)"
        echo
        echo "$(count passed) passed, $(count failed) failed, $todo without a result yet."
        [ $feature = emulate ] && echo && echo "**A trial of the script: the kernels ran emulated on the processor, not on a card.**"
        echo; echo "## Failed"; echo
        awk -F'\t' '$1=="failed"{print "- " $3 " (" $2 " s, " $4 "): logs/" $5; n++} END{if(!n) print "none"}' "$results"
        echo; echo "## The computer"; echo; echo '```'; echo "$checked"; echo '```'
        echo; echo "## Speed"; echo; echo '```'
        cat "$out"/logs/*throughput*.log 2>/dev/null | grep -E "^GP|ns" | head -20
        echo '```'
        echo; echo "## Tests of this session"; echo
        awk -F'\t' -v t="$began" '$6>=t{print "- " $1 ", " $2 " s: " $3}' "$results"
    } > "$sfile"
    echo; sed -n '3p' "$sfile"; echo "Summary: $sfile"
}

checked=$(check); echo "$checked"
grep -q '^MISSING' <<< "$checked" && bad=1
if [ "$what" = summary ]; then
    [ -s "$results" ] || { echo "No results yet for this commit, card and ROCm."; exit 0; }
    summary; exit 0
fi
if [ $bad -ne 0 ]; then echo "Something is missing; nothing was run."; exit 1; fi
[ "$what" = check ] && exit 0
mkdir -p "$out/logs"; touch "$results"

# one runner at a time writes the results
exec 9> "$out/lock"; flock -n 9 || { echo "another test_day.sh is running with these results"; exit 1; }

child=
stop() {
    trap '' INT TERM HUP
    [ -n "$child" ] && kill -TERM -- "-$child" 2>/dev/null
    echo; echo "Stopped${1:+ ($1)}. The same command goes on from here."
    summary; exit 130
}
trap stop INT TERM HUP
deadline=0
if [ -n "${UNTIL:-}" ]; then
    deadline=$(date -d "$UNTIL" +%s) || exit 2
    [ "$deadline" -le "$began" ] && deadline=$(date -d "tomorrow $UNTIL" +%s)
fi

# the runtime compiler's own cache: a program compiled in one test is not compiled again in the next
export AMD_COMGR_CACHE=1 AMD_COMGR_CACHE_DIR="$out/compiled"
export NR_REQUIRE_GPU=1; [ $feature = hip ] && export NR_REQUIRE_HIPRTC=1
[ $feature = hip ] && export NR_HIP_ARCHS="$card" NR_HIP_ARCH="$card"

echo; echo "== Build (the first time some minutes)"
set -m
( exec 9>&-; cargo test --release -p numerical-relativity-gpu --features $feature --no-run > "$out/logs/build.log" 2>&1 ) & child=$!
wait $child; status=$?; child=
if [ $status -ne 0 ]; then tail -40 "$out/logs/build.log"; echo "The build failed: $out/logs/build.log"; exit 1; fi

# every test: "<binary> <name>"
: > "$out/tests.new"
while read -r bin; do
    case $bin in /*) ;; *) bin=$root/$bin ;; esac
    (cd gpu && "$bin" --list --format terse 2>/dev/null) | sed -n "s|: test\$||p" | sed "s|^|$bin |" >> "$out/tests.new"
done < <(sed -n 's/^ *Executable .*(\(.*\))$/\1/p' "$out/logs/build.log")
mv "$out/tests.new" "$out/tests.txt"
[ -s "$out/tests.txt" ] || { echo "no tests found"; exit 1; }

run_one() { # binary, test
    local bin=$1 name=$2 key log t0 t status verdict limit why
    key="$(basename "$bin" | sed 's/-[0-9a-f]*$//')::$name"
    local old; old=$(awk -F'\t' -v k="$key" '$3==k{print $1}' "$results")
    if [ -n "$old" ]; then
        { [ "$old" = failed ] && [ -n "${RETRY:-}" ] && ! grep -qxF "$key" "$out/retried_$session"; } || return 0
        echo "$key" >> "$out/retried_$session"
    fi
    log=$(tr -c 'A-Za-z0-9_\n' '_' <<< "$key").log
    limit=${TEST_LIMIT:-5400}; why=
    t0=$(date +%s)
    if [ $deadline -gt 0 ]; then
        [ $t0 -ge $deadline ] && stop "the time $UNTIL"
        [ $((deadline - t0)) -lt $limit ] && { limit=$((deadline - t0)); why=deadline; }
    fi
    printf '%s  %s ... ' "$(date +%H:%M)" "$key"
    ( exec 9>&-; cd gpu && exec "$bin" --exact "$name" --include-ignored --nocapture --test-threads=1 > "$out/logs/$log" 2>&1 ) & child=$!
    ( exec 9>&-; sleep "$limit"; kill -TERM -- "-$child" ) 2>/dev/null & local guard=$!
    wait "$child"; status=$?; child=
    t=$(($(date +%s) - t0))
    kill -- "-$guard" 2>/dev/null; wait "$guard" 2>/dev/null
    if [ $status -eq 0 ] && grep -q '^test result: ok. 1 passed' "$out/logs/$log"; then verdict=passed; why="ok"
    elif [ $status -eq 143 ] && [ "$why" = deadline ]; then echo "not finished"; stop "the time $UNTIL"
    else
        verdict=failed; why="exit status $status"; [ $status -eq 143 ] && why="stopped after $limit s"
        # what the kernel's driver said, if we may read it: a hanging card shows there and nowhere else
        { echo; echo "== kernel messages about the card"; dmesg 2>&1 | grep -iE "amdgpu|kfd|not permitted" | tail -20; } >> "$out/logs/$log"
    fi
    awk -F'\t' -v k="$key" '$3!=k' "$results" > "$results.new"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$verdict" "$t" "$key" "$why" "$log" "$(date +%s)" >> "$results.new"
    sync "$results.new"; mv "$results.new" "$results"
    echo "$verdict, $t s"
    [ $verdict = failed ] && grep -m3 -A3 "panicked at" "$out/logs/$log" | cut -c1-300
    return 0
}
: > "$out/retried_$session"

# One of every kind of kernel, the quickest first: one grid, the other systems of equations, fluids,
# trees, magnetic field, neutrinos, RAM expansion, a run file, golden runs.
short="gpu_wave_matches_cpu gpu_z4c_rhs_matches_cpu gpu_rk4_matches_cpu
gpu_lsrk_matches_reference_and_rk4 gpu_eos_values_match_cpu gpu_leakage_rates_match_cpu gpu_m1_functions_match_cpu
gh1_gauge_wave_channel_bit_for_bit sr1_tree_bit_for_bit gpu_complex_scalar_rhs_matches_cpu gpu_proca_rhs_matches_cpu
gpu_poisson_matches_cpu gpu_linear_matches_cpu gpu_tree_matches_cpu gpu_fluid_z4c_matches_cpu gpu_refined_tov_matches_cpu
gpu_magnetised_tov_matches_cpu gpu_m1_one_level_matches_cpu gf32_cosmology_equals_processor
gpu_ram_expansion_matches_without gpu_z4c_rhs_throughput bl_single refined_tov"
[ -n "${FILTER:-}" ] && short=
echo; echo "== Short tests ($(wc -w <<< "$short"))"
for s in $short; do
    line=$(grep -E "[ :]$s\$" "$out/tests.txt" | head -1)
    if [ -z "$line" ]; then echo "       $s: no such test in this build"; continue; fi
    run_one "${line%% *}" "${line#* }"
done
if [ "$what" = all ]; then
    echo; echo "== Every test ($(wc -l < "$out/tests.txt"), those above included)${FILTER:+, of them only *$FILTER*}"
    while read -r bin name <&3; do run_one "$bin" "$name"; done 3< <(awk -v f="${FILTER:-}" 'index($2, f)' "$out/tests.txt")
fi
rm -f "$out"/retried_*
summary
[ "$(count failed)" -eq 0 ]
