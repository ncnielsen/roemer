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
# Memory: a test that needs more than the computer or the card has is not started, and one that leaves the computer
# less than 0.7 GB is stopped; both are named in the summary with the reason, and tried again next time.
#
# With the tests built elsewhere (gpu/amd/pack_tests.sh) the script runs them without Rust, a compiler or git.
#
# NR_AMD_TRIAL=1 tries the script without a card (the kernels emulated on the processor); FILTER=<text> takes only the
# tests whose name contains the text.
set -uo pipefail
cd "$(dirname "$0")/../.."
root=$PWD
what=${1:-all}
case $what in check|short|all|summary) ;; *) sed -n '2,29p' "$0"; exit 2 ;; esac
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

built=
if [ -s gpu/amd/built/COMMIT ]; then
    built=$root/gpu/amd/built; commit=$(cat "$built/COMMIT")
    [ -d gpu/amd/built/emulate ] && feature=emulate
else
    commit=$(git rev-parse --short=10 HEAD)
    [ -n "$(git status --porcelain --untracked-files=no)" ] && commit=${commit}-changed
fi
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
    local want=15; [ -n "$built" ] && want=2
    if [ "$gb" -ge $want ]; then ok "$gb GB of disk free"; else no "only $gb GB of disk free, $want needed"; fi
    if [ -n "$built" ]; then
        if [ "$root" = "$(cat "$built/PLACE")" ]; then ok "tests built elsewhere ($(cat "$built/SYSTEM"))"; else no "these tests must lie in $(cat "$built/PLACE") (gpu/amd/pack_tests.sh)"; fi
        if ldd "$built"/bin/* 2>&1 | grep -q "not found"; then no "this system lacks what the built tests need: $(ldd "$built"/bin/* 2>&1 | grep -m2 "not found" | tr -s '\t\n' ' ')"; else ok "the built tests can start here"; fi
    fi
    ok "results in $out$([ -d "$out" ] && echo " (from an earlier session)")"
    gb=$(awk '/MemTotal/{print int($2/1048576)}' /proc/meminfo)
    if [ "$gb" -ge 12 ]; then ok "$gb GB of memory"; else no "only $gb GB of memory, 12 needed"; fi
    if [ -n "$built" ]; then :; elif command -v cargo >/dev/null; then ok "$(cargo --version)"; else no "cargo (Rust): https://rustup.rs"; fi
    if [ -n "$built" ] && ! command -v g++ >/dev/null; then echo "note    no g++: the three tests that compile C++ for the processor will fail (they do not use the card)"
    elif command -v cc >/dev/null && command -v g++ >/dev/null; then ok "$(cc --version | head -1)"; else no "a C and C++ compiler (sudo apt install build-essential)"; fi
    ok "commit $commit"
}

count() { awk -F'\t' -v s="$1" '$1==s' "$results" | wc -l; }

summary() {
    local names=$out/tests.txt todo=unknown
    [ -s "$names" ] && todo=$(($(wc -l < "$names") - $(count passed) - $(count failed) - $(count skipped)))
    {
        echo "# GPU tests on $card, session of $(date -d "@$began" '+%d %B %Y %H:%M') to $(date +%H:%M)"
        echo
        echo "$(count passed) passed, $(count failed) failed, $(count skipped) not run for lack of memory, $todo without a result yet."
        [ $feature = emulate ] && echo && echo "**A trial of the script: the kernels ran emulated on the processor, not on a card.**"
        echo; echo "## Failed"; echo
        awk -F'\t' '$1=="failed"{print "- " $3 " (" $2 " s, " $4 "): logs/" $5; n++} END{if(!n) print "none"}' "$results"
        echo; echo "## Not run for lack of memory"; echo
        awk -F'\t' '$1=="skipped"{print "- " $3 ": " $4; n++} END{if(!n) print "none"}' "$results"
        echo; echo "## Most memory used (the computer's, the card's, in MB)"; echo
        sort -t"$(printf '\t')" -k7,7nr "$results" | awk -F'\t' 'NR<=5 && $7{print "- " $7 ", " $8 ": " $3}'
        echo; echo "## The computer"; echo; echo '```'; echo "$checked"; echo '```'
        echo; echo "## Speed"; echo; echo '```'
        cat "$out"/logs/*throughput*.log 2>/dev/null | grep -E "^GP|ns" | head -20
        echo '```'
        echo; echo "## Tests of this session"; echo
        awk -F'\t' -v t="$began" '$6>=t && $1!="skipped"{print "- " $1 ", " $2 " s: " $3}' "$results"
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
[ $feature = hip ] && export NR_HIP_ARCHS="$card" ROEMER_HIP_ARCH="$card"

# (/tmp may lie in memory: the tests' files, checkpoints among them, go to the disk)
export TMPDIR="$out/tmp"; mkdir -p "$TMPDIR"
set -m
if [ -z "$built" ]; then
    jobs=${CARGO_BUILD_JOBS:-$(awk '/MemTotal/{n=int($2/1048576/BUILD_GB); print n<1?1:n}' BUILD_GB=2 /proc/meminfo)}
    [ "$jobs" -gt "$(nproc)" ] && jobs=$(nproc)
    echo; echo "== Build (the first time some minutes; $jobs at a time)"
    ( exec 9>&-; cargo test -j "$jobs" --release -p numerical-relativity-gpu --features $feature --no-run > "$out/logs/build.log" 2>&1 ) & child=$!
    wait $child; status=$?; child=
    if [ $status -ne 0 ]; then tail -40 "$out/logs/build.log"; echo "The build failed: $out/logs/build.log"; exit 1; fi
fi
binaries() { if [ -n "$built" ]; then ls "$built"/bin/*; else sed -n 's/^ *Executable .*(\(.*\))$/\1/p' "$out/logs/build.log"; fi; }

# every test: "<binary> <name>"
: > "$out/tests.new"
while read -r bin; do
    case $bin in /*) ;; *) bin=$root/$bin ;; esac
    (cd gpu && "$bin" --list --format terse 2>/dev/null) | sed -n "s|: test\$||p" | sed "s|^|$bin |" >> "$out/tests.new"
done < <(binaries)
mv "$out/tests.new" "$out/tests.txt"
[ -s "$out/tests.txt" ] || { echo "no tests found"; exit 1; }

# What the largest tests need, in MB: the computer's memory, the card's (estimates, gpu/amd/README.md). A
# test that is not listed is taken to need 2000 of either; what it really used is in the summary.
needs() {
    case ${1##*::} in
        gpu_ram_expansion_throughput) echo 6000 6000 ;;
        gpu_z4c_rhs_throughput) echo 2000 3000 ;;
        *) echo 2000 2000 ;;
    esac
}
available() { awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo; }
vram_used() { cat /sys/class/drm/card*/device/mem_info_vram_used 2>/dev/null | sort -n | tail -1 | awk '{print int($1/1048576)}'; }

run_one() { # binary, test
    local bin=$1 name=$2 key log t0 t status verdict limit why host vram peak=0 card_peak=0 m n=0
    key="$(basename "$bin" | sed 's/-[0-9a-f]*$//')::$name"
    local old; old=$(awk -F'\t' -v k="$key" '$3==k{print $1}' "$results")
    if [ -n "$old" ] && [ "$old" != skipped ]; then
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
    read -r host vram < <(needs "$key")
    why_not=
    if [ $feature = hip ] && [ $((vram + 500)) -gt "$card_mb" ]; then why_not="needs $vram MB on the card, which has $card_mb"
    elif [ $((host + 700)) -gt "$(available)" ]; then why_not="needs $host MB, $(available) are free on the computer"; fi
    if [ -n "$why_not" ]; then
        record skipped 0 "$key" "$why_not" - 0 0
        echo "not run: $why_not"; return 0
    fi
    ( exec 9>&-; cd gpu && exec "$bin" --exact "$name" --include-ignored --nocapture --test-threads=1 > "$out/logs/$log" 2>&1 ) & child=$!
    local stopped=
    while [ -d "/proc/$child" ]; do
        m=$(awk '/VmHWM/{print int($2/1024)}' "/proc/$child/status" 2>/dev/null); [ "${m:-0}" -gt $peak ] && peak=$m
        m=$(vram_used); [ "${m:-0}" -gt $card_peak ] && card_peak=$m
        if [ "$(available)" -lt 700 ]; then stopped=memory; kill -TERM -- "-$child"; break; fi
        if [ $(($(date +%s) - t0)) -ge "$limit" ]; then stopped=time; kill -TERM -- "-$child"; break; fi
        n=$((n + 1)); [ $n -gt 50 ] && sleep 1 || sleep 0.1
    done
    wait "$child"; status=$?; child=
    t=$(($(date +%s) - t0))
    if [ $status -eq 0 ] && grep -q '^test result: ok. 1 passed' "$out/logs/$log"; then verdict=passed; why="ok"
    elif [ "$stopped" = memory ]; then verdict=skipped; why="stopped after $t s: less than 700 MB of the computer's memory was left (the test had $peak)"
    elif [ "$stopped" = time ] && [ "$why" = deadline ]; then echo "not finished"; stop "the time $UNTIL"
    else
        verdict=failed; why="exit status $status"; [ "$stopped" = time ] && why="stopped after $limit s"
        # what the kernel's driver said, if we may read it: a hanging card shows there and nowhere else
        { echo; echo "== kernel messages about the card"; dmesg 2>&1 | grep -iE "amdgpu|kfd|not permitted" | tail -20; } >> "$out/logs/$log"
    fi
    record $verdict $t "$key" "$why" "$log" $peak $card_peak
    rm -rf "${TMPDIR:?}"/*
    echo "$verdict, $t s, $peak MB$([ $card_peak -gt 0 ] && echo ", card $card_peak MB")"
    [ $verdict = failed ] && grep -m3 -A3 "panicked at" "$out/logs/$log" | cut -c1-300
    return 0
}
record() { # verdict, seconds, test, reason, log, peak memory of the computer and of the card in MB
    awk -F'\t' -v k="$3" '$3!=k' "$results" > "$results.new"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$(date +%s)" "$6" "$7" >> "$results.new"
    sync "$results.new"; mv "$results.new" "$results"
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
