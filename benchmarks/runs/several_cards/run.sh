#!/bin/bash
# The first runs on several real cards in one computer (PLAN.md): everything in order, without anybody watching.
#
#   run.sh FOLDER            on the computer with the four cards; goes on by itself when the connection is lost
#   run.sh FOLDER status     what is done, the marks so far; runs nothing
#   run.sh FOLDER stop       stops it; what is done stays
#   TRIAL=1 run.sh FOLDER    tries the script with small cases, the cards emulated on the processor
#
# Bringing the code there, from the repository (nothing else is needed: no table of an equation of state, no initial data):
#   git archive --prefix=roemer/ --add-virtual-file=roemer/COMMIT:$(git rev-parse HEAD) HEAD | gzip > roemer.tar.gz
#
# HOURS (default 4): no step begins that would end later, counted from the first start. DOLLARS (5.56): an hour's price, for the status line.
# COPY_TO: a folder that outlives the computer (a mounted volume); small.tar.gz is copied there after every step. Without it, fetch.sh on another
# computer fetches it. Start it again after any interruption: finished steps are not repeated, a step that was cut off starts again.
#
# In FOLDER: status (a line per step), values.tsv (a line per test), times.jsonl (a line per measured run), marks.md (judge.py), logs/, and small.tar.gz
# with all of these. If a value differs, nothing is timed any more and the hour of rule 3 goes into finding where (logs/where_*).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../../.." && pwd)
[ -n "${1:-}" ] || { sed -n '2,20p' "$0"; exit 2; }
mkdir -p "$1/logs" "$1/done"; out=$(cd "$1" && pwd); what=${2:-run}
say() { printf '%s  %-10s %s\n' "$(date '+%d %b %H:%M:%S')" "$1" "$2" | tee -a "$out/status"; }
case $what in
    status) cat "$out/status" 2>/dev/null; python3 "$here/judge.py" "$out"; exit 0 ;;
    stop) p=$(cat "$out/pid" 2>/dev/null) && kill -TERM -- "-$p" && echo "stopped"; exit ;;
    run) # away from the terminal, in a session of its own
        if flock -n "$out/lock" true; then :; else echo "it is running already: $0 $1 status"; exit 1; fi
        TRIAL=${TRIAL:-} setsid nohup bash "$here/run.sh" "$out" inside > "$out/logs/run.log" 2>&1 < /dev/null &
        echo "started; $0 $1 status says how far it is"; exit 0 ;;
    inside) ;;
    *) echo "what is $what?"; exit 2 ;;
esac
exec 9> "$out/lock"; flock -n 9 || exit 1
echo $$ > "$out/pid"
trap 'say stopped "from outside"; collect; exit 130' TERM INT

trial=${TRIAL:-}
[ -s "$out/first" ] || date +%s > "$out/first"
first=$(cat "$out/first"); limit=$((first + $(awk -v h="${HOURS:-4}" 'BEGIN{print int(3600*h)}')))
now() { date +%s; }
spent() { awk -v s=$(($(now) - first)) -v p="${DOLLARS:-5.56}" 'BEGIN{printf "%.2f dollars since the start", s*p/3600}'; }

collect() { # the small results, whole or not at all
    python3 "$here/judge.py" "$out" > "$out/marks.new" 2>&1; mv "$out/marks.new" "$out/marks.md"
    ( cd "$out" && rm -rf .small && mkdir .small && cp -r status values.tsv times.jsonl marks.md computer.txt numbers.toml .small/ 2>/dev/null
      mkdir -p .small/logs; for f in logs/*; do [ -f "$f" ] && { head -c 300000 "$f"; [ "$(wc -c < "$f")" -gt 300000 ] && { echo; echo "[...]"; tail -c 100000 "$f"; }; } > ".small/$f"; done
      tar -czf small.new -C .small . && mv small.new small.tar.gz; rm -rf .small )
    [ -n "${COPY_TO:-}" ] && { mkdir -p "$COPY_TO" && cp "$out/small.tar.gz" "$COPY_TO/small.new" && mv "$COPY_TO/small.new" "$COPY_TO/small.tar.gz" || say copy "FAILED: $COPY_TO"; }
    return 0
}
finish() { say end "$1; $(spent)"; collect; echo "$1" > "$out/ended"; exit "${2:-0}"; }

# step NAME MINUTES COMMAND...: once; not if it does not fit into the time; stopped at twice its estimate
step() {
    local name=$1 minutes=$2 t0 status; shift 2
    [ -e "$out/done/$name" ] && return 0
    [ -n "$trial" ] && minutes=$((minutes * 4))
    if [ $(($(now) + 60 * minutes)) -gt $limit ]; then say "$name" "not begun: $minutes minutes do not fit"; return 1; fi
    t0=$(now); say "$name" "begins, about $minutes minutes"
    running=1; "$@" & child=$!
    while kill -0 $child 2>/dev/null; do
        if [ $(($(now) - t0)) -gt $((120 * minutes)) ]; then say "$name" "takes twice its estimate: stopped"; stop_tree $child; break; fi
        sleep 1
    done
    wait $child; status=$?
    echo "$status" > "$out/done/$name"
    say "$name" "ended after $((($(now) - t0 + 30) / 60)) minutes ($(($(now) - t0)) s), exit status $status; $(spent)"
    collect
    return $status
}
stop_tree() { local c; for c in $(ps -o pid= --ppid "$1"); do stop_tree "$c"; done; kill -TERM "$1" 2>/dev/null; }

look() {
    {
        date; grep PRETTY_NAME /etc/os-release; uname -r; nproc; free -g | head -2; df -h "$out" | tail -1; lscpu | grep -E "Model name|NUMA node"
        if [ -z "$trial" ]; then
            nvidia-smi --query-gpu=index,name,memory.total,memory.used,driver_version,pstate,clocks.max.sm,power.limit,ecc.mode.current,mig.mode.current --format=csv || exit 1
            nvidia-smi topo -m; nvidia-smi nvlink --status | head -60; nvidia-smi topo -p2p r
            [ "$(nvidia-smi -L | wc -l)" -ge 4 ] || { echo "fewer than four cards"; exit 1; }
            nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | awk '$1>1500{exit 1}' || { echo "a card is in use"; exit 1; }
            # nvidia-smi can list cards that no program can use (25 December: every one answered 802, "system not yet initialized")
            python3 -c 'import ctypes, sys; e = ctypes.CDLL("libcuda.so.1").cuInit(0); print("cuInit", e); sys.exit(e != 0)' || { echo "the cards cannot be used"; exit 1; }
            [ "$(free -g | awk '/Mem:/{print $7}')" -ge 200 ] || echo "WARNING: less than 200 GB of memory are free: 512³ will not run"
        fi
        cat "$root/COMMIT" 2>/dev/null || git -C "$root" rev-parse HEAD
    } > "$out/computer.txt" 2>&1
}

# NVIDIA's run-time compiler 12.4, with which every card so far was tested, whatever the image brings
nvrtc() {
    [ -n "$trial" ] && return 0
    [ -e "$root/gpu/.nvrtc/lib" ] || (cd "$root" && python3 -I - <<'PY') || return 1
import hashlib, json, os, urllib.request, zipfile, glob
info = json.load(urllib.request.urlopen("https://pypi.org/pypi/nvidia-cuda-nvrtc-cu12/12.4.127/json"))
f = next(u for u in info["urls"] if "manylinux" in u["filename"] and "x86_64" in u["filename"])
data = urllib.request.urlopen(f["url"]).read()
assert hashlib.sha256(data).hexdigest() == f["digests"]["sha256"], "checksum mismatch"
os.makedirs("gpu/.nvrtc", exist_ok=True)
path = os.path.join("gpu/.nvrtc", f["filename"])
open(path, "wb").write(data)
zipfile.ZipFile(path).extractall("gpu/.nvrtc")
lib = os.path.dirname(glob.glob("gpu/.nvrtc/nvidia/cuda_nvrtc/lib/libnvrtc.so.12")[0])
os.path.exists(lib + "/libnvrtc.so") or os.symlink("libnvrtc.so.12", lib + "/libnvrtc.so")
os.symlink(os.path.abspath(lib), "gpu/.nvrtc/lib")
PY
}

build() {
    {
        command -v cc && command -v c++ && command -v curl && command -v python3 || { s=; [ "$(id -u)" = 0 ] || s=sudo; $s apt-get update && $s apt-get install -y build-essential curl python3; } || exit 1
        command -v cargo || curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal || exit 1
        [ -f "$HOME/.cargo/env" ] && . "$HOME/.cargo/env"
        nvrtc || exit 1
        cd "$root" || exit 1
        [ -s COMMIT ] && export ROEMER_GIT_COMMIT="$(cut -c1-12 COMMIT)"
        local jobs=; [ -n "$trial" ] && jobs="-j ${JOBS:-3}"
        cargo test $jobs --release -p numerical-relativity-gpu $features --no-run --lib --test golden_cards 2>&1 | tee "$out/logs/tests_built" || exit 1
        cargo build $jobs --release -p numerical-relativity-gpu $features --example matter_speed --example decomposition_speed || exit 1
        cargo build $jobs --release -p roemer ${features:+--features numerical-relativity-gpu/emulate} || exit 1
        # copies, so that nothing built later takes their place
        mkdir -p "$out/bin"
        target=${CARGO_TARGET_DIR:-$root/target}
        cp "$(built 'src/lib.rs')" "$out/bin/lib" && cp "$(built golden_cards)" "$out/bin/golden" || exit 1
        cp "$target/release/examples/matter_speed" "$target/release/examples/decomposition_speed" "$out/bin/" || exit 1
        cp "$target/release/roemer" "$out/bin/" || exit 1
    } > "$out/logs/build.log" 2>&1
}
built() { sed -n "s|^ *Executable .*$1.* (\(.*\))\$|\1|p" "$out/logs/tests_built" | head -1 | sed "s|^\([^/]\)|$root/\1|"; }

# one test in a process of its own: a line in values.tsv; a test that skips something has not passed
one_test() { # SET PROGRAM TEST [CARDS]: these cards only (0; 1,2), or on=3: the test's part on so many
    local set=$1 program=$2 test=$3 cards=${4:-} log verdict t0 status
    grep -qP "^$set\tpassed\t.*\t$test\t$cards\t" "$out/values.tsv" 2>/dev/null && return 0
    log=$out/logs/${set}_${test##*::}${cards:+_card$cards}.log; t0=$(now)
    ( cd "$root/gpu"; [ -n "$cards" ] && [ -z "$trial" ] && export CUDA_VISIBLE_DEVICES=$cards
      [[ $cards == on=* ]] && { export NR_ON_CARDS=${cards#on=}; [ -n "$trial" ] || export CUDA_VISIBLE_DEVICES=0,1,2,3; }
      exec timeout --foreground 3000 "$out/bin/$program" --exact "$test" --include-ignored --nocapture --test-threads=1 ) > "$log" 2>&1
    status=$?
    if [ $status = 0 ] && grep -q '^test result: ok. 1 passed' "$log"; then if grep -qi "skipped" "$log"; then verdict=skipped; else verdict=passed; fi
    elif [ $status = 124 ]; then verdict=time
    elif sed -n '/panicked/,$p' "$log" | grep -qE "differ|left: |digest|not noticed|blew up"; then verdict=differs
    else verdict=failed; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$set" "$verdict" "$(($(now) - t0))" "$test" "$cards" "$program" >> "$out/values.tsv"
}
many() { # lines "SET PROGRAM TEST [CARDS]" on stdin, some at a time
    local n=0
    while read -r a; do
        [ -n "$a" ] || continue
        while [ "$(jobs -rp | wc -l)" -ge "$together" ]; do sleep 0.3; done
        one_test $a &
    done
    wait
    # failed without a value that differs: once more, alone (beside others a card may measure so slow that it gets no part of a small level). A
    # value that differed once stays: that is what is looked for.
    awk -F'\t' '$1!="idle" {v[$1 " " $6 " " $4 " " $5]=$2} END{for (k in v) if (v[k]=="failed") print k}' "$out/values.tsv" > "$out/again"
    while read -r a; do say again "$a"; one_test $a < /dev/null; done < "$out/again"
    return 0
}
# rule 3 (a test that was skipped or ran out of time is not passed, but says nothing of the values; the 50 ms tests are of the processor)
all_well() { ! awk -F'\t' '$1!="idle" {v[$4 "\t" $5]=$2} END{for (k in v) if (v[k]=="differs" || v[k]=="failed") bad=1; exit !bad}' "$out/values.tsv"; }

cards_alone() {
    local all="gpu_fluid_z4c_matches_cpu gpu_m1_refined_matches_cpu gpu_magnetised_m1_star_matches_cpu"; [ -n "$trial" ] && all=gpu_fluid_z4c_matches_cpu
    for c in 0 1 2 3; do for t in $all; do echo "W0 lib $(full $t) $c"; done; done | many; all_well
}
full() { grep -m1 -E "(^|::)$1\$" "$out/tests.txt" || echo "$1"; } # a test's whole name
values() {
    {
        echo "W1 lib $(full regridding_matches_one_card_whole_matrix)"
        for k in 4 3 2 1; do
            echo "W1 lib $(full boxes_of_black_holes_on_one_to_four_cards) on=$k"
            echo "W2 lib $(full stars_on_a_tree_on_one_to_four_cards) on=$k"
            echo "W3 lib $(full magnetised_stars_on_one_to_four_cards) on=$k"
            echo "W4 lib $(full stars_with_neutrinos_on_one_to_four_cards) on=$k"
            echo "W6 lib $(full a_boson_star_on_one_to_four_cards) on=$k"
        done
        for t in a_periodic_box_in_blocks_matches_one_card a_late_universe_with_points_below_its_floor_matches; do echo "W5 lib $(full $t)"; done
        sed 's/^/W7 golden /' "$out/golden.txt"
    } | { if [ -n "$trial" ]; then grep -E "$TRIAL_TESTS"; else cat; fi; } | many; all_well
}
more_values() { # the long comparisons; each is of use by itself
    for t in blocks_on_several_cards_match_one_card_whole_matrix a_tree_in_blocks_matches_one_card_whole_matrix moving_and_merging_boxes_match_one_card_whole_matrix pieces_in_any_order_match_one_card_whole_matrix \
        matter_in_blocks_matches_one_card_whole_matrix a_periodic_box_in_blocks_matches_one_card_whole_matrix a_star_in_blocks_matches_one_card_whole_matrix a_refined_star_in_blocks_matches_one_card_whole_matrix \
        a_magnetised_star_in_blocks_matches_one_card_whole_matrix a_star_with_neutrinos_in_blocks_matches_one_card_every_case every_star_with_a_table every_magnetised_star; do echo "more lib $(full $t)"; done | many; all_well
}
the_lists() { "$out/bin/lib" --list --format terse 2>/dev/null | sed -n 's/: test$//p' > "$out/tests.txt"; "$out/bin/golden" --list --format terse 2>/dev/null | sed -n 's/: test$//p' > "$out/golden.txt"; }

matter() { "$out/bin/matter_speed" "$here/$1.toml" --ways "$2" --steps "$3" --commit "$commit" --out "$out/times.jsonl" > "$out/logs/$1.log" 2>&1; }
binary() { # PHASES CARDS PATHS STEPS [more]: exit status 1 if it failed; `layout=C2 binary ...` for other boxes
    "$out/bin/decomposition_speed" --layout "$layout" --phases "$1" --cards "$2" --paths "$3" --steps "$4" --commit "$commit" --out "$out/times.jsonl" "${@:5}" >> "$out/logs/binary_${layout}_$1_$2.log" 2>&1
}
merged() { local ok=0; binary "$last" 4 blocks 2 --no-parts || ok=1; binary "$last" 1 blocks 2 --no-parts || ok=1; binary "$last" 2 blocks 2 --no-parts || ok=1; binary "$last" 1 one 2 --no-parts || ok=1; binary "$last" 3 blocks 2 --no-parts || ok=1; return $ok; }
apart() { local ok=0; for k in 4 1 2; do binary 1 $k blocks 3 || ok=1; done; return $ok; }
# black holes at 0.0039 M (../black_holes_0004/PLAN.md)
covered() { local ok=0; for k in 4 2; do layout=$single binary 0 $k blocks 2 --no-parts --horizon || ok=1; done; return $ok; }
covered1() { layout=$single binary 0 1 blocks 2 --no-parts --horizon; }
pairs() { local ok=0; for k in 2 1; do binary "$fewer" $k blocks 3 --no-parts || ok=1; done; return $ok; }
whole() { "$out/bin/roemer" run --rerun --out "$out/runs/$1" --gpus "$2" "$holes/$3.toml" > "$out/logs/$1.log" 2>&1; } # NAME CARDS FILE
known() { # K1: single steps, and a run of the same boxes
    local ok=0
    layout=$known_layout binary "$known_phases" 1 one "$known_steps" --no-parts || ok=1
    for k in 2 4; do layout=$known_layout binary "$known_phases" $k blocks "$known_steps" --no-parts || ok=1; done
    for k in 4 2 1; do whole known_$k $k "$known_run" || ok=1; done; return $ok
}
horizons() { # what the horizon and its spin add: beside the steps of a pair, and in a run
    local ok=0
    for k in 4 1; do layout=$pair binary "$pair_phases" $k blocks 3 --no-parts --horizon || ok=1; done
    whole c2_run_4 4 "$single_run" || ok=1; return $ok
}
room() { [ $(($(now) + 60 * $1)) -le $limit ]; }
other_phases() { binary "$rest" 4 blocks 3 --no-parts; }
idle() { for t in cuts_are_chosen_in_50_ms all_levels_are_chosen_in_50_ms; do echo "idle lib $(full $t)"; done | together=1 many; }
numbers() { [ -n "$trial" ] || "$out/bin/roemer" check --gpus 4 --measure "$out/numbers.toml" "$here/universe_n512.toml" > "$out/logs/check_n512.log" 2>&1; }
matter_and_planner() { # a card each
    ( cd "$root/gpu"; CUDA_VISIBLE_DEVICES=0 exec "$out/bin/lib" --exact "$(full cost_of_matter)" --include-ignored --nocapture --test-threads=1 ) > "$out/logs/cost_of_matter.log" 2>&1 & local a=$!
    ( cd "$root/gpu"; CUDA_VISIBLE_DEVICES=1 exec "$out/bin/lib" --exact "$(full the_planners_marks_on_real_cards)" --include-ignored --nocapture --test-threads=1 ) > "$out/logs/planner.log" 2>&1; local b=$?
    wait $a && [ $b = 0 ]
}

# rule 3: where values differ
where() {
    local deadline=$(($(now) + 3600)); [ $deadline -gt $limit ] && deadline=$limit
    export deadline
    again() { # NAME COMMAND...
        local name=$1; shift; [ "$(now)" -ge "$deadline" ] && return
        timeout --foreground $((deadline - $(now))) "$@" > "$out/logs/where_$name.log" 2>&1; say where "$name: exit status $?"
    }
    cd "$root/gpu" || return
    awk -F'\t' '$1!="idle" {v[$4 "\t" $5]=$2; p[$4 "\t" $5]=$6} END{for (k in v) if (v[k]=="differs" || v[k]=="failed") print p[k] "\t" k}' "$out/values.tsv" | while IFS=$'\t' read -r program test cards; do
        t=${test##*::}; run=("$out/bin/$program" --exact "$test" --include-ignored --nocapture --test-threads=1); on=${cards:-0,1,2,3}
        [[ $cards == on=* ]] && { on=0,1,2,3; export NR_ON_CARDS=${cards#on=}; }; [ -n "$trial" ] && on=
        for i in 1 2 3; do again "${t}_again$i" env CUDA_VISIBLE_DEVICES="$on" "${run[@]}"; done
        again "${t}_kernels_waited_for" env CUDA_VISIBLE_DEVICES="$on" CUDA_LAUNCH_BLOCKING=1 "${run[@]}"
        unset NR_ON_CARDS
        [ -n "$trial" ] || [[ $cards == [0-3] ]] || for on in 3,2,1,0 0,1 2,3 0,2 1,3; do again "${t}_cards_$on" env CUDA_VISIBLE_DEVICES=$on "${run[@]}"; done
    done
    # the large layouts: matter_speed names the box and the value
    python3 "$here/judge.py" "$out" --which-differ | while read -r kind name phase; do
        if [ "$kind" = run ]; then c=("$out/bin/matter_speed" "$here/$name.toml" --ways 4,4,2,2 --steps 2); else c=("$out/bin/decomposition_speed" --layout "$name" --phases "$phase" --cards 4 --paths blocks --steps 2 --no-parts); fi
        name=$name${phase:+_$phase}; again "${name}_again" "${c[@]}"; again "${name}_kernels_waited_for" env CUDA_LAUNCH_BLOCKING=1 "${c[@]}"; again "${name}_other_cards" env CUDA_VISIBLE_DEVICES=3,2,1,0 "${c[@]}"
    done
}
same() { # goes on only while no value differs
    if all_well && [ -z "$(python3 "$here/judge.py" "$out" --which-differ)" ]; then return 0; fi
    say values "NOT ALL PASSED: nothing more is timed (rule 3)"; collect; where; finish "values differ or a test failed" 3
}

features=; together=16; layout=B; last=5; rest=0,2,3,4; fewer=0,2,3; holes=$here/../black_holes_0004; single=C2; single_run=c2_horizon; pair=A; pair_phases=0,6
known_layout=R1; known_phases=0,1; known_steps=3; known_run=known_time_r1
export RAYON_NUM_THREADS=8 NR_REQUIRE_GPU=1 TMPDIR=$out/tmp; mkdir -p "$TMPDIR"
if [ -n "$trial" ]; then
    features="--features emulate"; together=1; layout=tiny; last=2; rest=0; fewer=0; single=C2tiny; single_run=c2_tiny; pair=tiny; pair_phases=0
    known_layout=C2tiny; known_phases=0; known_steps=2; known_run=c2_tiny
    TRIAL_TESTS=${TRIAL_TESTS:-'boxes_of_black_holes|periodic_box_in_blocks_matches_one_card$| cosmology$'}
    export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=2 NR_EMULATE_THREADS=2
fi
commit=$(cut -c1-12 "$root/COMMIT" 2>/dev/null || git -C "$root" rev-parse --short=12 HEAD); touch "$out/values.tsv" "$out/times.jsonl"
[ -e "$out/ended" ] && rm "$out/ended"
say start "commit $commit, until $(date -d "@$limit" '+%d %b %H:%M')${trial:+ (a trial: emulated cards, small cases)}"

step look 1 look; [ "$(cat "$out/done/look" 2>/dev/null)" = 0 ] || { rm -f "$out/done/look"; finish "the computer will not do (computer.txt): give it back" 1; }
step build 12 build; [ "$(cat "$out/done/build" 2>/dev/null)" = 0 ] || { rm -f "$out/done/build"; finish "the build failed (logs/build.log)" 1; }
[ -d "$root/gpu/.nvrtc/lib" ] && export LD_LIBRARY_PATH="$root/gpu/.nvrtc/lib:${LD_LIBRARY_PATH:-}"
the_lists
step idle 1 idle
step alone 4 cards_alone; same
step values 25 values; same
step numbers 1 numbers
if [ -n "$trial" ]; then
    step universe 1 matter universe_tiny 4,1,2,one,3 4; same
    step stars 3 matter stars_tiny 4,1,2,one,3 2; same
    step merged 3 merged; same
    step covered 3 covered; same
    step known 3 known; same
    step apart 3 apart; same
    step covered1 2 covered1; same
    step pairs 2 pairs; same
    step horizons 3 horizons; same
    finish "everything done"
fi
export RAYON_NUM_THREADS=64
step universe 5 matter universe_n384 4,1,2,one,3 6; same
step large 8 matter universe_n512 4,2 21; same
step stars 21 matter stars_n96 4,1,2,one,3 3; same
step merged 22 merged; same
if ! python3 "$here/judge.py" "$out" --worth-going-on; then
    say merged "less than 1.4 on two cards: the parts of a step instead of the other layouts (rule 4)"
    step parts 10 binary "$last" 2 blocks 3
    step matter 15 matter_and_planner
    finish "two cards gain too little" 4
fi
step covered 16 covered; same
step known 11 known; same
step matter 15 matter_and_planner
step apart 8 apart; same
# one card of the single hole takes 19 minutes: only if everything after it but `more` still fits (58 minutes); otherwise at the end
if room 77; then step covered1 19 covered1; same; else say covered1 "later, if time is left"; fi
step stars64 8 matter stars_n64 4,1,2,one 3; same
step phases 10 other_phases; same
step pairs 12 pairs; same
step horizons 11 horizons; same
step stars128 17 matter stars_n128 4,1 2; same
step covered1 19 covered1; same
step more 25 more_values; same
finish "everything done: give the computer back"
