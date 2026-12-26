#!/bin/bash
# Direct copies between two cards (PLAN.md): everything in order, without a network, a compiler or anybody watching. pack.sh makes the tar file
# it runs from.
#
#   run.sh FOLDER            on the computer with two cards; goes on by itself when the connection is lost
#   run.sh FOLDER status     what is done; runs nothing
#   run.sh FOLDER stop       stops it; what is done stays
#   TRIAL=1 run.sh FOLDER    tries the script with small cases on emulated cards (the programs of pack.sh trial)
#
# ONLY="look tests": these steps alone, for a second run whose first has the others. MINUTES (default 40): all of it. A step that would end later does not begin, and at the limit everything is stopped. After a failure nothing
# more begins. In FOLDER: status (a line per step), results.jsonl (what judge.py reads), logs/, and results.tar.gz with all of these.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
[ -n "${1:-}" ] || { sed -n '2,13p' "$0"; exit 2; }
mkdir -p "$1/logs" && out=$(cd "$1" && pwd) || exit 1
case ${2:-run} in
    status) cat "$out/status" 2>/dev/null; exit 0 ;;
    stop) p=$(cat "$out/pid" 2>/dev/null) && kill -TERM "$p" && echo "stopping"; exit ;;
    run)
        [ -e "$out/status" ] && { echo "$1 has results already: give another folder"; exit 1; }
        setsid nohup bash "$here/run.sh" "$out" inside > "$out/logs/run.log" 2>&1 < /dev/null &
        echo "started; $0 $1 status says how far it is"; exit 0 ;;
    inside) ;;
    *) echo "what is $2?"; exit 2 ;;
esac
echo $$ > "$out/pid"
trial=${TRIAL:-}; bin=$here/bin; results=$out/results.jsonl
export LD_LIBRARY_PATH="$here/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
commit=$(cat "$here/COMMIT")
now() { date +%s; }
first=$(now); limit=$((first + 60 * ${MINUTES:-40}))
say() { printf '%s  %-8s %s\n' "$(date '+%d %b %H:%M:%S')" "$1" "$2" | tee -a "$out/status"; }
collect() { ( cd "$out" && tar -czf .new.tar.gz status results.jsonl logs 2>/dev/null; mv .new.tar.gz results.tar.gz ); }
# a process and all it started (without ps, which a small image may lack)
tree_of() { local c; for c in $(awk -v p="$1" '{id = $1; sub(/^.*\) /, ""); if ($2 == p) print id}' /proc/[0-9]*/stat 2>/dev/null); do tree_of "$c"; done; echo "$1"; }
stop_tree() { local all; all=$(tree_of "$1"); kill -TERM $all 2>/dev/null; sleep 3; kill -KILL $all 2>/dev/null; }
finish() {
    printf '{"kind": "end", "how": "%s", "seconds": %d}\n' "$1" $(($(now) - first)) >> "$results"
    say end "$1; $((($(now) - first + 30) / 60)) minutes in all. Fetch $out/results.tar.gz and give the computer back"
    collect; exit "$2"
}
child=
trap '[ -n "$child" ] && stop_tree "$child"; finish "stopped from outside" 130' TERM INT

# step NAME SECONDS MOST COMMAND...: about so many seconds, stopped after MOST or at the limit of all. A failure ends everything.
step() {
    local name=$1 about=$2 most=$3 t0 code; shift 3
    case " ${ONLY:-$name} " in *" $name "*) ;; *) return 0 ;; esac
    [ -n "$trial" ] && { about=1; most=900; }
    t0=$(now)
    [ $((t0 + about)) -gt $limit ] && finish "no time left for $name" 1
    [ $((t0 + most)) -gt $limit ] && most=$((limit - t0))
    say "$name" "begins, about $about s"
    "$@" & child=$!
    while kill -0 $child 2>/dev/null; do
        if [ $(($(now) - t0)) -gt "$most" ]; then stop_tree $child; child=; written "$name" 124 "$t0"; finish "FAILED: $name took more than $most s" 1; fi
        sleep 0.5
    done
    wait $child; code=$?; child=
    written "$name" $code "$t0"
    [ $code = 0 ] || finish "FAILED: $name, exit status $code; see logs" 1
    one_digest || finish "FAILED: after $name two runs of the same steps differ" 1
}
written() {
    printf '{"kind": "step", "name": "%s", "exit": %d, "seconds": %d}\n' "$1" "$2" $(($(now) - $3)) >> "$results"
    say "$1" "ended after $(($(now) - $3)) s, exit status $2"; collect
}
# whether all runs of a file, or of a layout and phase, have one digest so far
one_digest() {
    awk '/"digest"/ { match($0, /"(file|layout)": "[^"]*"(, "merged": [0-9]+)?/); name = substr($0, RSTART, RLENGTH); match($0, /"digest": "[^"]*"/); d = substr($0, RSTART, RLENGTH)
        if (name in seen && seen[name] != d) { print name, seen[name], d; bad = 1 } seen[name] = d } END { exit bad }' "$results"
}

look() {
    local bad=0 card ram
    date; grep PRETTY_NAME /etc/os-release; uname -r; nproc; head -3 /proc/meminfo; getconf GNU_LIBC_VERSION
    for p in "$bin"/*; do ldd "$p" | grep "not found" && { echo "$p misses a library"; bad=1; }; done
    ( cd "$here" && sha256sum --quiet -c SUMS ) || { echo "the tar file did not arrive whole"; bad=1; }
    if [ -z "$trial" ]; then
        nvidia-smi --query-gpu=index,name,memory.total,memory.used,driver_version,pstate,clocks.max.sm,power.limit,ecc.mode.current,mig.mode.current --format=csv || return 1
        nvidia-smi topo -m; nvidia-smi topo -p2p r; nvidia-smi nvlink --status | head -30
        card=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | awk '$1 > 1500 {b = 1} END {if (NR != 2) print "not two cards but " NR; if (b) print "a card is in use"}')
        [ -z "$card" ] || { echo "$card"; bad=1; }
        # (a container may have less memory than its computer)
        ram=$(awk '/MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)
        [ -r /sys/fs/cgroup/memory.max ] && ram=$(awk -v r="$ram" '$1 != "max" {m = int($1 / 1073741824); if (m < r) r = m} END {print r}' /sys/fs/cgroup/memory.max)
        echo "$ram GB of memory for the programs"; [ "$ram" -ge 64 ] || { echo "64 are needed"; bad=1; }
    fi
    return $bad
}
# what the whole program says of its cards; that it can use them at all (nvidia-smi can list cards that no program can use)
program() { # WAY...
    local way log
    for way in "$@"; do
        log=$out/logs/program_$way.log
        ROEMER_CARD_COPIES=$way "$bin/roemer" run --rerun --gpus 2 --out "$out/runs_$way" "$here/$short.toml" > "$log" 2>&1 || return 1
        ROEMER_CARD_COPIES=$way "$bin/roemer" check --gpus 2 --measure "$out/logs/numbers_$way.toml" "$here/$short.toml" > "$out/logs/check_$way.log" 2>&1 || return 1
        printf '{"kind": "program", "copies": "%s", "said": "%s"}\n' "$way" "$(grep -m1 -oE "cards 0 and 1 copy directly to each other|cards 0 and 1 copy directly one way only.*|copies between cards 0 and 1 go through.*" "$log" | tr -d '"\\')" >> "$results"
        rm -rf "$out/runs_$way"
    done
}
one_test() { # NAME: a test of the library on two cards, with direct copies
    local t0 verdict=failed log=$out/logs/test_$1.log; t0=$(now)
    NR_ON_CARDS=2 ROEMER_CARD_COPIES=direct "$bin/tests" --exact "$2" --include-ignored --nocapture --test-threads=1 > "$log" 2>&1 && grep -q "^test result: ok. 1 passed" "$log" && verdict=passed
    grep -qi skipped "$log" && verdict=skipped
    printf '{"kind": "test", "name": "%s", "copies": "direct", "verdict": "%s", "seconds": %d}\n' "$1" $verdict $(($(now) - t0)) >> "$results"
    [ $verdict = passed ]
}
tests() {
    local a b ok=0
    one_test copies multi::tests::copies_are_named_and_counted || return 1
    [ -n "$trial" ] && return 0
    one_test moving_boxes multi::tests::boxes_of_black_holes_on_one_to_four_cards & a=$!
    one_test boson_star multi::tests::matter::a_boson_star_on_one_to_four_cards & b=$!
    wait $a || ok=1; wait $b || ok=1; return $ok
}
pair() { # LAYOUT PHASE STEPS CARDS PATHS WAY...
    local layout=$1 phase=$2 steps=$3 cards=$4 paths=$5 way; shift 5
    for way in "$@"; do
        ROEMER_CARD_COPIES=$way "$bin/decomposition_speed" --layout "$layout" --phases "$phase" --steps "$steps" --cards "$cards" --paths "$paths" --no-parts --copying --commit "$commit" --out "$results" >> "$out/logs/pair_${layout}_${phase}_$cards.log" 2>&1 || return 1
    done
}
matter() { # FILE STEPS WAYS(one,2) WAY...
    local file=$1 steps=$2 on=$3 way; shift 3
    for way in "$@"; do
        ROEMER_CARD_COPIES=$way "$bin/matter_speed" "$here/$file.toml" --steps "$steps" --ways "$on" --copying --commit "$commit" --out "$results" >> "$out/logs/${file}_${on//,/_}.log" 2>&1 || return 1
    done
}
counters() { nvidia-smi nvlink -gt d 2>/dev/null | awk '/KiB/ {for (i = 2; i <= NF; i++) if ($i == "KiB") {s += $(i - 1); n++}} END {if (n) print s; else print "null"}'; }
large() { # and what the links of the cards count meanwhile
    local way before
    for way in "$@"; do
        before=$(counters)
        pair "$big" "$big_phase" "$big_steps" 2 blocks "$way" || return 1
        printf '{"kind": "links", "copies": "%s", "kib_before": %s, "kib_after": %s}\n' "$way" "${before:-null}" "$(counters | grep . || echo null)" >> "$results"
    done
}
alone() { # one card each, at the same time
    local a b ok=0
    ( export CUDA_VISIBLE_DEVICES=0; results=$out/logs/alone_0.jsonl; pair "$big" "$big_phase" "$big_steps" 1 blocks direct ) & a=$!
    ( [ -n "$trial" ] || export CUDA_VISIBLE_DEVICES=1; results=$out/logs/alone_1.jsonl; matter "$universe" "$universe_steps" 1 direct && matter "$stars" "$stars_steps" 1 direct ) & b=$!
    wait $a || ok=1; wait $b || ok=1
    cat "$out"/logs/alone_[01].jsonl >> "$results"; return $ok
}

short=short; big=B big_phase=0 big_steps=4; small=R1 small_steps=21; universe=universe_n384 universe_steps=6; stars=stars_n64 stars_steps=3
[ -n "$trial" ] && { short=short_tiny big=tiny big_phase=1 big_steps=2; small=tiny small_steps=2; universe=universe_tiny universe_steps=3; stars=stars_tiny stars_steps=2; }
: > "$results"
printf '{"kind": "start", "commit": "%s", "trial": %s}\n' "$commit" "$([ -n "$trial" ] && echo true || echo false)" >> "$results"
say start "commit ${commit:0:12}, until $(date -d "@$limit" +%H:%M) at the latest"
#    name    about most
look_logged() { look > "$out/logs/computer.txt" 2>&1; }
step look       10   60 look_logged
step program   160  400 program direct refused host
step tests     240  600 tests
step small1     50  150 pair $small 0 $small_steps 1 one,blocks direct
step small2    220  500 pair $small 0 $small_steps 2 blocks host direct refused direct host
step large     370  700 large host direct direct host
step alone     330  700 alone
step universe  240  600 matter $universe $universe_steps 2 host direct
step stars     380  700 matter $stars $stars_steps 2 host direct
finish "everything done" 0
