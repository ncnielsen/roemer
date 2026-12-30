#!/bin/bash
# The release tests of 0.18 that need the RTX 4090, and the long tests of the processor. Copy to ~/runs/ on that computer.
#
#   card0180.sh COMMIT              build, wait for a free card, run every part, one after another
#   card0180.sh COMMIT PART ...     only these parts, in this order: new options golden runfiles gpu integration long timed cost sets
#                                  ("sets" runs only when it is named)
#   card0180.sh COMMIT list         build, then print which tests of the GPU suite run four at a time, alone, last and in "long"
#
# Several computers share the work: GPU_SHARD=1/2 runs the first of every two tests of "gpu", LONG_SHARD=2/2 the second of every two of "long".
# ROEMER_NVRTC=FOLDER: NVIDIA's run-time compiler, on a computer without it.
#
# COMMIT must be on GitHub, written in full or short. Results: ~/runs/card0180/ ; one line for each part in ~/runs/card0180/status.
# A part that fails does not stop the others. A part that has "exit 0" in the status for this commit is not run again; for another
# commit move ~/runs/card0180 away first. Nothing here writes checkpoints for later use: a part that was cut off begins anew.
#
# The order puts first what is most likely to fail and what is short:
#   new          the test program of an extension: a run file with matter of a user's own (crate roemer)
#   options      the eight test programs that compare options and observers of run files
#   golden       the regression tests on the card
#   runfiles     run files on both devices
#   published    the comparisons with papers that need a card, 3.5 hours
#   gpu          the GPU suite with its ignored tests, four at a time, tests unknown to 0.17 first; without those of "timed", "cost" and "sets"
#   integration  benchmarks/regression/run.sh
#   (long        the long tests of the processor begin beside "new" and need no card; the parts below wait for their end)
#   timed        the tests of the GPU suite that measure a time or need the card to themselves, one after another
#   cost         cost_of_matter, last and alone, with a load below 6; one repeat if it fails, as in 0.16
#   sets         printed_equations_give_the_same_bits_for_every_set_of_options: all 960 sets of options, in four parts side by side; hours
export LC_ALL=C; . ~/.cargo/env
C=$1; shift; [ -n "$C" ] || { echo "usage: card0180.sh COMMIT [PART ...]"; exit 1; }
O=~/runs/card0180; S=$O/status; D=$O/src; mkdir -p $O; cd $O || exit 1
exec 9> $O/lock; flock -n 9 || { echo "card0180.sh runs already"; exit 1; }
say() { echo "$* $(date '+%F %T')" >> $S; }

# the source and the programs, beside other work
G="cargo test --release -p roemer-gpu"
export CARGO_TARGET_DIR=$O/target
if [ ! -s built ]; then
    say "build start $C"
    [ -d $D ] || git clone -q https://github.com/ncnielsen/roemer.git $D || { say "build FAILED clone"; exit 1; }
    (cd $D && git fetch -q origin && git checkout -q $C) || { say "build FAILED: no commit $C on GitHub"; exit 1; }
    (cd $D && nice -n 5 cargo build --release -j 6 -p roemer && nice -n 5 $G -j 6 --no-run && nice -n 5 cargo test --release -j 6 -p roemer --test release_regression --test scalar_field_extension --no-run) > build.log 2>&1 9>&- || { say "build FAILED, see build.log"; exit 1; }
    (cd $D && CARGO_TARGET_DIR=$O/target_emulated nice -n 5 $G -j 6 --features emulate --lib --no-run) > build_emulated.log 2>&1 9>&- || { say "build FAILED, see build_emulated.log"; exit 1; }
    program() { grep -oE "unittests src/lib.rs \([^)]*\)" $1 | tail -1 | sed 's/.*(//; s/)//'; }
    program build.log > lib_card; program build_emulated.log > lib_emulated
    [ -x "$(cat lib_card)" ] && [ -x "$(cat lib_emulated)" ] || { say "build FAILED: a test program is not found"; exit 1; }
    git -C $D rev-parse HEAD > built; say "build done $(cat built)"
fi
H=$(cat built); case $H in $C*) ;; *) echo "$O was built from $H, not from $C: move it away first"; exit 1;; esac
export X=$(cat lib_card) XE=$(cat lib_emulated) O S
export LD_LIBRARY_PATH=${ROEMER_NVRTC:+$ROEMER_NVRTC:}$(cd $D && rustc --print sysroot)/lib CUDA_CACHE_MAXSIZE=4294967296   # 4 GB: with 1 GB the driver compiled kernels again and again in 0.15

# which test runs where. Left out: nothing of the GPU suite but SETS, which has a part of its own. "golden_cards" and "golden_computers" belong to the emulated suite
ALONE='multi::(planner|model|link|parts|machine|stage|measure|cuts)::|multi::pair::tests::(the_|a_|both|two_computers_are_measured)|cost|speed|throughput|_ms$|less_than_200_ms'
COST=multi::star::tests::cost::cost_of_matter
SETS=printed_equations_tests::printed_equations_give_the_same_bits_for_every_set_of_options
$X --list --include-ignored 2> /dev/null | sed -n 's/: test$//p' | sort > all
[ -s all ] || { say "FAILED: the GPU suite lists no tests"; exit 1; }
known=~/runs/card017/all; [ -s $known ] || known=/dev/null
grep -vxF $COST all | grep -E "$ALONE" > timed.list
grep -vE "$ALONE" all | grep -vxF -e $COST -e $SETS > rest
LONG="whole_matrix|every_|before_a_merge|two_computers"
{ grep -vxFf $known rest; grep -xFf $known rest | grep -E "$LONG"; grep -xFf $known rest | grep -vE "$LONG"; } > four.list
$XE --list --ignored multi:: 2> /dev/null | sed -n 's/: test$//p' | grep -vE "the_second_process|_in_50_ms|parts_of_a_step|marks_on_real_cards|cost_of_matter|less_than_200_ms|boxes_of_the_card_test_divide" > long.all
{ grep pair:: long.all; grep -v pair:: long.all; } > long.list     # the longest first
[ "$(cat four.list timed.list | wc -l)" = "$(($(wc -l < all) - 2))" ] || { say "FAILED: the lists do not add up"; exit 1; }
shard() { [ -z "$2" ] || { awk -v k=${2%/*} -v n=${2#*/} 'NR % n == k % n' $1 > $1.part && mv $1.part $1; }; }   # FILE K/N
shard four.list "$GPU_SHARD"; shard long.list "$LONG_SHARD"
if [ "$1" = list ]; then wc -l all four.list timed.list long.list; echo "--- timed"; cat timed.list; echo "--- cost"; echo $COST; echo "--- sets, only when named"; echo $SETS; echo "--- long"; cat long.list; exit 0; fi

# every test program of the GPU crate has its place; the last two belong to the emulated suite
OPTIONS="outer_edge_on_the_card join_order_on_the_card fuka_hole_on_the_card horizon_search_start_on_the_card worldtube_on_the_card algebraic_on_the_card chi_floor_on_the_card dissipation_weight_on_the_card"
[ "$(printf '%s\n' $OPTIONS golden_gpu run_files_on_both_devices published_comparisons stationary_trumpet golden_cards golden_computers | sort)" = "$(cd $D/gpu/tests && ls *.rs | sed 's/\.rs$//' | sort)" ] ||
    { say "FAILED: gpu/tests holds a program that has no part, or lacks one"; exit 1; }

# one test by itself: NAME KIND; its own log, one line in KIND.results
one() {
    local f=$O/$2/${1//::/.}.$2.log s=$(date +%s) r=FAILED
    "$X" --exact "$1" --include-ignored --nocapture --test-threads 1 > $f 2>&1
    grep -q "test result: ok. 1 passed" $f && r=ok
    echo "$1 $r $(($(date +%s) - s)) s, ended $(date +%T)" >> $O/$2.results
}
one_long() {
    local f=$O/long/${1##*::}.log s=$(date +%s) r=FAILED
    "$XE" --exact "$1" --ignored --nocapture --test-threads 1 > $f 2>&1
    grep -q "test result: ok. 1 passed" $f && r=ok
    echo "$1 $r $(($(date +%s) - s)) s, ended $(date +%T)" >> $O/long.results
}
export -f one one_long
passed() { grep -c " ok " $1.results 2> /dev/null; }
todo() { [ $# = 0 ] && set -- $ALL; echo " $* "; }
ALL="new options golden runfiles published gpu integration long timed cost"; T=$(todo "$@")
for p in $T; do case " $ALL sets " in *" $p "*) ;; *) echo "no part $p"; exit 1;; esac; done
wanted() { case "$T" in *" $1 "*) ;; *) return 1;; esac; ! grep -q "^$1 exit 0 " $S; }

# a part of whole test programs: NAME COMMAND...
part() {
    local n=$1; shift; wanted $n || return
    free; say "$n start"; (cd $D && NR_REQUIRE_GPU=1 "$@") > $n.log 2>&1 9>&-; local e=$?
    say "$n exit $e ($(grep "^test result" $n.log | awk '{p += $4; f += $6} END {print p + 0 " passed, " f + 0 " failed"}'))"
}
# the card counts as free when three looks, 20 s apart, find no program on it
free() {
    local k=0 told=
    while [ $k -lt 3 ]; do
        if [ -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)" ]; then k=$((k + 1)); else k=0; [ -n "$told" ] || { say "waiting for the card"; told=1; }; fi
        [ $k = 3 ] || sleep 20
    done
}
quiet() {   # up to 3 hours for a load below 6
    for i in $(seq 360); do awk '{exit !($1 < 6)}' /proc/loadavg && return 0; sleep 30; done; return 1
}

# the long tests of the processor: no card, 3 at a time with 6 threads each, behind all other work
if wanted long; then
    mkdir -p long; : > long.results; say "long start $(wc -l < long.list) tests${LONG_SHARD:+ (share $LONG_SHARD)}"
    ( export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=6 NR_EMULATE_THREADS=6; cd $D/gpu
      xargs -P 3 -I{} nice -n 19 bash -c 'one_long {}' < $O/long.list
      k=$(grep -c " ok " $O/long.results); n=$(wc -l < $O/long.list)
      echo "long exit $([ $k = $n ] && echo 0 || echo 1) ($k of $n passed) $(date '+%F %T')" >> $S ) 9>&- &
    LONG_PID=$!
fi

part new cargo test --release -p roemer --test scalar_field_extension -- --test-threads 1
part options $G --no-fail-fast $(printf -- "--test %s " $OPTIONS) -- --test-threads 1
part golden $G --test golden_gpu -- --test-threads 1
part runfiles $G --test run_files_on_both_devices -- --test-threads 1
part published $G --test published_comparisons --test stationary_trumpet -- --test-threads 1 --include-ignored

if wanted gpu; then
    mkdir -p four again; : > four.results; : > again.results
    free; say "gpu start $(wc -l < four.list) tests${GPU_SHARD:+ (share $GPU_SHARD)}, four at a time"
    (cd $D/gpu && export NR_REQUIRE_GPU=1 RAYON_NUM_THREADS=4 && xargs -P 4 -I{} bash -c 'one {} four' < $O/four.list) 9>&-
    # a test that failed in company once by itself; both results stay
    sed -n 's/ FAILED .*//p' four.results > again.list
    while read -r n; do (cd $D/gpu && NR_REQUIRE_GPU=1 RAYON_NUM_THREADS=12 one $n again) < /dev/null 9>&-; done < again.list
    w=$(wc -l < four.list); k=$(($(passed four) + $(passed again)))
    say "gpu exit $([ $k = $w ] && echo 0 || echo 1) ($k of $w passed, $(wc -l < again.list) of them repeated by themselves: $(tr '\n' ' ' < again.list))"
fi

part integration benchmarks/regression/run.sh

[ -n "$LONG_PID" ] && { case "$T" in *" timed "*|*" cost "*) say "waiting for the long tests";; esac; wait $LONG_PID; }

if wanted timed; then
    mkdir -p timed; : > timed.results; free; quiet || say "timed: the processor is NOT quiet, load $(cut -d' ' -f1 /proc/loadavg)"
    say "timed start $(wc -l < timed.list) tests"
    while read -r n; do (cd $D/gpu && NR_REQUIRE_GPU=1 RAYON_NUM_THREADS=12 one $n timed) < /dev/null 9>&-; done < timed.list
    w=$(wc -l < timed.list); k=$(passed timed)
    say "timed exit $([ $k = $w ] && echo 0 || echo 1) ($k of $w passed$(sed -n "s/^\(.*\) FAILED .*/; failed: \1/p" timed.results | tr -d "\n"))"
fi

if wanted cost; then
    e=1
    for try in cost cost_repeat; do
        free
        quiet || { say "cost NOT RUN: load $(cut -d' ' -f1 /proc/loadavg) after 3 hours, below 6 asked"; break; }
        mkdir -p $try; : > $try.results; say "$try start, load $(cut -d' ' -f1 /proc/loadavg)"
        (cd $D/gpu && NR_REQUIRE_GPU=1 RAYON_NUM_THREADS=12 one $COST $try) 9>&-
        [ "$(passed $try)" = 1 ] && { e=0; break; }
    done
    say "cost exit $e ($([ $e = 0 ] && echo "passed in $try" || echo "not passed"))"
fi
if wanted sets; then
    mkdir -p sets; rm -f sets/*.log; free; say "sets start"
    for k in 0 1 2 3; do
        (cd $D/gpu && NR_REQUIRE_GPU=1 NR_PART=$k NR_PARTS=4 RAYON_NUM_THREADS=4 "$X" --exact $SETS --include-ignored --nocapture --test-threads 1 > $O/sets/$k.log 2>&1) 9>&- &
        pids[$k]=$!
    done
    wait ${pids[@]}; k=$(grep -l "test result: ok. 1 passed" sets/*.log | wc -l)
    say "sets exit $([ $k = 4 ] && echo 0 || echo 1) ($k of 4 parts passed)"
fi
say "DONE $H"
