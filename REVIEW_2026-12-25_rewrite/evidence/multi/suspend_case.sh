#!/bin/bash
# suspend_case.sh PORT WHO SECONDS: a run over localhost; WHO (first|second) is stopped (SIGSTOP) for SECONDS once steps are under way, then continued.
A=<SCRATCH>/areas/multi
export NR_EMULATE_THREADS=1 RAYON_NUM_THREADS=1 NR_EMULATE_DEVICES=2 RUST_BACKTRACE=0
D=$(mktemp -d $A/suspend.XXXX)
nice -n 15 $A/probe2.bin second 127.0.0.1:$1 127.0.0.1 > $D/second 2>&1 & s=$!
until grep -q listening $D/second; do sleep 0.1; done
nice -n 15 $A/probe2.bin first 127.0.0.1:$1 ${STEPS:-12} 1 > $D/first 2>&1 & f=$!
until grep -qi "step\|built\|describe\|blocks" $D/first || ! kill -0 $f 2>/dev/null; do sleep 0.1; done
sleep ${4:-4}
[ $2 = first ] && p=$f || p=$s
t0=$(date +%s.%N); since() { echo "$(date +%s.%N) - $t0" | bc | cut -c1-5; }
kill -STOP $p; echo "== $2 stopped for $3 s"
other=$([ $2 = first ] && echo $s || echo $f)
( while kill -0 $other 2>/dev/null; do sleep 0.1; done; echo "  the other one had ended $(since) s after the stop" ) & w=$!
sleep $3; kill -CONT $p 2>/dev/null; echo "  continued"
( sleep ${LIMIT:-45}; kill -0 $p 2>/dev/null && { echo "  STILL RUNNING 45 s after it went on"; kill $p $other 2>/dev/null; } ) & g=$!
wait $f; ef=$?; wait $s; es=$?; echo "  both over $(since) s after the stop: first exit $ef, second exit $es"; pkill -P $g 2>/dev/null; kill $g 2>/dev/null; wait $w
echo "  first:  $(tail -1 $D/first | cut -c1-260)"; echo "  second: $(tail -1 $D/second | cut -c1-260)"
