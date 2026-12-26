#!/bin/bash
# link_case.sh PORT STEPS MOVES MODE...: a second, the relay and a first; what each says and how the processes end
A=<SCRATCH>/areas/multi; P=$1; STEPS=$2; MOVES=$3; shift 3
export NR_EMULATE_THREADS=1 RAYON_NUM_THREADS=1 NR_EMULATE_DEVICES=2 RUST_BACKTRACE=0
D=$(mktemp -d $A/case.XXXX)
nice timeout -k 5 ${LIMIT:-280} $A/probe2.bin second 127.0.0.1:$P 127.0.0.1 $AGAIN > $D/second 2>&1 & SP=$!
for i in $(seq 100); do grep -q "listening" $D/second && break; sleep 0.1; done
python3 $A/relay.py $((P+1)) $P "$@" > $D/relay 2>&1 & RP=$!
for i in $(seq 100); do grep -q "ready" $D/relay && break; sleep 0.1; done
nice timeout -k 5 ${LIMIT:-280} $A/probe2.bin first 127.0.0.1:$((P+1)) $STEPS $MOVES > $D/first 2>&1; F=$?
for i in $(seq 200); do kill -0 $SP 2>/dev/null || break; [ -n "$AGAIN" ] && [ $i -gt 30 ] && break; sleep 0.1; done
if kill -0 $SP 2>/dev/null; then echo "the second still runs"; kill $SP; fi
wait $SP; Q=$?; kill $RP 2>/dev/null
echo "== $* : first exit $F, second exit $Q"; tail -${LINES_OF:-3} $D/first | cut -c1-300; sed 's/^/    second: /' $D/second | tail -${LINES_OF:-3} | cut -c1-330; cat $D/relay | tail -4
rm -r $D
