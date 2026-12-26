#!/bin/bash
# waits for the two older runs to end by themselves, then one probe after the other
A=<SCRATCH>/areas/hydro; cd $A/hyd; mkdir -p $A/old
for i in $(seq 1 120); do grep -q "window 100-200" $A/rest_0.5_200_wenoz_four.txt && grep -q "budget:" $A/drain_5_0.0012_0.5.txt && break; sleep 5; done; sleep 3
mv $A/drain_*.txt $A/rest_1.0_200_*.txt $A/old/ 2>/dev/null
CARGO_TARGET_DIR=$A/target CARGO_BUILD_JOBS=2 nice cargo build --release --offline --bin hyd2 > $A/build2.log 2>&1 || { echo "build failed"; grep -E "^error" -A6 $A/build2.log | head -30; exit 1; }
cp $A/target/release/hyd2 $A/target/release/hyd4; B=$A/target/release/hyd4; export RAYON_NUM_THREADS=2
echo "built $(date +%H:%M)"; nice $B apr > $A/apr.txt 2>&1
for r in "0 0.0012 5 0.5 12" "5 0.0012 5 0.5 12" "0 0 5 0.5 12" "0 0.0012 5 1.0 14" "0 0.009 5 0.5 12" "5 0.009 5 0.5 12"; do set -- $r; HYD_MUT=$1 nice timeout 900 $B drain $2 $3 $4 $5 > $A/drain_$1_$2_$4.txt 2>&1; done; echo "drains $(date +%H:%M)"
for r in "1.0 100 wenoz code 14" "1.0 100 wenoz four 14" "1.0 100 mc code 14" "1.0 100 mc four 14"; do nice timeout 900 $B rest $r > "$A/rest_$(echo $r | tr ' ' '_').txt" 2>&1; done; echo "rest $(date +%H:%M)"
RAYON_NUM_THREADS=1 nice timeout 900 $B perf > $A/perf.txt 2>&1
echo "finished $(date +%H:%M)"
