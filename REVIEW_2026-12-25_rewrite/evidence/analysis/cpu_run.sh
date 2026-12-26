#!/bin/bash
S=<SCRATCH>; A=$S/areas/analysis; cd $A/probe2
CARGO_TARGET_DIR=$S/target_probe CARGO_BUILD_JOBS=2 nice -n 10 cargo build --release --offline > $A/cpu_build.txt 2>&1
cd $A && RAYON_NUM_THREADS=1 nice -n 10 timeout 300 $S/target_probe/release/probe-ana-2 cpu > cpu.txt 2>&1
