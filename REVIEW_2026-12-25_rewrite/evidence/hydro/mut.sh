#!/bin/bash
A=<SCRATCH>/areas/hydro; cd $A/open
CARGO_TARGET_DIR=$A/target_test CARGO_BUILD_JOBS=2 nice cargo test --release --offline --lib --features internals --no-run > $A/mut_build.log 2>&1
T=$(grep -o "/[^ )]*deps/numerical_relativity-[0-9a-f]*" $A/mut_build.log | tail -1); [ -z "$T" ] && T=$A/$(grep -o "target_test/release/deps/numerical_relativity-[0-9a-f]*" $A/mut_build.log | tail -1)
echo "binary $T" > $A/mut.txt
for m in 0 1 2 3; do HYD_MUT=$m RAYON_NUM_THREADS=1 timeout 900 nice $T hydro::fluid run::systems star tov --test-threads=2 > $A/mut_$m.log 2>&1; echo "HYD_MUT=$m: exit $? $(grep '^test result' $A/mut_$m.log)" >> $A/mut.txt; grep "FAILED$\|^test .*FAILED" $A/mut_$m.log | head -12 >> $A/mut.txt; done
echo done >> $A/mut.txt
