#!/bin/bash
S=<SCRATCH>; A=$S/areas/analysis; export RAYON_NUM_THREADS=1; cd $A/mut/solver
export CARGO_TARGET_DIR=$S/target_ana_mut CARGO_BUILD_JOBS=2 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_OPT_LEVEL=3 CARGO_PROFILE_RELEASE_DEBUG=0
nice -n 10 cargo test --release --offline -p numerical-relativity --lib --no-run > $A/mut22_build.txt 2>&1 || { echo "build failed" > $A/mut22.txt; exit 1; }
T=$(grep -o '/[^ ()]*numerical_relativity-[0-9a-f]*' $A/mut22_build.txt | tail -1); echo "binary $T" > $A/mut22.txt
for t in analysis::psi4::tests analysis::fields_output z4c_grid::tests::psi4; do
  o=$(ANA_MUT=22 nice -n 10 timeout 1200 $T $t --test-threads=1 2>&1); r=$?
  echo "version 22 | $t | $(echo "$o" | grep '^test result' | cut -c1-90) | exit $r | failed: $(echo "$o" | grep '^test .*FAILED' | cut -c1-120 | tr '\n' ' ')" >> $A/mut22.txt
done
echo finished >> $A/mut22.txt
