#!/bin/bash
# waits for the build of the copy with wrong versions, then runs the tests that use each changed function; also builds the Python module from the same copy
S=<SCRATCH>; A=$S/areas/analysis; export RAYON_NUM_THREADS=1
for i in $(seq 1 200); do grep -q "Executable\|^error" $A/mut_build.txt && break; sleep 10; done
T=$(grep Executable $A/mut_build.txt | sed 's/.*(\(.*\))/\1/' | head -1); case $T in /*) ;; *) T=$A/mut/$T;; esac
cd $A/mut && (PYO3_BUILD_EXTENSION_MODULE=1 CARGO_TARGET_DIR=$S/target_ana_mut CARGO_BUILD_JOBS=2 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_OPT_LEVEL=3 CARGO_PROFILE_RELEASE_DEBUG=0 nice -n 10 cargo build --release --offline -p numerical-relativity-python > $A/py_build.txt 2>&1 &)
cd $A/mut/solver; $T --list 2>/dev/null | grep ": test" | sed 's/: test//' > $A/all_tests.txt
P="analysis::psi4::tests"; W="analysis::waveforms::tests"; H="analysis::horizon::tests"; Z="z4c_grid::tests::psi4"; J="z4c_grid::tests::adm"
C="cce::tests"
run() { k=$1; shift; s=$(date +%s); o=$(ANA_MUT=$k nice -n 10 timeout 900 $T "$@" --test-threads=1 2>&1); r=$?; echo "mutation $k | $(echo "$o" | grep '^test result' | cut -c1-80) | exit $r | $(( $(date +%s) - s )) s | failed: $(echo "$o" | grep '^test .*FAILED' | sed 's/^test \(.*\) \.\.\. FAILED/\1/' | tr '\n' ' ')" >> $A/mut_results.txt; }
: > $A/mut_results.txt
run 0 $P $W $Z $J analysis::sphere::tests analysis::fields_output
for k in 1 2 3 9 10; do run $k $P $W $Z analysis::sphere::tests; done
run 4 $P $Z; for k in 5 6 7 8 15 16; do run $k $W; done; run 14 $J z4c_grid::tests::komar; run 20 analysis::fields_output
run 0 $H; for k in 11 12 13 17 18 19 21; do run $k $H; done
echo done >> $A/mut_results.txt
