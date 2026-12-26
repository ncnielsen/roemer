#!/bin/bash
# one line per (wrong version, tests that use the changed function): two at a time, the quick ones first
S=<SCRATCH>; A=$S/areas/analysis; export RAYON_NUM_THREADS=1
T=$(find $S/target_ana_mut/release/build/numerical-relativity -name "numerical_relativity-*" -type f -perm -u+x | head -1); export T A
one() { k=$1; shift; s=$(date +%s); o=$(cd $A/mut/solver; ANA_MUT=$k nice -n 10 timeout 1200 $T "$@" --test-threads=1 2>&1); r=$?; echo "version $k | $* | $(echo "$o" | grep '^test result' | sed 's/;.*measured.*//' | cut -c1-70) | exit $r | $(( $(date +%s) - s )) s | failed: $(echo "$o" | grep '^test .*FAILED' | sed 's/^test \(.*\) \.\.\. FAILED/\1/' | tr '\n' ' ')" >> $A/mut_results.txt; }
export -f one; : > $A/mut_results.txt
W=analysis::waveforms::tests; P=analysis::psi4::tests; H=analysis::horizon::tests; Z=z4c_grid::tests::psi4
{ for k in 5 6 7 8 15 16 1 2 3; do echo "$k $W"; done; echo "20 analysis::fields_output"; echo "14 z4c_grid::tests::adm z4c_grid::tests::komar"; echo "9 analysis::sphere::tests"; for k in 1 2 3 4 9 10; do echo "$k $P"; done; for k in 10 9 1 2 3; do echo "$k $Z"; done; for k in 19 17 11 12 13 18 21; do echo "$k $H"; done; echo "0 $W $P $Z $H analysis::sphere::tests analysis::fields_output"; } | xargs -P 2 -I{} bash -c 'one {}'
echo done >> $A/mut_results.txt
