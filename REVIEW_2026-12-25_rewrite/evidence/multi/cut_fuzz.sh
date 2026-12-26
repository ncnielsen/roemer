#!/bin/bash
# cut_fuzz.sh COUNT SEED: cut the cable after a random number of bytes; one line per case, with every panic
A=<SCRATCH>/areas/multi; RANDOM=$2
export LINES_OF=40 LIMIT=100
for i in $(seq $1); do
  d=$((RANDOM % 3)); case $((RANDOM % 3)) in 0) n=$((RANDOM % 12000));; 1) n=$(( (RANDOM * 32768 + RANDOM) % 6000000 ));; *) n=$(( (RANDOM * 32768 + RANDOM) % 45000000 ));; esac
  out=$($A/link_case.sh $((47200 + 2 * (i % 50))) 3 1 cut $d $n 2>&1)
  echo "$i cut $d $n: $(echo "$out" | grep '^== ' | sed 's/.*: first/first/') | $(echo "$out" | grep 'the first ended' | cut -c1-230) | $(echo "$out" | grep -A1 'panicked at' | tr '\n' ' ' | cut -c1-400)"
done
