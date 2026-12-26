#!/bin/bash
A=<SCRATCH>/areas/run; O=$A/out; B=<TARGET>/release/probe-run-1; P="nice -n 10 $B"; export RAYON_NUM_THREADS=1; cd $A
echo "## crc"; $P crc 128
echo "## ckspeed"; $P ckspeed 128 $O/speed
echo "## library Simulation"; timeout 110 $P sim $O/sim 2>&1
echo "## no effect, exact"; rm -rf $O/att; while IFS=$'\t' read -r l b o n; do timeout 60 $P one "$l" files/$b.toml "$o" "$n" $O/att 2>/dev/null | tail -1; done < lists/noeffect3.txt | cut -c1-230
echo "## adaptive"; timeout 118 $P resume files/p_ad2.toml $O/kind 2,3,1 2>&1 | cut -c1-400
echo "## waves columns"; $P run files/p_waves.toml $O/wv r | tail -1; $P show $O/wv/r.h5 | cut -c1-300 | grep -v timing
echo DONE
