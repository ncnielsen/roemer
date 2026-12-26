#!/bin/bash
A=<SCRATCH>/areas/run; O=$A/out; B=<TARGET>/release/probe-run-1; P="nice -n 10 $B"; export RAYON_NUM_THREADS=1; cd $A
echo "## cli"; bash cli.sh 2>&1 | cut -c1-330
rm -rf $O/att/base_p_h2
for L in attack2 noeffect; do echo "## $L"; ( ulimit -v 6000000; while IFS=$'\t' read -r l b o n; do timeout 40 $P one "$l" files/$b.toml "$o" "$n" $O/att 2>/dev/null | tail -1; r=${PIPESTATUS[0]}; [ $r -ne 0 ] && echo "$l: exit status $r"; done < lists/$L.txt ) | cut -c1-340; done
echo DONE
