#!/bin/bash
# Section 8 of ../PLAN.md: run_map.sh RUNS_FOLDER THREADS (processor only, lowest priority)
cd "$1" || exit 1; N=$2; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= OMP_NUM_THREADS=$N
A=${ATHENA:-$HOME/other-codes/build_cx/bin/athena}
for h in 0.75 0.5; do r=map_wenoz_$h; mkdir "$r" || exit 1
  python3 - wenoz_$h/t.inp $r/t.inp <<'P'
import re, sys
s = open(sys.argv[1]).read(); a, b = s.split("<output4>")
assert b.count("dt = 25") == 1
b = b.replace("dt = 25", "dt = 0.75\nx3_slice = 0.1"); a, n = re.subn(r"(?m)^(tlim\s*=\s*)\S+", r"\g<1>40", a); assert n == 1
open(sys.argv[2], "w").write(a + "<output4>" + b)
P
  (cd $r && nice -n 19 timeout 2h "$A" -i t.inp mesh/num_threads=$N > log 2>&1); echo "$r exit $? $(date '+%F %T')" >> status_map
done; echo "ALL $(date '+%F %T')" >> status_map
