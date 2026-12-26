#!/bin/bash
# far-spheres/PLAN.md, section 12: the finer pair of both codes, for their own errors; information only
cd ~/runs/far_spheres/other_way || exit 1; export OTHER=~/other-codes/spectre_cce/CceExecutables PY=~/runs/films/venv/bin/python ROEMER=~/runs/far_spheres/edge016/roemer_016 THREADS=2
for p in "8 70" "7 50"; do set -- $p; for t in T2 ours-fine; do bash tools/run.sh ../fine.h5 cce_worldtube_$1 $2 r$2 $t & done; done; wait
echo "ALL_FINE $(date '+%F %T')" >> status
