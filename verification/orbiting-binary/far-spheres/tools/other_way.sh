#!/bin/bash
# SpECTRE's extraction on the recorded spheres of fine.h5 (far-spheres/PLAN.md, section 11): four runs side by side, one core each
cd ~/runs/far_spheres/other_way || exit 1; export OTHER=~/other-codes/spectre_cce/CceExecutables PY=~/runs/films/venv/bin/python ROEMER=/bin/false
one() { bash tools/run.sh ../fine.h5 cce_worldtube_$1 $2 r$2 $3; }
for p in "8 70" "7 50"; do set -- $p
  one $1 $2 T1 &
  ( for i in $(seq 360); do [ -e r$2/bondiR00$2.h5 ] && { one $1 $2 T3; exit; }; sleep 10; done; echo "r$2: no converted record" >> status ) &
done; wait; echo "ALL $(date '+%F %T')" >> status
