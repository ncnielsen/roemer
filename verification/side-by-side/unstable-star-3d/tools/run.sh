#!/bin/bash
# The runs of ../PLAN.md in their order: run.sh FOLDER THREADS [RUN...]. Processor only, lowest priority. A run that has ended is not repeated; one that was ended goes on from its last restart file.
set -u
D=$1; N=$2; shift 2; HERE=$(cd "$(dirname "$0")" && pwd); OTHER=${OTHER:?folder with build_match and build_cx}
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= OMP_NUM_THREADS=$N
[ $# = 0 ] && set -- m025 m020 o025
[ -e "$D/m025/t.inp" ] || ${PY:-python3} -B "$HERE/inputs.py" "$D"
for r in "$@"; do
  c="$D/$r"; [ -e "$c/done" ] && continue
  b=build_cx # four ghost layers: with three the code does not run on levels (star-two-levels, 5b)
  last=$(ls "$c"/star.[0-9]*.rst 2>/dev/null | tail -1); if [ -n "$last" ]; then a=(-r "$last"); else a=(-i t.inp); fi
  (cd "$c" && nice -n 19 timeout 60h "$OTHER/$b/bin/athena" "${a[@]}" mesh/num_threads="$N" >> log 2>&1); e=$?
  echo "$r exit $e $(date '+%F %T')" >> "$D/status"; [ $e = 0 ] && touch "$c/done"
done; echo "ALL $(date '+%F %T')" >> "$D/status"
