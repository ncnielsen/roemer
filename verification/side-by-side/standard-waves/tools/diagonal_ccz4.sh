#!/bin/bash
# diagonal_ccz4.sh FOLDER EXAMPLES THREADS: check 3 of ../../../new-checks-0.16b (a gauge wave along the diagonal) with CCZ4, by ../PLAN.md, section 15.
# The runs are those of its run.sh, with ccz4 in place of z4c; its judge.py is used as it stands. The verdict goes to FOLDER/verdict.txt.
# EXAMPLES: the folder with Roemer's example program new_checks_b, as for second_round.sh.
# FROM=FOLDER of second_round.sh: takes its two diagonal runs, if they were made with the same program.
# Started again it goes on: a run that has ended stays, another begins again. TINY=1: a trial of 0.02 crossing times, not judged.
set -u; here=$(cd "$(dirname "$0")" && pwd); judge=$here/../../../new-checks-0.16b/judge.py; [ -f "$judge" ] || { echo "not there: $judge"; exit 2; }
[ $# = 3 ] || { sed -n 2,6p "$0"; exit 2; }
case $3 in ''|*[!0-9]*|0) echo "THREADS: a number from 1 on"; exit 2;; esac
mkdir -p "$1/check3"; D=$(cd "$1" && pwd); P=$(cd "$2" && pwd)/new_checks_b; N=$3; TINY=${TINY:-}; [ -x "$P" ] || { echo "not there: $P"; exit 2; }
exec 9> "$D/lock"; flock -n 9 || { echo "already running in $D"; exit 2; }
hash=$(sha256sum "$P" | cut -c1-16); kind="$([ -n "$TINY" ] && echo trial || echo full) $hash"
if [ -e "$D/kind" ]; then [ "$(cat "$D/kind")" = "$kind" ] || { echo "$D belongs to another program or to a trial: another folder is needed"; exit 2; }; else echo "$kind" > "$D/kind"; fi
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=; if [ -n "$TINY" ]; then end=0.02 every=0.01; else end=100 every=1; fi
say() { echo "$* $(date '+%F %T')" | tee -a "$D/status"; }
run() { local f=$D/check3/$2_a$3_rho$4.csv; [ -e "$f" ] && return          # THREADS axis|diagonal AMPLITUDE RHO
  local o=${FROM:-}/roemer/diagonal_$4
  if [ -z "$TINY" ] && [ -n "${FROM:-}" ] && [ $2 = diagonal ] && [ $3 = 0.1 ] && [ -e "$o.done" ] && [[ $(cat "$FROM/kind") = "full $hash "* ]]; then cp "$o.csv" "$f"; say "$2 $3 $4 taken from $FROM"; return; fi
  say "$2 $3 $4 start"
  RAYON_NUM_THREADS=$1 nice -n 19 "$P" $([ $2 = diagonal ] && echo diagonal-xz || echo axis) ccz4 $3 $4 $end $every > "$f.part" && mv "$f.part" "$f"; say "$2 $3 $4 exit $?"; }
for rho in 1 2 3; do for a in 0.1 0.01; do run $N diagonal $a $rho; run 1 axis $a $rho; done; done
if [ -n "$TINY" ]; then echo "a trial: nothing is judged"; else python3 -I "$judge" 3 "$D" | tee "$D/verdict.txt"; fi
