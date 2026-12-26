#!/bin/bash
# As run_long2.sh, but without the four-cell half of ours (D126): run_long3.sh FOLDER THREADS RUN...
set -u
D=$1; N=$2; shift 2
HERE=$(cd "$(dirname "$0")" && pwd); OURS=${OURS:?the example star_side_by_side}; OTHER=${OTHER:?folder with build_match and build_cx}
PY=${PY:-python3}; export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
$PY -B "$HERE/inputs.py" "$D"
for r in "$@"; do
  c="$D/$r"; [ -e "$c/done" ] && continue
  case $r in
    gate) k="h=0.5 t=20";; gate-fixed) k="h=0.5 t=20 mode=cowling";;
    trace) k="h=0.5 t=1 fine=0 until=1 all=1";;
    F1) k="h=0.5 mode=cowling";; F2) k="h=0.375 t=500 mode=cowling";; F3) k="h=0.5 mode=cowling rec=wenoz";;
    C1) k="h=0.5";; C2) k="h=0.375 t=500";; C3) k="h=0.5 rec=wenoz";; P1) k="h=0.43125 half=13.8";; *) k="";;
  esac
  case $r in O*|P2) b=build_cx;; *) b=build_match;; esac
  [ -n "$k" ] && k="$k coldk=100" # the thin gas's pressure as in the other code (PLAN.md, section 6)
  case $r in C*) k="$k film=5";; esac # one plane, for pictures
  if [ -n "$k" ]; then RAYON_NUM_THREADS=4 nice -n 19 timeout 20h "$OURS" "$c/ours" $k > "$c/ours.log" 2>&1 & else true & fi
  o=$!
  last=$(ls "$c"/star.[0-9]*.rst 2>/dev/null | tail -1)
  if [ -n "$last" ]; then a=(-r "$last"); else a=(-i t.inp); fi
  (cd "$c" && OMP_NUM_THREADS=$N nice -n 19 timeout 20h "$OTHER/$b/bin/athena" "${a[@]}" mesh/num_threads=$N >> theirs.log 2>&1); e=$?
  wait $o; f=$?; 
  echo "$r theirs exit $e, ours exit $f, $(date '+%F %T')" | tee -a "$D/status"
  [ $e = 0 ] && [ $f = 0 ] && touch "$c/done"
done
