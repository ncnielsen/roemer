#!/bin/bash
# The runs of PLAN.md, one after the other: run.sh FOLDER THREADS RUN... (first `gate gate-fixed`, judged by hand; then
# C1 F1 C3 F3 C2 F2 O1 O2 P1 P2). Each: the other code on THREADS threads, ours beside it on 4, twice (the metric at the faces from two cells and from four). A run that has ended is not repeated.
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
  if [ -n "$k" ]; then RAYON_NUM_THREADS=4 nice -n 19 timeout 20h "$OURS" "$c/four" $k face=four_point > "$c/four.log" 2>&1 & else true & fi
  q=$!
  n=
  if [ $r = C2 ]; then RAYON_NUM_THREADS=4 nice -n 19 timeout 20h "$OURS" "$c/new" $k rec=wenoz face=four_point > "$c/new.log" 2>&1 & n=$!; fi # D104
  last=$(ls "$c"/star.[0-9]*.rst 2>/dev/null | tail -1)
  if [ -n "$last" ]; then a=(-r "$last"); else a=(-i t.inp); fi
  (cd "$c" && OMP_NUM_THREADS=$N nice -n 19 timeout 20h "$OTHER/$b/bin/athena" "${a[@]}" mesh/num_threads=$N >> theirs.log 2>&1); e=$?
  wait $o; f=$?; wait $q; g=$?; w=0; [ -n "$n" ] && { wait $n; w=$?; }
  echo "$r theirs exit $e, ours exit $f, four cells exit $g, WENO-Z with four (C2 only) exit $w, $(date '+%F %T')" | tee -a "$D/status"
  [ $e = 0 ] && [ $f = 0 ] && [ $g = 0 ] && [ $w = 0 ] && touch "$c/done"
done
