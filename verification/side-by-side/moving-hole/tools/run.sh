#!/bin/bash
# The runs of ../PLAN.md, coarse first, each code by itself: run.sh check-spectre IMAGE_FOLDER   |   run.sh spectre IMAGE_FOLDER THREADS RUNS   |   run.sh check-roemer FOLDER   |   run.sh roemer FOLDER RUNS
#   IMAGE_FOLDER holds in.sh (runs a command inside SpECTRE's image) and work/moving/<speed>_<grid>/in.yaml (inputs.py's folder spectre)
#   FOLDER holds roemer/<speed>_<grid>.toml; ROEMER = our program with the harmonic start
#   RUNS: "gate" (the hole at rest, first) or "moving" (only when `judge.py FOLDER gate` lets both codes pass)
# "check-" reads every input file and runs nothing. Nothing is deleted; a run with a log is not repeated. A file STOP ends the list after the run in hand.
set -u
what=$1; cd "$2" || exit 1; bad=0
[ "$what" = spectre ] && runs=${4:-} || runs=${3:-}
case "$what $runs" in
  check-*) names=(rest_coarse rest_fine v1_coarse v1_fine);;
  *" gate") names=(rest_coarse rest_fine);;
  *" moving") names=(v1_coarse v1_fine);;
  *) echo "say which runs: gate or moving" >&2; exit 1;;
esac
case $what in
  check-spectre)
    for n in "${names[@]}"; do
      bash in.sh bash -c "cd /work/moving/$n; EvolveGhSingleBlackHole --input-file in.yaml --check-options > options.log 2>&1" && echo "$n accepted" || { echo "$n REFUSED: work/moving/$n/options.log"; bad=1; }
    done; exit $bad;;
  check-roemer)
    for n in "${names[@]}"; do "$ROEMER" check "roemer/$n.toml" || bad=1; done; exit $bad;;
  spectre)
    N=$3; W=work/moving; export CUDA_VISIBLE_DEVICES=
    for n in "${names[@]}"; do
      [ -e $W/STOP ] && { echo "STOPPED $(date '+%F %T')" >> $W/status; exit 0; }
      [ -e "$W/$n/log" ] && continue
      for try in 1 2 3 4 5 6; do   # as for the spinning hole: the program sometimes stops with a memory error in the first second; only then it is started again
        t=$(date +%s); nice -n 19 timeout 6h bash in.sh bash -c "cd /work/moving/$n; EvolveGhSingleBlackHole +p$N --input-file in.yaml > log 2>&1"; e=$?
        { [ $e = 0 ] || grep -q "Simulation time" "$W/$n/log" || [ $(( $(date +%s) - t )) -gt 60 ]; } && break
        mv "$W/$n/log" "$W/$n/log.start$try"
      done
      echo "$n exit $e start $try $(( $(date +%s) - t )) s $(date '+%F %T')" >> $W/status
    done; echo "ALL $runs $(date '+%F %T')" >> $W/status;;
  roemer)
    cd roemer || exit 1
    for n in "${names[@]}"; do
      [ -e STOP ] && { echo "STOPPED $(date '+%F %T')" >> status; exit 0; }
      [ -e "$n.log" ] && continue
      t=$(date +%s); nice -n 19 timeout 6h "$ROEMER" run --out . "$n.toml" > "$n.log" 2>&1; e=$?
      echo "$n exit $e $(( $(date +%s) - t )) s $(date '+%F %T')" >> status
    done; echo "ALL $runs $(date '+%F %T')" >> status;;
  *) echo "check-spectre, spectre, check-roemer or roemer" >&2; exit 1;;
esac
