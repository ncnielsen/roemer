#!/bin/bash
# The runs of ../PLAN_r30.md on one recorded sphere: r30_run.sh RUN.h5 SERIES RADIUS FOLDER             (one core for theirs, THREADS for ours)
# ROEMER = our program with the output `--stages FILE` (still to be built, see the plan), OTHER = the other code's folder CceExecutables, PY = a python with h5py
# Nothing is ever deleted: a run whose folder is there without a ".done" is refused.
set -u
run=$(realpath "$1"); series=$2; radius=$3; here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$4"; cd "$4" || exit 1
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=${THREADS:-4} OMP_NUM_THREADS=1
R=$(printf %04d "$radius")
if [ ! -e "bondiR$R.h5" ]; then
  "$PY" -B "$here/convert.py" "$run" "$series" "metricR$R.h5" &&
  sed "s/^InputH5File:.*/InputH5File: metricR$R.h5/;s/^OutputH5File:.*/OutputH5File: tmp_R$R.h5/;s/^ExtractionRadius:.*/ExtractionRadius: $radius/" "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube.yaml" > convert.yaml &&
  nice -n 19 timeout 1h "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube" --input-file convert.yaml > convert.log 2>&1 && mv "tmp_R$R.h5" "bondiR$R.h5" || { echo "the record was not converted" >> status; exit 1; }
fi
for r in base:24:15:0.1 angular:28:15:0.1 radial:24:20:0.1 step:24:15:0.05; do
  IFS=: read -r n L radial step <<< "$r"
  if [ ! -e "theirs_$n.done" ]; then
    mkdir "theirs_$n" && "$PY" -B "$here/r30_settings.py" "$OTHER/CharacteristicExtract.yaml" "$n" "$R" > "theirs_$n/in.yaml" || { echo "theirs_$n: no settings, or its folder is there already" >> status; continue; }
    (cd "theirs_$n" && nice -n 19 timeout 6h "$OTHER/CharacteristicExtract" --input-file in.yaml > log 2>&1); e=$?
    echo "theirs_$n exit $e $(date '+%F %T')" >> status; [ $e = 0 ] && touch "theirs_$n.done"
  fi
  if [ ! -e "ours_$n.done" ]; then
    nice -n 19 timeout 6h "$ROEMER" cce "$run" --series "$series" --l-max "$L" --radial "$radial" --dt "$step" --stages "ours_${n}_stages.h5" --out "ours_$n.h5" > "ours_$n.log" 2>&1; e=$?
    echo "ours_$n exit $e $(date '+%F %T')" >> status; [ $e = 0 ] && touch "ours_$n.done"
  fi
done
"$PY" -B "$here/where.py" . | tee where.txt
