#!/bin/bash
# The other code's runs of ../PLAN.md, coarse first: run.sh FOLDER          (one core; about half an hour in all, not yet measured)
#   OTHER = its folder CceExecutables (release v2026.11.17), PY = a python with numpy, scipy and h5py
# Nothing is ever deleted: a run whose folder is there without a ".done" is refused.
set -u
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1"; cd "$1" || exit 1
export CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for a in 0.1 0.01; do
  if [ ! -e "a$a/bondiR0015.h5" ]; then
    "$PY" -B "$here/record.py" "$a" "a$a" | tee -a status || exit 1
    sed "s/^InputH5File:.*/InputH5File: metricR0015.h5/;s/^OutputH5File:.*/OutputH5File: tmp_R0015.h5/;s/^ExtractionRadius:.*/ExtractionRadius: 15/" "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube.yaml" > "a$a/convert.yaml"
    (cd "a$a" && nice -n 19 timeout 1h "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube" --input-file convert.yaml > convert.log 2>&1 && mv tmp_R0015.h5 bondiR0015.h5) || { echo "a$a: the record was not converted" >> status; exit 1; }
  fi
  for r in l8 l12 l16 l16_half; do
    d=a$a/$r; [ -e "$d.done" ] && continue
    mkdir "$d" || { echo "$d: its folder is there already" >> status; continue; }
    L=${r#l}; L=${L%_half}; step=0.0025; [ "$r" = l16_half ] && step=0.00125
    "$PY" -B "$here/settings.py" "$OTHER/CharacteristicExtract.yaml" "$L" "$step" > "$d/in.yaml" || exit 1
    (cd "$d" && "$OTHER/CharacteristicExtract" --input-file in.yaml --check-options > options.log 2>&1) || { echo "$d: a setting is not accepted, see options.log" >> status; exit 1; }
    t=$(date +%s); (cd "$d" && nice -n 19 timeout 2h "$OTHER/CharacteristicExtract" --input-file in.yaml > log 2>&1); e=$?
    echo "$d exit $e $(( $(date +%s) - t )) s $(date '+%F %T')" >> status
    [ $e = 0 ] && touch "$d.done"
    [ "$r-$a" = l8-0.1 ] && { "$PY" -B "$here/gate.py" . | tee -a status; [ "${PIPESTATUS[0]}" = 0 ] || exit 1; }
  done
done
"$PY" -B "$here/judge.py" . | tee judge.txt
