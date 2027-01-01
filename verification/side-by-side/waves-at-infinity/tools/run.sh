#!/bin/bash
# Both codes on one recorded sphere of ours. run.sh RUN.h5 SERIES RADIUS FOLDER RUN...
#   ours: ours (every default), ours-fine, ours-n, ours-fine-n (no angular filter)       theirs: T1 (as shipped, our first hypersurface), T2 (finer), T3 (as shipped, its own first hypersurface), T1n, T2n (T1, T2 with no angular filter)
# ROEMER = our program, OTHER = the other code's folder CceExecutables, PY = a python with h5py
# Nothing is ever deleted: a run whose folder is there already without a ".done" is refused.
set -u
run=$(realpath "$1"); series=$2; radius=$3; folder=$4; shift 4
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$folder"; cd "$folder" || exit 1
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=${THREADS:-4} OMP_NUM_THREADS=1
R=$(printf %04d "$radius")
for r in "$@"; do
  [ -e "$r.done" ] && continue
  code=1
  case $r in
    ours)      nice -n 19 timeout 6h "$ROEMER" cce "$run" --series "$series" --out ours.h5 > ours.log 2>&1; code=$?;;
    ours-fine) nice -n 19 timeout 12h "$ROEMER" cce "$run" --series "$series" --l-max 28 --radial 16 --dt 0.1 --out ours-fine.h5 > ours-fine.log 2>&1; code=$?;;
    ours-n)    nice -n 19 timeout 6h "$ROEMER" cce "$run" --series "$series" --l-filter 24 --out ours-n.h5 > ours-n.log 2>&1; code=$?;;
    ours-fine-n) nice -n 19 timeout 12h "$ROEMER" cce "$run" --series "$series" --l-max 28 --l-filter 28 --radial 16 --dt 0.1 --out ours-fine-n.h5 > ours-fine-n.log 2>&1; code=$?;;
    T*)
      if [ ! -e "bondiR$R.h5" ]; then
        "$PY" -B "$here/convert.py" "$run" "$series" "metricR$R.h5" &&
        sed "s/^InputH5File:.*/InputH5File: metricR$R.h5/;s/^OutputH5File:.*/OutputH5File: tmp_R$R.h5/;s/^ExtractionRadius:.*/ExtractionRadius: $radius/" "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube.yaml" > convert.yaml &&
        nice -n 19 timeout 1h "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube" --input-file convert.yaml > convert.log 2>&1 && mv "tmp_R$R.h5" "bondiR$R.h5" || { echo "$r: the record was not converted" >> status; continue; }
      fi
      mkdir "$r" || { echo "$r: its folder is there already" >> status; continue; }
      "$PY" -B "$here/settings.py" "$OTHER/CharacteristicExtract.yaml" "$r" "$R" > "$r/in.yaml" || { echo "$r: no settings" >> status; continue; }
      (cd "$r" && nice -n 19 timeout 12h "$OTHER/CharacteristicExtract" --input-file in.yaml > log 2>&1); code=$?;;
  esac
  echo "$r exit $code $(date '+%F %T')" >> status
  [ $code = 0 ] && touch "$r.done"
done
