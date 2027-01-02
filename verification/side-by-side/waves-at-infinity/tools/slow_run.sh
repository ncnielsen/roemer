#!/bin/bash
# The run that decides section 10 of ../LISTS.md: SpECTRE once more without angular filter (T1n), from the same record with zeros written above l = 16,
# so that its converter keeps the Bondi fields up to l = 20. Nothing else is changed. slow_run.sh RUN.h5 SERIES RADIUS FOLDER
# OTHER = the other code's folder CceExecutables, PY = a python with h5py. One core; nothing is ever deleted, a folder that is there is refused.
set -eu
run=$(realpath "$1"); series=$2; radius=$3; folder=$4; here=$(cd "$(dirname "$0")" && pwd); R=$(printf %04d "$radius")
export OMP_NUM_THREADS=1
mkdir "$folder"; cd "$folder"
"$PY" -B "$here/convert.py" "$run" "$series" "metricR$R.h5" 1e9 20
sed "s/^InputH5File:.*/InputH5File: metricR$R.h5/;s/^OutputH5File:.*/OutputH5File: tmp_R$R.h5/;s/^ExtractionRadius:.*/ExtractionRadius: $radius/" "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube.yaml" > convert.yaml
nice -n 19 timeout 2h "$OTHER/PreprocessCceWorldtube/PreprocessCceWorldtube" --input-file convert.yaml > convert.log 2>&1
mv "tmp_R$R.h5" "bondiR$R.h5"
mkdir T1n
"$PY" -B "$here/settings.py" "$OTHER/CharacteristicExtract.yaml" T1n "$R" > T1n/in.yaml
(cd T1n && nice -n 19 timeout 12h "$OTHER/CharacteristicExtract" --input-file in.yaml > log 2>&1)
ln -s T1n T1; touch T1.done
echo "done; put the earlier ours-n.h5 here as ours.h5 with an empty ours.done, then: $PY -B $here/slow_part.py $PWD"
