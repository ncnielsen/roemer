#!/bin/bash
# run.sh FOLDER JOBS CASE_RHO...: the Toolkit's runs of PLAN.md, JOBS at a time, THREADS (two) threads each. OTHER = its start script
# A noise run first makes its start and reads it back (section 14). It is refused if the noise module does not name every field: NAME.refused says why.
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1" && cd "$1" || exit 1; jobs=$2; shift 2; export here OTHER THREADS=${THREADS:-2}
say() { echo "$* $(date '+%F %T')" >> status; }
start() {     # the two short inputs of a noise run, each checked
  rm -f $1.refused
  for part in start read; do
    rm -rf ${1}_$part; python3 "$here/inputs.py" "${1%_*}" "${1##*_}" $part > ${1}_$part.par
    timeout 1h "$OTHER" ${1}_$part.par > ${1}_$part.log 2>&1 || { { echo "REFUSED: the input $part ended with an error"; grep -a -i -m 5 "assertion\|WARNING level 0\|WARNING\[L0" ${1}_$part.log; } > $1.refused; return 1; }
    python3 "$here/check_start.py" $part $1 "${1##*_}" > ${1}_$part.txt 2>&1 || { cp ${1}_$part.txt $1.refused; return 1; }
  done; touch $1.start_ok; }
one() { [ -e $1.done ] && exit 0
  if [[ $1 = noise* ]] && [ ! -e $1.start_ok ]; then start $1 || { say "$1 REFUSED, see $1.refused"; exit 0; }; fi
  python3 "$here/inputs.py" "${1%_*}" "${1##*_}" > $1.par; say "$1 start"
  timeout 30h "$OTHER" $1.par >> $1.log 2>&1; e=$?; say "$1 exit $e"; [ $e = 0 ] && touch $1.done; exit 0; }
export -f say start one; printf '%s\n' "$@" | xargs -P $jobs -I{} bash -c 'one {}'; echo END >> status
