#!/bin/bash
# run.sh FOLDER JOBS CASE_RHO...: the Toolkit's runs of PLAN.md, JOBS at a time, two threads each. OTHER = its start script
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1" && cd "$1" || exit 1; jobs=$2; shift 2; export here OTHER THREADS=${THREADS:-2}
one() { [ -e $1.done ] && exit; python3 "$here/inputs.py" "${1%_*}" "${1##*_}" > $1.par; echo "$1 start $(date '+%F %T')" >> status
  timeout 30h "$OTHER" $1.par > $1.log 2>&1; e=$?; echo "$1 exit $e $(date '+%F %T')" >> status; [ $e = 0 ] && touch $1.done; }
export -f one; printf '%s\n' "$@" | xargs -P $jobs -I{} bash -c 'one {}'; echo END >> status
