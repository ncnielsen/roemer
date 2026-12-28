#!/bin/bash
# run_toolkit.sh NAME HOURS THREADS: one run of the Toolkit in the present folder, stopped at the first metric that is not finite (its own outputs are read) and at HOURS. Each saved state is read through and named in NAME.saved.
n=$1; here=$(cd "$(dirname "$0")" && pwd); echo "$n start $(date '+%F %T')" >> status
THREADS=$3 timeout "$2h" ~/other-codes/et/cactus.sh $n.par >> $n.log 2>&1 & w=$!; last=
while kill -0 $w 2>/dev/null; do
  sleep 20
  if grep -qi "nan\|inf$" $n/gxx.x.asc 2>/dev/null; then kill $w; wait $w; echo "$n STOPPED: metric not finite $(date '+%F %T')" >> status; exit 1; fi
  c=$(ls -t $n/checkpoint.chkpt.it_*.h5 2>/dev/null | head -1)
  [ -n "$c" ] && [ "$c" != "$last" ] && [ $(( $(date +%s) - $(stat -c %Y "$c") )) -gt 30 ] && { last=$c; HDF5_USE_FILE_LOCKING=FALSE nice -n 19 ~/runs/films/venv/bin/python -B "$here/saved.py" "$c" >> $n.saved 2>&1; }
done
wait $w; echo "$n exit $? $(date '+%F %T')" >> status
