#!/bin/bash
A=<SCRATCH>/areas/run; O=$A/out; B=<TARGET>/release/probe-run-1; P="nice -n 10 $B"; export RAYON_NUM_THREADS=1; cd $A; F=files/p_kill.toml
echo "## speed"; $P ckspeed 128 $O/speed
echo "## sched"; $P sched 0.1 0.05 400000 5 $O/sched; $P sched 0.3 0.1 300000 5 $O/sched
echo "## kill -9"
rm -rf $O/ks; $P run $F $O/ks r | tail -1
kills=0
for round in 1 2 3 4 5 6; do
  rm -rf $O/kk; n=0; tmpl=0
  while :; do
    MIN=1e-9 $B run $F $O/kk r > $O/kk.log 2>&1 & pid=$!
    sleep 0.$(( (RANDOM % 75) + 10 ))
    if kill -9 $pid 2>/dev/null; then wait $pid 2>/dev/null; n=$((n+1)); [ -e $O/kk/checkpoints/r.ckpt.tmp ] && tmpl=$((tmpl+1)); else wait $pid; tail -1 $O/kk.log; [ -e $O/kk/r.h5 ] && break; fi
    [ $n -gt 400 ] && break
  done
  echo "round $round: $n kills, $tmpl of them left a .tmp; $($P diff $O/ks/r.h5 $O/kk/r.h5 | tr '\n' ';'); left behind: $(ls -A $O/kk $O/kk/checkpoints | tr '\n' ' ')"
done
echo "## stopped twice"
rm -rf $O/tw; $P run $F $O/tw r 2 | tail -1; $P run $F $O/tw r 5 | tail -1; $P run $F $O/tw r 5 | tail -1; $P diff $O/ks/r.h5 $O/tw/r.h5
echo "## damaged checkpoint"
rm -rf $O/da; MIN=1e-9 $P run $F $O/da r 9 | tail -1; ls -la $O/da/checkpoints | tail -n +4
$P flip $O/da/checkpoints/r.ckpt $O/da/checkpoints/r.ckpt.prev 1400 $O/flip; rm -rf $O/flip
python3 - $O/da/checkpoints/r.ckpt <<'PY'
import sys
p=sys.argv[1]; b=bytearray(open(p,'rb').read()); b[len(b)//2]^=4; open(p,'wb').write(b); open('<SCRATCH>/areas/run/out/damaged.bin','wb').write(b)
PY
rm -rf $O/db; cp -r $O/da $O/db
$P run $F $O/da r | grep -i -E 'damag|corrupt|resum|prev|Ok|Err' | cut -c1-300; $P diff $O/ks/r.h5 $O/da/r.h5
echo "-- the damaged file after the next checkpoint"
MIN=1e-9 $P run $F $O/db r 10 | tail -1; for f in $O/db/checkpoints/*; do cmp -s $f $O/damaged.bin && echo "$(basename $f) is the damaged file"; done
echo "## disk full in a checkpoint"
mkdir -p $O/full; mount -t tmpfs -o size=1300k tmpfs $O/full
MIN=1e-9 $P run $F $O/full r | tail -2 | cut -c1-300; ls -la $O/full $O/full/checkpoints | grep -v total; df -k $O/full | tail -1
mount -o remount,size=20m $O/full; $P run $F $O/full r | grep -E 'resum|Ok|Err' | cut -c1-200; $P diff $O/ks/r.h5 $O/full/r.h5; umount $O/full
echo "## disk full at the final write"
sz=$(stat -c %s $O/db/checkpoints/r.ckpt); echo "checkpoint $sz bytes"
mount -t tmpfs -o size=20m tmpfs $O/full; MIN=1e-9 $P run $F $O/full r 9 | tail -1; dd if=/dev/zero of=$O/full/filler bs=1k 2>/dev/null; df -k $O/full | tail -1
$P run $F $O/full r | tail -2 | cut -c1-300; ls -la $O/full $O/full/checkpoints | grep -v total
rm $O/full/filler; $P run $F $O/full r | grep -E 'resum|Ok|Err' | cut -c1-200; $P diff $O/ks/r.h5 $O/full/r.h5
echo "## read-only folder"
rm -rf $O/full/*; mount -o remount,ro $O/full; time $P run $F $O/full r | tail -3 | cut -c1-300; umount $O/full
echo "## two processes at once"
for i in 1 2 3; do rm -rf $O/2p; (MIN=1e-9 $B run $F $O/2p r > $O/2a.log 2>&1 & MIN=1e-9 $B run $F $O/2p r > $O/2b.log 2>&1 & wait); tail -1 $O/2a.log | cut -c1-300; tail -1 $O/2b.log | cut -c1-300; $P diff $O/ks/r.h5 $O/2p/r.h5; ls -A $O/2p/checkpoints | tr '\n' ' '; echo; done
echo "## GH"
for f in gh_linear_wave gh_gauge_wave gh_flat; do echo "-- $f"; timeout 200 $P resume files/$f.toml $O/gh 1,2,3 2>&1 | cut -c1-400; done
$P mutate files/gh_linear_wave.toml $O/ghm 2 lists/gh.txt 2>&1 | cut -c1-300
echo DONE
