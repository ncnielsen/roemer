#!/bin/bash
A=<SCRATCH>/areas/run; O=$A/out; B=<TARGET>/release/probe-run-1; P="nice -n 10 $B"; export RAYON_NUM_THREADS=1; cd $A; F=files/p_kill.toml
echo "## .prev after one checkpoint"
rm -rf $O/db; cp -r $O/da $O/db 2>/dev/null; rm -rf $O/db; MIN=1e-9 $P run $F $O/db r 9 | tail -1
python3 - $O/db/checkpoints/r.ckpt <<'PY'
import sys
p=sys.argv[1]; b=bytearray(open(p,'rb').read()); b[len(b)//2]^=4; open(p,'wb').write(b); open('<SCRATCH>/areas/run/out/damaged.bin','wb').write(b)
PY
rm -rf $O/dc; cp -r $O/db $O/dc
$P run $F $O/db r 9 | tail -1; for f in $O/db/checkpoints/*; do cmp -s $f $O/damaged.bin && echo "$(basename $f) is the damaged file"; done
echo "## first bytes damaged, .prev good"
for w in "zero 0 1" "zero 8 1" "zero 0 4096" "zero 0 99999999"; do set -- $w
python3 - $O/dc/checkpoints/r.ckpt $2 $3 <<'PY'
import sys
p,a,n=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); b=bytearray(open('<SCRATCH>/areas/run/out/ckgood.bin','rb').read()) if False else bytearray(open(p,'rb').read())
for i in range(a,min(len(b),a+n)): b[i]=0
open(p,'wb').write(b)
PY
echo "bytes $2..+$3 zero: $($P run $F $O/dc r 9 | cut -c1-420 | tr '\n' ' ')"; done
echo "## disk full in a checkpoint"
mkdir -p $O/full; mount -t tmpfs -o size=1000k tmpfs $O/full
MIN=1e-9 $P run $F $O/full r | tail -2 | cut -c1-300; ls -la $O/full $O/full/checkpoints | grep r[.]
mount -o remount,size=20m $O/full; $P run $F $O/full r | grep -E 'resum|Ok|Err' | cut -c1-200; $P diff $O/ks/r.h5 $O/full/r.h5; umount $O/full
echo "## two different files, one name, one folder"
sed 's/t_end = 4.0/t_end = 4.0\ndissipation = 0.2/; s/every = 0.25/every = 0.5/' $F > files/p_kill2.toml
rm -rf $O/2p; ($B run $F $O/2p r > $O/2a.log 2>&1 & sleep 0.3; $B run files/p_kill2.toml $O/2p r > $O/2b.log 2>&1 & wait); tail -1 $O/2a.log | cut -c1-300; tail -1 $O/2b.log | cut -c1-300; $P diff $O/ks/r.h5 $O/2p/r.h5 | cut -c1-200
echo "## GH with rows"
for f in p_ghl p_ghg p_ghf; do echo "-- $f"; timeout 200 $P resume files/$f.toml $O/gh 1,2,3,4,5,6,7,8,9 2>&1 | grep -v "no kept" | cut -c1-300; done
echo "## attack"
( ulimit -v 6000000; while IFS=$'\t' read -r l b o n; do timeout 20 $P one "$l" files/$b.toml "$o" "$n" $O/att 2>&1 | tail -1; r=${PIPESTATUS[0]}; [ $r -ne 0 ] && echo "$l: exit status $r"; done < lists/attack.txt ) | cut -c1-330
echo DONE
