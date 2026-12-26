#!/bin/bash
A=<SCRATCH>/areas/run; O=$A/out; B=<TARGET>/release/probe-run-1; P="nice -n 10 $B"; export RAYON_NUM_THREADS=1; cd $A
rm -rf $O/att/base_p_h2 $O/2p $O/kk $O/tw $O/da $O/dc
echo "## GH state"
for f in p_ghl p_ghg p_ghf; do rm -rf $O/g1 $O/g2; $P run files/$f.toml $O/g1 r 9 >/dev/null; for k in 1 4 5; do $P run files/$f.toml $O/g2 r $k > /dev/null; done; $P run files/$f.toml $O/g2 r 9 >/dev/null; echo "$f: $($P ckdiff $O/g1/checkpoints/r.ckpt $O/g2/checkpoints/r.ckpt)"; done
echo "## two processes, changed file"; D=$O/cli; cd $D; R="nice -n 10 <TARGET>/release/roemer"
sed 's/t_end = 0.5/t_end = 40.0/' b.toml > e.toml; ($R run --out q e.toml > e1.log 2>&1 & sleep 1.5; sed -i 's/t_end = 40.0/t_end = 40.0\ndissipation = 0.1/; s/every = 0.25/every = 0.5/' e.toml; $R run --out q e.toml > e2.log 2>&1 & wait); for l in e1 e2; do echo "$l: $(grep -E 'replaces|skipped|resum|warn|completed|rror' $l.log | tr '\n' '|')"; done; $P show q/e.h5 | grep -E "constraints|dissip" | cut -c1-200; cd $A
( ulimit -v 6000000; for L in attack2 noeffect2; do echo "## $L"; while IFS=$'\t' read -r l b o n; do timeout 40 $P one "$l" files/$b.toml "$o" "$n" $O/att 2>/dev/null | tail -1; r=${PIPESTATUS[0]}; [ $r -ne 0 ] && echo "$l: exit status $r"; done < lists/$L.txt; done ) | cut -c1-340
echo "## resume, all kinds"
for x in "p_star 1,2,3" "p_cosmo 1,2,3" "p_h2 1" "p_follow 1,2,3" "p_adapt 3,4,5" "p_mag 1,2,3" "boson_star 1,2" "gh_hole 1" "sgb_hole 1"; do set -- $x; echo "-- $1 ($(date +%T))"; timeout 120 $P resume files/$1.toml $O/kind $2 2>&1 | cut -c1-300; done
echo DONE
