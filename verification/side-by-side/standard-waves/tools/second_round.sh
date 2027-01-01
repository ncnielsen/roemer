#!/bin/bash
# second_round.sh FOLDER EXAMPLES TOOLKIT THREADS: the runs of ../PLAN.md, section 14, cheapest first, then the verdicts (FOLDER/verdicts.txt).
# EXAMPLES: the folder with Roemer's example programs new_checks_b and ten_checks_testbeds
#   (cargo build --release -p roemer-core --example new_checks_b --example ten_checks_testbeds: target/release/examples)
# TOOLKIT: the Toolkit's start script (cactus.sh), or - to leave its runs out. THREADS: how many threads may be used.
# Started again with the same arguments it goes on: what has ended stays, the noise runs go on from their saved states, a diagonal wave begins again.
# TINY=1 shortens every run of Roemer to a trial. A trial has a folder of its own and is not judged.
set -u; here=$(cd "$(dirname "$0")" && pwd)
[ $# = 4 ] || { sed -n 2,8p "$0"; exit 2; }
mkdir -p "$1/roemer" "$1/toolkit"; D=$(cd "$1" && pwd); EX=$(cd "$2" && pwd) || exit 2; OTHER=$3; N=$4; TINY=${TINY:-}
case $N in ''|*[!0-9]*|0) echo "THREADS: a number from 1 on"; exit 2;; esac
for p in new_checks_b ten_checks_testbeds; do [ -x "$EX/$p" ] || { echo "not there: $EX/$p"; exit 2; }; done
[ "$OTHER" = - ] || { OTHER=$(realpath "$OTHER") && [ -x "$OTHER" ]; } || { echo "not there: $3"; exit 2; }
exec 9> "$D/lock"; flock -n 9 || { echo "already running in $D"; exit 2; }
kind="$([ -n "$TINY" ] && echo trial || echo full) $(sha256sum "$EX/new_checks_b" "$EX/ten_checks_testbeds" | cut -c1-16 | tr '\n' ' ')"
if [ -e "$D/kind" ]; then [ "$(cat "$D/kind")" = "$kind" ] || { echo "$D belongs to other programs or to a trial: another folder is needed"; exit 2; }; else echo "$kind" > "$D/kind"; fi
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= here D EX OTHER TINY
say() { echo "$* $(date '+%F %T')" | tee -a "$D/status"; }
diagonal() { local f=$D/roemer/diagonal_$1 end=100; [ -n "$TINY" ] && end=0.02       # RHO THREADS
  [ -e $f.done ] && return; say "diagonal $1 start"
  RAYON_NUM_THREADS=$2 nice -n 19 "$EX/new_checks_b" diagonal-xz ccz4 0.1 $1 $end $([ -n "$TINY" ] && echo 0.01 || echo 1) > $f.csv 2> $f.err; e=$?
  [ $e = 0 ] && touch $f.done; say "diagonal $1 exit $e"; }
ours() { local case=${1%%:*} rho s f c end every; IFS=: read -r case rho s <<< "$1"; f=$D/roemer/${case}_${rho}_$s      # CASE:RHO:SAMPLE
  [ -e $f.done ] && return
  if [ $case = noise ]; then c=0.5 end=1000 every=1; else c=0.1 end=10 every=0.1; fi; [ -n "$TINY" ] && end=0.1 every=0.05
  say "Roemer $1 start"
  ACROSS=5 NOISE_ADM=$s STATE=$f.state RAYON_NUM_THREADS=$t nice -n 19 "$EX/ten_checks_testbeds" robust-stability $rho ccz4 0 0 $c $end specified $every >> $f.csv 2>> $f.err; e=$?
  [ $e = 0 ] && touch $f.done; say "Roemer $1 exit $e"; }
job() { case $1 in toolkit:*) THREADS=$t OTHER=$OTHER "$here/run.sh" "$D/toolkit" 1 "${1#toolkit:}"; say "$1 ended, see toolkit/status";; *) ours "$1";; esac; }
t=$((N > 1 ? 2 : 1)); export t; export -f say ours job

# 1. the diagonal wave, both spacings beside each other if there are threads for it
if [ $N -ge 4 ]; then diagonal 1 $((N / 4)) & diagonal 2 $((N / 2)); wait; else diagonal 1 $N; diagonal 2 $N; fi
# 2. the noise, N/2 runs at a time with two threads each, in the order of their length
q=(); th() { [ "$OTHER" = - ] || q+=(toolkit:$1); }; us() { for s in 1 2 3; do q+=($1:$s); done; }
th noise_short_1; th noise_short_2; us noise_short:1; us noise_short:2; th noise_1; th noise_2; us noise:1; us noise:2
printf '%s\n' "${q[@]}" | xargs -P $((N / t)) -I{} bash -c 'job {}'
if [ -n "$TINY" ]; then echo "a trial: nothing is judged"; else python3 -B "$here/second_judge.py" "$D" | tee "$D/verdicts.txt"; fi
