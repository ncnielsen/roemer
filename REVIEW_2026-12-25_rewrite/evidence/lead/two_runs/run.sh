#!/bin/bash
# RUNL-4 and RUNL-6 with the real program:  run.sh ROEMER FILES
R="$1"; F="$2"; rm -rf out *.toml *.log; export RAYON_NUM_THREADS=1
echo "== the same command twice, the file corrected in between"
sed 's/t_end = 4.0/t_end = 40.0/' $F/p_kill.toml > e.toml
$R run --out out e.toml > first.log 2>&1 & A=$!
sleep 1.5; sed -i 's/t_end = 40.0/t_end = 40.0\ndissipation = 0.1/; s/every = 0.25/every = 0.5/' e.toml
$R run --out out e.toml > second.log 2>&1 & B=$!
wait $A; echo "first: exit code $?"; wait $B; echo "second: exit code $?"
for l in first second; do echo "$l: $(grep -E 'replaces|skipped|resum|warn|completed|rror' $l.log | tr '\n' '|')"; done; ls out out/checkpoints 2>/dev/null
echo "== a panic in the first of two files"
sed 's/t_end = 4.0/t_end = 0.5/' $F/p_kill.toml > b.toml; sed 's/rho_c = 1.28e-3/rho_c = 1.28e-3\nk = inf/' $F/p_star.toml > bad.toml
$R check bad.toml > /dev/null 2>&1; echo "check of the first file: exit code $?"
$R run --out queue bad.toml b.toml > queue.log 2>&1; echo "queue: exit code $?"; grep -a "panicked" -A1 queue.log | cut -c1-200; echo "outputs: $(ls queue 2>/dev/null)"
