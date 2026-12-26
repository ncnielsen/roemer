#!/bin/bash
export JOB="$HOME/.tls-a/jobs/dollar"
export CARGO_TARGET_DIR="$HOME/.tls-a/target"
export GREETING="cost "
cd "$HOME/.tls-a/src/342130807bc5ad3629434de35d1b55efff805f53"
( n=5; echo n is  > built.txt; for f in *.txt; do echo found ; done; echo job folder  ) > "$JOB/build.log" 2>&1 || { echo build-failed > "$JOB/exit"; exit 0; }
bash "$JOB/cmd.sh" > "$JOB/run.log" 2>&1
echo $? > "$JOB/exit"
