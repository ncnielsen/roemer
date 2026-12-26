#!/bin/bash
export JOB="$HOME/.tls-s/jobs/twice"
export CARGO_TARGET_DIR="$HOME/.tls-s/target"
cd "$JOB"
( true ) > "$JOB/build.log" 2>&1 || { echo build-failed > "$JOB/exit"; exit 0; }
bash "$JOB/cmd.sh" > "$JOB/run.log" 2>&1
echo $? > "$JOB/exit"
