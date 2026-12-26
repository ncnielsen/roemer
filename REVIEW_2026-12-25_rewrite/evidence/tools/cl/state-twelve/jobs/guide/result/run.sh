#!/bin/bash
export JOB="$HOME/.tls-c/jobs/guide"
export CARGO_TARGET_DIR="$HOME/.tls-c/target"
cd "$HOME/.tls-c/src/ac0f3d314b3c18add519ebd38437b80dddd8ffaa"
( cargo build --release -p roemer ) > "$JOB/build.log" 2>&1 || { echo build-failed > "$JOB/exit"; exit 0; }
bash "$JOB/cmd.sh" > "$JOB/run.log" 2>&1
echo $? > "$JOB/exit"
