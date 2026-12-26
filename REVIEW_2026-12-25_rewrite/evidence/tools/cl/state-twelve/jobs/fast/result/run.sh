#!/bin/bash
export JOB="$HOME/.tls-c/jobs/fast"
export CARGO_TARGET_DIR="$HOME/.tls-c/target"
cd "$HOME/.tls-c/src/c9414b635477a72f18408f43eaf6bf16e8bb4242"
( cargo build --release -p roemer ) > "$JOB/build.log" 2>&1 || { echo build-failed > "$JOB/exit"; exit 0; }
bash "$JOB/cmd.sh" > "$JOB/run.log" 2>&1
echo $? > "$JOB/exit"
