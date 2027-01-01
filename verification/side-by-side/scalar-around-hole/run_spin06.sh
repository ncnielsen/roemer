#!/bin/bash
# The runs of PLAN_SPIN06.md. The same command again goes on from where it stopped; finished runs are skipped.
#   run_spin06.sh other PROGRAM FOLDER     PROGRAM: Main_KerrBH4dST...ex from build_grfolres.sh. Gate, 0.05 M, 0.0333 M, and 0.025 M only if the judge asks for it.
#       COARSE (16), FINE (27), FINEST (64): processes. A run that wants more than the computer has cores stops the script with a message.
#   run_spin06.sh roemer PROGRAM FOLDER    PROGRAM: roemer. SOURCE=/path/to/a checkout of main: its example new_checks writes the tables. Needs the graphics card.
# Then, with all tables in one folder: python3 tools/judge_spin06.py word FOLDER
# FOLDER/status tells what happened. If a saved state was cut off while it was written, delete the newest file in RUN/hdf5 and start again.
set -euo pipefail
[ $# = 3 ] || { sed -n 2,8p "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); kind=$1; program=$(realpath "$2"); mkdir -p "$3"; folder=$(cd "$3" && pwd)
exec 9> "$folder/lock"; flock -n 9 || { echo "already running in $folder"; exit 2; }
say() { echo "$* $(date '+%F %T')" | tee -a "$folder/status"; }
judge() { python3 "$here/tools/judge_spin06.py" "$1" "$folder"; }
# the criteria belong to the folder: with another plan, judge or setting nothing goes on
state=$(cd "$here" && cat PLAN_SPIN06.md tools/judge.py tools/judge_spin06.py tools/read_run.py runs/a06_*.txt runs/roemer_*.toml | sha256sum)
if [ -f "$folder/criteria" ]; then [ "$(cat "$folder/criteria")" = "$state" ] || { echo "$folder belongs to another state of the plan"; exit 2; }; else echo "$state" > "$folder/criteria"; fi

other() {                                        # NAME PROCESSES HOURS
  [ ! -e "$folder/$1.csv" ] || return 0
  [ "$(nproc)" -ge "$2" ] || { say "$1 wants $2 processes, this computer has $(nproc) cores: run it on a larger one, with the other tables in the folder;"; exit 3; }
  # only the two newest saved states are kept
  ( while sleep 60; do ls -t "$folder/$1"/hdf5/chk_*.3d.hdf5 2>/dev/null | tail -n +3 | xargs -r rm -f || true; done ) 9>&- & local keeper=$! code=0
  RANKS=$2 HOURS=$3 "$here/run.sh" "$program" "$folder" "$1" 9>&- || code=$?
  kill "$keeper" 2>/dev/null || true
  [ $code = 0 ] || { say "$1 stopped with $code;"; exit $code; }
}

case $kind in
  other)
    [ "$(id -u)" != 0 ] || export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1       # a rented container
    if [ ! -e "$folder/gate_passed" ]; then
      begin=$SECONDS; other a06_gate "${COARSE:-16}" 2
      judge gate | tee "$folder/gate.txt" || { say "the gate failed, nothing long is started;"; exit 1; }
      say "gate passed after $((SECONDS - begin)) s;"; touch "$folder/gate_passed"
      [ $((SECONDS - begin)) -le 3600 ] || { say "the gate took more than an hour, this computer is too slow: ask before the same command is given again;"; exit 3; }
    fi
    while :; do
      next=$(judge next) || { say "$next;"; exit 1; }
      case $next in
        "run a06_coarse"*) other a06_coarse "${COARSE:-16}" 10 ;;
        "run a06_fine:"*) other a06_fine "${FINE:-27}" 36 ;;
        "run a06_finest"*) say "$next;"; other a06_finest "${FINEST:-64}" 46 ;;
        judge) say "the other code's runs are complete;"; break ;;
        *) say "not understood: $next;"; exit 1 ;;
      esac
    done ;;
  roemer)
    top=${SOURCE:?set SOURCE to a checkout of main}
    (cd "$top" && nice -n 19 cargo build --release -j 4 -p roemer-core --example new_checks >&2); tables=${CARGO_TARGET_DIR:-$top/target}/release/examples/new_checks
    "$program" --version | tee "$folder/roemer_version"
    for n in roemer_a05_h010 roemer_a06_h010 roemer_a06_h0067; do
      if [ ! -e "$folder/$n.csv" ]; then
        say "$n start"; timeout "${HOURS:-6}h" "$program" run --out "$folder/roemer" "$here/runs/$n.toml" 9>&- || { code=$?; say "$n stopped with $code;"; exit $code; }
        "$tables" series "$folder/roemer/$n.h5" horizon > "$folder/$n.part"; mv "$folder/$n.part" "$folder/$n.csv"; say "$n end"
      fi
      [ $n != roemer_a05_h010 ] || judge version || { say "this version does not repeat check 9 at spin 0.5: nothing more is run;"; exit 1; }
    done ;;
  *) sed -n 2,8p "$0"; exit 2 ;;
esac
if ls "$folder"/roemer_a06_h0067.csv "$folder"/a06_fine.csv >/dev/null 2>&1; then judge word | tee "$folder/word.txt" || true; fi
