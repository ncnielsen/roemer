#!/bin/bash
# The one-step comparison (../ONE_STEP.md, parts A, B and D).
#   run_one_step.sh WHAT WORK RUNS SRC [...]
# WORK: an empty folder for everything that is made, about 60 GB. RUNS: the folder with B2.par and given_24.h5. SRC: the source of roemer at tag v0.18.0; nothing is written there.
# WHAT, in this order; each can be given again, and goes on where it stopped:
#   build                 the small Rust program, in $CARGO_TARGET_DIR
#   selfcheck             it repeats a usual run of Roemer, number by number (needs DATA)
#   s0                    the common state S0, its rates, and the steps of both programs; then WORK/S0/common.h5 goes to the writer of the third calculation ("C")
#   repeat                each program a second time from S0, against itself (section 7)
#   control KEY           the four control cases. KEY: lines "A epsdiss", "B order", "C none", "D kpoint BOX I J K", letters as you like. Do not show it, nor WORK/S0/cases, to whoever judges
#   judge-control         the verdicts on the cases, without the key (needs C's files in WORK/S0/c)
#   reveal KEY            the verdicts against the key
#   ab S0                 section 5, (a) and (b); only after a passed control, or with FORCE=1
#   s1                    the same states for S1, t = 138.24. Makes Roemer's saved state with $ROEMER, or takes S1_CKPT=FILE
#   ab S1
#   c S0 | c S1           section 5, (c): STEPS coarse steps in both
#   all KEY               all but c, as far as C's files allow
# Settings: THREADS (32), PY, CACTUS, ROEMER, DATA (n17_65.values), SELFCHECK_RUN (another run file for selfcheck), STEPS (32), LEVELS (9), CARGO_TARGET_DIR
set -euo pipefail
[ $# -ge 4 ] || { sed -n '2,21p' "$0"; exit 2; }
what=$1; W=$(mkdir -p "$2" && cd "$2" && pwd); RUNS=$(cd "$3" && pwd); SRC=$(cd "$4" && pwd); shift 4
here=$(cd "$(dirname "$0")" && pwd)
THREADS=${THREADS:-32}; PY=${PY:-$HOME/runs/films/venv/bin/python}; CACTUS=${CACTUS:-$HOME/other-codes/et/cactus.sh}; ROEMER=${ROEMER:-roemer}; STEPS=${STEPS:-32}; LEVELS=${LEVELS:-9}
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$W/target} RAYON_NUM_THREADS=$THREADS HDF5_USE_FILE_LOCKING=FALSE OMP_NUM_THREADS=$THREADS
R4=${R4:-$here/../runs/late/R4.toml}; B=$CARGO_TARGET_DIR/release/one-step; LAST=$((1 << (LEVELS - 1)))
py() { "$PY" -B "$here/states.py" "$@"; }
judge() { local r=0; "$PY" -B "$here/judge.py" "$@" || r=$?; return $r; }
say() { echo "== $(date '+%F %T') $*"; }
need() { [ -e "$1" ] || { echo "missing: $1 ($2)" >&2; exit 3; }; }

STATE='ML_BSSN::ML_log_confac ML_BSSN::ML_metric ML_BSSN::ML_Gamma ML_BSSN::ML_trace_curv ML_BSSN::ML_curv ML_BSSN::ML_lapse ML_BSSN::ML_shift'
RATES='ML_BSSN::ML_log_confacrhs ML_BSSN::ML_metricrhs ML_BSSN::ML_Gammarhs ML_BSSN::ML_trace_curvrhs ML_BSSN::ML_curvrhs ML_BSSN::ML_lapserhs ML_BSSN::ML_shiftrhs'
QUIET=(AHFinderDirect::find_every=1000000 IOASCII::out1D_every=-1 IOASCII::out0D_every=-1)

toolkit() { # FOLDER NAME: one run, finished or not at all
  ( cd "$1" && THREADS=$THREADS "$CACTUS" "$2.par" > "$2.log" 2>&1 ) || { echo "the Toolkit's run $1/$2 failed; the end of its log:" >&2; tail -n 15 "$1/$2.log" >&2; exit 1; }
}
template() { # FILE SETTINGS...: the Toolkit's own start, with these settings, as a saved state
  local out=$1 d; shift; [ -e "$out" ] && return; d=$out.run; rm -rf "$d"; mkdir -p "$d"
  py par "$RUNS/B2.par" "$d/start.par" Cactus::cctk_itlast=0 "IO::filereader_ID_dir=\"$RUNS\"" 'IO::recover="no"' IO::checkpoint_ID=yes IOHDF5::checkpoint=yes IO::checkpoint_every_walltime_hours=-1 'IOHDF5::out_vars=""' "${QUIET[@]}" "$@"
  toolkit "$d" start; local f; f=$(ls "$d"/start/checkpoint*it_0*.h5 | head -1) || { echo "no saved state in $d/start" >&2; exit 1; }
  mv "$f" "$out"; rm -rf "$d"
}
from() { # FOLDER NAME SAVED LAST EVERY VARS SETTINGS...: a run from a saved state
  local d=$1 n=$2 saved=$3 last=$4 every=$5 vars=$6; shift 6; [ -e "$d/$n.done" ] && return; rm -rf "${d:?}/$n"; mkdir -p "$d/$n"; ln -s "$saved" "$d/$n/checkpoint.chkpt.it_0.h5"
  py par "$RUNS/B2.par" "$d/$n.par" Cactus::cctk_itlast="$last" IO::filereader_ID_dir= IO::filereader_ID_files= IO::filereader_ID_vars= 'IO::recover="autoprobe"' IO::checkpoint_ID=no IO::checkpoint_every_walltime_hours=-1 IOHDF5::checkpoint=no "IOHDF5::out_every=$every" "IOHDF5::out_vars=\"$vars\"" "${QUIET[@]}" "$@"
  toolkit "$d" "$n"; ls "$d/$n"/*.h5 | grep -qv checkpoint || { echo "$d/$n: no output" >&2; exit 1; }; touch "$d/$n.done"
}
steps() { # FOLDER SAVED MOST SETTINGS...: outputs at 1, 2, 4, 8, ... of the finest steps, by three runs so that little else is written
  local d=$1 s=$2 most=$3 a; shift 3
  for a in "a 4 1" "b 32 8" "c 2048 64"; do local q=($a); [ "${q[2]}" -gt "$most" ] && break; from "$d" "steps_${q[0]}" "$s" $(( q[1] < most ? q[1] : most )) "${q[2]}" "$STATE" "$@"; done
}
ours() { # STATE: Roemer's rates and steps
  local S=$1 m; mkdir -p "$S/r"; [ -e "$S/r/state.bin" ] || py tobin "$S/common.h5" "$S/r/state.bin"
  [ -e "$S/r/rates.bin" ] || "$B" rates "$S/r/state.bin" "$S/r/rates.bin" "$R4"
  [ -e "$S/r/rates_nodiss.bin" ] || "$B" rates "$S/r/state.bin" "$S/r/rates_nodiss.bin" "$R4" eps=0
  [ -e "$S/r/rates_nodamp.bin" ] || "$B" rates "$S/r/state.bin" "$S/r/rates_nodamp.bin" "$R4" eta=0
  for m in own1 own2; do [ -e "$S/r/$m.bin" ] || "$B" $m "$S/r/state.bin" "$S/r/$m.bin" "$R4"; done
  [ -e "$S/r/coarse1.bin" ] || "$B" coarse "$S/r/state.bin" "$S/r/coarse1.bin" "$R4"
}
state() { # STATE: everything from its loaded.h5
  local S=$1 v; mkdir -p "$S/t" "$S/c"
  say "$S: the Toolkit's rates"; from "$S/t" rates "$S/loaded.h5" 0 1 "$STATE $RATES"
  [ -e "$S/common.h5" ] || py common "$S/loaded.h5" "$S/t/rates" "$S/common.h5"
  for v in "nodiss ML_BSSN::epsDiss=0" "nodamp ML_BSSN::betaDriver=0"; do set -- $v
    [ -e "$S/t/rates_$1.done" ] && continue; template "$W/template_$1.h5" "$2"; py transplant "$W/template_$1.h5" "$S/loaded.h5" "$S/t/loaded_$1.h5"; from "$S/t" "rates_$1" "$S/t/loaded_$1.h5" 0 1 "$STATE $RATES" "$2"; rm -f "$S/t/loaded_$1.h5"; done
  say "$S: Roemer"; ours "$S"
  say "$S: the Toolkit's steps"; steps "$S/t" "$S/loaded.h5" $LAST
  say "$S is ready. The third calculation needs $S/common.h5 and writes into $S/c (INTERFACE.md)"
}

do_build() {
  local tag; tag=$(git -C "$SRC" describe --tags --exact-match 2>/dev/null || true); [ "$tag" = v0.18.0 ] || { echo "$SRC is not at v0.18.0 but at '$tag'" >&2; exit 1; }
  [ -z "$(git -C "$SRC" status --porcelain -- solver Cargo.toml)" ] || { echo "$SRC: the solver has been changed" >&2; exit 1; }
  mkdir -p "$W/build"; ln -sfn "$here/stepper/src" "$W/build/src"; sed "s|@SRC@|$SRC|" "$here/stepper/Cargo.toml.in" > "$W/build/Cargo.toml"; [ -e "$W/build/Cargo.lock" ] || cp "$SRC/Cargo.lock" "$W/build/"
  ( cd "$W/build" && cargo build --release ); ls -l "$B"
}
do_selfcheck() {
  [ -e "$W/selfcheck.done" ] && { echo "selfcheck: passed before"; return; }
  local d=$W/selfcheck; rm -rf "$d"; mkdir -p "$d"
  if [ -n "${SELFCHECK_RUN:-}" ]; then cp "$SELFCHECK_RUN" "$d/one.toml"; else
    need "${DATA:-DATA}" "give DATA=.../n17_65.values"; sed -e '/^\[\[observe/,$d' -e "s|^file = .*|file = \"$DATA\"|" -e 's|^t_end = .*|t_end = 1.536|' -e 's|^kind = "gpu"|kind = "cpu"|' "$R4" > "$d/one.toml"
    printf '[[observe]]\nkind = "fields"\nevery = 1.536\nlevels = "all"\nprecision = "double"\nfields = ["chi", "K", "alpha", "beta", "Gamma", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz", "At_xx", "At_xy", "At_xz", "At_yy", "At_yz", "At_zz"]\n' >> "$d/one.toml"; fi
  "$B" normal "$d/one.toml" "$d/out" one; py fields "$d/out/one_fields/000000.h5" "$d/0.bin"; py fields "$d/out/one_fields/000001.h5" "$d/1.bin"
  "$B" coarse "$d/0.bin" "$d/mine.bin" "$d/one.toml"; py same "$d/1.bin" "$d/mine.bin"; touch "$W/selfcheck.done"; rm -rf "$d"; echo "selfcheck: PASSED"
}
do_s0() { need "$B" "run: build"; mkdir -p "$W/S0"; say "S0: the Toolkit's start"; template "$W/template.h5"; [ -e "$W/S0/loaded.h5" ] || ln -s "$W/template.h5" "$W/S0/loaded.h5"; state "$W/S0"; }
do_s1() {
  need "$B" "run: build"; local S=$W/S1 c=${S1_CKPT:-$W/S1/run/checkpoints/S1.ckpt}; mkdir -p "$S"; template "$W/template.h5"
  if [ ! -e "$S/loaded.h5" ]; then
    if [ ! -e "$c" ]; then need "${DATA:-DATA}" "give DATA=.../n17_65.values, or S1_CKPT=FILE"
      sed -e '/^\[\[observe/,$d' -e "s|^file = .*|file = \"$DATA\"|" -e 's|^t_end = .*|t_end = 138.24|' "$R4" > "$S/S1.toml"; printf '[checkpoint]\nkeep_last = true\n[[observe]]\nkind = "constraints"\nevery = 3.072\nlevel = 6\nr_in = 1.5\nr_out = 2.4\n' >> "$S/S1.toml"
      say "S1: Roemer to t = 138.24"; "$ROEMER" run --out "$S/run" "$S/S1.toml"; need "$c" "Roemer's saved state"; fi
    py seed "$W/template.h5" "$c" "$S/loaded.h5"; fi
  state "$S"
}
do_repeat() {
  local S=$W/S0 d=$W/S0/repeat r=0; [ -e "$S/repeat.done" ] && { echo "repeat: passed before"; return; }; need "$S/common.h5" "run: s0"; mkdir -p "$d"
  "$B" rates "$S/r/state.bin" "$d/rates.bin" "$R4"; "$B" own1 "$S/r/state.bin" "$d/own1.bin" "$R4"; py same "$S/r/rates.bin" "$d/rates.bin" || r=1; py same "$S/r/own1.bin" "$d/own1.bin" || r=1
  from "$d" rates "$S/loaded.h5" 0 1 "$STATE $RATES"; steps "$d" "$S/loaded.h5" $(( LAST < 4 ? LAST : 4 )); py sameout "$S/t/rates" "$d/rates" || r=1; py sameout "$S/t/steps_a" "$d/steps_a" || r=1
  [ $r -eq 0 ] || { echo "a program does not repeat itself: say so beside every verdict" >&2; return 1; }; touch "$S/repeat.done"; rm -rf "$d"; echo "repeat: PASSED"
}
do_control() {
  local key S=$W/S0 c w at; key=$(readlink -f "${1:?control KEY}"); need "$S/common.h5" "run: s0"; mkdir -p "$S/cases"
  while read -r c w at; do case "$c" in ''|\#*) continue;; esac; local d=$S/cases/$c extra=() saved=$S/cases/$c/loaded.h5; mkdir -p "$d"; [ -e "$d/done" ] && continue
    case $w in epsdiss) extra=(ML_BSSN::epsDiss=0.101);; order) extra=(Carpet::prolongation_order_space=3);; none|kpoint) ;; *) echo "$key: what is '$w'?" >&2; exit 2;; esac
    # (every case goes through the same steps, so that neither the time nor the files' names tell which it is)
    template "$d/template.h5" "${extra[@]}"; py transplant "$d/template.h5" "$S/loaded.h5" "$d/plain.h5"; if [ "$w" = kpoint ]; then py bump "$d/plain.h5" "$saved" $at 1e-8; else cp "$d/plain.h5" "$saved"; fi
    from "$d" rates "$saved" 0 1 "$STATE $RATES" "${extra[@]}"; steps "$d" "$saved" $(( LAST < 32 ? LAST : 32 )) "${extra[@]}"
    rm -f "$d/template.h5" "$d/plain.h5" "$saved"; touch "$d/done"; say "case $c is ready"; done < "$key"
}
cases() { ls "$W/S0/cases" 2>/dev/null; }
do_judge_control() { local c r=0; [ -n "$(cases)" ] || { echo "run: control KEY" >&2; exit 3; }; for c in $(cases); do say "case $c"; judge ab "$W/S0" "$c" || r=$?; done; [ $r -eq 0 ] || { echo "the cases are not judged to the end: see what is missing above" >&2; return $r; }; judge control "$W/S0" $(cases); }
do_ab() {
  local S=$W/${1:?ab S0 or S1}; need "$S/common.h5" "run: ${1,,}"
  grep -qs passed "$W/S0/verdicts/control.txt" || [ -n "${FORCE:-}" ] || { echo "the control has not passed (section 7): nothing is judged" >&2; exit 3; }
  say "$1: section 5, (a) and (b)"; judge ab "$S"
}
do_c() {
  local S=$W/${1:?c S0 or S1}; need "$S/common.h5" "run: ${1,,}"; mkdir -p "$S/r" "$S/t/long"; say "$1: $STEPS coarse steps"
  "$B" long "$S/r/state.bin" "$S/r/long" "$R4" "$STEPS"
  if [ ! -e "$S/t/long.$STEPS.done" ]; then [ -e "$S/t/long/checkpoint.chkpt.it_0.h5" ] || ln -s "$S/loaded.h5" "$S/t/long/checkpoint.chkpt.it_0.h5"
    py par "$RUNS/B2.par" "$S/t/long.par" Cactus::cctk_itlast=$((LAST * STEPS)) IO::filereader_ID_dir= IO::filereader_ID_files= IO::filereader_ID_vars= 'IO::recover="autoprobe"' IO::checkpoint_ID=no IO::checkpoint_every_walltime_hours=0.5 IO::checkpoint_keep=1 IOHDF5::checkpoint=yes IO::checkpoint_on_terminate=yes IOHDF5::out_every=$LAST 'IOHDF5::out_vars="ML_ADMConstraints::H"' "${QUIET[@]}"
    toolkit "$S/t" long; touch "$S/t/long.$STEPS.done"; fi
  judge long "$S"
}
case $what in
  build|selfcheck|s0|s1|repeat) do_$what;; control|ab|c) do_$what "$@";; judge-control) do_judge_control;; reveal) judge reveal "$W/S0" "${1:?reveal KEY}";;
  all) do_build; do_selfcheck; do_s0; do_repeat; do_control "$@"; do_judge_control; judge reveal "$W/S0" "$1"; do_ab S0 || [ $? -eq 3 ]; do_s1; do_ab S1;;
  *) echo "unknown: $what" >&2; exit 2;;
esac
