#!/usr/bin/env bash
# Step 2: make the APRLDP table (SROEOS, APR interaction in its low-density phase, SNA + NSE,
# electrons/positrons/photons from the bundled Timmes EOS) on the grid of Wen et al. 2026.
#
#   ./02_make_aprldp_table.sh [probe|sna|nse|merge|check|all]     (default: all = sna nse merge check)
#
# Stages (each writes into $WORK/table_build/<stage>/ and logs run time and peak memory):
#   probe  a small SNA and NSE table at the lowest temperatures (log10 T = -3.2 .. -2.0): checks that
#          the solvers converge where the paper's table goes beyond SROEOS's standard range
#          (T >= 1e-3 MeV). Minutes on 32 cores. Run it first.
#   sna    the SNA table: 433 x 343 x 133 = 19.8 M points (inputs/sna/). The User Guide (sec. 2):
#          "a few hours using 20 CPU cores to build the default SNA table" (16 M points);
#          expect ~3-8 h on 32 cores, RAM < 16 GB, file ~5 GB.
#   nse    the NSE table with $NSE_LIST nuclides: 739 x 343 x 133 = 33.7 M points (inputs/nse/).
#          Not timed in the sources (the SNA code is "the slowest component"); slower at low T.
#          Expect hours; RAM < 16 GB, file ~6 GB.
#   merge  SNA + NSE -> final table with e-, e+, photons: 420 x 167 x 66 (inputs/merge/), ~1.5 GB;
#          < 1 h, RAM ~ 20-30 GB (holds both input tables). Copied to $TABLE.
#   check  tools/check_table.py on $TABLE (datasets, ranges, munu, cold slice, TOV against
#          Schneider et al. 2019 Table III); ~1 min.
# SNA and NSE are independent: on a machine with many cores, `./02... sna & ./02... nse &` with
# OMP_NUM_THREADS set to half the cores each, then merge.
# Total disk: ~15 GB in $WORK/table_build.
set -euo pipefail
source "$(dirname "$0")/env.sh"

STAGES=("$@")
[ ${#STAGES[@]} -eq 0 ] && STAGES=(all)
[ "${STAGES[0]}" = all ] && STAGES=(sna nse merge check)

SRC="$SROEOS_DIR"
B="$WORK/table_build"
[ -x "$SRC/SNA/main" ] && [ -x "$SRC/NSE/main" ] && [ -x "$SRC/MERGE/merge_eos" ] || die "run 01_build_sroeos.sh first"
mkdir -p "$B" "$TABLE_DIR"
TIME=""; [ -x /usr/bin/time ] && TIME="/usr/bin/time -v"

run_logged() {  # dir logname cmd...
  local dir=$1 name=$2; shift 2
  log "running $name in $dir with OMP_NUM_THREADS=$OMP_NUM_THREADS (log: $dir/$name.log)"
  ( cd "$dir" && $TIME "$@" > "$name.log" 2>&1 ) || die "$name failed: see $dir/$name.log"
  grep -E "Elapsed \(wall|Maximum resident" "$dir/$name.log" | sed "s/^/[$name] /" || true
}

check_sna_input() {
  # the coefficient and surface blocks must be the repository's list_APR.in (only TABLE_INPUT differs)
  local strip='/^&SKYRME_TYPE/,$ { s/!.*//; s/[[:space:]]//g; /^$/d; p }'
  diff <(sed -n "$strip" "$RECIPE_DIR/inputs/sna/APRLDP.in") <(sed -n "$strip" "$SRC/SNA/input/list_APR.in") >/dev/null \
    || die "inputs/sna/APRLDP.in differs from $SRC/SNA/input/list_APR.in outside TABLE_INPUT"
  grep -qi "ldp_only *= *.true." "$RECIPE_DIR/inputs/sna/APRLDP.in" || die "ldp_only not set"
}

setup_sna() {  # dir space.in
  mkdir -p "$1/input"
  cp "$RECIPE_DIR/inputs/sna/APRLDP.in" "$1/input/skyrme.in"
  cp "$2" "$1/input/space.in"
  ln -sf "$SRC/SNA/src.tar.gz" "$1/src.tar.gz"     # embedded in the table (Formaline)
}

setup_nse() {  # dir space.in
  mkdir -p "$1/input"
  cp "$2" "$1/input/space.in"
  sed "s/NSE_NUCLIDES/NSE_${NSE_LIST}/g" "$RECIPE_DIR/inputs/nse/output.in" > "$1/input/output.in"
  ln -sf "$SRC/NSE/tables/list_${NSE_LIST}" "$1/input/list.in"
  ln -sf "$SRC/NSE/input/isotopes.in" "$1/input/isotopes.in"
  ln -sf "$SRC/NSE/input/partition.in" "$1/input/partition.in"
  ln -sf "$SRC/NSE/src.tar.gz" "$1/src.tar.gz"
  [ -f "$SRC/NSE/tables/list_${NSE_LIST}" ] || die "no NSE list $SRC/NSE/tables/list_${NSE_LIST}"
}

newest() { ls -t $1 2>/dev/null | head -1; }

for stage in "${STAGES[@]}"; do
  case $stage in
  probe)
    check_sna_input
    P="$B/probe"; rm -rf "$P"; mkdir -p "$P"
    cat > "$P/space_sna.in" <<'EOF'
&space_list
yp_min = 0.0049D0, yp_max = 0.6649D0, Yp_spacing = 0.015D0,
log10n_min = -4.0d0, log10n_max = 0.8d0, steps_per_decade_in_n = 10.D0,
log10T_min = -3.2d0, log10T_max = -2.0d0, steps_per_decade_in_T = 5.D0,
/

EOF
    cat > "$P/space_nse.in" <<'EOF'
&space_list
yp_min = 0.0049D0, yp_max = 0.6649D0, Yp_spacing = 0.015D0,
log10n_min = -13.3d0, log10n_max = -1.0d0, steps_per_decade_in_n = 10.D0,
log10T_min = -3.2d0, log10T_max = -2.0d0, steps_per_decade_in_T = 5.D0,
/

EOF
    setup_sna "$P/sna" "$P/space_sna.in"; run_logged "$P/sna" probe_sna "$SRC/SNA/main"
    setup_nse "$P/nse" "$P/space_nse.in"; run_logged "$P/nse" probe_nse "$SRC/NSE/main"
    for f in "$(newest "$P/sna/EOS_APRLDP/*.h5")" "$(newest "$P/nse/NSE_${NSE_LIST}/*.h5")"; do
      [ -n "$f" ] || die "probe table missing"
      python3 -I "$RECIPE_DIR/tools/check_table.py" --scan-only "$f" || log "probe: $f has non-finite values or is a partial (SNA- or NSE-only) table: see the output above"
    done
    log "probe done: look for failed points in $P/*/probe_*.log before the full run"
    ;;
  sna)
    check_sna_input
    setup_sna "$B/sna" "$RECIPE_DIR/inputs/sna/space.in"
    run_logged "$B/sna" sna "$SRC/SNA/main"
    log "SNA table: $(newest "$B/sna/EOS_APRLDP/*.h5")"
    ;;
  nse)
    setup_nse "$B/nse" "$RECIPE_DIR/inputs/nse/space.in"
    run_logged "$B/nse" nse "$SRC/NSE/main"
    log "NSE table: $(newest "$B/nse/NSE_${NSE_LIST}/*.h5")"
    ;;
  merge)
    SNA_T=$(newest "$B/sna/EOS_APRLDP/*.h5"); NSE_T=$(newest "$B/nse/NSE_${NSE_LIST}/*.h5")
    [ -n "$SNA_T" ] && [ -n "$NSE_T" ] || die "SNA or NSE table missing (run the sna and nse stages)"
    M="$B/merge"; mkdir -p "$M/input"
    sed -e "s|SNA_TABLE|$SNA_T|" -e "s|NSE_TABLE|$NSE_T|" -e "s|APRLDP_NUCLIDES|APRLDP_${NSE_LIST}|" \
      "$RECIPE_DIR/inputs/merge/tables.in.template" > "$M/input/tables.in"
    cp "$RECIPE_DIR/inputs/merge/space.in" "$RECIPE_DIR/inputs/merge/transition.in" "$M/input/"
    ln -sf "$SRC/MERGE/src.tar.gz" "$M/src.tar.gz"
    run_logged "$M" merge "$SRC/MERGE/merge_eos"
    OUT=$(newest "$M/APRLDP_${NSE_LIST}_rho*_temp*_ye*.h5")
    [ -n "$OUT" ] || OUT=$(newest "$M/*.h5")
    [ -n "$OUT" ] || die "merged table not found in $M"
    cp "$OUT" "$TABLE_DIR/"
    ln -sf "$TABLE_DIR/$(basename "$OUT")" "$TABLE"
    ( cd "$TABLE_DIR" && sha256sum "$(basename "$OUT")" > "$(basename "$OUT").sha256" )
    log "table: $TABLE -> $(basename "$OUT") ($(du -h "$OUT" | cut -f1))"
    ;;
  check)
    [ -e "$TABLE" ] || die "no table at $TABLE"
    python3 -I "$RECIPE_DIR/tools/check_table.py" "$TABLE" --t-beta 0.01 ${REF_TABLE:+--ref "$REF_TABLE"} \
      | tee "$TABLE_DIR/check_table.txt" || log "check reported problems: see $TABLE_DIR/check_table.txt"
    cat <<EOF

Also run the software's own reader on the table (feat/tabulated-eos; prints ranges, cold slice, TOV stars,
recovery round trips):
  NR_EOS_TABLE=$TABLE cargo test --release -p numerical-relativity --lib real_table -- --ignored --nocapture
EOF
    ;;
  *) die "unknown stage '$stage' (probe|sna|nse|merge|check|all)";;
  esac
done
