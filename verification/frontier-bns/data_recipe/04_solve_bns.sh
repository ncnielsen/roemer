#!/usr/bin/env bash
# Step 4: FUKA initial data for model 0000 of Wen et al. 2026 (1.35 + 1.35 Msun, non-spinning,
# coordinate separation 45 km, APRLDP table at T_beta = 0.01 MeV in beta equilibrium).
#
#   ./04_solve_bns.sh test9     resolution 9 only, in $BNS_DIR/res9   (checks table + GRHayL + solver)
#   ./04_solve_bns.sh prod      resolution 9 -> 11 (initial_resolution 9, res 11), in $BNS_DIR/res11
#   ./04_solve_bns.sh export    fuka-export --centres and the reader on the newest solution of res11
#
# Settings (environment): FUKA_VERSION (env.sh: 3, default, or 2), NP (MPI ranks), MPIRUN_ARGS (extra mpirun
# options). The runs go to $BNS_DIR (fuka3_bns_0000 for 3.0, fuka_bns_0000 for 2.4.5).
#
# FUKA 3.0 (FUKA3_COMPARISON.md): sparse Newton-Krylov with MUMPS, measured on iconia with 16 ranks of one thread:
# APRLDP res 9 in 392 s at 28 GB, Gamma = 2 res 9 -> 11 in 272 s at 26 GB. Defaults: NP=16, OMP_NUM_THREADS=1,
# OPENBLAS_NUM_THREADS=1; KADATH_LINSOLVE is FUKA 3.0's own switch (krylov, the default; mumps; scalapack): our
# 2.4.5 patch's value 1d is not one of them (3.0 stops on unknown KADATH_* values), so the script drops it. Files are
# named ...q<q>.r<res> (e.g. BNS_ECC_RED.<eos>.<dist>.<chi1>.<chi2>.<Mtot>.q1.r11.info). The rest of this header is
# about 2.4.5.
#
# Memory (the deciding constraint at resolution 11). Measured: 21 GB per rank with 6 ranks on iconia
# (~126 GB in all, more than iconia's 122 GB), and ScaLAPACK's redistribution of the Jacobian ran out
# of memory with 16 ranks on a 256 GB machine. So the total grows with the number of ranks: every rank
# holds its own copy of the spectral space and the equations besides its share of the matrix. A
# linear model M(NP) = A + B*NP through those two points gives B > 13 GB per rank and A < 48 GB:
#   NP = 4: ~90-100 GB    NP = 8: ~140-160 GB    NP = 10: ~170-200 GB    NP = 12: ~190-230 GB.
# Recommendation: res 11 on the 256 GB machine with NP=8 (about 100 GB of margin for the
# redistribution peak); NP=10 at most. On iconia (122 GB) only NP=4, with little margin and slowly;
# not recommended while other jobs run there. Resolution 9 needs much less matrix memory, but the per-rank
# part is not measured: test9 defaults to NP=8 on iconia; read mem.log.
# The script samples the machine's memory every 30 s into mem.log, so the model can be corrected
# after the first run.
#
# Speed: FUKA's Newton steps factor a dense Jacobian with ScaLAPACK, which calls the system BLAS.
# Debian/Ubuntu's libblas.so.3 is the slow reference BLAS unless OpenBLAS is installed
# (sudo apt install libopenblas-dev; it takes over libblas.so.3 through update-alternatives). With
# NP ranks on C cores, OPENBLAS_NUM_THREADS = C/NP uses the idle cores in the factorisation.
# Run time: not measured yet. Rough: res 9 about an hour with 8 ranks; res 11 the better part of a
# day to two days with 8 ranks (a Jacobian of order 10^5 unknowns, ~20-40 Newton steps over the
# stages TOTAL, TOTAL_BC, ECC_RED). Checkpoints are switched on (sequence_controls.checkpoint).
set -euo pipefail
source "$(dirname "$0")/env.sh"
MODE=${1:-}
# the final solution's suffix at resolution r: 3.0 ".r09.info"/".r11.info", 2.4.5 ".09.info"/".11.info"
res_suffix() { if [ "$FUKA_VERSION" = 3 ]; then printf '.r%02d.info' "$1"; else printf '.%02d.info' "$1"; fi; }
SOLVE="$HOME_KADATH/codes/FUKA/BNS/bin/Release/solve"
READER="$HOME_KADATH/codes/FUKA/BNS/bin/Release/reader"
NCORES=$(nproc)
MPIRUN=(mpirun)
[ "$(id -u)" = 0 ] && MPIRUN+=(--allow-run-as-root)

[ -x "$SOLVE" ] || die "no $SOLVE: run 03_build_grhayl_fuka.sh"
ldd "$SOLVE" | grep -q grhayl || die "$SOLVE is not built with GRHayL: run 03_build_grhayl_fuka.sh"
[ -e "$TABLE" ] || die "no table at $TABLE: run 02_make_aprldp_table.sh"
TABLE_ABS=$(readlink -f "$TABLE")

prepare() {  # dir res
  local dir=$1 res=$2
  mkdir -p "$dir"; cd "$dir"
  sed "s|TABLE_PATH|$TABLE_ABS|" "$RECIPE_DIR/fuka/aprldp.stellarcollapse.template" > aprldp.stellarcollapse
  if [ ! -f initial_bns.info ]; then
    log "writing FUKA's default configuration (solve without a configuration file)"
    "${MPIRUN[@]}" -np 1 "$SOLVE" > setup.log 2>&1 || true
    [ -f initial_bns.info ] || die "solve did not write initial_bns.info (see $dir/setup.log)"
    cp initial_bns.info initial_bns.info.default
  fi
  mapfile -t SETTINGS < <(grep -v '^#' "$RECIPE_DIR/fuka/bns_0000.settings" | sed '/^$/d' \
    | sed -e "s|EOSFILE|$dir/aprldp.stellarcollapse|" -e "s|=RES$|=$res|")
  python3 -I "$RECIPE_DIR/tools/edit_info.py" initial_bns.info "${SETTINGS[@]}"
  log "configuration: $dir/initial_bns.info"
}

run_solver() {  # np
  local np=$1
  export OMP_NUM_THREADS=1
  if [ "$FUKA_VERSION" = 3 ]; then
    # one thread per rank (as measured); KADATH_LINSOLVE=1d is our 2.4.5 patch's and unknown to 3.0
    export OPENBLAS_NUM_THREADS=1
    if [ "${KADATH_LINSOLVE:-}" = 1d ]; then log "KADATH_LINSOLVE=1d is for the patched 2.4.5: unset for FUKA 3.0"; unset KADATH_LINSOLVE; fi
  else
    export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-$(( NCORES / np > 0 ? NCORES / np : 1 ))}
  fi
  log "FUKA $FUKA_VERSION ($HOME_KADATH): solve with $np ranks (OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS${KADATH_LINSOLVE:+, KADATH_LINSOLVE=$KADATH_LINSOLVE}) in $PWD; log: solve.log, memory: mem.log"
  ldd "$SOLVE" | grep -E "blas|lapack|scalapack|mumps" | sed 's/^/  /'
  local timer=(); [ -x /usr/bin/time ] && timer=(/usr/bin/time -v)
  "${timer[@]}" "${MPIRUN[@]}" -np "$np" ${MPIRUN_ARGS:-} "$SOLVE" initial_bns.info > solve.log 2>&1 &
  local pid=$!
  # memory sampler: ends with the solver (waits on its PID, kill -0)
  ( while kill -0 "$pid" 2>/dev/null; do
      printf '%s %s\n' "$(date '+%F %T')" "$(free -g | awk '/^Mem:/ {print "used_GB=" $3, "avail_GB=" $7}')"
      sleep 30
    done ) > mem.log &
  wait "$pid" || die "solve failed (see $PWD/solve.log, mem.log)"
  grep -E "Elapsed \(wall|Maximum resident" solve.log || true
  awk -F'used_GB=' '{split($2, a, " "); if (a[1] + 0 > m) {m = a[1] + 0; l = $0}} END {print "peak memory sample: " l}' mem.log
}

case $MODE in
test9)
  prepare "$BNS_DIR/res9" 9
  run_solver "${NP:-$([ "$FUKA_VERSION" = 3 ] && echo 16 || echo 8)}"
  ls -t BNS_ECC_RED.*"$(res_suffix 9)" 2>/dev/null | head -1 | xargs -r "$READER" | tee reader.txt
  ;;
prod)
  prepare "$BNS_DIR/res11" 11
  run_solver "${NP:-$([ "$FUKA_VERSION" = 3 ] && echo 16 || echo 8)}"
  ls -t BNS_ECC_RED.*"$(res_suffix 11)" 2>/dev/null | head -1 | xargs -r "$READER" | tee reader.txt
  ;;
export)
  cd "$BNS_DIR/res11"
  ID=$(ls -t BNS_ECC_RED.*"$(res_suffix 11)" 2>/dev/null | head -1)
  [ -n "$ID" ] || die "no resolution-11 solution (BNS_ECC_RED.*$(res_suffix 11)) in $BNS_DIR/res11"
  [ -x "$FUKA_EXPORT_BIN" ] || die "no $FUKA_EXPORT_BIN: run 03_build_grhayl_fuka.sh with FUKA_VERSION=$FUKA_VERSION"
  "$READER" "$ID" | tee reader.txt
  "$FUKA_EXPORT_BIN" --centres "$ID" | tee centres.toml
  cat <<EOF

Next (the software, see the guide's FUKA chapter): put centres.toml into the run file
([[initial_data.star_centre]]), table = "$TABLE_ABS", cold_temperature_mev = 0.01, then
  roemer fuka-points bns.toml
  $FUKA_EXPORT_BIN -j $NCORES $BNS_DIR/res11/$ID bns.points bns.values
  roemer check bns.toml
EOF
  ;;
*) die "usage: $0 test9|prod|export";;
esac
