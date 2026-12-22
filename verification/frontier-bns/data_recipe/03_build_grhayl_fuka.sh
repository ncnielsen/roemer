#!/usr/bin/env bash
# Step 3: GRHayL (S. Tootle's fork, branch additional_eos_tools) with HDF5; FUKA with GRHayL and its BNS solver;
# the software's tools/fuka-export, all with GRHayL. FUKA_VERSION (env.sh) picks the FUKA:
#
#   FUKA_VERSION=3 (default): FUKA 3.0 RC (FUKA-ID/fuka pull request #19 at $FUKA3_COMMIT) in $FUKA3_DIR: the
#     normal library with MPI, MUMPS (sparse Newton-Krylov) and GRHayL, the BNS solver; then the exporter-only library
#     (-DKADATH_EXPORTER_ONLY=ON: no MPI/ScaLAPACK/MUMPS) in a git worktree $FUKA3_EXPORT_DIR at the same commit, and
#     fuka-export against it. Needs MUMPS 5.9.2 with 64-bit METIS/ParMETIS/Scotch, netlib ScaLAPACK and OpenBLAS from
#     spack (FUKA3_COMPARISON.md); the script asks spack for their prefixes unless MUMPS_ROOT, METIS_ROOT,
#     PARMETIS_ROOT, SCOTCH_ROOT, SCALAPACK_LIBRARIES, LAPACK_LIBRARIES are given.
#   FUKA_VERSION=2: FUKA 2.4.5 (34513e8) in $FUKA2_DIR with our low-memory patch, rebuilt with GRHayL; fuka-export
#     against it.
#
# Why the GRHayL fork: FUKA (34513e8 and 3.0) calls GRHayL's tabulated-EOS functions with the fork's signatures (they
# return double, e.g. ghl_tabulated_compute_P_from_rho); in upstream GRHayL main (Dec 2026) the same functions return
# ghl_error_codes_t, so FUKA does not compile against it. Naming shim: the fork installs libgrhayl.so and
# include/grhayl/, while FUKA looks for a library called "ghl", for include/ghl.h (find_path) and includes
# <ghl/ghl.h>; we add three symlinks and give -DGRHAYL_INCLUDE_DIR=$GRHAYL_ROOT/include.
#
# Needs (FUKA's own dependencies are already installed on iconia): libhdf5-dev, cmake (3.16+ for FUKA 3.0), MPI.
# Run time: ~10-20 min on 32 cores. FUKA 2: keeps a copy of the non-GRHayL library and BNS binaries.
set -euo pipefail
source "$(dirname "$0")/env.sh"
NJ=${NJ:-$(nproc)}

[ -d "$HDF5_INC" ] || { log "installing libhdf5-dev (sudo)"; sudo apt-get install -y libhdf5-dev; }
need cmake "apt install cmake"; need mpicxx "apt install libopenmpi-dev"
log "FUKA_VERSION=$FUKA_VERSION, HOME_KADATH=$HOME_KADATH"

# --- 1. GRHayL fork ---------------------------------------------------------------------------
if [ -f "$GRHAYL_ROOT/lib/libgrhayl.so" ] && [ "${REBUILD_GRHAYL:-0}" != 1 ]; then
  log "GRHayL already installed in $GRHAYL_ROOT (REBUILD_GRHAYL=1 rebuilds it)"
else
  if [ ! -d "$GRHAYL_SRC/.git" ]; then
    git clone -b "$GRHAYL_BRANCH" "$GRHAYL_URL" "$GRHAYL_SRC"
  fi
  cd "$GRHAYL_SRC"
  git remote get-url tootle >/dev/null 2>&1 || git remote add tootle "$GRHAYL_URL"
  git fetch -q tootle "$GRHAYL_BRANCH"
  git checkout -q "$GRHAYL_COMMIT"
  log "GRHayL at $(git log -1 --format='%h %ad %s' --date=short)"
  CC=gcc ./configure -r --prefix="$GRHAYL_ROOT" --buildtype=production \
    --hdf5inc="$HDF5_INC" --hdf5lib="$HDF5_LIB" > "$WORK/grhayl_configure.log" 2>&1 \
    || die "GRHayL configure failed: $WORK/grhayl_configure.log"
  make -j"$NJ" > "$WORK/grhayl_build.log" 2>&1 || die "GRHayL build failed: $WORK/grhayl_build.log"
  make install >> "$WORK/grhayl_build.log" 2>&1
fi
[ -f "$GRHAYL_ROOT/lib/libgrhayl.so" ] || die "no $GRHAYL_ROOT/lib/libgrhayl.so"
ln -sfn grhayl "$GRHAYL_ROOT/include/ghl"
ln -sf ghl/ghl.h "$GRHAYL_ROOT/include/ghl.h"      # FUKA's find_path(... NAMES ghl.h ...)
ln -sf libgrhayl.so "$GRHAYL_ROOT/lib/libghl.so"
ldd "$GRHAYL_ROOT/lib/libgrhayl.so" | grep -q hdf5 || die "libgrhayl.so is not linked with HDF5"
grep -q "double (\*ghl_tabulated_compute_P_from_rho)" "$GRHAYL_ROOT/include/ghl/ghl_eos_functions.h" \
  || die "GRHayL headers do not have the fork's signatures"
log "GRHayL in $GRHAYL_ROOT (shim: include/ghl, include/ghl.h, lib/libghl.so)"

# rpath, so that no LD_LIBRARY_PATH is needed at run time
LINK="-Wl,-rpath,$GRHAYL_ROOT/lib -Wl,-rpath,$HDF5_LIB"

# tools/fuka-export from the software's repository into $1
fetch_fuka_export() {
  local dst=$1
  rm -rf "$dst"; mkdir -p "$dst"
  if git -C "$TENSOR_DIR" cat-file -e "$FUKA_EXPORT_REF:tools/fuka-export/CMakeLists.txt" 2>/dev/null; then
    git -C "$TENSOR_DIR" archive "$FUKA_EXPORT_REF" tools/fuka-export | tar -x -C "$dst" --strip-components=2
  elif [ -f "$TENSOR_DIR/tools/fuka-export/CMakeLists.txt" ]; then
    cp -a "$TENSOR_DIR/tools/fuka-export/." "$dst/"
  else
    die "tools/fuka-export not found ($TENSOR_DIR, $FUKA_EXPORT_REF): git -C $TENSOR_DIR fetch origin"
  fi
}

if [ "$FUKA_VERSION" = 3 ]; then
  need git "apt install git"
  # --- 2. FUKA 3.0 at the pinned commit ---------------------------------------------------------
  if [ ! -d "$FUKA3_DIR/.git" ]; then
    git clone "$FUKA3_URL" "$FUKA3_DIR"
  fi
  git -C "$FUKA3_DIR" cat-file -e "$FUKA3_COMMIT^{commit}" 2>/dev/null \
    || git -C "$FUKA3_DIR" fetch -q origin "pull/$FUKA3_PR/head:fuka3-rc"
  if [ "$(git -C "$FUKA3_DIR" rev-parse --short=7 HEAD)" != "$FUKA3_COMMIT" ]; then
    [ -z "$(git -C "$FUKA3_DIR" status --porcelain --untracked-files=no)" ] || die "$FUKA3_DIR has local changes and is not at $FUKA3_COMMIT"
    git -C "$FUKA3_DIR" checkout -q "$FUKA3_COMMIT"
  fi
  log "FUKA 3.0 at $(git -C "$FUKA3_DIR" log -1 --format='%h %ad %s' --date=short)"

  # --- 3. MUMPS, orderings, ScaLAPACK, OpenBLAS: one BLAS (spack's) for all of them ----------------
  spack_prefix() {  # spec -> install prefix (empty if spack or the package is missing)
    command -v spack >/dev/null 2>&1 || { [ -f "$SPACK_ROOT/share/spack/setup-env.sh" ] && source "$SPACK_ROOT/share/spack/setup-env.sh"; }
    command -v spack >/dev/null 2>&1 && spack location -i "$1" 2>/dev/null | head -1 || true
  }
  # LAPACK/BLAS: spack's OpenBLAS (the one MUMPS links) for the library and the exporter-only library alike
  : "${LAPACK_LIBRARIES:=$(p=$(spack_prefix openblas); [ -n "$p" ] && ls "$p"/lib*/libopenblas.so 2>/dev/null | head -1)}"
  # SCALAPACK_LIBRARIES / LAPACK_LIBRARIES on the command line: FUKA's find_package(scalapack CONFIG) otherwise finds a
  # CMake package that needs MPI::MPI_C, which Kadath does not load (a failed try_run); the system ScaLAPACK would pull
  # the system libblas.so.3 beside spack's OpenBLAS (start-up error "undefined symbol: sgemv_thread_n").
  CMAKE3=(-DCMAKE_BUILD_TYPE=Release -DGRHAYL_EOS=ON -DGRHAYL_ROOT="$GRHAYL_ROOT"
          -DGRHAYL_INCLUDE_DIR="$GRHAYL_ROOT/include" -DCMAKE_EXE_LINKER_FLAGS="$LINK")

  # --- 4. the library (MPI, MUMPS, GRHayL) and the BNS solver (kept when built: REBUILD_FUKA3=1 rebuilds) --
  export HOME_KADATH=$FUKA3_DIR
  BNS="$FUKA3_DIR/codes/FUKA/BNS"
  if [ -x "$BNS/bin/Release/solve" ] && ldd "$BNS/bin/Release/solve" | grep -q grhayl && [ "${REBUILD_FUKA3:-0}" != 1 ]; then
    log "FUKA 3.0 solver already built with GRHayL: $BNS/bin/Release/solve (REBUILD_FUKA3=1 rebuilds it)"
  else
    : "${MUMPS_ROOT:=$(spack_prefix mumps)}"
    : "${METIS_ROOT:=$(spack_prefix metis)}"
    : "${PARMETIS_ROOT:=$(spack_prefix parmetis)}"
    : "${SCOTCH_ROOT:=$(spack_prefix scotch)}"
    : "${SCALAPACK_LIBRARIES:=$(p=$(spack_prefix netlib-scalapack); [ -n "$p" ] && ls "$p"/lib*/libscalapack.so 2>/dev/null | head -1)}"
    for v in MUMPS_ROOT METIS_ROOT PARMETIS_ROOT SCOTCH_ROOT SCALAPACK_LIBRARIES LAPACK_LIBRARIES; do
      [ -n "${!v}" ] || die "$v not found. Install with spack (FUKA3_COMPARISON.md; FUKA's installation.md, MUMPS):
  spack add 'metis@5.1.0 +int64' 'parmetis@4.0.3 +int64' 'scotch +int64 +mpi +esmumps ~metis' openblas netlib-scalapack
  spack add 'mumps@5.9.2 +double ~complex ~float +metis +parmetis +ptscotch +openmp ~int64 ^openmpi ^netlib-scalapack ^openblas'
  spack install
(with the system's OpenMPI as an external), or set $v."
      log "  $v=${!v}"
    done
    export MUMPS_ROOT METIS_ROOT PARMETIS_ROOT SCOTCH_ROOT
    mkdir -p "$FUKA3_DIR/build_release/build" && cd "$FUKA3_DIR/build_release/build"
    cmake "${CMAKE3[@]}" -DSCALAPACK_LIBRARIES="$SCALAPACK_LIBRARIES" -DLAPACK_LIBRARIES="$LAPACK_LIBRARIES" .. \
      > "$WORK/fuka3_cmake.log" 2>&1 || die "FUKA 3.0 cmake failed: $WORK/fuka3_cmake.log"
    grep -E "^-- +MUMPS:" "$WORK/fuka3_cmake.log" | sed 's/^/  /' || true
    ! grep -qE "^-- +MUMPS: +off" "$WORK/fuka3_cmake.log" || die "FUKA 3.0 configured without MUMPS (MUMPS_ROOT=$MUMPS_ROOT; $WORK/fuka3_cmake.log)"
    make -j"$NJ" > "$WORK/fuka3_build.log" 2>&1 || die "FUKA 3.0 build failed: $WORK/fuka3_build.log"
    log "FUKA 3.0 library: $FUKA3_DIR/lib/libkadath.a"
    mkdir -p "$BNS/build" && cd "$BNS/build"
    cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXE_LINKER_FLAGS="$LINK" .. > "$WORK/fuka3_bns_cmake.log" 2>&1 \
      || die "BNS cmake failed: $WORK/fuka3_bns_cmake.log"
    make -j"$NJ" > "$WORK/fuka3_bns_build.log" 2>&1 || die "BNS build failed: $WORK/fuka3_bns_build.log"
    ldd "$BNS/bin/Release/solve" | grep -q grhayl || die "solve is not linked with GRHayL"
    ldd "$BNS/bin/Release/solve" | grep -q mumps || log "note: solve is not linked with a shared MUMPS (static, or none: check $WORK/fuka3_cmake.log)"
    [ "$(ldd "$BNS/bin/Release/solve" | grep -cE 'lib(open)?blas')" -le 1 ] || log "warning: more than one BLAS in solve: $(ldd "$BNS/bin/Release/solve" | grep -E 'blas' | tr -s ' \t' ' ')"
    log "BNS solver: $BNS/bin/Release/solve, reader"
  fi

  # --- 5. the exporter-only library in a worktree at the same commit ------------------------------
  if [ ! -e "$FUKA3_EXPORT_DIR/.git" ]; then
    git -C "$FUKA3_DIR" worktree add --detach "$FUKA3_EXPORT_DIR" "$FUKA3_COMMIT"
  fi
  [ "$(git -C "$FUKA3_EXPORT_DIR" rev-parse --short=7 HEAD)" = "$FUKA3_COMMIT" ] || git -C "$FUKA3_EXPORT_DIR" checkout -q --detach "$FUKA3_COMMIT"
  export HOME_KADATH=$FUKA3_EXPORT_DIR
  mkdir -p "$FUKA3_EXPORT_DIR/build_release/build" && cd "$FUKA3_EXPORT_DIR/build_release/build"
  cmake "${CMAKE3[@]}" -DKADATH_EXPORTER_ONLY=ON ${LAPACK_LIBRARIES:+-DLAPACK_LIBRARIES="$LAPACK_LIBRARIES"} .. \
    > "$WORK/fuka3_export_lib_cmake.log" 2>&1 || die "exporter-only library cmake failed: $WORK/fuka3_export_lib_cmake.log"
  grep -q "exporter-only" "$WORK/fuka3_export_lib_cmake.log" || die "not an exporter-only configuration ($WORK/fuka3_export_lib_cmake.log)"
  make -j"$NJ" > "$WORK/fuka3_export_lib_build.log" 2>&1 || die "exporter-only library build failed: $WORK/fuka3_export_lib_build.log"
  log "FUKA 3.0 exporter-only library: $FUKA3_EXPORT_DIR/lib/libkadath.a"

  # --- 6. fuka-export against it -------------------------------------------------------------------
  FE_SRC="$WORK/src/fuka-export-v3"
  fetch_fuka_export "$FE_SRC"
  mkdir -p "$FE_SRC/build" && cd "$FE_SRC/build"
  cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXE_LINKER_FLAGS="$LINK" .. > "$WORK/fuka_export_v3_cmake.log" 2>&1 \
    || die "fuka-export cmake failed: $WORK/fuka_export_v3_cmake.log"
  grep -q "fuka-export: FUKA 3.0, exporter-only" "$WORK/fuka_export_v3_cmake.log" || die "fuka-export did not find the exporter-only library"
  make > "$WORK/fuka_export_v3_build.log" 2>&1 || die "fuka-export build failed: $WORK/fuka_export_v3_build.log"
  ! ldd fuka-export | grep -q libmpi || die "fuka-export links MPI: not the exporter-only library"
  ldd fuka-export | grep -q grhayl || die "fuka-export is not linked with GRHayL"
else
  # --- 2. FUKA 2.4.5 library with GRHayL -----------------------------------------------------------
  [ -d "$HOME_KADATH/include" ] || die "HOME_KADATH=$HOME_KADATH is not a FUKA tree"
  ( cd "$HOME_KADATH" && [ "$(git rev-parse --short=7 HEAD)" = "$FUKA_COMMIT" ] ) \
    || log "note: FUKA is not at $FUKA_COMMIT (the guide read $FUKA_COMMIT)"
  CMAKE_GHL=(-DPAR_VERSION=ON -DCMAKE_BUILD_TYPE=Release -DGRHAYL_EOS=ON -DGRHAYL_ROOT="$GRHAYL_ROOT"
             -DCMAKE_EXE_LINKER_FLAGS="$LINK")
  cd "$HOME_KADATH"
  # the low-memory linear solve (FUKA_MEMORY.md; validated 18 Dec 2026: res 9 equal to stock to 6e-11); no-op once applied
  git -C "$HOME_KADATH" apply --check "$RECIPE_DIR/fuka/do_newton_lowmem.patch" 2>/dev/null \
    && git -C "$HOME_KADATH" apply "$RECIPE_DIR/fuka/do_newton_lowmem.patch"
  git -C "$HOME_KADATH" apply --reverse --check "$RECIPE_DIR/fuka/do_newton_lowmem.patch" 2>/dev/null \
    || die "the low-memory patch is not applied in $HOME_KADATH"
  [ -f lib/libkadath.a ] && [ ! -f lib/libkadath.a.no-grhayl ] && cp lib/libkadath.a lib/libkadath.a.no-grhayl
  mkdir -p build_release/build_grhayl && cd build_release/build_grhayl
  cmake "${CMAKE_GHL[@]}" .. > "$WORK/fuka_cmake.log" 2>&1 || die "FUKA cmake failed: $WORK/fuka_cmake.log"
  grep -q "GRHAYL_INCLUDES: $GRHAYL_ROOT/include" "$WORK/fuka_cmake.log" || die "FUKA did not pick up GRHayL (see $WORK/fuka_cmake.log)"
  make -j"$NJ" > "$WORK/fuka_build.log" 2>&1 || die "FUKA build failed: $WORK/fuka_build.log"
  log "FUKA library rebuilt with GRHayL ($HOME_KADATH/lib/libkadath.a)"

  # --- 3. BNS solver with GRHayL -------------------------------------------------------------------
  BNS="$HOME_KADATH/codes/FUKA/BNS"
  if [ -d "$BNS/bin/Release" ] && [ ! -d "$BNS/bin/Release.no-grhayl" ]; then cp -a "$BNS/bin/Release" "$BNS/bin/Release.no-grhayl"; fi
  mkdir -p "$BNS/build_grhayl" && cd "$BNS/build_grhayl"
  cmake "${CMAKE_GHL[@]}" .. > "$WORK/bns_cmake.log" 2>&1 || die "BNS cmake failed: $WORK/bns_cmake.log"
  make -j"$NJ" > "$WORK/bns_build.log" 2>&1 || die "BNS build failed: $WORK/bns_build.log"
  ldd "$BNS/bin/Release/solve" | grep -q grhayl || die "solve is not linked with GRHayL"
  log "BNS solver: $BNS/bin/Release/solve, reader (with GRHayL; the old ones in bin/Release.no-grhayl)"

  # --- 4. the software's fuka-export with GRHayL ---------------------------------------------------
  FE_SRC="$WORK/src/fuka-export-v2"
  fetch_fuka_export "$FE_SRC"
  mkdir -p "$FE_SRC/build" && cd "$FE_SRC/build"
  cmake -DCMAKE_BUILD_TYPE=Release -DPAR_VERSION=ON -DGRHAYL_EOS=ON -DGRHAYL_ROOT="$GRHAYL_ROOT" \
    -DCMAKE_EXE_LINKER_FLAGS="$LINK" .. > "$WORK/fuka_export_v2_cmake.log" 2>&1 || die "fuka-export cmake failed: $WORK/fuka_export_v2_cmake.log"
  make > "$WORK/fuka_export_v2_build.log" 2>&1 || die "fuka-export build failed: $WORK/fuka_export_v2_build.log"
fi
mkdir -p "$(dirname "$FUKA_EXPORT_BIN")" && cp fuka-export "$FUKA_EXPORT_BIN"
log "fuka-export: $FUKA_EXPORT_BIN"
log "done"
