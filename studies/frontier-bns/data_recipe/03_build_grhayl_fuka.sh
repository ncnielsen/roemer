#!/usr/bin/env bash
# Step 3: GRHayL (S. Tootle's fork, branch additional_eos_tools) with HDF5; FUKA rebuilt with
# -DGRHAYL_EOS=ON; FUKA's BNS solver; the software's tools/fuka-export, all with GRHayL.
#
# Why the fork: FUKA (commit 34513e8) calls GRHayL's tabulated-EOS functions with the fork's
# signatures (they return double, e.g. ghl_tabulated_compute_P_from_rho); in upstream GRHayL main
# (Dec 2026) the same functions return ghl_error_codes_t, so FUKA does not compile against it.
# Naming shim: the fork installs libgrhayl.so and include/grhayl/, while FUKA's FindGRHAYL.cmake
# looks for a library called "ghl" and FUKA includes <ghl/ghl.h>; we add the two symlinks.
#
# Needs (FUKA's own dependencies are already installed on iconia): libhdf5-dev, cmake, MPI.
# Run time: ~10-20 min on 32 cores. Keeps a copy of the non-GRHayL FUKA library and BNS binaries.
set -euo pipefail
source "$(dirname "$0")/env.sh"
NJ=${NJ:-$(nproc)}

[ -d "$HDF5_INC" ] || { log "installing libhdf5-dev (sudo)"; sudo apt-get install -y libhdf5-dev; }
need cmake "apt install cmake"; need mpicxx "apt install libopenmpi-dev"
[ -d "$HOME_KADATH/include" ] || die "HOME_KADATH=$HOME_KADATH is not a FUKA tree"
( cd "$HOME_KADATH" && [ "$(git rev-parse --short=7 HEAD)" = "$FUKA_COMMIT" ] ) \
  || log "note: FUKA is not at $FUKA_COMMIT (the guide read $FUKA_COMMIT)"

# --- 1. GRHayL fork ---------------------------------------------------------------------------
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
[ -f "$GRHAYL_ROOT/lib/libgrhayl.so" ] || die "no $GRHAYL_ROOT/lib/libgrhayl.so"
ln -sfn grhayl "$GRHAYL_ROOT/include/ghl"
ln -sf libgrhayl.so "$GRHAYL_ROOT/lib/libghl.so"
ldd "$GRHAYL_ROOT/lib/libgrhayl.so" | grep -q hdf5 || die "libgrhayl.so is not linked with HDF5"
grep -q "double (\*ghl_tabulated_compute_P_from_rho)" "$GRHAYL_ROOT/include/ghl/ghl_eos_functions.h" \
  || die "GRHayL headers do not have the fork's signatures"
log "GRHayL installed in $GRHAYL_ROOT (shim: include/ghl, lib/libghl.so)"

# rpath, so that no LD_LIBRARY_PATH is needed at run time
LINK="-Wl,-rpath,$GRHAYL_ROOT/lib -Wl,-rpath,$HDF5_LIB"
CMAKE_GHL=(-DPAR_VERSION=ON -DCMAKE_BUILD_TYPE=Release -DGRHAYL_EOS=ON -DGRHAYL_ROOT="$GRHAYL_ROOT"
           -DCMAKE_EXE_LINKER_FLAGS="$LINK")

# --- 2. FUKA library with GRHayL ---------------------------------------------------------------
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

# --- 3. BNS solver with GRHayL -----------------------------------------------------------------
BNS="$HOME_KADATH/codes/FUKA/BNS"
if [ -d "$BNS/bin/Release" ] && [ ! -d "$BNS/bin/Release.no-grhayl" ]; then cp -a "$BNS/bin/Release" "$BNS/bin/Release.no-grhayl"; fi
mkdir -p "$BNS/build_grhayl" && cd "$BNS/build_grhayl"
cmake "${CMAKE_GHL[@]}" .. > "$WORK/bns_cmake.log" 2>&1 || die "BNS cmake failed: $WORK/bns_cmake.log"
make -j"$NJ" > "$WORK/bns_build.log" 2>&1 || die "BNS build failed: $WORK/bns_build.log"
ldd "$BNS/bin/Release/solve" | grep -q grhayl || die "solve is not linked with GRHayL"
log "BNS solver: $BNS/bin/Release/solve, reader (with GRHayL; the old ones in bin/Release.no-grhayl)"

# --- 4. the software's fuka-export with GRHayL -------------------------------------------------
FE_SRC="$WORK/src/fuka-export"
rm -rf "$FE_SRC"; mkdir -p "$FE_SRC"
if git -C "$TENSOR_DIR" cat-file -e "$FUKA_EXPORT_REF:tools/fuka-export/CMakeLists.txt" 2>/dev/null; then
  git -C "$TENSOR_DIR" archive "$FUKA_EXPORT_REF" tools/fuka-export | tar -x -C "$FE_SRC" --strip-components=2
elif [ -f "$TENSOR_DIR/tools/fuka-export/CMakeLists.txt" ]; then
  cp -a "$TENSOR_DIR/tools/fuka-export/." "$FE_SRC/"
else
  die "tools/fuka-export not found ($TENSOR_DIR, $FUKA_EXPORT_REF): git -C $TENSOR_DIR fetch origin"
fi
mkdir -p "$FE_SRC/build" && cd "$FE_SRC/build"
cmake -DCMAKE_BUILD_TYPE=Release -DPAR_VERSION=ON -DGRHAYL_EOS=ON -DGRHAYL_ROOT="$GRHAYL_ROOT" \
  -DCMAKE_EXE_LINKER_FLAGS="$LINK" .. > "$WORK/fuka_export_cmake.log" 2>&1 || die "fuka-export cmake failed: $WORK/fuka_export_cmake.log"
make > "$WORK/fuka_export_build.log" 2>&1 || die "fuka-export build failed (first build of this tool: read $WORK/fuka_export_build.log)"
mkdir -p "$WORK/bin" && cp fuka-export "$WORK/bin/"
log "fuka-export: $WORK/bin/fuka-export"
log "done"
