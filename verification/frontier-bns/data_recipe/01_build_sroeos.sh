#!/usr/bin/env bash
# Step 1: fetch and build SROEOS with the APR interaction (SNA, NSE, MERGE).
#   Schneider, Roberts & Ott 2017 (PRC 96, 065802, arXiv:1707.01527): the SRO framework;
#   Schneider, Constantinou, Muccioli & Prakash 2019 (PRC 100, 025803, arXiv:1901.09652): APR in SRO.
#   The APR code is a fork of SROEOS: bitbucket.org/andschn/apreos (stellarcollapse.org/APREOS.html).
#   Electrons, positrons and photons: the Timmes EOS bundled in eleos/ (Timmes & Arnett 1999),
#   added by MERGE.
# Needs: git, gfortran, g++, make, HDF5 with Fortran (libhdf5-dev), LAPACK, BLAS.
# Run time: ~5 min. Disk: ~100 MB.
set -euo pipefail
source "$(dirname "$0")/env.sh"

if ! command -v gfortran >/dev/null || [ ! -d "$HDF5_INC" ]; then
  log "installing build dependencies (sudo)"
  sudo apt-get update -qq
  sudo apt-get install -y git gfortran g++ make libhdf5-dev liblapack-dev libblas-dev python3-numpy python3-h5py
fi
need gfortran "apt install gfortran"; need git "apt install git"
ls "$HDF5_LIB"/libhdf5_fortran.* >/dev/null 2>&1 || die "no libhdf5_fortran in $HDF5_LIB (set HDF5_LIB)"
ls "$HDF5_INC"/hdf5.mod >/dev/null 2>&1 || die "no hdf5.mod in $HDF5_INC (set HDF5_INC)"

mkdir -p "$WORK/src"
if [ ! -d "$SROEOS_DIR/.git" ]; then
  log "cloning $SROEOS_URL"
  git clone "$SROEOS_URL" "$SROEOS_DIR"
fi
cd "$SROEOS_DIR"
git fetch -q origin || true
git checkout -q "$SROEOS_COMMIT"
log "SROEOS at $(git log -1 --format='%h %ad %s' --date=short)"

# make.inc: as make_inc_examples/make.inc.GNU_desktop, without -fcheck=all (slow) and with
# -fallow-argument-mismatch for current gfortran (>= 10) on the old LAPACK-style calls.
# -finit-local-zero is kept: the examples all use it.
cat > make.inc <<MAKEINC
 F95        = gfortran
 CXX        = g++
 CXXFLAGS   = -O2
 OPTION     = -O2 -fopenmp -finit-local-zero -ffree-line-length-none -fallow-argument-mismatch
 LDFLAGS    =
HDF5LIBS=-L$HDF5_LIB -lhdf5_fortran -lhdf5
HDF5INCS=-I$HDF5_INC
LAPACKLIBS=-llapack
BLASLIBS=-lblas
MODDIR=-Jmod
MAKEINC
# Set FCHECK=1 to rebuild with run-time checks (as the upstream examples) when debugging.
if [ "${FCHECK:-0}" = 1 ]; then sed -i 's/^ OPTION     = -O2/ OPTION     = -O2 -g -fcheck=all/' make.inc; fi

# fix (18 Dec 2026): MERGE reads the SNA dataset "uapr", SNA writes it as "u_apr" (f0fc21f); no-op once applied
git apply --check "$RECIPE_DIR/apreos_merge_uapr.patch" 2>/dev/null && git apply "$RECIPE_DIR/apreos_merge_uapr.patch"
for part in SNA NSE MERGE; do
  log "building $part"
  ( cd "$part" && make > "$WORK/build_${part}.log" 2>&1 ) || die "$part build failed: see $WORK/build_${part}.log"
done
[ -x SNA/main ] && [ -x NSE/main ] && [ -x MERGE/merge_eos ] || die "executables missing (SNA/main, NSE/main, MERGE/merge_eos)"

# A quick functional test (a small SNA and NSE table at the lowest temperatures) is the
# "probe" stage of 02_make_aprldp_table.sh.
log "done: SNA/main NSE/main MERGE/merge_eos in $SROEOS_DIR"
