# Shared settings for the data recipe; sourced by 01..04. Override any of them in the
# environment before running a script, e.g.  WORK=/scratch/frontier ./02_make_aprldp_table.sh
RECIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Where sources, builds, tables and runs go (needs ~40 GB free for the table step).
: "${WORK:=$HOME/frontier-bns}"
# SROEOS with the APR interaction (Schneider et al. 2019): bitbucket.org/andschn/apreos.
: "${SROEOS_URL:=https://bitbucket.org/andschn/apreos}"
: "${SROEOS_COMMIT:=f0fc21f}"          # master, 23 May 2022 (the published tables: 180edd5 + local changes)
: "${SROEOS_DIR:=$WORK/src/apreos}"
# Threads for SNA / NSE / MERGE (OpenMP): physical cores.
: "${OMP_NUM_THREADS:=$(lscpu -p=CORE 2>/dev/null | grep -v '^#' | sort -u | wc -l)}"
export OMP_NUM_THREADS
# NSE nuclide list (SROEOS NSE/tables/list_N): 3335 as the published APRLDP_3335 table.
: "${NSE_LIST:=3335}"

# FUKA: version 3 (default since the Author's decision of 18 Dec 2026, FUKA3_COMPARISON.md) or 2 (2.4.5 with our
# low-memory patch, the cross-check). FUKA_VERSION=2 ./04_solve_bns.sh ... selects 2.4.5 for one command.
: "${FUKA_VERSION:=3}"
# FUKA 3.0 release candidate: FUKA-ID/fuka pull request #19, branch release/v3.0.0, pinned at c428d62 (10 Dec 2026).
# FUKA3_DIR: the normal (MPI, MUMPS, GRHayL) library and the BNS solver; FUKA3_EXPORT_DIR: a git worktree of it at the
# same commit with the exporter-only library (no MPI/ScaLAPACK/MUMPS, DEFAULT_KAD_MEM) for fuka-export. The solvers
# need the normal library (its memory pools), so the two live in separate trees.
: "${FUKA3_URL:=https://github.com/FUKA-ID/fuka}"
: "${FUKA3_PR:=19}"
: "${FUKA3_COMMIT:=c428d62}"
: "${FUKA3_DIR:=$HOME/fuka/fuka3}"
: "${FUKA3_EXPORT_DIR:=$HOME/fuka/fuka3-export}"
# MUMPS and its 64-bit orderings, ScaLAPACK and OpenBLAS from spack (FUKA3_COMPARISON.md, "Building it"); each
# *_ROOT may be given instead (03 asks spack for the ones not set).
: "${SPACK_ROOT:=$HOME/spack}"
# FUKA 2.4.5 (on iconia: ~/fuka/fuka, commit 34513e8, with fuka/do_newton_lowmem.patch).
: "${FUKA2_DIR:=$HOME/fuka/fuka}"
: "${FUKA_COMMIT:=34513e8}"
# HOME_KADATH follows FUKA_VERSION (a HOME_KADATH from the login shell is not used: set FUKA3_DIR / FUKA2_DIR).
case $FUKA_VERSION in
  3) HOME_KADATH=$FUKA3_DIR; FUKA_EXPORT_HOME=$FUKA3_EXPORT_DIR ;;
  2) HOME_KADATH=$FUKA2_DIR; FUKA_EXPORT_HOME=$FUKA2_DIR ;;
  *) printf 'FUKA_VERSION=%s: 3 or 2\n' "$FUKA_VERSION" >&2; exit 1 ;;
esac
export HOME_KADATH FUKA_VERSION
: "${GRHAYL_SRC:=$HOME/fuka/GRHayL}"
: "${GRHAYL_URL:=https://github.com/samueltootle/GRHayL}"
: "${GRHAYL_BRANCH:=additional_eos_tools}"
: "${GRHAYL_COMMIT:=3ffdd51}"          # branch tip, 15 May 2025
: "${GRHAYL_ROOT:=$HOME/fuka/grhayl-install}"
export GRHAYL_ROOT
# The software's repository (for tools/fuka-export).
: "${TENSOR_DIR:=$HOME/git/tensor}"
: "${FUKA_EXPORT_REF:=origin/main}"
# fuka-export of each FUKA version (03 builds it, 04 export runs it); the values file states the version.
: "${FUKA_EXPORT_BIN:=$WORK/bin/fuka-export-v$FUKA_VERSION}"

# HDF5 (Debian/Ubuntu serial build).
: "${HDF5_INC:=/usr/include/hdf5/serial}"
: "${HDF5_LIB:=/usr/lib/$(gcc -print-multiarch 2>/dev/null || echo x86_64-linux-gnu)/hdf5/serial}"

# The table (written by 02) and the FUKA run directory (04).
: "${TABLE_DIR:=$WORK/tables}"
: "${TABLE:=$TABLE_DIR/APRLDP.h5}"
: "${BNS_DIR:=$WORK/fuka$([ "$FUKA_VERSION" = 3 ] && echo 3)_bns_0000}"   # 2.4.5: fuka_bns_0000, 3.0: fuka3_bns_0000

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
die() { printf '[%s] ERROR: %s\n' "$(date '+%F %T')" "$*" >&2; exit 1; }
need() { command -v "$1" >/dev/null 2>&1 || die "missing command '$1' ($2)"; }
