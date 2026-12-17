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

# FUKA and GRHayL (on iconia: FUKA built without GRHayL at ~/fuka/fuka, commit 34513e8).
: "${HOME_KADATH:=$HOME/fuka/fuka}"
export HOME_KADATH
: "${FUKA_COMMIT:=34513e8}"
: "${GRHAYL_SRC:=$HOME/fuka/GRHayL}"
: "${GRHAYL_URL:=https://github.com/samueltootle/GRHayL}"
: "${GRHAYL_BRANCH:=additional_eos_tools}"
: "${GRHAYL_COMMIT:=3ffdd51}"          # branch tip, 15 May 2025
: "${GRHAYL_ROOT:=$HOME/fuka/grhayl-install}"
export GRHAYL_ROOT
# The software's repository (for tools/fuka-export, on origin/feat/fuka-import until merged).
: "${TENSOR_DIR:=$HOME/git/tensor}"
: "${FUKA_EXPORT_REF:=origin/feat/fuka-import}"

# HDF5 (Debian/Ubuntu serial build).
: "${HDF5_INC:=/usr/include/hdf5/serial}"
: "${HDF5_LIB:=/usr/lib/$(gcc -print-multiarch 2>/dev/null || echo x86_64-linux-gnu)/hdf5/serial}"

# The table (written by 02) and the FUKA run directory (04).
: "${TABLE_DIR:=$WORK/tables}"
: "${TABLE:=$TABLE_DIR/APRLDP.h5}"
: "${BNS_DIR:=$WORK/fuka_bns_0000}"

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
die() { printf '[%s] ERROR: %s\n' "$(date '+%F %T')" "$*" >&2; exit 1; }
need() { command -v "$1" >/dev/null 2>&1 || die "missing command '$1' ($2)"; }
