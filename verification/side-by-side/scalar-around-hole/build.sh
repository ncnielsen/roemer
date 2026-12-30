#!/bin/bash
# build.sh FOLDER: GRFolres with GRChombo and Chombo, its example KerrBH4dST, on Ubuntu. Tried on 30 December 2026 with gcc 11.4; the authors test with gcc 9 to 12, Ubuntu 24.04 has 13.
# First, once, as administrator:
#   apt install csh make git gfortran g++ cpp libhdf5-dev libhdf5-openmpi-dev openmpi-bin libopenmpi-dev petsc-dev libblas-dev liblapack-dev zlib1g-dev libgetopt-complete-perl pkg-config python3-numpy
# With gcc 12 instead of 13: apt install g++-12 gfortran-12, and GCC=12 build.sh FOLDER
set -euo pipefail
[ $# = 1 ] || { echo "build.sh FOLDER"; exit 2; }
mkdir -p "$1"; cd "$1"; top=$PWD; J=${JOBS:-$(nproc)}
get() { [ -d "$1" ] || git clone -q "https://github.com/GRTLCollaboration/$1.git"; git -C "$1" checkout -q "$2"; }
get GRFolres 5700231ca2421fd5bfd0d805c84954f86da74bcd
get Chombo 8684f2e000106f1abadb72642e1d15351867f98f
get GRChombo "${GRCHOMBO:-37e659523830418b210acea1661dac0e00bb1b75}"
OLD=ce29b5bf8b516c586bf2f312ad390c2e12c0d78a # GRChombo on the day of GRFolres' last change
export CHOMBO_HOME=$top/Chombo/lib GRCHOMBO_SOURCE=$top/GRChombo/Source
cp GRChombo/InstallNotes/MakeDefsLocalExamples/ubuntu-gcc.Make.defs.local "$CHOMBO_HOME/mk/Make.defs.local"
opts=(DIM=3 MPI=TRUE OPT=TRUE DEBUG=FALSE OPENMPCC=TRUE)
if [ -n "${GCC:-}" ]; then export OMPI_CXX=g++-$GCC OMPI_FC=gfortran-$GCC; opts+=("CXX=g++-$GCC" "FC=gfortran-$GCC"); fi
(cd "$CHOMBO_HOME" && make -j "$J" "${opts[@]}" AMRTimeDependent AMRTools BaseTools BoxTools)
example() { (cd "$top/GRFolres/Examples/KerrBH4dST" && make -j "$J" "${opts[@]}" all); }
if ! example; then
  echo "the newest GRChombo does not fit GRFolres; taking the one of 9 January 2025"
  git -C GRChombo checkout -q "$OLD"; (cd GRFolres/Examples/KerrBH4dST && make "${opts[@]}" realclean); example
fi
{ for r in GRFolres Chombo GRChombo; do echo "$r $(git -C $r rev-parse HEAD)"; done; "g++${GCC:+-$GCC}" --version | head -1; mpirun --version | head -1; dpkg-query -W petsc-dev libhdf5-dev; } > versions.txt
ls -l GRFolres/Examples/KerrBH4dST/*.ex
