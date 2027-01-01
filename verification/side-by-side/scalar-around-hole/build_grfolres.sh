#!/bin/bash
# build_grfolres.sh FOLDER: the other code on a fresh rented computer with Ubuntu 22.04, as root: packages, sources at fixed commits, program. JOBS: processes of make (12).
# This is how the computers of the four runs of PLAN.md were set up on 30 and 31 December 2026. The program took 43 and 67 s; the packages about a minute, which is an estimate.
# The program is built for this computer's own processor (-march=native): build it on each computer anew, do not copy it.
# The commits are those of build.sh: GRFolres 5700231, GRChombo 37e6595, Chombo 8684f2e.
set -euo pipefail
[ $# = 1 ] || { sed -n 2,5p "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1"; folder=$(cd "$1" && pwd)
[ "$(id -u)" = 0 ] || { echo "run it as root: it installs packages"; exit 2; }
release=$(. /etc/os-release; echo "$ID ${VERSION_ID:-}")
[ "$release" = "ubuntu 22.04" ] || [ -n "${OTHER_SYSTEM:-}" ] || { echo "this is $release; tried on ubuntu 22.04 only. OTHER_SYSTEM=1 goes on, and on Ubuntu 24.04 GCC=12 too, untried"; exit 2; }
begin=$SECONDS
packages=(ca-certificates rsync csh make git gfortran g++ cpp libhdf5-dev libhdf5-openmpi-dev openmpi-bin libopenmpi-dev petsc-dev libblas-dev liblapack-dev zlib1g-dev libgetopt-complete-perl pkg-config python3-numpy)
[ -z "${GCC:-}" ] || packages+=("g++-$GCC" "gfortran-$GCC")
{ apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y -qq "${packages[@]}"; } > "$folder/packages.log" 2>&1 || { tail -n 20 "$folder/packages.log"; exit 1; }
echo "packages after $((SECONDS - begin)) s"
JOBS=${JOBS:-12} bash "$here/build.sh" "$folder" > "$folder/build.log" 2>&1 || { tail -n 30 "$folder/build.log"; exit 1; }
echo "program after $((SECONDS - begin)) s"
program=$(ls "$folder"/GRFolres/Examples/KerrBH4dST/Main_KerrBH4dST*.ex)
# what the four runs had; another version is told and does not stop anything
for v in "GRFolres 5700231" "Chombo 8684f2e" "GRChombo 37e6595" "11.4.0" "(Open MPI) 4.1.2" "3.15.5" "1.10.7"; do grep -qF "$v" "$folder/versions.txt" || echo "NOT AS IN THE FOUR RUNS: $v is missing from $folder/versions.txt"; done
echo "next: $here/run_spin06.sh other $program FOLDER_OF_THE_RUNS"
