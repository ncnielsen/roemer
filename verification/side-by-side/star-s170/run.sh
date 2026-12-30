#!/bin/bash
# run.sh FOLDER: fetches ExoZvezda, builds its star solver with tools/driver.cpp, runs the four stars of PLAN.md and judges. Needs git, g++, python3 only. Not yet tried.
set -euo pipefail
[ $# = 1 ] || { sed -n 2p "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1"; cd "$1"
[ -d ExoZvezda ] || git clone -q https://github.com/GRTLCollaboration/ExoZvezda.git
git -C ExoZvezda checkout -q 6ef344caebe886642066765de59a84c8d1853512
g++ -std=c++17 -O2 -IExoZvezda/Source/InitialConditions/BosonStars -IExoZvezda/Source/BosonStars "$here/tools/driver.cpp" -o star
star() { n=$1; shift; timeout 1h ./star "$@" > "$n.csv" 2> "$n.log"; echo "$n done $(date '+%T')"; }
star mini 0.0124 0 0.2 2048 1000000      # amplitude, solitonic, sigma, length, points
star s170_1 0.17 1 0.2 2048 1000000
star s170_2 0.17 1 0.2 2048 2000000
star s170_wide 0.17 1 0.2 4096 4000000   # twice the length at the finer step
python3 "$here/tools/judge.py" .
