#!/bin/bash
# Build the GPU tests for AMD cards on one computer, to be run on another without Rust, a compiler or git there.
#
#   gpu/amd/pack_tests.sh [output folder]     (default: the home folder; no card and no ROCm needed)
#
# It packs the current commit: the sources (the tests read files of the repository) and the built test programs, as
# roemer-amd-<commit>.tar.zst. On the computer with the card:
#
#   sudo mkdir -p /var/tmp && tar --zstd -xf roemer-amd-<commit>.tar.zst -C /var/tmp
#   /var/tmp/roemer-amd-<commit>/gpu/amd/test_day.sh check
#
# The place is fixed, since the programs hold the path of the repository they were built in. The other system's C library must not be
# older than the version named at the end (symbols the programs use), and its processor must be x86-64.
# JOBS sets the number of compilers at a time (default: one per 4 GB of memory). NR_AMD_TRIAL=1 packs the tests with
# the kernels emulated, to try the package without a card.
set -euo pipefail
cd "$(dirname "$0")/../.."
to=$(cd "${1:-$HOME}" && pwd)
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "There are changes that are not committed; the package is made from a commit."; exit 1; }
commit=$(git rev-parse --short=10 HEAD)
name=roemer-amd-$commit
place=/var/tmp/$name
feature=hip; [ -n "${NR_AMD_TRIAL:-}" ] && feature=emulate
[ ! -e "$place" ] || { echo "$place exists already: remove it first."; exit 1; }
mem=$(awk '/MemAvailable/{print int($2/1048576/4)}' /proc/meminfo)
jobs=${JOBS:-$((mem < 1 ? 1 : mem > $(nproc) ? $(nproc) : mem))}

mkdir "$place"
git archive HEAD | tar -x -C "$place"
cd "$place"
built=$place/gpu/amd/built
mkdir -p "$built/bin"
echo "Building $commit in $place, $jobs at a time"
CARGO_TARGET_DIR=$place/target cargo test -j "$jobs" --release -p numerical-relativity-gpu --features $feature --no-run 2>&1 | tee "$built/build.log" | grep -E "^(error|warning: unused)|Finished|Executable"
sed -n 's/^ *Executable .*(\(.*\))$/\1/p' "$built/build.log" | while read -r b; do cp "$b" "$built/bin/"; done
[ -n "$(ls "$built/bin")" ] || { echo "No test programs were built."; exit 1; }
rm -rf "${place:?}/target"
[ $feature = emulate ] && mkdir "$built/emulate"
echo "$commit" > "$built/COMMIT"
echo "$place" > "$built/PLACE"
(. /etc/os-release; echo "$PRETTY_NAME, $(rustc --version)") > "$built/SYSTEM"
tar --zstd -cf "$to/$name.tar.zst" -C /var/tmp "$name"
rm -rf "${place:?}"
glibc=$(tar --zstd -xOf "$to/$name.tar.zst" --wildcards "$name/gpu/amd/built/bin/*" | grep -aoE "GLIBC_2\.[0-9]+" | sort -uV | tail -1)
echo "$to/$name.tar.zst, $(du -h "$to/$name.tar.zst" | cut -f1); needs a C library of version ${glibc#GLIBC_} or newer"
(cd "$to" && sha256sum "$name.tar.zst" | tee "$name.tar.zst.sha256")
