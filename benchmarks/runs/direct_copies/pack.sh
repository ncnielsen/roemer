#!/bin/bash
# Builds the programs of run.sh here and packs them, so that the rented computer needs neither a network nor a compiler.
#
#   pack.sh FOLDER WHEEL          FOLDER/direct_copies.tar.gz, from the committed code
#   pack.sh FOLDER WHEEL trial    FOLDER/direct_copies_trial.tar.gz: for emulated cards
#
# WHEEL: nvidia_cuda_nvrtc_cu12-12.4.127-py3-none-manylinux2014_x86_64.whl from pypi.org, NVIDIA's run-time compiler, with which every card so far
# was tested. JOBS (default 4): threads of the build.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../../.." && pwd)
[ $# -ge 2 ] || { sed -n '2,8p' "$0"; exit 2; }
mkdir -p "$1"; to=$(cd "$1" && pwd); wheel=$(realpath "$2"); trial=${3:-}
echo "a178759ebb095827bd30ef56598ec182b85547f1508941a3d560eb7ea1fbf338  $wheel" | sha256sum -c
cd "$root"
[ -n "$trial" ] || [ -z "$(git status --porcelain -- gpu solver roemer Cargo.toml Cargo.lock benchmarks/runs/direct_copies)" ] || { echo "commit first"; exit 1; }
name=direct_copies${trial:+_trial}; p=$to/$name; rm -rf "$p"; mkdir -p "$p/bin" "$p/lib"
git rev-parse HEAD > "$p/COMMIT"; export ROEMER_GIT_COMMIT; ROEMER_GIT_COMMIT=$(cut -c1-12 "$p/COMMIT")
own=${trial:+--features emulate}; all=${trial:+--features numerical-relativity-gpu/emulate}
build() { # NAME CARGO'S WORDS...: the program that this very call made, wherever another build has put one of the same name
    local name=$1 made; shift
    made=$(nice -n 19 cargo "$@" --release -j "${JOBS:-4}" --message-format=json | sed -n 's/.*"executable":"\([^"]*\)".*/\1/p' | tail -1)
    [ -x "$made" ] && cp "$made" "$p/bin/$name"
}
build matter_speed build -p numerical-relativity-gpu $own --example matter_speed
build decomposition_speed build -p numerical-relativity-gpu $own --example decomposition_speed
build tests test -p numerical-relativity-gpu $own --no-run --lib
build roemer build -p roemer $all
for b in matter_speed decomposition_speed tests roemer; do
    grep -qa ROEMER_CARD_COPIES "$p/bin/$b" || { echo "$b is not of this code"; exit 1; }
    case $trial in "") if grep -qa NR_EMULATE_DEVICES "$p/bin/$b"; then echo "$b is for emulated cards"; exit 1; fi ;; esac
    libc=$(objdump -T "$p/bin/$b" | grep -o 'GLIBC_[0-9.]*' | sort -Vu | tail -1)
    [ "$(printf '%s\nGLIBC_2.39\n' "$libc" | sort -V | tail -1)" = GLIBC_2.39 ] || { echo "$b needs $libc, Ubuntu 24.04 has 2.39"; exit 1; }
    echo "$b: $(stat -c %s "$p/bin/$b") bytes, needs $libc"; strip "$p/bin/$b"
done
python3 -I - "$wheel" "$p/lib" <<'PY'
import os, sys, zipfile
with zipfile.ZipFile(sys.argv[1]) as z:
    for name in z.namelist():
        if name.startswith("nvidia/cuda_nvrtc/lib/") and ".so" in name:
            with open(os.path.join(sys.argv[2], os.path.basename(name)), "wb") as f:
                f.write(z.read(name))
PY
ln -s libnvrtc.so.12 "$p/lib/libnvrtc.so"
cp "$here/run.sh" "$here"/short*.toml "$p/"
for f in universe_n384 universe_tiny stars_n64 stars_tiny; do cp "$here/../several_cards/$f.toml" "$p/"; done
( cd "$p" && find . -type f ! -name SUMS | sort | xargs sha256sum > SUMS )
tar -czf "$to/$name.tar.gz" -C "$to" "$name"
ls -l "$to/$name.tar.gz"; sha256sum "$to/$name.tar.gz"
