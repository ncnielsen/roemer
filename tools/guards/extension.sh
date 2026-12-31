#!/usr/bin/env bash
# The guard of extensions: tools/guards/extension, a crate outside the workspace, uses every name that an extension is promised, compiles and runs.
#   tools/guards/extension.sh [work folder]
# CARGO_TARGET_DIR and JOBS (default 2) are honoured. Exit code 0: extensions of users go on working.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
crate=$root/tools/guards/extension
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$crate/target} CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
work=${1:-$(mktemp -d)}
mkdir -p "$work"
fail() { echo "extension guard: $*" >&2; exit 1; }

echo "== every promised name and function is used"
names=$(grep -oE 'roemer::extension::\w+' "$root/tools/stable-interface/recorded/rust.txt" | sed 's/.*:://' | sort -u)
[ "$(wc -w <<<"$names")" -ge 30 ] || fail "the names of roemer::extension were not read"
for n in $names; do grep -qwE "$n" "$crate/src/lib.rs" || fail "the extension does not use roemer::extension::$n: use it there"; done
functions=$(grep -oE '(run::extension::Extension|run::registry::(InitialData|Observer|Physics)|matter::(Matter|PointMatter|Near))::\w+\(' "$root/tools/stable-interface/recorded/rust.txt" | tr -d '(' | sort -u)
[ "$(wc -w <<<"$functions")" -ge 40 ] || fail "the functions of the traits were not read"
for f in $functions; do
  case $f in *Near::*) want="\.${f##*::}\(" ;; *) want="fn ${f##*::}[<(]" ;; esac
  grep -qE "$want" "$crate/src/lib.rs" || fail "the extension does not have $f: add it there"
done

cd "$crate"
# the versions of the other crates are the repository's; cargo takes out what is not needed
cp "$root/Cargo.lock" Cargo.lock

echo "== the library, against what is promised"
# (into a variable: grep -q in a pipe would end cargo early)
tree=$(cargo tree --color never --no-default-features -e normal,build -f '{p} [{f}]')
grep -q 'roemer-core v' <<<"$tree" || fail "cargo tree does not name roemer-core"
if grep 'roemer.*\[.*internals' <<<"$tree"; then fail "the feature internals is on"; fi
cargo check -j "${JOBS:-2}" --lib --no-default-features

echo "== the program"
cargo build -j "${JOBS:-2}" --release
program=$CARGO_TARGET_DIR/release/guard-extension
cp runs/* "$work"
cd "$work"
"$program" extensions | tee extensions.txt
for piece in guard:bump guard:ball guard:look guard:wave_only guard.wave guard.still; do grep -qF "$piece" extensions.txt || fail "\`extensions\` does not list $piece"; done
for f in wave still ball own; do
  "$program" check "$f.toml"
  "$program" run --out "$work/out" "$f.toml"
done
for f in wave still ball; do [ -s "$work/out/$f.h5" ] || fail "$f.toml wrote no output"; done
[ -s "$work/out/own.txt" ] || fail "own.toml was not run by the extension"
echo "extension guard: passed"
