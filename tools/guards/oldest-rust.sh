#!/usr/bin/env bash
# The guard of the oldest Rust: everything compiles with the version that Cargo.toml promises (`rust-version`), and with the versions of Cargo.lock.
#   tools/guards/oldest-rust.sh
# CARGO_TARGET_DIR and JOBS (default 2) are honoured. The compiler is installed with rustup if it is missing.
set -euo pipefail
cd "$(dirname "$0")/../.."
version=$(sed -nE 's/^rust-version = "([0-9.]+)"$/\1/p' Cargo.toml)
[ -n "$version" ] || { echo "oldest Rust: no rust-version in Cargo.toml" >&2; exit 1; }
# every crate takes it from there
for f in */Cargo.toml research/*/Cargo.toml; do
  grep -qx 'rust-version.workspace = true' "$f" || { echo "oldest Rust: $f does not take rust-version from the workspace" >&2; exit 1; }
done
# and the two pages that tell users the version
for f in docs/guide/src/installation.md roemer/README.md; do
  grep -qF "stable, $version or newer" "$f" || { echo "oldest Rust: $f does not say \"stable, $version or newer\"" >&2; exit 1; }
done
rustup run "$version" rustc --version >/dev/null 2>&1 || rustup toolchain install "$version" --profile minimal --no-self-update
echo "== $(rustup run "$version" rustc --version)"
check() {
  echo "== cargo check $*"
  # (not only `cargo +version`: it wins over rust-toolchain.toml, and so does this, for every program that cargo starts)
  RUSTUP_TOOLCHAIN=$version cargo check --locked -j "${JOBS:-2}" "$@"
}
check -p roemer-core --no-default-features
check -p roemer-core --features internals
check -p roemer --no-default-features
check --workspace --exclude roemer-python --lib --bins --examples
check -p roemer --features hip
check -p roemer-gpu --features emulate
# (needs a Python interpreter, no more)
check -p roemer-python
echo "oldest Rust: passed with $version"
