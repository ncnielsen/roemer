#!/bin/bash
S=<SCRATCH>; A=$S/areas/analysis; cd $A/mut
CARGO_TARGET_DIR=$S/target_ana_mut CARGO_BUILD_JOBS=2 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_PROFILE_RELEASE_OPT_LEVEL=3 CARGO_PROFILE_RELEASE_DEBUG=0 nice -n 10 cargo test --release --offline -p numerical-relativity --features internals --lib --no-run > $A/mut_build.txt 2>&1
exec $A/mut_run.sh
