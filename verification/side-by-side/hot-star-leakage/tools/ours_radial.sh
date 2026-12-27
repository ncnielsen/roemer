#!/bin/bash
# ours_radial.sh WORKTREE TABLE LIST: builds ours_radial.rs into a worktree of verify/leakage-versions-0.17 (not to be committed there) and runs it
here=$(cd "$(dirname "$0")" && pwd); cd "$1" || exit 1; m=solver/src/hydro/neutrinos
cp "$here/ours_radial.rs" $m/ours_radial.rs; grep -q '^mod ours_radial;' $m.rs || printf '\n#[cfg(test)]\nmod ours_radial;\n' >> $m.rs
export NR_EOS_TABLE=$2 CELLS=$3 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= CARGO_BUILD_JOBS=6
nice -n 19 cargo test --release -p numerical-relativity --lib hot_star_along_the_radius -- --ignored --nocapture --test-threads 1
