#!/bin/bash
# run.sh COMMIT NAME: the quantities of dump.rs from the version COMMIT, in $WORK/results/NAME (a worktree and a target
# folder of its own under $WORK). NR_EOS_TABLE: the table. At most 2 threads, no graphics card.
set -e
here=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-$HOME/.cache/leakage-history}
tree=$WORK/$1
[ -d "$tree" ] || git -C "$here" worktree add --detach "$tree" "$1"
cd "$tree"
out=$WORK/results/$2
mkdir -p "$out"
if [ -f solver/src/hydro/neutrinos.rs ]; then m=solver/src/hydro/neutrinos; else m=solver/src/neutrinos; fi
cp "$here/dump.rs" $m/dump.rs
# names that have moved since
[ -d solver/src/hydro ] || sed -i 's/crate::hydro::/crate::/g; s/crate::mesh::/crate::/; s/crate::spacetime::/crate::/' $m/dump.rs
find solver/src -name fluid_options.rs | grep -q . || sed -i 's/crate::fluid_options::FluidOptions::new(eos, 1e-10)/eos, 1e-10/' $m/dump.rs
grep -q '^mod dump;' $m.rs || printf '\n#[cfg(test)]\nmod dump;\n' >> $m.rs
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2
export CARGO_TARGET_DIR=${TARGET:-$WORK/target-$1} DUMP=$out
nice -n 19 taskset -c 6,7 cargo test --release -p numerical-relativity --lib dump_the_hot_star -- --ignored --nocapture --test-threads 1
