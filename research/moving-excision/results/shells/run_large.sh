#!/bin/sh
# Stage S2 on the 32-thread machine (rule R5): T1-T5 on M/12, M/16, M/24 to 200M, CPU only.
# From the repository's root: sh research/moving-excision/results/shells/run_large.sh [variant] [jobs] [threads per job] [grids]
# Runs already finished are skipped; the longest start first. Each run writes one line per M into runs/.
set -e
V=${1:-v0}; J=${2:-4}; TH=${3:-8}; G=${4:-24 16 12}
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=$TH
RUSTFLAGS="-C target-cpu=native" cargo build --release -p moving-excision --example shells
R=research/moving-excision/results/shells/runs
for n in $G; do for t in t3 t5a t2 t5b t1 t4a t4b; do
  grep -q "^# completed\|^# stopped" "$R/${t}_${V}_n$n.csv" 2>/dev/null || echo "$t $V $n 200 $R"
done; done | xargs -P "$J" -L 1 nice -19 target/release/examples/shells
python3 research/moving-excision/tools/shell_orders.py
