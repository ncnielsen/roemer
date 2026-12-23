#!/bin/sh
# Stage S3 at rest on the 32-thread machine, processor only. From the repository's root:
#   sh research/moving-excision/results/shells_s3/run_large.sh <variant> <jobs> <threads per job> <t_end> <test:grid> ...
# e.g. e2 on the three finer grids: ... w1 3 10 100 e2:24 e2:20 e2:16
# Finished runs are skipped; an interrupted one starts over. Writes one line per M into runs/. Put the longest runs first.
set -e
V=$1; J=$2; TH=$3; T=$4; shift 4
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=$TH
RUSTFLAGS="-C target-cpu=native" cargo build --release -p moving-excision --example shells_gh
R=research/moving-excision/results/shells_s3/runs
[ "$T" = 100 ] || R=research/moving-excision/results/shells_s3/long
for x in "$@"; do t=${x%:*}; n=${x#*:}
  grep -q "^# completed\|^# stopped" "$R/${t}_${V}_n$n.csv" 2>/dev/null || echo "$t $V $n $T $R"
done | xargs -P "$J" -L 1 nice -n 19 target/release/examples/shells_gh
