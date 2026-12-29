#!/usr/bin/env bash
# The release integration test (roadmap 6r) on the GPU machine, with its log kept in benchmarks/regression/logs/.
#
#   benchmarks/regression/run.sh                   # all cases (about 5 h on an RTX 4090)
#   NR_REGRESSION_CASES=star benchmarks/regression/run.sh   # cases: r1 (with CCE), star, headon, sgb, sigw, headon_ringing, headon_12m, hole_shape
#   NR_REGRESSION_RECORD=1 benchmarks/regression/run.sh   # write the measured values as the new references
#
# Extra arguments go to cargo (--features hip on AMD). The outputs stay in target/release-regression/<time>/.
# Exit status: the test's (0 = every quantity within its tolerance). Put the table at the end of the log into the
# release notes.
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p benchmarks/regression/logs
# outside a git checkout (e.g. a copy on a GPU machine) the commit is "unknown"
commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
log="benchmarks/regression/logs/$(date +%Y%m%d_%H%M%S)_$commit.log"
{
    echo "# release integration test, $(date '+%Y-%m-%d %H:%M:%S %Z'), $(hostname -s)"
    if git rev-parse HEAD >/dev/null 2>&1; then
        echo "# git $(git rev-parse HEAD)$(git diff --quiet HEAD -- . || echo ' (with uncommitted changes)')"
    else
        echo "# git: not a git checkout"
    fi
    echo "# cases: ${NR_REGRESSION_CASES:-all}; record: ${NR_REGRESSION_RECORD:-0}"
    nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null | sed 's/^/# GPU: /' || true
} > "$log"
set +e
NR_REQUIRE_GPU=1 cargo test --release -p roemer "$@" --test release_regression -- --ignored --nocapture release_regression 2>&1 | tee -a "$log"
status=${PIPESTATUS[0]}
set -e
echo "# exit status $status" >> "$log"
echo "log: $log"
exit "$status"
