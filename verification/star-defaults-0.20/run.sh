#!/bin/bash
# The runs of PLAN.md, one stage at a time, cheapest first. Read the judge between the stages; the plan says when to stop.
#   ROEMER=path/to/roemer OUT=folder ./run.sh shocks | 1 | 2 | 3 [bare|kept]
# Stage 1 runs both forms; stages 2 and 3 run the defaults and the form named. The program itself skips a run that is
# complete and goes on with one that was broken off, from its last saved state (every 15 minutes).
set -u
here=$(cd "$(dirname "$0")" && pwd)
out=${OUT:?the folder of the outputs}; mkdir -p "$out"
stage=${1:?shocks, 1, 2 or 3}; form=${2:-}
if [ "$stage" = shocks ]; then
    cd "$here/../.." && : > "$out/shocks.txt"
    for s in mc wenoz wenoz+positivity; do for n in 200 400 800; do
        NR_STAR_DEFAULTS="$s $n" nice -n 19 cargo test --release -p roemer-core --lib star_defaults -- --ignored --nocapture --test-threads 1 >> "$out/shocks.txt" 2>> "$out/shocks.err"
    done; done
    grep -c SHOCK "$out/shocks.txt"; exit
fi
roemer=${ROEMER:?the program}
case "$stage:$form" in
    1:*) files="collapse_h025_default collapse_h025_bare collapse_h025_kept collapse_h025_kept_relative
                magnetised_h0375_default magnetised_h0375_bare magnetised_h0375_kept magnetised_h0375_kept_positivity merger_s48_bare" ;;
    2:bare|2:kept) files="magnetised_h025_default magnetised_h025_$form merger_s48_default merger_s48_$form collapse_h0125_default collapse_h0125_$form" ;;
    3:bare|3:kept) files="merger_s64_default merger_s64_$form" ;;
    *) echo "stages 2 and 3 need the form: bare or kept"; exit 1 ;;
esac
for f in $files; do
    [ -e "$out/$f.failed" ] && { echo "$f: failed before"; continue; }
    echo "$(date '+%F %T') $f"
    "$roemer" check "$here/runs/$f.toml" > "$out/$f.check" 2>&1
    # about four times the longest run foreseen in the stage: a run that hangs is ended. Only after a failure of the computer may a
    # .failed file be removed (PLAN.md, section 8).
    timeout "$((stage * 4 + 1))h" "$roemer" run --out "$out" "$here/runs/$f.toml" >> "$out/$f.log" 2>&1 || { echo "$f: exit $?"; touch "$out/$f.failed"; }
done
echo "$(date '+%F %T') stage $stage ended"
