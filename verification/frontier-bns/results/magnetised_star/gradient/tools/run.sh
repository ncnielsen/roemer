#!/bin/bash
# The six runs of ../PLAN.md one after the other on one card, then the judge. ROEMER: the program; OUT: where the output goes. Started again, it goes on.
cd "$(dirname "$0")/../../../.." || exit 1
R=results/magnetised_star/gradient; L=$OUT/status; mkdir -p "$OUT"
for n in star_one_gradient star_one_extrapolate star_two_gradient star_two_extrapolate binary_gradient binary_extrapolate; do
  grep -q "^$n exit 0" "$L" 2>/dev/null && continue
  while nvidia-smi --query-compute-apps=process_name --format=csv,noheader | grep -qE "roemer|/runs/|target/"; do sleep 15; done
  RAYON_NUM_THREADS=4 nice -n 19 timeout 8h "$ROEMER" run --out "$OUT" $R/runs/$n.toml >> "$OUT/$n.log" 2>&1; echo "$n exit $? $(date '+%F %T')" >> "$L"
done
J="python3 -B $R/tools/judge_gradient.py"; o=$OUT
$J card $o/star_one_gradient $o/star_one_extrapolate $o/star_two_gradient $o/star_two_extrapolate $R/processor_h0.25.csv > "$OUT/card.txt" 2>&1
$J binary $o/binary_gradient $o/binary_extrapolate > "$OUT/binary.txt" 2>&1
echo "ALL $(date '+%F %T')" >> "$L"
