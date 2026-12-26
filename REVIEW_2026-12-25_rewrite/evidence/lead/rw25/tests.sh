#!/bin/bash
# the emulated card's tests with RW-25 applied on both sides: do card and processor still agree in every bit?
B=$1; cd "$(dirname "$0")/ws/gpu"
for t in z4c_tests::gpu_fused_rk4_matches_unfused_and_cpu z4c_tests::gpu_bssn_matches_cpu z4c_tests::gpu_einstein_maxwell_band_matches_cpu z4c_tests::gpu_metrics_gamma_in_the_ricci_tensor_matches_cpu \
  z4c_tests::gpu_damping_divided_by_the_lapse_matches_cpu z4c_tests::gpu_lsrk_matches_reference_and_rk4 refine_tree::tests::gpu_tree_matches_cpu refine_tree::tests::gpu_follow_with_merges_matches_cpu fluid::tests::gpu_fluid_z4c_matches_cpu fluid_tree::tests::gpu_refined_tov_matches_cpu; do
  s=$SECONDS; if RAYON_NUM_THREADS=1 RUST_BACKTRACE=0 nice -n 10 "$B" --exact $t --test-threads 1 > ../../t.log 2>&1; then r="equal bits"; else r="FAILS: $(grep -m1 panicked -A1 ../../t.log | tr '\n' ' ' | cut -c1-300)"; fi
  grep -q "1 passed" ../../t.log || r="$r (nothing passed)"
  echo "$t: $r ($((SECONDS-s)) s)"
done
