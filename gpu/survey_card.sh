#!/bin/bash
# One graphics card in the survey of the website's page on cards: its speed, 30 basic tests of every part of the GPU code against the processor,
# and the regression tests. About half an hour on a card like the RTX 4090, up to 1.5 hours on a small one.
#
#   gpu/survey_card.sh build [hip]     build the programs into survey/ (once; the folder can be copied to other computers with the same system)
#   gpu/survey_card.sh run             run everything on this computer's card; the results are in survey/results/
#
# On NVIDIA cards NVIDIA's run-time compiler must be found (ROEMER_NVRTC=FOLDER, or in the system). The parts run one after another, the
# speeds first, while nothing else runs; three tests at a time afterwards. The end is the line "DONE" in survey/results/status.
set -uo pipefail
cd "$(dirname "$0")/.."; R=$PWD; S=$R/survey; O=$S/results; mkdir -p $O
[ -f ~/.cargo/env ] && . ~/.cargo/env
say() { echo "$* $(date -u '+%F %T')" | tee -a $O/status; }

if [ "${1:-}" = build ]; then
    F=${2:+--features $2}
    say "build start $(git rev-parse HEAD)"
    { cargo test --release -p roemer-gpu $F --lib --test golden_gpu --no-run && cargo build --release -p roemer-gpu $F --example refined_speed; } > $O/build.log 2>&1 || { say "build FAILED"; exit 1; }
    program() { grep -oE "$1 \([^)]*\)" $O/build.log | tail -1 | sed 's/.*(//; s/)//'; }
    cp "$(program 'unittests src/lib.rs')" $S/tests && cp "$(program 'tests/golden_gpu.rs')" $S/golden && cp "$(find target/release -name 'refined_speed' -type f -perm -u+x | head -1)" $S/refined || { say "build FAILED: a program is not found"; exit 1; }
    git rev-parse HEAD > $S/commit; say "build done $(cat $S/commit)"; exit 0
fi

export NR_REQUIRE_GPU=1 LD_LIBRARY_PATH=${ROEMER_NVRTC:+$ROEMER_NVRTC:}${LD_LIBRARY_PATH:-} O S
cd $R/gpu
say "run start $(cat $S/commit)"
{ nvidia-smi --query-gpu=name,memory.total,driver_version,compute_cap,clocks.max.sm,power.limit --format=csv 2>/dev/null || rocminfo 2>/dev/null | grep -E "Marketing Name|gfx"; nproc; grep -m1 "model name" /proc/cpuinfo; free -g | sed -n 2p; } > $O/system.txt 2>&1
for k in 1 2 3; do $S/tests --exact tests::gpu_wave_throughput z4c_tests::gpu_z4c_rhs_throughput --nocapture --test-threads 1; done > $O/speed.log 2>&1; say "speed exit $? $(grep -c '^GP4 GPU' $O/speed.log) of 3"
$S/refined 65 4 5 gpu > $O/refined.log 2>&1; say "refined exit $?"
$S/golden --test-threads 1 --nocapture > $O/golden.log 2>&1; say "golden exit $? $(grep '^test result' $O/golden.log)"

cat > $O/basic.list <<'T'
tests::gpu_wave_matches_cpu
z4c_tests::gpu_z4c_rhs_matches_cpu
z4c_tests::gpu_rk4_matches_cpu
z4c_tests::gpu_weyl_and_sphere_match_cpu
z4c_tests::gpu_einstein_maxwell_band_matches_cpu
z4c_tests::gpu_lsrk_matches_reference_and_rk4
z4c_tests::gpu_fused_rk4_matches_unfused_and_cpu
z4c_tests::gpu_ram_expansion_matches_without
linear_tests::gpu_linear_matches_cpu
poisson::tests::gpu_poisson_matches_cpu
poisson::tests::gpu_ctt_matches_cpu
refine::tests::gpu_refined_matches_cpu
refine_tree::tests::gpu_tree_matches_cpu
refine_tree::tests::gpu_follow_with_merges_matches_cpu
refine_tree::tests::gpu_tree_bssn_matches_cpu
refine::run_file_tests::gpu_puncture_run_file_matches_cpu
eos::tests::gpu_eos_values_match_cpu
fluid::tests::gpu_fluid_cowling_matches_cpu
fluid::tests::gpu_fluid_z4c_matches_cpu
fluid_tree::tests::gpu_refluxing_matches_cpu
fluid_tree::tests::gpu_refined_table_star_matches_cpu
fluid_tree::tests::gpu_magnetised_tov_matches_cpu
fluid_tree::tests::gpu_magnetised_m1_star_matches_cpu
leakage::tests::gpu_leakage_rates_match_cpu
m1::tests::gpu_m1_functions_match_cpu
cosmology::tests::gf33_cosmology_run_file_equals_processor
complex_scalar::tests::gpu_complex_scalar_evolution_matches_cpu
proca::tests::gpu_proca_evolution_matches_cpu
gh::tests::gh3_tree_bit_for_bit
sgb::tests::sg2_tree_bit_for_bit
T
$S/tests --list --include-ignored 2> /dev/null | sed -n 's/: test$//p' > $O/all.list
[ "$(grep -cxFf $O/basic.list $O/all.list)" = 30 ] || { say "FAILED: a basic test has another name"; exit 1; }
one() { local s=$(date +%s) r=FAILED f=$O/basic.${1//::/.}.log
    $S/tests --exact "$1" --include-ignored --nocapture --test-threads 1 > $f 2>&1; grep -q "test result: ok. 1 passed" $f && r=ok
    echo "$1 $r $(($(date +%s) - s)) s" >> $O/$2; }
export -f one; : > $O/basic.results; : > $O/again.results
xargs -P 3 -I{} bash -c 'one {} basic.results' < $O/basic.list
# a test that failed in company (a small card's memory, for one) once by itself; both results stay
for t in $(sed -n 's/ FAILED .*//p' $O/basic.results); do one $t again.results; done
k=$(($(grep -c " ok " $O/basic.results) + $(grep -c " ok " $O/again.results)))
say "basic exit $([ $k = 30 ] && echo 0 || echo 1) ($k of 30 passed, $(wc -l < $O/again.results) of them by themselves)"
say "DONE $(cat $S/commit)"
