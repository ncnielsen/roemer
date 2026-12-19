# Convergence audit, 19 Dec 2026

Audit for decision D26 (distribution plan, 19 Dec 2026): *the primary goal is to verify the code; convergence at the
expected order is shown on cheap problems with known answers, for every physics module; paper reproductions are
integration tests.* This file records, module by module, which convergence test exists today on a problem with a
known answer, the order it shows against the order the scheme should give, whether the GPU path is covered, and
whether the test runs by default or only by hand. It ends with the gaps in priority order, each with a cheap test
proposal.

Read-only audit of `main` at 50496d7 (0.9.3 plus D26). Sources: `solver/src` (test modules), `solver/tests`,
`gpu/src` tests, `docs/guide/src` (validation, benchmarks), `benchmarks/`, the website's `data/verification.json`
and `data/facts.json`, `CHANGELOG.md`, `.github/workflows/ci.yml`.

**Measured today**: 40 regular convergence tests were run on the laptop (release build, 3 threads, 207 s in total,
all passed), and the three cheapest ignored refinement tests separately (662 s, all passed). The orders in the table are from those
runs unless marked *(doc)* (quoted from the test's comment, the guide or the website) or *(rec)* (a recorded
benchmark or study run, not a test).

## How GPU coverage works today

No GPU test measures a convergence order (one exception: GP9 checks that the low-storage Runge–Kutta on the card is
4th order in time). The GPU strategy is *equivalence*: about 80 tests (`gpu/src/**`) run the same problem on the card
and on the processor and require equality, mostly bit for bit (the right-hand side to round-off). So a CPU
convergence result carries over to the GPU only for code paths that an equivalence test exercises, and only on the
data that test uses. The equivalence tests use generic data (a perturbed puncture-like `test_grid`, a magnetised
blob, TOV stars, run files), not the exact-solution problems of the convergence tests below.

They run on a real card (the RTX 4090, by hand) or with `--features emulate` (kernels compiled as C++ on the
processor, development only). CI has no card and does not enable `emulate`, so in CI every GPU test skips itself.

## CI and ignored tests

CI (`ci.yml`) runs `cargo test --release` on v* tags, pull requests, weekly and by hand, about 55 min on four cores
in five shards; `#[ignore]` tests never run there. Every mesh-refinement convergence test is `#[ignore]`d (1 to 20
minutes each), as are the longer fluid, boson-star and Proca convergence studies.

## Table

Orders are log₂ of error ratios per halving of the spacing unless stated. "Expected" is the order of the scheme on
that problem. CPU = runs on the processor in the test; GPU = an equivalence test covers the same code path (not the
same problem) — "eq." — or "none".

### Spacetime (Z4c, CCZ4, Z4cc, BSSN)

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| Z4c, periodic | `gauge_wave_converges` (`solver/src/z4c_grid.rs`) | gauge wave A = 0.01, t = 1, n = 10/20 | 3.89 vs 4 | CPU; GPU eq. of RHS/RK4 on other data, no periodic box on GPU | regular | — |
| Z4c | `linear_wave_converges` (z4c_grid.rs) | linear wave A = 10⁻⁸, t = 1 | 3.96 vs 4 | CPU | regular | — |
| Z4c, Sommerfeld box | `teukolsky_wave_converges` (z4c_grid.rs) | Teukolsky ℓ = 2 wave, frozen gauge, n = 30/60 | 3.89 vs 4 | CPU; GPU eq. | regular | not run on the GPU |
| Z4c constraint monitor | `periodic_constraints_converge_on_warped_flat_space`, `constraint_monitor_converges_on_exact_data` (z4c_grid.rs) | flat space in warped coordinates; exact data | H 3.85/3.92 (L∞/L2); H 4.23, M 3.97 vs 4 | CPU | regular | — |
| Z4c, conformal connection | `conformal_connection_converges` (`solver/src/z4c.rs`) | analytic metric | 4.06 vs 4 | CPU | regular | — |
| Z4c robust stability | `robust_stability_noise_does_not_grow` (z4c_grid.rs) | noise on flat space: no exponential growth | growth < 5× from t = 1 to 10 (not an order test) | CPU | regular | the 1000-crossing version is `roemer testbed` *(rec)* |
| Z4c and BSSN, testbeds | `short_runs_converge` (`solver/src/testbeds.rs`) | gauge wave A = 0.1, shifted gauge wave A = 0.1, linear wave, T = 1, ρ = 1/2 | Z4c 3.99, 3.99, 3.12 (round-off); BSSN 3.99, 3.99, 3.44 vs 4 | CPU | regular | — |
| Z4c, Gowdy | `gowdy_converges` (testbeds.rs) | polarised Gowdy, expanding and collapsing | 3.95, 3.99 vs 4 (H at t₀ 3.99) | CPU | regular | Z4c only |
| **CCZ4, Z4cc** | `schemes_agree_where_the_z4_constraints_hold`, `ccz4_damps_the_z4_constraints_at_the_z4_rates` (z4c.rs) | pointwise identities (equal to Z4c where Θ = 0; damping rates) | no order | CPU | regular | closed (gap 3): 3.89–3.99 with all four formulations |
| BSSN vs ADM | `z4c_rhs_consistent_with_adm`, `bssn_differs_from_z4c_only_…` | ADM rates at a point | identity | CPU; GPU eq. (`gpu_bssn_matches_cpu`, `gpu_tree_bssn_matches_cpu`) | regular | — |
| Linear gravity + Maxwell (flat) | `plane_waves_converge_at_fourth_order` (`solver/src/linear.rs`) | EM and GW plane waves, n = 16/32 | 3.97, 3.94 vs 4 | CPU; GPU eq. (`gpu_linear_matches_cpu`) | regular | — |
| Time integration on the GPU | `gpu_lsrk_matches_reference_and_rk4` (`gpu/src/lib.rs`) | distance LSRK–RK4 per halving of dt | ≥ 12× (4th order in time) | GPU | regular where a card is found | — |
| Sommerfeld / NewRad boundary | `outgoing_pulse_leaves_the_box`, `newrad_removes_static_falloff_error` (`solver/src/boundary.rs`) | outgoing spherical pulse | residual 7.5·10⁻³ → 1.9·10⁻³ (n = 33 → 49) *(doc)*; boundary is not expected to converge at 4th order | CPU; GPU eq. | regular | — |
| Moving-puncture single black hole | `a_single_puncture_with_bssn` (`solver/src/runner.rs`) | Schwarzschild: M_irr = 1 | one resolution, M_irr within 1 % | CPU | ignored (15 min) | **no convergence test**; the website's order 3.5 (M/8 → M/16, horizon mass to t = 14M) is a recorded run *(rec)* |

### Mesh refinement

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| Prolongation / restriction (vertex) | `prolongation_is_exact_for_cubics_and_restriction_injects`, `shifted_levels_stay_exact_and_nested` (`solver/src/refinement.rs`) | cubic data reproduced exactly (4th-order Lagrange) | exact to 10⁻¹³ | CPU; GPU eq. (`gpu_refined_matches_cpu`, `gpu_tree_matches_cpu`) | regular | — |
| Nested boxes, Z4c | `pulse_through_the_interface_converges` (refinement.rs) | lapse pulse against a uniform fine grid (high-precision reference), n = 17/33 | 4.60 (1.59·10⁻⁴ → 6.52·10⁻⁶) vs 4 in space, 2 in time at the interface (module notes); asserts only ×4 | CPU | ignored (~1 min) | assert weaker than the claim; not regular |
| Moving box | `moving_box_converges` (refinement.rs) | the same, box shifted halfway | 5.94 (6.91·10⁻⁴ → 1.13·10⁻⁵) vs 2–4; asserts ×4 | CPU | ignored (few min) | not regular |
| Refinement tree, two chains | `two_boxes_converge_to_a_uniform_grid` (`solver/src/refinement_tree.rs`) | lapse pulse through two boxes vs uniform grid | 3.24 (9.25·10⁻⁵ → 9.77·10⁻⁶) vs 2–4 | CPU; GPU eq. (`gpu_follow_with_merges_matches_cpu`) | ignored (~1 min) | not regular |
| Adaptive regridding | `moving_feature_converges` (`solver/src/refinement_tree/adaptive.rs`) | exact moving feature (flat space, uniform shift), χ error | 3.49 adaptive, 3.54 fixed *(doc, 14 Dec)* vs 2–4; asserts > 3 | CPU; GPU eq. (`gpu_adaptive_regrid_matches_cpu`) | ignored (~5 min) | not regular |
| Maxwell on the tree | `light_on_the_tree_converges` (`solver/tests/tree_light.rs`) | exact focusing light pulse, spacing 0.5/0.4 | ratio > 2 asserted (≈ (5/4)⁴ = 2.4 expected) | CPU; GPU eq. (`gpu_tree_maxwell_matches_cpu`) | ignored (~20 min) | — (quick non-convergence version is regular) |
| Fluid refinement (cell-centred) | `prolongation_is_conservative_and_positive` (`solver/src/fluid_cells.rs`), `refluxing_*`, `a_shock_tube_crosses_a_refined_box` (`solver/src/fluid_tree/tests.rs`) | conservation to round-off; shock tube | no order | CPU; GPU eq. (`gpu_refluxing_matches_cpu`, …) | regular | **no smooth-flow convergence across a refined box** (since 1(a): 2.19 MC, 2.21 WENO-Z with the MC prolongation) |
| Magnetic prolongation (staggered A) | `the_magnetic_prolongation_is_third_order_and_the_extrapolation_linear` (`solver/src/fluid_tree/mhd_tests.rs`) | polynomial exactness (cubic / quadratic) | exact to 8.5·10⁻¹⁴ (3rd order by construction) | CPU | regular | — |

### Fluid, equations of state

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| Reconstruction + Riemann, smooth | `convergence_on_a_smooth_wave` (`solver/src/fluid_scheme/tests.rs`) | advected density wave, 1D flat, N = 32…256, dt ∝ h^{5/3} | MC 1.98, PPM 2.27, WENO-Z 5.00, MP5 5.00 vs 2, 2 (PPM clips extrema), 5, 5 | CPU, 1D test harness (`Line`) | regular | **1D, flat, a test-only update loop**: the production 3D update (Fluid3d, FluidTree, metric terms) is not in it |
| Reconstructions | `reconstructions_on_polynomials_and_jumps` | polynomial exactness | exact | CPU | regular | — |
| 1D fluid (Fluid1d) | `advected_pulse_converges_at_second_order` (`solver/src/fluid.rs`) | advected pulse | 1.92, 1.99 vs 2 | CPU | regular | — |
| Riemann solvers / shock tubes | `shock_tubes_against_the_exact_solution`, `blast_waves_with_the_positivity_limiter`, `the_exact_riemann_solver_is_consistent` (fluid_scheme/tests.rs) | Mignone–Bodo 1, 2; Martí–Müller 1, 2 (exact solver) | L1 error < 0.15 at 400 cells, HLLC better than HLLE on the contact; **one resolution, no rate** (expected ≈ 1 for shocks, ≈ 2/3 at contacts for a 2nd-order scheme) | CPU | regular | no error-norm rate |
| 3D fluid = 1D | `flat_shock_tube_matches_one_dimension` (`solver/src/fluid3d.rs`) | 3D shock tube equals Fluid1d | 1.5·10⁻¹⁵ | CPU | regular | MC/HLLE only |
| TOV star, Cowling and coupled | `tov_star_stays_in_equilibrium_in_cowling`, `…_with_z4c`, `tov_star_with_the_higher_order_schemes` (fluid3d.rs); `a_tov_star_on_refined_levels_*` (fluid_tree/tests.rs) | static star: ρ_c constant | one resolution, drift < 5 %; coupled drift 3.2 → 1.8 → 1.24 % (below 1st order, surface) *(rec, website)* | CPU; GPU eq. (`gpu_fluid_*`, `gpu_refined_tov_matches_cpu`, `gpu_refined_schemes_match_cpu`) | ignored (3–5 min each) | **no order**; surface-limited |
| Boosted star | `a_boosted_star_is_followed_by_its_box`, `…_with_the_higher_order_schemes` (fluid_tree/tests.rs) | boosted TOV | one resolution | CPU; GPU eq. (`gpu_refined_star_follows_and_matches_cpu`) | ignored | no order |
| TOV solver | `tov_mass_and_radius`, `sly_mass_and_radius_match_read_et_al` (fluid3d.rs) | published M, R (Read et al. 2009) | within 0.2 % | CPU | regular | ODE order not tested (minor) |
| Piecewise polytrope | `cold_eos_is_continuous_across_pieces`, `hybrid_eos_derivatives`, `con2prim_round_trip_with_the_piecewise_eos` (`solver/src/eos.rs`) | analytic EOS: identities, inversion to 10⁻⁹ | no interpolation, so no order needed | CPU; GPU eq. (`gpu_eos_values_match_cpu`, `gpu_piecewise_star_matches_cpu`) | regular | — |
| Tabulated EOS | `ideal_gas_interpolation_and_inversion_to_round_off`, `ideal_gas_table_recovers_like_the_gamma_law` (`solver/src/eos/tabulated.rs`) | ideal-gas table, for which trilinear interpolation in (ln ρ, ln T, Y_e) of ln p is **exact** | round-off | CPU; GPU eq. (`gpu_keep_density_with_a_table_matches_cpu`, `gpu_refined_table_star_matches_cpu`) | regular; real table ignored (needs file) | **interpolation and T-inversion order (2 in the table spacing) never measured** on a table where it is not exact |
| Atmosphere, keep_density | `keep_density_keeps_the_rest_mass_of_a_failed_recovery`, `atmosphere_profile_and_defaults`, `recovery_resets_and_falls_back_by_the_given_densities` (fluid3d.rs) | behaviour of the reset (D kept, S capped) | unit checks, no order | CPU; GPU eq. (`gpu_keep_density_matches_cpu_on_one_level`, `gpu_atmosphere_options_match_cpu`) | regular | no measure of the floor's effect on convergence |
| Tracers | `rotation_follows_circles_to_second_order`, `time_dependent_flow_to_second_order` (`solver/src/tracers/tests.rs`) | rigid rotation; dx/dt = cos t | ratios 4.00 (order 2.00) vs 2 (Heun) | CPU | regular | — |

### Magnetohydrodynamics

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| GRMHD + CT, smooth | `alfven_wave_converges_at_second_order` (`solver/src/mhd/tests.rs`) | large-amplitude circularly polarised Alfvén wave (Del Zanna et al. 2007), N = 16…128, along x | 2.24, 2.09 vs 2; errors within 1.5× the paper's | CPU | regular | **1D along a grid axis**: the CT edge-EMF averaging in 2D/3D is not tested by a smooth problem; flat space only; not on the GPU |
| Brio–Wu shock tube | `brio_wu_shock_tube_against_the_exact_solution` (mhd/tests.rs) | exact Riemann solution (Giacomazzo & Rezzolla 2006) | plateaus within 3–5 %; L1 vs 1600 cells ≈ 1st order *(doc)* | CPU | regular | — |
| ∇·B | `field_loop_keeps_div_b_at_round_off` (mhd/tests.rs) | ∇·B = 0 | round-off | CPU; GPU eq. (`gpu_magnetised_blob_matches_cpu`, …) | regular; `field_loop_energy_study` ignored | field-loop error norm not measured (minor) |
| Magnetised TOV | `a_magnetised_tov_star_stays_in_equilibrium` (mhd_tests.rs) | static star | one resolution | CPU; GPU eq. | regular | no order |

### Neutrinos

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| M1, diffusion | `diffusion_limit` (`solver/src/m1/tests.rs`) | Gaussian in a scattering medium, analytic diffusion solution, Δx = 0.04/0.02 | 0.88 vs 1 (R22 find 1st order) | CPU; GPU eq. (`gpu_m1_functions_match_cpu`, `gpu_m1_one_level_matches_cpu`) | regular | — |
| M1, moving diffusion, beam, shadow | `diffusion_in_a_moving_medium`, `thin_beam_through_a_velocity_jump`, `shadow_of_an_absorbing_cylinder` | R22 tests | one resolution, positions/plateaus | CPU | regular | no order |
| M1, homogeneous sphere | `homogeneous_sphere` (m1/tests.rs) | exact transport solution (Smit et al. 1997) | one resolution: centre within 0.01 | CPU | regular | closed (gap 8): 1.10 |
| M1, streaming | `transport_without_matter` | beam at c, conservation | front within 0.01 | CPU | regular | closed (gap 8): 1.55–1.84 (axis), 1.53 (oblique) |
| M1, implicit source | `homogeneous_medium_equilibrates` | backward-Euler recursion; exponential relaxation | 10⁻¹⁴ to the recursion | CPU | regular | — |
| Leakage | `an_optically_thin_gas_cools_as_the_one_zone_equations` (`solver/src/neutrinos/tests.rs`) | one-zone ODE (Werneck et al. 2023) | halving dt: ×2.1–2.9 (1st order, operator split) vs 1 | CPU; GPU eq. (`gpu_leakage_rates_match_cpu`, `gpu_leakage_one_level_matches_cpu`) | regular | — |
| Leakage, optical depth | `optical_depth_of_a_uniform_sphere` | straight-ray depth κ(R − r) | within κh/2 on axis; ≤ √3 off axis (geometric, not convergent by design) | CPU | regular | — |
| Leakage budget | `energy_and_lepton_number_lost_equal_what_the_neutrinos_carry` | ∫L dt | 1st order in dt | CPU | regular | — |

### Matter fields

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| Maxwell matter on Z4c | `plane_wave_keeps_divergences_at_round_off` (`solver/tests/maxwell_cleaning.rs`), `plane_wave_in_tilted_coordinates` (`solver/src/maxwell.rs`) | exact plane wave; curved-slice RHS against the transformed field | divergences at round-off; RHS identity | CPU; GPU eq. (`gpu_einstein_maxwell_band_matches_cpu`, `gpu_rk4_matches_cpu`) | regular | the field error's order on the coupled grid is only in the ignored tree test |
| Divergence cleaning | `divergent_field_is_damped_at_the_expected_rate` (maxwell_cleaning.rs) | exact semi-discrete solution a(t) | within 10⁻⁶ A (sharper than an order test) | CPU; GPU eq. (`gpu_maxwell_cleaning_matches_cpu`) | regular | — |
| Real scalar field (Matter trait) | `user_scalar_field_…`, `built_in_scalar_field_follows_the_flat_space_wave_equation` (`solver/tests/user_matter_scalar_field.rs`) | exact spherical wave, n = 33/49 | > 3 asserted vs 4 | CPU; GPU eq. (`gpu_user_matter_scalar_field`) | regular | — |
| Complex scalar / boson star, initial data | `initial_data_constraints_converge` (`solver/src/boson_star/tests.rs`) | H, M of solved data (at rest, v = 0.3) | 3.91, 3.91 vs 4 | CPU | regular | — |
| Complex scalar, evolution | `stable_star_stays_in_equilibrium` (regular, one resolution); `stable_star_converges` (ignored, ~3 min) | static star | drift falls with resolution (asserts ×1.7 for 4/3 refinement) | CPU; GPU eq. (`gpu_complex_scalar_rhs_matches_cpu`, `…_evolution_…`) | partly ignored | closed (gap 5): RHS 3.81, Klein–Gordon 3.98 |
| Proca, initial data | `initial_data_constraints_converge` (`solver/src/proca/tests.rs`) | H, M, Gauss | 3.96, 3.95, 3.97 vs 4 | CPU | regular | — |
| Proca, field equations | `right_hand_side_rotates_the_star` (proca/tests.rs) | ∂_t X = rotation by ω on the exact star | 3.96 vs 4 | CPU; GPU eq. (`gpu_proca_rhs_matches_cpu`) | regular | — |
| Proca, evolution | `stable_star_converges` (proca/tests.rs) | static star drift | 3.9 *(doc)* | CPU | ignored (~20 min) | — |

### Initial data, horizons, waves

| module | test (file) | problem with known answer | measured vs expected | CPU/GPU | regular/ignored | gap |
|---|---|---|---|---|---|---|
| Punctures (BL, Bowen–York) | `brill_lindquist_satisfies_the_constraints`, `bowen_york_spin_satisfies_…` (`solver/src/punctures.rs`) | H, M away from punctures; Komar J = S | BL 4.19; BY H 4.04, M 4.03 vs 4; J to 10⁻⁵ | CPU | regular | — |
| Puncture data with matter | `hamiltonian_residual_converges`, `momentum_data_satisfies_constraints` (`solver/src/initial_data.rs`) | H, M residual | 3.28 vs 4; > 3 asserted | CPU | regular | order a little low (3.28): worth a look |
| Spectral (TwoPunctures) | `r1_converges_exponentially`, `brill_lindquist_limit_is_exact` (`solver/src/two_punctures.rs`) | self-convergence; BL limit exact | exponential, 2·10⁻¹⁰ | CPU | regular | — |
| XCTS | `schwarzschild_isotropic_converges_at_fourth_order`, `kerr_schild_free_data_reproduce_schwarzschild`, `tov_star_reproduces_the_tov_solution`, `spinning_puncture`, `boosted_binary_in_a_corotating_frame` (`solver/src/xcts/tests.rs`) | exact Schwarzschild (two slicings), TOV | ψ 5.39, α 5.32; KS ψ 4.29, α 4.59, β 4.18; TOV 3.14 (far-field 2.68) vs 4 (TOV: 2–3, surface kink) | CPU; GPU eq. of the CTT/Poisson solve (`gpu_ctt_matches_cpu`) | regular | — |
| Poisson / multigrid | `dirichlet_solution_converges_at_fourth_order`, `free_space_gaussian_charge` (`solver/src/poisson.rs`) | exact solutions | 3.87; free space 1.39·10⁻³ → 9.17·10⁻⁵ (3.9) vs 4 | CPU; GPU eq. (`gpu_poisson_matches_cpu`) | regular | — |
| LORENE import | `reads_a_synthetic_tov_star` (`solver/src/lorene.rs`) | synthetic file round trip; rest mass | round trip | CPU; GPU eq. (`gpu_refined_lorene_run_file_matches_cpu`) | regular; `lorene_benchmark_on_grids` ignored (needs files) | **import accuracy on real data (constraints converging inside the stars) only by hand** |
| FUKA import | `reads_a_synthetic_fuka_binary`, `a_fuka_run_equals_superposed_stars` (`solver/src/fuka/tests.rs`) | synthetic round trip; equals superposed TOV to round-off | round-off | CPU; GPU eq. (`gpu_fuka_chains_follow_and_match_cpu`) | regular | no constraint convergence on real FUKA data |
| Horizon finder | `schwarzschild_horizon_mass` (`solver/src/horizon.rs`) | M_irr = 1 | error 5.1·10⁻⁴ → 3.3·10⁻⁵ (n = 41 → 81: 3.9) vs 4; asserts only "decreases" | CPU; GPU eq. of the observers | regular | assert the order |
| Horizon AKV spin, multipoles | `kerr_akv_spin_and_multipoles`, `kerr_akv_in_distorted_coordinates`, `horizon_spin_of_a_bowen_york_puncture` | exact Kerr horizon (J, M₂, J₃, M₄); BY spin | orders 2.4, 2.2, 3.5, 4.1 (h 0.108 → 0.072) vs ≈ 4 | CPU | regular | J and M₂ at 2.2–2.4 are near round-off/solver tolerance (errors 10⁻⁶); asserts "decreases" |
| Ψ₄ extraction | `psi4_of_teukolsky_wave` (z4c_grid.rs) | analytic Ψ₄ of the evolved Teukolsky wave on r = 2 | 3.66 vs 4 | CPU; GPU eq. (`gpu_weyl_and_sphere_match_cpu`) | regular | — |
| Sphere interpolation, Y_lm projection | `interpolation_converges_at_fourth_order`, `sphere_projection_recovers_ylm_modes` (`solver/src/sphere.rs`) | analytic field with two modes | 3.90 (n = 25 → 97) vs 4 | CPU | regular | — |
| ADM mass | `adm_mass_of_schwarzschild` (z4c_grid.rs) | M ψ(R)³ | 4.34 vs 4 | CPU | regular | — |
| Waveform tools | `circular_binary_energy_and_angular_momentum`, `fixed_frequency_integration` (`solver/src/psi4.rs`); `extrapolation_recovers_the_wave_at_infinity`, `modes_of_a_known_field` (`solver/src/waveforms.rs`) | quadrupole formula; f(u)(1 + a/R + b/R²) | to 10⁻³; exact | CPU | regular | — |

## Gaps in priority order

Ordered by how much of the production physics lacks a convergence test on a known answer, weighted by use in the
studies (neutron stars and mergers first) and by cost. Runtimes are estimates for one laptop core set (4C/8T, 3
threads) or one RTX 4090.

### 1. The production 3D fluid update has no smooth convergence test (Fluid3d, FluidTree; metric source terms) — **closed 19 Dec 2026** (see the end)

The only smooth-flow orders (MC 2, PPM 2.3, WENO-Z/MP5 5) come from a 1D flat-space test harness (`Line` in
`fluid_scheme/tests.rs`) that calls the same reconstruction and flux functions but has its own update loop. The 3D
update with densitised variables, the curved-metric fluxes and the source terms, on one level and on refined levels,
is only checked by conservation, by a shock tube that equals 1D, and by TOV stars at one resolution (ignored; the
surface limits their order anyway).

Proposals (both Cowling, so the spacetime solver plays no part):
- **(a) Oblique smooth wave in 3D, flat space, through Fluid3d and FluidTree.** ρ = 1 + 0.2 sin(k·x) with k along
  (1, 1, 0) or (1, 2, 0), uniform v and p, a compact window or a short time so that the non-periodic boundaries do not
  matter (or periodic ghost fill if added for the test). Grids 24³, 48³, 96³ (and a variant with a refined box of
  half the spacing across the wave's path). Expected: MC 2, PPM ≈ 2, WENO-Z/MP5 5 with Δt ∝ Δx^{5/3}; with the box,
  2 for MC (prolongation 2nd order, refluxing exact). Laptop: about 1–3 min for the four reconstructions up to 96³ on
  one level; GPU: seconds (also run it through `gpu_fluid_*` to cover the card).
- **(b) Michel (spherical Bondi) accretion onto Schwarzschild in Kerr–Schild coordinates.** The standard test of the
  curved-spacetime fluxes and sources (stationary, exact solution from an algebraic equation). Metric set
  analytically with `fill_from_adm`, fluid excised inside r = 1.8 M (the excision machinery exists), initial data the
  exact solution, evolved to t = 50 M; L1 error of ρ in 3 M ≤ r ≤ 8 M. Grids h = M/4, M/8, M/16 on a box of half-width
  10 M (41³, 81³, 161³; or two refinement levels so the finest box covers r ≤ 8 M). Expected: 2 (MC), the same for
  PPM; WENO-Z limited to 2–3 by the RK3 time step unless Δt is shrunk. Laptop: ~5 min for the two coarser grids;
  GPU: under a minute for all three.

### 2. Every convergence result is CPU-only; the GPU is covered only through equivalence on other data, and not in CI — **partly closed 19 Dec 2026** (the fluid, Michel, Alfvén, table and TOV problems on the GPU; the spacetime problems not yet)

**Closed 19 Dec 2026 (in part)**: `gpu/src/convergence_tests.rs` (GC1–GC3) runs the Teukolsky wave on one box
(n = 25/49: 3.91), the Teukolsky wave through a refinement interface (h0 = 0.25/0.125: 5.00, the coarse grid
pre-asymptotic) and an oblique free-streaming M1 pulse through a fluid box (h = 0.1/0.05: 1.48, as the processor at
this resolution) on the GPU path; each also equals the processor bit for bit on the coarser grid (emulated, 15 s,
177 s and 115 s under load). Not covered: the M1 diffusion limit (the GPU computes the opacities from the table; a
fixed scattering opacity can only be set in the processor's test harness), Ψ₄, the smooth fluid wave and the 3D
Alfvén wave (the other helper's tests of gaps 1 and 4). On the card:
`NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib convergence_tests -- --nocapture --test-threads 1`.
Weekly emulated runs in CI remain the Author's decision.

No GPU test measures an order, and equivalence tests use generic data; in CI all GPU tests skip (no card, no
`emulate`). A kernel bug that only shows on exact-solution data (a boundary branch, a term that vanishes on the test
data) would pass.

Proposal: a small set of *GPU convergence tests* that run existing exact-solution problems through the GPU path and
assert both the order and equality with the CPU run: Teukolsky wave (Z4c, Sommerfeld, n = 30/60, expected 4), Ψ₄ of
the Teukolsky wave (n = 32/64, expected 4), the pulse through a refinement interface (n = 17/33, expected 3–4), the
smooth fluid wave of gap 1(a) (expected 2/5), the Alfvén wave of gap 4 once it exists in 3D, the M1 diffusion limit
(expected 1). On the RTX 4090: seconds each, a minute for the set; emulated (`--features emulate`): about 10–20 min.
Running the emulated set weekly in CI (the weekly trigger already exists) is a decision for the Author (CI limits).

### 3. CCZ4 and Z4cc: no convergence test

**Closed 19 Dec 2026**: `solver/tests/convergence_formulations.rs` runs the gauge wave (undamped and κ₁ = 0.1),
the shifted gauge wave, the linear wave, Gowdy (both directions), the Teukolsky wave and robust stability for all
four formulations. Measured: gauge waves 3.99 for all four; Gowdy expanding 3.95/3.96/3.96/3.94 (Z4c/CCZ4/Z4cc/BSSN),
collapsing 3.99; Teukolsky 3.89 for all four; linear wave 3.12/3.11/3.48/3.44 (round-off at ρ = 2); robust
stability bounded (×3.1 Z4c, CCZ4, Z4cc; ×1.6 BSSN from t = 1 to 10). CCZ4 and Z4cc equal Z4c to the printed digits
on the gauge waves, Gowdy and the Teukolsky wave (the extra terms act at truncation level of the Z4 constraints).
The Teukolsky runs are one test per formulation (about a minute each under load).

They are checked only by pointwise identities (equal to Z4c where the Z4 constraints hold; damping rates). The
4th-order gauge wave to T = 1000 is a recorded benchmark, not a test.

Proposal: loop `short_runs_converge` and `gowdy_converges` over `Formulation::ALL` instead of `[Z4c, Bssn]`, and run
`teukolsky_wave_converges` for the four formulations (the CCZ4 terms are only non-trivial where Θ ≠ 0 or Γ̂ ≠ Γ̃, which
the Teukolsky wave and the shifted gauge wave produce at truncation level; the gauge wave with κ₁ ≠ 0 adds the damping
terms). Expected 4. Laptop: a few seconds per formulation.

### 4. GRMHD: only a 1D Alfvén wave along a grid axis — **closed 19 Dec 2026** (oblique wave; magnetised Michel not done)

The smooth MHD order (2.24, 2.09) comes from a wave along x, where the constrained-transport edge EMFs reduce to a
1D update; the 2D/3D EMF averaging, the oblique field and curved spacetime are not in any smooth test, and the
Alfvén wave does not run on the GPU.

Proposals:
- **(a) Oblique circularly polarised Alfvén wave** (Del Zanna et al. 2007 2D version; Tóth 2000), propagating along
  (1, 2, 0)/√5 on a periodic box of 2N × N × 1 cells, or along (1, 1, 1) in 3D on N³; N = 16, 32, 64, one period. Expected
  2 (MC). Laptop: ~1 min in 2D, ~5 min in 3D at 64³; GPU seconds.
- **(b) Magnetised Michel accretion** (gap 1(b) with a radial split-monopole field, which leaves the exact flow
  unchanged: the standard test of HARM and IllinoisGRMHD). Expected 2. Same cost as 1(b).

### 5. Complex scalar field (boson stars): the evolution equations have no exact-solution check

**Closed 19 Dec 2026**: `solver/tests/convergence_boson_star.rs`: the right-hand side on the exact stationary mini
star A_ctr = 0.07 (∂ₜφ = iωφ in the code's convention, φ ∝ e^{iωt}; every field φ, Π, Ψ_i), n = 41/61: 3.81
(2 s); the massive Klein–Gordon plane wave on a periodic cube, n = 16/32, a quarter period: 3.98 (73 s under
load; the 3D cube is needed, so the run is short).

Proca has `right_hand_side_rotates_the_star` (4th order on the exact stationary star); the complex scalar has only
initial-data constraints and a drift test (regular at one resolution, the convergence version ignored and asserting
only a 1.7× fall).

Proposals: port the Proca test: ∂_t φ = −iωφ on the solved mini star, n = 41/61 (expected 4, seconds); and a massive
Klein–Gordon plane wave on flat periodic space, ω² = k² + μ² (mini potential), n = 16/32 to
one period (expected 4, seconds).

### 6. Mesh refinement: every convergence test is ignored, and the asserts are weaker than the claims

**Closed 19 Dec 2026 (with a finding)**: `solver/tests/convergence_refinement.rs`: the exact moving feature (flat
space in distorted coordinates, frozen shift) crosses a fixed refined box (its centre from 0.1 inside one face to
0.1 beyond the opposite one), χ error on the coarse level outside the box and on the fine level, in the box and at
the end. **Finding**: the proposal's ≈ 30 s regular test cannot show order > 3: at h0 = 0.4/0.2 the feature is
pre-asymptotic on the fine level. Regular test (w = 0.7, half-width 3.6; 172 s on 4 threads under load 22, about a
minute on an idle laptop): (coarse, fine) in the box (3.68, 2.83), at the end (3.19, 2.60), asserted > 2.5 as a
regression guard. Ignored three-grid test (w = 0.5, half-width 3.2; 1272 s under load): 0.4/0.2 gives (2.95, 1.92),
(1.59, 2.10); 0.2/0.1 gives (3.39, 3.66), (3.61, 3.38), asserted > 3. So a feature crossing the interfaces converges
at better than 3 once resolved, although the band's time interpolation is second order: its error is below the
interior's at these spacings. The ignored nested, moving and two-chain tests now assert order > 3 (measured 4.60,
5.94, 3.24) instead of a factor 4; not rerun after the change (only the assertion changed), the adaptive test
already asserted > 3.

Measured today against a uniform fine grid: nested boxes 4.60, moving box 5.94, two chains 3.24; adaptive
regridding against the exact solution 3.49 (recorded 14 Dec). The scheme is 4th order in space and 2nd order in time
at the interface, and a difference to a uniform grid removes the error the two share, so these orders are not a
clean measure of the scheme's order: only the adaptive test compares with an exact solution. The nested, moving and
two-chain tests assert only a factor 4 (order 2), and all four are `#[ignore]`, so neither CI nor `cargo test` runs
them (today 1.5 to 7 min each with 3 threads). Mesh refinement is in every study.

Proposal: one regular test on an exact solution — the adaptive test's moving feature (flat space, uniform shift,
exact χ) or the linear wave through a fixed box — with the coarsest grid small enough for ≈ 20–30 s (h₀ = 0.4/0.2
on a half-width 3 domain), asserting order > 3.0; keep the longer versions ignored. And raise the ignored tests'
asserts to order > 3.0 to match what they measure. Laptop: 30 s for the regular one.

### 7. Tabulated EOS: interpolation and temperature inversion order never measured — **closed 19 Dec 2026**

The only table tests use an ideal-gas table, for which trilinear interpolation in (ln ρ, ln T, Y_e) of ln p is exact,
so an interpolation error of any order would pass; real tables are gated on a file.

Proposal: build synthetic tables of a non-trivial analytic EOS (for example the hybrid SLy + Γ_th = 1.75, or an
ideal gas plus a Y_e-dependent term) at three table spacings (Δ ln ρ = Δ ln T = 0.08, 0.04, 0.02; Y_e 0.01, 0.005,
0.0025), measure the largest relative error of p, ε, c_s² and of T(ρ, ε, Y_e) at off-node points, and the TOV mass of
the cold slice against the analytic piecewise TOV mass. Expected 2. Laptop: seconds.

### 8. M1: only the diffusion limit has a rate

**Closed 19 Dec 2026**: `m1::convergence_tests`: the homogeneous sphere with each cell's volume fraction inside the
sphere (B = 1 kept), error against the exact transport solution for r < 0.8, Δx = 0.2/0.1: 1.10 (41 s under load);
the three grids and the self-convergence are ignored (not rerun with the volume fractions: about 15 min on 4 threads, left to the 32-thread machine). Counting a cell inside when its centre is
gave an erratic order (interior 0.97 then 2.77, self-convergence 0.67): the discrete sphere's volume jumps from grid
to grid. Outside the sphere the error also falls at these resolutions (3.4·10⁻² → 1.4·10⁻²), but its limit is the
closure's error, not zero. Free streaming: along an axis 1.55, 1.60, 1.84 for N = 64 … 512 (6–51 cells per width),
oblique (1, 1, 0)/√2 in 2D 1.53 at N = 64/128. **Finding**: the order approaches 2 only slowly, because the R22 flux
limiter takes the first-order flux at an extremum; at a few cells per feature (production resolutions) M1 free
streaming is a 1.5-order scheme. A first version of the pulse test lost convergence (2.5 % floor) because the pulse
reached the outflow boundary, whose ghost cells admit no radiation: the pulse now stays 4σ inside.

The homogeneous sphere has an exact solution but is checked at one resolution; streaming is checked by a front
position.

**Three grids, resolved 19 Dec 2026 (branch fix/d30-findings)**: self-convergence 0.57 at κ = 10 although the volume
fractions were in use. (1) The box's ghost layers lay inside [−2.2, 2.2], so the outflow boundary moved with Δx (1.8,
2.0, 2.1): fixed, 0.70. (2) The radiation leaves from a layer of thickness 1/κ = 0.1, not resolved at Δx = 0.2 and
0.1; most of the difference sits at 1.0 < r < 1.2. At κ = 2 (layer 0.5) the same grids give 0.92, which the test now
asserts. At κ = 10 the error inside (r < 0.8) is 1.64·10⁻², 7.55·10⁻³, 8.1·10⁻⁴ (orders 1.12, 3.23): the last is
above first order because the M1 solution passes close to the exact one there, not a higher order of the scheme.

Proposals: the homogeneous sphere at Δx = 0.2, 0.1, 0.05 (expected ≈ 1 in L1, the sphere's surface is a
discontinuity of the source), ~2–5 min on the laptop at 0.05, seconds on the GPU; a smooth free-streaming pulse along
(1, 1, 0) in vacuum against exact advection at the speed of light (expected 2 in the smooth region), N = 32/64/128 in
2D or 3D, about a minute.

### 9. Moving-puncture single black hole: no convergence test

**Test added 19 Dec 2026, not yet measured**: `solver/tests/convergence_puncture.rs` (ignored): the proposal as
written (Z4c, five levels, half-width 24 M, finest M/8, M/12, M/16, M_irr at t = 15 M, order of |M_irr − 1| asserted
> 2.5, the three-run self-convergence order printed). On the loaded laptop the M/8 run took 12 min and the M/12 run
59 min (4 threads, load 15), so the M/16 run (about 3× M/12) is left to the 32-thread machine. **Finding from the
two runs**: M_irr(15 M) = 0.999711 at M/8 and 0.998183 at M/12, so |M_irr − 1| = 2.9·10⁻⁴ then 1.8·10⁻³ grows with
resolution: the M/8 value lies near 1 by a crossing, not by accuracy, and the horizon's mean coordinate radius
differs by 5 % (1.126 vs 1.185) while it should converge. The order of |M_irr − 1| from these runs is meaningless
(negative), and the test's assertion (order > 2.5 from M/8 to M/16) may fail for the same reason; the printed
three-run self-convergence order is the measure to read. The horizon is found on level 3 (spacing 4× the finest),
whose resolution may dominate; worth measuring on level 4 as well. Command:
`cargo test --release -p numerical-relativity --test convergence_puncture -- --ignored --nocapture`.

**Resolved 19 Dec 2026 (branch fix/d30-findings): the finder's level, not the evolution.** The three runs had equal
box sizes, levels and outer boundary; the horizon on level 3 was found at spacings M/2, M/3, M/4 (coordinate radius
1.19 M). The same runs measured on level 4 (M/4, M/6, M/8), t = 15 M:

| finest | M_irr, level 3 | M_irr, level 4 | error, level 4 | order |
|---|---|---|---|---|
| M/8 | 0.9997113 | 0.9990979 | 9.02·10⁻⁴ | |
| M/12 | 0.9980988 | 0.9997617 | 2.38·10⁻⁴ | 3.28 |
| M/16 | 0.9991282 | 0.9999267 | 7.33·10⁻⁵ | 4.10 |

From M/8 to M/16: 3.62. Level 3 at M/8 swings between 0.9979 and 1.0022 from 10 to 15 M: its value at 15 M is a
crossing. The puncture's fixed offset (0.05 M: 0.4, 0.6, 0.8 of the finest spacing) changed M_irr at M/12 by 1.3·10⁻⁵
only; the test now scales it with the spacing. Level 5 cannot hold the horizon's search after about 7 M.

The website's order 3.5 for the horizon mass is from a recorded run. The black-hole chain (puncture data, 1+log and
Gamma driver, nested boxes, horizon finder) is otherwise only integration-tested by Study 3 and the head-on case.

Proposal: Schwarzschild puncture M = 1, Z4c, five nested levels, finest M/8, M/12, M/16, to t = 15 M; known answer
M_irr = 1 (and the trumpet's areal radius); expected about 3–4 (time interpolation at the interfaces). GPU: about
5–10 min for the three; laptop: about an hour (keep it ignored or run it as a GPU test).

### 10. Shock tubes are not error-norm convergence tests — **closed 19 Dec 2026**

All four Riemann problems are checked at 400 cells only.

Proposal: the four problems at N = 100, 200, 400, 800 with every reconstruction and both Riemann solvers; assert
L1 rates ≥ 0.6 (shocks 1, contacts ≈ p/(p + 1)). Laptop: under a minute.

### 11. Atmosphere and keep_density: effect on convergence not measured

Unit tests check what the reset does; nothing measures whether the floor degrades convergence in smooth regions.

Proposal: the Michel test of gap 1(b), or a TOV in Cowling at h = 0.5/0.25 for 2 ms, with ρ_atm = 10⁻¹⁰ and 10⁻¹²
and `failed_recovery = "keep_density"` on and off: the differences must fall below the truncation error and with
the floor. Laptop: a few minutes; GPU: seconds.

### 12. LORENE and FUKA import accuracy on real data

The readers are tested by synthetic round trips (exact) and by equality with superposed TOV stars; the constraint
convergence inside imported stars is `lorene_benchmark_on_grids`, gated on files.

Proposal: commit one small real export per code (a single isolated star from each, a few MB at most, or generated in
the release pipeline), and check that H and M inside the stars fall at about 2 (surface) to 4 (interior) on two
grids, and the baryon and ADM masses equal the file's. Laptop: a minute once the files exist.

### 13. Small strengthening of existing tests (no new problems) — **first two items closed 19 Dec 2026**

- Horizon finder: assert the measured order (Schwarzschild M_irr 3.9; Kerr M₄ 4.1) instead of "the error decreases".
- `hamiltonian_residual_converges` (puncture data with matter) measures 3.28 against 4: worth understanding (the
  source's smoothness or the solver tolerance).
- Kerr AKV J and M₂ converge at 2.2–2.4 with errors of 10⁻⁶: probably the finder's tolerance (1e-7); tighten the
  tolerance in the test or measure at coarser grids.
- The linear wave in the testbeds measures 3.1–3.4 because ρ = 2 reaches round-off; use A = 10⁻⁶ (still linear to
  10⁻¹²) to see the truncation order cleanly.
- Coupled Maxwell matter on Z4c: add the field error's order to the plane-wave test (n = 16/32, expected 4, seconds);
  today it is only in the 20-minute ignored tree test.

## Modules that already meet D26

Z4c and BSSN (gauge waves, linear wave, Teukolsky wave, Gowdy, constraint monitors), the linear Maxwell/gravity code,
Ψ₄ extraction and the sphere tools, the ADM mass, punctures, XCTS, the spectral solver, the Poisson solver, Proca
(data and field equations), boson-star data, 1D reconstructions and the 1D fluid, the 1D Alfvén wave, the M1
diffusion limit, the leakage step, divergence cleaning, tracers and the waveform tools: each has a regular test on a
known answer at (or within round-off limits of) the expected order.

## Closed by the D30 tests, 19 Dec 2026

Regular tests unless marked; orders between the two finer resolutions (the first in brackets). GPU: the same problem
through the GPU's code path (emulated), equal to the processor bit for bit on the coarsest grid, the order measured
on the GPU (`gpu/src/convergence_tests.rs`, `gpu/src/eos/tests/convergence.rs`). Exact solutions in the new module
`solver/src/convergence.rs`.

| gap | test | problem | measured vs expected | GPU |
|---|---|---|---|---|
| 1(a) | `solver/tests/convergence_fluid_wave.rs` | oblique density wave, n = 17, 33, 65 on [−1, 1]³ | Fluid3d MC (1.71) 2.10, WENO-Z (8.21) 5.33; FluidTree one level MC (1.47) 2.10, WENO-Z (10.2) 5.92; through a refined box MC (1.64) 2.11, **WENO-Z (4.10) 1.47** vs 2/5/2; after the fix (MC prolongation, cell means): one level MC (1.46) 2.10, WENO-Z (10.2) 5.92, refined box MC (1.70) 2.19, WENO-Z (6.05) 2.21 | GC1 (GpuFluid MC), GC2 (refined MC), GC3 (WENO-Z) |
| 1(b) | `solver/tests/convergence_michel.rs` | Michel accretion, Kerr–Schild, Cowling, excision inside 1.5 M, h = M/2, M/4, M/8, t = 1 M (ignored: 20 M) | (2.26) 2.04 vs 2 | GC5 |
| 4(a) | `mhd::tests::oblique` | Alfvén wave along (1, 2, 0)/√5, periodic 2D, half a period, N = 12, 24, 48 | (2.61) 2.19 vs 2 (at N = 16, 32, 64: half a period (2.46) 2.15, a whole period (2.48) 2.24) | — (no periodic box on the GPU) |
| 4(a) | `solver/tests/convergence_alfven_tree.rs` | the same in 3D on the tree, n = 17, 33, 65, t = 0.2 | (2.65) 2.35 vs 2 | GC4 |
| 4(b) | — | magnetised Michel | not done: a monopole field needs a split (current sheet at the equator) or a Dirac string; not cheap | — |
| 7 | `solver/tests/convergence_tabulated_eos.rs` | polytrope + thermal table, Δ ln ρ = 0.144, 0.072, 0.036: p, ε, T(ρ, p), T(ρ, ε), c_s² | 1.96–2.01 vs 2 | GF16 convergence (ε, c_s²) |
| 10 | `fluid_scheme::tests::rates` | MB1, MB2, MM1, MM2 at 100–800 cells | see the test's notes; MC+HLLE 0.71, 0.88, 0.86, 0.45 (MM2 0.58 last); WENO-Z+HLLC **0.51**, 0.94, 0.90, 0.65 vs 2/3–1 | — |
| D31 | `solver/tests/convergence_tov_fmode.rs` | F-mode of the K = 100, Γ = 2 star (Font et al. 2002: 2.701 kHz Cowling, 1.442 kHz coupled) | coarse (finest h = 1) regular: 2.149 kHz, −20.5 %; ignored convergence run: 2.666 kHz (−1.3 %) at 0.5, order 3.98 between the two (0.25 and the coupled star not run: hours on the laptop) | GC6 (coarse, bit for bit) |
| 13 | `horizon::tests` | Schwarzschild M_irr; Kerr J₃, M₄ | 3.96 asserted > 3.5; 3.50, 4.10 asserted > 3.0, 3.5 | — |
| 13 | `initial_data::tests::hamiltonian_residual_converges` | puncture data with matter | 3.28 (25 → 49) is the coarse grid: 3.72 from 49 to 97 (the source has two points per width at h = 0.5); with A = 10⁻³ the residual is round-off | — |

Findings: (1) WENO-Z through a refined box converges at 1.47, not 2: the interface error dominates once the wave is
resolved; likely the minmod-limited ghost prolongation (first order at extrema); MC hides it at these resolutions.
**Resolved 19 Dec 2026** (branch fix/fluid-prolong-order): diagnosed by replacing one operator at a time with the
exact solution. (a) The minmod prolongation (Athena++'s) leaves an O(h²) error with a large, non-smooth coefficient
(one-sided slopes): 1.45 with cell-mean data; MC slopes, 1D central, tensor-product quadratic gave 2.21, 2.19,
2.69. (b) The test started the cells from centre values; with those the restriction (mean of eight) is an O(h²)
step (h_f²/8 ∇²ρ), and the coarse cells next to the covered region converged at about 0.9 pointwise even with exact
fine ghost values, holding the order at 1.68–1.83 for every prolongation. Fix: `[fluid] prolongation = "mc"`
(AMReX's `mf_cell_cons_lin_interp_mcslope`: MC slopes, one range factor over the 27 parent cells; conservative,
positive), the run files' default since 0.10 (Breaking; library default and `"minmod"` keep the old numerics bit for
bit, resumes of minmod checkpoints continue with minmod); the test uses cell means. WENO-Z refined box 2.21
(asserted > 1.8).
(2) MB1 with WENO-Z converges at 0.51 in L1 (MC 0.71). (3) MM2 is not asymptotic at 800 cells. (4) The TOV F-mode
at the coarsest grid is 20 % low (1.3 % at half the spacing). The tests assert the findings at what they show, so a further loss fails.
