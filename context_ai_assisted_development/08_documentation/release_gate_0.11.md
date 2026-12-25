# Release gate 0.11: audit, 19 Dec 2026

Audit of what the 0.11 release gate asks for and what exists, on branch `release-0.11-rc` (main + `feat/sgb`, which
contains `feat/gh-excision`, + `feat/cosmology`, merged here). Read-only for the physics: no numbers below were
measured for this audit unless marked **(today)**; every other number is cited from the file or commit it comes
from. Branch heads at the time of writing: `feat/gh-excision` 5c2583c, `feat/sgb` 77317f5, `feat/cosmology` 743f103.

## The gate, from the decisions (distribution plan, decision log)

- **D23** (refined by **D25**): a release goes out once the coarse runs of its studies and benchmarks work; medium
  only after the coarse run, fine only when needed. Coarse runs may use rented cards (**D27** community cards, **D28**
  rented in parallel, each rental with card, price and cap approved by the Author).
- **D26**: verify the code; convergence at the expected order on cheap problems with known answers for every physics
  module; paper reproductions are integration tests, passed when coarse agrees within the reference's own spread.
- **D30**: convergence tests on problems with known answers for the version's new modules are part of its gate:
  for 0.11 the generalized harmonic formulation, excision, scalar–Gauss–Bonnet and cosmology.
- **D33**: each new physics element validated against a published paper. Agreed for 0.11 (roadmap log 19 Dec 07:15
  and 08:53; coordination 08:53):
  generalized harmonic → the constraint-damping rates of Gundlach et al. 2005;
  excision → the qualitative comparisons (Babiuc et al. 2008, Lindblom et al. 2006, Alcubierre & Brügmann 2001) plus
  the Gundlach rates, the quantitative validation of the machinery through sGB's East & Ripley reproduction;
  sGB → East & Ripley 2021 Fig. 2, horizon-averaged scalar at 100M within 2 % (agreed before the runs);
  cosmology → the scalar-induced GW spectrum within the paper's own spread (N = 256 against 1024).
- The 0.11 studies and benchmarks named in the 0.11 plan (roadmap log, 15 Dec 2026 19:12): scalar-induced GWs
  (frontier study), a boson-star head-on, and a GH binary black hole against Z4c and SXS:BBH:1132 (benchmarks).
- The Author pre-approved publishing 0.11 once its gate passes (roadmap log 19 Dec 21:51, commit 52613a7).

## Fast checks on this branch after the merge (today, laptop, 2 × 2 threads, GPU hidden)

Merge commit 64a4a74. `cargo build --release --workspace --all-targets`: no errors, no warnings. Passed:
`spacetime::cosmology` 11 (3 ignored: the long SIGW diagnostics), `every_repository_run_file_parses` 1, `registry` 7,
`spacetime::sgb::run_tests` 3, `spacetime::sgb::tests` 5, the sGB gauge wave in the modified gauge (orders 3.96,
3.99), `spacetime::gh::tests::a_*` 2 (run file, resume bit for bit), `golden_runs` 21, `run_loop` 5,
`identity_v1_golden` 1, `identity_v2_golden` 1, and the `run::` unit tests (96, 4 ignored); 0 failed. Not run here (unchanged by the merge, green on
`feat/sgb` 382ef8f): the long GH and sGB grid tests; the emulated GPU suite. The full suites (item 1 below) remain
a gate condition.

## Summary table

| Module | D30 convergence test (known answer) | measured / expected order | D33 result | CPU = GPU | Status |
|---|---|---|---|---|---|
| Generalized harmonic | `testbed_waves_converge_at_fourth_order` (gauge wave, linear wave), `solver/src/spacetime/gh/tests.rs` | gauge wave 4.00, 4.00; linear wave 3.7 / 4 | Gundlach et al. 2005 rates: C_y 2.22044 (2.22044), C_x 2.22069 (2.22044), C_t 1.01252 (1.01259) | GH1–GH4 bit for bit (emulated in the suites; on the card per coordination 14:26) | **met** |
| Excision (holes at rest) | `excised_black_holes_converge`, `excised_schwarzschild_converges_with_the_shift_term`, same file | static: error 3.2, ‖C‖ 3.5 (h 0.4→0.2M); with shift term 3.8, ‖C‖ 4.1 (0.2→0.1M) / 4 | qualitative + Gundlach rates + via sGB Fig. 2 (passed, below) | GH1–GH4 cover excision (both schemes, shift term in GH4) | **met for holes at rest**, two-grid orders only |
| Scalar–Gauss–Bonnet | `gauge_wave_in_the_modified_gauge_converges_at_fourth_order`, `the_decoupled_scalar_stays_on_a_black_hole` (`sgb/grid_tests.rs`); `gauss_bonnet_scalar_of_black_holes`, divergence identity (`sgb/tests.rs`) | gauge wave 3.96, 3.99; static scalar 4.5; 𝒢 3.99, 4.00; identity 3.99 / 4 | East & Ripley Fig. 2 at 100M: a₀ = 0, h = 0.067M 0.1304 vs 0.1308 (−0.3 %); a₀ = 0.7, h = 0.05M 0.1162 vs 0.1166 (−0.4 %); 2 % allowed | SG1, SG2 bit for bit | D33 **met**; D30 **met** (20 Dec, c356483): coupling on, self-convergence 3.78 (solution), 3.73 (coupling's part) |
| Cosmology | K1 `flrw_radiation_converges_through_the_run_loop`, K2 `tensor_mode_converges_to_j0` (`cosmology/convergence.rs`); C2, C3 (`cosmology/tests.rs`) | K1 3.98–4.00; K2 3.91, 3.98 (3.97); C2 3.99; C3 4.96, 3.86 / 4 | Ning et al. Fig. S2 at N = 256: peak +0.33 % at A_ζ = 10⁻⁶ (10.1 % allowed), −0.75 % at 10⁻³ (7.5 % allowed) | GF31–GF33 equal (emulated) | D33 **met**; D30 **not met** (20 Dec, 785826e): K4 scalar mode converges to the closed form at **second order** (2.80, 2.41 at N = 24→32→48); cause found (face interpolation of the metric), fix measured at 4.13, 4.13, Author decides; GPU on a card not recorded |

## Per module

### Generalized harmonic (roadmap 7b; `spacetime::gh`)

- **Convergence (D30).** `testbed_waves_converge_at_fourth_order` in `solver/src/spacetime/gh/tests.rs` asserts
  error orders in 3.5–4.6 for the gauge wave and the linear wave. Recorded numbers, guide
  `docs/guide/src/generalized-harmonic.md` "What the tests show" (last changed 641882a): gauge wave A = 0.1,
  ρ = 1, 2, 4: errors 5.6·10⁻⁶, 3.5·10⁻⁷, 2.2·10⁻⁸, **order 4.00, 4.00** (expected 4: fourth-order differences, RK4);
  linear wave **order 3.7** (ρ = 4 at round-off). Robust stability (`robust_stability_does_not_grow`): no growth over
  20 crossing times. The equations against exact Kerr–Schild and gauge-wave solutions to 10⁻⁷
  (`kerr_schild_solves_the_equations`, `gauge_wave_solves_the_equations_with_and_without_the_damped_wave_gauge`).
- **D33.** `constraint_damping_rates_of_gundlach_et_al` (same file): Gundlach et al. 2005 (CQG 22, 3767, Sec. III,
  matrix 19, Eqs. 20–21), ω = 2π, γ₀ = 20: C_y 2.22044 (paper 2.22044), C_x 2.22069 (2.22044, +1.1·10⁻⁴ relative),
  C_t 1.01252 (1.01259, −7·10⁻⁵) (guide, same table). Recorded as passed in coordination 08:01 (4c3f73d).
- **CPU = GPU.** GH1–GH4 (`numerical_relativity_gpu::gh`), bit for bit; GH1–GH3 with the shift term off and GH4 with
  it on, "on the card" (coordination 14:26, 92158f4); in the suites with `--features emulate` (feat/sgb at 382ef8f:
  CPU 673 passed, GPU emulated 130 passed, 0 failed; coordination 17:53).
- **Gaps.** None against the gate. Note: the guide still names `solver/src/gh/tests.rs`; the file is now
  `solver/src/spacetime/gh/tests.rs` (B9 move, 004da57).

### Excision (roadmap 2n; `spacetime::gh::excision`), black holes at rest and slowly moving

Scope decided by the Author: 0.11 ships excision for holes **at rest** (20 Dec 05:32; before, 19 Dec 08:53, also slowly moving ones); moving
excision is the study 2n-b, after 0.12.

- **Convergence (D30).** `excised_black_holes_converge` (`solver/src/spacetime/gh/tests.rs`): excised Schwarzschild,
  Kerr–Schild, r_ex = 1.5M, simple excision, h = 0.4M → 0.2M, t = 5M: error 8.5·10⁻⁵ → 9.6·10⁻⁶ (**order 3.2**),
  ‖C‖ 1.4·10⁻³ → 1.2·10⁻⁴ (**3.5**); asserts > 3.0. Boosted Schwarzschild v = 0.1 with one-sided differences: order
  4.2 (asserts > 3.5). `excised_schwarzschild_converges_with_the_shift_term`: h = 0.2M → 0.1M, dissipation 0.5:
  error **3.8**, ‖C‖ **4.1** (asserts > 3.5); on the larger cube 0.4M → 0.2M the error's order is 2.4 (test comment,
  guide table). Expected 4 at the surface of a hole at rest. For a moving hole simple excision is first to second
  order only (documented, guide "Moving black holes are open").
- **Long-time stability** (not a convergence test, but the gate's "works" for holes at rest): the guide's GPU run
  table (641882a): Schwarzschild with the shift term to 100M at h = 0.1M and 0.05M, ‖C‖ flat, M_irr 0.99996–0.999997;
  `excised_schwarzschild_is_stable_for_long_times` (h = 0.4M, to 100M) in the regular tests.
- **D33.** Qualitative comparisons plus the Gundlach rates (above); the quantitative validation is sGB's East &
  Ripley Fig. 2 (passed, below), which runs on excised Kerr holes at a₀ = 0 and 0.7.
- **CPU = GPU.** GH2–GH4 exercise excision (both schemes; the shift term in GH4).
- **Gaps.**
  1. **Run 20 Dec (iconia).** `excised_black_holes_three_resolutions` now uses the shift term (dissipation 0.5); h = 0.4, 0.2, 0.1M, t = 5M.
     At rest: error orders 2.4, 3.8, ‖C‖ 4.3, 4.1. At rest with h = 0.2, 0.1, 0.05M (half-width 3.2M): 3.6, 3.9, ‖C‖ 4.2, 4.1. Moving, v = 0.1: error 2.5, 2.6, ‖C‖ 0.6, 1.8 (simple excision is first to second order for a moving hole).
     **A moving hole is not stable at fine spacing, with the term either:** to 50M on the card it is not finite at 39M (h = 0.2M, v = 0.1), 15M (0.1M, v = 0.1),
     33M (v = 0.05), 49M (v = 0.02); v = 0 completes; h = 0.4M completes. In the test (exact outer band, exact centre) h = 0.05M is not finite at 4.25M,
     so it is not the following of the horizon or the outer boundary. Table in the guide, "Moving black holes are open". The scope
     "at rest and slowly moving" does not hold at h ≤ 0.2M.
     **Decided by the Author (20 Dec, 05:32) and implemented:** (i) `shift_term` is on by default in run files with `[excision] scheme = "copy"` (copy reach 3), an
     explicit `false` honoured; off with `one_sided` and without excision; the library's `GhGrid` default stays off. At rest h = 0.1M is not finite at 8 to 14M without
     it and stable to 100M with it. (ii) 0.11 supports excision for holes **at rest** only; `roemer run` and `roemer check` warn when an excised hole has a velocity.
     Moving holes: study 2n-b.
  2. Kerr a = 0.7M: the constraint drifts up about linearly to 300M (1.8·10⁻⁵ → 2.6·10⁻⁵), cause not found (guide;
     coordination 14:26). Not a gate condition as decided, but it should be named in the release notes with the
     "holes at rest" limitation.

### Scalar–Gauss–Bonnet (roadmap 5k; `spacetime::sgb`)

- **Convergence (D30)**, tests in `solver/src/spacetime/sgb/` (guide `docs/guide/src/scalar-gauss-bonnet.md`
  "What the tests show", last changed 1b6409a; plan `plan_5k_sgb.md` table S1–S6):
  - S4 `gauge_wave_in_the_modified_gauge_converges_at_fourth_order`: (Ã, Â) = (0.2, 0.4), **λ = 0**: order
    **3.96, 3.99** (asserts the second in 3.7–4.5);
  - S5 `the_decoupled_scalar_stays_on_a_black_hole`: the static scalar at weak coupling on an excised Schwarzschild
    hole, r > 2.5M: order **4.5** (asserts > 3.5; > 2.5 from r = 2M);
  - S3 `gauss_bonnet_scalar_of_black_holes`: 𝒢 on Schwarzschild and Kerr, order **3.99, 4.00**;
  - `the_divergence_of_the_metric_equation_is_the_scalar_equation` (Bianchi identity): order **3.99**;
  - S1/S2 `matrix_and_source_equal_the_residual` (2·10⁻¹⁰), `without_the_coupling_it_is_the_gh_system` (2·10⁻¹⁵).
  - Weak-coupling scalar charge on Kerr a = 0.7M against the decoupling-limit integral 1.627 λ/M²: 1.613 at h = 0.1M
    (−0.9 %), the same at 0.067M (−0.8 %) (guide; coordination 18:34).
- **D33.** East & Ripley 2021 (PRD 103, 044040) Fig. 2, λ = 0.07M², horizon-averaged scalar at 100M, 2 % agreed
  before the runs (guide table; coordination 16:24 and 17:53, 8fd76c0 / 5fd3a5e):

  | a₀ | h | ⟨φ⟩ at 100M | paper | difference | allowed |
  |---|---|---|---|---|---|
  | 0 | 0.1M | 0.1299 | 0.1308 | −0.7 % | 2 % (and above 0.1283, the decoupling limit) |
  | 0 | 0.067M | 0.1304 | 0.1308 | −0.3 % | 2 % |
  | 0.7M | 0.05M | 0.1162 | 0.1166 | −0.4 % | 2 % |

  Switch-off zone independence at a₀ = 0.7: 0.06 % at h = 0.05M (2.7 % at 0.067M, hence the finer grid). Fig. 1
  (S6, growth of the shortest waves): reproduced at dissipation 1.0; at the default 0.5 a slow growth remains in the
  modified gauge, accepted by the Author (coordination 21:07).
- **CPU = GPU.** SG1 (excised spinning hole), SG2 (three-level tree), bit for bit (coordination 10:31, 60d6553;
  suites at 382ef8f with GPU emulated 130 passed). `a_stopped_run_resumes_bit_for_bit` (resume).
- **Gaps.**
  1. **Closed 20 Dec (c356483, D30 binding per the Author):** `coupled_system_self_converges_at_fourth_order`
     (`sgb/grid_tests.rs`, in the suite, 22 s release on 4 threads). Problem: a smooth, horizonless, constraint-violating
     configuration on the periodic unit square (2D, n × n × 1): flat space plus ε = 0.01 times a different travelling
     wave in each of the ten metric components (depending on x, y, t), H_a set so that C_a = 0, a scalar of amplitude
     0.1 with ∂_tφ ≠ 0, λ = 0.002 L², (Ã, Â) = (0.2, 0.4), no dissipation, to t = 0.5 L at n = 16, 32, 64 (Δt = h/4).
     Why it exercises the coupling: the curvature is not a plane wave's, so 𝒢 ≠ 0 (max |𝒢| = 9.4 L⁻⁴ at t = 0, with
     the solved ∂_t²g) and drives φ; the Gauss–Bonnet terms of the metric equation, linear in the curvature times
     ∇∇φ, enter at order ε A λ; weak coupling (λ|∇∇φ| ≈ 0.02). Measured, max over g_ab and φ at the coarse points:
     solution differences 7.50e-4, 5.48e-5, **Q = 13.7, order 3.78**; the coupling's part u(λ) − u(0) (the same runs
     at λ = 0 subtracted; size 1.05e-3, 19 times the finest difference of the solution) differences 1.29e-4, 9.70e-6,
     **Q = 13.3, order 3.73**. Expected 4, pass ≥ 3.5: **met**. (The S6 or Schwarzschild proposals below were not
     needed.) Original note:
     **No grid convergence test with the coupling on.** Every measured order above is at λ = 0, in the decoupling
     limit, or pointwise (𝒢, the identity). The full evolution at λ ≠ 0 has no measured order: the Fig. 2 values at
     h = 0.1M, 0.067M, 0.05M (a₀ = 0.7, first zone, 60M: 0.1151, 0.1173, 0.1160) are not monotonic, "so no order of
     convergence and no error bar can be taken from it" (guide). Proposal: a self-convergence test of the coupled
     system on a short window, e.g. Schwarzschild with λ = 0.07M² from φ = 0 to t = 5–10M at three spacings
     (0.2M, 0.1M, 0.05M or a smaller box), the scalar's and ∂_t g's differences giving an order ≈ 4; or flat space
     with a scalar pulse at λ = 0.025 L² (the S6 set-up) at three spacings, a few crossing times. CPU (iconia) for a
     small box; the GPU (home RTX 4090) if three spacings around a hole are wanted.
  2. A head-on collision (East & Ripley Figs. 5–8) waits for merging boxes and binary data (plan, not a 0.11 item).

### Cosmology (roadmap 7g; `spacetime::cosmology`, moved into the `spacetime` group by this merge)

- **Convergence (D30)**, guide `docs/guide/src/cosmology.md` "Convergence (decision D26)" (743f103), tests in
  `solver/src/spacetime/cosmology/convergence.rs` and `tests.rs`:
  - K1 `flrw_radiation_converges_through_the_run_loop`: the radiation universe through a run file, a = H₀τ,
    H = 1/(2t), ρ ∝ a⁻⁴, Δx = 0.1, 0.05, 0.025: orders **3.99, 4.00; 3.98, 3.99; 3.99, 4.00** (asserts 3.6–4.6);
    expected 4; **(today)** on this branch after the merge: the same, 3.99 4.00 / 3.98 3.99 / 3.99 4.00;
  - K2 `tensor_mode_converges_to_j0`: h₊ = ε j₀(kτ) cos kx, N = 10, 14, 20: **3.91, 3.98** (and 3.97 from 12, 24);
    expected 4; **(today)** 3.91, 3.98;
  - C2 (`flrw_reproduces_radiation_domination`): a = 1 → 100 with the Hubble-limited step, **3.99** in C_H (BSSN and
    Z4c; **(today)** 3.99 both);
  - C3 (`sound_wave_converges`): a linear sound wave in the radiation fluid on **flat space**, N = 16, 32, 64:
    **4.96, 3.86** (**(today)** the same).
  - K3 `flrw_exterior_isolates_a_compact_perturbation`: the experimental FLRW exterior is measured, not converged.
- **D33.** Ning, Zeng, Cai & Wang 2026 (arXiv:2612.13329, SM Fig. S2), N = 256, k⋆τ = 40π, RTX 4090, 3871 s and 3680 s
  (`studies/scalar-induced-gw/README.md`, guide "Validation against the papers"; coordination 10:13, 0aad8db):
  peak at k/k⋆ = 1.15 (paper 1.15) at both amplitudes; height Ω_GW/A_ζ² 2.863 vs 2.853 (**+0.33 %**, 10.1 % allowed)
  at A_ζ = 10⁻⁶; 2.471 vs 2.490 (**−0.75 %**, 7.5 % allowed) at 10⁻³. Single shells beside the peak up to 12 % low at
  10⁻³ (the paper's realization is not published). Against the realization-matched second-order reference the peak
  is 9.6 % high at 10⁻⁶, the same excess as the paper's own N = 256 curve.
- **CPU = GPU.** GF31 (periodic Z4c in vacuum), GF32 (radiation universe), GF33 (a cosmological run file, stopped on
  the GPU and resumed on the processor): every value equal, **emulated** (CHANGELOG 0.11; guide). The D33 runs ran
  on the RTX 4090, but no on-card run of GF31–GF33 is recorded.
- **Gaps.**
  1. **Test written 20 Dec (785826e); it fails, cause found.** `scalar_mode_converges_to_the_radiation_era_potential`
     (K4, `cosmology/convergence.rs`, ignored until the Author decides). Closed form checked against the source's
     text: Piattella, *Lecture Notes in Cosmology* (Springer 2018, arXiv:1803.00070), Sec. 10.3, Eq. 10.69,
     Φ = 3Φ_P [sin x − x cos x]/x³, x = kη/√3, the regular solution of Φ″ + (4/η)Φ′ + (k²/3)Φ = 0 (Eq. 10.64), radiation,
     no anisotropic stress; his metric (Eq. 5.189) has g_ij = a²(1 + 2Φ)δ_ij. The code's gauge (zero shift, 1+log
     conformal lapse) has no closed form of its own, so the test measures the gauge-invariant Bardeen potential
     Ψ = ψ − ℋ(B − E′) = ψ + ℋE′ (B = 0) from γ_ij and K_ij, projected on cos kx (the O(A²) parts live in the modes 0
     and 2k, so the projection's nonlinear error is O(A³); Ψ_P = 10⁻⁶ and 10⁻⁸ give the same errors to four digits).
     Data: Newtonian gauge on the first slice (γ_ij = a²(1 − 2Ψ)δ_ij, K_ij from ∂_τγ_ij and α = a(1 + Ψ), the fluid
     from the constraints), L = 1, one wavelength, H₀ = 2, x from 1.81 to 10.9, Δτ = Δx/4. Measured, max over the run
     of |Ψ − closed form|/Ψ_P: N = 12, 16, 24, 32, 48: 2.85e-3, 9.54e-4, 2.45e-4, 1.09e-4, 4.12e-5, orders **3.81,
     3.35, 2.80, 2.41**: convergent to the closed form, but **second order**, below the 3.5 required. Cause: the
     fluid's flux difference is in the Shu–Osher conservative form (WENO treats the point values of (ρ, v) as cell
     averages), but the metric is interpolated to the faces as point values, (−1, 9, 9, −1)/16 (`fluid::midpoint4`,
     GPU `rad_mid`); the difference of point-interpolated face values is g′ + (Δx²/24)g‴, second order wherever the
     metric's perturbation enters the flux. K1, K2, C2, C3 never perturb the metric inside the flux, hence their
     fourth order. With the consistent face value (−1, 7, 7, −1)/12 (processor only, uncommitted, a one-line change in
     `midpoint4` and in `rad_mid`): orders **4.13, 4.13** (N = 12, 16, 24; errors 2.63e-3, 8.00e-4, 1.50e-4) and
     4.11, 4.00 (N = 24, 32, 48; errors 1.50e-4, 4.60e-5, 9.09e-6). **Decision for the Author:** adopt the stencil (CPU and GPU kernels, GF31–GF33 again, the two D33
     runs again, about 2 h on the RTX 4090) or accept second order for the fluid–gravity coupling in 0.11 and say so.
     The reduced-size SIGW excess over second order (22 %, falling at about second order in Δx,
     `sigw_excess_is_truncation`) may be the same error; not checked. Original note:
     **No convergence test of the inhomogeneous fluid–gravity coupling.** K1 and C2 are homogeneous, K2 is a tensor
     mode (the fluid is not perturbed at linear order), C3 is the fluid on flat space. The SIGW excess over second
     order falls "at about second order" in Δx (`sigw_excess_is_truncation`, diagnostics), not a test with a known
     answer and an asserted order. Proposal: the linear scalar mode in the radiation era, whose Bardeen potential
     is known in closed form, Φ(x) = 3Φ₀(sin x − x cos x)/x³ with x = kτ/√3 (the textbook radiation-era solution;
     its source must be checked before the test is written, D33 "check sources"), on a 1D-like periodic box at three
     resolutions; expected order 4 (the fluid's linear part converges at fourth order, C3). CPU, minutes.
  2. GF31–GF33 on a real card (home RTX 4090, minutes), with the rest of the GPU crate's tests, at the release.
  3. Known and in the guide, not gate conditions: dust and other equations of state, refined grids, branching from
     a checkpoint, the FLRW exterior's isolation at a useful box size.

## Studies and benchmarks (D23 coarse runs)

| Item (0.11 plan, 15 Dec) | State | Source |
|---|---|---|
| Scalar-induced GWs (frontier study) | coarse (N = 256) done on the RTX 4090 at both amplitudes, within the paper's spread: **met** | `studies/scalar-induced-gw/README.md`, 743f103 |
| sGB: East & Ripley Fig. 2 (integration test of GH + excision + sGB) | done on the RTX 4090, both spins: **met** | coordination 17:53; guide |
| Boson-star head-on (benchmark) | boson stars shipped in 0.10 (the Author, 18 Dec); a coarse run file exists (`benchmarks/runs/boson_stars/head_on_soli_adjusted.toml`), open: box tracking, a resolution series against Helfer et al.'s E_rad ≈ 6.3·10⁻⁴ M | roadmap 5i entry |
| GH binary black hole against Z4c and SXS:BBH:1132 (benchmark) | **cannot run in 0.11 as planned**: excision ships for holes at rest only, merging boxes and moving excision are the study 2n-b (after 0.12) | roadmap 2n, 2n-b; log 08:53 and 13:57 |

## What remains to run for the gate

| # | Run | Needs | Machine | Estimate |
|---|---|---|---|---|
| 1 | Full suites of `release-0.11-rc` after this merge (CPU suite + emulated GPU suite) | processor | iconia, `~/runs/suite.sh release-0.11-rc` | ~45 min (main's suite: 43 min, coordination 05:29) |
| 2 | GPU crate tests on a real card for GH1–GH4, SG1–SG2, GF31–GF33 (with the whole GPU suite, as for 0.10's release tests) | a GPU, minutes | home RTX 4090 (no rental needed) | < 1 h of card time; must not run beside a production run (no-GPU-beside-production rule) |
| 3 | `excised_black_holes_three_resolutions` (ignored), record the orders in the guide | processor | iconia | ~1 h |
| 4 | ~~New D30 test: sGB self-convergence with the coupling on~~ **done 20 Dec (c356483): orders 3.78, 3.73** | — | laptop | 22 s |
| 5 | New D30 test: cosmology linear scalar mode in the radiation era: **written 20 Dec (785826e), fails at second order** (2.80, 2.41); fix measured at 4.13; Author decides on the stencil | processor; then the GPU kernel and the D33 runs again if adopted | laptop; RTX 4090 | K4 ~1 min (12, 16, 24); 24 min (24, 32, 48) on a loaded laptop |
| 6 | Boson-star head-on: **moved to 0.12 by the Author (20 Dec, 13:32)**, at a finer resolution | – | – | not a condition of 0.11 (see below) |

No run of the gate needs a rental as things stand: the D33 runs that needed a card are done on the RTX 4090, and items
1–5 are processor runs or minutes on the home card. A rental (D28, community card) is only a fallback for item 6 or
for item 2 if the 4090 is held by a production run.

## Decisions for the Author

1. **GH binary-black-hole benchmark** (0.11 plan): drop it from the 0.11 gate (it needs moving excision, 2n-b), or
   replace it with a single-hole GH benchmark (e.g. the Kerr a = 0.7M run against Z4c), or defer 0.11 until 2n-b.
2. **Boson-star head-on: moved to 0.12 by the Author (20 Dec 2026, 13:32).** The coarse file (`head_on_soli_adjusted.toml`, finest spacing 0.35 = M/4.1) ran on the RTX 4090 at a7668a5 and
   failed: non-finite at t = 100.8. Cause: the grid. The stars lose their boson number before they meet (−3.4 % at t = 42, gone by t = 63), and one such star alone does the same at 0.35
   (−2.6 % at t = 40.6), while at 0.233 it loses 0.12 % to t = 42. Helfer et al. (arXiv:2108.11995) find an apparent horizon with m_irr = 0.99 M at the merger of this configuration and used
   spacings of M/22.9 to M/68.8. Before, the question was: boson stars shipped in 0.10; is its benchmark still part of 0.11's gate, or of 0.10's?
3. *(Answered: the Author made gaps 4 and 5 binding under D30. Gap 4 met; gap 5 open, see item 4.)* Whether gaps 4 and 5 (sGB coupled convergence, cosmology scalar mode) are gate conditions under D30, as this audit
   reads D30 ("convergence tests on problems with known answers for the version's new modules"), or whether the
   existing tests (λ = 0 / decoupling limit; homogeneous and tensor modes) are accepted.
5. **Cosmology D33 after the face-value change (20 Dec, iconia, a7668a5): one passed, one MISSED.** A_ζ = 10⁻⁶: peak 2.572 against the paper's N = 256 curve 2.853, −9.9 %
   (allowed 10.1 %): passed. A_ζ = 10⁻³: 2.239 against 2.490, −10.1 % (allowed 7.5 %): **missed**. Against the paper's N = 1024 curves −0.7 % and −3.3 %; at 10⁻⁶ against second-order theory for
   the same field −1.6 % (+9.6 % before). The criterion, fixed before the first runs, compares with the paper at the same N, whose curves carry an excess of the grid like ours before the
   change. The Author decides: (a) accept 0.11 with the miss stated; (b) a new criterion against the paper's N = 1024 curve, judged by a new run (another seed or N), not by these two;
   (c) return to the old face values, second order for the fluid–gravity coupling. GF31–GF33 and GH1–GH4 passed on the RTX 4090 at a7668a5, bit for bit.
   **Decided by the Author (20 Dec, 09:57): (b). The new criterion, written and pushed before its runs:**
   - reference: the paper's N = 1024 curves of Fig. S2 (`studies/scalar-induced-gw/reference/fig_s2.csv`), peak 2.591 at A_ζ = 10⁻⁶ and 2.316 at 10⁻³;
   - measured: the largest Ω_GW/A_ζ² over the shells at k⋆τ = 40π (metric estimator), N = 256, program a7668a5, run files `runs/sigw_n256_a1e-6_seed2.toml` and
     `sigw_n256_a1e-3_seed2.toml`: the old run files with **seed 2** (the next integer; the old runs have seed 1), nothing else changed;
   - passed if its height is within **10.1 %** (10⁻⁶) and **7.5 %** (10⁻³) of the reference, the tolerances unchanged, and the peak is in the paper's shell k/k⋆ = 1.15, as before;
   - one seed, no second try. The two runs with seed 1 do not count; their miss stays recorded here, in the guide and in the study's README.
4. *(Adopted by the Author, 20 Dec 05:32.)* **Cosmology K4 (20 Dec):** the fluid–gravity coupling converges at second order with the present face
   interpolation of the metric; adopt (−1, 7, 7, −1)/12 (measured 4.13 on the processor; CPU + GPU kernel, GF31–GF33,
   the D33 runs again) or ship 0.11 with second order for that coupling, stated in the guide and release notes.
