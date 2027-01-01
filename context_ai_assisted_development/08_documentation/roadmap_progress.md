# Roadmap progress: from a research code to a general package

A living work log for the roadmap on numericalsolution.com (home page, "From a research code to
a general package"). Worked in a loop since 11 Dec 2026, at the user's request: take the next
open step, do it, check it, record it here, publish (plan PDF, website, commit, push, deploy),
continue. Any session resumes from the first unchecked step.

**Rules**
- Cubic grids must stay bit-for-bit unchanged; the regression gate is the full test suite.
- Publishing a new crates.io version is outward-facing: ask the user first.
- Sub-steps are committed and pushed as they finish; the plan PDF and website are updated when a
  roadmap item (or a user-visible part of one) is done, not for internal sub-steps.
- Claims on the website only after a check; mark provisional results as provisional.

## 1. Standard benchmarks ("Apples with Apples") — in progress

Specification: Alcubierre et al., *Toward standard testbeds for numerical relativity*,
CQG 21, 589 (2004), arXiv:gr-qc/0305023; follow-up Babiuc et al., CQG 25, 125012 (2008),
arXiv:0709.3559. Common setup: periodic channel x ∈ [−0.5, 0.5], 50ρ cell-centred points
(dx = 1/(50ρ)), ρ = 1, 2, 4, 3 points in each trivial direction, T = 1000 crossing times.

- [x] 1a. Rectangular grids (nx, ny, nz) in `Z4cGrid` for periodic boxes; cube-only code refuses others. Cubic results
      bit-for-bit unchanged. *Done 11 Dec: `Z4cGrid::new_box`, `dims()`, `periodic_constraints()` (H, M in L∞ and RMS
      over the whole box, 4th order on warped flat space: 3.85/3.92). A channel (nx×3×3) and a line (nx×1×1) equal the
      cube's line bit for bit, so the runner uses nx×1×1. Gate: 162 tests pass.
- [x] 1b. Benchmark runner. *Done 11 Dec: `numerical_relativity::testbeds` and `nr-run testbed TEST
      [--rho 1,2,4] [--t-end 1000] [--every 10] [--ko σ] [--kappa1 κ] [--gauge specified|puncture]`:
      robust stability, linear wave, gauge wave A = 0.01 / 0.1, as specified (exact data checked;
      4th-order convergence on short runs, the linear wave down to round-off). `--gauge puncture`
      reproduces the Cao & Hilditch (PRD 85, 124032, 2012) Z4c setup (1+log, Gamma driver η = 2;
      our driver has ¾ where theirs has 1/α²). Not run, because not yet possible as specified:
      shifted gauge wave (needs a harmonic shift), Gowdy (expanding needs a prescribed lapse).
      First trial: gauge wave A = 0.1, specified gauge, crashes at t ≈ 30 (σ = 0) / 60–70
      (σ = 0.1) at every ρ, i.e. a continuum growing mode, as Cao & Hilditch report for the
      harmonic lapse; A = 0.01 runs cleanly to t = 200.*
- [x] 1b+. Harmonic shift (`Z4cParams::harmonic_shift`, `Shift::Harmonic`, CPU and GPU via evolve_shift = 2 in the
      kernel flags) and the shifted gauge wave testbed (Babiuc et al. 2008 form; exact data derived: α = 1/√(2−H), β^x
      = (H−1)/(2−H), γ_xx = 2−H, K_xx = −πA cos φ/√(2−H)); 4th order (3.99) on short runs. GPU bit-equality of the new
      branch still to test on iconia.
- [x] 1b++. Gowdy waves (both directions): Bessel J₀/J₁ (Miller recurrence + Hankel), exact data with
      K derived (−∂_tγ/2α; time reversal for the collapsing run), prescribed exact lapse via a runner RK4 hook
      (expanding), harmonic slicing from lapse 1 (collapsing). c = 0.0021195119214608 vs the paper's
      0.0021195119214617 (checks λ). Short runs 4th order (3.95, 3.99). All tests of the 2004 spec now run.
- [x] 1c. Run all at ρ = 1, 2, 4 to T = 1000 (CPU; 1D channels are cheap); convergence factors.
      *Matrix of 36 done 11 Dec (summary: benchmarks/results/testbeds/summary.md). Robust stability and linear wave
      pass everywhere; gauge waves converge at 4th order (16.0) until they fail; specified-gauge crash times do not
      depend on ρ (A = 0.01: 450/400/500; A = 0.1: 20/30/20); puncture gauge A = 0.01 passes; puncture gauge
      A = 0.1 diverges, worse at higher ρ (H∞ 0.007/0.11/0.73): numerical, open. Shifted gauge wave and Gowdy
      runs follow.*
- [x] 1f. Open problem: puncture-gauge gauge wave A = 0.1 diverges, worse at higher ρ. Plan: short scans at
      ρ = 1, 2 varying dissipation (0.02 → 0.1), κ1 (0.02 → 0), and a Gamma-driver coefficient option (¾ vs
      1, as Cao & Hilditch: their μ_S α² Γ̃ with μ_S = 1/α²); look for the high-frequency signature (grid-scale growth) in the profiles.
      *Related (11 Dec): the expanding Gowdy run shows the same pattern: the relative error grows exponentially
      and earlier at ρ = 2 than at ρ = 1 (crash t ≈ 10 at ρ = 4; Daverio et al. report ≈ 30 for all schemes);
      dissipation 0.1 changes almost nothing. The shifted gauge wave A = 0.1 crashes at t = 50 (as published:
      only damped CCZ4 survives). Investigate both together: profiles at the onset, grid-scale vs long-wave.*
      *First scan results (11 Dec, puncture gauge, A = 0.1): the lapse collapses uniformly to ≈ 0 by t ≈ 300 (ρ = 1),
      earlier at ρ = 2, with σ = 0.02 or 0.1 alike (more dissipation only delays it). The failure is a slicing
      collapse (1+log: ∂_tα = −2αK̂ under a growing mean K); the constraint growth follows. Checked 11 Dec: Cao & Hilditch use the same lapse (−2αK̂ + advection, no K₀) and the driver coefficient 1
      (their μ_S α² with μ_S = 1/α²; I had first implemented Γ̃/α², a misreading, corrected before those runs started).
      Next: the coefficient-1 runs (`--gauge puncture-ch`).
      *Coefficient-1 results (11 Dec): no cure. The lapse still collapses uniformly, later at ρ = 1 (σ = 0.02:
      α ≈ 0.77 at t = 300, ≈ 0 by 600; σ = 0.1: α overshoots to 1.6 at t = 300, 0.07 at 600), by t = 300 at ρ = 2.
      Remaining difference from Cao & Hilditch: they ran without constraint damping (we used κ₁ = 0.02).
      Queued: κ₁ = 0 (`run_nodamp.sh`).*
      *κ₁ = 0 result (11 Dec): no cure either; the lapse collapses by t = 300 (σ = 0.02 and 0.1). With Cao & Hilditch's
      exact gauge and damping the failure remains, so the remaining suspect is dissipation strength (Daverio et al.
      use σ = 1, which made CCZ4 pass in the specified gauge): queued with σ = 1, Z4c and CCZ4.*
      *σ = 1 result (11 Dec): the constraint blow-up is gone (H∞ ≈ 4–6e-4 to t = 1000, Z4c and CCZ4; with σ = 0.02 it
      grew to 0.007/0.11/0.73), but the lapse still collapses uniformly (α → 0 by t ≈ 500–1000) with the constraints
      small: a slicing effect of 1+log on this spacetime, not a failure of the evolution. Cao & Hilditch report "no
      blow-up", which matches; whether their lapse collapses too needs their figures. The error measure (against the
      harmonic-gauge solution) does not apply in the puncture gauge. Also: damped Z4c with σ = 1 in the SPECIFIED
      gauge reaches t = 1000 at ρ = 2 with α in [0.97, 1.08], error 0.10 (Daverio et al.: Z4c-d crashes).**
- [x] 1d. Compare with the published results (qualitatively where only plots exist; cite the figure).
      *Done on the Verification page: agreement except the puncture-gauge A = 0.1 gauge wave (open problem).*
      References gathered (11 Dec):
      * Cao & Hilditch, PRD 85, 124032 (2012), arXiv:1111.2177. Z4c vs BSSNOK, 2nd-order FD, σ = 0.02,
        κ1 = 0.02, λ = 0.5 (unshifted). Robust stability and linear wave with the puncture gauge:
        no rapid growth; Z4c constraints fall (Fig. 2). Linear wave error ≈ 2e-9 at t = 1000, ρ = 4
        (Fig. 4). Gauge wave A = 0.01 and 0.1: with a harmonic lapse it blows up (Z4c later than BSSNOK;
        no crash time given); with the puncture gauge Z4c runs 1000 crossing times (Figs. 7–8).
      * Daverio, Dirian & Mitsou, arXiv:1810.12346 (2018). BSSN, CCZ4, Z4c (damped κ = 1 and undamped),
        5-point FD, RK4 (like ours). Gauge wave A = 0.1, harmonic slicing, zero shift, C = 0.25,
        σ = 1: only damped CCZ4 reaches T = 1000; Z4c (damped and undamped) crashes earlier, later than
        BSSN; no crash times given (Figs. 14–17). Robust stability only to T = 10. Gowdy expanding
        crashes at T ≈ 30 for every scheme; contracting reaches T = 1000.
- [x] 1e. Guide chapter "Standard benchmarks", website roadmap pill, plan PDF, release notes.

- [x] 1g. CCZ4 (and Z4cc) as an option next to Z4c (user request 11 Dec): the only scheme that passes the
      specified-gauge gauge wave in Daverio et al. 2018. Design: `02_design/ccz4_option.md`.
      *Implemented 11 Dec (CPU): `Scheme` {Z4c (default), Ccz4, Z4cc} in `Z4cParams`; `z4_sc_rhs` from the paper's
      (s, c) system written independently (own R̂_ij); damping as Alic et al. (the paper's Θ equation has −κΘ, the
      other terms match κ = κ₁). Cross-check: where Θ = 0 and Γ̂ = Γ̃, CCZ4 and Z4cc equal Z4c to 3.5e-17 for two
      gauge/damping settings; away from it they differ. Vacuum only; GPU refuses non-Z4c. Run file: [gauge]
      scheme; nr-run testbed --scheme. Next: the A = 0.1 gauge wave, damped CCZ4 (κ₁ = 1), to t = 1000.*
      *First results (11 Dec): damped CCZ4 (κ₁ = 1, σ = 0.02), A = 0.1: crashes at t = 120 (ρ = 1) and 310 (ρ = 2),
      against 20–30 for Z4c; error growth 0.13 and 0.10 per crossing (Z4c 0.3–0.4). Not yet the 1000 of Daverio
      et al. Next: test the constraint terms the cross-check cannot reach (linearised damping of Θ and Z about flat
      space against the analytic rates), then their damping convention, dissipation and integrator.
      Gauge-wave growth-rate scan (Z4c, A = 0.1, κ₁ = 0): with σ = 0.02 the rate converges (0.43, 0.37, 0.32 for
      ρ = 1, 2, 4): a continuum mode; with σ = 0 it rises with resolution (0.44, 0.45, 0.75, 2.5): a numerical
      instability on top, suppressed by dissipation at moderate resolution.*
      *Decisive (11 Dec): with Daverio et al.'s dissipation σ = 1 (their normalisation equals ours; we had used
      0.02), damped CCZ4 (κ₁ = 1) runs the A = 0.1 gauge wave to t = 1000 at ρ = 1 and 2 (error 1.9 → 0.17,
      α within [0.96, 1.06]), as in the paper. Damped Z4c with σ = 1 also reaches t = 1000 at ρ = 1 but its lapse
      drifts to [1.29, 1.41]. A test now pins the damping terms to the exact damped-Z4 rates (Gundlach et al.).
      Not done: the paper also imposes tr Ã = 0 after every sub-step. Queued: 1f (puncture gauge) with σ = 1.
      GPU done 11 Dec: line-by-line CUDA port, scheme carried in the flag word; GP3 on the RTX 4090 (Windows 11):
      CCZ4 (damped) and Z4cc (harmonic lapse and shift) 0 values differ from the CPU. Remaining: matter terms
      (CCZ4 is vacuum-only on CPU and GPU).*

## 2. Black holes — planned
- [x] 2a. Puncture initial data. *Done 11 Dec (while the step-1 matrix ran), `numerical_relativity::punctures`:
      Brill–Lindquist (`brill_lindquist`; H at 4.19 away from the punctures, M = 0; flat ADM integral
      = ψ(R)³ m to 6e-7) and Bowen–York by the puncture method (`BowenYorkData::solve`, fixed-point
      iteration of the 4th-order Poisson solver, 8 iterations for S = 0.2): H at 4.04, M at 4.03 in the
      shell 2 < r ≤ 5, Komar J = S to 5 digits. Pre-collapsed lapse, `staggered` positions.*
- [~] 2b. Moving-puncture gauge: advective 1+log and Gamma driver; χ floor; tests.
      *The gauge was already in z4c_rhs (advection on every evolved field, ¾Γ̃ − ηβ). Added 11 Dec:
      `z4c::CHI_FLOOR` = 1e-6 in z4c_rhs and z4c.cu (a no-op above it, so existing runs are
      unchanged), `Z4cGrid::constraints_in_shell`, example `schwarzschild_puncture`. Smoke run
      h = 0.3M stable to t = 5M. Still to do: GPU tests (GP suite on iconia, when the card is free)
      and the 2c runs.*
- [~] 2c. Single Schwarzschild puncture: stable to t ≫ M, trumpet slice, convergent constraints.
      *Run 1 (11 Dec, 3 levels of 49³, h = 0.5 … 0.125 = M/8, outer ±12M): stable to t = 40M; horizon
      coordinate radius settles at ≈ 1.22 (trumpet); M_irr 0.9991 → 0.9901 at t = 40 (1% loss at M/8).
      Its constraint shell (1.2 < r ≤ 2.4) touched the horizon, so constraints are re-measured in
      1.6 < r ≤ 3.0: run 2 (4 levels of 57³, finest M/16) running, then run 1 again with that shell
      (queued). Outputs: benchmarks/results/black_holes/.*
      *Interim (11 Dec): M_irr error until t = 14: 6.7e-4 (M/8) vs 6e-5 (M/16), factor ≈ 11 (near 4th order);
      horizon radius 1.192 in both. After t ≈ 16 both lose mass faster at the same time: likely the outer
      boundary (gauge pulse at √2, box ±12–14: back at the centre after ≈ 17). Test: a larger outer box (queue
      after the coarse rerun). The first waiter for the rerun never fired (pgrep self-match); replaced 13:20.*
- [x] 2d. Apparent-horizon finder (fast flow or spectral); mass of Schwarzschild to < 1e-3.
      *Done 11 Dec: `numerical_relativity::horizon::find_horizon` (star-shaped surface in real Y_lm,
      simplified fast flow, stops when the projection of Θ on the harmonics vanishes; the remainder
      max|Θ| is reported as the accuracy). Schwarzschild m = 1: M_irr 0.999488 → 0.999967 (h = 0.1 → 0.05,
      4th order), radius 0.4998 vs 0.5. Θ checked against the exact isotropic profile. Round-off floor
      of the resolved residual ≈ 2e-8 (finite differences of the surface).*
- [x] 2e. Head-on Brill–Lindquist collision: merger, common horizon, waveform vs published.
      *Done 12 Dec (rerun with the horizon fixes, n = 65, 4 levels, separation 2, to t = 60, via nr-farm on the GPU
      machine's CPU): common horizon found from t = 6.0 (M_irr 0.956, 0.982 at t = 7, 0.998 at t = 10), individual
      horizons until t ≈ 10 (M_irr 0.562–0.566, punctures from z = 1.03 to 0.19); final M_irr 0.9987 at t ≈ 15–20 against
      1 − E_rad = 0.9991; E_rad = 9.08e-4 M at R = 10 (within the published range, Anninos et al. 1995); Ψ₄₂₀ peak at
      t = 20. Known limitation: after t ≈ 20 M_irr drifts down (0.9937 at t = 60), as in the single-hole runs (outer
      boundary suspected; larger-box test open).*
      *First run 11 Dec (n = 65, 4 levels, h = 0.5 … 0.0625, separation 2, to t = 60; on the GPU machine's CPU under
      Windows, 3.5 h): stable to the end; individual horizons lost near t = 6; |ψ₄₂₀|·R peaks at t = 20 (retarded
      t ≈ 10); E_rad = 9.1e-4 M at R = 10 (not extrapolated, one resolution), within the published range for
      equal-mass head-on collisions from rest (Anninos et al. 1995: typically below 0.002 M, Misner data).
      Horizon finder: the common horizon is not found. Diagnosis: (1) the example searched only on the finest level
      (fixed: the finest level holding the surface) and around the initial puncture positions (fixed: tracking
      along −β); (2) the finder's flow is unstable for l ≳ 3 with its defaults (per-mode factor
      1 − ε(l(l+1) − 2)/(1 + l(l+1)/L) → 1 − εL; ε = 0.5, L = 6 gives −2): harmless for near-spherical horizons,
      fatal for the elongated common one; reproduced on static Brill–Lindquist data (separation 1.2). Next: a
      stable flow (εL < 2), then rerun.*
      *Correction (11 Dec, later): the common horizon does NOT exist at separations 0.8–1.2 in our units: the critical
      separation 1.532 of the literature is in units of one hole's mass, i.e. 0.766 for our total mass 1 (an
      independent axisymmetric solver from the exact ψ finds common horizons up to 0.76 and none from 0.77). So the
      static failures above were correct. The finder is validated on a real common horizon: separation 0.5, pole
      radius 0.57637 vs 0.5764, equator 0.44512 vs 0.4452 (independent solver), M_irr 0.998. Added: a Newton
      fallback (finite-difference Jacobian on the shape coefficients) when the flow does not converge. Remaining
      weakness: near-critical, deeply waisted common horizons (separation 0.7–0.76) are found by neither flow nor
      Newton on the grid. Next: rerun the head-on with the example's fixes and see when the common horizon is found.*
      *Prepared 11 Dec: `examples/head_on` (BL 0.5 + 0.5 on nested levels, individual and common horizons,
      |ψ₄₂₀| and radiated energy from Psi4Flux on the coarsest level). Review B8 fixed first:
      `spin_weighted_ylm` now the Goldberg sum, all five ₋₂Y₂m checked against closed forms (the old
      form had the wrong sign for odd m). Runs when the CPU (or the GPU) is free.*
- [x] 2f. Moving boxes that follow the punctures (needed for orbits); puncture tracking from β.
      *Done 11 Dec: levels carry origin offsets (grids keep local coordinates, so nothing else changes);
      `shift_level` moves a level by whole parent cells (overlap copied, new region prolongated, exact for
      cubics), `follow` moves a level and its finer ones toward a point keeping them nested, `track`
      advances a puncture along −β. Concentric results unchanged (1.59e-4 → 6.52e-6 again); a fine box moved
      by 0.5 mid-run agrees with a uniform fine grid, 6.9e-4 → 1.1e-5 (order 5.9).*
- [x] 2i. Several independently moving box chains (one per black hole, merged into one when they overlap), on the
      processor and the GPU: the refinement a binary needs.
      *Core done 13 Dec: `refinement_tree::RefinedTree`, a tree of boxes (several per level, each with one parent),
      Berger–Oliger RK4 as `Refined` (a one-box-per-level tree equals it bit for bit, test), `puncture_layout`
      (trunk + one chain per puncture), `follow` (each box toward the punctures it contains), merging of
      overlapping boxes into a covering cube (values kept where covered, children re-parented). Next: runner and
      run-file keys, checkpoints, the GPU version, a convergence test against a uniform grid.*
      *Runner, run files and GPU done 13 Dec: the runner works on the tree (one box per level is the old chain, bit
      for bit; `[grid] chains_from`, `chain_points`: one box per puncture below); checkpoint format 04 with the
      box layout (02/03 still read); `GpuRefinedTree` (gpu/src/refine_tree.rs) is nr-run's GPU stepper. GR4: two
      chains followed and merged on the GPU, 0 values differ over 48 steps; GR1–GR3 still bit for bit. Fixed on the
      way: restriction of a box no wider than its margins crashed the GPU launch (the processor restricts nothing
      there). Convergence: a pulse through two fine boxes against a uniform fine grid, 9.2e-5 → 9.8e-6 (order
      3.2). Guide: run-file keys and black-holes chapter. Done 13 Dec.*
- [x] 2j. Waveforms: all Ψ₄ (l, m) modes, extraction at several radii and extrapolation to infinity, the strain h from
      Ψ₄ (fixed-frequency integration); comparison with a catalogue waveform.
      *Code done 13 Dec: `waveforms` (modes, areal radius, tortoise r*, extrapolation in retarded time by least
      squares in 1/R, strain by FFI, E and J_z from modes; tests), `waves` observer (radii, l_max; each sphere on
      the finest level holding it), `nr-run waves FILE.h5 --mass M`. Head-on (benchmarks/results/black_holes/
      head_on_waves.md): symmetry exact, but E_rad falls with radius (1.07 → 0.74 ·10⁻³ from r = 10 to 18):
      numerical loss on the coarse outer levels; extraction resolution study next.*
      *Done 13 Dec: the fall is the finite-radius effect (radii 10–30 lie on a 1/R line; dissipation 5× lower
      changes nothing); extrapolated E_rad 5.86/5.58·10⁻⁴ (order 1/2) against 5.56·10⁻⁴ in Sperhake et al. 2011
      from a larger separation. The comparison with a catalogue waveform moves to the binary (2g).*
- [x] 2k. *Done 13 Dec for 0.6 (balance from the R1 series: mass 0.1%, angular momentum 2.8% over; see 2g).* Horizon diagnostics: spin (quasi-local angular momentum with an approximate Killing vector), the horizon's
      mass and spin multipoles, the final black hole's mass and spin against the radiated energy and momentum.
      *Spin done 13 Dec: `horizon::horizon_spin` (J with the coordinate rotation vectors about the horizon's centre,
      Christodoulou mass, χ), horizon observer columns J_x, J_y, J_z, M_H, chi. Bowen–York S = 0.2: J_z = 0.2000285
      → 0.2000025 (49 → 97 points). Spinning black hole on the GPU (benchmarks/runs/black_holes/spinning_bh.toml,
      223 s): J_z = 0.2000 ± 0.0002 to t = 30 while the coordinate radius grows 0.50 → 1.25; χ = 0.194. Left: an
      approximate Killing vector (for distorted horizons), multipoles, the balance against the radiation (with 2g).*
      *AKV and multipoles done 13 Dec: `horizon::horizon_akv` (Cook–Whiting eigenproblem in real Y_lm, l = 1..l_max; the
      surface's 2D curvature by the Gauss equation from interpolated γ, ∂γ, 3-Ricci and the analytic embedding, no
      differences of interpolated data; nearly degenerate l = 1 modes combined along J), mass and spin multipoles of
      Ashtekar et al. 2004; observer columns J_akv, lambda_akv, M_2..M_4, J_2..J_4. Schwarzschild: λ ≤ 7e-5, ∮R dA =
      8π to 2e-5, M_4 1.8e-2 → 1.1e-3 (4th order). Bowen–York S = 0.2: J_akv = 0.2000025 (= coordinate J_z).
      Kerr–Schild a = 0.6 on the grid: J = 0.6000004, M_2 −0.3151008 (exact horizon value −0.3150998; the field
      multipole −Ma² = −0.36 is a different quantity), J_3 −0.132313 (−0.132306), orders 2.2–4.1; in sheared coordinates
      the coordinate J tips (J_x = −0.09) while J_akv = 0.600004. Left: the balance against the radiation (with 2g).*
- [x] 2l. *Done 13 Dec, merged into main (branch feat/spectral-id-2l) (TwoPunctures method, exponential convergence to 1e-12; R1 M_ADM 0.99570
      against 0.996 in the paper); merged after the 0.6 release.* Spectral-accuracy initial data for black-hole binaries (punctures with momenta and spins, solved to round-off,
      independent of the evolution grid).
- [x] 2l. Spectral-accuracy initial data for black-hole binaries (punctures with momenta and spins, solved to round-off,
      independent of the evolution grid). *Done 13 Dec on branch (for 0.7), `numerical_relativity::two_punctures`:
      Ansorg–Brügmann–Tichy coordinates (A = tanh(X/2), B = tan(R/2 − π/4), x + iρ = b cosh(X + iR); map and
      operator derived and tested, W Δ against an analytic Laplacian converging exponentially), Chebyshev–Gauss in
      A (u = (A − 1)U) and B, Fourier in φ; Newton (3 steps) with BiCGStab (2–3 iterations) preconditioned by a
      blocked LU per Fourier mode. R1 (m 0.483 at ±3.257, P ±0.133): max |u − u_48| at 7 points 5.1e-4, 3.5e-6,
      1.4e-7, 3.5e-9, 8.6e-11 at n = 8, 16, 24, 32, 40 (48 vs 52: 1e-12); M_ADM = 0.9957033068 (the 1/r
      coefficient's spread over directions 1e-14; the volume integral (1/2π)∫⅛ÂÂψ⁻⁷ d³x gives the same to 1e-12),
      puncture masses 0.505085 (Brügmann et al. 2008: 0.996, 0.505).
      Spin 0.2: 1.9e-7, 1.2e-9, 1.4e-11 at n = 12, 20, 28. Against the finite-difference solver (binary with spins
      and momenta, half width 8): 2.3e-3 (n = 33) → 3.8e-4 (n = 65), its own error. BL limit u = 0 exactly. Run
      files: `solver = "spectral"` with `n_a`, `n_b`, `n_phi` (default 40, 40, 16, at most 64; about 2 s); default
      stays finite-difference, and its checkpoint identity is unchanged.*
- [~] 2m. Cauchy-characteristic extraction: waveforms at future null infinity instead of finite radii.
      *19 Dec 2026, branch feat/cce (0.12, D29): `numerical_relativity::cce`: observer `cce_worldtube`, `roemer cce`,
      the regularity-preserving formulation of Moxon, Scheel & Teukolsky 2020 as in SpECTRE (partially flat gauge,
      spin-weighted harmonics, Gauss–Lobatto radius, RK4). Barkett et al. 2019 Sec. VI reproduced (Teukolsky wave and
      linearized Bondi–Sachs: errors ∝ α² as their Figs. 3–4; rotating Schwarzschild ~1e-8 falling at 4th order in
      du); the Teukolsky wave through Z4c and CCE within 2.2 % (h = 0.25) and 0.20 % (h = 0.125), orders 3.5/3.9.
      Open: the gate run (R1 with two worldtubes, r = 30 and 50, against SXS:BBH_ExtCCE:0001).*
- [ ] 2n. Black-hole excision: the interior removed from the grid behind the apparent horizon, an alternative to
      punctures (needed with formulations that do not tolerate the puncture).
      *19 Dec, branch feat/gh-excision (0.11, with 7b): module `gh::excision`: a sphere inside the horizon not evolved,
      fourth-order one-sided/biased stencils at its surface, the excised shell refilled by extrapolation, the sphere
      following the horizon finder (`[excision] from_horizon`) and the boxes following the hole; GPU bit for bit.
      Open: merging boxes (binaries), excision with Z4c.
      19 Dec: stable at fine spacing for a hole at rest with the shift term (`[evolution.gh] shift_term`; Calabrese 2004): to 100M
      at h = 0.1M and 0.05M, where without it the run at 0.1M failed at 8–14M. Open: at spin 0.7 a slow drift of the constraint to 300M.*
- [ ] 2n-b. **Moving excision — a numerical-methods study, not a coding task** (the Author, 19 Dec 2026): develop the
      numerical method for excising moving black holes, stable and accurate through a binary's merger, for generalized
      harmonic (and sGB). 0.11 ships excision for holes at rest and slowly moving ones only (simple excision of
      Alcubierre & Brügmann 2001, first to second order for a moving hole). Steps, as for a study:
      (1) literature: what is known to work and why (Pretorius 2005; Szilágyi et al.; the SpEC/SpECTRE excision
      control systems; East & Ripley 2021's buffers and extrapolation; others to find);
      (2) analysis: the characteristic structure at a moving, jagged Cartesian excision surface (which speeds leave the
      evolved region where; the 0.11 work found one-sided stencils need both axis speeds outgoing, true only for
      r < 2M/3 at the corners), and stability (energy estimates or von Neumann analysis of the boundary closure);
      (3) model problems first: 1D and 2D wave equations with a moving excised region, where stability and order can be
      shown cleanly, before 3D;
      (4) only then the implementation, its convergence tests (D30) and a published comparison (D33).
      Predictions and decision rules written down before the tests, as in the studies. Version: after 0.12 (alongside
      1.0's work); the Author decides when it starts.
      *19 Dec 2026, 15:18 (the Author): starts now, plain GR first, the Cartesian route with comoving spherical shells as
      fallback. Plan: `studies/moving-excision/docs/plan.md` (criteria C1–C3, stages 0–4 with gates; stages 0–2 on a processor).*
- [ ] 2o. Cauchy-characteristic matching: two-way coupling of the interior evolution to a characteristic evolution
      out to null infinity.
- [x] 2g. *Done 13 Dec for 0.6: the R1 series at three resolutions (studies/orbiting-binary/results/README.md; Study 3):
      M_H/M 0.9515 vs 0.9516 SXS, χ 0.6875 vs 0.6864, converging; merger time offset → 2g-b.* Equal-mass binary from Bowen–York data (quasi-circular momenta): a few orbits, merger,
      ringdown; Ψ₄ (2,2) mode compared with a published waveform (needs 3b for affordable runs).
      *First binary 13 Dec (studies/orbiting-binary/results/binary_p13808.md, renamed from binary_r1): Bowen–York data meant as R1, chains of boxes, GPU,
      1 h 55 min: ~1.5 orbits, common horizon at t = 150, remnant χ = 0.6875 (reference 0.6865), M_H = 0.9649
      (0.9516), E_rad 3.44% extrapolated; balance M_H + E_rad = 0.999. Left: waveform against a catalogue, a
      resolution series, the individual horizons one level coarser.*
      *13 Dec: R1 checked against Brügmann et al. 2008 Sec. VI.A: m = 0.483, ±3.257, p = 0.133 (M_i = 0.505,
      E_ADM = 0.996, ~1.8 orbits, merger ≈ 160 M); the first run had m = 0.4824, p = 0.13808 (4% more momentum), so it is
      renamed binary_p13808. The series on the 4090 restarted with the true R1: binary_r1 (coarse), binary_r1m, binary_r1f
      (spacings /1.2, /1.5); the aborted runs with the old values are kept on iconia as *_p13808_aborted.*
- [x] 2g-b. *Done 17 Dec: there is no delay. The paper's t_max = 203.9 M ("extracted at 40M" in its text) was measured at
      r = 30 (its Fig. 7 file is tMaxRad_BAMchi2_r30, at 201.05 M; the text's numbers are the same times in units of
      E_ADM, ×1.010/0.996). At r = 30 ours are 200.7, 200.3, 200.7, 200.6 M (coarse, 1.2×, 1.5×, wide; Z4c) and 199.6
      (BSSN 1.5×): agreement to 0.4 M; the orbits agree with the paper's Fig. 15 to −0.5…−0.7 M. Independent review by
      an independent AI review (reviews/review_study3_2026-12-17.md), points 1 and 3 checked in the main session;
      studies/orbiting-binary/results/README.md, "The merger time against the paper: closed". The tests below changed
      only our side and so could not find it; BSSN stays as an independent confirmation. D13's condition ("passive
      until 2g-b is resolved") is met; the owner decides about the announcement.*
      The merger time of R1 against Brügmann et al. 2008: after the initial-data fix the Ψ₄ (2,2) peak at r = 40
      comes at t = 214.0 (coarse) and 213.3 (/1.2) against 203.9 ± 0.2 in the paper; final spin, mass and E_rad agree
      to 0.1–1.5%. Check gauge, dissipation, extraction and the definition of the merger time; the wide-box run to
      t = 300 (box-size independence after the fix, full ringdown). Defaults: t_end ≥ 300 for binaries; box sizes that
      hold the growing horizons, in the guide.
      *13 Dec, night: binary_r1_wide (chain_points 69 on every chain level) stopped at t = 65: a level-6 box would leave
      its level-5 parent while following (chain_points is the same on every chain level, so wider fine boxes need the
      parent chain wider still). Redo with chains_from one level later or a per-level chain size.*
      *14 Dec (for 0.8.1, user decision): BSSN as a fourth scheme on branch worktree-agent-af515f34b81581f47,
      `[gauge] scheme = "bssn"`: the paper's BAMχ system (Sec. II.B–C; Θ ≡ 0, no damping, Γ̃ⁱ_d where Γ̃ⁱ is
      undifferentiated), the same 22 fields; differs from Z4c only in Θ, the damping terms and one Ricci term (unit
      test); ADM identity test; GPU kernels bit for bit (GP19, GR10, to run on the 4090); existing runs unchanged bit
      for bit. Testbeds: short runs 4th order; gauge waves fail early (known for BSSN); robust stability grows
      linearly from the noise's algebraic-constraint violation (gone when det γ̃ = 1, tr Ã = 0 are imposed on the
      noise). Single puncture to t = 80: stable, M_irr 1.0017, H_rms 10× Z4c's and creeping up linearly. Next:
      `binary_r1_bssn.toml` (η = 2) on the 4090; the algebraic constraints are not imposed (the paper does).*
- [x] 2g-c. The R1 waveform against the catalogue (user decision 14 Dec, for 0.7): the (2,2) strain against
      SXS:BBH:1132 (peak amplitude and time, frequencies, mismatch; `benchmarks/tools/compare_catalogue.py`), with a
      convergence plot over the three resolutions, published on the study page.
      *Done 14 Dec: Ψ₄ (2,2) mismatch with SXS:BBH:1132 3.5e-3, 1.7e-3, 8.5e-4 (coarse, 1.2×, 1.5×), halving with each
      refinement; peak amplitude 0.5%, ringdown ω 0.1%; phase within 0.1 rad over the last 100 M. Strain mismatch ~2%,
      limited by the short record. Figures and table on the Study 3 results page; studies/orbiting-binary/results/README.md.*
- [x] 2h. Guide chapter "Black holes", nr-run run-file support, website, plan PDF. *Closed 12 Dec: chapter "Black holes and
      mesh refinement"; run files with `kind = "punctures"` and the observers horizon, track, psi4; website. Boxes that
      follow the punctures in run files belong to 2g/3c.*

## 3. Mesh refinement — planned
- [x] 3a. Fixed box-in-box refinement (Berger–Oliger, time interpolation for RK sub-steps, 5th-order prolongation).
      *Done 11 Dec (CPU): `numerical_relativity::refinement` (`Refined`, `nested_cubes`): concentric levels,
      spacing halved per level, n ≡ 1 (mod 4); Berger–Oliger RK4, child band refilled at every stage from
      the parent (4th-order Lagrange in space, quadratic in time); restriction by injection away from the
      interface. `Z4cGrid::set_prescribed_boundary`. Tests: prolongation exact for cubics; a lapse pulse
      crossing the interface agrees with a uniform fine grid, difference 1.6e-4 → 6.5e-6 (order 4.6).
      Prolongation is 4th-order Lagrange, not the planned 5th; fine so far.*
- [x] 3b. *Done 12 Dec for 0.5 (GpuRefined, bit for bit, 40–50×; out-of-core for refined levels not done: levels in GPU memory).* GPU and out-of-core for refined grids: prolongation/restriction kernels, levels resident on
      the card; bit-for-bit equal to the CPU refinement (as for the uniform grid).
- [x] 3c. *Done (format 2 since 0.2; boxes that follow punctures added 12 Dec for 0.5).* Refinement in nr-run run files; Ψ₄ extraction on a coarse level.
- [x] 3d. Adaptive refinement: regrid by a truncation-error or curvature criterion, box clustering.
      *Done 14 Dec for 0.8, with 7f; merged 14 Dec (GR7, GR8 and the GPU suite 24/24 passed on the RTX 4090; GR7: 16
      regrids, 0 values differ; GR8 run file bit for bit): `RefinedTree::regrid`
      (`refinement_tree::adaptive`). Indicator: undivided centred first or second differences of χ or α on level
      l − 1 (h|∂u|, h²|∂²u|; one threshold nests the levels; a Richardson estimate would cost an extra step per level).
      Clustering: Berger–Rigoutsos (holes, inflections, bisection), buffer, cubes centred on parent points (boxes stay
      cubes), min/max size, max boxes per level, overlaps merged; levels built finest first and widened for nesting
      (4 parent cells), clipped into the fixed levels; new boxes copy old values where covered, else 4th-order
      Lagrange from the parent; a regrid that changes nothing touches nothing. Run files: `[grid] adaptive = true`,
      `regrid_every`, `criterion`, `threshold`, `regrid_from`, `buffer`, `min_box`, `max_box`, `max_boxes`,
      `efficiency`, `puncture_points` (with `chains_from` the chains are the initial layout). GPU: regrid through the
      processor (download, regrid, upload if changed; stepping on the GPU), GR7 (tree, 32 steps, regrids every 2) and
      GR8 (run file), passed on the 4090; `upload_from` now also rebuilds a box whose parent changed size.
      Tests: clustering; user tags → nested, aligned boxes, old values kept bit for bit; a moving exact solution (flat
      metric in distorted coordinates carried by a constant shift): adaptive error 2.86e-3 → 2.55e-4 (order 3.49) with
      9261 fine points, fixed box over the whole path 2.82e-3 → 2.42e-4 (order 3.54) with 24389; Brill–Lindquist
      binary: one finest box per hole at d = 3, 2, merged at d = 0.4; adaptive binary run file, stop/resume bit for
      bit across two layout-changing regrids. Open: regrid on the device; non-cubic boxes; per-level regrid cadence.*
- [ ] 3d-b. Adaptive refinement with fluids, later with magnetic fields (the Author, 20 Dec 2026: **on the roadmap, no
      special priority, no version**). `[grid.adaptive]` works for vacuum and scalar fields only. Needed: the fluid's cells
      rebuilt conservatively when boxes change (refluxing kept exact), tags on density and shear, the staggered vector
      potential prolonged so that div B stays zero, processor = GPU, out-of-core, resume. Use: cheaper fine runs of merging
      stars (a guess: 2-3 times fewer points before the merger) and extra levels in the shear layer where they touch.

## 3x. AMD GPUs (HIP) — in progress (user decision 11 Dec: added next to CUDA, not replacing it)
- [x] 3x-a. Device layer in the GPU crate (allocate, copy, compile, launch, synchronise); CUDA behind it,
      bit-for-bit unchanged (GP tests on iconia).
      *Verified 11 Dec on the RTX 4090 under Windows 11 (main branch, gpu/test_on_windows.ps1): 13 pass, every
      bit-for-bit comparison 0 values differ; GP8 image/Weyl tolerance cases as on Linux (pow in the linear code).*
- [x] 3x-b. HIP implementation: runtime + hipRTC loaded at run time (the crate still builds without ROCm);
      the same `.cu` kernels (no warp intrinsics, shared memory or atomics), `-ffp-contract=off` as fmad = false.
      *Written 11 Dec (`gpu/src/hip.rs`, `--features hip`; libloading for libamdhip64/libhiprtc): the subset of the
      CUDA API the crate uses, under the same names, so lib.rs is unchanged. All streams are one HIP stream
      (ordering trivially correct; the out-of-core overlap is given up for now); host copies complete before
      returning. Compiles; with NR_REQUIRE_GPU=1 a missing device is an error, not a skip. Not yet run on AMD.*
- [x] 3x-c. *Done 12 Dec (RX 9070 XT at the second site, via the VPN): first run 11/13 — the low-storage RK stage
      differed (a non-inlined device function overflowed AMD's default stack silently); inlined (0ee7ca9), then 13/13 bit
      for bit; Z4c rhs 22.2 ns per point. CUDA re-tested unchanged. Log: benchmarks/results/gpu_devices/rx9070xt_20261212.txt.*
      First AMD test: Radeon RX 9070 XT (gfx1201), Ubuntu 26.04, ROCm from the Ubuntu archive; a one-script
      test (`gpu/test_on_amd.sh`). Fallback if hipRTC fails: kernels compiled ahead of time with hipcc.
- [x] 3x-d. *Closed 12 Dec: rows tested from actual runs (RTX 4090 Linux/Windows, RTX 5090, A100, H100, RX 9070 XT).* Device table (`gpu/devices.json`, rendered on the Package page) updated from the run: done for the
      table itself 11 Dec; rows move to "tested" only from an actual run.

## 3w. Keep the GPU busy between runs (user request 11 Dec 2026)
Observed 11 Dec: each new production point first solves its initial data (CTT, 8 iterations on 339³ points) on the
processor, 30–60 min with the GPU idle, before 1.5–2 h of GPU evolution: a real loss over a 14-day series.
- [x] 3w-a. *Done 13 Dec: `nr-run run` with several plugin files prepares the next file's CTT data on a separate
      thread (rayon pool as large as the caller's) while the current one evolves on the GPU; one file ahead;
      `--prepare-ahead auto|always|never`; optional `StudyPlugin::{evolves_on_gpu, prepare, run_prepared}`.
      Resumed or finished runs get nothing prepared; a failed preparation fails that file at its turn. Test: three files, one thread, `always` vs `never`: identical bytes. Format-2 runs not overlapped (cheap puncture
      data).* Overlap (first): solve the next point's initial data on the processor while the GPU evolves the current
      one; a queue that prepares one point ahead (memory for one extra state). Results bit for bit as before.
- [x] 3w-b. *Done 14 Dec, merged 14 Dec (GP15–GP18 passed on the RTX 4090: 0 values differ; n = 129: 146 s → 8 s): the conjugate-gradient iterations of the CTT's Poisson solves (≈ 98% of its time, measured at n = 97) run on the GPU (`gpu/src/poisson.rs`, `poisson.cu`); set-up and finishing stay the processor's code. Dot products now summed in a fixed order on the processor too (`poisson::dot`, 65 536 strided partial sums added in order; the GPU downloads its partial sums and adds them with the same function), so GPU = processor bit for bit; CPU suite passes. Kernels checked on the processor: `poisson.cu` compiled as C++ with -ffp-contract=off, driven by the GPU host loop: n = 33, 49, 65 all values identical to the Rust solve (with contraction on: 86 645 of 117 649 differ). A run with `gpu = true` solves its CTT on the GPU (`NR_CTT_ON_CPU` forces the processor; falls back on failure); prepared-ahead data stay on the processor. Tests GP15–GP17 (gpu crate), GP18.* The initial-data solve on the GPU (CTT kernels), minutes instead of an hour; verified against the CPU solve as the evolution is. Both in the code on `main`; the running production series stays on its frozen code.

## 3z. Data-centre GPUs, rented (user request 11 Dec 2026)
Test the GPU backends on data-centre cards by renting cloud instances by the hour, instead of owning them.
*Plan decided by the user 12 Dec: RunPod for NVIDIA and AMD Instinct on Linux, Azure only for Windows, no AWS;
steps 0–4 in `02_design/cloud_gpu_tests.md`. `gpu/test_on_cuda.sh` added (checked on the GPU machine).*
- [x] 3z-a. *Done 12 Dec (RunPod, $3.99 for three cards): A100 SXM 80 GB and H100 SXM 80 GB pass all 13 GP tests bit for
      bit (NVRTC 12.4); Z4c rhs n = 149: A100 8.8, H100 4.6 ns per point (memory-bound, as expected; f64 peak is not
      the limit). Also the RTX 5090 (Blackwell): failed with NVRTC 12.4 (sm_120 unknown) — fixed by an architecture
      fallback (c834aa0), then 13/13 bit for bit with NVRTC 12.8 natively and with 12.4 through the fallback.
      Logs: benchmarks/results/gpu_devices/.* NVIDIA (A100 or H100): the GP tests (bit for bit against the CPU) and a speed measurement (GP2/GP4 style:
      ns per point per right-hand side; f64 is about 30× faster than on the RTX 4090). Moves rows of `gpu/devices.json`
      from "expected" to "tested".
- [x] 3z-b. *Done 12 Dec (RunPod MI300X, ROCm 6.4): 15/15 tests incl. the fluid GF1/GF2 and the run-file test GF3, bit for bit;
      Z4c rhs 6.3 ns per point. Log: benchmarks/results/gpu_devices/mi300x_20261212.txt.* AMD Instinct (MI250/MI300) with the HIP backend, after the RX 9070 XT test (3x-c): GP tests and speed.
      *13 Dec: B300 (16.0 ns: Blackwell Ultra's weak FP64), MI350X (CDNA4, 5.0 ns) and RTX PRO 4500 Blackwell (20.7 ns), 20/20
      each, bit for bit; three pods in parallel, $3.88; 33 models tested (benchmarks/results/gpu_devices/).*
- [x] ~~3z-c~~ REJECTED by the user 12 Dec 2026 (less than nice to have). Was: 3z-c. *Nice to have (user decision 12 Dec): parked — Azure's automatic GPU quota was rejected and the support
      ticket could not be created for the new subscription; Windows is covered by the RTX 4090, the data-centre cards by
      Linux; users of the crates can report Windows Server results.* NVIDIA data-centre card under Windows Server (e.g. Azure's NC A100 v4 / NCads H100 v5 families offer
      Windows images with the data-centre driver; check availability per card and region when renting), with
      `gpu/test_on_windows.ps1`: completes the Windows column of the device table for data-centre cards.
- Practicalities: Linux images with the driver (CUDA / ROCm); the repository's test scripts (`gpu/test_on_amd.sh`, a CUDA
  counterpart), strict mode NR_REQUIRE_GPU=1; an hour or two per card; results and costs recorded here. Ask the user
  before renting (it costs money); no account details in the repository.

## 3y. Distributed computing on commodity hardware — planned (user decision 11 Dec: Headscale, SSH keys only)
Design: `02_design/distributed_compute.md`. Tier 1 (internet): a run farm of independent runs on heterogeneous
machines; tier 2 (one machine or LAN): one run on several devices (with 4a). Never one run across the internet.
- [x] 3y-1. *Closed 12 Dec: laptop, GPU machine and the AMD test machine on the VPN; tested from outside (single TCP port, relay).* Connectivity: self-hosted Headscale; laptop, RTX 4090 machine (Ubuntu), RX 9070 XT test machine; SSH keys only.
      *Server done 11 Dec (`farm/vpn/setup_server.sh`): Headscale 0.29.8 on the development laptop, built-in relay,
      one forwarded range 3478–3479, Let's Encrypt certificate through DNS (auto-renewed), DNS updater every 5 min;
      the laptop is the first member. Three fixes on the way (example-config placeholder relay addresses; the
      service check; a root-owned relay key). Next: the RTX 4090 machine and the RX 9070 XT machine as members
      (a client script), the first test from outside the home network.*
      *The GPU machine joined 11 Dec (Linux): direct WireGuard path inside the home (16 ms), SSH over the VPN address,
      password login off. Pitfall: the home router has no hairpin NAT, so a machine in the same home cannot reach the
      server's public address; `join.sh` takes the server's home address as a third argument (written to /etc/hosts).
      Next: the RX 9070 XT machine from the other home (the first path across the internet).*
- [x] 3y-2. ~~Portable maths~~: dropped by user decision (11 Dec). Tried: a `libm`-based trait gave identical
      initial-data checksums on Linux and Windows (without it they differ in the last bits); reverted because
      the renamed calls cost readability. Cross-platform runs agree to round-off; same-platform runs bit for bit.
- [x] 3y-3. `nr-farm` minimal: coordinator, workers, jobs, results back. *In use from 11 Dec night: the ρ = 4 benchmark runs, the head-on rerun and the fluid runs on the GPU machine's processor.*
      *First version 11 Dec (`farm/`, binary `nr-farm`): push model over SSH (or local), job = commit + build +
      command + inputs, results = the job folder; per-worker slots, nice, CPU list, environment; add / status /
      dispatch / collect / run. End-to-end test with a local worker (inputs, environment, slots, failure, results).
      Next: the GPU machine and the AMD machine as SSH workers once they are in the network.
      Windows workers done 11 Dec: PowerShell over SSH (encoded commands), transfers with Windows' tar, jobs started
      through WMI (they outlive the SSH session), build and job at Idle priority with a CPU mask (inherited by what
      they start). Tested on the GPU machine's Windows side: input, environment, Idle + mask 0x000F0000, a failing
      job (exit 3), shipped code. Two fixes on the way: PowerShell loses Start-Process exit codes unless the handle
      is read; progress messages on stderr.*
- [x] 3y-4. Checkpoint migration, capability matching, per-machine etiquette.
      *Part done 11 Dec: priorities, dependencies (`after`), cancel and retry in nr-farm; tested end to end. Capability
      matching by kind and per-machine etiquette (nice, CPU list, environment) are in the first version.
      Checkpoint migration done 11 Dec: `nr-farm migrate NAME` stops a running job (the whole process group; cancel
      now does the same, before it could leave the program running), fetches its folder with the checkpoints, and
      queues it to start on a different worker, where the folder goes back before the command runs. Tested: a
      resumable counting job moved after 15 of 40 steps resumed at 15 on the other worker and finished.*
- [x] 3y-5. Verification by duplicate segments on different machines. *Done 13 Dec for 0.8, merged 14 Dec (no GPU tests): `verify = true` per job or `nr-farm verify NAME [MINUTES] [--from-checkpoint]` queues a duplicate `NAME.verify` that never runs on its job's worker; when both have finished the HDF5 series and CSV files are compared value by value (module `farm/src/verify.rs`, `hdf5-pure` as in the solver; not the checkpoints, which are written by wall-clock time and so at different steps on two machines; wall-clock CSV columns skipped). Verdict in `status`, `jobs/NAME/verify.txt` (first differing row and column, largest difference per series) and `verify-summary.txt`: identical; round-off (workers on different platforms, `platform` per worker, default linux/windows, every difference ≤ `verify_tolerance`, default 1e-9 of the column's largest magnitude); differs (any difference on one platform, or beyond the tolerance, or in structure or exit code); inconclusive (nothing compared). Segments: `verify_minutes` stops the duplicate (exit `segment`) and the common rows are compared; `--from-checkpoint` copies the running job's folder (its latest checkpoint) to the duplicate's worker and skips the copied rows, so a long run is verified piecewise. Tests (two local workers): a real `nr-run` run file twice gives identical; a perturbed HDF5 value gives differs at row 2, column x1; the same value 4e-16 off between platforms gives round-off; a segment; a duplicate from the checkpoint. Open: not tried on the real machines (no remote contact from this session); a format-1 run writes its CSV only at the end, so its segments are inconclusive.*
- [ ] 3y-6. Tier 2: one run across devices in one machine / LAN (with 4a).

## 4. Several GPUs — later
- [ ] 4a. Domain decomposition of one level across GPUs in one machine (slabs with halos, as the
      out-of-core code already streams slabs); bit-for-bit equal to one GPU.
- [ ] 4b. Several machines: MPI-style halo exchange between nodes; the orchestrator of the programme's
      compute part (commodity hardware).
- [ ] 4c. Scaling measurements and a guide chapter.

## 5. More matter — later
- [x] 5a. The scalar field (now a test in the repository) as a built-in matter model, CPU and GPU.
      *Done 11 Dec: `matter::ScalarField` (the GPU test's bit-matching Rust) and `SCALAR_FIELD_CUDA` + `GpuMatter`
      in the GPU crate; GP13 uses the library type (to be rerun on the GPU); the exact-wave check passes for
      the built-in model (order 3.63, as the user-code version).*
- [x] 5b. *Done in release 0.3 (12 Dec).* Perfect fluid (Valencia formulation, high-resolution shock capturing), a TOV star test.
      *5b-1 done 11 Dec (`fluid`, special relativity, 1D): Γ-law, con2prim (Newton on p), PLM/MC, HLLE, TVD RK3.
      Advected pulse converges at 1.99; D, τ conserved to round-off; Martí & Müller problem 1 stable, shell
      velocity 0.719 vs 0.714 (value to confirm). Next: 3D on the curved slice with metric sources and the
      stress-energy for Z4c (5b-2), then TOV in Cowling (5b-3).*
      *Fix 11 Dec: the 1D wave speeds had (1 − v²c²) for (1 − v²) under the root (too large, so only more
      diffusive; now tested against (v ± c)/(1 ± vc)).
      5b-2 first part done 11 Dec (`fluid3d`): Valencia on a fixed curved slice (Cowling), metric sources, curved
      characteristic speeds, atmosphere; TOV solver (K = 100, Γ = 2, ρ_c = 1.28e-3: M = 1.4002, R = 9.586, rest
      mass 1.506 as published). Flat 3D shock tube = 1D to 1.5e-15. TOV in Cowling, h = 0.5, to t = 20: ρ_c
      within 0.22%, rest mass to 3e-5. Next: the stress-energy into Z4c (full coupling), then a longer, finer
      TOV run (oscillation frequencies against the published ones).*
      *Full coupling done 11 Dec: `Z4cGrid::set_source` (stress-energy from outside, added to built-in matter;
      None = the old path) and `fluid3d::FluidZ4c` (fluid and Z4c in one TVD RK3 step, metric refreshed every
      stage). TOV with Z4c (1+log, Gamma driver, κ₁ = 0.02), h = 0.5, to t = 20: ρ_c within 3.2%, α_c within
      0.7%, rest mass to 2e-5. Next: the same at h = 0.25 (the 3.2% must shrink), then the radial oscillation
      frequency against the published value.*
      *h = 0.25 (n = 97) result 11 Dec: ρ_c within 1.8% (h = 0.5: 3.2%; ratio 1.74, order ≈ 0.8), α_c within 0.56%
      (0.67%), rest mass to 3e-5. The drift shrinks, below second order: the surface (kink + atmosphere) is first order
      and drives the radial oscillation that dominates ρ_c. Next: h = 0.125 (n = 193) as a farm job on the GPU machine's
      processor; then the oscillation frequency.*
      *Design approved 11 Dec (api_design §11): `ConservativeMatter`, PLM+MC and HLLE first, Γ-law/polytrope,
      release 0.3. Tests: shock tubes, TOV in Cowling, TOV with full GR.*
- [ ] 5c. Magnetohydrodynamics (ideal GRMHD), standard tests.
      *15 Dec 2026 (helper, worktree branch on the 0.9 release candidate 704e209): ideal GRMHD on the cell-centred
      fluid, processor and GPU. Methods those of the frontier paper (Wen et al. 2026, arXiv:2605.30548, sec. II:
      IllinoisGRMHD, read in its text): constrained transport through the vector potential (user decision 14 Dec:
      constrained transport) — A_i on the edges, B̃ = curl A on the faces, Φ̃ on the vertices in the generalized
      Lorenz gauge (Etienne et al. 2012, arXiv:1110.4633; 2015, arXiv:1501.07276, eqs. 14–17, 27–38, Table 1), the
      2D HLL electric field (their eq. 33), HLLE with IGM's v₀² speeds, Valencia GRMHD fluxes (Antón et al. 2006),
      Palenzuela et al. 2015's recovery (one of the paper's two; Brent; EOS only through P(ρ, ε), ready for a
      3-parameter EOS; cold fallback as IGM). Refined boxes: A prolonged linearly (line integrals kept), restricted as
      line averages = the induction equation's refluxing; ∇·B̃ ≤ 3e-16 |B̃|/h in every cell of every box, interface flux
      equal on both levels to 1e-16. Results: Alfvén wave (Del Zanna et al. 2007) L1 3.51e-2 … 3.38e-4 at N = 16 …
      128 against their MC2 3.63e-2 … 3.69e-4, order 2.2/2.1; Brio–Wu against Giacomazzo & Rezzolla 2006's exact
      states within 0.5%; field loop ∇·B 1e-18, B^z = 0; magnetised TOV (IGM's field, b²/2p 1e-3) on 2 levels to t = 5:
      ρ_c within 1.2e-3, E_mag within 2%. B = 0 equals the hydrodynamics bit for bit (pointwise, tree, run file);
      runs without `[fluid]` equal the base build's (star case and a refined case, shortened). Run files `[fluid] mhd,
      a_b | b_max, n_s, p_cut, xi`, observer `magnetic`. GPU `gpu/src/mhd.cu`: GF18, GF19, GF20, GR24 equal the
      processor in emulation; not yet run on the RTX 4090. Open: GF18–GR24 on the card; the 3D output of B;
      IGM's third-order prolongation of A and its outer-boundary extrapolation; the FUKA/LORENE field set-up for the
      study (A_b from E_mag); tabulated EOS through `Eos::pressure` (other helper).*
- [x] 5d. Higher-order fluid numerics: PPM and WENO reconstruction, the HLLC Riemann solver, positivity preservation.
      *14 Dec 2026 (helper, branch on 5d460c7 = 0.8 + 5f + its GPU port): run-file options under `[evolution]`,
      the old MC–HLLE scheme the default (existing runs and checkpoints unchanged bit for bit: TOV coupled and Cowling,
      refined TOV following, two stars with chains, against a base build). `fluid_reconstruction` = mc | wenoz (WENO-Z,
      Borges et al. 2008, p = 1, ε = 1e-40, as Mignone et al. 2010) | ppm (CW84 per Mignone, Plewa & Bodo 2005 app. B,
      per-cell 1D flattening, no steepening) | mp5 (Suresh & Huynh 1997, α = 4); `fluid_riemann` = hlle | hllc (Mignone &
      Bodo 2005 in the face's Eulerian frame, Kiuchi et al. 2022); `fluid_positivity` (Hu, Adams & Shu 2013 as in
      WhiskyTHC, Radice et al. 2014, 1D form, θ to keep half-updates ≥ 1e-13 D). One shared face function
      (`fluid_scheme`) for vertex and cell fluids; refined boxes keep 4 ghost layers for the 6-cell stencil (refluxing
      exact, 5e-15). GPU: same operations in `fluid.cu`/`fluid_cells.cu`, GF11/GF12 bit for bit in emulation. Results:
      smooth wave order 5.00 (WENO-Z, MP5), 2.0 (MC), 2.3 (PPM); shock tubes MB1–2, MM1–2 against an exact solver
      (Pons et al. 2000): HLLC beats HLLE on contacts, WENO-Z/MP5 beat MC except at colliding shocks; TOV Cowling to
      t = 5, h = 0.5: ρ_c drift MC 1.5e-3, WENO-Z 3.1e-4, MP5 3.2e-4, PPM 4.7e-3; two levels 8.1e-4 → 2.7e-4.
      Also fixed: con2prim accepts a 1e-10 correction after 100 iterations (MM2 at W ≈ 4 never met 1e-14).
      Open: characteristic-variable reconstruction (WhiskyTHC), PPM's multidimensional flattening and contact
      steepening, higher-order prolongation for the ghost cells, GF11/GF12 on the RTX 4090.*
      *Merged 15 Dec (0.9 release candidate, on main after 0.8.1). On the RTX 4090 (15 Dec, integration branch integrate-0.9): the integrated 0.9 GPU suite 43/43 incl. the slow tests, GR16 and GR17 passed on the card. GF11/GF12 included.*
- [x] 5e. Equations of state: piecewise polytropes and tabulated nuclear equations of state (temperature, electron
      fraction), with the primitive recovery they need.
      *14 Dec 2026 (helper, branch on feat/refined-fluid-5f fa7151d): piecewise polytropes with a thermal part, for
      0.9 (user decision 14 Dec: tabulated nuclear EOS moved to 0.10 with neutrinos). Module `eos`: cold
      p = K_i ρ^Γ_i, ε continuous (Read, Lackey, Owen & Friedman 2009, PRD 79, 124032, sec. III, eqs. 5–11; read
      from arXiv:0812.2163), p_th = (Γ_th − 1)ρ(ε − ε_cold), Γ_th = 1.75 default. Built in: their Table III fits
      sly, apr4, fps, wff1, eng, mpa1, ms1, ms1b, h4, alf2 with the Table II SLy crust, and gamma2. One enum
      `Eos` (Γ-law | hybrid) for TOV, con2prim (f' = v²c_s² − 1 exact for any EOS), fluxes/speeds, stress-energy,
      atmosphere; the Γ-law case keeps the old expressions (runs unchanged bit for bit: TOV, collapse, refined star
      run files compared with the base build). Results: SLy M_max 2.0484 (fit 2.0494, −0.05 %), R_1.4 11.705 km
      (fit 11.711, −0.05 %); APR4 −0.05 % both; cold EOS continuous to 7e-13; con2prim SLy+thermal 128 states to
      2.7e-12; shock tube Γ_th = 1.75 matches the ideal gas 1.75; SLy star on two refined levels, Cowling, t = 2:
      ρ_c within 5.3e-4, rest mass 4.9e-7. GPU: `gpu/src/eos.cu`, the powers by an arithmetic-only pow (library
      pow differs between CPU and GPU), table written by `eos_set`; the .cu compiled as C++ (-ffp-contract=off)
      equals the Rust bit for bit (2 × 1089 values); GF7 (values, and a SLy star Cowling + Z4c) to run on the RTX
      4090. Run files: `eos`, `gamma_th` for tov, stars, the XCTS star; `nr-run check` describes the EOS. Open: GF7
      on the card; (merged 14 Dec with 5f's GPU port, whose GF6–GF10 came first, and 5d's GF11–GF12: 5e's GF7 renumbered GF13, and GF14
      added, a SLy star on refined levels on the GPU); the LORENE import (5g) to read the EOS parameters.*
      *Merged 15 Dec (0.9 release candidate, on main after 0.8.1; piecewise polytropes + Γ_th; tabulated nuclear EOS in 0.10, user decision 14 Dec). On the RTX 4090 (15 Dec, integration branch integrate-0.9): the integrated 0.9 GPU suite 43/43 incl. the slow tests, GR16 and GR17 passed on the card. GF13/GF14 included.*
      *15 Dec 2026 (0.10, first item; helper worktree branch on release-0.9-rc 704e209, not merged): the tabulated
      nuclear EOS. Reference study Wen et al. 2026 (arXiv:2605.30548, read: sec. II.1–II.3): APRLDP table made with
      SROEOS (Schneider et al. 2017, 2019), Timmes EOS appended at low density (Hayashi et al. 2022's method), ρ
      113 … 1.05e16 g/cm³ (floor extended to 1e-3), T 7.3e-4 … 251 MeV, Ye 0.005 … 0.655; IllinoisGRMHD with tabulated
      support (Werneck et al. 2023, arXiv:2208.14487) and con2prim of Palenzuela et al. 2015 and Newman & Hamlin
      2014; initial data a β-equilibrated slice at T = 0.01 MeV; atmosphere ρ* = 6.17e4 g/cm³ with fall-off,
      T* = 0.01 MeV; interpolation not stated in the paper (its code family: trilinear in log ρ, log T, Ye). Done:
      module `eos::tabulated` (stellarcollapse HDF5 layout as GRHayL reads it; trilinear in (ln ρ, ln T, Ye);
      T from ε by an exact inversion of the piecewise-linear interpolant; Palenzuela recovery, bracketed, Brent;
      β-equilibrium cold slice from μ_e + μ_p − μ_n), `Eos::Tabulated`, `[fluid.eos] kind = "tabulated"`,
      evolved D Ye (F_D × upwind Ye, Plewa & Müller 1999) with prolongation, restriction and refluxing; cells
      keep T (from ε: p is not monotone in T in LS220, 133 204 nodes; ε in 1063, 0.07 %). Tabulated runs use the
      cell-centred fluid, also on one level. Results: synthetic ideal-gas table interpolation/inversion to
      round-off, recovery like the Γ-law to 4.4e-10; D Ye on two levels conserved to round-off with refluxing;
      synthetic-table star two levels Cowling t = 2 ρ_c within 8.1e-4; LS220 (stellarcollapse.org, checksum in
      the guide): 138 recoveries to 3.2e-12, M = 1.50 M☉ at 8e14 g/cm³ (R 12.6 km), star on two levels Cowling to
      t = 3 ρ_c within 8.3e-4. GPU (emulated): GF16 EOS values (1056, bit for bit, also as C++), GF17 table star two
      levels coupled + Cowling, GR23 Ye across a refined box with refluxing (MC/HLLE and WENO-Z/HLLC/positivity),
      every value equal. Open: GF16, GF17, GR23 on the RTX 4090; FUKA/LORENE and XCTS data with a table; Ye and T in
      the `fields` output and the tracers; the APR table of the study (SROEOS, to be generated or obtained);
      neutrino sources (leakage, M1) for Ye.*
      *15 Dec 2026 (0.10, neutrino leakage; helper worktree branch on feat/tabulated-eos 26c0774, not merged). Read in
      the sources: Wen et al. 2026 sec. II use THC_M1 (gray, three species) with THC's WeakRates citing Galeazzi et al.
      2013 and Radice et al. 2016, both after Ruffert, Janka & Schäfer 1996 app. A/B; IllinoisGRMHD's NRPyLeakage
      (Werneck et al. 2023 sec. II.B, III.B; GRHayL source read) the same rates + bremsstrahlung (Burrows et al.
      2006) and the optical depths of Neilsen et al. 2014. Done: module `neutrinos` (Ruffert A1–A21, B1–B23 with
      NRPyLeakage's guards and D = 6; Takahashi Fermi integrals; path-of-least-resistance sweeps, converged at the
      start over all levels, one per box step, ghost depths from the parent, restriction by means), operator split
      at each box step (Radice et al. 2016 app. B: τ, D Ye semi-implicit), table composition block (mu_e, mu_p,
      mu_n, Xn, Xp), `[neutrinos]` keys, `neutrinos` observer (L, N, ⟨E⟩), checkpoints. Results: rates vs Ruffert
      written out independently 4e-14 (450 states); Fermi integrals within 2.3e-3; uniform sphere depth next to the
      axes within 0.28 κh (two levels 0.21 κh_coarse), off-axis ≤ 1.44× (city-block); optically thin gas vs
      one-zone RK4, first order (3.3e-3 in ε at 100 steps); zero rates bit for bit the run without neutrinos;
      energy/lepton budget vs luminosities 3.3 %/2.6 % (first order); LS220 hot star (1.5 M☉, 10 MeV): L = 1.6e52,
      1.7e52, 4.9e51 erg/s, two levels within 9 % of one. GPU (emulated): GF22 (4500 values, also as C++), GF23
      (one level), GR26 (two levels; zero rates), coupled and Cowling, every value equal. Open: GF22, GF23, GR26 on
      the RTX 4090; absorption/heating (M1), redshifted luminosities, heavy-nuclei scattering; M1 will take the
      opacities (κ₀, κ₁ per species) and the free emission rates from `neutrinos::cell_rates`.*
- [x] 5f. Fluids with mesh refinement: conservative interpolation and flux correction at level interfaces.
      *14 Dec 2026 (branch on the 0.8 integration branch 13d872b, processor only): the fluid on every box of the
      refinement tree, coupled to Z4c with Berger–Oliger sub-cycling (TVD RK3 on every box, as the one-level star).
      Cell-centred fluid on refined grids (GR-Athena++'s split: Z4c on points, hydro on cells; cells nest exactly),
      ghost cells by linear-in-time + minmod-limited conservative prolongation (Athena++), restriction by averaging,
      refluxing with RK-weighted flux registers (Berger & Colella 1989; Carpet, Reisswig et al. 2013). Boxes follow
      stars (centres of rest mass), merge; moved boxes keep cells and prolong new ones. Run files: `tov` with
      levels > 1, `kind = "stars"` (boosted TOV stars, superposed), `follow`/`chains_from` for stars, `track`.
      Results: D, S_i, τ conserved to 2e-14 across levels (1.8e-5 without refluxing), 4e-15 through box moves;
      shock tube into a box closer to the fine 1D solution than one level (0.073 vs 0.111); static TOV on 2/3 levels
      0.17% to t = 10 (one level at the finest spacing 0.17%), second-order convergence; boosted star followed (0.988
      vs vt = 1 in frozen gauge); refined stop/resume bit for bit; refined collapse (3 levels to h = 0.125, kick 0.15)
      forms its horizon at t = 26 and runs on with the excision (M_irr 1.487 at t = 45). Single-level stars and vacuum runs unchanged bit
      for bit (TOV, Cowling, collapse, R1 coarse, head-on). Open: GPU port, adaptive refinement with fluids, XCTS
      stars on refined levels, proper BNS data (5g).*
      *GPU port, 14 Dec 2026 (helper, branch on fa7151d): `device = "gpu"` runs refined fluid runs on the card
      (`GpuFluidTree`, `fluid_cells.cu` on top of `fluid.cu`'s device functions; the boxes' Z4c as siblings with the
      source fields, band filling and restriction shared with `GpuRefinedTree`). Per step all on the device (RK3
      stages, cells' metric, band and ghosts, flux registers, restriction, refluxing), each sum in the processor's
      order (the processor's sums on this path were already sequential: nothing changed there). Through the
      processor: centres of rest mass (D, ρ downloaded per step when tracked), box moves/merges and fluid rebuilds,
      observers and checkpoints. Checked without a card: new feature `emulate` of the GPU crate runs the GPU code
      with the kernels compiled as C++ (`g++ -O2 -ffp-contract=off`): GF6–GF9 and GR11 0 values differ, GF10
      (collapse past the horizon, to t = 30) equal series; the existing GF1, GF2, GF4 also pass emulated; controls:
      FMA contraction on, or the restriction / reflux sums in reverse order, make the tests fail at step 0.
      `nr-run check` gives the GPU memory (2.8 kB per point coupled). To run on the RTX 4090: GF6–GF10, GR11.*
      *Merged 15 Dec (0.9 release candidate, on main after 0.8.1). On the RTX 4090 (15 Dec, integration branch integrate-0.9): the integrated 0.9 GPU suite 43/43 incl. the slow tests, GR16 and GR17 passed on the card. GF6–GF10 and GR11 included.*
- [x] 5g. Binary neutron-star initial data: import of standard solver outputs (e.g. FUKA, LORENE).
      LORENE done (14 Dec 2026, for 0.9): `kind = "lorene"`, `nr-run lorene-points`, `tools/lorene-export` (C++, built
      against LORENE; LORENE builds here without root from the Einstein Toolkit's snapshot, see the guide). Benchmark
      G2_I14vs14_D4R33_45km imported and checked (masses, constraints, a short evolution). Open: FUKA (optional),
      piecewise-polytropic and tabulated data sets (with 5e), refined grids (with 5f).
      Merged 14 Dec with 5f (+ GPU), 5e, 5l: the data's polytrope through `Eos::GammaLaw` (values off the stated
      polytrope refused); refined grids with fixed boxes (`lorene-points` adds the cell centres; spacetime at the
      points, fluid at the cells), CPU and GPU (GR15 bit for bit, emulated). Open: follow/chains_from and `track`
      with imported data (the stars' positions are needed before the evaluation).
      Done 15 Dec (helper, on 29147d5): boxes that follow imported stars. The stars' centres from the run file
      (`[[initial_data.star_centre]]`, printed by `lorene-export --centres`), cross-checked against the centres
      lorene-export now writes into the values file (a cell of the finest level); `lorene-points` lays the chains
      out about them; tracked by rest mass, following and merging as for `kind = "stars"`. Also `[grid]
      common_points` (the common region's own size) and `waves` on refined fluid runs. Tests: CPU equal to
      `kind = "stars"` to 2e-13 with the chains moving, stop/resume bit for bit; GR16 (emulated) bit for bit.
      The 0.9 benchmark run files in `studies/neutron-star-merger/` (N = 64, 96, 128 equivalents). Open: FUKA,
      piecewise-polytropic and tabulated data sets, adaptive refinement with imported data, the runs on the 4090.
      *Merged 15 Dec (0.9 release candidate, on main after 0.8.1; LORENE; FUKA in 0.10 with the frontier study). On the RTX 4090 (15 Dec, integration branch integrate-0.9): the integrated 0.9 GPU suite 43/43 incl. the slow tests, GR16 and GR17 passed on the card. GR15 included.*
- [ ] 5h. Neutrino transport: a leakage scheme first, then a two-moment (M1) scheme.
- [x] 5i. Complex scalar fields: boson stars (equilibrium data, stability, collisions) and self-interacting fields,
      as built-in matter models on the processor and the GPU.
      *16 Dec 2026 (helper, worktree branch on release-0.9-rc 1d37973; for 0.11): modules `complex_scalar`
      (`ComplexScalarField`: φ_R, φ_I, Π = n^a∇_aφ, Ψ_i = ∂_iφ, ten fields; L&P 2023 / Helfer et al. 2021 conventions,
      L = −½(∇φ̄·∇φ + V), G = μ = 1; potentials mini |φ|², self-interacting |φ|² + ½λ|φ|⁴, solitonic
      |φ|²(1 − 2|φ|²/σ₀²)²; Noether charge on one grid and on the boxes) and `boson_star` (polar-areal shooting,
      isotropic form, Lorentz boost, plain and adjusted superposition, Helfer et al. eqs. 43/45); run files `kind =
      "boson_star"`, observer `noether`; boxes keep their matter when moved, merged or regridded (`Z4cGrid::empty_box`);
      GPU `numerical_relativity_gpu::complex_scalar`, `GpuZ4c::for_grid` (`Matter::as_any`). Validation: Helfer et al.
      Table 1 and Evstafyeva et al. 2023 Table 1 (five models, M and ω to 0.1 %), mini M_max = 0.6330 at √(4π)A =
      0.2711 (ω 0.8530, N 0.6530, r₉₉ 7.86); 3D data constraints at order 3.9 (rest, v = 0.3); adjusted vs plain
      superposition H 19× (mini, d = 101 M) and 28× (solitonic, d = 22.3 M) lower in the star; stable star (A = 0.07,
      two levels, t = 12): ΔA 1.75 % → 0.61 % (h 0.6 → 0.45, order 3.7), ΔN 1.0e-3 → 3.2e-4; unstable star (A = 0.12,
      +1 %) collapses (α_c < 0.1 at t = 24). GPU GF26, GF27, GR28 bit for bit (emulated). Run file
      `benchmarks/runs/boson_stars/head_on_soli_adjusted.toml` (coarse). Open for the 0.11 benchmark: boxes that
      follow boson stars (tracking), a resolution series of the head-on against Helfer et al.'s E_rad ≈ 6.3e-4 M
      (+soli, d = 22.3 M), the unequal-mass superposition (Evstafyeva et al. 2023), the GPU tests on the RTX 4090.*
- [~] 5j. Massive vector fields (Proca), e.g. for superradiance and vector boson stars.
      *17 Dec 2026 (helper, branch feat/proca on feat/boson-stars a8e46b8; for 0.11): Proca stars. Module `proca`
      (`ProcaField` μ, κ: Brito et al. 2016 action, Zilhão, Witek & Cardoso 2015 3+1 equations with the damped Gauss
      constraint, the curl b = [ijk]∂_j a_k evolved as well, 22 fields; Noether charge, Gauss-constraint rms) and
      `proca::star` (shooting in Brito et al.'s polar-areal equations by |Φ_c| or by ω, isotropic form, boost, plain
      superposition); run files `kind = "proca_star"`, observer `noether` (t, Q, max_abs_Phi); GPU
      `numerical_relativity_gpu::proca` via `builtin_gpu_matter`. Validation: Sanchis-Gual et al. 2017 Table I, all five
      models (M to 10⁻³, Q to 0.2 %, √(4π)Φ_c to 0.1 %), M_max 1.05812 at ω 0.87362 and Q_max 1.08799 (Brito et al.
      1.058, 0.875, 1.088), ω_min 0.81375 (0.814), virial relation 10⁻¹¹; 3D constraints (H, M, Gauss) and the
      right-hand side against the exact rotation at order 3.96; stable star (ω 0.904, two levels, t = 16): Δ|Φ_c|
      0.29 % → 0.085 % (h 0.8 → 0.58, order 3.86), ΔQ 5.2e-5 → 1.2e-5. GPU GF29, GF30, GR31 bit for bit (emulated).
      Open: rotating Proca stars (axisymmetric solver), binaries beyond plain superposition, tracking boxes,
      superradiance (0.12), the GPU tests on the RTX 4090.*
- [ ] 5k. Modified gravity: scalar–Gauss–Bonnet type theories in a well-posed formulation, for tests of general
      relativity with mergers.
- [x] 5l. Tracer particles advected with the fluid (ejecta, mixing), their histories as output.
      *14 Dec 2026 (helper, branch on feat/refined-fluid-5f fa7151d): module `tracers`, observer `kind = "tracers"` for
      one-level and refined star runs. dx/dt = αv^i − β^i (Valencia v^i), trilinear interpolation (fluid from cells
      or points, α, β, γ_ij from the points) on the finest box whose active cells hold the stencil (the fluid is PLM,
      so higher order gains nothing and overshoots at the surface). Heun (RK2) on the evolution's own states every
      `integrate_every` coarse steps: no stored fields, no access to the RK stages. Placement by rest mass
      (stratified, deterministic), lattice (optionally ρ > rho_min) or explicit positions. Per-tracer series (t, x,
      y, z, ρ, ε, v^i, −u_t, −h u_t, unbound, status) and a summary (moving, left, excised, unbound, unbound mass).
      Unbound: Bernoulli −h u_t > 1 (default) or geodesic −u_t > 1 (Foucart et al. 2021, PRD 104, 123010, sec. II).
      Leaving the grid / entering the excised region: status 1 / 2, stopped. GPU: integrated on the processor from
      the state copied back at tracer steps, so histories equal the processor's bit for bit (added to GF3, compiled,
      not yet run on the card). Results: uniform flow exact to 6e-16; rotation second order (ratios 4.00); static
      TOV drift 9.6e-4 by t = 2, within the star's own surface velocities (1.1e-3); boosted star: tracers' mean moves
      0.344 against the centre of rest mass 0.342; stop/resume bit for bit (one level and refined). Open: run GF3 on
      the 4090; the refined fluid's GPU port must copy the state back at tracer steps; with tabulated EOS (5e) ε and
      h_∞ come from the table.*
      *Merged 15 Dec (0.9 release candidate, on main after 0.8.1). On the RTX 4090 (15 Dec, integration branch integrate-0.9): the integrated 0.9 GPU suite 43/43 incl. the slow tests, GR16 and GR17 passed on the card. GF3 (tracers) and GR11 with tracers included.*

## 7. Methods and infrastructure — later (gaps found 12 Dec 2026)
- [ ] 7a. (after 1.0) Discontinuous Galerkin discretisation (exponential convergence for smooth fields) with a finite-volume
      fallback where shocks form; long, accurate waveforms.
- [ ] 7b. Generalized harmonic formulation as an option next to Z4c and CCZ4.
      *19 Dec, branch feat/gh-excision (0.11): module `gh`, second-order GH with constraint damping (Lindblom et al.
      2006 Eq. 18 = East & Ripley 2021 App. C, the form sGB in modified harmonic gauge extends), damped-wave gauge,
      refinement with moving boxes, run files `formulation = "gh"`, GPU bit for bit. Gauge wave order 4.00, Gundlach
      et al. 2005 damping rates reproduced to 6 digits (D33). See the guide chapter.*
- [ ] 7c. Constraint-preserving, absorbing outer boundary conditions (Z4c and generalized harmonic).
      *14 Dec: first attempt (Hilditch et al. 2013 conditions on the cubic boundary, radial normal, extrapolated ghosts) on
      branch exp/cpbc-7c: consistent (1.7%/0.76%/0.29% against the exact ∂ₜÃ), but 2–4× more constraint violation than
      NewRad after a Teukolsky wave leaves the box, and growing noise at the cube's corners; not merged. Next try:
      summation-by-parts operators with penalty (SAT) terms on the cube, with 7b (user: out of 0.7, to 1.0).*
- [x] 7d. A general elliptic solver for initial data (extended conformal thin sandwich): spinning black holes,
      boson stars, superposed objects, beyond the special cases.
      *Done 14 Dec for 0.8, merged 14 Dec (no GPU tests: initial data on the processor): module `xcts`. XCTS equations for ψ, αψ, β with free
      γ̄_ij (flat or curved), ∂_tγ̄_ij, K, ∂_tK and matter (trait `XctsMatter`, `TovMatter`); 4th-order FD; Newton with the
      exact Jacobian (dual numbers) and BiCGSTAB + multigrid V-cycle; far-field boundary values coupled into the Jacobian;
      refinement level by level with boundary values from the parent. Black holes as punctures (analytic ψ and αψ parts,
      Bowen–York part of Ā for P and S; Hannam et al. 2003's conflict relaxed that way; excision rejected: Cartesian
      4th-order stencils on a sphere). Tests: Schwarzschild isotropic order 5.4 (ψ 4.6e-6 at h = 0.125); Kerr–Schild
      (curved γ̄, K ≠ 0, β ≠ 0) orders 4.3/4.6/4.2 for ψ/α/β; TOV star ψ, α order 3.1 (6e-7 at h = 0.25, surface kink);
      spinning puncture and corotating binary: J and P fluxes = input to 6 digits, H and M orders 4.0–4.2, u = Bowen–York
      to 1e-14. Run files `kind = "xcts"` (black holes or a star). Open: black holes with matter, boson stars,
      superposed Kerr–Schild free data in run files, GPU run of an XCTS file.*
- [ ] 7e. Task-based parallelism for many nodes (asynchronous, with load balancing), building on 4a/4b.
- [x] 7f. Refinement criteria set by users and matter models (tagging), with adaptive refinement (3d).
      *Done 14 Dec with 3d, merged 14 Dec (GPU tests with 3d: GR7, GR8, suite 24/24 on the RTX 4090): trait `RefinementTagger` (any closure `|level, x, h| -> bool`), `PunctureTags` (a cube of
      `puncture_points` around each puncture: the chains' boxes again, regridded), `Tov::surface_tags` (a star's
      surface, test: 2552 tags at R = 8.125, all covered), `RunOptions::tagger` for a study's own tags in run-file
      runs. Fluids on refined grids in run files are not part of this item (fluid runs have one level).*
- [ ] 7g. Cosmology: expanding (FLRW) backgrounds, cosmological initial data, beyond the periodic box.
      *19 Dec 2026 (branch feat/cosmology, for 0.11): the SIGW branch (feat/cosmology-sigw, 16–17 Dec) ported onto 0.10's
      registry (built-in entries `curvature_perturbation`, `curvature_bump`, `flrw`, `[cosmology]`, observers `flrw`,
      `gw_spectrum`; `constraints` measured on the box) and the one run loop (system `cosmology`, 0.10 checkpoints,
      `System::time_at` for the growing Δτ), run-file format 3; GPU through `Backend::cosmology`, GF31–GF33 bit for bit
      (emulated). Convergence (D26): K1 FLRW radiation through the run loop orders 3.98–4.00, K2 tensor mode
      ε j₀(kτ) cos kx orders 3.91/3.98 (expected 4). Beyond the box: `[cosmology] exterior = "flrw"` (Dirichlet layers
      at the background, CPU, experimental; K3 measures its error at 2.5× the true departure at the layers, isolation
      at useful size not shown). Open: dust/other w (fluid is p = ρ/3 only), outgoing-wave FLRW boundary, branching,
      the papers' numbers at 256³–512³ (D33: GPU rental, the Author decides).*
- [x] 7h. Standard 3D output for visualisation (VTK / XDMF), readable by ParaView and VisIt.
      *Done 13 Dec (branch); moved into 0.7 by user decision 14 Dec 2026 (visualisations of study results). Observer `kind = "fields"` (keys fields, levels, stride, precision) writes
      XDMF 2 + HDF5 (hdf5-pure, no new dependency): `<name>_<series>.xmf`, a temporal collection rebuilt atomically at
      every output from two series in `<name>.h5` (so checkpoints carry it), and one HDF5 file per output time, each
      refinement box a 3DCoRectMesh block in global coordinates (z slowest). Derived: H, |M|, ψ, K, |Ψ₄|; star runs
      rho, press, vel. `nr-run check` gives MB per output and the total. Tests: the XDMF parsed as XML, data read back
      with the crate equal the grid bit for bit, χ equals the Brill–Lindquist formula at the XDMF coordinates; stop
      and resume give byte-identical files (black holes with chains, and a star). Also opened with h5py (HDF5 2.0.0):
      all checks pass. ParaView/VisIt themselves not installed here, so not yet opened in them. GPU path by reading:
      observer steps already download the whole state (`fresh`).*
      *14 Dec, merged into the 0.7 work: Ψ₄ as a field (`psi4_re`, `psi4_im`; bit for bit equal to the wave extraction at
      grid points, Teukolsky test), plane output (`plane`, `plane_at`: one layer per box, every level), the script
      benchmarks/tools/render_fields.py (film + still, levels painted coarsest to finest, r Re Ψ₄) and the run file
      binary_r1_movie.toml (R1's orbital plane every 1 M, 0.15 GB) for the Study 3 animation, to run on the GPU.*
      *Website (user, 14 Dec): good visualizations also go into an Examples section on the Home page, each with a link
      to its study.*
- [ ] 7h-b. 3D visualizations (user decision 14 Dec 2026): (1) for 0.7, the R1 orbital plane as a rotating height
      surface (r Re Ψ₄ as height, the horizons as spheres; captioned as an illustration: the height is the signal, not
      a shape of space), benchmarks/tools/render_surface.py; (2) after 0.7, a volume rendering of Ψ₄ in 3D with the
      horizon surfaces (a run writing the whole volume, ~10 GB single precision; PyVista/VTK off screen), the showpiece
      for Home and Study 3. Every picture on the site gets a description of what it shows (user, 14 Dec).
- [ ] 7i. A Python interface: set up, run and analyse from Python and notebooks.
      *User decision 13 Dec: for 0.8 layer 1 only (run and check run files, results as NumPy arrays, waveform analysis);
      simulations built in Python (layer 2) later. PyPI name `numerical-relativity` (import numerical_relativity as nr),
      PyO3 + maturin; publishing on PyPI needs the user's go.*
      *13 Dec, ~22:30: the user pre-approved the first PyPI upload, `numerical-relativity` 0.8.0a1 (source package and a Linux
      x86_64 wheel), on condition that the Python tests pass and the description says it is an early alpha. Afterwards
      the user replaces the account-wide token in ~/.pypirc with a project-scoped one.*
      *Done (layer 1), 13 Dec, on a branch: crate `python/` (workspace member, publish = false, cdylib `_core`, PyO3
      0.30.1 + numpy 0.30, abi3 ≥ 3.9; pyproject.toml for maturin, pure-Python layer `numerical_relativity`):
      `nr.check`, `nr.run` (GIL released, progress via logging or a callback, GPU file falls back to the processor
      without a GPU), `nr.load` (NumPy), `nr.waves` (via the new shared `waveforms::analyse`; `nr-run waves` output
      byte-identical before/after), `nr.version`, `nr.plugins`. Workspace tests pass (222). Tests: 2 Rust, 7 pytest (a TOV run, binary_r1m
      waves equal to `nr-run waves`, CSV values bit for bit). Guide chapter "Python". Not published on PyPI.*
- [ ] 7j. Hyperboloidal evolution (from the literature watch, adopted by the user 12 Dec; arXiv 2612.09955, 2612.12985):
      slices that reach future null infinity, so waveforms need neither extrapolation nor a characteristic code; with
      moving excision on hyperboloidal slices for long field evolutions around black holes. An alternative route to
      2j/2m/2o.
- [x] 7k. Tags on studies (user request 13 Dec 2026): each study carries tags for the relevant criteria (field, e.g.
      black holes / neutron stars / fields; matter and methods used; status; hardware), shown on its card, and the
      studies overview can be filtered by them. The tags live in the website's data (one entry per study), so the
      overview cards are generated rather than written by hand.
      *Done 13 Dec: website data/studies.json (tag groups; per study: tags, question, so far), cards and filter
      buttons generated by build.py (a few lines of plain JavaScript; without it every card shows).*
- [x] 7l. The guide's first run is a neutron star in a format-2 run file.

## 6. A general run-file format
- [~] 6x-a. HDF5 run output (`output::RunOutput`, `hdf5-pure` 0.48.0 pinned): series per observer, attributes,
      atomic write, round-trip test. Not yet cross-checked with h5py/h5dump: neither is installed here or on
      iconia (needs the user: e.g. `sudo apt install hdf5-tools`).
- [x] 6x-b. Format-2 parser (`runfile::parse`, `is_format_2`): grid/levels, initial data (flat, punctures,
      study kinds passed through), gauge (incl. harmonic shift, pre-collapsed lapse), evolution, observers;
      errors name the section; unknown keys rejected.
- [x] 6x-c. Format-2 runner (`runner::{build, validate, describe, run}`) and `nr-run check|run` dispatch by format:
      levels centred on `centre` (`Refined::new_centred`), flat / Brill–Lindquist / Bowen–York (solved per level)
      data, punctures refused on grid points, observers constraints/adm/horizon/track/psi4, one HDF5 file (rewritten
      every 5 min and at the end). Horizon searches that cannot fit are refused by `check`. Format-1 output
      byte-identical. *Checkpoints added 11 Dec (6x-e): whole state incl. observers and output; stop+resume equals a
      straight run bit for bit; other run files refused; removed after completion.*
- [x] 6c. **Released 12 Dec 2026, 14:07: 0.4.0 on crates.io (five crates), tag v0.4.0; 197 tests pass.** 0.4.0, the fluid on the GPU (user decision 12 Dec; chosen first among the open items). Items: (1) kernels and
      bit-for-bit tests against the processor; (2) AMD (HIP) check; (3) GPU example and speed; (4) guide, website,
      changelog; (5) open question for the user: GPU runs from run files (nr-run has no GPU path yet); (6) publish.
      *(1) done 12 Dec: `gpu/src/fluid.cu` + `fluid.rs`: GpuFluid (fixed spacetime) and GpuFluidZ4c (coupled through the
      matter interface: the stress-energy in 11 extra fields, Z4c kernels unchanged); GF1 (6 steps) and GF2 (4 steps,
      fluid and Z4c) 0 values differ on the RTX 4090. All device functions inlined (the AMD stack lesson).*
      *(3) done 12 Dec: example `tov_oscillation_gpu` (cowling|z4c|ccz4), output identical character for character to
      the processor runs (21 lines to t = 20, both modes); 10.7 ms per step coupled, 3.0 ms Cowling (n = 49, RTX 4090
      shared with production) against 431 / 128 ms on the laptop's 8 threads: about 40×.*
      *(2) done 12 Dec: MI300X (rented) passes GF1–GF3 bit for bit. (5) done 12 Dec (user: in 0.4): `[evolution] device = "gpu"`
      for stars; nr-run supplies the stepper; GF3 run-file output equal to the processor's, also resumed (RTX 4090, MI300X).*
- [x] 6d. 0.5.0 "black holes on the GPU" (released 13 Dec 2026), scope decided by the user 12 Dec: (A) mesh refinement on the GPU (3b):
      prolongation/restriction, buffer zones, per-level time stepping in kernels, bit for bit against the processor;
      (B) boxes that follow the punctures in run files (3c); (C) `device = "gpu"` for every run kind (black holes,
      benchmarks), not only stars; (E) the horizon finder near the critical separation (common horizon found as soon
      as it exists). Then 0.6: the orbiting binary (2g) as the showcase. Estimate about 6 days of work.
      (F) added by the user 12 Dec: `nr-farm` published with 0.5: reviewed for general use (no assumptions about our
      machines), README, guide chapter "Running on several machines", tests; 3y-5 (verification by duplicates) with 0.6.
      *(F) done 12 Dec: own README, publish on, VPN scripts take NR_VPN_NAME / NR_VPN_CONTACT / NR_VPN_SERVER, clearer error
      outside a git repository, guide chapter; tests pass; packages cleanly. At release: publish without `--exclude nr-farm`.*
      *(A) done 12 Dec: `gpu/src/refine.cu` + `refine.rs`, GpuRefined: levels on one stream sharing the compiled Z4c kernels;
      band fill with the host's own stencil weights, injection, RK4 in the processor's order; moves through the processor
      objects. GR1 (3 levels, NewRad, moved 3×, resumed): 0 of 1.6 M values differ. Two punctures, n = 65, 4 levels:
      0.58 s per coarse step on the RTX 4090 against 28.8 s on the laptop's 8 threads (24.0 s on 16 threads of the GPU
      machine): 40–50×, 0 values differ (example refined_speed).*
      *(C) done 12 Dec: `[evolution] device = "gpu"` for every package kind (flat, punctures, tov); the runner's
      RefinedStepper downloads only what it reads (β every step for tracking, level 0 every step for a Ψ₄ flux, all for
      observers and checkpoints). GR2: a puncture run file with every observer equals the processor's bit for bit, also
      resumed.*
      *(B) done 12 Dec: `[grid] follow = k` (puncture k) or `"mean"`, `follow_from`; `Refined::try_follow` checks that every
      moved level stays inside its parent (an error, not a panic); on the GPU a move goes through the processor objects.
      GR3: a puncture off the box centre, the finest box moves on the first step; horizon, track and constraints equal
      to the processor's bit for bit; M_irr 0.9995. Example h5dump (print an HDF5 output as CSV).*
      *(E) done 12 Dec: `horizon::find_common_horizon` (ellipsoid starts along the punctures' axis, warm start
      from the last surface, kept in checkpoints NRCKPT03), stall abort, rejection of surfaces with max |Θ| > 1.0.
      Validated against an independent solver on Brill–Lindquist data (separations 0.5/0.7/0.76). Head-on on the GPU
      (`benchmarks/runs/black_holes/head_on_gpu.toml`, 2463 s): common horizon from t = 6.0 (M_irr 0.9557) at every
      output to t = 20, no failed searches, no spurious surfaces; M_irr 0.9987 from t ≈ 12.*
- [x] 6e. **Released 13 Dec 2026, 22:00: 0.6.0 on crates.io (six crates), tag v0.6.0; 220 tests on the laptop, the GPU suite
      20/20 on an H100.** "Orbiting binaries": 2g, 2i, 2j, 2k, 3w-a, 3v-a, 6x-f, 6x-g, 7k, 7l and the Bowen–York box fix;
      publishing pre-approved by the user. Study 3 on the website.
- [~] 6x-f. Run-file format policy (user decision 13 Dec 2026, distribution plan D10). Format 1 frozen. Future formats: one runner for the newest format; per bump an upgrade step N−1→N applied
      in memory on read; `nr-run convert` writes the upgraded file; the repository's run files converted in the
      release that introduces N; run-file copies in results never rewritten.
      *Done 13 Dec: policy in the guide (run-file reference, "Format versions"), format 1 marked frozen, test `every_repository_run_file_parses` (every format-2 file under benchmarks/runs and
      studies). Open until format 3: the upgrade-step mechanism itself (nothing to upgrade yet).*
- [x] 6x-g. Extensions, called study plugins until 16 Dec 2026 (renamed by user decision D20: trait `numerical_relativity::extension::Extension`, `roemer extensions`, `[package.metadata.roemer] extensions`, `builtin_extensions`, Python `nr.extensions()`; the step-1 record below keeps the names of the time). (User decision 13 Dec 2026, option 1 of three: compiled-in plugins; rejected: loading shared libraries at run time (no stable Rust ABI, unsafe), separate `nr-run-<kind>` programs (whole runs only)). Step 1: the trait `numerical_relativity::plugin::StudyPlugin` (claims/check/run/convert), nr-run as a library (`main_with(args, plugins)`, `builtin_plugins()` from cargo features), tested by nr-run's tests/plugin_features.rs (builds nr-run with every plugin feature listed in `[package.metadata.nr-run] plugins`). Step 2 (scheduled for 1.0 by the user, 15 Dec 2026, as part of the stable interface): plugins also provide format-2 kinds (initial data, sources, observers). Step 3 (D21, user 16 Dec 2026): step 2's pieces designed C-ABI-ready (plain data, a narrow surface), so that loading extensions at run time (C ABI + a loader, GPU kernels as source text) can follow in 1.x; crABI if it is stabilised. (Plugins are called extensions from 0.9, D20.) extensions that add pieces to run files: an initial-data kind, a source, an observer.

## 3v. Performance (user decision 13 Dec 2026)
Optimisations must not hurt readability or the clean architecture; results stay bit for bit between GPU and processor
(no fast-math, no fused multiply-add, no lower precision). Measured first: the Z4c kernel follows FP64 throughput
(GP4: H200 4.2, A100 8.8, B300 16.0, RTX 3090 30.8 ns per point), so consumer cards gain only from fewer operations.
- [x] 3v-a. A per-phase timer in the runner (evolution, observers, checkpoints, output) and a profile of a binary run
      on the RTX 4090 (Nsight Systems): where the time goes, launch gaps between small kernels.
      *Timer done 13 Dec: `runner::PhaseTimes` (download, evolution, observers per kind, Ψ₄ flux, checkpoints, output,
      tracking and moving boxes), logged at the end and stored as the output attribute `timing`; refinement runs only
      (the fluid runner not yet).*
      *First measurement 13 Dec (R1 to t = 30 on the 4090 next to production): evolution 56.6%, tracking and moving
      boxes 28.1% (every box move downloads the whole state to the processor and uploads it again), downloads for
      observers 7.7%, horizon 4.4%, constraints 1.5%, waves 1.3%. Nsight Systems: its report importer is missing on
      the GPU machine (needs the full package, sudo), so launch gaps are not measured yet.*
- [x] 3v-b. *Done 13 Dec, merged into main (branch perf/multigrid-3v-b) (MG-preconditioned CG: 13–15 iterations against 163–512 for CG,
      4.7× faster at n = 129); merged after the 0.6 release (it changes the Poisson API).*
      Multigrid for the Poisson solve (initial data: CTT, Bowen–York): multigrid-preconditioned CG next to plain
      (the fluid runner not yet). Profile: next, on a binary run on the 4090.*
- [x] 3v-b. Multigrid for the Poisson solve (initial data: CTT, Bowen–York): multigrid-preconditioned CG next to plain CG, converging to the same tolerance. *Done 13 Dec: `solver/src/multigrid.rs` (one symmetric V-cycle of the 2nd-order Laplacian as the preconditioner of CG on the 4th-order one: red–black Gauss–Seidel, trilinear transfers, coarsening ⌈N/2⌉ so any n works) and `poisson::PoissonMethod` {ConjugateGradient, Multigrid (default)}; Bowen–York uses multigrid. Gaussian, tol 1e-12: CG 163/249/335/512 → MG-PCG 14/14/14/13 iterations at n = 33/49/65/97, |φ_MG − φ_CG| ≤ 1.5e-13; a degree-5 polynomial is reproduced to 1.5e-13; n = 129 free space, tol 1e-13: CG 451 it 6.1 s, MG-PCG 15 it 1.3 s (laptop, 8 threads).
- [x] 3v-c. If 3v-a shows launch gaps: CUDA/HIP graphs or one launch per level for the refinement boxes (same
      arithmetic, bit for bit).
      *Closed 14 Dec without change (measured, user agreed little to gain): a short R1 run on the RTX 4090 (7 levels of 81³,
      boxes of 45³ per puncture) keeps the GPU at a median 100% and a mean 90% busy during evolution, and the dips match the
      phase timer's state downloads (7.7%) and wave observer (3.1%), which are processor work, not launch gaps. CUDA/HIP
      graphs could gain at most a few per cent here.*
- [x] 3v-e. *Done 13 Dec, merged into main (branch perf/gpu-follow-3v-e); GPU tests on the 4090 pass bit for bit (GR5: 35 moves on the
      device, no transfers; GR6 with 2 merges through the processor; GR1-GR4 unchanged); merged after 0.6.* Moving boxes on the GPU (from 3v-a: 28% of a binary run is spent moving boxes through the processor):
      shift a box's data on the device by whole parent cells and fill only the new layers from the parent, merge
      chains on the device; bit for bit as now (the same values end up in the same places). Candidate for 0.7.
- [x] 3v-f. Cheaper horizon diagnostics (from 3v-a: the horizon observer took 28–46% of the R1 runs): the 3-Ricci for the
      AKV only near the surface instead of on the whole level, AKV and multipoles at a lower cadence than M_irr, no
      repeated searches once a horizon is lost. Same values where computed.
      *Done, GPU tests passed on the RTX 4090 14 Dec (GP14 bit for bit, 23/23; RK4 step 1.05× faster there, FP64-bound) 13 Dec on a branch: `GpuRefinedTree::follow` shifts boxes on the device (kernel
      `rf_shift` in gpu/src/refine.cu: kept points copied, new layers by `rf_interp` with the stencils of the new
      position, as `RefinedTree::shift_box`); the processor tree gets the layout only (`plan_follow`,
      `move_layout`; CPU test `planned_moves_equal_follow`). Follows with merges keep the download/follow/upload
      path (rare; a device merge would need a new box buffer and a three-source fill: not worth it yet). Runner via
      the new `RefinedStepper::follow`. GPU tests GR5 (wandering chains, every move on the device, no whole-state
      transfer) and GR6 (GR4 through `follow`: one download/upload per merging follow) to be run on the GPU.*
      *Done 13 Dec on branch worktree-agent-adaa434555ecee7bd (for 0.7). Profile (laptop, test `horizon_observer_timing`, R1-like cases at
      h = 1/16 and 1/32): the search is the cost, not the AKV. Boosted Bowen–York puncture: flow 2.7 / 2.0 s, spin
      0.01 s, AKV and multipoles 0.04 s (the 3-Ricci was already only at the interpolation stencils, 64 points per
      node, not on the level); common horizon (Brill–Lindquist, separation 0.7, l_max 8) from ellipsoids 22 s; a
      failing common search (separation 2) 94 s. Inside the search the grid values were recomputed at every
      evaluation of Θ, and the surface's Y_lm (25 shape evaluations per node for ∂F, ∂∂F) recomputed their
      normalisations. Now `horizon::GridSampler` computes γ, K, ∂γ (and 3-Ricci) once per grid point and search,
      `real_ylm_all` runs one recurrence per m with tabulated normalisations, the nodes are evaluated in parallel.
      Same arithmetic in the same order: every reported number of the four cases (coefficients, area, M_irr, residual,
      spin, AKV, multipoles) is identical bit for bit (one thread, since the Bowen–York solve's parallel dot
      products are not reproducible between runs); a test requires the batched Y_lm to equal the old ones bit for
      bit. Processor time (one thread, laptop loaded by other jobs): 8.7 → 1.35 s, 6.2 → 1.05 s, 80 → 9.2 s,
      342 → 56 s (6–9×), AKV 0.15 → 0.03 s; the nodes also run in parallel (its wall-clock gain not measured: the
      laptop was loaded by other jobs). A failed common search is retried only once the separation has fallen below `retry_shrink` (default
      0.9) times that of the failure; once found, every output as before (checkpoint format 05 keeps the state). In
      R1 (track data in studies/orbiting-binary/results/binary_r1.h5) this skips 2 of the 7 failing searches before the common horizon at
      t = 162 and delays nothing (the plunge shrinks the separation by more than 10% per output). No `akv_every`
      key: the AKV is 1–3% of a search, not worth a key.*
- [x] 3v-d. RK stages fused into the end of the right-hand-side kernel (one or two fewer memory passes per stage;
      same operations in the same order), for memory-bound data-centre cards.
      *Done 14 Dec, merged after the GPU tests on the RTX 4090 (23/23; GP14 fused = unfused = processor bit for bit; RK4 step 195 → 185 ms at n = 149, 1.05×, the 4090 being FP64-bound): kernels `z4c_rk4_interior` and `z4c_rk4_band` (gpu/src/z4c.cu)
      compute k = rhs(x) at a point and write acc and the next stage y0 + c·k there (the last stage
      y0 + (dt/6)(acc + k)), the operations of the former axpy kernels in the same order; `GpuZ4c::rk4_stage`
      reads u and writes r, then swaps them (the first stage keeps the start state as y0 by a swap, no copy), so
      no launch writes a buffer it reads. The NewRad band gets the interior rhs at its clamped neighbour from a
      face buffer (nf × 6m²) written by the interior kernel, no recomputation. Used by `step_rk4` and by every
      level/box of `GpuRefined` and `GpuRefinedTree` (interior only below level 0); `rf_set`/`rf_acc_add` removed,
      the box shift builds into r and swaps. Memory passes per step 31 → 17 arrays. LSRK already fused (its band
      code now shares `band_rhs_point`). Tests to run on the GPU: GP14 (fused vs the former path kept in the
      tests, every value bitwise; vs the processor; vacuum Sommerfeld/NewRad, CCZ4, Einstein–Maxwell), GP4 (RK4
      step before/after at n = 149), GP3, GP6, GP9, GP10, GR1–GR6 unchanged.*
- Not planned unless a profile asks for it: shared-memory stencil tiling (a separate kernel variant), reordered
  arithmetic in the right-hand side (changes rounding against earlier versions: a deliberate decision first).

## Version plan — PRELIMINARY (user request 12 Dec 2026)
Every open item packaged into a release, each paired with studies that substantiate it. Preliminary: content and
order stay open until a version is released; revise freely as results come in. The website roadmap shows the same
plan (`data/versions.json` in the website repository is the source; keep both in step). 3z-c was rejected by the user (12 Dec), so every open item is assigned.

- **0.5 Black holes on the GPU** — items 6d. Mesh refinement on the GPU, boxes that follow the black holes, every run file on the GPU, the common-horizon search, the run farm nr-farm.
  Studies: Collapse and migration of an unstable neutron star (under way); head-on collision of two black holes on the GPU.
  *Study 2, 14 Dec: collapse runs no longer stop inside the black hole (h = 0.25 at t = 54–62, h = 0.125 at 58.5).
  Diagnosis: the fluid failed first (a state subluminal at its point was superluminal in the face-averaged metric
  next to the puncture, NaN fluxes), the spacetime was smooth. Fix: hydro-excision, `[evolution]
  fluid_excision_lapse` (default 0.2): inside the apparent horizon found by the horizon observer, the fluid where
  α < 0.2 or whose recovery fails is held at the atmosphere (AthenaK; Thierfelder et al. 2011; GR-Athena++), CPU and
  GPU bit for bit (GF4 to run on the 4090). collapse_vm005_h025 on the processor: identical to t = 41 (first horizon),
  then completes to t = 80 instead of stopping at 54.3. To do on the 4090: GF4, rerun collapse_vm001_h0125_box12,
  record the star case of the release test after t = 55.*
- **0.6 Orbiting binaries** — items 2g, 2i, 2j, 2k, 3w-a, 3v-a, 6x-f, 6x-g, 7k, 7l. Released only after the R1 series at all three resolutions (user decision 13 Dec: convergence, not two points). Publishing pre-approved by the user (13 Dec, evening) once the R1 series is analysed, all tests pass (laptop and the 4090) and the docs are updated; any failed check or unexpected convergence goes back to the user first. One moving chain of boxes per black hole, an equal-mass binary through merger and ringdown, all Ψ4 modes with extrapolation and the strain, horizon spin and multipoles.
  Studies: Equal-mass binary against catalogue waveforms; ringdown of the remnant against perturbation theory; final mass and spin against the radiated energy and momentum.
- **0.7 Precise initial data and speed** — items 2l, 3v-b, 3v-e, 3v-f, 3v-d, 2g-b, 2g-c, 7h (user decision 13 Dec, evening; 2g-c and 7h 14 Dec), 6r (release integration test, user decision 13 Dec). Spectral-accuracy binary initial data with momenta and spins, multigrid for the initial-data solves, refinement boxes moved on the GPU, cheaper horizon diagnostics, fused RK stages; the merger-time offset of R1 against Brügmann et al. understood. (7c taken out by the user 14 Dec: the first attempt left more constraint violation than the radiative boundary on the cube; branch exp/cpbc-7c; retried later with summation-by-parts and penalty terms, with 7b.)
  Study (user decision 13 Dec): recoil kicks of unequal-mass and spinning binaries; the magnetic-field and high-energy head-on studies move to 0.8.
  GPU budget (user, 13 Dec): about $25 in total for the kick study, any GPU type: coarse runs on the RTX 4090 next to
  production, finer runs rented by cost per run (hourly price × GP4 ns per point, e.g. community RTX 4090 $0.34/h ×
  13.3 ns); the user is asked before each batch with its price.
  Studies: Unequal-mass and spinning binaries and their recoil kicks; a spinning black hole in a uniform magnetic field; high-energy head-on collisions.
- **0.8 Adaptive refinement and tools** — items 3d, 7f, 7i, 3y-5, 7d, 3w-b, 3v-c (7d, 3w-b, 3v-c moved from 0.7, user decision 13 Dec; 3y-6 moved to 1.0 with 4a, 14 Dec; 7h moved to 0.7, 14 Dec). Refinement by an error criterion and by tags set by users and matter models, a Python interface, duplicate-run verification across machines.
- **0.8.1 BSSN** — 2g-b: BSSN as a fourth scheme (CPU and GPU bit for bit), R1 in the paper's own formulation (user decision 14 Dec: 0.8 goes out without it).
  Studies: Scalar-field collapse through the critical threshold (scaling and echoing).
- **0.9 Neutron-star mergers** — items 5d, 5e, 5f, 5g, 5l. Higher-order fluid numerics, piecewise-polytropic and tabulated equations of state, fluids on refined grids, binary neutron-star initial data from standard solvers, tracer particles. (user decisions 14 Dec: imported initial data; piecewise polytropes + thermal part, tabulated EOS to 0.10; order 5f, 5d, 5e, 5g, 5l, then a benchmark merger study.) Benchmark (user, 14 Dec): Γ = 2, 1.515 + 1.515 M☉, LORENE G2_I14vs14_D4R33_45km (Cook et al. 2023; Bernuzzi et al. 2014; Doulis et al. 2022; CoRe BAM:0027).
  Studies: Binary neutron-star merger: remnant, delayed or prompt collapse, ejected mass.
- **0.10 Magnetic fields and neutrinos** — items 5c, 5h, tabulated equations of state (from 5e, user 14 Dec). Ideal general-relativistic magnetohydrodynamics with its standard tests; neutrino leakage, then two-moment transport. (user decisions 14 Dec: constrained transport for ∇·B = 0 on the cell-centred refined fluid; M1 transport in 0.10 itself, after leakage; order: tabulated EOS, GRMHD, leakage, M1, then a frontier study chosen from checked candidates.) Also (user, 14 Dec): a FUKA importer (initial data of the frontier study), out-of-core evolution for refinement trees (hybrid: the finest boxes on the card, the rest streamed from host memory; Z4c, fluid, MHD, M1; bit for bit) so the study runs on one RTX 4090 with 128 GB of RAM, and the frontier study Wen, Kalinani, Chabanov, Campanelli, Ciolfi & Zlochower 2026 (arXiv 2605.30548), model 0000: 1.35 + 1.35 M☉, SRO APR table, confined poloidal field, gray M1; compare magnetic energy, eruption time, ejecta by region (with Ye not capped at 0.5), f₂; offered to the authors (D16). Rental only after a measured test run and the user's go. When the study runs on the RTX 4090 (user, 14 Dec): say so prominently in a news item, a forum post and on the study page: the hardware (one RTX 4090, a PC with 128 GB of RAM: commodity hardware anyone can buy), the wall-clock time, and that it reproduces a result made on supercomputers. Out-of-core design (user, 14 Dec): RAM as the second tier first; built so that an NVMe tier for the coarsest levels can be added; measure during the first test run how much the coarse levels write per hour (iconia: 2 × Kingston NV2 4 TB, a budget drive: sustained writes and endurance to check against Kingston's specification) before deciding on the disk tier.
  Studies: A magnetised merger remnant and its outflows; neutrino-driven winds and the composition of the ejecta.
- **0.11 Fundamental fields and beyond general relativity** — items 5k, 7g (5i boson stars and 5j Proca stars moved to 0.10 by the Author's decision of 18 Dec 2026). Complex scalar and massive vector fields as built-in matter, scalar–Gauss–Bonnet type gravity, expanding cosmological backgrounds.
  Studies: Boson-star stability and collisions; superradiance around spinning black holes; scalarised black holes; inhomogeneous cosmology.
- **0.12 Waveforms at null infinity** — items 2m, 7j, superradiance (from 5j), memory; 2n moved to 0.11, **2o (matching) moved after 1.0** (the Author, 19 Dec 2026). Cauchy-characteristic extraction as the standard route to null infinity; hyperboloidal slices with moving excision as an experimental option that does not block the release; superradiance of scalar and Proca fields around spinning black holes; memory from Ψ₄ and the news. Also (the Author, 20 Dec 2026): the `fields` observer for cosmology runs (planes of the density contrast and of a gravitational-wave component; results unchanged bit for bit), then a film for Study 6 (D40); the boson-star head-on at Helfer et al.'s coarsest resolution. Studies: Gravitational-wave memory; long ringdowns and tails measured at null infinity.
- **1.0 Scale and new methods** — **Performance of isolated and binary black holes at a finest spacing of about 0.004 M, measured once several GPUs work (January 2027, D56).** items 4a, 4b, 4c, 3y-6, 7e, 7b, 7c (7a, the Galerkin discretisation, moved to after 1.0: the Author, 22 December 2026). Several GPUs and machines in one run, task-based parallelism with load balancing, a discontinuous Galerkin discretisation, the generalized harmonic formulation, scaling measurements; a stable interface.
  Studies: Long, high-accuracy binary waveforms for many orbits; a parameter survey run across volunteer machines.

## 6. Releases
- [x] 6a. **Released 12 Dec 2026, 02:41: 0.2.0 on crates.io (five crates), tag v0.2.0.** Scope decided by the user 11 Dec: CCZ4/Z4cc IN 0.2; the HIP (AMD) backend OUT of 0.2 (until it has run on
      hardware); fluids in 0.3. Their code already in the crates goes behind non-default features for 0.2 and is
      listed in the changelog as not part of the release. Estimate given 11 Dec: about 14–15 Dec, then the user's
      go-ahead to publish.
      **User approved publishing 0.2 (11 Dec, 22:47)** once the ρ = 4 benchmark runs (paper settings) and the head-on
      rerun (common horizon) are done and recorded: publish then without asking again.
      0.2.0 when items 1, 2a–2e and run-file format 2 (centred boxes; one HDF5 file per run via `hdf5-pure`) are done (ask the user before publishing): CHANGELOG, guide,
      crates.io, website, Zenodo DOI (once the user has enabled Zenodo).

- [x] 6b. **Released 12 Dec 2026, 12:51: 0.3.0 on crates.io (five crates), tag v0.3.0; includes the HIP backend (RX 9070 XT passed).** 0.3.0, scope decided by the user 12 Dec: fluids on the CPU, uniform grids; HIP if the RX 9070 XT test passes by
      then; fluids on the GPU in 0.4; fluids with mesh refinement later. Items: (1) TOV equilibrium convergence (h = 0.125
      running); (2) the radial F-mode frequency against published values, Cowling and full GR; (3) the shock-tube value
      confirmed against Martí & Müller; (4) fluids in run files and nr-run (matter kind "fluid", TOV data, EOS, HDF5
      fields); (5) guide chapter "Fluids", website, changelog; (6) remove the unstable-fluids gate, tests, publish.
      Estimate: about 3–4 days of loop work plus compute (the oscillation runs are the long pole).
      *Item 3 done 12 Dec: an exact SRHD Riemann solver (benchmarks/tools/srhd_riemann_exact.py) gives for Martí & Müller's
      problem 1: v* = 0.7139903, shock speed 0.8283727, p* = 1.447686, shell density 5.0706 (the literature's 0.714 / 0.828);
      the 1D test now asserts against it (peak 0.719 at the coarse test grid, 0.7% overshoot at the shell edge).*
      *Item 2 started 12 Dec: `tov_oscillation` example and `benchmarks/tools/tov_frequency.py`; runs queued on the farm
      (Cowling h = 0.5 to t = 1000, h = 0.25 to t = 600; Z4c h = 0.5 to t = 1000). Targets for this star (K = 100, Γ = 2,
      ρ_c = 1.28e-3), as cited in arXiv:1011.3010 sec. 3: F-mode 2.706 kHz in Cowling and 1.458 kHz in full GR (mode
      calculations); that paper's 3D measurements 2.684(40) and 1.440(50) kHz.*
      *Item 4 done 12 Dec: run-file format 2 has `[initial_data] kind = "tov"` (k, gamma, rho_c, rho_atm; one level,
      star at the centre; the box must hold 1.2 × the isotropic radius), `[evolution] cowling`, and the observer `fluid`
      (t, ρ_c, ρ_max, rest mass, α_c) into the HDF5 output; `run_with` has a fluid branch with its own checkpoints (grid,
      conserved and primitive variables): a resumed star run equals a straight one bit for bit (test, coupled and
      Cowling); `nr-run check` describes star files; nr-run passes the feature through.*
      *Item 2, first result 12 Dec (Cowling, h = 0.5, n = 49, to t = 1000, spectrum from t = 50): F = 2.567 kHz (reference
      2.706, −5.1%), H1 = 4.271 kHz; central density drifts +3.7% over the run, rest mass −0.1%. Low frequencies are
      expected at this resolution (16 points across the radius); h = 0.25 decides the convergence.*
      *Coupled to Z4c (h = 0.5, to t = 1000): F = 1.457 kHz (reference 1.458), H1 = 3.598 kHz; stable, rest mass to 0.1%.
      Caution: better agreement than the Cowling run at the same grid, and the window's frequency resolution is 0.21 kHz
      (peaks interpolated): needs the convergence series before it counts as validated.*
      *Convergence 12 Dec (spectra from t = 50; Cowling to t = 1000 except h = 0.25 to 600):
      Cowling F = 2.567 / 2.624 / 2.686 kHz at h = 0.5 / 0.375 / 0.25 (reference 2.706: −5.1%, −3.0%, −0.7%);
      Cowling H1 = 4.271 / 4.362 / 4.463 (reference 4.547: −1.8% at h = 0.25); monotone, about first order (the
      star's surface limits it; a three-point extrapolation gives 2.77 and 4.61, +2.5% and +1.5%, fragile with
      this frequency uncertainty). Coupled to Z4c: F = 1.457 / 1.472 kHz at h = 0.5 / 0.375 (reference 1.458:
      −0.1%, +1.0%). At the finest grids both within 1% of the mode calculations, comparable to the 3D codes of
      the literature (2.684 and 1.440 kHz in arXiv:1011.3010). TOV equilibrium (item 1): ρ_c drift to t = 20 of
      3.2% / 1.8% / 1.24% at h = 0.5 / 0.25 / 0.125 (coupled): converging, below first order (surface).*
      *Added by the user 12 Dec: CCZ4 cross-check, the same star with CCZ4 (κ₁ = 0.02 as Z4c), h = 0.5 to t = 1000 queued.*
      *CCZ4 cross-check done 12 Dec: F = 1.439 kHz (Z4c 1.457, reference 1.458, 3D codes 1.440 ± 0.050), H1 3.608 (Z4c 3.598);
      ρ_c equal to 1e-5 at t = 10; both stable to t = 1000, rest mass to 0.1% (CCZ4 drifts slightly less: max |Δρ_c| 12.2%
      against 14.6%). The formulations agree within the truncation error of this grid.*
- [x] 6r. Release integration test (user decision 13 Dec 2026): before every release, a few real simulations end to
      end — run file, initial data, evolution on the GPU, refinement boxes moving and merging, horizon finder, wave
      extraction, analysis — compared with stored reference values within tight tolerances, to catch regressions the
      unit tests cannot see. One case per study at coarse resolution, under about 3 h on an RTX 4090: the R1 binary
      (binary_r1.toml, ~2 h), the unstable star's collapse (collapse_vm001_h025_box12.toml, ~15 min), the head-on
      collision on the GPU (head_on_gpu.toml, ~30–40 min). Part of the release checklist (HANDOVER.md, "Releases").
      *Done 13 Dec (references to record on the GPU): `nr-run/tests/release_regression.rs` (`#[ignore]`d; table of
      quantity, reference, value, difference, tolerance; NR_REGRESSION_RECORD=1 records, NR_REGRESSION_CASES picks,
      NR_REGRESSION_OUTPUTS measures existing outputs), `benchmarks/regression/reference.toml` (definitions,
      tolerances with reasons: 1e-5 relative for R1, whose Bowen–York data come from a CG solve with parallel sums;
      1e-6 for the star and head-on; the exact output sample for times), `benchmarks/regression/run.sh` (keeps the
      log), guide section in validation.md. `nr-run waves` factored into `nr_run::analyse_waves` (output unchanged).
      R1 references recorded from binary_r1.h5 (current code; they reproduce χ 0.68744, M_H 0.96009, J_akv 0.63366,
      peak 213.60, E_rad 3.414489e-2, J_z 0.2459440, common horizon 162.0); star and head-on "to be recorded" on the
      4090, with values of the older outputs (12/13 Dec, 0.4.0 code) as `proposed`. Plumbing proven on a tiny CPU run
      (test `plumbing_on_a_tiny_cpu_run`).*
## Log
- 29 Dec 2026, 00:45: this log has been kept in `coordination.md` and the test records since 0.14. Published since: 0.14.0 (23 Dec), 0.15.0 (25 Dec), 0.16.0 (26 Dec), 0.16.1 (27 Dec), 0.17.0 (28 Dec); the plan of the version under way is `plan_0.18.md`.
- 2026-12-22 11:54: D55 (the Author): 0.14 is verification work on the iconia session, with several GPUs started in parallel on the laptop right after 0.13; several GPUs ship in a 0.x version.
- 2026-12-22 11:42: the Author pre-approves publishing 0.13 as soon as its tests pass (card tests, both integration runs, the release branch's suite); superradiance ships as its second run decides.
- 2026-12-22 10:27: frontier G2 stage B done: 18.03 ms (mark 17.6 ± 0.5) after 6.65 orbits (mark < 6.5): G2 still fails, narrowly; the coarse grid explains most of the late merger (verification/frontier-bns/results/g2_stageB). Rental $22.74, pod deleted, balance $748.37.
- 2026-12-22 06:40: frontier B2 on a rented secure H100 (RunPod pod pzviq17bk1pmae, $4.39/h, started 05:14 local); 12.1 s per unit; the Author raised the limit from $20 to $25 (automatic stop moved to 10:44 local).
- 2026-12-21 19:45: 0.12.0 PUBLISHED (crates.io six, PyPI two, tag v0.12.0 fb42bdf, website). Release checks: GPU suite 113/113, golden 19/19, integration 17/17, suite 740+136. The live verification pages checked (D51). Tag CI's Clippy job will report the approx_constant lint in a CCE test (fixed on main).
- 2026-12-21 15:14: the Author pre-approves deploying the three verification films (scalar-Gauss-Bonnet hole, Proca star, boson star) to the website when they are ready, and the website's verdict fix.
- 2026-12-21 14:28: D49 (the Author): the website's menu, nine items, 'Independent Verification' with one subpage per piece of physics, 'Scalability and performance' with the Supported GPUs table.
- 2026-12-21 14:26: D48 (the Author): reproductions move from Studies to Verification; Studies keeps open questions; no study numbers, names only; old addresses redirect.
- 2026-12-21 14:21: D47 (the Author): the Verification page names the paper(s) behind each piece of physics and gets one subpage per piece with the detailed results; several papers per piece queued for after January 2027; the place of benchmark studies under discussion.
- 2026-12-21 14:18: the Author pre-approves publishing 0.12 as soon as its tests pass (card tests on 14c5c29, the integration test, the release branch's suite).
- 2026-12-21 14:16: D45 (every passed comparison leaves an automated test; the page says which are covered) and D46 (Verification page opens with independent correctness verification; new Scalability and performance page; 'domain decomposition'), the Author. Drafts after 0.12 is published.
- 2026-12-21 13:57: boson-star head-on M/11.5 step failed at t = 158: refinement boxes don't follow boson stars (tracking only follows punctures). Decided under pre-acceptance: 0.12 ships the head-on as not run, with the cause as a limitation; boson-star tracking for 0.13 (test first). 0.12 card tests started on main 14c5c29.
- 2026-12-21 13:31: decided under the Author's pre-acceptance (0.12): counting the fluid fall-back in the log moves to 0.13 (it touches GPU code and would need new card tests; 0.11's limitation line stays in 0.12). 0.12 release preparation started (branch release/0.12).
- 2026-12-21 09:37: D44 (the Author): after 0.12, a small 0.13 (D43, memory, superradiance, Study 5 page; about 1.5-2 days of agent time), then multi-GPU for the performance numbers due in January, then moving excision.
- 2026-12-21 08:50: D43 (the Author): 0.13 tidies numerical-relativity-gpu's root (low-level items into `raw` or private); Breaking, with an old→new list.
- 2026-12-21 05:18: 0.12's CCE gate PASSED (stage A, full window, criterion fixed beforehand): against SXS:BBH_ExtCCE:0001 the (2,2) mismatch of the strain rebuilt from the news 6.5e-4 / 2.0e-4 (r = 30 / 50), news 8.9e-5 / 1.4e-4, worldtubes agree to 2e-4, ringdown omega +0.01 % / -0.22 %, gamma -4.8 % / -3.8 %, memory growth 0.93 / 0.97. On the way three defects of the characteristic evolution were found and fixed (the filter on H only; the volume's angular derivatives without the Jacobian to constant Bondi radius; record modes above the filter), each with a test that failed before. Merge into main after the branch's suite.
- 2026-12-21 01:20: 2m (CCE) second defect (plan section 10): boundary and gauge formulas checked against Moxon et al. 2020 and SpECTRE's source (they agree); the off-centre case is a frame boost ∝ M d/R², but its second-order effects grow (settling test fails its pre-set mark, kept and ignored); SpECTRE's unit-sphere renormalisation tried, no effect; even φ grid made the default; stage 0 again: every start fails. Proposal: test the ranked candidates on the processor next.
- 2026-12-21 00:50: 2m (CCE) diagnosis (section 9 of plan_cce_gate.md): cause of the growth found and fixed (the angular filter acted on ∂_u J only; J's top modes froze); test fails on the old scheme, passes now; stage 0 again: no runaway, but the rule still fails at every start; a second defect found (off-centre mass: inertial-time rate ∝ M d/R², resolution independent), open; even φ grid removes the parity witness. Proposal: find the second defect with its known-answer test before any run.
- 2026-12-21 00:27: decided under the Author's pre-acceptance (0.12): (1) the frontier G2 stage A compares against a coarse run of the SAME build and physics (field and M1 off), run first on iconia's card, free; the import's tau <= 0 surface cells appear on both grids in proportion to the points. (2) Superradiance ships in 0.12 as experimental, not validated: growth rate -7.3 % against Dolan 2018 at h = 0.05M (5 % missed), omega_R +0.002 %; at h = 0.025M a growth near the excision surface faster on the finer grid (closure, not physics) stopped the finer run by its rule. Fix later with the excision closure for spinning holes (comoving shells).
- 2026-12-20 23:55: website (the Author approved, after Search Console reported 'Blocked due to access forbidden (403)'): addresses that don't exist answered 403 (private S3 bucket behind CloudFront). Now: CloudFront function ns-index-rewrite (viewer request: folder addresses serve their index.html), custom error responses 403 and 404 → /404.html with status 404 (cached 300 s), and robots.txt, sitemap.xml (67 pages, written by deploy.sh via build/sitemap.py) and favicon.ico at the root. Checked live: pages 200, removed pages 404, folders 200. The distribution's previous configuration is saved in ~/fr_xfer/cloudfront_E25TF7XESKX9OZ_before_20261220.json.
- 2026-12-20 23:11: 2m (CCE) stage 0 (re-extraction with --t-start 40/60/80, run on iconia): no start time passes the stopping rule; finding: the characteristic evolution's error grows with u on binary data (symmetry-forbidden odd-m modes 1e-4 → 0.29 by u = 240 from t = 0, to 10–20 for later starts; T = 60 at r = 30 blew up at u = 243). Proposed: no stage A; diagnose on the processor (du, l_max, radial; long known-data tests; the odd φ grid's aliasing), fix with a failing test, then stage 0 again.
- 2026-12-20 22:42: 2m (CCE) gate on feat/cce-gate: criterion against SXS:BBH_ExtCCE:0001 committed first (431dca5, 22:34); the first gate run's comparison (22:37) is provisional (records end 41 M after the peak) and fails as written (strain (2,2) 0.30 / 0.25: slow h₂₂ offsets, the reference's frame and our drift; memory at r = 30 0.11) while the news agrees to 1.1e-4. Proposed: stage 0 re-extraction with a later start (CPU), the Author to choose how the next comparison treats the BMS frame, then stage A to t = 320 on our card. `roemer cce` finds `cce_worldtube_N` by itself.
- 2026-12-20 22:18: the Author pre-approves the run the CCE comparison may need (if the existing data can't give a fair comparison), with a cost limit of $70 in total, planned by D42 (stages, stopping rule, own card first; community or secure rental within the limit).
- 2026-12-20 22:16: the Author pre-accepts the main session's recommendations for 0.12's open decisions (the CCE pass mark against SXS first). Each is written down with its reasons before the run or comparison it judges, and reported to the Author.
- 2026-12-20 22:07: the Author: stage A of the finer-grid G2 test (295 m, no field, no M1, to t = 2400, stopping rule fixed in studies/frontier-bns/docs/plan_finer_g2.md) runs free on iconia's card after superradiance; stage B only after asking.
- 2026-12-20 22:02: the Author (D42): every long or paid run is planned around its question, with stopping rules fixed beforehand, the cheapest physics, our own card where possible, and costs per stage.
- 2026-12-20 21:53: the frontier rerun with p_cut = 0.04 (0.10.0's code) judged to 4.75 ms after the merger: G2 FAILED again (18.89 ms, 6.76 orbits: the field and the prolongation don't move the merger), G4 FAILED but much closer (E_mag 1.45e49 erg at the merger, x3.3 in 3 ms against x4, 5.6e49 erg at 4 ms against at least 7e49). results/gate_pcut004_t4800. The H100 was terminated after the data were copied (rented 19 Dec 21:37 to 20 Dec 21:55); balance $771.37.
- 2026-12-20 21:42: **0.11.0 PUBLISHED** (crates.io 21:38, six crates; PyPI both; tag v0.11.0; guide and website live, Study 6's page included; the guide describes the present only, D41). The Author had asked to publish as soon as the tests passed: card suite 111/111, golden 19/19, GF34, integration test 17/17 (log release_0.11.0.log).
- 2026-12-20 19:05: the Author (D41): the documentation describes current functionality only; history and migration live in the changelog. Breaking changes are fine before 1.0 for the sake of ease of use, and will be taken much more seriously once Roemer is stable.
- 2026-12-20 17:50: 0.11 cosmology, judged run 2 (A = 1e-3, seed 2): PASSED, peak 2.209 against 2.316, -4.6 % (7.5 % allowed). Both judged runs pass the new criterion (N = 1024 curves); against the old one (N = 256) they would miss by -11.0 % and -11.3 %. All four runs lie below the finest curves. 0.11 waits for the card queue of tonight only (GF34, golden_gpu, the whole GPU suite, the integration test on 1d1553a).
- 2026-12-20 16:39: 0.11: the first judged cosmology run (A = 1e-6, seed 2) passes the criterion fixed beforehand: peak 2.539 against the paper's N = 1024 curve 2.591, -2.0 % (10.1 % allowed). Against the old reference (N = 256) it would miss: -11.0 %. release-0.11 (1d1553a) prepared and pushed, its suites started.
- 2026-12-20 16:27: the Author: adaptive refinement with fluids goes on the roadmap (3d-b) with no special priority.
- 2026-12-20 15:35: **0.10.0 PUBLISHED** (crates.io 15:30, six crates; PyPI numerical-relativity and roemer; tag v0.10.0; guide and website live, film of the merger included). Installed from scratch with cargo and pip: both report 0.10.0. The fix's card tests: GF10 1/1, fluid_tree 40/40, golden 19/19. The release says plainly that G2 and G4 failed (the Author's decision of today).
- 2026-12-20 14:35: the frontier run's whole 30 ms judged (results/gate_t9800): G1, G3, G5 pass (G5 now complete: 2.25e53 erg/s at 25 ms, the species in the paper's order), G2 and G4 FAILED as before. The rerun with p_cut = 0.04 (release-0.10, 3acd32a) started about 14:35 on the same machine, after a first start refused by the FUKA import's check: with GRHayL's lookup emulated (0e9f5c6) the largest difference of the pressure is 4.32e-2 (epsilon 4.0e-11), above eos_tolerance = 0.01. The first run had 0.05. The check only compares: the evolution takes its own pressure, so the two runs start alike. Suspected, not shown: single points at the middle of a density cell, where round-off decides which node is 'nearest'. 0.10 gets a known-limitation line; the fix is for 0.11.
- 2026-12-20 14:09: the Author: 0.12 gets the `fields` observer for cosmology runs, so that Study 6 (scalar-induced gravitational waves) can have its film; today cosmology accepts only constraints, flrw and gw_spectrum.
- 2026-12-20 13:57: the Author approves the binary's rerun with p_cut = 0.04 on the rented H100 (about $45, limit $60): run file studies/frontier-bns/runs/bns_apr_0000_coarse_pcut004.toml. Starts on the same machine when the first run ends (no second set-up), once 0.10's processor suite is green, with release-0.10's code.
- 2026-12-20 13:55: QUEUE of accuracy runs (the Author: queue all, but ask first where money or much time is involved). (1) Magnetised binary, coarse (369 m), p_cut = 0.04, released 0.10 code (mc prolongation), from t = 0 to 4 ms after the merger (t about 4650): tests G2 (merger time) and G4; after 0.10 is published. Estimate from measured speeds (4090: 8.0 s per unit before the boxes merge at t about 2790; H100: 10 s after): about 10 h on an H100, about $45; waits for the Author's yes. (2) The same binary on a finer grid, for G2: 295 m on an H100 to t about 4000, about 16 h, about $70; or the paper's 221 m on a 141 GB card, about 50 h, about $270; decided after (1). Estimates scaled from the coarse run, not measured. (3) Cosmology D33, two runs with a new seed: already queued on the own card, no cost. Pass marks: G2 and G4 as fixed for the frontier study, unchanged.
- 2026-12-20 13:32: the Author: the boson-star head-on moves from 0.11's gate to 0.12, at the resolution of Helfer et al.'s coarsest run (M/22.9), with a pass mark fixed before the run and a film. This morning's run (M/4) failed because single stars already fell apart on that grid (0.12 % against about 3 % loss of boson number at M/6 against M/4); the paper finds a black hole (m_irr = 0.99 M) at the merger, which M/6 to M/8 grids could not resolve.
- 2026-12-20 13:28: the Author: the film rule (D40) applies to benchmarks too.
- 2026-12-20 13:27: the Author (D40): every study gets at least one film where it makes sense; frames are planned into the run files before the runs.
- 2026-12-20 13:25: the Author (D39): every study gets its own page on the website and an entry in the studies list. Pages being written.
- 2026-12-20 13:23: films: 0.10, the neutron-star merger (density and magnetic field, orbital and meridional plane, frames every 0.24 ms from t = 0: 0-58 on the laptop and iconia in fr_xfer/runs and frontier-bns/runs, 58 on from the H100), rendered after the run ends with studies/neutron-star-merger/tools/render_merger_film.py as the start; 0.11, the boson-star head-on and, if the output exists, cosmology.
- 2026-12-20 13:09: 0.10 HELD by a bug found in its own GPU tests: GF10 (refined collapse of a moving star) stops at t = 0, on the processor too, with 0.10's new default prolongation mc: D, S and tau interpolated separately give an inadmissible state where the star's surface crosses a box edge; minmod runs. The test is ignored by default, so the suites had not shown it since the default changed (19 Dec). Fix given to the iconia session: fall back per parent cell to minmod, then constant, where mc's state is inadmissible; then the affected tests again before publishing.
- 2026-12-20 09:57: the Author: 0.11's cosmology paper test (D33) gets a new criterion after the face-value fix: peak height against Ning et al.'s N = 1024 curves, tolerances unchanged (10.1 % and 7.5 %), judged by new N = 256 runs with another seed fixed beforehand. Reason: against the N = 256 curves the fixed code gives -9.9 % (passed) and -10.1 % (MISSED), against N = 1024 -0.7 % and -3.3 %; the earlier agreement was probably largely a shared grid error. The miss stays in the documents.
- 2026-12-20 09:55: the Author accepts: if the p_cut = 0.04 stars behave as expected, 0.10 is published with G2 and G4 listed openly as FAILED, a departure from the fixed magnetised-star rule, and the binary is rerun afterwards. 'As expected' fixed now, before those runs have data read: at t = 507 the loss of E_mag is at most half of p_cut = 0.4's on both grids (coarse at most 0.12, medium at most 0.11), and B_max at t = 0 is 3.6e16 G within 5 % on both. Otherwise 0.10 stays held and the Author decides again.
- 2026-12-20 09:48: 0.10's magnetised-star test: the fixed rule FAILS for the field of our run files (p_cut = 0.4): loss of E_mag at t = 507 (2.5 ms) coarse 0.242, medium 0.215, order 0.22 (needs 1.5); both runs stopped before 5 ms (coarse at 1080, medium at 633, where its loss 0.24 already exceeds what the rule could still accept at 1015). Diagnosis (gate010/emag-diagnosis da035cf): no code error found; after a converging start the loss is work of the field's unbalanced Lorentz force on the fluid (independent J × B integral; the loss at weak field stays purely numerical, order 3.5). Wen et al.'s text gives P_cut = 0.4 max(P), but its B_max = 3.6e16 G at E_mag = 2.5e49 erg is met by P_cut = 0.04 (3.59e16 G), not 0.4 (5.2e16 G): the two statements don't fit each other in our set-up. Static coarse and medium stars with p_cut = 0.04 started on the same rented card. 0.10 stays held; the Author decides.
- 2026-12-20 08:03: moving excision 2c's remaining runs stopped (the Author): every judged closure (E1c + F3', E5, E5 + F3', E5h, E5h + F3') has blown up with the moving hole on at least one grid, so the rule gives the fallback, comoving spherical shells, binding; the finest runs would have taken about 58 h more. Write-up of gate 2c follows. The boson-star head-on (0.11 gate) given to the iconia session.
- 2026-12-20 06:19: the Author chose moving-excision stage 2c as the LAST round (the ingoing-null-direction copy from the superradiance work, plus a better fill for uncovered points); after it the rule is binding.
- 2026-12-20 08:05: 2n-b gate 2c (the last round): the fallback, comoving spherical shells, by the Author's rule and now binding. All five judged closures blew up with the hole moving at up to 0.3: E1c + F3', E5 and E5 + F3' at 2M on M/12, M/16 and M/24, E5h at 13M on M/16, E5h + F3' at 14M on M/12 and 10M on M/16 (stationary field). The Author had the remaining runs stopped shortly after 08:00, the outcome being settled; no orders measured, E5h on M/24 and E1c's long reference not tested. Side finding: the null-direction copies (E5) grow exponentially at rest too on M/16 from about 10M, after a steady 30M trial on M/12. Correction to the 06:54 entry: E5 at rest was 3–8 times more accurate than E1c at rest, not 20–50 times. Next: draft 2 of studies/moving-excision/docs/plan.md, with the shells' time step among its risks.
- 2026-12-20 06:54: 2n-b stage 2c (the last round; the rule binding after it) coded on branch study/moving-excision-s2c: E5, the solver's copies of the time derivatives along Kerr's ingoing null direction (986b072) adapted to the scalar and to the motion (direction l − ċ), and the hole-frame copy E5h; F3', quartic extrapolation of uncovered points along the null direction (axis-weighted; chosen over the one-step characteristic fill, which stage 1 showed is cubic extrapolation in disguise); judged E1c + F3', E5, E5 + F3', E5h, E5h + F3'. Tests, M/12 design trials (every moving combination blew up: E5 down to v = 0.03, E1c + F3' within 3M, E5h and E5h + F3' at 13–15M; E5 at rest 20–50 times more accurate than E1c) and predictions (the fallback) committed before the judged runs; run_all.sh (to 200M, three grids, both speeds, stationary and shell) and tools/stage2c_orders.py for the 32-thread machine.
- 2026-12-20 05:32: the Author: (1) 0.10 held — the frontier gate's G2 (merger 18.85 vs 17.6 ± 0.5 ms) and G4 (E_mag ~40× low; ×6.6 loss during the inspiral) fail at coarse resolution; a magnetised-star convergence test decides code vs resolution before release (a small community card allowed); (2) 0.11: `shift_term` on by default with excision (explicit false honoured; Breaking), excision for holes at rest only with a warning when a run file gives a velocity; (3) 0.11: the cosmology face-value fix (−1, 7, 7, −1)/12 adopted (K4 order 4.1), then the GPU tests and the two D33 runs again.
- 2026-12-20 06:06: 2n-b stage 2b done (branch study/moving-excision-s2b): E1c (cubic normal-direction ghost fill) on M/12, M/16, M/24, stable at rest and moving (M/24 to 30M only, shared laptop); order 3.3–3.4 at rest, 2.5–2.9 on the energy norm's finest pair when moving (error added at peak speed). E4, the fill along the true normal with interpolation (after Yo, Baumgarte & Shapiro), unstable on every grid in 1–4M, and every variant above first order in trials; East & Ripley 2021 describe no normal fill (TeX source). By the rule: the fallback (comoving shells), as at gate 2a — for the review and the Author.
- 2026-12-20 00:24: the Author: (1) the GH binary-black-hole benchmark moves to moving excision (2n-b); 0.11 ships excision marked 'holes at rest and slowly moving'; (2) the boson-star head-on benchmark goes into the 0.11 gate (coarse, RTX 4090), not 0.10's; (3) the two D30 gaps are binding for 0.11: sGB self-convergence with the coupling on, cosmology convergence with structure (linear scalar mode in the radiation era, closed form checked against a source); moving excision stage 2b (finer grids M/16, M/24 for the normal fill; the fill along the true normal) before the fallback; H100 stop time Sunday 17:00 CET.
- 2026-12-19 21:51: the Author pre-approves publishing 0.10 and 0.11 once each passes its release gate; no further approval needed for those two publishes.
- 2026-12-19 23:50: 2n-b stage 2a done (branch study/moving-excision-s2a): scalar field on Kerr–Schild a = 0.7 (at rest and moving at up to 0.3, exact stationary reference), three grids to 200M. Staircase with one-sided stencils (E3) unstable on every grid in 5–17M (stable, order 4–5, on Schwarzschild inside the outflow cube); Szilágyi normal ghost fill stable everywhere, order 1.5–2.1 (quadratic) and 2.3–3.0 (cubic); the DZB hybrid not built (for black holes it is the fallback's shell). By the rule: the fallback (comoving shells); E1c narrowly short — for the review and the Author.
- 2026-12-19 16:48: moving excision gate 1 (the Author): option A — test the Cartesian alternatives on a spinning hole (a = 0.7) in stage 2 before choosing the route; independent review: supported with conditions.
- 19 Dec 2026, 16:01: 2n-b stages 0 and 1 done (branch study/moving-excision-s01): literature check (no proof of stability for moving jagged excision anywhere; fill orders in use 1st–4th; SpEC controls the characteristic speed relative to the moving boundary; Sperhake et al. merge masks grow-only) and the analysis (`studies/moving-excision/results/stage1`). Schwarzschild's outflow set is a cube with corners at 2M/3 and hardly changes with speed (prediction refuted); for Kerr a = 0.7 it is empty at every v and μ, for any spin above ~0.15M even at rest, so gate 1's rule recommends the fallback (comoving spherical shells), for the review and the Author. Side findings: the GH second-order closure is unstable at an outflow surface where the shift exceeds light speed (cure: ββ term as D₁D₁ there); superposed boosted Kerr–Schild data are not Lorentzian where r₁r₂ < 16M² between the holes; low-order fills are the safe ones in 1D, F3 is not distinct from F1.
- 19 Dec 2026, 15:25: 2n-b moving excision started as a study (the Author's decisions 15:18: plain GR first; the Cartesian route with comoving spherical shells as fallback; start now): plan in `studies/moving-excision/docs/plan.md` — outflow mask from local speeds, fill methods compared, grow-only merger; criteria C1 boosted Kerr–Schild, C2 head-on, C3 orbit; stages 0–2 on a processor, no solver code before stage 3.
- 19 Dec 2026, 13:57: 2n-b reframed (the Author): moving excision is a numerical-methods study (literature, characteristic and stability analysis, 1D/2D model problems, then implementation), not a coding task.
- 19 Dec 2026, 13:57: roadmap item 2n-b added at the Author's request: a moving-excision scheme (stable and accurate for moving holes and through merger), after 0.12; 0.11 keeps excision for holes at rest / slowly moving.
- 19 Dec 2026, 13:01: the Author: the frontier coarse run stops at its cap (Sunday 20 Dec 13:16 CET, t ≈ 6700, ~15 ms after the merger); the gate is judged on that window (merger time, f₂ over the first 15 ms, E_mag growth, the neutrino peak); the 30 ms luminosity point is left for later. L40S speed after the merger ~25 s per unit of time.
- 19 Dec 2026, 08:53: the Author approved: (1) 0.11 ships excision for black holes at rest and slowly moving ones, marked as such; a proper moving-excision scheme (extrapolation along the surface normal, as East & Ripley) follows as a separate item; (2) D33 for excised black holes: the qualitative comparisons (Babiuc et al. 2008, Lindblom et al. 2006, Alcubierre & Brügmann 2001) plus the quantitative Gundlach et al. damping rates, with the quantitative validation of the machinery through sGB's East & Ripley reproduction.
- 19 Dec 2026, 08:01: 0.11 generalized harmonic + excision done (feat/gh-excision 4c3f73d): second-order GH with damping, gauge wave 4.00, excised Schwarzschild stable to 100M, Gundlach et al. damping rates reproduced (D33), CPU = GPU (GH1–GH3); open: moving excision, D33 for excised Kerr–Schild only qualitative — for the Author. 0.12 CCE gate run done on the 4090 (series-name mismatch worked around with --series). B5 + B9 and the first D30 set merged into main.
- 19 Dec 2026, 07:15: the Author approved: (1) sGB's D33 validation reproduces East & Ripley Fig. 2 within 2 % of the horizon-averaged scalar; (2) MC prolongation as the run-file default from 0.10 (Breaking; `prolongation = "minmod"` keeps the old numerics; old checkpoints resume as started; the merger benchmark moves to MC).
- 19 Dec 2026, 06:32: D38 (the Author): iconia hosts coding going forward (a second session there runs the heavy coding helpers by the handover's rules; the laptop session coordinates). Handover written (handover_iconia_session.md) and the coordination file created; the Author starts the iconia session in a few hours.
- 19 Dec 2026, 06:25: D36 extended (the Author): every ETA/status report ends with a releases table, after the coding and computing tables.
- 19 Dec 2026, 06:19: D37 (the Author): with the usage limit above 95 % and rented compute running, alert the Author (what runs, price, stop time, checkpoint); the Author decides continue/stop. Frontier coarse run moved to a RunPod community L40S (48 GB, $0.79/h, pod 403ihxlrb18zph, stopAt 20 Dec 12:16 UTC, cap ≈ $25) after two attempts on a broken community A100 host (terminated within minutes). Resumes from the checkpoint at t = 2744 once built and uploaded.
- 19 Dec 2026, 06:04: the frontier coarse run failed again at t = 2792 (06:01) with the GPU hidden from tests: the cause is the run itself — the stars' finest boxes merge into one common box and the run (16.4 GB before) needs more than the RTX 4090's 24 GB; my earlier blame on the test suite was wrong. Watchdog stopped. Options put to the Author: continue on a rented community H100 NVL (cap $60), and port the out-of-core trees (0.10 scope). D36 (the Author): ETA and status always split by coding and computing.
- 19 Dec 2026, 05:59: **the frontier coarse run ran out of GPU memory at t = 2792 (05:07)** — caused by my test suite of main on iconia (04:43–05:26), whose GPU-crate tests used the real card beside it (my error); it sat stopped for 49 min until I noticed; restarted from the checkpoint at t = 2744 (05:56). Fixes: the suite script hides the GPU (CUDA_VISIBLE_DEVICES=), a watchdog (~/runs/fr_watch.sh) restarts the run from its checkpoint after a failure. D35 (the Author): a watchdog on every long run, nothing else on a GPU beside a running job, regular checks.
- 19 Dec 2026, 05:44: D30 tests (first set) on branch worktree-agent-a7c38f0c84cfbbfdb (pushed by the main session; helpers' pushes are blocked in their mode): 3D fluid MC 2.10 / WENO-Z 5.33–5.92, Michel 2.04, Alfvén 2.19–2.35, tables 1.96–2.01, shock tubes 0.45–0.94, TOV F-mode Cowling 2.666 kHz at h = 0.5 (Font et al. 2002: 2.701, −1.3 %), horizon finder 3.5–4.1; GPU bit for bit. **Findings:** WENO-Z through a refined box 1.47 (expected 2; minmod in the fluid prolongation suspected — fix in a helper, fix/fluid-prolong-order); MB1 with WENO-Z 0.51; puncture-with-matter 3.28 explained (coarse source, 3.72 when resolved). Full suites and F-mode convergence runs queued on iconia.
- 19 Dec 2026, 05:29: main's full suites on iconia (e837244, 43 min): CPU 592 passed, emulated GPU 111 passed, 0 failed. D30 tests (second set) on branch worktree-agent-a7d14cfd4c8d31429: all four formulations at order 3.89–3.99 (CCZ4 and Z4cc equal Z4c's errors on these problems), boson star 3.81, Klein–Gordon 3.98, M1 sphere 1.10, M1 free streaming 1.5–1.8 (limiter at extrema), refinement crossing 3.4–3.7 when resolved, GPU GC1–GC3 orders and bit for bit. **Finding: single puncture's M_irr moves further from 1 from M/8 (0.99971) to M/12 (0.99818)** — M/16 and the M1 three-grid sphere queued on iconia after the branch's full suites.
- 19 Dec 2026, 04:58: 7g ported onto 0.10 on branch feat/cosmology (merge of feat/cosmology-sigw into main): registry entries, system `cosmology` in the one run loop, format 3, GPU GF31–GF33 emulated; convergence K1 (FLRW, orders 3.98–4.00), K2 (tensor j₀, 3.91/3.98); FLRW exterior experimental (K3); CHANGELOG [Unreleased — 0.11], guide chapter Cosmology updated. Paper reproduction (D33) of the SIGW spectra needs 256³–512³ on a GPU: for the Author.
- 19 Dec 2026, 05:14: 2m (CCE) on feat/cce: observer `cce_worldtube`, `roemer cce`, SpECTRE-style regularity-preserving CCE; Barkett et al. 2019 Sec. VI tests reproduced (α² scaling, 4th order in du); Teukolsky wave through Z4c + CCE within 2.2 %. Gate run described (R1 vs SXS:BBH_ExtCCE:0001), not run.
- 19 Dec 2026, 04:41: D34 (the Author): heavy test suites on iconia as a general rule (helpers push their branch; the main session runs ~/runs/suite.sh before merging).
- 19 Dec 2026, 04:41: (the Author) helpers' full test suites move to iconia (32 threads): helpers run fast checks on the laptop and push their own branches; the main session runs ~/runs/suite.sh BRANCH on iconia (CPU suite + emulated GPU suite, nice 19, CPU only beside the frontier run) before merging.
- 19 Dec 2026, 03:37: D33 clarified (the Author): up to 1.0 the validation papers are already chosen.
- 19 Dec 2026, 03:34: D33 (the Author): every new physics element (matter, EOS, evolution method, initial data, extraction, …) is by default validated against a published paper's results; if none can be found, the Author decides about that element. The running 0.11/0.12 helpers were told to include a paper comparison.
- 19 Dec 2026, 03:14: 0.12 plan approved (the Author): F — Cauchy-characteristic matching (2o) moved after 1.0; G — CCE (2m) the standard route, hyperboloidal (7j) an experimental option not blocking the release; H — CCE starts now on a branch (D29), as it does not depend on 0.11. Convergence tests (D30): linearised Bondi–Sachs and Schwarzschild worldtube (CCE), scalar wave on Schwarzschild with known QNMs and tail (hyperboloidal), Kerr QNMs (superradiance). Gate runs (D28, community, parallel): BBH waveform at scri vs SXS CCE; superradiance growth rate vs the literature; memory of a Teukolsky burst. ETA 23–24 Dec.
- 19 Dec 2026, 03:10: the Author approved D28–D32: gate runs rented on community cards in parallel (D28); the next version on branches in parallel with the current release (D29); convergence tests on known problems for a version's new modules are part of its release gate (D30); Study 2's resolution run replaced by TOV and fluid convergence tests (D31); estimates in agent time (D32).
- 19 Dec 2026, 03:07: 0.11 started on branches in parallel with 0.10's cleanup (new code in new files, merged after 0.10 is published): feat/gh-excision (7b generalized harmonic, chosen to extend to sGB in modified harmonic gauge, + 2n excision) and feat/cosmology (7g, from feat/cosmology-sigw ported onto the registry and run loop). sGB (5k) starts on top of GH. Gate runs to be rented on community cards in parallel (D23/D26/D27). B5 (error enum) running on main.
- 19 Dec 2026, 02:53: D27 (the Author): RunPod community cards wherever possible by default (secure only when no community card fits, approved per run); the balance isn't topped up. With D25/D26 the balance is expected to last much longer.
- 19 Dec 2026, 02:49: D26 applied to the running work (the Author): Study 4's medium run stopped — its coarse run is within the reference's own spread (merger 8.01 ms vs 7.80/7.83 ms; GR-Athena++'s own coarse at 7.28 ms); pod su1c0cg7oze281 terminated (it had just started the run), no pods remain; RunPod balance $896.47 (tonight's two pods ≈ $2.50 so far billed). Study 2's resolution run replaced by the convergence audit's known-answer tests. The frontier coarse run (own RTX 4090) continues as the integration test.
- 19 Dec 2026, 02:47: **D26 (the Author): the primary goal is to verify the code**, not to prove the papers right: convergence at the expected order on cheap problems with known answers for every physics module; paper reproductions as integration tests (coarse, passed within the reference's own spread); medium only when coarse misses; fine never by default; rentals only for runs that test the code. Consequences: Study 5 medium only if the coarse run fails its gate; Study 4 medium kept (tests whether 0.9's non-convergence came from the set-up); Study 2's resolution run kept; a helper audits which modules lack a convergence test on a known problem.
- 19 Dec 2026, 02:43: the Author stopped Study 4's fine run (D25): pod 6pg20jspz58lrh terminated (confirmed gone, ~1.4 h at $2.59/h ≈ $3.70), its upload stopped. Study 4 continues with the medium run (pod su1c0cg7oze281, cap ≈ $49).
- 19 Dec 2026, 02:25: general decision D25 (the Author): coarse and medium by default; the fine run is dropped whenever possible and made only when the question is convergence itself, coarse and medium disagree more than expected, something unexpected shows, or a new result needs a measured convergence order — the Author decides each fine run.
- 19 Dec 2026, 02:23: the Author's decision: Study 5 (frontier) runs coarse + medium only (our medium ≈ the paper's LR; the paper has LR and SR); fine only if coarse and medium disagree more than the paper's two resolutions, or the gate/medium shows something unexpected. Study 4 keeps its fine run (its open question is convergence itself).
- 19 Dec 2026, 02:21: **rentals (the Author: RunPod community only, stay within the balance $898.96, no top-up)**: Study 4's clean series on two RunPod community H100 NVL (94 GB) at $2.59/h: medium n96s pod su1c0cg7oze281 (stopAt 19 Dec 20:17 UTC, cap ≈ $49), fine n128s pod 6pg20jspz58lrh (stopAt 21 Dec 10:17 UTC, cap ≈ $148); main 8ba5e42 built on the pods; data (5.0 and 11.8 GB, made 16 Dec) uploading at ~8 MB/s; runs start automatically. Planned next: Study 5 medium on community H100 NVL after the gate (cap ~$170); Study 5 fine on Nebius spot. Study 2 on the own RTX 4090 after the frontier coarse run.
- 18 dec 2026, 23:25: the FUKA EOS check now emulates GRHayL's 1D lookup for grhayl_eos_tabulated data (Table::cold_grhayl_lookup; matches a port of GRHayL's C to 1.4e-14; the raw difference against our slice still reported); the frontier run files back at eos_tolerance = 0.01; Ye: the fluid already starts on our own β-equilibrium Ye, FUKA's only feeds the check. Study README has the finding. Golden 20/20 on merged main.
- 18 Dec 2026, 23:03: the 4.3 % pressure difference explained and verified in the source: GRHayL's `find_left_index_uniform_array` (samueltootle/GRHayL additional_eos_tools 3ffdd51, NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T.c) returns the nearest node (+0.5), not the left one, so FUKA's 1D β-equilibrium lookup of p and Ye extrapolates over half a cell; at the APRLDP crust–core kink (1.02–1.10e14 g/cm³) that is up to 4.3 % in p, 1.8e-3 in Ye. Effect on the coarse run: a 40 m layer with 2.9e-3 of the baryon mass, mass-weighted |Δp/p| 2e-4, below the 369 m spacing; the evolution uses its own EOS — no restart. Fix on our side (the check emulates GRHayL's lookup, tolerance back to 0.01) in a helper. Worth reporting upstream (the Author decides).
- 18 Dec 2026, 22:54: 0.10 main on the RTX 4090: GPU suite 87/87 on the card, golden set 19/19 (51af098); frontier kernels: GR33 and the golden set 19/19 on the card (2953392). **The frontier study's coarse run started** on the RTX 4090 (FUKA 3.0 res-11 ECC_RED data, APRLDP table, MHD + M1, 16 GB on the GPU) after one refusal: the FUKA import's EOS check found FUKA's cold slice (GRHayL) up to 4.3 % off ours in pressure (ε 9e-6, Ye 1.8e-3) above 1e-3 of ρ_max; eos_tolerance raised to 0.05 for now, marked temporary; a helper finds where and why (restart if it matters). FUKA 3.0 res 13 finished (TOTAL: Ω changes 5e-5 from res 11).
- 18 Dec 2026, 20:24: frontier blockers fixed and merged: M1/leakage accepted with FUKA data and a table (CPU stop/resume bit for bit; GPU GR33, FUKA + table + M1 + MHD + bounded atmosphere, emulated = CPU); the atmosphere per Wen et al. eqs. 4 and 6 (`rho_floor = "table"`, `temperature_power`); roemer check describes e_mag. The three run files are format 3 and pass roemer check (coarse 11.5 GB on the GPU without the failure ring). Star centres from FUKA 3.0's export (±15.237452). Queued on iconia: GR33 and the golden set on the card, points, export, roemer check --data, then the coarse run (24 GB host cap).
- 18 Dec 2026, 19:25: **FUKA 3.0 passes the Author's criterion**: APR model 0000 at res 11 (stars at res 11, binary starting at res 11), TOTAL against 2.4.5 + patch: Ω 0.0087041089 vs 0.0087041072 (1.9e-7 relative), M_ADM 5e-11, M_b 1.5e-9 — far inside 1e-4. FUKA 3.0 is used going forward (pinned c428d62). 3.0 also finished ECC_RED at res 11 (Ω 0.0087643732) in 35 min (vs ~8 h for 2.4.5). Note: res-11 stars with the binary starting at res 9 gives a NaN residual at the first binary step in 3.0.
- 18 Dec 2026, 18:30: B8 merged (run-file format 3: [evolution] formulation and [evolution.damping], one [gauge] initial key, rho_atm in [fluid.atmosphere], [grid.adaptive], [grid.chains], radial_velocity, one puncture table name, [device]; format 2 read through an in-memory upgrade; `roemer upgrade` with comments kept; 50 run files converted; identities and digests unchanged). The identity golden skips run files whose external data are missing. Frontier study: plan and run files merged (targets from Wen et al.: merger 17.6 ± 0.5 ms, f₂ 2.84 ± 0.10 kHz, E_mag growth, luminosities); coarse fits the RTX 4090 (~20 GB, 15–30 h), medium/fine need 85–160 GB (rental, after the gate); blockers being fixed: M1 with FUKA data, the atmosphere's lower bound. FUKA 3.0 at res 11: with the stars at res 11 and the binary starting at res 9 the first binary step's residual is NaN (2.4.5 handles it); with res-9 stars it runs, but M_b is then the res-9 star's (1.48594 vs 1.48977), so that comparison is not like for like; a run with res-11 stars and the binary starting at res 11 is under way.
- 18 Dec 2026, 16:05: B7 merged (one FluidOptions for every fluid, GammaLaw in eos, deprecated wrappers for one release; new golden records: 30 fluid identities and 66 fluid-state hashes, all unchanged). On merged main: golden 20/20, run_loop 5/5, identity v2 and fluid-options goldens pass. Next: B8 (run-file format 3 with automatic 2→3 upgrade), then B9 (module groups), B5 (error type).
- 18 Dec 2026, 15:16: fuka-export adapted to FUKA 3.0 and merged (exporter-only library via find_package(Kadath); origin at FUKA 3.0's centre of mass, the comy sign as 3.0 defines it; values format NRFVAL02 with FUKA's version; solver/src/fuka.rs checks the convention; recipe: FUKA_VERSION=3 default, pin c428d62). Built on iconia (~/frontier-bns/bin/fuka-export-v3: GRHayL linked, no MPI); on 3.0's APR res-9 ECC_RED solution it places the stars at ±15.2375 (±22.5 km), com 1e-9, comy −9e-10. The 2.4.5 res-11 run's own recipe copy is untouched.
- 18 Dec 2026, 14:44: **the Author's decision: FUKA 3.0 going forward, unless it is significantly off.** Test: the APR model at res 11 with 2.4.5 + patch (running) against 3.0; switch if Ω, M_ADM and M_b agree within 1e-4 relative (criterion fixed before the result). Then the frontier study's data come from 3.0 (pinned commit, res 11 production, res 13 convergence check), with 2.4.5 as an independent cross-check. Meanwhile fuka-export is adapted to 3.0's exporter library and origin convention.
- 18 Dec 2026, 14:18: B11 merged (Python: check/run take a path or text=, check() returns a structured Check, waves() takes Results, FileNotFoundError, typed exceptions under RoemerError mapped from the core's error kinds and, until B5, run-error messages; the module reads run files with the built-in registry; old forms deprecated for 0.11). Python tests 17 passed (wheel built with maturin as in the release). The shared LORENE/FUKA data-file hint now names fuka-points/fuka-export.
- 18 Dec 2026, 13:59: B6 merged (Formulation, Damping, one Gauge type with Lapse/Shift enums; run-file keys unchanged; v1/v2 identities byte-identical; new identity_v2 golden for every run file and 30 gauge combinations). After meeting the keep_density default, the v2 golden changed only for the 24 unstable-star files without the key (intended) and was re-recorded; golden 20/20, run_loop 5/5, legacy fixtures pass. Next: B7 (FluidOptions), then B8, B9, B11, B5.
- 18 Dec 2026, 13:45: keep_density is the run-file default (Breaking, the Author's decision of 17 Dec) and works with tabulated EOS (CPU = GPU, GF25); MHD keeps "atmosphere" (no magnetised correction); 0.9 checkpoints of files without the key resume as started; golden cases, the integration test's star file, the CPU analogue and two tests pinned to "atmosphere" (nothing re-recorded). CPU suite 575 passed, emulated GPU 86 + 19 + 5; golden 20/20 and run_loop 5/5 on merged main. Finding for the frontier study: with a table the recovery almost never fails below reset_below; surface mass is lost instead through the momentum cap (W ≈ 7e4) followed by the floor — the coarse run's budget will show how much.
- 18 Dec 2026, 10:33: **0.10 step 2 merged into main**: tabulated EOS, leakage, M1, GRMHD-CT + tables + their combination, hot stars, on the registry (`[neutrinos]` a built-in SectionEntry with Physics hooks and checkpoint sections; GRMHD core [fluid] keys; tables hashed into [inputs]); FUKA + table path done (digest 8cdee8bd2050471a reproduced). The branches' 34 test runs equal the try/grmhd-m1-2 tip bit for bit (series and 3D files); CPU suite and emulated GPU 85 + 19 + 5 pass; golden 19/19 and run_loop 5/5 on merged main. Next: keep_density default (with tables) and B6 in parallel; then B7, B8, B9, B11, B5.
- 18 Dec 2026, 10:18: the Author's decision: the frontier study's data come from FUKA 2.4.5 with our validated patch (the release's data); FUKA 3.0 RC solves the same model at res 11 as an independent check. APR res 9 → 11 (04_solve_bns.sh prod) started on iconia.
- 18 Dec 2026, 10:08: FUKA 3.0 RC (FUKA-ID/fuka PR #19, c428d62; MUMPS 5.9.2 + 64-bit METIS/ParMETIS/Scotch via spack) compared with 2.4.5 on our cases (data_recipe/FUKA3_COMPARISON.md): Newton–Krylov equals the exact sparse solve to 5e-11; Γ = 2 res 11 Ω agrees with 2.4.5 to 1.9e-6 (res 9: 4.1e-4, different setups' truncation); APR res 9 Ω 4.2e-5, M_b 3.6e-4. Time and memory on iconia: Γ = 2 res 9 → 11 272 s / 26 GB (2.4.5 patched: 5.5 h / 88 GB), APR res 9 392 s / 28 GB (3 h 33 min). Stock 2.4.5's APR res 9 finished too (08:56).
- 18 Dec 2026, 08:27: the Author confirmed: the frontier study (Wen et al. reproduction) stays 0.10's release gate.
- 18 Dec 2026, 08:06: 0.10 step 2, the matter port (branch port/matter-stack, not merged): tabulated EOS, neutrino leakage, M1, GRMHD with CT and with tables, their combination (try/grmhd-m1-2) and the hot-star test brought onto main's run loop and registry. `[neutrinos]` is a built-in SectionEntry with a build function (neutrinos::piece; Physics gained setup_fluid, save_fluid/restore_fluid, note_fluid, fields, check, memory), `neutrinos` a built-in ObserverEntry; the tables and the magnetic field are core [fluid] keys; checkpoint sections fluid.dye/ye/temp, leakage.tau, m1.rad/chi/boundary/counters, mhd.mag. Branch-tip digests (34 runs of the branches' own run files and their combinations, straight and stopped/resumed, CPU and emulated GPU) equal at try/grmhd-m1-2 1526211 bit for bit, except the attributes covered_resets/strong_field_resets, which main's Resets controller writes only when a reset happened. main's FUKA import met with the table (digest 8cdee8bd2050471a restored). Golden set unchanged after every commit.
- 18 Dec 2026, 06:38: 0.10 step 2: FUKA import merged into main (port/fuka-import 2a65507): `kind = "fuka"` a built-in InitialDataEntry; one path for LORENE and FUKA imports (boxes follow the stars, values file hashed into [inputs]); EOS from [fluid]; tools/fuka-export moved to main. Branch-tip digests match bit for bit through the new loop (3 runs); full CPU suite 490 passed, emulated GPU 66 + 19 + 5; golden 19/19 on merged main. The table path waits for the matter-stack port (Eos::Tabulated arms in fuka.rs, table digest 8cdee8bd2050471a to check). Recipe: roemer fuka-points, FUKA_EXPORT_REF = origin/main.
- 18 Dec 2026, 05:29: GRHayL + FUKA with tables built on iconia in a fresh tree (~/fuka/fuka-apr at 34513e8, the low-memory patch applied by 03; the export tool waits for the FUKA-import port). FUKA model 0000 with the APRLDP table started at res 9 (04_solve_bns.sh test9, 16 ranks, 1d mode, 105 GB cap): the isolated 1.35 M⊙ star has coordinate radius 6.712 M⊙ = areal 12.0 km, as check_table predicts for FUKA's h = 1 surface (11.99 km).
- 18 Dec 2026, 05:21: the APRLDP TOV discrepancy explained: our table and TOV are right; Schneider et al. 2019 Table III matches our table only with the 20 MeV/baryon energy_shift left in ε (M_max 2.2118, n_c(1.4) 2.852, R(1.4) 12.26 — I re-ran it: 2.2131/12.258/2.850 with the independent integrator), and its APRLDP R_max is swapped with APR's (figure: 10.41 km). Physical numbers: M_max 2.248 at 10.63 km, R(1.4) 12.478, R(1.35) 12.50 (M_b 1.490) — supported by Wen et al. 2026's Ω_K and f₀. check_table.py now checks Table III in the paper's convention and the physical TOV against these; README item 5 rewritten. Table cleared for FUKA. Note: FUKA's surface at h = 1 (5.06e11 g/cm³) gives the 1.35 M⊙ star R = 11.99 km.
- 18 Dec 2026, 05:08: APRLDP table built on iconia (SNA 1 h, NSE 12 h, merge 36 s): the merge first failed — the APR fork's MERGE reads dataset "uapr", SNA writes "u_apr" (f0fc21f); fixed with a one-line patch (recipe: apreos_merge_uapr.patch, applied by 01_build_sroeos.sh). Table 420 × 167 × 66, 1.1 GB, ranges as the paper, no non-finite values, thermodynamic consistency 7e-12 MeV. **TOV disagrees with Schneider et al. 2019 Table III**: M_max 2.247 at 10.68 km (Table III 2.212 at 9.88), R(1.4) 12.48 km (12.18). Under investigation before any FUKA data is made on the table.
- 18 Dec 2026, 04:24: **0.10 step 1 C4 passed on the RTX 4090**: GPU unit suite 66/66 on the card; release integration test all quantities within tolerance (main bc65ea7); the GPU's first-failure reports made deterministic (atomicMax over the reversed index, fold across launches; the processor's parallel recovery takes the lowest index too; 1c6f092) — then the GPU golden set 19/19 on the real card, bit for bit with the emulator-recorded digests. Step 1 of 0.10 is complete.
- 18 Dec 2026, 03:21: C4 on the RTX 4090 (main bc65ea7): GPU unit suite 66/66 on the card; GPU golden set on a real card for the first time: 18/19 bit for bit with the emulator-recorded digests; `failure_snapshot` reports a different first failing cell on the card (parallel kernels, whichever thread records first) — a helper makes the GPU's 'first' reports deterministic (atomicMin over the index). Integration test running.
- 18 Dec 2026, 03:21: stock FUKA's crash looked into: not OpenBLAS (also with the reference BLAS forced, and when started exactly as on 16 Dec); intermittent and early (SIGSEGV/SIGABRT within seconds, 649 MB peak); stock 1 success in 5 starts (incl. 16 Dec's first try), patched 0 crashes in 4 starts. Cause unknown; an optional sentence for the FUKA email is in the draft for the Author.
- 18 Dec 2026, 01:52: 0.10 step 1 C4 started on the RTX 4090 (main bc65ea7: run loop, registry, boson and Proca stars): full GPU suite on the card, GPU golden set, release integration test (logs ~/runs/c4_*). Study 4's page updated with the keep_density result.
- 18 Dec 2026, 01:50: Study 4's coarse run with 0.9.3 and keep_density (RTX 4090, 7.6 h, to t = 5000): rest mass loss to the merger −2.86e-6 against 0.9.2's −7.86e-4 (275× smaller); no failed-recovery resets left, the remainder is the atmosphere floor (−2.8e-6 to the merger, −4.8e-5 to t = 4800); collapse at t = 4806 as before. Written into the study's results ("With keep_density").
- 18 Dec 2026, 01:49: FUKA patch validated: res 9 patched (1d, OpenBLAS) against the stock res 9 of 16 Dec (reference BLAS), same inputs: Ω 0.0091171600721 vs 0.0091171600727 (6e-11 relative), quasi-local M_ADM to 5e-12, M_ADM and M_b equal to all digits. A stock rerun with OpenBLAS crashed at the first linear solve (exit 139; cause unknown, to check). Numbers filled into the FUKA issue draft. Study 4's coarse run with keep_density completed (17 Dec 23:46, 7.6 h); analysis next.
- 18 Dec 2026, 01:39: boson and Proca stars merged into main (the Author: ship them in 0.10, not 0.11); CHANGELOG and guide say 0.10. Release tests of 0.10 will include their GPU tests on the RTX 4090.
- 17 Dec 2026, 23:20: boson and Proca stars ported onto the registry (branch port/boson-proca, dc70913): built-in InitialDataEntry kinds boson_star and proca_star (gpu: true, matter in the core crates), one `noether` ObserverEntry; the branches' hand-written runfile/runner hunks dropped. Full CPU suite 474 passed, emulated GPU 89 passed, 0 failed; golden 19/19 CPU and GPU. Not merged into main yet: the Author decides whether they ship in 0.10 or wait for 0.11.
- 17 Dec 2026, 20:50: **FUKA res 11 completed** with the low-memory patch (KADATH_LINSOLVE=1d, 16 ranks, OpenBLAS; peak 88 GB under the 105 GB cap; finished 19:20, ~5.5 h): Γ = 2 test binary, Ω = 0.0091146833 (res 9: 0.0091171601, a change of 2.7e-4), M_b 1.6251970 (fixed), quasi-local M_ADM 1.4916586 (res 9: 1.4916868), spins 4.6e-5. The res-9 validation (patched 1d mode vs stock, both OpenBLAS, same inputs) started on iconia; first residual identical to the stock run's (0.0565391). Extension registry (C3) merged into main (c965829; golden 19/19, full CPU 451 passed, emulated GPU 59 + 19 + 5). boson stars + Proca ported onto the registry (port/boson-proca).
- 17 Dec 2026, 23:19: 0.10 step 2: boson and Proca stars ported onto the registry on port/boson-proca (merge of feat/proca onto main): `boson_star`, `proca_star` are built-in InitialDataEntry items with build functions (BosonStarSpec/ProcaStarSpec::from_table + impl InitialData, gpu: true), `noether` one ObserverEntry requiring either; the hand-written runfile/runner hunks dropped; builtin_gpu_matter knows MaxwellCleaning, ComplexScalarField, ProcaField. New test boson_stars_through_the_registry (chains per star, stop/resume bit for bit). Full CPU suite (workspace minus Python) 474 passed, 0 failed, 30 ignored (golden_runs 19/19, legacy fixtures 5/5, run_loop 5/5); emulated GPU suite 89 passed, 0 failed, 2 ignored (golden_gpu 19/19, GR28/GR31 resume bit for bit). The head-on run file's v1 identity recorded (new file).
- 17 Dec 2026, 20:03: GRMHD+M1 open items done on try/grmhd-m1-2 (1526211): τ ≥ 0 limits of M1 and leakage act on τ minus the field's energy (review 4.5; tests fail before); covered-cell and strong-field resets on the magnetic recovery (main's rules, CPU = GPU counts); m1_failures and reset counts in the output (series columns, attributes; survive a resume); recovery after the exchange in cells with b²/(2p) 0.8–10 fails no more often (none fail); GPU kernel slots generated from one list. CPU suite 430 passed, emulated GPU 66 passed, 0 failed. To be ported onto the registry in step 2.
- 17 Dec 2026, 20:45: 0.10 step 1, phase C3 (extension registry) done on a worktree branch, not yet merged: solver/src/registry (KeyType moved there, KeySpec, Registry::builtin/with, entries for initial data, top-level tables and observers with keys and function pointers; InitialData, Physics, BuiltObserver), runfile::parse_with (unknown kinds, tables, observers and keys refused with the nearest name, review 5.5; `Other` now only an extension's kind, Breaking), RunFile::sections (Debug unchanged without them), extension pieces in the version-2 identity, Extension::register (claims/check/run optional), duplicate names and double claims refused naming both, `roemer extensions` lists pieces, RunOptions::registry and Registry::validate/describe/check_layout/build/memory_estimate_gb; extension initial data and tables on vacuum_tree (matter on every box; GPU only when the entry declares it), extension observers on vacuum_tree, point_star and fluid_tree. Test roemer/tests/registry_extension.rs: an extension outside the core crate registers a table with its own Maxwell matter, a toroidal-field initial data and an energy/div E observer, runs through roemer check/run, equals built-in Maxwell bit for bit, stop and resume bit for bit. No golden digest changed: golden 19/19 CPU and 19/19 GPU (emulated), identity_v1, run_loop 5/5, legacy fixtures 5/5; full CPU suite 451 passed, 0 failed (28 ignored); emulated GPU suite 59 + 19 passed. Not done: B5 (run-layer error type; registry uses String errors like the rest). Next: merge, then C4.
- 17 Dec 2026, 19:11: **0.10 step 1, phase C2 (one run loop) merged into main**: solver/src/run/ (drive, clock, system, observer, controller, resume) with the systems SingleGrid, VacuumTree, PointStar and FluidTree and their controllers; the old loops and NRCKPT/NRCKFT code deleted; `--from` for every system; checkpoints in the C1.1 container (0.9 files read, `.v09` kept at the first resume); B3 (`runner::Backend`, `RunOptions` non-exhaustive; Breaking). No golden digest changed: golden 19/19 CPU and GPU (emulated) after every commit, full CPU and emulated GPU suites green on the final state; on merged main golden 19/19 and run_loop 5/5. Behaviour changes (no numbers): `.prev` fallback for every runner, finiteness check covers parents' older copies, regrid timing counted once. Not done: B5 (run-layer error type), StepFailure::offending_box unfilled. Next: C3 (extension registry), C4 (verification on the RTX 4090 once Study 4's run is through).
- 17 Dec 2026, 16:14: 0.10 step 1 phase 2 (C2.1–C2.6) done on a worktree branch, not yet merged: one run loop (solver/src/run: drive, Clock, System, Observer, Controller) with the four systems SingleGrid (Simulation), VacuumTree, PointStar (Excision LastFound kept) and FluidTree (Excision Largest, resets, failure ring, star tracking, failure snapshot, rest-mass budget); every run writes the 0.10 checkpoint container, 0.9 checkpoints resume through checkpoint/legacy.rs and are kept as .ckpt.v09; --from for every system; 1.13 (a changed horizon observer and the excision carry over on a branch) and 1.14 (input hashes refuse a resume after a LORENE file changed); B3: one GPU Backend trait in RunOptions (Breaking). Golden corpus, fixture resumes, identity-v1 strings and the emulated GPU twin unchanged after every commit; the full CPU suite ran green after C2.1, C2.2 and C2.3, the full emulated GPU suite after C2.3.
- 17 Dec 2026, 16:42: 0.10 adoption: shift-weighted Kreiss–Oliger dissipation (arXiv:2612.25040 Eq. 45, per direction, c_p = 8/3, no cap) merged into main as an option, off by default (`[evolution] dissipation_shift_weight`; Breaking: Z4cParams gains a field); CPU = GPU bit for bit (GP20, GR11 emulated), full suite 424 passed, golden corpus 19/19 on merged main. Demonstration (BL puncture to t = 12): no gain with our upwinded advection, which already carries this dissipation (the paper's Eq. 71) — H_rms near the horizon equal to +18 %, M_irr equal to 2e-5.
- 17 Dec 2026, 16:16: 0.11 Proca stars on branch feat/proca (fe9a1fa, from feat/boson-stars): 3+1 Proca with Gauss-constraint damping (Zilhão, Witek & Cardoso 2015), spherical equilibria by shooting reproducing Sanchis-Gual et al. 2017 Table I (M, Q, Φ_c to the printed digits; PS1's Q 0.2 % low) and Brito et al. 2016 (M_max 1.05812 at ω 0.87362, Q_max 1.08799), 3D data with constraints at 4th order, a stable star (Q drift 5e-5, convergent), CPU = GPU bit for bit (emulated). The full CPU and emulated GPU suites still to be rerun on the branch (at the port).
- 17 Dec 2026, 16:12: Study 4's coarse run with 0.9.3 and keep_density started on the RTX 4090 (bns_g2_45km_n64, released v0.9.3, 16 GB host-memory cap so FUKA res 11 beside it is safe; out ~/runs/kd_n64; ~7 h): to show the mass effect against 0.9.2's budget run.
- 17 Dec 2026, 16:08: **0.9.3 published** (pre-approved once its tests passed): GPU suite 55 + 5 on the RTX 4090, integration test 17/17 (log release_0.9.3.log; r1 within 2.1e-10, star and head-on identical), CPU suite green (17 groups); tag v0.9.3; five crates on crates.io; PyPI numerical-relativity and roemer 0.9.3 (Python tests 6 passed, 1 skipped); merged into main ([0.9.3] below Unreleased); guide-release at v0.9.3; versions table and news on the site. FUKA res 11 (OpenBLAS): first Newton step ~1h50m (error 0.109 → 0.0022).
- 17 Dec 2026, 15:02: 0.10 track B (review item 4, all four confirmed and fixed): 4.1 the neutrino rates' chemical potential (Q = 1.2935 MeV in the table's μ̂; fix/leakage-rates 520690f, test fails before/passes after), 4.3 M1's silently skipped exchange now a counted last-resort update (fix/m1-rates d00de1e), 4.4 joint weak equilibrium of matter and trapped neutrinos (R22 eqs. 90–91; Y_e 0.2067 vs equilibrium 0.2059 in one long step), 4.2 the magnetic path's non-finite safeguards (fix/grmhd-tables dfc282c). First GRMHD+M1 combination (try/grmhd-m1 b15faa9): 12 conflicting files, a GPU kernel-slot collision and missing radiation stress-energy with a field on — fixed; a magnetised hot star with M1 runs finite, ∇·B 3e-16, CPU = GPU bit for bit (emulated). Full branch suites not run (load); to do at the port. Open for the proper combination: τ limits without B²/2 (4.5), resets on the magnetic recovery, m1_failures in checkpoints.
- 17 Dec 2026, 13:58: OpenBLAS installed on iconia by the Author (FUKA had linked the reference BLAS); FUKA res 11 restarted with the low-memory patch, OpenBLAS, 1 thread per rank. Hot-star test (arXiv:2612.07422, adopted) on branch test/hot-stars (b258f5d, from feat/tabulated-eos): isentropic slices of a table + TOV; SFHo, ρ_c 1e11, Y_e 0.05: minimum rest mass 0.2601 M☉ against the paper's ≈ 0.254 (2.4 %, unexplained; surface choice not the cause), the other eleven masses within 0.5 %; T_c = 2.6 MeV: 1.3264 M☉, 400.5 km against 1.3244, 387.
- 17 Dec 2026, 12:58: user decisions: arXiv code paper first (after 0.10), JOSS in summer 2027; AI tools and versions named only in JOSS's mandatory disclosure section. Paper drafts committed in paper/.
- 17 Dec 2026, 12:42: FUKA with the low-memory patch: the Γ = 2 test binary at res 11 (16 ranks, 1d mode) runs on iconia at ~70 GB machine memory (stock: OOM at 122/256 GB). SROEOS probe passed (SNA and NSE tables finite down to log T = −3.2; the probe's own check failed only for want of h5py on iconia, checked on the laptop). Full APRLDP table started (SNA → NSE → merge, 12 threads, nice 19). 0.9.3 tests on the RTX 4090: GPU suite at 22 passed.
- 17 Dec 2026, 12:15: Study 4's coarse run with 0.9.2's budget (RTX 4090, t = 5000): the budget closes to ~1e-12; to the merger the rest mass falls by 7.86e-4, 99 % of it failed recoveries below reset_below reset to atmosphere (7.79e-4); floor 1.5e-6; outflow and regrid ~0. Confirms the CPU analogue; keep_density (0.9.3) addresses it. 0.9.3 release branch (b4dbad0) under test on the RTX 4090. Patched FUKA built (~/fuka/fuka-lowmem); res-11 test in 1d mode running.
- 17 Dec 2026, 11:57: FUKA memory explained (data_recipe/FUKA_MEMORY.md): do_newton holds 5 copies of the dense matrix at its peak (67.5 GB each at res 11 → 338 GB, independent of the rank count), and Kadath's memory pool never frees. A low-memory patch (columns straight into the block-cyclic array; KADATH_LINSOLVE=1d: pdgesv without redistribution, peak ≈ 1 matrix) is applied to a separate copy ~/fuka/fuka-lowmem on iconia (stock build kept); building, then the Γ = 2 test binary at res 11, 16 ranks, 1d mode, under a hard 105 GB cap (no fallback). SROEOS (APR fork) built on iconia; the low-temperature probe runs.
- 17 Dec 2026, 11:41: FUKA res 11 out of memory again on the 256 GB pod, now with 8 ranks (10:31 UTC, ScaLAPACK redistribution xxmr2d): FUKA's dense solve at res 11 does not fit 256 GB. Pod 8qew7zavpbpej2 deleted (account has no pods; ~6.4 h at $1.76/h ≈ $11). Next: options for the frontier study's initial data (FUKA settings with fewer unknowns, a machine with more memory, or res 9 with its limits stated) to the owner.
- 17 Dec 2026, 09:11: FUKA res 11 on the rented 256 GB pod ran out of memory with 16 ranks at 07:18 UTC after 1.5 h, in ScaLAPACK's redistribution (xxmr2d); restarted with 8 ranks at 09:11 (the pod was idle for ~2 h, ~$3.5, missed by my 30-minute check because the previous check fell just before the failure). Site-wide naming rules applied (user): no company or model names in public text, reviews 'by the author with the assistance of an AI'; review files renamed; the research plan linked beside the original article. r/rust post rejected under rule 7; rules couldn't be fetched (Reddit blocks automated access); waiting for the owner to paste the rule.
- 17 Dec 2026, 07:01: user pre-approved publishing 0.9.3 (keep_density, branch feat/keep-density) once its release tests pass (GPU suite and integration test on the RTX 4090 after the benchmark check run).
- 17 Dec 2026, 06:45: user decision: Study 3 is Completed; the angular-momentum balance (2.8 % over) and the non-converging strain from double integration are listed as known limitations of the analysis (the waveform comparison rests on Ψ₄, which converges). Website and README updated. User asked to plan an announcement (D13's condition met).
- 17 Dec 2026, 06:31: 2g-b closed: the merger is not late. An independent AI review (reviews/review_study3_2026-12-17.md) found that the paper's t_max = 203.9 M, "extracted at 40M" in its text, was measured at r = 30: its Fig. 7 file is tMaxRad_BAMchi2_r30 and shows 201.05 M (4th order) and 201.8 M (2nd), the text's numbers being the same times in units of E_ADM (×1.010/0.996). At r = 30 ours are 200.7/200.3/200.7/200.6 M (coarse/1.2×/1.5×/wide, Z4c) and 199.6 M (BSSN): agreement to 0.4 M; the puncture orbits agree with the paper's Fig. 15 to −0.5…−0.7 M (ours slightly earlier). Checked in the main session: the figure's file name and values (rendered EPS) and our orbit times. Study 3's README, results, run-file comments, CHANGELOG ([Unreleased]) and the website (dry run, not deployed) updated. D13 (distribution_plan.md) kept the announcement passive "until 2g-b is resolved": that condition is now met; the owner decides. Study 3 still has two smaller open points (angular-momentum balance 2.8 % over; the double-integrated strain doesn't converge). Lesson: before a third test of our own, recompute the reference from the paper's figures.
- 17 Dec 2026, 06:17: user decisions: keep_density becomes the default in 0.10 (Breaking numerics change, after the golden set); GitHub CI pushed (token with workflow scope) and restricted to v* tags, PRs, weekly and by hand (owner: mind the Actions limits); rental approved and made: RunPod pod 8qew7zavpbpej2 (CPU3 memory-optimized, 32 vCPU, 256 GB, $1.76/h, stopAt 18 Dec 05:16 UTC, max $42) for FUKA res 11 (16 ranks); FUKA built there from commit 34513e8, then the res-11 solve from the res-9 solution.
- 17 Dec 2026, 09:57: 0.10 step 1, **C1.2 and C1.3** done on the worktree branch (no runner behaviour changed): `checkpoint::identity_v1` (0.9's `checkpoint_identities` strings as hand-written printers; `runner::checkpoint_identities` uses them; the 0.9 branch check moved from runner/branch.rs unchanged) with the golden-strings test over every format-2 run file under benchmarks/runs and studies/*/runs (SHA-256 per file recorded from the types' `Debug` at 81dc79e, the same as b10e350); `checkpoint::identity` v2 (canonical text per part: state, numerics, observers; device left out; `[inputs]` path, bytes, SHA-256 and LORENE's Γ and K), unit-tested, not yet used; `checkpoint::legacy` readers of NRCKPT02–05, NRCKFL01, NRCKFT01 and Simulation v3 into the 0.10 container (excision_radius, horizon_centres, branch_t0 lifted), tested on the P0.1 fixtures. The BNS identity test's reference values taken from main (e708bbd, keep_density in the run files). CPU suite 416 passed, 0 failed, 26 ignored (24 min on 4 threads; golden corpus 19/19 in 72 s); emulated GPU suite 54 + golden 19 + 5 doctests passed (23 min).
- 17 Dec 2026, 06:03: overnight network and memory: the laptop's Wi-Fi reconnected at 03:42 (NetworkManager's activation time), iconia's only at 05:46 when the owner reconnected it (owner: off at 03:30). FUKA res 11 with 6 ranks started ~05:30 during 0.9.2's tests — my queue's gate waited on a `roemer` process, and the test binaries have other names (my error) — and hit its 105 GB memory cap at 05:48: the cgroup killed only FUKA (21 GB per rank, ~126 GB in all: res 11 doesn't fit iconia even with 6 ranks). The script then restarted it WITHOUT the cap through its fallback (my error); stopped by PID at 06:03, beside the running benchmark check run (unharmed, t = 780). FUKA res ≥ 11 needs a machine with ≥ 192 GB: to be proposed.
- 17 Dec 2026, 05:53: iconia was offline 04:00–05:45 (kicked off the wifi, didn't reconnect; the owner reconnected it); its queue kept running. **0.9.2 published** (user approved): CPU suite green, GPU suite 54/54 + 5 on the RTX 4090, integration test 17/17 (log release_0.9.2.log); tag v0.9.2; five crates on crates.io; PyPI numerical-relativity and roemer 0.9.2 (Python tests 6 passed, 1 skipped); merged into main; guide-release at v0.9.2; versions table. The coarse benchmark with the counters is running on the 4090.
- 17 Dec 2026, 05:42: user decision: the benchmark run files (bns_g2_45km_n64/n96/n128/n96s/n128s) use failed_recovery = "keep_density" (on feat/keep-density, released with 0.9.3). Whether keep_density becomes the default in 0.10 is still open.
- 17 Dec 2026, 05:29: 0.9.3 candidate on branch feat/keep-density (7a89e07, on release-0.9.2): `[fluid.atmosphere] failed_recovery = "keep_density"` (default "atmosphere", unchanged bit for bit): a failed low-density recovery keeps D, sets ε to its cold minimum, takes the velocity from S and D with W ≤ 10, and recomputes S and τ (after RePrimAnd, Kastaun et al. 2021 sec. III.A; Cook et al. 2023 sec. 3.5, app. A). CPU and GPU bit for bit (GF22 extended, GF24). CPU analogue to t = 300: ΔM/M −3.06e-4 (default) → −6.1e-5 (keep_density; interventions −4.3e-7, the rest is outflow), stars and constraints unchanged within 0.2 %. Recommendation: keep_density in the benchmark run files; default in 0.10 for the owner to decide.
- 17 Dec 2026, 04:13: iconia unreachable since about 04:00 (Tailscale: offline, rx 0; ssh times out; the laptop's own network works). Last seen: 0.9.2's CPU suite green (17 groups), GPU suite at 35 passed, 0 failed; integration test, benchmark check run and FUKA res 11 queued behind it. Needs the owner to look at the machine.
- 17 Dec 2026, 03:11: Study 4's coarse member of the clean series (bns_g2_45km_n64, released 0.9.0, from t = 0, RTX 4090, 7.1 h) completed to t = 5000: horizon at t = 4806 (as before), M_irr 2.168 → 2.498 → 2.048 at t = 4998 (the same shrinking, a resolution artefact); the release gate's run works through. 0.9.2's tests started on the 4090 (GPU suite, integration test, CPU suite on the processor), then the coarse benchmark with the counters.
- 17 Dec 2026, 02:39: 0.11 SIGW: the 22 % excess of full GR over second order at 32³ is truncation error (feat/cosmology-sigw 9b22b50): it shrinks at order ~2.2 with resolution in the same box, is independent of A_ζ (third-order physics would scale with it; a small genuine non-linear part of ~−2 % at A_ζ = 1e-4 is seen), and both boxes give ~22 % at the same k⋆Δx; conventions checked against the papers' PDFs (2612.13329/13345), which themselves report ratios approaching unity only at 512³–1024³. Cause: WENO-Z5 on point values with a plain flux difference is second order for the quadratic velocity stress; a fourth-order face/difference variant (patch kept: fd4_experiment.patch) cuts the excess to −4.9 %/−2.6 % at 16³/24³ — not adopted, since Roemer reproduces the papers' scheme. New ignored test sigw_excess_is_truncation.
- 17 Dec 2026, 02:02: 0.9.2 prepared on branch release-0.9.2 (v0.9.1 + the rest-mass budget, review list B: counted interventions closing the budget to ~1e-14, the failure ring switched off on allocation failure, boxes following the horizon, ROEMER_GIT_COMMIT). The CPU analogue: failed recoveries below reset_below reset to atmosphere cause 85 % of the mass loss (2.6e-4 of 3.1e-4 by t = 300), outflow 15 %, regrid 0; proposed fix: keep D in failed low-density recoveries (Kastaun et al. 2021, arXiv:2005.01821) or start with reset_below near the floor. Queued on iconia after the series run: build, CPU suite, GPU suite, integration test, then the coarse benchmark with the counters. Publication approved by the user once the tests pass.
- 17 Dec 2026, 01:23: 0.10 step 1, three independent parts done on a worktree branch (on main 0.9.1; the 0.9.2 helper's files untouched): **P0.2** run files of format zero removed (Breaking); **C1.1** the checkpoint container (module `checkpoint`, no runner uses it yet): layout of design §3, streaming writer/reader, atomic save with .prev and fsync, .prev fallback on damage, unknown non-optional sections refused, finiteness scan, CRC-32 and SHA-256 in-crate (FIPS 180-4 vectors), 15 tests incl. every bit flip and truncation; **P0.3** .github/workflows/ci.yml (tests in five parallel jobs with complementary name filters, union checked with --list; clippy report-only; mdbook), runs once pushed. CPU suite 354 passed, 0 failed, 26 ignored (53 min on 4 threads beside another helper's tests; the largest CI share, 'the rest', 17 min); clippy 145 warnings, none in the changed code; mdbook builds.
- 16 Dec 2026, 23:47: user approved publishing the next release (0.9.2, the mass budget) once its tests pass, and pushing the GitHub CI once green; no rental (the coarse check run with the counting runs on the RTX 4090 after the series run, ~03:00–11:00).
- 16 Dec 2026, 23:32: user adopted from the arXiv digest of 16 Dec: (0.10) shift-weighted Kreiss–Oliger dissipation σ = σ₀ + c_p|β| as an option, off by default (arXiv 2612.25040; also bears on Study 4's post-merger lapse jitter), and the hot-star test with the SFHo table, minimum bound rest mass ≈ 0.254 M☉ (arXiv 2612.07422); (0.11 candidate) the bosonic core forming in a Γ = 2 star (arXiv 2612.18638); watch: the tidal g-mode resonance study (arXiv 2612.22738); 1.0 list: compact 4th/6th-order operators (2612.25040). Digest script to be fixed (HTTP 429 on 14 Dec, keyword filter missed nine papers on 12 Dec).
- 16 Dec 2026, 23:00: user decisions on the 0.10 step-1 design (design_0.10_step1.md): cleanup B6–B9 and B11 come after the six branches are ported (B1–B5 and B10 stay in step 1); the two excision behaviours (one-level: last horizon found; refined: largest ever) are kept in step 1 and unified later as an intended change (re-recording the integration test's star reference); the tensor crate archived and yanked (done).
- 16 Dec 2026, 21:48: **0.9.1 published** (documentation and packaging, code = 0.9.0; user approved releasing with the CPU suite only, no integration test, since no code changed): CPU suite green on iconia; tag v0.9.1; crates.io: numerical-relativity, -gpu, -cluster, roemer 0.9.1 (the tensor crate archived, five crates now); PyPI: numerical-relativity 0.9.1 (Python tests 6 passed, 1 skipped) and roemer 0.9.1; new READMEs on crates.io and PyPI; guide-release at v0.9.1. The mass-loss counting (review list B) becomes 0.9.2.
- 17 Dec 2026, 05:28: 0.9.3 (branch fix-mass on release-0.9.2, not pushed): `[fluid.atmosphere] failed_recovery = "keep_density"` (default "atmosphere", unchanged): a failed recovery below `reset_below` keeps D, RePrimAnd-style correction (Kastaun, Kalinani & Ciolfi 2021 sec. III.A; Cook et al. 2023 app. A: cold ε at ρ = D/W, u = |S|/(D h), W ≤ 10, S and τ recomputed at the end of the step, D untouched), counted under `reset_below` with 0 rest mass; CPU and GPU (fluid.cu `fl_kept_density`, ATM_ 7 values), vertex and cell fluids. Defaults bit for bit (analogue t_end 20, old against new: `roemer cluster compare` identical; the t = 300 default run reproduces 0.9.1's −3.06e-4), identity unchanged unless set. CPU analogue to t = 300, ΔM/M: default −3.06e-4 (interventions −2.60e-4), reset_below = 1e-15 (cold recovery) −7.2e-5 (τ ≤ 0 −1.2e-5), keep_density −6.1e-5 (interventions −4.3e-7, rest outflow 6.0e-5); ρ_max to 4 digits and H to 0.2 % the same, none unstable. Recommendation: keep_density in the benchmark's run files; default in 0.10 for the owner to decide.
- 16 Dec 2026, 20:57: user decision: legacy/ and tensor-core/ archived (branches archive/legacy, archive/tensor-core with history, tag legacy-final) and removed from main and the workspace; all 12 versions of numerical-relativity-tensor yanked on crates.io; README, guide (design, installation) and the website's Software tables updated. Releases now publish five crates.
- 16 Dec 2026, 20:23: user approved the 0.10 plan: step 1 (first, before merging the six branches): one run loop and one checkpoint format (review 5.6/5.7, with 1.13 and 1.14), the extension registry (5.10, one branch moved to it as the test), interface cleanup B, legacy to an archive; step 2: the six branches in review order, the neutrino-rate error 4.1 fixed first on leakage/M1, then 4.2–4.4; step 3: the frontier study (SROEOS APR table, FUKA data at res ≥ 11 — a machine to be proposed; coarse run first under D23). Order: 0.9.1 (mass count and fix) before 0.10. Automatic checks on GitHub (5.8) any day.
- 17 Dec 2026, 01:59: 0.9.1 list B tests on the laptop (worktree branch): CPU suite (release) 346 passed, 0 failed, 29 ignored; GPU suite emulated 53 passed, 2 ignored, 5 doctests (GF22 budget, GF23 ring among them); clippy: no new warnings; mdbook builds. Not yet on a card.
- 16 Dec 2026, 22:41: 0.9.1, review list B (branch worktree-agent-ab9cf089a81f28b4c, not merged): the rest-mass budget (module `fluid_budget`, series `fluid_interventions`: every intervention counted with its rest mass, outflow through level 0, regrids, remainder; CPU and GPU bit for bit, GF22 emulated), closure test `the_rest_mass_budget_closes` (remainder ~1e-14 of M per step, every path forced); the GPU failure ring switched off on a failed copy (GF23) and counted in `roemer check`; boxes follow the horizon's centroid once found (1.12); ROEMER_GIT_COMMIT and the "unknown" warning (3.5). CPU analogue of the benchmark (`runs/budget_analogue_cpu.toml`, to t = 300): ΔM/M = −3.06e-4, of which `reset_below` resets −2.59e-4 (85 %), outflow −4.6e-5, τ ≤ 0 −7e-7, floor +2e-8, regrid 0, remainder 5e-14. Proposed (not implemented): keep D on a failed surface recovery (RePrimAnd-style corrections, Kastaun, Kalinani & Ciolfi 2021, PRD 103, 023018; used by GR-Athena++, Cook et al. 2023 sec. III.5) instead of resetting to the atmosphere.
- 16 Dec 2026, 20:07: user refined D23: rented capacity is fine, but coarse runs first (also on rented cards); medium and fine only after the coarse run has shown the paper's results, not in parallel; the coarse run is the release gate. The rental proposal for Study 4's n96s/n128s is withdrawn for now; the coarse series run continues on the RTX 4090.
- 16 Dec 2026, 19:59: 0.9.1 started: Study 4's clean resolution series. Run files bns_g2_45km_n96s and n128s = the coarse file with every spacing divided by 1.5 and 2, same boxes (7 levels, boundary 1056, common half-width 30, star boxes 10.5); `roemer check`: 23.4 GB and 55.1 GB. The coarse member (n64) rerun from t = 0 with the released 0.9.0 code on the RTX 4090 (~8 h); LORENE export of the two new grids on the laptop. Medium and fine runs: rental proposal to the user (A100 80 GB / H100).
- 16 Dec 2026, 19:51: **0.9.0 published.** Final checks on 2934628: CPU suite green (iconia), integration test 17/17 within tolerance (log benchmarks/regression/logs/release_0.9.0.log), GPU suite 52/52 on the RTX 4090. Merged into main (a0545e2), tag v0.9.0; crates.io: numerical-relativity-tensor, numerical-relativity, -gpu, -cluster (new), roemer 0.9.0; all versions of nr-run (11) and nr-farm (6) yanked (D19); PyPI: numerical-relativity 0.9.0 (wheel abi3 + sdist; Python tests 6 passed, 1 skipped) and roemer 0.9.0 (pip install roemer==0.9.0 imports, version 0.9.0); guide-release at v0.9.0; website: 0.9 released, 0.10 in progress, news, `cargo install roemer`/`roemer run`, roemer cluster, extensions.
- 16 Dec 2026, 18:13: user approved: website deployed (independent review items 3 and 6, logos, Study 4's comparison) and main pushed; 0.9 to be published tonight once the integration test and CPU suite on 2934628 are green. Baseline integration test on 2f0ead5: 17/17 within tolerance (star identical to the last bit).
- 16 Dec 2026, 17:10: 0.9 release candidate (2f0ead5) on the RTX 4090: the GPU crate's full suite 52/52 + 5 doctests passed, 0 failed (77 min), including GF16 (covered cells), GF17 (strong field) and GF18 (superluminal faces, failure ring) on the card (independent review A9). The integration test runs now on the same build (a baseline; repeated after the list-A fixes).
- 16 Dec 2026, 16:26: user decision: release 0.9 as agreed (option A, honest framing of Study 4); the first task of 0.9.1 is a clean resolution series for Study 4 (three run files differing only in spacing, one build; coarse on the RTX 4090, medium/fine needing rented cards: to be proposed with price and cap), followed by the rest-mass investigation (with the independent review 1.9).
- 16 Dec 2026, 16:17: Study 4 inspiral/merger comparison (analysis of the three runs' outputs, scratchpad bnscmp/): merger time 8.01/8.08/7.92 ms (N = 64/96/128) against BAM WENOZ 7.83 and GR-Athena++ 7.28/7.64/7.73 (continuum 7.80); f_mrg 1.309/1.311/1.338 kHz against ≈ 1.34; peak R|h22|/M 0.230–0.233 against 0.221–0.236; 2.9 orbits. No convergence (merger time, frequency, phase); the three run files differ in more than the finest spacing (levels 7/8/8, coarsest 24/32/24, boundaries) and were run by different builds. Rest mass −8e-4…−1.3e-3 at merger, ~10⁴× GR-Athena++'s 1e-7, largest at the finest resolution: a software weakness to investigate after 0.9 (with the independent review 1.9). User agreed to this framing for 0.9.
- 16 Dec 2026, 15:47: user decision on 0.9: wait for the independent review (reviews/review_2026-12-16.md), check whether it affects the release, then release 0.9 as option A (Study 4: the coarse run reaches t = 5000; the black hole shrinks at this resolution, to be checked at higher resolution after 1.x).
- 16 Dec 2026, 15:41: coarse benchmark with the fix (2f0ead5) ran from t = 4668 to t = 5000 without stopping (29.5 min; covered-cell resets 470 against ~98,000 before); the excision follows the horizon (centre within 0.02 of the origin: the coarse hole does not drift). But the horizon still shrinks after t ≈ 4842: M_irr 2.496 → 2.048 at t = 4998, mean radius 1.79 → 0.86, residual 2e-3 → 2.8e-2; H_rms peaks 0.052 at t = 4848; central lapse rises from 0.06 to 0.09. Likely under-resolution (radius 2–5 cells at h = 0.375; the spinning remnant's horizon is small in these coordinates), to be checked at medium/fine. FUKA res 11 stopped by the kernel's out-of-memory killer (16 ranks × ~10 GB; the dense system 91,864² ≈ 68 GB): res 11 doesn't fit in iconia's 122 GB. Release tests for 0.9 started on the RTX 4090 (GPU suite, then the integration test).
- 16 Dec 2026, 15:10: M1 (feat/m1 b38b184) on the RTX 4090: the GPU crate's full suite 58/58 passed (incl. the M1 tests GF24/GF25/GR27), 0 failed, 78 min. The fix for the stop after black-hole formation (horizon search and excision follow the drifting hole, non-finite face fluxes zeroed, NaN recoveries rejected, W ≤ 10 in the cold fallback, χ floor in the fluid metric, failure snapshot; 5256792, merged into release-0.9-rc 2f0ead5) running on the coarse benchmark from t = 4668. Review brief for the independent review written (reviews/brief_review_2026-12-16.md).
- 16 Dec 2026, 14:11: first real FUKA data imported (feat/fuka-import on iconia; our own FUKA Γ = 2 binary, res 9, exported to the coarse BNS grid's 7.8 M points). Against LORENE's G2 binary at t = 0 on the same grid: rest mass 3.24840 vs 3.24801 (1.2e-4), ρ_max 9.5512e-4 vs 9.5466e-4 (5e-4), central lapse 0.82124 vs 0.82061, M_ADM (data) 3.00373 vs 2.99844; FUKA's EOS matches the evolution's to 4e-16. H_rms 5.6e-4 (common level) and 6.1e-4 (star box) vs LORENE's 9.9e-5 and 5.5e-5: FUKA's solution is at its starting resolution (res 9); a solve at res 11–13 is next before comparing constraints.
- 16 Dec 2026, 13:13: experiments: medium with excision lapse 0.3 and with Courant 0.125 both fail near t = 4000 at the same point (spacetime NaN at r ≈ 2.3). Coarse with Courant 0.125 reaches t = 5000 without NaN, but the horizon shrinks (M_irr 2.50 → 2.05, radius 1.73 → 0.86): unphysical, the failure only delayed. Cause under investigation (helper: failure snapshot, collapse reproduction, χ floor/gauge). D23: releases gated on the coarse runs; medium/fine after 1.x on the 4090; rentals stopped, checkpoints on iconia, pods deleted. Verification page cleaned (release test, Study 2, 0.8 items).
- 16 Dec 2026, 11:58: branching merged into release-0.9-rc (5118901; `roemer run --from CKPT FILE`). Coarse continuation stopped again at t = 4998, now with the diagnostics: 349 non-finite fluid cells in box (4, 0) at r ≈ 7.5 (lapse 0.59, √γ 3.2) — outside the black hole. Experiments started by branching: medium from t = 3944 on the A100 with excision lapse 0.3 and with Courant 0.125 (in parallel); coarse from t = 4668 on the RTX 4090 with Courant 0.125, then excision lapse 0.3.
- 16 Dec 2026, 11:33: 0.11 boson stars (5i) done on CPU and GPU (feat/boson-stars a8e46b8): complex scalar field with mini/self-interacting/solitonic potentials, equilibrium solver matching Helfer et al. Table 1, Evstafyeva et al. 2023 and L&P (M_max 0.633), boosts, Helfer's adjusted superposition (constraint error 19–28× lower), Noether observer, GF26/GF27/GR28 bit for bit emulated. Found: Helfer et al.'s eq. 25 as printed lacks the X² factor needed to reproduce their own table. Open for the benchmark: boxes that follow boson stars, a resolution series. Study 2 films published (collapse/migration side by side, the migration, the comparison table).
- 16 Dec 2026, 11:13: 0.11 cosmology (7g) done on CPU and GPU (feat/cosmology-sigw 801fe01): radiation fluid (WENO-Z5/HLLE, analytic recovery), periodic boundaries, the papers' cosmological lapse, Gaussian random field with rustfft, Ning et al. 2026 initial data, the GW spectrum (metric and Ã estimators), a second-order reference; FLRW to 1e-5 with 4th order, sound wave 4th–5th order; GF28/GF29 bit for bit emulated. Open: at 32³ the full-GR spectrum is 22 % above second order (same shape) — resolution study next; 512³ needs 121 GB (H200) or a low-storage RK. Medium BNS run: second stop at t = 3960 with NaN in the spacetime next to the black hole (also the coarse run's t = 4998 stop): branching being merged into the release candidate to diagnose from the t = 3944 checkpoint.
- 16 Dec 2026, 10:59: D22 (user): data placement — git for code/run files/small results, films on the website, large data out of git, citable study data on Zenodo. Medium run resumed at t = 3944 with the strong-field fix (release-0.9-rc 56ca243), the fine run's automatic continuation uses it too, the coarse run resumes after the migration film.
- 16 Dec 2026, 10:40: FUKA's Γ = 2 binary (the benchmark's, 30.474 apart, M_ADM,iso 1.515 each) converged on iconia (BNS_TOTAL_BC…09): Ω = 0.0091172 and baryon mass 1.6252 per star, against LORENE's 0.009116 and 1.62500 (0.01 %). Coarse run: horizon t = 4806, stopped at t = 4998 (non-finite state; data to 4998 complete) — given to the helper fixing the medium run. Study 2 migration film running on the RTX 4090. New NS logo on the site; GitHub social preview set.
- 16 Dec 2026, 09:42: medium run: horizon at t = 3424, then failed at t = 3960 in a finest-box cell just outside the excision radius (r ≈ 1.98 > 1.27, the first horizon's radius; α = 0.2018, √γ ≈ 41); helper fixing (excision radius following the growing horizon, IllinoisGRMHD-like resets near the horizon, identity unchanged). A100 pod's automatic stop moved to 20:00 local (user, ≤ ~$29 in total). Coarse run past its horizon (t = 4806) at t = 4920.
- 16 Dec 2026, 09:10: GRMHD + tables (feat/grmhd-tables 68b8020) on the RTX 4090: full GPU suite 53 passed, 0 failed (GF18–GF21, GR24). FUKA's full-binary stage converged (BNS_TOTAL…09); its boundary-condition stage runs. Medium run past its black hole (horizon t = 3424) at t = 3760.
- 16 Dec 2026, 08:36: 0.11 started in parallel (user): a read-only cost assessment of the frontier study (arXiv 2612.13345/13329) and boson stars (5i: complex scalar field, equilibrium solver, boosted/binary data with Helfer et al.'s remedy, CPU+GPU). GH, excision and the full sGB theory wait for 0.10's cleanup B (they touch the same core files).
- 16 Dec 2026, 08:28: D21 (user): extensions compiled in until 1.0; 1.0's extension pieces designed C-ABI-ready (plain data, narrow surface); dynamic loading a 1.x addition; crABI if stabilised.
- 16 Dec 2026, 07:28: D20 (user): study plugins become extensions (helper renaming on release-0.9-rc).
- 16 Dec 2026, 06:40: tabulated EOS + leakage (feat/leakage fe8ba7d, contains feat/tabulated-eos) on the RTX 4090: full GPU suite 52 passed, 0 failed (GF16, GF17, GR23, GF22, GF23, GR26 on the card). GRMHD+tables suite running next. The fixed 0.9 build is ready on both rented pods, which continue their runs automatically if they stop at the collapse.
- 16 Dec 2026, 05:13: collapse fix merged into release-0.9-rc (0d1d678): failed recoveries in cells covered by a finer level (≥ 4 cells inside) are reset to the atmosphere and counted instead of aborting (as Einstein Toolkit GRHydro skips restricted points); horizon searched every quarter of `every` once α_c < 0.3. Reproduction (Study 2 star on 4 levels) fails without, passes with; GPU mirror bit for bit (emulated). Queued on the RTX 4090 after the GPU test suites: the coarse BNS run resumes from the t ≈ 4600 checkpoint with this build, then the Study 2 migration film.
- 16 Dec 2026, 04:43: interface cleanup A1–A6 on release-0.9-rc (3e53ccf): [fluid] / [fluid.eos] / [fluid.atmosphere] table (checkpoint identity unchanged, test), observer keys validated, device out of the checkpoint identity (GPU↔CPU resume bit for bit, emulated), the guide's 14 Rust examples compiled as doctests, stale crate docs fixed, 17 MB of committed wheels removed. CPU suite 370 passed (was 353; +3 tests, +14 doctests); regression star case bit for bit.
- 16 Dec 2026, 04:29: M1 "interface" instability fixed (feat/m1 b38b184): not a refinement bug — one limiter factor scaled all source changes of a cell, so cells at the table's lowest Y_e lost every collisional source and the radiation streamed freely through dense matter; now separate limits for energy/momentum (τ ≥ 0) and lepton number (Y_e in the table), as R22 describe. Regression test fails before/passes after; LS220 star stable on one and two levels to t = 60, luminosities now agree between levels. Caveat: at the Y_e floor the ν̄_e mean energy becomes unphysical late (documented).
- 16 Dec 2026, 04:28: 0.10 M1: the growing ν̄e mode at the coarse–fine interface of the LS220 star found and fixed (helper worktree branch on feat/m1 9426423; not merged). Cause: one limiting factor θ for all of a cell's exchange; cells at LS220's lowest Y_e (0.035, the star's outer layers, just outside the refined box) wanted to emit ν_e, θ = 0 dropped every source there, radiation streamed freely through κΔx ~ 10² matter (traced: Newton converges, θ = [1, 0]). Fix: θ_E for E, F (τ ≥ 0), θ_N for N_νe, N_ν̄e (Y_e), CPU and m1.cu. New test: matter at the table's edge of Y_e on two levels (|F|/E ≤ 0.11 and ν_e E within 2 %; before 1.00 and 64 %). LS220 M1 test (ignored, now to t = 60): one and two levels pass (two levels failed at t = 50.4 before). numerical-relativity package 238 passed, 0 failed (25 ignored; +1 test); GPU crate emulated 57 passed (GF24, GF25, GR27), 2 ignored; workspace check, clippy (no new warnings in the touched files), mdbook pass. Open: at the Y_e edge the ν_e, ν̄e number is held while their energy is exchanged (ν̄e mean energy 44–57 MeV late in the LS220 run); GF24, GF25, GR27 on the RTX 4090.
- 16 Dec 2026, 04:10: out-of-core (feat/out-of-core-trees b1fc05d, the pinned-copy fix) on the RTX 4090: full GPU suite 48 passed, 0 failed, including GR18–GR21. Tabulated-EOS+leakage suite running next. FUKA reached the full-binary stage again.
- 16 Dec 2026, 02:41: coarse BNS run (dissipation 0.5) stable through the post-merger phase (jitter 0.004–0.008, H_rms ~1e-4); the remnant collapses from t ≈ 4700 (α_c 0.31 → 0.13 at 4782, ρ_c 2.8e-3 → 5.9e-3), later than Cook et al.'s ≈ 3860; the run failed at t = 4782 with NaN/con2prim failure in level 1 at (−18, 6, −6), a point covered by finer levels, before a horizon was found. Checkpoint from ~t 4600 kept (~/runs/bns_n64_ckpt_keep on iconia). Helper investigating covered-cell failures and the collapse handling (horizon search cadence, excision). The 4090 continues with the queued GPU test suites. Rename to roemer pushed to release-0.9-rc (63859e9); interface cleanup A1–A6 helper started.
- 16 Dec 2026, 01:14: user: the cluster crate is `numerical-relativity-cluster` (consistent with the library crates); the command stays `roemer cluster`.
- 16 Dec 2026, 01:08: user: the farm becomes `roemer cluster` (crate `roemer-cluster`), as it grows into distributed computing (4a/4b).
- 16 Dec 2026, 00:53: user decisions on the interface review: A1–A6 before 0.9; B at the start of 0.10; legacy to an archive.
- 16 Dec 2026, 00:53: M1 transport done on CPU and GPU (feat/m1 9426423, on feat/leakage): Minerbo closure, IMEX with R22's implicit 4×4 solve, the asymptotic-preserving HO/LO flux, refluxing; R22's standard tests pass (diffusion first order, equilibration, beam, shadow, Smit sphere, conservation 2e-13); GPU GF24/GF25/GR27 bit for bit emulated. Open: an instability at the coarse–fine interface in the LS220 hot star on two levels from t ≈ 30 (one level stable); M1 on refined grids marked test-only until fixed. Interface review saved (api_review_2026-12-16.md); /tmp cleaned (was full).
- 16 Dec 2026, 00:52: 0.10 M1 transport (THC_M1 after Radice et al. 2022) on a helper worktree branch (on feat/leakage fe8ba7d; not merged): module `m1`, `[neutrinos] scheme = "m1"`, observer per radius, fields, checkpoints; GPU `m1.cu` bit for bit (emulated GF24, GF25, GR27). R22's standard tests pass; open: a growing ν̄e mode at the coarse–fine interface in the LS220 star on two levels (one level stable). CPU suite 391 passed, 0 failed (33 ignored); GPU crate emulated 57 passed (new GF24, GF25, GR27), 2 ignored; hip check, clippy (no new warnings in the touched files), mdbook pass; LS220 M1 test passed (ignored test, to t = 30). Next: find the interface mode; GF24, GF25, GR27 on the RTX 4090.
- 16 Dec 2026, 00:38: user: no signpost versions; nr-run and nr-farm are removed from the repository and all their published versions yanked at 0.9.
- 16 Dec 2026, 00:36: user: yank all old nr-run and nr-farm versions at the 0.9 release (yanking allowed until 1.0); the signpost 0.9.0 versions stay; the nr-run/ and nr-farm folders leave the repository after 0.9.
- 16 Dec 2026, 00:33: user: the farm is a subcommand of the one program, `roemer farm …`, not a separate `roemer-farm` command (helper updated).
- 15 Dec 2026, 23:46: FUKA's Γ = 2 BNS solve on iconia aborted by a signal (prun: proc-aborted-strsignal) at the start of the full-binary stage, after the fixed-orbital-frequency stage had converged (file BNS_TOTAL_FIXED_OMEGA…09); cause not yet known (memory was ample). Restarted with the same config (it resumes from the solved stages), now with its exit code logged (~/fuka/runs/g2/run_solve.sh, first attempt's log solve_try1.log).
- 15 Dec 2026, 22:57: user: a day matters now → medium run on a rented community A100 SXM (RunPod pod x0qqbd8ij6peij, $1.39/h, stop at 16 Dec 14:55 local, at most $22; community H100s sold out; GPU checked: cuInit 0), taken out of the 4090 queue (run file renamed there); iconia pulls its results every 20 min to ~/runs/bns_n96_a100. RunPod spend so far: H100 fine run ~$20 to now (expected ~$110 total), A100 medium expected ~$18. 0.9 now expected 17 Dec.
- 15 Dec 2026, 22:47: user: nr-farm becomes roemer-farm in 0.9 as well (added to the rename helper's task); until 1.0 breaking changes are allowed.
- 16 Dec 2026, 14:10: the medium benchmark's spacetime NaN at t ≈ 3960–4004 (bns_g2_45km_n96 from t = 3944: r = 2.33, lapse NaN; same with excision lapse 0.3 and Courant 0.125) explained and fixed on a worktree branch (on release-0.9-rc 5118901). Cause: the hole drifted 0.75 along +y (lapse minimum, main-session numbers) while the horizon search and excision stayed at the grid centre (the failing point is inside the true horizon, outside the excised sphere and the 1.2 R resets); NaN face fluxes of states superluminal in the face metric; the cold fallback for α < 0.2 returned NaN primitives as success (NaN source → NaN spacetime) and gave W ≈ 740 (stress-energy ≈ 700 × the cell's energy). Fix (defaults, CPU and GPU bit for bit): search and excision follow `Horizon::centroid` (attribute `horizon_centres`); non-finite face flux → 0 (BAM, Thierfelder et al. 2011 sec. IV.D); non-finite conserved variables → failed recovery, non-finite metric → stop; cold fallback W ≤ 10 (IllinoisGRMHD GAMMA_SPEED_LIMIT); fluid metric χ ≥ 1e-6 (Brügmann et al. 2008). New: failure snapshot `failure_<name>_t<time>.h5/.xmf` (offending box, parent, finest boxes' last 4 fine steps once a horizon exists; per-box diagnostics in the log). Ruled out: algebraic constraints (~1% effect in a refined collapse), Z4c χ floor (exists in the RHS). Test collapse (Study 2 star, 4 levels, benchmark gauge/KO/fluid, off-vertex): stable to t = 250 (M_irr 1.461 → 1.430 → 1.436, ~5 points per horizon radius), unchanged by the fixes. Tests: tree-level superluminal face (stopped with D = NaN at 5118901, passes now), flux/recovery pieces, centroid, centres round trip, snapshot, GF18 (emulated). CPU suite (numerical-relativity) 223 + 2 + 8 doctests passed, 0 failed; emulated GPU fluid tests 20 passed, 0 failed.
- 16 Dec 2026, 11:45: feat/branch-from-checkpoint (ac8850c) merged into release-0.9-rc (56ca243) on a worktree branch and adapted: `roemer run --out DIR --from CHECKPOINT FILE.toml`; the numerics allowed to differ now name the `[fluid]` table (reconstruction within the same ghost cells, riemann, positivity, excision_lapse, `[fluid.atmosphere]`); resume identities via `runner::checkpoint_identities` (either device), branch identity of either device accepted; observers validated by OBSERVER_KEYS at parse. New test: a changed `[fluid] excision_lapse` may branch. CPU suite 380 passed, 0 failed, 31 ignored; emulated GPU fluid_tree 14 passed (GR-branch incl.), 1 ignored; guide and CHANGELOG updated.
- 16 Dec 2026, 10:33: the medium benchmark's stop at t = 3960 (bns_g2_45km_n96, GPU: con2prim D = NaN in box (7, 0) at r ≈ 1.98, α 0.2018, √γ 41; horizon found at 3424 with r = 1.270) fixed on a worktree branch (on release-0.9-rc 637082d): the excision radius was not frozen (every horizon find moved it) but cells just outside the horizon, in the strong field, still stopped the run on a failed recovery. Now, with the excision on, a failed recovery where √γ > 30 (`STRONG_FIELD_SQRT_GAMMA`, IllinoisGRMHD's Psi6threshold idea; its default 1e100 is off) or within 1.2 × the latest horizon radius is reset to the atmosphere and counted (attribute `strong_field_resets`); the excised radius only grows; a non-finite state now names its box, point, field, lapse. No new keys: the three benchmark run files keep their checkpoint identities (test with their FNV hashes). CPU and GPU bit for bit (GF17 emulated). The coarse run's non-finite stop at t = 4998 (after its horizon at 4806, ~50 000 covered resets): no path found by which reset fluid reaches the spacetime (sources use the primitives, the atmosphere after any reset; u reset at each stage's end); the new message will say where on resume.
- 17 Dec 2026, 16:15: 5j Proca stars done on branch feat/proca (on feat/boson-stars a8e46b8, for 0.11): built-in matter `proca::ProcaField` (Brito et al. 2016 action, Zilhão, Witek & Cardoso 2015 3+1 equations with the damped Gauss constraint; the curl of a evolved too; 22 fields), `proca::star` (shooting by |Φ_c| or ω, isotropic form, boost, plain superposition), run files `kind = "proca_star"`, observer `noether` (t, Q, max_abs_Phi), GPU `numerical_relativity_gpu::proca`. Validated against Sanchis-Gual et al. 2017 Table I (all five models) and Brito et al.'s M_max 1.058 / Q_max 1.088 (here 1.05812 at ω 0.87362, 1.08799); 3D constraints and the right-hand side at order 3.96; stable star drift order 3.86. Emulated GPU GF29, GF30, GR31 bit for bit. Full CPU suite: the library's tests 223 passed, 1 failed (the ω_min search, made robust since and passing), 24 ignored; the rerun of the whole suite and the full emulated GPU suite were still running at the commit.
- 16 Dec 2026, 11:32: 5i done on a worktree branch (on release-0.9-rc 1d37973, for 0.11): complex scalar field as built-in matter (`complex_scalar`, mini / self-interacting / solitonic, Noether charge) and boson stars (`boson_star`: equilibrium by shooting, isotropic form, boost, plain and Helfer et al. adjusted superposition), run files `kind = "boson_star"` and observer `noether`, GPU (`numerical_relativity_gpu::complex_scalar`, `GpuZ4c::for_grid`). Validated against Helfer et al. 2021 and Evstafyeva et al. 2023 Table 1 (five models, M and ω within 0.1 %) and the mini M_max 0.6330 at √(4π)A = 0.271; adjusted superposition 19×/28× lower H; stable star order 3.7 in its drift, unstable star collapses. CPU suite 383 passed, 0 failed, 32 ignored (372/31 before: 7 tests + 1 ignored convergence test + 3 GPU tests that skip + 1 doctest); emulated GPU GF26, GF27, GR28 and the refine/refine_tree tests (GR1–GR10) bit for bit; hip check clean; clippy 128 warnings for the two crates, none new; mdbook builds. Note: Helfer et al.'s eq. 25 needs the X² on its pressure term (TOV form) to give their Table 1.
- 16 Dec 2026, 08:17: D20 done on a worktree branch (on release-0.9-rc 0d1d678): study plugins are now extensions, a clean rename without aliases: trait `numerical_relativity::extension::Extension` (module `plugin` → `extension`, `Prepared` with it), `roemer::cli::builtin_extensions`, `main_with(args, extensions)`, command `roemer extensions`, `[package.metadata.roemer] extensions`, Python `nr.extensions()`; guide chapter extensions.md (plugins.html redirects), other chapters, roemer/README, CHANGELOG [Unreleased] (Breaking), distribution plan D20, roadmap 6x-g. Behaviour unchanged. CPU suite 372 passed, 0 failed, 31 ignored before and after (doctests included, the chapter's two examples compile); clippy 168 warnings, none new; python crate checks; mdbook builds.
- 16 Dec 2026, 04:40: interface review A1–A6 done on a worktree branch (on release-0.9-rc 63859e9): A1 a `[fluid]` table (`eos`, `gamma_th`, `reconstruction`, `riemann`, `positivity`, `excision_lapse`) and `[fluid.atmosphere]` (`threshold`, `reset_below`, `cold_below`, `pressure_floor`, `profile`) for the unreleased 0.9 keys; explicit pieces are `[fluid.eos] kind = "piecewise"`, so 0.10's `kind = "tabulated"` and `mhd`/`b_max`/… keys fit as they are; `[evolution] fluid_excision_lapse` read with a note; only the reader changed: new-layout files give byte for byte the Debug form (checkpoint identity) 63859e9 printed for the old layout (test); benchmark run files, guide, CHANGELOG updated. A2 `[[observe]]` keys and types checked (`runfile::OBSERVER_KEYS`). A3 checkpoint identity with the device normalised, old GPU identities accepted; GF3/GR2/GR11 resume across devices bit for bit (emulated). A4 the guide's 14 Rust examples compiled as doctests. A5 crate docs. A6 python/dist*/ wheels and two __pycache__ files untracked, ignored. CPU suite 370 passed, 0 failed, 30 ignored (353 before + 3 tests + 14 doctests); emulated GPU run-file/fluid tests 9 passed; clippy 262 warnings before and after; mdbook builds; the shortened regression star case (t_end 2, CPU) with 63859e9 and with this build: every series identical (roemer cluster compare), likewise a SLy star with every fluid key in the old layout (63859e9) and the new.
- 16 Dec 2026, 05:08: the coarse benchmark's stop at t = 4782 (NaN in box (1, 0), spacing 12, deep under the finer boxes, as the remnant collapsed, α_c 0.128, no horizon yet) explained and fixed on a worktree branch (on release-0.9-rc): Berger–Oliger evolves covered cells and any failed recovery stopped the run; now a failed recovery at least 4 cells inside a finer box's active region is reset to the atmosphere and counted (log, attribute `covered_resets`), as GRHydro on Carpet skips restricted points; and the `horizon` observer of refined star runs searches every `fast_every` (default every/4) once the central lapse is below `fast_below_lapse` (0.3). Both defaults: run file and checkpoint unchanged, the coarse run resumes from its t ≈ 4600 checkpoint with the same file. CPU and GPU bit for bit (GF16 emulated). Tests: covered NaN gives the clean run's state bit for bit (flat and coupled); Study 2's star on 4 levels from h = 2 with the benchmark's numerics stopped at t = 24.5 before, completes to t = 45 now (horizon at 22 with the fast search, 24 without). CPU suite 351 passed, 0 failed, 31 ignored (3 tests added, 1 ignored); emulated GPU fluid tests 17 passed; clippy 168 warnings, none in the changed files.
- 16 Dec 2026, 02:22: D19 done on a worktree branch (on release-0.9-rc + main's 0.8.2): the program nr-run is now `roemer` (crate `roemer/`: the program, its library `roemer::cli` behind the default feature `cli`, still the facade of the core; `[package.metadata.roemer] plugins`), the run farm nr-farm is now `roemer cluster …` (library crate `numerical-relativity-cluster` in `cluster/`, default feature `cluster`; state `~/.roemer-cluster`, old `~/.nr-farm` read with a notice); crates nr-run and nr-farm removed (no shims; user yanks at release). Guide chapter cluster.md (farm.html redirects). CPU suite 353 passed, 0 failed, 30 ignored before and after; a shortened star case of benchmarks/regression run with the old nr-run and the installed roemer: every series identical bit for bit; clippy 168 warnings before and after; publish dry-run of the crate chain incl. roemer and numerical-relativity-cluster passes.
- 15 Dec 2026, 22:45: D19 (user): the program becomes `roemer` in 0.9 (`cargo install roemer`), `nr-run` renamed outright (one-time break); helper started on release-0.9-rc.
- 15 Dec 2026, 22:38: GitHub repository renamed to ncnielsen/roemer (user); old address redirects (301); links updated in the repository, the guide branch and the website, comments (giscus) checked; remotes on the laptop and iconia updated; local folder names unchanged. Get started page: roemer crate and a Python section.
- 15 Dec 2026, 22:30: PyPI facade `roemer` 0.8.2 uploaded with a one-time account-wide token from the user (file ~/.pypi-roemer-token, never shown); `pip install roemer` checked (import roemer 0.8.2). The user replaces that token with one scoped to the roemer project. Release 0.8.2 complete on crates.io and PyPI.
- 15 Dec 2026, 22:24: release 0.8.2 (the name Roemer; no code change): CPU suite 285 passed on iconia; 7 crates on crates.io incl. the new facade `roemer`; PyPI numerical-relativity 0.8.2 (wheel with `import roemer`, 7 Python tests passed); tag v0.8.2, merged into main, guide-release at v0.8.2, website deployed. The PyPI facade `roemer` was refused (403): the stored token is scoped to numerical-relativity; a first upload of a new project needs an account-wide token (user).
- 15 Dec 2026, 21:38: D18 (user): facade packages `roemer` on crates.io and PyPI from 0.9, `import roemer` in the wheel, Cargo renaming in the guide. README and the GitHub repository's About (description, homepage, topics) now say Roemer; announcement posted in Discussions (#6, approved by the user).
- 15 Dec 2026, 21:15: name Roemer on the website (Home, Software, About "The name", news); logo NR kept, no domains (user). For the 0.9 release: README and guide title "Roemer", crates.io/PyPI descriptions starting "Roemer: …", a CHANGELOG line; crate names unchanged.
- 15 Dec 2026, 21:13: user decision D17: the software's name is Roemer (Rømer), crate names unchanged. Fine run on the H100 slowed after the box merger (11.6 s/M), done ~12:00 16 Dec; automatic stop moved to 16 Dec 20:00 local (cap ~$110).
- 15 Dec 2026, 20:46: H100 pod: automatic stop moved to 16 Dec 14:00 local (run expected ~07:00; cap now ~$82); iconia pulls the fine run's results (without checkpoints) every 20 min to ~/runs/bns_n128_h100, independent of the laptop; the pod's own RunPod key can't stop it (Unauthorized), so no in-pod watchdog. Neutrino leakage done (feat/leakage fe8ba7d: Ruffert rates as THC/NRPyLeakage, Neilsen optical depths, GPU GF22/GF23/GR26 bit for bit emulated; in the 4090 test queue). M1 helper started on feat/leakage.
- 15 Dec 2026, 20:44: 0.10 neutrino leakage done on a helper worktree branch (on feat/tabulated-eos 26c0774; not merged): module `neutrinos` (Ruffert et al. 1996 rates as NRPyLeakage, Neilsen et al. 2014 optical depths, operator split as THC), `[neutrinos] scheme = "leakage"`, `neutrinos` observer, checkpoints; GPU `leakage.cu`. CPU suite 374 passed, 0 failed (32 ignored); GPU crate emulated 53 passed (new GF22, GF23, GR26), 2 ignored; hip check, clippy (no new warnings in the touched files), mdbook pass; LS220 leakage test passed (ignored test, scratchpad table). Next: GF22, GF23, GR26 on the RTX 4090; then M1.
- 15 Dec 2026, 19:43: fine benchmark run (bns_g2_45km_n128, dissipation 0.5, release-0.9-rc 8233521) started on a rented H100 SXM: RunPod pod peavt194v7uuj5 (EUR-NO-2, $4.39/h, stop at 17 Dec 19:16 local, at most $211), 26.8 GB of the card in use; SSH key for rental pods ~/.ssh/runpod_nr (registered with RunPod). Coarse run on the RTX 4090 at t = 600.
- 15 Dec 2026, 19:26: user: 6x-g step 2 (plugins that add pieces to format-2 run files: an initial-data kind, a source, an observer) goes into 1.0 with the stable interface.
- 15 Dec 2026, 19:19: hardware split (user): 0.10's frontier study runs at home on the RTX 4090 (commodity hardware); 0.11's runs in parallel on rented GPUs (each rental approved with price and stop time), GPU tests of new code on short rentals or at checkpoint pauses. Claims: 0.10 "run on commodity hardware"; 0.11 "run on rented data-centre GPUs; bit for bit the same on an RTX 4090, which reproduces it in N days" (N measured).
- 15 Dec 2026, 19:12: 0.11 plan (user): 5i, 5j (Proca stars; superradiance to 0.12), 7b generalized harmonic formulation and 2n excision moved into 0.11, 5k scalar–Gauss–Bonnet in the full theory (modified harmonic gauge), 7g cosmology; studies: scalar-induced GWs (frontier), boson-star head-on and GH binary black hole vs Z4c and SXS:BBH:1132 (benchmarks); 7a DG stays in 1.0. About 4 weeks of software after 0.10, 0.11 around mid-February. Website versions table updated.
- 15 Dec 2026, 19:10: 0.11 planning (user): superradiance (part of 5j) moves to 0.12 with excision and hyperboloidal slices; 0.11's frontier study is scalar-induced gravitational waves in full GR (arXiv 2612.13345 / 2612.13329, with 7g); benchmark a boson-star head-on collision (parameters from the source). Open: how to do scalar–Gauss–Bonnet (order-reduced in Z4c, or the full theory with the generalized harmonic formulation). Fine benchmark run: renting one H100 SXM (RunPod, $4.39/h, stop after 48 h, at most $211; user approved).
- 15 Dec 2026, 19:02: 0.10 GRMHD + tabulated EOS merged on a helper worktree branch (on feat/grmhd-ct 004437e + feat/tabulated-eos 26c0774; not pushed): magnetised Palenzuela recovery with P(ρ, ε, Y_e) via the table's T(ε) inversion, T from the root's ε, states carry Ye/T in the magnetised fluxes, D Ye advected and refluxed with the field; CPU and mhd.cu (also fixed the MHD kernel indices shifted by eos_set_table). IGM fidelity: third-order line-averaged prolongation of A, Φ̃ (cubic Lagrange on vertex directions), level-0 linear extrapolation of A, Φ̃ (eqs. 39–40), W ≤ 10 and 0.9 P_cold ≤ p ≤ 100 P_cold (sec. 3.4) as `[fluid] w_max`, `p_limits`, `a_outer` (defaults as IGM). `[fluid] e_mag` (2.5e49 erg = 1.399e-5 M_sun c²); `fields` observer B, b2, divB. Field loop after one crossing: MC 0.291/0.699/0.857 at 64/128/256, PPM 0.800/0.916, WENO-Z 0.825/0.885 at 64/128 — converging, no EMF defect (HLLE diffusion; B&S 2011: |b| −6% over two crossings with HLLD at 256 × 128). Table star vs Γ-law star: pointwise round-off (speeds to the table's χ, κ interpolation), evolution differs by truncation error (T reconstructed at faces). CPU suite 386 passed, 0 failed (32 ignored); GPU crate emulated 54 passed (new GF21), 2 ignored; hip check, clippy (no new warnings in the touched files), mdbook pass. Next: GF17–GF21, GR23, GR24 on the RTX 4090.
- 15 Dec 2026, 18:41: experiment A holds to t = 2700: with dissipation 0.5 (the comparison codes' value) the post-merger lapse jitter stays at 0.005–0.009 (0.05 with 0.1) and H_rms about 1e-4 (3.5e-4). Experiment B stopped (not needed). The benchmark run files set dissipation = 0.5 (release-0.9-rc 8233521, README section "Dissipation: why 0.5"). Queue on the RTX 4090: coarse run from t = 0 (~8 h) → GPU suites of out-of-core, tabulated EOS, GRMHD → medium run (~30–36 h) → Study 2 migration film. 0.9 about 18 Dec.
- 15 Dec 2026, 18:37: user decisions for 0.10: the study's APRLDP table (SROEOS + Timmes) and its FUKA initial data (T = 0.01 MeV, β-equilibrium) are generated by us, the authors are not asked beforehand (D16 stays: results offered afterwards); neutrino leakage starts now. A day of timeline is not worth a rental (user). Experiment A (dissipation 0.5) damps the post-merger lapse jitter (2220–2340: 0.0057 vs 0.0145); FUKA built on iconia (user-installed packages), solving the Γ = 2 benchmark binary as a cross-check of the FUKA import against LORENE. Branches pushed: feat/out-of-core-trees (b1fc05d, pinned-copy fix), feat/tabulated-eos (26c0774), feat/grmhd-ct (004437e), feat/fuka-import (cbd57ed), feat/branch-from-checkpoint (ac8850c).
- 15 Dec 2026, 14:57: 0.10 tabulated nuclear EOS done on a helper worktree branch (on release-0.9-rc 704e209; not merged): `eos::tabulated` (stellarcollapse HDF5, trilinear, exact T(ε) inversion, Palenzuela con2prim, β-equilibrium cold slice), `[fluid.eos] kind = "tabulated"`, evolved D Ye with refluxing, cells keep T; CPU and GPU kernels. CPU suite 405 passed, 0 failed (32 ignored); GPU crate emulated 49 passed (new GF16, GF17, GR23), 2 ignored; hip check, clippy (no new warnings in the touched files), mdbook pass; old equations of state unchanged: four shortened runs (the release test's collapsing star to t = 1, a SLy star one level with WENO-Z/HLLC/positivity, two SLy stars on chains with MP5/HLLC coupled, a Γ = 2 star on two levels) equal the 704e209 build bit for bit; LS220 checked (scratchpad, not in git). Next: GF16, GF17, GR23 on the RTX 4090; FUKA import with a table; the study's APR (SROEOS) table.
- 15 Dec 2026, 14:12: post-merger instability: literature comparison done (helper; branch feat/branch-from-checkpoint ac8850c: `nr-run run --from CHECKPOINT`, branching a run with changed numerics, CPU 416 passed, emulated GPU bit for bit). Main differences to the comparison codes: Kreiss–Oliger 0.1 vs 0.5 (Cook et al. 2023 §3.5, Daszuta et al. 2021), and our 3-point refinement band without buffer zones vs BAM's 6 (Brügmann et al. 2008 §IV). The boxes merge into one at t = 96, so the merge isn't the onset. Experiments queued on the RTX 4090 after the diagnostic run, branched at t ≈ 1650: A dissipation 0.5, B Courant 0.125; then the Study 2 migration film. Collapse film published on the Study 2 page; side-by-side collapse/migration film with an explanation requested by the user. Website: version table from 0.1 (user); Einstein quote only on Home (user).
- 15 Dec 2026, 12:45: 5c GRMHD (0.10) on a worktree branch: vector potential in the generalized Lorenz gauge on the cell-centred refined fluid (IllinoisGRMHD's method, as Wen et al. 2026), Palenzuela recovery, HLLE; processor and GPU (GF18–GF20, GR24 bit for bit in emulation; RTX 4090 to run). Checks: CPU suite 0 failed (solver lib 218 passed, 21 ignored), GPU crate emulated 51 passed, 2 ignored; hip check, mdbook, clippy no new warnings; runs without [fluid] equal the base build (shortened star and refined cases). Not merged.
- 15 Dec 2026, 12:14: 0.9 benchmark, coarse run (bns_g2_45km_n64, RTX 4090) failed at t = 3540 (11:21): NaN / con2prim failure, lapse 3e24 in level 2 at (15, −99, −9). Before it: the central lapse jitters with a growth of about ×2 per 300 M from the merger (t ≈ 1700), H_rms on level 6 grows from 8e-5 to 6e-3, α > 1 near the edges of the finest levels from t ≈ 2880; the remnant had not yet collapsed (paper: ≈ 3860). Merger and early post-merger data (to t ≈ 2400) are usable. Medium run held back; diagnostic rerun with dense output on the card; a helper compares the dissipation, gauge and refinement-boundary settings with the papers and adds branching a run from a checkpoint with changed numerics. Release candidate GPU suite on the RTX 4090: 48 passed; out-of-core GPU tests: GR20/GR21 passed, GR18/GR19 FAILED on the card (bit-for-bit differences; emulated they pass) — back to the out-of-core work. Study 2 films: collapse running on iconia's CPU; migration moved to the GPU queue (CPU too slow).
- 15 Dec 2026, 12:34: benchmark post-merger growth (coarse run failed at t = 3540): literature numerics table (KO σ, Courant, gauge, buffer zones; Cook 2023, Daszuta 2021, Thierfelder 2011, Brügmann 2008, Hilditch 2013, Doulis 2022, Dietrich 2015) against ours, suspects ranked (helper). New: `nr-run run --from CHECKPOINT FILE.toml`, which branches a refined fluid run from another run's checkpoint with changed numerics (dissipation, courant, fluid_*, atm_*, gauge, observers; grid and initial data must match; also from 0.9 checkpoints). A branch with an identical file equals the straight run bit for bit from the checkpoint's time; CPU and emulated GPU tests.
- 15 Dec 2026, 11:02: 0.9 release candidate: feat/bns-benchmark merged onto main (0.8.1 + Study 3 move + BSSN results) on a worktree branch; out-of-core trees not merged (0.10). CHANGELOG: the 0.9 entries under Unreleased, 0.8.1 and older byte-identical to main. CPU suite 353 passed, 0 failed (30 ignored); GPU crate emulated 47 passed (incl. GP19, GR10 BSSN; GF1–GF15, GR11, GR15–GR17), 2 ignored; hip check, python check, mdbook pass; clippy no new warnings. Release-test inputs: the star and head-on cases (shortened, CPU) equal main's build bit for bit. Next: the GPU suite on the RTX 4090.
- 15 Dec 2026, 09:28: user decision: release 0.9 with the coarse and medium benchmark resolutions (about 16 Dec); the fine one runs afterwards on the RTX 4090 (fits in-core with the pooled work arrays of feat/out-of-core-trees, ~20.5 GB planned) and is added to Study 4 when done (~20 Dec). Out-of-core trees done on that branch (GR18–GR21 bit for bit in emulation); the host tier writes terabytes per hour when large parts stream, so an NVMe tier only for the coarsest boxes, if ever.
- 15 Dec 2026, 06:22: user: no rental for the BNS benchmark. 0.9 is released with the coarse and medium resolutions run on the RTX 4090; the fine resolution (30–55 GB) follows on the same card with out-of-core refinement trees in 0.10 (commodity hardware).
- 15 Dec 2026, 05:49: Study 4's failure at the second coarse step (GPU and processor alike) was the Gamma driver: η = 2 with coarsest Δt = 6 (η·Δt = 12, RK3 limit ≈ 2.5, Schnetter 2010). Papers: GR-Athena++ η = 2/M (Daszuta et al. 2021) with one global time step, BAM η = 0.3 (Thierfelder et al. 2011) with Berger–Oliger only on inner levels; the run files now use η = 0.25 (η·Δt ≤ 2 on every file), and run files with η·Δt > 2 are refused. Coarse file on the CPU to t = 36 (52 min): stable, ρ_max 9.547 → 9.394e-4, rest mass −1.0e-5, stars 14.8° round. Merged the atmosphere helper (a7dba3b: rho_atm = 1e-16 options). Also fixed: refined fluid checkpoints dropped the higher-order scheme (4 ghost layers) on resume; GR17 (benchmark combination, emulated) bit for bit.
- 15 Dec 2026, 04:53: BNS benchmark: the trial on the 4090 stopped at t = 6; not a GPU bug: the Gamma-driver damping η = 2 is unstable on coarse levels (η·Δt = 12 > ~2.5, RK3 limit; Schnetter 2010); the processor fails identically. Atmosphere options done (branch feat/atmosphere-09: atmosphere rest mass 0.95 → 1e-6 M☉ at ρ_atm = 1e-16). Gauge fix (η from the reference papers or position-dependent) on a helper.
- 15 Dec 2026, 04:11: atmosphere for low floors (helper, on ce1f227): diagnosis — every failed recovery at low floors (about 43 000 in LORENE runs at h = 1, floors 1e-10 … 1e-16, MC and WENO-Z+HLLC+pp) is a star-surface cell with τ < D(W − 1) (no pressure fits) at the star's densities (D up to 1e-5), while the fallbacks sat at 1e4/1e6 ρ_atm; options under `[evolution]`: `atm_threshold`, `atm_reset_below`, `atm_cold_below`, `atm_pressure_floor`, `atm_profile = { r0, power }` (GRHydro's fall-off), CPU and GPU (fluid.cu, fluid_cells.cu, eos.cu), GF15 bit for bit in emulation, defaults unchanged bit for bit (5 fluid run files and the coarse benchmark's first step against a build of ce1f227); benchmark files now ρ_atm = 1e-16 with the fallbacks at 1e-6/1e-4 and pressure floor 1e-22: atmosphere 0.95 → 1e-6, stars unchanged (ρ_max to 6 digits, H to 0.1%). Found: the benchmark files stop at t = 6–12 with η = 2 (RK3 limit η Δt < 2.5 broken on the coarse levels, also in ce1f227); η = 0.2 runs; η left to the user.
- 15 Dec 2026, 02:11: 0.9 integration branch (integrate-0.9: 5f + GPU port, 5d, 5e, 5g, 5l) on the RTX 4090: GPU suite 43/43 incl. the slow tests, all new fluid tests bit for bit. Benchmark run files and LORENE stars with following boxes on feat/bns-benchmark (GR16 running); atmosphere floor fix on a helper.
- 15 Dec 2026, 01:43: RELEASE 0.8.1 published (pre-approved): six crates, PyPI 0.8.1 (7 Python tests on the wheel), tag v0.8.1, guide at v0.8.1, website (version plan, milestones, capabilities, news). Integration test 17/17. The changelog heading was written on the 14th; the release went out after midnight, so it is dated 15 Dec in the repository (the published crates' copy says the 14th).
- 15 Dec 2026, 01:13: boxes that follow imported stars (helper, on 29147d5): `kind = "lorene"` with `chains_from`/`follow`/`track`; centres from `[[initial_data.star_centre]]` (`lorene-export --centres`), checked against the centres now in the values file (NRLVAL02) to a finest cell; `[grid] common_points`; `waves` on refined fluid runs. CPU test equal to `kind = "stars"` to 2e-13, chains moving, resume bit for bit; GR16 emulated bit for bit. Study 4 (`studies/neutron-star-merger/`): run files at finest 0.375/0.25/0.1875 (Cook et al. 2023 N = 64/96/128), GPU memory 12.7/12.4/29.1 GB at the start, about 16/23/55 GB after the merger (fine does not fit the 4090); estimated 2/6/20 h on the 4090 (fluid step 1.30 × vacuum on the CPU). Smoke test of the coarse file with the real data (7.8 M points, one coarse step on the CPU, 514 s): centres, masses (ADM 2.99844), orbit motion, every observer.
- 15 Dec 2026, 00:24: 0.9 fluids integrated on one branch (helper, on 5d460c7 = 5f + its GPU port): merged 5l (tracers; refined GPU runs copy the state back at tracer steps, GR11 with tracers), 5e (EOS; the refined GPU module writes the EOS table, fc_stress_cells' enthalpy from eos.cu; tracers' ε from the EOS, h_∞ = 1 for both EOS kinds; emulate: one library copy per module load so `__device__` tables are per module), 5g (LORENE: the data's polytrope as Eos::GammaLaw, values off it refused; refined grids with fixed boxes, `lorene-points` adds cell centres; GPU), 5d (higher-order numerics; its recovery fallback moved into Eos::to_prim/eos_to_prim for both EOS kinds). GPU numbers: 5d GF11–GF12, 5e GF13 (values, SLy one level), GF14 (SLy refined, new), GR15 (LORENE refined run file, new). CPU suite 339 passed; emulated GPU fluid/EOS tests all equal bit for bit (GF10 too, 7 min); to run on the RTX 4090.
- 14 Dec 2026, 23:40: 2g-b: BSSN at 1.5× resolution puts R1's Ψ₄ peak at r = 40 at t = 212.2 (coarse 210.3), common horizon from 160 (158): BSSN converges towards Z4c (213.1–213.6 at every resolution). So the formulation does not explain the ~7 M to the paper either; the coarse BSSN run was simply less accurate. Checked: the paper's pre-collapsed lapse is α = ψ₀⁻² with ψ₀ = ψ_BL + u (its Eqs. 4, 8), the same as ours (the full ψ).
- 14 Dec 2026, 23:05: 5d (helper, branch on 5d460c7): higher-order fluid numerics as run-file options (WENO-Z, PPM, MP5; HLLC; positivity limiter), one level and refined (4 ghost layers, refluxing exact), processor and GPU (GF11, GF12 bit for bit in emulation); WENO-Z/MP5 fifth order on a smooth wave, TOV ρ_c drift 5× below MC; default runs unchanged bit for bit. GF11/GF12 to run on the RTX 4090.
- 14 Dec 2026, 22:27: 5l done on branch feat/tracers-5l (tracers: trilinear, Heun on the evolution's states, Foucart et al. 2021 Bernoulli/geodesic unbound criteria; rotation test order 2.00; GF3 extended). Merge note: the refined-fluid GPU path must copy the state back at tracer steps.
- 14 Dec 2026, 22:24: user pre-approved release 0.9 (crates.io and PyPI), to be published once its integration test (and the benchmark study's GPU checks) pass.
- 14 Dec 2026, 22:17: 5f on the GPU (helper, branch on fa7151d): refined fluid runs (`device = "gpu"`) evolve on the card, every step on the device, centres of rest mass and box moves through the processor; checked without a card by the new `emulate` feature (kernels as C++, -ffp-contract=off): GF6–GF10 and GR11 equal the processor bit for bit, FMA and reversed-sum controls fail. CPU suite 463 passed. GF6–GF10 (GF10 ignored: --include-ignored) and GR11 to run on the RTX 4090.
- 14 Dec 2026, 22:05: out-of-core design accepted by the user: RAM tier first, NVMe tier designed in and decided after measuring write volume.
- 14 Dec 2026, 21:58: user: the 0.10 frontier study, run on one RTX 4090, is to be announced as such (news, forum, study page): commodity hardware.
- 14 Dec 2026, 21:57: 0.10 study chosen by the user: Wen et al. 2026 (arXiv 2605.30548), model 0000. Added to 0.10: a FUKA importer and out-of-core evolution for refinement trees, so the study runs on hardware anyone can buy (an RTX 4090 and 128 GB of RAM; about 10–16 days at 223 m, estimate).
- 14 Dec 2026, 21:37: 0.10 planned with the user: tabulated EOS, GRMHD with constrained transport, neutrino leakage, M1 transport (in 0.10), then a frontier study (magnetised remnant / neutrino winds) from candidates checked in the sources.
- 14 Dec 2026, 21:32: soft launch: the user posted the announcement on users.rust-lang.org (category announcements); it and the new account wait for the forum's moderators. r/rust follows once it is published.
- 14 Dec 2026, 21:21: Rust community soft launch approved by the user (stage 2 of D13): users.rust-lang.org, then r/rust, then This Week in Rust; the user posts under their own name (draft in 08_documentation/outreach/).
- 14 Dec 2026, 21:15: user pre-approved release 0.8.1 (BSSN), to be published once the integration test passes.
- 14 Dec 2026, 21:14: 5e on the processor and the GPU source (helper, branch on fa7151d): piecewise polytropes (Read et al. 2009 fits, SLy crust) with a thermal part Γ_th; SLy M_max and R_1.4 within 0.05 % of Read et al.'s fit; arithmetic-only pow so the GPU gives the same bits (checked as C++ against the Rust); runs without `eos` unchanged bit for bit. GF7 to run on the RTX 4090.
- 14 Dec 2026, 21:09: 5l on the processor (helper, branch on fa7151d): tracer particles (`kind = "tracers"`), Heun on the evolution's states with trilinear interpolation on the finest box; histories of position, ρ, ε, v, −u_t, −h u_t, unbound (Bernoulli default, geodesic optional; Foucart et al. 2021) and status. Uniform flow exact, rotation second order, static star within its own surface velocities, boosted star followed to 0.7%, stop/resume bit for bit. GPU equality by construction (state copied back at tracer steps); GF3 extended, to run on the 4090.
- 14 Dec 2026, 21:00: 5g (LORENE import) on its branch: `kind = "lorene"`, `nr-run lorene-points`, `tools/lorene-export`. LORENE built here without root (Einstein Toolkit snapshot, FFTW/GSL headers from source, no Fortran). Benchmark G2_I14vs14_D4R33_45km: baryon mass within 6e-5 of 3.25001 at h = 1, 0.75, 0.5; ADM mass 2.9988 ± 0.0005 extrapolated in radius against 2.99844; H inside the stars 1.1e-5, 3.9e-6, 1.4e-6, outside at the data's own floor 7.6e-7; coupled evolution at h = 1 to t = 200: stars intact, rest mass −5.2% (surface resolution, not the boundary). Guide chapter "Binary neutron stars: importing LORENE data".
- 14 Dec 2026, 20:39: 5f done on the processor (branch feat/refined-fluid-5f: cell-centred fluid on refined grids, refluxing to round-off, stars followed by their boxes, resume bit for bit, existing runs unchanged); no GPU port yet, which is now 0.9's critical path. Started in parallel: the GPU port of 5f, 5e (piecewise polytropes + Γ_th) and 5l (tracers); 5d after the GPU port. 0.9 estimate about 29 Dec.
- 14 Dec 2026, 20:30: 5f on the processor (helper, branch on 13d872b): fluids on refined grids, cell-centred with refluxing; rest mass, momentum and energy conserved across levels to round-off (2e-14, 1.8e-5 without refluxing); static TOV on refined levels as good as one level at the finest spacing, second-order convergence; boosted star followed by its box; two stars with chains from run files (`kind = "stars"`); existing runs unchanged bit for bit. GPU port, adaptive refinement with fluids and BNS data open.
- 14 Dec 2026, 20:10: 2g-b: R1 in BSSN (paper's formulation, η = 2, coarse) on the RTX 4090: Ψ₄ peak at r = 40 at t = 210.3 (Z4c 213.6), common horizon from t = 158 (Z4c 162), final M_irr 0.8927 (0.8919). The formulation closes about 3.3 of the ~7.7 code units to the paper (203.9 M × 1.010 ≈ 206); next: BSSN at 1.5× resolution. LORENE import (5g) done on branch feat/lorene-5g.
- 14 Dec 2026, 20:02: Study 3 moved from benchmarks/ to studies/orbiting-binary/ (runs/, results/, README.md); every reference updated (integration test, guide, scripts, Python test); studies/README.md lists all three studies with their purpose. Branches still adding R1 run files under benchmarks/runs/black_holes (gauge-bform, BSSN) move them on merge.
- 14 Dec 2026, 19:46: RELEASE 0.8.0 published (pre-approved): six crates on crates.io, numerical-relativity 0.8.0 on PyPI (wheel + sdist, 7 Python tests passed), tag v0.8.0, guide-release at v0.8.0, website deployed. Integration test 17/17 (log benchmarks/regression/logs/release_0.8.0.log).
- 14 Dec 2026, 18:31: user decision: after the 0.8 release, move Study 3 from benchmarks/ (runs/black_holes, results/black_holes) to studies/orbiting-binary/ (README, runs, results), updating every reference (integration test, guide, scripts, website links).
- 14 Dec 2026, 18:17: user pre-approved the whole 0.8 release (crates.io and PyPI 0.8.0), to be published once the integration test passes.
- 14 Dec 2026, 18:10: 0.8 merged into main (integrate-0.8: 3w-b, 3d, 7f, 7d, 3y-5): CPU suite 281 passed; GPU suite on the RTX 4090 29/29, bit for bit where required.
- 14 Dec 2026, 17:26: user decisions: the 0.9 benchmark is candidate A, the Γ = 2 equal-mass binary 1.515 + 1.515 M☉ from the public LORENE file G2_I14vs14_D4R33_45km (Cook et al. 2023 GR-Athena++; Bernuzzi et al. 2014 and Doulis et al. 2022 BAM; CoRe BAM:0027), fits the RTX 4090 at all three resolutions, no rental; candidate B (SLy + Γ_th 1.75, CoRe BAM:0097/0100) later.
- 14 Dec 2026, 17:19: 0.9 started (user): 5f (fluids on refined grids) on a helper, based on the 0.8 merge branch; after 5f, 5d, 5e, 5g and 5l in parallel (about 8–9 days of development), then the benchmark study. iconia's CPU may be used for long suites (user).
- 14 Dec 2026, 17:13: 0.9 planned with the user (neutron-star mergers; order 5f, 5d, 5e, 5g, 5l, then the benchmark study). Decisions: binary-neutron-star initial data imported (LORENE/FUKA), not our own XCTS; piecewise polytropes with a thermal part in 0.9, tabulated equations of state with neutrinos in 0.10; benchmark paper to be chosen by the user from candidates checked in the sources.
- 14 Dec 2026, 17:09: user decision: BSSN goes into 0.8.1; 0.8 is released without it (aimed at 15–16 Dec).
- 14 Dec 2026, 16:12: 3v-c closed without change: GPU busy 90% on average (median 100%) during an R1 evolution; the rest is downloads and observers, not launch gaps.
- 14 Dec 2026, 15:46: user decision: implement BSSN as a fourth scheme (`scheme = "bssn"`, CPU and GPU bit for bit) to validate R1 against the paper's own formulation (2g-b); in 0.8. On a helper.
- 14 Dec 2026, 15:40: gauge option GPU tests GP18 and GR9 pass bit for bit on the RTX 4090. R1 in the paper's gauge (B form, lapse with full K = K̂ + 2Θ) fails at t = 2 (non-finite state): in Z4c the full-K slicing is unstable from the start with puncture data (the single puncture showed slower growth). So within our formulation every candidate for R1's 7 M is tested: resolution, boxes, κ₁, initial data, shift form (identical by construction), slicing (unusable with Z4c). What remains is BSSN against Z4c itself; our waveform matches the SXS catalogue to 8.5e-4.
- 14 Dec 2026, 15:16: user decision: 3y-6 (one run across devices) moves to 1.0 with 4a; 0.8 aimed at 17–18 Dec.
- 14 Dec 2026, 15:11: 2g-b: the paper's gauge as options on branch feat/gauge-bform-2gb. Finding: with puncture data (Γ̃ = β = B = 0 at the start) the B-form Gamma-driver with full advection equals our integrated driver to rounding (Q = ¾B − ¾Γ̃ + ηβ is conserved; shown to 4e-14), so the shift form cannot explain R1's 7 M. The lapse with full K (K̂ + 2Θ) does differ, but grows the constraints in Z4c from t ≈ 40 on a single puncture. R1 with the paper's gauge running on the 4090 (after GPU tests GP18, GR9). Helper merging the four 0.8 branches.
- 14 Dec 2026, 16:50: merged into one branch for 0.8 (on top of 0.7.0): 3w-b (CTT solve on the GPU; the fixed-order Poisson dot product changes Bowen–York data, so the release test's R1 case, in the last bits; star and head-on untouched), 3d + 7f (adaptive refinement, tags), 7d (XCTS initial data, `kind = "xcts"`), 3y-5 (nr-farm verification by duplicates). CPU suite 281 passed; the GPU suite to run again on the RTX 4090 for the merged code.
- 14 Dec 2026, 14:44: RELEASE 0.7.0 published (approved by the user): six crates on crates.io, tag v0.7.0, guide-release moved to it, website deployed (release notes, news, version plan: 0.8 in progress). Integration test on the RTX 4090 before release: 17/17 within tolerance (log benchmarks/regression/logs/release_0.7.0.log).
- 14 Dec 2026, 14:07: numericalrelativity.com and numerical-relativity.com (with www) serve the website: Route 53 zones, the user's name servers at namecheap, a new certificate for all eight names on the CloudFront distribution (same content as .com and .dk). All eight addresses answer 200 over HTTPS (.dk checked through public DNS; this laptop's resolver still caches one.com's old address).
- 14 Dec 2026, 13:31: 2g-c done (Ψ₄ converges to SXS:BBH:1132, mismatch 8.5e-4 at the finest resolution), on the Study 3 page with the 2g-b findings (merger 7 M later than the paper; resolution, boxes, κ₁ and initial data excluded; gauge form next, for 0.8). User: release 0.7 tonight; final integration test running.
- 14 Dec 2026, 13:20: 2g-b: spectral initial data leave R1's Ψ₄ peak at r = 40 at 213.3 (finite-difference 213.6): initial data excluded too (with resolution, box size and κ₁). User: no 0.7 release tonight; next the paper's gauge (Gamma-driver B form with advection, lapse with full K) as options, on a helper. New domains numericalrelativity.com and numerical-relativity.com: Route 53 zones, records and a certificate for all eight names requested; waiting for the name servers at the registrar.
- 14 Dec 2026, 12:11: 2g-b: κ₁ = 0 leaves the Ψ₄ peak at r = 40 at 213.6 (κ₁ = 0.02: 213.6): constraint damping excluded. Next: R1 with spectral initial data (as the paper), queued on the 4090 after the star reference recording.
- 14 Dec 2026, helper session: 2g-b: BSSN (the paper's BAMχ formulation) as `scheme = "bssn"`, for 0.8.1 (user decision), on a helper branch; CPU suite passes, GPU tests GP19 and GR10 to run on the 4090, then `binary_r1_bssn.toml` there. Single puncture with BSSN stable to t = 80 (M_irr 1.0017; constraints 10× Z4c's, slowly rising).
- 14 Dec 2026, 20:30: gauge option GPU tests GP18 and GR9 pass bit for bit on the RTX 4090. R1 in the paper's gauge (B form, lapse with full K = K̂ + 2Θ) fails at t = 2 (non-finite state): in Z4c the full-K slicing is unstable from the start with puncture data (the single puncture showed slower growth). So within our formulation every candidate for R1's 7 M is tested: resolution, boxes, κ₁, initial data, shift form (identical by construction), slicing (unusable with Z4c). What remains is BSSN against Z4c itself; our waveform matches the SXS catalogue to 8.5e-4.
- 14 Dec 2026, 18:45: user decision: 3y-6 (one run across devices) moves to 1.0 with 4a; 0.8 aimed at 17–18 Dec.
- 14 Dec 2026, 18:30: 2g-b: the paper's gauge as options on branch feat/gauge-bform-2gb. Finding: with puncture data (Γ̃ = β = B = 0 at the start) the B-form Gamma-driver with full advection equals our integrated driver to rounding (Q = ¾B − ¾Γ̃ + ηβ is conserved; shown to 4e-14), so the shift form cannot explain R1's 7 M. The lapse with full K (K̂ + 2Θ) does differ, but grows the constraints in Z4c from t ≈ 40 on a single puncture. R1 with the paper's gauge running on the 4090 (after GPU tests GP18, GR9). Helper merging the four 0.8 branches.
- 14 Dec 2026, 17:40: RELEASE 0.7.0 published (approved by the user): six crates on crates.io, tag v0.7.0, guide-release moved to it, website deployed (release notes, news, version plan: 0.8 in progress). Integration test on the RTX 4090 before release: 17/17 within tolerance (log benchmarks/regression/logs/release_0.7.0.log).
- 14 Dec 2026, 16:10: numericalrelativity.com and numerical-relativity.com (with www) serve the website: Route 53 zones, the user's name servers at namecheap, a new certificate for all eight names on the CloudFront distribution (same content as .com and .dk). All eight addresses answer 200 over HTTPS (.dk checked through public DNS; this laptop's resolver still caches one.com's old address).
- 14 Dec 2026, 15:10: 2g-c done (Ψ₄ converges to SXS:BBH:1132, mismatch 8.5e-4 at the finest resolution), on the Study 3 page with the 2g-b findings (merger 7 M later than the paper; resolution, boxes, κ₁ and initial data excluded; gauge form next, for 0.8). User: release 0.7 tonight; final integration test running.
- 14 Dec 2026, 14:20: 2g-b: spectral initial data leave R1's Ψ₄ peak at r = 40 at 213.3 (finite-difference 213.6): initial data excluded too (with resolution, box size and κ₁). User: no 0.7 release tonight; next the paper's gauge (Gamma-driver B form with advection, lapse with full K) as options, on a helper. New domains numericalrelativity.com and numerical-relativity.com: Route 53 zones, records and a certificate for all eight names requested; waiting for the name servers at the registrar.
- 14 Dec 2026, 13:05: 2g-b: κ₁ = 0 leaves the Ψ₄ peak at r = 40 at 213.6 (κ₁ = 0.02: 213.6): constraint damping excluded. Next: R1 with spectral initial data (as the paper), queued on the 4090 after the star reference recording.
- 14 Dec 2026, 12:20: fluid excision merged (GPU GF1–GF4 bit for bit on the RTX 4090). Study 2 at h = 0.125 (193³) now completes to t = 80: horizon from t = 51 (h = 0.25: 55), M_irr 1.4505 at t = 58 (h = 0.25: 1.4565 at t = 62; star's gravitational mass 1.4476, so 0.2% above it against 0.6%), then drifting down to 1.4437 by t = 80 (−0.5%; the area cannot shrink, so a numerical error of the shrinking coordinate horizon). Collapse time and late horizon need a third resolution.
- 14 Dec 2026, 11:00: user decisions: movie improvements (smoother waves, no junk radiation, web size), a description of what each visualization shows, and 3D visualizations (7h-b): a height surface now, a volume rendering after 0.7.
- 14 Dec 2026, 10:48: 2g-b: the wide-box run (fixed merge sizing) puts the Ψ₄ peak at r = 40 at t = 213.2, as at every resolution (213.1–213.6): box size and resolution are excluded. Read in the paper: 203.9 ± 0.2 M is the peak of |rΨ₄| at r = 40M in units of M = M₁ + M₂ = 1.010; ours is 211.1 M, so the gap is about 7 M. Remaining suspects: formulation (Z4c κ₁ against BSSN) and the shift condition's form (integrated against B with advection). Wide-box pod deleted at t = 250 (enough for the peak).
- 14 Dec 2026, 08:41: production GPU queue paused at 07:51. The queued Study 2 run at h = 0.125 (193³) then ran and failed at t = 58.5, a few M after the horizon forms: NaN at the centre inside the horizon (con2prim). The h = 0.25 run survives; a helper is adding the standard treatment of the fluid deep inside the horizon. Release integration test running on the 4090.
- 14 Dec 2026, 10:39: study 2 collapse runs continue past horizon formation: hydro-excision inside the apparent horizon (`fluid_excision_lapse`, default 0.2; held at the atmosphere where α < 0.2 or the recovery fails), after finding the fluid fails first (superluminal face states next to the puncture). collapse_vm005_h025 (CPU): bit for bit to t = 41, then completes to t = 80 (was NaN at 54.3). GPU test GF4 and the h = 0.125 rerun to do on the 4090.
- 14 Dec 2026, 07:48: user decision: 7h (3D output) moves into 0.7 for visualizations of study results; first an animation of R1 in the orbital plane (χ, α, Re Ψ₄); Ψ₄ added as a field and a render script (benchmarks/tools/render_fields.py), on a helper branch.
- 14 Dec 2026, 10:30: 7h merged into main for 0.7: Ψ₄ as a field, orbital-plane output, render script, binary_r1_movie.toml (CPU suite 248 passed on the branch).
- 14 Dec 2026, 07:34: user decision D16: after each reproduction, offer the results to the paper's authors freely (no strings, no credit taken), with a way to rerun them on their own hardware; messages drafted by Claude, approved and sent by the user.
- 14 Dec 2026, 07:29: user decisions: 2g-c (R1 waveform against SXS:BBH:1132 with a convergence plot) joins 0.7; D15: no artificial release rhythm, credibility from reproduced studies (frontier papers above all). Found and fixed: a merged refinement box was sized for the moment of merging only and became too small a quarter orbit later (the wide-box R1 stop at t = 65); merged boxes now cover their boxes at any orientation (test merged_boxes_still_fit_after_the_points_rotate).
- 14 Dec 2026, 06:10: 3w-b done on branch feat/gpu-ctt-3w-b: the CTT initial-data solve's CG on the GPU, bit for bit (GP15–GP18 on the RTX 4090: 0 values differ; the CPU dot product now sums in a fixed order); n = 129: 146 s → 8 s, 18× (beside production). Kept on the branch for 0.8, merged after the 0.7 release.
- 14 Dec 2026, 05:37: 3w-b done on a branch (GPU tests pending): CTT Poisson iterations on the GPU, bit for bit the processor's (fixed-order dot products on both); C++ check of the kernels identical at n = 33–65; GP15–GP18 to run on the RTX 4090.
- 14 Dec 2026, 05:10: ticked the 0.7 items already merged into main (2l, 3v-a, 3v-b, 3v-e, 3v-f, 6r with its references); 0.7 now waits only for 2g-b (the wide-box R1 run on iconia's 4090).
- 14 Dec 2026, 04:42: RunPod community RTX 4090: six attempts on at least three distinct hosts (drivers 580.173/580.196) all fail cuInit with error 999 (CUDA_ERROR_UNKNOWN), also with NVIDIA's own CUDA 12.8 image and PyTorch, so a host problem, not ours; retries stopped. 2g-b's wide-box run waits for iconia's 4090 after production.
- 14 Dec 2026, 03:40: 3d + 7f (adaptive refinement, user and matter tags) done on branch feat/adaptive-3d; GPU suite 24/24 on the RTX 4090 (GR7: 16 regrids, 0 values differ; GR8 run file bit for bit); kept on the branch for 0.8. Wide-box R1 run (2g-b): three community RTX 4090 hosts broken (two CUDA_ERROR_UNKNOWN at start, one never started), $0.27 in all; waiting for a community host or iconia's 4090.
- 14 Dec 2026, 02:45: 3v-d merged: GPU suite 23/23 on the RTX 4090, fused = unfused = processor bit for bit; RK4 step 195 → 185 ms at n = 149 (1.05×, the 4090 is FP64-bound; bandwidth-bound cards should gain more).
- 14 Dec 2026, 01:25: 3d + 7f done on a branch: adaptive refinement (χ/α difference criterion, Berger–Rigoutsos, nesting, user and matter tags, `[grid] adaptive`), moving exact solution order 3.49 at 38% of the fixed box's points; GPU tests GR7, GR8 to run on the 4090.
- 14 Dec 2026, 00:55: 7c out of 0.7 (user): the constraint-preserving boundary on the cube is worse than NewRad so far; branch exp/cpbc-7c, retry with SBP-SAT (with 7b, 1.0).
- 14 Dec 2026, 00:56: 3v-d done on a branch (GPU tests pending): RK4 stages fused into the Z4c right-hand-side kernels (uniform and refinement steppers), 31 → 17 memory passes per step, bitwise by construction; GP14 and GP4 timing to run on the GPU.
- 14 Dec 2026, 00:58: 7d done on a branch: XCTS initial data (module xcts, kind = "xcts"): Newton–Krylov with multigrid, punctures with Bowen–York momenta and spins, TOV matter; Kerr–Schild free data reproduced at 4th order, TOV at 3rd, constraints at 4th.
- 13 Dec 2026, 23:30: PyPI: numerical-relativity 0.8.0a1 published (pre-approved by the user): Linux x86_64 wheel (abi3, Python ≥ 3.9) and source package, built from main (core 0.6.0 + 0.7 work), 7 Python tests on the final wheel. The user swaps the account-wide token for a project-scoped one.
- 13 Dec 2026, 22:31: 6r done (references to record on the GPU): release integration test (R1 binary, star collapse, head-on on the GPU against benchmarks/regression/reference.toml); R1 references from binary_r1.h5; star and head-on to be recorded on the 4090.
- 13 Dec 2026, 21:59: RELEASE 0.6.0 published (pre-approved by the user): orbiting binaries; R1 at three resolutions agrees with the catalogue (M 0.9515 vs 0.9516, χ 0.6875 vs 0.6864); Bowen–York box fix; GPU suite 20/20 on an H100; Study 3 online.
- 13 Dec 2026, 22:54: 7i layer 1 done on a branch: Python module numerical_relativity (PyO3 + maturin; check, run, load, waves, version, plugins), tests and guide chapter; not published.
- 13 Dec 2026, 21:27: 7h done on a branch: `fields` observer, XDMF + HDF5 3D output for ParaView/VisIt (every refinement box a block, resumable byte for byte, disk estimate in `nr-run check`); checked with h5py.
- 13 Dec 2026, 21:24: 7i scope decided by the user: Python layer 1 for 0.8, PyPI name numerical-relativity.
- 13 Dec 2026, 22:50: 3v-f done: horizon search 6–9× cheaper in processor time with every reported number bit for bit (grid values cached per search, batched Y_lm, parallel nodes); failed common searches retried after the separation shrinks 10% (`retry_shrink`). The AKV was never the cost (1–3%).
- 13 Dec 2026, 21:34: 3y-5 done (branch, for 0.8): nr-farm verification by duplicates on two workers (verify = true, nr-farm verify/compare), HDF5 and CSV compared value by value, verdicts identical / round-off / differs / inconclusive, segments from the start or from the running job's checkpoint.
- 13 Dec 2026, 20:50: 0.7 scope decided by the user: precise initial data and speed (2l, 3v-b, 3v-e done on branches; 3v-f, 3v-d, 7c, 2g-b); 7d, 3w-b, 3v-c to 0.8. New items 3v-f, 2g-b.
- 13 Dec 2026, 18:41: BUG FIXED: Bowen–York data on refined boxes were solved per box with far-field boundary values of the box's own source (box-size dependence 6e-4 in χ; the early R1 merger); now nested, boundary values from the parent (7e-6). The R1 series is redone: coarse on the 4090, /1.2 and /1.5 on H100s.
- 13 Dec 2026, 17:00: 2g: R1 at 1.2x (H100) merges at the same time as the coarse run (Ψ₄ peak at r = 40 at t = 155 vs 154; Brügmann et al.: 204): not resolution; test with 1.5x wider finest boxes (binary_r1_wide) on a third H100; 0.6 on hold until understood. Fixed: nr-run waves with uneven sample times.
- 13 Dec 2026, 16:59: 3v-e done (GPU tests pending): boxes shift on the GPU (`GpuRefinedTree::follow`, kernel `rf_shift`), only merging follows still download/upload; GR5, GR6 written; CPU suite passes.
- 13 Dec 2026, 16:30: 3v-a first measurement: moving boxes cost 28% of a binary run on the GPU (full download and upload per move); new item 3v-e.
- 13 Dec 2026, 16:16: RTX 4090 speed measured next to production (GPU mostly idle): GP4 13.3 ns per point (three runs, ±2%), GP2 0.31 ns; R1 coarse done (remnant chi 0.6914, peak |h22| within 0.1% of SXS); R1 /1.2 and /1.5 on rented H100s (the 4090's memory is taken by production).
- 13 Dec 2026, 16:41: 2l spectral puncture data (two_punctures, branch for 0.7): R1 u to 1e-10 at 40×40×16, exponential convergence, M_ADM 0.9957033 (= volume integral to 1e-12), puncture masses 0.505085; run-file solver = "spectral".
- 13 Dec 2026, 14:05: 2k AKV and multipoles: horizon_akv (Gauss-equation curvature), observer columns; Kerr–Schild J = Ma to 4e-7, exact horizon M_2/J_3; sheared coordinates keep J_akv while the coordinate J tips.
- 13 Dec 2026, 14:48: 3v-b: multigrid-preconditioned CG for the Poisson solve (default for Bowen–York); 13–15 iterations instead of 160–510, n = 129 4.7× faster.
- 13 Dec 2026, 13:51: GPU survey: B300, MI350X, RTX PRO 4500 Blackwell bit for bit (33 models); Vera Rubin not rentable by the hour.
- 13 Dec 2026, 13:31: 3w-a done: nr-run prepares the next run's initial data on the processor while the GPU evolves the current one (one ahead; same bytes as sequential, tested).
- 13 Dec 2026, 13:28: 2g: R1 checked against Brügmann et al. 2008 (m 0.483, p 0.133); the first binary had other momenta (renamed binary_p13808); the resolution series restarted with the true R1.
- 13 Dec 2026, 13:09: 6x-g step 1: study plugins (StudyPlugin, nr-run as a library, feature-build test).
- 13 Dec 2026, 12:27: 6x-f: format 1 frozen; policy for future run-file formats (upgrade steps, repository converted first, results never rewritten); test that every repository run file parses.
- 13 Dec 2026, 11:34: FIRST BINARY: R1 through merger on the GPU (chains of boxes); remnant spin 0.6875 vs 0.6865 reference, mass 1.4% high; E_rad 3.4%.
- 13 Dec 2026, 09:09: 7k DONE: study tags and a filterable studies overview.
- 13 Dec 2026, 09:08: 2k spin: quasi-local J on horizons; Bowen–York exact to 2.5e-6, spinning BH on the GPU keeps J = 0.2000 ± 0.0002.
- 13 Dec 2026, 08:55: 2j DONE: waveforms (modes, extrapolation, strain); head-on extrapolated E_rad 5.6–5.9e-4 (literature 5.56e-4 from a larger separation).
- 13 Dec 2026, 08:17: 2j code and head-on test: modes and symmetry right; energy lost with radius on coarse levels (to study).
- 13 Dec 2026, 07:43: 2i DONE: chains of boxes per black hole (CPU, GPU, run files, checkpoints, convergence order 3.2, guide).
- 13 Dec 2026, 07:38: 2i on the GPU: GpuRefinedTree, GR4 bit for bit with following and merging; nr-run uses it.
- 13 Dec 2026, 07:06: 2i core: RefinedTree (several boxes per level, following, merging); equals Refined bit for bit for one box per level.
- 13 Dec 2026, 06:11: 7k added (user): tags on studies, filterable overview; placed in 0.6 (preliminary).
- 13 Dec 2026, 06:06: RELEASE 0.5.0 published (user's go): six crates incl. nr-farm; tests 181 + 19 GPU passed; tag v0.5.0. Next: 0.6 (orbiting binaries).
- 13 Dec 2026, 05:26: study 2 migration in the half-width-24 box: migrates, period ≈ 130, 11% of the rest mass leaves the box; resolution study deferred to fluids with refinement (5f).
- 13 Dec 2026, 04:39: study 2 collapse threshold (half-width 12, h = 0.25): inward kick 0.003 migrates, 0.006 collapses (horizon t = 70, M_irr 1.4557, 0.6% above M).
- 13 Dec 2026, 03:55: study 2: the outward push was the outer boundary of the small box (half-width 12: an inward kick of 0.01 collapses, horizon at t = 55); pressure cuts at fixed metric migrate (compact star, ε ≈ 0.8); TOV data fixed at the centre; star constraints include the fluid.
- 13 Dec 2026, 02:33: study 2 collapse: run-file keys pressure_factor and velocity, horizon observer for star runs, COLLAPSED_LAPSE (cold recovery where α < 0.2); an inward kick 0.05 collapses (horizon t = 41, M_irr 1.4735); open question: a systematic outward push at t ≈ 20–25.
- 12 Dec 2026, 23:48: 0.5 ready to publish: changelog and guide done; tests: workspace 181 passed / 0 failed (13 ignored), GPU crate on the RTX 4090 19 passed / 0 failed (1 ignored). Waiting for the user's go.
- 12 Dec 2026, 22:55: 0.5 (E) done: the head-on on the GPU finds the common horizon from t = 6.0 at every output. Study 2 migration run 1: migrates and oscillates, but 27% of the rest mass lost through the box edge; half-width-24 run started.
- 12 Dec 2026, 22:43: preliminary version plan 0.5–1.0 with paired studies (user request), also on the website roadmap.
- 12 Dec 2026, 20:46: 7j hyperboloidal evolution added (user, from the first literature digest).
- 12 Dec 2026, 20:19: roadmap extended (user): excision, characteristic matching, complex scalar and vector fields, modified gravity, tracers, and section 7 (DG, generalized harmonic, boundaries, elliptic solver, task-based parallelism, refinement criteria, cosmology, 3D output, Python).
- 12 Dec 2026, 19:31: roadmap extended (user): several box chains, waveforms, horizon spin, spectral binary data, CCE, fluid numerics, EOS, fluids with refinement, BNS data import, neutrino transport; 3b, 3c ticked.
- 12 Dec 2026, 17:09: 0.5 (B): moving boxes in run files (follow), bit for bit on the GPU (GR3).
- 12 Dec 2026, 16:46: 0.5 (C): device = "gpu" for black-hole and flat run files, bit for bit with every observer (GR2).
- 12 Dec 2026, 16:41: 0.5 (A): mesh refinement on the GPU, bit for bit (GR1), 40-50x the processor for two punctures.
- 12 Dec 2026, 16:13: GPU survey on RunPod (user): 18 more cards, V100 to B200, all 16 tests bit for bit on each; 24 models in total; about $10.
- 12 Dec 2026, 15:52: 0.5 scope decided (user): GPU mesh refinement, moving boxes in run files, device = gpu for all runs, horizon finder fix; 0.6 the binary.
- 12 Dec 2026, 14:07: RELEASE 0.4.0 published (the fluid on the GPU, CUDA and HIP, device = "gpu" for stars, MI300X tested), tag v0.4.0.
- 12 Dec 2026, 13:52: 0.4 items 2 and 5: MI300X bit for bit (3z-b done); run files with device = "gpu" for stars (GF3).
- 12 Dec 2026, 13:26: 0.4 items 1 and 3: the fluid on the GPU, bit for bit (GF1, GF2; example output identical), ~40× the laptop.
- 12 Dec 2026, 12:53: bookkeeping: 2h, 3x-d, 3y-1, 5b closed (done earlier).
- 12 Dec 2026, 12:51: RELEASE 0.3.0 published (neutron stars, AMD GPUs, Blackwell fix, A100/H100/RTX 5090/RX 9070 XT tested), tag v0.3.0.
- 12 Dec 2026, 12:36: 3x-b/3x-c done: HIP backend passes all GP tests bit for bit on the RX 9070 XT after a stack fix (inlining); HIP goes into 0.3 (user's condition met).
- 12 Dec 2026, 12:11: 0.3 CCZ4 cross-check: the star with CCZ4 agrees with Z4c (F 1.439 vs 1.457 kHz); 0.3 ready to publish.
- 12 Dec 2026, 09:48: RELEASE 0.2.2 (user): all five crates, README links absolute; tag v0.2.2 on branch release-0.2.2; main at 0.2.2.
- 12 Dec 2026, 09:24: RELEASE 0.2.1 (user): numerical-relativity-gpu only, the NVRTC architecture fallback for RTX 50-series; tag v0.2.1 on branch release-0.2.1.
- 12 Dec 2026, 09:18: 3z-c parked as nice to have (user): Azure quota blocked; users can report Windows Server results.
- 12 Dec 2026, 08:53: 0.3 items 1–2: TOV and F-mode convergence recorded (Cowling F −0.7% at h = 0.25, coupled +1.0% at h = 0.375).
- 12 Dec 2026, 08:15: 3z-a done: A100, H100, RTX 5090 pass all GP tests bit for bit; Blackwell NVRTC bug found and fixed.
- 12 Dec 2026, 08:10: Azure: budget alert set, A100 quota (24 vCPU) and regional cores (32) requested in Sweden Central.
- 12 Dec 2026, 02:58: F-mode coupled to Z4c, h = 0.5: 1.457 kHz (reference 1.458).
- 12 Dec 2026, 02:41: RELEASE 0.2.0 published (numerical-relativity, -tensor, -gpu, nr-run), tag v0.2.0.
- 12 Dec 2026, 02:40: 2e done (head-on: common horizon from t = 6, final M_irr 0.9987, E_rad 9.08e-4 M); 3y-3 ticked; 6x closed.
- 12 Dec 2026, 01:56: F-mode, Cowling h = 0.5: 2.567 kHz (reference 2.706); h = 0.25 pending.
- 12 Dec 2026, 01:25: 0.3 item 4: TOV stars in run files (kind tov, cowling, fluid observer, checkpoints).
- 12 Dec 2026, 01:19: 0.3 item 2: TOV oscillation runs queued; targets 2.706 kHz (Cowling), 1.458 kHz (full GR).
- 12 Dec 2026, 01:07: 0.3 item 3: shock tube confirmed against an exact Riemann solver (v* = 0.71399).
- 12 Dec 2026, 01:06: 0.3 scope decided (user): fluids on the CPU on uniform grids, HIP if tested; fluid GPU port in 0.4.
- 12 Dec 2026, 01:00: benchmark matrix with the paper's settings complete (Z4c, CCZ4; ρ = 1, 2, 4; ρ = 4 via nr-farm on the
- 11 Dec 2026: log started; specification of the AwA tests checked against the 2004 paper.
- 11 Dec 2026, 23:49: 3w planned (user): overlap the initial-data solve with the GPU evolution, then CTT on the GPU.
- 11 Dec 2026, 23:17: coupled TOV at h = 0.25: drift 3.2% → 1.8% (order ≈ 0.8, surface-limited).
- 11 Dec 2026, 23:15: 3y-4 done: nr-farm migrate (checkpoint migration, tested); cancel stops the whole process group. Publication dry run of all release crates passes.
- 11 Dec 2026, 23:11: the GPU machine joined the network; GPU production restarted from the frozen tag (the two Windows points skipped); CPU production queue held for the farm jobs.
- 11 Dec 2026, 22:47: user approved publishing 0.2 once the ρ = 4 runs and the head-on rerun are done.
- 11 Dec 2026, 22:44: 3z planned: data-centre GPUs tested by renting cloud instances.
- 11 Dec 2026, 22:37: 0.2 scope decided: CCZ4 in, HIP out, fluids 0.3; estimate 14–15 Dec.
- 11 Dec 2026, 21:45: horizon finder: common horizon validated against an independent solver (sep 0.5); threshold is 0.766 in our units; Newton fallback.
- 11 Dec 2026, 21:01: nr-farm Windows workers, tested on the GPU machine's Windows side.
- 11 Dec 2026, 20:42: 3y-2 portable maths tried (checksums identical Linux/Windows) and dropped by user decision.
- 11 Dec 2026, 20:30: 2e first head-on run (E_rad 9.1e-4 M at R = 10); common-horizon failure diagnosed (unstable flow for l ≳ 3).
- 11 Dec 2026, 20:16: 1f with σ = 1: no constraint blow-up; uniform lapse collapse remains (slicing effect).
- 11 Dec 2026, 20:08: nr-farm: priorities, dependencies, cancel, retry.
- 11 Dec 2026, 19:52: 3y-3 nr-farm first version (push model; local end-to-end test).
- 11 Dec 2026, 19:33: 1g CCZ4/Z4cc on the GPU, bit for bit with the CPU (GP3, RTX 4090 under Windows).
- 11 Dec 2026, 19:19: 1g decisive: damped CCZ4 with the paper's dissipation (σ = 1) passes the A = 0.1 gauge wave to t = 1000.
- 11 Dec 2026, 18:53: 3y-1 Headscale server up on the laptop (own relay, certificate, DNS updater); laptop joined.
- 11 Dec 2026, 18:53: CCZ4 gauge wave lasts 5–10× longer than Z4c, not yet 1000; gauge-wave growth analysed (continuum mode + numerical part without dissipation).
- 11 Dec 2026, 17:58: 3y distributed computing planned (design note; Headscale, SSH keys only).
- 11 Dec 2026, 17:51: 1g CCZ4/Z4cc implemented on the CPU; agrees with Z4c to round-off where the Z4 constraints hold.
- 11 Dec 2026, 17:41: 1g CCZ4 option planned (design note from the paper's LaTeX source); gauge-wave growth-rate scan started.
- 11 Dec 2026, 17:03: 5b-2 full coupling (fluid stress-energy into Z4c); coupled TOV star in equilibrium.
- 11 Dec 2026, 16:44: CUDA on Windows 11 tested on iconia (all GP tests); device layer 3x-a verified; device table updated.
- 11 Dec 2026, 16:14: 3x-b HIP backend written (compiles, untested on hardware); gpu/test_on_amd.sh; NR_REQUIRE_GPU.
- 11 Dec 2026, 15:59: AMD GPUs (3x) added to the roadmap; device table `gpu/devices.json` on the Package page.
- 11 Dec 2026, 15:28: 1f: driver coefficient 1 does not cure the lapse collapse; κ₁ = 0 runs queued.
- 11 Dec 2026, 15:04: iconia stopped (15:00, late) and powered off after copying the results. GPU checks of main on
- 11 Dec 2026, 13:41: driver option corrected to coefficient 1 (Cao & Hilditch); 1f scans requeued.
- 11 Dec 2026, 13:32: 1f: the puncture-gauge failure is a uniform lapse collapse (1+log).
- 11 Dec 2026, 13:28: 5b-1 (relativistic fluid, 1D, flat). GPU checks prepared for tonight (GP3).
- 11 Dec 2026, 13:20: 6x-e (format-2 checkpoints).
- 11 Dec 2026, 13:01: expanding Gowdy fails early and worse at higher ρ; joined to 1f.
- 11 Dec 2026, 12:49: 2c interim (convergent mass until t ≈ 16, then a boundary effect); 1f opened.
- 11 Dec 2026, 12:47: 1c/1d done (matrix complete; Verification updated; one open problem).
- 11 Dec 2026, 12:34: 6x-c (format-2 runner, nr-run dispatch).
- 11 Dec 2026, 12:20: 6x-a/b (HDF5 output, format-2 parser).
- 11 Dec 2026, 12:08: 5a done (built-in scalar field).
- 11 Dec 2026, 12:05: 2f done (moving refinement boxes, puncture tracking).
- 11 Dec 2026, 11:47: Gowdy testbeds (both directions); queued after the matrix.
- 11 Dec 2026, 11:00: harmonic shift and the shifted gauge wave; queued after the matrix.
- 11 Dec 2026, 08:50: B8 fixed (spin-weighted harmonics); head-on example ready; repository restructured (studies/, benchmarks/); benchmark queue restarted from benchmarks/.
- 11 Dec 2026, 07:02: 3a done (fixed mesh refinement on the CPU).
- 11 Dec 2026, 05:44: 2d done (apparent-horizon finder).
- 11 Dec 2026, 05:35: 2a complete (Bowen–York); 2b: χ floor, shell constraint monitor, puncture example.
- 11 Dec 2026, 05:16: 2a (Brill–Lindquist part) done; step-1 matrix running in the background.
- 11 Dec 2026, 05:10: 1b done (testbed runner, nr-run testbed, puncture-gauge option).
- 11 Dec 2026, 04:54: 1a done (rectangular periodic boxes, whole-box constraint monitor).
  with a slowly converging late-time part, the growing gauge mode); damped Z4c passes the strong gauge wave too (the
  the free card: 13 pass, 1 ignored; GP3 bitwise for harmonic lapse and shift, Gamma driver coefficient 1, χ below
  the floor (items 2b, 1b+); GP13 built-in scalar field GPU = CPU, in-core = out-of-core (5a). Resolution series
  paper: crashes); expanding Gowdy fails at t = 20 (literature: ~30 for all schemes). 1e, 1f, 1g ticked: 1f resolved
  constraints under 1+log, consistent with Cao & Hilditch's "no blow-up").
  as weak dissipation (constraint growth gone with σ = 1) plus a slicing effect (uniform lapse collapse with small
  analysed (study results README).
  GPU machine's CPU): all gauge waves pass with 4th-order convergence (weak ones over all 1000 crossings; strong ones
