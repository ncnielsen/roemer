# What the tests guarantee

Before you build on a simulation, you'll want to know why you should believe it. The evidence that the code
is right (the kinds of tests, CPU and GPU agreeing bit for bit, the
standard benchmarks compared with published results, the known failures) is collected on the
website's [Verification](https://numericalsolution.com/verification.html) page.

You don't have to take that page's word for it: the tests are part of the repository, and you can run them
yourself.

```sh
cargo test --release                       # the whole suite; GPU tests run where a CUDA or HIP device is found
cargo test --release -p numerical-relativity z4c_grid   # one module
cargo test --release -- --ignored          # also the longer tests
```

The longer benchmarks (1000 crossing times) are not part of the test suite; they're run with
`roemer testbed`. See
[Standard benchmarks](benchmarks.md).

<a id="known-limitations-of-release-011"></a>

## Known limitations

This section says what does not work, what failed, and what has not been tested.

- **The gravitational-wave memory from the news is experimental: its validation failed.** On the R1 binary, by marks fixed
  before its code was written: the energy-flux balance law is off by **17.3 % at r = 30 (5 % allowed)**, and the energy-flux memory is
  **0.9498 of the reference's at r = 50 (0.95–1.05 allowed)**; the other marks pass. No validated claim is made for the series `memory`,
  the balance-law report or `roemer cce memory` ([Waveforms at null infinity](null-infinity.md);
  `verification/orbiting-binary/results/memory/README.md`).
- **CCE is compared with one published simulation**, SXS:BBH_ExtCCE:0001, on one binary; every test of that comparison passes
  ([Waveforms at null infinity](null-infinity.md)). The strain's late constant level is set by the BMS frame, which this CCE does not
  fix. The even-l, m = 0 modes drift slowly, about ten times more at a worldtube of r = 30 than at r = 50; the cause is not known.
- **Superradiance is experimental and not validated.** For spin 0.99M, Mμ = 0.4 the growth rate is 7.3 % below Dolan 2018 (5 % allowed);
  the frequency agrees to 0.002 %. On a finer grid the constraint grows near the excision surface. It runs from a program, not a run file
  ([Proca stars](proca-stars.md)).
- **Hyperboloidal slices are experimental:** the spherically symmetric wave equation in flat spacetime, on the processor, without a
  run file, not coupled to Einstein's equations ([Hyperboloidal slices](hyperboloidal.md)).
- **Black-hole excision works for holes at rest only.** Simple excision makes time derivatives wrong for a moving hole, and
  such runs blow up on fine grids: at v = 0.1 a run stops with non-finite values at t = 39M on a spacing of 0.2M and at
  15M on 0.1M; at v = 0.02 it stops at 49M on 0.1M. Only on the coarse grid of 0.4M did it complete 50M. `roemer run` and `roemer check`
  warn about a hole with a velocity. Binary black holes cannot be excised; use punctures for them.
- **Spinning holes are tested only as listed.** In the generalized harmonic formulation: spin a = 0.7M at h = 0.1M, to
  300M. Its constraint grows slowly and about linearly the whole time (1.8 × 10⁻⁵ at 20M, 2.6 × 10⁻⁵ at 300M), and the
  cause is not known. In scalar–Gauss–Bonnet gravity: a = 0 and 0.7M, to 100M, at one coupling (λ = 0.07M²) against the paper.
  Higher spins and longer runs are untested.
- **Scalar–Gauss–Bonnet gravity agrees with the published run, but without an error bar.** The scalar on the horizon is within 0.7 %
  of East & Ripley 2021 (2 % allowed). At a = 0.7M the values at three spacings do not approach a limit in order, so no error can be
  derived from them. The coupling must be weak: a run stops where the equations have no solution. One hole at rest is all
  that is supported.
- **Cosmology: one comparison with the paper was missed.** The height of the gravitational-wave spectrum's peak on our 256³ grid was to agree with
  the curve of Ning et al. 2026 on the same grid size. At A_ζ = 10⁻⁶ it is 9.9 % lower (10.1 % allowed: pass). **At A_ζ = 10⁻³ it is 10.1 % lower
  (7.5 % allowed): FAILED.** Both runs had passed before we corrected an error of our own in the fluid's coupling to the metric. At 10⁻⁶ the old agreement was
  probably for the most part a grid error that both codes had: second-order theory for the same random field now agrees to 1.6 % (9.6 % before). At 10⁻³ we have no
  such independent value.
- **A new criterion for cosmology replaces the old one.** It was fixed before its runs: the peak against the paper's finest curves (N = 1024:
  2.591 at 10⁻⁶ and 2.316 at 10⁻³), the tolerances unchanged (10.1 % and 7.5 %), the peak in the paper's shell k/k⋆ = 1.15, and new
  runs with another random field (seed 2, chosen beforehand, one try). The old runs do not count; they are known to lie 0.7 % and 3.3 % below those curves, so
  the new criterion was chosen with that knowledge. The miss above stays. **Both new runs passed** (20 December 2026,
  RTX 4090, git 52fe2fb): the peak is 2.539 at 10⁻⁶, 2.0 % below the curve, and 2.209 at 10⁻³, 4.6 % below it, both in the right shell. Against
  the N = 256 curves, the old criterion, these runs would have missed as well (11.0 % and 11.3 % lower). All four runs, of both
  seeds, lie below the finest curves.
- **Cosmology has no refined grids, no dust and no branching from a checkpoint.** The FLRW exterior is experimental, on the processor
  only, and not yet shown to isolate anything.
- **A fast, compact star crossing a box's edge can still stop the run**, also with the last step of the `mc` prolongation's
  fall-back ([Fluids](fluids.md)). What falls back is not counted in the log or the diagnostics. Two cases have no test: the parent's value kept with a
  table, and with a magnetic field. If a run ends with "con2prim did not converge" at a box's edge, try `[fluid] prolongation = "minmod"`.
- **What ran on a real card, and what did not.** On an RTX 4090, on git 62452c1, 21 December 2026: the GPU suite with the ignored tests, 113 of 113 passed (among them SR1 and GF36), the golden runs 19 of 19, and the release integration test, all 17 quantities within tolerance (log `benchmarks/regression/logs/release_0.12.0.log`). None of the kernels `gh.cu`, `sgb.cu`, `cosmology.cu` and `superradiance.cu`
  has run on an AMD card. The fall-back's last step has no test on AMD either.
- **The Python module cannot check or run generalized harmonic and scalar–Gauss–Bonnet files, and has no CCE.** Use the program
  `roemer`; `nr.load` reads its output.
- **The magnetised merger fails two of its five criteria** ([below](#known-limitations-of-release-010)). The coarse run of Wen et al. 2026's model 0000
  (arXiv:2605.30548) merges too late (G2: 18.85 ms, 17.6 ± 0.5 ms allowed), and its magnetic energy is too small (G4: it grows by ×2.8, at least ×4
  asked; 1.2 × 10⁴⁹ erg at 4 ms, 0.7–6 × 10⁵⁰ asked). A rerun with the initial field's cut-off that gives the paper's peak field fails both
  again, G4 more narrowly. Do not rely on the magnetic energy or the merger time of a merger.
- **Refinement boxes do not follow boson stars, and collisions of boson stars are not validated.** Moving boxes (`[grid] follow`,
  `[grid.chains]`) follow punctures and the centres of rest mass of neutron stars (`tov`, `stars`, LORENE and FUKA data); boson-star
  data has neither, so a moving boson star leaves its finest boxes. A head-on collision at a finest spacing of M/11.5 stopped at
  t = 158 for this reason ([Boson stars](boson-stars.md)).

<a id="known-limitations-of-release-010"></a>

## The magnetised merger: a failed reproduction test

The software **failed two of the five criteria of its own reproduction test** of a magnetised merger, and a
follow-up test after that. It is published with these failures, and they are open. This section says what failed and
what is known about it.

The reproduction test is the coarse run (finest spacing 369 m; the paper's are 223 m and 177 m) of model
0000 of Wen et al. 2026, [arXiv:2605.30548](https://arxiv.org/abs/2605.30548): two neutron stars of 1.35 M☉ with a nuclear table, magnetic fields and
neutrinos. The five criteria were fixed before the run. They are judged on the whole run, to 29.4 ms
after the merger. The run was made with a development build of 0.10 (git 381255d), not with released code;
that build used the `minmod` prolongation on refined grids, where the default is `mc`.

| | Criterion | Found | Result |
|---|---|---|---|
| G1 | stable, no horizon, constraints bounded | so to the end of the window | pass |
| G2 | merger at 17.6 ± 0.5 ms, after 5–6 orbits | 18.85 ms, 6.8 orbits | **FAILED** |
| G3 | f₂ = 2.84 ± 0.10 kHz | 2.828 kHz | pass |
| G4 | magnetic energy grows at least ×4 within 3 ms of the merger, to 0.7–6 × 10⁵⁰ erg at 4 ms | ×2.8; 1.2 × 10⁴⁹ erg | **FAILED** |
| G5 | neutrino luminosity within a factor 2 of the paper's at 10 and 25 ms; the species in the paper's order at the end | 3.5 × 10⁵³ erg/s at 10 ms (paper 3–4 × 10⁵³), 2.25 × 10⁵³ at 25 ms (2.5 × 10⁵³); the paper's order | pass |

- **G2, the merger is late. The cause is not established.** In the paper, too, the lower of its two resolutions merges
  later, so the sign of our difference is what low resolution would give. Nothing more than the sign has been shown:
  no finer run of ours has been made.
- **G4, the magnetic energy is wrong in growth and in size.** It falls 6.6 times during the inspiral, where the paper's
  stays nearly constant, and at 4 ms after the merger it is about 6 times below the lower end of the accepted range.
  No error has been found in the code; that is not proof that there is none.
- **The follow-up test failed as well.** A single magnetised star at rest, on two grids, was to show that the loss
  shrinks with resolution at an order of at least 1.5. At 2.5 ms it lost 24.2 % (369 m) and 21.5 % (221 m): order 0.22.
  By the rule fixed before the runs this means "suspect the code". The diagnosis made since
  ([its report](https://github.com/ncnielsen/roemer/blob/main/verification/frontier-bns/results/emag_diagnosis/README.md)) finds two causes for most of this loss: work, because the
  initial field is not in balance with the star and its force sets the matter in motion, and numerical diffusion at
  the start, which does converge. The rule had assumed there would be no such work.
- **Our initial field is not the paper's.** With the cut-off in the paper's text (0.4 of the largest pressure) and its
  stated energy, our field peaks at 5.2 × 10¹⁶ G; the paper states 3.6 × 10¹⁶ G. In our set-up a cut-off of 0.04
  gives 3.6 × 10¹⁶ G. The binary with this cut-off (`verification/frontier-bns/results/gate_pcut004_t4800/`)
  **fails G2 and G4 again**: the merger at 18.89 ms (6.76 orbits), the same to 0.04 ms, so neither the field nor the
  prolongation moves it; the magnetic energy grows ×3.3 within 3 ms (×4 asked) to 5.6 × 10⁴⁹ erg at 4 ms, 20 % below
  the lower end of the accepted range.
- **The grid matters for G2.** Two grids compared at t = 11.8 ms, before the merger: the stars' separation differs by
  0.857 (0.15 allowed for "the grid does not matter"), the finer grid's stars closer. The finer runs that follow are in
  progress.
- **The single star with the cut-off 0.04** (the same two grids, 369 m and 221 m; peak field at t = 0: 3.6 × 10¹⁶ G on
  both) lost 6.5 % and 7.1 % of its magnetic energy by 2.5 ms, where 0.4 gave 24.2 % and 21.5 %. That meets the
  condition set before the runs for release 0.10 (at most 12 % and 11 %, and the paper's peak field within 5 %). The
  loss does **not** shrink with resolution here either: the finer grid loses slightly more. It is smaller, not gone,
  and it says nothing yet about the binary (`verification/frontier-bns/results/emag_pcut004/`).

What this means for you: the magnetic-field module passes its tests against exact solutions, but its one full
comparison with a published magnetised merger failed. Do not rely on the magnetic energy of a merger computed with
the software. Details: [the reproduction](https://github.com/ncnielsen/roemer/blob/main/verification/frontier-bns/README.md) and its page under [Independent Verification](https://numericalsolution.com/verification/neutron-stars.html).

## Convergence on problems with known answers

The first line of evidence is convergence: on a problem whose answer is known (an exact solution, or a
high-precision reference), the error must fall at the order the scheme promises as the grid is refined. Every
physics module has such a test, and a release is made only when they pass.
A first set (orders are log₂ of the error ratio per halving of the spacing, measured on the laptop,
4 threads, release build):

| module | test | problem | measured | expected |
|---|---|---|---|---|
| Z4c, CCZ4, Z4cc, BSSN | `convergence_formulations` | gauge wave A = 0.1 (also with damping κ₁ = 0.1), shifted gauge wave, T = 1 | 3.99 for all four | 4 |
| | | polarised Gowdy, expanding / collapsing | 3.94–3.96 / 3.99 | 4 |
| | | Teukolsky wave, Sommerfeld box, n = 30/60 | 3.89 for all four | 4 |
| | | linear wave A = 10⁻⁸ (error at round-off at the finer grid) | 3.11–3.48 | 4, flattened by round-off |
| | | robust stability (noise on flat space, T = 10) | no growth (×1.6–3.1 from t = 1 to 10) | bounded |
| complex scalar field | `convergence_boson_star` | right-hand side on the exact stationary boson star, ∂ₜφ = iωφ, n = 41/61 | 3.81 | 4 |
| | | massive Klein–Gordon plane wave, ω² = k² + 1 | 3.98 | 4 |
| M1 neutrino transport | `m1::convergence_tests` | homogeneous sphere (Smit et al. 2000), error against the exact transport solution inside the sphere, Δx = 0.2/0.1 | 1.12 | 1 (the source jumps at the surface) |
| | | free-streaming pulse along an axis, 6–51 cells per width | 1.55, 1.60, 1.84 | 2 asymptotically (see below) |
| | | oblique free-streaming pulse, n = (1, 1, 0)/√2, 2D | 1.53 | as along an axis: 1.55 |
| mesh refinement | `convergence_refinement` | exact moving feature crossing a refined box, error on both levels, h0 = 0.4/0.2 | 2.60–3.68 (pre-asymptotic) | 2–4 |
| | | the same, h0 = 0.2/0.1 (ignored, ~20 min) | 3.39–3.66 | 2–4 |
| GPU path | `numerical-relativity-gpu`, `convergence_tests` | Teukolsky wave on one box, n = 25/49 | 3.91, and equal to the processor bit for bit | 4 |
| | | Teukolsky wave through a refinement interface | 5.00 (coarse grid pre-asymptotic), bit for bit | 2–4 |
| | | oblique free-streaming M1 pulse through a fluid box | 1.48, bit for bit | as on the processor |

What the numbers say, beyond "it converges":

- **CCZ4 and Z4cc** give the same errors as Z4c to the printed digits on the gauge waves, Gowdy and the Teukolsky
  wave: their extra terms act only where the Z4 constraints are violated, which on these exact solutions is at
  truncation level and does not change the leading error.
- **M1 free streaming** converges at second order only asymptotically. The scheme blends the central flux with the
  dissipative one through a minmod-type limiter, which takes the first-order flux at an extremum; at the
  resolutions of a production run (a few cells across a feature) the order is about 1.5.
- **The homogeneous sphere**'s exact solution is that of the transport equation, not of the M1 closure: outside the
  sphere the M1 solution differs from it by the closure's own error. Inside, the error falls at first order. The
  test gives each cell the fraction of its volume inside the sphere; counting a cell as inside when its centre is
  makes the discrete sphere's volume jump from grid to grid and the measured order erratic (0.97, then 2.77).
- **The GPU** runs these problems and equals the processor bit for bit on the coarser grid, so every processor
  convergence result on the same code path holds on the card.

The tests are regular (`cargo test` runs them, each under about two minutes on 4 threads); the longer versions
(three resolutions) are `#[ignore]`d:

```sh
cargo test --release -p numerical-relativity --test convergence_formulations --test convergence_boson_star --test convergence_refinement
cargo test --release -p numerical-relativity --lib m1::convergence_tests
cargo test --release -p numerical-relativity --test convergence_puncture -- --ignored   # single black hole, hours on 4 threads
cargo test --release -p numerical-relativity-gpu --lib convergence_tests                 # on a card (or --features emulate)
```

A second set covers the fluids, the magnetic field, the tables and the horizon finder. Each runs the module at three resolutions, measures the
error against the exact solution, and asserts the order the scheme should give. Where the GPU has the code path,
the same problem runs on the GPU too: on the coarsest grid every value must equal the processor's bit for bit, and
the GPU's own errors must show the same order. Measured on 19 December 2026 (laptop, release build):

| module | problem with a known answer | resolutions | measured order | expected | test |
|---|---|---|---|---|---|
| single-grid fluid (`Fluid3d`), MC | oblique density wave, ρ = 1 + 0.2 sin(π(x + y − 0.5t)), v = (0.3, 0.2, 0.1) | 17, 33, 65 points per side | 1.71, 2.10 | 2 | `solver/tests/convergence_fluid_wave.rs` |
| single-grid fluid, WENO-Z | the same, Δt ∝ h^5/3 | 17, 33, 65 | 8.21, 5.33 | 5 | the same |
| refinement-tree fluid (`FluidTree`), one level, MC / WENO-Z | the same, from the cell means and against them | 17, 33, 65 | 1.46, 2.10 / 10.2, 5.92 | 2 / 5 | the same |
| refinement-tree fluid through a refined box, MC | the same, the wave crossing the box's faces (MC prolongation) | 17, 33, 65 | 1.70, 2.19 | 2 | the same |
| refinement-tree fluid through a refined box, WENO-Z | the same | 17, 33, 65 | 6.05, 2.21 (minmod prolongation: **1.45**) | 2 (the interface) | the same |
| curved-spacetime fluxes and sources | Michel accretion onto a Schwarzschild black hole (Kerr–Schild, spacetime fixed, excision inside 1.5 M), ρ in 2.2 M ≤ r ≤ 3.6 M | h = M/2, M/4, M/8 | 2.26, 2.04 | 2 | `solver/tests/convergence_michel.rs` |
| GRMHD, constrained transport | circularly polarised Alfvén wave (Del Zanna et al. 2007) along (1, 2, 0)/√5, periodic, half a period | 24×12, 48×24, 96×48 cells | 2.61, 2.19 | 2 | `mhd::tests::oblique` |
| GRMHD on the refinement tree | the same wave in 3D, to t = 0.2 | 17, 33, 65 | 2.65, 2.35 | 2 | `solver/tests/convergence_alfven_tree.rs` |
| tabulated EOS | a table of a polytrope plus a thermal part (not exact under trilinear interpolation): p, ε, T(ρ, p), T(ρ, ε), c_s² | Δ ln ρ = 0.144, 0.072, 0.036 | 2.01–1.96 (all five) | 2 | `solver/tests/convergence_tabulated_eos.rs` |
| shock tubes, MC + HLLE | Mignone–Bodo 1, 2, Martí–Müller blast waves 1, 2 (exact Riemann solution), L1 of ρ | 100, 200, 400, 800 cells | 0.71, 0.88, 0.86, 0.45 (blast wave 2: 0.58 from 400 to 800) | 2/3 to 1 | `fluid_scheme::tests::rates` |
| shock tubes, WENO-Z + HLLC | the same | 100 … 800 | **0.51**, 0.94, 0.90, 0.65 (0.77) | 5/6 to 1 | the same |
| stable TOV star, F-mode, spacetime fixed | K = 100, Γ = 2, M = 1.4: 2.686 kHz (the linear equation of its radial modes, `benchmarks/tools/tov_cowling_modes.py`) | finest h = 1, 0.5, 0.25 | 2.360, 2.617, 2.671 kHz (−12.1, −2.6, −0.56 %): 2.24, 2.20 | 1 to 2 (the surface) | `solver/tests/convergence_tov_fmode.rs` |
| horizon finder | Schwarzschild M_irr = 1; Kerr a = 0.6 multipoles | n = 41, 81; h = 0.108, 0.072 | 3.96; J₃ 3.50, M₄ 4.10 | 4 | `horizon::tests` |

On the GPU (emulated, `--features emulate`; `gpu/src/convergence_tests.rs`, `gpu/src/eos/tests/convergence.rs`): the
oblique wave through `GpuFluid` (MC) and `GpuFluidTree` (refined box, MC; one level, WENO-Z), Michel accretion, the
Alfvén wave on the tree, the tabulated EOS at three table spacings and the TOV star's F-mode at the coarse grid:
every value equal to the processor's on the coarsest grid, and the same errors and orders on the GPU as in the
table (the tabulated EOS: ε and c_s² at second order, 2.01 and 2.00). On a card these take seconds; emulated, about
nine minutes together.

What the table shows that was not known before (findings of these tests):

- **Through a refined box, WENO-Z converged at 1.5, not 2** (corrected). Once the grids resolve the wave the
  error is the coarse–fine interface's (at 65 points 6.7 × 10⁻⁶, against 4.1 × 10⁻⁹ on one level). Two causes,
  found by replacing one operator at a time with the exact solution. First, the minmod prolongation into the box's
  ghost cells: its slopes are one-sided wherever the two differences differ, which leaves an O(h²) error with a
  large, non-smooth coefficient (with the cells started from their means: 1.45). The MC prolongation with AMReX's
  range limiter, the run files' default (`[fluid] prolongation`, see [Fluids](fluids.md)), gives 2.21
  and an error five times smaller (L1 at 65 points 9.9 × 10⁻⁷, against 5.0 × 10⁻⁶ with minmod). Second, the test itself: it started the
  cells from the wave's value at their centres, and for centre values the restriction (the mean of eight children)
  is itself an O(h²) step, which held the order at 1.7–1.8 whatever the prolongation; the tree's cells hold cell
  means, and the test now starts and measures them so. With MC the interior error, ten times larger at these
  resolutions, hid the interface.
  Nothing got worse elsewhere: the shock tube into a refined box (`a_shock_tube_crosses_a_refined_box`) has half
  the error in the box with MC (mean |ρ − ρ_1D| 0.038 against 0.073), the shock where the fine 1D solution has it
  (one fine cell ahead with minmod), and a reflection upstream at 3 % of the coarse run's own error (1 % with
  minmod); the static TOV star on two levels to t = 5 keeps its central density and rest mass the same to four
  digits with either prolongation (`a_tov_star_on_refined_levels_with_the_mc_prolongation`).
- **Mignone–Bodo problem 1 with WENO-Z converges at 0.5 in L1**, below the 5/6 of a contact: the fifth-order
  reconstruction oscillates behind the two strong shocks, and the start-up error where the flows collide decays
  slowly. MC converges at 0.71.
- **Martí–Müller blast wave 2** is not yet in its asymptotic range at 800 cells: the shell is 0.004 wide, 3 cells.
- **The F-mode's stall at −1.3 % was the test's, not the solver's** (corrected). The test fitted one sinusoid over two periods, which the
  overtones pull 0.55 % low, and compared with 2.701 kHz, a nonlinear code's value (Font et al. 2002, Table I), 0.55 % above the star's
  linear mode. Fitting F and H1 together over five periods against the linear mode, the error falls at orders 2.24 and 2.20, and the
  extrapolated frequency is 2.685 kHz (−0.03 %). On the exact modes' signal the new fit itself is 0.06 % low, 0.3 % if the overtones are damped.
- The Hamiltonian-constraint residual of the puncture data with matter converges at 3.28 between n = 25 and 49
  because the coarse grid samples the source with two points per width: from 49 to 97 the order is 3.72, rising
  towards 4.

The tests assert these orders with a margin (and the findings at what they show, so that a further loss fails).
The longer versions (Michel accretion to 20 M, the F-mode at finer grids and coupled to Einstein's equations) are
`#[ignore]`d.

## Before each release: the integration test

Unit tests check the parts; before every release a few real simulations are also run end to end — run file,
initial data, evolution on the GPU, refinement boxes moving and merging, horizon finder, wave extraction,
analysis — and their results are compared with stored reference values. This catches regressions that only
show in a whole run. One case per reproduction, at coarse resolution, about 3 hours on an RTX 4090 in total:

| case | run file | quantities |
|---|---|---|
| `r1` | `verification/orbiting-binary/runs/binary_r1.toml` (orbiting binary, ~2 h) | final χ, M_H and J_akv of the common horizon (mean over t ≥ 220), time of the peak of \|Ψ₄ (2,2)\| at r = 40, E_rad and J_z,rad extrapolated to infinity (as `roemer waves --mass 1.01 --order 1`), time the common horizon is first found |
| `star` | `verification/unstable-star-collapse/runs/collapse_vm001_h025_box12.toml` (collapsing neutron star, ~15 min) | horizon formation time, horizon mass and rest mass outside at t = 61, central density at t = 20, 40, 50, the time the run stops (inside the black hole, expected) |
| `headon` | `benchmarks/runs/black_holes/head_on_gpu.toml` (head-on collision, ~30–40 min) | time the common horizon is first found, final irreducible mass, radiated energy at r = 10 |

The definitions, reference values and tolerances are in `benchmarks/regression/reference.toml`, each tolerance
with its reason: relative 10⁻⁶ where no thread-dependent sum enters (the GPU evolution is deterministic, the
analysis serial), 10⁻⁵ for the binary, whose Bowen–York data come from a conjugate-gradient solve with parallel
sums, and the exact output sample for times read off the series. The test is `#[ignore]`d, so `cargo test`
skips it:

```sh
benchmarks/regression/run.sh                       # all cases on the GPU; the log goes to benchmarks/regression/logs/
NR_REGRESSION_CASES=star,headon benchmarks/regression/run.sh     # a subset
cargo test --release -p roemer --test release_regression -- --ignored --nocapture   # the same without the log
```

It prints a table (quantity, reference, value, difference, tolerance, ok) and fails on any deviation, on a
quantity it cannot measure, and on a quantity without a reference. After an intended change of results, record
the new values with `NR_REGRESSION_RECORD=1` (the file keeps its comments), check them, and run once more
without recording: the second run shows the run-to-run variation the tolerances must cover. With
`NR_REGRESSION_OUTPUTS=dir1:dir2` the test measures existing outputs (`<run file name>.h5`) instead of running.
The quantities are computed with the code of the tools (`numerical_relativity::analysis::waveforms::analyse` is `roemer waves`).
