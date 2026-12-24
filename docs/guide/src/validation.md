# Running the tests

The tests are part of the repository, and you can run them yourself: the test suite, the GPU tests, the
standard testbeds, the release integration test and the golden runs. This chapter says how.

The evidence that the code is right (the comparisons with published papers, the pass marks fixed before each
run, the results and the status of each area of physics, failures included) is on the website's
[Verification](https://numericalsolution.com/verification.html) pages, one page for each area of
physics.

## The test suite

```sh
cargo test --release                                     # the whole suite
cargo test --release -p numerical-relativity z4c_grid    # one module
cargo test --release -- --ignored                        # only the longer tests (`--include-ignored`: all)
```

Most tests take seconds; the longer versions (three resolutions instead of two, long runs) are `#[ignore]`d.
Each physics module has tests on problems with known answers (an exact solution, or a high-precision
reference): the error must fall at the order the scheme promises as the grid is refined, and the tests assert
that order with a margin. They print the errors and orders they measure (add `-- --nocapture`). For example:

```sh
cargo test --release -p numerical-relativity --test convergence_formulations --test convergence_boson_star --test convergence_refinement
cargo test --release -p numerical-relativity --test convergence_fluid_wave --test convergence_michel --test convergence_tabulated_eos
cargo test --release -p numerical-relativity --lib m1::convergence_tests
cargo test --release -p numerical-relativity --test convergence_puncture -- --ignored   # single black hole, hours on 4 threads
```

The chapters name the tests of their module (`gh::`, `sgb::`, `cce::`, `cosmology::` and so on).

When a graphics card is in the machine, `cargo test` also runs the GPU tests on it. To keep the card out of a
test run (for example while it runs a simulation), hide it: `CUDA_VISIBLE_DEVICES= cargo test --release`
(`HIP_VISIBLE_DEVICES=` for AMD). The tests that need a card then say so and pass.

## The GPU tests

Every GPU path has a processor twin, and its tests require the GPU's results to be computationally equivalent
(identical to the last bit) to the processor's: every value is compared, and the count of differing values must
be zero. On a machine with a card:

```sh
NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1
NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test run_files_on_both_devices -- --test-threads 1
```

`NR_REQUIRE_GPU` makes a missing device an error instead of a quiet skip, so a run on a GPU machine cannot pass by
skipping. `--test-threads 1` keeps the tests from competing for the card's memory. The second command runs whole run files on both
devices, stopped on one and resumed on the other. For an AMD card, build with
`--features hip`: `gpu/test_on_amd.sh` installs what is missing and runs the suite; `gpu/amd/test_day.sh` runs it test by test and goes on where
it was stopped. AMD's compiler alone checks all kernels without a card
(`cargo test -p numerical-relativity-gpu --features hip kernel_programs`; `gpu/amd/README.md` says how to get it without installing it).

Without a card, the feature `emulate` runs the GPU code on the processor, with the kernels compiled as C++ by the
system's `g++` (see [Checking kernels without a card](gpu.md#checking-kernels-without-a-card)):

```sh
cargo test --release -p numerical-relativity-gpu --features emulate
```

## The golden runs

The golden corpus is a set of short runs of every system (observers, refinement, horizons, excision, tracers,
branching, failure snapshots, checkpoints), each reduced to a digest of its output. The processor must give the
recorded digests; on the GPU every case must give the processor's digests, and every checkpoint written on the
processor must resume on the GPU to the straight run's digest. A change that moves any bit of these runs shows at
once.

```sh
cargo test --release -p numerical-relativity --test golden_runs                    # on the processor
NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1   # on a card
cargo test --release -p numerical-relativity-gpu --features emulate --test golden_gpu                   # without a card
```

After an intended change of results, record new digests with `ROEMER_GOLDEN_RECORD=1` (on the processor test),
check them, and commit them with the change that explains them. The digests are described in
`solver/tests/golden/mod.rs`.

## The testbeds

The community "Apples with Apples" testbeds run for 1000 crossing times, too long for the test suite. They have
their own command:

```sh
roemer testbed gauge-wave-0.01 --rho 1,2,4 --t-end 1000 --every 10 --out results
benchmarks/runs/testbeds/run_all.sh              # the whole matrix
benchmarks/runs/testbeds/run_paper_settings.sh   # the matrix with the comparison paper's dissipation
```

The tests, their options and the settings that matter are in [Standard benchmarks](benchmarks.md).

## The release integration test

Unit tests check the parts; before every release a few real simulations are also run end to end (run file,
initial data, evolution on the GPU, refinement boxes moving and merging, horizon finder, wave extraction,
analysis) and their results compared with stored reference values. This catches regressions that only show in a
whole run. Most cases are reproductions of papers, at coarse resolution; all of them take about 4 hours on an RTX 4090:

| case | run file | quantities |
|---|---|---|
| `r1` | `verification/orbiting-binary/runs/binary_r1_cce_long.toml` (orbiting binary with two worldtubes, about 2 hours) | final χ, M_H and J_akv of the common horizon (mean over t ≥ 220), time of the peak of \|Ψ₄ (2,2)\| at r = 40, E_rad and J_z,rad extrapolated to infinity (as `roemer waves --mass 1.01 --order 1`), time the common horizon is first found; from `roemer cce` at r = 30 and 50: the (2,2) news against SXS:BBH_ExtCCE:0001 (mismatch at most 0.01), the growth of h₂₀ over the reference's (0.8 to 1.2), and our own peak of the news and growth of h₂₀ |
| `star` | `verification/unstable-star-collapse/runs/collapse_vm001_h025_box12.toml` (collapsing neutron star, about 15 minutes) | horizon formation time, horizon mass and rest mass outside at t = 61, central density at t = 20, 40, 50, the time the run stops (inside the black hole, expected) |
| `headon` | `benchmarks/runs/black_holes/head_on_gpu.toml` (head-on collision, 30 to 40 minutes) | time the common horizon is first found, final irreducible mass, radiated energy at r = 10 |
| `sgb` | `benchmarks/runs/sgb/er2021_fig2_a0_h010.toml` (scalar–Gauss–Bonnet hair on a black hole, about 12 minutes) | the scalar on the horizon at t = 100M against East & Ripley 2021 (within 2 %), its peak and its final value, the hole's mass, the end time |
| `sigw` | `verification/scalar-induced-gw/runs/sigw_n256_a1e-3_seed2.toml` (scalar-induced gravitational waves, about an hour) | the spectrum's peak against Ning et al. 2026 (within 7.5 %) and its shell, the spectrum in two shells, the final scale factor |

The definitions, reference values and tolerances are in `benchmarks/regression/reference.toml`, each tolerance
with its reason: relative 10⁻⁶ where no thread-dependent sum enters (the GPU evolution is deterministic, the
analysis serial), 10⁻⁵ for the binary, where a difference in the last digits (another card or compiler) grows through a long
evolution and a merger, and the exact output sample for times read off the series. The test is `#[ignore]`d, so `cargo test`
skips it:

```sh
benchmarks/regression/run.sh                       # all cases on the GPU; the log goes to benchmarks/regression/logs/
NR_REGRESSION_CASES=star,headon benchmarks/regression/run.sh     # a subset
cargo test --release -p roemer --test release_regression -- --ignored --nocapture   # the same without the log
```

It prints a table (quantity, reference, value, difference, tolerance, ok) and fails on any deviation, on a
quantity it cannot measure, and on a quantity without a reference. After an intended change of results, record
the new values with `NR_REGRESSION_RECORD=1` (the file keeps its comments), check them, and run once more
without recording: the second run shows the run-to-run variation the tolerances must cover. A comparison with a paper keeps
the paper's number and its pass mark; recording never overwrites them. With
`NR_REGRESSION_OUTPUTS=dir1:dir2` the test measures existing outputs (`<run file name>.h5`) instead of running.
The quantities are computed with the code of the tools (`numerical_relativity::analysis::waveforms::analyse` is `roemer waves`).

The results of all these suites for a release (counts, times, hardware, and this test's quantities) are in its test record,
`benchmarks/release_records/<version>.json`.

<a id="known-limitations-of-release-011"></a>

## Known limitations

What you need to know before you run: what does not work, and what is experimental. How each area of physics
fared against its papers is on the [Verification](https://numericalsolution.com/verification.html)
pages.

- <a id="spheres-near-a-face"></a>**A sphere too close to the face of its box gives waves that are too small, without a warning.** Ψ₄ is computed only up to 5 points from a box's face and is zero beyond, and the interpolation
  reaches into those zeros. Measured on an exact wave: the (2,0) mode is right to 1 % from 5 cells on and exact to 0.2 % from 6; at 4 cells from the face it is 3 to 9 % too small, at 3 cells 7 to 27 %, and a false (4,0) mode of up to 20 %
  appears. The energy goes with the square. The observers `waves` and `psi4` are affected, in all runs on refined or single boxes; [`roemer cce`](null-infinity.md) is not. **Put every sphere at least 6 cells inside the box that holds it:**
  - *Which box that is.* `roemer check FILE` prints the spacing and the half-width of the coarsest and the finest level; from one level to the next both halve (unless `[grid.chains]` gives the levels other numbers of points).
    `psi4` always uses the coarsest level. `waves` takes, for each radius, the finest level that is centred on the grid and whose half-width is more than 3 of its cells larger than the radius. So no radius may
    lie between *half-width − 6 cells* and *half-width − 3 cells* of any such level, nor beyond *half-width − 6 cells* of the coarsest. Example: a level of half-width 20 and spacing 0.5 must not get a radius between 17 and 18.5; 16 is good, and 19 is taken on the next coarser level.
  - *The default radius* (0.8 of the coarsest half-width) is too close when the grid has fewer than 61 points per side: give a radius.
  - The observer `adm` has the same fault with 4 cells instead of 6: its sphere lies on the coarsest level, and its default radius (also 0.8) needs at least 41 points per side.
- <a id="constraints-exactly-zero"></a>**A constraint norm of exactly 0 is not a good result: the shell held no grid point.** The observer `constraints` then writes H_rms = M_rms = 0 without a message. **The default shell does this in a run of two stars:** it lies about the grid's centre on the
  finest level, and there each star has its own box, which as a rule does not reach the shell. Set `level` to one whose single box holds the centre (with `[grid.chains]`, the last level before the chains: `level` equal to `from`), and give `r_in` and `r_out` so that points lie between them
  (`r_out` − `r_in` of several cells, `r_out` at least 4 cells inside the box). The constraint of generalized harmonic and scalar–Gauss–Bonnet runs is 0 in the same way if no point is left.
  A run in a periodic box without cosmology always gives 0 with the default shell: the box begins at `[grid] centre` and does not lie about it, so the shell holds no point. The spheres of `adm`, `psi4`, `waves` and `horizon` are misplaced there in the same way: do not use these observers in such a box.
- <a id="head-on-cut-off"></a>**`roemer waves` finds too little energy for a head-on collision unless you give `--omega0`.** The default cut-off comes from the (2,2) mode. Where that mode does not radiate, as in a collision along z, it holds only noise, and the cut-off comes out
  too high: on a model wave 4 to 17 times, with 36 to 95 % of the energy missing, without a warning. Give a value below the signal's lowest frequency (we use 0.1/M for our head-on collisions; the black-hole energies we quote were found with that). `nr.waves` in Python: `omega0`. Binaries in orbit are not affected.
- <a id="initial-data-not-converged"></a>**Initial data whose linear solve did not converge are used without a word.** Neither the log nor the output holds the residual.
  - *Run files:* holes with momentum or spin and the default solver (finite differences on every box). The outer iteration is checked and stops the run; the linear solve inside it may end at its largest number of iterations (20 000) unnoticed. We have not seen it happen.
    Use `solver = "spectral"` ([black holes](black-holes.md)), which stops with an error if it does not converge, or compare H_rms at t = 0 with that of a finer grid.
  - *Library:* `solve_time_symmetric` and `solve_with_momentum` (`initial_data::einstein_maxwell`) return after `max_iter` iterations, converged or not. Check that `iterations` is below `max_iter`; the first also returns `last_change`.
- **A universe that grows by more than a factor of 1000 is computed wrongly, without a word.** The evolution uses χ = 10⁻⁶ wherever χ is smaller, and in a universe χ = 1/a². In a homogeneous test the scale factor
  is right to 0.035 % at a = 1000, 1 % too large at 1100 and 68 % at 1500. Stop such runs before a = 1000. No run file of the repository gets that far.
- <a id="said-nothing"></a>**Four smaller things that are passed over in silence.** (1) Keys that do nothing: `radii` and `n_theta` of the observer `neutrinos` with `scheme = "leakage"`, and `correction_max` with `opacity_correction = false`. (2) `roemer testbed` with `--t-end` shorter than `--every` computes nothing, or runs on to `--every`, and says "completed to" your time: keep `--every` below `--t-end`.
  (3) A run continued from a checkpoint (`--from`) with a `t_end` before the checkpoint's time computes nothing and says "completed to t = t_end": compare with the time in the line "branched from". (4) `roemer cce --l-max 2.5` computes with 2: give whole numbers.
- **The gravitational-wave memory is compared with a published waveform on one binary only, and passes at one worldtube
  (r = 30):** the series `memory`, the
  balance-law report and `roemer cce memory`. Noise of the Cauchy evolution in the recorded modes with l ≥ 4 enters it (at
  r = 50 it misses its pass mark narrowly), and its absolute value is not given ([Waveforms at null infinity](null-infinity.md#which-modes-to-trust)).
- **CCE does not fix the BMS frame**, so the strain's late constant level is not determined. Below the default
  `l_max` (24) the even-l, m = 0 modes drift. A worldtube sphere that crosses the edge of a refinement box leaves a
  slow drift with the boxes' symmetry, and on strongly non-round worldtubes the modes at the filter's edge still grow,
  late in the run.
- **A star in equilibrium drifts.** Coupled to Einstein's equations at spacing 0.375, the central density of the star with ρ_c = 1.28 × 10⁻³ changes by up to 4.3 % in
  4.9 ms, falling steadily, where 3 % is allowed by its pass mark. Give the star a wide box: with the outer boundary at 1.5 stellar radii the density also oscillates, by up to 9.5 %.
<<<<<<< ours
  Two causes are likely; the runs that point to them are at spacing 0.5 and not repeated at 0.375. First, the outer boundary condition does not hold the lapse's value at infinity: in a box of three stellar radii the
  lapse at the edge rises by 3.5 % in 2.4 ms. That is mostly a change of the unit of time, not of the star, and a larger box lessens it roughly in proportion to its size. Second, the default fluid scheme (MC, HLLE)
  makes an entropy error inside the star: its areal radius grows by 3 % and its central density falls. With both removed the density does not drift on after 1.9 ms (0.7 %).
- **An unstable star that expands (migrates) bounces too weakly:** its density maxima are a quarter to a third below the published ones, and the intervals
  between the later ones about 12 % too short. The cause is open. The collapse to a black hole meets its marks.
=======
  Two causes are shown. First, the outer boundary condition does not hold the lapse's value at infinity, and the star slowly pushes it up. That is mostly a change of the unit of time, not of the star, and a larger box lessens it: compare
  the areal radius, or divide the lapse by its value at the edge. Second, the default reconstruction of the fluid (MC) makes an entropy error inside the star, which swells by 2.8 % in 4.4 ms while its central density falls.
  At t = 900 (4.4 ms) the density has fallen by 3.28 % with the software as it is, by 2.53 % with another boundary condition, and by 0.49 % with both corrected in a trial; 15 % of the fall is left, and at most 20 % was allowed.
  At t = 400 the same rule was missed for the density: 34 % of its fall was removed. No repair is in the software; one is planned for 0.16. A finer spacing lowers the entropy error. WENO-Z does not swell the star, but at spacing 0.5 it
  loses 1 % of the rest mass in 4.4 ms ([all numbers](https://github.com/ncnielsen/roemer/blob/dec1a770/verification/soft-checks/star_drift/README.md)).
- **An unstable star that expands (migrates) bounces too weakly:** on refined grids at spacing 0.2 the times between its density maxima agree with the published ones, but the maxima are 15 to 26 % too low, and they
  still rise as the grid is refined. The collapse to a black hole meets its marks.
- <a id="rest-mass-at-the-floor"></a>**A star loses rest mass where thin matter is reset to the atmosphere:** at rest, 0.01 % by t = 100 with the defaults, 0.1 % with WENO-Z, and 1.5 to 6.4 % with `rho_atm = 1e-8`; the unstable star above lost 7.7 % by t = 900. No warning is given. How to see and avoid it: [Fluids](fluids.md#rest-mass-at-the-floor).
>>>>>>> theirs
- **Binary neutron stars: the merger time and frequency miss their pass marks.** The benchmark binary merges at 7.92 ms (published limit: 7.80) with a frequency of 1309 Hz at the coarsest
  resolution (published: 1340), and the times at three resolutions (8.01, 8.08, 7.92 ms) do not converge. The cause is not known.
- **`roemer waves` from spheres at r ≤ 50M:** expect an error of about 5 % in the radiated energy and 10 % in the angular momentum extrapolated to infinity. Use spheres farther
  out, or the characteristic extraction ([Waveforms at null infinity](null-infinity.md)).
- **Superradiance is compared with a paper at one configuration only** (spin 0.99M, Mμ = 0.4): passed, narrowly and at
  one grid spacing. The
  finest box must hold the ergoregion; the programs refuse other layouts. It runs from a program, not from a run file ([Proca stars](proca-stars.md)).
- **Hyperboloidal slices are experimental:** the spherically symmetric wave equation in flat spacetime, on the
  processor, without a run file, not coupled to Einstein's equations ([Hyperboloidal slices](hyperboloidal.md)).
- **Black-hole excision works for holes at rest only.** A moving excised hole becomes non-finite on fine grids;
  `roemer run` and `roemer check` warn about a hole with a velocity. Binary black holes cannot be excised: use
  punctures for them ([The generalized harmonic formulation](generalized-harmonic.md)).
- **Spinning holes are tested only up to a = 0.7M**: in the generalized harmonic formulation to 300M, where the
  constraint grows slowly and about linearly for a cause not yet known; in scalar–Gauss–Bonnet gravity to 100M.
  Higher spins and longer runs are untested.
- **Scalar–Gauss–Bonnet gravity needs a weak coupling and one hole at rest.** A run stops where the equations have
  no solution ([Scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md)).
- **Cosmology has no refined grids, no dust and no branching from a checkpoint** (nor continuing a completed run). The FLRW exterior is
  experimental, on the processor only, and not yet shown to isolate anything ([Cosmology](cosmology.md)).
- **A fast, compact star crossing a box's edge can stop the run**, also with the last step of the `mc`
  prolongation's fall-back. The log counts the cells that fall back ([Fluids](fluids.md), "Interventions"). Two cases have no test:
  the parent's value kept with a table, and with a magnetic field. If a run ends with "con2prim did not converge"
  at a box's edge, try `[fluid] prolongation = "minmod"` ([Fluids](fluids.md)).
- <a id="amd-cards"></a>**AMD cards: tested on one card, a Radeon RX 9070 XT** (gfx1201, HIP 7.1.52801, December 2026): all 156 GPU tests passed. They
  compare every value with the processor's; 0 differ. The release integration test has run on the RTX 4090 only. Other AMD cards are not tested with this version. Run
  the tests on your card first ([`gpu/amd`](https://github.com/ncnielsen/roemer/tree/main/gpu/amd)).
- **The Python module cannot check or run generalized harmonic and scalar–Gauss–Bonnet files, and has no CCE.**
  Use the program `roemer`; `nr.load` reads its output.
- **`[checkpoint] keep_last` is not available for generalized harmonic and scalar–Gauss–Bonnet run files.**
- <a id="cells-per-mass"></a>**A black hole that is resolved too coarsely can start to move by itself, without a warning.** In our tests with the default dissipation (0.1), one spinning hole at rest with 12 cells of the finest
  spacing per mass parameter drifts by 0.0006 to t = 100; three with 10 cells by 0.009, 0.012 and 0.016, the last still slowly speeding up; with 8 cells one drifts by 0.18; with 5.7 or fewer they run away. **Use at least 10 cells per mass, better 12, and more for long runs** (mass ÷ finest spacing; for a binary,
  each hole's own mass), and look at the track of a hole that should be at rest ([observer](run-files.md) `track`). Ten is not a border below which everything moves and above which nothing does; this rests on a few holes and one grid, and nothing is known beyond t = 100. **The cure is more cells, not less dissipation:** a hole with 4 cells starts to move also
  without any dissipation, dissipation only starts it earlier. More of it makes things worse (6.4 cells with 0.5: 14 length units by t = 150; 10 cells with 0.5: 0.22 by t = 100), so stay at 0.1 with a black hole. The cause is open. The head-on collisions run so far have 8 cells per mass
  and no spin: in the short one (separation 2) the pair's centre stays within 3 × 10⁻⁵ to t = 20, but a hole of this resolution drifts in the test above.
- <a id="off-centre-hole"></a>**A hole off the grid's centre moves towards the centre.** Seen with a hole at rest at z = 1 in a grid that ends at 12, from about t = 12 on: by 0.02 at t = 30 and 0.064 at t = 40, alike with 4, 8 and 10 cells per mass, with and
  without spin. The outer boundary causes it: with the boundary at 24 the same hole has moved 0.0005 instead of 0.019 at t = 30, and starts only when light has come back from there. A farther boundary delays it and does not remove it. The drift is proportional to the distance from the centre: 6 % of it by t = 40, also for a hole only 0.11 off the centre. Put a single hole at the middle of the grid, or the boundary farther away than light travels during the run.
- <a id="psi4-finite-radius"></a>**Ψ₄ on a sphere at finite radius is too large**, by the factor (1 + M/2r)⁴: 7 % at r = 30M, 4 % at 50M, 2 % at 100M, and the strain with it; energies by twice as much. The angular vectors have
  unit length in flat space, not in the grid's metric. Black-hole and matter runs, processor and GPU, `waves`, `psi4` and the Ψ₄ fields are all affected; [`roemer cce`](null-infinity.md) is not. Times are unchanged, and frequencies
  practically so. Values that `roemer waves` extrapolates to infinity change by about 1 % or less for spheres at 30 to 50M; their larger errors have other causes. Until this is mended (planned for 0.15), divide
  Ψ₄ and strain at one radius by (1 + M/2r)⁴ and energies by its square, or use [`roemer cce`](null-infinity.md). Do not divide extrapolated values. The division does not give the value at infinity: the ordinary
  difference between a finite radius and infinity remains (its part 1/(1 − 2M/R), with the areal radius R, is again 7 % at r = 30M). Shown with an exact linear wave on a
  Schwarzschild hole.
- <a id="magnetic-outer-boundary"></a>**The outer boundary makes a spurious magnetic field in magnetised runs.** This is a fault, with both settings of `[fluid] a_outer`. Runs that go on long enough for light
  to travel from the star to the outer boundary are affected, above all when matter is near it: with the default, `"extrapolate"`, the field there can grow until the run stops. Keep the matter
  and its field well inside the box ([Magnetic fields](magnetic-fields.md#keep-the-outer-boundary-far-away)). In the magnetised neutron-star binary of this repository (boundary at 1024 solar masses, to t = 9800) the field near the outer boundary held at most about 10⁻⁷ of the magnetic energy, estimated from two planes; a longer run, or one
  with more matter at the boundary, has not been examined.
- **A magnetised star at rest loses magnetic energy**, 24.2 % at 369 m and 21.5 % at 221 m in 2.5 ms, and fails its check, which asks for a loss that shrinks on a finer grid. The scheme's own part of the loss does
  shrink; the rest is likely work that the field does on the star ([Magnetic fields](magnetic-fields.md#does-a-star-at-rest-keep-its-field)).
- **Short waves are trapped in refined boxes.** A box carries waves that are too short for its coarser neighbour, and they cannot leave it. They show at high l in the extracted waves
  ([Which modes to trust](null-infinity.md#which-modes-to-trust)). On flat space they can grow slowly by themselves; that they do so on a binary is likely, not shown.
- <a id="known-limitations-of-release-010"></a>**Do not rely on the magnetic energy or the merger time of a
  magnetised merger.** The magnetic-field module passes its tests against exact solutions, but its comparison with
  a published magnetised merger (Wen et al. 2026) failed on exactly these two quantities. The late
  merger is mostly the coarse grid: at a finest spacing of 295 m instead of 369 m the time is inside its mark, but the number of
  orbits still misses, narrowly
  ([Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html)).
- **Collisions of boson stars: the published test has not been made.** With `[grid.chains]` the boxes follow each boson star (its
  centroid of |φ|²). A head-on collision at half the resolution of the published run merges, forms a horizon
  and runs to its end with `[evolution] dissipation = 0.5`: the horizon's mass is 0.98 of the total (published: 0.99) and the radiated energy 5
  to 10 % below the published value, depending on the radius; the readings at r = 60 and 120 are too small, because [their spheres lay 4 cells inside a box's face](#spheres-near-a-face), and only the one at 90 (5 % below) is free of this. That is one coarse run, not a validation. With the default dissipation (0.1) the same run stops: a grid-scale mode of the
  scalar field grows inside the horizon. Use 0.5 for a boson-star run that forms a black hole; it costs a star at rest 0.05 % of its boson number in
  120 time units. Watch where the hole goes: with 0.5 a black hole at rest drifted 14M in 150M in one coarse test, and the cause is not known.
  The energies are read at finite radius, so [the factor of Ψ₄](#psi4-finite-radius) is in them. The published resolution needs
  about 150 GB of memory, because the boxes of two merged stars become one cube that covers both ([Boson stars](boson-stars.md)).
