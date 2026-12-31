# Running the tests

The tests are part of the repository, and you can run them yourself: the test suite, the GPU tests, the
standard testbeds, the release integration test and the regression tests (a regression test repeats a saved run and must give exactly the same numbers; it shows that nothing has changed, not that the result is correct). This chapter says how.

The evidence that the code is right (the comparisons with published papers, the criteria for each
run, the results and the status of each area of physics, failures included) is on the website's
[Verification](https://numericalsolution.com/verification.html) pages, one page for each area of
physics.

## The test suite

```sh
cargo test --release                                     # the whole suite
cargo test --release -p roemer-core z4c_grid    # one module
cargo test --release -- --ignored                        # only the longer tests (`--include-ignored`: all)
```

Most tests take seconds; the longer versions (three resolutions instead of two, long runs) are `#[ignore]`d.
Each physics module has tests on problems with known answers (an exact solution, or a high-precision
reference): the error must fall at the order the scheme promises as the grid is refined, and the tests assert
that order with a margin. They print the errors and orders they measure (add `-- --nocapture`). For example:

```sh
cargo test --release -p roemer-core --test convergence_formulations --test convergence_boson_star --test convergence_refinement
cargo test --release -p roemer-core --test convergence_fluid_wave --test convergence_michel --test convergence_tabulated_eos
cargo test --release -p roemer-core --lib m1::convergence_tests
cargo test --release -p roemer-core --test convergence_puncture -- --ignored   # single black hole, hours on 4 threads
```

The chapters name the tests of their module (`gh::`, `sgb::`, `cce::`, `cosmology::` and so on).

When a graphics card is in the machine, `cargo test` also runs the GPU tests on it. To keep the card out of a
test run (for example while it runs a simulation), hide it: `CUDA_VISIBLE_DEVICES= cargo test --release`
(`HIP_VISIBLE_DEVICES=` for AMD). The tests that need a card then say so and pass.

## The GPU tests

Every GPU path has a processor twin, and its tests require the GPU's results to be computationally equivalent
(identical to the last bit) to the processor's: every value is compared, and the count of differing values must
be zero. Two tests of the linearised system are the exception: on a real card they allow a small difference in one step, which uses the maths library's `pow`. On a machine with a card:

```sh
NR_REQUIRE_GPU=1 cargo test --release -p roemer-gpu --lib -- --include-ignored --test-threads 1
NR_REQUIRE_GPU=1 cargo test --release -p roemer-gpu --test run_files_on_both_devices -- --test-threads 1
```

`NR_REQUIRE_GPU` makes a missing device an error instead of a quiet skip, so a run on a GPU machine cannot pass by
skipping. `--test-threads 1` keeps the tests from competing for the card's memory. The second command runs whole run files on both
devices, stopped on one and resumed on the other. For an AMD card, build with
`--features hip`: `gpu/test_on_amd.sh` installs what is missing and runs the suite; `gpu/amd/test_day.sh` runs it test by test and goes on where
it was stopped. AMD's compiler alone checks all kernels without a card
(`cargo test -p roemer-gpu --features hip kernel_programs`; `gpu/amd/README.md` says how to get it without installing it).

Without a card, the feature `emulate` runs the GPU code on the processor, with the kernels compiled as C++ by the
system's `g++` (see [Checking kernels without a card](gpu.md#checking-kernels-without-a-card)):

```sh
cargo test --release -p roemer-gpu --features emulate
```

<a id="the-golden-runs"></a>

## The regression tests

The regression tests are a set of short runs of every system (observers, refinement, horizons, excision, tracers,
branching, failure snapshots, checkpoints), each reduced to a digest of its output. The processor must give the
recorded digests; on the GPU every case must give the processor's digests, and every checkpoint written on the
processor must resume on the GPU to the straight run's digest. A change that moves any bit of these runs shows at
once. Comparisons with papers are not among them. In the code these tests are called "golden", as in the commands here.

```sh
cargo test --release -p roemer-core --test golden_runs                    # on the processor
NR_REQUIRE_GPU=1 cargo test --release -p roemer-gpu --test golden_gpu -- --test-threads 1   # on a card
cargo test --release -p roemer-gpu --features emulate --test golden_gpu                   # without a card
```

After an intended change of results, record new digests with `ROEMER_GOLDEN_RECORD=1` (on the processor test),
check them, and commit them with the change that explains them. The digests are described in
`solver/tests/golden/mod.rs`.

## What users depend on

Three guards look after what must go on working in later versions, and a list, `tools/stable-interface`, is compared with the interface at every test:

- **Checkpoints of earlier versions.** `solver/tests/fixtures/checkpoints` holds a small checkpoint of every kind of run, and a test continues each of them.
  Where a run's steps use no function of the system's mathematics library, the state at the end must have the recorded bits. For the others the last rows are compared within 10⁻⁹,
  because such a function may differ in the last bit on another computer.
- **An extension outside the workspace.** `tools/guards/extension` uses everything that the chapter on [extensions](extensions.md) promises. It must compile and run.
- **The oldest Rust.** Everything must compile with the version that `Cargo.toml` names.

```sh
cargo test --release -p roemer-core --test old_checkpoints
tools/guards/extension.sh
tools/guards/oldest-rust.sh       # installs that compiler with rustup if it is missing
```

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
whole run. It is not one of the regression tests above: its saved quantities are held within a tolerance, not to the last bit, and 18 of the 48 are compared with a paper's or a catalogue's number. Most cases are reproductions of papers, at coarse resolution; all of them take about 5 hours on an RTX 4090:

| case | run file | quantities |
|---|---|---|
| `r1` | `verification/orbiting-binary/runs/binary_r1_cce_long.toml` (orbiting binary with two worldtubes, about 2 hours) | final χ, M_H and J_akv of the common horizon (mean over t ≥ 220), time of the peak of \|Ψ₄ (2,2)\| at r = 40, E_rad and J_z,rad extrapolated to infinity (as `roemer waves --mass 1.01 --order 1`), time the common horizon is first found; from `roemer cce` at r = 30 and 50: the (2,2) news against SXS:BBH_ExtCCE:0001 (mismatch at most 0.01) and the growth of h₂₀ over the reference's (0.8 to 1.2) (that comparison is [in progress](null-infinity.md#verification), so here they only show that the numbers have not moved), and our own peak of the news and growth of h₂₀ |
| `star` | `verification/unstable-star-collapse/runs/collapse_vm001_h025_box12.toml` (collapsing neutron star, about 15 minutes) | horizon formation time, horizon mass and rest mass outside at t = 61, central density at t = 20, 40, 50, the time the run stops (inside the black hole, expected) |
| `headon` | `benchmarks/runs/black_holes/head_on_gpu.toml` (head-on collision, 30 to 40 minutes) | time the common horizon is first found, final irreducible mass, radiated energy at r = 10 |
| `sgb` | `benchmarks/runs/sgb/er2021_fig2_a0_h010.toml` (scalar–Gauss–Bonnet hair on a black hole, about 12 minutes) | the scalar on the horizon at t = 100M against East & Ripley 2021 (within 2 %), its peak and its final value, the hole's mass, the end time |
| `sigw` | `verification/scalar-induced-gw/runs/sigw_n256_a1e-3_seed2.toml` (scalar-induced gravitational waves, about an hour) | the spectrum's peak against Ning et al. 2026 (within 7.5 %; the comparison itself is made at larger amplitudes, [Cosmology](cosmology.md#verification), so here it only shows that the number has not moved) and its shell, the spectrum in two shells, the final scale factor |
| `headon_ringing` | `benchmarks/runs/black_holes/head_on_waves_far.toml` (head-on collision to t = 100, about 15 minutes) | frequency and damping of the ringing at r = 20, 25 and 30 against the slowest mode of a hole without spin (within 2 % and 7 %) |
| `headon_12m` | `verification/soft-checks/head-on-third/runs/equal_coarse.toml` (head-on collision from 12.74M apart, about 40 minutes) | the radiated energy against Sperhake et al. 2011 (within 3 %) and the final hole's mass (within 0.003) |
| `hole_shape` | `verification/new-checks-0.16b/runs/trumpet_low.toml` (a single hole that settles, about 6 minutes) | areal radius of the throat, and lapse and K on the horizon, against Hannam et al. 2008 (within 1 %, 0.2 % and 1 %) |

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
the paper's number and its criterion; recording never overwrites them. With
`NR_REGRESSION_OUTPUTS=dir1:dir2` the test measures existing outputs (`<run file name>.h5`) instead of running.
The quantities are computed with the code of the tools (`roemer_core::analysis::waveforms::analyse` is `roemer waves`).

The results of all these suites for a release (counts, times, hardware, and this test's quantities) are in its test record,
`benchmarks/release_records/<version>.json`.

<a id="known-limitations-of-release-011"></a>

## Known limitations

What you need to know before you run: what does not work, and what is experimental. How each area of physics
fared against its papers is on the [Verification](https://numericalsolution.com/verification.html)
pages.

- **The gravitational-wave memory is compared with a published waveform on one binary only, and passes at one worldtube
  (r = 30):** the series `memory`, the
  balance-law report and `roemer cce memory`. Noise of the Cauchy evolution in the recorded modes with l ≥ 4 enters it (at
  r = 50 it misses its criterion narrowly), and its absolute value is not given ([Waveforms at null infinity](null-infinity.md#which-modes-to-trust)).
- **CCE does not fix the BMS frame**, so the strain's late constant level is not determined. Below the default
  `l_max` (24) the even-l, m = 0 modes drift. A worldtube sphere that crosses the edge of a refinement box leaves a
  slow drift with the boxes' symmetry, and on strongly non-round worldtubes the modes at the filter's edge still grow,
  late in the run.
- **A star in equilibrium drifts.** Coupled to Einstein's equations at spacing 0.375, the central density of the star with ρ_c = 1.28 × 10⁻³ changes by up to 4.3 % in
  4.9 ms, falling steadily, where 3 % is allowed by its criterion. Give the star a wide box: with the outer boundary at 1.5 stellar radii the density also oscillates, by up to 9.5 %.
  Two causes are shown. First, the outer boundary condition does not hold the lapse's value at infinity, and the star slowly pushes it up. That is mostly a change of the unit of time, not of the star, and a larger box lessens it: compare
  the areal radius, or divide the lapse by its value at the edge. Second, the default reconstruction of the fluid (MC) makes an entropy error inside the star, which swells by 2.8 % in 4.4 ms while its central density falls.
  At t = 900 (4.4 ms) the density has fallen by 3.28 % with the software as it is, by 2.53 % with another boundary condition, and by 0.49 % with both corrected in a trial; 15 % of the fall is left, and at most 20 % was allowed.
  At t = 400 the same rule was missed for the density: 34 % of its fall was removed. No repair is in the software. A finer spacing lowers the entropy error. WENO-Z does not swell the star, but at spacing 0.5 it
  loses 1 % of the rest mass in 4.4 ms ([all numbers](https://github.com/ncnielsen/roemer/blob/c0782fd4/verification/soft-checks/star_drift/README.md)).
- <a id="star-near-the-edge"></a>**A star at rest drifts when the outer edge is close.** With the edge at 2.6 times the star's radius the central density changed, on average over t = 25 to 50, by −1.95 % at a spacing of 0.75 and −0.85 % at 0.5 with the default
  `[boundary] kind = "interior_rate"`, and by +0.41 and +0.63 % with `"sommerfeld"`. The change begins when a signal from the edge reaches the star; a farther edge delays it. No warning is given. Keep the edge well away from the star, and compare two sizes of the box
  ([The outer edge](run-files.md)). The numbers were measured with a development version whose fluid is coupled to the spacetime more accurately; how large the effect is without that has not been measured by itself.
- **An unstable star that expands (migrates) bounces too weakly:** on refined grids at spacing 0.2 the times between its density maxima agree with the published ones, but the maxima are 15 to 26 % too low, and they
  still rise as the grid is refined. The collapse to a black hole meets its criteria.
- <a id="rest-mass-at-the-floor"></a>**A star loses rest mass where thin matter is reset to the atmosphere:** at rest, 0.01 % by t = 100 with `rho_atm = 1e-10` (0.1 % with WENO-Z), and 1.5 to 6.4 % with `rho_atm = 1e-8`; the unstable star above lost 7.7 % by t = 900. `roemer check` warns of an atmosphere as dense as `1e-8` is for this star; of the smaller losses no warning is given. The chapter on fluids explains [how to see and avoid it](fluids.md#rest-mass-at-the-floor).
- <a id="neutrino-blocking"></a>**Neutrino rates in very dense matter are partly too large.** Where protons and neutrons are degenerate, both slow the reactions with electrons and positrons (Ruffert et al. 1996, A13 and A14); by default the software counts one of the two. `[neutrinos] nucleon_blocking = "both"` counts [both](neutrinos.md#both-nucleons-in-degenerate-matter).
  For Y_e < ½ the emission of electron neutrinos and the absorption of electron antineutrinos come out too large, for Y_e > ½ the reverse. Estimated with the SFHo table and two simplified remnants of a merger, for the leakage: the total energy lost is off by 2 to 4 %,
  electron neutrinos by 1 to 7 %, electron antineutrinos by 1 to 8 % (too low), and the net loss of lepton number, which changes Y_e, by up to 28 %. No run has been compared, and the effect on a merger with M1, which uses the same rates, is not known. No warning is given.
- <a id="leakage-spacing"></a>**The leakage's luminosities need cells far smaller than a star's grid usually has.** The light of a hot neutron star (1.5 M_sun, 10 MeV, LS220) comes from a layer about 0.15 M_sun thick: cells of 0.6 M_sun give 13 to 20 % of the limit for zero spacing, 0.15 give 59 to 64 %, and only 0.04 comes within 10 %. The optical depth follows the six directions of the grid, so even at that limit the star shines 11 to 18 % less than with depths along the radius. `roemer check` warns of a finest spacing of 0.15 M_sun or more ([the leakage](neutrinos.md), `verification/neutrino-leakage-convergence/`).
- **Binary neutron stars: the merger time and frequency miss their criteria.** The benchmark binary merges at 7.92 ms (published limit: 7.80) with a frequency of 1309 Hz at the coarsest
  resolution (published: 1340), and the times at three resolutions (8.01, 8.08, 7.92 ms) do not converge. The cause is not known.
- **Head-on collisions of black holes: do not read the energy near the hole.** From rest at a separation of 12.74M two equal holes radiate 1.009 of the published energy, and holes of mass ratio 1/2 0.994 (Sperhake et al. 2011; 3 % allowed), with a line through the spheres from r = 40 to 60M.
  From r = 25 to 45M the same runs give 1.044 and 1.028. A parabola through all spheres gives 2.5 % less than the line.
- **`roemer waves`, the polynomial from spheres at r ≤ 50M:** expect an error of about 5 % in the radiated energy and 10 % in the angular momentum extrapolated to infinity.
  With about 13 samples per period the default, order 2, also spoils the waveform: use `--order 1` or the formula ([Waveforms](run-files.md)). The
  published formula for one sphere, which it prints beside it, is within 0.5 % on a wave with a known answer that has an equal-mass binary's modes. With strong modes l = 3 and 4 at low frequency its error is up to
  3 % at r = 30M and 0.6 % at 50M. On a coarse outer grid the grid's own damping of the waves remains.
  For precise waveforms use the characteristic extraction ([Waveforms at null infinity](null-infinity.md)).
- **Superradiance is compared with a paper at one configuration only** (spin 0.99M, Mμ = 0.4): passed, narrowly and at
  one grid spacing. The
  finest box must hold the ergoregion; the programs refuse other layouts. It runs from a program, not from a run file ([Proca stars](proca-stars.md)).
- **Hyperboloidal slices are experimental:** the spherically symmetric wave equation in flat spacetime, on the
  processor, without a run file, not coupled to Einstein's equations ([Hyperboloidal slices](hyperboloidal.md)).
- **Black-hole excision works for holes at rest only.** A moving excised hole becomes non-finite on fine grids;
  `roemer run` and `roemer check` warn about a hole with a velocity. Binary black holes cannot be excised: use
  punctures for them ([The generalized harmonic formulation](generalized-harmonic.md)).
- **Spinning holes with excision are tested only up to a = 0.7M**: in the generalized harmonic formulation to 300M, and at a = 0.37M to
  1000M, where the constraint keeps growing for a cause not yet known; in scalar–Gauss–Bonnet gravity to 100M.
  Higher spins and longer runs are untested.
- **Scalar–Gauss–Bonnet gravity needs a weak coupling and one hole at rest.** A run stops where the equations have
  no solution ([Scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md)).
- **Cosmology has no refined grids, no dust and no branching from a checkpoint** (nor continuing a completed run). The FLRW exterior is
  experimental, on the processor only, and not yet shown to isolate anything ([Cosmology](cosmology.md)).
- **A fast, compact star crossing a box's edge can stop the run**, also with the last step of the `mc`
  prolongation's fall-back. The log counts the cells that fall back ([Fluids](fluids.md), "Interventions"). Two cases have no test:
  the parent's value kept with a table, and with a magnetic field. If a run ends with "con2prim did not converge"
  at a box's edge, try `[fluid] prolongation = "minmod"` ([Fluids](fluids.md)).
- <a id="several-cards"></a>**One run on several cards is tested on few real computers.** In one computer: up to four NVIDIA A100 cards, with black holes, stars of fluid, boson stars, Proca stars (two cards) and cosmological runs; no value differs from one card's. These runs were made with version 0.15.0; a development version of 0.17 ran a binary's boxes, one large grid and a universe with radiation for four steps each on two and four RTX 4090 cards, with no value different. Light on several cards is tested in
  emulation only. In two computers: an RTX 4090 in one and an RX 9070 XT in the other, with black holes, two neutron stars, a magnetised star with a table and neutrinos, and a universe, last with version 0.18.0: no value of the fields differs from one card's. A second computer also takes part in runs with boson stars, Proca stars, light and matter of your own, which are tested in emulation only
  ([Several cards and two computers](gpu.md#several-cards-and-two-computers)).
- <a id="amd-cards"></a>**AMD cards: the full tests have run on one card, a Radeon RX 9070 XT** (gfx1201, HIP 7.1.52801-9999, December 2026), with version 0.16: all 410 GPU tests passed, one of them
  after a correction of the test itself. They compare every value with the processor's; 0 differ. With version 0.17.0, 258 of the 432 GPU tests have run there and all of them passed; the other 174 have not run yet with this version. The release integration test has run on the RTX 4090 only. An Instinct MI350X passed all 30 basic tests of 0.17.1, and an Instinct MI300X those of an earlier version. Other AMD cards are not tested. Run
  the tests on your card first ([`gpu/amd`](https://github.com/ncnielsen/roemer/tree/main/gpu/amd)).
- **The Python module cannot check or run generalized harmonic and scalar–Gauss–Bonnet files, and has no CCE.**
  Use the program `roemer`; `nr.load` reads its output.
- <a id="cells-per-mass"></a>**A black hole that is resolved too coarsely can start to move by itself.** `roemer check`, and the log of a run at its start, warn of fewer than 10 cells per mass and of a dissipation above 0.1. In our tests with the default dissipation (0.1), one spinning hole at rest with 12 cells of the finest
  spacing per mass parameter drifts by 0.0006 to t = 100; three with 10 cells by 0.009, 0.012 and 0.016, the last still slowly speeding up; with 8 cells one drifts by 0.18; with 5.7 or fewer they run away. **Use at least 10 cells per mass, better 12, and more for long runs** (mass ÷ finest spacing; for a binary,
  each hole's own mass), and look at the track of a hole that should be at rest ([observer](run-files.md) `track`). Ten is not a border below which everything moves and above which nothing does; this rests on a few holes and one grid, and nothing is known beyond t = 100. **The cure is more cells, not less dissipation:** a hole with 4 cells starts to move also
  without any dissipation, dissipation only starts it earlier. More of it makes things worse (6.4 cells with 0.5: 14 length units by t = 150; 10 cells with 0.5: 0.22 by t = 100), so stay at 0.1 with a black hole. The option `dissipation_weight = "sqrt_chi"` weakens what the dissipation does inside the hole; with 4 cells the hole still starts
  ([Resolution of a black hole](black-holes.md#resolution-of-a-black-hole)). The cause is open. The head-on collisions run so far have 8 cells per mass (one 6.4)
  and no spin: in the short one (separation 2) the pair's centre stays within 3 × 10⁻⁵ to t = 20, but a hole of this resolution drifts in the test above.
- <a id="off-centre-hole"></a>**A hole off the grid's centre moves towards the centre.** Seen with a hole at rest at z = 1 in a grid that ends at 12, from about t = 12 on: by 0.02 at t = 30 and 0.064 at t = 40, alike with 4, 8 and 10 cells per mass, with and
  without spin. The outer boundary causes it: with the boundary at 24 the same hole has moved 0.0005 instead of 0.019 at t = 30, and starts only when light has come back from there. A farther boundary delays it and does not remove it. The drift is proportional to the distance from the centre: 6 % of it by t = 40, also for a hole only 0.11 off the centre. Put a single hole at the middle of the grid, or the boundary farther away than light travels during the run. `roemer check` warns of a hole at rest that is farther from the middle than 0.8 of its mass, if light reaches the boundary during the run.
- <a id="ccz4-spin"></a>**With `formulation = "ccz4"` and `kappa3 = 1`, its default, a spinning black hole shrinks and disappears. Set `[evolution.damping] kappa3 = 0.5`, or use Z4c.** Our test is a hole of spin 0.84 at rest, finest spacing 0.024M,
  `kappa1 = 0.02`. With `kappa3 = 1` it had lost 3.4 % of its irreducible mass at t = 101M and a third at t = 200M, and at t = 270M no horizon was found any more. With `kappa3 = 0.5` it had lost at most 0.02 % at t = 101M, and mass and spin agreed with those of the
  Einstein Toolkit's CCZ4 to 0.04 % ([the test](https://github.com/ncnielsen/roemer/blob/main/verification/fuka-hole/PLAN.md)). The Toolkit loses the hole too with `kappa3 = 1`, but more slowly: 1.1 % at t = 101M, and we do not know why ours is faster. `divide_by_lapse` slows the loss and does not stop it.
  The value 0.5 has been tested on this one hole, on two grids to t = 101M and on the coarser one to t = 399M, where it had lost at most 0.07 % and its spin was at most 0.5 % too large. `roemer check` warns of `kappa3 = 1` with a black hole, and the log warns once when `M_irr` of the observer `horizon` has fallen by more than 1 % ([the attribute `<series>_shrinks`](outputs.md)).
- <a id="psi4-finite-radius"></a>**Ψ₄ on a sphere at finite radius is not its value at infinity.** In every code whose tetrad belongs to the grid's observers it is larger by 1/(1 − 2M/R), with R the areal radius: 7 % at r = 30M,
  4 % at 50M, 2 % at 100M; the near zone changes it further. `roemer waves` prints the values at infinity ([Waveforms](run-files.md)); [`roemer cce`](null-infinity.md) computes them.
  **An output without the attribute `psi4_vectors` has a further error:** its angular vectors have unit length in flat space, not in the grid's metric, which makes Ψ₄ and strain at one radius too large by (1 + M/2r)⁴ (again 7, 4 and 2 %) and energies by the
  square of that. `roemer waves` and `nr.waves` divide the factor out and say so. When you read the `waves` series yourself, divide it by (1 + M/2r)⁴, and the `psi4` observer's
  E_rad by the square. A run resumed from a checkpoint of that kind has the attribute `orthonormal from t = …`: rows before that time need the division, rows from it on do not, and E_rad of the `psi4` observer contains both.
  **The division is approximate:** (1 + M/2r)⁴ holds in isotropic coordinates. In an evolved equal-mass binary (M = 1.01) the angular metric at r = 30 was 1.055 to 1.066, where the formula has 1.069, and at r = 50 1.038 against 1.041. So a corrected Ψ₄ is too small by
  0.3 to 1.3 % at r = 30 and 0.3 % at r = 50, and an energy made from it by twice as much. `roemer waves` also takes the areal radius from the formula for one hole at rest, r (1 + M/2r)², for old and new outputs: 0.1 to 0.7 % too large at r = 30, 0.15 % at r = 50. In its energies
  from one sphere of an old output this takes back half of the error; a new output has only the areal radius's. A polynomial to infinity errs the other way and by more: from r = 30, 40 and 50 at order 1 the corrected old output of that binary gave 2.3 % more energy and 1.9 % more angular momentum than a new run.
  **A new output has an error of about 1 % too:** in the same binary and from the same spheres the formula's areal radius makes the extrapolated energy 1.2 % and the angular momentum 1.0 % smaller than the measured one does.
  For accurate waves run again, or use `roemer cce`.
- <a id="magnetic-outer-boundary"></a>**The outer boundary makes a spurious magnetic field in magnetised runs.** This is a fault of `[fluid.magnetic] outer_boundary = "extrapolate"`, the default, and of `"fixed"`; `"gradient"` does not have it, but missed four of its criteria in a neutron-star binary, so [it is not the default](magnetic-fields.md#keep-the-outer-boundary-far-away). **The run gives no message about it.** Runs that go on long enough for light
  to travel from the star to the outer boundary are affected, above all when matter is near it: with the default, `"extrapolate"`, the field there can grow until the run stops. Keep the matter
  and its field well inside the box, and [look at the field at the edge](magnetic-fields.md#keep-the-outer-boundary-far-away). In the magnetised neutron-star binary of this repository (boundary at 1024 solar masses, to t = 9800) the field near the outer boundary held at most about 10⁻⁷ of the magnetic energy, estimated from two planes; a longer run, or one
  with more matter at the boundary, has not been examined.
- **A magnetised star at rest loses magnetic energy**, 24.2 % at 369 m and 21.5 % at 221 m in 2.5 ms, and fails its check, which asks for a loss that shrinks on a finer grid. The scheme's own part of the loss does
  shrink; the rest is likely work that the field does on the star ([Magnetic fields](magnetic-fields.md#does-a-star-at-rest-keep-its-field)).
- **A second magnetised star, of 1.755 solar masses, fails a blind check.** The scheme's own loss shrinks at order 3.17, where 1.5 is asked. But at spacing 0.25 a magnetic field grows in the outermost cells of the grid, 1.17 stellar radii from the centre,
  to 1.5 % of the star's magnetic energy at t = 560; 0.01 % is allowed. At spacing 0.20 it is 0.006 % and still grows. This is [the fault of the outer boundary](#magnetic-outer-boundary): on a graphics card the same star at spacing 0.25 kept at most 1.4 × 10⁻¹⁶ of the magnetic energy outside with `"gradient"`, and 0.59 with the default. The star of 1.35 solar masses shows the same growth later, 6 × 10⁻⁷ at t = 560.
- **Short waves are trapped in refined boxes.** A box carries waves that are too short for its coarser neighbour, and they cannot leave it. They show at high l in the extracted waves
  ([Which modes to trust](null-infinity.md#which-modes-to-trust)). On flat space they can grow slowly by themselves; that they do so on a binary is likely, not shown.
- <a id="known-limitations-of-release-010"></a>**Do not rely on the magnetic energy or the merger time of a
  magnetised merger.** The magnetic-field module passes its tests against exact solutions, but its comparison with
  a published magnetised merger (Wen et al. 2026) failed on exactly these two quantities. The late
  merger is mostly the coarse grid: at a finest spacing of 295 m instead of 369 m the time is within its criterion, but the number of
  orbits still misses, narrowly
  ([Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html)).
- **Collisions of boson stars: the published test has not been made.** With `[grid.chains]` the boxes follow each boson star (its
  centroid of |φ|²). A head-on collision at half the resolution of the published run merges, forms a horizon
  and runs to its end with `[evolution] dissipation = 0.5`: the horizon's mass is 0.98 of the total (published: 0.99) and the radiated energy 5
  to 10 % below the published value, depending on the radius; the readings at r = 60 and 120 are too small, because their spheres lay 4 cells inside a box's face, where Ψ₄ is not complete (they need [6 cells](run-files.md)), and only the one at 90 (5 % below) is free of this. That is one coarse run, not a validation. With the default dissipation (0.1) the same run stops: a grid-scale mode of the
  scalar field grows inside the horizon. Use 0.5 for a boson-star run that forms a black hole; it costs a star at rest 0.05 % of its boson number in
  120 time units. Watch where the hole goes: with 0.5 a black hole at rest with 6.4 cells per mass drifted 14 length units by t = 150 ([too coarsely resolved holes drift](#cells-per-mass)).
  The energies of the stored runs are read at finite radius [with the older angular vectors](#psi4-finite-radius). The published resolution needs
  about 150 GB of memory, because the boxes of two merged stars become one cube that covers both ([Boson stars](boson-stars.md)).
