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
system's `g++`:

```sh
cargo test --release -p roemer-gpu --features emulate
```

<a id="checking-kernels-without-a-card"></a>The feature is meant for developers of the GPU crate. The kernels are
compiled with `-ffp-contract=off`, so that no multiply and add are fused into one
rounding (what `fmad = false` does for NVRTC), and the rest of the crate is the code that runs on a card.

That checks the kernels' arithmetic and the order of the host's launches against the processor's Rust, for computational equivalence.
It also behaves like a card where the host can get it wrong: copies to and from pinned host memory are
asynchronous (a download lands in host memory only when the stream is synchronized), and buffers handed out by the
pool of RAM expansion are filled with NaN rather than zeros. It doesn't check the device compilers themselves, or races
that only real parallel threads show, so the tests on a card still decide. As a control, `NR_EMULATE_FLAGS="-march=native -ffp-contract=fast"` lets the compiler fuse, and
the tests then fail at the first step.

The tests of [stars on refined grids](neutron-star-collapse.md#refined-stars-on-the-gpu) (`fluid_tree` tests of the GPU crate) compare every value with the processor:

| Test | What it covers |
|---|---|
| GF6 | a static star on three levels, coupled to Z4c and with the spacetime fixed |
| GF7 | a boosted star whose finest box follows it and moves |
| GF8 | a blob crossing a box edge, with and without refluxing (the conserved totals too) |
| GF9 | the excision acting on two levels |
| GF10 | the refined collapse, past the horizon's formation (a long test) |
| GR11 | run files on the GPU, straight and stopped and resumed: a following star, and two stars with chains, both with tracers |
| GF12 | every higher-order scheme (16 combinations) on three levels with the spacetime fixed, one per reconstruction coupled to Z4c, and a boosted star followed with WENO-Z, HLLC and the limiter |
| GF14 | a SLy star (piecewise polytrope with a thermal part) on two levels, coupled to Z4c and with the spacetime fixed |
| GF16 | a NaN in a covered cell (two levels, coupled, WENO-Z, HLLC and the limiter): the same resets, counted the same |
| GR15 | imported LORENE data (a synthetic data set) on two levels from a run file, with tracers, straight and stopped and resumed |
| GF18–GF20, GR24 | the magnetic field: see [Magnetic fields](magnetic-fields.md#on-the-gpu) |
| GR34–GR36 | RAM expansion (see [GPU and RAM expansion](gpu.md#stars-on-refined-boxes)): the frontier physics (table, M1, the field, coupled) on three levels whose chain boxes move and merge, without RAM expansion and with every box on the card, a mixed plan and every box in host memory; the memory estimate against what the card allocates; the frontier combination from a run file with the key, straight and resumed |

On one level, GF11 (in the `fluid` tests) does the same for all 16 combinations with the spacetime fixed, one per
reconstruction coupled to Z4c, and a slab running into the atmosphere where the positivity limiter acts. Without a
card, `cargo test --release -p roemer-gpu --features emulate -- schemes_match` runs both.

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

## Known limitations

<a id="known-limitations-of-release-011"></a><a id="known-limitations-of-release-010"></a><a id="star-near-the-edge"></a><a id="rest-mass-at-the-floor"></a><a id="neutrino-blocking"></a><a id="leakage-spacing"></a><a id="several-cards"></a><a id="amd-cards"></a><a id="cells-per-mass"></a><a id="off-centre-hole"></a><a id="ccz4-spin"></a><a id="psi4-finite-radius"></a><a id="magnetic-outer-boundary"></a>What does not work, what is experimental and what goes wrong without a message is in the chapter [Known limitations](known-limitations.md).
