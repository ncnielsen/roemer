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

## Convergence on problems with known answers

The first line of evidence is convergence: on a problem whose answer is known (an exact solution, or a
high-precision reference), the error must fall at the order the scheme promises as the grid is refined. Every
physics module has such a test, and convergence tests of a version's new modules are part of its release gate.
These were added in 0.10 (orders are log₂ of the error ratio per halving of the spacing, measured on the laptop,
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
| M1 neutrino transport | `m1::convergence_tests` | homogeneous sphere (Smit et al. 2000), error against the exact transport solution inside the sphere, Δx = 0.2/0.1 | 1.10 | 1 (the source jumps at the surface) |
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

## Before each release: the integration test

Unit tests check the parts; before every release a few real simulations are also run end to end — run file,
initial data, evolution on the GPU, refinement boxes moving and merging, horizon finder, wave extraction,
analysis — and their results are compared with stored reference values. This catches regressions that only
show in a whole run. One case per study, at coarse resolution, about 3 hours on an RTX 4090 in total:

| case | run file | quantities |
|---|---|---|
| `r1` | `studies/orbiting-binary/runs/binary_r1.toml` (orbiting binary, ~2 h) | final χ, M_H and J_akv of the common horizon (mean over t ≥ 220), time of the peak of \|Ψ₄ (2,2)\| at r = 40, E_rad and J_z,rad extrapolated to infinity (as `roemer waves --mass 1.01 --order 1`), time the common horizon is first found |
| `star` | `studies/unstable-star-collapse/runs/collapse_vm001_h025_box12.toml` (collapsing neutron star, ~15 min) | horizon formation time, horizon mass and rest mass outside at t = 61, central density at t = 20, 40, 50, the time the run stops (inside the black hole, expected) |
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
