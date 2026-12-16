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
The quantities are computed with the code of the tools (`numerical_relativity::waveforms::analyse` is `roemer waves`).
