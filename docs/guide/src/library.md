# Using the library

`roemer` covers a lot, but sometimes you'll want more control: your own initial data, your own
measurements, or a simulation embedded in a larger program. For that, you use the software as a Rust
library. The idea is simple: a simulation is an **evolver** (a system on a backend), advanced in time, with
**observers** measuring it. Here's a complete program that sets one up and runs it:

```rust,no_run
use numerical_relativity::run::simulation::{ConstraintNorms, CpuZ4c, Gauge, Integrator, Simulation};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn main() -> numerical_relativity::Result<()> {
    // 1. The grid and its initial data: here a small lapse perturbation of flat space.
    let mut grid = Z4cGrid::new(65, 0.2, Z4cBoundary::Sommerfeld);
    grid.set_radpower(Some(4.0)); // NewRad outer boundary
    grid.fill_from_adm(|x| {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let alpha = 1.0 + 0.01 * (-r2).exp();
        // γ_ij (xx, xy, xz, yy, yz, zz), K_ij, lapse, shift
        ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], alpha, [0.0; 3])
    });

    // 2. The evolver: Z4c on the CPU, 1+log slicing, Gamma driver, RK4, KO dissipation 0.1.
    let evolver = CpuZ4c::new(grid, Gauge::default(), Integrator::Rk4, 0.1);
    // (Every parameter: CpuZ4c::from_params(grid, Z4cParams::default().with_damping(0.05, 0.0), …); see below.)

    // 3. The simulation: to t = 4 with dt = 0.25 h; measure the constraints inside r = 4.
    let mut sim = Simulation::new(Box::new(evolver), 4.0, 0.25);
    sim.observe(Box::new(ConstraintNorms::new(4.0)));
    sim.run(|line| println!("{line}"))?;
    Ok(())
}
```

## Where things are

Since 0.10 the library is grouped into a few modules. The short paths on this page (`z4c::Z4cParams`,
`eos::Eos`, `runfile::parse`) are relative to their group:

| Module | What is in it |
|---|---|
| `spacetime` | `z4c` (variables, formulation, gauge), `z4c_grid` (the grid), `matter` (the `Matter` trait), `boundary`, `linear`, `testbeds`; since 0.11 `gh` (generalized harmonic, excision), `sgb` (scalar–Gauss–Bonnet), `cosmology` |
| `mesh` | `refinement_tree` (boxes, moving boxes, `adaptive` regridding), `refinement` |
| `hydro` | `fluid3d`, `fluid_cells`, `fluid_tree`, `fluid_options`, `fluid_scheme`, `eos`, `mhd`, `neutrinos`, `m1`, `tracers`, `fluid_budget`, `failure`, `fluid` |
| `fields` | `maxwell`, `complex_scalar`, `proca` |
| `initial_data` | `punctures`, `two_punctures`, `xcts`, `boson_star`, `lorene`, `fuka`, `einstein_maxwell`, `poisson`, `multigrid` |
| `analysis` | `horizon`, `psi4`, `sphere`, `waveforms`, `flux`, `radiation`, `fields_output` |
| `run` | the run loop, `runfile`, `runner`, `registry`, `extension`, `checkpoint`, `output`, `simulation` |

The common types come in one import, the prelude:

```rust
use numerical_relativity::prelude::*;

let params = Z4cParams::default().with_gauge(Gauge { lapse: Lapse::Harmonic, shift: Shift::Frozen });
let grid = Z4cGrid::new(17, 0.5, Z4cBoundary::Sommerfeld);
# let _ = (params, grid);
```

The paths of 0.9 (`numerical_relativity::z4c_grid::Z4cGrid`, `numerical_relativity::runfile::parse`) are gone since
0.11: put the module's group in front. Six names that clashed were renamed in 0.10, and the old ones are gone too: the
refinement criterion is `refinement_tree::RefineCriterion`, the tracers' `UnboundCriterion` and `TracerSample`,
a point of imported LORENE or FUKA data `lorene::ImportedPoint`, a box's move `refinement_tree::BoxMove` (the
gauge's `z4c::Shift` keeps its name), and a free-data function of XCTS `xcts::ScalarFn` (the matter
`matter::ScalarField` keeps its name).

## Parameters of the Einstein evolution

`z4c::Z4cParams` holds what the right-hand side needs besides the state: the **formulation** (`Formulation::Z4c`,
the default, `Ccz4`, `Z4cc` or `Bssn`), the constraint **damping** (`Damping { kappa1, kappa2 }`, default 0.02 and
0; BSSN has none), the **gauge** (`Gauge { lapse, shift }`), and the shift weight of the dissipation. The lapse is
`Lapse::OnePlusLog` (the default), `Harmonic` or `Frozen`; the shift is `Shift::GammaDriver { eta, coefficient }`
(the default: η = 2 and the coefficient ¾, `Shift::gamma_driver(eta)`; `DriverCoefficient::One` gives
∂ₜβⁱ = Γ̃ⁱ − ηβⁱ), `Harmonic` or `Frozen`. The `with_*` methods change one part:

```rust
use numerical_relativity::spacetime::z4c::{Formulation, Gauge, Lapse, Shift, Z4cParams};

let moving_puncture = Z4cParams::default();
let ccz4 = Z4cParams::default().with_formulation(Formulation::Ccz4).with_damping(0.1, 0.0);
let gauge_wave = Z4cParams::default().with_gauge(Gauge { lapse: Lapse::Harmonic, shift: Shift::Frozen });
let slow_driver = Z4cParams::default().with_shift(Shift::gamma_driver(0.5));
# let _ = (moving_puncture, ccz4, gauge_wave, slow_driver);
```

Until 0.9 the gauge was five booleans (`evolve_lapse`, `harmonic`, `evolve_shift`, `harmonic_shift`,
`driver_unit`) beside `kappa1`, `kappa2`, `eta` and `scheme`; `z4c::Scheme` is still there as a deprecated
name of `Formulation`. Run files keep their meaning (format 3: `[gauge] lapse`, `shift`, `eta`; `[evolution] formulation`; `[evolution.damping] kappa1`, `kappa2`).

## Fluids

Every fluid is set up from one `fluid_options::FluidOptions`: the **equation of state** (`eos::Eos`: the Γ-law
`eos::GammaLaw`, a piecewise polytrope with a thermal part `eos::Hybrid`, or a table `eos::Tabulated`), the
**atmosphere's density** ρ_atm and its **treatment** (`fluid3d::Atmosphere`: the reset threshold, the failed
recovery's fallbacks and `FailedRecovery`, a radial profile, the pressure floor), and the **scheme** at the faces
(`fluid_scheme::FluidScheme`: reconstruction, Riemann solver, positivity limiter). `FluidOptions::new(eos, rho_atm)`
leaves the atmosphere and the scheme at their defaults (those of the releases before 0.9: MC, HLLE, a failed
recovery reset to the atmosphere), and the `with_*` methods change one part. The same options set up the point
fluid of one level (`fluid3d::Fluid3d`), the cell fluid of a box (`fluid_cells::CellFluid`) and the refined fluid
(`fluid_tree::FluidTree`, which also takes the spacetime's parameters and whether it stays fixed):

```rust
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::{FailedRecovery, Fluid3d, Tov};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{Reconstruction, Riemann};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

# fn main() -> Result<(), String> {
let tov = Tov::solve(100.0, 2.0, 1.28e-3);
let opts = FluidOptions::new(GammaLaw::new(2.0), 1e-10)
    .with_reconstruction(Reconstruction::WenoZ)
    .with_riemann(Riemann::Hllc)
    .with_failed_recovery(FailedRecovery::KeepDensity);

// one level
let mut grid = Z4cGrid::new(25, 0.8, Z4cBoundary::Sommerfeld);
grid.fill_from_adm(|x| tov.at(x).0);
let mut star = Fluid3d::new(&grid, opts, |x| tov.at(x).1);
star.step(0.2)?;

// two levels, the spacetime evolved with Z4c (dissipation 0.1)
let mut tree = RefinedTree::new(vec![
    vec![(Z4cGrid::new(25, 1.0, Z4cBoundary::Sommerfeld), [0.0; 3])],
    vec![(Z4cGrid::new(25, 0.5, Z4cBoundary::Sommerfeld), [0.0; 3])],
])?;
tree.fill_from_adm(|x| tov.at(x).0);
let refined = FluidTree::new(tree, opts, |x| tov.at(x).1, Z4cParams::default(), 0.1, false)?;
assert_eq!(refined.options(), opts);
# Ok(())
# }
```

The magnetic field, the neutrino leakage and M1 radiation are switched on afterwards (`FluidTree::enable_mhd`,
`enable_leakage`, `enable_m1`): they need the fluid already set up. In a run file the options are `[fluid]`
(`eos`, `reconstruction`, `riemann`, `positivity`) and `[fluid.atmosphere]`, with ρ_atm in `[initial_data]`;
`runfile::EvolutionSpec::fluid_options(eos, rho_atm)` gives a run file's.

Until 0.9 the fluids had constructor ladders (`new`, `with_scheme`, `with_atmosphere`, up to nine positional
arguments) and the Γ-law was `fluid::GammaLaw`; the `with_*` constructors and `fluid::GammaLaw` are still there
as deprecated names.

## Evolvers

| Evolver | Crate | System, backend |
|---|---|---|
| `simulation::CpuZ4c` | core | Z4c + the grid's matter, CPU, RK4 or low-storage RK |
| `simulation::CpuLinear` | core | Linear Maxwell + gravity, CPU |
| `evolvers::GpuZ4cEvolver` | gpu | Z4c + matter on the GPU, RK4 or low-storage |
| `evolvers::OutOfCoreZ4cEvolver` | gpu | Z4c + matter out-of-core (low-storage) |
| `evolvers::GpuLinearEvolver` | gpu | Linear code on the GPU |
| `evolvers::OutOfCoreLinearEvolver` | gpu | Linear code out-of-core |

Whichever evolver you pick, observers always see the geometry as a `Z4cGrid` view; for the linear code
that is its Z4c image.

## Observers

An observer is how you measure something during a run. To write your own, implement
`simulation::Observer`:

- **`observe`** is called every step with a `View`: the grid, the electromagnetic field,
  t, dt, and whether the full state is current (`sample_step`). It also gets a function
  that returns Ψ₄ on any sphere listed by `spheres()`. On the GPU, Ψ₄ is sampled on the card.
- **`checkpoint_state`** and **`restore`** make your observer resumable.

Two are built in:

- `ConstraintNorms`: the Hamiltonian and momentum constraints.

## Checkpoints

Long runs get interrupted, so it's worth turning checkpoints on. A checkpoint lets a run resume where it
stopped:

```rust
# fn resume(mut sim: numerical_relativity::run::simulation::Simulation, my_config_text: String) -> numerical_relativity::Result<()> {
use numerical_relativity::run::simulation::CheckpointConfig;
sim.checkpoint(CheckpointConfig {
    path: "run.ckpt".into(),
    minutes: 15.0,
    config: my_config_text,   // a resume under a different configuration is refused
    meta: vec![],
}, &mut |l| println!("{l}"))?;
sim.run(|l| println!("{l}"))?;
// write your results, then:
numerical_relativity::run::simulation::remove_checkpoint(std::path::Path::new("run.ckpt"));
# Ok(())
# }
```

A checkpoint is written atomically, and the previous one is kept as `.prev`. A state that
has blown up (NaN or infinity) is never written. The one thing to get right is the order: remove the
checkpoint only after your results are on disk. Then a kill at any moment loses nothing.

Since 0.10, `Simulation` steps through the same run loop as the run-file runners (`numerical_relativity::run`: one
loop for every system, with observers and controllers), and its checkpoints are the same container: a short text
header (your `config` text as the identity, the step reached, the lineage) and named sections (`grid.data`,
`simulation.meta` with your `meta` numbers, one per observer), each with a checksum. A damaged checkpoint falls back
to `.prev`. A checkpoint written by 0.9 still resumes; at that first resume it is copied to `<path>.v09`, because 0.9
cannot read the new format.

### Run files from Rust

`numerical_relativity::run::runner::run_with` runs a parsed run file as `roemer run` does. Its options are built from
`RunOptions::default()` with setters (`checkpoint_minutes`, `stop_after_steps`, `branch_from`, `tagger`, `backend`, `registry`);
for `[device] kind = "gpu"` pass a GPU backend, `numerical_relativity_gpu::GpuBackend` (or
`numerical_relativity_gpu::gpu_options()`, which is `RunOptions::default()` with it). The backend is one trait,
`runner::Backend`, that makes the GPU stepper of each system from the processor objects and the run file.

A run file that uses an extension's pieces (its initial data, tables or observers) is read against the program's
registry, `runfile::parse_with(text, &registry)`, and run with `RunOptions::default().registry(registry)`; the
registry also checks and describes the file (`registry.validate(&rf)`, `registry.describe(&rf)`). `runfile::parse`
and the runner's functions without one know the built-in pieces. See
[Extending the software](extensions.md#pieces-of-run-files-the-registry).

## Errors

The public functions return `numerical_relativity::Result<T>`, whose error is one type, `numerical_relativity::Error`,
with a variant for each kind of problem (since 0.10; before, most returned `Result<_, String>`):

| Variant | When |
|---|---|
| `RunFile` | a run file that cannot be read or fails its checks (`runfile::parse`, `runner::validate`, `check_layout`, the registry's checks) |
| `InitialData` | initial data that cannot be set up (`runner::build`, `registry.build`, the solvers `punctures`, `two_punctures`, `xcts`, boson and Proca stars, LORENE and FUKA data) |
| `Eos` | an equation of state that cannot be built or read (a table, piecewise-polytropic parameters) |
| `Checkpoint` | a checkpoint that cannot be read, resumed, branched from or written |
| `Device` | a GPU that cannot be used (none, the driver, memory, the backend's steppers) |
| `Output`, `Waveform` | an output that cannot be read or written; a `waves` series that cannot be analysed |
| `Numerics` | a run that failed while evolving (a failed recovery, a state that is not finite), with the box `(level, index)` where it failed when known (`offending_box()`) |
| `Extension` | an extension that cannot be registered (a kind registered twice) |
| `Io`, `Config`, `Unsupported`, `Other` | the operating system; a library `Simulation`'s configuration; a system a backend cannot run; code that still returns `String` |

The enum is `#[non_exhaustive]`: match it with a `_` arm. `Display` gives the message, the same text as before 0.10
(`e.to_string()`, also `e.message()`); `e.prefixed("name")` puts `name: ` before it and keeps the kind. `From`
conversions go both ways with `String`, so code that still uses `Result<_, String>` can call the functions with `?`
(an `Error` that passes through a `String` loses its kind; a `String` becomes `Error::Other`). `roemer run` prints the
message, and its exit codes are as before; the Python package maps each kind to an exception class.

```rust,no_run
use numerical_relativity::Error;
match numerical_relativity::run::runfile::parse("format = 3\n[grid]\npoints = \"many\"\n") {
    Err(Error::RunFile { message }) => eprintln!("fix the run file: {message}"),
    Err(e) => eprintln!("{e}"),
    Ok(_) => {}
}
```

## Measurements on a grid

When you write an observer, you'll often want these ready-made measurements. They're `Z4cGrid` methods:

| Method | Measures |
|---|---|
| `adm_mass(r, n_theta)` | ADM mass on a sphere |
| `adm_angular_momentum_z(r, n_theta)` | ADM angular momentum |
| `komar_angular_momentum_z(r, n_theta)` | Komar angular momentum |
| `killing_defect_storage(&radii)` | The Killing-defect term S_V of the Komar integral (zero in axisymmetry) |
| `constraints(r)` | Hamiltonian and momentum constraints, and the Komar residual |
| `weyl_fields()` | The Weyl fields E_ij, B_ij |

`psi4::sample_psi4` gives Ψ₄ on a sphere; `psi4::Psi4Flux` and `psi4::ffi_flux` give the
radiated energy and angular momentum. The full API is on
[docs.rs](https://docs.rs/numerical-relativity).

## Extensions

If your study needs its own initial data, matter or measurements in ordinary run files, or has grown run files of
its own, you can add it to `roemer` as an extension rather than writing a separate program: see
[Extending the software](extensions.md).
