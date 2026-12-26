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

## The crates

The software is four crates. Most programs need only the core, or `roemer`, which re-exports it:

| Crate | What it is | Main entry points | API |
|---|---|---|---|
| `numerical-relativity` | the core: every system, the mesh, initial data, measurements, run files, the CPU code | `prelude`, `run::simulation::Simulation`, `run::runfile::parse` and `run::runner::run`, `Error` | [docs.rs](https://docs.rs/numerical-relativity) |
| `numerical-relativity-gpu` | the NVIDIA (CUDA) and AMD (HIP, `--features hip`) backends, computationally equivalent (identical to the last bit) to the processor's results | `GpuBackend` and `gpu_options()` for run files, `evolvers` for a `Simulation`, `GpuMatter` for your own matter, `gpu_available()` | [docs.rs](https://docs.rs/numerical-relativity-gpu) |
| `numerical-relativity-cluster` | `roemer cluster`: independent runs on several machines over SSH | `main_with` | [docs.rs](https://docs.rs/numerical-relativity-cluster) |
| `roemer` | the program `roemer`; as a library it re-exports the core unchanged (`roemer::run` is `numerical_relativity::run`) | `cli::main_with`, `cli::builtin_extensions` | [docs.rs](https://docs.rs/roemer) |

The program's commands (`roemer --help` shows their options, as does the documentation of `roemer::cli`):

| Command | What it does |
|---|---|
| `roemer run FILE...` | run each run file; resumable (finished runs are skipped, interrupted ones continue from their checkpoint); `--from CHECKPOINT` branches from another run |
| `roemer check [--data] FILE...` | read each file and report the grid, the boxes and the memory, without running it; it says where the run ends when `t_end` is not a whole number of steps |
| `roemer testbed TEST` | a standard "Apples with Apples" testbed |
| `roemer waves FILE.h5 --mass M` | the Ψ₄ modes of a `waves` observer: radiated energy and angular momentum through each sphere, at infinity from each sphere and by extrapolation, the strain |
| `roemer cce RUN.h5` | Cauchy-characteristic extraction: the strain, news and Ψ₄ at null infinity from a `cce_worldtube` record |
| `roemer cce memory CCE.h5` | the displacement memory and the balance-law report of a `roemer cce` output |
| `roemer fuka-points FILE.toml`, `roemer lorene-points FILE.toml` | the grid points at which FUKA's or LORENE's exporter evaluates a data set (a binary of neutron stars, or one black hole from FUKA) |
| `roemer convert FILE...` | write a format-3 run file for each file an extension converts |
| `roemer upgrade FILE...` | rewrite format-2 run files in format 3, comments kept |
| `roemer extensions` | list the extensions built in and the run-file pieces they add |
| `roemer --version` | the version and the git commit it was built from |
| `roemer cluster COMMAND` | runs on several machines ([Running on several machines](cluster.md)) |

From Python, the same compiled code runs run files and reads their results: see [Python](python.md).

## Where things are

The core crate is grouped into a few modules. The short paths on this page (`z4c::Z4cParams`,
`eos::Eos`, `runfile::parse`) are relative to their group. Parts marked *experimental* run but are not yet
compared with published results. For the other parts the [Verification](https://numericalsolution.com/verification.html)
pages show which comparisons passed and which failed:

| Module | What is in it |
|---|---|
| `prelude` | the common types in one import |
| `error` | the crate's `Error` and `Result` (also at the crate's root) |
| `run` | `runfile`, `runner` (`run`, `run_with`, `RunOptions`, `validate`, `check_layout`), `registry` and `extension`, `output`, `simulation`; at its root the observers of run files (`Observer`, `ObserveCx`) and what they see (`SystemView`) |
| `spacetime` | `z4c` (variables, formulation, gauge), `z4c_grid` (the grid), `matter` (the `Matter` trait), `hyperboloidal` (hyperboloidal slices, *experimental*) |
| `mesh` | `refinement_tree` (boxes, moving boxes, adaptive regridding), `refinement` |
| `hydro` | `fluid3d` (stars on one grid), `fluid_tree` (on refined boxes), `fluid_options`, `fluid_scheme`, `eos` |
| `fields` | `maxwell`, `complex_scalar`, `proca` |
| `initial_data` | `punctures`, `two_punctures`, `xcts`, `boson_star` |
| `analysis` | `horizon`, `psi4`, `sphere`, `waveforms` |

### What you can rely on

What [docs.rs](https://docs.rs/numerical-relativity) shows is what programs are meant to build on; the table above lists its modules. Until 1.0 it can still
change between versions, and the changelog marks each such change as breaking. Everything else is internal: the kernels, the run loop, checkpoints, the imports of
LORENE and FUKA (reached through run files), generalized harmonic and scalar–Gauss–Bonnet evolution, cosmology, neutrinos, extraction to null infinity and the testbeds. It
changes without notice, and only the cargo feature `internals` opens it:

```toml
[dependencies]
numerical-relativity = { version = "0.15", features = ["internals"] }
```

The GPU crate and the program `roemer` switch this feature on for themselves. Cargo builds the core once for a whole program, so a program that uses them can reach
internal modules too: go by the documentation, not by what compiles.

The common types come in one import, the prelude:

```rust
use numerical_relativity::prelude::*;

let params = Z4cParams::default().with_gauge(Gauge { lapse: Lapse::Harmonic, shift: Shift::Frozen });
let grid = Z4cGrid::new(17, 0.5, Z4cBoundary::Sommerfeld);
# let _ = (params, grid);
```

## Parameters of the Einstein evolution

`z4c::Z4cParams` holds what the right-hand side needs besides the state: the **formulation** (`Formulation::Z4c`,
the default, `Ccz4`, `Z4cc` or `Bssn`), the constraint **damping** (`Damping { kappa1, kappa2, divide_by_lapse }`, default 0.02,
0 and false; BSSN has none), the **gauge** (`Gauge { lapse, shift }`), the shift weight of the dissipation,
`dissipation_weight` (`DissipationWeight::One`, the default, or `SqrtChi`: its strength times √χ at each point),
`impose_algebraic_constraints` (off by default: det γ̃ = 1 and tr Ã = 0 after every step), and `ricci_gamma` (Z4c only: `RicciGamma::Evolved`, the default, or `FromMetric`, the published form
of one term of the Ricci tensor). The lapse is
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

In a run file these are `[gauge] lapse`, `shift`, `eta`, `[evolution] formulation`, `ricci_gamma` and `[evolution.damping] kappa1`,
`kappa2`, `divide_by_lapse`.

## Fluids

Every fluid is set up from one `fluid_options::FluidOptions`: the **equation of state** (`eos::Eos`: the Γ-law
`eos::GammaLaw`, a piecewise polytrope with a thermal part `eos::Hybrid`, or a table `eos::Tabulated`), the
**atmosphere's density** ρ_atm and its **treatment** (`fluid3d::Atmosphere`: the reset threshold, the failed
recovery's fallbacks and `FailedRecovery`, a radial profile, the pressure floor), and the **scheme** at the faces
(`fluid_scheme::FluidScheme`: reconstruction, Riemann solver, positivity limiter). `FluidOptions::new(eos, rho_atm)`
leaves the rest at the library's defaults (MC, HLLE, a failed recovery reset to the atmosphere, the minmod
prolongation on refined grids; a run file's defaults differ in the last two: `"keep_density"` and `"mc"`), and the
`with_*` methods change one part. The same options set up the point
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
(`eos`, `reconstruction`, `riemann`, `positivity`, `prolongation`) and `[fluid.atmosphere]` (`rho_atm` and the treatment);
`runfile::EvolutionSpec::fluid_options(eos, rho_atm)` gives a run file's.

The constructors `with_scheme` and `with_atmosphere` of the fluids and `fluid::GammaLaw` are deprecated: use `new` with
`FluidOptions`, and `eos::GammaLaw`.

## Evolvers

| Evolver | Crate | System, backend |
|---|---|---|
| `simulation::CpuZ4c` | core | Z4c + the grid's matter, CPU, RK4 or low-storage RK |
| `simulation::CpuLinear` | core | Linear Maxwell + gravity, CPU |
| `evolvers::GpuZ4cEvolver` | gpu | Z4c + matter on the GPU, RK4 or low-storage |
| `evolvers::RamExpansionZ4cEvolver` | gpu | Z4c + matter with RAM expansion (low-storage) |
| `evolvers::GpuLinearEvolver` | gpu | Linear code on the GPU |
| `evolvers::RamExpansionLinearEvolver` | gpu | Linear code with RAM expansion |

Whichever evolver you pick, observers always see the geometry as a `Z4cGrid` view; for the linear code
that is its Z4c image.

## Observers

An observer is how you measure something during a run. To write your own, implement
`simulation::Observer`:

- **`observe`** is called every step with a `View`: the grid, the electromagnetic field,
  t, dt, and whether the full state is current (`sample_step`). It also gets a function
  that returns Ψ₄ on any sphere listed by `spheres()`. The GPU evolvers sample Ψ₄ on the card, those
  with RAM expansion on the processor.
- **`checkpoint_state`** and **`restore`** make your observer resumable.

One is built in: `ConstraintNorms`, the Hamiltonian and momentum constraints.

## Checkpoints

Long runs get interrupted, so it's worth turning checkpoints on. A checkpoint lets a run resume where it
stopped:

```rust
# fn resume(mut sim: numerical_relativity::run::simulation::Simulation, my_config_text: String) -> numerical_relativity::Result<()> {
use numerical_relativity::run::simulation::CheckpointConfig;
// every 15 minutes; a resume under a different configuration is refused
sim.checkpoint(CheckpointConfig::new("run.ckpt", 15.0, my_config_text), &mut |l| println!("{l}"))?;
sim.run(|l| println!("{l}"))?;
// write your results, then:
numerical_relativity::run::simulation::remove_checkpoint(std::path::Path::new("run.ckpt"));
# Ok(())
# }
```

A checkpoint is written atomically, and the previous one is kept as `.prev`. A state that
has blown up (NaN or infinity) is never written. The one thing to get right is the order: remove the
checkpoint only after your results are on disk. Then a kill at any moment loses nothing.

`Simulation` steps through the same run loop as the run-file runners (`numerical_relativity::run`: one
loop for every system, with observers and controllers), and its checkpoints are the same container: a short text
header (your `config` text as the identity, the step reached, the lineage) and named sections (`grid.data`,
`simulation.meta` with your `meta` numbers, one per observer), each with a checksum. A damaged checkpoint falls back
to `.prev`. Checkpoints written by 0.9 resume too; at the first resume such a file is copied to
`<path>.v09`.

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
with a variant for each kind of problem:

| Variant | When |
|---|---|
| `RunFile` | a run file that cannot be read or fails its checks (`runfile::parse`, `runner::validate`, `check_layout`, the registry's checks) |
| `InitialData` | initial data that cannot be set up (building the boxes, the solvers `punctures`, `two_punctures`, `xcts`, boson and Proca stars, LORENE and FUKA data) |
| `Eos` | an equation of state that cannot be built or read (a table, piecewise-polytropic parameters) |
| `Checkpoint` | a checkpoint that cannot be read, resumed, branched from or written |
| `Device` | a GPU that cannot be used (none, the driver, memory, the backend's steppers) |
| `Output`, `Waveform` | an output that cannot be read or written; a `waves` series that cannot be analysed |
| `Numerics` | a run that failed while evolving (a failed recovery, a state that is not finite), with the box `(level, index)` where it failed when known (`offending_box()`) |
| `Extension` | an extension that cannot be registered (a kind registered twice) |
| `Io`, `Config`, `Unsupported`, `Other` | the operating system; a library `Simulation`'s configuration or a layout of boxes that cannot work; a system a backend cannot run; an error made from a text alone |

The enum is `#[non_exhaustive]`: match it with a `_` arm. `Display` gives the message
(`e.to_string()`, also `e.message()`); `e.prefixed("name")` puts `name: ` before it and keeps the kind. `From`
conversions go both ways with `String`, so code that uses `Result<_, String>` can call the functions with `?`
(an `Error` that passes through a `String` loses its kind; a `String` becomes `Error::Other`). The functions of an extension
return the same type, and the kind they name arrives with the caller of the run ([Extending the software](extensions.md#errors-of-an-extension)). `roemer run` prints the
message; the Python package maps each kind to an exception class.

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

`psi4::sample_psi4` gives Ψ₄ on a sphere from `weyl_fields()` and `metric_fields()`; `psi4::Psi4Flux` and `psi4::ffi_flux` give the
radiated energy and angular momentum. The full API is on
[docs.rs](https://docs.rs/numerical-relativity).

## Extensions

If your research needs its own initial data, matter or measurements in ordinary run files, or has grown run files of
its own, you can add it to `roemer` as an extension rather than writing a separate program: see
[Extending the software](extensions.md).
