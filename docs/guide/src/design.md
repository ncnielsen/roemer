# Design

You don't need this chapter to run simulations, but if you want to know how the software is built and why
it's built that way, read on. It covers the mathematics at its core, the numerical methods, how the crates
fit together, and the rules the code is held to.

## Why tensors

The laws of physics do not depend on the coordinates used to describe them, so the mathematics
that expresses them shouldn't either. Tensors have exactly this property: a tensor equation that
holds in one coordinate system holds in all of them. For most problems this is a convenience.
For Einstein's equations it is a necessity, because the geometry itself changes as the
simulation runs, and no single fixed coordinate system can describe it.

The software works with those tensors component by component. The evolution takes the equations in the 3+1 form (Z4c and
its relatives) or in the generalized harmonic form, and its right-hand sides compute the geometry they need at every
point, on the processor and the GPU: the inverse metric, the Christoffel symbols, and the Ricci tensor or its
generalized harmonic counterpart. The equations are tested against exact solutions such as the Schwarzschild black hole.

## Derivatives

Every simulation is built on derivatives. In a simulation, fields are known only at grid points,
not as formulas, so spatial derivatives are approximated from neighbouring values with 4th-order
stencils. Automated convergence tests check their accuracy: halving the grid spacing must reduce
the error by the predicted factor.

## Numerical methods

In brief, these are the methods the evolution is built from:

- **Formulation:** Z4c (conformal variables χ, γ̃_ij, K̂, Ã_ij, Θ, Γ̃ⁱ), with constraint damping
  κ₁. CCZ4, Z4cc and BSSN (in its χ form, with Θ held at zero) are options on the same variables, and
  the [generalized harmonic formulation](generalized-harmonic.md) with excised black holes is a second evolution system. The lapse is 1+log or harmonic; the shift is the Gamma driver, harmonic, or frozen. All have
  advection terms, as the moving-puncture method needs.
- **Space:** uniform Cartesian grids with 4th-order centred differences:
  - upwinded advection;
  - 6th-order Kreiss–Oliger dissipation, optionally weighted by the shift (σ₀ + c_p|βⁱ| along xⁱ);
  - mesh refinement (Berger–Oliger) with nested boxes, boxes that follow the black holes or the stars, or boxes
    rebuilt from an error criterion, on the processor and the GPU.
- **Time:** the method of lines with classical RK4, or the low-storage 5-stage 4th-order scheme
  of Carpenter and Kennedy, which halves the memory.
- **Boundaries:** periodic, or a Sommerfeld radiative condition with the NewRad correction, or without it (`[boundary] kind`, [Run files](run-files.md)).
- **Initial data:** the elliptic equations (Bowen–York punctures, conformally flat matter data) are
  solved with the same 4th-order Laplacian by conjugate gradients preconditioned with one multigrid
  V-cycle of the 2nd-order Laplacian, which works on any grid size; it stops at the same residual as
  plain conjugate gradients, in a few iterations instead of hundreds (`poisson::PoissonMethod`).
- **Matter:** coupled through its stress-energy (the `Matter` trait); built in: Maxwell, a real and a complex
  scalar field, a complex vector (Proca) field and a relativistic fluid.
- **Measurements:**
  - Ψ₄ on spheres (Gauss–Legendre quadrature), radiated energy and angular momentum in the time
    domain and by fixed-frequency integration;
  - ADM and Komar integrals;
  - the Hamiltonian and momentum constraints;
  - apparent horizons, including the common horizon of two black holes.

## Architecture

The software is split into these crates:

```
roemer                         the program (and its library, main_with): run files, testbeds, extensions, `roemer cluster` (many run files across machines)
roemer-gpu                     GPU backend, CUDA and HIP (kernels compiled at run time), RAM expansion
roemer-core                    grids, Z4c, matter, initial data, measurements, Simulation
research/<name>                research projects, each its own crate on top of the software (an Extension if it has its own run files)
verification/<name>            reproductions of published papers (run files, results, tools)
```

Inside, the central idea is that a simulation is an **Evolver** (a system on a backend: CPU or GPU, without or with RAM expansion,
Z4c or the linear code) advanced in time, with **Observers** measuring it and checkpoints that
make it resumable. See [Using the library](library.md).

### Folders and layers

The next two sections are for those who change the code. Every module of `roemer-core` has a place in two orders. Its **folder** says which subject it is about, and so where you find it. Its **layer** says what it may depend on.

| Folder in `solver/src` | What it holds |
|---|---|
| `spacetime` | the formulations of Einstein's equations, the gauge, the grid they are evolved on, the outer boundary; generalized harmonic (`gh`), scalar–Gauss–Bonnet (`sgb`), `cosmology` |
| `hydro` | fluids: equations of state, magnetic fields, neutrinos, tracers |
| `fields` | fields as matter: electromagnetic, complex scalar, Proca |
| `initial_data` | black holes, stars and the solvers for them; data imported from LORENE and FUKA |
| `mesh` | the refinement boxes: where they lie, how they exchange data, the order of a step |
| `analysis` | horizons, waves, fluxes, 3D output |
| `cce` | waves followed out to infinity (Cauchy-characteristic extraction) |
| `run` | run files, the registry, the loop, checkpoints, observers |

A subject usually runs through several layers:

| Folder | `point` | `systems` | `measure` | `run` |
|---|---|---|---|---|
| `spacetime/gh` | the equations | the grid | | whole runs and their run files |
| `spacetime/sgb` | the equations | the grid | the horizon, fields for output | whole runs and their run files |
| `hydro` | the fluid, equations of state | the fluid on the grid | tracers | the table `[neutrinos]` |

A file lies in only one folder, so the folders can show only one of the two orders. They show the subject: whoever changes the generalized harmonic system finds nearly all of it in `spacetime/gh`, and the paths that users of the library write, such as `roemer_core::spacetime`, are named after the physics. The layers are kept by a list and a test instead. They see to it that the equations at a point know nothing of grids, run files or output, so that they can be tested alone.

**To place a new file,** choose the folder by its subject, then the layer by what it needs: the lowest one from which it can reach everything it uses.

### The layers of the core

The modules of `roemer-core` lie in layers, and a module uses only its own layer and those below it:

| Layer, from top to bottom | What belongs there |
|---|---|
| `front` | what only collects the others: `prelude`, `convergence` |
| `run` | run files, registry, start, the loop, checkpoints, observers, and the whole runs of each system |
| `measure` | what is read off a state: horizons, waves, 3D fields, tracers |
| `systems` | grids with fields, matter and fluids on them; initial data |
| `mesh` | boxes, the transfer between them, the order of a step, outer boundaries |
| `point` | physics at one point: equations, rates, equations of state |
| `base` | numbers and files without physics: errors, number types, quadrature, the output file |

`solver/tests/layers/layers.txt` gives the place of every module; a module without a line there has the place of the module around it.

The boxes of `mesh` hold any grid that has the trait `mesh::grid::BoxGrid`, and step it with any `mesh::grid::Equations`; `solver/tests/scalar_wave_tree.rs` does it with a scalar wave. `mesh::refinement_tree::RefinedTree` and
`mesh::refinement::Refined` are those boxes with a spacetime inside, so these two modules lie in the layer `systems`. What only a spacetime needs of its boxes is in `spacetime/z4c_boxes.rs`.

The test `cargo test -p roemer-core --test layers` reads the sources and fails on a use of an upper layer. It names the file, the line and what is allowed. Then

- move the code that needs the upper layer up, or what it needs down. A type can stay in a lower layer while the code that reads it from a run file lies in `run`, as for the boson stars: `initial_data/boson_star.rs` and
  `run/registry/boson_star.rs`. A public name keeps its old path through a `pub use` in the *upper* module;
- or give a new module its line in `layers.txt`, if the module around it lies in another layer.

`solver/tests/layers/exceptions.txt` is the place for uses of an upper layer that are known. It is empty and stays so. Tests may use every layer.

### Built-in pieces with build functions: boson and Proca stars

The pieces of run files are entries of [the registry](extensions.md#pieces-of-run-files-the-registry). Its built-in entries are of two sorts. Most pieces (`flat`, `punctures`, `tov`, …, and the observers
`constraints` to `tracers`) are read by the parser and made by the systems themselves; their entries list keys and
documentation only. The fundamental fields are built-in entries *with* build functions, written exactly as
an extension writes its own: `kind = "boson_star"` and `kind = "proca_star"` are `InitialDataEntry`s whose
`InitialData` (`boson_star::BosonStarSpec`, `proca::star::ProcaStarSpec`) gives the boxes' matter
(`ComplexScalarField`, `ProcaField`), the stars' positions (for `[grid.chains]`), the description and the state at a point (`at`);
`noether` is one `ObserverEntry` that `requires` either kind. They are built in rather than an extension because
their matter lives in the core crates, whose kernels for graphics cards are built in, and because every program, the Python module and `roemer cluster` should read these files without a
list of extensions. Their code is in `solver/src/run/registry/builtin.rs` (`fields`).

FUKA's binary-neutron-star data (`kind = "fuka"`) are the one built-in entry with a build function that is
not vacuum: `fuka::FukaImport` parses the table (with the evolution's equation of state, which the parser copies
from `[fluid]` into it), describes the data set and gives the stars' centres as its `positions`, so that chains of
boxes are laid out about them; the fluid systems (`point_star`, `fluid_tree`) fill the boxes from the data on
LORENE's import path (`runfile::InitialDataSpec::imported`), and the values file is hashed into the checkpoint's
`[inputs]` as LORENE's is.

### A built-in table with state: `[neutrinos]`

The neutrino physics (leakage and the M1 transport, [Neutrinos](neutrinos.md)) is a table on the registry too:
`[neutrinos]` is a built-in `SectionEntry` with a build function
and `neutrinos` a built-in `ObserverEntry` with one (`solver/src/hydro/neutrinos/piece.rs`), and the run loop, the runner
and the run-file reader contain no neutrino code. Its `Physics`:

| Hook | `[neutrinos]` |
|---|---|
| `check` | refuses the table without a tabulated equation of state |
| `memory_doubles_per_point` | the optical depths (leakage) or the radiation (M1) |
| `setup_fluid` | switches the scheme on in the fluid tree after the initial data (the leakage's first sweeps); its note becomes the output's attribute `neutrinos` |
| `save_fluid`, `restore_fluid` | the checkpoint sections `leakage.tau`, or `m1.rad`, `m1.chi`, `m1.boundary` and `m1.counters` |
| `note_fluid` | M1's counters `m1_fallbacks`, `m1_failures` in the output's attributes |
| `fields` | `nu_E`, `nu_flux_factor` for the `fields` observer (M1) |

The operator-split sources act inside the core crates' fluid tree and the GPU's fluid-tree stepper, which is
why the entries are built in: they use the hooks for stars on refinement boxes (`setup_fluid`, `save_fluid`, `restore_fluid`, `note_fluid`), and a source that acts inside a step of the fluid cannot come from an extension.

## Engineering rules

These are the rules the code is held to. They explain a lot of the choices you'll see in it:

- **Language:** Rust and plain 64-bit arithmetic throughout.
- **Hot loops:** no memory allocation per grid point. Flat arrays and per-thread scratch buffers,
  parallelised over all cores with Rayon.
- **The equations of the spacetime and of the built-in fields are written once:** Z4c, CCZ4, Z4cc and BSSN, with them the electromagnetic, scalar and Proca
  fields, and the generalized harmonic system are one text each over a number type. With ordinary numbers
  it gives the rates at a point; with a recording number it writes down its operations, which the processor then carries out for up to 64 neighbouring points
  at a time. The result is the same to the last bit on every processor. The kernels of a graphics card are printed from the same text, for the
  Z4 family with BSSN and for the electromagnetic field; the electromagnetic field with divergence cleaning, the other fields and the generalized harmonic system have functions written by hand there.
- **Every GPU path has a processor twin:** the GPU code must be computationally equivalent (identical to the last bit) to the CPU code, and the tests compare
  them.
- **Test first:** a feature is done when its test passes, including the measured convergence
  order.
- **Precision at small amplitudes:** store deviations from flat space where possible.
- **Research and reproductions never change the software:** changes to the software pass the full test suite and a
  regression check of computational equivalence.
- **Openness:** dual-licensed MIT OR Apache-2.0, developed in the open.

## Excision in one dimension

The [excision of the generalized harmonic system](generalized-harmonic.md#excision) evolves a point only if three evolved points lie on every side of it, not two. This wider layer is part of what keeps it stable with the shift term. In a 1D model (the shifted wave equation with constant shift w, light speed 1, an excised
region at an outflow surface; `cargo run --release -p roemer-core --example excision_1d`), the growth per step
with dissipation 0.1 on 256 points is

| w | no shift term | shift term, two evolved points needed | shift term, three needed (the run files' choice) |
|---|---|---|---|
| −1.05 | 1.10 | 1.02 | 1.0000 |
| −1.5 | 1.43 | 1.19 | 1.0000 |
| −2 | 1.73 | 1.35 | 1.0000 |

Without dissipation the last column still grows slowly.

## Other systems on the generalized harmonic grids

`gh::grid::PointKernel` is the right-hand side at a point (field count, the leading fields with second derivatives,
the dissipated fields); `GhGrid::with_fields`, `GhTree::nested_with`, `fill_with` and `step_kernel_with` evolve any
such kernel with the same stencils, excision, refinement and RK4. Scalar–Gauss–Bonnet keeps the 24 GH fields first
(so the constraint, ADM and horizon measurements apply) and adds its own; its kernel builds the GH terms from
`GhKernel::derivs` and replaces the division by g^tt with its linear solve. On the GPU it has kernels of its own (`sgb.cu`), which use
the stencils, boxes and copies of the GH system's (`gh.cu`).
