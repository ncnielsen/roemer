# Design

You don't need this chapter to run simulations, but if you want to know how the software is built and why
it's built that way, read on. It covers the mathematics at its core, the numerical methods, how the crates
fit together, and the rules the code is held to.

## Why tensors

> "I admire the elegance of your method of calculation. It must be nice to ride through these
> fields upon the horse of true mathematics, while the like of us have to make our way laboriously
> on foot." — Albert Einstein to Tullio Levi-Civita, co-inventor of tensor calculus, Lucerne, 2 August 1917

The laws of physics do not depend on the coordinates used to describe them, so the mathematics
that expresses them shouldn't either. Tensors have exactly this property: a tensor equation that
holds in one coordinate system holds in all of them. For most problems this is a convenience.
For Einstein's equations it is a necessity, because the geometry itself changes as the
simulation runs, and no single fixed coordinate system can describe it.

That's why the software starts from tensors. The crate `numerical-relativity-tensor` provides tensors of
general rank, together with the
operations of differential geometry:
- the metric and its inverse;
- raising and lowering indices, and contraction;
- Christoffel symbols and covariant derivatives;
- the Riemann, Ricci and Einstein tensors.

It is tested against exact solutions such as the Schwarzschild black hole.

## Derivatives

Every simulation is built on derivatives, and the software uses two different tools for them, each where
it belongs.

**Automatic differentiation for formulas.** When a quantity is given by an exact formula, the
tensor crate can differentiate it automatically. Any expression is broken into basic operations
whose derivatives are known exactly, and the chain rule combines them. There is no approximation
error, only floating-point rounding.

This went through one change of approach. The project began with its own automatic adjoint differentiation
library, which recorded
expressions at run time. It now uses [Enzyme](https://enzyme.mit.edu), which differentiates
compiled code inside the LLVM compiler: ordinary Rust functions on plain 64-bit numbers become
differentiable at full compiled speed, with no wrapper types and no run-time bookkeeping.
Enzyme needs nightly Rust, so it is the optional `autodiff` feature; on stable Rust the crate
uses 4th-order finite differences (`jacobian_fd4`).

**Finite differences for grid fields.** In a simulation, fields are known only at grid points,
not as formulas, so spatial derivatives are approximated from neighbouring values with 4th-order
stencils. Automated convergence tests check their accuracy: halving the grid spacing must reduce
the error by the predicted factor.

## Numerical methods

In brief, these are the methods the evolution is built from:

- **Formulation:** Z4c (conformal variables χ, γ̃_ij, K̂, Ã_ij, Θ, Γ̃ⁱ), with constraint damping
  κ₁. CCZ4, Z4cc and BSSN (in its χ form, with Θ held at zero) are options on the same variables. The lapse is 1+log or harmonic; the shift is the Gamma driver, harmonic, or frozen. All have
  advection terms, as the moving-puncture method needs.
- **Space:** uniform Cartesian grids with 4th-order centred differences:
  - upwinded advection;
  - 6th-order Kreiss–Oliger dissipation;
  - fixed mesh refinement as nested boxes (Berger–Oliger), boxes that follow the black holes, on the
    processor and the GPU.
- **Time:** the method of lines with classical RK4, or the low-storage 5-stage 4th-order scheme
  of Carpenter and Kennedy, which halves the memory.
- **Boundaries:** periodic, or a Sommerfeld radiative condition with the NewRad correction.
- **Initial data:** the elliptic equations (Bowen–York punctures, conformally flat matter data) are
  solved with the same 4th-order Laplacian by conjugate gradients preconditioned with one multigrid
  V-cycle of the 2nd-order Laplacian, which works on any grid size; it stops at the same residual as
  plain conjugate gradients, in a few iterations instead of hundreds (`poisson::PoissonMethod`).
- **Matter:** coupled through its stress-energy (the `Matter` trait); built in: Maxwell, a scalar field and a relativistic perfect fluid.
- **Measurements:**
  - Ψ₄ on spheres (Gauss–Legendre quadrature), radiated energy and angular momentum in the time
    domain and by fixed-frequency integration;
  - ADM and Komar integrals;
  - the Hamiltonian and momentum constraints;
  - apparent horizons, including the common horizon of two black holes.

## Architecture

The software is split into these crates:

```
nr-run                         the program (and its library, main_with): run files, testbeds, study plugins
numerical-relativity-gpu       GPU backend, CUDA and HIP (kernels compiled at run time), out-of-core
nr-farm                        runs many run files across machines (a coordinator and workers over SSH)
numerical-relativity           grids, Z4c, matter, initial data, measurements, Simulation
numerical-relativity-tensor    tensor algebra and curvature (independent)
studies/<name>                 studies, each its own crate on top of the software (a StudyPlugin if it has its own run files)
```

Inside, the central idea is that a simulation is an **Evolver** (a system on a backend: CPU or GPU, in-core or out-of-core,
Z4c or the linear code) advanced in time, with **Observers** measuring it and checkpoints that
make it resumable. See [Using the library](library.md).

## Engineering rules

These are the rules the code is held to. They explain a lot of the choices you'll see in it:

- **Language:** Rust and plain 64-bit arithmetic throughout.
- **Hot loops:** no memory allocation per grid point. Flat arrays and per-thread scratch buffers,
  parallelised over all cores with Rayon.
- **Every fast path has a slow twin:** the GPU code must equal the CPU code bit for bit, and the
  readable tensor implementation is kept as a test oracle.
- **Test first:** a feature is done when its test passes, including the measured convergence
  order.
- **Precision at small amplitudes:** store deviations from flat space where possible.
- **Studies never change the software:** changes to the software pass the full test suite and a
  bit-for-bit regression check.
- **Openness:** dual-licensed MIT OR Apache-2.0, developed in the open.
