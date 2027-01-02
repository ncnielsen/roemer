# Neutron stars: a first star

*On the processor and the GPU, computationally equivalent (identical to the last bit), on one level and on refined grids with boxes that
follow the stars. AMD cards: tested on one card ([known limitations](known-limitations.md#amd-cards)).*

Neutron stars are made of matter that moves at relativistic speeds in strong gravity, and the software
models that matter as a relativistic perfect fluid coupled to Einstein's equations. This chapter shows how to set
up a star in a run file, explains the equations and the numerical methods, and says what to check in your own run. Two more chapters
cover [matter, atmosphere and rest mass](neutron-star-matter.md) and [collapse, refined grids and tracers](neutron-star-collapse.md).

## A star in a run file

In practice, you'll usually set up a star in a run file. This one evolves the standard test star to
t = 1000 with the spacetime evolving alongside the fluid:

```toml
format = 4
defaults = "0.18"
system = "fluid"
[grid]
spacing = 0.5
points = 49            # the box must hold 1.2 times the star's isotropic radius; farther out is better (below)
[initial_data]
kind = "tov"
k = 100.0
rho_c = 1.28e-3
[gauge]
eta = 2.0
[evolution]
t_end = 1000.0
cowling = false        # true: the spacetime stays fixed
[evolution.damping]
kappa1 = 0.02
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[observe]]
kind = "fluid"         # t, rho_c, rho_max, rest_mass, alpha_c
every = 1.0
[[observe]]
kind = "constraints"
every = 10.0
```

`roemer check` describes the file, and `roemer run` writes the series into one HDF5 file and checkpoints
as for every run (a resumed star run is computationally equivalent to an uninterrupted one).

**Keep the outer edge well away from the star.** This small box is quick to run, but its edge makes the star drift once a
signal from there has reached it: with the edge at 2.6 times the star's radius the central density [changed by 0.4 to 2 %
within t = 50](known-limitations.md#star-near-the-edge). Compare with a larger box, or put the star on
[refined grids](neutron-star-collapse.md#stars-on-refined-grids). `roemer check` tells how long that signal needs, and
[Numerical options](numerical-options.md#how-far-away-the-edge) how to move the edge away.

The star itself is the solution of the Tolman–Oppenheimer–Volkoff equations, integrated from the centre and
transformed to isotropic coordinates (`fluid3d::Tov`). For the standard test star (K = 100, Γ = 2,
ρ_c = 1.28 × 10⁻³, units G = c = M_☉ = 1) it gives a gravitational mass 1.400, an areal radius 9.586 and a
rest mass 1.506, as published.

## Equations and numerics

The fluid is evolved in the Valencia formulation (Banyuls, Font, Ibáñez, Martí & Miralles 1997). Its
conserved variables, densitized by √γ, are

- D = √γ ρW (rest mass),
- S_j = √γ ρhW² v_j (momentum),
- τ = √γ (ρhW² − p) − D (energy without rest mass),

with ρ the rest-mass density, v^i the velocity measured by the Eulerian observer, W = 1/√(1 − v_iv^i)
and h = 1 + ε + p/ρ. Their fluxes and the geometric source terms (lapse, shift and metric gradients,
the extrinsic curvature) follow from ∇_μT^{μν} = 0.

The numerical choices are these:

- **Equation of state:** a Γ-law gas, p = (Γ − 1)ρε, with stars that start on the polytrope p = Kρ^Γ; a
  piecewise polytrope with a thermal part; or a nuclear table (both in [Matter, atmosphere and rest mass](neutron-star-matter.md)).
- **Shock capturing:** by default second-order PLM reconstruction of (ρ, v^i, p) with the MC limiter, the HLLE
  approximate Riemann solver with the characteristic speeds on the curved slice, third-order TVD
  Runge–Kutta in time. You can choose fifth-order WENO-Z or MP5, or PPM, the HLLC solver and a
  positivity-preserving limiter instead (see [Higher-order numerics](#higher-order-numerics)).
- **Primitive variables** are recovered from the conserved ones by Newton's method on the pressure.
- **Atmosphere:** outside the star a floor density `rho_atm`; cells within a factor 100 of it are reset
  to a cold atmosphere at rest (with options for low floors and large grids: see
  [Atmosphere](neutron-star-matter.md#atmosphere)).
- **Inside a black hole:** once an apparent horizon has been found, the fluid inside it where the lapse is below
  0.2, or where the recovery fails, is held at the atmosphere ([collapse](neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole)).
- **Coupling:** the fluid's stress-energy (ρ, S_i, S_ij) is the source of Z4c (`Z4cGrid::set_source`);
  fluid and spacetime advance together with one Runge–Kutta step (`fluid3d::FluidZ4c`). With
  `cowling = true` the spacetime stays fixed.

## Higher-order numerics

*On the processor and the GPU, on one level and on refined grids.*

The default scheme is robust and simple, and it is second order at best: the MC limiter flattens every smooth
maximum, and HLLE smears contact discontinuities, where the density jumps but the pressure doesn't. A neutron-star
merger has plenty of both, so the software offers the schemes the merger codes use, chosen in the run file:

```toml
[fluid]
reconstruction = "wenoz"   # "mc" (default), "wenoz", "ppm" or "mp5"
riemann = "hllc"           # "hlle" (default) or "hllc"
positivity = true          # the positivity-preserving limiter (default false)
```

**Reconstruction.** Each scheme builds the left and right states at a face from three cells on each side,
component by component on (ρ, v^i, p):

- `wenoz`: fifth-order WENO-Z (Borges, Carmona, Costa & Don 2008), as written out by Mignone, Tzeferacos & Bodo 2010:
  three third-order candidates, weighted by how smooth each is against the smoothness of the whole stencil.
- `mp5`: the fifth-order monotonicity-preserving scheme of Suresh & Huynh 1997 (again in Mignone et al.'s form), the
  reconstruction of WhiskyTHC. It takes the unlimited fifth-order value where the data are smooth and limits it only
  where it would create a new extremum.
- `ppm`: the piecewise parabolic method of Colella & Woodward 1984, as Mignone, Plewa & Bodo 2005 give it for
  relativistic flows: fourth-order face values, flattening at strong shocks (Miller & Colella's constants), then the
  monotonicity constraints. We simplify it the way Athena++ and others do in several dimensions: no contact
  steepening, and each cell's flattening comes from its own row along the axis, so the stencil stays three cells.

A face state with a negative density or pressure, or (for these three) faster than light, falls back to the cell's
own value.

**HLLC.** The HLLC solver of Mignone & Bodo 2005 adds the contact wave to HLLE's two outer waves, so a contact stays
a few cells wide instead of spreading. Their solver is for special relativity; on the curved slice the software
solves it, as Kiuchi et al. 2022 and White, Stone & Gammie 2016 do, in the frame of the Eulerian observer with the
face's unit normal, where the equations are those of special relativity and the face moves with the interface
velocity β^a/(α√γ^aa). The flux is then turned back into coordinates. A stationary contact keeps exactly zero mass
flux, and for a uniform state the flux is the Valencia flux to round-off.

**Positivity.** At a star's surface the density drops by ten orders of magnitude within a cell or two, and a
high-order flux can take more mass out of a cell than it holds. The limiter of Hu, Adams & Shu 2013, in the form
WhiskyTHC uses for general relativity (Radice, Rezzolla & Galeazzi 2014), blends each face's flux with the
first-order Lax–Friedrichs flux just enough that both neighbouring cells keep a positive D after the step (at least
10⁻¹³ of what they hold). Away from the surface it does nothing. In one dimension every Runge–Kutta stage is a
convex combination of such steps, so there D stays positive without the atmosphere floor having to act. In three
dimensions the software, like WhiskyTHC, applies the one-dimensional test face by face: each face may take up to half
of a cell's D, and a cell's six faces together up to three times it, so positivity is no longer guaranteed. The
limiter then reduces negative densities rather than excluding them (Radice et al. 2014 found it prevents them "to a
reasonable extent"), and the floor still acts where it does not suffice. Only the one-dimensional case is tested.

**On refined grids** the higher-order schemes need three cells on each side of a face, so their boxes keep four
layers of ghost cells instead of two (a box's active cells must start on a parent cell's edge, two fine cells to a
parent cell). The active part of each box is therefore a little smaller for the same box; everything else,
refluxing included, works as with MC, and D, S_i and τ stay conserved across the levels to round-off.

The schemes are checked (`fluid_scheme` tests) on shock tubes against the exact solution of Martí & Müller, on a
smooth wave, and on static and boosted stars; the website has [the results](https://numericalsolution.com/verification/neutron-stars.html).

Which to choose. The fifth-order schemes earn their keep where the flow is smooth: on the wave they are five
orders of magnitude more accurate than MC at 256 cells, and a star's centre stays five times closer to equilibrium
at the same spacing. HLLC sharpens contacts (the rarefaction problem, where the contact is the only jump), and costs
little elsewhere. At strong shocks the differences are small, and MC can even be a little better than WENO-Z or MP5
next to two colliding shocks. PPM, as Colella and Woodward built it, flattens every smooth extremum, the centre of a
star included, so it is no better than MC there; it does well at shocks and contacts. For one star at rest on one box without refinement over several milliseconds, take
`reconstruction = "wenoz"` together with `rho_atm = 1e-13` and `threshold = 1.0` in `[fluid.atmosphere]`: [its central density then stays within 0.6 %](known-limitations.md#star-drift), where it falls by 3.1 % with the defaults. With the
default atmosphere WENO-Z loses rest mass at the star's surface, 1.1 % in 4.9 ms. No difference in running time was seen. If the run then stops because a cell could not be recovered, [set `reset_below = 1e-6` and `cold_below = 1e-4` too](neutron-star-matter.md#lower-floor).
These densities are for a central density of 1.28 × 10⁻³; scale all three with that of your star. On refined boxes the two settings are not yet measured. For a merger, WENO-Z or MP5
with HLLC and the positivity limiter is the combination closest to what WhiskyTHC and GR-Athena++ run.

## On the GPU

A long oscillation run is where a graphics card pays off.
`roemer_gpu::GpuFluid` (the spacetime fixed) and `GpuFluidZ4c` (coupled to Z4c) evolve
the same star on the graphics card, computationally equivalent to `Fluid3d` and `FluidZ4c`: they start from the
processor objects and return the same arrays.

```rust,no_run
# fn evolve(fz: roemer_core::hydro::fluid3d::FluidZ4c, steps: usize, dt: f64) -> Result<(), String> {
use roemer_gpu::GpuFluidZ4c;
let mut gz = GpuFluidZ4c::new(&fz)?;      // fz: a FluidZ4c set up as on the processor
for _ in 0..steps { gz.step(dt)?; }
let (u, q) = gz.download_fluid()?;       // conserved and primitive variables, as Fluid3d::u and ::q
let z = gz.download_z4c()?;              // the spacetime, as Z4cGrid::raw
# Ok(())
# }
```

The example `tov_oscillation_gpu` runs the oscillating star with the same arguments and output as
`tov_oscillation`:

```sh
cargo run --release -p roemer-gpu --example tov_oscillation_gpu -- z4c 49 0.5 1000 1 > z4c.txt
```

A card takes such steps many times faster than a laptop's processor ([measured speeds](https://numericalsolution.com/scalability/gpus.html)). Under the hood, the coupling uses the matter
interface of the Z4c kernels unchanged: the fluid's stress-energy is written into extra fields of the GPU
state before every right-hand side.

In a run file, you don't need any of this code: `[device] kind = "gpu"` does the same through
`roemer`, and the output and the checkpoints are those of a processor run, computationally equivalent.

## Checks

**Oscillation frequencies.** Even a star in equilibrium doesn't sit perfectly still on a grid: the
truncation error excites its radial modes, and their frequencies are a standard test. The example
`tov_oscillation` records the central density, and `benchmarks/tools/tov_frequency.py` takes the spectrum:

```sh
cargo run --release -p roemer-core --example tov_oscillation -- cowling 49 0.5 1000 1 > cowling.txt
python3 benchmarks/tools/tov_frequency.py cowling.txt 50
```

Reference values for this star with the spacetime fixed: F-mode 2.686 kHz and first overtone H1 4.549 kHz, from the linear equation of
its radial modes (`benchmarks/tools/tov_cowling_modes.py` solves it; no simulation). Values in the literature differ from it by up to 0.7%:
2.701 and 2.696 (Font et al. 2002, Table I, nonlinear codes), 2.684 (arXiv:1011.3010, a 3D code; it cites 2.706). Coupled to Einstein's equations: F-mode 1.458 kHz (arXiv:1011.3010).

The frequencies rise towards the reference values as the grid is refined; at the finest grids of a production run
the F-mode should be within about 1 %. Two things bias such a measurement: over a few periods the overtones pull a fit
of one sinusoid low (0.55 % over two periods), and the reference must be this star's linear mode, so fit F and H1
together over several periods.

**Verification.** The fluid is compared with published results from a one-dimensional shock tube up to a star coupled to Z4c and a binary, and not every comparison passes. Those that fail are the central density of a star at rest
coupled to Einstein's equations, the migration of an unstable star, a binary neutron-star merger (merger time, frequency and convergence) and a merger with magnetic fields and neutrinos;
all numbers and criteria are on [Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html).

## More about neutron stars

[Matter, atmosphere and rest mass](neutron-star-matter.md):

- <a id="equations-of-state"></a>[Equations of state](neutron-star-matter.md#equations-of-state): piecewise polytropes
- <a id="tabulated-nuclear-equations-of-state"></a>[Tabulated nuclear equations of state](neutron-star-matter.md#tabulated-nuclear-equations-of-state): hot nuclear matter from a table
- <a id="atmosphere"></a>[Atmosphere](neutron-star-matter.md#atmosphere): the thin gas outside the star, and which floor to choose
- <a id="interventions"></a><a id="rest-mass-at-the-floor"></a>[Interventions](neutron-star-matter.md#interventions): where a run's rest mass went

[Collapse, refined grids and tracers](neutron-star-collapse.md):

- <a id="when-the-star-collapses-to-a-black-hole"></a>[When the star collapses to a black hole](neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole): what keeps the fluid finite
- <a id="stars-on-refined-grids"></a><a id="coupling"></a>[Stars on refined grids](neutron-star-collapse.md#stars-on-refined-grids): boxes that follow a star
- <a id="refined-stars-on-the-gpu"></a>[Refined stars on the GPU](neutron-star-collapse.md#refined-stars-on-the-gpu): memory, and several cards
- <a id="tracer-particles"></a>[Tracer particles](neutron-star-collapse.md#tracer-particles): where a piece of matter came from and where it goes
