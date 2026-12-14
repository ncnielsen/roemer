# Neutron stars: the perfect fluid

*Since release 0.3 on the processor; on the GPU (NVIDIA and AMD) from 0.4, equal to the processor bit for bit. On
refined grids, with boxes that follow the stars, from 0.9, on the processor and the GPU.*

Neutron stars are made of matter that moves at relativistic speeds in strong gravity, and the software
models that matter as a relativistic perfect fluid coupled to Einstein's equations. This chapter explains
the equations and numerical methods behind it, shows how to set up a star in a run file, and gives the
checks against published results, so you know how far to trust what you get.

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

- **Equation of state:** a Γ-law gas, p = (Γ − 1)ρε; stars start on the polytrope p = Kρ^Γ.
- **Shock capturing:** by default second-order PLM reconstruction of (ρ, v^i, p) with the MC limiter, the HLLE
  approximate Riemann solver with the characteristic speeds on the curved slice, third-order TVD
  Runge–Kutta in time. Since 0.9 you can choose fifth-order WENO-Z or MP5, or PPM, the HLLC solver and a
  positivity-preserving limiter instead (see [Higher-order numerics](#higher-order-numerics)).
- **Primitive variables** are recovered from the conserved ones by Newton's method on the pressure.
- **Atmosphere:** outside the star a floor density `rho_atm`; cells within a factor 100 of it are reset
  to a cold atmosphere at rest.
- **Inside a black hole:** once an apparent horizon has been found, the fluid inside it where the lapse is below
  0.2, or where the recovery fails, is held at the atmosphere (see below).
- **Coupling:** the fluid's stress-energy (ρ, S_i, S_ij) is the source of Z4c (`Z4cGrid::set_source`);
  fluid and spacetime advance together with one Runge–Kutta step (`fluid3d::FluidZ4c`). With
  `cowling = true` the spacetime stays fixed.

## Higher-order numerics

*Since release 0.9 (roadmap 5d), on the processor and the GPU, on one level and on refined grids.*

The default scheme is robust and simple, and it is second order at best: the MC limiter flattens every smooth
maximum, and HLLE smears contact discontinuities, where the density jumps but the pressure doesn't. A neutron-star
merger has plenty of both, so the software offers the schemes the merger codes use, chosen in the run file:

```toml
[evolution]
fluid_reconstruction = "wenoz"   # "mc" (default), "wenoz", "ppm" or "mp5"
fluid_riemann = "hllc"           # "hlle" (default) or "hllc"
fluid_positivity = true          # the positivity-preserving limiter (default false)
```

Leave the keys out and you get the scheme of earlier releases, operation for operation, so existing runs and their
checkpoints are unchanged.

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
own value, as before.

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
10⁻¹³ of what they hold). Away from the surface it does nothing, and every Runge–Kutta stage is a convex combination
of such steps, so D stays positive without the atmosphere floor having to act.

**On refined grids** the higher-order schemes need three cells on each side of a face, so their boxes keep four
layers of ghost cells instead of two (a box's active cells must start on a parent cell's edge, two fine cells to a
parent cell). The active part of each box is therefore a little smaller for the same box; everything else,
refluxing included, works as before, and D, S_i and τ stay conserved across the levels to round-off.

These are the checks (`fluid_scheme` tests; the shock tubes run in one dimension through the same face function as
the 3D fluids, against the exact solution of Martí & Müller in the form of Pons, Martí & Müller 2000):

| Test | Result |
|---|---|
| Exact Riemann solver | Rankine–Hugoniot conditions to 10⁻⁸; largest Lorentz factors 1.43 and 3.59 in the two blast waves (Mignone & Bodo quote about 1.4 and 3.7) |
| Smooth density wave, v = 0.5, N = 32 … 256, L1 error of ρ | WENO-Z 5.9 × 10⁻⁶ → 1.8 × 10⁻¹⁰, order 5.00; MP5 the same; PPM 3.2 × 10⁻³ → 3.8 × 10⁻⁵, order 2.3; MC 4.0 × 10⁻³ → 8.2 × 10⁻⁵, order 2.0 |
| Two rarefactions (Mignone & Bodo problem 2), 400 cells, L1(ρ) | HLLE / HLLC: MC 0.0252 / 0.0213, WENO-Z 0.0165 / 0.0144, PPM 0.0199 / 0.0191, MP5 0.0190 / 0.0174 |
| Two shocks (problem 1) | MC 0.0325 / 0.0270, WENO-Z 0.0351 / 0.0348, PPM 0.0243 / 0.0224, MP5 0.0387 / 0.0401 |
| Blast wave 1 (Martí & Müller problem 1) | MC 0.0324 / 0.0322, WENO-Z 0.0214 / 0.0215, PPM 0.0251 / 0.0250, MP5 0.0170 / 0.0172 |
| Blast wave 2 (Martí & Müller problem 2, a thin shell at W ≈ 3.6) | MC 0.1216 / 0.1216, WENO-Z 0.0946 / 0.0946, PPM 0.1010 / 0.1011, MP5 0.0947 / 0.0945 |
| Positivity limiter | the blast waves unchanged by it to 0.3%; a slab running into the atmosphere at 0.9 with Δt = 0.6 Δx keeps D positive, and the limiter visibly acts |
| TOV star, spacetime fixed, one level (h = 0.5), to t = 5: largest change of ρ_c | MC–HLLE 1.5 × 10⁻³; with HLLC and the limiter: MC 2.4 × 10⁻³, WENO-Z 3.1 × 10⁻⁴, PPM 4.7 × 10⁻³, MP5 3.2 × 10⁻⁴; rest mass to 4 × 10⁻⁵ or better, D never below the atmosphere |
| The same on two levels (h = 0.5, 0.25) | MC–HLLE 8.1 × 10⁻⁴; WENO-Z and MP5 2.7 × 10⁻⁴, PPM 1.5 × 10⁻³ (HLLC and the limiter) |
| Boosted star (v = 0.2, coupled, frozen gauge), WENO-Z, HLLC and the limiter, box following, to t = 5 | centre at x = 0.990 (vt = 1), rest mass to 2.5 × 10⁻⁵, largest density within 0.07% |
| Refluxing with four ghost layers | D, S_i and τ conserved across a box edge to 5 × 10⁻¹⁵ (WENO-Z, PPM, MP5) |

What to take from it. The fifth-order schemes earn their keep where the flow is smooth: on the wave they are five
orders of magnitude more accurate than MC at 256 cells, and a star's centre stays five times closer to equilibrium
at the same spacing. HLLC sharpens contacts (the rarefaction problem, where the contact is the only jump), and costs
little elsewhere. At strong shocks the differences are small, and MC can even be a little better than WENO-Z or MP5
next to two colliding shocks. PPM, as Colella and Woodward built it, flattens every smooth extremum, the centre of a
star included, so it is no better than MC there; it does well at shocks and contacts. For a merger, WENO-Z or MP5
with HLLC and the positivity limiter is the combination closest to what WhiskyTHC and GR-Athena++ run.

## A star in a run file

In practice, you'll usually set up a star in a run file. This one evolves the standard test star to
t = 1000 with the spacetime evolving alongside the fluid:

```toml
format = 2
[grid]
spacing = 0.5
points = 49            # the box must hold 1.2 times the star's isotropic radius
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 1.28e-3
rho_atm = 1e-10
[evolution]
t_end = 1000.0
cowling = false        # true: the spacetime stays fixed
[[observe]]
kind = "fluid"         # t, rho_c, rho_max, rest_mass, alpha_c
every = 1.0
[[observe]]
kind = "constraints"
every = 10.0
```

`nr-run check` describes the file, and `nr-run run` writes the series into one HDF5 file and checkpoints
as for every run (a resumed star run equals an uninterrupted one bit for bit).

The star itself is the solution of the Tolman–Oppenheimer–Volkoff equations, integrated from the centre and
transformed to isotropic coordinates (`fluid3d::Tov`). For the standard test star (K = 100, Γ = 2,
ρ_c = 1.28 × 10⁻³, units G = c = M_☉ = 1) it gives a gravitational mass 1.400, an areal radius 9.586 and a
rest mass 1.506, as published.

## Checks

Before trusting a fluid code with a neutron star, you want to see it get simpler problems right. These are
the tests it passes, from a one-dimensional shock tube up to a star coupled to Z4c:

| Test | Result |
|---|---|
| 1D shock tube (Martí & Müller, problem 1) | shell velocity 0.719 on a coarse grid against the exact 0.7139903 (`benchmarks/tools/srhd_riemann_exact.py`) |
| 3D solver on flat space against the 1D solver | equal to 1.5 × 10⁻¹⁵ |
| Smooth flow | 2nd-order convergence |
| TOV star, spacetime fixed, to t = 20 | central density within 0.22% (h = 0.5), rest mass to 3 × 10⁻⁵ |
| TOV star coupled to Z4c, to t = 20 | central density within 3.2% (h = 0.5), 1.8% (h = 0.25) and 1.24% (h = 0.125): it converges, below first order, which the star's surface limits |
| Radial oscillation (F-mode) | see below |

**Oscillation frequencies.** Even a star in equilibrium doesn't sit perfectly still on a grid: the
truncation error excites its radial modes, and their frequencies are a standard test. The example
`tov_oscillation` records the central density, and `benchmarks/tools/tov_frequency.py` takes the spectrum:

```sh
cargo run --release -p numerical-relativity --example tov_oscillation -- cowling 49 0.5 1000 1 > cowling.txt
python3 benchmarks/tools/tov_frequency.py cowling.txt 50
```

Reference values for this star (mode calculations): F-mode 2.706 kHz and first overtone H1 4.547 kHz
with the spacetime fixed, F-mode 1.458 kHz coupled to Einstein's equations.

| Grid spacing h | F, spacetime fixed | H1, spacetime fixed | F, coupled to Z4c |
|---|---|---|---|
| 0.5 | 2.567 kHz (−5.1%) | 4.271 kHz (−6.1%) | 1.457 kHz (−0.1%) |
| 0.375 | 2.624 kHz (−3.0%) | 4.362 kHz (−4.1%) | 1.472 kHz (+1.0%) |
| 0.25 | 2.686 kHz (−0.7%) | 4.463 kHz (−1.8%) | — |

The fixed-spacetime frequencies approach the reference values monotonically as the grid is refined, and
at the finest grids both cases are within 1%, as for the established 3D codes (2.684 and 1.440 kHz as
measured in arXiv:1011.3010). With CCZ4 instead of Z4c (`[gauge] scheme = "ccz4"`), the coupled star at
h = 0.5 gives F = 1.439 kHz (Z4c: 1.457), so the two formulations agree within the truncation error of the
grid.

The convergence is about first order. That's not a flaw peculiar to this software: the star's surface, where
the density drops to the atmosphere, limits it, as in every finite-volume code.

## When the star collapses to a black hole

An unstable star pushed inward collapses: the lapse falls towards zero at the centre, an apparent horizon
appears, and the matter disappears into it. The moving-puncture gauge handles the spacetime on its own, but the
fluid needs help. Right next to the centre of the young black hole the metric changes by a factor of ten or more
from one grid point to the next, and a fluid state that is fine at its own point moves faster than light when
the scheme puts it on the face between two points. Those fluxes are not numbers, and the run used to stop a few
M after the horizon formed. That's where the problem starts: the spacetime itself was still well behaved (lapse
about 0.04 at the centre, no large fields).

The software uses the standard remedy, called hydro-excision. Once a `horizon` observer has found an apparent
horizon, the fluid inside it wherever the lapse is below `fluid_excision_lapse` (under `[evolution]`, default
0.2) is held at the atmosphere: there it neither moves nor acts as a source for the spacetime. Inside the
horizon, a point whose primitive variables can't be recovered (matter rushing into the emptied core) is reset
to the atmosphere too, instead of stopping the run, as GR-Athena++ does (Daszuta & Cook 2024,
arXiv:2406.05126). The threshold
0.2 is the one AthenaK uses for neutron-star mergers, also with Z4c (Fields et al. 2025,
arXiv:2409.10384). Thierfelder et al. (2011, Phys. Rev. D 83, 064022) collapsed this very star with and without
setting the matter to the atmosphere well inside the horizon and saw no difference. The horizon is needed as
well as the lapse because, in a collapse, the lapse at the centre falls below 0.2 long before any horizon exists
(at t ≈ 37 against 55 in the collapse run of Study 2, `collapse_vm001_h025_box12`), and the star must not be touched then.

So nothing outside the horizon changes, and a run in which no horizon is found is the same bit for bit as
without it. The log and the output's attribute `fluid_excision` say when it first acted. The rest mass inside
the horizon is removed from the grid, which is what happens anyway as the matter falls in.

## Stars on refined grids

*Since release 0.9 (roadmap 5f), on the processor and the GPU.*

A star wants fine cells where its matter is and coarse ones far away, where only the spacetime's waves travel.
Two stars of a merger want that twice, and the fine cells have to move with them. So the fluid runs on every box of
the refinement tree, the same boxes the black holes use: nested boxes about the centre, boxes that `follow` a star,
or one chain of boxes per star (`chains_from`) that merge when the stars meet.

On refined grids the fluid lives on the **cells** of each box, between its grid points, while the spacetime stays
on the points. That is how GR-Athena++ does it (Cook et al. 2023, arXiv:2311.04989): the box edges lie on points of
the parent box, so every parent cell is exactly eight cells of its child, and that is what conservation across
levels needs. A cell takes its metric as the mean of its eight corners; a point takes the fluid's stress-energy as
the mean of its eight neighbouring cells. Each box keeps two layers of ghost cells inside its edges (four with the
higher-order reconstructions).

Stepping is Berger–Oliger, as for black holes: a box takes two steps for each step of its parent, the spacetime and
the fluid together with the third-order Runge–Kutta scheme of the one-level star. At every stage the box's boundary
points come from its parent (as for black holes) and its ghost cells from the parent's cells, interpolated linearly
in time and then with a limited linear slope in space (the prolongation of Athena++, Stone et al. 2020). That
prolongation is conservative, the eight children averaging to their parent, and it can't make a density negative.
After the two fine steps the parent cells under the box take the mean of their children (restriction).

The one thing a finite-volume code must add on refined grids is **refluxing** (Berger & Colella 1989). The coarse
cell just outside a fine box was updated with the coarse flux through their common face; the fine cells on the other
side saw four fine fluxes over two fine steps, and the two differ. Left alone, rest mass, momentum and energy would
leak at every interface, a little every step. Both sides therefore keep flux registers, the Runge–Kutta weighted sum
of each face's fluxes over a step, and after the fine steps the coarse cell is corrected by the difference. The
Einstein Toolkit does the same for its hydrodynamics on Carpet (Reisswig et al. 2013).

When boxes move or merge, a cell that was inside a box of the same level keeps its values and a new cell is
prolonged from its parent, so the rest mass doesn't change. The stars are tracked by their centres of rest mass,
and the boxes follow them after every coarse step. The atmosphere, the floors and the excision inside a black hole
are those of the one-level star, on every box.

These are the checks (`fluid_tree` and `runner::refined_fluid` tests):

| Test | Result |
|---|---|
| A blob crossing a box edge, flat space | D, S_i and τ conserved to 2 × 10⁻¹⁴; without refluxing the rest mass changes by 1.8 × 10⁻⁵ |
| The same on a fixed curved spacetime | rest mass conserved to 4 × 10⁻¹⁴ with refluxing, 7 × 10⁻⁶ without |
| Three levels of boxes following a blob | D, S_i and τ conserved to 4 × 10⁻¹⁵ through six moves of the finest box |
| Shock tube running into a refined box | in the box closer to the fine 1D solution than one coarse level (mean error 0.073 against 0.111), shock one fine cell ahead of the fine 1D solution, upstream the refined run differs from one level by 1.4 × 10⁻³ against that run's own error 0.15 (no reflections) |
| Static TOV star on two and three levels, spacetime fixed, to t = 10 | central density within 0.17% (two levels, h = 0.5 and 0.25; three levels, h = 1 to 0.25: 0.17%), as on one level at h = 0.25 (0.17%); refining both levels to 0.25 and 0.125 gives 0.046%, second order |
| Boosted star (v = 0.2) coupled to Z4c, its box following | with lapse and shift held at the boosted star's it moves 0.988 against v t = 1.0 by t = 5; the box follows; the largest density stays within 0.07%, the rest mass within 0.1% |
| Stop and resume of a refined, coupled star | bit for bit |
| Collapse of the unstable star on three levels (h = 0.5 to 0.125, inward kick 0.15) | horizon at t = 26, excision acts inside it, the run goes on; M_irr settles at 1.487 by t = 45, 0.1% of the rest mass left outside |

With the usual moving-puncture gauge the boosted star moves more slowly in the coordinates (0.41 by t = 5): the
Gamma driver's damping removes the shift that comes with the boost, and the coordinate speed depends on the shift.
That's the gauge, not the star, and the box follows it all the same.

A star on refined levels in a run file is a `tov` star with `levels > 1`:

```toml
format = 2
[grid]
spacing = 1.0
points = 25            # level 0 must hold 1.2 times the star's isotropic radius
levels = 3             # boxes of half the spacing each, about the star
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[evolution]
t_end = 500.0
[[observe]]
kind = "fluid"
every = 1.0
```

Two stars, each with its own chain of boxes, are `kind = "stars"`:

```toml
format = 2
[grid]
spacing = 1.0
points = 65
levels = 3
chains_from = 1        # levels 1.. hold one box per star, following it; boxes merge when they meet
chain_points = 33
[initial_data]
kind = "stars"
gamma = 2.0
rho_atm = 1e-10
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.1, 0.0]
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.1, 0.0]
[evolution]
t_end = 300.0
[[observe]]
kind = "track"         # each star's centre of rest mass
every = 1.0
[[observe]]
kind = "fluid"
every = 1.0
```

Each star is the TOV star Lorentz-boosted to its `velocity`, an exact solution on its own. Two of them are
superposed (the metrics' deviations from flat space added), which is only approximate: the constraints are violated
at the order of one star's field at the other, and the stars are not on a quasi-equilibrium orbit. That's fine for
trying out the machinery; proper binary neutron-star initial data are the next step of release 0.9.

What isn't there yet: adaptive refinement with fluids, and XCTS stars on more than one level.

### Refined stars on the GPU

`device = "gpu"` under `[evolution]` runs stars on refined grids on the graphics card too, through `nr-run`, and
the output and checkpoints are those of a processor run, bit for bit. Everything a step does happens on the card:
every box's Runge–Kutta stages, its boundary points and ghost cells from its parent, the flux registers, the
restriction and the refluxing. Each sum is done in the processor's order (the eight children of a cell, the four
fine faces of a coarse face, the stages and fine steps of a register), so no value depends on how the card
schedules its threads.

Three things go through the processor. After every coarse step the card hands back each cell's D and ρ, and the
processor finds the stars' centres of rest mass, in its own fixed order; that's two numbers per cell, only when
the stars are tracked. When a box has to move, the whole state comes back, the processor moves the boxes and
rebuilds their fluids as above, and the result goes back up; that happens when a star has moved half a parent cell,
not every step. And observers and checkpoints read a copy of the state, as for every other GPU run.

In code, `numerical_relativity_gpu::GpuFluidTree` does the same for a `FluidTree` you've set up yourself:

```rust
use numerical_relativity_gpu::GpuFluidTree;
let mut g = GpuFluidTree::new(&ft)?;      // ft: a FluidTree as on the processor
for _ in 0..steps { g.step(dt)?; }
g.download_into(&mut ft)?;               // every box's spacetime, time history and fluid
```

`nr-run check` gives the card's memory for such a run. Per point of the boxes it's about 2.8 kB coupled to Z4c
(the spacetime with the fluid's stress-energy, its Runge–Kutta states and the parent's states for the boundary
points, then the fluid on the cells with its metric, states and flux registers) and 0.9 kB with the spacetime
fixed. On a 24 GB card that's around 8 million points coupled, for example two stars with chains of 97³ boxes on
three levels below a 129³ root.

These are the GPU's checks (`fluid_tree` tests of the GPU crate), each comparing every value with the processor:

| Test | What it covers |
|---|---|
| GF6 | a static star on three levels, coupled to Z4c and with the spacetime fixed |
| GF7 | a boosted star whose finest box follows it and moves |
| GF8 | a blob crossing a box edge, with and without refluxing (the conserved totals too) |
| GF9 | the excision acting on two levels |
| GF10 | the refined collapse, past the horizon's formation (a long test) |
| GR11 | run files on the GPU, straight and stopped and resumed: a following star, and two stars with chains |
| GF12 | every higher-order scheme (16 combinations) on three levels with the spacetime fixed, one per reconstruction coupled to Z4c, and a boosted star followed with WENO-Z, HLLC and the limiter |

On one level, GF11 (in the `fluid` tests) does the same for all 16 combinations with the spacetime fixed, one per
reconstruction coupled to Z4c, and a slab running into the atmosphere where the positivity limiter acts. Without a
card, `cargo test --release -p numerical-relativity-gpu --features emulate -- schemes_match` runs both.

## On the GPU

A long oscillation run is where a graphics card pays off.
`numerical_relativity_gpu::GpuFluid` (the spacetime fixed) and `GpuFluidZ4c` (coupled to Z4c) evolve
the same star on the graphics card, equal to `Fluid3d` and `FluidZ4c` bit for bit: they start from the
processor objects and return the same arrays.

```rust
use numerical_relativity_gpu::GpuFluidZ4c;
let mut gz = GpuFluidZ4c::new(&fz)?;      // fz: a FluidZ4c set up as on the processor
for _ in 0..steps { gz.step(dt)?; }
let (u, q) = gz.download_fluid()?;       // conserved and primitive variables, as Fluid3d::u and ::q
let z = gz.download_z4c()?;              // the spacetime, as Z4cGrid::raw
```

The example `tov_oscillation_gpu` runs the oscillating star with the same arguments and output as
`tov_oscillation`:

```sh
cargo run --release -p numerical-relativity-gpu --example tov_oscillation_gpu -- z4c 49 0.5 1000 1 > z4c.txt
```

On an RTX 4090 a step of the coupled star at n = 49 takes 10.7 ms, about 40 times faster than eight
processor threads; with the spacetime fixed, it takes 3.0 ms. Under the hood, the coupling uses the matter
interface of the Z4c kernels unchanged: the fluid's stress-energy is written into extra fields of the GPU
state before every right-hand side.

In a run file, you don't need any of this code: `device = "gpu"` under `[evolution]` does the same through
`nr-run`, and the output and the checkpoints are those of a processor run, bit for bit.

