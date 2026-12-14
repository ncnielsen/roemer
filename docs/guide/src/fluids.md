# Neutron stars: the perfect fluid

*Since release 0.3 on the processor; on the GPU (NVIDIA and AMD) from 0.4, equal to the processor bit for bit. On
refined grids, with boxes that follow the stars, from 0.9 (on the processor so far).*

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

- **Equation of state:** a Γ-law gas, p = (Γ − 1)ρε, with stars that start on the polytrope p = Kρ^Γ; or, since
  release 0.9, a piecewise polytrope with a thermal part (next section).
- **Shock capturing:** second-order PLM reconstruction of (ρ, v^i, p) with the MC limiter, the HLLE
  approximate Riemann solver with the characteristic speeds on the curved slice, third-order TVD
  Runge–Kutta in time.
- **Primitive variables** are recovered from the conserved ones by Newton's method on the pressure.
- **Atmosphere:** outside the star a floor density `rho_atm`; cells within a factor 100 of it are reset
  to a cold atmosphere at rest.
- **Inside a black hole:** once an apparent horizon has been found, the fluid inside it where the lapse is below
  0.2, or where the recovery fails, is held at the atmosphere (see below).
- **Coupling:** the fluid's stress-energy (ρ, S_i, S_ij) is the source of Z4c (`Z4cGrid::set_source`);
  fluid and spacetime advance together with one Runge–Kutta step (`fluid3d::FluidZ4c`). With
  `cowling = true` the spacetime stays fixed.

## Equations of state

*Since release 0.9.*

A single polytrope is a fine test star, but real neutron-star matter is stiffer in some density ranges than in
others. The standard way to capture that in merger simulations is a **piecewise polytrope** (Read, Lackey, Owen &
Friedman 2009, Phys. Rev. D 79, 124032): on each density interval ρ_{i−1} ≤ ρ ≤ ρ_i the cold pressure is
p = K_i ρ^Γ_i, the K_i chosen so that the pressure is continuous, and the specific internal energy follows from
the first law at zero temperature,

ε_cold(ρ) = a_i + K_i ρ^(Γ_i − 1) / (Γ_i − 1),

with the constants a_i making ε continuous too (a_0 = 0, so that ε vanishes at low density). Their fits of
nuclear-physics equations of state use the SLy crust in four pieces (their Table II) and three pieces in the core,
divided at 10^14.7 and 10^15 g/cm³, with the pressure p₁ at the first division and the three indices as the
parameters (their Table III). Shocks heat the matter, so a thermal part is added on top of the cold curve:

p(ρ, ε) = p_cold(ρ) + (Γ_th − 1) ρ (ε − ε_cold(ρ)),

as in the CoRe database's piecewise-polytropic runs (Bernuzzi & Dietrich 2016 used Γ_th = 1.75, the default
here). The thermal energy is never allowed below zero, so the pressure never drops under the cold curve.

Built in are the fits `sly`, `apr4`, `fps`, `wff1`, `eng`, `mpa1`, `ms1`, `ms1b`, `h4` and `alf2` of Read et al.,
each with the SLy crust, and `gamma2`, the single polytrope K = 100, Γ = 2 of the test stars (now with a thermal
part). You can also give the pieces yourself, in units G = c = M_☉ = 1, where a density of 1 is 6.176 × 10¹⁷ g/cm³:

```toml
[initial_data]
kind = "tov"
rho_c = 1.45e-3          # about 1.4 solar masses with SLy
eos = "sly"              # or eos = { k0 = 100.0, gammas = [2.0, 3.0], densities = [1e-3] }
gamma_th = 1.75
```

Leave `eos` out (or write `eos = "polytrope"`) and you get the single polytrope with `k` and `gamma`, evolved as a
Γ-law gas exactly as before: such runs give the same numbers, bit for bit, as in release 0.8. The same keys work
for `kind = "stars"` (in `[initial_data]`, shared by all stars) and for the XCTS star (in `[initial_data.star]`).
`nr-run check` lists the pieces.

What the software checks for you:

| Test | Result |
|---|---|
| Cold EOS across the dividing densities (all built-in tables) | p and ε continuous to 10⁻¹² |
| SLy against Read et al., Table III | maximum mass 2.0484 M_☉ against 2.0494 for their fit (−0.05%); radius of a 1.4 M_☉ star 11.705 km against 11.711 km (−0.05%); APR4 likewise −0.05% in both |
| Units | p(10^14.7 g/cm³) of SLy = 10^34.384 dyne/cm², their p₁ |
| Primitive recovery with SLy and the thermal part | 128 states from the crust to the core, cold to hot, up to v = 0.95: within 3 × 10⁻¹² |
| Shock tube with Γ_th = 1.75 (a cold part far below the pressures) | the solution of an ideal gas with Γ = 1.75, clearly apart from the Γ = 5/3 one |
| A SLy star (1.40 M_☉) on two refined levels, spacetime fixed, to t = 2 | central density within 5.3 × 10⁻⁴, rest mass to 5 × 10⁻⁷ |
| GPU | the EOS device functions give the processor's values bit for bit (checked by compiling them as C++ without fused multiply–adds, and on the card) |

One detail matters for the GPU: the powers ρ^Γ are computed by a small power function written with additions,
multiplications and divisions only (`eos::pow`), the same on the processor and the card, because the library
`pow` functions of the two differ in the last bits. It is accurate to about 10⁻¹⁴.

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

*Since release 0.9 (roadmap 5f), on the processor.*

A star wants fine cells where its matter is and coarse ones far away, where only the spacetime's waves travel.
Two stars of a merger want that twice, and the fine cells have to move with them. So the fluid runs on every box of
the refinement tree, the same boxes the black holes use: nested boxes about the centre, boxes that `follow` a star,
or one chain of boxes per star (`chains_from`) that merge when the stars meet.

On refined grids the fluid lives on the **cells** of each box, between its grid points, while the spacetime stays
on the points. That is how GR-Athena++ does it (Cook et al. 2023, arXiv:2311.04989): the box edges lie on points of
the parent box, so every parent cell is exactly eight cells of its child, and that is what conservation across
levels needs. A cell takes its metric as the mean of its eight corners; a point takes the fluid's stress-energy as
the mean of its eight neighbouring cells. Each box keeps two layers of ghost cells inside its edges.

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

What isn't there yet: refined fluids on the GPU (a run with `device = "gpu"` says so), adaptive refinement with
fluids, and XCTS stars on more than one level.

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

