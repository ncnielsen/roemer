# Neutron stars: the perfect fluid

*Since release 0.3 on the processor; on the GPU (NVIDIA and AMD) from 0.4, equal to the processor bit for bit. One grid
level; mesh refinement with fluids later.*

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

