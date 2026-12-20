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

- **Equation of state:** a Γ-law gas, p = (Γ − 1)ρε, with stars that start on the polytrope p = Kρ^Γ; or, since
  release 0.9, a piecewise polytrope with a thermal part (next section).
- **Shock capturing:** by default second-order PLM reconstruction of (ρ, v^i, p) with the MC limiter, the HLLE
  approximate Riemann solver with the characteristic speeds on the curved slice, third-order TVD
  Runge–Kutta in time. Since 0.9 you can choose fifth-order WENO-Z or MP5, or PPM, the HLLC solver and a
  positivity-preserving limiter instead (see [Higher-order numerics](#higher-order-numerics)).
- **Primitive variables** are recovered from the conserved ones by Newton's method on the pressure.
- **Atmosphere:** outside the star a floor density `rho_atm`; cells within a factor 100 of it are reset
  to a cold atmosphere at rest (since 0.9 with options for low floors and large grids: see
  [Atmosphere](#atmosphere)).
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
[fluid]
eos = "sly"              # a built-in name
gamma_th = 1.75
```

or, with pieces of your own:

```toml
[fluid.eos]
kind = "piecewise"
k0 = 100.0
gammas = [2.0, 3.0]
densities = [1e-3]       # one fewer than gammas
```

Leave `eos` out (or write `eos = "polytrope"`) and you get the single polytrope with `k` and `gamma` of
`[initial_data]`, evolved as a Γ-law gas exactly as before: such runs give the same numbers, bit for bit, as in
release 0.8. With an `eos` leave `k` and `gamma` out. `[fluid]` holds the equation of state of every fluid run:
the star of `kind = "tov"`, all stars of `kind = "stars"`, and the XCTS star. `roemer check` lists the pieces.

What the software checks for you:

| Test | Result |
|---|---|
| Cold EOS across the dividing densities (all built-in tables) | p and ε continuous to 10⁻¹² |
| SLy against Read et al., Table III | maximum mass 2.0484 M_☉ against 2.0494 for their fit (−0.05%); radius of a 1.4 M_☉ star 11.705 km against 11.711 km (−0.05%); APR4 likewise −0.05% in both |
| Units | p(10^14.7 g/cm³) of SLy = 10^34.384 dyne/cm², their p₁ |
| Primitive recovery with SLy and the thermal part | 128 states from the crust to the core, cold to hot, up to v = 0.95: within 3 × 10⁻¹² |
| Shock tube with Γ_th = 1.75 (a cold part far below the pressures) | the solution of an ideal gas with Γ = 1.75, clearly apart from the Γ = 5/3 one |
| A SLy star (1.40 M_☉) on two refined levels, spacetime fixed, to t = 2 | central density within 5.3 × 10⁻⁴, rest mass to 5 × 10⁻⁷ |
| GPU | the EOS device functions give the processor's values bit for bit (checked by compiling them as C++ without fused multiply–adds, and on the card: GF13); a SLy star on one level (GF13) and on refined levels (GF14) evolves on the card as on the processor, bit for bit |

One detail matters for the GPU: the powers ρ^Γ are computed by a small power function written with additions,
multiplications and divisions only (`eos::pow`), the same on the processor and the card, because the library
`pow` functions of the two differ in the last bits. It is accurate to about 10⁻¹⁴.

The primitive recovery stops when Newton's correction to the pressure falls below 10⁻¹⁴ of it (the Γ-law) or 10⁻¹²
(the piecewise polytrope, whose powers carry a little more rounding). For either, a recovery still above that after
100 iterations is accepted when its last correction is below 10⁻¹⁰: at Lorentz factors around 4 the rounding of
the residual can keep it just above the stricter test (see the blast waves under higher-order numerics).

## Tabulated nuclear equations of state

*Since release 0.10.*

Hot, neutron-rich matter after a merger needs more than a cold curve with a thermal part: the pressure and the
energy depend on the density ρ, the temperature T and the electron fraction Y_e, the number of electrons (and so of
protons) per baryon. Nuclear physics provides them as tables. The software reads the tables of
[stellarcollapse.org](https://stellarcollapse.org/equationofstate.html) (O'Connor & Ott 2010, Class. Quantum Grav.
27, 114103): HDF5 files with log₁₀ ρ (g/cm³), log₁₀ T (MeV) and Y_e on uniform axes, and on the grid of all three
log₁₀ p, log₁₀(ε + energy_shift), ∂p/∂ρ|_ε, ∂p/∂ε|_ρ and the chemical potentials μ_e, μ_p, μ_n (the layout and units
as GRHayL's reader, the code family of the 0.10 reference study). The 0.10 frontier study (Wen et al. 2026,
arXiv:2605.30548) uses the APR equation of state as a table made with SROEOS (Schneider et al. 2017, 2019), extended
to low densities with the Timmes EOS; any table in this layout can be used.

```toml
[initial_data]
kind = "tov"             # or "stars"; no k or gamma with a table
rho_c = 1.3e-3

[fluid.atmosphere]
rho_atm = 1e-10          # must lie inside the table (roemer check says so)

[fluid.eos]
kind = "tabulated"
table = "LS220_234r_136t_50y_analmu_20091212_SVNr26.h5"   # relative to where roemer runs
cold_temperature = 0.01  # MeV: the stars are the table's cold slice in β-equilibrium (default 0.01, as Wen et al.)
atm_temperature = 0.01   # MeV: the atmosphere's temperature (default 0.01)
# atm_ye = 0.4           # the atmosphere's Y_e (default: β-equilibrium of the cold slice at its density)
```

**What happens with the table.**

- *Interpolation*: trilinear in (ln ρ, ln T, Y_e) of ln p, ln(ε + shift), ∂p/∂ρ|_ε and ∂p/∂ε|_ρ, as GRHayL's and the
  Einstein Toolkit's readers do. Outside the table the values of its edge are used (ρ, T and Y_e clamped).
- *Temperature from ε* (every primitive recovery): at fixed ρ and Y_e the interpolant is piecewise linear in ln T,
  so it is inverted exactly, without a tolerance: bisection over the temperature nodes, then a linear solve in the
  bracketing interval. An ε below the table's lowest temperature gives that temperature (as GRHayL's reader does).
  Real tables are not always monotone: in LS220, 1063 of 1.59 million nodes (0.07 %, near 10¹⁴ g/cm³ at low Y_e)
  have ε below a lower temperature's; there an ε under ε(T_min) gives T_min, and between the nodes the bisection
  finds one crossing, deterministically. The fluid's cells keep
  their temperature, so ε and the sound speed of a state come from (ρ, T, Y_e) directly. The temperature is never
  taken from the pressure during the evolution: in parts of real tables (LS220 near nuclear density at low Y_e) the
  pressure does not rise with T, so p does not fix T, while ε does.
- *Primitive recovery*: the one-dimensional scheme of Palenzuela et al. (2015, Phys. Rev. D 92, 044045), the first of
  the recoveries IllinoisGRMHD uses with tables (Werneck et al. 2023, Phys. Rev. D 107, 044037): the unknown
  x = hW, from which W, ρ and ε follow, T from ε, p from the table, and the residual x − hW; its root is bracketed
  (above 1 + τ/D, from 2(1 + τ/D) upward) and found by Brent's method to 10⁻¹⁴. The atmosphere and its fallbacks are
  those of the other equations of state; the cold recovery takes the atmosphere's temperature.
- *Y_e* is evolved: the conserved D Y_e is carried with the fluid. Its flux is the flux of D times the upwind face
  value of Y_e (the consistent advection of a mass fraction, Plewa & Müller 1999), with Y_e reconstructed as the
  density is; on refined grids it is prolonged, restricted and refluxed like D, so ∫ D Y_e d³x is conserved to
  round-off. Its source is the neutrinos' ([Neutrinos](neutrinos.md): leakage or M1 transport). The cell's Y_e is
  D Y_e / D clamped to the table's range; the atmosphere has its own Y_e.
- *Initial data*: a TOV star of the table's cold slice: at the temperature `cold_temperature` and at every density
  node the Y_e where μ_ν = μ_e + μ_p − μ_n vanishes (the first sign change along Y_e, solved linearly, as GRHayL's
  routine; stellarcollapse.org advises μ_e + μ_p − μ_n over the `munu` column), linear in ln ρ between the nodes.
  Wen et al. start from such a slice at T = 0.01 MeV.
- *Where it runs*: on the cell-centred fluid ([stars on refined grids](#stars-on-refined-grids)), also with one
  level, on the processor and the GPU, bit for bit. FUKA binaries start from a table too ([FUKA](fuka.md)). Not yet: LORENE data or the XCTS star with a
  table, Y_e and T in the `fields` output.

**Hot stars** (`eos::isentrope`, `Tov::solve_isentrope`; from Rust, not yet from a run file). A hot clump is
built at a constant specific entropy s and a uniform Y_e rather than at a constant temperature: s is fixed by the
centre, s = s(ρ_c, T_c, Y_e), from the table's `entropy` (k_B per baryon), and along it T falls with ρ. The slice
stops where T reaches the table's lowest temperature (SFHo: 0.1 MeV, between 2 × 10⁷ and 7 × 10⁸ g/cm³ for clumps
with ρ_c = 10¹¹ g/cm³); a hot star has no zero-pressure surface inside a table, so its surface is a choice: that
density or a higher one. The rest masses hardly depend on it (0.1 % between 6 × 10⁷ and 2 × 10⁸ g/cm³ at
T_c = 2.6 MeV), the radii do (400 and 388 km). This reproduces the minimum bound masses of Cheong & Rosswog (2026):
"bound" there means in hydrostatic equilibrium; a clump with the same ρ_c, T_c and Y_e but less mass cannot hold
itself together. SFHo: `https://stellarcollapse.org/~evanoc/Hempel_SFHoEOS_rho222_temp180_ye60_version_1.1_20120817.h5.bz2`
(321 MB compressed, SHA-256 of the `.h5` 82a4acd670189917800567f6b75bb2a3605f6ae7f9068215a1eec0acf924cb3d).

Tables are large (LS220: 242 MB) and are not part of the repository; download one from stellarcollapse.org. For
example LS220 (`https://stellarcollapse.org/EOS/LS220_234r_136t_50y_analmu_20091212_SVNr26.h5.bz2`, 169 MB
compressed, SHA-256 of the `.h5` d8c4d4f1315942a663e96fc6452f66d90fc87f283e0ed552c8141d1ddba34c19), the tables'
licence is CC BY-NC-SA 3.0.

What the software checks for you:

| Test | Result |
|---|---|
| Interpolation and inversion, synthetic ideal-gas table (p = (Γ − 1)ρε, ε = a T e^{Y_e}: ln p and ln ε linear in the table's variables) | p, ε, T(p), T(ε) to round-off (at most 8 × 10⁻¹⁵) over 150 states across the table |
| Its recovery against the Γ-law's (Newton on p) | 192 states up to v = 0.99: within 4.4 × 10⁻¹⁰ |
| β-equilibrium of a model with a known Y_e(ρ) | exact at the density nodes (2 × 10⁻¹⁶) |
| The stellarcollapse.org layout written and read back | equal at the nodes to the unit conversions' round-off (2 × 10⁻¹²) |
| Y_e across the edge of a refined box (two levels, flat space) | ∫ D Y_e d³x conserved to 2.5 × 10⁻¹⁴ with refluxing (D, S_i, τ to 6 × 10⁻¹⁴), 8 × 10⁻⁵ without; a uniform Y_e stays uniform to 5 × 10⁻¹⁶ |
| A star of a synthetic table (cold polytrope K = 100, Γ = 2 with a thermal part) on two levels, spacetime fixed, to t = 2 | M = 1.400, central density within 8.1 × 10⁻⁴, rest mass and ∫ D Y_e to 4 × 10⁻⁶ |
| A star through a run file (`[fluid.eos]`, one level) | the keys checked (table read, ranges, refusals); h = 0.8, central density within 0.9 % to t = 2 |
| LS220 (stellarcollapse.org; `NR_EOS_TABLE=… cargo test … real_table -- --ignored`) | read in 0.2 s; TOV M = 1.50 M_☉, R = 12.6 km at 8 × 10¹⁴ g/cm³; 138 recoveries (ρ 10⁹ … 8 × 10¹⁴ g/cm³, T 0.05 … 50 MeV, Y_e 0.05 … 0.45, v up to 0.8) within 3.2 × 10⁻¹²; a 1.50 M_☉ star on two levels, spacetime fixed, to t = 3: central density within 8.3 × 10⁻⁴ |
| Hot stars at constant entropy and Y_e, SFHo (stellarcollapse.org; `NR_EOS_TABLE=… cargo test … sfho_hot_stars -- --ignored`), against Cheong & Rosswog 2026 (arXiv:2612.07422) | ρ_c = 10¹¹ g/cm³, Y_e = 0.05, T_c 1.0 to 5.0 MeV: rest masses 0.260 to 3.862 M_☉, within 0.5 % of their twelve values except at 1.0 MeV (0.260 against 0.25); smallest rest mass of their scan 0.2601 M_☉ against their ≈ 0.254; T_c = 2.6 MeV: 1.3264 M_☉, 400.5 km against 1.3244 M_☉, 387 km |
| GPU (emulated; on the card still to run) | the table's device functions give the processor's values bit for bit, also compiled as C++ (GF16, 1056 values); a table star on two levels, coupled and Cowling (GF17), and Y_e across a refined box with refluxing (GR23), every value equal, D Y_e, Y_e and T included |

## Higher-order numerics

*Since release 0.9 (roadmap 5d), on the processor and the GPU, on one level and on refined grids.*

The default scheme is robust and simple, and it is second order at best: the MC limiter flattens every smooth
maximum, and HLLE smears contact discontinuities, where the density jumps but the pressure doesn't. A neutron-star
merger has plenty of both, so the software offers the schemes the merger codes use, chosen in the run file:

```toml
[fluid]
reconstruction = "wenoz"   # "mc" (default), "wenoz", "ppm" or "mp5"
riemann = "hllc"           # "hlle" (default) or "hllc"
positivity = true          # the positivity-preserving limiter (default false)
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
10⁻¹³ of what they hold). Away from the surface it does nothing. In one dimension every Runge–Kutta stage is a
convex combination of such steps, so there D stays positive without the atmosphere floor having to act. In three
dimensions the software, like WhiskyTHC, applies the one-dimensional test face by face: each face may take up to half
of a cell's D, and a cell's six faces together up to three times it, so positivity is no longer guaranteed. The
limiter then reduces negative densities rather than excluding them (Radice et al. 2014 found it prevents them "to a
reasonable extent"), and the floor still acts where it does not suffice. Only the one-dimensional case is tested.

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

## Atmosphere

*The options since release 0.9, on the processor and the GPU, on one level and on refined grids.*

A finite-volume code can't hold true vacuum: the density and pressure would be zero, and the primitive variables
can't be recovered from zero conserved ones. So outside the stars there's an artificial atmosphere, a floor density
`rho_atm` with the fluid at rest. A cell whose D falls to within a factor 100 of the floor is reset to that
atmosphere, and the recovery of the primitive variables has two fallbacks for the low-density cells where Newton's
method finds no pressure: below 10⁴ `rho_atm` such a cell becomes atmosphere, below 10⁶ `rho_atm` it keeps its D and
S and takes a cold pressure instead (the "cold recovery"). This is the treatment of BAM (Thierfelder, Bernuzzi &
Brügmann 2011, arXiv:1104.4751, sec. IV.C, with their threshold of 100), and it is still the default.

**Why the floor matters on a large grid.** The atmosphere carries rest mass. At `rho_atm = 1e-10` the coarse
binary-neutron-star benchmark, with its outer boundary at about 1050 M☉ (1560 km), holds 0.95 M☉ of atmosphere,
almost a third of the stars' 3.25, nearly all of it far from the stars, and the fluid observer's rest mass includes
it. The merger codes use far lower floors: GR-Athena++ takes ρ_atm between 10⁻¹³ and 10⁻¹⁸ of the initial maximum
density (Cook et al. 2023, arXiv:2311.04989, sec. 3.5; Daszuta & Cook 2024, arXiv:2406.05126, sec. 1.3); AthenaK ran
this very binary at ρ_atm = 1.28 × 10⁻²¹, about 10⁻¹⁸ of it (Fields, Zhu et al. 2024, arXiv:2409.10384, sec. 6).

**Why a lower floor used to fail.** At `rho_atm = 1e-11` the binary's runs on a coarse grid stopped after a time
unit or two, at 10⁻¹² and below in their first step. Every failure we found (about 43 000 of them, in runs of the imported binary on one level at h = 1 with floors
from 10⁻¹⁰ to 10⁻¹⁶, with the default numerics and with WENO-Z, HLLC and the positivity limiter) was the same kind
of cell: in the stars' surface layer, moving at v ≈ 0.12 to 0.14, with an energy τ smaller than its motion alone
needs, τ < D(W − 1). Its internal energy would be negative, so no pressure fits. Truncation error does this at a
cold star's surface, where the internal energy is a few ten-thousandths of the kinetic energy. These cells have the
star's densities, D from 10⁻⁹ up to 10⁻⁵ (one per cent of the maximum on that coarse grid), not the floor's. The
fallbacks were tied to the floor, at 10⁴ and 10⁶ `rho_atm`, so a lower floor shrank them below those densities, and
the first such cell stopped the run. With the higher-order numerics there are far fewer of them (at
`rho_atm = 1e-11`, 12 in ten time units, against 14 000 in the 2.25 the default numerics lasted), so those runs got
down to 10⁻¹⁴, but at 10⁻¹⁶ they failed too, in the first step.

**The options.** Under `[fluid.atmosphere]`, with the floor itself, `rho_atm`:

```toml
[fluid.atmosphere]
rho_atm = 1e-10              # the floor density (default 1e-10; [initial_data] rho_atm in format 2)
threshold = 100              # D at or below this × rho_atm(x): reset to the atmosphere at rest (default 100)
reset_below = 1e-6           # a failed recovery with D below this density becomes atmosphere (default 1e4 rho_atm)
cold_below = 1e-4            # ... below this one takes the cold recovery (default 1e6 rho_atm)
pressure_floor = 1e-22       # the recovery's lowest pressure (default 1e-16)
profile = { r0 = 60.0, power = 3 }   # rho_atm(r) = rho_atm (r0/r)^power beyond r0 (default: none)
failed_recovery = "keep_density"     # below reset_below: "keep_density" (default since 0.10) or "atmosphere"
```

- `reset_below` and `cold_below` give the fallbacks as densities of their own, so they stay where the star's
  surface needs them whatever the floor. The values above are the ones a run at `rho_atm = 1e-10` had all along.
- `pressure_floor` is the lowest pressure the recovery's Newton iteration may reach. Its default, 10⁻¹⁶, is the
  atmosphere's own pressure at `rho_atm = 1e-10` for Γ = 2 (the Γ-law atmosphere is cold, ε = 10⁻⁶), so below that
  floor a cell near the atmosphere couldn't be recovered at all and was simply reset. Set it to the atmosphere's
  pressure, (Γ − 1) × 10⁻⁶ × `rho_atm`, and those cells evolve.
- `profile` lowers the floor with the distance r from the origin (on one level, from the grid's centre):
  `rho_atm` within `r0`, `rho_atm` (r0/r)^power beyond, as the Einstein Toolkit's GRHydro does with
  `atmo_falloff_radius` and `atmo_falloff_power`. A power above 3 keeps the atmosphere's mass finite however large
  the grid; with a power of 3 it grows only with the logarithm of the grid's size.
- `rho_floor` (*new in 0.10*) bounds the profile below: beyond `r0` the floor is max(`rho_atm` (r0/r)^power,
  `rho_floor`). With a tabulated equation of state `rho_floor = "table"` takes the table's lowest density, as Wen et
  al. 2026 (arXiv:2605.30548, eq. 4) write ρ_atm = max(ρ* (r*/r)⁶, min ρ_EOS). With a table, a profile that falls
  below the table's lowest density inside level 0 (at its farthest corner) and has no `rho_floor` is refused: the
  equation of state would be evaluated off its edge there. Default: no bound, as before.
- `temperature_power` (*new in 0.10*, a table only) lowers the atmosphere's temperature with the profile:
  T_atm (r0/r)^temperature_power beyond `r0`, never below the table's lowest temperature (Wen et al. 2026, eq. 6,
  with 0.4). `[fluid.eos] atm_temperature` is T_atm within `r0`. The atmosphere's pressure, the cold recovery and
  the keep-density correction all take the local temperature. Why: at fixed T a table's trapped photons give
  ε_rad = 4σT⁴/(cρ), which grows without bound as the floor falls. Default: T_atm everywhere.

```toml
[fluid.atmosphere]                     # the paper's atmosphere (Wen et al. 2026, eqs. 4 and 6)
rho_atm = 9.99e-14                     # rho* = 6.17e4 g/cm³
profile = { r0 = 50.11, power = 6.0 }  # r* = 74 km
rho_floor = "table"
temperature_power = 0.4                # with [fluid.eos] atm_temperature = 0.01 (T* in MeV)
```

  Both are the same operations on the processor and the GPU (`fl_atm_rho`, `fl_atm_lt`), bit for bit; files
  without the keys give the numbers they gave before and keep their checkpoint identities.
- `threshold` is the factor of the reset. GR-Athena++ uses 1, BAM 100.
- `failed_recovery` (*since 0.9.3; default `"keep_density"` since 0.10*) says what a failed recovery below
  `reset_below` gives. `"atmosphere"`, the default of the releases before 0.10, resets the cell to the atmosphere at
  rest and so deletes its rest mass. `"keep_density"` keeps D and corrects the rest of the state, as RePrimAnd does for what its authors call "typical harmless" violations (a star's
  surface moving through vacuum; Kastaun, Kalinani & Ciolfi 2021, PRD 103, 023018, sec. III.A). The specific internal
  energy goes to its minimum (the cold recovery's pressure at ρ = D/W), and the velocity comes from S and D alone,
  u = Wv = |S|/(D h), with W at most 10. τ, the quantity that was too small, is not used. At the end of the step S
  and τ are recomputed from these primitives and D is left exactly as it was. The cell's energy rises to what its
  motion needs, and its rest mass stays on the grid. GR-Athena++'s PrimitiveSolver also raises τ to its cold floor
  and leaves the other variables untouched (Cook et al. 2023, app. A). The other way to keep D: set `reset_below`
  below the floor's threshold (100 `rho_atm`), and every such failure takes the cold recovery, which keeps D, S and
  τ and changes only the primitives. The comparison is under [Interventions](#interventions).

  *Since 0.10 `"keep_density"` is the default* (a breaking change of the numerics, the Author's decision of 17 Dec
  2026, after the merger benchmark's coarse run: the rest mass lost to the merger 275 times smaller,
  `studies/neutron-star-merger/results/README.md`). A run file without the key gives different numbers from 0.9;
  `failed_recovery = "atmosphere"` gives the earlier treatment bit for bit. Checkpoints: a run file without the key
  that resumes a checkpoint started before 0.10 (a 0.9 checkpoint, which had no other default) continues with
  `"atmosphere"`, the treatment it was started with, and says so in the log; `roemer run --from` (a branch) takes
  the run file's treatment, the new default. With the magnetic field (`[fluid] mhd = true`) the default stays
  `"atmosphere"` and `"keep_density"` is refused: the magnetised recovery has no such correction yet.

  With a tabulated equation of state (*since 0.10*) the correction is the same at the cell's own Y_e: ε and p of the
  table at ρ = D/W, the atmosphere's temperature (`[fluid.eos] atm_temperature`, default 0.01 MeV, clamped into the
  table; the same temperature the cold recovery and the atmosphere take) and Y_e = (D Y_e)/D. D Y_e is kept with D, so the cell
  keeps its lepton number, and its temperature becomes the atmosphere's. The table's recovery (Palenzuela et al.,
  with ε held inside the table) rarely fails, though: a surface cell with too little energy is usually recovered at
  the table's lowest temperature instead, and one whose |S| was capped recovers with W of order 10⁵ and meets the
  floor. So with a table this option seldom acts.

Leave the keys out and you get the treatment of earlier releases, operation for operation, so existing runs and
their checkpoints are unchanged. The GPU applies the same rules in the same order (test GF15).

**What it does on one level.** The imported binary (`kind = "lorene"`, 61³ points at h = 1, coupled to Z4c) to
t = 10, with each floor, the default numerics (MC–HLLE) and WENO-Z with HLLC and the positivity limiter. "Fixed
fallbacks" means `reset_below = 1e-6` and `cold_below = 1e-4`:

| Floor, numerics | Outcome | Rest mass, change to t = 10 | Hamiltonian constraint at t = 10 |
|---|---|---|---|
| 10⁻¹⁰, MC–HLLE | runs | −2.0 × 10⁻³ | 7.37 × 10⁻⁵ |
| 10⁻¹¹, MC–HLLE | stops at t = 2.25 (a surface cell at D = 1.1 × 10⁻⁵) | | |
| 10⁻¹² … 10⁻¹⁶, MC–HLLE | stops in the first step | | |
| 10⁻¹³ and 10⁻¹⁶, MC–HLLE, fixed fallbacks | runs | −2.0 and −1.7 × 10⁻³ | 7.37 and 7.36 × 10⁻⁵ |
| 10⁻¹⁰, WENO-Z | runs | −9.0 × 10⁻⁵ | 7.31 × 10⁻⁵ |
| 10⁻¹¹, 10⁻¹², 10⁻¹³, 10⁻¹⁴, WENO-Z | runs | −1.1 × 10⁻⁵, −1.2 × 10⁻⁶, −1.3 × 10⁻⁷, −2.0 × 10⁻⁸ | 7.30 × 10⁻⁵ |
| 10⁻¹⁶, WENO-Z | stops in the first step | | |
| 10⁻¹⁶, WENO-Z, fixed fallbacks | runs | −8.7 × 10⁻⁹ | 7.30 × 10⁻⁵ |

The largest density at t = 10 is the same to five digits in every run of one scheme (9.4107 × 10⁻⁴ with MC, 9.5105 ×
10⁻⁴ with WENO-Z). Two things stand out. With WENO-Z the rest mass the stars lose falls tenfold with every factor
ten in the floor: at 10⁻¹⁰ it is mostly the reset of the stars' thin outer layer below 100 ρ_atm, not a numerical
loss. With MC–HLLE on this coarse grid the loss is the scheme's own, whatever the floor.

**What it does on a large grid.** The coarse benchmark file of `studies/neutron-star-merger` (seven levels, finest
spacing 0.375, outer boundary at 1056), on the processor to t = 12, at the old floor and at two new settings, all
with the fallbacks at the densities above. (These runs used η = 0.2 for the Gamma driver; with the default η = 2 that
file stops in its second coarse step at any floor: η times the coarsest step must stay at or below 2, which run
files are now checked for. The study's README has the details and the choice η = 0.25.)

| | ρ_atm = 10⁻¹⁰ | 10⁻¹⁶, `pressure_floor = 1e-22` | 10⁻¹³ with `profile = { r0 = 60, power = 3 }` |
|---|---|---|---|
| atmosphere's rest mass at t = 0 | 0.95167 | about 10⁻⁶ | about 10⁻⁶ |
| total rest mass at t = 0 (the stars hold 3.24801) | 4.19968 | 3.24801 | 3.24801 |
| change of the total to t = 12 | −2.6 × 10⁻⁴ | −3.0 × 10⁻⁷ | −7.3 × 10⁻⁷ |
| ρ_max at t = 12 | 9.53666 × 10⁻⁴ | 9.53666 × 10⁻⁴ | 9.53666 × 10⁻⁴ |
| Hamiltonian constraint at t = 12 (rms, common region) | 7.75 × 10⁻⁵ | 7.74 × 10⁻⁵ | 7.74 × 10⁻⁵ |

At the old floor the atmosphere held almost a third as much rest mass as the stars; at either new setting it holds
a millionth of a solar mass, and the stars themselves evolve the same way (ρ_max equal to six digits, the
constraint to 0.1%). A flat floor of 10⁻¹⁶ is the simpler choice and the one the benchmark files now use; the
profile is there for when you want a higher floor near the stars and a negligible one far out.

## A star in a run file

In practice, you'll usually set up a star in a run file. This one evolves the standard test star to
t = 1000 with the spacetime evolving alongside the fluid:

```toml
format = 3
[grid]
spacing = 0.5
points = 49            # the box must hold 1.2 times the star's isotropic radius
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 1.28e-3
[evolution]
t_end = 1000.0
cowling = false        # true: the spacetime stays fixed
[fluid.atmosphere]
rho_atm = 1e-10
[[observe]]
kind = "fluid"         # t, rho_c, rho_max, rest_mass, alpha_c
every = 1.0
[[observe]]
kind = "constraints"
every = 10.0
```

`roemer check` describes the file, and `roemer run` writes the series into one HDF5 file and checkpoints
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

Reference values for this star with the spacetime fixed: F-mode 2.686 kHz and first overtone H1 4.549 kHz, from the linear equation of
its radial modes (`benchmarks/tools/tov_cowling_modes.py` solves it; no simulation). Values in the literature differ from it by up to 0.7%:
2.701 and 2.696 (Font et al. 2002, Table I, nonlinear codes), 2.684 (arXiv:1011.3010, a 3D code; it cites 2.706, which this guide used before). Coupled to Einstein's equations: F-mode 1.458 kHz (arXiv:1011.3010).

| Grid spacing h | F, spacetime fixed | H1, spacetime fixed | F, coupled to Z4c |
|---|---|---|---|
| 0.5 | 2.567 kHz (−4.4%) | 4.271 kHz (−6.1%) | 1.457 kHz (−0.1%) |
| 0.375 | 2.624 kHz (−2.3%) | 4.362 kHz (−4.1%) | 1.472 kHz (+1.0%) |
| 0.25 | 2.686 kHz (0.0%) | 4.463 kHz (−1.9%) | — |

The fixed-spacetime frequencies rise towards the reference values as the grid is refined, and
at the finest grids the F-mode is within 1% in both cases, as for the established 3D codes (2.684 and 1.440 kHz as
measured in arXiv:1011.3010). With CCZ4 instead of Z4c (`[evolution] formulation = "ccz4"`), the coupled star at
h = 0.5 gives F = 1.439 kHz (Z4c: 1.457), so the two formulations agree within the truncation error of the
grid.

These uniform-grid values come from the spectrum of a small excitation by the truncation error; that the F-mode at h = 0.25 equals the reference is
partly luck, since the three values do not yet level off. The convergence test excites the mode on purpose, on two refinement levels, and fits F and H1
together over five periods: 2.360, 2.617 and 2.671 kHz at finest spacing 1, 0.5 and 0.25, second order, extrapolated 2.685 kHz (see
[Validation](validation.md)). Two things bias such a measurement: over a few periods the overtones pull a fit of one sinusoid (0.55 % low over two periods), and the
reference must be this star's linear mode.

## When the star collapses to a black hole

An unstable star pushed inward collapses: the lapse falls towards zero at the centre, an apparent horizon
appears, and the matter disappears into it. The moving-puncture gauge handles the spacetime on its own, but the
fluid needs help. Right next to the centre of the young black hole the metric changes by a factor of ten or more
from one grid point to the next, and a fluid state that is fine at its own point moves faster than light when
the scheme puts it on the face between two points. Those fluxes are not numbers, and the run used to stop a few
M after the horizon formed. That's where the problem starts: the spacetime itself was still well behaved (lapse
about 0.04 at the centre, no large fields).

The software uses the standard remedy, called hydro-excision. Once a `horizon` observer has found an apparent
horizon, the fluid inside it wherever the lapse is below `excision_lapse` (under `[fluid]`, default
0.2; release 0.7 named it `[evolution] fluid_excision_lapse`, which is still read) is held at the atmosphere: there it neither moves nor acts as a source for the spacetime. Inside the
horizon, a point whose primitive variables can't be recovered (matter rushing into the emptied core) is reset
to the atmosphere too, instead of stopping the run, as GR-Athena++ does (Daszuta & Cook 2024,
arXiv:2406.05126). The threshold
0.2 is the one AthenaK uses for neutron-star mergers, also with Z4c (Fields et al. 2025,
arXiv:2409.10384). Thierfelder, Bernuzzi, Hilditch, Brügmann & Rezzolla (2011, Phys. Rev. D 83, 064022, arXiv:1012.3703; not the binary paper of Thierfelder, Bernuzzi & Brügmann cited elsewhere) collapsed this very star with and without
setting the matter to the atmosphere well inside the horizon and saw no difference. The horizon is needed as
well as the lapse because, in a collapse, the lapse at the centre falls below 0.2 long before any horizon exists
(at t ≈ 37 against 55 in the collapse run of Study 2, `collapse_vm001_h025_box12`), and the star must not be touched then.

The excision itself changes nothing outside the horizon. But the resets described below ("Just outside the
horizon") also act outside it, and without any horizon: a run is the same bit for bit as without them only where
neither the excision nor those resets act. The log and the output's attribute `fluid_excision` say when it first acted. The rest mass inside
the horizon is removed from the grid, which is what happens anyway as the matter falls in.

**Finding the horizon in time.** The excision can only act once the horizon has been found, and a fluid left alone
near a young black hole fails within some ten M (Study 2: 7 to 13 M after the horizon formed, for a black hole of
1.45; twice that for a merger's remnant). A `horizon` observer that searches every 24 M can find it that much too
late. So on refined grids it searches more often once a collapse is under way: when the lapse at its centre has
fallen below `fast_below_lapse` (default 0.3), the next search comes after `fast_every` (default a quarter of
`every`, at least one coarse step) instead of `every`. The lapse at the centre falls below 0.3 well before a horizon
exists (in these gauges the horizon appears when the central lapse is about 0.05 to 0.1), so the searches are
frequent by the time it forms. `fast_below_lapse = 0` keeps the plain `every`. The search changes nothing until it
finds a horizon, so before that the run is the same bit for bit.

**Cells under a finer box.** With mesh refinement the coarse boxes go on evolving their cells under the finer
boxes (Berger–Oliger), and after the finer boxes' steps the restriction replaces them with the mean of the fine
cells. When a star collapses, a coarse box sees the shrinking core as a cell or two; its own step there can give a
state whose primitive variables can't be recovered (or NaN) while the finer boxes are fine. That value is about to
be discarded, so on refined grids a failed recovery in a cell at least four cells inside a finer box's active region
is reset to the atmosphere instead of stopping the run. The four cells keep the reset away from everything the finer
box reads from its parent in the stage the reset happens (its ghost cells' prolongation and the widest reconstruction
stencil): in a test where the central covered cell is made NaN, every value of every box after the step equals that
of the run without the NaN, bit for bit. The margin does not isolate a reset at the edge of the covered region,
though: a child reads its parent again after the parent's three stages, and within those a reset spreads by up to
two cells per stage (MC) or three (the other reconstructions). With a NaN in a covered cell right at the margin's
edge the independent review of 16 Dec 2026 measured, after one step of the unstable star on two levels coupled to
Z4c, changes in the child of up to 2.6 × 10⁻⁵ of D (MC) and 1.1 × 10⁻⁵ (WENO-Z, HLLC and the limiter), in the parent
up to 9.9 × 10⁻⁵ and 2.7 × 10⁻⁵: small, but not bit for bit. A wider margin (about 7 cells with MC, 10 with the
others) would need the benchmark and the GPU tests repeated and is planned for after 0.9. A failure that none of
the rules in this section covers still stops the run (every rule that acts is counted: "Interventions" below). The log says when this first happens ("a failed recovery in cells
covered by a finer box, reset to the atmosphere"), the progress lines count the resets, and the output keeps the
count as the attribute `covered_resets`. The Einstein Toolkit's GRHydro does the same: its check of failed recoveries
skips the points Carpet restricts from a finer level ("Even with mesh refinement, this point is not restricted from
a finer level, so this is really an error"; Mösta et al. 2014). GR-Athena++ and AthenaK evolve only the finest block
at each place, so they have no such cells (Stone et al. 2020).

This is what stopped the coarse merger benchmark at t = 4782, as the remnant collapsed: a NaN in box (1, 0), the
level of spacing 12, at (−18, 6, −6), deep under the levels of spacing 6 to 0.375 (see the study's README).

**Just outside the horizon.** The black hole grows as it swallows the remnant's matter, and the cells just outside
its horizon are in the strong field: there the lapse is barely above the excision lapse and √γ is tens. The medium
merger benchmark stopped at t = 3960, 536 M after the horizon was found, with a failed recovery at r ≈ 1.98 from the
centre (horizon radius 1.270), lapse 0.2018, √γ = 41. With the excision on, a failed recovery where √γ > 30 (several
times anything in a neutron star) or within 1.2 times the latest horizon's radius is now reset to the atmosphere
instead of stopping the run. This reset is the software's own choice, without a precedent we know of. IllinoisGRMHD
has a similar test, but uses it differently: where ψ⁶ (√γ) exceeds its `Psi6threshold` "we assume we're inside the
horizon in the primitives solver, and certain limits are relaxed or imposed", which changes only its limits on the
momentum and the pressure. A failed recovery there gets a cold-pressure fix, and if that fails too the run stops,
inside the horizon as well; IllinoisGRMHD never turns such a cell into atmosphere. Two consequences need saying.
The √γ test needs no horizon: once the excision is on, √γ > 30 alone is enough, whether or not a horizon has been
found (the log line names both criteria). And between 1 and 1.2 horizon radii the cells lie outside the horizon, so
matter removed there changes the exterior and violates the constraints where the violation can travel outwards. The
resets are counted, and since 0.9.1 so is the rest mass they remove ("Interventions" below). The log says when this first happens ("a failed recovery in the strong field near the
horizon"), the progress lines count the resets, and the output keeps the count as the attribute
`strong_field_resets`. A failure that none of these rules covers still stops the run. The excised radius follows every
later horizon find, and only grows: a search that finds a smaller horizon, or none, leaves it as it was. Checkpoints
keep the largest radius (the output's attribute `excision_radius`, since 0.9), so a resumed run excises the same sphere
as one run straight through; checkpoints of earlier builds lack it and resume from the radius last found. There are no new keys; a
run without such a failure is the same bit for bit.

**Following the hole.** A black hole formed from a merger's remnant need not stay where it formed: on the medium
benchmark the lapse minimum moved 0.75 along y within 540 M of the horizon's appearance. The `horizon` observer
therefore searches about the centroid of the horizon it found last (its `centre`, default the grid centre, only
for the first search), and the excised region is a sphere about that centroid, its radius the largest horizon
radius found so far. The log says when the excised region grows or moves, and the output's attribute
`horizon_centres` keeps the centres (so a resumed run goes on from them). Since 0.9.1 the boxes that follow the
stars (`follow`, `[grid.chains]`) follow the hole too once a horizon has been found: the tracked star nearest to its
centroid is replaced by the centroid (with `follow`, the boxes go to the centroid), so that the finest boxes stay
on the black hole instead of following the centre of rest mass of the matter left over (review 1.12; the log says
"the finest boxes follow the horizon's centroid from here"). Before a horizon is found nothing changes. Before release 0.9 both stayed at the
grid centre, and the medium benchmark stopped with the spacetime NaN at a point 1.78 from the drifted hole's centre,
inside its horizon (radius 1.86), but 2.33 from the grid centre: outside the excised sphere and outside the resets
described above.

**Fluxes and recoveries next to the black hole.** Three more things keep a NaN from being made there, or from
travelling unseen (release 0.9). A cell's state that is subluminal at its own centre can be faster than light in
the metric averaged to the face with its neighbour nearer the hole, where √γ changes by a factor of several from
cell to cell; the face's flux was then NaN. Now a face flux that is not finite is zero, as BAM sets "the numerical
fluxes to zero whenever the velocity becomes larger than the speed of light" (Thierfelder, Bernuzzi & Brügmann
2011, Phys. Rev. D 84, 044012, arXiv:1104.4751, sec. IV.D). This applies to every face, at any density and lapse, not
only next to the hole: a degenerate state inside a star would also lose the pressure on that face. Since 0.9.1 these
faces are counted, and the log names the first one's position ("Interventions" below). Conserved variables that are not finite are a failed recovery: before,
inside a collapse (lapse below 0.2) the recovery's cold fallback returned NaN primitives as a success, and they
reached the spacetime as its source, so the spacetime went NaN and the run stopped only where the resets above no
longer apply, just beyond 1.2 times the horizon's radius. And the cold fallback (surface layers below `cold_below`,
or inside a collapse) caps its velocity at a Lorentz factor of 10, IllinoisGRMHD's `GAMMA_SPEED_LIMIT`: before, a
state that failed with |S| near τ + D moved with W of several hundred, and its stress-energy, D h W, was hundreds of
times the cell's energy. Where a cell's metric itself is not finite, the run now stops there, whatever the excision
or the resets would do, and the physical metric the fluid sees takes χ no smaller than 10⁻⁶ (the floor the Z4c
right-hand side uses; Brügmann et al. 2008, sec. II.C: χ "consistently replaced … by max(χ, ε) … wherever divisions
by χ occur"). A finite flux, a finite state and a recovery that converges are unchanged bit for bit.

## Interventions

*Since release 0.9.1.* Every rule above that changes the fluid is counted, with the rest mass it adds or removes, so
that a run can say where its rest mass went. The 0.9 merger benchmark lost about 10⁻³ of its rest mass by the merger
and its outputs could not tell which rule, or the outer boundary, took it (the independent review of 16 Dec 2026).

The rest mass M = Σ D h³ over the composite grid (every box's cells that no finer box covers) changes only where
something replaces the conserved variables. Each such thing is a term of its budget:

ΔM = −outflow + Σ interventions + regrid (+ a remainder at round-off).

| Term | Column | What acts | Rest mass |
|---|---|---|---|
| covered-cell reset | `covered` | a failed recovery under a finer box (above) | none on the composite grid (the restriction replaces the cell) |
| strong-field reset | `strong_field` | a failed recovery where √γ > 30 or within 1.2 horizon radii | the cell's D replaced by the atmosphere's |
| excision | `excised` | inside the horizon where α < `excision_lapse`, or a failed recovery there | the matter falling in |
| τ ≤ 0 | `tau_nonpositive` | a cell with τ ≤ 0 above the floor's threshold, taken as atmosphere at any density | the cell's D |
| failure below `reset_below` | `reset_below` | a failed recovery with D below `reset_below` | the cell's D; none with `failed_recovery = "keep_density"` (D kept, S and τ recomputed) |
| cold recovery | `cold` | a failed recovery with D below `cold_below`: D and S kept, a cold pressure | none (the pressure changes) |
| cold recovery, α < 0.2 | `cold_collapsed` | the same at any density where the lapse is below 0.2 | none |
| momentum cap | `momentum_cap` | \|S\| ≥ τ + D capped just below; counted apart from what follows it (mostly a failed recovery, since a capped state needs W of order 10⁵, so the cell counts under that path too) | none (its D change is the following path's) |
| atmosphere floor | `floor` | D at or below the threshold (100 ρ_atm), or a recovered ρ below ρ_atm: density set to ρ_atm(x), velocity zeroed | the difference |
| outflow | `outflow` | matter crossing the faces of level 0's active region, positive outwards | minus it |
| regrid | `regrid` | boxes moved, merged or rebuilt (M after minus M before) | as measured |

How they are counted. The end-of-step recovery of every cell decides what the cell holds next; a reset (the rows
that give the atmosphere) counts where it changed the cell, the cold recovery and the cap count whenever they act.
Each counts only cells of the composite grid, except the covered-cell resets, whose cells are by definition under a
finer box. The recoveries at the Runge–Kutta stages are not counted (the attributes `covered_resets` and
`strong_field_resets` keep counting those, as before). Face fluxes set to zero (above) are counted at every stage in
`zero_fluxes`; both cells see the same zero, so they change no rest mass, and the log names the first one's position.

The restriction and the refluxing move rest mass between levels and keep it on the composite grid, so they have no
column: if they did not, the remainder would show it. On a small refined star with every path forced (the test
`the_rest_mass_budget_closes`, coupled to Z4c and in Cowling, a box moved) the remainder is about 10⁻¹⁴ of the rest
mass per coarse step. The GPU counts the same cells and sums the same values in the same order, so its budget equals
the processor's bit for bit (GPU test GF22). The counters only observe: a run's state is the same bit for bit as
without them.

Where to find them: the series `fluid_interventions` (one row at each output of the first `fluid` observer, the
interval since the row before; see [Output reference](outputs.md)), a line in the log the first time each path acts
("first cold recovery where the lapse is below 0.2 …"), and at the end of the run a summary in the log and in the
output's attribute `fluid_interventions`. Checkpoints keep the counters (the output's attribute
`fluid_budget_pending`), so a resumed run writes the rows of one run straight through.

**Keeping the rest mass of failed surface recoveries** (*since 0.9.3*). A small CPU analogue of the merger
benchmark (`studies/neutron-star-merger/runs/budget_analogue_cpu.toml`): two Γ = 2 stars on an orbit, the
benchmark's `[fluid]` settings, finest spacing 1, run to t = 300. Rest mass is given as a fraction of its initial
value:

| `[fluid.atmosphere]` | ΔM/M | interventions | outflow | of which `reset_below` | ρ_max at t = 300 | H (rms) at t = 300 |
|---|---|---|---|---|---|---|
| `reset_below = 1e-6` (today's default treatment) | −3.06 × 10⁻⁴ | −2.60 × 10⁻⁴ | −4.6 × 10⁻⁵ | −2.59 × 10⁻⁴ (1.4 × 10⁵ resets) | 3.6615 × 10⁻⁴ | 9.008 × 10⁻⁶ |
| `reset_below = 1e-15` (every failure takes the cold recovery) | −7.2 × 10⁻⁵ | −1.2 × 10⁻⁵ (τ ≤ 0) | −6.0 × 10⁻⁵ | none | 3.6628 × 10⁻⁴ | 8.976 × 10⁻⁶ |
| `reset_below = 1e-6`, `failed_recovery = "keep_density"` | −6.1 × 10⁻⁵ | −4.3 × 10⁻⁷ | −6.0 × 10⁻⁵ | 0 (4.0 × 10⁵ corrections) | 3.6627 × 10⁻⁴ | 8.990 × 10⁻⁶ |

The three runs agree on the stars: the maximum density matches to four digits at every time we checked (t = 40,
60, 100, 200, 300), and the constraint norms match to 0.2 %. None became unstable. The two variants that keep D
remove 20 to 600 times less rest mass through interventions. What they keep partly reaches the outer boundary
later, so the outflow grows by about 30 %. The cold recovery changes only the primitives. Its cells keep their
too-small τ, so some of them later meet τ ≤ 0 and are reset there. `keep_density` raises τ to the cold value,
which leaves almost nothing for those resets. The same cell is corrected again in many steps: at ε = 10⁻⁶ the Newton
recovery of the corrected state is at its round-off. That is why there are more corrections than resets. In 0.9.3
neither variant was the default, because both change a run's numbers; since 0.10 `keep_density` is (above). The
merger benchmark's coarse run with it lost 275 times less rest mass to the merger
(`studies/neutron-star-merger/results/README.md`).

## Stars on refined grids

*Since release 0.9 (roadmap 5f), on the processor and the GPU.*

A star wants fine cells where its matter is and coarse ones far away, where only the spacetime's waves travel.
Two stars of a merger want that twice, and the fine cells have to move with them. So the fluid runs on every box of
the refinement tree, the same boxes the black holes use: nested boxes about the centre, boxes that `follow` a star,
or one chain of boxes per star (`[grid.chains]`) that merge when the stars meet.

On refined grids the fluid lives on the **cells** of each box, between its grid points, while the spacetime stays
on the points. That is how GR-Athena++ does it (Cook et al. 2023, arXiv:2311.04989): the box edges lie on points of
the parent box, so every parent cell is exactly eight cells of its child, and that is what conservation across
levels needs. A cell takes its metric as the mean of its eight corners; a point takes the fluid's stress-energy as
the mean of its eight neighbouring cells. Each box keeps two layers of ghost cells inside its edges (four with the
higher-order reconstructions).

Stepping is Berger–Oliger, as for black holes: a box takes two steps for each step of its parent, the spacetime and
the fluid together with the third-order Runge–Kutta scheme of the one-level star. At every stage the box's boundary
points come from its parent (as for black holes) and its ghost cells from the parent's cells, interpolated linearly
in time and then with a limited linear slope in space. That prolongation is conservative, the eight children
averaging to their parent, and it can't make a density negative. After the two fine steps the parent cells under
the box take the mean of their children (restriction).

The slope is set by `[fluid] prolongation`. Since release 0.10 the default is `"mc"`: monotonized-central slopes
(the central difference, at most twice either one-sided difference, zero at an extremum), all three scaled down
together by one factor where needed so that no child lies outside the range of its parent cell and the parent's 26
neighbours. This is the conservative linear interpolation of AMReX (`mf_cell_cons_lin_interp_mcslope` in
`AMReX_MFInterp_3D_C.H`). Where the flow is smooth it takes the central slopes, so the children are second-order
accurate with a smooth error. `"minmod"`, the default before 0.10, is the prolongation of Athena++ (Stone et al.
2020; `ProlongateCellCenteredValues`, "calculate 3D gradients using the minmod limiter"). It takes the smaller
one-sided difference, a one-sided slope almost everywhere, and with the fifth-order schemes the coarse–fine
interface then converged at 1.45 instead of 2 (oblique wave through a refined box, see
[Validation](validation.md); with MC 2.21). Both are conservative and positive, and the change is Breaking: a run
file without the key gives different numbers on refined grids. `prolongation = "minmod"` reproduces the earlier
runs bit for bit, and a run that resumes its own checkpoint written with minmod continues with minmod, with a note
in the log.

D, S_i and τ are prolonged one by one. At the surface of a moving star a child cell can so get more momentum than its
energy allows, and then it has no density, velocity and pressure at all. With `"mc"` every child is therefore tried
with the primitive recovery. If one child of a parent cell fails, all the prolonged children of that parent take the
minmod slopes; if one still fails, they all take the parent's value. If one fails even then, they all go back to
the minmod values (*since 0.11*), and the recovery treats the failure by its own rules, as with `"minmod"`. The eight
children average to their parent in each case, and where every child recovers, as in smooth flow, nothing changes.
This isn't a guarantee: a fast, compact star at a box's edge can still stop the run, as it can with `"minmod"`.

The same prolongation fills D Y_e, the leakage's optical depths and the M1 radiation. The
staggered magnetic potential has a prolongation of its own (third order).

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
| A parent cell under a child's active cells made NaN, the central one (flat space with the spacetime fixed, and the unstable star coupled to Z4c; at the margin's edge the effect is small but not zero, see above) | reset to the atmosphere and counted; after each of three steps every value of every box equals the run without the NaN, bit for bit; a NaN in an uncovered cell still stops the run |
| The same collapse on four levels from h = 2 (the coarse levels see the core as a cell or two), WENO-Z, HLLC, the limiter, horizon searched every 8 | before: stops at t = 24.5 (NaN on level 0 next to the core); now completes to t = 45, horizon at t = 22 (every 2 once α_c < 0.3) or 24 (every 8), 40 or 24 covered cells reset (release candidate, 16 Dec) |

With the usual moving-puncture gauge the boosted star moves more slowly in the coordinates (0.41 by t = 5): the
Gamma driver's damping removes the shift that comes with the boost, and the coordinate speed depends on the shift.
That's the gauge, not the star, and the box follows it all the same.

A star on refined levels in a run file is a `tov` star with `levels > 1`:

```toml
format = 3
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
format = 3
[grid]
spacing = 1.0
points = 65
levels = 3
[grid.chains]
from = 1        # levels 1.. hold one box per star, following it; boxes merge when they meet
points = 33
[initial_data]
kind = "stars"
gamma = 2.0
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
[fluid.atmosphere]
rho_atm = 1e-10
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
trying out the machinery. For a real merger, start from a quasi-equilibrium binary imported from LORENE: the
chains then follow those stars in just the same way (see [Binary neutron stars](lorene.md)).

Two keys help with a merger. The chains have to sit inside the last single box above them, and that box is also
where they merge once the stars come close; `common_points` (under `[grid.chains]`, with `from` of 2 or more) gives
that common region its own size, so the coarser boxes can stay small. And the `waves` observer works for stars as
it does for black holes: Ψ₄'s modes on spheres about the grid centre, each taken on the finest box that holds the
sphere. The spheres should lie well outside the matter, where only the thin atmosphere is left.

What isn't there yet: adaptive refinement with fluids, and XCTS stars on more than one level.

### Refined stars on the GPU

`[device] kind = "gpu"` runs stars on refined grids on the graphics card too, through `roemer`, and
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

```rust,no_run
# fn evolve(mut ft: numerical_relativity::hydro::fluid_tree::FluidTree, steps: usize, dt: f64) -> Result<(), String> {
use numerical_relativity_gpu::GpuFluidTree;
let mut g = GpuFluidTree::new(&ft)?;      // ft: a FluidTree as on the processor
for _ in 0..steps { g.step(dt)?; }
g.download_into(&mut ft)?;               // every box's spacetime, time history and fluid
# Ok(())
# }
```

`roemer check` gives the card's memory for such a run. Per point of the boxes it's about 2.8 kB coupled to Z4c
(the spacetime with the fluid's stress-energy, its Runge–Kutta states and the parent's states for the boundary
points, then the fluid on the cells with its metric, states and flux registers) and 0.9 kB with the spacetime
fixed. On a 24 GB card that's around 8 million points coupled, for example two stars with chains of 97³ boxes on
three levels below a 129³ root.
The magnetic field, a table's Y_e and temperature, and M1 neutrinos add their own buffers (M1 alone about 1.2 kB
per cell with its registers and work arrays); `roemer check` counts each of them, the table and the driver's
context, at the start and after the chains' boxes merge. `[device] out_of_core = "auto"` shares the work arrays
between the boxes and, if that is not enough, keeps the coarse boxes in host memory (see
[GPU and out-of-core](gpu.md#refinement-trees-larger-than-the-card)).

These are the GPU's checks (`fluid_tree` tests of the GPU crate), each comparing every value with the processor:

| Test | What it covers |
|---|---|
| GF6 | a static star on three levels, coupled to Z4c and with the spacetime fixed |
| GF7 | a boosted star whose finest box follows it and moves |
| GF8 | a blob crossing a box edge, with and without refluxing (the conserved totals too) |
| GF9 | the excision acting on two levels |
| GF10 | the refined collapse, past the horizon's formation (a long test) |
| GR11 | run files on the GPU, straight and stopped and resumed: a following star, and two stars with chains, both with tracers |
| GF12 | every higher-order scheme (16 combinations) on three levels with the spacetime fixed, one per reconstruction coupled to Z4c, and a boosted star followed with WENO-Z, HLLC and the limiter |
| GF14 | a SLy star (piecewise polytrope with a thermal part) on two levels, coupled to Z4c and with the spacetime fixed |
| GF16 | a NaN in a covered cell (two levels, coupled, WENO-Z, HLLC and the limiter): the same resets, counted the same |
| GR15 | imported LORENE data (a synthetic data set) on two levels from a run file, with tracers, straight and stopped and resumed |
| GF18–GF20, GR24 | the magnetic field (since 0.10): see [Magnetic fields](magnetic-fields.md#on-the-gpu) |
| GR34–GR36 | out-of-core (since 0.10, see [GPU and out-of-core](gpu.md#refinement-trees-larger-than-the-card)): the frontier physics (table, M1, the field, coupled) on three levels whose chain boxes move and merge, in-core and with every box on the card, a mixed plan and every box in host memory; the memory estimate against what the card allocates; the frontier combination from a run file with the key, straight and resumed |

On one level, GF11 (in the `fluid` tests) does the same for all 16 combinations with the spacetime fixed, one per
reconstruction coupled to Z4c, and a slab running into the atmosphere where the positivity limiter acts. Without a
card, `cargo test --release -p numerical-relativity-gpu --features emulate -- schemes_match` runs both.

## Tracer particles

*Since release 0.9 (roadmap 5l).*

The fluid is a field: it tells you how much matter is where, but not where a given piece of matter came from or
where it goes. Tracers answer that. They are massless markers carried along by the fluid, and each one keeps a
history: its position, the density and specific internal energy ε of the matter around it (ε, from the run's equation
of state, is the temperature proxy), its velocity, and whether that matter is unbound. That is what ejecta studies need (how
much matter leaves, how fast, how hot it was on the way out) and what shows mixing in a merger.

A tracer moves with the fluid's coordinate velocity, dx^i/dt = α v^i − β^i, with v^i the Eulerian velocity of
the equations above (the same combination that carries the rest mass through a cell face). The fluid, the lapse,
the shift and the metric are interpolated to the tracer **trilinearly** from the eight nearest values: cell
centres on refined grids, points on one level, always on the finest box whose active cells hold all eight.
Why not 4th order? The fluid itself is only piecewise linear with a limiter, and first order at the surface of a
star and at shocks, so a higher-order interpolant gains nothing there and overshoots: a negative density, or a
velocity in the atmosphere that isn't there. A trilinear value always lies between its eight neighbours.

Tracers step with **Heun's method** (second-order Runge–Kutta) on the states the evolution produces at its own
coarse steps: k₁ = V(tₙ, xₙ), a trial position xₙ + Δ k₁, k₂ = V(tₙ₊₁, trial), then xₙ₊₁ = xₙ + Δ (k₁ + k₂)/2.
Each step needs only the state at its own time, so nothing is stored between steps and nothing reaches into the
Runge–Kutta stages of the evolution: the tracers sit entirely outside it and never change it. By default they
step with every coarse step; `integrate_every = k` makes it every k-th step, and the error then grows as k²
(the tests below measure exactly 4 per doubling).

**Unbound matter.** Both usual criteria are computed from u_t = W(−α + β^i v_i), following the review of Foucart
et al. 2021 (Phys. Rev. D 104, 123010, arXiv:2109.00565, sec. II): the *geodesic* criterion −u_t > 1 (matter
coasting on geodesics of a stationary spacetime; right for cold ejecta) and the *Bernoulli* criterion
−h u_t > 1, with h = 1 + ε + p/ρ the specific enthalpy (h u_t is constant along the streamlines of a steady flow,
so heat can still turn into motion). The threshold is the enthalpy of cold matter far away, h_∞; for both of the software's
equations of state it is 1: the Γ-law gas has h → 1 as it expands and cools, and the piecewise polytrope's cold
part has ε → 0 and p/ρ → 0 at low density (nuclear tables with a binding energy, not available here, would give
slightly less than 1). With a piecewise polytrope ε includes the thermal part. Bernoulli is the
default, being the most widely used; it tends to count somewhat too much matter as unbound, and the geodesic
criterion too little, which is why every tracer's history carries both values and you can choose afterwards.
Both assume the spacetime is nearly stationary, so read them well away from a merger's remnant and after the
first violent phase.

**Placing them.** Give one of three:
- `count = N`: N tracers placed by rest mass among the cells denser than `rho_min` (default 100 ρ_atm), each
  standing for the same rest mass M/N. The k-th lands where the running total of mass passes (k + ½) M/N, at a
  position inside its cell from a fixed sequence, so the same file always gives the same tracers;
- `points` with `box_min` and `box_max`: a lattice (ends included), only where ρ > `rho_min` if you give it;
- `positions = [[x, y, z], …]`: exactly where you want them.

Placing by mass follows where the matter is, which is right for mixing and for the bulk of the ejecta; Bovard &
Rezzolla (2017, Class. Quantum Grav. 34, 215005) found that for the thin unbound tail a placement uniform in
density does better, which a lattice restricted by `rho_min` comes close to.

**Leaving.** A tracer that would step outside the grid gets `status` 1, one that enters the excised region inside
a black hole `status` 2 (also when the region grows over it); either stops there, and its last state is repeated
in later rows.

**On the GPU.** The tracers are integrated on the processor by the same code from the state at their steps: a
GPU run copies the state back at those steps, as it does for any observer. The GPU evolution equals the processor's
bit for bit, so the tracer histories do too, for the same run file, on one level and on refined levels (tests GF3
and GR11). With every step that is one copy per step; a
larger `integrate_every` makes the copies rarer at the cost of the accuracy above.

These are the checks (`tracers` tests):

| Test | Result |
|---|---|
| A uniformly moving fluid with a lapse and shift | position exact to 6 × 10⁻¹⁶ after t = 5; a tracer reaching the edge stops with status 1 |
| Rigid rotation, one revolution (circular streamlines) | error 8.3 × 10⁻², 2.1 × 10⁻², 5.2 × 10⁻³, 1.3 × 10⁻³ for 50 … 400 steps: ratios 4.00, second order |
| A flow changing in time, dx/dt = cos t | error falls by 4.0 per halving of the step |
| An expanding shell: −u_t and −h u_t | exact; v = 0.5 cold is unbound by both criteria, v = 0.2 with h = 1.13 by Bernoulli only, v = 0.2 cold by neither |
| Entering the excised region | stops with status 2, also when the region grows over a tracer at rest |
| Static TOV star, one level, 20 tracers by mass, to t = 2 | largest displacement 9.6 × 10⁻⁴, all near the surface, each within what the star's own numerical velocities (up to 1.1 × 10⁻³) carry it; coupled to Z4c the same to 3 × 10⁻⁸; all bound |
| Boosted star (v = 0.2), two levels, coupled, 40 tracers by mass, to t = 4 | the tracers' mean moves 0.344, the star's centre of rest mass 0.342 (0.7%) |
| Stop and resume, one level and refined | every tracer's history bit for bit |
| Processor against GPU, every step and every third | compared bit for bit by the GPU test GF3 (it needs a graphics card, so it runs on the GPU machine) |

The static star is a fair picture of what tracers can tell you: they stay put exactly as well as the star does.
The velocities they pick up are the star's own truncation error at its surface, and they shrink as the grid is
refined.

## On the GPU

A long oscillation run is where a graphics card pays off.
`numerical_relativity_gpu::GpuFluid` (the spacetime fixed) and `GpuFluidZ4c` (coupled to Z4c) evolve
the same star on the graphics card, equal to `Fluid3d` and `FluidZ4c` bit for bit: they start from the
processor objects and return the same arrays.

```rust,no_run
# fn evolve(fz: numerical_relativity::hydro::fluid3d::FluidZ4c, steps: usize, dt: f64) -> Result<(), String> {
use numerical_relativity_gpu::GpuFluidZ4c;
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
cargo run --release -p numerical-relativity-gpu --example tov_oscillation_gpu -- z4c 49 0.5 1000 1 > z4c.txt
```

On an RTX 4090 a step of the coupled star at n = 49 takes 10.7 ms, about 40 times faster than eight
processor threads; with the spacetime fixed, it takes 3.0 ms. Under the hood, the coupling uses the matter
interface of the Z4c kernels unchanged: the fluid's stress-energy is written into extra fields of the GPU
state before every right-hand side.

In a run file, you don't need any of this code: `[device] kind = "gpu"` does the same through
`roemer`, and the output and the checkpoints are those of a processor run, bit for bit.

