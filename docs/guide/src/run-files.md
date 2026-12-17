# Run-file reference

This is the chapter you'll keep coming back to. A run file is a short TOML file that tells `nr-run` what to
set up, how to evolve it and what to measure. This chapter lists the keys it can contain, with their defaults.

> **Two formats.** Format 2 describes any evolution the software can do (grids and refinement
> levels, black holes, neutron stars, observers, one HDF5 output file); see [Format 2](#format-2)
> below. If you're starting something new, that's the one you want. Format 1, described first, is the
> spacetime-pumping study's format: `nr-run` reads it when built with the `pump` feature
> (`cargo install nr-run --features pump`). Format 1 is **frozen**: it keeps working for reproducing the
> study, but gets no new features; new runs use format 2. See [Format versions](#format-versions).

A format 1 run file is TOML with `format = 1` and five sections. Units: G = c = 1, so lengths and
times are in the same unit L (for example, L = 1 m). The defaults are the baseline protocol of
the study, so a file only needs to say what differs from it.

## `[pump]`: the light pulses

The pump fires light pulses from emitters on a ring in the plane z = 0, one after another,
so the firing pattern rotates. These keys shape the pulses and the pattern.

| Key | Default | Meaning |
|---|---|---|
| `amplitude` | required | Field amplitude A of each pulse; the strength ε = U/R grows as A² |
| `emitters` | 4 | Number of emitters N on the ring |
| `ring_radius` | 3.0 | Ring radius R |
| `impact_parameter` | 1.0 | Distance b by which each pulse misses the axis (sets its angular momentum) |
| `cycles` | 1 | Number of turns K (N·K pulses) |
| `interval` | 0.75 | Time between consecutive pulses; one turn takes N·interval |
| `wavelength` | 1.5 | Wavelength of the light |
| `width` | 0.8 | Gaussian width σ of each pulse |
| `polarisation` | `"linear"` | `"linear"`, `"circular+"`, `"circular-"`, `"spin-aligned"`, `"spin-anti"` (the last two need a tilt) |
| `tilt_degrees` | 0.0 | Out-of-plane angle; even emitters fire up, odd ones down |
| `focus` | `"start"` | Where each pulse has its waist: `"start"` (its position at t = 0) or `"emitter"` (so every turn reaches the centre alike) |

## `[grid]`

| Key | Default | Meaning |
|---|---|---|
| `h` | wavelength/10 | Target grid spacing; the actual spacing makes the point count odd |
| `half` | 11.0 | Half-width of the cubic box |
| `t_end` | 24.0 | End time |
| `eps_ko` | 0.05 | Kreiss–Oliger dissipation strength |
| `radpower` | 4.0 | Fall-off power of the NewRad boundary correction; `"none"` for plain Sommerfeld |
| `sample_every` | 4 | Full-state measurements every k steps (and on the last) |

The time step is dt = h/4.

## `[gauge]`

| Key | Default | Meaning |
|---|---|---|
| `lapse` | `"1+log"` | `"1+log"`, `"harmonic"` or `"frozen"` |
| `shift` | `"gamma-driver"` | `"gamma-driver"` or `"frozen"` |
| `kappa1`, `kappa2` | 0.02, 0.0 | Z4c constraint damping |
| `eta` | 2.0 | Gamma-driver damping; η times the coarsest time step (courant × spacing) must be at most 2, or the damping itself grows on the coarsest level: large grids need a smaller η (the run file is refused otherwise) |

## `[observe]`

| Key | Default | Meaning |
|---|---|---|
| `radii` | [8.0, 9.0] | Gravitational-wave extraction spheres |
| `n_theta` | 12 | Gauss–Legendre nodes in θ on each sphere (2·n_theta in φ) |
| `cap_cos` | 0.5 | Polar caps: \|cos θ\| > cap_cos (the pulses never cross them) |
| `adm_radius` | 9.5 | Sphere for the ADM integrals and the volume measures |
| `inner_radii` | [1.0, 2.0] | Small spheres for angular momentum and storage |
| `komar` | false | Also record the Komar angular momentum and the Killing-defect storage |

All radii must lie at least 1 inside the box.

## `[run]`

| Key | Default | Meaning |
|---|---|---|
| `codes` | `["nonlinear"]` | `"nonlinear"` and/or `"linear"` |
| `gpu` | false | Evolve on the GPU |
| `integrator` | `"rk4"` | `"rk4"` or `"lsrk"` (low-storage, GPU only) |
| `out_of_core` | off | `"auto"` or a number of x-planes per slab (GPU + lsrk) |
| `checkpoint_minutes` | 15.0 | Interval between checkpoints |

## Older run files

If you have files in the older `key = value` form (format 0), they're read as before, with the same keys
unsectioned (`evolve_lapse`, `harmonic` and `evolve_shift` instead of `lapse`/`shift`).
You can convert them with:

```sh
nr-run convert old.run      # writes old.toml
```

The conversion is lossless: both files give the same configuration.

## Format 2

Format 2 is the general format, and the one to use for anything new. Here's a complete example, a single
black hole on three nested levels with a horizon finder, with the main options noted in comments:

```toml
format = 2

[grid]
spacing = 0.5            # coarsest spacing
points = 49              # per side; n ≡ 1 (mod 4) when levels > 1
levels = 3               # nested boxes, spacing halved each
centre = [0.0, 0.0, 0.0] # all levels are centred here
boundary = "radiative"   # or "periodic" (one level only)
follow = 1               # optional: refined boxes follow puncture 1, or "mean" (the punctures' mean)
follow_from = 1          # refined levels from this one on move (1 = every refined level; the coarsest never moves)
# or, for several black holes: one chain of boxes per puncture (instead of follow)
# chains_from = 2        # levels from this one on hold one box per puncture, each following it
# chain_points = 33      # points per side of those boxes (default: points)
# common_points = 81     # optional, with chains_from ≥ 2: points per side of the last single box above the chains,
#                        # the common region that holds them and where they merge (default: points)
# or adaptive refinement: the boxes of the finer levels rebuilt from an error criterion and tags
# adaptive = true
# regrid_every = 4       # coarse steps between regrids
# criterion = "chi_gradient"   # "chi_gradient", "lapse_gradient", "chi_second", "lapse_second" or "none"
# threshold = 0.02       # a point whose undivided difference exceeds this needs the next finer level
# regrid_from = 1        # the coarsest level rebuilt (default: chains_from, else 1)
# buffer = 2             # parent cells added around every cluster of tagged points
# min_box = 9            # fewest points per side of a box (≡ 1 mod 4)
# max_box = 0            # most points per side of a cluster before it is cut (0: no limit)
# max_boxes = 8          # most boxes per level
# efficiency = 0.7       # least fraction of tagged points in a box (Berger–Rigoutsos)
# puncture_points = 17   # each puncture also tags a box of this many points (default: chain_points with chains_from)

[initial_data]
kind = "punctures"       # "flat", "punctures", "tov" (a neutron star), "stars" (several), "xcts" (thin-sandwich data) or "lorene" (imported), below
solver = "finite-difference"       # Bowen–York only: or "spectral" (one or two punctures, solved to round-off)
# n_a = 40                         # spectral only: collocation points in A, B and φ (defaults 40, 40, 16; at most 64)
# n_b = 40
# n_phi = 16
[[initial_data.puncture]]
mass = 0.5
position = [0.0625, 0.0625, 1.0]   # not on a grid point of any level
momentum = [0.0, 0.0, 0.0]         # non-zero momentum or spin: Bowen–York data
spin = [0.0, 0.0, 0.0]

[gauge]
lapse = "1+log"          # "1+log", "harmonic", "frozen"
shift = "gamma-driver"   # "gamma-driver", "harmonic", "frozen"
eta = 2.0
kappa1 = 0.02
initial_lapse = "pre-collapsed"    # or "one"

[evolution]
t_end = 40.0
courant = 0.25           # dt = courant × spacing (coarsest level)
dissipation = 0.1
device = "cpu"           # or "gpu": the same results bit for bit, through nr-run

[[observe]]
kind = "horizon"
every = 1.0
puncture = 1             # search around puncture 1 (tracked); or omit for the grid centre
r0 = 0.55                # start radius / 1.3
```

Observers are how you say what to measure. Each `[[observe]]` block picks a `kind` and how often to record
it (`every`); the table lists each kind's own keys with their defaults, and the columns it writes.

| Observer | Keys (defaults) | Columns |
|---|---|---|
| `constraints` | `level` (finest), `r_in` (0), `r_out` (0.8 × the level's half-width) | t, H_rms, M_rms |
| `adm` | `radius` (0.8 × the coarsest half-width), `n_theta` (16) | t, M_ADM, J_z |
| `horizon` | `puncture` or the centre, `level` (finest), `r0` (1.0), `l_max` (6); for a common horizon also `max_separation` (3 total masses), `retry_shrink` (off) | t, M_irr, mean_radius, residual, J_x, J_y, J_z (quasi-local angular momentum with the coordinate rotation vectors), M_H (Christodoulou mass), chi (dimensionless spin), J_akv (angular momentum with the approximate Killing vector, valid also for distorted horizons and coordinates), lambda_akv (the AKV's eigenvalue times R²: 0 for an exact Killing vector, 4 for the first non-Killing mode of a round sphere), M_2, M_3, M_4, J_2, J_3, J_4 (the horizon's mass and spin multipoles, Ashtekar et al. 2004; for Kerr these are the horizon's, not the field multipoles M(ia)ⁿ); in a star run instead t, M_irr, mean_radius, residual, rest_mass_outside |
| `track` | — | t, x, y, z of each puncture (moved along −β); in a run of stars on refined levels, of each star (its centre of rest mass) |
| `psi4` | `radius` (0.8 × the coarsest half-width), `n_theta` (12) | t, \|ψ₄₂₀\|, \|ψ₄₂₂\|, E_rad |
| `waves` | `radii` ([0.8 × the coarsest half-width]), `l_max` (4), `n_theta` (2 l_max + 4) | t, then `r<R>_l<l>m<m>_re` / `_im` for every radius and mode: the Ψ₄ modes, each sphere on the finest level that holds it |
| `fluid` | — (star runs) | t, rho_c, rho_max, rest_mass, alpha_c (ρ and α at the grid centre; on refined levels from the finest box there, the rest mass summed over all levels) |
| `tracers` | (star runs) one of `count` (tracers placed by rest mass, among cells with ρ > `rho_min`, default 100 ρ_atm), `points` with `box_min` and `box_max` (a lattice, optionally only where ρ > `rho_min`) or `positions` ([[x, y, z], …]); `integrate_every` (1: every coarse step), `unbound` ("bernoulli": −h u_t > 1, or "geodesic": −u_t > 1) | series `tracers`: t, moving, left, excised, unbound, unbound_mass (the count unbound times each tracer's rest mass, when placed by mass); and one series per tracer, `tracers_0001`, …: t, x, y, z, rho, eps, vx, vy, vz, minus_u_t, bernoulli, unbound, status (0 moving, 1 left the grid, 2 excised). [Neutron stars](fluids.md#tracer-particles) explains them |
| `magnetic` | (star runs with `[fluid] mhd = true`) none | series `magnetic`: t, E_mag (½∫ W b² √γ d³x), divB_max and divB_L2 (the discrete ∇·B̃ over the composite grid), B_max (largest √(B_i B^i)). [Magnetic fields](magnetic-fields.md) |
| `fields` | `fields` (["alpha", "chi", "K", "H"], star runs also "rho"; also Ψ₄ as `psi4_re`, `psi4_im`; with `[fluid] mhd = true` the field as `B` (B^i), `b2` (b², twice the magnetic pressure) and `divB` (the cells' ∇·B̃)), `levels` ("all", or a list such as [1, 3]), `stride` (1: every point), `precision` ("double" or "single"), `plane` (none: the volume; "xy", "xz" or "yz"), `plane_at` (the grid centre) | 3D data for ParaView and VisIt, or a plane for films: `<name>_fields.xmf` (XDMF) and one HDF5 file per output in `<name>_fields/`, every refinement box a block of its own; in `<name>.h5` the series t, blocks and `fields_blocks`. Fields, files, how to open them and how to make a film: [Output reference](outputs.md#3d-output-and-films-the-fields-observer); `nr-run check` reports the disk space |

**A neutron star** (`kind = "tov"`, one level) is a polytropic TOV star p = K ρ^Γ, evolved as a Γ-law perfect
fluid, or a star of a piecewise-polytropic equation of state with a thermal part (since release 0.9);
[Neutron stars](fluids.md) covers it in depth. These are its keys:

```toml
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 1.28e-3
rho_atm = 1e-10          # the atmosphere's density
pressure_factor = 1.0    # the initial pressure times this (e.g. 0.995: a perturbation that starts a collapse)
velocity = 0.0           # a radial velocity a·r/R inside the star (R its isotropic radius); a < 0 inward
# or, instead of k and gamma, an equation of state (Read et al. 2009 fits with the SLy crust; G = c = M_sun = 1):
# eos = "sly"            # "sly", "apr4", "fps", "wff1", "eng", "mpa1", "ms1", "ms1b", "h4", "alf2", "gamma2",
#                        # "polytrope" (the default: k and gamma), or pieces:
#                        # eos = { k0 = 100.0, gammas = [2.0, 3.0], densities = [1e-3] }
# gamma_th = 1.75        # the thermal part p_th = (gamma_th − 1) ρ (ε − ε_cold)

[evolution]
cowling = false          # true: the spacetime stays fixed, only the fluid evolves
fluid_excision_lapse = 0.2   # inside a black hole formed by collapse: the fluid is held at the atmosphere
                             # where the lapse is below this, inside the apparent horizon; 0 turns it off
fluid_reconstruction = "mc"  # "mc" (default), "wenoz", "ppm" or "mp5"
fluid_riemann = "hlle"       # "hlle" (default) or "hllc"
fluid_positivity = false     # true: the positivity-preserving flux limiter for the rest-mass density
atm_threshold = 100          # the atmosphere (since 0.9): D at or below this × rho_atm is reset
atm_reset_below = 1e-6       # failed recoveries below this density become atmosphere (default 1e4 rho_atm)
atm_cold_below = 1e-4        # ... below this one take the cold recovery (default 1e6 rho_atm)
atm_pressure_floor = 1e-22   # the recovery's lowest pressure (default 1e-16)
atm_profile = { r0 = 60.0, power = 3 }   # a floor falling off beyond r0 (default: none)

[fluid]                  # optional (since 0.10): the magnetic field, ideal GRMHD on the cell-centred fluid
mhd = true               # turn the field on (needs tov, stars or lorene; fluid_riemann = "hlle")
b_max = 1e-4             # the initial field's largest |B| (code units, 8.35e19 G each); or a_b = 1e3 directly;
                         # or e_mag = 1.399e-5, the initial magnetic energy (code units of M_sun c² = 1.787e54 erg:
                         # Wen et al. 2026's 2.5e49 erg); none of them: B = 0 (the hydrodynamic run, bit for bit)
n_s = 2                  # A_phi = A_b varpi^2 max(P - P_cut, 0)^n_s about each star (default 2)
p_cut = 0.4              # P_cut as a fraction of the star's central pressure (default 0.04)
xi = 6.0                 # the generalized Lorenz gauge's damping, 1/length (default 1.5/Δt of the coarsest level)
w_max = 10.0             # IllinoisGRMHD's Lorentz factor cap after the recovery (default 10; 0: none)
p_limits = true          # IllinoisGRMHD's 0.9 P_cold <= p (and p <= 100 P_cold at low density; default true)
a_outer = "extrapolate"  # level 0's ghost A_i, Φ̃: "extrapolate" linearly (default, as IllinoisGRMHD) or "fixed"
```

`[fluid] mhd = true` (since 0.10) adds a magnetic field kept divergence-free to round-off: the vector potential on
the cell edges in the generalized Lorenz gauge, as IllinoisGRMHD evolves it; with it the observer `kind =
"magnetic"` writes t, E_mag, divB_max, divB_L2, B_max. A star with `mhd = true` always runs on the cell-centred
fluid of refined runs (one box when `levels = 1`). [Magnetic fields](magnetic-fields.md) explains the methods, the
initial field and the checks.

The three `fluid_` keys after `fluid_excision_lapse` (since release 0.9) choose the fluid's numerics at the cell
faces, on one level and on refined grids, on the processor and the GPU alike. Without them you get the scheme of earlier releases, the same bit for bit,
and a run file that names the defaults explicitly counts as the same run, so its checkpoints stay valid. On refined
grids the three higher-order reconstructions keep four ghost layers in each box instead of two. [Neutron
stars](fluids.md#higher-order-numerics) explains the schemes and what they buy you. The `atm_` keys (also since 0.9, also
optional, also the same bit for bit without them) set how the atmosphere is held: needed for floors below about
10⁻¹¹ and for large grids, where the atmosphere would otherwise carry a noticeable rest mass. [Atmosphere](fluids.md#atmosphere)
explains them.

**A tabulated nuclear equation of state** (in development for 0.10) replaces `k`, `gamma` and `eos` of `tov` and
`stars` by a section of its own. The stars are then the table's cold slice in β-equilibrium, and the fluid also
evolves the electron fraction; such runs use the cell-centred fluid, also on one level. [Neutron
stars](fluids.md#tabulated-nuclear-equations-of-state) explains it.

```toml
[fluid.eos]
kind = "tabulated"
table = "LS220_234r_136t_50y_analmu_20091212_SVNr26.h5"   # a stellarcollapse.org table (HDF5), relative to where nr-run runs
cold_temperature = 0.01  # MeV, the stars' temperature (default 0.01)
atm_temperature = 0.01   # MeV, the atmosphere's (default 0.01)
atm_ye = 0.4             # optional: the atmosphere's Y_e (default: β-equilibrium at its density)
```

`nr-run check` reads the table and refuses an atmosphere density below its lowest density, a central density above
its highest, temperatures outside it, and `k`, `gamma`, `eos` or `gamma_th` alongside. Imported LORENE data and the
XCTS star cannot take a table yet.

**Neutrinos** (in development for 0.10). With a table, the matter can lose energy and lepton number to neutrinos by
a leakage scheme, or exchange them with neutrinos evolved by a two-moment (M1) transport. The leakage uses the
rates of Ruffert et al. 1996 as NRPyLeakage writes them, three species, optical depths by the path of least
resistance. [Neutrinos](neutrinos.md) explains both.

```toml
[neutrinos]
scheme = "leakage"       # or "none" (the same as leaving the section out)
sweeps = 1               # optical-depth sweeps per box step (default 1)
initial_sweeps = 2048    # at most this many sweeps at the start (default 2048) ...
initial_tolerance = 1e-8 # ... until the relative change is below this (default 1e-8)
diffusion_factor = 6.0   # D in t_diff = D tau^2/(c kappa) (default 6)
processes = ["beta", "pair", "plasmon", "bremsstrahlung"]   # default: all four

[[observe]]
kind = "neutrinos"       # t, L_nue, L_anue, L_nux (erg/s), N_nue, N_anue, N_nux (1/s), E_nue, E_anue, E_nux (MeV)
every = 1.0
```

Or the two-moment transport (`scheme = "m1"`, after THC_M1; [Neutrinos](neutrinos.md#the-m1-transport)), which
takes `processes` and its own keys (the leakage's optical-depth keys are refused with it, and the other way round):

```toml
[neutrinos]
scheme = "m1"
closure = "minerbo"      # or "eddington" (chi = 1/3)
opacity_correction = true   # kappa times (mean energy / equilibrium mean energy)^2 (default true) ...
correction_max = 100.0   # ... within [1/100, 100] (default 100)
tolerance = 1e-10        # Newton's method for the implicit sources: relative tolerance (default 1e-10) ...
iterations = 30          # ... and iterations (default 30), then chi = 1/3
initial = "zero"         # or "equilibrium": trapped radiation in equilibrium with the matter (default "zero")
weak_equilibrium = true  # where equilibration is faster than the step, the blackbody at the weak equilibrium of
                         # matter and trapped neutrinos (Radice et al. 2022, sec. 3.2.2 ii-iii; default true)

[[observe]]
kind = "neutrinos"       # t, then per radius r: r<r>_L_nue, _L_anue, _L_nux (erg/s), _N_… (1/s), _E_… (MeV); m1_fallbacks, m1_failures
every = 1.0
radii = [50.0, 100.0]    # default: 0.8 of the coarsest half-width
n_theta = 16             # rings of the sphere's quadrature (default 16)
```

With M1 the `fields` observer can also write `nu_E` and `nu_flux_factor`. `nr-run check` describes the scheme and
its memory, and refuses it without a table, and the `neutrinos` observer without a scheme. Without the section a
run and its checkpoints are what they were.

**Stars on refined levels** (since release 0.9). A `tov` star with `levels > 1` runs on every refinement box, and
`kind = "stars"` sets up one or more stars, each at a position and moving with a velocity (a Lorentz-boosted TOV
star; several are superposed). Both work with `follow` (a star's number, or `"mean"`) and `chains_from` (one chain
of boxes per star, following its centre of rest mass, merged when they meet). [Neutron stars](fluids.md#stars-on-refined-grids)
explains how the fluid is kept conserved across the levels.

```toml
[initial_data]
kind = "stars"
gamma = 2.0              # shared by all stars (or eos = "sly" and gamma_th, and no k in the stars)
rho_atm = 1e-10
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.1, 0.0]   # below 0.9 in magnitude
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.1, 0.0]
```

Every star must lie inside level 0 with a margin of 0.2 of its radius, and the stars must not touch. The observers
are `constraints`, `adm`, `fluid`, `horizon` (about its `centre`, default the grid centre), `track`, `fields`,
`tracers` and, with `[neutrinos]`, `neutrinos`.
`nr-run check` adds the fluid's memory to its estimate. On refined levels the fluid runs on the processor only so far,
`adaptive` is not available with fluids yet, and an `xcts` star stays on one level.

**When a star collapses.** Once a `horizon` observer has found an apparent horizon, the fluid inside it is held at
the atmosphere wherever the lapse is below `fluid_excision_lapse` (default 0.2), and wherever its primitive
variables can't be recovered. Without this, the fluid near
the centre of the young black hole sooner or later produces a state faster than light and the run stops a few M
after the horizon forms. Nothing outside the horizon is touched, and a run in which no horizon appears is the same
bit for bit as before. The log says when it first acts ("fluid held at the atmosphere where α < 0.2 inside the
apparent horizon (r < …; …), from t = …"), and the output keeps that line as the attribute `fluid_excision`. Without
a `horizon` observer it never acts. [Neutron stars](fluids.md) explains the choice.

**Extended conformal thin-sandwich data** (`kind = "xcts"`, since release 0.8): the constraints together with
the lapse and shift of a quasi-equilibrium slice (maximal slicing), for black holes as punctures with Bowen–York
momenta and spins, or for a star as the matter source. See [Initial data](initial-data.md).

```toml
[initial_data]
kind = "xcts"
omega = [0.0, 0.0, 0.0]  # angular velocity of the frame: the shift → Ω × r far away (corotation)
lapse_at_puncture = 0.0  # α at the punctures, 0 to 1 (0: α vanishes there)
tolerance = 1e-10        # Newton: largest update
initial_gauge = "xcts"   # lapse and shift from the solve; "standard": [gauge] initial_lapse and zero shift
[[initial_data.black_hole]]          # as [[initial_data.puncture]]; works with follow and chains_from
mass = 0.5
position = [3.0, 0.03, 0.03]
momentum = [0.0, 0.1, 0.0]
spin = [0.0, 0.0, 0.0]
# or, instead of black holes, a TOV star at the centre (one level; evolved as with kind = "tov"):
# [initial_data.star]
# k = 100.0
# gamma = 2.0
# rho_c = 1.28e-3
# rho_atm = 1e-10
# (or eos = "sly" and gamma_th instead of k and gamma, as for kind = "tov")
```

With refinement, every level is solved in turn, with boundary values from its parent. `nr-run check` describes
the data and solves them.

**Binary neutron stars from LORENE** (`kind = "lorene"`, since release 0.9): a data set of the Meudon group's
LORENE, evaluated at the run's grid points by the external program `lorene-export` (one level). See
[Binary neutron stars](lorene.md) for the three steps.

```toml
[initial_data]
kind = "lorene"
file = "bns.values"      # written by lorene-export at the points of `nr-run lorene-points` (relative to where nr-run runs)
rho_atm = 1e-10          # the atmosphere's density
initial_gauge = "lorene" # lapse and shift from the data set; "standard": [gauge] initial_lapse and zero shift
```

**Other `[gauge]` keys:** `kappa2` (0) for constraint damping, and `scheme` = `"z4c"` (default), `"ccz4"`,
`"z4cc"` or `"bssn"`, as in the [benchmarks](benchmarks.md). BSSN is there to compare with published runs that
used it (see [black holes](black-holes.md#bssn)). It has no Θ and so no constraint damping, which is why a run file
with `scheme = "bssn"` can't also set `kappa1` or `kappa2`: you'd get an error rather than a setting that silently
does nothing.

The notes below explain the behaviours that don't fit in a table.

**The common horizon.** In a run with two or more punctures, a `horizon` observer without `puncture` searches
for the **common horizon**: from the last surface found (also across a resume) or from ellipsoids along the
punctures' axis. Times before it forms give NaN, and a surface whose expansion is far from zero anywhere is
rejected, not reported. The search starts once the punctures are within `max_separation` (default 3 total
masses) of each other. A search that finds nothing is expensive, so if you give `retry_shrink` (e.g. 0.9), a
failed search is tried again only once the separation has fallen below that fraction of what it was; it's off
by default, so every output searches and the first common horizon is found as early as possible. Once found,
it is searched at every output.

**Moving boxes.** With `follow`, the refined boxes move in whole cells of their parent to stay centred on the
puncture (as tracked by `track`). If a moved box would leave its parent, `nr-run check` and the run stop with
an error, not a crash.

**Chains of boxes.** For several black holes, `chains_from = k` gives each puncture its own boxes: the levels
from k on (k = 1 is the first refined level) hold one box per puncture, centred on it and following it, while
the coarser levels stay single boxes centred on `centre`. As the black holes approach, two boxes of a level
that would overlap are merged into one box covering both (the log says when), and their finer boxes merge in
turn once they meet. A `horizon` observer with `puncture` searches in that puncture's box; without `puncture`,
the common horizon is searched in a box holding every puncture, i.e. once the boxes have merged.

**Adaptive refinement.** With `adaptive = true`, the boxes of the levels from `regrid_from` on are rebuilt every
`regrid_every` coarse steps (and on the initial data, which are then set up again on the final boxes). A point of
level l − 1 is *tagged*, i.e. level l must cover it, when the criterion exceeds `threshold`: the undivided centred
difference of χ or the lapse, |u(i+1) − u(i−1)|/2 (`*_gradient`) or |u(i+1) − 2u(i) + u(i−1)| (`*_second`), the
largest over the three axes. Because the differences are undivided they shrink with the spacing, so one threshold
gives nested regions. Each puncture also tags a cube of `puncture_points` around it, and a program can add its own
tags (`RunOptions::tagger` in Rust). The tags are clustered into boxes (Berger–Rigoutsos), grown by `buffer` cells,
made into cubes with their centres on parent points, merged where they overlap and kept within `max_boxes`; every
box lies inside its parent with the four parent cells the interpolation needs. New boxes take the old boxes'
values where these cover them and are interpolated from their parent elsewhere; a regrid that changes nothing
changes nothing. With `chains_from`, the chains are the initial layout and the levels from `chains_from` on are
rebuilt (`criterion = "none"` with `puncture_points` then gives the chains' boxes again, regridded instead of
moved); without it, a binary gets boxes around both black holes from the χ criterion alone, merged when they meet.
`adaptive` excludes `follow`. Checkpoints store the layout, so a resumed run equals a straight one bit for bit.
On the GPU the regrid goes through the processor (the state is copied to the processor at every regrid and back
when the boxes changed); stepping stays on the GPU and the results equal the processor's bit for bit.

**GPU.** `device = "gpu"` runs flat, puncture, TOV and XCTS runs (refined or not) on the graphics card, CUDA or HIP (XCTS data are solved on the processor first; XCTS runs have not yet been tried on a GPU).
Every observer, checkpoint and resume gives the processor's results to the last bit. A study's own kinds run
on the processor.

**Waveforms.** Once a run has recorded a `waves` series, you can analyse it with
`nr-run waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--out FILE.csv]`. It gives you
the radiated energy and angular momentum at each radius, the modes extrapolated to infinity in retarded
time (a fit in 1/R of the given order across the radii; use radii spread over a factor of two or more), and with
`--out` a CSV of R ψ_lm and the strain R h_lm at infinity. The cut-off ω₀ of the fixed-frequency integration should
be below the signal's lowest frequency (default: a quarter of the (2,2) mode's mean frequency; for a head-on
collision, where only m = 0 radiates, give it).

**Counting levels.** `levels` and `observe.level` count from 1 (the coarsest). `nr-run check` refuses a file
whose horizon search cannot fit its level, or a puncture on a grid point.

**Output:** one HDF5 file, `<name>.h5`:
- root attributes: format, version, git commit, the run file, the result;
- one group per observer, with one dataset per column.

A `fields` observer also writes 3D files beside it (an XDMF file and one HDF5 file per output time).

It is rewritten every five minutes and at the end.

**Checkpoints:** a checkpoint is written every 15 minutes to `checkpoints/<name>.ckpt` in the output
folder, with the previous one kept. Running the same command again resumes from it, and the result
equals an uninterrupted run bit for bit. A checkpoint written by a different run file is refused.

## Format versions

The run-file format will change as the software grows, and you'll want your old files to keep working when it
does. Every run file states its format (`format = 2`), and a reader refuses formats it does not know. The
policy for changes:

- **Old files keep working.** When a new format N appears, each release ships an upgrade step from N − 1 to N.
  An older file is upgraded in memory when it is read, step by step, so a file written for any earlier format
  still runs; only the newest format has a runner.
- **`nr-run convert`** writes the upgraded file next to the old one, so it can be edited in the new format
  (today it converts the older `key = value` files to format 1, with `--features pump`).
- **The repository moves first.** A release that introduces format N converts the repository's own run files,
  and a test checks that every run file in the repository parses with the current reader.
- **Results are not rewritten.** The copy of a run file stored with its results records what actually ran and
  stays in the format it was run with.
- **Format 1 is frozen.** The spacetime-pumping study's format is kept as it is, read by the study's crate
  (`nr-run --features pump`), for reproducing the published results. Whether to move the study to format 2 is
  decided after its production runs end.

