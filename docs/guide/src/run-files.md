# Run-file reference

This is the chapter you'll keep coming back to. A run file is a short TOML file that tells `roemer` what to
set up, how to evolve it and what to measure. This chapter lists the keys it can contain, with their defaults.

> **Format.** This is format 4, the only one that the program reads. A file of an older format is refused, and the
> message names the release that reads it. See [Format and versions](#format-and-versions).

Units: G = c = 1, so lengths and times are in the same unit L (for example, L = 1 m).

## A run file

Here's a complete example, a single black hole on three nested levels with a horizon finder,
with the main options noted in comments:

```toml
format = 4               # how the file is written
defaults = "0.18"        # the version of roemer whose defaults hold for what the file leaves out
system = "vacuum"        # what is evolved: "vacuum", "fluid", "complex_scalar", "proca", "cosmology" or "scalar_gauss_bonnet"

[grid]
spacing = 0.5            # of level 1, the coarsest
points = 49              # per side; 4k + 1 when levels > 1
levels = 3               # nested boxes, the spacing halved from each to the next
centre = [0.0, 0.0, 0.0] # all levels are centred here
[grid.follow]            # optional: refined boxes follow a body
body = 1                 # puncture 1, or "mean" (the punctures' mean)
first_level = 2          # the levels from this one on move (2 = every refined level; level 1 never moves)
# or, for several black holes: one chain of boxes per puncture (instead of [grid.follow])
# [grid.chains]
# first_level = 3        # levels from this one on hold one box per puncture, each following it
# points = 33            # points per side of those boxes (default: [grid] points)
# common_points = 81     # optional, with first_level ≥ 3: points per side of the last single box above the chains,
#                        # the common region that holds them and where they merge (default: [grid] points)
# or adaptive refinement: the boxes of the finer levels rebuilt from an error criterion and tags
# [grid.adaptive]        # the table turns it on
# every_steps = 4        # coarse steps between regrids
# criterion = "chi_gradient"   # "chi_gradient", "lapse_gradient", "chi_second", "lapse_second" or "none"
# threshold = 0.02       # a point whose undivided difference exceeds this needs the next finer level
# first_level = 2        # the coarsest level rebuilt (default: [grid.chains] first_level, else 2)
# buffer = 2             # parent cells added around every cluster of tagged points
# min_box = 9            # fewest points per side of a box (4k + 1)
# max_box = 0            # most points per side of a cluster before it is cut (0: no limit)
# max_boxes = 8          # most boxes per level
# efficiency = 0.7       # least fraction of tagged points in a box (Berger–Rigoutsos)
# puncture_points = 17   # each puncture also tags a box of this many points (default: the chains' points)

[initial_data]
kind = "punctures"       # "flat", "punctures", "xcts" (thin-sandwich data) or "fuka_hole" (imported);
                         # of stars and universes, below
# solver = "spectral"    # holes that move or spin: "spectral" (one or two of them, solved to round-off; the default there)
#                        # or "finite_difference" (the default for three or more)
# n_a = 40               # spectral only: collocation points in A, B and φ (defaults 40, 40, 16; at most 64)
# n_b = 40
# n_phi = 16
[[initial_data.puncture]]
bare_mass = 1.25         # 10 cells of the finest spacing (0.125): see dissipation below
position = [0.0625, 0.0625, 0.0625]   # the middle of the grid, but not on a grid point of any level
momentum = [0.0, 0.0, 0.0]         # non-zero momentum or spin: Bowen–York data
spin = [0.0, 0.0, 0.0]             # an angular momentum J, in L²

[boundary]
kind = "interior_rate"   # the outer edge: "interior_rate" (the default) or "sommerfeld" (below); "periodic": for cosmology, and
                         # for one grid without stars of fluid; it repeats after points × spacing along each axis, and lies
                         # about `centre` (in cosmology it goes from 0 on)
#fall_off = 1.0          # with "interior_rate": the power of r_inside/r by which the interior's rate falls off at the edge (below)

[gauge]
lapse = "1+log"          # "1+log", "harmonic", "frozen"
shift = "gamma_driver"   # "gamma_driver", "harmonic", "frozen"
eta = 2.0                # the Gamma driver's damping, 1/length: 1 to 2 over the mass is usual. Required: a scale of your problem
initial = "pre_collapsed"    # the default for punctures; or "one"; "from_data": the data's own lapse and shift
                             # (xcts, lorene, fuka, fuka_hole; the default there)

[evolution]
t_end = 40.0
courant = 0.25           # dt = courant × spacing (coarsest level)
dissipation = 0.1        # a black hole needs at least 10 cells per mass, or it can start to move by itself (below)
# dissipation_shift_weight = 2.6666666666666665   # (8/3) optional: dissipation σ₀ + c_p|βⁱ| along xⁱ (below); 0 when not given
formulation = "z4c"      # "z4c" (default), "ccz4", "z4cc", "bssn" or "gh"
# dissipation_weight = "sqrt_chi"      # optional: the dissipation times √χ at each point (below); "one" when not given
# impose_algebraic_constraints = true   # optional: det γ̃ = 1 and tr Ã = 0 after every step (below); false when not given
# join_order = 6          # optional, two levels or more, no fluid: points per axis by which a box takes its edge from its parent (below); 4 when not given
# ricci_gamma = "from_metric"   # optional, z4c only: the published form of one term of the Ricci tensor (below); "evolved" when not given

[evolution.damping]      # the Z4 formulations' constraint damping (none with bssn)
kappa1 = 0.02            # 1/length: about 0.02 over the mass is usual. Required: a scale of your problem
kappa2 = 0.0
divide_by_lapse = false  # true: κ₁/α in the place of κ₁ (below)
# kappa3 = 0.5           # optional, ccz4 only: how much of Z there is in the terms with the shift's derivatives (below); 1 when not given

[device]                 # where the run is computed; no part of what it is: a checkpoint resumes on either
kind = "cpu"             # or "gpu": computationally equivalent results, through roemer
# ram_expansion = true   # RAM expansion (gpu, stars on refinement trees): work arrays pooled, coarse boxes in host memory if needed
# memory_budget_gb = 16  # ... planning the tree for this much of the card instead of its free memory less 1 GB
# gpus = 2               # black holes, boson and Proca stars, light, cosmology, stars on refinement trees: the first two cards; "all"; or a list, [0, 1]; default 1
# computers = ["192.168.1.2:4040"] # ... and the cards of another computer, where `roemer assist` listens
# machine_file = "ours.toml"  # ... numbers of the cards given instead of measured (see GPU and RAM expansion)

[checkpoint]             # optional; no part of what the run is either
minutes = 15             # between two checkpoints
keep_last = false        # true: a completed run keeps a checkpoint at t_end, to continue it later (below)

[[observe]]
kind = "horizon"
every = 1.0
body = 1                 # about puncture 1 (tracked); "common": the surface round all of them; or omit it for the grid centre
r0 = 1.1                 # start radius / 1.3, required
```

**Which keys must be there.** A key has a default only where one value is right for most runs. What sets a scale of your
problem (spacings, masses, positions, `t_end`, `eta`, `kappa1`, the atmosphere's density, a search's first radius) is required,
and the message names every such key that is missing.

**Defaults have versions.** `defaults` names a version of `roemer`. If a later one changes a default, your file keeps the value
it was written with, and `roemer check` tells you of the new one. Take the present version for a new file.
`roemer check --full FILE` prints the file with every default written out; defaults that follow from the data stand there as comments.

**Paths** count from the folder of the run file. `roemer check` also reads a file whose tables or data sets are not on this
computer, and says what it did not check; `roemer run` needs them.

The example shows the format on a coarse, small grid; it is not a precise run. The horizon's irreducible mass falls by 1.1 %
to t = 40, and the hole creeps by 0.007 towards the grid's centre.

<a id="observers"></a>Observers are how you say what to measure. Each `[[observe]]` block picks a `kind` and how often to record
it (`every`); the table says what each kind's own keys do, and the columns it writes. The keys' types, defaults and units are in
[Every key of a run file](run-file-keys.md#observe).

| Observer | Its keys | Columns |
|---|---|---|
| `constraints` | the shell r_in < r ≤ r_out of one level | t, H_rms, M_rms over the points of that one level with r_in < r ≤ r_out, four points or more from its faces: an `r_out` beyond them covers only the part inside, and the log says so. A shell without a point is refused. In a periodic box (without cosmology) the norms are over every point, and there are no `r_in` and `r_out`; the observers of the field far away (`adm`, `psi4`, `waves`) are refused there, since the box's sources repeat in every direction, and a tracked hole or star is not followed across a face. The shell lies about the middle of the level's first box and moves with it: on a level with one box per hole or star that is the first one's in the run file (star 1; the log says so), and the merged box once they have merged. In a run of one star of fluid it does so where the star's box follows it (`[grid.follow]` or `[grid.chains]`); where the boxes stand still it lies about the grid's `centre` |
| `adm` | a sphere at most, and by default no more than, 4 cells from the coarsest box's face; `n_theta`: [rings](outputs.md#waves-short-waves) | t, M_ADM, J_z; for two boson stars in the adjusted superposition also M_ADM_f, the mass with respect to the constant (not δ) to which their metric tends far away. Both carry a finite-radius error O(M/R) |
| `horizon` | about a `body` (a puncture's number, or `"common"`; required with two or more) or the centre; `r0`, where the search starts, is required; the [horizon must fit its box](outputs.md#no-horizon); `max_separation` and `retry_shrink` are for a common horizon; for stars on refined levels `fast_every` (at least one coarse step) is the cadence once the lapse at the centre is below `fast_below_lapse` | t, M_irr, mean_radius, residual, J_x, J_y, J_z (quasi-local angular momentum with the coordinate rotation vectors), M_H (Christodoulou mass), chi (dimensionless spin), J_akv (angular momentum with the approximate Killing vector, valid also for distorted horizons and coordinates), lambda_akv (the AKV's eigenvalue times R²: 0 for an exact Killing vector, 4 for the first non-Killing mode of a round sphere), M_2, M_3, M_4, J_2, J_3, J_4 (the horizon's mass and spin multipoles, Ashtekar et al. 2004; for Kerr these are the horizon's, not the field multipoles M(ia)ⁿ); in a star run instead t, M_irr, mean_radius, residual, rest_mass_outside |
| `track` | — | t, x, y, z of each puncture (moved along −β, with the mean of the shift at the start and the end of each step of the coarsest level: second order in time); in a run of stars on refined levels, of each star (its centre of rest mass) |
| `psi4` | a sphere at most, and by default no more than, 6 cells from the coarsest box's face; `n_theta`: [rings](outputs.md#waves-short-waves) | t, \|ψ₄₂₀\|, \|ψ₄₂₂\|, E_rad, all at [finite radius](validation.md#psi4-finite-radius) |
| `waves` | `n_theta`: [rings](outputs.md#waves-short-waves) | t, then `r<R>_l<l>m<m>_re` / `_im` for every radius and mode: the Ψ₄ modes, each sphere on the finest level that holds it with 6 cells to spare (nearer to a box's face there is no Ψ₄), at [finite radius](validation.md#psi4-finite-radius) |
| `fluid` | — (star runs) | t, rho_c, rho_max, rest_mass, alpha_c (ρ and α at the grid centre; on refined levels from the finest box there, the rest mass summed over all levels) |
| `tracers` | (star runs) one of `count` (tracers placed by rest mass, among cells with ρ > `rho_min`), `points` with `box_min` and `box_max` (a lattice, optionally only where ρ > `rho_min`) or `positions` ([[x, y, z], …]); `unbound` ("bernoulli": −h u_t > 1, or "geodesic": −u_t > 1) | series `tracers`: t, moving, left, excised, unbound, unbound_mass (the count unbound times each tracer's rest mass, when placed by mass); and one series per tracer, `tracers_0001`, …: t, x, y, z, rho, eps, vx, vy, vz, minus_u_t, bernoulli, unbound, status (0 moving, 1 left the grid, 2 excised). [Neutron stars](fluids.md#tracer-particles) explains them |
| `magnetic` | (star runs with a `[fluid.magnetic]` table) none | series `magnetic`: t, E_mag (½∫ W b² √γ d³x), divB_max and divB_L2 (the discrete ∇·B̃ over the composite grid), B_max (largest √(B_i B^i)). [Magnetic fields](magnetic-fields.md) |
| `fields` | `fields` (["alpha", "chi", "K", "H"], star runs also "rho"; also Ψ₄ as `psi4_re`, `psi4_im`; with `[fluid.magnetic]` the field as `B` (B^i), `b2` (b², twice the magnetic pressure) and `divB` (the cells' ∇·B̃); boson and Proca stars `phi_re`, `phi_im`, `abs_phi`; scalar–Gauss–Bonnet runs `phi` and `alpha` only), `levels` ("all", or a list such as [1, 3]), `plane` and `plane_at` (it must meet one of the levels) | 3D data for ParaView and VisIt, or a plane for visualisations: `<name>_fields.xmf` (XDMF) and one HDF5 file per output in `<name>_fields/`, every refinement box a block of its own; in `<name>.h5` the series t, blocks and `fields_blocks`. Fields, files, how to open them and how to make a visualisation: [Output reference](outputs.md#3d-output-and-visualisations-the-fields-observer); `roemer check` reports the disk space |
| `noether` | — (boson-star and Proca-star runs) | boson stars: t, N (the boson number, the Noether charge of the complex scalar field, summed over all boxes), max_abs_phi (the largest \|φ\| on the finest level); Proca stars: t, Q (the Noether charge of the Proca field), max_abs_Phi (the largest \|Φ\|, the scalar potential, on the finest level) |

**Names.** The series has the name of the observer's kind. `name = "..."` gives another, and is required where two observers are of one
kind, so that adding one never renames another.

**A neutron star** (`system = "fluid"`, `kind = "tov"`, one level) is a polytropic TOV star p = K ρ^Γ, evolved as a Γ-law perfect
fluid, or a star of a piecewise-polytropic equation of state with a thermal part;
[Neutron stars](fluids.md) covers it in depth. These are its keys:

```toml
[initial_data]
kind = "tov"
k = 100.0                # K; only with the gamma law
rho_c = 1.28e-3
pressure_factor = 1.0    # the initial pressure times this (e.g. 0.995: a perturbation that starts a collapse)
radial_velocity = 0.0    # a radial velocity a·r/R inside the star (R its isotropic radius); a < 0 inward

[evolution]
cowling = false          # true: the spacetime stays fixed, only the fluid evolves

[fluid.eos]              # required: the equation of state of every star of the run (tov, stars, lorene, fuka, the XCTS star)
kind = "gamma_law"       # p = (Γ − 1) ρ ε
gamma = 2.0
# or a piecewise polytrope with a thermal part (Read et al. 2009 fits with the SLy crust; G = c = M_sun = 1):
# kind = "piecewise"
# name = "sly"           # "sly", "apr4", "fps", "wff1", "eng", "mpa1", "ms1", "ms1b", "h4", "alf2", "gamma2"; or pieces of
#                        # your own: k0 = 100.0, gammas = [2.0, 3.0], densities = [1e-3]
# gamma_th = 1.75        # the thermal part p_th = (gamma_th − 1) ρ (ε − ε_cold)

[fluid]                  # optional
reconstruction = "mc"    # "mc" (default), "wenoz", "ppm" or "mp5"
riemann = "hlle"         # "hlle" (default) or "hllc"
positivity = false       # true: the positivity-preserving flux limiter for the rest-mass density
# prolongation = "mc"    # refined grids: how a box's ghost cells come from its parent; "mc" (default)
#                        # or "minmod"; see the fluids page
# coupling = "fourth_order"   # refined grids: the metric in the cells and the stress-energy at the points by cubics;
#                        # without the key by means of the nearest neighbours; see the fluids page
excision_lapse = 0.2     # inside a black hole formed by collapse: the fluid is held at the atmosphere
                         # where the lapse is below this, inside the apparent horizon; 0 turns it off

[fluid.atmosphere]
rho_atm = 1e-10          # the atmosphere's density, for every kind of star; required
threshold = 100          # D at or below this × rho_atm is reset
reset_below = 1e-6       # failed recoveries below this density become atmosphere (default 1e4 rho_atm)
cold_below = 1e-4        # ... below this one take the cold recovery (default 1e6 rho_atm)
pressure_floor = 1e-22   # the recovery's lowest pressure (default 1e-16)
profile = { r0 = 60.0, power = 3 }   # a floor falling off beyond r0 (default: none)
rho_floor = 1e-14        # the profile never below this density; "table": the table's lowest (default: none)
# temperature_power = 0.4  # a table only: T_atm (r0/r)^this beyond r0, never below the table's lowest (default: none)
failed_recovery = "keep_density"     # below reset_below: "keep_density" (D kept; the default)
                                     # or "atmosphere"
```

`reconstruction`, `riemann` and `positivity` choose the fluid's numerics at the cell
faces, on one level and on refined grids, on the processor and the GPU alike. Without them you get the defaults above,
and a run file that names the defaults explicitly counts as the same run, so its checkpoints stay valid. On refined
grids the three higher-order reconstructions keep four ghost layers in each box instead of two. [Neutron
stars](fluids.md#higher-order-numerics) explains the schemes and what they buy you. The keys of `[fluid.atmosphere]`
set how the atmosphere is held: needed for floors below about
10⁻¹¹ and for large grids, where the atmosphere would otherwise carry a noticeable rest mass. [Atmosphere](fluids.md#atmosphere)
explains them. With a magnetic field the default of `failed_recovery` is `"atmosphere"`, the only choice there.

**A magnetic field** is turned on by a table `[fluid.magnetic]`:

```toml
[fluid.magnetic]         # ideal GRMHD on the cell-centred fluid (needs tov, stars, lorene or fuka; riemann = "hlle")
b_max = 1e-4             # the initial field's largest |B| (code units, 8.35e19 G each); or a_b = 1e3 directly;
                         # or e_mag = 1.399e-5, the initial magnetic energy (code units of M_sun c² = 1.787e54 erg:
                         # Wen et al. 2026's 2.5e49 erg); none of them: B = 0 (computationally equivalent to the hydrodynamic run)
n_s = 2                  # A_phi = A_b varpi^2 max(P - P_cut, 0)^n_s about each star (default 2)
p_cut = 0.4              # P_cut as a fraction of the star's central pressure (default 0.04)
xi = 6.0                 # the generalized Lorenz gauge's damping, 1/length (default 1.5/Δt of the coarsest level)
w_max = 10.0             # IllinoisGRMHD's Lorentz factor cap after the recovery (default 10; 0: none)
p_limits = true          # IllinoisGRMHD's 0.9 P_cold <= p (and p <= 100 P_cold at low density; default true)
outer_boundary = "extrapolate"  # level 1's ghost A_i, Φ̃: "extrapolate" linearly (default, as IllinoisGRMHD), "gradient" or "fixed";
                         # all but "gradient" leave a spurious field there, without a message (Magnetic fields)
```

The table, also an empty one, adds a magnetic field kept divergence-free to round-off: the vector potential on
the cell edges in the generalized Lorenz gauge, as IllinoisGRMHD evolves it; with it the observer `kind =
"magnetic"` writes t, E_mag, divB_max, divB_L2, B_max. A star with a magnetic field always runs on the cell-centred
fluid of refined runs (one box when `levels = 1`). [Magnetic fields](magnetic-fields.md) explains the methods, the
initial field and the checks.

**A tabulated nuclear equation of state** is one more kind of `[fluid.eos]`; `tov` and `stars` then have no
`k`. The stars are then the table's cold slice in β-equilibrium, and the fluid also
evolves the electron fraction; such runs use the cell-centred fluid, also on one level. [Neutron
stars](fluids.md#tabulated-nuclear-equations-of-state) explains it.

```toml
[fluid.eos]
kind = "tabulated"
table = "LS220_234r_136t_50y_analmu_20091212_SVNr26.h5"   # a stellarcollapse.org table (HDF5), from the run file's folder
cold_temperature_mev = 0.01  # the stars' temperature (default 0.01)
atm_temperature_mev = 0.01   # the atmosphere's (default 0.01)
atm_ye = 0.4             # optional: the atmosphere's Y_e (default: β-equilibrium at its density)
```

`roemer check` reads the table and refuses an atmosphere density below its lowest density, a central density above
its highest, temperatures outside it, and `k`, `gamma` or `gamma_th` alongside.
`failed_recovery = "keep_density"` works with a table too (at the cell's Y_e and the atmosphere's
temperature). Imported LORENE data and the
XCTS star cannot take a table yet.

**Neutrinos.** With a table, the matter can lose energy and lepton number to neutrinos by
a leakage scheme, or exchange them with neutrinos evolved by a two-moment (M1) transport. The leakage uses the
rates of Ruffert et al. 1996 as NRPyLeakage writes them, three species, optical depths by the path of least
resistance. [Neutrinos](neutrinos.md) explains both.

```toml
[neutrinos]
scheme = "leakage"       # or "m1"; without neutrinos leave the table out
sweeps = 1               # optical-depth sweeps per box step (default 1)
initial_sweeps = 2048    # at most this many sweeps at the start (default 2048) ...
initial_tolerance = 1e-8 # ... until the relative change is below this (default 1e-8)
diffusion_factor = 6.0   # D in t_diff = D tau^2/(c kappa) (default 6)
processes = ["beta", "pair", "plasmon", "bremsstrahlung"]   # default: all four
nucleon_blocking = "one" # or "both": the final states of both nucleons slow the beta processes (default "one")

[[observe]]
kind = "neutrinos"       # t, L_nue, L_anue, L_nux (erg/s), N_nue, N_anue, N_nux (1/s), E_nue, E_anue, E_nux (MeV)
every = 1.0
```

`roemer check` describes the leakage and its memory, and refuses it without a table, and the `neutrinos` observer
without it. `[neutrinos]` is a table of the
[registry](extensions.md#pieces-of-run-files-the-registry) built into the program (`roemer extensions`
lists it with its keys); its state, the optical depths, is the checkpoint section `leakage.tau`.
Or the two-moment transport (`scheme = "m1"`, after THC_M1; [Neutrinos](neutrinos.md#the-m1-transport)), which
takes `processes`, `nucleon_blocking` and its own keys (the leakage's optical-depth keys are refused with it, and the other way round):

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
radii = [50.0, 100.0]    # inside the coarsest level (default: 0.8 of its half-width); not with the leakage
n_theta = 16             # rings of the sphere's quadrature (default 16); not with the leakage
```

With M1 the `fields` observer can also write `nu_E` and `nu_flux_factor`. `roemer check` describes the scheme and
its memory, and refuses it without a table, and the `neutrinos` observer without a scheme. The radiation is in the checkpoint sections `m1.rad`, `m1.chi`,
`m1.boundary` and `m1.counters`.

**Stars on refined levels.** A `tov` star with `levels > 1` runs on every refinement box, and
`kind = "stars"` sets up one or more stars, each at a position and moving with a velocity (a Lorentz-boosted TOV
star; several are superposed). Both work with `[grid.follow]` (`body`: a star's number, or `"mean"`) and `[grid.chains]` (one chain
of boxes per star, following its centre of rest mass, merged when they meet). [Neutron stars](fluids.md#stars-on-refined-grids)
explains how the fluid is kept conserved across the levels.

```toml
[initial_data]
kind = "stars"
[[initial_data.star]]
k = 100.0                # with [fluid.eos] kind = "gamma_law"; the other equations of state are the same for all stars
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.1, 0.0]   # below 0.9 in magnitude
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.1, 0.0]
```

Every star must lie inside level 1 with a margin of 0.2 of its radius, and the stars must not touch. The observers
are `constraints`, `adm`, `fluid`, `horizon` (first about its `centre`, default the grid centre, then about the centroid of the horizon found last; the fluid's excision follows it), `track`, `fields`,
`tracers` and, with `[neutrinos]`, `neutrinos`.
`roemer check` adds the fluid's memory to its estimate. `[grid.adaptive]` is not available with fluids, and an `xcts` star stays on one level.

**When a star collapses.** Once a `horizon` observer has found an apparent horizon, the fluid inside it is held at
the atmosphere wherever the lapse is below `[fluid] excision_lapse` (default 0.2), and wherever its primitive
variables can't be recovered. Without this, the fluid near
the centre of the young black hole sooner or later produces a state faster than light and the run stops a few M
after the horizon forms. Nothing outside the horizon is touched, and a run in which no horizon appears is
computationally equivalent (identical to the last bit) to one without the excision. The log says when it first acts ("fluid held at the atmosphere where α < 0.2 inside the
apparent horizon (r < …; …), from t = …"), and the output keeps that line as the attribute `fluid_excision`. Without
a `horizon` observer it never acts. On refined levels the `horizon` observer searches more often once a collapse is
under way: with the lapse at its centre below `fast_below_lapse` (default 0.3; 0 turns this off) the next search
comes after `fast_every` (default `every`/4, at least one coarse step). And a failed primitive recovery in a cell
under a finer box (whose value the restriction replaces) is reset to the atmosphere and counted (the attribute
`covered_resets`) instead of stopping the run. [Neutron stars](fluids.md) explains the choices.

**Extended conformal thin-sandwich data** (`kind = "xcts"`): the constraints together with
the lapse and shift of a quasi-equilibrium slice (maximal slicing), for black holes as punctures with Bowen–York
momenta and spins, or for a star as the matter source. See [Initial data](initial-data.md).

```toml
[initial_data]
kind = "xcts"
omega = [0.0, 0.0, 0.0]  # angular velocity of the frame: the shift → Ω × r far away (corotation)
lapse_at_puncture = 0.0  # α at the punctures, 0 to 1 (0: α vanishes there)
tolerance = 1e-10        # Newton: largest update
[[initial_data.puncture]]            # the black holes, as for kind = "punctures"; works with [grid.follow] and [grid.chains]
bare_mass = 0.5               # finest [grid] spacing at most 0.05: 10 cells per mass
position = [3.0, 0.03, 0.03]
momentum = [0.0, 0.1, 0.0]
spin = [0.0, 0.0, 0.0]
# or, instead of black holes, a TOV star at the centre (one level; evolved as with kind = "tov"):
# (system = "fluid", with [fluid.eos] and [fluid.atmosphere] rho_atm as for kind = "tov")
# [[initial_data.star]]
# k = 100.0
# rho_c = 1.28e-3
```

The lapse and shift are those of the solve (`[gauge] initial = "from_data"`, the default for this kind), or with
`initial = "one"` or `"pre_collapsed"` that lapse and zero shift. With refinement, every level is solved in turn,
with boundary values from its parent. `roemer check` describes the data and solves them.

**Boson stars** (`system = "complex_scalar"`, `kind = "boson_star"`): equilibrium stars of a complex scalar field, placed,
boosted and superposed; every box carries the field. [Boson stars](boson-stars.md) gives the conventions and the
validation.

```toml
[complex_scalar]
potential = "mini"           # "mini" (V = |φ|²), "self_interacting" (+ ½ lambda |φ|⁴), "solitonic" (|φ|²(1 − 2|φ|²/sigma0²)²)
# lambda = 40.0              # with "self_interacting"
# sigma0 = 0.2               # with "solitonic"
[initial_data]
kind = "boson_star"
superposition = "adjusted"   # two stars: "adjusted" (default, Helfer et al. 2021 eq. 45) or "plain"; one or three and more: plain
dr = 0.001                   # radial step of the equilibrium solve
[[initial_data.star]]        # one table per star
central_amplitude = 0.0124   # A(0) of φ = A(r) e^{i(ωt + phase)}
position = [0.0, 0.0, 0.0]
velocity = [0.0, 0.0, 0.0]   # a Lorentz-boosted star; speed below 0.9
phase = 0.0
```

A single star starts with its own lapse and shift; several start with α = (det γ)^(−1/6) and zero shift
(`[gauge] initial` does not apply).

**Proca stars** (`system = "proca"`, `kind = "proca_star"`): equilibrium stars of a complex massive vector field,
placed, boosted and superposed (plainly); every box carries the field. [Proca stars](proca-stars.md) gives the
equations and the validation.

```toml
[initial_data]
kind = "proca_star"
dr = 0.001                   # radial step of the equilibrium solve
[[initial_data.star]]        # one table per star
frequency = 0.9              # 0.814 to 0.983, on the branch from the Newtonian limit; or central_potential = |Φ_c|
position = [0.0, 0.0, 0.0]
velocity = [0.0, 0.0, 0.0]   # a Lorentz-boosted star; speed below 0.9
phase = 0.0                  # A = e^{−i(ωt + phase)} (f dt + i g dr)
[evolution.damping]
gauss = 1.0                  # damping rate of the Gauss constraint (default 1)
```

A single star starts with its own lapse and shift; several start with α = (det γ)^(−1/6) and zero shift.

<a id="cosmology"></a>**Cosmology** (`system = "cosmology"`; `kind = "curvature_perturbation"`, `"curvature_bump"` or `"flrw"`): a radiation-dominated universe on one periodic box. The lapse and shift
are the cosmological ones (leave `[gauge] lapse`, `shift`, `eta` out), there is no `[fluid]` table (the matter is
the radiation fluid p = ρ/3), and the observers are `gw_spectrum`, `flrw` and `constraints` (no keys). See
[Cosmology](cosmology.md) for the physics.

```toml
[grid]
points = 256                     # N per side of the cube
spacing = 0.02454369260617026    # Δx; the side is L = N Δx (here 2π)
[boundary]
kind = "periodic"                # or "flrw": the outer three layers held at the exact background (processor only)
[initial_data]
kind = "curvature_perturbation"  # a Gaussian ζ; "curvature_bump": amplitude, width; "flrw": only h0
h0 = 100.0                       # H₀ at τ_ini = 1/H₀, where a_ref = 1
a_zeta = 1e-6                    # A_ζ of the lognormal spectrum
sigma = 0.05                     # its width σ_ζ (default 0.05)
k_star = 20.0                    # its peak k⋆
seed = 1                         # the realization
[gauge]
mu_l = 4.0                       # μ_L of ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref) (default 4)
[evolution]
hubble_courant = 0.01            # C_H of Δτ = min(C_CFL Δx, C_H/ℋ_ref) (default 0.01); `roemer check` warns when it is too large
t_end = 6.283185307179586        # the final conformal time τ
dissipation = 0.0                # the papers use none (the reader's default is 0.1)
formulation = "bssn"             # the papers' choice
```

**Binary neutron stars from LORENE** (`kind = "lorene"`): a data set of the Meudon group's
LORENE, evaluated at the run's grid points by the external program `lorene-export`, on one level or on refined boxes. See
[Binary neutron stars](lorene.md) for the three steps.

```toml
[initial_data]
kind = "lorene"
file = "bns.values"      # written by lorene-export at the points of `roemer lorene-points` (from the run file's folder)
```

The lapse and shift are the data set's (`[gauge] initial = "from_data"`, the default; `"one"` or `"pre_collapsed"`:
that lapse and zero shift). The equation of state is the data set's too: `[fluid.eos] kind = "from_data"`.

**Binary neutron stars from FUKA** (`kind = "fuka"`): a data set of FUKA, evaluated at
the run's points by the external program `fuka-export` (`roemer fuka-points` writes them). The keys are LORENE's
(`file`, `[[initial_data.star_centre]]`, and `[fluid.atmosphere] rho_atm`, `[gauge] initial`), plus the
evolution's equation of state in `[fluid.eos]`, which FUKA's data must match: a piecewise polytrope, a table,
or the gamma law (a single polytrope); `eos_tolerance` bounds the difference.
See [Importing FUKA data](fuka.md).

```toml
[initial_data]
kind = "fuka"
file = "bns.values"      # written by fuka-export at the points of `roemer fuka-points`
eos_tolerance = 0.01     # refuse data whose pressure differs from the evolution EOS's by more (relative; default 0.01)
[[initial_data.star_centre]]
position = [-15.2, 0.0, 0.0]   # as `fuka-export --centres ID.info` prints them
[[initial_data.star_centre]]
position = [15.2, 0.0, 0.0]
[fluid.eos]
kind = "piecewise"
name = "sly"             # FUKA's Cold_PWPoly with the same pieces
gamma_th = 1.8
[fluid.atmosphere]
rho_atm = 1e-11
```

**A black hole from FUKA** (`kind = "fuka_hole"`): one hole at the origin, spinning about z, evaluated at the run's points by `fuka-export`
(`roemer fuka-points` writes them). FUKA has no data inside the horizon; the inside is filled smoothly. See [A single black hole](fuka.md#a-single-black-hole).

```toml
[initial_data]
kind = "fuka_hole"
file = "hole.values"       # written by fuka-export at the points of `roemer fuka-points`
horizon_radius = 0.541624  # the radius of FUKA's excision sphere
mass = 1.0                 # optional: the Christodoulou mass the file must have
dimensionless_spin = 0.84  # optional: the one the file must have
filling_order = 6          # derivatives at the horizon that the filling continues, 2 to 7 (default 6)
```

The boxes are fixed (no `[grid.adaptive]`), and the finest must hold the horizon.

**The formulation:** `[evolution] formulation` = `"z4c"` (default), `"ccz4"`, `"z4cc"` or `"bssn"`, as in the
[benchmarks](benchmarks.md), with the constraint damping `[evolution.damping] kappa1` (required) and `kappa2` (0). BSSN is
there to compare with published runs that used it (see [black holes](black-holes.md#bssn)). It has no Θ and so no
constraint damping, which is why a run file with `formulation = "bssn"` can't also set `kappa1`, `kappa2` or `divide_by_lapse`, nor `ricci_gamma`: you'd
get an error rather than a setting that silently does nothing. With `"ccz4"` and a black hole set `kappa3 = 0.5`: with 1, the default, [a spinning hole was lost](validation.md#ccz4-spin). `"gh"` is
[the generalized harmonic formulation](generalized-harmonic.md), with keys of its own and an excised black hole; so is the system `"scalar_gauss_bonnet"`
([scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md)), which has no `formulation`.

The notes below explain the behaviours that don't fit in a table.

**The common horizon.** In a run with two or more punctures, a `horizon` observer with `body = "common"` searches
for the **common horizon**: from the last surface found (also across a resume) or from ellipsoids along the
punctures' axis. Times before it forms give NaN, and a surface whose expansion is far from zero anywhere is
rejected, not reported. The search starts once the punctures are within `max_separation` (default 3 total
masses) of each other. A search that finds nothing is expensive, so if you give `retry_shrink` (e.g. 0.9), a
failed search is tried again only once the separation has fallen below that fraction of what it was; it's off
by default, so every output searches and the first common horizon is found as early as possible. Once found,
it is searched at every output.

**Moving boxes.** With `[grid.follow]`, the refined boxes move in whole cells of their parent to stay centred on the
puncture (as tracked by `track`). If a moved box would leave its parent, `roemer check` and the run stop with
an error, not a crash.

**Chains of boxes.** For several black holes, `[grid.chains] first_level = k` gives each puncture its own boxes: the levels
from k on (k = 2 is the first refined level) hold one box per puncture, centred on it and following it, while
the coarser levels stay single boxes centred on `centre`. As the black holes approach, two boxes of a level
that would overlap are merged into one box covering both (the log says when), and their finer boxes merge in
turn once they meet. A `horizon` observer with `body = 1` searches in that puncture's box; with `body = "common"`,
the common horizon is searched in a box holding every puncture, i.e. once the boxes have merged.

**Adaptive refinement.** With a `[grid.adaptive]` table, the boxes of the levels from its `first_level` on are rebuilt every
`every_steps` coarse steps (and on the initial data, which are then set up again on the final boxes). A point of
level l − 1 is *tagged*, i.e. level l must cover it, when the criterion exceeds `threshold`: the undivided centred
difference of χ or the lapse, |u(i+1) − u(i−1)|/2 (`*_gradient`) or |u(i+1) − 2u(i) + u(i−1)| (`*_second`), the
largest over the three axes. Because the differences are undivided they shrink with the spacing, so one threshold
gives nested regions. Each puncture also tags a cube of `puncture_points` around it, and a program can add its own
tags (`RunOptions::tagger` in Rust). The tags are clustered into boxes (Berger–Rigoutsos), grown by `buffer` cells,
made into cubes with their centres on parent points, merged where they overlap and kept within `max_boxes`; every
box lies inside its parent with the four parent cells the interpolation needs. New boxes take the old boxes'
values where these cover them and are interpolated from their parent elsewhere; a regrid that changes nothing
changes nothing. With `[grid.chains]`, the chains are the initial layout and the levels from the chains' `first_level` on are
rebuilt (`criterion = "none"` with `puncture_points` then gives the chains' boxes again, regridded instead of
moved); without it, a binary gets boxes around both black holes from the χ criterion alone, merged when they meet.
`[grid.adaptive]` excludes `[grid.follow]`. Checkpoints store the layout, so a resumed run is computationally equivalent to a straight one.
On the GPU the regrid goes through the processor (the state is copied to the processor at every regrid and back
when the boxes changed); stepping stays on the GPU and the results are computationally equivalent to the processor's.

**GPU.** `[device] kind = "gpu"` runs flat, puncture, neutron-star, XCTS, boson-star, Proca-star, generalized harmonic, scalar–Gauss–Bonnet and cosmological runs on the graphics card, CUDA or HIP (XCTS data are solved on the processor first; the [regression tests](validation.md#the-regression-tests) on the card, which repeat saved runs and must give exactly the same numbers, include XCTS black holes; an XCTS star has no test there).
Every observer, checkpoint and resume gives results computationally equivalent to the processor's. An extension's initial
data run on the card when their matter is vacuum, built in or a `PointMatter` ([Extensions](extensions.md)). For stars on refinement trees, RAM expansion (`ram_expansion = true`) shares
more of the buffers between the boxes and lets a tree that is larger than the card keep its coarse boxes in host memory, with the same
results; `memory_budget_gb` sets the card's memory to plan the tree for (see
[GPU and RAM expansion](gpu.md#refinement-trees-larger-than-the-card)).

**Pieces from extensions.** A program built with extensions reads more than the tables, kinds and
observers listed here: an extension can register an `[initial_data] kind`, a table `[extension.NAME]` (for
example one that puts electromagnetic fields on every box) and `[[observe]]` kinds, each with its keys
([Extending the software](extensions.md#pieces-of-run-files-the-registry)). Its kinds have its name in front: `kind = "my_light:pulse"`. `roemer extensions` lists them.
Such a file checks, runs, checkpoints, resumes and branches like any other; the extension's tables and initial-data
keys are part of the checkpoint's identity. A kind, table or key that no piece of the program provides is refused
when the file is read, with the nearest name: `kind = "puncture"` gives "did you mean 'punctures'?".

**Waveforms.** Once a run has recorded a `waves` series, you can analyse it with
`roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv]`. It gives you the radiated
energy and angular momentum

- through each sphere as recorded. At finite radius Ψ₄ is too strong: the grid's observers do not use the standard (Kinnersley's) tetrad, which makes
  Ψ₄ larger by 1/(1 − 2M/R), and the near zone adds terms in 1/(ωR). This holds for every code that reads Ψ₄ at finite radius;
- at infinity from each sphere alone, by the published formula that corrects both (Nakano et al. 2015, arXiv:1503.00718, for a hole without spin), at orders 1 and 2.
  Take the outermost sphere at order 2; the other spheres and order 1 show how far to trust it. The error grows with l and with the wavelength over R;
- at infinity by a polynomial in 1/R of the given order, fitted across the radii at equal retarded time. Use radii spread over a factor of two or more and 20 or more
  samples per period; a fit of order 2 enlarges every small error of the spheres. **The default is order 2. For spheres as close as r = 30 to 50M and about 13 samples per period, `--order 1` is the safer choice for the waveform;** a `note:` says when
  the samples are too few for order 2. On our equal-mass binary, recorded so, the (2,2) mode of Ψ₄ misses the catalogue's by 0.0008 at order 1 and by 0.0095 at order 2 (mismatch; read from an output of an older version, corrected as described below). The formula above does better than either.

With `--out` you get a CSV of R ψ_lm and the strain R h_lm at infinity, by the polynomial, or with `--method formula` from the outermost sphere at order 2.
Lines that begin with `note:` say what makes the numbers less certain: a wave that has not come and gone within the run (the integration takes
the series as periodic), spheres that disagree at infinity, radii less than a factor of two apart, samples too coarse for the wave or for a fit of order 2, a gap in the samples, an ω₀ that lies
high for the mode's spectrum, or a run too short for its radii, which then has no value by the polynomial. A sample that is not a number, a negative mass and a sphere inside the horizon are errors. The initial burst of the initial data is part of the energy. The output's attribute
`psi4_vectors` names the angular vectors of its Ψ₄: `orthonormal` in the grid's metric. In an output without it they have unit length in the flat metric, and
`roemer waves` divides by (1 + M/2r)⁴. That factor, and the areal radius r (1 + M/2r)² used for every output, hold in isotropic coordinates; in the gauge of an evolved binary
they are [about 1 % off at r = 30M](validation.md#psi4-finite-radius). Extrapolated from r = 30, 40 and 50 this makes an energy or angular momentum
about 1 % wrong, and about 2 % for an output without the attribute. The cut-off ω₀ of the fixed-frequency integration should
be below the signal's lowest frequency. By default it is a quarter of the (2,2) mode's mean frequency, or, when that
mode stays below a tenth of the strongest one (a head-on collision along z, where only m = 0 radiates), a quarter of
the strongest mode's.

**Counting levels.** `levels` and `observe.level` count from 1 (the coarsest). `roemer check` prints what the run's log
says before the first step, such as about which star's box a shell lies, and refuses a file
whose horizon search cannot fit its level, or a puncture on a grid point. It warns of a `horizon` observer whose `level` leaves the hole fewer than 5 cells to the
horizon's radius, estimated as 0.8 of the hole's mass (for a common horizon, of the sum of the masses); without `level` the finest is taken. With the initial lapse 1
(`[gauge] initial = "one"`) it also refuses a puncture closer than half a cell (of the finest box holding it) to a grid
point: the huge values next to it blow the gauge up in the first steps (a puncture of mass 1 at 0.30 or 0.45 cells
from a point, h = 0.125, crashed by t = 0.375; from 0.5 cells on it ran); the pre-collapsed lapse has no such limit.

**What is refused.** `roemer check` and `roemer run` name every key that is wrong in one message: an unknown table or key (with the nearest name), a
missing one, a value of the wrong type or out of its range, a key that would change nothing, two keys that contradict each other, and geometry that cannot work.

**Keys that would change nothing** are for example: `eta`
without the Gamma driver; the gauge, `formulation`, `damping`, the dissipation and its weights, `impose_algebraic_constraints`, `ricci_gamma` and `[boundary]` with `cowling = true`;
`join_order` with one level; `dissipation_weight = "sqrt_chi"` without a dissipation; `[gauge] initial` for
`tov`, `stars`, `boson_star` and `proca_star`, which bring their own lapse and shift; a grid `centre` other than the origin and
`prolongation` or `coupling` for a star on one level; `lapse_at_puncture` with an `xcts` star, or without the solve's own lapse; `p_cut` and `n_s` without an initial magnetic
field; `threshold` with `criterion = "none"`; an observer's `level` that the grid does not have; the `horizon` observer's
`max_separation` and `retry_shrink` unless it searches for a common horizon, and its `centre`, `fast_below_lapse` and `fast_every`
except in stars on refined levels; tracer keys of another placement; `track` with `kind = "flat"`; for `formulation = "gh"`, `[grid.follow]` without a black hole
on two or more levels, `exponent` without `mu_l`, `buffer` without `from_horizon`, and `from_horizon` without a `horizon` observer. A key
that has an effect may always be written out with its default: it is then the same run.
The [list of keys](run-file-keys.md) gives each one's condition.

**Values that make no sense**: `t_end` and every observer's `every` must be
positive, and `dissipation` lie between 0 and 1. (The Kreiss–Oliger term is ε/(64h) Σ h⁶∂⁶; 0.1 to 0.5 is usual for stars; for black holes keep 0.1
and give each hole at least 10 cells of the finest spacing per mass: [too coarsely resolved holes drift](validation.md#cells-per-mass), less dissipation is
no cure, and `roemer check` warns of them;
negative ε amplifies the shortest waves, and above about 0.93/courant the time step itself is unstable for them.) Every
puncture and every star in a list needs a `position`, and no two may be the same. A
puncture's horizon (radius about m/2 for bare mass m) must lie inside the domain and be no larger than the finest box
around it.

**The end of a run:** a run takes the whole number of time steps (`courant` × `spacing`) nearest to `t_end`. When `t_end`
is not a whole number of steps, the run ends up to half a step before or after it; `roemer check`, the log and the
output's attribute `result` give the time reached, e.g. `completed to t = 0.25 (t_end = 0.3 is not a whole number of steps of
0.125)`. Cosmological runs shorten their last step and end at `t_end` exactly.

**Constraint damping and the time step.** The damping terms decay at the rate 2κ₁α (κ₁(2+κ₂)α for κ₂ > 0), α being the lapse. The time
integrator can only follow a decay whose rate times the time step stays below a limit: 2.785 for black holes, light and
cosmological runs (fourth-order Runge–Kutta), 2.512 for stars (third order). Above it the damping itself grows. `roemer check` warns when the number is above 0.8 of the limit, for a lapse of 1 (isolated bodies) or the lapse of the homogeneous universe
(cosmological runs), and the run warns once in its log when the lapse it finds brings it there. When the number passes the limit
itself, the run stops and gives this as its reason, in the message and in the output's `result`. (On a GPU the lapse is looked at when an observer
or a checkpoint is due, so there the warning and the stop can come later.) A smaller `kappa1` or `courant` cures it.

`divide_by_lapse = true` puts κ₁/α in the place of κ₁ in every damping term, as Alic, Kastaun & Rezzolla 2013
(arXiv:1307.7391) do for CCZ4. The rate is then 2κ₁ everywhere. Two cases ask for it: a lapse that grows without bound, as in the
expanding [Gowdy test](benchmarks.md), where the constant κ₁ always ends the run; and a black hole's inside,
where α → 0 switches the usual damping off. The program never divides by α, so α = 0 is harmless, and the
limit on the time step inside a hole is the same as far outside. The terms then depend on the slicing (they are no longer covariant in four dimensions). It works with
`z4c`, `ccz4` and `z4cc`, for every kind of run, on the processor and the GPU.

`kappa3` is the third constant of CCZ4, from Alic et al. 2012 (arXiv:1106.2254). It multiplies the part of
the constraint vector Z in the terms of ∂ₜΓ̂ⁱ that contain the shift's first derivatives. With 1, the default, the equations are covariant
in four dimensions. The paper found that black holes need a smaller value with a constant κ₁, and uses 0.5.
[Our own test](validation.md#ccz4-spin) agrees, so set 0.5 whenever there is a black hole. It works with `ccz4` only.

**Shift-weighted dissipation** (`[evolution] dissipation_shift_weight`, off by default): the
Kreiss–Oliger strength along each axis xⁱ becomes σᵢ = σ₀ + c_p |βⁱ| at every point and Runge–Kutta stage, with σ₀
the `dissipation` and βⁱ the shift of that stage. It is the dissipation of Carroll, Garey, Hirschmann, Neilsen et
al. 2026 (arXiv:2612.25040, Eq. 45 and Sec. V.5.3; Appendix C.3 for c_p), who use it to suppress noise near the
horizon; in three dimensions it applies per direction, as there. The value is a number between 0 and 10:
c_p = 8/3, written 2.6666666666666665, is the strength of the sixth-order dissipation hidden in a one-point upwinded fourth-order
advection stencil, which matches our operators (32/15 belongs to sixth order). There is no cap. Note that our
advection terms are already upwinded in that way, so the weight adds the same amount again on top of what the
stencil carries; the paper's runs with the weight used centred (compact) advection. On a single puncture (`benchmarks/shift_weighted_dissipation/`) the
weight did not lower the constraints near the horizon: H_rms in the shell 1 ≤ r ≤ 1.8 stayed within 4 % up to t = 5
and was 2–18 % higher at t = 6–8. The key is part of the numerics, so a branch
may switch it on or off.

**Less dissipation inside a black hole** (`[evolution] dissipation_weight = "sqrt_chi"`; `"one"`, the default, is the plain dissipation): the strength
of the Kreiss–Oliger dissipation is multiplied by √χ at every point and Runge–Kutta stage, and is 0 where χ is not positive. √χ goes to 0 at a puncture and to 1
far away (it is the W of arXiv:2404.01137, whose Eq. 20 weights the dissipation in the same way). It is meant for a black hole with few cells, which the plain
dissipation can set in motion ([Resolution of a black hole](black-holes.md#resolution-of-a-black-hole)). What to know:
- With `dissipation_shift_weight` the whole σᵢ = σ₀ + c_p |βⁱ| is multiplied.
- It acts on all variables of the spacetime and on matter fields on the same points (electromagnetic, scalar and Proca fields), which get the same
  dissipation as the spacetime. The fluid of stars and of cosmological runs has no such dissipation and is not touched.
- The outer band of the grid has no dissipation, with or without the key.
- In a cosmological run χ falls as 1/a², so the dissipation falls as 1/a everywhere, not only in a collapsing region. Where χ > 1 it is stronger than the plain one.
- It works with all four formulations and every kind of run on the processor and the GPU (several cards and RAM expansion included; on cards tested in
  emulation only). `formulation = "gh"` and `system = "scalar_gauss_bonnet"` have no χ and refuse the key, and so does `cowling = true`.
- **Not measured yet:** its effect on gravitational waves, on the noise at the edges of refinement boxes, and on a binary.
- The key is part of the numerics: a checkpoint of a run without it does not resume with it, but a branch may switch it on or off.

**The algebraic constraints** (`[evolution] impose_algebraic_constraints`, `false` by default): the conformal metric has det γ̃ = 1 and
the conformal extrinsic curvature is trace-free by definition, but the discretised equations keep that only up to truncation error, and
nothing takes a violation away again. With `true` both are imposed after every step: γ̃ᵢⱼ is multiplied by (det γ̃)^(−1/3), then
⅓ γ̃ᵢⱼ γ̃ᵏˡÃₖₗ is subtracted from Ãᵢⱼ. χ, K̂ and all other variables stay as they are, so the volume element and the trace of the extrinsic
curvature are those of the plain step; the physical metric γ̃ᵢⱼ/χ changes by the violation that is removed. What to know:
- It works with all four formulations, on one grid and on refined levels, with every kind of matter, on the processor and the
  GPU (also on several cards and with RAM expansion). `formulation = "gh"` and `system = "scalar_gauss_bonnet"` have no such variables and refuse the key, and so
  does `cowling = true`.
- It is done once per step of each box, after its boundary band is filled and before finer boxes, the parent or the fluid read the box.
  Some codes do it after every Runge–Kutta substep instead (Hilditch et al. 2013, arXiv:1212.2901, name one of each kind). For the fluids'
  integrator, whose stages enter its later sums, that would lower the order in time from 3 to 2.
- Points that a box takes from its parent when it moves are interpolated; they satisfy the two constraints again after the box's next step.
- When it helps: [noise that violates them grows without limit](benchmarks.md#with-the-algebraic-constraints-imposed) otherwise.
- The key is part of the numerics: a checkpoint of a run without it does not resume with it, but a branch may switch it on or off.

**The Γ̃ᵏ of the Ricci tensor** (`[evolution] ricci_gamma`, `"evolved"` by default; `formulation = "z4c"` only): the conformal Ricci tensor contains
Γ̃ᵏ once without a derivative, in the term Γ̃ᵏ Γ̃₍ᵢⱼ₎ₖ. The solver's Z4c takes the evolved Γ̃ᵏ there. `"from_metric"` takes γ̃ˡᵐ Γ̃ᵏₗₘ, computed from the conformal
metric, which is what the papers on Z4c print (Bernuzzi & Hilditch 2010, arXiv:0912.2920; Cao & Hilditch 2012, arXiv:1111.2177; Hilditch et al. 2013,
arXiv:1212.2901). The two are the same where the constraint Γ̃ᵏ = γ̃ˡᵐ Γ̃ᵏₗₘ holds. What to know:
- Choose `"from_metric"` to compare with a code that evolves the published equations. The choice can matter: for the gauge wave of amplitude 0.1 with κ₁ = 1 the largest error of γ_xx
  after 50 crossing times is about seven times larger with `"from_metric"` (`verification/published-ricci/PLAN.md`).
- The other formulations have no such choice and refuse the key: BSSN always computes it from the metric, and CCZ4 and Z4cc take the evolved one, which is their published form. So do
  `formulation = "gh"` and `system = "scalar_gauss_bonnet"`, and `cowling = true`.
- It works with every kind of matter, on one grid and refined levels, on the processor and the GPU (also on several cards and with RAM expansion).
- The `constraints` and `waves` observers measure both forms in the same way, with the evolved Γ̃ᵏ.
- The key is part of the numerics: a checkpoint of a run without it does not resume with it, but a branch may change it.

**The outer edge of an open box** (`[boundary] kind`): what the outermost three points on each side of the coarsest grid follow. Both
values use the Sommerfeld condition: every variable u of the spacetime, and of matter fields on the same points, is taken as a wave that runs outwards on top of its value
u₀ far away, ∂ₜu = −v (∂ᵣu + (u − u₀)/r).
- `"interior_rate"`, the default, adds what the evolution equations give besides such a wave: the difference between the rate of change and the Sommerfeld
  condition's at the nearest point inside the band, times r_inside/r. Parts of the solution that are not outgoing waves, such as the field of a body that moves, then change at the edge much as they do inside.
- `"sommerfeld"` is the condition alone.
- `fall_off = p` goes with `"interior_rate"` and takes the difference times (r_inside/r)ᵖ; p = 1 is the default. Of a field at rest that falls off as 1/rⁿ the condition alone makes a false rate of change as 1/rⁿ⁺¹, so p = n + 1 takes just that away: the 1/r² parts of the
  field of a star or a hole at rest are left alone with `fall_off = 3.0`. For a star at rest at spacing 1.5 or 1.0 with the edge at 21 or 22 the false rate of χ in the middle of a face is then 13 to 15 times smaller than with the default, by one evaluation of the equations.
  In our long runs a hole at rest with the edge at 48M had errors at its horizon 17 to 213 times smaller than with the default and 3 to 15 times smaller than with `"sommerfeld"`, and the waves of an orbiting pair did not change. For a star at rest it missed one of its criteria:
  far from the edge the star's density rose as much as with the other two. So it is an option and not the default ([the results](https://github.com/ncnielsen/roemer/tree/main/verification/outer-edge)).

What to know:
- With the default the lapse near the edge can drift in long runs, because the edge follows the interior's own rate. The plain condition's term (u − u₀)/r pulls every variable towards its value far away.
- **For a black hole at rest with a near edge use `fall_off = 3.0` or `"sommerfeld"`.** With the edge at 48M the default's lapse at the horizon was off by 1.2 % at t = 300 to 400M, with `"sommerfeld"` by 0.04 % and with `fall_off = 3.0` by 0.005 %. The (2,2) wave of an orbiting pair was the same with
  all three to t = 300. Other cases have not been measured: if the edge matters to a result, compare the conditions, and a box twice as large.
- **Neither holds a star at rest whose edge is close:** at 2.6 times the star's radius its central density drifts by 0.4 to 2 % within t = 50, down with the default and up with the plain condition. Keep the edge [well away from a star](validation.md#star-near-the-edge).
- It works for black holes, boson and Proca stars and stars of fluid, on one grid and on refined levels, on the processor and the GPU (several cards, two computers and
  RAM expansion included; on cards tested in emulation only). The refined boxes take their edges from the next coarser level either way.
- <a id="how-far-away-the-edge"></a>**How far away the edge should be.** No condition lets everything out: the edge disturbs the run a little from its first step on, and the disturbance travels inwards. It starts at the innermost of the edge's three points, 2 h from the
  face of the coarsest box (h is its spacing). Light and gravitational waves need the time L − 2h − r to a sphere of radius r, where L is half the width of the coarsest box, and changes of the lapse are √2 times faster with the default slicing.
  Until then the edge is not felt there: in [our runs](https://github.com/ncnielsen/roemer/tree/main/verification/outer-distance) of stars and holes at rest the difference before this time was below a thousandth of what came later. `roemer check` prints both times for each hole, each star (to its middle, where it is at the start) and each sphere of `waves`, `psi4`, `adm` and `cce_worldtube`, beside the end of the run.
  The simplest way to move the edge is one more coarse level: take `levels` one higher and `spacing` twice as large, and the finer boxes stay as they are. That doubles L and costs one box more in memory and less than a hundredth more time with seven levels, a sixth with two.
  Raise `level` by one too where an observer names it, and keep `[gauge] eta` times the coarsest time step (`courant` × `spacing`) at 2 or below; `roemer check` refuses more.
- **How much the edge changes, for a star at rest.** Up to the time 2.2 L the central density changes at most by 6.9 (m/L)^2.24 of itself with the default edge, by 32 (m/L)^2.76 with `"sommerfeld"` and by 28 (m/L)^3.66 with `fall_off = 3.0`, m being the star's mass. For a star of mass 1.4 with the edge at 24
  that is 1.2, 1.3 and 0.09 %, and with the edge at 48 it is 0.25, 0.19 and 0.007 %. The rule was made from one star and then [held for a second, denser one](https://github.com/ncnielsen/roemer/tree/main/verification/outer-distance). It was measured for polytropes with Γ = 2 on coarse grids (8 cells to the radius), with the edge at 8.6 to 34 star masses;
  `roemer check` tells the number for such a star and nothing for others. What happens after 2.2 L was not measured.
  For holes and for waves there is no rule yet: test the distance by running once more with one coarse level more.
- `"periodic"` boxes have no edge. With `cowling = true`, where the spacetime is not evolved, the table is refused; `formulation = "gh"` and `system = "scalar_gauss_bonnet"` have
  boundaries of their own, with the words of their pages. The fluid's and the magnetic field's own boundary (`[fluid.magnetic] outer_boundary`) is not touched.
- Both keys are part of the numerics: a checkpoint of a run with one value does not resume with the other, but a branch may change it.

**The joins between refinement boxes** (`[evolution] join_order`, 4 by default): a box takes the outermost three points on each side from the next coarser level, its parent, at every
stage of a step, and so do the points it newly covers when it moves or the boxes are laid out anew. In space the values are interpolated with a Lagrange polynomial through 4 points of the parent
per axis, exact for cubic functions, with an error of fourth order in the spacing; with `join_order = 6` through 6 points, exact for degree 5, with an error of sixth order. What to know:
- **It is an experiment.** Whether it improves a black-hole run is not known. The other errors at a join stay: the interpolation in time, and the finer box's values copied to the coincident points of its parent, are the same with both.
- **It needs more room.** A box must lie at least 5 cells of its parent inside its parent's faces, with 4 points 4 cells. A box without that room is refused before the first step with its level and place; a box that moves
  stops the run when it comes closer, and adaptive boxes are cut there. Give the parent more points, or place the boxes further in.
- Black holes and boson and Proca stars take it, on the processor and the GPU (several cards and two computers included; on cards tested in emulation only). Stars of fluid, `formulation = "gh"` and `system = "scalar_gauss_bonnet"` refuse
  6, and one level refuses the key, because it has no join.
- Filling the edges reads 216 points in the place of 64 for each value; the planner of a run on several cards counts that.
- The key is part of the numerics: a checkpoint of a run with one value does not resume with the other, but a branch may change it if the boxes have the room.

**Output:** one HDF5 file, `<name>.h5`:
- root attributes: format, version, git commit, the run file as you wrote it (`run_file`) and with every default written out (`run_file_full`), the
  size and SHA-256 of every input file (`inputs`), the result;
- one group per observer, with one dataset per column.

A `fields` observer also writes 3D files beside it (an XDMF file and one HDF5 file per output time).

It is rewritten every five minutes and at the end.

**Checkpoints:** a checkpoint is written every 15 minutes (`[checkpoint] minutes`) to `checkpoints/<name>.ckpt` in the output
folder, with the previous one kept as `<name>.ckpt.prev`; a state that is not finite is never written. Running the
same command again resumes from it, and the result is computationally equivalent to an uninterrupted run. What counts is
the values, not the text: comments, the order of the keys, a default written out, `[device]`, `[checkpoint]` and the place of an input file may differ.
With another value the checkpoint is refused: the message names the key, both values and the command that goes on as a branch where that is possible. So is one whose
input files changed (a LORENE or FUKA data set of other contents, say): the checkpoint records each file's size and SHA-256. The output keeps the program that
started the run in `version` and `git_commit`; each program that resumed it adds its version, commit, the time and
the run's time to `resumed_by`. Once a run has completed, running the same command again skips it (its output says
`completed`, with the same values and input files); `roemer run --rerun` computes it again. The line names the version that computed it, if that is another one. A completed output with
other values or input files, or one that cannot be read, is replaced, and `roemer run` says so. A completed output that does not say its values is not replaced without `--rerun`.

A completed run removes its checkpoints, unless the run file says `[checkpoint] keep_last = true`: then it keeps one
checkpoint, of its last step (at `t_end`), as `checkpoints/<name>.ckpt`, and removes the earlier ones. Continue it to a
later time with a run file whose `t_end` is later, as a branch (below). This does not work for a universe (`system = "cosmology"`): the checkpoint
is kept, but such a run cannot be branched, and `roemer check` and the log say so. For every other run:

```sh
roemer run --out results bns.toml                          # t_end = 1000, [checkpoint] keep_last = true
roemer run --out results_2000 --from results/checkpoints/bns.ckpt bns.toml   # the same file with t_end = 2000
```

The continued run is computationally equivalent to a run straight to the later `t_end` (its state, and its rows from the first
run's `t_end` on), on the processor and the GPU. Its output starts at the first run's `t_end`; the first output keeps
the part before. Two things count from the continued run's own start, as in any branch: the rest-mass budget of
fluids (`fluid_interventions`) and the numbering of a `fields` observer's files. Give it another `--out` folder or another file name: where the first run's output and kept checkpoint
are, `roemer run --from` refuses, as it would resume that checkpoint instead. `roemer run --rerun` of a run that kept
its checkpoint removes the checkpoint first, so the run is computed again from the start. The key is not part of the
run's identity: a checkpoint resumes and branches with or without it.

Every system writes the same checkpoint format: a binary container with a short text header (which
system, the run file's identity, the time step and the step reached, the input files, and the run's lineage: which
program started it, which resumed it, what it was branched from) and named sections for the state, each observer and
each controller, each with its own checksum. A checkpoint is written to `<name>.ckpt.tmp`, synced, and then renamed
into place; if the current file is damaged (a checksum or length is wrong), the run resumes from `.ckpt.prev` and says
so in the log.

A run goes on only from a checkpoint of 0.17 or later.

### Branching from a checkpoint

To try other numerics on a run that has already got somewhere (say, a smaller `courant` from just before the merger),
you don't have to start again from t = 0. Start a new run file from the old run's checkpoint:

```sh
cp results/checkpoints/bns.ckpt bns_t1650.ckpt        # keep a copy: the run overwrites its checkpoint
roemer run --out branches --from bns_t1650.ckpt bns_ko02.toml
```

The branch starts from the checkpoint's state at its time and evolves with the numerics of its own run file. It is
available for every kind of run but universes: black holes, boson and Proca stars, stars of fluid on one level and on refined levels, the generalized harmonic
formulation and scalar–Gauss–Bonnet gravity (these two with an unchanged time step), on the
processor and the GPU alike.

- **What may differ:** the numerics. That covers `[evolution]` `dissipation`, `dissipation_shift_weight`, `dissipation_weight`, `impose_algebraic_constraints`, `ricci_gamma`, `join_order`, `courant` and `t_end`, `[boundary]` and `[device]`; the
  `[fluid]` table's `reconstruction` (see below), `riemann`, `positivity`, `prolongation`, `coupling` and `excision_lapse`, and the whole
  `[fluid.atmosphere]` table (except `rho_atm`, part of the initial data); and the gauge's parameters (`[gauge]` `lapse`, `shift`, `eta`; `[evolution.damping]` `kappa1`, `kappa2`, `kappa3`, `divide_by_lapse`). Observers
  may differ too (their keys are checked as in any run file). A checkpoint written on the GPU can be branched on
  the processor and the other way round.
- **What must be the same:** everything that defines the state and its layout. That is `[grid]`, `[initial_data]`
  (with `[fluid.eos]`, `[fluid.atmosphere] rho_atm` and `[gauge] initial`), the formulation (`[evolution] formulation`) and `cowling`. The reconstruction may change between `wenoz`, `ppm` and
  `mp5`, but not to or from `mc`, because that changes the fluid's ghost cells. A branch that breaks one of these
  rules is refused, and the message names what differs.
- **Output:** a fresh `<name>.h5` that starts at the checkpoint's time. Its root attributes record where it came
  from: `branch_from` (the checkpoint), `branch_time`, `branch_step`, `branch_original_run_file` (the original's
  run file, or its identity if it was not run by `roemer`), `branch_original_version` and `branch_original_git_commit`,
  and `branch_observers_continued`.
- **Observers:** an observer that is unchanged and at the same position in the list continues where it was. It keeps
  its next output time, its horizon radius and, if the time step is also unchanged, its tracers. Any other observer
  starts fresh at the checkpoint's time: its outputs fall on the multiples of its `every`, and new tracers are
  placed at the branch's first tracer step. A `horizon` observer that changed (another `every`, say) still starts
  from the original horizon's radius and centre at its place, and the excised region always carries over, so a
  branch taken next to a black hole is excised from its first step.
- **Input files:** a branch needs the same input files (a LORENE or FUKA data set) as the original: the checkpoint records
  their sizes and SHA-256, and a file that changed is refused by name.
- **With an unchanged time step,** steps are counted as in the original run. A branch with an identical run file
  writes rows computationally equivalent to the original's from the checkpoint's time on.
- **With another Courant factor,** steps are counted from the checkpoint's time (kept in the checkpoint's clock, and
  shown in the output as `branch_t0`). The first
  step interpolates the refinement boundaries linearly in time, as after a regrid, because the parents' earlier
  states lie one old step back.

- **Output directory:** give the branch a fresh `--out` directory (or at least one without
  `checkpoints/<name>.ckpt` for the branch's file name). If that directory already holds a checkpoint of that
  name, it is resumed and `--from` is ignored; a checkpoint of another run file there is refused. A branch with a
  different file name may share the original's directory (its outputs are `<name>.h5` and
  `checkpoints/<name>.ckpt` of its own name), but a separate directory keeps things clear.

A branch is checkpointed like any run: run the same command again and it resumes from its own checkpoint, ignoring
`--from`. A run keeps only its latest checkpoint and the one before it (`.prev`). To branch from several times, copy
the checkpoint while the original runs.

## Format and versions

Every run file says how it is written (`format = 4`) and whose defaults hold (`defaults`).

- **A file keeps its meaning.** A default changes only with a version, and a file goes on with those of the version that it names.
  A fault whose repair changes numbers is repaired for every file; `roemer check` says so to the files that it concerns.
- **One format is read.** A file of an older format is refused, and the message names the last release that reads it.
- **Every run file of the repository is in the present format**; a test reads them all.
- **Results are not rewritten.** The copy of a run file stored with its results records what actually ran and
  stays in the format it was run with.
