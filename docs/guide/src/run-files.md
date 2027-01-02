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
bare_mass = 1.25         # 10 cells of the finest spacing (0.125): see Resolution of a black hole
position = [0.0625, 0.0625, 0.0625]   # the middle of the grid, but not on a grid point of any level
momentum = [0.0, 0.0, 0.0]         # non-zero momentum or spin: Bowen–York data
spin = [0.0, 0.0, 0.0]             # an angular momentum J, in L²

[boundary]
kind = "interior_rate"   # the outer edge: "interior_rate" (the default) or "sommerfeld" (Numerical options); "periodic": for cosmology, and
                         # for one grid without stars of fluid; it repeats after points × spacing along each axis, and lies
                         # about `centre` (in cosmology it goes from 0 on)
#fall_off = 1.0          # with "interior_rate": the power of r_inside/r by which the interior's rate falls off at the edge (Numerical options)

[gauge]
lapse = "1+log"          # "1+log", "harmonic", "frozen"
shift = "gamma_driver"   # "gamma_driver", "harmonic", "frozen"
eta = 2.0                # the Gamma driver's damping, 1/length: 1 to 2 over the mass is usual. Required: a scale of your problem
initial = "pre_collapsed"    # the default for punctures; or "one"; "from_data": the data's own lapse and shift
                             # (xcts, lorene, fuka, fuka_hole; the default there)

[evolution]
t_end = 40.0
courant = 0.25           # dt = courant × spacing (coarsest level)
dissipation = 0.1        # a black hole needs at least 10 cells per mass, or it can start to move by itself
# dissipation_shift_weight = 2.6666666666666665   # (8/3) optional: dissipation σ₀ + c_p|βⁱ| along xⁱ; 0 when not given
formulation = "z4c"      # "z4c" (default), "ccz4", "z4cc", "bssn" or "gh"
# optional keys; Numerical options explains them and dissipation_shift_weight:
# dissipation_weight = "sqrt_chi"      # optional: the dissipation times √χ at each point; "one" when not given
# impose_algebraic_constraints = true   # optional: det γ̃ = 1 and tr Ã = 0 after every step; false when not given
# join_order = 6          # optional, two levels or more, no fluid: points per axis by which a box takes its edge from its parent; 4 when not given
# join_uncopied = 0       # optional, as join_order, not with RAM expansion: the parent's layers inside a box's edge that keep their own values; 1 when not given
# join_refill = true      # optional, as join_uncopied: the box takes its edge once more after that; false when not given
# ricci_gamma = "from_metric"   # optional, z4c only: the published form of one term of the Ricci tensor; "evolved" when not given

[evolution.damping]      # the Z4 formulations' constraint damping (none with bssn)
kappa1 = 0.02            # 1/length: about 0.02 over the mass is usual. Required: a scale of your problem
kappa2 = 0.0
divide_by_lapse = false  # true: κ₁/α in the place of κ₁
# kappa3 = 0.5           # optional, ccz4 only: how much of Z there is in the terms with the shift's derivatives (Numerical options); 1 when not given

[device]                 # where the run is computed; no part of what it is: a checkpoint resumes on either
kind = "cpu"             # or "gpu": computationally equivalent results, through roemer
# ram_expansion = true   # RAM expansion (gpu): what does not fit the card waits in main memory
# memory_budget_gb = 16  # ... planning the tree for this much of the card instead of its free memory less 1 GB
# gpus = 2               # black holes, boson and Proca stars, light, cosmology, stars on refinement trees: the first two cards; "all"; or a list, [0, 1]; default 1
# computers = ["192.168.1.2:4040"] # ... and the cards of another computer, where `roemer assist` listens
# machine_file = "ours.toml"  # ... numbers of the cards given instead of measured (see GPU and RAM expansion)

[checkpoint]             # optional; no part of what the run is either
minutes = 15             # between two checkpoints
keep_last = false        # true: a completed run keeps a checkpoint at t_end, to continue it later (Checkpoints)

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
| `psi4` | a sphere at most, and by default no more than, 6 cells from the coarsest box's face; `n_theta`: [rings](outputs.md#waves-short-waves) | t, \|ψ₄₂₀\|, \|ψ₄₂₂\|, E_rad, all at [finite radius](known-limitations.md#psi4-finite-radius) |
| `waves` | `n_theta`: [rings](outputs.md#waves-short-waves) | t, then `r<R>_l<l>m<m>_re` / `_im` for every radius and mode: the Ψ₄ modes, each sphere on the finest level that holds it with 6 cells to spare (nearer to a box's face there is no Ψ₄), at [finite radius](known-limitations.md#psi4-finite-radius) |
| `fluid` | — (star runs) | t, rho_c, rho_max, rest_mass, alpha_c (ρ and α at the grid centre; on refined levels from the finest box there, the rest mass summed over all levels) |
| `tracers` | (star runs) one of `count` (tracers placed by rest mass, among cells with ρ > `rho_min`), `points` with `box_min` and `box_max` (a lattice, optionally only where ρ > `rho_min`) or `positions` ([[x, y, z], …]); `unbound` ("bernoulli": −h u_t > 1, or "geodesic": −u_t > 1) | series `tracers`: t, moving, left, excised, unbound, unbound_mass (the count unbound times each tracer's rest mass, when placed by mass); and one series per tracer, `tracers_0001`, …: t, x, y, z, rho, eps, vx, vy, vz, minus_u_t, bernoulli, unbound, status (0 moving, 1 left the grid, 2 excised). [Neutron stars](neutron-star-collapse.md#tracer-particles) explains them |
| `magnetic` | (star runs with a `[fluid.magnetic]` table) none | series `magnetic`: t, E_mag (½∫ W b² √γ d³x), divB_max and divB_L2 (the discrete ∇·B̃ over the composite grid), B_max (largest √(B_i B^i)). [Magnetic fields](magnetic-fields.md) |
| `fields` | `fields` (["alpha", "chi", "K", "H"], star runs also "rho"; also Ψ₄ as `psi4_re`, `psi4_im`; with `[fluid.magnetic]` the field as `B` (B^i), `b2` (b², twice the magnetic pressure) and `divB` (the cells' ∇·B̃); boson and Proca stars `phi_re`, `phi_im`, `abs_phi`; scalar–Gauss–Bonnet runs `phi` and `alpha` only), `levels` ("all", or a list such as [1, 3]), `plane` and `plane_at` (it must meet one of the levels) | 3D data for ParaView and VisIt, or a plane for visualisations: `<name>_fields.xmf` (XDMF) and one HDF5 file per output in `<name>_fields/`, every refinement box a block of its own; in `<name>.h5` the series t, blocks and `fields_blocks`. Fields, files, how to open them and how to make a visualisation: [Output reference](outputs.md#3d-output-and-visualisations-the-fields-observer); `roemer check` reports the disk space |
| `noether` | — (boson-star and Proca-star runs) | boson stars: t, N (the boson number, the Noether charge of the complex scalar field, summed over all boxes), max_abs_phi (the largest \|φ\| on the finest level); Proca stars: t, Q (the Noether charge of the Proca field), max_abs_Phi (the largest \|Φ\|, the scalar potential, on the finest level) |

**Names.** The series has the name of the observer's kind. `name = "..."` gives another, and is required where two observers are of one
kind, so that adding one never renames another.

**A neutron star** (`system = "fluid"`, `kind = "tov"`, one level) is a polytropic TOV star p = K ρ^Γ, evolved as a Γ-law perfect
fluid, or a star of a piecewise-polytropic equation of state with a thermal part;
The chapters from [a first star](fluids.md) on cover it in depth. These are its keys:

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
10⁻¹¹ and for large grids, where the atmosphere would otherwise carry a noticeable rest mass. [Atmosphere](neutron-star-matter.md#atmosphere)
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
stars](neutron-star-matter.md#tabulated-nuclear-equations-of-state) explains it.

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
of boxes per star, following its centre of rest mass, merged when they meet). [Neutron stars](neutron-star-collapse.md#stars-on-refined-grids)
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
`covered_resets`) instead of stopping the run. [Collapse](neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole) explains the choices.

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
(`roemer fuka-points` writes them). FUKA has no data inside the horizon; the inside is filled smoothly. See [A single black hole](black-holes.md#a-single-black-hole-from-fuka).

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
get an error rather than a setting that silently does nothing. With `"ccz4"` and a black hole set `kappa3 = 0.5`: with 1, the default, [a spinning hole was lost](known-limitations.md#ccz4-spin). `"gh"` is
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
turn once they meet. Merged boxes do not part again: the merged box follows the mean of the bodies in it, so bodies that move apart after a close passage leave it and go on with fewer points.
The log warns when one is no longer on the finest level. For black holes on such orbits add `[grid.adaptive]` with `criterion = "none"`, which builds the boxes anew; for stars larger boxes (`points` of the chains) hold both for longer. A `horizon` observer with `body = 1` searches in that puncture's box; with `body = "common"`,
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
data run on the card when their matter is vacuum, built in or a `PointMatter` ([Extensions](extensions.md)). With RAM expansion (`ram_expansion = true`) a run can be larger than the card: its coarse boxes, or the box of a universe, wait in main memory, with the same
results; `memory_budget_gb` sets the card's memory to plan the run for (see
[GPU and RAM expansion](gpu.md#ram-expansion)).

**Pieces from extensions.** A program built with extensions reads more than the tables, kinds and
observers listed here: an extension can register an `[initial_data] kind`, a table `[extension.NAME]` (for
example one that puts electromagnetic fields on every box) and `[[observe]]` kinds, each with its keys
([Extending the software](extensions.md#pieces-of-run-files-the-registry)). Its kinds have its name in front: `kind = "my_light:pulse"`. `roemer extensions` lists them.
Such a file checks, runs, checkpoints, resumes and branches like any other; the extension's tables and initial-data
keys are part of the checkpoint's identity. A kind, table or key that no piece of the program provides is refused
when the file is read, with the nearest name: `kind = "puncture"` gives "did you mean 'punctures'?".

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
`join_order`, `join_uncopied` and `join_refill` with one level; `join_refill` where the edge reads nothing that the parent took; `dissipation_weight = "sqrt_chi"` without a dissipation; `[gauge] initial` for
`tov`, `stars`, `boson_star` and `proca_star`, which bring their own lapse and shift; a grid `centre` other than the origin and
`prolongation` or `coupling` for a star on one level; `lapse_at_puncture` with an `xcts` star, or without the solve's own lapse; `p_cut` and `n_s` without an initial magnetic
field; `threshold` with `criterion = "none"`; an observer's `level` that the grid does not have; the `horizon` observer's
`max_separation` and `retry_shrink` unless it searches for a common horizon, and its `centre`, `fast_below_lapse` and `fast_every`
except in stars on refined levels; tracer keys of another placement; `track` with `kind = "flat"`; for `formulation = "gh"`, `[grid.follow]` without a black hole
on two or more levels, `join_order` with one level, `exponent` without `mu_l`, `buffer` without `from_horizon`, and `from_horizon` without a `horizon` observer. A key
that has an effect may always be written out with its default: it is then the same run.
The [list of keys](run-file-keys.md) gives each one's condition.

**Values that make no sense**: `t_end` and every observer's `every` must be
positive, and `dissipation` lie between 0 and 1. (The Kreiss–Oliger term is ε/(64h) Σ h⁶∂⁶; 0.1 to 0.5 is usual for stars; for black holes keep 0.1
and give each hole at least 10 cells of the finest spacing per mass: [too coarsely resolved holes drift](known-limitations.md#cells-per-mass), less dissipation is
no cure, and `roemer check` warns of them;
negative ε amplifies the shortest waves, and above about 0.93/courant the time step itself is unstable for them.) Every
puncture and every star in a list needs a `position`, and no two may be the same. A
puncture's horizon (radius about m/2 for bare mass m) must lie inside the domain and be no larger than the finest box
around it.

**The end of a run:** a run takes the whole number of time steps (`courant` × `spacing`) nearest to `t_end`. When `t_end`
is not a whole number of steps, the run ends up to half a step before or after it; `roemer check`, the log and the
output's attribute `result` give the time reached, e.g. `completed to t = 0.25 (t_end = 0.3 is not a whole number of steps of
0.125)`. Cosmological runs shorten their last step and end at `t_end` exactly.

**Numerical options.** Damping, the weights of the dissipation, the algebraic constraints, `ricci_gamma`, the outer edge and the joins of the boxes are
explained in [Numerical options](numerical-options.md), each with what to watch for. The damping limits the time step:
`roemer check` warns when `kappa1` is near [what the integrator can follow](numerical-options.md#constraint-damping-and-the-time-step), and a run stops when it is passed. A smaller `kappa1` or `courant` cures it.

**Waveforms.** What `roemer waves` makes of a recorded `waves` series, and which radii and samples it needs, is in [Waveforms](waveforms.md).

**Output:** one HDF5 file, `<name>.h5`:
- root attributes: format, version, git commit, the run file as you wrote it (`run_file`) and with every default written out (`run_file_full`), the
  size and SHA-256 of every input file (`inputs`), the result;
- one group per observer, with one dataset per column.

A `fields` observer also writes 3D files beside it (an XDMF file and one HDF5 file per output time).

It is rewritten every five minutes and at the end.

<a id="branching-from-a-checkpoint"></a>**Checkpoints.** A checkpoint is written every 15 minutes (`[checkpoint] minutes`), and running the same command again goes on from it. `[checkpoint] keep_last = true` keeps the one of the last step,
so that a completed run can be continued. What may change when a run resumes, how to continue a completed run and how to branch are in [Checkpoints](checkpoints.md).

## Format and versions

Every run file says how it is written (`format = 4`) and whose defaults hold (`defaults`).

- **A file keeps its meaning.** A default changes only with a version, and a file goes on with those of the version that it names.
  A fault whose repair changes numbers is repaired for every file; `roemer check` says so to the files that it concerns.
- **One format is read.** A file of an older format is refused, and the message names the last release that reads it.
- **Every run file of the repository is in the present format**; a test reads them all.
- **Results are not rewritten.** The copy of a run file stored with its results records what actually ran and
  stays in the format it was run with.
