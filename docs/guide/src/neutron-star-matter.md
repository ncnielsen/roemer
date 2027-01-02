# Neutron stars: matter, atmosphere and rest mass

*On the processor and the GPU, computationally equivalent (identical to the last bit). AMD cards: tested on one card
([known limitations](known-limitations.md#amd-cards)).*

[A first star](fluids.md) is made of the simplest matter there is. This chapter covers matter closer to that of real neutron stars, the
thin atmosphere that a star needs around it on a grid, and how to see where a run's rest mass went.

## Equations of state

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
each with the SLy crust, and `gamma2`, the single polytrope K = 100, Γ = 2 of the test stars, with a thermal
part. You can also give the pieces yourself, in units G = c = M_☉ = 1, where a density of 1 is 6.176 × 10¹⁷ g/cm³:

```toml
[initial_data]
kind = "tov"
rho_c = 1.45e-3          # about 1.4 solar masses with SLy
[fluid.eos]
kind = "piecewise"
name = "sly"             # a built-in fit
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

The single polytrope is `kind = "gamma_law"` with `gamma`, and each star then gives its own `k`; it is evolved as a Γ-law gas. With the other kinds a
star has no `k`. `[fluid.eos]` holds the equation of state of every fluid run:
the star of `kind = "tov"`, all stars of `kind = "stars"`, and the XCTS star. `roemer check` lists the pieces.

The equations of state are checked against Read et al.'s tables, and on the GPU against the processor (tests in
`eos`; the website has [the results](https://numericalsolution.com/verification/neutron-stars.html)).

One detail matters for the GPU: the powers ρ^Γ are computed by a small power function written with additions,
multiplications and divisions only (`eos::pow`), the same on the processor and the card, because the library
`pow` functions of the two differ in the last bits. It is accurate to about 10⁻¹⁴.

The primitive recovery stops when Newton's correction to the pressure falls below 10⁻¹⁴ of it (the Γ-law) or 10⁻¹²
(the piecewise polytrope, whose powers carry a little more rounding). For either, a recovery still above that after
100 iterations is accepted when its last correction is below 10⁻¹⁰: at Lorentz factors around 4 the rounding of
the residual can keep it just above the stricter test (see the blast waves under [Higher-order numerics](fluids.md#higher-order-numerics)).

## Tabulated nuclear equations of state

Hot, neutron-rich matter after a merger needs more than a cold curve with a thermal part: the pressure and the
energy depend on the density ρ, the temperature T and the electron fraction Y_e, the number of electrons (and so of
protons) per baryon. Nuclear physics provides them as tables. The software reads the tables of
[stellarcollapse.org](https://stellarcollapse.org/equationofstate.html) (O'Connor & Ott 2010, Class. Quantum Grav.
27, 114103): HDF5 files with log₁₀ ρ (g/cm³), log₁₀ T (MeV) and Y_e on uniform axes, and on the grid of all three
log₁₀ p, log₁₀(ε + energy_shift), ∂p/∂ρ|_ε, ∂p/∂ε|_ρ and the chemical potentials μ_e, μ_p, μ_n (the layout and units
as GRHayL's reader, the code family of the frontier reproduction). The frontier reproduction (of Wen et al. 2026,
arXiv:2605.30548) uses the APR equation of state as a table made with SROEOS (Schneider et al. 2017, 2019), extended
to low densities with the Timmes EOS; any table in this layout can be used.

```toml
[initial_data]
kind = "tov"             # or "stars"; no k with a table
rho_c = 1.3e-3

[fluid.atmosphere]
rho_atm = 1e-10          # must lie inside the table (roemer check says so)

[fluid.eos]
kind = "tabulated"
table = "LS220_234r_136t_50y_analmu_20091212_SVNr26.h5"   # relative to the run file's folder
cold_temperature_mev = 0.01  # the stars are the table's cold slice in β-equilibrium (default 0.01, as Wen et al.)
atm_temperature_mev = 0.01   # the atmosphere's temperature (default 0.01)
# atm_ye = 0.4           # the atmosphere's Y_e (default: β-equilibrium of the cold slice at its density)
```

Where the table holds no Y_e in β-equilibrium at a density of the cold slice, the slice takes the Y_e nearest to it; the log and
`roemer check` then say for which densities.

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
- *Initial data*: a TOV star of the table's cold slice: at the temperature `cold_temperature_mev` and at every density
  node the Y_e where μ_ν = μ_e + μ_p − μ_n vanishes (the first sign change along Y_e, solved linearly, as GRHayL's
  routine; stellarcollapse.org advises μ_e + μ_p − μ_n over the `munu` column), linear in ln ρ between the nodes.
  Wen et al. start from such a slice at T = 0.01 MeV.
- *Where it runs*: on the cell-centred fluid ([stars on refined grids](neutron-star-collapse.md#stars-on-refined-grids)), also with one
  level, on the processor and the GPU, computationally equivalent. FUKA binaries start from a table too ([FUKA](fuka.md)). Not yet: LORENE data or the XCTS star with a
  table, Y_e and T in the `fields` output.

A damaged table is refused when it is read: a value that is not a number or is infinite, data sets with their axes in another order than (Y_e, T, ρ), or a speed of sound that is imaginary or above
that of light at more than half of the points. Published tables have such points in places (LS220 at 4.2 % of them, SFHo at 1.0 %), so fewer are accepted without a message.

Tables are large (LS220: 242 MB) and are not part of the repository; download one from stellarcollapse.org. For
example LS220 (`https://stellarcollapse.org/EOS/LS220_234r_136t_50y_analmu_20091212_SVNr26.h5.bz2`, 169 MB
compressed, SHA-256 of the `.h5` d8c4d4f1315942a663e96fc6452f66d90fc87f283e0ed552c8141d1ddba34c19), the tables'
licence is CC BY-NC-SA 3.0. SFHo, the table of the hot stars below, is `https://stellarcollapse.org/~evanoc/Hempel_SFHoEOS_rho222_temp180_ye60_version_1.1_20120817.h5.bz2`
(321 MB compressed, SHA-256 of the `.h5` 82a4acd670189917800567f6b75bb2a3605f6ae7f9068215a1eec0acf924cb3d).

The tables are checked on synthetic tables with exact answers, on LS220 and on SFHo's hot stars against Cheong & Rosswog
2026 (in a clone of the repository, `NR_EOS_TABLE=LS220.h5 cargo test --release -p roemer-core --lib real_table -- --ignored`, and `NR_EOS_TABLE=SFHo.h5 cargo test --release -p roemer-core --lib sfho_hot_stars -- --ignored`, each with the table's own path;
the website has [the results](https://numericalsolution.com/verification/neutron-stars.html)).

**Hot stars** (`eos::isentrope`, `Tov::solve_isentrope`; from Rust only) are built at a constant specific entropy s and a uniform Y_e rather than at a constant temperature: the
centre fixes s = s(ρ_c, T_c, Y_e), from the table's `entropy` (k_B per baryon), and T falls with ρ along it. A hot star has no zero-pressure surface inside a table, so its surface is a choice: the density where T reaches the table's lowest temperature,
or a higher one. The rest masses hardly depend on it, the radii do ([the measured stars](https://github.com/ncnielsen/roemer/blob/main/benchmarks/results/fluid/README.md#hot-stars-at-constant-entropy)).

## Atmosphere

*On the processor and the GPU, on one level and on refined grids.*

A finite-volume code can't hold true vacuum: the density and pressure would be zero, and the primitive variables
can't be recovered from zero conserved ones. So outside the stars there's an artificial atmosphere, a floor density
`rho_atm` with the fluid at rest. A cell whose D falls to within a factor 100 of the floor is reset to that
atmosphere, and the recovery of the primitive variables has two fallbacks for the low-density cells where Newton's
method finds no pressure: below 10⁴ `rho_atm` such a cell becomes atmosphere or, by default, keeps its D with the rest
of its state corrected (`failed_recovery` below); below 10⁶ `rho_atm` it keeps its D and
S and takes a cold pressure instead (the "cold recovery"). The reset and the cold recovery are the treatment of BAM
(Thierfelder, Bernuzzi & Brügmann 2011, arXiv:1104.4751, sec. IV.C, with their threshold of 100).

**Why the floor matters on a large grid.** The atmosphere carries rest mass. At `rho_atm = 1e-10` the coarse
binary-neutron-star benchmark, with its outer boundary at about 1050 M☉ (1560 km), holds 0.95 M☉ of atmosphere,
almost a third of the stars' 3.25, nearly all of it far from the stars, and the fluid observer's rest mass includes
it. The merger codes use far lower floors: GR-Athena++ takes ρ_atm between 10⁻¹³ and 10⁻¹⁸ of the initial maximum
density (Cook et al. 2023, arXiv:2311.04989, sec. 3.5; Daszuta & Cook 2024, arXiv:2406.05126, sec. 1.3); AthenaK ran
this very binary at ρ_atm = 1.28 × 10⁻²¹, about 10⁻¹⁸ of it (Fields, Zhu et al. 2024, arXiv:2409.10384, sec. 6).

<a id="lower-floor"></a>**A lower floor needs fallbacks of its own.** At a cold star's surface the truncation error can leave a cell with an energy τ smaller than its motion alone
needs, τ < D(W − 1), so that no pressure fits. Such cells have the star's densities, D from 10⁻⁹ up to 10⁻⁵, not the floor's. By default the
fallbacks are tied to the floor, at 10⁴ and 10⁶ `rho_atm`: a lower floor shrinks them below those densities, and the first such cell stops the run. So
**with `rho_atm` below 1e-10, set `reset_below = 1e-6` and `cold_below = 1e-4` too**, with the higher-order numerics as well: they make far fewer such cells, but not none.

**Which floor to choose.** On a large grid a flat floor of 10⁻¹⁶, with these two fallbacks and `pressure_floor = 1e-22`, is the simple choice; the atmosphere then holds about a millionth of a solar mass. The `profile` below is for a
higher floor near the stars and a negligible one far out. The stars themselves evolve the same way with either ([measured with several floors](https://github.com/ncnielsen/roemer/blob/main/verification/neutron-star-merger/results/atmosphere_and_resets.md)).

**The options.** Under `[fluid.atmosphere]`, with the floor itself, `rho_atm`:

```toml
[fluid.atmosphere]
rho_atm = 1e-10              # the floor density (required)
threshold = 100              # D at or below this × rho_atm(x): reset to the atmosphere at rest (default 100)
reset_below = 1e-6           # a failed recovery with D below this density becomes atmosphere (default 1e4 rho_atm)
cold_below = 1e-4            # ... below this one takes the cold recovery (default 1e6 rho_atm)
pressure_floor = 1e-22       # the recovery's lowest pressure (default 1e-16)
profile = { r0 = 60.0, power = 3 }   # rho_atm(r) = rho_atm (r0/r)^power beyond r0 (default: none)
failed_recovery = "keep_density"     # below reset_below: "keep_density" (default) or "atmosphere"
```

- `reset_below` and `cold_below` give the fallbacks as densities of their own, so they stay where the star's
  surface needs them whatever the floor. The values above are the defaults of a run at `rho_atm = 1e-10`.
- `pressure_floor` is the lowest pressure the recovery's Newton iteration may reach. Its default, 10⁻¹⁶, is the
  atmosphere's own pressure at `rho_atm = 1e-10` for Γ = 2 (the Γ-law atmosphere is cold, ε = 10⁻⁶), so below that
  floor a cell near the atmosphere couldn't be recovered at all and was simply reset. Set it to the atmosphere's
  pressure, (Γ − 1) × 10⁻⁶ × `rho_atm`, and those cells evolve.
- `profile` lowers the floor with the distance r from the origin (on one level, from the grid's centre):
  `rho_atm` within `r0`, `rho_atm` (r0/r)^power beyond, as the Einstein Toolkit's GRHydro does with
  `atmo_falloff_radius` and `atmo_falloff_power`. A power above 3 keeps the atmosphere's mass finite however large
  the grid; with a power of 3 it grows only with the logarithm of the grid's size.
- `rho_floor` bounds the profile below: beyond `r0` the floor is max(`rho_atm` (r0/r)^power,
  `rho_floor`). With a tabulated equation of state `rho_floor = "table"` takes the table's lowest density, as Wen et
  al. 2026 (arXiv:2605.30548, eq. 4) write ρ_atm = max(ρ* (r*/r)⁶, min ρ_EOS). With a table, a profile that falls
  below the table's lowest density inside level 1 (at its farthest corner) and has no `rho_floor` is refused: the
  equation of state would be evaluated off its edge there. Default: no bound.
- `temperature_power` (a table only) lowers the atmosphere's temperature with the profile:
  T_atm (r0/r)^temperature_power beyond `r0`, never below the table's lowest temperature (Wen et al. 2026, eq. 6,
  with 0.4). `[fluid.eos] atm_temperature_mev` is T_atm within `r0`. The atmosphere's pressure, the cold recovery and
  the keep-density correction all take the local temperature. Why: at fixed T a table's trapped photons give
  ε_rad = 4σT⁴/(cρ), which grows without bound as the floor falls. Default: T_atm everywhere.

```toml
[fluid.atmosphere]                     # the paper's atmosphere (Wen et al. 2026, eqs. 4 and 6)
rho_atm = 9.99e-14                     # rho* = 6.17e4 g/cm³
profile = { r0 = 50.11, power = 6.0 }  # r* = 74 km
rho_floor = "table"
temperature_power = 0.4                # with [fluid.eos] atm_temperature_mev = 0.01 (T* in MeV)
```

  Both are the same operations on the processor and the GPU (`fl_atm_rho`, `fl_atm_lt`), computationally equivalent.
- `threshold` is the factor of the reset. GR-Athena++ uses 1, BAM 100.
- `failed_recovery` (default `"keep_density"`) says what a failed recovery below
  `reset_below` gives. `"atmosphere"` resets the cell to the atmosphere at
  rest and so deletes its rest mass. `"keep_density"` keeps D and corrects the rest of the state, as RePrimAnd does for what its authors call "typical harmless" violations (a star's
  surface moving through vacuum; Kastaun, Kalinani & Ciolfi 2021, PRD 103, 023018, sec. III.A). The specific internal
  energy goes to its minimum (the cold recovery's pressure at ρ = D/W), and the velocity comes from S and D alone,
  u = Wv = |S|/(D h), with W at most 10. τ, the quantity that was too small, is not used. At the end of the step S
  and τ are recomputed from these primitives and D is left exactly as it was. The cell's energy rises to what its
  motion needs, and its rest mass stays on the grid. GR-Athena++'s PrimitiveSolver also raises τ to its cold floor
  and leaves the other variables untouched (Cook et al. 2023, app. A). The other way to keep D: set `reset_below`
  below the floor's threshold (100 `rho_atm`), and every such failure takes the cold recovery, which keeps D, S and
  τ and changes only the primitives. [The two ways are compared](https://github.com/ncnielsen/roemer/blob/main/verification/neutron-star-merger/results/atmosphere_and_resets.md#keeping-the-rest-mass-of-failed-surface-recoveries) in the record of the merger.

  `"keep_density"` is the default because it keeps far more of the rest mass: in a neutron-star binary the loss to the merger is
  [275 times smaller](https://github.com/ncnielsen/roemer/blob/main/verification/neutron-star-merger/results/README.md) with it. With a magnetic field (`[fluid.magnetic]`) the default is
  `"atmosphere"` and `"keep_density"` is refused: the magnetised recovery has no such correction yet.

  With a tabulated equation of state the correction is the same at the cell's own Y_e: ε and p of the
  table at ρ = D/W, the atmosphere's temperature (`[fluid.eos] atm_temperature_mev`, default 0.01 MeV, clamped into the
  table; the same temperature the cold recovery and the atmosphere take) and Y_e = (D Y_e)/D. D Y_e is kept with D, so the cell
  keeps its lepton number, and its temperature becomes the atmosphere's. The table's recovery (Palenzuela et al.,
  with ε held inside the table) rarely fails, though: a surface cell with too little energy is usually recovered at
  the table's lowest temperature instead, and one whose |S| was capped recovers with W of order 10⁵ and meets the
  floor. So with a table this option seldom acts.

The GPU applies the same rules in the same order (test GF15).

## Interventions

Every rule that changes the fluid, those of the [atmosphere](#atmosphere) and those of a [collapse](neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole), is counted, with the rest mass it adds or removes, so
that a run can say where its rest mass went.

The rest mass M = Σ D h³ over the composite grid (every box's cells that no finer box covers) changes only where
something replaces the conserved variables. Each such thing is a term of its budget:

ΔM = −outflow + Σ interventions + regrid (+ a remainder at round-off).

| Term | Column | What acts | Rest mass |
|---|---|---|---|
| covered-cell reset | `covered` | a failed recovery under a finer box ([collapse](neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole)) | none on the composite grid (the restriction replaces the cell) |
| strong-field reset | `strong_field` | a failed recovery where √γ > 30 or within 1.2 horizon radii | the cell's D replaced by the atmosphere's |
| excision | `excised` | inside the horizon where α < `excision_lapse`, or a failed recovery there | the matter falling in |
| τ too low | `tau_nonpositive` | a cell above the floor's threshold with τ at or below the lowest value the equation of state allows, taken as atmosphere at any density. That value is 0, and −s D with a nuclear table, s being its energy shift: bound matter has a negative specific energy, and cold matter at rest a negative τ | the cell's D |
| failure below `reset_below` | `reset_below` | a failed recovery with D below `reset_below` | the cell's D; none with `failed_recovery = "keep_density"` (D kept, S and τ recomputed) |
| cold recovery | `cold` | a failed recovery with D below `cold_below`: D and S kept, a cold pressure | none (the pressure changes) |
| cold recovery, α < 0.2 | `cold_collapsed` | the same at any density where the lapse is below 0.2 | none |
| momentum cap | `momentum_cap` | \|S\| ≥ τ + D capped just below; counted apart from what follows it (mostly a failed recovery, since a capped state needs W of order 10⁵, so the cell counts under that path too) | none (its D change is the following path's) |
| atmosphere floor | `floor` | D at or below the threshold (100 ρ_atm), or a recovered ρ below ρ_atm: density set to ρ_atm(x), velocity zeroed | the difference |
| outflow | `outflow` | matter crossing the faces of level 1's active region, positive outwards | minus it |
| regrid | `regrid` | boxes moved, merged or rebuilt (M after minus M before) | as measured |

How they are counted. The end-of-step recovery of every cell decides what the cell holds next; a reset (the rows
that give the atmosphere) counts where it changed the cell, the cold recovery and the cap count whenever they act.
Each counts only cells of the composite grid, except the covered-cell resets, whose cells are by definition under a
finer box. The recoveries at the Runge–Kutta stages are not counted (the attributes `covered_resets` and
`strong_field_resets` count those). Face fluxes set to zero ([collapse](neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole)) are counted at every stage in
`zero_fluxes`; both cells see the same zero, so they change no rest mass, and the log names the first one's position.

<a id="rest-mass-at-the-floor"></a>**A star loses rest mass where thin matter is reset to the atmosphere.** Each step carries a little matter from the star's surface into the cells outside. Where D is still at or below `threshold` × `rho_atm` at the end
of the step, the cell becomes atmosphere and that matter is gone. What counts is this product, not the density of the atmosphere alone. The loss of a star at rest at spacing 0.5, by t = 100:

| Settings | `threshold` × `rho_atm` | Rest mass lost |
|---|---|---|
| MC, `rho_atm = 1e-10`, `threshold = 100` | 10⁻⁸ | 0.01 % |
| WENO-Z | 10⁻⁸ | 0.1 % |
| `rho_atm = 1e-8` | 10⁻⁶ | 1.5 to 2.6 % on one level, 6.4 % on two |

A finer grid did not help: at spacing 0.375 the losses with `rho_atm = 1e-10` were nearly the same. A smaller `threshold` or `rho_atm` avoided the loss in these tests. With WENO-Z the loss goes on in a longer run: 1.1 % in 4.9 ms at spacing 0.375 on one box without refinement, and 0.00001 % with [`rho_atm = 1e-13` and `threshold = 1.0`](known-limitations.md#star-drift). It is not tried on a star that collapses, expands or merges.
An unstable star that throws off matter lost 7.7 % by t = 900 with the settings of the first row at spacing 0.2, and 7.9 % at 0.25, all of it in the term `floor` and nothing through the outer boundary.

`roemer check` warns of a uniform atmosphere whose `threshold` × `rho_atm` is at least 7.8 × 10⁻⁴ of the star's central density, as in the last row, and of WENO-Z with the product at 7.8 × 10⁻⁶ of it or more when one star at rest is run for 4.4 ms or longer (for a central density of 1.28 × 10⁻³). **Of other losses no warning is given.** The column `rest_mass` of the series `fluid` shows the loss: compare its start and its end. On refined grids the series `fluid_interventions` and the summary at the end of the run also show it, as `floor`.

**The fall-back of the prolongation in the log.** Where the `"mc"` prolongation leaves a child cell without primitives, its
parent's children take a lower order ([Stars on refined grids](neutron-star-collapse.md#stars-on-refined-grids)). That moves no rest mass between the budget's terms, so it has
no column; the log counts it. Every tenth coarse step, when there is something to tell since the line before, and at the end for the whole run:

```text
star: t = 0.700: since t = 0.000: 60992 ghost cells fell back to a lower order (32960 to the minmod slopes, 28032 to the parent's value)
star: t = 1.120: since t = 0.700: 56448 ghost cells fell back to a lower order (47232 to the minmod slopes, 9216 to the parent's value)
star: fall-back to t = 1.120: 117440 ghost cells fell back to a lower order (80192 to the minmod slopes, 37248 to the parent's value)
```

A ghost cell counts each time it is filled, several times per step (a cell that a moving box gains counts once), so the numbers are
much larger than the number of cells concerned. The reset recoveries are the paths `covered`, `strong_field`, `tau_nonpositive` and `reset_below` of the table above. A resumed
run goes on counting where its checkpoint stood. Not counted: ghost cells while a run is on several cards and
resets in a run with a magnetic field (the log says both), and faces where
the positivity limiter takes the first-order flux. A step that fails is not in the counts.

The restriction and the refluxing move rest mass between levels and keep it on the composite grid, so they have no
column: if they did not, the remainder would show it. On a small refined star with every path forced (the test
`the_rest_mass_budget_closes`, coupled to Z4c and in Cowling, a box moved) the remainder is about 10⁻¹⁴ of the rest
mass per coarse step. The GPU counts the same cells and sums the same values in the same order, so its budget equals
the processor's: computationally equivalent (GPU test GF22). The counters only observe: a run's state is computationally equivalent to
without them.

Where to find them: the series `fluid_interventions` (one row at each output of the first `fluid` observer, the
interval since the row before; see [Output reference](outputs.md)), a line in the log the first time each path acts
("first cold recovery where the lapse is below 0.2 …"), and at the end of the run a summary in the log and in the
output's attribute `fluid_interventions`. Checkpoints keep the counters (section
`fluid.budget`), so a resumed run writes the rows of one run straight through.
