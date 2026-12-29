# Neutrinos: leakage and M1 transport

Hot, dense matter after a merger cools by emitting neutrinos, and the electron neutrinos and antineutrinos change
its electron fraction Y_e as they go. Both matter for what a merger ejects: how much, how fast, and which elements
it makes. The software has a **leakage scheme**: the energy and the lepton number that neutrinos carry away, as
sources in the fluid's equations, and a **two-moment (M1) transport**, which evolves the neutrinos themselves
(their energy, momentum and number density) and lets them be absorbed again elsewhere; it takes its opacities and
emission rates from the leakage's layer. The M1 part is described [below](#the-m1-transport).

Leakage and M1 need a tabulated equation of state ([Tabulated nuclear equations of state](fluids.md#tabulated-nuclear-equations-of-state)),
with stars of `kind = "tov"` or `"stars"` built from the table, or binaries imported from FUKA (`kind = "fuka"`,
[FUKA](fuka.md)) whose evolution EOS is the table (the cells start, as the TOV stars' do, in the
table's cold β-equilibrium at its `cold_temperature_mev`, which must be FUKA's T_beta; the radiation as `initial`
says). Leakage needs it because
the rates depend on the chemical potentials μ_e, μ_p, μ_n and the free nucleons' mass fractions X_n, X_p, which
the software reads from the same stellarcollapse.org table (the `mu_e`, `mu_p`, `mu_n`, `Xn`, `Xp` datasets) and
interpolates as it interpolates the pressure.

```toml
[neutrinos]
scheme = "leakage"

[[observe]]
kind = "neutrinos"
every = 1.0
```

The other keys and the observer's columns are in the [run-file reference](run-files.md).

## Which scheme, and why

The frontier reproduction (of Wen et al. 2026, arXiv:2605.30548) evolves neutrinos with THC_M1 next to IllinoisGRMHD.
THC's weak rates cite Galeazzi et al. 2013 (Phys. Rev. D 88, 064009) and Radice et al. 2016 (MNRAS 460, 3255);
both follow "very closely" the leakage of Ruffert, Janka & Schäfer 1996 (A&A 311, 532, appendices A and B).
IllinoisGRMHD's own leakage, NRPyLeakage in GRHayL (Werneck et al. 2023, Phys. Rev. D 107, 044037, sec. II.B),
implements the same rates, adds nucleon–nucleon bremsstrahlung (Burrows, Reddy & Thompson 2006) and computes
optical depths by the local "path of least resistance" of Neilsen et al. 2014 (Phys. Rev. D 89, 104029), which
Radice et al. 2016 also name for THC. That is the scheme here, equation for equation:

- **Species**: ν_e, ν̄_e, and ν_x standing for each of ν_μ, ν̄_μ, ν_τ, ν̄_τ (the matter loses four times ν_x's
  energy).
- **Emission**: β-processes (electron capture on protons, positron capture on neutrons), e⁺e⁻ pair annihilation,
  transverse plasmon decay (Ruffert et al. B1–B17), and bremsstrahlung, each with its Pauli blocking factors. By default the beta processes count the degeneracy of one nucleon only ([known limitations](validation.md#neutrino-blocking)); `nucleon_blocking = "both"` counts [both](#both-nucleons-in-degenerate-matter).
  The neutrinos' degeneracy goes from β-equilibrium in opaque matter to zero in transparent matter as
  1 − e^{−τ} (Ruffert et al. A3–A5).
- **Opacities**: scattering on free nucleons and absorption of ν_e on neutrons and ν̄_e on protons, averaged over
  the neutrino spectrum for the number (κ₀) and the energy (κ₁) (A6–A19).
- **Effective rates**: each free rate is damped by the time neutrinos need to diffuse out,
  R_eff = R/(1 + t_diff/t_loss), t_diff = D τ²/(c κ) with D = 6 (`diffusion_factor`). This is not Ruffert et al.'s
  diffusion time, which is 3 (Δs/c) τ with Δs the length of the way out (A21): τ/κ stands for that length, as in Rosswog &
  Liebendörfer 2003, and O'Connor & Ott 2010 doubled the 3 for more reasonable luminosities. In the layer of a hot star that
  shines, τ/κ is about a fifth of the length to the surface.
- **Optical depths**: each cell takes the least, over its six face neighbours, of the neighbour's depth plus the
  proper distance times the mean opacity of the two cells. The sweeps are repeated over all levels at the start
  until the depths stop changing; during the run each box sweeps once per step (Neilsen et al.: "no explicit
  iteration" was needed), its ghost cells taking the parent's depths and the parent the mean of its children.
  Only face neighbours: off the axes a path of least resistance on a cubic grid is a city-block path, so depths
  there can come out up to √3 too large (a test measures it).
- **The spacing decides the luminosity.** The neutrinos of a hot neutron star leave a layer about 0.15 M_sun (0.2 km) thick. The
  luminosities of a 1.5 M_sun star at 10 MeV come out at 13 to 20 % of their limit with cells of 0.6 M_sun, 59 to 64 % with
  0.15 and 79 to 87 % with 0.075 (measured: `verification/neutrino-leakage-convergence/`). Do not read a leakage luminosity
  from one spacing. `roemer check` warns of a finest spacing of 0.15 M_sun or more.
- **A leakage is an estimate, also on a fine grid.** Beside a transport calculation on eight stars, at zero spacing, the luminosities are
  typically off by a factor of 3 to 5, mostly too bright in ν_e and ν̄_e, and by more where only the outer layers are hot. With Ruffert et
  al.'s diffusion time the factor is 2 to 3, but on cells of 0.075 to 0.3 M_sun neither formula is clearly the better one
  (measured: `verification/neutrino-leakage-formula/`). Use [M1](#the-m1-transport) where the luminosities matter.

The equations with their numbers, the constants and the choices where the paper leaves one are written out at the
top of the source, `solver/src/hydro/neutrinos.rs`.

## Both nucleons in degenerate matter

In dense matter protons and neutrons are degenerate, and a reaction that turns one into the other finds many of the final states
taken. Ruffert et al. slow the beta processes for both nucleons (A13 and A14):

Y_np = (2Y_e − 1)/(e^{η_p − η_n} − 1) for the absorption of ν_e and the emission of ν̄_e,   Y_pn = e^{η_p − η_n} Y_np for the absorption of ν̄_e and the emission of ν_e.

```toml
[neutrinos]
scheme = "leakage"           # or "m1"
nucleon_blocking = "both"    # default "one"
```

- **`"one"`** uses A13 for Y_e < ½ and A14 for Y_e > ½, with the degeneracies of the table, and leaves the other factor at the free fraction (Y_e or 1 − Y_e). In dense matter with Y_e < ½
  the emission of ν_e and the absorption of ν̄_e are then too large, and what the table's degeneracies slow is too small by some per cent.
- **`"both"`** uses both at every Y_e. The degeneracies are those of an ideal gas with the nucleons' densities, after Ardevol-Pulpillo et al. 2019 (ILEAS, arXiv:1808.00006, B4 to B6): those of a table hold
  the nucleons' interaction, and with them the factors can become negative or larger than the free fractions. In dilute matter both factors tend to the free fractions. Those of `"one"` do so only as far as the table's nucleons are an ideal gas there: with SFHo at 10¹⁰ g/cm³ and 2 MeV its Y_np is 6 % smaller.
  Both nucleons have one mass, the mean of the two; the formulas hold for equal masses only.

The key acts on the leakage and on M1, which takes its opacities from the same rates. The degeneracies of the neutrinos and the factors of scattering are the same with both choices. Without `"beta"` among the
`processes` the key is refused. `"both"` has been tested against the formulas and in small runs, not in a merger. The numbers: `verification/neutrino-blocking` in the repository.

## How it couples to the fluid and the spacetime

The leakage is applied **operator split**, as in THC (Radice et al. 2016, appendix B): each box, at the start of
each of its steps (a refined box twice per parent step), sweeps its optical depths and changes τ, S_i and D Y_e of
its cells above the atmosphere by the sources over its step. In the densitized Valencia variables:

∂_t(√γ τ) = α√γ W Q,   ∂_t(√γ S_j) = α√γ W v_j Q,   ∂_t(√γ D Y_e) = α√γ R,

with Q the energy and R the lepton number (as rest mass) the matter gains per volume and time in its own frame
(negative: neutrinos leave). The energy and Y_e are advanced semi-implicitly where they fall (u ← u/(1 − f Δt/u),
which keeps them positive), the momentum explicitly. Refluxing is untouched (sources are not fluxes). The neutrinos
that leak are not part of the stress-energy: they stream away freely (Galeazzi et al. sec. II.B), so the spacetime
sees what the fluid keeps, at every Runge–Kutta stage.

## What it gives you

The `neutrinos` observer writes, per species, the energy L (erg/s) and the number N (1/s) the matter emits per
coordinate time, summed over the composite grid, and the mean energy L/N (MeV); ν_x for the four heavy species
together. L is the energy lost as Eulerian observers measure it, so ∫ L dt is exactly what τ loses (a budget
test checks it); the redshift to infinity is not applied.

## Checks

The leakage is checked against NRPyLeakage's tests, Ruffert et al.'s rates written out independently, and on
LS220 (`NR_EOS_TABLE=… cargo test --release -p roemer-core leakage_with_a_real_table -- --ignored`); with every
process off a run is computationally equivalent (identical to the last bit) to the run without neutrinos. Results:
[Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html).


## Not yet (leakage)

Neutrino absorption and heating (leakage only removes; the M1 transport below does both), the redshift of the
luminosities to infinity, muons. The heavy nuclei's coherent scattering (Galeazzi et al.'s addition) is not
included, as in NRPyLeakage.

## The M1 transport

```toml
[neutrinos]
scheme = "m1"
initial = "equilibrium"   # or "zero" (the default)

[[observe]]
kind = "neutrinos"
every = 1.0
radii = [50.0, 100.0]     # luminosities through these spheres
```

The frontier reproduction (of Wen et al. 2026) evolves its neutrinos with THC_M1 (Radice, Bernuzzi, Perego & Haas
2022, MNRAS 512, 1499, arXiv:2111.14858; "R22" below). The software implements that scheme; the equations, with
R22's numbers, are written out at the top of `solver/src/hydro/m1.rs`.

- **What is evolved.** For each of ν_e, ν̄_e and ν_x (the four heavy-lepton species together) the energy-integrated
  moments in the lab frame, densitized: √γ E, √γ F_i and √γ N with N = nΓ the number density (R22 eqs. 4, 15–18).
- **Closure.** The Minerbo closure (R22 sec. 2.3): P^ij interpolates between the thin limit E F^iF^j/F² and the
  thick limit (isotropic in the fluid frame, eqs. 7–9) with the Eddington factor χ(ξ) = 1/3 + ξ²(6 − 2ξ + 6ξ²)/15,
  where ξ is the flux factor in the fluid frame (|H|/J, eq. 13), so trapped radiation in moving matter is
  recognised as trapped. ξ is found from ξ_c(ξ) = ξ by a bracketed root finder (R22: Brent's method; here the
  Illinois method, which takes the same steps on the GPU). `closure = "eddington"` sets χ = 1/3 everywhere.
- **Interaction with matter** (R22 sec. 3.2). Emissivity η, absorption κ_a and scattering κ_s from the leakage's
  rates with the neutrinos in equilibrium: κ_a and κ_s energy-averaged for E and F, the number-averaged κ_a for N;
  ν_e and ν̄_e emit by Kirchhoff's law η = κ_a B (B the Fermi–Dirac equilibrium energy density at the matter's T
  and the equilibrium degeneracy; for N the number density), ν_x emit at the leakage's free rates (pairs, plasmons,
  bremsstrahlung) with κ_a = η/B. The opacities are corrected by (ε/ε_eq)², ε the radiation's mean energy in the
  fluid frame (Foucart et al. 2016, as R22; `opacity_correction`, capped at `correction_max`).
- **Time stepping** (R22 eq. 23). Two substeps, transport and metric terms explicit, the collisional sources
  implicit in each cell: for each species a 4 × 4 nonlinear system for (E, F_i), solved by Newton's method with
  R22's Jacobian (eqs. 33–48) from R22's initial guess; where it does not converge, with χ = 1/3 (as R22). N follows
  from the updated (E, F_i). The fluid is frozen during the radiation's step and then takes exactly what the
  radiation's sources gave (τ, S_i and D Y_e), so energy, momentum and lepton number are conserved to round-off;
  where that would make τ negative, the changes of E and F are scaled down, and where Y_e would leave the table,
  those of the ν_e and ν̄_e number densities (R22 limit "the changes in the radiation quantities" that would do
  so). The two limits are kept apart on purpose: a cell at the table's edge of Y_e (LS220's lowest, 0.035, is where
  the cold star's outer layers sit) still thermalizes its radiation and damps its flux.
- **Transport** (R22 sec. 3.1). Per variable a centred flux blended with the Lax–Friedrichs flux by a minmod
  limiter, the blend switched off at high optical depth (A = min(1, 1/(Δx κ))): at κΔx ≫ 1 the scheme becomes the
  centred one, which gives the right diffusion without resolving the mean free path (asymptotic preserving).
- **Coupling.** Operator split at the start of each box step, as the leakage. The radiation's stress-energy (E,
  F_i, P_ij) is added to the matter's in Einstein's equations. On refined grids the radiation is prolonged to the
  ghost cells (limited, with N, E ≥ 0 and |F| ≤ E), restricted by averages and refluxed (Berger–Colella), as the
  fluid; at the outer boundary it leaves freely.

**Output.** The `neutrinos` observer gives, per radius r of `radii` (default 0.8 of the coarsest half-width) and
species, the luminosity through the coordinate sphere `r<r>_L_nue` … (erg/s), the number rate `r<r>_N_nue` … (1/s)
and the mean energy L/N (MeV), sampled on a Gauss–Legendre grid (`n_theta`, 16) from the finest box at each node;
the last two columns, `m1_fallbacks` and `m1_failures`, count the run's implicit solves so far that fell back to
χ = 1/3 and that failed with χ = 1/3 too (the fluid-frame estimate taken); both also end up in the output's
attributes of the same names.
The `fields` observer writes `nu_E` and `nu_flux_factor`. Checkpoints carry the radiation as named sections
(`m1.rad`, `m1.chi`, `m1.boundary`, `m1.counters`; [the registry](extensions.md#a-built-in-table-with-state-neutrinos)).

**Memory.** The radiation and χ are 18 values per cell. The states of a step, the flux registers and the work arrays need several times as much. `roemer check` counts all of it; what it comes to
on a card is in [How much memory a run needs](gpu.md#how-much-memory-a-run-needs).

### How it is checked

The M1 transport is checked on the tests of Radice et al. 2022 (sec. 4), the homogeneous sphere of Smit et al. 1997,
conservation and refluxing on refined grids, and on LS220 (`NR_EOS_TABLE=… cargo test --release -p roemer-core
m1_hot_star_with_a_real_table -- --ignored`). The website has [the results](https://numericalsolution.com/verification/neutron-stars.html).


**M1 against the leakage.** The two give luminosities that agree in order of magnitude, not more: the leakage's
emission is the matter's, damped by an estimated diffusion time along city-block paths, while M1 measures what
actually crosses a sphere after transport, absorption and re-emission. Where matter sits at a table's lowest Y_e, the
ν_e and ν̄_e number exchange is held while their energy exchange goes on, so the radiation's number and mean energy
there are not physical; use a table that reaches lower Y_e.

### Where it differs from THC_M1, and what is not there yet

- R22's second blackbody is implemented (`weak_equilibrium = true` by default): where a
  species' equilibration time [κ_a(κ_a + κ_s)]^{−1/2} is below half the step, its equilibrium densities are taken
  at the temperature and Y_e that matter and trapped neutrinos reach together in weak equilibrium, with the cell's
  lepton number and energy conserved (R22 eqs. 90–91, solved by Newton's method in ln T and Y_e on the table);
  above one step at the matter's own, linearly in between. Where the solve does not converge, the matter's own.
- Where the implicit solve fails with χ = 1/3 too, the species takes R22's fluid-frame estimate (their initial
  guess, exact only to leading order in v) and the event is counted apart (`FluidTree::m1_failures`) from the
  harmless fall-back to χ = 1/3 (`m1_fallbacks`).
- R22 treat the sources explicitly in optically thin cells to save time; here they are implicit everywhere.
- The opacity correction is capped (our guard; R22 state none).
- The non-linear solve is Newton's method with R22's Jacobian rather than the GSL's Powell hybrid method.
- The heavy-lepton species are one evolved species for all four.
- Where the matter's Y_e would leave the table, only the ν_e and ν̄_e number changes are limited (see Time
  stepping). We first scaled all of a cell's changes by one factor: at the table's edge of Y_e that switched the
  cell's opacities off, the radiation streamed freely through matter of κΔx ~ 10² (|F| = E at 10¹⁴ g/cm³), and in
  the LS220 hot star on two levels this grew at the stellar surface, just outside the refined box, until the
  primitive recovery failed near t = 50. It was not a refinement effect (the same free streaming was present on one
  level, which only survived longer); with the limits apart both runs reach t = 60.
- Luminosities are not redshifted to infinity; the flux through a sphere is taken from the cell containing each
  quadrature node (no interpolation). With the default of 16 rings this is good to about 0.4 % on a smooth flux and to
  about 2 % on one with short waves of 10 %; with `n_theta = 48` to about 0.1 %.

