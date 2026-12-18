# Neutrinos: leakage and M1 transport

*New in 0.10 (in development).*

Hot, dense matter after a merger cools by emitting neutrinos, and the electron neutrinos and antineutrinos change
its electron fraction Y_e as they go. Both matter for what a merger ejects: how much, how fast, and which elements
it makes. The software has a **leakage scheme**: the energy and the lepton number that neutrinos carry away, as
sources in the fluid's equations, and a **two-moment (M1) transport**, which evolves the neutrinos themselves
(their energy, momentum and number density) and lets them be absorbed again elsewhere; it takes its opacities and
emission rates from the leakage's layer. The M1 part is described [below](#the-m1-transport).

Leakage and M1 need a tabulated equation of state ([Tabulated nuclear equations of state](fluids.md#tabulated-nuclear-equations-of-state)),
with stars of `kind = "tov"` or `"stars"` built from the table, or binaries imported from FUKA (`kind = "fuka"`,
[FUKA](fuka.md)) whose evolution EOS is the table (*since 0.10*: the cells start, as the TOV stars' do, in the
table's cold β-equilibrium at its `cold_temperature`, which must be FUKA's T_beta; the radiation as `initial`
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

The other keys and the observer's columns are in the [run-file reference](run-files.md#format-2).

## Which scheme, and why

The 0.10 frontier study (Wen et al. 2026, arXiv:2605.30548) evolves neutrinos with THC_M1 next to IllinoisGRMHD.
THC's weak rates cite Galeazzi et al. 2013 (Phys. Rev. D 88, 064009) and Radice et al. 2016 (MNRAS 460, 3255);
both follow "very closely" the leakage of Ruffert, Janka & Schäfer 1996 (A&A 311, 532, appendices A and B).
IllinoisGRMHD's own leakage, NRPyLeakage in GRHayL (Werneck et al. 2023, Phys. Rev. D 107, 044037, sec. II.B),
implements the same rates, adds nucleon–nucleon bremsstrahlung (Burrows, Reddy & Thompson 2006) and computes
optical depths by the local "path of least resistance" of Neilsen et al. 2014 (Phys. Rev. D 89, 104029), which
Radice et al. 2016 also name for THC. That is the scheme here, equation for equation:

- **Species**: ν_e, ν̄_e, and ν_x standing for each of ν_μ, ν̄_μ, ν_τ, ν̄_τ (the matter loses four times ν_x's
  energy).
- **Emission**: β-processes (electron capture on protons, positron capture on neutrons), e⁺e⁻ pair annihilation,
  transverse plasmon decay (Ruffert et al. B1–B17), and bremsstrahlung, each with its Pauli blocking factors.
  The neutrinos' degeneracy goes from β-equilibrium in opaque matter to zero in transparent matter as
  1 − e^{−τ} (Ruffert et al. A3–A5).
- **Opacities**: scattering on free nucleons and absorption of ν_e on neutrons and ν̄_e on protons, averaged over
  the neutrino spectrum for the number (κ₀) and the energy (κ₁) (A6–A19).
- **Effective rates**: each free rate is damped by the time neutrinos need to diffuse out,
  R_eff = R/(1 + t_diff/t_loss), t_diff = D τ²/(c κ) with D = 6 (NRPyLeakage's choice; Ruffert et al. wrote 3 and
  "to be calibrated": `diffusion_factor`).
- **Optical depths**: each cell takes the least, over its six face neighbours, of the neighbour's depth plus the
  proper distance times the mean opacity of the two cells. The sweeps are repeated over all levels at the start
  until the depths stop changing; during the run each box sweeps once per step (Neilsen et al.: "no explicit
  iteration" was needed), its ghost cells taking the parent's depths and the parent the mean of its children.
  Only face neighbours: off the axes a path of least resistance on a cubic grid is a city-block path, so depths
  there can come out up to √3 too large (the test below measures it).

The equations with their numbers, the constants and the choices where the paper leaves one are written out at the
top of the source, `solver/src/neutrinos.rs`.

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
together. L is the energy lost as Eulerian observers measure it, so ∫ L dt is exactly what τ loses (the budget
test below checks it); the redshift to infinity is not applied.

## What the software checks for you

| Test | Result |
|---|---|
| Fermi integrals F₂ … F₅ (Takahashi et al. 1978, as NRPyLeakage) against quadrature, z from −30 to 60 | within 2.3 × 10⁻³, 1.3 × 10⁻³, 9.6 × 10⁻⁴, 5.2 × 10⁻⁴ |
| Opacities, free and effective rates against Ruffert et al.'s appendices written out independently, 450 states (10⁸ … 8 × 10¹⁴ g/cm³, 0.3 … 40 MeV, Y_e 0.03 … 0.55, transparent to opaque) | equal to 4 × 10⁻¹⁴ |
| Optical depth of a uniform sphere (κ constant, depth 195 at its centre) against κ(R − r) | next to the axes within 0.28 κh (one level) and 0.21 κh_coarse (two levels, a box across the surface), the surface lying between cell centres; elsewhere at most 1.44 times the straight-ray depth (city-block paths; bound √3) |
| An optically thin gas (NRPyLeakage's test: T = 1 MeV, Y_e 0.5 and 0.005) against the one-zone equations integrated by RK4 | errors in the change of Y_e and ε of 1.2 × 10⁻² and 3.3 × 10⁻³ (Y_e 0.5) and 1.1 × 10⁻³, 2.6 × 10⁻³ (Y_e 0.005) with 100 steps, falling at first order (2.5 × 10⁻², 6.7 × 10⁻³ with 50) |
| Zero rates (every process off): a hot sphere on two levels | bit for bit the run without neutrinos (326 144 values) |
| The budget: energy and lepton number a hot sphere on two levels loses against ∫ L dt and m_u ∫ (N_ν̄e − N_νe) dt | within 3.3 % and 2.6 % (8 coarse steps: 5.7 %, 4.9 %; first order in the step) |
| LS220 (`NR_EOS_TABLE=… cargo test … leakage_with_a_real_table -- --ignored`): the 1.5 M_☉ star of the cold slice heated to 10 MeV | opaque (τ_νe ≈ 2600 at the centre); L = 1.63 × 10⁵², 1.73 × 10⁵², 4.9 × 10⁵¹ erg/s (ν_e, ν̄_e, ν_x) on two levels, within 9 % of one level; mean energies 22–35 MeV (≈ 3T) |
| A FUKA binary (synthetic, with a table) with M1, one chain of boxes per star, coupled to Z4c | accepted; the cells start at the table's cold Y_e and FUKA's T_beta, the radiation at zero; stopped and resumed equals straight through bit for bit (`fuka::tests::m1_with_fuka_data_and_a_table_stops_and_resumes_bit_for_bit`); on the GPU (emulated) with the field and the bounded atmosphere too, straight and resumed equal to the processor bit for bit (GR33) |
| A run file with `[neutrinos]` on two levels | the keys checked; stopped with a checkpoint and resumed (the optical depths in it), equal to the run straight through bit for bit |
| GPU (emulated; on the card still to run) | the device functions give the processor's values bit for bit, also compiled as C++ (GF22, 4500 values); a hot leaking star on one level (GF23) and on two levels (GR26), coupled and Cowling, every value equal after every step, the optical depths included; zero rates on the GPU equal the run without neutrinos |

## Not yet (leakage)

Neutrino absorption and heating (leakage only removes; the M1 transport below does both), the redshift of the
luminosities to infinity, muons. The heavy nuclei's coherent scattering (Galeazzi et al.'s addition) is not
included, as in NRPyLeakage.

## The M1 transport

*New in 0.10 (in development).*

```toml
[neutrinos]
scheme = "m1"
initial = "equilibrium"   # or "zero" (the default)

[[observe]]
kind = "neutrinos"
every = 1.0
radii = [50.0, 100.0]     # luminosities through these spheres
```

The 0.10 reference study (Wen et al. 2026) evolves its neutrinos with THC_M1 (Radice, Bernuzzi, Perego & Haas
2022, MNRAS 512, 1499, arXiv:2111.14858; "R22" below). The software implements that scheme; the equations, with
R22's numbers, are written out at the top of `solver/src/m1.rs`.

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

**Memory.** 18 values per cell (radiation and χ), plus about 130 per cell of the largest box as work space during
a step (on the GPU too).

### How it is checked

| Test (R22 sec. 4 unless stated) | Result |
|---|---|
| Closure limits | χ = 1/3 for isotropic radiation, 1 for a beam, 1/3 for radiation trapped in matter moving at 0.6 c (although its lab-frame flux factor is not 0), 1 for a beam seen from moving matter |
| R22's source Jacobian (eqs. 33–48) against differences | equal to 4 × 10⁻¹⁰ (the formulas as printed are right) |
| Equilibration in a homogeneous medium | at rest exactly the backward-Euler sequence E → B (10⁻¹⁵); in matter moving at 0.6 c to the trapped state E = (4W² − 1)B/3, F = (4/3)BW²v to 10⁻¹² |
| Diffusion limit: a Gaussian in a scattering medium, κ_s = 10³, κ_sΔx = 40 and 20, to t = 10, against the diffusion equation | relative L1 errors 1.7 × 10⁻² and 9.4 × 10⁻³, order 0.88 (R22 report first order) |
| Diffusion in a moving medium (v = 0.5, κ_sΔx = 20, R22 sec. 4.3) | the pulse's centre of energy moves 0.5001 in t = 1 (the fluid: 0.5): the trapped radiation is carried along, as R22 find with the full nonlinear sources |
| A thin beam through a velocity jump (±0.87 c, relative Lorentz factor 7) | front at 0.496 (0.5), no over- or undershoot |
| Shadow of an absorbing cylinder (κ_a = 1, Δx = 0.1) | behind its centre E = 0.157 against 0.136 for straight rays; beside the shadow within 1.4 % of 1 (the lateral spreading R22 also show) |
| Homogeneous sphere (η = κ_a = 10, radius 1, Δx = 0.1; Smit et al. 1997) | E inside within 0.3 % of the exact solution of the transport equation at the centre, outside up to 12 % above it (M1 is not exact there; R22 show the same kind of deviation) |
| Conservation: hot matter on two levels, flat space | matter + radiation + what left the grid constant to 2 × 10⁻¹³ (round-off of the sums) |
| Refluxing: a pulse through a refined box's edge | radiation conserved to 3 × 10⁻¹⁴ (2 × 10⁻² without refluxing) |
| Zero rates | coupled to Z4c on two levels, bit for bit the run without neutrinos |
| Run file with `scheme = "m1"` | keys checked; stopped and resumed, bit for bit |
| Matter at the table's edge of Y_e (Y_e = 0.01, the synthetic table's lowest; 10¹⁴ g/cm³, 5–10 MeV; two levels; ν_e's E and N halved and every species given F = 0.9 E) | after 4 coarse steps the flux is damped (|F|/E ≤ 0.002, 0.11, 0.05 for ν_e, ν̄_e, ν_x at κΔx ≥ 20, 2.3, 2.2) and ν_e's E within 2 % of equilibrium, Y_e in the table, totals conserved to 2 × 10⁻¹³; with one limiting factor for all of a cell's changes (before the fix) |F|/E stayed 1.00 and ν_e's E up to 64 % off |
| LS220 (`NR_EOS_TABLE=… cargo test … m1_hot_star_with_a_real_table -- --ignored`): the leakage's hot star (1.5 M_☉, heated to 10 MeV), Cowling, radiation from equilibrium, to t = 60 (0.30 ms) | both runs reach t = 60 (two levels failed near t = 50 before the fix); through r = 10 (15 km) at t = 15: L = 0.54, 0.75, 1.36 × 10⁵² erg/s (one level), 0.73, 0.67, 1.34 × 10⁵² (two levels) for ν_e, ν̄_e, ν_x; the leakage's emission 1.63, 1.73, 0.49 × 10⁵²; mean energies 18–34 MeV (leakage 30, 35, 22) |
| GPU (emulated; on the card still to run) | the device functions compiled as C++ give the processor's values bit for bit (GF24, 71 496 values at 216 states, Minerbo and Eddington); a hot star on one level (GF25) and on two levels (GR27), coupled and Cowling, every value equal after every step; zero rates on the GPU equal the run without neutrinos |

**The hot star against the leakage.** ν_e and ν̄_e come out 2–3 times below the leakage's emission, ν_x about 2.8
times above it, with one and two levels within 35 % of each other at t = 15. The differences are expected from
the schemes: the leakage's emission is the matter's, damped by an estimated diffusion time (D = 6, "to be
calibrated") along city-block paths, at t = 0; M1 measures what actually crosses the sphere, after transport,
absorption and re-emission, while the star (heated to 10 MeV everywhere above 10¹⁰ g/cm³, far from equilibrium and
from hydrostatic balance) cools, expands and changes Y_e, and the heavy-lepton neutrinos of its hot,
semi-transparent outer layers stream out freely (the leakage damps them by its optical depths; M1's ν_x absorption
is only the small κ_a = η/B of the pair processes, so little of that emission is reabsorbed). A steady state is not
reached; the numbers compare orders of magnitude, not a converged luminosity. Later (t = 45–60) the ν̄_e mean
energy through r = 10 rises to 44–57 MeV: the star's outer layers sit at LS220's lowest Y_e, where the ν_e and ν̄_e
number exchange is held while their energy exchange goes on, so there the radiation's number, and with it its mean
energy, is not physical. A table reaching lower Y_e (R22's go to 0) avoids this.

### Where it differs from THC_M1, and what is not there yet

- R22's second blackbody is implemented (since 17 Dec 2026; `weak_equilibrium = true` by default): where a
  species' equilibration time [κ_a(κ_a + κ_s)]^{−1/2} is below half the step, its equilibrium densities are taken
  at the temperature and Y_e that matter and trapped neutrinos reach together in weak equilibrium, with the cell's
  lepton number and energy conserved (R22 eqs. 90–91, solved by Newton's method in ln T and Y_e on the table);
  above one step at the matter's own, linearly in between. Where the solve does not converge, the matter's own.
- Where the implicit solve fails with χ = 1/3 too, the species takes R22's fluid-frame estimate (their initial
  guess, exact only to leading order in v) and the event is counted apart (`FluidTree::m1_failures`) from the
  harmless fall-back to χ = 1/3 (`m1_fallbacks`). Before 17 Dec such a cell kept its explicit state, with no
  exchange with the matter for that step.
- R22 treat the sources explicitly in optically thin cells to save time; here they are implicit everywhere.
- The opacity correction is capped (our guard; R22 state none).
- The non-linear solve is Newton's method with R22's Jacobian rather than the GSL's Powell hybrid method.
- The heavy-lepton species are one evolved species for all four.
- Where the matter's Y_e would leave the table, only the ν_e and ν̄_e number changes are limited (see Time
  stepping). Until 16 Dec one factor scaled all of a cell's changes: at the table's edge of Y_e that switched the
  cell's opacities off, the radiation streamed freely through matter of κΔx ~ 10² (|F| = E at 10¹⁴ g/cm³), and in
  the LS220 hot star on two levels this grew at the stellar surface, just outside the refined box, until the
  primitive recovery failed near t = 50. It was not a refinement effect (the same free streaming was present on one
  level, which only survived longer); with the limits apart both runs reach t = 60, and M1 on refined grids is no
  longer restricted to tests.
- Luminosities are not redshifted to infinity; the flux through a sphere is taken from the cell containing each
  quadrature node (no interpolation).

