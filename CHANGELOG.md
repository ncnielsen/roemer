# Changelog

All notable changes are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/) (0.x: breaking changes bump the minor version).

## [Unreleased]

### Added
- Magnetic fields: ideal GRMHD on the cell-centred fluid (roadmap 0.10, for the frontier study's magnetised binary
  of Wen et al. 2026, arXiv:2605.30548, model 0000), with the methods that paper's IllinoisGRMHD uses (Etienne et
  al. 2015, arXiv:1501.07276): the vector potential A_i on the cell edges and Φ̃ = √γΦ on the vertices in the
  generalized Lorenz gauge (Etienne et al. 2012, arXiv:1110.4633), B̃ = curl A on the faces, so that ∇·B̃ vanishes
  to round-off in every cell of every box; the two-dimensional HLL electric field at the edges (their eq. 33);
  Valencia GRMHD fluxes and sources (Antón et al. 2006) with HLLE and IGM's fast-speed bound; the primitive
  recovery of Palenzuela et al. 2015 (one unknown, Brent's method; the equation of state only through P(ρ, ε), so
  that a three-parameter one plugs in); on refined grids A prolonged linearly (line integrals kept) and restricted
  as line averages, which is the refluxing of the induction equation, with the hydrodynamic refluxing unchanged.
  Run files: `[fluid] mhd = true` with `a_b` or `b_max`, `n_s`, `p_cut` (A_φ = A_b ϖ² max(P − P_cut, 0)^n_s about
  each star) and `xi`; `nr-run check` describes and validates them; observer `kind = "magnetic"` (E_mag, max and L2
  of ∇·B̃, max |B|); checkpoints carry the magnetic state. B = 0 gives the hydrodynamic run bit for bit; runs
  without `[fluid]` are unchanged. Tests: Del Zanna et al. 2007's Alfvén wave (second order, errors within 10% of
  their Table 1), Balsara's test 1 against the exact solution of Giacomazzo & Rezzolla 2006 (within 0.5% at the
  contact), the field loop of Gardiner & Stone 2005 (∇·B̃ at 10⁻¹⁸), a twisted field across a refinement boundary
  (interface flux equal to round-off, conservation to 10⁻¹³), a magnetised TOV star, B = 0 against the
  hydrodynamics bit for bit (pointwise, on a tree, from a run file). On the GPU (`gpu/src/mhd.cu`, every operation
  as on the processor): GF18 (a twisted field across a refinement boundary), GF19 (a magnetised TOV star coupled to
  Z4c, PPM), GF20 (a SLy star with b²/2p up to 1, WENO-Z with the positivity limiter, MP5), GR24 (a magnetised
  run file with a moving box, stopped and resumed) equal the processor bit for bit in emulation. Guide: "Magnetic
  fields".
- Tabulated nuclear equations of state (roadmap 0.10, first item): `[fluid.eos] kind = "tabulated"` with `table`
  (a stellarcollapse.org HDF5 table, O'Connor & Ott 2010; read with the existing pure-Rust HDF5 dependency),
  `cold_temperature`, `atm_temperature` (MeV, default 0.01) and `atm_ye` (default β-equilibrium), for `tov` and
  `stars`; `nr-run check` reads the table and checks densities and temperatures against it. Module
  `eos::tabulated`: trilinear interpolation in (ln ρ, ln T, Y_e) of ln p, ln(ε + shift), ∂p/∂ρ|_ε, ∂p/∂ε|_ρ; the
  temperature from ε by an exact inversion of the piecewise-linear interpolant (bisection over the temperature
  nodes, then a linear solve); the primitive recovery of Palenzuela et al. 2015 (unknown hW, bracketed, Brent's
  method), as used with tables by IllinoisGRMHD (Werneck et al. 2023) in the code family of the 0.10 reference
  study (Wen et al. 2026, arXiv:2605.30548); the β-equilibrated cold slice (μ_e + μ_p − μ_n = 0) for TOV initial
  data. The fluid evolves D Y_e (flux = flux of D × upwind Y_e, Plewa & Müller 1999; reconstructed like ρ; prolonged,
  restricted and refluxed on refined grids, conserved to round-off) and keeps each cell's temperature. Tabulated runs
  use the cell-centred fluid (also on one level). GPU: the table's device functions in `eos.cu` (the same
  operations; Y_e and T carried in the states), D Y_e, Y_e and T in the refined-fluid kernels, bit for bit
  (emulated: GF16 EOS values, GF17 a table star on two levels coupled and Cowling, GR23 Y_e across a refined box
  with refluxing). The other equations of state are unchanged bit for bit (`Eos::Tabulated`, `Tabulated`,
  `Table`, `Eos::enthalpy_t`, `CellFluid::dye`/`ye`/`temp`, `FluidTree::set_ye`/`total_ye`,
  `Table::write_stellarcollapse`). Guide: "Tabulated nuclear equations of state" in the fluids chapter. Not yet:
  LORENE/FUKA or XCTS data with a table, Y_e and T in the `fields` output.
- Neutrino leakage (roadmap 0.10, the source layer of the M1 transport to come): `[neutrinos] scheme = "leakage"`
  (keys `sweeps`, `initial_sweeps`, `initial_tolerance`, `diffusion_factor`, `processes`) with a tabulated EOS, and
  the `neutrinos` observer (L, N and mean energy of ν_e, ν̄_e, ν_x). Module `neutrinos`: the scheme of the 0.10
  reference study's code family (THC's rates after Galeazzi et al. 2013 and Radice et al. 2016; IllinoisGRMHD's
  NRPyLeakage, Werneck et al. 2023): Ruffert, Janka & Schäfer 1996 (A&A 311, 532) appendices A and B for the
  opacities and the β-process, pair-annihilation and plasmon-decay rates with their blocking factors, bremsstrahlung
  after Burrows et al. 2006 as NRPyLeakage, Fermi integrals of Takahashi et al. 1978, effective rates with
  t_diff = 6 τ²/(cκ), optical depths by the path of least resistance of Neilsen et al. 2014 (face neighbours,
  Jacobi sweeps; converged over all levels at the start, one sweep per box step; ghost cells from the parent,
  restriction by means). Coupling operator split at the start of each box step as THC (Radice et al. 2016, app. B):
  τ and D Y_e semi-implicit, S_i explicit; refluxing untouched; the leaked neutrinos are not in the stress-energy.
  The table's composition block (`mu_e`, `mu_p`, `mu_n`, `Xn`, `Xp`, interpolated trilinearly:
  `Table::composition_at`, `Table::set_composition`). Checkpoints carry the optical depths; without the section runs
  and checkpoints are unchanged. GPU: `leakage.cu` (the same operations; exponentials by `eos_exp`, the constants
  from the host), the composition in `eos.cu`, bit for bit (emulated: GF22 device functions, GF23 one level, GR26
  refined, coupled and Cowling). Tests: rates against Ruffert et al. written out independently (4 × 10⁻¹⁴), Fermi
  integrals against quadrature, a uniform sphere's optical depth, NRPyLeakage's optically thin gas against the
  one-zone equations, zero rates bit for bit, the energy and lepton budget against the luminosities, a run file
  stopped and resumed, LS220 (ignored test). Guide: new page "Neutrinos: leakage".
- Two-moment (M1) neutrino transport (roadmap 0.10), after THC_M1 (Radice et al. 2022, arXiv:2111.14858, the
  scheme of the 0.10 reference study Wen et al. 2026): `[neutrinos] scheme = "m1"` (keys `processes`, `closure`,
  `opacity_correction`, `correction_max`, `tolerance`, `iterations`, `initial`), the `neutrinos` observer with
  `radii`/`n_theta` (luminosity, number rate and mean energy per species through spheres), `fields` `nu_E` and
  `nu_flux_factor`. Module `m1`: gray E, F_i and N of ν_e, ν̄_e, ν_x (lab frame, densitized), the Minerbo closure
  with the flux factor of the fluid frame (bracketed root, Illinois method), the two-substep IMEX scheme of R22
  eq. 23 with the collisional sources implicit per cell (Newton with R22's Jacobian, eqs. 33–48; χ = 1/3 fallback),
  N by eq. 31, the asymptotic-preserving flux (eqs. 24–30, with the odd–even fix), metric terms; opacities and
  emissivities from the leakage's rates with equilibrium neutrinos, Kirchhoff's law, the opacity correction
  (ε/ε_eq)²; exchange with τ, S_i, D Y_e conservative to round-off (where τ would go negative the changes of E
  and F are scaled down, where Y_e would leave the table those of N_νe and N_ν̄e, apart); the radiation's stress-energy in Z4c's source; on refined grids prolongation with limits, restriction,
  refluxing; checkpoints; `FluidTree::enable_m1`, `radiation_total`, `conserved_with_radiation`, `m1_left`,
  `m1_luminosities`. `neutrinos::CellRates` also gives the absorption and scattering opacities apart. Run files:
  `EvolutionSpec::neutrinos` is now a `NeutrinoSpec` (leakage or M1). GPU: `m1.cu` (the same operations), bit for
  bit (emulated: GF24 device functions, also as C++; GF25 one level; GR27 refined, coupled and Cowling, zero
  rates). Tests (R22 sec. 4): closure limits, Jacobian, equilibration, diffusion (static, moving), a beam through a
  velocity jump, shadow, homogeneous sphere, conservation, refluxing, zero rates, matter at the table's edge of
  Y_e on two levels, LS220 hot star on one and two levels to t = 60 (ignored test). The ν̄_e mode that grew next to
  the refined box in the LS220 star on two levels (failing near t = 50) was the exchange's limit: one factor for all
  of a cell's changes switched off the opacities of cells at LS220's lowest Y_e (0.035, the star's outer layers),
  where the radiation then streamed freely through matter of κΔx ~ 10²; the limits are now apart (above). Not yet:
  R22's weak-equilibrium blackbody, explicit thin-limit sources, redshifted luminosities.
- Magnetic fields with a tabulated EOS (roadmap 0.10): the two 0.10 branches merged. The magnetised recovery takes
  P(ρ, ε, Y_e) through the table's T(ε) inversion (`Eos::pressure_y`, `Eos::cold_recovery_eps_y`) and gives the
  cell's T from the root's ε; the magnetised fluxes, speeds, sources and stress-energy use each state's Y_e and T;
  D Y_e is advected by the magnetised faces (flux of D × upwind Y_e) and refluxed; on the GPU `mhd.cu` likewise
  (`mh_*` kernels take ye, lt, tab). Tests: the magnetised physics of an ideal-gas table against the Γ-law (3000
  states: conserved variables, fluxes, sources, recovery to ≤ 1.0 × 10⁻¹⁴, T to 3 × 10⁻¹³; the speeds to the
  table's interpolation of χ, κ), a magnetised star of that table against the Γ-law star (equal initially to
  10⁻¹⁵; the evolutions differ by truncation error, see the guide), D Y_e conserved to 3 × 10⁻¹⁴ with the field on
  refined levels, GF21 (a magnetised table star coupled to Z4c with PPM, a magnetised Y_e blob across a refinement
  boundary) bit for bit in emulation.
- IllinoisGRMHD fidelity (roadmap 0.10): A_i and Φ̃ prolonged by IGM's third-order, line-averaged Lagrange
  operator (cubic Lagrange (−1, 9, 9, −1)/16 along vertex directions, before linear; the line-averaged ±⅛ form along
  an edge's own axis, which was already third order); level-0 ghost A_i, Φ̃ extrapolated linearly (IGM eqs. 39–40;
  `[fluid] a_outer = "fixed"` keeps the old held values); after the magnetised recovery IGM's Lorentz factor cap W ≤
  10 (`w_max`) and pressure limits 0.9 P_cold ≤ p ≤ 100 P_cold (`p_limits`; IGM sec. 3.4), with the conserved
  variables recomputed for the cells they change. Defaults as IGM; runs without the field are unchanged bit for bit.
- Field-loop fidelity (roadmap 0.10): `mhd::tests::field_loop_energy_study` (ignored; `NR_FIELD_LOOP="nx rec
  crossings"`) measures the magnetic energy kept after one crossing in Beckwith & Stone 2011's setting: MC 0.291,
  0.699, 0.857 at 64 × 32, 128 × 64, 256 × 128; PPM 0.800, 0.916; WENO-Z 0.825, 0.885 at 64 × 32, 128 × 64. The loss
  converges (first order with MC, as for the loop's jump at r = R) towards Beckwith & Stone's 6% in |b| over two
  crossings (HLLD, 256 × 128); the remaining gap is HLLE's fast-speed diffusion. The electric fields (IGM eq. 33)
  were checked and left unchanged. Guide table in "Magnetic fields".
- `[fluid] e_mag`: the initial field's amplitude from a target magnetic energy (code units of M☉c² =
  1.787 × 10⁵⁴ erg, `mhd::ENERGY_UNIT_ERG`; Wen et al. 2026's 2.5 × 10⁴⁹ erg is 1.399 × 10⁻⁵). The `fields` observer
  writes `B`, `b2` and `divB` in magnetised runs (`CellFluid::magnetic_cells`).
- Atmosphere options for low floors and large grids (for 0.9), under `[evolution]`: `atm_threshold` (D at or below
  it × ρ_atm reset to the atmosphere at rest; default 100, BAM's, Thierfelder et al. 2011; GR-Athena++ uses 1),
  `atm_reset_below` and `atm_cold_below` (the primitive recovery's two fallbacks, atmosphere and cold recovery, as
  densities of their own instead of 10⁴ and 10⁶ ρ_atm), `atm_pressure_floor` (the recovery's lowest pressure, 10⁻¹⁶
  before), and `atm_profile = { r0, power }` (ρ_atm (r₀/r)ⁿ beyond r₀, the fall-off of the Einstein Toolkit's
  GRHydro). Why: every failed recovery at low floors (about 43 000 in runs of the imported binary at h = 1, floors
  10⁻¹⁰ to 10⁻¹⁶) was a star-surface cell with τ < D(W − 1), no pressure fitting, at the star's densities (D up to
  10⁻⁵); the fallbacks were tied to the floor, so below ρ_atm ≈ 10⁻¹¹ the runs stopped in their first steps. With
  the fallbacks at fixed densities, floors of 10⁻¹³ and 10⁻¹⁶ run, and the coarse benchmark's atmosphere (0.95 M☉ at
  10⁻¹⁰, outer boundary 1050 M☉) becomes negligible. Processor and GPU (`fluid.cu`, `fluid_cells.cu`, `eos.cu`'s
  `eos_to_prim` with the pressure floor as an argument), equal bit for bit; without the keys runs and checkpoints
  are unchanged bit for bit (`fluid3d::Atmosphere`, `Fluid3d::with_atmosphere`, `CellFluid::with_atmosphere`,
  `FluidTree::with_atmosphere`, `Eos::to_prim_with_floor`). Tests: the profile and defaults, the recovery's
  decisions, a low-floor star on one level, the run-file keys, GPU test GF15 (a boosted star on three levels and on
  one, every option set). The three benchmark run files (`studies/neutron-star-merger/runs/bns_g2_45km_*.toml`) now
  use ρ_atm = 10⁻¹⁶ with the fallbacks at the densities of the 10⁻¹⁰ runs; guide: "Atmosphere" in the fluids chapter.
- Higher-order fluid numerics (roadmap 5d, for 0.9), chosen under `[evolution]`: `fluid_reconstruction = "mc"`
  (default), `"wenoz"` (fifth-order WENO-Z, Borges et al. 2008), `"ppm"` (Colella & Woodward 1984 as in Mignone,
  Plewa & Bodo 2005, flattening without contact steepening) or `"mp5"` (Suresh & Huynh 1997); `fluid_riemann =
  "hlle"` (default) or `"hllc"` (Mignone & Bodo 2005, solved in the face's Eulerian frame as Kiuchi et al. 2022 do);
  `fluid_positivity = true` (the limiter of Hu, Adams & Shu 2013 in WhiskyTHC's form, Radice et al. 2014: each
  face's flux blended with Lax–Friedrichs so that D stays positive). One level and refined grids (four ghost layers
  for the higher-order reconstructions, refluxing exact), processor and GPU (`fluid.cu`, `fluid_cells.cu`), every
  option equal on both bit for bit. Without the keys, runs and checkpoints are unchanged bit for bit (module
  `fluid_scheme`; `Fluid3d::scheme`, `CellFluid::with_scheme`, `FluidTree::with_scheme`). Tests: shock tubes (Mignone
  & Bodo 1–2, Martí & Müller blast waves 1–2) for every reconstruction with HLLE and HLLC against an exact Riemann
  solver (Pons, Martí & Müller 2000); fifth order for WENO-Z and MP5 on a smooth wave; TOV stars on one level and two
  (central-density drift 5× smaller than MC with WENO-Z and MP5); a boosted star; refluxing with four ghost layers;
  GPU tests GF11 (one level, all 16 combinations, and the limiter acting) and GF12 (refined, all combinations, a
  boosted star followed). Also: the primitive recovery accepts a Newton correction of at most 10⁻¹⁰ p after
  its 100 iterations, where round-off at W ≈ 4 (blast wave 2) kept it above the 10⁻¹⁴ test and stopped the run;
  recoveries that converged before are untouched (processor and GPU). With 5e's equations of state the fallback sits
  in `Eos::to_prim` (and `eos_to_prim` of `eos.cu`) and applies to the Γ-law and to the piecewise polytrope alike
  (whose own test is 10⁻¹²: the same acceptance after the iterations, a recovery that converged is unchanged).
- Stars on refined grids on the GPU (roadmap 5f, for 0.9): `[evolution] device = "gpu"` with a refined fluid run
  (`tov` with `levels > 1`, or `kind = "stars"`; chains, `follow`, Cowling or coupled to Z4c) evolves on the card
  through `nr-run`, its output and checkpoints equal to the processor's bit for bit, also when stopped and resumed
  on the GPU (`numerical-relativity-gpu`: `GpuFluidTree`, `fluid_tree_stepper`; kernels in `fluid_cells.cu`, which
  use `fluid.cu`'s device functions unchanged; the solver: `runner::RefinedFluidStepper`,
  `RunOptions::refined_fluid_gpu`). Every step runs on the card: the boxes' third-order Runge–Kutta stages with the
  Z4c right-hand side and the fluid's stress-energy, the cells' metric from the corners, boundary points and ghost
  cells from the parent at every stage, the flux registers, restriction of spacetime and fluid, and refluxing, each
  sum in the processor's order. The stars' centres of rest mass are summed on the processor from each cell's D and ρ
  (downloaded after every step when the stars are tracked); moving and merging boxes and rebuilding their fluids go
  through the processor objects. `nr-run check` gives the run's GPU memory (about 2.8 kB per point coupled, 0.9 kB
  Cowling). Tests GF6 (static star on three levels), GF7 (a boosted star followed, its box moving), GF8 (refluxing,
  with the conserved totals), GF9 (excision), GF10 (the refined collapse past horizon formation, ignored by default:
  several minutes) and GR11 (run files, straight and resumed) compare every value with the processor.
  Feature `emulate` of the GPU crate (development only): the GPU code on the processor, the kernels compiled as C++
  with `-ffp-contract=off`, so the GPU tests can check kernels on a machine without a card. The refined-tree helpers
  for band stencils, band filling and restriction are shared functions now (`GpuRefinedTree` unchanged in its
  operations).
- Tracer particles (roadmap 5l): module `tracers` and the observer `kind = "tracers"` for star runs, on one level
  and on refined levels. Massless tracers move with the fluid's coordinate velocity αv^i − β^i, the fluid and the
  metric interpolated trilinearly on the finest box whose active cells hold the stencil, stepped by Heun's method
  on the evolution's own states every `integrate_every` coarse steps (default 1). Placement by rest mass (`count`,
  stratified and deterministic, each tracer standing for M/count), on a lattice (`points`, `box_min`, `box_max`,
  optionally only where ρ > `rho_min`) or at given `positions`. Output in the run's HDF5 file: a series per tracer
  (t, x, y, z, rho, eps, vx, vy, vz, minus_u_t, bernoulli, unbound, status) and a summary series (moving, left,
  excised, unbound, unbound_mass). Unbound by the Bernoulli criterion −h u_t > 1 (default) or the geodesic −u_t > 1
  (`unbound = "geodesic"`), after Foucart et al. 2021 (Phys. Rev. D 104, 123010). Tracers leaving the grid or
  entering the excised region of a black hole are flagged and stop. The tracers' state is in the checkpoints
  (stop and resume bit for bit); on the GPU the state is copied back at the tracer steps, so the histories equal the
  processor's bit for bit (one level: GF3; refined levels: GR11, with tracers in both of its runs). Runs without tracers are unchanged bit for bit.
- Equations of state (roadmap 5e, for the neutron-star mergers of 0.9): piecewise polytropes with a thermal Γ-law
  part, module `eos`. The cold pressure p = K_i ρ^Γ_i on density intervals with ε continuous (Read, Lackey, Owen &
  Friedman 2009), plus p_th = (Γ_th − 1) ρ (ε − ε_cold) (default Γ_th = 1.75, as in the CoRe database's runs).
  Built in: the Read et al. Table III fits `sly`, `apr4`, `fps`, `wff1`, `eng`, `mpa1`, `ms1`, `ms1b`, `h4`, `alf2`
  with the SLy crust of their Table II, and `gamma2` (K = 100, Γ = 2); or explicit pieces in G = c = M_sun = 1. One
  abstraction, `eos::Eos` (the Γ-law ideal gas or the hybrid), serves the TOV solver (`Tov::solve_cold`,
  `Tov::solve_eos`), the primitive recovery (residual and its derivative v² c_s² − 1 for any EOS), the fluxes and
  characteristic speeds, the stress-energy and the atmosphere; `Fluid1d`, `Fluid3d`, `CellFluid` and `FluidTree`
  take any `impl Into<Eos>` (a `GammaLaw` still works). Run files: `eos = "sly"` (or `{ k0, gammas, densities }`)
  and `gamma_th` for `kind = "tov"`, `"stars"` and the XCTS star; `nr-run check` describes the EOS. Checked: SLy's
  maximum mass 2.0484 M_sun and R(1.4 M_sun) = 11.705 km against 2.0494 and 11.711 km for the fit in Read et al.
  (−0.05% each; APR4 likewise), the cold EOS continuous across pieces to 10⁻¹², the primitive recovery with SLy and
  the thermal part from crust to core (to 3e-12), a shock tube with Γ_th = 1.75, a SLy star on refined levels in
  equilibrium. On the GPU the fluid kernels evaluate the same EOS with the same operations (`gpu/src/eos.cu`; the
  powers ρ^Γ by `eos::pow`, written with arithmetic only, since the library pow functions of the processor and the
  GPU differ in the last bits); the device functions compiled as C++ with `-ffp-contract=off` equal the Rust bit for
  bit, and tests GF13 (the EOS values, and a SLy star on one level) and GF14 (a SLy star on refined levels: the
  refined fluid's GPU module writes the EOS table too) compare the card with the processor. Runs without `eos` are unchanged bit for
  bit (Γ-law, polytropic TOV, collapse, refined stars).
- Fluids with mesh refinement (roadmap 5f, for the neutron-star mergers of 0.9): stars evolve on every box of the
  refinement tree, coupled to Z4c (or on a fixed spacetime) with Berger–Oliger sub-cycling, the third-order
  Runge–Kutta scheme of the one-level star on every box. On refined grids the fluid lives on the cells of each box
  (module `fluid_cells`, `CellFluid`), the spacetime on its points, as in GR-Athena++: cells nest exactly into their
  parent's, a cell's metric is the mean of its corners, a point's matter source the mean of its cells. Module
  `fluid_tree` (`FluidTree`): ghost cells filled from the parent at every stage (linear in time, then the
  conservative, minmod-limited linear prolongation of Athena++, which keeps densities positive), restriction by
  volume averaging, and refluxing (Berger & Colella 1989): flux registers of the Runge–Kutta weighted face fluxes on
  both sides of every coarse–fine face, the coarse cells corrected after the fine steps, so D, S_i and τ are
  conserved across levels to round-off (2e-14 against 1.8e-5 without, in flat space). Boxes follow stars (their
  centres of rest mass, `FluidTree::centre_of_mass`) and merge; the fluid of a moved or merged box keeps its cells
  and prolongs the new ones, conserving the rest mass. Atmosphere, floors and hydro-excision as on one level. Run
  files: a `tov` star with `[grid] levels > 1`, and `kind = "stars"` with `[[initial_data.star]]` entries (k,
  rho_c, position, velocity: Lorentz-boosted TOV stars, module `fluid_tree::stars`; several are superposed),
  with `follow` (a star) or `chains_from` (one chain of boxes per star); the `track` observer gives the stars'
  centres. Checkpoints (`NRCKFT01`) make refined fluid runs resumable bit for bit; `nr-run check` describes them and
  adds the fluid's memory. On the GPU too (see the entry above); adaptive
  refinement with fluids and XCTS stars on refined levels are not available yet. One-level star runs and vacuum
  runs are unchanged bit for bit; `fields_output::BoxView::fluid` now takes the primitives at the points.
- Binary-neutron-star initial data imported from LORENE (roadmap 5g): `[initial_data] kind = "lorene"` with
  `file` (the evaluated values), `rho_atm` and `initial_gauge` (`"lorene"`: the data set's lapse and shift;
  `"standard"`). The data are evaluated by LORENE itself at the run's own grid points, no interpolation:
  `nr-run lorene-points FILE.toml` writes the points, the small C++ program `tools/lorene-export` (built against
  LORENE; the software does not depend on it) evaluates a `Bin_NS` data set there, and the run reads and converts
  the values (module `lorene`: units with LORENE's own constants, the shift's sign, κ → K; the Z4c variables and
  the fluid's primitives; a check that every grid point was evaluated). The log and the output report the baryon
  mass and the ADM mass on the grid next to the data set's (`lorene::adm_mass_conformally_flat`). The equation of
  state is the data set's single polytrope, evolved as a Γ-law gas (`eos::Eos::GammaLaw` with the data's Γ;
  `LoreneData::eos` refuses values off the stated polytrope). On one grid level, and on refined grids with fixed
  boxes (the cell-centred fluid of 5f: `nr-run lorene-points` then also writes every box's cell centres, where the
  fluid's primitives are taken; values without them are refused), on the processor and the GPU (test GR15 compares
  a synthetic data set on two levels, with tracers, bit for bit, also stopped and resumed); boxes that follow the
  stars: see the next entry. `lorene::RawValues::synthetic_tov` writes a synthetic data set
  (a TOV star in lorene-export's format) for tests. On
  the 0.9 benchmark G2_I14vs14_D4R33_45km: baryon mass within 6e-5 of 3.25001, ADM mass 2.9988 ± 0.0005 (extrapolated in
  radius) against 2.99844, the constraints converging inside the stars to a floor set by the data outside them. Guide:
  "Binary neutron stars: importing LORENE data".
- Imported binary-neutron-star data with boxes that follow the stars (roadmaps 5g + 5f, for 0.9): `kind = "lorene"`
  now works with `chains_from`, `follow` and the `track` observer. The boxes are laid out before LORENE evaluates
  the data, so the stars' centres come from the run file, `[[initial_data.star_centre]] position = [...]` (two of
  them), which `lorene-export --centres RESU.d` prints from the data set (the centres of LORENE's stellar
  mappings, where the densities peak). `nr-run lorene-points` lays the chains out about them; `lorene-export`
  writes the centres into the values file (format `NRLVAL02`; `NRLVAL01` files are still read) and the run refuses
  run-file centres more than a cell of the finest level from the data's (`LoreneData::stars_at`; without centres
  in the file, the largest density evaluated near each); then the stars are tracked by their centres of rest mass
  and the boxes follow and merge as for `kind = "stars"` (`fluid_tree::stars::TrackedStar`). Adaptive refinement
  stays unavailable with imported data. Also: `[grid] common_points`, the size of the last single box above the
  chains (the common region where they merge), so that the coarser boxes can stay small; the `waves` observer on
  refined fluid runs (Ψ₄'s modes, as for black holes); `lorene::RawValues::synthetic_binary` (two boosted TOV stars
  in lorene-export's format). Tests: `lorene::tests::boxes_follow_imported_stars` (a synthetic binary with one chain
  per star, coupled, equal to `kind = "stars"` to 2 × 10⁻¹³, the chains moving with the stars, stop and resume bit
  for bit), `runner::tests::a_common_region_of_its_own_size`, GPU test GR16 (the same binary with Ψ₄ and tracers,
  bit for bit with the processor, also stopped and resumed; emulated). The 0.9 benchmark's run files:
  `studies/neutron-star-merger/` (Study 4: G2_I14vs14_D4R33_45km at finest spacings 0.375, 0.25, 0.1875, as Cook et
  al. 2023's N = 64, 96, 128).
- Run files whose Gamma-driver damping is unstable on the coarsest level are refused: `[gauge] eta` times the
  coarsest time step (courant × spacing) must be at most 2 (the stiff term −η β^i with explicit Runge–Kutta; Study
  4's first run files, η = 2 with Δt = 6, failed at their second step with NaN far out). GPU test GR17: the
  benchmark's combination on a small layout (a common region of its own size above chains, WENO-Z, HLLC and the
  limiter, every observer, the boxes moving), bit for bit with the processor, also stopped and resumed.

### Fixed
- M1: where the implicit sources' Newton solve failed with the Minerbo closure and again with χ = 1/3, the cell kept
  its explicit state, so the radiation had no exchange with the matter for that step (in opaque matter it could
  stream through), and the event was counted with the harmless fall-back to χ = 1/3. Now the species takes R22's
  fluid-frame estimate (their initial guess, sec. 3.2.4; exact only to leading order in v, which is why R22 use it
  only as a guess) and the event is counted apart: `m1::FAILED`, `StepResult::failures`, `FluidTree::m1_failures`
  (in checkpoints and the output since: below). CPU and GPU (`m1.cu`, a second device counter). Test
  `a_failed_implicit_solve_still_exchanges_and_is_counted`. Review 4.3 of 16 Dec 2026 (by the author with the
  assistance of an AI).
- M1: R22's second blackbody (sec. 3.2.2 ii–iii), listed as open, is in (`[neutrinos] weak_equilibrium`, default
  true): where a species' equilibration time [κ_a(κ_a + κ_s)]^{−1/2} is below Δt/2 its equilibrium densities are
  taken at the temperature and Y_e of matter and trapped neutrinos in weak equilibrium with the cell's lepton
  fraction and energy conserved (R22 eqs. 90–91, Perego et al. 2019; `m1::weak_equilibrium`, Newton's method in
  ln T and Y_e on the table), at the matter's own above Δt, linearly between. Without it T and Y_e were held at the
  matter's values over steps far longer than the reaction time and could overshoot. CPU and GPU (`m1_coef` takes
  Δt); `m1::coefficients` takes Δt and the table, `eval_reference` the table. Test
  `trapped_neutrinos_reach_the_weak_equilibrium_in_one_long_step`. Review 4.4. M1 results with trapped neutrinos
  change.
- Neutrino leakage (and everything built on its opacities): the nucleons' phase-space factors Y_np, Y_pn of Ruffert
  et al. 1996 (A13–A14) took e^{−μ̂/T} with the table's μ̂ = μ_n − μ_p, which contains Q = m_n − m_p = 1.2935 MeV;
  they need the difference without the rest masses, η_n − η_p = (μ̂ − Q)/T (and the scattering's Y_pp the proton's
  η_p = (μ_p + Q)/T). The absorption of ν_e on neutrons and the emission of ν̄_e were too weak in hot matter with
  Y_e of 0.3 to 0.5: in dilute matter Y_np was 0.15 of 1 − Y_e at T = 2 MeV, Y_e = 0.48 (now exact). Values above
  the free fractions (and the 0/0 at η_n = η_p, now reachable near Y_e = ½) are replaced by them, as NRPyLeakage
  caps them. CPU and GPU (`leakage.cu`). Test `nucleon_factors_are_the_free_fractions_in_dilute_matter` (fails
  before: 0.94 to 0.15 of 1 − Y_e); the independent reference of `rates_match_the_published_formulas` had the same
  formula and is corrected. Found by the review of 16 Dec 2026 (item 4.1, by the author with the assistance of an
  AI). Leakage results before this fix are affected, and so are the M1 opacities.
- GRMHD: the collapse safeguards of the fluid (16 Dec 2026, on the 0.9 candidate) did not reach the magnetised
  path, which computes its own face fluxes and electric fields. Now a magnetised face whose flux or speeds are not
  finite carries no flux and hands the electric fields no velocity and no speed (`mhd::finite_face`, the one place
  to share with the hydrodynamic `Valencia::face_flux_zeroed` when the branches meet), an electric field or a rate
  of A_i that is not finite is zero (A_i is never reset, so a NaN there stayed for the rest of the run), and a state
  or field that is not finite is a failed magnetised recovery (before, a low-density cell with a non-finite field was
  silently made atmosphere). CPU and GPU (`mhd.cu`). Test `a_superluminal_cell_leaves_the_fluxes_and_the_field_finite`.
  Not here, because they live in code this branch does not have yet: the covered-cell and strong-field resets of a
  failed recovery (main's `CellFluid` recovery, 16 Dec): when the branch meets main, the magnetised recovery's error
  (`CellFluid`'s `to_prim_mhd_t` call) must go through them as the fluid's does; and the fluid's cold-recovery cap
  W ≤ 10 (IllinoisGRMHD's limits, W ≤ 10, already apply to magnetised cells by default). Review 4.2 of 16 Dec 2026 (by the author with the assistance of an AI).
- GRMHD with neutrinos: the τ ≥ 0 limits of the neutrinos' exchange took τ with the field's energy in it, so
  magnetic energy could pay for radiated energy and a magnetically dominated cell's fluid energy go negative. Now
  M1's limit of the energy and momentum exchange (θ_E, `m1::theta`) and the leakage's semi-implicit cooling
  (`neutrinos::apply_sources`) act on the fluid's part of τ, τ − √γ (B² + E²)/2 with E = −v × B (`mhd::tau_em`, the
  electromagnetic part of `to_cons_mhd`'s τ; `CellFluid::tau_fluid`), from the cells' field on the step's metric
  (`refresh_fields` before the neutrinos' step). Without a field nothing changes, bit for bit. CPU and GPU
  (`fl_tau_em` in `fluid.cu`; `m1_update` and `lk_source` take the cells' field), equal bit for bit. Tests
  `m1_exchange_leaves_the_magnetic_energy_alone` and `leakage_cooling_leaves_the_magnetic_energy_alone` (b²/(2p) = 10,
  the fluid's τ cut to 10⁻⁶ and 10⁻⁹ of itself: before, the fluid's τ ended at −8 × 10⁻⁵ and −3 × 10⁻⁵ of the
  field's; now ≥ 0), GPU test `gpu_neutrino_limits_leave_the_magnetic_energy_alone` (emulated). Review 4.5 of 16 Dec
  2026 (by the author with the assistance of an AI).
- GRMHD: main's covered-cell and strong-field resets of a failed recovery (16 Dec 2026, `CellFluid`'s recovery on
  main) now apply to the magnetised recovery (the open point of the review 4.2 entry above), the magnetised path only:
  in a magnetised run a failed recovery in a cell at least `fluid_tree::COVERED_MARGIN` = 4 cells inside a finer
  box's active cells (`CellFluid::covered`, `FluidTree::covered_mask`, set before each step), or with the excision on
  where √γ > `fluid_cells::STRONG_FIELD_SQRT_GAMMA` = 30 or within `fluid_cells::NEAR_HORIZON` = 1.2 excision radii,
  gives the atmosphere and is counted (`FluidTree::covered_resets`, `strong_field_resets`; the output's attributes
  `covered_resets` and `strong_field_resets`, which also carry them through checkpoints); elsewhere it still stops
  the run. The same constants and rules as main, so the two meet without a conflict of meaning; the hydrodynamic
  recovery of this branch is untouched (it takes main's when the branches merge; main's run loop and budget series
  are not brought here). CPU and GPU (`mh_recover` in `mhd.cu`: the covered cells per box, `FP_STRONG` in
  `fluid_cells.cu`, the counts in the recovery's flags), equal bit for bit. Tests
  `a_failed_magnetised_recovery_in_a_covered_cell_is_reset_not_fatal` (a NaN in a covered cell: the state after 3
  steps equal to the clean run's bit for bit; an uncovered NaN stops the run),
  `a_failed_magnetised_recovery_in_the_strong_field_is_reset_not_fatal`, GPU test
  `gpu_magnetised_recovery_resets_match_cpu` (emulated, the counts equal).
- M1: `FluidTree::m1_failures` (the failed implicit solves, review 4.3) is now in the run's output and survives a
  resume: the M1 `neutrinos` series ends with the columns `m1_fallbacks` and `m1_failures` (the run's counts so far),
  and the output's attributes `m1_fallbacks`, `m1_failures` are set before each checkpoint and at the end; a resumed
  run reads `m1_failures` back from the checkpoint's output, so the checkpoint's binary layout is unchanged. Tests
  `counters_outside_the_checkpoint_layout_survive_a_resume`, `m1_from_a_run_file_stops_and_resumes_bit_for_bit` (the
  columns and attributes equal straight and resumed).
- GRMHD with neutrinos, checked: after the neutrinos' exchange in strongly magnetised cells (b²/(2p) from 0.8 to 10)
  the magnetised recovery fails no more often than without neutrinos (none of 64 cells with M1, leakage or neither;
  4 steps each). Test `the_magnetised_recovery_after_the_neutrino_exchange_fails_no_more_often`.
- GPU: the refined fluid's kernels are looked up by name from one list (`kernel_set!` in `gpu/src/fluid_tree.rs`,
  `Gpu::load_named`, `NamedKernels`), not by hand-numbered slots of the compiled list (two slots collided when the
  GRMHD and M1 branches were merged). Test `the_kernel_lists_name_each_kernel_once`.
- Refined fluid runs with a higher-order reconstruction (WENO-Z, PPM, MP5: four ghost layers) resumed from a
  checkpoint rebuilt their boxes' fluids with two ghost layers, so the resumed run counted other cells as active and
  differed from the run straight through (`runner::refined_fluid`'s checkpoint reader now keeps the run's scheme).

## [0.8.1] — 2026-12-15

BSSN as a fourth formulation, for comparisons with published runs that used it: the moving-puncture BSSN with the
conformal factor χ of Brügmann et al. 2008, on the processor and the GPU with the same results bit for bit. With it
the R1 binary's Ψ₄ peak at r = 40 comes at t = 210.3 (coarse) and 212.2 (1.5× resolution), converging towards
Z4c's 213.6: the formulation does not explain the ~7 M to the paper (roadmap 2g-b stays open).

### Added
- BSSN as a fourth formulation (roadmap 2g-b), for comparison with published runs: `Scheme::Bssn`, run files
  `[gauge] scheme = "bssn"`, testbeds `--scheme bssn`. It is the moving-puncture BSSN with the conformal factor
  χ of Brügmann et al. 2008 (Phys. Rev. D 77, 024027, Sec. II.B–C, their "BAMχ"): Θ is not evolved (it stays 0, so
  the 22 fields, kernels, output and checkpoints are unchanged), there is no constraint damping (a run file with
  `scheme = "bssn"` refuses `kappa1` and `kappa2`), and, as in their code, Γ̃ⁱ computed from γ̃ is used wherever it
  appears undifferentiated. Against Z4c it differs in three places only: no Θ (K = K̂ throughout, no ∂Θ in the Γ̃ⁱ
  equation), no damping terms, and Γ̃ⁱ_d in the Ricci tensor's Γ̃ᵏΓ̃_(ij)k term; a unit test checks exactly that,
  and another checks the BSSN right-hand side against the ADM equations. On the GPU (in-core RK4 and LSRK,
  out-of-core, refinement trees) with the same operations in the same order, checked by GP19 and GR10. The
  algebraic constraints det γ̃ = 1 and Ã trace-free are not imposed, as in our Z4c. Run file
  `studies/orbiting-binary/runs/binary_r1_bssn.toml` (R1 the paper's way, η = 2). Existing runs are unchanged bit for
  bit.

## [0.8.0] — 2026-12-14

Adaptive refinement and general initial data: mesh refinement that follows an error criterion and tags set by users
and matter models, initial data in the extended conformal thin-sandwich formulation for black holes and stars, the
spacetime-pumping study's initial-data solve on the GPU (18 times faster), verification of farm runs by duplicates on
different machines, and the Python interface's first regular release on PyPI. The copyright holder is now named as
Numerical Solution ApS.

### Added
- The initial-data (CTT) solve on the GPU (roadmap 3w-b): a spacetime-pumping run that evolves on the GPU now
  also solves its initial data there, minutes instead of 30–60 minutes on production grids, with the same result
  bit for bit. The conjugate-gradient iterations of its Poisson solves run on the card (`numerical-relativity-gpu`:
  module `poisson`, `GpuPoisson`, `poisson::solve_with_momentum`; kernels in `poisson.cu`); the set-up around
  them stays the processor's code (`poisson::DirichletSystem`, `free_space_boundary`,
  `initial_data::solve_with_momentum_using`). `NR_CTT_ON_CPU` keeps the solve on the processor; if the GPU solve
  fails the run falls back to the processor. Initial data prepared ahead (3w-a) stay on the processor. Tests GP15
  (Poisson), GP16 and GP17 (CTT, n = 65 and 129) and GP18 (the pump's initial grid) compare every value with the
  processor's. Run files, checkpoints and output formats are unchanged.
- Adaptive mesh refinement (roadmap 3d) with tags set by users and matter models (7f):
  `RefinedTree::regrid` (module `refinement_tree::adaptive`) rebuilds the boxes of the finer levels from an error
  indicator, the undivided centred first or second difference of χ or the lapse (`Criterion`), and from tags of
  any `RefinementTagger` (a closure `|level, x, h| -> bool`; `PunctureTags` around each puncture,
  `fluid3d::Tov::surface_tags` around a star's surface). Tags are clustered by Berger–Rigoutsos, grown by a buffer,
  made into cubes centred on parent points, merged where they overlap, limited in number and size, and nested
  with the interpolation's margin; new boxes copy the old boxes' values where they overlap and are interpolated
  from their parents elsewhere. Run files: `[grid] adaptive = true` with `regrid_every`, `criterion`,
  `threshold`, `regrid_from`, `buffer`, `min_box`, `max_box`, `max_boxes`, `efficiency`, `puncture_points`; it
  combines with `chains_from` (the chains are the initial layout, the punctures' tags keep their boxes) and
  excludes `follow`; `RunOptions::tagger` adds a program's tags. Checkpoints store the layout (format 05, as
  before), so a resumed adaptive run equals a straight one bit for bit. On the GPU the regrid goes through the
  processor (`RefinedStepper::regrid`: download, regrid, upload when the boxes changed), so results stay equal
  to the processor's bit for bit; stepping stays on the GPU. `GridSpec`'s `Debug` form (the checkpoint identity)
  is unchanged for runs without `adaptive`, so existing checkpoints stay valid.
- Initial data in the extended conformal thin-sandwich formulation (`xcts`, roadmap 7d): the coupled nonlinear
  equations for the conformal factor, the lapse (as αψ) and the shift, for given free data: the conformal metric
  (flat or curved), its time derivative, K and ∂_tK, and matter through the trait `XctsMatter` (ρ, S, S_i;
  `TovMatter` for a TOV star). 4th-order finite differences; Newton–Raphson with the exact Jacobian
  (dual numbers, matrix-free), each step solved by BiCGSTAB preconditioned with the Poisson solver's multigrid
  V-cycle. Far-field boundary values (monopole and dipole for ψ and αψ, Kelvin's solution for β, β → Ω × r)
  coupled into the Jacobian; refinement boxes are solved level by level with boundary values from their parent.
  Black holes are punctures: analytic singular parts of ψ and αψ (lapse at the punctures `lapse_at_puncture`, 0
  to 1), with momenta and spins in an analytic Bowen–York part of the extrinsic curvature. Tests: Schwarzschild
  in isotropic and in Kerr–Schild coordinates reproduced at 4th order (Kerr–Schild: curved conformal metric, K
  and shift non-zero, orders 4.2–4.6); a TOV star's ψ and α reproduced (order 3.1, the density's surface kink);
  a spinning puncture and a corotating binary with their momenta and angular momenta, constraints at 4th order.
  Run files: `kind = "xcts"` with `[[initial_data.black_hole]]` entries or an `[initial_data.star]`, and `omega`,
  `lapse_at_puncture`, `tolerance`, `initial_gauge`; `nr-run check` describes it. Existing kinds are unchanged.
  Guide chapter "Initial data". `InitialDataSpec` gains the variant `Xcts` (breaking for exhaustive matches) and
  the methods `puncture_positions`, `puncture_mass`, `is_star`.
- `nr-farm`: verification by duplicates on different machines (roadmap 3y-5). `verify = true` in a job, or
  `nr-farm verify NAME [MINUTES] [--from-checkpoint]`, runs the job a second time on another worker
  (`NAME.verify`) and compares the HDF5 series and CSV files value by value; `status`, `jobs/NAME/verify.txt`
  and `verify-summary.txt` give the verdict (identical, round-off, differs, inconclusive) with the first
  differing row and the largest difference per series. Same platform: bit for bit or "differs"; different
  platforms (`platform` per worker, default linux/windows): differences up to `verify_tolerance` (default 1e-9
  of a column's largest magnitude) are round-off, not an error. A duplicate can be a segment: its first
  `verify_minutes`, or continuing from a copy of the running job's checkpoint (the copied rows are skipped).
  `nr-farm compare NAME | DIR DIR` compares again or by hand. New dependency: `hdf5-pure` (pure Rust, as in the
  solver).

### Changed
- The Python interface (`pip install numerical-relativity`) leaves its alpha: version 0.8.0 on PyPI, with the
  crates of the same version.
- The licence files name the copyright holder, Numerical Solution ApS (CVR 42108642), Denmark; the author is
  Niels Christian Nielsen.
- Dot products of the Poisson solver are summed in a fixed order (`poisson::dot`: 65 536 partial sums over
  strided points, then added in order), so a solve gives the same bits on any number of threads and the GPU can
  follow the same order (roadmap 3w-b). Before, rayon's sum rounded differently from run to run with several
  threads; results change only in the last bits, within the solver's tolerance. This holds for both methods
  (plain and multigrid-preconditioned CG), so Bowen–York and CTT data change in their last bits: of the release
  integration test's cases, R1 (Bowen–York data) is affected, star (TOV) and head-on (Brill–Lindquist) are not.
- API: `runfile::GridSpec` gains the field `adaptive` and `runner::RunOptions` the field `tagger` (breaking for
  code that builds them field by field; `..Default::default()` keeps working for `RunOptions`).
- `GpuRefinedTree::upload_from` also rebuilds a box whose parent changed size (its time-history buffer is sized
  as the parent); before, a layout change that resized only a parent could have reused a buffer of the old size.

## [0.7.0] — 2026-12-14

Precise initial data, speed and pictures: spectral-accuracy binary initial data, multigrid for the initial-data
solves, refinement boxes moved on the GPU, horizon diagnostics 6–9 times cheaper, fused RK4 stages on the GPU, 3D and
orbital-plane output with Ψ₄ as a field and scripts for films, and an integration test run before every release. Two
bugs found by the studies are fixed: merged refinement boxes that became too small as a binary rotated, and collapse
runs that stopped soon after the black hole formed. The R1 binary's waveform converges to the SXS catalogue's
(Ψ₄ (2,2) mismatch 8.5·10⁻⁴ at the finest resolution); its merger comes 7 M later than in Brügmann et al. 2008, a
difference that resolution, box size, constraint damping and the initial data do not explain (roadmap 2g-b).

### Added
- Spectral-accuracy Bowen–York puncture data (`two_punctures::TwoPunctures`, roadmap 2l): the puncture
  equation for one or two punctures with any momenta and spins, solved once on all of space to round-off by the
  method of Ansorg, Brügmann & Tichy (2004): compactified prolate spheroidal coordinates, Chebyshev × Chebyshev ×
  Fourier collocation, Newton with preconditioned BiCGStab; then evaluated at any point, so every box of every
  refinement level gets the same data. Exponential convergence (R1 binary: 1e-10 at the default 40 × 40 × 16);
  ADM mass and puncture masses (R1: 0.9957033, 0.505085; the ADM mass also checked against the volume integral
  of the source). Run files: `solver = "spectral"` under `[initial_data]` with optional `n_a`, `n_b`, `n_phi`
  (4–64); the default stays `"finite-difference"`, so existing runs, results and checkpoints are unchanged.
  `InitialDataSpec::Punctures` gains a second field, the `PunctureSolver` (breaking for code that matches it;
  its `Debug` form, the checkpoint identity, is unchanged for the default solver).
- A Python interface (roadmap 7i, layer 1): the module `numerical_relativity` (PyPI name `numerical-relativity`,
  not yet published; PyO3 + maturin, crate `python/`, one abi3 wheel for Python ≥ 3.9). `nr.check` and `nr.run`
  for format-2 run files (GPU when the file asks for it and one is present; the run releases the GIL, progress
  through `logging` or a callback, Ctrl-C stops at the next progress line), `nr.load` (series as NumPy arrays,
  attributes), `nr.waves` (the analysis of `nr-run waves`, the same numbers: energy and J_z per radius and
  extrapolated, modes and strain at infinity as complex arrays), `nr.version`, `nr.plugins`. Guide chapter
  "Python". In Rust: `waveforms::analyse` (what `nr-run waves` computes, now shared; its output is unchanged),
  `RunOutput::attrs` and `all_series`, `nr_run::run_format_2` and `nr_run::GIT_COMMIT`.
- Multigrid for the Poisson solver (`multigrid`, `poisson::PoissonMethod`): conjugate gradients preconditioned
  with one V-cycle of the 2nd-order Laplacian (red–black Gauss–Seidel, trilinear transfers, any grid size). It
  stops at the same relative residual as plain CG: 13–15 iterations instead of 160–510 for n = 33–129, 4–5 times
  faster at n = 129 on the laptop (the gain grows with n).
- 3D output for ParaView and VisIt (roadmap 7h): the observer `kind = "fields"` in format-2 run files writes chosen
  fields (`fields`, default alpha, chi, K, H, and rho for stars; also psi, Khat, Theta, beta, Gamma, the conformal
  metric and curvature components, the momentum constraint M, |Ψ₄|, press, vel) of chosen `levels`, thinned by
  `stride`, in double or single `precision`, as XDMF + HDF5: one `<name>_<series>.xmf` (a temporal collection)
  and one HDF5 file per output time, each refinement box a uniform block (3DCoRectMesh, ORIGIN_DXDYDZ), so nested,
  moving and merging boxes appear exactly. Written with the pure-Rust HDF5 crate (no new dependency), atomically;
  resumable (a stop and resume writes the same files byte for byte, tested); `nr-run check` reports the disk
  space per output and in total. Works for black-hole and star runs, on the processor and on the GPU (the state
  is copied back at observer steps, as for every observer). Tests read the XDMF as XML and the data back with
  the crate and compare them with the grid; the files were also opened with h5py.
  Also Ψ₄ as a field (`psi4_re`, `psi4_im`: the Weyl parts and tetrad of the wave extraction, equal to it bit for
  bit at grid points, tested on a Teukolsky wave), output restricted to a plane (`plane = "xy"`, `"xz"` or `"yz"`,
  `plane_at`: one layer of points from every box the plane cuts, small enough to write often), the script
  `benchmarks/tools/render_fields.py` (a film and a still of a plane: χ near the black holes and r Re Ψ₄ farther
  out, levels painted coarsest to finest; MP4 through ffmpeg, else GIF or WebP) and the run file
  `studies/orbiting-binary/runs/binary_r1_movie.toml` (the R1 binary's orbital plane every 1 M, about 0.15 GB).
  `Z4cGrid::weyl_at`: the Weyl parts at one point, equal to `weyl_fields` there bit for bit.

### Changed
- The horizon finder and diagnostics are 6–9 times cheaper in processor time, with the same results bit for bit
  (roadmap 3v-f): the grid values they interpolate (γ, K, ∂γ and the 3-Ricci tensor) are computed once per grid
  point and search instead of at every evaluation of the expansion, the real Y_lm of the surface are computed in one
  recurrence per m with tabulated normalisations, and the quadrature nodes are evaluated in parallel. A profile
  showed the search, not the approximate Killing vector, as the cost (AKV and multipoles: 1–3% of a search). A test
  requires the batched harmonics to equal the old ones bit for bit; all reported horizon numbers of Bowen–York and
  Brill–Lindquist (common horizon) cases are identical to before.
- A `horizon` observer for a common horizon searches, after a search that found nothing, only once the punctures'
  separation has fallen below `retry_shrink` (new optional key, e.g. 0.9; off by default, because skipping searches
  can find the first common horizon one output later) times that of the failed search; once found,
  at every output as before. Checkpoints are format 05 (they keep this state); 04 is still read.
- API: `poisson::solve_dirichlet`, `poisson::solve_free_space`, `initial_data::solve_time_symmetric` and
  `initial_data::solve_with_momentum` take a `PoissonMethod` as their last argument.
- Bowen–York puncture data (format-2 run files) are solved with multigrid-preconditioned CG instead of plain CG.
  The solution changes only at the solver tolerance (about 1e-13 relative); format-2 results change at that level.
  The spacetime-pumping study (format 1) keeps plain CG, byte for byte.
- Moving boxes on the GPU (roadmap 3v-e): when a refinement box shifts to follow its puncture,
  `GpuRefinedTree::follow` moves its data on the device (new kernel `rf_shift`: kept points copied, the new layers
  interpolated from the parent exactly as `RefinedTree::shift_box`), and the processor tree gets only the new box
  layout (`RefinedTree::plan_follow`, `RefinedTree::move_layout`). Before, every move downloaded and uploaded
  the whole state (28% of a binary run's time); now only the rare follows in which boxes merge do. Results are
  unchanged, bit for bit (GPU tests GR5, GR6). `RefinedStepper` gains `follow` (by default through the
  processor) and the runner uses it.
- A release integration test (roadmap 6r): `nr-run/tests/release_regression.rs` runs three real simulations end to
  end on the GPU — the R1 binary, the collapse of an unstable neutron star, the head-on collision of two black holes,
  each at coarse resolution, about 3 hours on an RTX 4090 — and compares horizon masses and spins, merger and
  collapse times, densities and radiated energy and angular momentum with the reference values in
  `benchmarks/regression/reference.toml` (each tolerance with its reason). `#[ignore]`d, so `cargo test` skips it;
  `benchmarks/regression/run.sh` runs it and keeps the log; `NR_REGRESSION_RECORD=1` records new references,
  `NR_REGRESSION_CASES` picks cases. Run before every release.
- `nr_run::analyse_waves` (the numbers of `nr-run waves`, whose output is unchanged) and `nr_run::run_format_2` (one
  format-2 run as `nr-run run` does it) for programs and tests.
- Fused RK4 stages on the GPU (roadmap 3v-d): each classical RK4 stage computes the Z4c right-hand side at a
  point and writes that point's next stage and running sum at once (kernels `z4c_rk4_interior`,
  `z4c_rk4_band`), instead of storing the right-hand side and updating in separate kernels. A step moves about
  17 instead of 31 arrays of the state through memory; the arithmetic is the same operations in the same order,
  so results are unchanged, bit for bit (GPU test GP14 against the former path and the processor; GR1–GR6).
  Uniform grids and every level and box of the refinement steppers; the low-storage integrator already worked
  this way. The NewRad band takes the interior right-hand side it needs from a small buffer on the faces of
  the interior (6 n² points). The refinement kernels `rf_set` and `rf_acc_add` are gone.

### Fixed
- A star that collapses to a black hole no longer stops a few M after the horizon forms (study 2: h = 0.25 at
  t = 54–62, h = 0.125 at t = 58.5 with "con2prim failed … D = NaN"). The fluid went bad first, not the spacetime:
  next to the puncture the metric changes by a factor of 10–40 between neighbouring points, a fluid state that is
  slower than light at its point became faster than light in the metric averaged to a face, and the face flux was
  NaN. Hydro-excision, as in AthenaK (Fields et al. 2025, lapse below 0.2) and Thierfelder et al. 2011 (well inside
  the apparent horizon, the same star): once a `horizon` observer has found an apparent horizon, the fluid inside it
  where the lapse is below `[evolution] fluid_excision_lapse` (new key, default 0.2, 0 turns it off), or whose
  primitive recovery fails (reset to the atmosphere as in GR-Athena++), is held at the atmosphere, on the processor
  and the GPU alike (GPU test GF4). Processor reproduction (`collapse_vm005_h025`, 49³): identical bit for bit up to
  the first horizon at t = 41, then completes to t = 80 instead of stopping at t = 54.3. The log and the output
  attribute `fluid_excision` say when it first acts. Runs in which no horizon is found are unchanged bit for bit,
  and checkpoints stay valid (the key enters the checkpoint identity only when given). `Fluid3d` gains `excision_lapse`, `excision_radius`
  and `excised`; `StarStepper` gains `excised` and `set_excision_radius`. The release integration test's star case
  now expects the run to complete; its values after t = 55 are to be recorded again.
- Merged refinement boxes are now large enough for their boxes at any orientation about the new centre. A box
  merged while the black holes were on a diagonal was too small a quarter orbit later, when the same separation lay
  along an axis, and a run stopped with "a box … would leave its parent" (R1 with wider boxes, at t = 65). Runs whose
  boxes merge off an axis now get a somewhat larger merged box, so their results change slightly.

## [0.6.0] — 2026-12-13

Orbiting black-hole binaries: one chain of refinement boxes per black hole, followed and merged on the GPU; every Ψ₄ mode with extrapolation to infinity and the strain; horizon spin with an approximate Killing vector and horizon multipoles. The R1 binary of Brügmann et al. 2008 runs through merger and ringdown at three resolutions and leaves a black hole of mass 0.9515 and spin 0.6875 (catalogue: 0.9516 and 0.6864). Fixed: Bowen–York initial data on refinement boxes depended on the box sizes. Also study plugins (the spacetime-pumping study is now an optional plugin of `nr-run`), the next run's initial data prepared while the GPU evolves, a time-per-phase report, and a policy for run-file formats.

### Added
- `nr-run run` with several files prepares the next file's initial data on the processor while the GPU evolves
  the current one (one file ahead; roadmap 3w-a): for the pumping study the 30–60-minute CTT solve no longer
  leaves the GPU idle. Results are unchanged (a test requires the same bytes as one file after another);
  `--prepare-ahead auto|always|never` (default `auto`: only beside GPU runs). Study plugins opt in with the new,
  optional `StudyPlugin` methods `evolves_on_gpu`, `prepare` and `run_prepared`.
- Horizon spin with an approximate Killing vector and horizon multipoles (`horizon::horizon_akv`): the AKV
  minimises the Killing norm over divergence-free fields φ = ε·Dζ (Cook & Whiting 2007), the surface's 2D
  curvature by the Gauss equation from the interpolated 3-metric, 3-Ricci and the analytic surface; the mass and
  spin multipoles of Ashtekar et al. (2004). The `horizon` observer gains the columns J_akv, lambda_akv, M_2, M_3,
  M_4, J_2, J_3, J_4 after the existing ones. Tests: Schwarzschild (λ → 0 for the three rotations), Bowen–York
  (J = S), Kerr–Schild data (J = Ma, the exact Kerr horizon multipoles at 4th order), and Kerr in sheared
  coordinates, where the coordinate J tips over and the AKV's J stays Ma to 1e-5.
- Study plugins (`numerical_relativity::plugin::StudyPlugin`): a study's crate adds its own run files, runner and
  conversion to `nr-run`. `nr-run` is also a library (`nr_run::main_with(args, plugins)`), so a program with one's
  own study is a few lines; `nr-run plugins` lists those built in. The spacetime-pumping study is the first plugin
  (`--features pump`, results unchanged). A test builds `nr-run` with every plugin feature, so a plugin that is off
  by default cannot stop compiling unnoticed.
- Run-file format policy (guide, "Format versions"): format 1 (the spacetime-pumping study) is frozen, kept for
  reproducing the study; future formats upgrade older files in memory, step by step; a test checks that every
  run file in the repository parses.
- Several refinement boxes per level (`refinement_tree::RefinedTree`, on the GPU `GpuRefinedTree`): in run files
  `[grid] chains_from = k` (levels k.. hold one box per puncture, each following its puncture) and
  `chain_points`; two boxes that would overlap are merged into one. Bit for bit on the GPU (test GR4), and a
  single box per level steps exactly as before. Checkpoint format 04 (stores the box layout; 03 and 02 still
  resume).
- Waveforms (`waveforms`): every Ψ₄ mode (l ≤ l_max) at several radii (run-file observer `waves`, each sphere
  on the finest level that holds it), extrapolation to infinity in retarded time, the strain by fixed-frequency
  integration, radiated energy and angular momentum from the modes; `nr-run waves FILE.h5 --mass M`. The
  head-on collision extrapolates to E_rad = 5.6–5.9·10⁻⁴ M.
- `nr-run check` estimates the GPU memory of refined runs better.
- Time per phase in format-2 refinement runs (evolution, downloads, each observer kind, Ψ₄ flux, checkpoints,
  output, tracking and moving boxes): in the log at the end and as the output attribute `timing`.
- `benchmarks/tools/compare_catalogue.py`: a binary's (2,2) strain against a catalogue waveform (peak amplitude,
  frequencies, mismatch after aligning time and phase).
- Horizon spin: `horizon::horizon_spin` (quasi-local angular momentum, Christodoulou mass, dimensionless spin);
  the `horizon` observer adds the columns J_x, J_y, J_z, M_H and chi.

### Fixed
- Bowen–York data on refined grids (black holes with momenta or spins): every refinement box solved the puncture
  equation with the far-field expansion of only its own source as boundary values, so near a black hole the data
  depended on the box sizes (6·10⁻⁴ in χ between two box sizes in the new test), enough to change a binary's merger
  time by tens of M. Now the coarsest box is solved as before and every finer box with boundary values from its
  parent's solution (`BowenYorkData::solve_with_boundary`, `u_at`); the same test gives 7·10⁻⁶. Brill–Lindquist
  data (no momenta, no spins) were not affected.
- `nr-run waves` with uneven sample times (when the time step does not divide the observer's interval) took
  the first interval as the step for every sample, overestimating the radiated energy; the samples are now
  resampled onto an even grid first (`waveforms::resample_even`, 4-point Lagrange). Runs whose step divides the
  interval are unchanged.

### Changed
- `nr-run` reads the spacetime-pumping study's run files (format 1) only with the cargo feature `pump`
  (`cargo install nr-run --features pump`), so the general tool installs without the study's crate. Format-2
  run files are unaffected; a format-1 file without the feature is refused with this hint. The guide's first
  run is now a neutron star in a format-2 run file.

## [0.5.0] — 2026-12-13

Black holes on the GPU: mesh refinement in GPU kernels, boxes that follow the black holes, every run file on the
GPU, and a horizon finder that catches the common horizon as soon as it forms. Star runs can be perturbed and
searched for a horizon, so a neutron star's collapse to a black hole runs from a run file. The run farm
`nr-farm` joins the published crates.

### Added
- Mesh refinement on the GPU (CUDA and HIP): `numerical_relativity_gpu::refine::GpuRefined`, every level on the
  card, band fill, restriction and Berger–Oliger RK4 in kernels, equal to `Refined` bit for bit, also after moves
  and resumes (tests GR1–GR3); 40–50 times faster than eight processor threads on an RTX 4090 (example
  `refined_speed`).
- Run files: `[evolution] device = "gpu"` for every package kind (flat, punctures, TOV), refined or not, with
  all observers and checkpoints bit for bit.
- Run files: `[grid] follow = k` or `"mean"` and `follow_from`: refined boxes follow a puncture or the punctures'
  mean; `Refined::try_follow` reports a box that would leave its parent as an error.
- Common horizons: `horizon::find_common_horizon` (ellipsoid starts along the punctures' axis), warm starts from
  the last surface, kept in checkpoints; the run-file `horizon` observer without `puncture` searches for the
  common horizon. Found up to the critical separation of Brill–Lindquist data, and from t = 6 at every output in
  the head-on collision.
- Example `h5dump`: prints an HDF5 output as CSV (every series, also numbered ones).
- `Z4cGrid::constraints_in_shell_with`: the constraints with a matter source from outside the grid.
- Star runs: `[initial_data] pressure_factor` and `velocity` (perturbations that start a collapse or a migration),
  and the `horizon` observer (with the rest mass outside the horizon).
- Neutron stars: rest mass of TOV stars (`Tov::rest_mass`), example `tov_sequence` (equilibrium sequence,
  maximum mass, the stable partner of an unstable star).

### Changed
- The horizon finder gives up on a search that stalls and rejects a surface whose expansion is far from zero
  anywhere (max |Θ| > 1), instead of reporting a spurious surface. Checkpoint format NRCKPT03 (adds the horizon
  surface); NRCKPT02 files still resume.
- The fluid's primitive recovery caps the momentum at |S| < τ + D and recovers cold matter near the atmosphere
  (density up to 10⁶ × the atmosphere) without failing; on the processor and the GPU alike. Found by the
  migration of an unstable star, where the surface failed at t = 52.
- Inside a collapse (lapse below 0.2) a failed primitive recovery takes the cold recovery instead of stopping the
  run.
- Star runs: the `constraints` observer includes the fluid as the source (before, it reported the vacuum
  constraints, i.e. the matter itself inside the star).
- TOV initial data: the isotropic radius is integrated as ln(r̄/r), which is regular at the centre. Before, the
  first steps of ln r̄ were off by 10⁻³ and left a kink in ψ⁴ at the central grid point (the Hamiltonian
  constraint there did not converge); global quantities (mass, radii, rest mass) are unchanged to the digits shown.
- GPU fluid errors name the first failing point with its conserved variables and lapse.

### Tested (GPU)
- The survey of 12 December 2026: 29 models from consumer to data-centre cards, every GPU test bit for bit
  (`benchmarks/results/gpu_devices/runpod_survey_20261212.md`).

- `nr-farm` published: a run farm that sends independent runs (code by commit from a git repository) to the
  machines that are free over SSH and brings the results back; Linux and Windows workers, CPU lists and low
  priority for shared machines, dependencies, priorities, cancel, retry and checkpoint migration. Guide chapter
  "Running on several machines". The VPN scripts in `farm/vpn/` take the server name and contact as settings.

## [0.4.0] — 2026-12-12

Neutron stars on the GPU: the perfect fluid in CUDA and HIP, alone or coupled to Z4c, equal to the processor bit
for bit on NVIDIA and AMD cards and about 40 times faster than eight processor threads; `device = "gpu"` for
stars in run files. The AMD Instinct MI300X joins the tested cards.

### Added
- The perfect fluid on the GPU (CUDA and HIP): `GpuFluid` on a fixed spacetime and `GpuFluidZ4c` coupled to Z4c,
  equal to `Fluid3d` and `FluidZ4c` bit for bit (tests GF1, GF2); the coupling goes through the matter interface
  of the Z4c kernels, which are unchanged. Example `tov_oscillation_gpu` (output identical to `tov_oscillation`);
  about 40 times faster than eight processor threads on an RTX 4090.
- Run files: `[evolution] device = "gpu"` evolves a star on the GPU (nr-run), with the same output and
  checkpoints as on the processor, bit for bit (test GF3). The GPU fluid supports the NewRad boundary.

### Tested (GPU)
- AMD Instinct MI300X (rented): all GPU tests, the fluid included, bit for bit; Z4c 6.3 ns per point.

## [0.3.0] — 2026-12-12

Neutron stars and AMD GPUs. A relativistic perfect fluid coupled to Einstein's equations, with TOV stars in run
files, validated against the exact shock tube and the published oscillation frequencies (within 1%); the AMD
backend (HIP), tested bit for bit on a Radeon RX 9070 XT; new cards tested: A100, H100, RTX 5090.

### Added: neutron stars (the perfect fluid)
- A relativistic perfect fluid coupled to Einstein's equations: the Valencia formulation, PLM reconstruction with
  the MC limiter, the HLLE Riemann solver, third-order TVD Runge–Kutta, a Γ-law equation of state, an atmosphere
  (`fluid3d`, with the 1D special-relativistic solver `fluid` for the Riemann tests). The fluid's stress-energy is
  the source of Z4c (`Z4cGrid::set_source`); `FluidZ4c` advances both together. On the processor, one grid level.
- TOV stars: `fluid3d::Tov` (integrated from the centre, isotropic coordinates); in run files
  `[initial_data] kind = "tov"` (k, gamma, rho_c, rho_atm), `[evolution] cowling` (the spacetime fixed), the
  observer `fluid` (t, central and maximum density, rest mass, central lapse); checkpoints, bit-for-bit resume.
- Example `tov_oscillation` and `benchmarks/tools/tov_frequency.py` (the radial modes);
  `benchmarks/tools/srhd_riemann_exact.py` (the exact special-relativistic Riemann solution).
- Validation: the Martí & Müller shock tube against the exact solution; the TOV star in equilibrium, converging
  (central density drift to t = 20: 3.2%, 1.8%, 1.24% at h = 0.5, 0.25, 0.125); the radial F-mode within 1% of
  the mode calculations at the finest grids (spacetime fixed 2.686 kHz against 2.706; coupled 1.472 against 1.458).
  The coupled star with CCZ4 agrees with Z4c (F-mode 1.439 against 1.457 kHz at h = 0.5).
  Guide chapter "Neutron stars: the perfect fluid".

### Changed
- The feature `unstable-fluids` is no longer needed (the fluid code is always built); it remains as an empty
  feature so that existing build commands keep working.

### Tested (GPU)
- Rented data-centre and new cards (roadmap 3z), all GP tests passing bit for bit: A100 SXM 80 GB, H100 SXM
  80 GB, RTX 5090. Z4c right-hand side, n = 149: 8.8, 4.6 and 9.4 ns per point. New script
  `gpu/test_on_cuda.sh` for Linux machines with an NVIDIA driver (fetches NVRTC if missing).

### Added: AMD GPUs
- The HIP backend (`numerical-relativity-gpu`, feature `hip`): the same kernels on AMD cards through ROCm, the
  runtime and hipRTC loaded at run time (the crate still builds without ROCm). Tested on a Radeon RX 9070 XT
  (RDNA4, Ubuntu 26.04, ROCm 7.1 from the Ubuntu archive): all GP tests bit for bit against the processor.
  Script `gpu/test_on_amd.sh`.

### Fixed (GPU)
- HIP: the low-storage Runge–Kutta stage was corrupted on AMD because a non-inlined device function overflowed
  the default stack without an error; the function is inlined now (CUDA results unchanged, re-tested).

## [0.2.2] — 2026-12-12

All five crates; no code changes.

### Fixed
- The links in the README on the crates.io pages (to the changelog, the study, the benchmarks and the citation
  file) gave 404: crates.io resolves relative links against each crate's folder. They are absolute now.

## [0.2.1] — 2026-12-12

Only `numerical-relativity-gpu` changes; the other crates stay at 0.2.0 and pick it up automatically.

### Fixed
- GPU (CUDA): a card newer than the loaded NVRTC library failed to compile its kernels, e.g. every RTX 50-series
  card (Blackwell, sm_120) with NVRTC 12.4 ("invalid value for --gpu-architecture"). The backend now falls back
  to the newest architecture NVRTC knows, and the driver translates the code for the card. Results are unchanged
  bit for bit: all GPU tests pass on an RTX 5090 with NVRTC 12.4 (fallback) and 12.8 (native).

## [0.2.0] — 2026-12-12

Standard benchmarks with CCZ4 as an option next to Z4c, black holes (punctures, horizons, a head-on collision), fixed mesh refinement on the CPU, and run-file format 2 with HDF5 output.

### Added
- **Standard benchmarks**: the "Apples with Apples" testbeds (robust stability, linear wave, gauge
  wave) in `numerical_relativity::testbeds` and `nr-run testbed`; periodic boxes of any shape
  (`Z4cGrid::new_box`) and a whole-box constraint monitor (`periodic_constraints`).
- **Black holes**: Brill–Lindquist and Bowen–York puncture data (`punctures`), an apparent-horizon
  finder (`horizon`), `CHI_FLOOR` for punctures (CPU and GPU), constraints in a shell.
- **Fixed mesh refinement** (`refinement`, CPU): nested levels, Berger–Oliger RK4; levels move in whole
  parent cells (`shift_level`, `follow`) and punctures are tracked along −β (`track`).
- **Built-in scalar field** (`matter::ScalarField`; on the GPU via `numerical_relativity_gpu::SCALAR_FIELD_CUDA`,
  bit for bit).
- Examples `schwarzschild_puncture`, `schwarzschild_refined`, `head_on`.
- **Harmonic shift** (`Z4cParams::harmonic_shift`, `Shift::Harmonic`; CPU and GPU) and the shifted gauge
  wave testbed (`shifted-gauge-wave-A`), converging at 4th order.
- **Gowdy testbeds** (`gowdy-expanding` with the exact lapse prescribed, `gowdy-collapsing` with
  harmonic slicing): all "Apples with Apples" tests of the 2004 specification now run.
- **CCZ4 and Z4cc** as options next to Z4c (`Z4cParams::scheme`, run-file `[gauge] scheme`,
  `nr-run testbed --scheme`), with matter, on CPU and GPU (bit for bit). Where the Z4 constraints hold they
  equal Z4c to round-off; they damp the constraints at the damped-Z4 rates. With the comparison paper's
  dissipation, damped CCZ4 passes the strong gauge wave to t = 1000.
- Gamma driver with coefficient 1 (`Z4cParams::driver_unit`; testbed gauge `puncture-ch`).
- Stress-energy from outside for matter evolved by its own scheme (`Z4cGrid::set_source`), and the
  lapse and shift with derivatives at a point (`Z4cGrid::gauge_with_derivatives`).
- GPU: the CUDA interface behind one module (`device`); `NR_REQUIRE_GPU=1` turns a missing GPU into an
  error instead of skipped tests; tested on Windows 11 as well as Linux (`gpu/test_on_windows.ps1`); a
  table of supported GPUs (`gpu/devices.json`).

### Added (run files)
- **Run-file format 2** (`runfile`, `runner`): grids and centred refinement levels, flat and puncture
  initial data, gauge, evolution and observers (constraints, ADM, horizon, track, Ψ₄), with output to one
  HDF5 file (`output::RunOutput`, pure-Rust `hdf5-pure`). `nr-run check|run` read both formats.
  Checkpoints every 15 minutes; a resumed run equals an uninterrupted one bit for bit.

### Fixed
- `spin_weighted_ylm` had the wrong sign for odd m (review B8); now the Goldberg sum, tested
  against the closed forms of all ₋₂Y₂m.

### Changed
- **Breaking:** `Z4cParams` has new fields `harmonic_shift`, `driver_unit` and `scheme`; `Shift` a new
  variant `Harmonic`.
- Repository layout: study 1 (crate `numerical-relativity-pump`) in `studies/spacetime-pumping/`,
  package benchmarks in `benchmarks/`.

## [0.1.0] — 2026-12-11

The first release, published on crates.io.

### Added
- **Crates renamed** for publication: `numerical-relativity` (core), `numerical-relativity-gpu`,
  `numerical-relativity-pump`, `numerical-relativity-tensor`; new `nr-run` (the program).
- **`Matter` trait** (stress-energy and evolution on the curved slice); Maxwell built in.
  User matter runs on the CPU and, with `GpuMatter` (CUDA device functions), on the GPU,
  in-core and out-of-core; `verify_matter` checks CUDA against Rust.
- **`Simulation`** with `Evolver` (CPU and GPU, in-core and out-of-core, Z4c and linear)
  and `Observer` traits; checkpoints store the configuration and refuse a mismatch.
- **Constraint monitor**: Hamiltonian and momentum constraints and the Komar-identity
  residual (`Z4cGrid::constraints`, `ConstraintNorms`).
- **TOML run files** (format 1) and `nr-run run | check | convert`; older `key = value`
  files are read and converted losslessly. `harmonic` slicing selectable.
- **Provenance** file per result (version, git commit, run file); atomic writes.
- `jacobian_fd4` (4th-order finite-difference Jacobian) in the tensor crate.
- `LICENSE`, `LICENSE-MIT` and `LICENSE-APACHE`: dual licence MIT OR Apache-2.0.
- `README.md`, `CITATION.cff`, this changelog.
- Out-of-core GPU evolution, emitter-focused pump trains, Komar and Killing-defect storage.

### Changed
- Checkpoints (version 3) are removed only after the results are written.
- The default build uses **stable** Rust, the tensor crate included. The earlier ADM evolution, Newton solver and
  Enzyme residuals moved from `solver` into a separate, unpublished `legacy` crate, so
  `solver` no longer depends on `tensor-core`. `tensor-core` and `legacy` need nightly
  with Enzyme; production uses neither.
- Shared package metadata (licence, repository, homepage, keywords) in the workspace.
- `phase_d --check` refuses emitter-focused trains that do not fit the box, and exits
  non-zero on any failure.
