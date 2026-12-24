# Reproduction: a magnetised binary neutron-star merger with neutrinos (Wen et al. 2026, model 0000)

**Question.** Two non-spinning neutron stars of 1.35 M☉ each, described by a hot nuclear equation of state (APRLDP),
threaded by a strong confined magnetic field and cooled by neutrinos, merge into a long-lived remnant that winds up
its field and drives a polar outflow. Does the software reproduce what Wen, Kalinani, Chabanov, Campanelli, Ciolfi &
Zlochower 2026 find for this binary with the Einstein Toolkit (IllinoisGRMHD, THC_M1, Z4c) on a supercomputer: the
merger time, the remnant's gravitational-wave frequency f₂, the amplification of the field, the neutrino
luminosities, and later the outflow and the ejecta? Purpose: the frontier reproduction of release 0.10 and its **release
gate** (decision D23): the coarse run must show the paper's results (the criteria are below) before the medium and
fine runs are started; those come afterwards, never in parallel with it. The reproduction runs on one RTX 4090 with 128 GB
of RAM (commodity hardware), which the announcement is to say (the Author, 14 Dec 2026). Each reproduction is offered
freely to the paper's authors (D16).

**Status (20 Dec 2026): the release gate FAILED on two of five criteria.** The coarse run (369 m) has been judged on the
whole run, 29.4 ms after the merger: G1, G3 and G5 pass, **G2 and G4 failed**. The magnetised-star test
made to explain G4 failed its own rule, fixed beforehand. See [What failed](#what-failed-known-limitations-of-release-010).
The inputs (`data_recipe/`: the table, and FUKA 3.0's resolution-11 solution of the binary) are made; the medium and
fine runs of the binary have not been started.

## What failed: known limitations of release 0.10

The release's reproduction test is the coarse run (finest spacing 369 m; the paper's are 223 m and 177 m) of model
0000 of Wen et al. 2026, arXiv:2605.30548: two neutron stars of 1.35 M☉ with a nuclear table, magnetic fields and
neutrinos. The five criteria were fixed before the run. They are judged on the whole run, to 29.4 ms
after the merger. The run was made with a development build (git 381255d), not with the released code;
that build still used the `minmod` prolongation on refined grids.

| | Criterion | Found | Result |
|---|---|---|---|
| G1 | stable, no horizon, constraints bounded | so to the end of the window | pass |
| G2 | merger at 17.6 ± 0.5 ms, after 5–6 orbits | 18.85 ms, 6.8 orbits | **FAILED** |
| G3 | f₂ = 2.84 ± 0.10 kHz | 2.828 kHz | pass |
| G4 | magnetic energy grows at least ×4 within 3 ms of the merger, to 0.7–6 × 10⁵⁰ erg at 4 ms | ×2.8; 1.2 × 10⁴⁹ erg | **FAILED** |
| G5 | neutrino luminosity within a factor 2 of the paper's at 10 and 25 ms; the species in the paper's order at the end | 3.5 × 10⁵³ erg/s at 10 ms (paper 3–4 × 10⁵³), 2.25 × 10⁵³ at 25 ms (2.5 × 10⁵³); the paper's order | pass |

- **G2, the merger is late, mostly because the grid is coarse.** A run at 295 m merges about 1 ms earlier: at 18.03 ms, inside
  the mark, but after 6.65 orbits, where fewer than 6.5 are required, so G2 still fails, narrowly
  (`results/g2_stageB/README.md`). In the paper, too, the lower of its two resolutions merges later.
- **G4, the magnetic energy is wrong in growth and in size.** It falls 6.6 times during the inspiral, where the paper's
  stays nearly constant, and at 4 ms after the merger it is about 6 times below the lower end of the accepted range.
  No error has been found in the code; that is not proof that there is none.
- **The follow-up test failed as well.** A single magnetised star at rest, on two grids, was to show that the loss
  shrinks with resolution at an order of at least 1.5. At 2.5 ms it lost 24.2 % (369 m) and 21.5 % (221 m): order 0.22.
  By the rule fixed before the runs this means "suspect the code". The diagnosis made since
  ([`results/emag_diagnosis/README.md`](results/emag_diagnosis/README.md)) finds two causes for most of this loss: work, because the
  initial field is not in balance with the star and its force sets the matter in motion, and numerical diffusion at
  the start, which does converge. The rule had assumed there would be no such work.
  Two further runs (23 December 2026, [`results/magnetised_star/README.md`](results/magnetised_star/README.md)) with the field 100 times weaker and nothing else changed but the end time lose 11.3 % and 1.7 %, order 3.7: **shown**, the scheme's own loss converges on the check's own grids.
  **Likely**, the remaining 12.9 % and 19.8 % are the field's work on the star (measured directly to 1 ms only). **Open:** that measurement at 2.5 ms. The check stays failed, and G4 stays failed and unexplained.
- **A fault at the outer boundary, found on the way.** With `a_outer = "extrapolate"` (the default, which all runs here use) and with `"fixed"`, waves of the gauge that reach the boundary of level 0 leave a spurious magnetic field there. The star's check is not touched (light needs longer than
  the run to get there and back). In the magnetised binaries of this study the spurious field is seen, but the energies are not affected at any
  level quoted here: in `bns_apr_0000_coarse`, to t = 9800, everything beyond |x| = 800 holds at most 1.4 × 10⁻⁷ of the magnetic energy (estimated from two planes), and in the run with the cut-off 0.04, to t = 4800, far less. So the fault does not
  explain G4. A longer run, or one with more matter at the boundary, has not been examined. `a_outer = "gradient"` makes no such field (the same README); no binary has been run with it.
- **Our initial field is not the paper's.** With the cut-off in the paper's text (0.4 of the largest pressure) and its
  stated energy, our field peaks at 5.2 × 10¹⁶ G; the paper states 3.6 × 10¹⁶ G. In our set-up a cut-off of 0.04
  gives 3.6 × 10¹⁶ G. It has **not** been shown that this cut-off makes G4 pass: that run was
  started on 20 December 2026 and has no result yet.
- **The single star with the cut-off 0.04** (the same two grids, 369 m and 221 m; peak field at t = 0: 3.6 × 10¹⁶ G on
  both) lost 6.5 % and 7.1 % of its magnetic energy by 2.5 ms, where 0.4 gave 24.2 % and 21.5 %. That meets the
  condition set before the runs for this release (at most 12 % and 11 %, and the paper's peak field within 5 %). The
  loss does **not** shrink with resolution here either: the finer grid loses slightly more. It is smaller, not gone,
  and it says nothing yet about the binary (`verification/frontier-bns/results/emag_pcut004/`).

What this means for you: the magnetic-field module passes its tests against exact solutions, but its one full
comparison with a published magnetised merger failed. Do not rely on the magnetic energy of a merger computed with
this release.

The measurements: [`results/gate_t6720/`](results/gate_t6720/README.md) (the gate),
[`results/emag_diagnosis/`](results/emag_diagnosis/README.md) (where the single star's magnetic energy goes). The
criteria are in [The gate for the coarse run](#the-gate-for-the-coarse-run-d23), the single star's rule in
[Magnetised-star convergence test](#magnetised-star-convergence-test-g4-code-or-resolution-d26). On 20 December 2026 the
Author decided that 0.10 may be published with G2 and G4 stated as failed, a departure from the single star's rule, if the
stars with the cut-off 0.04 behave as laid down beforehand (at 2.5 ms a loss of at most 0.12 at 369 m and 0.11 at 221 m;
a peak field of 3.6 × 10¹⁶ G within 5 % on both). The binary is run again afterwards.

## The paper

Wen, Kalinani, Chabanov, Campanelli, Ciolfi & Zlochower 2026, *Magnetic Eruption and Nucleosynthesis in GRνMHD
Simulations of Spinning Neutron Star Mergers*, arXiv:2605.30548v2 (read in its TeX source, 18 Dec 2026). Three
equal-mass binaries: non-spinning ("00"), spins aligned (↑↑) and antialigned (↓↓) with χ = ±0.43. We reproduce 00.
Section numbers are the paper's (II = Techniques, III = Results, IV = Summary, A–C = appendices); "read from Fig. N"
marks a number we took from a figure, not from the text.

### Its setup

| What | The paper | Source |
|---|---|---|
| Matter | IllinoisGRMHD with tabulated EOS support: PPM, HLL, the recoveries of Palenzuela et al. 2015 and Newman & Hamlin 2014, vector potential in the generalized Lorenz gauge | sec. II.1 |
| Neutrinos | THC_M1: energy-integrated (gray) M1, ν_e, ν̄_e and one heavy species ν_x (μ and τ neutrinos and antineutrinos together), all nonlinear matter terms, implicit sources; WeakRates; Kreiss–Oliger dissipation added where odd–even decoupling is detected | sec. II.1 |
| Spacetime | Z4c (CTGamma) | sec. II.1 |
| Time stepping | RK4 for spacetime and GRMHD, a separate second-order semi-implicit step for M1; CFL 0.35 | sec. II.1 |
| EOS | APRLDP (Akmal et al. 1998; Schneider et al. 2019); table made with SROEOS, ρ 113 … 1.05×10¹⁶ g/cm³, T 7.3×10⁻⁴ … 251 MeV, Y_e 0.005 … 0.655, extended to 10⁻³ g/cm³ with the Timmes EOS (Hayashi et al. 2022's method); trapped photons ε_rad = 4σT⁴/(cρ) | sec. II.2, II.3.1, eq. 5 |
| Initial data | FUKA; constant temperature T = 0.01 MeV, β-equilibrated slice of the 3D table; gravitational mass 1.35 M☉ each; 00 and ↑↑ at a coordinate separation of 45 km (↓↓ at 55 km). FUKA's resolution, stages and eccentricity reduction are not stated | sec. II.2 |
| Magnetic field | at t = 0, A_φ = A_b R² max(P − P_cut, 0)², R the cylindrical radius about each star's centre of mass, P_cut = 0.4 max(P); E_mag = 2.5×10⁴⁹ erg, B_max = 3.6×10¹⁶ G; the low-resolution run started with 5×10⁴⁹ erg | sec. II.2, eqs. 2–3; app. B |
| Grid | Carpet, [−51 500, 51 500]² × [0, 51 500] km, reflection symmetry across z = 0; 12 levels, each spacing halved; finest Δx = 177 m (standard resolution, SR), 223 m (low, LR; 00 only); two refinement centres follow the stars and are replaced by one at the origin once the stars are 13.3 km apart. After the merger the three finest levels reach about ±32, ±63 and ±111 km (read from Fig. 9) | sec. II.3, Fig. 9 |
| Atmosphere | ρ_atm = ρ* within r* and ρ*(r*/r)^6 beyond, never below the table's lowest density, ρ* = 6.17×10⁴ g/cm³, r* = 74 km; T_atm = T*(r*/r)^0.4, never below the table's lowest, T* = 0.01 MeV | sec. II.3.1, eqs. 4, 6 |
| Gauge | not stated | |
| Evolution | 00 to 63 ms after the merger (SR), LR to 24 ms after; the merger is the time of the largest strain | sec. III.A; app. B |
| Analysis | detector sphere at R_D = 740 km, (n_θ, n_φ) = (55, 96): unbound matter by the Bernoulli criterion −h u_t > h_∞ (h_∞ the table's least enthalpy, ≈ 1), Poynting and neutrino fluxes, Ψ₄ modes (strain by fixed-frequency integration); 96 000 tracers placed in the stars at t = 0; SkyNet for the nucleosynthesis | app. A |
| Known defect | "Y_e values were erroneously capped at 0.5 in the simulation domain" | sec. III.E |

### Its results for model 00, to compare with

| Quantity | The paper (00) | Source |
|---|---|---|
| Inspiral | "∼5–6 orbits, or 17.5–20.4 ms" over the three runs; ↑↑ 2.8 ms and ↓↓ 1.5 ms longer than 00, so 00 is the shortest: **17.5–17.6 ms** from t = 0 to the merger | sec. III.A |
| The same, from the strain | SR's largest strain at ≈ 20.1 ms detector time (Fig. 22, read), less R_D/c = 2.47 ms: ≈ 17.6 ms; LR merges 0.13 ms later than SR | Fig. 22; app. B |
| Strain amplitude | R_D h₊²² peaks at about 0.65 at the merger (read from Fig. 3; the units of R_D h are not stated) | Fig. 3 |
| f₂ | **≈ 2.84 kHz** (read from Fig. 4; the text gives only the range over the three runs, 2.688 kHz (↓↓) to 2.878 kHz (↑↑), and says 00's f₂ peak is the highest); spectrum of all l = 2, 3 modes over t − t_merge ∈ [0.5, 28] ms; LR's f₂ is 35 Hz higher ("the approximate uncertainty in f₂ due to resolution") | sec. III.B, Fig. 5; app. B, Fig. 16 |
| f₁ | ≈ 1.42 kHz (read from Fig. 4; the text: 1.359 (↓↓) to 1.461 (↑↑) kHz); not present at LR, "hinting that the physics behind the f₁ peak is not fully resolved" | sec. III.B; app. B |
| Remnant | long-lived: no collapse in the 63 ms simulated after the merger | sec. III.A, IV |
| Field, first 2 ms | the Kelvin–Helmholtz phase raises E_mag "by an order of magnitude until saturating near 2×10⁵⁰ erg" in ∼2 ms | sec. III.C.1, Fig. 5 |
| Field, winding | E_mag ∝ t² from linear winding; about 1×10⁵¹ erg at 15 ms and 3×10⁵¹ erg at 25 ms after the merger (SR; LR about twice that), read from Fig. 23; saturation at **7.36×10⁵¹ erg** | sec. III.C.2, Figs. 6, 23 |
| Remnant structure | cold core T ∼ 5–10 MeV, the temperature largest at R ≈ 8 km; ρ_max/ρ_max(0) peaks at about 1.3 about 0.25 ms after the merger (read from Fig. 5) | sec. III.C.1, Figs. 5, 16 |
| Eruption | the eruption phase starts at **13 ms**, the steady state at **24.5 ms** after the merger (polar Ṁ_ej ×∼10, L_EM ×≳100 at 740 km); LR erupts at about the same time; the funnel fully Parker-unstable at 50 ms | sec. III.C.4, Fig. 10; app. B |
| Outflow | polar v^r ∼ 0.4–0.5, β⁻¹ ∼ 1–10 in the polar wind; b²/2ρ ≲ 1; terminal Lorentz factor μ ∼ O(1) | sec. III.A, III.C.4, Fig. 14 |
| Neutrinos at 740 km | total about 3–4×10⁵³ erg/s at its peak within 10 ms, about 2.5×10⁵³ erg/s at 30 ms (read from Fig. 15; L_νx there is one heavy species, the total counts it four times); at the end L_ν̄e > L_νe > L_νx; R_νe > R_ν̄e > R_νx | sec. III.D, Figs. 11, 12 |
| Ejecta (to the end, 63 ms) | equatorial 5.03×10⁻³ M☉, ⟨Y_e⟩ 0.32, ⟨v_∞⟩ 0.13 c, ⟨s⟩ 16.2; polar 4.37×10⁻³ M☉, 0.47, 0.25 c, 29.2 | Table I |
| Ejecta by Y_e | Y_e ≤ 0.25: 1.37×10⁻³ M☉; Y_e ≥ 0.49: 2.38×10⁻³ M☉; α 1.58×10⁻³, ⁵⁶Ni 0.20×10⁻³ M☉ (SkyNet, at 10 s) | Table III |
| Unbound tracers | 1556, of them 443 polar | Table II |

## What we match and where we deviate

Matched: the EOS model and table recipe, the initial data's physics (FUKA, 1.35 + 1.35 M☉ gravitational, 45 km,
T = 0.01 MeV in β-equilibrium, non-spinning), the field's form and energy, the matter numerics (PPM, HLLE, Palenzuela
et al.'s recovery, the vector potential in the generalized Lorenz gauge, IllinoisGRMHD's limits), the neutrinos
(gray M1 after THC_M1, three species, Minerbo closure, the second blackbody), Z4c, ρ* and r*, T*, the detector radius
for the luminosities (740 km), the Bernoulli criterion, the time of merger as the largest strain.

Deviations, and why:

1. **Resolution and boxes.** The RTX 4090 holds the coarse run only (memory below). Coarse is 0.25 (369 m), coarser
   than the paper's LR (223 m); medium is 0.15 (221 m, the LR grid within 0.7 %), fine 0.12 (177 m, SR). Our finest
   boxes are smaller than the paper's: one box of half-width 8.5–8.7 (13 km) per star, following it, inside a common
   region of half-width about 25 (37 km); after the merger the two become one box of half-width 17–17.4 (25–26 km)
   where the paper's finest level reaches about ±32 km (Fig. 9). The boxes merge when they touch (separation 17–17.4,
   25 km), not at 13.3 km.
2. **No reflection symmetry**: the whole space is evolved (the paper keeps z ≥ 0 and notes that the symmetry may
   impose structure on the field, sec. II.2). The outer boundary is at 983–1229 (1450–1810 km), not 51 500 km: the
   ejecta front, which the paper follows to ∼10⁴ km (sec. III.C.4), leaves our grid some 10–20 ms after the merger
   (at 0.3–0.5 c).
3. **Time stepping.** The fluid, the field and M1 take the cell-centred fluid's third-order TVD Runge–Kutta step with
   Berger–Colella refluxing (Courant 0.25), the spacetime RK4; the paper takes RK4 on Carpet's vertex grids with CFL
   0.35, and a second-order semi-implicit step for M1.
4. **The atmosphere** is the paper's (eqs. 4 and 6): `profile = { r0 = 50.11, power = 6.0 }`, `rho_floor = "table"`,
   `temperature_power = 0.4`. Our table has no Timmes extension (it ends at 114 g/cm³; the extension is
   `data_recipe/README.md`, "The low-density extension", not yet scripted), so the floor stops at 114 g/cm³ from
   211 km on where the paper's continues to 10⁻³ g/cm³ (at 740 km: 114 against the paper's 6×10⁻² g/cm³); the
   temperature reaches the table's lowest only beyond the grid.
5. *(was: the atmosphere's temperature; now as the paper's, deviation 4.)*
6. **The recovery** has no Newman & Hamlin fallback (the cold recovery takes its place; the magnetic-field chapter,
   "Not yet"); a failed low-density recovery is reset to the atmosphere (`keep_density` is not available with the
   field).
7. **Y_e is not capped at 0.5** (the paper's was, by mistake, sec. III.E), so our polar Y_e may exceed theirs; compare
   ⟨Y_e⟩ and the proton-rich mass with that in mind (the roadmap: "ejecta by region (with Ye not capped at 0.5)").
8. **Neutrino output**: luminosities through coordinate spheres, not redshifted; our ν_x is all four heavy species
   (the paper plots one, Fig. 15). The radiation starts at zero (the paper doesn't say).
9. **No detector sphere for the ejecta or the Poynting flux.** Ejecta come from 10 000 tracers placed by rest mass
   (the paper: 96 000 by density, Table II, app. A.3), with the Bernoulli criterion −h u_t > 1; the polar/equatorial
   split from the tracers' angle. The eruption (sec. III.C.4) is to be seen in E_mag, b² in the meridional plane and
   the polar tracers' unbound rate; L_EM is not measured.
10. **Waves** are extracted at r = 100–300 (148–443 km) and extrapolated with `roemer waves`, not at 740 km; at
    r = 100 the coarse run has about 18 points per wavelength of f₂, at 300 about 4.
11. **Gauge** (not stated in the paper): the binary neutron-star reproduction's Z4c damping κ₁ = 0.02, κ₂ = 0, dissipation 0.5; the Gamma driver's
    η = 0.2 in all three files (η·Δt ≤ 2 on the coarsest level, which `roemer check` enforces).
12. **Initial data** from FUKA 3.0 at resolution 11 with its default stages (eccentricity reduction included); the
    paper states neither. The field's amplitude is set from E_mag on our grid (`e_mag`), so B_max will differ from
    3.6×10¹⁶ G on the coarse grid; all three files keep 2.5×10⁴⁹ erg (the paper's LR used 5×10⁴⁹, app. B, which
    matters when our medium run is compared with LR in Figs. 22–25).
13. **Nucleosynthesis** (SkyNet, Table III, Fig. 21) is outside the software; the tracers' ρ, ε (T), Y_e histories
    are what it would need.

## The gate for the coarse run (D23)

The coarse run has shown the paper's results, and the medium and fine runs may start, when all of these hold:

| | Criterion | The paper's value |
|---|---|---|
| G1 | The run reaches t = 9800 (48.3 ms, about 30 ms after the merger) without failure; no apparent horizon; H_rms on the common region bounded (no secular growth after the merger) | long-lived remnant (sec. III.A, IV) |
| G2 | Merger (largest \|h²²\|, extrapolated) at 17.6 ± 0.5 ms after t = 0, after 5–6 orbits | 17.5–17.6 ms (sec. III.A; Fig. 22) |
| G3 | f₂ = 2.84 ± 0.10 kHz from the l = 2, 3 modes over t − t_merge ∈ [0.5, 28] ms (characteristic strain 2f\|h̃(f)\|, as Fig. 4) | ≈ 2.84 kHz (Fig. 4); LR +35 Hz (app. B) |
| G4 | E_mag grows by at least ×4 within 3 ms of the merger, to 0.7–6×10⁵⁰ erg at 4 ms after it, and keeps growing to 15 ms | ×10 to ≈ 2×10⁵⁰ erg in ∼2 ms; ≈ 10⁵¹ erg at 15 ms (sec. III.C.1–2; Figs. 5, 23) |
| G5 | Neutrino luminosity through r = 501 (740 km), total within a factor 2 of the paper's at 10 and 25 ms after the merger, and L_ν̄e > L_νe > L_νx/4 at the end | ≈ 3–4×10⁵³ and ≈ 2.5×10⁵³ erg/s (Fig. 15) |

The tolerances are set before the run, wider than the paper's own SR–LR differences (0.13 ms, 35 Hz) because the
coarse grid is 1.7 times coarser than LR. Compared but not gating (they need the finer runs or a longer evolution):
the eruption at 13 ms and the steady state at 24.5 ms, the remnant's temperature profile, the dynamical ejecta before
24 ms (Fig. 25), Table I's ejecta (to 63 ms), the saturation of E_mag at 7.36×10⁵¹ erg, f₁. If a criterion fails, the
cause is looked for before anything finer runs (D23).

## The grids

Finest spacing in units of G M☉/c² = 1.4766 km. Memory from `roemer check` (without M1, see below) plus M1's 33
values per cell and its work space (about 130 values per cell of the largest box, the neutrinos chapter); the box
after the merger follows from the merging rule (a cube holding both chains at any orientation: twice a chain box's
half-width).

| | coarse | medium | fine |
|---|---|---|---|
| file | `runs/bns_apr_0000_coarse.toml` | `runs/bns_apr_0000_medium.toml` | `runs/bns_apr_0000_fine.toml` |
| finest spacing | 0.25 (369 m) | 0.15 (221 m; paper LR 223 m) | 0.12 (177 m; paper SR) |
| levels, coarsest spacing | 8, 32 | 9, 38.4 | 9, 30.72 |
| outer boundary (half-width) | 1024 (1512 km) | 1228.8 (1814 km) | 983 (1452 km) |
| common region | 105³, half-width 26 | 169³, 25.2 | 209³, 24.96 |
| chain box per star | 69³, half-width 8.5 | 117³, 8.7 | 145³, 8.64 |
| after the merger, finest box | 137³, half-width 17 | 233³, 17.4 | 289³, 17.28 |
| points at the start, after the merger | 3.46 M, 5.38 M | 9.95 M, 19.4 M | 17.1 M, 35.2 M |
| GPU memory at the start (`roemer check` 11.5, 34.4, 60.0 GB without M1) | 12.4–13.6 GB | 37–42 GB | 65–74 GB |
| GPU memory after the merger | 19.3–22 GB | 72–85 GB | 132–158 GB |
| points `roemer fuka-points` writes | 5.99 M (144 MB) | | |
| finest-level steps to t = 9800 | 156 800 | 261 333 | 326 667 |
| GPU time (estimate) | 8 h × (2–4): 15–30 h | 58 h × (2–4) on a card that holds it | 137 h × (2–4) |
| where | the RTX 4090 (24 GiB = 25.8 GB) | not the 4090: see below | not the 4090 |

**The RTX 4090.** Corrected on 23 December 2026: the coarse file fits up to the merger only. **Measured:** on 19 December the coarse run stopped on this card three
times at t = 2792, out of memory, at the step in which the stars' finest boxes merge (16.4 GB before); it was finished on a rented H100 with 80 GB. **Computed** (`roemer check` since its repair of 23 December): 33.9 GB after the
merger, 34.3 GB while the old boxes still exist, as the merged box is made up to 169³ to hold both boxes at any orientation, not 137³ as this file and `check` said before.
Pooling the work arrays (RAM expansion) does not bring it under 24 GiB either: about 25.5 GB with every box in host memory. No measured figure of the memory after the merger on the H100 is on record here. The rows "after the merger" of the table above are the old
estimates, too small in all three columns. The medium and fine files do not fit either:
133 GB and 239 GB after the merger by the repaired count (merged boxes of up to 285³ and 349³). RAM expansion
(`[device] ram_expansion = "auto"`) moves the coarse boxes to host
memory, which does not help when the finest box is the large one; whether streaming the finest boxes too
(every box can live on the host, GR34) is fast enough has not been measured. So, after the gate: medium on a
card with 141 GB, narrowly (with the work arrays pooled there is more room), or on several cards; fine on several cards only; each rental with a price and cost cap approved by the Author (D23).

**Time estimate.** As in the binary neutron-star reproduction: the 4090 runs Z4c with the fluid at about 68 ns per point per step; counting every
level's points times its steps (each level twice its parent's), with the merged box from 17.6 ms on, gives 8, 58 and
137 hours. The field, M1 (an implicit 4 × 4 solve per species per cell per substep) and the table's interpolation add
to that by a factor not yet measured, guessed at 2–4; the first steps of the coarse run replace the guess.

**Observers** (every file): `track`, `fluid`, `magnetic` (E_mag, B_max) and `neutrinos` (luminosities through
r = 100 and 501.1, 148 and 740 km) every coarse step; `waves` (l ≤ 4 at r = 100, 150, 200, 300) every coarse step;
`constraints` on the common region; `horizon` about the centre every 96 (a collapse would fail G1); `tracers` (10 000
by rest mass, Bernoulli); `fields` ρ and b² in the planes z = 0 and y = 0 every 48 (0.24 ms), for the visualisations of the
merger and of the polar outflow.

## Before the coarse run

1. *Done (18 Dec 2026):* `[neutrinos]` with FUKA data and a table (processor test and GR33, emulated).
2. *Done (18 Dec 2026):* the atmosphere's lower bound and T_atm's fall-off (`rho_floor`, `temperature_power`, processor
   and GPU); the files take power 6.
3. **The GPU tests of the field, the table and M1 on the card** (GF16–GF25, GR23–GR27 have run only emulated, the
   chapters' "on the card still to run").
4. The star centres from `fuka-export-v3 --centres` into the run file (the files hold ±15.2374, 22.5 km, the values
   before eccentricity reduction).
5. *Done (18 Dec 2026):* `roemer check` describes a field set by `e_mag`.

## FUKA's tabulated cold slice: the nearest node, not the left one (found 18 Dec 2026)

The import's EOS check (`solver/src/fuka.rs`, `eos_mismatch`) first refused the coarse data at `eos_tolerance =
0.01`: FUKA's pressure differed from the table's cold slice by up to 4.3 % (and Y_e by 1.8×10⁻³) at ρ ≈
1.02–1.10×10¹⁴ g/cm³, just below the crust–core kink of the APRLDP table at its density node 1.1437×10¹⁴ g/cm³.

*Where.* GRHayL (`samueltootle/GRHayL`, branch `additional_eos_tools` at 3ffdd51), file
`GRHayL/EOS/Tabulated/NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T.c`: `find_left_index_uniform_array`
returns `(x - x_arr[0]) / (x_arr[1] - x_arr[0]) + 0.5`, the *nearest* density node, not the left one. It serves
`NRPyEOS_tabulated_compute_P_from_rho`, `_Ye_from_rho` and `_dP_drho_from_rho` (not `_eps_from_rho`, which
bisects). FUKA 3.0's `grhayl_eos_tabulated` takes p from it, and our `tools/fuka-export` takes Y_e from it.

*Why.* In the upper half of each density cell `linterp` then uses the next cell's line, extrapolated backwards over
up to half a cell. Where the slice is smooth this is invisible; at the crust–core kink it gives the 4.3 % in p and
1.8×10⁻³ in Y_e.

*Effect on the initial data.* The affected layer is 40 m thick, at r ≈ 11.41–11.45 km in each star, and holds
2.9×10⁻³ of the baryon mass; the mass-weighted |Δp/p| over the stars is 2×10⁻⁴, a displacement of 9 m equivalent,
against the coarse grid's 369 m spacing. FUKA's own TOV star changes by ΔM = 2×10⁻⁵ and ΔR = 0.3 m with the lookup
corrected. The evolution starts on its own EOS: the import replaces each point's pressure by the table's cold
pressure at its density, and the cells take Y_e of the table's own β-equilibrium (`fluid_cells`); FUKA's Y_e enters
only the check.

*The fix.* For `grhayl_eos_tabulated` with a table, the check now compares the data with what FUKA computes: our
cold slice at the table's density nodes, interpolated as GRHayL does (p and Y_e from the nearest node's cell, ε by
bisection; `Table::cold_grhayl_lookup`). The difference from our own slice is still reported beside it, in
`roemer check` and the run's log. The run files are back at `eos_tolerance = 0.01`. The coarse run already running
was started with a copy of its run file at 0.05; it is valid, because the cause is known and the evolution uses
its own EOS.

## Running it

On iconia, with the table and FUKA 3.0's resolution-11 solution from `data_recipe/` (`WORK=$HOME/frontier-bns`,
`FUKA_VERSION=3`). The run files' paths are relative to `verification/frontier-bns/`; `data/` is not in the repository
(`.gitignore`).

```sh
cd ~/git/tensor && git pull && cargo build --release -p roemer
export PATH=$PWD/target/release:$PATH
cd verification/frontier-bns && mkdir -p data
ln -s $HOME/frontier-bns/tables/APRLDP_3335_rho420_temp167_ye66_gitf0fc21f_20261218.h5 data/   # the table, 1.1 GB
(cd data_recipe && ./04_solve_bns.sh export)       # reader.txt and centres.toml in $HOME/frontier-bns/fuka3_bns_0000/res11
# copy centres.toml's two positions into [[initial_data.star_centre]] of runs/bns_apr_0000_coarse.toml
ID=$(ls -t $HOME/frontier-bns/fuka3_bns_0000/res11/BNS_ECC_RED.*.r11.info | head -1)
roemer fuka-points runs/bns_apr_0000_coarse.toml --out data/fuka_apr_0000_coarse.points        # 5.99 M points
$HOME/frontier-bns/bin/fuka-export-v3 -j 16 "$ID" data/fuka_apr_0000_coarse.points data/fuka_apr_0000_coarse.values
roemer check --data runs/bns_apr_0000_coarse.toml  # the data set, the EOS comparison (FUKA's pressure within 1 %), memory
roemer run --out $HOME/frontier-bns/runs runs/bns_apr_0000_coarse.toml    # on the RTX 4090; output outside the repository (D22)
```

Medium and fine: the same with `medium` or `fine` in place of `coarse`, after the gate.

## Magnetised-star convergence test (G4: code or resolution? D26)

**Why.** The coarse run fails G4 (`results/gate_provisional_t4960/`): E_mag falls ×1/6.6 during the inspiral,
2.5 × 10⁴⁹ erg at t = 0 to 3.8 × 10⁴⁸ at the merger (17.6–18.9 ms), before any amplification; the paper keeps it. In
ideal MHD an isolated star in equilibrium keeps its field over these times, so a star evolved with exactly the
frontier run's numerics tells whether the loss is numerical diffusion that converges away with resolution, or a code
error. The test is cheap: one star, no FUKA data, no neutrinos.

**The runs** (`runs/`, `kind = "stars"` with one star, on the GPU):

| file | finest spacing | levels (coarsest spacing) | level above the finest | finest box | points | GPU memory (`roemer check`) |
|---|---|---|---|---|---|---|
| `emag_star_coarse.toml` | 0.25 (369 m) | 8 (32) | 49³, half-width 12 | 69³, half-width 8.5 | 2.09 M | 7.1 GB |
| `emag_star_medium.toml` | 0.15 (221 m) | 9 (38.4) | 81³, half-width 12 | 117³, half-width 8.7 | 4.06 M | 13.0 GB |
| `emag_star_fine.toml` | 0.12 (177 m) | 9 (30.72) | 101³, half-width 12 | 145³, half-width 8.64 | 6.00 M | 18.8 GB |
| `emag_star_coarse_moving.toml` (optional) | 0.25 (369 m) | 8 (32), chains from level 6 | 113³ at spacing 2, half-width 112 | 69³ at 1, 0.5, 0.25 | 3.53 M | 12.6 GB |

The same as the binary's files: `[fluid]` (PPM, HLLE, `mhd`, `n_s = 2`, `p_cut = 0.4`, IllinoisGRMHD's limits and
the generalized Lorenz gauge's damping ξ = 1.5/Δt₀ by default, as there: the frontier files set no ξ), `[fluid.eos]`
(the APRLDP table, cold slice at 0.01 MeV), `[fluid.atmosphere]` (the paper's ρ* with its r⁻⁶ fall-off, the table's
floor, T fall-off), `[gauge] eta`, `[evolution]` dissipation 0.5 and Z4c damping, the coarse levels' spacings and the
finest box about the star (the binary's chain box). Different: a TOV star of the table's cold slice,
ρ_c = 1.173917 × 10⁻³ (M = 1.3500 M☉, M_b = 1.4896 M☉, areal radius 8.461 = 12.49 km, isotropic 7.047;
`Tov::solve_table`), at rest at the origin; `e_mag = 6.995e-6` (1.25 × 10⁴⁹ erg, the binary's per star); the level
above the finest box has half-width 12, not the binary's common region of about 25 (one star needs no room for two
chains; the field and the star lie inside the finest box); no `[neutrinos]`: the stars are cold (0.01 MeV), M1 does not
enter the induction equation and only exchanges energy and lepton number with the fluid, so it cannot remove field
energy except through the fluid's (equilibrium) motion (the smoke runs below: E_mag equal to all digits with and
without it); it would add 40 % to the time. `t_end = 2000` (9.85 ms); the
comparison is made at fixed times, so runs stopped at t = 1015 (5 ms) still decide.

The optional moving file: the binary's stars move through the grid (0.15 c at t = 0) and cross about 2000 cells of
their finest level before the merger; a star at rest crosses none, and boxes that move re-make their field from the
parent at every move. That file boosts the same star to |v| = 0.141 c diagonally across the grid with its chain of
boxes following it, coarse only, to 5 ms.

**What the pod needs.** The `roemer` binary of this branch (or `main` after the merge), and in `verification/frontier-bns/`:
`runs/emag_star_{coarse,medium,fine}.toml` (and `runs/emag_star_coarse_moving.toml` if run) and
`data/APRLDP_3335_rho420_temp167_ye66_gitf0fc21f_20261218.h5` (1 152 211 962 bytes, the table of `data_recipe/` step 2; on the
laptop at `~/fr_xfer/`; sha256 6afac58b7a62986d29372392333e518560d479e9105ac8ea27407a206a0e52cf). No FUKA files. For the analysis: `h5py`,
`numpy`, `matplotlib`.

```sh
cd verification/frontier-bns
for r in coarse medium fine; do roemer run --out $HOME/emag runs/emag_star_$r.toml; done
python3 tools/emag_convergence.py $HOME/emag/emag_star_coarse.h5:0.25 $HOME/emag/emag_star_medium.h5:0.15 \
    $HOME/emag/emag_star_fine.h5:0.12 --out results/emag_star
```

Without h5py, `cargo run --release -p numerical-relativity --example h5dump -- FILE.h5 magnetic` prints the series as
CSV (`magnetic` added to the example's series on this branch).

**Cost** (estimates, 20 Dec 2026). Point-steps per unit of time: every level's points over its time step (each level
twice its parent's, Δt = 0.25 h): 8.36 × 10⁶ (coarse), 5.34 × 10⁷ (medium), 1.23 × 10⁸ (fine), 1.26 × 10⁷ (moving).
The cost per point-step with the field and the table but without M1 has not been measured on a card. Measured with
M1: the coarse binary on the RTX 4090 wrote its `fields` output (every 48) every 6.2 min, 2.19 × 10⁷ point-steps per
unit of time: about 360 ns per point-step; on the H100 (the resumed run, after the merger) about 190 ns. On the
processor (4 threads, the smoke runs below) one coarse step of `emag_star_coarse.toml` took 1135 s without M1 and
1.40 times as long with it, so without M1 about 0.7 of those: 255 ns on the 4090, 135 ns on an H100 (the GP4 Z4c
figure is 2.9 times faster on an H100, `gpu/devices.json`, so 135 ns is on the cautious side):

| run | to 5 ms (t = 1015), 4090 / H100 | to 9.85 ms (t = 2000), 4090 / H100 |
|---|---|---|
| coarse | 0.6 h / 0.3 h | 1.2 h / 0.6 h |
| medium | 3.8 h / 2.0 h | 7.6 h / 4.0 h |
| fine | 8.9 h / 4.7 h | 17.5 h / 9.3 h |
| moving (optional, to 5 ms) | 0.9 h / 0.5 h | — |

Only the coarse run is under the 1.5 h aimed for on a 4090-class card; the medium and fine runs cannot be made much
cheaper without changing what is tested (the finest box already holds just the star, R_iso = 7.05 inside half-width
8.5–8.7). Suggested order, as for the binary (the Author's decision of 19 Dec 2026): coarse and medium to 5 ms on an
H100 (about 2.3 h together; all three fit at once on an 80 GB card, 39 GB together), the script with the two runs (two-point order,
the continuum loss taken as zero), and the fine run only if that verdict is within a factor 1.5 of either threshold.

**Expected order.** The frontier files reconstruct with PPM (IllinoisGRMHD's), not MC or WENO-Z; the field is the curl
of a vector potential on the edges (constrained transport to round-off, ∇·B̃ ≈ 10⁻¹⁶), the electric fields are
HLL's at the edges, RK3 in time. In smooth regions PPM gives order 2–3; the limiter clips at the field's extrema and
where the field ends: A_φ ∝ (P − P_cut)² makes B continuous but its gradient (the current) discontinuous at the
surface P = 0.4 P_c, which lies well inside the star [estimate: about half its radius], so the stellar surface does
not touch the field. The code's own field loop (a field with a jump, advected one crossing) loses 20 % and 8.4 % at
64 and 128 cells with PPM: order 1.25. For this continuous field at rest, the loss of E_mag should converge at order
about 2 (1.5–2.5).

**Predictions** [guess], written before the runs (after the smoke runs' first step, below, which changed them):

- E_mag(0) = 1.25 × 10⁴⁹ erg in all three by construction (`e_mag` sets the grid's energy); ∇·B̃ at round-off;
  B_max(0) 5.2 × 10¹⁶ G at the coarse spacing (the binary's coarse run too), falling towards the paper's 3.6 × 10¹⁶ G
  as h falls (the same energy, a peak less sharp than the grid's).
- The star at rest loses its field much as the binary did: in the first coarse step (t = 8, 0.04 ms) the smoke
  run lost 0.94 % of E_mag and 4.3 % of B_max, the binary's coarse run 1.10 % and 4.2 %. The binary's loss is front-
  loaded (12.8 % by 0.8 ms, 24 % by 1.5 ms, 51 % by 4.9 ms, 69 % by 9.85 ms, 85 % by the merger), as the smoothing of
  the initial field's sharpest parts (its peak and the kink at P = P_cut) would be. So the binary's inspiral loss is
  mostly not from the motion. Coarse loss at 5 ms 35–50 %, at 9.85 ms 50–65 %; medium about 0.4 of the coarse, fine
  about 0.27 (order 1.5–2.5); continued to 17.6 ms at 177 m: 15–30 %, close to the rule's 30 %.
- The moving file (if run) loses somewhat more than the static coarse one: 40–60 % at 5 ms.

**Decision rule** (fixed now, before any run; applied by `tools/emag_convergence.py`):

1. The losses 1 − E_mag(t)/E_mag(0) at the fixed times (half of and the last common time, each a mean over ±0.25 ms)
   shrink with resolution at an order ≥ 1.5, **and** the loss continued to 17.6 ms at 177 m (the decay rate of the
   fine run, or extrapolated to h = 0.12 from the two finest with their measured order) is below 30 %:
   **resolution**. Otherwise: **suspect the code** and investigate before any finer binary run.
2. Added here, not part of the rule above: if 1 says resolution but the coarse static star's e-folding time is more
   than twice the binary's 9.3 ms, the static test does not account for the binary's loss; then run the moving file.
   If it loses at about the binary's rate (within a factor 2), the loss is the moving star's (advection across the
   grid or the moving boxes' re-made field): a medium moving run gives its order and the same rule applies to it.
   If not, the loss lies in what only the binary has (the FUKA import of the field, the orbit's tides), and that is
   looked at next.

**Validated (20 Dec 2026).** `roemer check --data` passes all four files on the processor (memory as in the table;
ξ = 0.1875, 0.156, 0.195, as the binary's files; E_mag 1.250 × 10⁴⁹ erg). Smoke runs on the processor (4 threads,
GPU hidden) of `emag_star_coarse.toml` with `kind = "cpu"` and `t_end = 8`: one coarse step, 128 steps of the
finest level, 1135 s, completed:

| | t = 0 | t = 8 |
|---|---|---|
| E_mag (M☉c²) | 6.995000 × 10⁻⁶ (1.250 × 10⁴⁹ erg) | 6.929376 × 10⁻⁶ (−0.94 %) |
| B_max (code units; G) | 6.238879 × 10⁻⁴ (5.21 × 10¹⁶) | 5.972144 × 10⁻⁴ (−4.3 %) |
| ∇·B̃ max, L2 | 4.3 × 10⁻¹⁹, 8.2 × 10⁻¹⁹ | 1.3 × 10⁻¹⁸, 1.3 × 10⁻¹⁸ |
| ρ_c, rest mass, α_c | 1.172762 × 10⁻³, 1.489118, 0.67041 | 1.171786 × 10⁻³ (−8.3 × 10⁻⁴), 1.489007, 0.67060 |
| H_rms (finest level) | 2.94 × 10⁻⁴ | |

The same with `[neutrinos] scheme = "m1"` added: E_mag, B_max, ρ_c and the rest mass equal to all printed digits at
t = 8 (1697 s, 1.40 times the time), so leaving M1 out does not change E_mag. For comparison, the binary's coarse run
(`gate_snapshot.h5`) at t = 8: E_mag −1.10 %, B_max 6.258 × 10⁻⁴ → 5.998 × 10⁻⁴ (−4.2 %).

## Visualisation

`tools/render_film.py` draws the two planes of the `fields` output, ρ and b = √(b²), on fixed logarithmic scales
(density in g/cm³, field in gauss through `mhd::B_UNIT_GAUSS`): density left, field right, the orbital plane z = 0
above, the meridional plane y = 0 below, each 60 M☉ (89 km) wide. From the repository root, with h5py, numpy,
matplotlib, Pillow and ffmpeg:

```sh
python3 verification/frontier-bns/tools/render_film.py OUT RUNDIR [RUNDIR ...]        # OUT.mp4, OUT.webm, OUT_poster.png/.webp
python3 verification/frontier-bns/tools/render_film.py OUT RUNDIR --stills 3840 4848  # single pictures only
```

RUNDIR holds `bns_apr_0000_coarse_fields_9/` (z = 0) and `_fields_10/` (y = 0). The coarse run was copied in two
pieces (outputs 0–58 and 58–204); give both folders, the doubled output is used once and the times are checked to be
evenly spaced.

**What it shows** (the coarse run with p_cut = 0.4: 205 outputs, t = 0 to 9792, 18.85 ms before to 29.38 ms after the
merger, 28 s, slowed down from −1.5 to +3 ms): the inspiral, the stars touching, spiral arms, and a dense core in a
thick disc with an evacuated funnel along the axis; the field, at first a knot inside each star, is stretched along
the shear layer and wound into rings. **This run failed G2 and G4** (`results/gate_t9800/README.md`): the merger is
1.25 ms late and the magnetic energy far too low, so the visualisation shows how the field is wound, not its true strength.

Read it with care:
- An output every 0.24 ms is too coarse for the remnant, whose bar repeats itself every 1/f₂ = 0.35 ms: its apparent
  rate and sense of rotation are stroboscopic.
- The y = 0 plane stands still while the stars orbit, so before the merger it is often empty.
- Around the merger a thin shell of 10¹² to 10¹³ G lies on the outer edge of the thin gas around the stars, where the
  density drops to the atmosphere's (6 × 10⁴ g/cm³), with less field inside it. Whether it is physical or made at that
  edge by the numerics has not been investigated. The colour scale starts at 10¹³ G, so little of it is seen.

The video files are not in the repository; they are on the reproduction's page of the website (Verification, neutron stars).

## Layout

| Folder | What |
|---|---|
| `data_recipe/` | how the table and the FUKA data are made (scripts, inputs, checks, the FUKA comparisons) |
| `runs/` | `bns_apr_0000_coarse.toml`, `bns_apr_0000_medium.toml`, `bns_apr_0000_fine.toml`; the magnetised-star test `emag_star_{coarse,medium,fine}.toml` and `emag_star_coarse_moving.toml`; the same with B/100, `emag_star_{coarse,medium}_weak.toml` |
| `tools/` | `gate_check.py` (the gate, G1–G5), `emag_convergence.py` (the magnetised-star test), `render_film.py` (the visualisation) |
| `data/` | the table and the values `fuka-export-v3` writes for each run file (not in the repository) |


## Resolutions (the Author's decision, 19 Dec 2026)
Coarse and medium only. Our medium (221 m) is close to the paper's low resolution (223 m); the paper itself compares two
resolutions (LR, SR). The fine run (177 m, the paper's SR) is made only if coarse and medium disagree by more than the
paper's LR and SR do, or if the gate or the medium run shows something unexpected.


## Coarse run window (the Author's decision, 19 Dec 2026)
The coarse run on a rented L40S stops at its cost cap at t ≈ 6700 (about 15 ms after the merger) instead of 9800. The gate
is judged on that window: G1 (to the cap), G2 merger time, G3 f₂ over [0.5, 15] ms after the merger, G4 E_mag growth;
G5 uses the luminosity peak; the 30 ms luminosity point is left for a later run.

**Revised (2026-12-19 23:04, the Author):** the run moved to a rented H100 (secure, $4.39/h). The 0.10 gate is judged at the checkpoint at t ≈ 6700 (15 ms after the merger); the run then continues without stopping to t = 9800 (30 ms), and the reproduction, website and visualisations are updated with the 30 ms numbers (G5's 30 ms luminosity point included).
