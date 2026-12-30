# Which problems side by side? One per area of physics (D94, D95)

24 December 2026, second version: by the areas of the Verification page. What a code can do was read in its own files on this day (named here). Built so far: GR-Athena++ only. **All hours are guesses except the star at rest**; "card" is the RTX 4090. Every row gets a plan in [the form](README.md) before it runs.

**Corrected:** the first version said that no public code with a boson-star example was found. That was wrong: ExoZvezda has them. It also left out black holes with a scalar field: GRFolres has them.

| Area | Problem | Code, version seen, licence | On a card? | What it shows that the others cannot | Hours |
|---|---|---|---|---|---|
| **Fluid and neutron stars** | **Star at rest** ([planned](star-at-rest/PLAN.md)) | GR-Athena++ f534ca0f, BSD 3 | no | whether the boundary and the reconstruction cause the drift, on the same points | 23 on 16 threads, from measured speed |
| the same, second problem | **Unstable star that swings back** (Font et al. 2002, Fig. 9; Thierfelder et al. 2011, Fig. 5) | NRPy d7cc9441, `groovy_TOV_BSSN.py`, spherical coordinates | no | the *right* bounce heights: far finer than 3D allows, so a reference for both papers too | 4 processor |
| **Spacetime: Z4c** | Gauge wave and noise | GR-Athena++, `inputs/z4c/awa`; tried already (the wave is not damped there either), now with a plan | no | the bare equations, with no matter and no hole | 2 processor |
| **Black holes and refinement** | Binary black hole from R1's data | AthenaK d59a54ba, BSD 3, `z4c_twopuncture` | **yes** | moving refinement; both codes' speed on one card | 6 card |
| **Magnetic fields, tables, neutrinos** | Magnetised star | AsterX 7e70efa1, LGPL 3 (Einstein Toolkit), `magTOV_Z4c_AMR.par` | **yes** | the decay of the magnetic field | 6 card, a day to build |
| the same, second problem | Neutrinos: beam past a hole, shadow, diffusion | GR-Athena++, `m1_tests` | no | transport of radiation, which no other row touches | 3 processor |
| **Generalized harmonic** and **excision** | A hole cut out of the grid, at rest and moving | SpECTRE c05896b7, MIT, `GeneralizedHarmonic/KerrSchild.yaml` (has a velocity; whether the cut-out follows is not checked) | no | the only code found with our formulation; our moving hole fails | 4 processor |
| **Boson stars** | One solitonic star | ExoZvezda 6ef344c, BSD 3, `SingleBosonStar` | no | matter that is a field: no surface, no floor | 6 processor |
| **Two boson stars colliding** | Head-on, plain superposition | ExoZvezda, `BBSPlainSuperposition`; it asks to cite the paper we compare with, Helfer et al. 2021 | no | whether paper, public code and ours give one number; perhaps too large for this computer | not known: a trial first |
| **Scalar–Gauss–Bonnet gravity** | Scalar field on a spinning hole | GRFolres 5700231, BSD 3, `KerrBH4dST` | no | gravity beyond Einstein's | 6 processor |
| **Superradiance** | Growth rate at several spins and masses | SuperRad d75300d, BSD 3: a *model* from numerical results, no simulation | not needed | our one configuration against a whole curve | 1; each new run of ours extra |
| **Cosmology** | Waves from early density waves | SIGWAY b4ff9cb0, second-order theory | not needed | at small amplitude our simulation must meet the theory | 1, and 4 card for ours |
| **Waves (Ψ₄)** | Extrapolation of recorded waves to infinity | kuibit f755bcc, `extrapolate_strain_lm_to_infinity` | not needed | the analysis alone, on one record | 1 |
| **Waves at infinity (CCE)** | One recorded sphere read by both | SpECTRE, `CharacteristicExtract` | no | our extraction alone | 3 processor |
| **Memory** | Memory computed from one waveform | sxs 18d6ab1, MIT, `memory.py` | not needed | the formula alone, on the same input | 1 |
| Hyperboloidal slices | **none found** (one search) | | | | |
| Checkpoints | does not apply | | | | |

**14 of the 15 areas where another code makes sense can be tested**, with 15 problems. Without the two boson stars about 70 h: some 55 of the processor and 16 of the card. Building comes on top: SpECTRE about 3 h, ExoZvezda with GRFolres 4 h, the Einstein Toolkit a day. A merger of two neutron stars (AthenaK, `lorene_bns`, card) comes later and is asked for separately: perhaps a rented card.

**Order.** (1) Star at rest, unstable star, CCE: they need no card. (2) The cheap ones, a day together: extrapolation, memory, superradiance, gauge wave and noise. They fill four empty areas. (3) SpECTRE's hole, built for CCE already. (4) ExoZvezda and GRFolres: both stand on GRChombo and its library, so one preparation serves three areas. (5) The card: binary black hole, cosmology, magnetised star.

**Weaker than they look.** Superradiance, cosmology, memory and extrapolation are compared with a model, a theory or an analysis tool, not with a second simulation. Our CCE was written from the paper that describes SpECTRE's: agreement shows that we wrote it correctly, not that the method is right. Proca stars have no code of their own in this list.

**Added on 24 December, at the laptop's request (D96): one star of a paper, where ours misses by one digit.** ExoZvezda's star solver on the second solitonic star of arXiv:2504.17775v2, Table I: σ₀ = 0.08, central amplitude 0.06. Wanted: M and r₉₉ to four digits. Our compactness M/r₉₉ is 0.31516, the paper prints 0.31; its own M and r₉₉ allow 0.3145 to 0.3168. Seven of the eight numbers of the two stars agree. *What it decides:* whether the printed digit is a matter of rounding, or our star differs. Only the star solver is needed, no evolution, so it can run as soon as ExoZvezda is built.

**Added on 30 December: the four checks of stars that fail** (D121). The hours are core hours; their sources stand in the plans.

| Check | Beside | State | Coarse | Fine |
|---|---|---|---|---|
| A star in equilibrium | GR-Athena++ | partly done: 0.5 with Roemer's settings and runs on two levels exist. The check's own spacings: [planned, ready](star-at-rest-check/PLAN.md) | 38 | 99 and 119; at 0.25 10 and 12 |
| An unstable star, the migration | GR-Athena++ | [planned, ready](unstable-star-3d/PLAN.md) after a trial of ten steps | 247 to 281 | 602 to 687 |
| the same | NRPy | [planned on 24 December](unstable-star/PLAN.md), ready, not run | 2 | 9 and 36 |
| A single magnetised star; a second one, tried blind | AsterX | [planned](magnetised-star/PLAN.md); **the code is not built, its speed is not known**. Not possible in GR-Athena++ as it is: another field, another form of the table | not known | not known |
