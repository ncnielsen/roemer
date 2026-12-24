# The papers against their own codes and against others (D96)

24 December 2026. Reading only: nothing was built or run for this plan, and no author was contacted. It covers the 27 comparisons with papers on the Verification page (14 failed, 4 open, 9 passed).

## In short, for the Author

- **Four failed comparisons can be repeated in the paper's own code on our workstation.** The code of the gauge-wave paper (three failures) and of the neutron-star merger paper (one) is public.
- **For the star papers a relative is public.** Font et al. used an early Cactus code; GRHydro in the Einstein Toolkit comes from the same family. The second paper on the unstable star used BAM; no public source was found.
- **The magnetised merger (three failures) cannot be repeated here.** Most of its parts are public, but it ran on a supercomputer and its set-up files were not found.
- **The empty-space paper (Daverio et al., eight comparisons) names no code.** Three failures rest on it. Other codes must stand in.
- **Three published values do not fit other sources:** the fourth digit of the mass of boson star S-170, the charge of Proca star PS1, and a time in the text of the R1 paper that does not fit its own figure. None changes a verdict of ours.
- **Two failures are ours whatever a run says:** the waves extrapolated to infinity, where the cause is known, and most likely the merger, where two codes agree with each other.

**First runs, after the star at rest that is already planned:** (1) the unstable star in NRPy, 4 h; (2) both stars in GRHydro, 6 h after a day of building; (3) the gauge waves and the expanding universe with the same build, 2 h; (4) the gauge wave in the paper's own code, under an hour of computing but 2 to 4 days of work; (5) the neutron-star merger in the paper's own code, about 25 h after a trial. All are guesses.

**One question:** may the Einstein Toolkit be built first? One day of building serves six failed comparisons.

## How to read the tables

"Agrees", "disagrees" and "not known" say what *other* codes or theory give beside the paper's number. They are not a verdict on the paper: D96 asks for its own code, or two independent codes, at sufficient resolution.
Codes were read in the papers' own sources. "Not found" means that a search did not find it, not that it does not exist. Every cost is a **guess** unless "measured" stands beside it. The workstation has 32 threads, 122 GB and an RTX 4090 with 24 GB. Stars come first (D91). Table 1 says what the paper used; table 2, with the same row numbers, what we can do.

## Table 1. The paper, its code and its settings

### Failed

| | Comparison, paper, number | The paper's code, and where it says so | Public? | Settings given; missing; files |
|---|---|---|---|---|
| 1 | **Star at rest.** Font et al. 2002, Fig. 3: density change, at most 3.0 % to 4.9 ms, 0.77 % on average | Own code built with the Cactus toolkit (Sec. I) | That code: not found. Its relative GRHydro: **yes** (by its documentation from GR3D, the Cactus code of about 1997, by way of Whisky) | Star, grids 32³/64³/96³ in one octant, boundary at 1.7 star radii. Fig. 3 does not name the gas law; the text prefers the adiabatic one for such stars, we evolve the energy. No files found |
| 2 | **Unstable star.** Font et al. 2002, Fig. 9; Thierfelder et al. 2011, unstable-star test: peaks 0.42, 0.31, 0.26, 0.23, intervals 0.84, 0.76, 0.75 ms | Font: as row 1. Thierfelder: BAM | Font: as row 1. BAM: **not found** | Font: 96³, boundary at 4.5 star radii, and says itself that this resolution is "rather low". Thierfelder: CENO reconstruction, one octant, Courant 0.25; five levels, box side 200, finest spacing 0.15 (0.22 km). No files found |
| 3 | **Neutron-star merger.** Cook et al. 2023, Sec. 6.1: 7.80 ± 0.09 ms, 1340 ± 20 Hz | GR-Athena++, with BAM beside it (Sec. 6.1) | **Yes.** Tags are named after other papers; none for this one | Box ±2268 km, 7 levels, spacings 554/369/277 m, WENO-Z, gas law. Star data public (LORENE). Parameter file not found |
| 4–6 | **Magnetised merger**, three runs of ours. Wen et al. 2026: merger at 17.6 ± 0.5 ms; field energy at least ×4, to 0.7–6·10⁵⁰ erg | IllinoisGRMHD with tables, THC_M1 neutrinos, Einstein Toolkit, FUKA star data (Sec. II) | **In parts**; whether the public version with tables is the paper's is not known | Box ±51 500 km, 12 levels, 177 m (coarser run 223 m), atmosphere. The field's cut-off and its peak do not fit together in our set-up. No files or data statement found |
| 7 | **Noise on flat space.** Daverio et al. 2018 and Cao & Hilditch 2012, Fig. 2 | Daverio: **none named** (own code). Cao & Hilditch: AMSS-NCKU (Sec. IV) | Daverio: not found. AMSS-NCKU: **yes**, the paper's version not marked | Daverio: complete, but only one of the two algebraic constraints is said to be imposed. Cao: second order, Courant 0.5, dissipation 0.02. No files found |
| 8 | **Gauge wave, A = 0.01.** Daverio (harmonic slicing, passed); Cao & Hilditch, Fig. 8 (puncture gauge, failed): the metric's wave is gone by t = 14 | as row 7 | as row 7 | Cao: gauge given (η = 2). The figure shows γ_yy, which has no wave in the initial data for a wave along x: the axis or label cannot be literal. No gauge-wave set-up in the public code |
| 9 | **Gauge wave, A = 0.1.** The same papers | as row 7 | as row 7 | as row 8 |
| 10 | **Shifted gauge wave, A = 0.1.** The same papers | as row 7 | as row 7 | as row 8; Courant 0.25 |
| 11 | **Expanding Gowdy universe.** Daverio et al.: ends at t = 20/26/27 (Z4c), at least 40, then 26/28 (CCZ4) | none named | not found | Complete in print; the text says "around T ≈ 30" |
| 12 | **Collapsing Gowdy universe.** Daverio et al.: Z4c error 3.15·10⁻³/1.96·10⁻⁴/1.25·10⁻⁵ | none named | not found | Complete in print, but its "Z4c" damps Θ only: another system than ours |
| 13 | **Boson and Proca stars.** Evstafyeva et al. 2023, Table 1: S-170 mass 0.7134; Helfer et al. 2021: 0.713; Sanchis-Gual et al. 2017, Table I: PS1 charge 0.864 | Boson: own solver; evolutions in GRChombo and Lean. Proca: solver **not named** | First author's solver: **yes**. Proca solver: not found | Equations and star parameters complete. Helfer's eq. 25 lacks a factor in print |
| 14 | **Waves extrapolated to infinity.** Brügmann et al. 2008, Sec. VI.B: energy 3.52 %; angular momentum 0.232, the start value minus the paper's final 0.634 | BAM (Sec. I) | **not found** | Complete: black holes, grids, dissipation 0.1 inside and 0.5 outside, η, radii 25–40M. The figures' vector files are in the arXiv source |

### In progress, or not tested

| | Comparison, paper, number | The paper's code, and where it says so | Public? | Settings given; missing; files |
|---|---|---|---|---|
| 15 | **Black holes head-on.** Sperhake et al. 2011, Table I: 5.39·10⁻⁴ M | Lean, on Cactus and Carpet (Sec. "Numerical Setup") | **Yes in a later form**: Canuda's `lean_public`; the 2011 version is not marked | Data, 9 levels, finest spacing, boxes, radii 40–90M, error 1–4 %. Missing: the gauge's constants, dissipation. No files found |
| 16 | **Binary R1.** Brügmann et al. 2008, Fig. 7: peak at 201.06 ± 0.42M; catalogue SXS:BBH:1132 | BAM; the catalogue: SpEC | Neither found. Catalogue data: **yes** (CC-BY 4.0) | As row 14. The text says 203.9 ± 0.2M "at 40M"; the figure's files say r = 30 and 201.05 |
| 17 | **Waves from density waves.** Ning et al. 2026, Figs. 4 and S2: 2.591 and 2.316 | GRChombo with an own module for radiation; the reference curve by SIGWfast (Supplement) | GRChombo and SIGWfast: **yes**. The module: not found | N = 256, 512, 1024, box 2π, gauge. No data statement found |
| 18 | **Two boson stars head-on.** Helfer et al. 2021, Fig. 6: 6.280·10⁻⁴ M | Lean; GRChombo for a check of *another* case, the mini stars (within 1.5 %) | Lean: as row 15, the boson-star part not checked. GRChombo's branch for such stars: **yes**, ExoZvezda | Spacings M/22.9 to M/68.8, distance 22.3M, waves read at 84M. No parameter file found |

### Passed

| | Comparison, paper | The paper's code | Public? | Settings; files |
|---|---|---|---|---|
| 19 | **Linear wave.** Daverio et al. 2018 | none named | not found | complete |
| 20 | **Shifted gauge wave, A = 0.01.** Daverio et al., scaled | none named | not found | complete at A = 0.1 only |
| 21 | **Shock tube.** Martí & Müller, Table 7 | the review's own program RIEMANN | **printed with the review** | complete |
| 22 | **Damping rates.** Gundlach et al. 2005 | no simulation: roots of a formula | not needed | complete |
| 23 | **Superradiance.** Dolan 2018, Table I: 2.36943·10⁻⁴ | own direct integration (its section on the method) | not found | method and start values complete |
| 24 | **Black hole with a scalar field.** East & Ripley 2021, Fig. 2 | own code on the PAMR library, modified harmonic formulation | the code: not found | order, damping, grid type; no files found |
| 25 | **Waves at infinity, known answers.** Barkett et al. 2019, Sec. VI | SpEC | not found; the successor SpECTRE: **yes** | the tests are formulas |
| 26 | **Waves at infinity, catalogue.** Moxon et al. 2020; SXS:BBH_ExtCCE:0001 | SpECTRE (the paper calls it under way) | **yes** | catalogue data public (CC0) |
| 27 | **Memory.** Mitman et al. 2021; the same catalogue entry | SpEC, and the `sxs` package for the memory | `sxs`: **yes**. SpEC: not found | data public |

## Table 2. What we can do about it

### Failed

| | Cost of the paper's own run; does it fit? | Another public code | Already known | Others beside the paper's number | What a run would decide |
|---|---|---|---|---|---|
| 1 | Font 64³ to 4.9 ms: 2 h on 16 threads; 96³: 10 h. Fits. (Theirs: 40 h on 128 processors in 2002) | GR-Athena++ (planned, branch `verify/side-by-side-0.16`: 23 h on 16 threads, from measured speed) | No erratum. An exact answer exists: the density must not change | **not known** | Ours or the method's: if GRHydro holds the star on Font's grid and we do not, the miss is ours |
| 2 | Font 96³ to 4 ms: 4 h on 16 threads. Fits | NRPy `groovy_TOV_BSSN.py`, spherical, 4 h: far finer than 3D | No erratum. Three more papers state agreement. Mass lost: 1–2 % in Thierfelder, about 10 % in another code | **agrees** (as the papers state) | The right heights. If NRPy gives 0.42 and 0.31, the miss is ours; if it gives ours, both papers need a second look |
| 3 | N = 64 to 10 ms: about 25 h on 16 threads; fits. N = 128: about 16 times that, too long here | AthenaK, `lorene_bns`, card | No erratum | **agrees**: BAM in the same paper, 1340 and 1360 Hz | Little about the paper. It shows *where* ours departs, at the same spacing |
| 4–6 | **Does not fit**: a supercomputer run. Only the field on the stars at the start: hours, after 1–2 days of work | Best substitute: AsterX's magnetised star (6 h, card), then a merger without neutrinos | No erratum. Cut-off 0.04 instead of 0.4 gives the paper's peak field: likely meant | **not known** | Not the merger time. The start field in the toolkit would tell which cut-off fits the paper's peak and energy |
| 7 | AMSS-NCKU: minutes, but the test must be written | GR-Athena++ (done); AthenaK `z4c_stability` and SpacetimeX `robust-stability.par` are ready-made | Linear theory: twofold growth without damping. GR-Athena++: ×1.99; ours ×11, and ×1.99 with the algebraic constraints imposed | **not known**: Daverio prints no value for this span | Nothing more: the cause is ours and shown |
| 8–10 | AMSS-NCKU: minutes, but 2–4 days of work | GR-Athena++ (done for rows 8 and 9); Einstein Toolkit: McLachlan with the start data of thorn `Exact`; AthenaK `z4c_gauge_wave`, related to GR-Athena++ and so weaker | No erratum. Our linear solution, by a spectral method, keeps the wave too | **disagrees**: one code, at fourth order; the paper's second order was copied in ours only | Whether the paper's own code damps the wave. The miss is ours if it and McLachlan do and we do not. Compare γ_xx and the lapse |
| 11 | none | GR-Athena++ with switches of ours (done); Einstein Toolkit: `Exact` has a Gowdy wave; whether its lapse can be ours is to be checked | GRChombo's paper: about 30. An older second-order code: 13. Our end follows from damping times time step | **both**: GRChombo's paper agrees; GR-Athena++, switched, ends as ours | Whether the end belongs to the way damping is written (κ or κ/α). If so the paper's printed equations and its run may differ |
| 12 | none | as row 11, but no code has the collapsing case ready | GR-Athena++, switched: 1.9–2.1 times the paper's, as ours | **disagrees**, in a system that is not the paper's | Little, until the paper's exact system is run. That is work in our code, not another code |
| 13 | done, minutes | done: three public solvers | Evstafyeva's own public programs give 0.71305. A public Proca solver gives 0.86225, as ours. Helfer's 0.713 agrees with us | S-170, fourth digit: **disagrees**; PS1 charge: **disagrees** (one program) | Nothing more for S-170. For PS1 a second independent solver would complete D96's rule |
| 14 | 505 processor hours and 17.5 GB in 2006 (stated there): fits, but no code | AthenaK on R1, 6 h, card; kuibit extrapolates our own record, 1 h | Our own mass balance gives 0.0352, as the paper. The cause is the length of our Ψ₄ frame | **agrees**, by our own mass balance | Nothing about the paper. Correct the frame, judge again |

### In progress, or not tested

| | Cost; does it fit? | Another public code | Already known | Others beside the paper's number | What a run would decide |
|---|---|---|---|---|---|
| 15 | Lean: about a day on 32 threads. Memory: a trial first | GR-Athena++ `twopunctures_head-on_amr`; AthenaK | No erratum | **not known** | First our own runs, under way. If they miss: ours or the paper's |
| 16 | as row 14 | AthenaK `z4c_twopuncture`, 6 h, card | No erratum. Text and figure of the paper differ by 3M | Figure: **agrees** (Lean waveform in the same paper). Text's 203.9M: **disagrees** with its own figure | A second code's peak time at r = 30 and 40M would settle which radius the text means |
| 17 | N = 512 in GRChombo: large, and the module is missing | None with full gravity. Second-order theory: SIGWfast or SIGWAY, minutes | Our own second-order solution exists | **not known** for the strong waves | Weak waves: theory decides. Strong waves: only our own convergence, until a second code exists |
| 18 | Not known. Ours needs about 150 GB at M/22.9 (estimate): too much. ExoZvezda refines more freely: a trial of 1 h for its memory | ExoZvezda `BBSPlainSuperposition` | Eq. 25 corrected by others in arXiv:2311.16251 | **not known** | Paper, public code and ours side by side, if one of them fits |

### Passed

| | Cost; does it fit? | Another public code | Already known | Others beside the paper's number | What a run would decide |
|---|---|---|---|---|---|
| 19 | none | SpacetimeX and AthenaK have the wave ready | theory of the scheme | **agrees** (theory) | nothing open |
| 20 | none | Einstein Toolkit, `Exact` | the value is scaled, not printed | **not known** | low use |
| 21 | seconds | GRHydro's shock tests | exact solution | **agrees** (exact) | nothing open |
| 22 | seconds | not needed | the formula | **agrees** (exact) | nothing open |
| 23 | seconds, but to be written | SuperRad, a model, 1 h; no simulation | East 2017: 2.36·10⁻⁴, extrapolated 2.31·10⁻⁴ | **agrees** | ours is 4.7 % low: likely our grid |
| 24 | none | GRFolres `KerrBH4dST`, 6 h (coupling and spin to be set) | no erratum | **not known** | whether 0.1308 and 0.1166 hold in a second formulation |
| 25 | minutes | SpECTRE | exact answers | **agrees** (exact) | nothing open |
| 26 | SpECTRE from our recorded sphere: 3 h, and 3 to build | the same | — | **not known**: no second method | our extraction alone |
| 27 | `sxs` on one waveform: 1 h | the same | our sphere at r = 50 misses one mark | **not known** | the formula alone |

## Order of work

**Already placed, not counted:** the star at rest in GR-Athena++, with Font's own grid added (23 h on 16 threads). Row 1.
Each run below first gets a plan with its criteria committed (D93), two spacings or more, and the version recorded. Hours are guesses, machine time on 16 threads.

| | Run | Settles | Machine | Work before it |
|---|---|---|---|---|
| 1 | **Unstable star in NRPy**, spherical, three spacings | row 2: the right heights | 4 h | 2 h |
| 2 | **Both stars in GRHydro**: Font's 64³ at rest, 96³ unstable; two spacings each | rows 1 and 2: the paper's own family of codes | 6 h | the Einstein Toolkit, a day; then 2 h |
| 3 | **Gauge waves in the puncture gauge, and the expanding universe**, McLachlan, same build | rows 8–10: the second independent code; row 11 | 2 h | 4 h |
| 4 | **Gauge wave in AMSS-NCKU**, second order as in the paper | rows 8–10: the paper's own code | under 1 h | 2–4 days: the start data must be written |
| 5 | **Neutron-star merger in GR-Athena++**, N = 64, after a 1 h trial; a second spacing only if the trial's speed allows | row 3: where ours departs | 25 h | a day: reading LORENE's star data |

**About 40 h of machine and 5 to 7 days of work together.** No card, no rental.

- Run 4 comes after run 3 on purpose. If McLachlan keeps the wave too, two independent codes disagree with the figure, and run 4 only confirms. If McLachlan damps it, run 4 is needed and our gauge must be looked at.
- Run 5 starts with blocks on cell centres. With the spacetime on vertices, as in the paper, that version lost mass in our trials for the star, for a reason we do not know. Settle this first, or its result says nothing.
- **Not among the five:** rows 7, 13 and 14, where the cause is known; rows 4 to 6, which do not fit; row 12, which needs the paper's exact system in our own code.
- **Next after them:** the black-hole binary in AthenaK (rows 14 and 16), Lean for row 15 if our runs miss, GRFolres (row 24), the memory trial of ExoZvezda (row 18).

**How the hours were guessed.** GR-Athena++ was measured at 52 000 to 63 000 cells per second and core on the star. Font's 64³ to 4.9 ms and 96³ to 4 ms (unstable star) were scaled with it; GRHydro's own speed is not known. The merger: 3 to 4 million cells (from the box and levels in the paper), 22 000 steps to 10 ms at a quarter of the spacing, 350 to 460 core hours.

## The codes

Read on 24 December 2026. "Tag": is a version named after the paper?

| Code | Where | Licence | Last commit seen | Tag |
|---|---|---|---|---|
| GR-Athena++ | github.com/computationalrelativity/gr-athena | BSD 3 | f534ca0f, 18 Sep 2026 | not for Cook et al. |
| AMSS-NCKU | github.com/xiaoqu0000/NR-amssncku | LGPL 2.1 | a7018762, 19 Oct 2026 | none |
| GRHydro | bitbucket.org/einsteintoolkit/einsteinevolve | GPL 2 or later | 25f1178e, 19 Mar 2024 | releases, last ET_2026_05 |
| McLachlan | bitbucket.org/einsteintoolkit/mclachlan | GPL 2 | 5750c75c, 4 Jun 2026 | ET_2026_05 |
| `Exact` start data | bitbucket.org/einsteintoolkit/einsteininitialdata | its README calls it partly unclear | updated 26 Oct 2026 | not read |
| Lean (Canuda) | bitbucket.org/canuda/lean_public | GPL 2 or later | a3514189, 8 Dec 2026 | ET_2026_05 |
| IllinoisGRMHD | bitbucket.org/zach_etienne/wvuthorns | GPL 2 | 0f418f18, 13 Oct 2026 | ET_2026_05 |
| the same with tables | github.com/leowerneck/Tabulated_EOS_IllinoisGRMHD | none shown | a32affa6, 23 Apr 2024 | none |
| THC (neutrinos) | bitbucket.org/FreeTHC (thcbase, thccore, thcextra) | not read | d67329a9, 21 Aug 2026 (thcextra) | none; where the M1 part lies was not checked |
| FUKA | bitbucket.org/fukaws/fuka | not read | 34513e8d, 18 Apr 2026 | v2.3, ET_2026_05 |
| SROEOS | github.com/Max-Jacobi/sroeos, a copy | GPL 3 | 9ebb637b, 4 Nov 2026 | none |
| GRChombo | github.com/GRTLCollaboration/GRChombo | BSD 3 | 37e65952, 16 Apr 2026 | v1.0 (2021) |
| ExoZvezda | github.com/GRTLCollaboration/ExoZvezda | BSD 3 | 6ef344ca, 26 Nov 2026 | v1.0.0 |
| GRFolres | github.com/GRTLCollaboration/GRFolres | BSD 3 | 5700231c, 9 Jan 2025 | v0.1.0 |
| AthenaK | github.com/IAS-Astrophysics/athenak | BSD 3 | d59a54ba, 19 Dec 2026 | not for these papers |
| NRPy | github.com/nrpy/nrpy | BSD 2 | d7cc9441, 22 Dec 2026 | v2.2026.10 |
| AsterX | github.com/EinsteinToolkit/AsterX | LGPL 3 | c57264c5, 2 Dec 2026 | v1.0 |
| SpacetimeX | github.com/EinsteinToolkit/SpacetimeX | LGPL 3 | 21fe52a2, 29 Sep 2026 | ET_2026_05 |
| SpECTRE | github.com/sxs-collaboration/spectre | MIT, by our earlier list | c05896b7, 18 Dec 2026 | v2026.11.17 |
| `sxs` | github.com/sxs-collaboration/sxs | MIT | 18d6ab1f, 24 Nov 2026 | v2026.0.8 |
| SuperRad | bitbucket.org/weast/superrad | BSD 3, by our earlier list | d75300dc, 7 Jan 2026 | v0.3.0 |
| SIGWfast | github.com/Lukas-T-W/SIGWfast | MIT | f13191e1, 17 Feb 2024 | not read |
| Boson-star solver | github.com/tamaraevst/boson_star_st_solver | MIT | bf910a5, 3 Oct 2023 | none |
| Boson- and Proca-star solver | github.com/ThomasHelfer/BosonStar | MIT | 43861826, 16 Aug 2022 | none |

**No public source found:** BAM (rows 2, 3, 14, 16), SpEC (16, 25, 27), the codes of Daverio et al., East & Ripley, Dolan, the Proca-star solver, and the radiation module of Ning et al.

## What is not settled

- Earlier searches for errata (23 December, branch `verify/paper-numbers-0.15`) are used here and were not repeated. D96 asks for a new search only when a number has become doubtful.
- That GRHydro and the code of Font et al. share their origin is read from GRHydro's documentation; how much they still share is not known.
- "Agrees" in row 2 rests on what papers state. The three papers' curves were not read off.
- Whether GRHydro still has the exact scheme of Font et al. was not checked, nor whether `Exact` and McLachlan can keep the lapse that Daverio et al. prescribe for Gowdy.
- Licences marked "not read" must be read before a build is used. We never copy code; the programs are only run.
