# Review of the science, 24 December 2026: the road to par with established codes, and the original research

Written by Claude Fable 5.2 for the Author, and for the AI that will work from it (Opus 5.6).
Companion files of the same day: `REVIEW_2026-12-24_code.md` and `REVIEW_2026-12-24_website.md`. Yesterday's `REVIEW_2026-12-23.md` (its §1, IDs VER-n) stays valid and is not repeated.

## 0. To Opus 5.6: read this first

1. **Nothing in this file is approved. Do not act on any recommendation without asking the Author first**: no run, no rental, no change of a default, no new mark, no change of a document or of the website. Ask per ID (S-1, S-2, …). An ID the Author has not accepted by name is rejected. Silence is a rejection.
2. The review was made read-only; the only file it created is this one. No program was run. Every number here is quoted from a document of the repository, with its place, or is marked as an assessment.
3. Marks used: **(D)** a document of the repository states it; **(A)** an assessment, mine or a reader's, not tested by anyone. **[checked]** I read the place myself; **[reported]** a reader agent read it and I did not. Statements about the literature come from memory, without a network, and are marked **(memory)**: verify every one of them against the paper before it is used anywhere.
4. **The probabilities are judgements, not calculations.** They are my estimate that the stated result is reached within the stated time if the work is started and the project keeps its present pace and hardware (one card of 24 GB, rentals approved one by one). Treat a figure as "about one chance in N", not as precise.
5. The standing rules apply, and these in particular: D81 (a replacement check needs its mark committed before a new run), D70, D71, D77 (failed checks and basics before features), D79 (a release does not wait for a date), and the rule that nothing is rented without the Author.
6. Changing a default of the evolution changes recorded results and golden digests. Every proposal below that does so says "changes results"; it needs the Author twice: for the experiment, and again for the default.

## 1. Sources and limits

The review was made on a scratch merge that holds every branch under development, including the branches that carry only verification and diagnosis documents (`verify/paper-numbers-0.15`, `verify/soft-checks-0.14`, `diag/merger-miss-0.14`, `diag/runaway-hole-0.15`, `diag/short-waves-0.14`, `diag/off-centre-hole-0.15` and the code branches listed in the code review). Paths below are in that tree; V = `verification/`, G = `docs/guide/src/`, P = `context_ai_assisted_development/08_documentation/`.

Six reader agents read the documents under a limit of about 25 tool calls each: the vacuum checks, the matter checks, the numerical methods in the code, the two physics studies, the method research, and the plans. I re-read the status lines of three central documents (V/orbiting-binary/README.md, V/ten-checks/README.md, V/neutron-star-merger/README.md) and decision D82 [checked]. Everything else in the tables is [reported]. What each reader did not read is listed at the end (§8).

## 2. Where Roemer stands, in one page

**The methods are those of a standard moving-puncture finite-difference code of fourth order, with several modern additions; the evidence that they produce converged physics is thin; and most of the failed checks trace back to a small number of places where the code's defaults or its grid differ from common practice.** In more detail:

- **Method inventory (A, from the code):** conformal formulations Z4c, CCZ4, Z4cc and BSSN on one set of fields, moving-puncture gauge, fourth-order differences with Kreiss-Oliger dissipation, Runge-Kutta 4, Sommerfeld boundary on a cube, boxes of ratio 2 with Berger-Oliger subcycling that follow the holes; a Valencia fluid with PLM/WENO-Z/PPM/MP5 and HLLE/HLLC, flux correction at refinement boundaries, a staggered vector potential for the magnetic field, grey leakage and grey M1 for neutrinos, tabulated equations of state; puncture, constraint-solved and imported (LORENE, FUKA) initial data; Ψ₄ on spheres with extrapolation and characteristic extraction; a flow horizon finder. That list is at par with the finite-difference codes of the field in *kind*. It is below them in *order* (fourth, where sixth to eighth is usual for long inspirals), in the grid (cubes only, no buffer zones, interface of second order in time), and in the boundary's distance.
- **What is solid (D):** the remnant of the short equal-mass binary (mass to 3·10⁻⁴, spin to 0.16 % of the catalogue), its Ψ₄ (2,2) mismatch 8.5·10⁻⁴ at the finest of three resolutions, its merger time stable within about 1 M across resolutions, formulations and box sizes; fourth-order convergence of the harmonic-gauge testbeds; the shock tube; the collapse of an unstable star; flux correction with a rest-mass budget that closes; ∇·B at round-off; and, unusual in the field, **results equal bit for bit on the processor and on cards of two vendors**.
- **What is not there (A):** no binary longer than about two orbits; no spinning or unequal-mass binary judged against a reference; no star at rest that passes a published mark; no neutron-star binary whose merger time converges; no judged quantity above l = 2; no error budget for any waveform.
- **The honest core of the matter (A):** of 20 or so comparisons with papers, the passes are mostly at one resolution, with loose or late marks, and the failures are kept and documented. That bookkeeping is better than in most published code papers. The physics evidence is not yet what an outside group would accept as "on par".

### 2.1 The methods against common practice [reported; columns 3 and 4 are (A), from memory]

| Capability | Roemer | Common practice | Gap |
|---|---|---|---|
| Formulation | Z4c default; CCZ4, Z4cc, BSSN; damping κ₁, κ₂, optional κ₁/α. Evolved Γ̂ in the Ricci term by default, the published form optional (D80) | BSSN, CCZ4 or Z4c | none in kind; **the default Ricci term is not Z4c as published** |
| Algebraic constraints | det γ̃ = 1 and tr Ã = 0 imposed only on request (D67) | imposed every step in almost all codes | **the default differs from practice** |
| Gauge | 1+log, Gamma driver with constant η = 2 | same; η varying in space for mass ratios above about 4 | small |
| Space | fourth-order centred, lopsided advection, Kreiss-Oliger of sixth derivative, optional weights √χ and shift (off) | sixth to eighth order in the finite-difference codes; spectral elsewhere | **the main gap for long inspirals** |
| Time and interfaces | RK4; band filled from the parent at every stage, four-point Lagrange in space, **quadratic in time**; restriction by injection; two fine boxes converge at third order (G/black-holes.md:185) | buffer zones and fifth-order prolongation, or fourth-order stage values from the parent | **interface order; the likely home of the trapped short waves** |
| Boxes | vertex-centred cubes, ratio 2; boxes follow punctures and merge | rectangular boxes; spherical outer patches in some codes | cubes only: the wave zone is expensive |
| Outer boundary | Sommerfeld on the right-hand side, every field (D66) | the same in most finite-difference codes, **but much farther out** | distance, not kind |
| Fluid | Valencia; PLM-MC and HLLE by default; metric to cells and stress-energy to points by means of eight values (second order); fluid and spacetime step together by RK3 | the same schemes with high-order reconstruction as the production default | second-order coupling; third order in time for the spacetime with matter |
| Matter at refinement | conservative limited prolongation, volume-average restriction, flux registers | the same | at par |
| Magnetic field | staggered vector potential, generalized Lorenz gauge | the same or constrained transport | at par |
| Neutrinos | grey leakage; grey M1 with Minerbo closure, three species | grey M1 is the standard | scheme at par, rates simpler |
| Initial data | punctures (two solvers), constraint solver, LORENE and FUKA import | the same plus eccentricity reduction | **no eccentricity reduction; no native binary-star solver** |
| Waves | Ψ₄ on spheres, l ≤ 4 by default, extrapolation, one-sphere formula, characteristic extraction | the same, l up to 8 | method at par; the wave zone's resolution is not |
| Horizons | flow finder; area, spin by approximate Killing vector, multipoles | Newton finder, same quantities | at par |

Speed and memory (D): 13.7 ns per point and Runge-Kutta stage on an RTX 4090; about 630 bytes per point, so 38 million points in 24 GB; the coarse short binary takes about an hour. The speed is real and is the project's advantage; the memory of one card is what binds first.

## 3. The failed and weak checks, and what they point to

### 3.1 Vacuum [reported, three status lines checked]

| Check | Reference | Result | State |
|---|---|---|---|
| One puncture, irreducible mass | exact | order 3.28, 4.10 (mark > 2.5), to t = 15 M only | passed; the test is ignored in the suite |
| Hole at rest, longer | none | drift by t = 100: 0.0006 at 12 cells per mass, 0.009–0.016 at 10, 0.18 at 8; runs away at ≤ 5.7 | known limitation |
| Hole off centre | none | 0.019 at t = 30 with the boundary at 12; 0.0005 with it at 24 | boundary shown as cause |
| Short equal-mass binary: remnant, Ψ₄ | SXS:BBH:1132 | mass 0.95128 (0.95161 ± 0.0007), spin 0.68751 (± 1 %), mismatch 8.5·10⁻⁴ (3.5·10⁻³, 1.7·10⁻³ coarser) | passed; marks written with the numbers known |
| Same: merger time | Brügmann et al. 2008 | 200.71 M (201.06 ± 0.42); no trend with resolution | passed narrowly |
| Same: energy and angular momentum at infinity | same | E 0.0362, 0.0371 (0.03506 ± 2 %); J 0.2554, 0.2367 (0.232 ± 0.0063) | **failed** |
| Same: strain by double integration | SXS | mismatch 1.7·10⁻² at all three resolutions | does not converge |
| Characteristic extraction | SXS:BBH_ExtCCE:0001 | strain mismatch 0.30, 0.25 (mark ≤ 10⁻²): failed as written; news 7.0·10⁻⁵, 1.3·10⁻⁴ | passed by a criterion chosen after the first comparison |
| Memory | Mitman et al. 2021 | balance within 5 % at the worldtube r = 30, not at r = 50 | passed at one worldtube |
| Head-on collisions | Sperhake et al. 2011 | 5.6–5.9·10⁻⁴ against 5.56·10⁻⁴ from 2 M; the blind run from 12.74 M not judged; 6.4 and 8 cells per mass | plausibility only |
| Robust stability | Apples with Apples | growth 10.7, 11.5, 10.6 (mark ≤ 3) | **failed**; 1.99, 1.95, 0.78 with the algebraic constraints imposed |
| Gauge waves | same | harmonic slicing: order 3.96–4.01, passed; puncture gauge: lapse wave 1.34× (mark ≤ 0.1) | failed in the puncture gauge; the mark is shown to be wrong |
| Gowdy, expanding | same | runs end at t = 14, 16, 17 (paper 26–28) | **failed**; 37–38 with κ₁/α |
| Gowdy, collapsing | same | Z4c 2.2–2.6 times the paper's error (mark 2); CCZ4 passes | **failed for Z4c** |
| Linear wave, shifted wave, damping rates | theory | all marks | passed |

The grid of the binary (D): 7 levels, outer boundary at 80 M, finest spacing M/32, M/38, M/48 (about 15, 18 and 23 cells per puncture mass), spheres at 30, 40, 50, about 1.8 orbits.

What the documents have **shown** (D), in my reading convincingly (A):
- Robust stability fails because the algebraic constraints are not imposed (10.7 → 1.99; an independent code gives 1.99).
- The end time of the expanding Gowdy run follows from the damping (2καΔt), in two codes; the reference's "Z4c" does not damp Γ̂.
- The drift of an off-centre hole comes from the boundary (0.0187 → 0.0005 when it is moved from 12 to 24).
- The runaway of a coarse hole is triggered by dissipation inside r = 0.5 (inside only: the hole moves 0.239 by t = 20; outside only: 0.003); the weight ε√χ lowers 1.775 to 0.006.
- Short waves grow in refined boxes on flat space with no source (+0.005 per M), and the sign of the growth follows the injection margin (4, 6, 10 give −0.013, +0.005, +0.015).
- Ψ₄ read at a finite radius was too large by (1 + M/2r)⁴; mended in 0.15.

What is **open** (D): the mechanism of the runaway; the cause of the trapped waves and any remedy; why the energy at infinity misses; a remaining factor 1.2–1.6 in the Gowdy rows; whether the falling irreducible mass is the boundary.

### 3.2 Matter [reported, one status paragraph checked]

| Check | Reference and mark | Result | State |
|---|---|---|---|
| Shock tube | Martí & Müller | 0.05 %, 0.7 %, 7 zones (marks 0.1 %, 5 %, ≤ 14) | passed |
| Star at rest, coupled | Font et al. 2002: change of central density ≤ 0.41 % (t = 20), ≤ 3.0 % (4.9 ms), drift ≤ 0.77 % | boundary at 12: 1.82, 9.5, 2.1 %; at 24: 0.13, 4.3, 3.1 % | **failed twice** |
| Oscillation frequencies, boosted star | reference values only | none on record | no mark |
| Migration of an unstable star | Font et al.; Thierfelder et al. | intervals 0.82, 0.66, 0.66 ms (0.84, 0.76, 0.75 ± 0.035); 11 % of the rest mass leaves | **failed 6 of 7** |
| Collapse of an unstable star | Thierfelder et al. | horizon mass +0.6 % (± 1.7 %), rest mass 0.001 % | passed, loose mark, one spacing |
| Binary, Γ = 2, 45 km | Cook et al. 2023: merger 7.80 ± 0.09 ms, 1340 ± 20 Hz, amplitude, convergence | 7.92 ms; 1309 Hz; amplitude inside; 8.01, 8.08, 7.92 ms at 554, 369, 277 m; collapse at 23.7 ms, 16.9 ms, none by 17.4 ms | **failed**, amplitude passed |
| Magnetised merger with neutrinos | Wen et al. 2026: five marks | merger 18.85 ms after 6.8 orbits (17.6 ± 0.5; 5–6), f₂ 2.828 kHz, field growth ×2.8 (≥ 4), luminosity within the factor | G1, G3, G5 passed; **G2, G4 failed**; 369 m against the paper's 223 and 177 m |
| Magnetised star at rest | own rule: loss shrinks at order ≥ 1.5 | order 0.22; with the field divided by 100: 3.7 | **failed**; successor decided (D68), not run |
| Boson and Proca stars | printed digits | 2 of 10 off; an independent solution agrees with Roemer to 2·10⁻⁶ | failed by its mark |
| Boson-star collision | published head-on | horizon 0.98 (0.99); energy 5–10 % low, at half the resolution | not a validation |
| Proca superradiance | Dolan 2018, within 5 % | −4.73 % at one spacing | passed narrowly |
| Scalar Gauss-Bonnet | East & Ripley 2021, 2 % | inside | passed |
| Scalar-induced waves | Ning et al. 2026 | −9.9 % and −10.1 % (marks 10.1 %, 7.5 %); the replacement −2.0 %, −4.6 % | missed; replacement passed |

Shown (D): the early change of the star at rest is the outer boundary (3.2 % → 0.28 % when it is moved from 12 to 24 at h = 0.5); the binary's miss is not the measurement, the dissipation, the merging of boxes or lost rest mass; the project's own hypothesis (the spacing of the outer levels) was refuted by its own judged pair; the magnetised star's loss is the field's work, and the potential's outer boundary makes a spurious field. **Not known (D):** the cause of the binary's non-convergence; the cause of the migration's miss; the cause of G4.

### 3.3 Six causes behind most of the failures (A)

This is the central assessment of the review. The failures look many; the suspects are few, and four of the six are places where Roemer departs from what established codes do by default.

| | Suspect | Checks it touches | Evidence | Standard remedy |
|---|---|---|---|---|
| a | Algebraic constraints not imposed by default (D67) | robust stability; Gowdy collapsing (probably) | shown, repeated in an independent code | impose them every step, as nearly all codes do |
| b | The outer boundary is close (80 M for the binary; 12 to 24 for stars; 1,500 km for the magnetised merger) | star at rest (early change, shown); off-centre hole (shown); energy and momentum at infinity; memory; falling irreducible mass | shown for two, likely for the rest | the same Sommerfeld condition **much farther out**, by more coarse levels; this is cheap with subcycling |
| c | The interface between levels: quadratic in time at every stage, injection, no buffer zones | trapped short waves; noise in l = 4 and in the strain; the memory at r = 50; third-order convergence | shown on flat space, likely on the binary | buffer zones, or fourth-order stage values from the parent |
| d | Dissipation at the puncture | runaway of coarse holes; perhaps the drift at 10 cells per mass | trigger shown, mechanism open | the √χ weight (already written, off), or simply the resolution that production runs use anyway |
| e | The wave zone: cubes of spacing 4/3 to 2 at r = 50, 6 to 9 points per wavelength of the ringdown | energy and angular momentum at infinity; higher modes; strain | (A) not ruled out by the documents | finer and larger outer boxes, spheres at 100 M and beyond, characteristic extraction as the reference |
| f | The join of fluid and spacetime: second-order means between cells and points, star boxes with a few cells of margin, surface interventions that change momentum without a budget, RK3 | binary's merger time and collapse time; the magnetised merger's late merger (G2); perhaps the migration | **not known**; four candidates, none tested | one clean series that changes only the spacing; a momentum budget; wider star boxes; then higher-order coupling |

Apart from these: the fourth-order stencils (limits any long inspiral), the published Ricci term (D80, an alignment that awaits its test), and resolution on one card (G4, the collapse time, the boson-star collision).

## 4. Paths to close the gap, with probabilities

Order matters more than any single item: the cheap experiments that separate causes come first, on the project's own card, and they decide what is worth renting for. Probabilities are for "done and judged within three months of starting", unless stated.

### S-1. Align three defaults with common practice, each after one decisive pair of runs
- **What:** (i) impose the algebraic constraints every step; (ii) the published Ricci term; (iii) the √χ weight of the dissipation. For each: the short binary and one star, with and without, same build, same grid; then the Author decides the default.
- **Why first:** (i) is a shown cause of a failed check, and the reference codes do it; (ii) removes the sentence "not Z4c as published" from every description of the code; (iii) removes a shown failure mode. Each is already implemented as an option.
- **Changes results:** yes; every golden digest of the affected runs. That is the whole cost.
- **Probability:** the pairs show no harm to the binary and the defaults can change: **80 %** for (i), **75 %** for (ii) (the one trial pair on record shows a spin of 0.5456 against 0.5503, which needs explaining first), **65 %** for (iii) (its effect on the waves is unmeasured). Robust stability and the collapsing Gowdy run then pass under D81 with new runs: **85–90 %**. Expanding Gowdy with κ₁/α: **50 %** (CCZ4 at the lowest resolution ends at 33 where 36 is asked).

### S-2. Move the boundary out, and measure how far is far enough
- **What:** one series with the same inner grid and the boundary at 48, 96, 192, 384 M for a single hole to t = 400 (irreducible mass, drift); the same idea for the star at rest (boundary beyond 500 on a refined grid). Then the short binary with the boundary beyond 250 M.
- **Why:** it is the shown cause of two failures and the likely cause of three more, and with subcycling each added coarse level costs little time; memory is the price (one more box per level).
- **Probability:** the series shows the scaling and a distance beyond which the hole's mass and position hold: **85 %**. The star at rest then passes Font's early marks and its drift mark, with frequencies judged against marks: **65 %** (the long drift has two further suspects: the entropy error of MC with HLLE, and the atmosphere threshold). Constraint-preserving conditions on a cube within three months: **15 %**, and with a far boundary they are not needed for the present goals (see S-13).

### S-3. The wave zone and the energy at infinity
- **What:** the short binary with spacing ≤ 2/3 out to r = 100, spheres at 50 to 100 sampled every 0.25 M, the boundary of S-2; judge that three independent numbers agree to 1 %: extrapolated spheres, characteristic extraction, and the balance of initial mass against the horizon (0.0352 on record).
- **Probability:** the three agree to 1 % and the failed row passes under a mark fixed beforehand: **60 %**. The planned run at M/48 with six spheres alone: **35 %** (the plan itself predicts a narrow miss at r = 50). Memory binds: this needs the blocks of the multi-card work, or a rented card.

### S-4. The interface between levels
- **What:** on the flat-space box that shows the growth: buffer zones without interpolated stages; then fourth-order stage values from the parent's Runge-Kutta stages; then weighted restriction in place of injection. One variable at a time.
- **Why:** it is the one shown numerical defect without a remedy, and it limits everything measured in the wave zone.
- **Changes results:** every refined run. The kernels have bit-equal twins, so each variant is written twice.
- **Probability:** the growth is removed on flat space: **65 %**; the remedy carries over to the binary and the strain mismatch falls with resolution: **45 %**. (memory) Established codes met the same reflections at refinement boundaries and answered with buffer zones, higher-order prolongation and more dissipation; the literature on improved moving-puncture gauges is the place to look first.

### S-5. The runaway hole at production resolution
- **What:** one hole at 16 to 24 cells per mass to 1000 M, with and without the weight, boundary beyond 200 M; vary η once.
- **Why:** every run on record had 4 to 12 cells per mass, below what production uses; whether the defect matters at all for real work is unanswered.
- **Probability:** stable to 1000 M with the weight: **80 %**; without it at ≥ 16 cells: **65 %**; the mechanism understood: **35 %**.

### S-6. A long binary: sixth order, eccentricity reduction, error budget
- **What, in order:** eccentricity reduction for punctures (fit the orbital frequency of a short run, correct the momenta, two or three rounds; no kernel changes); sixth-order differences as an option (stencils, advection, dissipation of eighth derivative, six-point prolongation; bands widen, so margins, the memory planner and three kernels change); then an equal-mass binary of 8 to 10 orbits at three resolutions with a Richardson error and a noise-weighted strain mismatch against the catalogue.
- **Probability:** eccentricity reduction works (e < 10⁻³): **85 %**. The sixth-order option, bit-equal on the card: **75 %**. The long binary with strain mismatch ≤ 10⁻³ *and* a stated error budget, within three months: **30 %**; within six months **55 %**; within twelve **75 %**. It depends on S-2, S-3, S-4 and on memory beyond one card.

### S-7. One spinning and one unequal-mass binary; recoil
- **Probability** within six months of S-6: a q = 2 or spinning case against the catalogue **50 %**; a recoil velocity against a published value **45 %**. Without them no outside group will call the vacuum sector on par.

### S-8. The star at rest and the migration: the basics of the fluid
- **What:** h = 0.375 with the boundary of S-2, a 2 × 2 design: fixed against live spacetime, MC with HLLE against WENO-Z or PPM with HLLC; the frequencies F and H1 judged against marks fixed beforehand; then the migration on the planned grid **with the scheme changed on the same grid**, so that box, levels and spacing are not changed together with it.
- **Probability:** star at rest: cause of the drift shown **70 %**, a new check passed **65 %**. Migration passed: **50 %** (11 % of the rest mass leaving, against 1–2 % in the reference, and a second-order scheme at the bounce are not separated yet).

### S-9. The binary of neutron stars: find the cause before renting
- **What, on the project's own card, at N = 64:** (1) a budget of momentum and angular momentum for every intervention at the surface (today only rest mass is budgeted, and the runs part in angular momentum, 0.4–0.6 %); (2) the ghost-layer question: do the star boxes leave the surface at a refinement boundary through the inspiral; (3) wider star boxes; (4) a clean series N = 48, 56, 64 from one build that changes the spacing only.
- **Why:** the three published resolutions were made by different builds, and a series that differs in spacing alone has never been run. Renting for N = 96 and 128 before this is known would repeat the miss.
- **Probability:** the cause shown: **55 %**. A merger time that converges in a clean series at the project's resolutions: **35 %** (the four times on record are not monotonic, so two errors of opposite sign probably compete). The four published marks met at N = 96, 128: **20 %**. A replacement check under D81, passed: **35 %**.

### S-10. Higher-order join of fluid and spacetime, and a tested high-order default
- **What:** fourth-order interpolation of the metric to cells; WENO-Z or MP5 with the positivity limiter as the tested default for binaries; reflection symmetry (it halves memory and cost and is missing today).
- **Changes results:** every matter digest.
- **Probability:** it cures the non-convergence: **40 %**, since the cause is unknown; reflection symmetry working and bit-equal: **75 %**.

### S-11. The magnetised merger and the magnetised star
- **What:** the successor check of D68 for the star (one run at h = 0.12 on the project's card); for the merger, the 221 m run with the cut-off 0.04 (133 GB: rental).
- **Probability:** the star's successor passes: **75 %**. G2 passes at 221 m: **30 %** (the trend is right; the orbit mark stands on "5–6 orbits" and unknown initial-data settings). G4: **30 %** (growth rises with resolution; (memory) 4 % is the usual cut-off for this field, so the paper's 0.4 looks like a misprint, which the documents have shown numerically).

### S-12. The thin passes
Yesterday's VER items stand. In addition (A): the collapse at one spacing, the superradiance rate at one spacing (−4.73 % against a mark of 5 %), the memory at one worldtube with a residual of −6.2 % over l ≤ 4 on record, and the characteristic extraction judged by a criterion chosen after the first comparison are each one resolution away from a different verdict. A second spacing for each is days of work and would turn "passed narrowly" into a statement with an error. Probability that all four hold at a second spacing: **45 %**; that at least three hold: **75 %**.

### S-13. What I would not do now (A)
- Constraint-preserving boundary conditions on a cube (D66 found them unstable in the model). A far boundary answers the present failures; the conditions are a research subject of their own (see §5).
- A spherical outer patch: months of work across the tree, the planner and every band kernel; non-cubic boxes first, and only when a measured need appears.
- More physics (new matter, new formulations) before S-1 to S-5 and S-8, S-9 are judged; D70, D71 and D77 already say so.

*(Sections 5 to 8, the original research, the milestones of par and the lists of what was not read, follow below as they are completed.)*
