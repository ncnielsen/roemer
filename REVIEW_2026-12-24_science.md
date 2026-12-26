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
- **The evidence in numbers [reported, from the website's data file]:** 29 comparisons with published papers: 11 passed, 14 failed, 2 superseded, 2 not judged. Of the 11 passes, one was a first judgement by a mark committed before its run; five were judged again on 23 December with earlier results known; two passed after a failure; two after a changed criterion or measure; one has no commit. The project's headline of 72 % (47 of 65 checks) adds tests against exact solutions and tests that the software equals itself.
- **The honest core of the matter (A):** the passes are mostly at one resolution, with loose or late marks; the failures are kept, numbered and diagnosed. That bookkeeping is better than in most published code papers. The physics evidence is not yet what an outside group would accept as "on par". The age matters too: every piece of physics arrived in thirteen days of releases (0.1 on 11 December, 0.14 on 23 December), and strict judging began on day twelve and turned passes into failures (from 6 failed checks at 0.12 to 16 at 0.14). Breadth was built faster than depth. **Diagnosis, not features, is now what limits the project**, and diagnosis is slower than writing code, for a person and for an AI alike.
- **No document defines par by a test [reported].** Decision D14 puts "feature parity" first; D77 names the basics ("I just want the basics to work, if it works on most other codes"); version 1.0 promises a stable interface and "every check that fails explained", not passed checks. §6 proposes a definition.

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
- **A condition on the way (A, memory):** the damping η of the shift times the time step must stay below about 2 on every level, and with subcycling the outer levels take long steps. Established codes let η fall off with radius; Roemer's η is constant, and the documents record steps with ηΔt of 1.5 to 2 already. Without a radius-dependent η, added coarse levels are limited by the gauge and not by the physics. This is a small change with a bit-equal twin in the kernel, and it **changes results** where it acts.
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
- **Newest evidence, of the morning of 24 December (§7.1):** the merger time depends on the gauge parameter η by 0.26 ms at one spacing. Add as step (0), before the others: the same two values of η at one finer spacing.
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

## 5. The original research

Seven items, in the order of my estimate of their worth to the project. Three numbers are given where they apply: a technically sound result; a refereed publication; the headline hope. "Refereed" assumes the paper is written and submitted by the Author; the time is twelve months unless stated.

| | Item | State | Sound result | Refereed | Headline hope |
|---|---|---|---|---|---|
| S-14 | Equal numbers bit for bit on processor and cards of two vendors | done for one card; several cards in emulation and one real pair | established, scope to state | **60 %** after §4's basics, **35 %** as things stand | a tool others adopt: 25 % |
| S-15 | Verification with marks first, and four findings on published numbers | on record | **80 %** | **40 %** | at least three findings confirmed by the papers' authors: 65 % |
| S-16 | Method details: √χ weight, Ricci term, main-memory expansion, planner for unequal cards | options written, partly measured | 80 % each | as sections of a code paper | – |
| S-17 | Moving excision with comoving shells | hole at rest stable, order mark missed; D82 decided | hole at rest beyond 1000 M: **50 %**; a moving hole: 30 % | a methods paper: 30 % | a binary through merger: **5 %** |
| S-18 | Constraint-preserving outer boundary | unstable on a cube in a linear model; D66 | on a cube: 5–10 %; on a sphere, prototype: 35 % | 15 % | in the solver with boxes and bit-equal cards: 15 % |

### S-14. The instrument itself: the same numbers, bit for bit
- **What is there (D):** no fused multiply-add, fixed orders of summation, the code's own `ln`, `exp` and `pow`; zero differing values in the tests on 33 card models of two vendors; an RTX 4090 and a Radeon RX 9070 XT in two computers agreeing to the last bit in blocks; several cards in one computer in emulation only.
- **Assessment (A):** this is the project's most original property and the one an outside group would want. As far as the readers and I know (memory), no numerical-relativity code claims it. It is an engineering property with a scientific use: a result can be repeated exactly by anyone with a card, a difference between two runs is always a difference of physics or of code, and the processor path becomes a complete oracle for the card. The project's paper draft (`paper/paper.md`) rightly rests on it and claims no new method.
- **What a paper needs measured:** (1) the price of exactness: speed against a build that allows contraction, on the same card (no such number exists); (2) scaling measured on two to eight real cards, where only a model exists (3.6 and 7.3 times for four and eight cards) and one real pair gave 1.5 to 1.6; (3) the scope stated exactly. The code review of the same day lists what narrows it today: older tests that accept 10⁻¹³ (C-42), four diagnostics summed in an order that depends on thread scheduling (C-12), the state after a failed step on several cards.
- **Paths:** measure (1) on the project's card, days. Measure (2) when several real cards run. State (3) on the site and in the paper.
- **Probability:** a software or methods paper refereed and accepted: **60 %** if submitted after the basics of §4 pass, **35 %** if submitted now, because a referee will open the verification table first and find more failures than passes against papers, a project of weeks, and no user. (memory) Check the venue's current rules on the age of a project and on code written with an AI before choosing it.

### S-15. Verification with marks fixed first, and what it found in the literature
- **What is there (D):** marks committed before runs (D53, D81), failures kept, five testbed diagnoses repeated in an independent code. Along the way four findings about published numbers: the reference's "Z4c" does not damp Γ̂; a published mark for the gauge wave in the puncture gauge is wrong (a spectral solution and an independent code agree with Roemer); a paper's text gives an extraction radius of 40 where its figures show 30; a paper's stated cut-off of 0.4 reproduces its field strength only as 0.04. And one fault of its own found the same way (Ψ₄ too large by (1 + M/2r)⁴).
- **Assessment (A):** small results, real ones, and of a kind the field has little of: an independent reproduction of standard testbeds with the reason for every number. This is publishable as a short paper or as the verification section of the code paper. Each finding about someone else's paper must go to its authors first; that is the Author's to do, and until it is done none of the four should be stated publicly as an error of the paper.
- **Probability:** at least three of the four confirmed by the authors: **65 %**. A refereed paper built on the reproduction within nine months: **40 %**.

### S-16. Method details
- **The √χ weight of the dissipation (D):** adopted from the literature; it cuts the drift of an under-resolved hole from 1.775 to 0.0064 with the orders kept. (A) Not new; the controlled diagnosis is the contribution. It needs the binary at three resolutions (S-1, S-5).
- **The Ricci term (D):** the default takes the evolved Γ̃ where published Z4c takes the metric's; the published form reproduces the published gauge-wave numbers, with 5.9 times the default's error. (A) A known freedom; one paragraph in a paper, and a default to settle (S-1).
- **Expansion into main memory (D):** slabs streamed from host memory, bit-equal, 2.7 times slower on one grid; costs on trees are estimates. (A) New in this field as far as I know (memory); a subsection once measured on a tree.
- **The planner for unequal cards (D):** times cards and links and minimises the predicted step; within 3–4 % for binaries, 35 % off for a small box. (A) An established idea; worth one table of predicted against measured.

### S-17. Moving excision with comoving shells [the decision document checked]
- **Question (D):** to cut moving holes out of the grid in the generalized harmonic code, through a merger; punctures serve neither that formulation nor scalar Gauss-Bonnet gravity. The built-in excision works at rest only.
- **State (D):** a jagged Cartesian cut was closed by its rule fixed beforehand (six closures, none stable and of order 3 when moving). The shell of six patches: on a scalar field, stable on four grids to 200 M with the dissipation raised to 0.3 (the designed 0.1 was unstable, and a pass at 200 M had hidden it), moving order 3.5 to 3.7, shell alone 2.58 where 3 was asked. With Einstein's equations, spin 0.7, at rest: stable on four grids for 100 M; order 2.67 between the coarsest and finest grid, asked 3; the errors fall unevenly (1.00·10⁻⁴, 9.25·10⁻⁵, 9.98·10⁻⁶, 1.58·10⁻⁵ on M/12, 16, 20, 24), with a pattern by the parity of the number of steps across the shell, and the largest error two layers from the inner edge.
- **Decided (D82, 24 December):** two finer grids, marks fixed now (order at least 3 by least squares over six grids and from M/12 to M/32, so M/32 needs at most 5.3·10⁻⁶); the shell with a box only if both marks are met; otherwise the research on this design stops.
- **Assessment (A):** the decision is well made: the marks use all six grids, not a neighbouring pair, and the stop is clear. By my arithmetic the project's own prediction for the two new grids (2·10⁻⁶ and 4.5·10⁻⁶) would meet both marks narrowly (least-squares order about 3.9; coarsest to finest 3.2). A parity pattern with the largest error at a fixed distance from the inner edge points to a detail of the closure there (the centring of the extrapolation, or the seams) more than to the design; an error map split by parity would tell. The difficult part is all ahead: an edge that must stay inside a changing horizon, a live gauge (every Einstein test so far freezes the gauge on an exact solution), control of the shell's centre and radius by feedback as in the spectral codes, two shells, the merger. (memory) Second-order forms of summation-by-parts closures and penalties exist and are not tried.
- **Probability:** stage B meets both marks: **45 %**. Stage C then meets all of its: 40 % (the document's own figure), so the design goes on past both: **about 20 %**. A hole at rest, stable and convergent beyond 1000 M: 50 %. A uniformly moving hole: 30 %. One orbit: 10 %. Through a merger within twelve months: **5 %**. A methods paper on Einstein's equations on the shell, at rest and boosted: 30 %.
- **Worth (A):** if it worked it would open something new: binaries in gravity beyond Einstein's on one card. The distance is that of years in the codes that have it. The time limit that D82 sets is right.

### S-18. Outer boundaries
- **State (D):** every constraint-preserving condition tried on a cube in a linear model of Z4c was unstable (one on a flat face already, one only with edges, a damping layer within two crossings); today's Sommerfeld condition stays bounded. D66 keeps it and moves it out. Nothing was tried in the solver. The model also finds the condition of an established code unstable with the solver's stencils, so the verdict holds for this discretisation.
- **Assessment (A, memory):** conditions that replace equations at edges and corners are an open problem, and Z4c with the puncture gauge has no energy estimate; growth that is faster on the finer grid suggests ill-posedness, not resolution. Published constraint-preserving conditions for Z4c live on spheres. Not tried: a spherical boundary (the six-patch shell of S-17 is that grid), penalties for the harmonic system on a cube, and the radius-dependent η of S-2.
- **Probability:** on a cube within three months: **5–10 %**. On a sphere: 35 % as a research prototype, 15 % in the solver with boxes and bit-equal cards. **Not needed for the present goals: 85–90 %** that a far boundary suffices (the documents estimate that doubling the distance costs a binary 0.9 % in work and 20 % in memory).
- **Cheapest next step:** the four prepared star runs with marks (about half an hour of the card, not yet run), then S-2.

### S-21. What to make of the seven together (A)
1. **The instrument is the discovery.** A numerical-relativity code on one card that gives the same bits on two vendors' hardware, with its verification on record, failures included, is what is new here. Publish that first, after the basics pass.
3. **Two studies are rightly time-limited:** S-17 by D82, S-18 by D66.
5. Nothing in the original research should be given as a reason to trust the code. The reasons are in §3, and they are not yet sufficient.

## 6. What "at par" would mean, and the chances of reaching it

### S-22. A definition by test, for the Author to adopt or change
Three milestones that an outside group would accept, each with what it needs:

| | Milestone | Needs | Cost (A, a reader's arithmetic from the project's measured speeds) | 3 months | 6 months | 12 months |
|---|---|---|---|---|---|---|
| M1 | **Black holes:** ten orbits, equal masses, three resolutions (M/48, M/64, M/80), boundary beyond 400 M, characteristic extraction; strain mismatch against the catalogue below 10⁻³ with a shown order and a phase-error budget; the head-on check passed | S-1 to S-6; memory beyond 24 GB (M/64 does not fit one such card) | about 380 hours of the project's card, or about 90 hours of a rented H100 ($240 to 400) | **25 %** | **50 %** | **75 %** |
| M1+ | M1 and one spinning or unequal-mass binary and one recoil against published values | S-7 | the same again | 10 % | 30 % | 60 % |
| M2 | **Neutron stars without fields:** star at rest and migration passed; the published Γ = 2 binary with its marks, or a replacement under D81; then a merger with a nuclear table at three resolutions down to about 180 m with a merger time that converges | S-8 to S-10; fluids over several cards (planned for 0.16) or cards above 100 GB | 127 million points, about 400 GB and 220 H100-hours a run at 180 m ($600 to 1,000); a leaner layout 100 GB and 100 hours | **10 %** | **30 %** | **50 %** |
| M3 | **Magnetised mergers with neutrinos:** the published merger at 223 and 177 m with all five criteria | M2; fields and neutrinos over several cards; 130 to 160 GB | about 220 H100-hours a run | **3 %** | **10 %** | **25 %** |

The basis of the numbers: features arrive in days here; diagnosis is slower; one card serves the release tests (about eleven hours a release) and every experiment; for black holes money is not the limit, card time and diagnosis are; for neutron stars the cause of the non-convergence is unknown and may lie in the method, not in the set-up.

The eight basics of D77 (star at rest, migrating star, merger without fields, single magnetised star, waves at infinity, head-on collision, noise on flat space, Gowdy), all passed under marks fixed first: within three months **12 %**; six of the eight: **50 %**. The merger without fields is the hard one.

### S-23. Two things that cost no card time (A)
- **A result repeated by someone outside.** The project has one author and, by its own record, no users yet. The property of S-14 makes an outside repetition unusually cheap and unusually strong: a stranger with the same model of card should get the same bits. One such repetition, published with the stranger's name, is worth more to an outside group than another passed check. If someone tries with a tested card: 90 % that the bits agree.
- **An independent reading of the code that makes the results.** It is already in the plan for 0.16. The AI wrote 1,805 of 1,923 commits by the site's own count, and the reviews so far, this one included, were made by AI as well. A human relativist reading the right-hand sides once is a different kind of evidence.

## 7. Order of work, on one page

| Step | What | Where | Decides |
|---|---|---|---|
| 1 | S-1: three defaults, each a pair of runs; S-5: the hole at production resolution | own card, days | whether three failed rows close by alignment |
| 2 | S-2: boundary series with a radius-dependent η; the four prepared star runs | own card, days | how far is far enough; the star at rest |
| 3 | S-8: star at rest 2 × 2 with frequencies; migration with the scheme changed on the same grid | own card, 1–2 weeks | whether the fluid's basics hold |
| 4 | S-9: momentum budget, ghost layers, wider boxes, the clean series N = 48, 56, 64 | own card, 2–4 weeks | whether renting for neutron stars is worthwhile |
| 5 | S-4: the interface between levels on the flat box; S-3: the wave zone | own card, then memory | the quality of every wave result |
| 6 | S-12: a second spacing for the four thin passes | own card, days | which passes are real |
| 7 | S-6: eccentricity reduction, sixth order, then M1 | weeks to months; rental | par for black holes |
| 8 | S-10, S-11, then M2 | months; rental | par for neutron stars |
| beside | S-20 step (1), if the Author lifts the pause for it; S-14's price of exactness; S-15's letters to authors; S-23 | own card, days; no card | the original research |

Steps 1 to 4 and 6 need no rental and no new feature. They are where the probabilities of this file are highest and the cost lowest, and they are what decisions D70, D71 and D77 already ask for.

### 7.1 What was already running when this review was finished [checked: the coordination log, entries of 24 December 06:03 and 06:05]

Other sessions were at work on several of the steps above while this file was written. Do not ask for them twice; read their verdicts first.

- **S-1:** six runs of the published Ricci term are queued on the card (about five hours); two runs of the short binary for the dissipation weight follow. The weight has joined the integration branch of 0.15, off by default.
- **S-3:** the short binary at M/48 is queued.
- **S-8, S-18:** the migration run is in the queue; the four prepared star runs for the boundary have ended and await judging by their committed rule.
- **S-9:** the runs with three values of η have ended. Merger times read at r = 200 for η = 0.05, 0.15, 0.25: 7.362, 7.502, 7.619 ms; later with larger η, 0.26 ms over the range, opposite in sign to the prediction made beforehand. The second judged pair also refutes the spacing of the outer levels (+0.011 ms). The diagnosing session recommends no rental for N = 96 and 128; I agree.
- **S-11:** the two diagnostic runs of the magnetised star are through; by the plan's own rule the cause is not decided (three of four conditions met, the fourth not). The successor check of D68 is running.
- **S-17:** stage B (M/28 and M/32) runs on the processor until about 09:30.
- **The head-on collision:** the fine run is complete; the coarse one has started.

**On the newest result (A).** A merger time that moves by 0.26 ms when a gauge parameter changes (about 53 units of time with G = c = M☉ = 1, or about 18 times the binary's mass) is truncation error: by my estimate the choice of coordinates can shift a time read at r = 200 by a few units, not by fifty. The diagnosing session says the same. That makes the spread over η a **meter of the error that costs two runs**: repeat η = 0.05 and 0.25 at one finer spacing. If the spread shrinks at about the expected order, the scatter of the old series is resolution acting through the gauge, every merger time gets an error bar from it, and the remedy is where the shift is resolved (the levels around the stars, the product ηΔt on the coarse ones, a radius-dependent η as in S-2). If it does not shrink, the defect is in how the shift enters the fluid's update or the transfer between levels, and that is where to read the code. Probability that the spread shrinks at order 1.5 or better: **60 %**. This is the cheapest next experiment for the binary and belongs before the clean series of S-9.

## 8. What was not read

- **Vacuum reader:** the ten-checks plans and results beyond the READMEs; the short-waves, runaway-hole, published-Ricci, algebraic-constraints and dissipation-weight plans; most of the plans for characteristic extraction and memory; the release gate of 0.14; most of the convergence audit. No source code, no run files.
- **Matter reader:** the plan of marks of the soft checks and the plan of the merger's miss beyond searches; four result folders of the magnetised merger; the guide chapters on boson and Proca stars and cosmology; any code beyond two file headers (atmosphere, recovery and the placing of ghost layers are taken from the guide).
- **Methods reader:** module headers and searches, not whole files; symmetry boundaries, the default damping constants and multi-card runs with matter were not checked; "not found" means a search did not find it.
- **Research readers:** for excision, the first plan, the first literature check and the early stage results; source code beyond module headers. Papers after mid-2026 that the documents cite cannot be verified from memory.
- **Plans reader:** decisions D1 to D54 beyond a keyword search; several plans beyond their first pages; the changelog bodies before 0.14.
- **Nobody ran anything.** No published number was checked against its paper. Every statement marked (memory) needs the paper opened before it is used.

