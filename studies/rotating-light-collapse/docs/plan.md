# Plan: rotating light that collapses to a spinning black hole

Draft 1, 16 Dec 2026. Designed by the Author with the assistance of an AI; the work is carried out with an AI assistant, and reviews at the gates in
section 10 are done by the Author with the assistance of an AI. The Author decides when it starts and what is published. Started 17 Dec 2026, in parallel with release 0.10. It doesn't affect release 0.9, and it replaces the pump study's remaining runs, which are
cancelled.

Marks: **[checked]** computed or run for this plan (the code is in `../prototype`), **[read]** taken from a paper's text or from the software,
**[guess]** my expectation, to be tested.

## 1. The question

Light carries energy and can carry rotation (angular momentum). Packed tightly enough, it collapses to a black hole. But a black hole of
mass M can hold at most J = M² of rotation. **What happens to light that brings as much rotation as a hole can hold, or more?** Does the rotation hold the
collapse up? Where does the excess go? How fast does the hole spin?

### Why this is open
**Light that is symmetric about an axis carries no net rotation about it.** With the magnetic field written as F_ij = ∂_iA_j − ∂_jA_i, the momentum density along
the axis angle is S_φ = E^j F_φj/4π = −E^j ∂_jA_φ/4π. Without charges ∂_j(√γ E^j) = 0, so √γ S_φ is a total divergence, and its integral over all of space is
zero. Rotating light therefore needs a simulation in three full dimensions. The published simulations of collapsing light all assume symmetry about an axis:

| Work | Light | Rotation |
|---|---|---|
| Baumgarte, Gundlach & Hilditch 2019, arXiv:1909.00850 | dipole waves | none |
| Perez Mendoza & Baumgarte 2021, arXiv:2104.03980 | dipole and quadrupole waves | none |
| Reid & Choptuik 2023, arXiv:2308.03943 | four families | "we limit our investigation to the case of zero angular momentum" |
| Expósito Patiño, Cardoso & Rüter, July 2026, arXiv:2607.15761 | single pulses and head-on collisions | none |

Rotation has been studied for other things: a complex scalar field built so that its energy is symmetric (Choptuik et al. 2004, gr-qc/0405101; Marouda et al.
2025, arXiv:2511.04649), a gas of radiation (Baumgarte & Gundlach 2016, arXiv:1603.04373; theory in arXiv:1608.00491) and gravitational waves in five dimensions
(Dias, Gundlach & Santos, October 2026, arXiv:2610.22475). In the first two the hole's spin J/M² goes to zero at the threshold.

**Before starting, check again that nobody has done it.** List the papers that cite the four works in the table (`https://inspirehep.net/api/literature?q=refersto:recid:…`)
and read every new one. On 16 Dec there were 29 and 17 for the first two, none with rotating light **[checked]**. The July 2026 group is the likeliest to do it next.

### Added 17 Dec 2026 (literature check, accepted by the Author)
From `literature_check_2026-12-17.md`:
- **Two outcomes to read the results against (Q3):** the spin going to zero at the threshold, as for the scalar field and the radiation fluid, or approaching
  the maximum at an extremal threshold, as proven for charged collapse (Kehle & Unger, arXiv:2402.10190) and simulated by East (arXiv:2511.20567), who names
  rotating matter approaching extremal Kerr as the open analogue. Q3 reports which of the two the light follows.
- **A prediction to test (Q5):** without symmetry, the modes carrying angular momentum may die away towards the axisymmetric critical solution (Pretorius,
  arXiv:2612.21206). Near the threshold, look for the energy splitting off the centre.
- **An extra diagnostic:** the compactness of rotating near-threshold states against the hoop conjecture (Croft, García-Moreno & Pani, arXiv:2611.13266,
  who call for faster-rotating matter than dust). Measured on data the study already produces.
- **Optional, stage 2:** trace the threshold against κ with automatic differentiation (Bambague et al., arXiv:2610.01964), if bisection proves too costly.
- Repeat the literature check at Gate 1.

## 2. The experiment: one knob for the rotation

A short pulse comes in from all sides, focuses at the origin and leaves again. It is an exact solution of Maxwell's equations in flat space, the tightest focus
light allows, and it has one knob, κ, that changes **only** its rotation. Units G = c = 1, Gaussian (energy density (E² + B²)/8π).

With G(u) = (A/√2) exp(−(u − r₀)²/2σ²), c = G cos ω(u − r₀), s = G sin ω(u − r₀) and [q](t, r) = (q(t + r) − q(t − r))/r:

```text
electric dipole  p = ([c], κ[s], 0)          magnetic dipole  m = (0, √(1−κ²) [s], 0)
E = D(p) − n × ∂_t m′      B = D(m) + n × ∂_t p′      D(v) = −(v″ + v′/r) + n (n·(v″ − v′/r))      ′ = ∂_r, n = x/r
at r = 0:  E = −(4/3)(c‴, κ s‴, 0),  B = −(4/3)(0, √(1−κ²) s‴, 0), taken at u = t
U = ⅔∫(c″² + s″²)du      J_z = ⅔ κ ∫(c′s″ − s′c″)du
```

**[checked]** by volume integrals and by differences, for κ = 1, 0.75, 0.5, 0.25 and 0: Maxwell's equations hold to 10⁻¹²; the energy U, the energy density
at the centre at every moment, the total momentum (zero) and the centre of energy (within 0.001) are the same; J = κ J_max. After solving the constraints the masses agree to
0.05%. So any difference between κ = 1 and κ = 0 is due to rotation, not to shape. (Away from the centre the momentary density differs: for κ < 1 it pulsates about the same average.)

Only ωM matters, so ω = 1 throughout. Baseline: σ = 2 (about one oscillation), r₀ = 4σ = 8. Then U = 2.12325 A² and J = 1.62475 κA². Check values from constraint-solved data
(97³ points, spacing 0.4, κ = 1) **[checked]**:

| A | U | M | J | J/M² |
|---|---|---|---|---|
| 0.4 | 0.340 | 0.326 | 0.260 | 2.44 |
| 0.6 | 0.764 | 0.702 | 0.585 | 1.19 |
| 0.7 | 1.040 | 0.930 | 0.796 | 0.92 |
| 0.8 | 1.359 | 1.180 | 1.040 | 0.75 |
| 0.9 | 1.720 | 1.449 | 1.316 | 0.63 |
| 1.0 | 2.123 | 1.733 | 1.625 | 0.54 |

J = M² lies at A ≈ 0.67, M ≈ 0.85. A longer pulse carries more rotation per energy: J_max/U = 0.765, 0.869 and 0.919 for σ = 2, 3 and 4.

**Constraint-solved start.** Conformally flat, maximal slice, light and extrinsic curvature as in `initial_data::solve_with_momentum` (J is then exactly the flat value). Start the lapse at
ψ⁻², the shift at zero.

## 3. Questions and rules, fixed before the runs

### When a run counts
- **Collapse:** the horizon finder returns a surface with |Θ| < 10⁻² in three successive searches, at least 8 cells in mean radius, whose irreducible mass doesn't
  fall, **and** the direct test (`trapped.rs`) changes sign within 15% of that radius.
- **Dispersal:** the largest energy density is below 1% of its peak, the lapse is above 0.9 everywhere, and less than 1% of J is left inside r = 4.
- **Undecided** is a result of its own. Continue to t = 150, then repeat with one more level. Never count it as either.
- **Rotation must be accounted for.** J in the light outside the horizon, plus J of the hole, plus J that left through the sphere at r = 12, must equal the initial J to 1% at all
  times up to the decision. Otherwise the run is not used. The coarse grid won't reach that; it is for scouting and for finding brackets only.
- **Resolution:** a number is quoted only if the three grids of section 6 give it in order and the two finer ones differ by less than a third of the effect claimed.

### The questions
| | Question | Measure | Rule |
|---|---|---|---|
| Q1 | Does rotation hold the collapse up? | threshold U\*(κ) in flat energy, for κ = 1, 0.75, 0.5, 0.25, 0 | yes, if U\*(1)/U\*(0) − 1 exceeds three times the combined error (last bracket plus difference of the two finer grids) |
| Q2 | Can light with J > M² collapse at all? | J/M² at the threshold for κ = 1, σ = 2 and 3 | yes, if a run with J/M² > 1 + 3 × its error counts as collapse |
| Q3 | What hole is left? | its M, J and spin χ as fractions of the total, against U/U\* | curves with error bars from three grids; χ must stay below 1 |
| Q4 | Where does the excess go? | energy and J carried off by light; the rest is attributed to gravitational waves | quoted only if the budget closes to 1% |
| Q5 (optional) | Does χ go to zero at the threshold, and how does the density scale? | χ and ρ_max against \|U − U\*\| | a power law over at least two decades; exponent with error; compared with 0.145 to 0.149 for light without rotation |

**[guess]** U\*(1) is higher than U\*(0) by some 5 to 30%, and near the threshold the hole keeps clearly less than all the mass and rotation. Write down your own
expectation before stage 2 as well.

### What each outcome would mean
- **Rotation raises the threshold:** the first measurement of rotation holding up light against its own gravity.
- **No change:** also new, and surprising at J ≈ M².
- **Collapse with J > M²:** then show how the excess leaves. **No collapse with J > M²:** then show that this holds for σ = 3 too before claiming a barrier.

## 4. What the software must provide

Findings on the release candidate (4800fca): the refinement copies every field a grid has (`refinement.rs:101-144`, `refine.cu` with `nf` fields), and the light pulse runs through nested
boxes on the processor with errors that fall at about fourth order **[checked]**. So most of it is there. Missing:

| | What | Accepted when |
|---|---|---|
| S1 | Light on the refined tree: its layouts make grids without light (`refinement_tree.rs:182, 191, 404`); the same on the GPU | V2 passes, processor and GPU equal bit for bit |
| S2 | Initial data "light pulse" in a run file, the solve on the GPU (`solve_with_momentum_using`). One solve with spacing 0.25 out to 32 and one with spacing 1 out to 128, blended smoothly between r = 18 and 24 | V4 passes; the constraints are at most twice those of the fine solve alone |
| S3 | Observers: energy and J of the light inside spheres and their flux through them (section 7); the centre (energy density, E² − B², proper time); the direct test for trapped surfaces | V2, V6, V7 |
| S4 | Watch div E and div B. If either exceeds 10⁻² of \|E\|/σ in the region r < 12, add damped cleaning fields | the limit holds in all runs used |
| S5 | A negative lapse outside a horizon stops the run with a message | a test |
| S6 | Checkpoint, resume and branching for these runs | a resumed run equals a straight one bit for bit |

Please don't write a fifth run loop for this (finding 5.6 of the review of 16 Dec). If the single loop and the registry for extensions (5.10) come first, this study is their natural
first test: the pulse registers as initial data, the light budget as an observer.

**S4, the software (17 Dec 2026).** The watch: `maxwell::em_constraints(grid, centre, radius)` gives the RMS and
largest |D_iE^i| = |γ^(−1/2) ∂_i(√γ E^i)| and |D_iB^i| in a ball, with |E| and |B| for scale; `relative_to(σ)` is
the measure of the table (max divergence × σ / max |E|, at most 10⁻²). Cheap, one pass; an observer can call it once
the single run loop has a place for it. The cleaning, an option: the matter `MaxwellCleaning { kappa }` (fields
E, B, Ψ, φ) evolves the extended system of Komissarov (2007, MNRAS 382, 995) in the 3+1 form of Palenzuela, Lehner
and Yoshida (2010, Phys. Rev. D 81, 084007, eqs. 23–30): −αγ^(ij)∂_jΨ added to ∂_tE^i, −αγ^(ij)∂_jφ to ∂_tB^i,
∂_tΨ = β^j∂_jΨ − αD_iE^i − ακΨ, ∂_tφ = β^j∂_jφ − αD_iB^i − ακφ. A violation then travels at the speed of light and
falls as e^(−κt/2). Processor and GPU agree bit for bit (emulated); plain `Maxwell` is unchanged, so every run stays
as it was. Not yet done: choosing it from a run file (the run loop is being rewritten) and the refined tree (S1).
Tests: `solver/tests/maxwell_cleaning.rs`, `maxwell::tests::cleaning_terms_on_a_curved_slice`, GP-S4 in the GPU
crate.

**S4, the Author's decision (18 Dec 2026).** The measure is taken on the finest box at each point: every point of
the region r < 12 counts once, on the finest box that holds the divergence's stencil there, because a coarser box's
own stencil error where a finer box resolves the field is not a constraint violation (on the coarse grid the measure
taken over every box holding the ball was 1.2·10⁻² at t = 0, where the field is exact). The `em_constraints`
observer does this (its columns unchanged). On V2's coarse grid it barely changes the numbers (1.16·10⁻² at t = 0,
2.3·10⁻² and 2.9·10⁻² while the light crosses): the ball reaches beyond the box of spacing 0.25 into the one of
spacing 0.5, which is the finest box where most of the pulse lies, so the limit still asks for the cleaning or the
medium grid there; inside r < 7 it is 7.9·10⁻⁴ at t = 0 (`docs/software.md`).

## 5. Validation, before any new physics

| | Test | Target |
|---|---|---|
| V1 | The pulse's formulas | `cargo test --release` in `../prototype`: three tests pass **[checked]** |
| V2 | A very weak pulse through all boxes, against the exact solution, to t = 14 | U and J kept to 2% on the coarse grid (1.2% at t = 4 **[checked]**), 1% on the medium and 0.5% on the fine one, i.e. fourth order: factors of about 2.4 and 2.1 |
| V3 | Mirror image: J → −J, everything else equal. Swapping (E, B) → (B, −E): the geometry unchanged | to rounding |
| V4 | Constraint-solved data | the table in section 2 to 0.5%; J from the surface integral equal to the flat value to 10⁻³ |
| V5 | **A published result:** the dipole data of Baumgarte et al. 2019, Ē^φ = −8η e^{−r²} (σ = 1), threshold η\* = 0.912895, mass there 0.84398 **[checked]** | our η\* within 1% on the medium grid and converging |
| V6 | A Kerr hole of spin 0.9, at M/32 and M/48 | mass and spin to 1%; both horizon tests agree |
| V7 | Collapse at A = 1.2, κ = 1 and 0, on three grids | the budgets close to 1%; mass and spin converge |

**About V5.** Reid & Choptuik report 0.258 and 0.997 for what should be the same data as 0.913 and 3.53, and suspect "some unaccounted for factor". The ratios are 3.538 and 3.541,
and √(4π) = 3.545: Gaussian against Heaviside–Lorentz units **[checked]**. So both papers agree, and V5 will confirm it. That is worth a sentence in the paper.

## 6. Grids and cost

Nested boxes centred on the origin, half-widths 128, 64, 32, 16, 8, 4, 2, 1 (and 0.5 near the threshold). **The three grids differ in the number of points and in nothing else**: same boxes, same
file, same build. (Study 4's grids didn't, and that cost it its convergence test.)

| Grid | Points per side | Spacing at r < 16 | Finest | Memory | Time to t = 60 / 150 |
|---|---|---|---|---|---|
| coarse | 65 | 0.50 | 0.031 | 4.4 GB | 6 / 15 min |
| medium | 81 | 0.40 | 0.025 | 8.6 GB | 15 / 37 min |
| fine | 97 | 0.33 | 0.021 | 14.7 GB | 31 / 77 min |

Times are estimates for the RTX 4090 (13.3 ns per point and right-hand side, scaled to 28 fields, plus 30%). Measure one run and correct them before stage 2. A ninth level doubles the time.

Evolution: Z4c with κ₁ = 0.02, Courant 0.25, dissipation 0.1; "1+log" lapse; Gamma-driver shift with η = 1/M (η Δt is then about 1 on the coarsest level; the limit is about 2.5). Near the threshold use no shift (`shift =
"frozen"`), as both groups did there; if the lapse forms a steep front, try the shock-avoiding condition of Baumgarte & Hilditch 2022 (arXiv:2207.06376), which the software doesn't have yet.

## 7. What to measure

- **Hole:** irreducible mass, J and spin from the horizon; M² = M_irr² + J²/4M_irr². Search with l up to 8, from several starting radii (0.3, 0.5, 0.75, 1 and 1.4 M), every 0.5 in time once the lapse is below 0.4.
- **Light outside the hole:** J = ∫ S_φ √γ d³x, with S_i = ε_ijk E^j B^k/4π.
- **Outflow through a sphere** (r = 6, 10, 12; n_i = x_i/r; angles Ω):

```text
energy    dE/dt = ∮ α √γ (α S^i − ρ β^i + β^i S_jβ^j/α − S^i_j β^j) n_i r² dΩ
rotation  dJ/dt = ∮ √γ (α S^i_φ − β^i S_φ) n_i r² dΩ
S_ij = [−E_iE_j − B_iB_j + ½γ_ij(E² + B²)]/4π
```

- **Total mass:** use the value of the constraint solve. The surface formula at finite radius is off by a factor of about ψ³, and the software's ADM J by 1/ψ² (it uses the flat area, as its notes say); use
  the Komar form for J.
- **Centre:** largest energy density, E² − B², and the proper time there.
- **Gravitational waves:** they travel together with the light, so Ψ₄ close in is contaminated. Take their share as the remainder of the budget, and confirm it with one wide run (medium grid, the box of half-width 32 refined once more).

## 8. Traps, met on 16 Dec with four focused beams

1. **A coarse grid invents collapse, or hurries it.** At one strength the hole appeared at t ≈ 13 on the coarse grid and 17 on the finer one; at a weaker one at 15.5 and 18. The coarse grid had lost 16% of the rotation
   inside r = 2, the finer one 4%. Hence the 1% rule.
2. **Runs stopped too early.** At t = 16 the finer grid showed no horizon, at t = 17.2 it did. Hence "undecided".
3. **Either test can miss a small, fast-spinning hole.** At spin 0.94 and 4 cells in radius the finder followed a hole for nine time units that the direct test never saw. Use several starting radii and l, and
   count only holes of 8 cells or more.
4. **The lapse slips below zero** (to −0.01) inside. Harmless inside a horizon, fatal outside.
5. **Holes near the threshold shrink below the grid.** At A = 0.6, κ = 0 the finder lost the horizon after two finds. Add a level there.
6. **A collapsed lapse is not a horizon.** At the centre time can almost stand still for long before anything is trapped.
7. **A ring-shaped trapped region** is possible and neither test would see it. Look at the lapse and the expansion in the plane z = 0 whenever a run is undecided.

## 9. The runs

| Stage | Runs | Grid | About |
|---|---|---|---|
| 1 Scouting | A = 0.3 to 1.0 in steps of 0.1, κ = 1 and 0, to t = 60 | coarse | 4 h |
| 2 Thresholds | bisection in A to 10⁻³, κ = 1, 0.75, 0.5, 0.25, 0; then κ = 1 and 0 on the finer grids, starting from the bracket found | all three | 25 h |
| 3 The hole | U/U\* = 1.02, 1.05, 1.1, 1.2, 1.5, 2 for κ = 1, 0.5, 0, to t = 150; κ = 1 on all three grids | medium | 20 h |
| 4 A longer pulse | σ = 3, r₀ = 12: thresholds for κ = 1 and 0, and four strengths above | medium | 10 h |
| 5 Optional: close to the threshold | bisection to 10⁻⁶ for κ = 1 and 0, two more levels | medium | to be estimated after stage 2 |
| 6 Film | κ = 1 and κ = 0 side by side at the same energy between the two thresholds, A ≈ 0.6 (one collapses, one doesn't, if the hint above holds): energy density and lapse in the planes z = 0 and y = 0 | medium | 2 h |

All of it fits the RTX 4090 at home, in about three days. No rental is needed. Queue it only when the card isn't needed for a release, and never beside another run.

### First results: scouting on the processor, 16 Dec
The prototype, boxes of half-width 16 to 0.75, finest spacing 0.031, to t = 25 (logs in `../prototype/scouting_2026-12-16`):

| A | Mass M | J/M² with rotation | κ = 0, no rotation | κ = 1, full rotation |
|---|---|---|---|---|
| 0.6 | 0.70 | 1.19 | **collapse:** horizon at t = 17, then too small for the finder; the direct test keeps seeing it to the end | **no horizon by t = 25;** J inside r = 1.1 falls from 0.46 to 0.20, so light is leaving |
| 0.7 | 0.93 | 0.92 | horizon from t = 17 | horizon from t = 22, spin 0.87, 97% of the mass |
| 0.8 | 1.18 | 0.75 | horizon from t = 17.5 | horizon from t = 20, spin 0.73 |

**The same energy and the same mass: without rotation it collapses, with rotation it doesn't, or later.** That points to "yes" for Q1, with a threshold below A = 0.6 for κ = 0 and between 0.6 and
0.7 for κ = 1. It is a hint, not a result: one coarse grid; the holes come out with up to 102% of the mass and J grows by up to 4.5%; and at A = 0.6, κ = 1 the peak density was still
rising at the end, so by the rules of section 3 that run is undecided.

## 10. Gates: what goes to review, and when

Nothing after a gate starts before the Author has seen the review's answer.

- **Gate 1, after section 5 and stage 1.** Hand over: the commit, the table of V1 to V7 with numbers, the scouting table, the repeated search for earlier work, the measured run times, anything that had to
  be changed in this plan.
- **Gate 2, after stage 4, before any text is written.** Hand over: every run in one table (grid, A, κ, σ, outcome, budgets, M, J, χ), the data files, the scripts, and one sentence per question Q1 to Q4
  with its number and error. Include the runs that failed or were undecided.
- **Gate 3, the draft** of the paper and the website page.

Ask for a fresh look at the data, not at your conclusions: hand over the numbers first and your reading of them last.

## 11. The paper, if the results hold

*Collapse of rotating light to spinning black holes in three dimensions.* Figures: (1) the pulse and the knob; (2) the threshold against κ; (3) mass and spin of the hole against strength; (4) the budgets of energy and
rotation; (5) convergence and the published test; (6) film frames. State plainly: classical physics only (whether quantum effects would prevent such collapse is disputed, arXiv:2405.02389 against
arXiv:2505.16202); one shape of pulse; the AI's share, as on the website.

**For the Author to decide:** the start; the study's number on the website; whether to ask an expert before stage 2 if the idea is new and useful. Vitor Cardoso, a co-author of the July paper, works at the
Niels Bohr Institute in Copenhagen.

## 12. The prototype

`../prototype` depends on the solver by path and is not part of the workspace.

```sh
cargo test --release                                        # V1 and the known horizon
cargo run --release -- flat 65 0.5 3                        # V2 on the processor
cargo run --release -- data 97 0.4 1 2 0.6 0.7 0.8          # the table in section 2
cargo run --release -- published 97 0.0833 0.912895         # the mass at the published threshold
cargo run --release -- evolve 0.8 1 2 97 0.375 65 0.5 49 5 25   # a scouting run, hours on a processor
```

`packet.rs` and `trapped.rs` can be taken over as they are. `evolve.rs` is for scouting only: it interpolates from one uniform solve, has its outer boundary at 16 and no budgets.
