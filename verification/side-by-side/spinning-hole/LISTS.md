# The spinning hole in the generalized harmonic equations: what the two programs carry out

Written 1 January 2027 for [PLAN.md](PLAN.md), steps 1 and 2 of decision D177. No run was made. **A difference in a list is a hint, not a proven cause.**

## In short

- **The "exact outer edge" is not the same in the two programs.** Roemer holds all fields fixed in the last three layers. SpECTRE corrects only the fields that come in, and only weakly. A wave that leaves is thrown back whole, with its sign turned, by ours; by theirs at most in part. So run A is not "as ours" at the edge, as section 2 of PLAN.md says.
- **The growth of our metric error has its peaks at nearly the same times on all three grids:** about 240M, 430M, 600M, 780M and 960M. A period that does not follow the spacing points to the size of the domain and its edges rather than to the grid.
- **At the hole** the clearest untested difference is the inner edge. Roemer copies all rates of the points next to the cut from farther out; SpECTRE adds nothing there. On the coarse grid 12.5 % of the copied points lie outside the horizon. On the two finer grids none does, and those grow too, so that alone cannot be the cause.
- **A third place had not been named before: the joins of the boxes.** At the first evolved layer inside a join, at 4M, our rate on the exact hole is 100 to 500 times its value without the join, and about as large as the error next to the hole. SpECTRE has nothing like it.
- **No run with our damping has been followed past 1000M in SpECTRE.** "Both grow" (section 15 of PLAN.md) rests on run B, which has SpECTRE's own damping.
- **Cheapest next step:** read by shell the maps that our runs have already written (section 5, step 1). It costs minutes and no run.

## What was read, and what was computed

- **SpECTRE v2026.11.17,** commit be70623: the source, with the input that `tools/inputs.py` makes from the example. A, B, C are the runs of PLAN.md.
- **Roemer, check 5:** the program `gpu/examples/new_checks_spin.rs` on branch `diag/spinning-hole-map-0.16`. Its equations are those of this branch: `solver/src/spacetime/gh` differs only in `run.rs`, which the run does not use. It ran on a card, whose kernel `gpu/src/gh.cu` gives the same numbers as the processor.
- **Computed** for this page, on one thread, with the scripts in `tools/lists/`. They use the exact hole and Roemer's formulas and evolve nothing.
- **Derived** means worked out on paper for a flat background. Such numbers give a size, not a prediction.
- **Not read:** the formulas of run C's edge (`Bjorhus.cpp` and its helpers; only the description in its header), other gauges, other corrections at faces.

**Short names.** R: Roemer, files in `solver/src/spacetime/gh/` unless a folder is given. S: SpECTRE, files in `src/`. `GH/` is `Evolution/Systems/GeneralizedHarmonic/`, `DG/` is `Evolution/DiscontinuousGalerkin/`. ψ is the metric g_ab, N the lapse, β the shift, n the unit normal of a face, pointing out of the domain. t_a is the unit normal of the time slice. h is the finest spacing: 0.2M, 0.133M, 0.1M (coarse, middle, fine).

**"Tested"** means: a run of *this* hole in which only this was changed.

## 1. What SpECTRE carries out

### Before the first step

| # | SpECTRE | Roemer at that point | Can it change a number? | Tested? |
|---|---|---|---|---|
| 1 | Sets ψ, Π, Φ from the exact hole. `Evolution/Executables/GeneralizedHarmonic/EvolveGhSingleBlackHole.hpp` 240–295 | ψ exact, Q = ∂ₜψ = 0. `data.rs` 65–78 | yes | no |
| 2 | Replaces Φ by the numerical derivative of ψ, then chooses the rates of lapse and shift so that C_a = 0, and builds Π from them. `GH/GaugeSourceFunctions/SetPiAndPhiFromConstraints.tpp` 79, 180–203 | nothing of the kind: C_a starts at the truncation error, relative 1.3·10⁻⁴, 2.3·10⁻⁵ and 6.9·10⁻⁶ | yes | no |
| 3 | Starts the multi-step method from itself, raising its order from 1 to 4. `Time/Actions/SelfStartActions.hpp` | not needed: Runge–Kutta | rounding to small | no |

### In every step, in order

The list of actions is in `Evolution/Executables/GeneralizedHarmonic/GeneralizedHarmonicBase.hpp` 395–412, the loop around it in `EvolveGhSingleBlackHole.hpp` 272–282.

| # | SpECTRE | Roemer at that point | Can it change a number? | Tested? |
|---|---|---|---|---|
| 4 | Asks whether the functions that move the grid are ready | none | no: the grid is at rest | – |
| 5 | Writes output, looks for the horizon | the same at its own times | no; but the two measures differ (section 3.9) | – |
| 6 | Changes the length of a slab or the ratio of steps if asked | fixed step | only through the step | trial with a tenth of the largest step: same to six digits at 4M |
| 7 | Takes derivatives of ψ, Π, Φ inside each element by its polynomial. `DG/Actions/ComputeTimeDerivative.hpp` 678, 706 | differences of 4th order. `grid.rs` 403–436, `stencils.rs` 21–78 | yes | only by the spacing, in both |
| 8 | Computes H_a again from the exact hole, its space derivatives by the polynomial; its time derivative is set to zero. `GH/GaugeSourceFunctions/AnalyticChristoffel.cpp` 101–119 | reads H_a stored at the start. `equations.rs` 189, 361–368 | yes, small, except at joins (list 2, line 7) | no |
| 9 | Rates of ψ, Π, Φ with damping of two constraints. `GH/TimeDerivative.tpp` 309–425 | rates of ψ and Q with damping of one. `equations.rs` 291–370 | yes | no |
| 10 | Prepares what neighbouring elements need. Same file as 7, 743–753 | none; boxes exchange values (list 2, line 7) | yes, with 15 | no |
| 11 | **Inner edge:** checks that all four speeds leave, stops the run if not, adds nothing. `GH/BoundaryConditions/DemandOutgoingCharSpeeds.cpp` 45–75 | copied rates. `grid.rs` 299–325, 510–514 | **yes** | **no** |
| 12 | **Outer edge, A and B:** gives the exact ψ, Π, Φ as the outside state, then corrects the incoming fields. `GH/BoundaryConditions/DirichletAnalytic.cpp` 76–106 | nothing is evolved in the last three layers. `grid.rs` 92, 443–450 | **yes** | **no** |
| 13 | **Outer edge, C:** rewrites the rates of the incoming fields so that constraints, waves and gauge disturbances should leave. `GH/BoundaryConditions/Bjorhus.hpp`, `.cpp` 347–356 | none | **yes** | run C; it stopped at 542M and 384M and is not explained |
| 14 | Chooses the next step of each element: at most doubled, a limit by element size, an error limit of 10⁻⁸ relative. `Time/StepChoosers/` | one step a level, h/4 | yes, by the error in time | as 6 |
| 15 | Corrects the rates at faces between elements, upwind. `GH/BoundaryCorrections/AveragedUpwindPenalty.cpp` 174–251. Elements with their own steps do this after 18 | none | yes | no |
| 16 | Stores the rates for the multi-step method | keeps four stages of one step | no | – |
| 17 | Lets control systems limit the step | none | no: none is switched on | – |
| 18 | New state by Adams–Bashforth of order 4. `Time/UpdateU.tpp`, `Time/TimeSteppers/AdamsBashforth.cpp` 222–228 | Runge–Kutta of order 4. `grid.rs` 566–582 | yes | no; the step alone, as 6 |
| 19 | Changes the order of the method | none | no: the order is held at 4 | – |
| 20 | Clears old rates | none | no | – |
| 21 | **Filter** on ψ, Π, Φ after every step. `ParallelAlgorithms/Actions/SpectralFilter.hpp` 114, `NumericalAlgorithms/Spectral/Filtering.cpp` 65–78 | dissipation inside the rates (list 2, line 3) | yes | no |
| 22 | Advances the time; changes the phase of the program if asked | advances the time | no | – |

## 2. The reverse list: what Roemer carries out

One step of the coarsest box takes 2, 4 and 8 steps of the finer ones (`tree.rs` 231–258).

| # | Roemer | SpECTRE at that point | Can it change a number? | Tested? |
|---|---|---|---|---|
| 1 | Derivatives by differences; one-sided next to the cut. `grid.rs` 403–436 | line 7 | yes | only the spacing |
| 2 | **Shift term** added to ∂ₜQ: Σᵢ (βⁱ)² δᵢ⁶ψ/(12h²). `grid.rs` 479–492 | none | **yes**: as large as the truncation error (below) | no; without it other holes became non-finite at 0.1M |
| 3 | **Dissipation** 0.1 on ψ and Q, not on H. `grid.rs` 493–506 | the filter, line 21 | yes, little for smooth fields: in ∂ₜψ 30 to 75 times smaller than the truncation error in ∂ₜQ (M = 1) | no |
| 4 | **Copied rates** at every point that has not three evolved neighbours on both sides along each axis. `grid.rs` 299–325, 510–514 | nothing, line 11 | **yes** | no |
| 5 | The fixed outer band of three layers. `grid.rs` 92 | line 12 | **yes** | no |
| 6 | Four Runge–Kutta stages. `grid.rs` 566–582 | line 18 | yes | no |
| 7 | **After every stage, fills the three outer layers of each finer box from the coarser one:** cubic in space, quadratic in time (linear in the first step), all 24 fields, H too. `tree.rs` 181–210 | faces, line 15 | **yes** (section 4) | no |
| 8 | Copies the finer box's points to the coarser box, six layers in from the face. `tree.rs` 213–228, `solver/src/mesh/refinement.rs` 22 | none | yes | no |
| 9 | Fills points inside the cut by extrapolation. `grid.rs` 365, `excision.rs` 188–227 | none | no: no evolved point reads them | – |
| 10 | Measures the constraint and finds the horizon | line 5 | no | – |

## 3. The formulas

### 3.1 Form of the equations: different

| | SpECTRE | Roemer |
|---|---|---|
| Evolved | ψ, Π = −(∂ₜψ − β·∂ψ)/N, and Φᵢ, which should equal ∂ᵢψ: 50 numbers a point | ψ and Q = ∂ₜψ: 20 numbers, and H_a, which stays as it is |
| ∂ₜψ | −NΠ + β·Φ + (1+γ₁)βⁱC_iab. With γ₁ = −1 the last term is zero, and ψ changes only in place. `GH/TimeDerivative.tpp` 106, 309–313 | Q. `equations.rs` 358 |
| Second derivatives of ψ | in ∂ₜΠ: −N γ^{ij}∂ᵢΦⱼ, with the inverse metric of space, and β·∂Π; from first derivatives of Φ and Π. 384–385, 398–401 | in ∂ₜQ: N² g^{ij}∂ᵢ∂ⱼψ + 2N²g^{ti}∂ᵢQ, with the inverse metric of spacetime; from ψ itself. `equations.rs` 353–357 |
| Constraint of the form itself | C_iab = ∂ᵢψ_ab − Φ_iab, damped by γ₂ and coupled by γ₁γ₂. 392, 412 | does not exist |

**In the continuum the two are the same equations** where C_iab = 0: the principal part, the terms quadratic in ∂ψ, the terms with H and its derivatives. The conversion is Q = −NΠ + β·Φ. SpECTRE carries one more family of errors that can grow or decay, Roemer does not.

### 3.2 Damping of C_a: the same form, another profile

Both add to the equation of ψ_ab the term γ₀(t_aC_b + t_bC_a − g_ab t·C), with the same sign and norm (`GH/TimeDerivative.tpp` 330–351; `equations.rs` 352–353).

| Distance | R, and S run A | S runs B and C: γ₀ = 0.001 + 3 exp(−r²/128) | γ₂ in A, B, C: 0.001 + exp(−r²/128) |
|---|---|---|---|
| 2M | 1 | 2.91 | 0.97 |
| 8.4M | 1 | 1.73 | 0.58 |
| 11.9M | 1 | 1.00 | 0.33 |
| 16M | 1 | 0.41 | 0.14 |
| 32M | 1 | **0.002** | 0.0013 |

`PointwiseFunctions/ConstraintDamping/GaussianPlusConstant.cpp` 51. The radius 11.3M squared is 128M².

### 3.3 Gauge source: the same function, another way to hold it

In both H_a = −Γ_a of the exact hole, for ever. R stores it once, made with differences of step 0.01M whose error is about 3·10⁻¹² at the cut (`data.rs` 65–78). It takes ∂ᵢH_a by differences of 4th order. At joins H is replaced by interpolated values. S computes H_a at every evaluation and takes ∂ᵢH_a by the element's polynomial. In both ∂ₜH_a = 0.

### 3.4 Inner edge: different

- **S.** The four speeds along n are −(1+γ₁)n·β (here zero), −n·β and −n·β ± N (`GH/Characteristics.cpp` 224–228). None may come in at the cut. The rates there are those of the equations, with the element's own derivatives.
- **R.** rate(x) = rate(x + k·s) for all 24 fields. s has the entries −1, 0, 1 and points outwards along the grid; k is the smallest number with which a full point is reached, at most 4 (here at most 3). For a cut with no spin given, as in check 5, s is the plain diagonal. For a spheroid with spin it would follow the ingoing light ray (`excision.rs` 57–75).
- The copy is exact when nothing changes in time. For a disturbance it is wrong in first order, by about the distance times the slope of the rate.

Computed (`tools/lists/cut.py`), finest box:

| | h = 0.2M | 0.133M | 0.1M |
|---|---|---|---|
| Copied points | 2222 | 4658 | 7862 |
| Farthest, in Kerr's radius (horizon: 1.927M) | **2.04M** | 1.88M | 1.77M |
| Copied points outside the horizon | **12.5 %** | 0 | 0 |
| Distance of the copy, mean and largest | 0.36M, 0.69M | 0.25M, 0.57M | 0.19M, 0.35M |
| Points where signals run both ways along the copying direction | 60 % | 47 % | 38 % |
| The same, with the direction of the light ray instead | 36 % | 17 % | 8 % |
| Error of a copied rate that falls as 1/r², mean and largest | 29 %, 50 % | 22 %, 44 % | 18 %, 33 % |

### 3.5 Outer edge: different

- **S, A and B.** The outside state is exact. Only the combinations of fields whose speed along n is below zero get a correction, equal to that speed times the jump, divided by the weight of the last point of the element (`GH/BoundaryCorrections/AveragedUpwindPenalty.cpp` 174–251; `NumericalAlgorithms/DiscontinuousGalerkin/LiftFlux.hpp`). Outgoing combinations are left alone. The incoming one is Π − n·Φ − γ₂ψ.
- **R.** ψ, Q and H keep their start values in the three outer layers, on a cube. This is a condition on ψ itself, whatever comes out.
- **Neither keeps the constraints.** An outgoing disturbance that obeys them gives, at both edges, a reflected one that need not.

Derived, flat space, size of what comes back:

| Disturbance | R | S, A and B |
|---|---|---|
| plane wave, straight on | 1, sign turned | 0 |
| plane wave at angle θ | 1, sign turned | (1 − cos θ)/(1 + cos θ): 0.07 at 30°, 0.33 at 60° |
| round wave at 32M, period 64M, 128M, 180M | 1, sign turned | 0.15, 0.29, 0.39 |

The round wave: |a|/√(4ω² + a²) with a = 1/r − γ₂ = 0.030/M.

### 3.6 Joins: different

R: list 2, lines 7 and 8. S: at a face both elements see the jump of each incoming combination and correct by it, as at the outer edge, also when they take different steps. Nothing is interpolated in space, because neighbouring faces share their points.

### 3.7 Dissipation and filter: different

- **S.** After every step each coefficient of the polynomial is multiplied by exp(−36 (i/N)¹²⁸), i from 0 to N, in each direction. Only the highest one is changed: to 2·10⁻¹⁶ of itself. The next one is changed by less than 10⁻⁴ of itself (11 points: 5·10⁻⁵; 7 and 9 points: less than 10⁻⁵).
- **R.** 0.1/(64h) Σᵢ δᵢ⁶ on ψ and Q, and the shift term of list 2, line 2.

Computed (`tools/lists/parts.py`), root mean square on the exact hole, 1.7M to 2.1M:

| | h = 0.2M | 0.133M | 0.1M |
|---|---|---|---|
| ∂ₜQ from the differences alone (exact: 0) | 1.8·10⁻³ | 3.4·10⁻⁴ | 1.2·10⁻⁴ |
| the shift term in ∂ₜQ | 1.7·10⁻³ | 2.8·10⁻⁴ | 9.5·10⁻⁵ |
| dissipation in ∂ₜψ | 5·10⁻⁵ | 6·10⁻⁶ | 2·10⁻⁶ |

### 3.8 Time: different

R: Runge–Kutta of order 4, h/4 on every level. S: Adams–Bashforth of order 4, every element with its own step, chosen by its error. How long SpECTRE's steps became is in its output files and was not looked up. At 4M a tenth of the largest step changed nothing in six digits; that says nothing about growth over 1000M.

### 3.9 Start, and how the constraint is measured: different

- **Fields with errors at the start.** S: Φ, and Π through the rates of lapse and shift, carry the error of the polynomial; C_a and C_iab are zero to rounding. R: ψ, Q and H are exact at each point; C_a and ∂ₜQ carry the error of the differences.
- **C_a.** The same definition, H_a + Γ_a. S takes Γ_a from Π and Φ (`GH/Constraints.cpp` 992–997), R from differences of ψ and from Q (`equations.rs` 276–282). So a wrong Φ does not show in S's C_a alone, only in C_iab.
- **The number.** Both use the plain sum of the four squares. S: the root of its mean over the volume. R: the root of its integral, divided by that of (∂g)² of the exact hole, beyond 2.1M, without the layers next to the faces of the boxes. Growth can be compared, size cannot.

## 4. What is different, untested, and where it can act

Everything here is untested for this hole. The order is by what could be computed, not by suspicion.

### At the hole

| | Difference | Size |
|---|---|---|
| H1 | Copied rates against none (3.4) | zero on the exact hole; 18 to 29 % of the rate of a disturbance, on the mean; first order in h |
| H2 | Direction of the copy: the diagonal, not the light ray | the light ray's direction would lower the share of points with signals both ways from 60, 47 and 38 % to 36, 17 and 8 % |
| H3 | Copied points outside the horizon | 12.5 % on the coarse grid only |
| H4 | The shift term (3.7) | about as large as the truncation error itself, on all grids, and of the same order |
| H5 | γ₀ at the hole, 1 against 2.9 | B only. In run A it is the same |
| H6 | The error family C_iab and its damping γ₂ | cannot be compared: only S has it |
| H7 | Start data: C_a at the truncation error against zero | 1.3·10⁻⁴ to 7·10⁻⁶ of ∂g. In flat space γ₀ = 1 damps its short waves within a few M and its longest ones in about 140M |

### At the outer edge

| | Difference | Size |
|---|---|---|
| E1 | All fields held against incoming fields corrected (3.5) | what comes back: 1 against 0 to 0.4 |
| E2 | γ₀ at the edge, 1 against 0.002 | B only. Derived for the longest wave in the domain: with γ₀ = 1 it does not swing but creeps, and falls by a factor e in about 137M (cube) or 103M (ball); with 0.002 it is hardly damped and has to leave through the edge |
| E3 | Cube against ball | the distance to the edge is 32M to 55M against 32M; size of the effect not known |
| E4 | Run C's edge | not read; its growth began at the edge |

**A hint from our own data** (`tools/lists/periods.py`; files of check 5). Peaks of the metric's error (every local maximum after 100M):

| Grid | Peaks at (M) | Mean distance |
|---|---|---|
| coarse | 230, 420, 570, 740, 900 | 168M |
| middle | 240, 430, 600, 780, 960 | 180M |
| fine | 240, 440, 610, 800, 980 | 185M |

- The output has one line every 10M, so each time is known to about 5M. The constraint has such peaks on the coarse grid (270M, 450M, 610M, 790M, 950M); on the finer two it has only two, at 320M to 330M and at 680M to 690M. Why is not known.
- **Light needs 67M to 83M from the hole to 32M and back** (derived, no spin, turning point between 4M and 2.1M). If the sign turns at the outer edge and not at the inner one, the pattern repeats after twice that, 134M to 165M. That is near the measured distance but not equal to it. The longest standing wave of an empty cube has 74M, which does not fit. **The period is not explained.**
- SpECTRE's growth shows no waves (PLAN.md, section 15), and its edge throws back less. The two facts go together; they do not prove each other.

### At neither: the joins

Computed (`tools/lists/resid.py`): ∂ₜQ on the exact hole, in the first evolved layer inside a face, when the three layers outside are filled from the coarser box. In brackets: the same points without filling.

| Face at | h = 0.2M | 0.133M | 0.1M |
|---|---|---|---|
| 4M | 7.7·10⁻⁴ (7·10⁻⁶) | 2.9·10⁻⁴ (1.0·10⁻⁶) | 1.4·10⁻⁴ (3·10⁻⁷) |
| 8M | 1.8·10⁻⁴ (3·10⁻⁶) | 5.9·10⁻⁵ (3·10⁻⁷) | 3.5·10⁻⁵ (9·10⁻⁸) |
| 16M | 3.6·10⁻⁵ (8·10⁻⁷) | 1.1·10⁻⁵ (1·10⁻⁷) | 4.6·10⁻⁶ (3·10⁻⁸) |

- **It falls only with order 2 to 3,** because an error of 4th order is divided by h² in the second derivatives. One layer farther in it is 13 to 16 times smaller. What it does to the solution after many steps is not computed: a thin layer with a large rate can have a small effect.
- **C_a in that layer** is 10 to 40 times its value without the join. Our measure leaves that layer out, so it does not show there.
- Between 100M and 200M check 5's metric error falls with order 4.1 and 3.6 from grid to grid, over the last 100M with order 2.9 and 3.8. The first speaks against the joins as the main source of the early error. The second leaves the growth open.

### Compared from a common state

A point-by-point comparison of one step means little here: the fields, the points and the method differ. What can be compared is each program's **rate** against the exact rate, from one analytic state.

**State:** the exact hole plus a smooth bump of size 10⁻⁶ and width about 1M, given by a formula, with its exact derivatives. Two kinds: one that breaks C_a by a known amount, and one that keeps it (a small change of coordinates, with H changed to match). Three places: at 1.6M to 2M, at 4M on a face, next to 32M. The exact hole alone is the fourth state.

| Quantity | How it is made comparable |
|---|---|
| ∂ₜψ | directly |
| ∂ₜ²ψ | R: ∂ₜQ. S: −N∂ₜΠ + β·∂ₜΦ − (∂ₜN)Π + (∂ₜβ)·Φ |
| C_a | directly |
| ∂ₜC_a | from the rates, by the chain rule; exact value from the third calculation |
| what the edge returns | not from one step: a pulse is sent to the edge and its return measured after 20M to 40M |

- Start S with the given Φ, **without** its correction at the start (line 2), or the bump's constraint is removed before the first step.
- For each region and two resolutions: the root mean square of the difference from the exact rate. The third calculation has to find a difference that was put in on purpose first (D177, step 4).
- A single evaluation cannot show a growth over hundreds of M. It shows only whether either program departs from the equations, and where.

## 5. What to do next, cheapest first

D150 allows no new run of check 5 before an outer edge that preserves the constraints is ready. Steps 1 to 4 obey that.

| | Step | What it can tell | Cost |
|---|---|---|---|
| 1 | **Read by shell what is already written:** `shells.csv`, `places.csv` and the fields every 50M of our coarse and middle run (on the computer where they ran; not on the laptop), and SpECTRE's files of A and B. When does each peak pass each shell, and which way does it travel? | a wave between edge and hole travels about 1M in 1M and returns; a growth at the cut or at a join starts there each time. The output every 2M to 5M is fine enough | no run; minutes of one thread (estimate) |
| 2 | **A model in the radius alone:** a linear wave on the hole without spin, with our two edges and with SpECTRE's, γ₀ = 1 or the profile, with and without copies. Its slowest modes: period and growth | whether E1, E2, H1 can give a period near 180M and a growth at all. Written from published equations by somebody who has not read SpECTRE or this page | minutes of one thread (estimate) |
| 3 | **Rates from the common state** of section 4, ours first against the third calculation, then SpECTRE's | whether cut, joins or edge depart from the equations | ours: minutes. SpECTRE: needs a start from a formula, so a small addition of our own and a build (7 minutes, measured) |
| 4 | **SpECTRE's run A past 1000M,** our damping with its edge. This is a run for this check in the other program, so **the Author decides whether D150 allows it** | whether growth over 1500M is there with our γ₀. So far this is not known | 9 points: about 4 h; 11 points: about 13 h of the processor (from B: measured 13.1 h; the 4 h are PLAN.md's estimate) |
| 5 | **Ours again with the new outer edge,** as D150 says. If the growth stays: one switch at a time (light-ray copies, the γ₀ profile, a better filling at joins, the edge at 64M), criteria written first | each tests one line of section 4 | check 5's own time a run on a card, not looked up here. Light-ray copies and the profile need a change in Roemer: for a tilted spin and for a γ₀ that depends on place there is no setting today |

- **For step 5, the shape of the edge matters.** Two things change at once if the new edge both keeps the constraints and lets waves out. A first run with an edge that only lets waves out would tell them apart. Roemer has one, `Radiative`, but it drives the fields towards flat space (`grid.rs` 88–90, 531–558), which is wrong by 2M/r ≈ 6 % at 32M for this hole, so it cannot be used unchanged.
- **Run C is a warning:** an edge that is meant to preserve the constraints is no guarantee. With these data it grew fastest.

## Corrections to PLAN.md

Not made there; for its author to enter.

1. Section 2, run A: "exact values, as ours" holds for the values, not for how they are imposed (3.5).
2. Section 2, last table: SpECTRE's filter does not act like our dissipation; it removes one coefficient a direction (3.7). Our shift term, the copies and the joins are missing from that table.
3. Section 15, case 1: it was shown with B's damping only.
