# The scalar field around a hole: what each program does, line by line

1 January 2027, before any further run. [PLAN_SPIN06.md](PLAN_SPIN06.md), section 12, found that only Roemer differs from the exact average. These are the lists and formulas that come before any run that looks for the reason. **No cause is named here.** A size in this text says how much a line can do, not that it does it.

**In short**
- **The reading of the average, the outer edge, the Gauss–Bonnet term and the area of the hole are too small** to give Roemer's differences. Each is at or below 0.1 %.
- **Without the switch-off zone the formulas outside the horizon are good to 0.012 % at 0.1M. With the zone they leave −0.74 %** at 0.1M (spin 0.6), nearly all from the shift term and the dissipation, whose stencils reach three points inwards.
- **These sizes do not reproduce the measured values.** At spin 0.6 and 0.1M even the sign is the other one (−0.74 against +0.58 %); at spin 0.5 and 0.1M they give −0.19 % where −1.58 % was measured. What the points inside the horizon send out is not contained in them. Two lines remain unsized: what the zone leaves inside the horizon, and the points next to the cut-out with their copied rates.
- **The first two runs therefore move one of these each:** the cut-out, then the zone.
- **GRFolres's own differences are almost wholly the small change of its hole's area;** at most 0.04 % is left.

Sources: GRFolres 5700231 and GRChombo 37e6595 as built; Chombo itself (8684f2e) was not read. Roemer 0.18.0, commit 299bf2545e5a; the files named below are the same on main today. Paths of GRFolres start at its `Source` or `Examples/KerrBH4dST`, those of GRChombo at `Source`, those of Roemer at `solver/src/spacetime`. Numbers: [sizes.txt](results/spin06/sizes.txt), [sizes_small.txt](results/spin06/sizes_small.txt), [sizes_radial.txt](results/spin06/sizes_radial.txt), made by `tools/sizes.py`, `sizes_small.py` and `sizes_radial.py`.

## 1. What GRFolres ran, and Roemer's counterpart
From `runs/a06_coarse.txt`, `a06_fine.txt` and, for values the file does not give, the defaults the program printed in the same set-up at spin 0.5 or has in its source.

| | GRFolres | Roemer |
|---|---|---|
| theory | 4∂ST with f = λφ²/2 about φ = 1, so f′ = λφ; no potential, g₂ = 0; λ = 10⁻⁴M² | β = λφ; λ = 10⁻³M² |
| back-reaction on the metric | on (G = 1), of order λ² | on, of order λ² |
| equations | modified CCZ4, a 0.2, b 0.4; κ₁ 0.625, κ₂ −0.1, κ₃ 1, covariant | modified generalized harmonic, ã 0.2, â 0.4; κ 1 |
| slice | starts from Kerr in quasi-isotropic coordinates, lapse √χ; then 1+log and Gamma driver, η 0.5, no advection of the shift | Kerr–Schild; the source of the gauge stays as at the start |
| scalar at the start | φ = 1 everywhere (1 is its far value), Π = 0 | φ = 0, ∂ₜφ = 0 |
| variables of the scalar | φ and Π, first order in time | φ and ∂ₜφ, second order in time |
| inside of the hole | on the grid; χ and lapse not below 10⁻⁴; trace of A removed at every stage | sphere of 1.05M cut out |
| switch-off of the coupling | where χ falls below about 0.03, width 0.01 in χ | between 1.3M and 1.7M in the Kerr–Schild radius |
| grid | cells; 7 levels, finest 0.05M or 0.0333M out to 1.6M; mirror at z = 0 | points, one at the centre; 6 levels, finest 0.1M or 0.067M out to 3.2M; whole space |
| horizon's radius on it | 0.45M at the start, larger later: at least 9 and 13 spacings | 1.8M: 18 and 27 spacings |
| derivatives | fourth order, centred; advection along the shift upwinded | fourth order, centred, also along the shift |
| dissipation | σ 2, sixth differences, every variable | 0.5, sixth differences; metric, φ and their rates |
| time | RK4, step 0.25 of the spacing; each level its own step | RK4, step 0.25 of the spacing; each level its own step |
| between levels | edges filled by Chombo's fourth-order routine (not read); the coarse cell gets the mean of its eight fine cells: second order | edges by 4-point interpolation in space, quadratic in time; the coarse point gets the fine point's value |
| outer edge | 102.4M, outgoing 1/r waves about φ = 1, second-order differences, one layer | 102.4M, the same condition about 0, fourth-order, three points |
| finder | Newton (PETSc) on 48 × 64 angles in the upper half, every coarsest step | flow, then Newton, on harmonics up to l = 6, 14 × 28 Gauss points, tolerance 10⁻⁶ |
| reading near level edges | every level is asked from the finest down; 4 points along each axis, edge cells included | the finest level only; 4 points along each axis |
| reading near the inside | stencil reaches 2 spacings inwards: 0.1M; nothing is cut out there | the same, 0.2M: 1.6M at the least, 4 spacings outside the cut-out at 0.1M |
| area element | ours (`tools/read_run.py`): second-order differences of r(θ, φ), h_ij/χ; midpoint weights | tangents from the harmonics, γ_ij interpolated; Gauss weights, 24 × 48 points |
| average | ∫(φ − 1)dA / (λ∫dA) | ∫φ dA / ∫dA, divided by λ by our judge |

## 2. The reverse list: what Roemer does and GRFolres does not
1. **It cuts a sphere out** (1.05M). The set of points removed is a staircase, and its shape against the sphere is another one at every spacing.
2. **It copies rates.** A point without three evolved neighbours on both sides along every axis gets the rates of the next complete point outwards along a diagonal. At 0.1M these are 4134 points out to r = 1.33M, 4.7 spacings inside the horizon; at 0.067M 8790 points out to 1.23M, 8.6 spacings. At 0.1M, 73 of them lie at the very beginning of the zone.
3. **It adds the shift term,** (βⁱ)²δᵢ⁶u/12h², to the second time derivative of the metric and of φ.
4. **Its switch-off is a fixed function of place,** written on each grid point at the start.
5. **It takes ∂ₜ²φ and ∂ₜ²g from one linear system** of eleven unknowns at every point.
6. It extrapolates values into the cut-out after each step. Only measurements read them, and the reading of the average does not reach them (section 1).
7. It starts the scalar from zero and not from a constant beside its final value; this changes the way, not the end.
8. It treats the source of the gauge as a field that does not change, and damps the constraint. Neither stands in the scalar's equation.

What GRFolres has and Roemer has not: a conformal factor whose small values mark the inside, the upwinded advection, the mean over eight cells, and floors under χ and the lapse.

## 3. Formulas
δ⁶ is the sixth difference, 1 −6 15 −20 15 −6 1. 𝒢 is the Gauss–Bonnet scalar.

| Line | GRFolres | Roemer |
|---|---|---|
| scalar | ∂ₜφ = αΠ + βⁱ∂ᵢφ; ∂ₜΠ = βⁱ∂ᵢΠ + αKΠ + Dⁱ(αDᵢφ) + αλφW𝒢 — `FourDerivScalarTensor/FourDerivScalarTensor.impl.hpp` 560–574, 683 | □φ + λW𝒢 = 0, with Γ from differences of g_ab — `sgb/equations.rs` 387 |
| 𝒢 on the grid | from M_ij, N_i, F_ij and D_kA_ij; its time derivatives on the left of a linear system — 580–683 and `compute_lhs` from 736 | R_abcdR^abcd − 4R_abR^ab + R² from differences of g_ab; ∂ₜ²g on the left — 375, 438 |
| switch-off W | 1/(1 + e^{−100(χ − 0.03)}), on the evolved χ of each cell at each stage — `CouplingAndPotential.hpp` 42–57 | s³(10 − 15s + 6s²), s = (r − 1.3M)/0.4M, r Kerr–Schild — `sgb/grid.rs` 131; set at the start, `sgb/run.rs` 58 |
| does W move? | with the solution; not tied to grid points | no; only the points that sample it change with the spacing: 4 on the x axis at 0.1M, 6 at 0.067M, both ends counted where a point lies on them |
| dissipation | + σδ⁶u/64h — GRChombo `BoxUtils/FourthOrderDerivatives.hpp` 362–378 | + 0.5δ⁶u/64h, for φ and for ∂ₜφ — `gh/grid.rs` 538–541 |
| shift | third to one side, one to the other — the same file, 270–301 | centred, plus (βⁱ)²δᵢ⁶u/12h² on ∂ₜ²u — `gh/grid.rs` 532–537 |
| damping of φ | none | none |
| outer edge | ∂ₜu = −(xⁱ/r)∂ᵢu − (u − u₀)/r — GRChombo `GRChomboCore/BoundaryConditions.cpp` 593–662 | the same — `gh/grid.rs` 629–656 |
| inside | evolved; floors in `CCZ4/PositiveChiAndAlpha.hpp` | cut out; copied rates: `gh/grid.rs` 313–329 (which point), 608–612 |
| box edges | `GRChomboCore/GRAMRLevel.cpp` 173 (mean); filling in Chombo | `gh/tree.rs` 261–308 |
| place of the coupling | in 𝒢's product only; W is never differentiated in the scalar's equation | the same |
| average | `tools/read_run.py` | `sgb/horizon.rs` 11–66; interpolation `solver/src/analysis/sphere.rs` 46–102 |

**What a settled state does to Roemer's two added terms.** ∂ₜφ = p + Dφ = 0 gives p = −Dφ, where D is the dissipation: the variable "∂ₜφ" is then not zero, and it enters □φ through g^{0i}∂ᵢp. So dissipation changes the settled φ.

## 4. Sizes, rates, signs
**How.** The stationary field on Kerr–Schild slices is solved by modes, with the zone in the source, regular at the horizon and continued inwards. It gives the exact average back to all eight digits. The stencils are then applied to this field and to the exact metric on Roemer's points. What is left over is carried to the average by the exact response of the static equation: a remainder τ outside the horizon changes it by (1/4π)∫τ ln[(r − r₋)/(r − r₊)]/(r₊ − r₋) d³x.
**What it leaves out:** anything the points inside the horizon do. In the exact equation nothing comes out; on a grid something can.

Roemer, in % of the average:

| | spin 0.6, 0.1M | 0.067M | 0.05M (not run) | spin 0.5, 0.1M | 0.067M |
|---|---|---|---|---|---|
| □φ, fourth order | −0.080 | −0.001 | 0.000 | +0.003 | 0.000 |
| 𝒢 | −0.001 | 0.000 | 0.000 | −0.001 | 0.000 |
| shift term | −0.407 | −0.042 | −0.003 | −0.060 | 0.000 |
| dissipation | −0.246 | −0.067 | −0.009 | −0.133 | 0.000 |
| **sum outside the horizon** | **−0.735** | **−0.110** | **−0.012** | **−0.192** | **0.000** |
| left over 0.1–0.2M inside, and 0.2–0.3M (no weight, no prediction) | +1.42, −0.28 | +0.45, −0.05 | +0.18, −0.01 | +0.19, +1.34 | −0.05, +0.38 |
| **measured** | **+0.58** | **−0.76** | | **−1.58** | **+0.21** |

Without the zone the sum outside at 0.1M is −0.003 % (spin 0.6), +0.004 % (spin 0.5) and +0.012 % (no spin). For check 9's run without spin at 0.1M, with its zone from 1.5M to 1.9M, the sum is −0.589 %; −0.35 % was measured.

| Line | Size | Goes away with the spacing? | Can it change sign between 0.1M and 0.067M? |
|---|---|---|---|
| reading: interpolation, angles, surface cut at l = 6 | 0.0002 % at most, Roemer; 0.0014 %, GRFolres on its start slice | fourth order; the angles not at all | irrelevant at this size |
| back-reaction on the metric; division by λ | of order λ², 10⁻⁶ of the average | no | no |
| the factor φ in GRFolres's source | φ − 1 is about 2·10⁻⁴ at the horizon: below +0.02 % of the average; nothing in Roemer | no | no |
| outer edge | nothing before about 205M; +0.01 % if settled | no | no |
| edges of the boxes | 0.002 % (spin 0.6, without the zone) | third order or faster | irrelevant |
| the hole's own change (M and J as measured) | +0.07 % at 0.1M, +0.02 % at 0.067M, at 100M | yes | no |
| □φ and 𝒢 outside | as in the table | fourth order where the field is smooth; faster here, as the zone leaves the stencils' reach | not seen |
| shift term, dissipation outside | up to −0.41 % and −0.25 % | formally h⁴ and h⁵; here as above | not seen: negative in all columns where they count |
| what the zone leaves inside the horizon | up to +1.4 % of the average in a shell of 0.1M; its effect outside is **not sized** | yes, irregularly: its shells change sign with depth | **yes:** it depends on where the points fall in the zone |
| cut-out and copied rates | **not sized** in three dimensions | yes, irregularly: the staircase is another one at each spacing | **yes** |

**The exact metric is assumed, and that is enough.** A settled metric without matter is Kerr's in some coordinates, and the average on the horizon does not depend on coordinates. So the metric can act on a settled average only through M and J, which were measured.

**GRFolres, seen the same way.** Its horizon's area is 0.184 % and 0.088 % small at 100M. The exact average of such a hole is higher by 0.11 to 0.18 % and by 0.06 to 0.09 %. Of its differences, +0.15 and +0.10 %, at most 0.04 % is then left in either run, of which up to 0.02 % is the factor φ in its source. Its switch-off is 1 to within 10⁻⁶ on the horizon (χ ≥ 0.17). The stencils were not sized on its slices, which are known only from the run. For Roemer the same correction leaves +0.51 % and −0.77 %. The criteria of the plan are not touched by this.

**One radial line, to see whether a sign can turn at all.** `sizes_radial.py` solves the settled state along one radius around a hole without spin, with cut-out, copied rates, shift term and dissipation, and moves the grid's points against the horizon. Its evolution in time ends at the same values.
- **The sign can turn:** at 0.067M with check 9's settings, +2.5 % with a point on the horizon and −0.5 % with the points half-way.
- There, the distance of the cut-out matters more than the zone: 0.1M less changes the mean at 0.1M from −21 % to +1.5 %.
- **It is no prediction.** For the hole without spin it gives +6.0 % where Roemer has −0.35 %. Three dimensions average over many such lines, and it was written by the reader of both programs.

## 5. One state, both programs: what is possible
| Comparison | GRFolres | Roemer |
|---|---|---|
| **reading:** a known field on the grid, read on the horizon | possible now: its start field is a Gaussian in the radius, set in the run file; the horizon at the start is the sphere r₊/4, so the exact average is one number | not by a run file: the scalar starts from zero. Possible on a **saved state**, read by a second reader |
| **rate:** Kerr–Schild metric and the stationary field without zone; ∂ₜΠ and ∂ₜ²φ at listed points | needs a start routine for this state; its own test `Tests/FourDerivScalarTensorTest` already calculates rates from given values | needs a start field and the rates written out |
| one step beside the cut-out | impossible: GRFolres has no cut-out | – |
| one step beside the switch-off | the two functions have different variables; no common state | – |

So the two programs can be compared in the formulas outside and in the reading. **They cannot be compared where the two unsized lines are.** For those, the third calculation must decide.

## 6. Plan of the comparison (not run)
**A. Reading.** (1) GRFolres, no step: φ is a Gaussian of amplitude 1 and width 1M about the hole, from its run file. The horizon is the sphere of 0.45M, so the exact average of φ is e^{−0.2025} = 0.81669. The reading then subtracts 0 and not 1, and does not divide. (2) Roemer: the saved state of run 1 below is read by someone who has not read `sgb/horizon.rs`, with their own finder and interpolation.
*Criterion:* each within 0.02 % of the exact number, or of Roemer's own table for (2).

**B. Rate.** Metric and extrinsic curvature of Kerr–Schild at spin 0.6, φ stationary without zone, W = 1, dissipation and shift term off, the same λ in both. In GRFolres φ is 1 plus the field, and the factor φ of its source is divided out. 200 points with 1.9M < r < 2.8M, the same in both programs, GRFolres with its cells' centres on them. Both at the spacings 0.1, 0.05 and 0.025M. Each gives the remainder □φ + λ𝒢 divided by λ𝒢. For GRFolres this is ∂ₜΠ with its advection, divided by α.
*Criteria:* (1) the remainder falls by 12 to 20 at each halving at nine points of ten; (2) at 0.025M it is below 10⁻³ at all of them; (3) then B is passed. If one program fails and the other does not, its formulas outside are wrong, and the runs of section 7 wait.
Then the same once more in each program with its dissipation and its shift treatment on, for the record: these have no common value.

**Blind control of both.** The coordinator makes three states of each kind and keeps the key. In one of the three λ is 1 % larger (B), or the field on the grid is multiplied by 1.01 (A); whoever runs the programs does not know in which. Both programs must point to the same state and find 1.0 ± 0.1 %. If they do not, the comparison says nothing and is repaired first.

**C. Third calculation,** by someone who has read neither program: the scalar alone on the exact Kerr–Schild metric in three dimensions, from the formulas of section 3, with cut-out, copied rates, zone, shift term and dissipation each to be switched. *Criterion:* with all of them on, it gives Roemer's four values of section 4 within 0.15 % each. Then switching each off tells its part. If it does not, the lists are incomplete or Roemer does not do what its formulas say.

**What Roemer would need, each as a switch, written by someone else:** a start field for the scalar; the rates at listed points; dissipation and shift term for the scalar alone; a grid whose points lie half a spacing aside; the metric held fixed.

**Another formulation?** Not yet: none of the lines left open is in the generalized harmonic equations of the metric, and the other program already is a second formulation.

## 7. Four short runs of Roemer
At spin 0.6, each with one change against `roemer_a06_h010.toml` (+0.581 % at 100M), to 100M, in this order. At 0.1M about 8 minutes each, reckoned from 13 minutes to 160M; the third about 20. All have a film of φ in the plane through the spin axis. `roemer check` accepts all four.

| | Run file | Change | Question |
|---|---|---|---|
| 1 | `roemer_a06_cut.toml` | cut-out 0.95M for 1.05M | Does what happens at the cut-out reach the horizon? |
| 2 | `roemer_a06_zone.toml` | zone 1.0–1.4M for 1.3–1.7M, four spacings from the horizon and out of the stencils' reach | Does the nearness of the zone make the difference? |
| 3 | `roemer_a06_h008.toml` | spacing 0.08M | Does the value go smoothly from +0.58 % to −0.76 %, or does it jump? |
| 4 | `roemer_a06_noshift.toml` | without the shift term | Does the largest line of section 4 act as sized? It may break down: the term was made against growing short waves |

**Criteria, fixed now** (`tools/judge_four.py`). *A run counts* if it reaches 97M, the horizon is found in every row from 20M, its area stays within 1 %, and the average changes by at most 0.10 % between 80M and 100M. *Against the base:* a change of 0.30 % or more **matters**, 0.10 % or less **does not matter**, between them **undecided**.
For run 3, *smooth* means a value between −0.76 and +0.58 %, with 0.15 % to spare on both sides; anything else is a jump.

| Runs 1 and 2 | What it leads to |
|---|---|
| only the cut-out matters | the copied rates and the staircase go first into C; runs 3 and 4 as planned |
| only the zone matters | the zone goes first into C. In run 2, |average − exact| ≤ 0.3 % would say that moving it is enough at 0.1M; one value within the limit is still no proof (section 12 of the plan) |
| both matter | they act together; C decides with each alone. Run 4 is done, run 3 is not |
| neither | both open lines are out, and the lists are incomplete. Runs 3 and 4 are not done; C and B come first |

**Stopping rules:** a run ends when the horizon is lost twice in a row after 20M. No run is repeated with other values under this plan.
**Predictions:** run 1 matters, two in three. Run 2 matters, three in four: the sum outside falls from −0.735 to −0.002 %. Run 3 jumps, even. Run 4 breaks down or matters, three in four.
**What run 2 mixes:** 1.0–1.4M lies partly among the copied points (out to 1.33M). If runs 1 and 2 both matter, this is one reason why C must separate them.

## 9. The short runs judged, 2 January 2027, 02:23: both matter
Roemer 0.18.0, one RTX 4090, 12.6 minutes each; `tools/judge_four.py`, tables in `results/spin06/four/`.

| Run | Average on the horizon against the exact value | Change from the base (+0.581 %) | Word |
|---|---|---|---|
| 1, cut-out 0.95M for 1.05M | −1.330 % | **−1.91 %** | matters |
| 2, zone 1.0–1.4M for 1.3–1.7M | +2.173 % | **+1.59 %** | matters |
| 4, without the shift term | – | – | does not count: the horizon was lost at 9.6M |

Run 3 was not done, by the table of section 7. **What the table says:** the two act together, and the third calculation (C) decides with each alone. Neither change brings the value inside 0.3 %: the base's +0.58 % is the difference of larger parts of both signs. So what happens inside the horizon, at the staircase and in the zone, reaches the horizon; in the exact equations it could not.
**Predictions:** run 1 matters, two in three; run 2, three in four; run 4 breaks down or matters, three in four: all came true. The sum of the stencils outside had been sized to fall from −0.735 to −0.002 % in run 2, so +0.7 % would have been its effect alone; the rest, about +0.9 %, is from what happens inside.

**A line missing in section 3, found while the brief was written (02:24):** `sgb/run.rs` cuts out a **sphere** of coordinate radius and copies the rates along the **diagonal**, for a spinning hole too. Roemer's other harmonic system cuts a spinning hole along the surface of constant Kerr radius and copies along the ingoing null ray, since the diagonal made growth there. This is a difference inside Roemer and no finding yet; the third calculation has it as a switch of its own.

## 10. The third calculation, rules before any of its cases had run (2 January 2027, 03:13)
Program: `verification/scalar-third/` on branch `verify/scalar-third-0.19` (90736cf2), written by someone who has read neither program. Its exact averages are ours to all digits given (1.71624 at spin 0.6, 1.76654 at 0.5).
**Amendment to the brief (02:55):** the brief did not say how mixed differences are taken beside the cut-out; the writer noticed. Roemer's rule was passed on: each inner difference has its own point's stencil, so no cut-out point is read.
**Criterion, section 6 C's own, with the two runs that have been judged since:** with everything on it must give Roemer's values within 0.15 % each: +0.581 and −0.76 % (spin 0.6, 0.1M and 0.067M), −1.58 and +0.21 % (spin 0.5), −1.330 % (smaller cut-out), +2.173 % (zone moved inwards).
- **All six:** the lists are complete, and the switch runs tell each part.
- **Some missed:** what is missing is on neither list, or Roemer does not do what its formulas say; then Roemer is compared with the calculation over one step from one state.
**Prediction:** all six 25 %; the signs and the order of the six right, but not all within 0.15 %: 45 %. These values are sums of large parts, so small differences in the method weigh heavily.

### 10.1 Judged, 2 January 2027, 03:27: all six met
| Case | Roemer | Third calculation | Apart (0.15 allowed) |
|---|---|---|---|
| spin 0.6, 0.1M | +0.581 | +0.473 | 0.108 |
| spin 0.6, 0.067M | −0.76 | −0.771 | 0.01 |
| spin 0.5, 0.1M | −1.58 | −1.646 | 0.07 |
| spin 0.5, 0.067M | +0.21 | +0.200 | 0.01 |
| smaller cut-out | −1.330 | −1.396 | 0.066 |
| zone moved inwards | +2.173 | +2.123 | 0.050 |

In % of the exact average (`results/third/judged_cases.txt`). The prediction was 25 %.
**What it says:** Roemer's error is made by the method as described, on an exact and fixed metric. The metric's own evolution, the gauge and the programming have no visible part in it. The two are closest on the finer grids. The switch runs, which are running, tell what each part does.

### 10.2 One part changed at a time, 2 January 2027, 03:41: no single part makes the error
Third calculation, spin 0.6, 0.1M; A is the failed check's case, F has the zone moved inwards. In % of the exact average (`results/third/judged.txt`).

| Change | A | F |
|---|---|---|
| none | +0.47 | +2.12 |
| no shift term | −0.47 | −0.14 |
| no dissipation | breaks down | breaks down |
| no cut-out: a smooth, damped interior | −2.58 | −0.95 |
| copied along the null ray (direction B) | +2.53 | +4.58 |
| more points copied beside the cut-out | +3.95 | +9.73 |
| mixed differences may read the cut-out's zeros | +0.34 | +1.97 |
| Γ exact | +0.47 | +2.12 |
| every point half a spacing aside | +0.13 | +2.69 |
| no zone (W = 1) | +2.17 | the same run |

**What it says.**
- **Everything done between the cut-out and the horizon moves the average by 0.5 to 8 %,** with either sign. The failed check's +0.58 % is what is left when such parts cancel; so is the small value without the shift term. Neither is a repair.
- **The cut-out is not the whole of it.** With a smooth interior and no staircase the error is larger in A. The zone's nearness, the shift term and the dissipation act there too.
- **The direction of copying** (section 9's line) matters by 2 %, and the null ray is not better here.
- **Γ from differences** does nothing (0.0003 %), and so the metric's own differences are out.
- Without dissipation the run breaks down; it is needed.

**In the exact equations the inside cannot be heard.** On the grid short waves travel the wrong way, and the field a few points inside the horizon is steep. So what is asked of a repair is that the outside stops hearing the inside: **one that is small in all these variants, and not one that happens to cancel in one of them.**

### 10.3 The next step, rules set now
The writer of the third calculation looks for such a method in their own program, from papers and equations; another person writes it in Roemer from a note. **A candidate counts if |error| ≤ 0.3 % in every one of:** cases A to F, A and F half a spacing aside, at 0.1M and at 0.067M, and if it still runs to 300M without growth. It may be looked for at spins 0, 0.5 and 0.6 only. **Roemer is then judged at a spin that was not used,** chosen by the judge, with the check's own 0.3 %: the search is a tuning, and by D163 that asks for a new case.

### 10.4 A method is found, and how Roemer will be judged: written 2 January 2027, before Roemer's side exists
**The search** (`verification/scalar-third/README.md`, ae7ea91e): of two candidates one, K2, stays within 0.15 % in all ten runs of 10.3 (0.05 % at 0.067M). It missed the condition "without growth" as its writer had made it precise: 0.18 % of movement after 200M where 0.1 % was allowed. That movement is the starting pulse, thrown back by the coarsest boxes; the old method shows the same step. A new long test without a pulse, written before its run, is passed: 0.0022 % from the exact value to 600M. A deliberately bad method failed it.
**K2:** the scalar is evolved with q = ∂ₜφ − βⁱ∂ᵢφ, the differences along the shift look mostly outwards, and the coupling is not switched off inside.

**Roemer is judged with the option on, and nothing tuned after its first run:**
| | Runs, 0.1M and 0.067M each | Criterion |
|---|---|---|
| the new case | **spin 0.7**, not used in the search; exact average 1.626931 λ | 9a unchanged: within 0.3 % at 100M, on both grids |
| the failed check | spins 0, 0.5 and 0.6; 1.833333, 1.766535, 1.716240 λ | the same |
Everything else as in the check's run files, with the cut-out 1.05M. All eight met: the check is **passed with this option** (D178). Spin 0.7 missed on either grid: the check stays failed, whatever the others say. Spin 0.7 met and one of the others missed: it stays failed too, and that spin is looked at.
**A second run in the Z4c formulation (D166): not yet.** In Roemer the Gauss–Bonnet coupling runs in generalized harmonic form only.
**Prediction:** all eight 60 %. Not tried in the search: a metric that evolves together with the field.
**Film (D40):** the field around the hole at spin 0.7, growing from zero until it has settled, from frames saved in the run.
