# Waves at infinity: everything the two programs do, side by side

Written 1 January 2027 (decision D177, steps 1 and 2) for two open comparisons:

- **(a)** the exact [Robinson–Trautman wave](../robinson-trautman/PLAN.md): for the weak wave (A = 0.01) Roemer's error is 10 to 70 times SpECTRE's and grows with the angular resolution;
- **(b)** the recorded sphere at r = 30 of a binary ([README](README.md), [PLAN_r30.md](PLAN_r30.md)): at r = 50 the two agree, at r = 30 they do not.

**In short.** For (a) one difference has the right size, the right growth in time and the right dependence on l: Roemer filters the angular coordinates again after every step, and the rounding of that transform adds up. For (b) the difference that stands out is that SpECTRE filters only ∂ᵤJ, where Roemer filters J and the coordinates too. Both are **hints and no more**: a difference in a list is not a proven cause. Neither has been tested in the programs themselves since the comparisons were made.

**What was read.** SpECTRE v2026.11.17: the action lists of `CharacteristicExtract`, the sources they call, the converter, and the input files of the runs. Roemer: `solver/src/cce/` of the tag `v0.18.0`; **its line numbers are those of the tag, not of this branch.** Between the programs that made the runs (a94cb007, and f0196c9c for the exact wave) and v0.18.0 the files for the evolution, equations, radial integration, boundary and record did not change. Who read what: [CLEAN_ROOM.md](../CLEAN_ROOM.md).

**Short names.** Roemer: `evolve`, `boundary`, `radial`, `record` (= `worldtube.rs`), `swsh`, `equations`, `cli`. SpECTRE, under `Evolution/Systems/Cce/`: `Char` (`Components/CharacteristicEvolution.hpp`), `Gauge` (`GaugeTransformBoundaryData.cpp`), `Bdry` (`BoundaryData.cpp`), `Eqs` (`Equations.cpp`), `Solve` (`LinearSolve.cpp`), `Scri` (`ScriPlusValues.cpp`), `Steps` (`IntegrandInputSteps.hpp`).

**Columns.** *Can change a number:* in exact arithmetic with endless resolution the two sides of a "different" line give the same; what is meant is the truncation or rounding of a real run. *Tested:* whether some run has separated this difference from the others.

## 1. What SpECTRE carried out, in order

| | SpECTRE | Roemer at that point | Same? | Can change a number | Tested |
|---|---|---|---|---|---|
| | **Before the evolution: the converter** | | | | |
| 1 | our tool writes the Cartesian metric, lapse and shift as modes, with time derivatives: exact ones in (a), central differences through 9 samples in (b) (`tools/convert.py` 20–29) | (a) no record: the metric is computed at each stage, and its derivatives are differences with step 0.004 (`examples/new_checks_b.rs` 385–421, 431). (b) the record itself | **different** | yes | (a) by numpy, section 4. (b) no |
| 2 | `PreprocessCceWorldtube` turns every sample into Bondi fields on a grid with three times the record's l, then back into modes (`PreprocessCceWorldtube.cpp` 161–226) | the same conversion at every stage, on the evolution's own grid (`boundary` 83–395) | formulas same; **grid and order different** | yes: aliasing | no |
| | **Start** | | | | |
| 3 | memory, grid time, containers for the values at infinity (`Char`) | the same (`evolve` 243–272) | same | no | no need |
| 4 | self start of the multistep method: short steps of rising order that go back to the beginning (`SelfStartActions.hpp` 30–160) | none needed | **different** | yes, slightly | (a) half step: 8 % |
| 5 | boundary data at the time: modes interpolated between samples (`WorldtubeDataManager.cpp` 77–330) | (a) exact time; (b) 8-point polynomial (`record` 154–213) | **different** | yes | no |
| 6 | J on the first slice, inverse cubic (`Initialize/InverseCubic.cpp`) | the same formula (`evolve` 254–263), **then J filtered** (264–266) | formula same, **filter different** | yes, in (b) | no |
| 7 | coordinates at rest, inertial time = start time (`Gauge` 774–788; `ScriPlusValues.hpp` 457–470) | the same (`evolve` 267–268) | same | no | no need |
| | **At every evaluation** (one a step; Roemer has four) | | | | |
| 8 | the map's Jacobian ĉ, d̂ and ω̂ (`Gauge` 638–772) | the same after bringing x to length 1 (`evolve` 184–210) | same but for that | hardly | no |
| 9 | R̂, ðR/R, ððR/R, ðð̄R/R, 1 − y (`PrecomputeCceDependencies.cpp`) | the same (`evolve` 310–330) | same | no | no need |
| 10 | β: boundary value, integrand, integral (`Gauge` 105; `Eqs` 86; `Solve` 159) | `evolve` 311, 334–335; `equations` 17 | formulas same, **integral different** | rounding; highest radial mode | no |
| 11 | Q (`Gauge` 116; `Eqs` 104; `Solve` 184) | `evolve` 340–364; `equations` 22–36 | as 10 | as 10 | no |
| 12 | U (`Gauge` 175; `Eqs` 130) | `evolve` 367–374 | as 10 | as 10 | no |
| 13 | U⁽⁰⁾ taken off, velocity of the coordinates, ∂ᵤω̂ (`Gauge` 428–540) | `evolve` 375–391: **the velocity is filtered** | **different** | yes | only on older runs of Roemer: section 3, line 3 |
| 14 | ∂ᵤR̂/R̂ from a formula in U⁽⁰⁾ (`Gauge` 29–55) | along the filtered motion, ∂ᵤω̂ by a difference (`evolve` 397–429) | **different** | yes where the filter removes something | (a) by numpy: nothing |
| 15 | W (`Gauge` 205; `Eqs` 148; `Solve` 200) | `evolve` 432–462; `equations` 42–75 | as 10 | as 10 | no |
| 16 | angular derivatives of fields and of products, then the change to constant Bondi radius (`SwshDerivatives.hpp`; `Steps` 41–157) | the same rule (`evolve` 119–179) | same but for ðð̄J | yes, little | no |
| 17 | H: boundary value, right side, 2n × 2n solve (`Gauge` 240; `Eqs` 205; `Solve` 216–330) | `evolve` 465–531; `equations` 79–176; `radial` 293–328 | same | no | no need |
| 18 | **H filtered,** radially, then cut above FilterLMax (`Actions/FilterSwshVolumeQuantity.hpp`; `SwshFiltering.cpp` 24–73) | the same two, the other way round (`evolve` 532–536) | same but for the order | rounding | no |
| 19 | rate of the inertial time e^{2β} (`Scri` 357) | `evolve` 540 | same | no | no need |
| | **At every step** | | | | |
| 20 | news (`Scri` 16–51) | `evolve` 551, 560 | **different form** | aliasing | (a) by numpy: nothing |
| 21 | strain (`Scri` 328) | `evolve` 559 | same | no | no need |
| 22 | Ψ₄'s integral, ðů (`Scri` 54, 348) | Ψ₄'s integral (`evolve` 561) | same | not news or strain | no need |
| 23 | Ψ₃ to Ψ₀ (`Scri` 100–325) | nothing | only SpECTRE | no: output only | no need |
| 24 | choice of step: (a) fixed 0.0025; (b) at most 0.1, controlled by an error estimate | fixed: 0.01 and 0.2 | **different** | yes | finer runs, bundled with other settings |
| 25 | step: Adams–Bashforth of order 5 in (a), 3 in (b), for J, x and ů (`AdamsBashforth.cpp` 30–260) | Runge–Kutta of order 4 (`evolve` 571–590) | **different** | yes | as 24 |
| 26 | **nothing is filtered after the step** | **J and x filtered** (`evolve` 594–604) | **different** | **yes** | section 3 |
| | **Output** | | | | |
| 27 | each point brought to the inertial times at which the slices start, a rational function through 10 samples (`Actions/InsertInterpolationScriData.hpp`, `ScriPlusInterpolationManager.hpp` 180–272) | (b) 8-point polynomial to an even spacing (`evolve` 686–727; `cli` 370). (a) none: compared on the slice | **different** | yes, little | no |
| 28 | transform, modes to ObservationLMax (`Actions/ScriObserveInterpolated.hpp` 154–272) | transform, modes to l = 8 | same | no | no need |
| 29 | events: writing the time step | nothing | only SpECTRE | no | no need |

## 2. What Roemer does and SpECTRE does not

| | Where | Acts in (a) | Acts in (b) | Tested |
|---|---|---|---|---|
| J filtered on the first slice and after every step | `evolve` 264–266, 594–596 | J = 0 there: rounding only | **yes** | on older runs of Roemer, section 3 |
| velocity of x filtered | `evolve` 384–390 | hardly: U⁽⁰⁾ = 0 | yes | the same |
| **x itself filtered after every step** | `evolve` 597–603 | **yes, through rounding** | rounding only, since its velocity is filtered already | by numpy, section 4 |
| ∂ᵤω̂ by a numerical difference | `evolve` 397–410 | no | follows the filter | by numpy for (a) |
| x brought to length 1 before the Jacobian | `evolve` 184–190 | rounding | rounding | no |
| record cut at l ≤ FilterLMax *before* the conversion | `cli` 353 | no record | no: the record ends at 16, below the filter | no need |
| one more point on every ring, 2l + 2 for 2l + 1 | `evolve` 66; `SwshCollocation.hpp` 53 | aliasing of A² and higher | yes, for unresolved waves | no (`--n-phi`) |
| derivatives of the metric by differences | `new_checks_b.rs` 385–421; not part of the extraction | yes, rounding | no | by numpy, section 4 |

## 3. The formulas that can change a number

1. **Radial integrals of β, U, Q, W.** *Different.* Roemer solves the collocation equations with the row at the sphere replaced by the boundary value (`radial` 206–216, 228). SpECTRE integrates the Legendre series term by term and adds the boundary value afterwards (`Solve` 51–137, 159–182). For a polynomial the grid can integrate they are equal; they treat the highest Legendre mode differently. Size by numpy: the difference is about as large as the content of that mode. Rounding, for values of order 1: 1–4·10⁻¹⁴ in ours, 1–4·10⁻¹⁵ in theirs.
2. **Poles at infinity.** *Same.* Both use the form without logarithms, the same split into pole and regular part, and the same first slice without a (1 − y)² part.
3. **Filters.** *Different, and the largest difference in the list.* SpECTRE cuts ∂ᵤJ only; J, x and ů keep whatever they hold above the cut. Roemer cuts ∂ᵤJ, J and x, not ů. Roemer did it SpECTRE's way until 21 December. Its own runs then, from r = 30 of an earlier binary record ([plan_cce_gate.md](../../../context_ai_assisted_development/08_documentation/plan_cce_gate.md), steps 1 to 1d), showed: with the cut two below l_max = 16 the inertial time and the strain ran away from t = 80 on; a wider gap ran away faster; with no angular filter at all, or with J filtered too, they stayed bounded. *Against this hint:* with l_max = 20 and the cut at 18, which are T1's settings, the same runs stayed bounded to t = 240. T2's settings (24, 22) were not tried that way.
4. **Coordinates at infinity.** *Same* formulas for ĉ, d̂, ω̂ and the velocity of x. *Different:* the filter of line 3, and ∂ᵤR̂/R̂, which Roemer takes along the filtered motion so that news and strain stay consistent. Without a filter the two expressions are equal.
5. **News.** ð̄ð̄e^{2β}/e^{2β} in Roemer, 2ð̄ð̄β + 4(ð̄β)² in SpECTRE. Equal in the continuum; products alias differently. In Roemer's runs on a binary this changed the slow part of h₂₀ (comment at `evolve` 544–548). In (a): no change (numpy).
6. **Products and dealiasing.** *Same approach:* both multiply at the points and then transform, without a finer grid for products; the cut of two modes is the only protection. *Different:* points on a ring (section 2).
7. **ðð̄J.** *Different.* Roemer makes it in one transform with the full rule for two derivatives, which needs spin 3 (`evolve` 165–176). SpECTRE takes ð̄J at constant Bondi radius, differentiates it in y, and then applies ð (`Steps` 106–133). Equal for resolved fields. No size known; zero in (a).
8. **Conversion to Bondi fields.** *Same* formulas and the same scaling of the inverse metric (`boundary` 264–384; `Bdry` 51–1292). *Different:* the grid (line 2 of section 1). Products of a record with l ≤ 16 reach l = 32 and more; on Roemer's grid (l = 24) orders from 26 on can fall back onto lower ones, on the converter's (l = 48) much less. Size not known: stage 1 of PLAN_r30 shows it.
9. **Interpolation of the record in time.** *Different.* Errors by numpy, for a wave of frequency ω and samples every 0.5, relative:

   | ω | Roemer, value | Roemer, derivative | converter's derivative | SpECTRE, value |
   |---|---|---|---|---|
   | 0.55 | 3·10⁻⁸ | 4·10⁻⁷ | 5·10⁻⁸ | 1·10⁻¹¹ |
   | 1.1 | 8·10⁻⁶ | 5·10⁻⁵ | 1·10⁻⁵ | 4·10⁻⁸ |
   | 1.6 | 1.5·10⁻⁴ | 6·10⁻⁴ | 2·10⁻⁴ | 3·10⁻⁶ |

   For the waves that matter this is far below (b)'s difference.
10. **Time step.** *Different* (lines 4, 24, 25). In (a) the half step changes SpECTRE's error by 8 %, so their step does not decide. In the numpy model our step decides the strain's error for du ≥ 0.02 (it falls 16 times from 0.02 to 0.01), not the news'. In (b) each program's finer run also changed l and the radial points.
11. **Interpolation in inertial time.** *Different* order, 8 and 10 points. Not used in (a) by Roemer. In (b) no size was computed; both are fine compared with the waves (steps of 0.2 and 0.1).
12. **Precision lost by cancellation.** *Same* places in both: ∂ᵧ of J near the sphere, and two or four angular derivatives on β and ů. The last multiply noise by √((l−1)l(l+1)(l+2)) ≈ 208 at l = 14. What is *different* is the noise that goes in: section 4.

## 4. Comparison (a): untested differences that can act

The whole extraction was written again in numpy for this wave (Roemer's formulas, 12 radial points, its harmonics), so that one thing could be changed at a time. **This is a model of Roemer, not Roemer.** Largest absolute error of a mode of the news, A = 0.01:

| l | model | at t = 0 | at t = 0.5 |
|---|---|---|---|
| 12 | du 0.04 | 1.1·10⁻¹² | 7.3·10⁻¹² |
| 12 | du 0.02 | 1.1·10⁻¹² | 1.5·10⁻¹¹ |
| 12 | du 0.01 | 1.1·10⁻¹² | 3.0·10⁻¹¹ |
| 12 | du 0.02, **J and x not filtered** | 1.1·10⁻¹² | **1.2·10⁻¹²** |
| 12 | du 0.02, metric's derivatives by differences, as in our test | 3.3·10⁻¹² | 1.5·10⁻¹¹ |
| 12 | du 0.02, SpECTRE's form of the news, or of ∂ᵤR̂/R̂ | 1.4, 1.1·10⁻¹² | 1.5·10⁻¹¹ |
| 16 | du 0.02 | 3.1·10⁻¹² | 8.2·10⁻¹¹ |
| 16 | du 0.02, **J and x not filtered** | 3.1·10⁻¹² | **2.9·10⁻¹²** |

The error grows with the **number of steps**, not with time, and disappears with the filter after the step. The reason in the model: a transform and its inverse give back x only to about 10⁻¹⁴, always with the same error, so after N steps the coordinates are wrong by N times that; ω̂ takes one derivative of it and the news two more.

Next, only that one operation, with Roemer's own tables and quadrature (the model above has numpy's quadrature, whose rounding is about three times worse at l = 16): coordinates at rest, filtered 250 times, and nothing else. Beside it the error that check 10 really had after 250 steps (t = 2.5):

| l | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|
| news from the repeated filter alone | 2.6·10⁻¹¹ | 3.0·10⁻¹¹ | 1.5·10⁻¹⁰ | 1.2·10⁻¹⁰ | 2.7·10⁻¹⁰ |
| check 10, A = 0.01 | 1.4·10⁻¹¹ | 3.0·10⁻¹¹ | 9.0·10⁻¹¹ | 8.4·10⁻¹¹ | 2.1·10⁻¹⁰ |

They agree within a factor of 2, also in that l = 14 is better than l = 12. In check 10 the error grows evenly in time and is the same for A = 0.1 (2.04·10⁻¹⁰ at l = 16), as rounding of the coordinates must be and truncation cannot. SpECTRE's error at l = 16 is 2·10⁻¹¹.

**What this does not show:** that the same happens in Roemer, and whether nothing else of this size is there.

| Different, untested in the program, can act | Expected size in the news, l = 16 |
|---|---|
| **x filtered after every step** | **about 3·10⁻¹⁰ after 250 steps, in proportion to their number** |
| the metric's derivatives by differences (in our test, not in the extraction) | a few 10⁻¹²; the model says it is not the growth |
| radial integral by collocation | inside the 3·10⁻¹² that remain without the filter |
| points on a ring; ðð̄J; order of the filters | nothing seen or expected: J = 0, weak wave |

**A correction to the other plan.** Its section 4 calls our data on the sphere "exact values". The metric is exact; its derivatives are differences with step 0.004 and carry rounding of some 10⁻¹⁴.

## 5. Comparison (b): untested differences that can act

| Different, untested, can act at r = 30 | Expected size |
|---|---|
| **J, and x with its velocity, filtered only in Roemer** | not computable in a few lines. In Roemer's earlier runs the same difference made the strain run away at l_max = 16 when the evolution started at t = 80, and grow slowly when it started at 0; at l_max = 20 it stayed bounded |
| conversion on the evolution's grid, or on one three times finer | not known; read at stage 1 |
| points on a ring, form of the news, ðð̄J: all matter only for waves the grid does not resolve, and these are strong at r = 30 | not known |
| treatment of the highest radial mode | as large as that mode's content, not known |
| Adams–Bashforth 3 at 0.1 against Runge–Kutta 4 at 0.2 | by the leading term of the error, for ω = 1.1: 5·10⁻⁴ and 2·10⁻⁵. Their finer run has an eighth of the first, and it departs *more*; so this does not look decisive |
| interpolation of the record | below 10⁻⁴ for ω ≤ 1.1 |
| rounding of the repeated filter, which (a) points to | about 10⁻⁹: does not matter here |

What the earlier runs add: it is SpECTRE's *finer* run that departs most (strain 1.0 against its own coarser one, ours 0.02). Its finer run has the filter's gap at a higher l, more radial points and a smaller step, all changed at once. **It is therefore not known which of the three moves it.**

## 6. What to do next, cheapest first

Criteria are to be written down before each run.

| | What | Needs | Cost | What it would say |
|---|---|---|---|---|
| 1 | (a) check 10's example at A = 0.01, l = 16, with du = 0.02 and 0.005 | **settings only:** `new_checks_b robinson 0.01 16 0.02 2.5` | minutes: all ten runs of check 10 took 9 minutes | if the filter is the reason, the news error at t = 2.5 is about 1.0·10⁻¹⁰ and 4.1·10⁻¹⁰ (2.05·10⁻¹⁰ at 0.01). If it does not follow the number of steps, the hint is wrong |
| 2 | (a) the same with `filter_state` off | one line in the example; Roemer stays as it is | minutes | the growth should be gone: some 10⁻¹² |
| 3 | (b) Roemer without any angular filter: `roemer cce --l-max 24 --l-filter 24` | **settings only** | one of our short runs; no time was written down | whether our result depends on the filter at all |
| 4 | (b) SpECTRE without the angular filter: T1 with FilterLMax 20, T2 with FilterLMax 24 | **settings only** | about 2.5 hours on one core each, read from the dates of the earlier runs' files | if the gap moves T2, the two come together and towards ours. With step 3 this compares both programs *with the same filter: none* |
| 5 | (b) the stage comparison of [PLAN_r30.md](PLAN_r30.md) | `--stages`, still to be built by someone who is not a registered reader | 16 runs. **The plan's 10 core-hours look too low:** at 2.5 hours a run its eight runs of SpECTRE alone need some 20 | the first field and time at which they part; the other lines of section 5 |

If steps 1 and 2 confirm (a), the repair belongs to someone who has not read SpECTRE. It can be described from Roemer alone: the coordinates' velocity is filtered already, so filtering the coordinates again removes only rounding, and adds more than it removes. Check 10 is then run again with its old criteria.

**A second run in the generalized harmonic formulation: no, for both.** In (a) nothing is evolved inside the sphere, and in (b) both programs read the same record, so the formulation that made it cannot make them differ.

*How the numbers were made.* numpy on one thread, 1 January 2027; the scripts are in `~/scratch/lists-cce` (`port.py`, `t2.py`, `t4.py`, `t5.py`, `interp.py`). They follow Roemer and were written by a registered reader: they are measuring tools and must not enter the program.

## 7. Steps 3 and 4: both programs without an angular filter. Criteria written 1 January 2027, 14:39, before the runs
**Runs,** all at r = 30, from the same record and with everything else as in the first comparison: ours with its default settings and `--l-filter 24` (`ours-n`); SpECTRE's T1 with FilterLMax 20 and T2 with 24 (`T1n`, `T2n`), so that the cut lies at the highest mode the grid has and nothing is cut.
**Judged** by the strain, as in the first comparison (the largest difference over l ≤ 4 and all times, over the largest (2,2)), each as a fraction of the same number with the filter: T1n against T2n (with the filter 1.01), and ours-n against T2n (ours against T2 is the value with the filter). `tools/compare.py`.

| Word | If |
|---|---|
| **the filter** | both fractions are at most 1/3 |
| **not the filter** | both are at least 0.7 |
| **part of it** | anything else |
| *nothing is said* | a run breaks down; then that is the result: this record needs a filter there |

**What follows.** "The filter": T2's settings are gone through one by one from there, and both programs are compared with one and the same filter. "Not the filter": T2 differs from T1 in the radial points and the step as well, and those are run next, one at a time. In no case does the failed row change: its criteria are those of the first plan.
**Prediction:** the filter 30 %, part 30 %, not 25 %, a breakdown 15 %. **A second run in the generalized harmonic formulation:** no, both read one record.

**Read, 1 January 2027, 18:34: the filter.** All four runs reached the end. Strain at r = 30, over the largest (2,2):

| Pair | With each program's filter | Without |
|---|---|---|
| SpECTRE against its own finer run | 1.01 | 5.0·10⁻⁴ |
| Roemer against SpECTRE's finer run | 1.15 (Roemer's finer) | 9.5·10⁻⁴ |
| Roemer against SpECTRE as shipped | 0.35 | 1.3·10⁻³ |

Both fractions are below 0.001, where 1/3 was asked. The filter's own effect, each program against itself: 1.0·10⁻² in Roemer, 0.35 and 1.14 in SpECTRE. So at this close sphere nearly the whole difference between the programs is made by the filters, and hardly any by the radial points or the step. Roemer's filter is the milder one, and it still costs ten times what the two programs differ by without it.

## 8. The whole first plan again without an angular filter. Written 1 January 2027, 18:35, before the runs
**Runs,** with nothing filtered in the angles in either program: at r = 30 the one that is missing, Roemer with the finer settings (`ours-fine-n`: 28 modes, filter 28, 16 radial points, step 0.1); at r = 50 all four (`ours-n`, `ours-fine-n`, `T1n`, `T2n`). Program of 0.18.0; two cores.
**Judged** by the first plan's criteria, unchanged: news and strain within 10⁻³, the growth of h₂₀ within 1 %, in the default and the finer pair, at both spheres; "open" where the difference is smaller than the two programs' own errors together.
**It does not count as a pass,** whatever comes out: three of its numbers at r = 30 are known above, and the setting was found on this very record. At r = 30 the default pair is over the limit already (news 1.8·10⁻³), so there the best it can be is "open". It says whether a check on a **new** binary, without the filters, is worth its run on the card. That one would have unequal masses, spheres at 30 and 50, and these criteria.
**Prediction:** finer pair at r = 30 inside 75 %; both pairs at r = 50 inside 70 %.
**Also asked:** whether Roemer's own filter should be off unless asked for. Without it an early run of ours ran away at 16 modes when the evolution started late (section 3), so this needs runs of its own and goes to the Author.
**A second run in the generalized harmonic formulation:** no, as in section 7.

**r = 30 read, 1 January 2027, 20:28.** Finer pair: news 4.0·10⁻⁴ and strain 9.3·10⁻⁴, both inside; **but the growth of h₂₀ is 0.01145 in Roemer and 0.01192 in SpECTRE, 3.9 % apart, where 1 % is asked: missed.** It is not a matter of resolution: each program's own two runs agree in it to 0.2 % or better. Default pair: news 1.8·10⁻³, strain 1.3·10⁻³, growth 4.0 %: missed. So the filters hid a second, much smaller difference, in the slow part of the (2,0) strain, and the prediction (75 % inside) was wrong. r = 50 follows.

**r = 50 read, 1 January 2027, 22:46.** Default pair: news 1.1·10⁻⁴, strain 6.4·10⁻⁴, growth of h₂₀ 0.37 %; finer pair: 1.2·10⁻⁴, 6.2·10⁻⁴, 0.37 %. All inside, as predicted. In both codes the finer settings change the news by less than 5·10⁻⁵ and the growth by 0.00 %. So at r = 50 the two codes agree to 6·10⁻⁴ without the filters, and what differs is the slow (2,0) part there too: it is the largest of the differences, or next to the (4,0).
**Judged as a whole:** r = 50 inside, r = 30 missed by the growth of h₂₀ in the finer pair. As said before the runs, it does not count as a pass. A new binary would meet the same difference at r = 30, so it is not run before the difference is understood.

## 9. Where the slow part differs. Written 1 January 2027, 22:55, before it is looked at
**Question:** the growth of h₂₀ differs by 3.9 % at r = 30 and 0.37 % at r = 50, and no resolution changes it. In each program, is the growth of h₂₀ the integral of its own news? The news is the strain's rate of change, so the two must be equal whatever the sphere.
**Calculation,** from the files at hand, nothing run again: `tools/slow_part.py`, for all four runs at each sphere: h₂₀(u₂) − h₂₀(u₁) beside the integral of N₂₀ over the same interval, u₁ = 20 to the end; the same for h₄₀, and for (2,2) as the control; and the difference of h₂₀ between the two programs as it grows in time.
**Read so:** the control within 10⁻³ of the largest strain in all runs, or the script is wrong. A program whose growth of h₂₀ and integral part by more than a third of the difference between the programs carries an error between news and strain. If both close, the difference is in the news itself, hence earlier: in the equations on the slices or in the start slice; the difference against time then tells a start (made in the first 50) from a source (grows with the waves).
**Then,** by what it says, steps 2 and 3 of D177 for that part only.
**Prediction:** both close (75 %); the difference grows early rather than with the waves (55 %).

**Calculated, 1 January 2027, 22:47.** The control closes in every run (at most 5.5·10⁻⁴). **Both programs close:** the growth of h₂₀ and the integral of its news part by at most 3·10⁻⁶, and the programs differ by 4.8·10⁻⁴ (r = 30) and 1.6·10⁻⁴ (r = 50). So the difference is in the news itself.
Against time (finer pair, h₂₀, Roemer less SpECTRE, in 10⁻⁵ from u = 20):

| u | 50 | 90 | 130 | 170 | 210 | 250 | 290 | 310 |
|---|---|---|---|---|---|---|---|---|
| r = 30 | 1 | 3 | 5 | 7 | 1 | −11 | −32 | −45 |
| r = 50 | 0 | 0 | 2 | 5 | 8 | 10 | 13 | 16 |

It is not made at the start, against the prediction. At r = 50 it grows evenly, at r = 30 fastest after u = 230, when most of the wave is gone. In h₄₀ it grows likewise to 2·10⁻⁴ and 2.5·10⁻⁴. So something drifts slowly apart while little is radiated, and no resolution of either program changes it.
**Next, steps 1 to 3 of D177 for this part:** everything in the two programs that acts on slow, low modes and does not depend on the resolution, above all what is carried from slice to slice (the angular coordinates, the boundary's radius and its rate, J), and one slice of both from the same data late in the run.

## 10. What acts on the slow part and does not go away with resolution. Plan written 1 January 2027, 22:50, before any of its calculations
Steps 1 to 3 of D177 for the difference of section 9. Nobody has looked at either program's fields on a slice yet.

**Start from a given state.** SpECTRE cannot be given J, the coordinates and the inertial time of another program: its input file offers only ways to *make* J on a first slice, with the coordinates at rest (`Initialize/`; `Gauge` 774–788). What it can do is start late (`StartTime`), and so can Roemer (`--t-start`), both with the inverse cubic J from the same record. That is a common state, but not one of the long runs' states, and it needs SpECTRE's program, which is not on this computer. So three things are done here and one is left for the workstation.

1. **A model** of the extraction in numpy, with Roemer's formulas and, as switches, every choice of SpECTRE's that does not go away with resolution. It is a measuring tool of a registered reader and must not enter Roemer.
   *It counts only if* with Roemer's choices its h₂₀ stays within 5·10⁻⁵ of the real program's at r = 30 from u = 20 to 310, on the same grid.
2. **The whole run with one switch at a time,** both spheres. Compared with section 9's table (Roemer less SpECTRE: −11, −32, −45 ·10⁻⁵ at u = 250, 290, 310 for r = 30; +10, +13, +16 for r = 50).
   *A switch is the difference* if it gives each of the six numbers within a third. *It is part of it* if it gives at least a fifth of the value at u = 310 at either sphere. *It is out* below that.
3. **One slice from one state:** the model's own state at u = 250 and 300 (r = 30), one slice with either reading of the boundary, all else equal. Compared: R, ∂ᵤR, β, U, ∂ᵣU, W, J, ∂ᵣJ, ∂ᵤJ on the sphere, and β, Q, U, W, H and the news behind it, for l ≤ 4, each difference over the field's largest mode. *Equal* below 10⁻⁶, *different* above 10⁻⁵, open between.
   *Blind control:* before the judge sees the slices, a script puts an error of 10⁻⁴ of its size into one of the nine boundary fields at one of the two times, or none, by a number nobody has seen; the judge has to name field and time, or say none. Four such cases; if one is named wrongly, nothing is concluded from the slices.

**Prediction:** the reading of the record (its conversion, cut and interpolation in time) is the difference or part of it 55 %; something carried along 20 %; none of the switches, so that only SpECTRE's own slices can say it, 25 %.
**A second run in the generalized harmonic formulation:** no, both read one record.
