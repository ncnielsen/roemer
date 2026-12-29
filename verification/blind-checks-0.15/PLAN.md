# Blind runs for 0.15: plan and marks

Written 24 December 2026 and committed before any of these cases was computed. Decision D81: a replacement check counts only if its mark is committed before a new run. So for every case that works,
but does not count because its numbers were seen before the mark was set, this plan takes **cases that nobody here has computed**, fixes the marks, runs once and judges once. The old failures stay beside the new verdicts.

`run.sh FOLDER` makes the runs, `judge.py FOLDER` judges them. Processor only. Nothing is repaired and run again: what goes wrong is reported.

## Every case: does it work, why does it not count, what decides

| Case (page row) | Does it work? By which number | Why it does not count today | What decides |
|---|---|---|---|
| Gowdy, collapsing (ten checks 8; new check 2) | yes: the solver's Z4c converges to the exact solution at order 3.98, CCZ4 at 3.97 and at 1.28 to 1.38 times the paper's error | the mark compares our Z4c with another system of equations that the paper calls by the same name; the order was known before a mark was set | **A below** |
| Gauge wave, puncture gauge, plain and shifted (rows 3, 4, 6; 3′, 4′, 6′, 6″, 6‴; new check 4) | yes from ρ = 8: 2.1 and 2.2 % of the wave at A = 0.02, order 3.95 and 3.91. No at ρ = 4 for small waves and long times: 3.2 % at 0.06, 33 % at 0.02 | the marks were set for ρ = 4; at ρ = 8 the shifted wave passed blind (6‴), the plain wave was seen first | **B below** |
| Boson and Proca stars (row 10) | most likely: an independent solution agrees with ours to 2·10⁻⁶; two of ten printed numbers do not (3.4 and 1.75 units) | failed by its mark; that the papers are off is our explanation, not a pass | **C below**, other papers |
| Noise on flat space (row 1; new check 1) | yes, with `impose_algebraic_constraints` | it counts: marks committed before, two of three samples never seen | nothing: "passed with this option". Without the option: **really missed** |
| Gowdy, expanding (row 7, 7′; new check 3) | Z4c yes with `divide_by_lapse` (0.11 to 0.46 of the paper's error, ends later). CCZ4 at ρ = 1 no: ends at t = 33, mark 36 | – | **really missed, stays failed.** A blind run at ρ = 3 or 6 would leave out the resolution that misses, so there is no honest blind question here |
| Linear wave, gauge waves in harmonic slicing, damping rates (rows 2, 3 to 6, 9) | yes | they count | nothing |
| R1 binary against catalogue and paper, shock tube (soft checks 2, 3, 4) | yes | they count as passed, but the runs were older than the marks. By the Author's rule this is a weak place; a blind run of the binary is another mass ratio or separation from the catalogue | not planned here; cost: about one night of the graphics card |
| Head-on collision from 12.74 M (soft check 1) | not known | runs under way, marks committed | those runs |
| Star in equilibrium (soft check 5) | 5a yes in the larger box (0.13 %, mark 0.41). 5b 4.3 % (mark 3.0) and 5c 3.1 % (mark 0.77) no | – | **really missed, stays failed**; cause not known |
| Unstable star (soft check 6) | collapse yes (+0.6 % and 0.001 %). Migration misses 6 of 7 | – | **really missed**; cause not known; the run at spacing 0.2 has its own plan |
| Neutron-star merger (soft check 7) | amplitude yes; time, frequency and convergence no | – | **really missed** |
| Waves at infinity (soft check 8) | yes by the published formula at r = 50 and by characteristic extraction at M/32 | both judged with the numbers known | already queued: M/48 with spheres at 30 to 70 (`../orbiting-binary/plan_waves_infinity_m48.md`), one or two nights of the card |
| Magnetised star at rest | yes: orders 4.30 and 2.93, mark 1.5 | it counts: plan committed before its runs (`../frontier-bns/results/magnetised_star/PLAN_new_check.md`) | done on 24 December; the old check stays failed |

## What a critical reader may ask

- **Known when the marks were set.** A: our errors at ρ = 1, 2, 4. B: our differences at A = 0.02, 0.06, 0.07, 0.08, and, from the diagnosis, one run at 0.05 with ρ = 2; so 0.05 is not used. C: that our stars agree with a second solution of ours, the mini star of maximum mass and Sanchis-Gual et al.'s PS1 to PS5.
  Passes are therefore expected in A and B; what is new is that the prediction can be wrong.
- **A replaces the paper by the exact solution for Z4c.** The reason is in the printed equations (Daverio et al. damp no Γ̂; the solver, like Cao & Hilditch, does), not in our result. CCZ4, which is the same system in both, is still held to twice the paper's error.
- **B says "from ρ = 8".** That is a weaker statement than the failed one, and the page must say it. The 2 % is the same number as in the failed check and stricter than the 5 % used at A = 0.02.
- **C takes other papers after a miss.** Row 10 stays failed. All usable tables found on 24 December were taken but one: arXiv:1704.08023 (13 self-interacting stars) prints two masses for each star that should be equal and differ by up to 3.7 %, so its last digits are no mark. It was not computed.
- **The program for C was tried on stars already known**: the mini star of maximum mass in the same table of 1307.4812 (all four numbers within 0.18 units), PS5 of Sanchis-Gual et al. 2017 on the spiral (within 0.05 units; its frequency has two digits) and their PS1. The judge was tried on the runs of `../new-checks-0.15` and gives the numbers recorded there.

## A. Gowdy, collapsing: ρ = 3, 6, 8

σ = 0.05, κ₁ = 1, Courant 0.25, T = 1000, exact gauge: as before. Both systems the user can choose, each with its own verdict. "Late" is T > 909.8, "whole" all of T ≤ 1000; the error is the largest of g_xx against the exact solution.

- A1. The run reaches T = 1000.
- A2. Order from ρ = 3 to 6 and from 6 to 8, late and whole: **3.5 to 4.5**.
- A3. The error is at most what the seen error at the next coarser of ρ = 2 and 4 becomes **at order 3.5**. The tolerance is not free: it is the lower edge of A2's band, 1.22 times the fourth-order value at ρ = 3 and 6 and 1.41 times at ρ = 8.
- A4. CCZ4 at ρ = 3: at most **twice the paper's** error, taken between the paper's values at ρ = 2 and 4 on a straight line in the logarithms. The paper has nothing beyond ρ = 4.

| | ρ = 3 | ρ = 6 | ρ = 8 |
|---|---|---|---|
| Z4c, late: predicted (limit) | 9.4·10⁻⁵ (1.14·10⁻⁴) | 5.97·10⁻⁶ (7.25·10⁻⁶) | 1.90·10⁻⁶ (2.65·10⁻⁶) |
| Z4c, whole | 2.94·10⁻³ (3.57·10⁻³) | 1.87·10⁻⁴ (2.26·10⁻⁴) | 5.94·10⁻⁵ (8.27·10⁻⁵) |
| CCZ4, late | 9.2·10⁻⁵ (1.12·10⁻⁴) | 5.84·10⁻⁶ (7.09·10⁻⁶) | 1.86·10⁻⁶ (2.59·10⁻⁶) |
| CCZ4, whole | 1.97·10⁻³ (2.40·10⁻³) | 1.25·10⁻⁴ (1.52·10⁻⁴) | 3.98·10⁻⁵ (5.55·10⁻⁵) |

Predicted: orders 3.95 to 4.0; CCZ4 at ρ = 3 is 1.29 (whole) and 1.35 (late) times the paper's. **Both pass.** Least safe: the late maximum at ρ = 8, if rounding errors grow over 128 000 steps.

May be called: "passed against the exact solution, from ρ = 3 on". The old comparison of Z4c stays failed, with its reason.

## B. Gauge waves in the puncture gauge: A = 0.03 and 0.04 at ρ = 8

Dissipation 0.02, no damping, Courant 0.25. End time 60 (0.1/A)²: 666 and 374. That is the rule used for 0.06 to 0.08; it stops before the wave becomes singular, whose time grows as 1/A² in the independent solution. Plain and shifted each have their own verdict, and both amplitudes must pass.

- B1. The independent solution (`../ten-checks/scripts/diagnosis/lapse_reference.py`), 400 against 800 points: within 10⁻³ of the wave; its conserved integral within 10⁻⁶.
- B2. Largest difference of the lapse's extremes at **ρ = 8**: at most **2 %** of the wave (A/2).
- B3. Order from ρ = 4 to 8: **3.5 to 4.5**.
- Reported, not counted: the difference at ρ = 4. It is expected to miss the 2 %, as before.

| predicted | A = 0.03, ρ = 4 | ρ = 8 | A = 0.04, ρ = 4 | ρ = 8 |
|---|---|---|---|---|
| plain | 17 % | **1.1 %** | 8.5 % | **0.55 %** |
| shifted | 20 % | **1.3 %** | 10.5 % | **0.7 %** |

The estimates come from the four amplitudes known at ρ = 4 and an order of 3.95. **Both pass**; the least safe is the shifted wave at 0.03. The reference gives its extremes on 200 points and ρ = 8 has 400; that is a difference below 2·10⁻⁴ of the wave.

May be called: "passed from ρ = 8 on; at ρ = 4 small waves miss at late times".

## C. Stars against printed numbers never compared here

Papers round, and the solver's input (central amplitude or frequency) is itself a rounded number. So no printed number is singled out as exact: of the one-parameter family of the solver's stars, the one is taken whose **largest** difference over all printed numbers, in units of their last digits, is smallest (`solver/examples/blind_stars.rs`).

Mark, the same as in row 10: every number within **0.5 units of its last printed digit: passed**; up to 1.5: undecided, which does not count as passed; more: failed. Half the radial step may move a number by at most 0.25 units, or it is missed.

| | Paper, table | Stars | Printed numbers used | Predicted |
|---|---|---|---|---|
| C1 | 1307.4812, Table II (after Macedo et al. 2013) | mini II; massive (λ̃ = 100) I, II | φ̃_c, ω̃, M̃, R̃ | pass: the mini star I, known, agrees within 0.18 units |
| C2 | the same | solitonic (σ₀ = 0.05) I, II | the same | **at risk, more likely missed than not**: the paper prints ω with 28 digits "to show the fine tuning needed"; the solver works with 16 |
| C3 | 1709.06118, Table I | ultra-compact BS1, BS2, BS3 | ω, M, Q | open; pass more likely than not |
| C4 | the same | ultra-compact PS1, PS2, PS3 | ω, M, Q | open: the same group's PS1 of 2017 has a Q that is 1.75 units off |
| C5 | 1806.07779, Table I | PS00, PS0 | ω, M, Q, Φ_c | **undecided or missed** for the same reason: the table repeats that PS1 |

- ω̃ of the massive and solitonic stars is used to six decimals, as printed for the mini stars: the paper says its further digits are no measure of precision.
- ω of C5 (0.98, 0.97) is a chosen round number and is held to 10⁻⁶, as good as exact, as in row 10; so is the test on the known PS1, which gives the same 1.75 units for Q as row 10.
- R̃ of mini II is left out: 4.52825 contradicts the paper's own R/M = 9.03368 with M = 0.53421, which gives 4.8259. The other five rows of the table agree with themselves.
- C1 and C2 each count for boson stars, C4 and C5 for Proca stars. Radial step 10⁻³, for C3 and C4 10⁻⁴ (light rings at radii down to 0.004). R is the radius with 99 % of the mass.
- Units are derived from the printed actions in the program's comments; the mini star I confirms them for the mini potential only.

May be called: "passed against [paper]" for each line that passes; row 10 stays failed. A miss by a paper's own error cannot be told from ours by this check.

## Cost and order

35 runs, one thread each, longest first; about 8 hours of one core, so about 2 hours with 3 to 5 processes. **Not run**: ρ = 16 for B, about 4 hours of core more (0.07 % expected), not needed for the marks. No run is stopped early; one that ends with an error is reported.

## Added after the runs: the judge repaired, no criterion changed

24 December 2026, after the runs had ended (14:25). **Judge repaired after the runs ended and before any result was read; A1 compared times exactly; no criterion changed.** Until then only the number of lines, the times and the end of each output file had been looked at.

- **Found from the end times:** A1 asked for T = 1000 exactly, but at ρ = 3 and 6 the time step is no round number and the files end at 1000.0000000000001. The collapsing Gowdy test would have been called failed for both systems whatever its errors. Times now agree within 10⁻⁶, as elsewhere in the judge.
- **Found by tests with invented data** (`test_judge.py`: every criterion just inside and just outside its limit, runs cut short, crashed or missing, stars not found). Both faults could only have let something pass that should not:
  - a value that is no number was passed over when the largest was taken; now it misses its criterion;
  - a star file without its lines, or with one line missing, counted as passed; now it is "not run". Neither is known to occur in the runs: the solver ends a run at the first such value, and every star file has its planned number of lines.
- `test_judge.py`: 4163 cases, 0 wrong with the repaired judge, 118 wrong with the one of 3f7f70e6.
- Two criteria never decide alone. A4 at ρ = 3 is looser than A3. And a size in A3 that is too large at ρ = 8 alone always comes with an order from ρ = 6 to 8 that is too low.

## C1 and C2 judged again with the solver of 0.17 (written 29 December 2026, 03:02, before the runs)

The solver was repaired in 0.16, after these two checks had failed. They run again with the same program, stars, printed numbers, radial step and criteria as in section C; nothing is changed. **Not blind:** the published numbers and our earlier results are known, a test of 0.16 was written with them, and the review of the website of 28 December reports C2's numbers. So a pass is told together with the first failure and with the words "the numbers were known". A miss stays a miss, also a narrow one. Results: `results/stars-0.17/`.

**Result (29 December, 03:36; solver of 0.17.0, commit 47b3cfdf).** In units of the last printed digit:

| | Largest difference (0.5 allowed) | Half the radial step moves a number by at most (0.25 allowed) | |
|---|---|---|---|
| C1: mini II | 0.28 | below 0.001 | |
| C1: massive I | 0.17 | 0.001 | |
| C1: massive II | 0.46 | below 0.001 | **C1 passed**, the numbers were known; failed on 24 December by the step, 0.63 |
| C2: solitonic I | 38,768 | below 0.01 | the search did not come to the published star (below) |
| C2: solitonic II | 0.59 | 0.007 | undecided, so not passed. **C2 stays failed** |

For solitonic I the program's search ends beside the published star: 61 central amplitudes, spread evenly, are too few where the family turns so steeply. The finer search of `blind_stars_2` (0.16) ends at a central amplitude of 0.0525000 with a largest difference of 0.29 units. That is another program than the one of the criteria, so it is told and not counted; star II decides C2 in any case.
