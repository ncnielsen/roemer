# New runs with 0.15's code: noise on flat space, Gowdy, gauge waves in the puncture gauge

Written 24 December 2026 and committed before any run named here. Decision D81: a replacement check counts as passed only if its mark was committed before a new run of the code to be judged; the old failure stays beside it; a repair that is
off by default is called "passed with this option". Marks are not moved afterwards, a missed mark is reported as missed.

The old checks: `../ten-checks/plan_marks.md` (marks, commit c13613f1), `../ten-checks/README.md` (verdicts), `../ten-checks/DIAGNOSIS.md` (causes), `../ten-checks/plan_repairs.md` (first new checks, 96db8975), `../algebraic-constraints/` (the option of check 1).
Papers: **D18** Daverio, Dirian & Mitsou 2018 (arXiv:1810.12346), **CH12** Cao & Hilditch 2012 (arXiv:1111.2177), **A13** Alic, Kastaun & Rezzolla 2013 (arXiv:1307.7391).

## 0. What a critical reader could call a mark chosen after the result

**None of these checks is blind.** The numbers of the same programs, one or two days older, are known for most of the runs, and the programs are deterministic: where nothing in the solver has changed, a run repeats its old digits. Point by point:

1. **Check 2 (Gowdy, collapsing) changes what is compared, after a failure.** The solver's own Z4c missed the old mark (2.0 to 2.6 times the paper's error, mark 2) and will miss it again. The replacement asks it for its order only, and puts the paper's own system against the paper.
   The reason lies in the printed equations and needs no run of ours (section 2), but it was looked for because the check had failed, and that the paper's system meets the mark (1.2 to 1.7) was known when this was written. The old mark is applied to the solver's Z4c all the same and printed beside the verdict.
   The system that meets the mark is one that a user cannot choose in a run file.
2. **Check 4 (gauge waves): the 2 % has no published source.** It is a tolerance of ours, set on 23 December (96db8975) after the runs at A = 0.01 and 0.1 and before those at 0.07. It is kept although the shifted wave is known to miss it (2.40 %).
3. **Checks 1 and 3 turn an option on because it was seen to help.** The marks are the old ones. Hence "passed with this option", never "passed".
4. **The settings of the options were not searched again here**: κ₁ = 1 and the Courant factor are the paper's. That half the time step or a stronger damping of Θ takes CCZ4 past the mark that it misses in check 3 is known (`plan_repairs.md`, F2 and F3); it is not used.

What is new, so that the runs can say something the old ones did not: two further samples of the noise (check 1), the paper's Z4c with everything the paper says of its set-up (checks 2 and 3; only two of these twelve runs have been made before, at one spacing each), and the amplitudes 0.06 and 0.08 (check 4).
The new samples and amplitudes can only turn a pass into a failure: they are required in addition to the old ones, and replace none.

## 1. Robust stability with the algebraic constraints imposed

*Old check:* row 1, **failed**: undamped, in harmonic slicing, E(1000)/E(500) = 10.7, 11.5, 10.6 (Z4c) and 10.9, 11.9, 10.8 (CCZ4) for ρ = 1, 2, 4, mark 3; E(10)/E(1) = 1.63 at ρ = 1, mark 1.5.

*Why a new run.* The check ran the solver without a step that both papers have. CH12, Sec. II, on det γ̃ = 1 and tr Ã = 0: "In our numerical experiments they are imposed explicitly after every time-step. If the constraint projection is not performed then one is performing free-evolution in
the larger phase space", whose properties "must be re-evaluated". D18 removes tr Ã after every substep. The solver has it as an option, `[evolution] impose_algebraic_constraints = true`, off by default.

*Marks: 1a to 1d of `plan_marks.md`, unchanged*, E = largest error of g_xx:

| | what | mark | source |
|---|---|---|---|
| 1a | CCZ4, E at T = 9.5 to 10 (median), κ = 0 | ≤ 19.8, 5.16, 1.33 ·10⁻¹⁰ | twice D18, Fig. 1 |
| 1a | the same, κ = 1 | ≤ 22, 5.78, 1.47 ·10⁻¹⁰ | twice D18, Fig. 2 |
| 1b | E(ρ)/E(2ρ) at T = 10; Z4c and CCZ4, κ = 0 and 1 | 2.5 to 7 | the size of the noise, 1/ρ² |
| 1c | E(10)/E(1) | κ = 0: ≤ 1.5; κ = 1: ≤ 2.6 | D18: 1.0 and 1.28 |
| 1d | harmonic slicing, κ = 0, no dissipation, to T = 1000 | finite; E(1000)/E(500) ≤ 3 | linear theory: constant modes grow as T, ratio 2 |
| 1d | puncture gauge, Z4c, σ = κ = 0.02, to T = 1000 | finite; H(1000) ≤ H(10) | CH12, Sec. IV: the monitor decreases |

*Runs.* ρ = 1, 2, 4, Z4c and CCZ4, with the option, for **three samples of the noise**: sample 0 is the solver's own (that of the old check), samples 1 and 2 are new (`NOISE_SEED`), of the same size and in the same fields. All marks must hold in all three. The reason for more than one: the noise of the testbed is always the same numbers, so its
result with the option is known, and at ρ = 4 it is suspected to depend on the sample (`../algebraic-constraints/README.md`).
The same runs without the option, sample 0, are made as well and reported (1′): they show what this code does by default.

*Prediction.* Sample 0 passes: known for Z4c and CCZ4 (E(1000)/E(500) = 1.99, 1.95, 0.78 and 1.98, 1.99, 1.40; E(10)/E(1) = 1.33 at ρ = 1). Samples 1 and 2 pass 1a, 1b and 1d; the mark most likely to be missed is 1c at ρ = 1, κ = 0. Without the option the same marks are missed as before.

*What may be said if it passes:* "Passed with this option (`impose_algebraic_constraints`, off by default). Without it the check fails."

## 2. Gowdy, collapsing

*Old check:* row 8, **failed for Z4c**: error of g_xx 2.2, 2.4, 2.4 times D18's "Z4c-d" (late maximum) and 1.98, 2.4, 2.6 times (whole run), mark 2. CCZ4 passed.

*Why a new check.* D18's "Z4c-d" and the solver's Z4c are two systems of equations with one name. In D18's equation for Γ̂^i the damping stands as −2ακ **c** Z̃^i, and their Z4c has c = 0: no damping of Γ̂. The Z4c of CH12, which the solver has, contains −2ακ₁(Γ̃^i − Γ̃_d^i). D18's equation for Θ has a term Z̃^i(α∂_iχ − χ∂_iα)
that CH12's has not. (The solver's Z4c differs from CH12's in one term too, the undifferentiated Γ̃ in the Ricci tensor, `../published-ricci/PLAN.md`; its default is used here.) This is read from the two papers, and would hold if our error had been smaller than the paper's. So D18's curve is no mark for CH12's system, whichever way it falls (decision D73, 3).
CH12 ran this spacetime only in the puncture gauge and print no size of an error at fourth order: **for the size of the solver's Z4c error no mark is possible.**

*Marks.* The test as in D18: harmonic slicing, zero shift, σ = 0.05, κ = 1, Courant factor 0.25, to T = 1000, ρ = 1, 2, 4. The factor 2 and the band of the order are those of the old marks 8b and 8c.

| | what | mark | source |
|---|---|---|---|
| 2a | all runs | finite to T = 1000 | old 8a |
| 2b | the paper's Z4c (s = 1, c = 0) against "Z4c-d"; CCZ4 against "CCZ4-d": largest error of g_xx over the whole run and for T > 909.8 | ≤ 2 times the paper's: Z4c-d 0.111, 6.23·10⁻³, 3.64·10⁻⁴ and 3.15·10⁻³, 1.96·10⁻⁴, 1.25·10⁻⁵; CCZ4-d 0.115, 7.66·10⁻³, 4.91·10⁻⁴ and 4.97·10⁻³, 3.40·10⁻⁴, 2.19·10⁻⁵ | D18, Fig. 22 |
| 2c | order of the late maximum, ρ = 2 to 4: the paper's Z4c, CCZ4, the solver's Z4c | 3.5 to 4.5 | exact solution; old 8c |
| 8b | the solver's Z4c against "Z4c-d", the old mark | ≤ 2, **printed, not deciding** | D18, Fig. 22 |

The paper's Z4c is run with its own set-up (tr Ã removed after every substep, Γ̂ at the start from the exact derivative), which the first new check of 23 December did not do, and with both readings of the damping of Θ: 2κα (Alic et al. 2012, and the solver's CCZ4) and κα (as D18 print it). **Both must pass**, so that no reading is chosen.

*Prediction.* 2a and 2c pass (order 3.98 known for the solver's Z4c). 2b passes with ratios of 1.2 to 1.4 for 2κα and 1.3 to 1.7 for κα; known without the paper's set-up at all three spacings, and with it at ρ = 1 for κα (1.40 / 1.64). CCZ4 1.3 to 1.4. **The old mark 8b is missed again** by the solver's Z4c in five of six numbers.
Imposing the algebraic constraints does not change that (`../algebraic-constraints/README.md`), nor does κ₁/α; neither is turned on here, so nothing in this check needs an option.

*What may be said if it passes:* "The paper's 'Z4c' is another system than the solver's. That system, put into our program, agrees with the paper within a factor of 2. The solver's own Z4c converges to the exact solution at fourth order; its error is 2.0 to 2.6 times that of the paper's system" (with the numbers of the new runs). Not: "Z4c agrees with the paper".

## 3. Gowdy, expanding, with the damping divided by the lapse

*Old check:* row 7, **failed**: the errors met the marks, but the runs end at t = 14, 16, 17; the paper's at 20, 26, 27 (Z4c-d) and ≥ 40, 26, 28 (CCZ4-d).

*Why a new run.* The rate 2κ₁α grows with the lapse, here as e^(t/2), and a Runge–Kutta step of fourth order is unstable once 2κ₁αΔt > 2.785. That is a property of the integrator, not of our result. A13 replace κ₁ by κ₁/α; the solver has it as `[evolution.damping] divide_by_lapse = true`, off by default (D73, 1). D18 do not say that they divide.
Imposing the algebraic constraints does not remedy it (same ends) and is not turned on. **For other marks there is no reason independent of our result, so all old marks stay.**

*Marks: 7a to 7c, unchanged*, applied to the solver's Z4c and CCZ4 and, as in check 2, to the paper's Z4c in its own set-up with both readings of the damping of Θ (2κ and κ, both divided by the lapse). Algebraic slicing, σ = 0.05, κ = 1, Courant factor 0.25, ρ = 1, 2, 4.

| | what | mark | source |
|---|---|---|---|
| 3a | error of g_xx at t = 5 and 10, ρ = 2 and 4 | ≤ 2 times D18's: Z4c-d 9.22·10⁻³, 5.67·10⁻⁴, 8.95, 0.628; CCZ4-d 6.32·10⁻³, 3.88·10⁻⁴, 2.96, 0.231 | D18, Fig. 20 |
| 3b | order at t = 5, ρ = 2 to 4 | 3.5 to 4.5 | exact solution |
| 3c | end: the first output with a relative error of g_xx above 1, or the last finite one | not before t = 18, 23, 24 (Z4c) and 36, 23, 25 (CCZ4) | 90 % of D18's ends |

(The first judgement took the first output that is *not* finite as the end, one unit of t later. The last finite one is used here, as on 23 December; it is the stricter reading.)
The solver's Z4c is kept to the old marks here although section 2 calls the systems different: the old mark can be applied, and leaving it out would drop a mark after a failure. The paper's system stands beside it so that both Gowdy tests are treated alike.

*Prediction:* **the check fails.** CCZ4 at ρ = 1 ends at t = 33, mark 36 (known). The paper's Z4c at ρ = 1 with 2κ passes a relative error of 1 at t = 17, mark 18 (known without the paper's set-up; that number was in the outputs of 23 December but was given no verdict there).
With κ as printed, ratios at ρ = 2 are 1.74 and 1.95 and the end is at t = 23, mark 23 (known): inside by a hair, so ρ = 4 may miss. The solver's Z4c meets all its marks (ratios 0.11 to 0.46, ends 37, 37, 38).

*What may be said:* if all pass, "passed with this option (`divide_by_lapse`, off by default)". If only the solver's Z4c passes: "failed; the runs last longer with the option, to t = …", with the marks missed.

## 4. Gauge waves in the puncture gauge

*Old checks:* rows 3, 4 and 6, puncture gauge, **failed** (in rows 4 and 6 "in substance"): the lapse should have lost nine tenths of its wave by T = 1000. At A = 0.01 it has 1.17 to 1.37 times its first range; at 0.1 the lapse collapses.

*What was wrong with the published mark.* The mark was made from a statement of CH12: with the puncture gauge the coordinates "are rapidly driven to match inertial coordinates", "the amplitude of the gauge wave decreases". For the equations as printed this cannot be what a correct code finds, and that is known without the solver:
- Linearised, 1+log slicing gives α and K a wave equation of speed √2 without damping; η stands only in the equation of the shift, and the slicing does not depend on the shift.
- In flat space with zero shift ∫√γ_xx(0) e^(−α(0)/2) Ei(α/2) dx is conserved exactly, and a uniform lapse on a flat slice of length 1 has another value of it.
- A second program without any code of the solver (`../ten-checks/scripts/diagnosis/lapse_reference.py`) keeps the wave: at A = 0.01 its range at T = 1000 is 1.39 times the first one.

Why CH12's runs lose the wave is not known. At A = 0.1 the solution most likely becomes singular at T of about 105 to 110, so no mark at T = 1000 is possible for it.

*The replacement* (D73, 2) compares the smallest and largest lapse with the second program. Marks 2a, 2c, 2d of `plan_repairs.md`, unchanged; "the wave" is A/2:

| | what | mark | source |
|---|---|---|---|
| 4a | the reference with N = 400 and 800 points, at every output; its conserved integral | agree to 10⁻³ of the wave; constant to 10⁻⁶ | the exact equations of the slicing |
| 4b | difference of solver and reference at ρ = 4, at every output (every 2) | ≤ 2 % of the wave | the independent solution; the 2 % is ours |
| 4c | order of the largest difference, ρ = 2 to 4 | 3.5 to 4.5 | the independent solution |

*Runs.* Plain and shifted wave, Z4c, `puncture-ch` (CH12's coefficients), η = 2, σ = 0.02, κ₁ = 0, Courant factor 0.25, ρ = 1, 2, 4; no option is needed.
**A = 0.07 to T = 120** is the check of `plan_repairs.md`. **A = 0.06 to T = 166 and A = 0.08 to T = 92** have not been run before: the neighbours on both sides, with the end time by the old rule 60·(0.1/A)², rounded down to an output, and the same marks. ρ = 1 is reported.

The plain and the shifted wave are judged apart, as in rows 3/4 and 6. A wave has passed without qualification only if all three amplitudes pass. If 0.07 passes and a neighbour does not, the text is "passed at A = 0.07 to T = 120; failed at A = …", in one sentence.

*Prediction.*

| difference at ρ = 4, mark 2 % | A = 0.06 | A = 0.07 | A = 0.08 |
|---|---|---|---|
| plain | 2.7 %, **missed** | 1.62 % (known), passed | 1.0 %, passed |
| shifted | 4.0 %, **missed** | 2.40 % (known), **missed** | 1.5 %, passed |

The estimates at 0.06 and 0.08 come from the power of A between the known 0.5 % (A = 0.1, T = 60) and 1.62 % (A = 0.07, T = 120), about A^(−3.3); the shifted wave is taken 1.48 times larger. The reference and the order pass everywhere (known at 0.07: 3.75 and 3.84).
So most likely: the plain wave passes at 0.07 and 0.08 only, **the shifted wave fails**. That the miss is truncation error, which falls as h⁴, is no reason to move a mark that was set for ρ = 4. A run at ρ = 8 would be another check with its own plan; it is not in this one.

## 5. Commands, cost, stopping rules

    verification/new-checks-0.15/run.sh FOLDER [PROCESSES]        # FOLDER outside the repository
    python3 verification/new-checks-0.15/judge.py FOLDER

`run.sh` refuses to start unless this plan, the judge, the list of runs and the solver are as committed. It builds the two programs once, writes the commit, the times and the sums of the programs into FOLDER, and does each line of `jobs.txt` (138, written by `make_jobs.py`) once on one thread, the graphics cards hidden.
Repeated, it goes on with what is missing. `judge.py` prints a verdict for every mark; a missing run is NOT RUN, never passed.

| check | runs | thread-hours |
|---|---|---|
| 1, three samples and the default | 84 | 0.8 |
| 2 | 12 | 0.55 |
| 3 | 12 | 0.02 |
| 4, with 12 reference solutions | 30 | 0.4 |
| together | 138 | **about 2**, the longest single run about 6 minutes |

From 2.0 to 2.6 μs for a point and time step, measured on one free core of the laptop. On a fully loaded computer the runs of 23 December took about five times as long (12 μs, from 2.1 hours for ρ = 8), so up to 10.

*Stopping rules.* Each run once. A run that is no longer finite ends there and is judged so. A run stopped from outside is repeated unchanged, and that is said. No setting is tried to make a mark pass. The judge is run when all runs have ended, and its whole output is kept in `results/`, with the commit. The default of the solver is not changed by any of this.
The old rows of `../ten-checks/README.md` stay "failed".

## 6. How the tools were tried, before the marks were committed

- The noise of samples 1 to 3 at ρ = 2 for two time steps (T = 0.004): size and fields as sample 0. The time per step on the linear wave, a test that is not judged here, to T = 20.
- `judge.py` on the **old** outputs of 23 December (check 1 for Z4c, checks 2 to 4 where they exist): it gives the numbers recorded in `../ten-checks/results/` and `../algebraic-constraints/`. This is where two known numbers quoted above were read for the first time (the paper's set-up at one spacing each); no mark was changed after it.
- `run.sh` in a copy of the repository with 48 tiny runs at ρ = 1 (noise to T = 0.01, Gowdy and waves to T = 1): refusal when something is not committed or when it already runs, and going on after a stop. The judge calls all of them not judged; none reaches a time at which a mark stands.
- Not one of the 138 runs has been made with the code to be judged.
