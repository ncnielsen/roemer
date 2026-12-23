# Plan of the repairs after the diagnosis (decision D73), with marks

The marks are written before the code and the runs. A missed mark is reported as missed and stays here. The marks of
parts 2 and 3 are added, and committed, before their own runs.

## Part 1. Constraint damping κ₁/α, and a warning

Source: Alic, Kastaun and Rezzolla 2013 (arXiv:1307.7391), section "Improved damping". They replace the constant κ₁ in
the equations of K, Θ and Γ̂ (every place where it stands) by κ₁/α, so that the product ακ₁ does not go to zero near a
singularity; the terms are then covariant in space only. They use κ₁ = 0.02 and 0.1 for one black hole.

**Design.** Run-file key `[evolution.damping] divide_by_lapse = true`, off by default. In every damping term the
product ακ₁ becomes κ₁: the code never divides by α, so α = 0 gives a finite number. The option travels in the flag
word that the kernels already receive, so no kernel gets a new argument.

**Hypothesis about α → 0.** With the option on, the damping terms have the rate 2κ₁ at every point, whatever α is. The
limit of the time step is 2κ₁Δt below the integrator's limit on the real axis: the same as for α = 1 without the option.
So nothing new is stiff inside a hole; what is new there is only that constraints are damped.

**Marks.**

| | what | mark |
|---|---|---|
| 1a | off: records | no golden or identity record is changed, and their tests pass |
| 1b | on: one point | the right-hand side equals the one without the option and with κ₁/α put in for κ₁, to 1e-13 of its largest value, for Z4c, CCZ4 and Z4cc |
| 1c | on: α = 0 | the right-hand side is finite, and ∂ₜΘ changes with Θ at the rate −κ₁(2+κ₂) |
| 1d | on: processor and emulated card | 0 values differ: vacuum (RK4 and low-storage), refined tree, star, cosmology |
| 1e | on: one card and many blocks | 0 values differ: refined vacuum, refined star, periodic box |
| 1f | on: order | the gauge wave with damping keeps the order asked of the solver without the option (the mark of `convergence_formulations`) |
| 1g | on: one black hole (puncture, κ₁ = 0.02 and 0.1, to t = 20 M) | finite; the Hamiltonian constraint outside the horizon at most 1.5 times that of the same run without the option |
| 1h | on: one star (TOV, one level, to t = 200) | finite; the change of the central density at most 1.5 times that of the run without the option |
| 1i | on: identity | a checkpoint of a run without the option is refused by the same run with it, and the reason names the key |
| 1j | warning | no run file of the repository triggers it in `roemer check` |
| 1k | warning | a run whose lapse grows logs it once, and before its values stop being finite |

**The warning.** The fastest damping rate is κ₁ max(2, 2+κ₂) times the largest α (times 1 with the option). The limits
on the negative real axis are those of the stability polynomials: 2.785 (RK4), 2.512 (RK3), 4.656 (low-storage RK4). The
warning is given above 0.8 of the limit: the dissipation takes a part of the same limit, and in the runs of the
diagnosis α grew exponentially, so 0.8 comes before the end. `roemer check` uses α = 1 for isolated bodies and the
lapse of the homogeneous universe for cosmological runs; the run uses the largest α it finds where it has the values on
the processor (every step there; on a card, at the steps with observers or checkpoints).

**Added after the review of the diagnosis (23 December; written together with its code, before any run of it).** The warning belongs in the run too, and a run whose
damping passes the limit itself stops with that reason. Mark **1l**: the stop comes before the values stop being finite, its reason is in
the message and in the output's `result`, and no golden run stops.

## Part 2. Gauge waves in the puncture gauge against an independent solution (new rows 3′, 4′, 6′)

Written on 23 December, before any run of these amplitudes. The old rows 3, 4 and 6 stay failed.

**What is compared.** The smallest and the largest lapse of the slice, solver against `scripts/diagnosis/slicing.py`'s equations (flat space,
1+log slicing, zero shift, Fourier derivatives; no code of the solver). The slicing does not depend on the shift, so the
comparison holds with the driver switched on. The reference takes its extremes over the same points as the solver.

**Runs.** Amplitudes 0.02 and 0.07, never run before; the plain and the shifted wave; ρ = 1, 2, 4; Z4c, `puncture-ch`, η = 2, σ = 0.02, κ₁ = 0,
Courant factor 0.25. Output every 10 crossing times (0.02) and every 2 (0.07).

**Until when.** The independent wave at A = 0.1 most likely becomes singular at a finite time, about T = 105 to 110 (`DIAGNOSIS.md`). If that
time goes as 1/A², it is about 2600 for A = 0.02 and about 215 for A = 0.07. The end times are well before: T = 1000 for 0.02 and T = 120 for 0.07
(60 at A = 0.1, scaled by 1/A²). The reference is computed with N and 2N points; it counts only as long as the two agree to 10⁻³ of the wave. If that ends earlier, the check ends there.

*Added after the runs:* the time was compared at A = 0.05 (`results/diagnosis/singular_0.05.txt`). The largest ∂ₓK grows by the same factor as at A = 0.1 at a time 4.2 to 4.3 times later (T = 300 and 320; 4 would be 1/A²). So the end times are well before a singularity for 0.02 and, on this estimate,
for 0.07. Later than T = 320 the runs with 512 and 1024 points no longer agree within 7 %, so the singular time itself is not measured at 0.05.

"The wave" is half the range of the lapse at T = 0 (about A/2), for every output of a run.

| | what | mark |
|---|---|---|
| 2a | the reference | N and 2N points agree to 10⁻³ of the wave at every output used; its conserved integral keeps its value to 10⁻⁶ |
| 2b | A = 0.02 to T = 1000, ρ = 4 | difference at most 5 % of the wave at every output; plain and shifted |
| 2c | A = 0.07 to T = 120, ρ = 4 | difference at most 2 % of the wave at every output; plain and shifted |
| 2d | order | largest difference over the outputs, ρ = 2 against ρ = 4: order 3.5 to 4.5, all four cases |

*Reported, no mark:* ρ = 1; the size of γ̃_yy − 1. *How far this is blind:* the marks were chosen from the runs at 0.01 and 0.1; the shifted wave was never compared before.

## Part 3. The Z4c of this solver and the "Z4c" of D18

The two are different systems (`DIAGNOSIS.md`, row 8). The old rows 4b, 6b, 7 and 8 stay as they were judged.
For our Z4c the verdict is **not comparable with the paper's Z4c**; it is not turned into "passed" by running another system. Two new rows stand beside it:

- **our Z4c by itself**: its own order against the exact solution. This is the check of what a user gets.
- **D18's system** (`z4_sc_rhs`, s = 1, c = 0) against D18's curves. A check of the code, not of what a user gets.

| | what | mark | known before? |
|---|---|---|---|
| 3a | our Z4c, collapsing Gowdy, κ₁ = 1, late and whole-run maximum of the error of g_xx, ρ = 2 → 4 | order 3.5 to 4.5 | yes, 3.98: not blind |
| 3b | D18's system, collapsing Gowdy, both maxima, ρ = 1, 2, 4, Θ damped at 2κα | at most 2 times D18's Z4c-d | ρ = 1, 2 known; ρ = 4 blind |
| 3c | the same, order ρ = 2 → 4 | 3.5 to 4.5 | blind |
| 3d | the same with Θ damped at κα, as D18 print it | reported beside 3b for every ρ; no mark, because a second try must not rescue a first one | ρ = 1 known (1.40 / 1.62) |
| 3e | D18's system, gauge wave 0.1 (row 4b), error of g_xx at T = 50 (ρ = 2, 4) and T = 100 (ρ = 4) | at most 2 times D18's g_tt; ends not before 145, 190, 300 | ρ = 1, 2 known; ρ = 4 blind |
| 3f | our Z4c, gauge wave 0.1 and shifted wave 0.1 | order (marks 4b, 6b) | yes, already judged |
| 3g | expanding Gowdy with the solver's κ₁/α: our Z4c and CCZ4, order at t = 5, ρ = 2 → 4 | 3.5 to 4.5 | not looked at |
| 3h | the same runs: ends | reach the ends asked in row 7: 18, 23, 24 (Z4c) and 36, 23, 25 (CCZ4) | yes; known to miss at CCZ4, ρ = 1 (last finite output 33) |
| 3i | D18's system and our CCZ4 with κ₁/α, expanding Gowdy, error at t = 5 and 10, ρ = 2, 4 | at most 2 times D18's curves | mostly known (about 1.5) |

The error of g_xx stands for that of g_tt in 3e: in this gauge both are the same function in the exact solution, and only g_xx is in the program's output.

**Hypotheses about the ends of the expanding runs with κ₁/α (t = 31 to 39), open so far.** Seen in the old outputs: with κ₁ = 2, 3 and 5 all runs end at 37 to 39,
whatever κ₁, scheme or grid; there det γ passes 10¹⁸, so χ = (det γ)^(−1/3) passes 10⁻⁶, which is the floor the right-hand side puts under χ (`CHI_FLOOR`, meant for punctures).
- E1. The floor ends these runs. *Prediction:* the same program built with a floor of 10⁻¹² takes them on to t = 45 (Z4c, κ₁ = 1 and 2, ρ = 1, 2). *Refuted* if they end at the same time.
- E2. The earlier ends (D18's system at 21, 25, 30, CCZ4 with κ₁ = 1 at 30 to 35) are not the floor: there the relative error is already near 1. *Prediction:* they do not move with the floor.

## After the first verdicts of part 2 (23 December, before the run named here)

2b and 2d fail for the plain wave at A = 0.02: at T = 1000 the lapse at ρ = 4 is off by 33 % of the wave, and the order over the whole run is 1.1. The verdict stays. Seen in the same files: until T = 400 the
difference at ρ = 4 is 1.1 % of the wave and the ratio ρ = 2 : 4 is 15 to 21 (order about 4); after that ρ = 2 is far off, and the difference at ρ = 4 grows about as T³.

*Question, as a diagnosis and not as a new mark:* is this truncation error that my mark underestimated, or does the solver go to another solution? *Run:* the same at ρ = 8. *Prediction, if it is truncation error:* the largest difference to T = 1000 is at most 1/8 of
that at ρ = 4 (4 % of the wave). *Refuted* if it is more than half of it (16 %): then the solver and the independent program disagree, and that is to be reported as such.

**Result.** As predicted for truncation error: 2.12 % of the wave to T = 1000, 1/15.4 of the difference at ρ = 4. From T = 300 on the ratio ρ = 4 : 8 is 13.8 to 18.2. (The largest and smallest lapse at ρ = 8 are over 400 points, not 200 as planned; at a smooth extremum that is a difference of about 10⁻⁶.) 2b and 2d stay failed.

## The floor of χ, counted and reported (plan, before the code)

The right-hand sides replace χ by 10⁻⁶ where it is smaller (`CHI_FLOOR`), on the processor and in the kernels, and so does the metric that the fluid of a star and the Maxwell field see. No line of the log and no part of the output says so. It is meant for a puncture; in an expanding spacetime χ = (det γ)^(−1/3)
falls everywhere, in a universe as 1/a², and passes 10⁻⁶ at a = 1000. A search for other floors on α or χ (`max`, `clamp`, `fmax` in the solver and the kernels) finds none.

The value of the floor is not changed here. Marks:

- **5a** A run in which the floor acts says so once in its log, and its output has the attribute `chi_floor`: when it first acted, at how many grid points at most and when, the smallest χ. Looked at when an observer is due, at the start and at the end, never at a time that depends on the computer's speed. Processor and emulated card give the same text, and so does a run resumed from a checkpoint.
- **5b** A run in which it does not act has neither line nor attribute.
- **5c** Nothing evolved changes: all golden digests stay as recorded, the new attribute left out of them.
- **5d** `roemer testbed` on the expanding Gowdy spacetime with κ₁/α says it, at t of 36 to 38 for Z4c (from the runs above; not blind).
- **5e** A homogeneous universe taken past a = 1000: the count goes from none to every point at the first look with a > 1000. Prediction: the scale factor agrees with the exact one before that, and departs from it after.
- **5f** `roemer check` says it beforehand for a universe whose a_ref at the end passes 1000, and for no run file of the repository.

**Results** (the marks as they stand above)

| mark | result |
|---|---|
| 5a | passed: one line, the attribute, the same text on the processor, on an emulated card and after a resume (`solver/tests/chi_floor.rs`, `gpu/tests/chi_floor_on_the_card.rs`). Not run on a real card, nor on several cards |
| 5b | passed |
| 5c | passed: all 22 golden runs and the checkpoint identities as recorded, the attribute left out of the digest |
| 5d | **missed as written**: `roemer testbed` prescribes the exact lapse, and with it the run ends at t = 15 with κ₁/α (t = 12 with κ₁), before χ is small enough. The ends at 37 and 38 belong to the algebraic slicing, which only the example program has. That the testbed counts the floor is tested on the exact data at a late time instead |
| 5e | passed: from none to all 1000 points at the first look with a > 1000. The scale factor is right to 3.5·10⁻⁴ there, too large by 1 % at 1100 and by 68 % at 1500 (`results/diagnosis/chi_floor_universe.txt`). A first run with ten times larger steps in Hubble times (`hubble_courant` 0.1) was wrong long before, from truncation error, and was replaced |
| 5f | passed: warned at a_ref = 1100, not at 900, and for none of the 107 run files read here |

## What ends the expanding Gowdy runs of CCZ4 and D18's system with κ₁/α (plan, before the runs named here)

*Read from the old outputs, so not blind.* α grows as about e^(t/2), and the exact |K| falls as 1/α: α|K| stays near 0.5. Θ does not fall: it settles at a level set by the truncation error and the damping. So α|Θ|, the size of Θ beside the expansion itself, grows.
In all runs that end before the floor of χ (D18's system with κ = 1, 2, 5; CCZ4 with κ = 1) the largest α|Θ| at the last output is 0.19 to 23; in all that go on to the floor (Z4c; CCZ4 with κ = 2 and 5) it is 0.15 or less. H/K² passes 1 some time before.

*Hypothesis F.* These runs end because the violation of the constraint, held in Θ, becomes as large as the expansion K and drives it (Θ stands beside K in the equations of χ, K and Θ), not because of the time step, the floor or the trace of Ã.

| | run (κ/α, κ = 1, ρ = 1 and 2, Courant factor 1/4) | prediction | refuted if |
|---|---|---|---|
| F1 | Θ set to 0 after every step (`theta=zero`), CCZ4 and D18's system | the runs go on to the floor, t of 36 to 39 | they end within 1 of their old ends (33, 30; 21, 25) |
| F2 | only Θ damped 10 times as fast (`ktheta=20`), nothing removed | Θ is smaller and the end comes at least 2 later, or at the floor | no later than 1 after the old ends |
| F3 | half the time step, unchanged otherwise | the ends stay within 1 | they move by more than 1: then the time step has a part |

The ends are those of outputs every 1. If F1 holds and F2 does not, Θ is what carries the growth, but not through its size alone, and the cause stays partly open.

## A new check of the weak wave: the shifted wave of 0.02 at ρ = 8 (decision D76, marks before the run)

A new check, not a repair of 2b and 2d, which stay failed at ρ = 4. The shifted wave has not been run at ρ = 8. Not fully blind: the plain wave gave 2.12 % and an order of 3.95 there, and the two waves differ little at ρ = 4 (32.7 % and 33.4 %).

Run: as in part 2 (Z4c, `puncture-ch`, η = 2, σ = 0.02, κ₁ = 0, Courant factor 0.25, output every 10), A = 0.02, shifted, ρ = 8, to T = 1000. Reference: `lapse_reference.py` with 400 points, which agreed with 200 points to 2.1·10⁻⁵ of the wave.

| | what | mark |
|---|---|---|
| 4a | largest difference of the smallest and largest lapse, to T = 1000 | at most 5 % of the wave |
| 4b | order of that difference, ρ = 4 → 8 | 3.5 to 4.5 |

Judged by `scripts/diagnosis/judge_rho8.py OUT REFERENCES shifted`. The program takes its extremes over 400 points and the reference over 200, a difference of about 10⁻⁶ at a smooth extremum.

**Result: both marks pass.** 4a: 2.22 % of the wave to T = 1000. 4b: order 3.91. On the processor, 2.1 hours on one thread.

**First results.** F1 **as predicted**: with Θ taken away all four runs go on to the floor's time, 38 to 39. F2: CCZ4 **as predicted** (39 and 39), D18's system at ρ = 2 too (28 for 25), but at ρ = 1 **refuted** (20 for 21). F3: **as predicted** for three (30, 21, 25); CCZ4 at ρ = 1 **missed** (39 for 33).

*A second look, before its runs (F4).* If in D18's system Θ is only held up by the violation H of the constraint, of size about αH over its damping, ten times the damping need not be enough where H grows faster than in CCZ4, but more should be.
Runs: D18's system, κ = 1, ρ = 1 and 2, `ktheta` = 100 and 400 (damping rate × time step at most 1.6, the limit is 2.785). *Prediction:* the end moves later with each step, and reaches the floor's time at 400. *Refuted* if 400 ends no more than 1 after the old ends.

**F4 is refuted:** the ends are 19 (`ktheta` 100) and 17 (400) at ρ = 1, 26 and 24 at ρ = 2. A stronger damping of Θ alone ends D18's runs earlier, though Θ taken away saves them. The two are not the same operation. `theta=zero` keeps K = K̂ + 2Θ. The extra damping keeps what is stored, K̂, and so in D18's system changes K by twice what it takes from Θ; in CCZ4 the program compensates and K stays.

*Last look (F5), before its runs.* D18's system, κ = 1, ρ = 1 and 2. *Hypothesis:* what matters is whether K keeps the violation that is taken out of Θ.

| | run | prediction | refuted if |
|---|---|---|---|
| F5a | Θ = 0 after every step with K̂ kept (`theta=zero-khat`) | ends early, no later than 1 after the old ends (21, 25) | it goes on past 30 |
| F5b | `ktheta` = 20 and 400 with K kept, as in CCZ4 (`kkeep=1`) | the floor's time, 36 to 39 | it ends within 1 of the old ends |

**F5 results.** F5a **as predicted**: 17 and 23. F5b **as predicted**: 39 and 38 at ρ = 1, 39 and 39 at ρ = 2. All ends: `results/diagnosis/row7_theta.txt`; what follows from them: `DIAGNOSIS.md`, row 7. The runs took about 10 minutes together.
