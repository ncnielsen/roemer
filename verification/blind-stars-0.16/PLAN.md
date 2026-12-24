# Blind check for 0.16: two boson stars with a thin wall

Written on 24 December 2026 and committed before the table was copied into this folder and before the check's stars were computed. One run, judged once; what goes wrong is reported, not repaired and run again.

**Question.** Does the repaired solver (relaxation, `solver/src/initial_data/boson_star/relax.rs`) give the solitonic boson stars that others have published in the range where the solver of 0.15 gave wrong stars without an error?

**Paper.** Marks, Staelens, Evstafyeva & Sperhake, "Long-term stable nonlinear evolutions of ultracompact black-hole mimickers", arXiv:2504.17775v2, Table I: two stars, each with σ₀, central amplitude A₀, M, N, r₉₉, C
and a radial oscillation frequency. Their solver shoots from both sides in quadruple precision, ours does neither. The old failures C1 and C2 (`../blind-checks-0.15`) stay failed.

## What was known when this was written

- The paper was read with every digit replaced by "#": the text around the table, the table's layout, the captions. Unmasked were only the equations: the action, the potential (1), the field equations (2) and the definition of N.
- A search result, seen while looking for a table, named **σ₀ = 0.06 and 0.08**. No central amplitude, mass, charge, radius or compactness of the paper was seen. The layout shows how many digits each number has: the first star's M has two
  digits before the point, the second's one.
- The repaired solver has already been run at σ₀ = 0.08 for amplitudes 0.0560 to 0.0960 and around σ₀ = 0.06 (0.05, 0.07), so our own values near the second star exist in the notes of the repair. They were compared with no published number.
- The solver was finished and committed (f1c6fd37) before this paper was chosen for the check.

## Conventions

Those of the paper's equations, which are the solver's: G = c = 1, S = ∫ √−g [R/(16π) − ½ (g^{μν} ∇φ̄ ∇φ + V)], V = μ²|φ|² (1 − 2|φ|²/σ₀²)², φ = A(r) e^{iωt}, lengths in 1/μ. No factor is applied.

| Printed | Ours |
|---|---|
| σ₀, A₀ | inputs, taken as exact: the stars are named after these digits |
| μM | `mass`, the ADM mass |
| μ²N | `number`, the Noether charge with J = (i/2)(φ̄∂φ − φ∂φ̄) |
| μr₉₉ | `r99`, the **areal** radius that holds 99 % of the mass. The paper does not say "areal" at the table; it writes r for the areal radius elsewhere |
| C | M/r₉₉, the caption's definition (not the largest m(r)/r) |
| radial oscillation frequency | not compared: the solver does not compute it |

If A₀ was rounded in print, our star differs from theirs by more than the rounding of M, and the check fails. That is accepted: no other amplitude is tried. If a convention turns out to be another one, that is also a failure, with its reason told.

## Which star, if several share the amplitude

`BosonStar::solve_all` gives all stars of the printed A₀, along the family until its amplitude is 1.2 A₀. Taken is **the one that has light rings** (r Φ′ = 1 at two radii). The paper calls both stars ultracompact and
says that they have a pair of light rings. The amplitude alone cannot tell stars apart that share it; this rule uses a property stated in words, and no printed number besides σ₀ and A₀.

- No star with light rings: **missed**.
- Two or more: **undecided**, so not passed. The nearest mass is never chosen.

## Criteria

For each star M, N, r₉₉ and C, eight numbers in all. The unit is that of the last printed digit.

1. **Step:** the number changes by at most **0.1 unit** between the steps 0.001 (the default) and 0.0005. Otherwise the number is undecided, so not passed. The limit is relative to the printed digits, not absolute.
2. **Agreement:** with the step 0.0005 it lies within **0.5 unit plus the change measured in 1**. Half a unit is what rounding allows.
3. The check passes only if all eight numbers pass. If the solver refuses a star, that star is missed.

C is M/r₉₉ of the same star, so it is hardly an independent number. There are two stars, not eight checks.

**Prediction:** all eight pass, with step changes below 10⁻³ units. Least certain are the assumption that A₀ is exact, and r₉₉ if theirs is not areal.

**What a pass may be called:** "two published solitonic stars with a thin wall, criteria set before the test". It says nothing about strongly self-interacting stars (C1) or Proca stars.

## Order of work

1. This plan, `judge.py`, `test_judge.py`, `run.sh`, `get_table.py` and the program `solver/examples/blind_thin_wall.rs` are committed.
2. `python3 get_table.py PAPER.pdf` copies the table into `reference/` and prints only the shape of the rows; second commit. `inputs.csv` holds σ₀ and A₀, `table.csv` the numbers to be met. **Nobody opens either file, or the paper, before step 3 is done.**
3. `./run.sh FOLDER` computes the stars from `inputs.csv` alone (processor, minutes). It refuses if a criterion or the solver is not committed or was changed after the table was copied, and if FOLDER exists.
4. FOLDER is stored in `results/` and committed.
5. `python3 judge.py FOLDER`, once.

`python3 test_judge.py` tests the judge and the reading of the table on invented numbers.
