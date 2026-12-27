# The disputed stars in another code

Plan written on 27 December 2026, before any star was computed with the other code. (It had been compiled, and its documentation and sources read.) Results are added below the plan; the plan is not changed afterwards.

Three tables of `PLAN.md` disagree with our solver without a known reason: A1 (arXiv:2602.16916), B2 (arXiv:2506.06442) and C2 (arXiv:2109.12345). Another code computes the same stars. Nothing is assumed about the cause, our solver is not run and not changed.

## What was found

| Table | The authors' own solver or data | Used instead |
|---|---|---|
| A1 | not published (the paper describes a private one) | code R |
| A2 | not published | code R |
| B2 | not published: the paper names a commercial package; its public library evolves stars and does not make them | code R |
| C2 | not published | code S |

- **Code R:** github.com/GarethAMarks/Rotating_BS_solver, commit 71b6bcdd8fc2 (21 December 2026). Relaxation, fourth-order differences, compactified isotropic radius; its one-dimensional solver.
- **Code S:** github.com/GarethAMarks/Spherical_BS_Evolver, branch `proca-stars`, commit 239602f4b8f9 (19 October 2026). Shooting in areal radius, fourth-order Runge-Kutta; its Proca solver.
- **Cross-check, decides nothing:** `tools/proca_spherical.py` of code R (shooting, its own derivation of the equations), for C2; the scalar solver of code S (branch `master`, 9a7559467853) where it finds the star.

Both are by the same author, so they are independent of us and of the tables, but not of each other. Neither states a licence: they are run, not copied or passed on. They live outside this repository.

**Files read** (whoever read them does not write Roemer's star solvers): of R, `README.md`, `docs/usage_guide.md`, `main.cpp`, `solver.cpp` (parts), `potentials.cpp` (parts), `tools/proca_spherical.py`; of S, `README.md`, `BSParams.par`, the build script, `main.cpp` (part), function names of `ProcaStar.cpp`.

## Conversion

R and S: G = 1, frequency with lapse 1 at infinity.

- **R:** L = R/16π − |∂Φ|² − U. `solitonic`: U = μ²|Φ|² (1 − 2|Φ|²/σ²)², the potential of A1 and A2 with the same Φ and σ. `repulsive`: U = μ²|Φ|² + λ_R |Φ|⁴. With φ = √2 Φ, B2 has λ_R = λ = 4πΛ.
  Metric −f dt² + (l/f)(dr² + r² dΩ²): areal radius r √(l/f). Mass within a radius: from the metric, (areal radius)/2 · (1 − |∇(areal radius)|²).
- A1, A2: as in `PLAN.md`: φ̃₀ = √2 Φ₀/σ, Λ = √(8π) σ, M, R times Λ, Q times Λ²; A2's ω divided by Λ.
- B2: r₉₉ is the isotropic radius of the sphere with 99 % of the mass, r of code R. ω is given.
- **S:** L = R/16π − ¼ F F* − ½ μ² A A*, as C2 with κ = 8π. So its f(0) = a₀(0) √(κ/8π) with κ = 0.1: 0.31539. Light ring: first minimum of (lapse)²/r² from the centre.
- **Unit of mass in R.** Its grid is uniform in r/(1+r), so a star of radius 100 is badly resolved. μ is a parameter: with μ = k all lengths are divided by k and λ_R is multiplied by k². It is chosen so that the star's radius is near 1. One star is computed with two values of k; they must agree.

## Stars and resolutions

First stars not in dispute: 1307.4812 solitonic I (σ₀ = 0.05) and massive I; A2's 0.06 and 0.12; for Proca PS1 of 1709.06118, which has light rings. Then A1 (16), A2's 0.03, 0.18, 0.22, B2 (3), C2.

Two resolutions each, coarse first, the fine one with half the spacing. The coarse one is the first that passes the code's own resolution checks for the whole piece of the family that is needed.

**Which star:**

- *By definition* (A1): the paper's stars are the one of maximum mass and the one of maximum M/R₉₉. These are found on the other code's family, with no printed number used.
- *By fit* (A1, A2, undisputed ones): as in `PLAN.md`, the star whose largest difference to the printed numbers, in units of their last digits, is smallest.
- *By input*: B2 at the printed ω; C2 at the printed a₀(0), and also the star at the printed ω = 0.8900 that is nearest in light ring.
- *At Roemer's ω*: the star with the ω that `results/` gives for our star, to compare the other numbers with ours.

## Criteria

Error of the other code: the change from coarse to fine. A number can decide only if this is at most a quarter of the difference between the printed number and ours.

- **The code is fit for use** if every undisputed star agrees with its printed numbers within one unit of the last digit.
- **Agrees with the paper:** every printed number of the star (by fit or input) within one unit of its last digit.
- **Agrees with Roemer:** at Roemer's ω, every other number within one printed unit of ours, or within 5 % of the difference between the printed number and ours.
- **Neither:** neither of the two. Both can hold only if the two do not differ.
- A table has an outcome if all its stars have the same; otherwise it is given star by star. A star that the code does not find is "not decided".

Stars 0.18 and 0.22 of A2, where our solver returned another star, are compared with the paper only.

Two threads at most, no graphics card.

---

# Results

Run on 27 December 2026, after the plan (commit 05d94da3). All numbers: `other-code/stars.csv` (A1, A2, undisputed solitonic stars), `other-code/massive.csv`, `other-code/B2.csv`, `other-code/C2.txt`.

| Table | Outcome | In one line |
|---|---|---|
| **A1** | **agrees with Roemer**, all 16 stars | at our frequency the other code has our M, Q, R₉₉ and φ₀ to 8·10⁻⁷ or better; its best fit to the printed numbers misses by 1000 to 12 100 units, as ours did |
| **B2** | **agrees with Roemer**, all 3 stars | at our frequency M, Q and both radii are ours to 10⁻⁷; a second solver of the same author agrees |
| **C2** | **agrees with Roemer** | a₀(0) = 5 gives ω = 0.9001 and no light ring |
| **A2**, 0.03 | **agrees with Roemer** | R_N = 1.3554, printed 1.380; the other five numbers fit the paper too |
| **A2**, 0.18 | **agrees with the paper** | all six printed numbers within 0.94 units; our solver had returned another star |
| **A2**, 0.22 | **not the paper** | φ_c fits; ω (0.14 %) and both radii (2 %) do not, M and Q miss by 3 and 6 units; our solver had returned another star |

"Agrees with Roemer" means that two codes get the same numbers from the same equations. It does not say why the papers differ.

## Is the other code fit for use? Yes

Every undisputed star is within one unit of the last printed digit:

| Star | Largest difference (units) |
|---|---|
| 1307.4812 solitonic I and II | 0.81 (M) and 0.60 (R) |
| 1307.4812 massive I and II | 0.20 (R) and 0.47 (R) |
| 2201.06113, 0.06 and 0.12 | 0.41 (R_N) and 0.39 (N) |
| 1709.06118 PS1 | 0.4 (M); its light rings, 0.0418 and 0.0659 M, are printed 0.042 and 0.065: 0.9 |

## A1

Relative to the printed numbers, at the star that the definition picks (maximum mass, maximum M/R₉₉), fine resolution:

| Star | ω | M | Q | R₉₉ | M/R₉₉ |
|---|---|---|---|---|---|
| 0.02, massive | -3.25 % | +0.0027 % | +0.0042 % | +0.114 % | -0.1115 % |
| 0.02, compact | -2.98 % | -0.1332 % | -0.2155 % | -0.134 % | +0.0005 % |
| 0.03, massive | -2.21 % | +0.0007 % | +0.0012 % | -0.062 % | +0.0628 % |
| 0.03, compact | -1.87 % | -0.2986 % | -0.4815 % | -0.300 % | +0.0015 % |
| 0.04, massive | -1.66 % | +0.0029 % | +0.0043 % | -0.118 % | +0.1211 % |
| 0.04, compact | -1.56 % | +0.2177 % | +0.3506 % | +0.217 % | +0.0008 % |
| 0.05, massive | -1.22 % | +0.0003 % | +0.0003 % | +0.037 % | -0.0363 % |
| 0.05, compact | -1.08 % | -0.1800 % | -0.2886 % | -0.190 % | +0.0104 % |
| 0.06, massive | -1.10 % | +0.0053 % | +0.0085 % | -0.167 % | +0.1722 % |
| 0.06, compact | -0.95 % | +0.0329 % | +0.0526 % | +0.026 % | +0.0064 % |
| 0.07, massive | -1.13 % | +0.0507 % | +0.0786 % | -0.478 % | +0.5316 % |
| 0.07, compact | -0.99 % | +0.5179 % | +0.8276 % | +0.499 % | +0.0188 % |
| 0.08, massive | -0.66 % | +0.0022 % | +0.0030 % | +0.091 % | -0.0882 % |
| 0.08, compact | -0.96 % | +0.7549 % | +1.2068 % | +0.728 % | +0.0271 % |
| 0.09, massive | -0.61 % | -0.0006 % | -0.0007 % | -0.003 % | +0.0024 % |
| 0.09, compact | -0.77 % | +0.5170 % | +0.8250 % | +0.481 % | +0.0354 % |

- The definition uses no printed number. The maximum **mass** of the other code is the printed one, to 7·10⁻⁵ or better (σ = 0.07: 5·10⁻⁴), but the **frequency** of that star is lower than printed, by 0.6 to 3.3 %. The stars of maximum M/R₉₉ are 0.8 to 3.0 % low in the same way.
- At Roemer's frequency, for all 16 stars, every other number is within 0.4 units of ours.
- The stars of maximum compactness differ from the printed ones in M by up to 0.8 %, but M/R₉₉ itself agrees to 4·10⁻⁴: the maximum is flat, so the definition fixes this star badly. Only the comparison at one frequency and the fit decide there.

Printed, Roemer's and the other code's numbers, σ = 0.05 (all stars in `other-code/stars.csv` and `other-code/A1.md`):

| Star | | ω | M | Q | R₉₉ | φ̃₀ |
|---|---|---|---|---|---|---|
| 0.05-massive | printed | 0.123197 | 1.84796 | 2.45223 | 5.70489 | 1.052 |
| | Roemer | 0.1218528 | 1.847807 | 2.451911 | 5.718332 | 1.050933 |
| | other code, same ω, coarse | 0.1218528 | 1.847806 | 2.451909 | 5.718327 | 1.050933 |
| | the same, fine | 0.1218528 | 1.847807 | 2.451911 | 5.718332 | 1.050933 |
| | other code, by definition, coarse | 0.1216972 | 1.847964 | 2.452235 | 5.70696 | 1.051833 |
| | the same, fine | 0.1216973 | 1.847965 | 2.452236 | 5.706977 | 1.051832 |
| 0.05-compact | printed | 0.124466 | 1.71751 | 2.18327 | 5.14299 | 1.095 |
| | Roemer | 0.1231589 | 1.713323 | 2.174741 | 5.129919 | 1.096104 |
| | other code, same ω, coarse | 0.1231589 | 1.713323 | 2.174741 | 5.129919 | 1.096104 |
| | the same, fine | 0.1231589 | 1.713323 | 2.174741 | 5.129919 | 1.096104 |
| | other code, by definition, coarse | 0.1231257 | 1.714418 | 2.17697 | 5.133195 | 1.095815 |
| | the same, fine | 0.1231257 | 1.714418 | 2.17697 | 5.133196 | 1.095815 |

## B2, at the printed frequency

| Star | | M | r₉₉ (isotropic) | R₉₉ (areal) |
|---|---|---|---|---|
| I, ω = 0.90 | printed | 0.968 | 12.664 | |
| | other code, coarse | 0.968818 | 12.950098 | 13.936023 |
| | fine | 0.968818 | 12.950099 | 13.936023 |
| II, ω = 0.90 | printed | 1.659 | 21.658 | |
| | other code, coarse | 1.993630 | 21.743340 | 23.781046 |
| | fine | 1.993630 | 21.743341 | 23.781046 |
| VII, ω = 0.98 | printed | 0.335 | 26.942 | |
| | other code, coarse | 0.334085 | 27.091395 | 27.426168 |
| | fine | 0.334085 | 27.091397 | 27.426170 |

At the frequencies of our own best fits:

| Star, ω | | M | r₉₉ | R₉₉ |
|---|---|---|---|---|
| I, 0.8997354047 | Roemer | 0.97006775 | 12.928595 | 13.915845 |
| | other code, coarse / fine | 0.97006775 / 0.97006775 | 12.928595 / 12.928596 | 13.915845 / 13.915845 |
| II, 0.9003304948 | Roemer | 1.98949479 | 21.779885 | 23.813194 |
| | other code, coarse / fine | 1.98949479 / 1.98949479 | 21.779885 / 21.779885 | 23.813194 / 23.813194 |
| VII, 0.9799140547 | Roemer | 0.33473190 | 27.027945 | 27.363370 |
| | other code, coarse / fine | 0.33473190 / 0.33473190 | 27.027945 / 27.027947 | 27.363370 / 27.363372 |

Code S (shooting, areal radius), given the central amplitude of code R, returns the printed ω to 10⁻⁹ and the same M: 0.96881821, 1.99362977, 0.33408512. So M = 1.994 for star II comes from both of the other author's solvers.

## C2

| | a₀(0) | ω | Light ring (first minimum) |
|---|---|---|---|
| printed | 5 | 0.8900 | 0.017 |
| other code at a₀(0) = 5, coarse / fine | 5 | 0.900084 / 0.900084 | none / none |
| other code at ω = 0.8900, coarse / fine | 7.140 / 7.141 | 0.8900 | 0.0164 / 0.0164 |
| Roemer's best fit | 6.3863 | 0.8880341 | 0.04505 |
| other code there, coarse / fine | 6.3863 / 6.3863 | 0.8880341 / 0.8880341 | 0.0450 / 0.0451 |

With ω = 0.8900 ± 0.00005 the ring lies between 0.0161 and 0.0168, just inside or beside the printed 0.017 ± 0.0005, and a₀(0) between 7.12 and 7.16. So the printed ω and ring belong together in the other code too, with another a₀(0) than printed.

## A2

| Star | | φ_c | ω | M | N | R_M | R_N |
|---|---|---|---|---|---|---|---|
| 0.03 | printed | 1.065 | 2.129620 | 0.0463 | 0.01653 | 1.507 | 1.380 |
| | Roemer | 1.06593 | 2.129596 | 0.046365 | 0.016540 | 1.50719 | 1.35535 |
| | other code (fit), coarse / fine | 1.06593 / 1.06593 | 2.129596 / 2.129596 | 0.046365 / 0.046365 | 0.016540 / 0.016540 | 1.50719 / 1.50719 | 1.35535 / 1.35535 |
| 0.18 | printed | 1.025 | 0.790449 | 0.7835 | 0.7193 | 4.2572 | 3.9960 |
| | other code (fit), coarse / fine | 1.02500 / 1.02500 | 0.790450 / 0.790450 | 0.783497 / 0.783497 | 0.719266 / 0.719266 | 4.25721 / 4.25721 | 3.99609 / 3.99609 |
| 0.22 | printed | 1.025 | 0.685760 | 1.0736 | 1.1147 | 4.9647 | 4.7068 |
| | other code (fit), coarse / fine | 1.02484 / 1.02484 | 0.684779 / 0.684779 | 1.073924 / 1.073924 | 1.115283 / 1.115283 | 4.86832 / 4.86832 | 4.60869 / 4.60869 |

For 0.18 and 0.22 our solver had returned another star of the family. At the frequency of that star the other code has its numbers too, so it was a true star, only not the one asked for.

## Changes and faults on the way

- **Interpolation.** Code R prints a family star by star; the stars in question lie between. A cubic spline was first used and was too coarse near the largest mass (solitonic I missed by 9 units there, with 200 stars in the family). A spline of degree 7 on more closely spaced stars replaced it. This was decided on the undisputed star, but A1 had been seen by then. It changed the outcome of one star, σ = 0.08 massive (R₉₉ 5.0 units from ours before, 1.3 after). That star was therefore run again with a family about twice as dense: with either spline it is then within 0.03 units of ours, so the outcome does not hang on the spline.
- **Length of the families.** For σ = 0.02 and 0.03 the first runs ended before the star of maximum M/R₉₉ and were repeated with more steps. The σ = 0.02 runs were stopped by hand once that star was passed.
- **Charge.** Code R gives it twice. The integral over the star is used; the value read off at large radius loses digits on fine grids (10⁻⁴ at 0.03).
- **Radii** are not printed by code R. They are computed here from its profiles (`other-code/reader.py`), with the mass from the metric. Code S prints R₉₉ itself, for B2: the same within 10⁻⁶.
- **Unit of mass:** B2, μ = 10; the solitonic stars, μ = 15 to 30. The check with two values of μ asked for by the plan: B2 I with μ = 10 and 20 and B2 II with 10 and 5 agree to 10⁻⁷; σ = 0.09 with 15 and 25, at our frequency, within 0.9 units (massive) and 0.02 units (compact).
- The cross-check of C2 with `tools/proca_spherical.py` gave nothing within its time limit of 15 minutes. C2 therefore rests on one solver of the other author.
- **Read in addition to the list above:** more of `solver.cpp` (continuation, output) of R; `ProcaStar.cpp` (integration, matching, output), and from `BosonStar.cpp` of S its potential and right-hand sides. The latter gave the conversion for the scalar solver of S, which has our action: A = φ, λ_S = λ/2.

## What stays open

- Why the printed ω of A1, r₉₉ of B2 and a₀(0) of C2 differ. Not looked into, by the plan.
- Codes R and S are by one author, with no licence and no publication for these solvers found here. A second author's code was not run.
- A2's star 0.22: its printed ω and radii do not belong to its printed φ_c, M and Q in the other code.
