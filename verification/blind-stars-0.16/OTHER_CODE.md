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
