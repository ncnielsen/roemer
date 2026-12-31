# Side by side: the unstable star that swings back

24 December 2026, before any run of the unstable star in the other code. The form is that of [the folder](../README.md).

## 1. Question
Check 6 of the soft checks fails: after the star's expansion our central density comes back too low and too early. Font et al. 2002 (gr-qc/0110047, Fig. 9) and Thierfelder et al. 2011 (arXiv:1104.4751, Fig. 5) agree with each other within 0.015 in height. **What are the right heights and intervals?** Both papers used 3D grids of some 20 points per star radius; a computation along the radius can be far finer.

## 2. The other code
NRPy, github.com/nrpy/nrpy, **d7cc9441** (22 December 2026), BSD 2-clause; its example `nrpy/examples/groovy_TOV_BSSN.py`, with the library GRHayL (github.com/GRHayL/GRHayL, **fc236a23**, 23 December 2026). It writes a C program, built here with gcc 15.2. Its method is used as it is: spherical coordinates, BSSN in covariant form of 4th order, RK4, WENO-Z on the primitives, HLL, an ideal gas (Γ = 2), 1+log lapse, Gamma driver (η = 0.2), radiation condition outside.
Settings changed (`tools/settings.sh` writes the file and the difference): central density 7.993·10⁻³ (its floor stays 10⁻¹³ of it), outer radius 40 instead of 20, 200, 400 and 800 radial points, end t = 1000, output every 0.5.
Two repairs to its build, none to its program: links from `GRHayL/lib` and `GRHayL/include` to where its own build puts them.

## 3. The common problem
K = 100, Γ = 2, ρ_c = 7.993·10⁻³, energy evolved, M = 1.4476, isotropic radius about 4.3. As in both papers nothing pushes the star but the error of the grid. Times therefore count from the first maximum.

## 4. Differences that remain

| | NRPy | Font | Thierfelder | Can change |
|---|---|---|---|---|
| symmetry | exactly spherical | one octant | one octant | the 3D ripples of a cube's surface: absent in NRPy |
| spacing | 0.2, 0.1, 0.05 | about 0.20 | 0.15 on the finest of five levels | the heights |
| outer edge | 40 | about 4.5 star radii (19) | 100 | matter lost |
| pressure | never below K ρ² (its own rule) | not said | not said | cooling below the start is forbidden: entropy can only grow, as it should |
| gauge | η = 0.2 | 1+log | see paper | nothing in ρ at the centre but the clock: proper against coordinate time, all use 1+log |

The central density is a scalar at a marked point, so it can be compared; its *time* is the code's coordinate time in every case.

## 5. The runs
N200, N400, N800; four threads, processor only: guessed 0.5, 2 and 7 hours by the speed of a trial (the *stable* star, 100 points, t = 5: 5 s; its density moved by 3·10⁻⁵). That trial is all that has been seen.
*If a run collapses or has no four maxima by t = 1000:* all three are repeated once with a push, the pressure raised by 0.5 % through the gas law (evolved K = 100.5), and both sets are published. The push then also changes the star: this is said beside the numbers.

## 6. Criteria (`tools/judge.py`)
The first four maxima after 0.6 ms, each the largest value within 0.3 ms; the mean of the two papers ± 0.035 ms for the three intervals, ± 0.030 for the four heights (the marks 6a, 6b, unchanged). Error of the finest run: its difference from the next.

| Result | Condition |
|---|---|
| **not resolved** | an error above half a mark (0.0175 ms, 0.015) |
| **the papers' numbers hold**: our failure is ours | all seven inside the marks |
| **they do not hold**, for the ones named | a value outside its mark by more than its error |
| not decided | anything else |

**Prediction:** they hold; heights at the finest spacing between the two papers' and 0.02 above, as finer grids lose less in the shocks. Fairly sure (about 80 %).
Reported, not judged: our own runs of check 6 in the same table, the first minimum, rest mass at the end.
**Not concluded from this:** why ours comes back too low. One code is not proof of a wrong published number: if the papers' numbers do not hold, a second code (GRHydro, planned) must say so too (D96).

## 7. Stopping rules
Each run once (and once with the push, if section 5 calls for it). A crash is reported. No setting is changed after the first run. Not before 0.15 is out. The newest version is looked up on the day.

## 8. The three runs, judged 31 December 2026, 04:30: not resolved
NRPy ran on a laptop (Core i7-8650U; built for x86-64-v3; the only setting beside section 2 is a saved state every 50). All three reached t = 1000.

| | 0.2 | 0.1 | 0.05 | Error | Half a mark | Font, Thierfelder |
|---|---|---|---|---|---|---|
| interval 1, ms | 0.8331 | 0.8361 | 0.8005 | **0.0356** | 0.0175 | 0.841, 0.838 |
| interval 2, ms | 0.7555 | 0.7603 | 0.7620 | 0.0017 | 0.0175 | 0.765, 0.757 |
| interval 3, ms | 0.7363 | 0.7364 | 0.7383 | 0.0020 | 0.0175 | 0.757, 0.739 |
| height 1 | 0.4168 | 0.4236 | 0.4262 | 0.0026 | 0.015 | 0.417, 0.425 |
| height 2 | 0.2985 | 0.3066 | 0.3069 | 0.0003 | 0.015 | 0.309, 0.316 |
| height 3 | 0.2476 | 0.2546 | 0.2557 | 0.0011 | 0.015 | 0.250, 0.262 |
| height 4 | 0.2243 | 0.2282 | 0.2302 | 0.0019 | 0.015 | 0.225, 0.240 |

**Verdict by section 6: not resolved,** because of the first interval alone. The other six values are inside the marks of the papers, and their errors are at most a fifth of what is allowed.
**One run more,** written down before it starts: 1600 points (0.025), the same program with its parameter `convergence_factor = 2`, about 19 hours. The verdict is then read by the same criteria from 400, 800 and 1600 points. If it is again "not resolved", it stays so and no further grid follows.
