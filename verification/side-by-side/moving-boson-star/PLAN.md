# Side by side: a boson star crossing the grid

30 December 2026, before any run of the other code. The form is that of [the folder](../README.md).

## 1. Question
The Verification page has a failed row "A boson star crossing the grid". A mini boson star that should move in a straight line at speed 0.1 is about 6 % too slow in Roemer, at three spacings (criterion 6d of `verification/new-checks-0.16c/PLAN.md`, commit 9930d534). The other four criteria are met.
**Does another public code move the same star at the right speed?** If it does, the difference is ours and is traced. If it misses in the same way, the row stays failed and the page says that both codes do so. No cause is named here.

## 2. The other code
**Einstein Toolkit ET_2026_05** (manifest 427fa39, mostly LGPL and GPL), with three parts that matter here: McLachlan (`ML_CCZ4`), Carpet's boxes, and Canuda's `Scalar` arrangement, which evolves a complex scalar field with a mass (b20c267, branch ET_2026_05, GPL 2 or later, in the release's own list). It is run as it is, with settings only. It starts from given data by a setting (`IO::filereader_ID_*`), the way that has already worked for [the trumpet](../trumpet/PLAN.md) and [the FUKA hole](../fuka-hole/PLAN.md).
`build.sh` builds it on Ubuntu 24.04 and has not been tried. The Toolkit built earlier for those two plans will do if its list holds `Scalar/ScalarBase`, `ScalarEvolve` and `ScalarInit`; otherwise it must be built anew.

**Why not ExoZvezda** (6ef344c, BSD 3), the first choice. Its potential can be set to ours, but it cannot start our star by settings:
- Its single star has one velocity setting, `BS_rapidity`, a boost along x. Ours moves obliquely, with velocity (0.08, 0.06, 0).
- For a moving single star, the start value of the trace of K is assigned inside a double loop, so only the last term is kept (`SingleBosonStar.impl.hpp`, line 85); its classes for two stars add the terms up. At rest the trace is zero and nothing changes. We have read this and not run it.

Changing either would be a change of its source, which this form does not allow. Whether to tell its authors is for the Author.

## 3. The common problem
- **Star:** potential |φ|² with boson mass 1, central |φ| 0.05, mass 0.610, frequency 0.895, boson number 0.627267. It starts at (−16, −12, 0) with velocity (0.08, 0.06, 0) and is followed to t = 384.
- **Start data:** `tools/star.py` solves the star from the published equations and gives the exact boosted star at every point; `tools/fill.py` writes it into a file made by the Toolkit. The solver finds mass 0.610319, boson number 0.627267 and frequency 0.895235. The boosted star satisfies the constraints: the residue falls sixteenfold when the step of the differences is halved, to 3·10⁻⁵ of the largest source term.
- **Normalisation:** Canuda's field is Roemer's divided by √2, and its K_Φ is −½ of the normal derivative (its documentation). `tools/read_run.py` turns both back.
- **Grid:** outer face at 192, five levels, finest spacing 0.4, 0.3 and 0.24, step a quarter of the spacing on each level, 4th order in space, Runge–Kutta 4, mirror plane z = 0.
- **Gauge and damping:** 1+log and Gamma driver with η = 0.7 (the Toolkit's `betaDriver` is 4/3 of it: 0.9333), κ₁ = 0.1, κ₂ = 0, dissipation 0.1.

## 4. Every difference that remains

| | Toolkit | Roemer | What it can do |
|---|---|---|---|
| equations | CCZ4 (matched runs); BSSN (its usual ones) | Z4c | different treatment of constraint errors |
| the two finest boxes | stand still and cover the whole path: ±43.2 × 38.4 × 24 and ±28.8 × 24 × 12 | follow the star, half-widths 24 and 12 | the Toolkit's star never sees a box move |
| second level | ±57.6 × 57.6 × 48 | half-width 48 | small |
| joins of the boxes | 5th order in space, 2nd in time | Roemer's own | errors at the joins |
| start data | from `star.py` | Roemer's own solver and boost | the gate compares number, size and place |
| dissipation of the field | separate module, strength 0.1 | with the other variables | small |
| outer edge | its own radiative condition | Roemer's default | reaches the star after about 170 |

The first two rows mean that "ours" would not yet tell *where* in Roemer the difference lies.

## 5. What has been seen already
The other code has not been run. Roemer's numbers are known (`verification/new-checks-0.16c/results/check6`):

| Finest spacing | Velocity off by | Largest error of the boson number | of the largest field |
|---|---|---|---|
| 0.4 | 6.175 % | 0.0307 % | 0.486 % |
| 0.3 | 6.130 % | 0.0075 % | 0.257 % |
| 0.24 | 6.110 % | 0.0030 % | 0.166 % |

On made-up files with the start star on the coarsest grid, the reader gives a boson number of 0.627268, a largest field of 0.0500000 and the place to five decimals.

## 6. The gate
`run.sh … gate`, spacing 0.4, two short runs. Everything must hold before a long run starts:
- `trial`, the moving star for four of the finest steps. At t = 0 as the Toolkit wrote it: boson number within 0.01 %, largest field within 0.3 % of 0.05, place within 0.02.
- `rest`, the same star at rest in the middle, to t = 48: it moves by at most 0.02, keeps its boson number within 0.1 % and its largest field within 1 %.

If the gate fails, the set-up is searched, and what is changed is written here before the next attempt.

## 7. The runs

| Run | Finest spacing | Equations | Hours on 16 threads | Core-hours | Memory |
|---|---|---|---|---|---|
| gate | 0.4 | CCZ4 | 0.3 | 5 | 4 GB |
| `low` | 0.4 | CCZ4, matched | 2.2 | 35 | 4 GB |
| `medium` | 0.3 | CCZ4, matched | 5.9 | 95 | 8 GB |
| `high` | 0.24 | CCZ4, matched | 13 | 210 | 14 GB |
| `usual` | 0.4 | BSSN, the Toolkit's usual equations | 2.2 | 35 | 4 GB |

**What the hours rest on:** the speed measured for the Toolkit in the FUKA-hole runs on the Linux computer with the RTX 4090 (16 threads of its processor, 2.1·10⁸ point-steps per thread and hour, 1.6 kB a point), and a guess of 30 % more for the scalar field. The gate shows the true speed. No graphics card is used.
**Order:** gate, `low`, `medium`, then the word of section 8; `high` and `usual` after that. `high` is needed for the row's own criteria. The output is about 80 times ten fields: some 16, 33 and 58 GB for the three spacings, which may be deleted once the CSV file is made.

## 8. What is compared, and what decides
`tools/judge.py runs THEIRS OURS`, tested on made-up data. **The failed row's own criteria, unchanged, applied to the Toolkit:**

| | Criterion |
|---|---|
| 6a | all three runs reach t = 384 |
| 6b | boson number within 0.1 % at every output, finest run |
| 6c | largest field within 1 % of 0.05 at every output, finest run |
| 6d | velocity, from straight lines through the place over t ≥ 192, within 1 % of 0.1, direction included, finest run |
| 6e | the error of the boson number falls at order 3 or more from 0.3 to 0.24, or is below 10⁻⁵ in both |

The place is Roemer's own definition: the centroid of |φ|² on the third level (spacing 1.6, 1.2, 0.96), leaving out points below 10⁻⁴ of the largest value.

**The word**, from `low` and `medium`, and from `high` if it is there. "Missing speed" is the part of the speed along the path that is lacking.

| Word | Rule |
|---|---|
| **ours** | the Toolkit meets 6d at every spacing |
| **alike** | its missing speed is between half and one and a half times Roemer's at every spacing |
| **not decided** | anything else, or a run breaks down |

The speed in each quarter of the time is printed for both codes and not judged. `usual` is reported beside the others and changes no word.
**Prediction:** none; the rule here is that no cause is named before the other code has run.
**Not concluded:** that the right answer is what the Toolkit gives. The straight line at speed 0.1 is the exact answer for both. "Alike" would not turn the row into a passed one.

## 9. Stopping rules
Watchdog of three times the estimate (`run.sh`). A run stops at the first value that is not finite and counts as broken down. No setting is changed after `low` has started. A stopped run goes on from its saved state, written every hour. If the gate shows less than a third of the assumed speed, `high` waits for the Author.
