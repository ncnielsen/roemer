# Side by side: the mass of the solitonic star S-170

30 December 2026, before any run of the other code. The form is that of [the folder](../README.md). This is one star's numbers, with no evolution.

## 1. Question
A row on the Verification page fails because of one printed mass: for the solitonic star with central amplitude 0.17 and σ = 0.2, arXiv:2212.08023 prints 0.7134 and Roemer finds 0.713056. An earlier paper, arXiv:2108.11995, prints 0.713, which agrees. No erratum to either was found on 30 December 2026.
**Which mass does the authors' own public star solver give?**

## 2. The other code
**The star solver inside ExoZvezda** 6ef344c (26 November 2026, BSD 3), the public code of the group. Its example settings are this very star. The solver runs without the rest: `tools/driver.cpp`, written for this plan, includes its header from the other repository, sets the parameters and prints the mass. None of its text is copied here. `run.sh` fetches it, builds it with g++ alone, runs it and judges. The driver passes the compiler's syntax check; it has not been built or run.
It is not known whether the papers' numbers were made with this version of the solver.

## 3. The common problem
Central amplitude 0.17, σ = 0.2, boson mass 1, potential |φ|²(1 − 2|φ|²/σ²)², the same in both. The mass is the one at the outer edge of the solver's grid.

## 4. Every difference that remains
The solver uses its own coordinates and a fixed radial step, and joins the field to a decaying tail; Roemer has its own solver. All of this must vanish as the step falls, which section 7 tests.

## 5. What has been seen already
The [check of 30 December](https://github.com/ncnielsen/roemer/tree/verify/star-numbers-0.19/verification/star-numbers-0.19) found 0.71306 with an independent solver, with another author's public code and with Roemer. The authors' own solver has not been run. A Python solver published by an author of the first paper has no solitonic potential and cannot make this star.

## 6. The gate
A mini star with central amplitude 0.0124: mass 0.395 and frequency 0.971 within half a unit of the last digit. If it fails, the driver is searched and nothing is concluded.

## 7. The runs

| Run | Points | Length |
|---|---|---|
| `mini` | 1 million | 2048 |
| `s170_1` | 1 million (the example's setting) | 2048 |
| `s170_2` | 2 million | 2048 |
| `s170_wide` | 4 million | 4096 |

One core, below 1 GB. The time is expected to be minutes and is not measured; any Linux computer will do.

## 8. What is compared, and what decides
`tools/judge.py`, tested on made-up data. The mass is that of `s170_2`. **The failed row's own criterion, unchanged:** half a unit of the last printed digit agrees, up to one and a half units is undecided, more differs. With Roemer it agrees within 10⁻⁵.

| Word | Rule |
|---|---|
| **with Roemer, not with the printed 0.7134** | within 10⁻⁵ of 0.713056 |
| **with the printed 0.7134, not with Roemer** | within 0.00005 of 0.7134 |
| **not decided** | neither, or the mass changes between the settings by more than a quarter of the difference in question (8.6·10⁻⁵) |

**Not concluded:** why the paper prints 0.7134. In the first case the row stays failed, and the page can say that the authors' own public solver gives Roemer's number.

## 9. Stopping rules
One hour a star. No setting is changed after `s170_1`.

## Result, 30 December 2026, 23:50
The gate passed (mini star: mass 0.39502, frequency 0.97073). **With Roemer, not with the printed 0.7134** (`results/run.out`): the authors' own public solver gives 0.713052, Roemer 0.713056, and the settings change it by at most 3.6·10⁻⁶.

The solver also prints a second mass by another formula, evaluated at the outer edge of its grid:

| Length of the grid | Mass | Second mass | Second less first |
|---|---|---|---|
| 2048 (the example's setting) | 0.713052 | **0.713410** | 3.6·10⁻⁴ |
| 4096 | 0.713048 | 0.713233 | 1.8·10⁻⁴ |

The difference halves when the grid is twice as long, so the second mass tends to the first. With the example's setting it rounds to the printed 0.7134. Whether the paper's number was made this way is not known. The row stays failed by its own criterion.
