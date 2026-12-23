# The time step of a cosmological run: an error the run says itself (plan, with marks)

Written on 23 December, before the code. A missed mark is reported as missed and stays here.

**Seen** (while testing the floor of χ): a homogeneous radiation universe with `hubble_courant = 0.1` has a scale factor that is 3 % too small at a = 100, 54 % at a = 600 and 72 % at a = 1000, and nothing says so. With the default 0.01 it is 3.5·10⁻⁶ at a = 100 and 3.5·10⁻⁴ at a = 1000.

**Idea.** The run steps a second, homogeneous universe: one point, with the run's own right-hand side (formulation, damping, lapse condition, fluid source) and the run's own list of time steps, and compares it with the exact solution a = H₀τ, H = 1/(H₀τ²).
That costs a few microseconds per step, depends on the run file alone, and so can be known before the run: `roemer check` can say it as well. It measures the error of the time step in the background. It does not see the error of the grid spacing, nor that of the time step in waves and sound, which the ordinary `courant` limits.
The constraint H relative to K², the other candidate, needs the grid, holds the error of the spacing too, and does not see a universe that keeps the constraint but runs behind.

**Threshold: 10⁻³** in the scale factor or the Hubble rate, the larger of the two over the run. Then the density (∝ a⁻⁴) is off by at most about 0.4 %, well below the 7.5 % to which this repository compares a spectrum with a published one. And the default 0.01 stays below it up to a of about 1000, where the floor of χ ends the validity of every run (the error grows as a²: 3.5·10⁻⁴ there).
The comparison stops where χ = 1/a² reaches that floor, which has a warning of its own.

| | what | mark | known before? |
|---|---|---|---|
| 1 | the one point against the grid: homogeneous universe on a grid, BSSN, Z4c and CCZ4, `hubble_courant` 0.1 | a and K equal to 10⁻¹⁰ at the end | blind |
| 2 | the case seen above | the estimate gives 3 % at a = 100 and 54 % at a = 600, each to 1 % of the value | yes |
| 3 | order, 0.02 → 0.01, where the Hubble term sets the step | 3.8 to 4.3 | 4 expected |
| 4 | does it hold in an **inhomogeneous** universe? `curvature_perturbation`, A = 10⁻², run with 0.1 and with 0.01 to a of about 100: the relative change of the proper-volume scale factor a_V | within 10 % of what the estimate says | blind |
| 5 | a run above the threshold | one line in the log and the attribute `background_error`, also after a resume; neither below it | – |
| 6 | `roemer check` | the same warning, with a `hubble_courant` that is good: put into the file it removes the warning; no run file of the repository is warned about | – |
| 7 | nothing evolved changes | golden cosmology run and identities as recorded | – |
| 8 | cost | at most 1 s for the longest run file of the repository | – |

## Results (23 December)

Processor only. No card and no emulator: the estimate is made on the host, and no file of `gpu/` changed.

| | result | |
|---|---|---|
| 1 | χ, K and α of the one point and of the grid differ by at most 2·10⁻¹⁵ after 58 steps to a = 60 (BSSN, Z4c, CCZ4) | pass |
| 2 | −2.8958 % against −2.8960 % seen at a ≈ 100; −53.946 % against −53.950 % at a ≈ 600 | pass |
| 3 | order 3.97 | pass |
| 4 | a_V changes by −2.756 %, the estimate says −2.776 %: 0.7 % apart | pass |
| 5 | one line and the attribute, not repeated by a resume; neither when the error is below 10⁻³ | pass |
| 6 | the value suggested (0.053) removes the warning, and a_V is then off by −0.09 %; no run file of the repository is warned about, the largest error is 1.4·10⁻⁴ (at a = 628) | pass |
| 7 | the golden cosmology run and the identities are as recorded | pass |
| 8 | at most 0.02 s | pass |

*Found on the way.* A constraint damping too strong for the time step also upsets the one point, so such a run would have been warned twice for one cause. It now gets the damping's warning only.
