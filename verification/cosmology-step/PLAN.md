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

# The floor of χ follows the expansion (decision D76; plan, with marks, before the code)

In a cosmological run the floor of χ is 10⁻⁶/a_ref(τ)², with τ the time of the Runge–Kutta stage, in place of 10⁻⁶. The radiation fluid, which had no floor, takes the same one: in its primitive states, its fluxes, its sources and its stress-energy. Every other run keeps the floor it has, and its matter too.
So a homogeneous universe is always a factor 10⁶ above the floor. The floor acts where χ falls to a millionth of the background's, as next to a hole.

The error of the time step grows as a²: with `hubble_courant = 0.01` it is 3.5·10⁻⁴ at a = 1000 and would be about 3.5·10⁻² at 10⁴, whatever the floor. It falls with the fourth power of `hubble_courant`, so 0.003 should give 2.8·10⁻⁴ at 10⁴. Hence mark F1.

| | what | mark | known before? |
|---|---|---|---|
| F1 | homogeneous universe, `hubble_courant` 0.003, to a = 10⁴; BSSN, Z4c, CCZ4 | a right to 3.5·10⁻⁴ at every output, and the floor never acts | blind |
| F2 | the same with 0.01, through a = 1000 to 2000 | error ∝ a² all the way: at 2000 four times that at 1000, to 5 % | blind; with the old floor it was 68 % off at 1500 |
| F3 | `curvature_perturbation`, A = 10⁻³, to a = 2000 | a_V follows a_ref to 1 % | blind |
| F4 | runs below the old border | golden cosmology run bit for bit as recorded. Exception by design: a point with χ < 10⁻⁶ in a universe with a < 1000 | – |
| F5 | runs that are not cosmological | golden runs with matter and with punctures, and the identities, as recorded | – |
| F6 | processor = emulated card (one card; several blocks), at a > 1000, with points below the floor | 0 values differ; a kernel without the fluid's floor is found by the test | – |
| F7 | resume past a = 1000 | 0 values differ, and the same attributes | – |
| F8 | the report `chi_floor` | names the floor in use; a universe past a = 1000 is not reported; points below the new floor are; `roemer check` no longer warns of a = 1000 | – |

**F3 is missed** (first run): a_V is 1.95 % below a_ref at a = 2000. It is −0.20 % at 802, −0.63 % at 1205, −1.2 % at 1608: about 0.1 % − 2.05 %·(a/2000)², before and after a = 1000 alike.

*Hypothesis:* not the floor but the coarse grid (10³ points, ten to a wavelength of k⋆). A violation of the constraint left by the grid acts as a curvature of space, whose weight beside radiation grows as a². *Runs, written before they were made:*

| | run | prediction | refuted if |
|---|---|---|---|
| F3a | 20³ points, the same modes | the deviation at 2000 at least 5 times smaller | less than 2 times |
| F3b | 10³, `hubble_courant` 0.003 | within 0.3 % of −1.95 % | it falls below half: then it is the time step |
| F3c | 10³, A = 10⁻⁴ | about 10 times smaller, as it is quadratic at least in the root of A; the homogeneous part, 0.14 %, is left | unchanged |

*Results.* a_V/a_ref − 1 at a = 2000: F3a −0.063 % (31 times smaller: **as predicted**); F3b −1.81 % (**as predicted**); F3c −0.32 %, of which −0.14 % is the homogeneous part, so the rest is 10 times smaller (**as predicted**).
The miss is the error of the coarse grid, which grows as a² whatever the floor. The mark was set for a grid that cannot hold it, and stays missed; the automated test asks instead that the growth as a² goes on unchanged past a = 1000.
This error is one the new warning does not see: a long run needs a grid that is fine enough as well as a small step.
The program with the old floor and the new one agree on this universe to a = 900 in every bit of every output (0 values differ).

*Changed in F1's runs, before they had given a number:* Z4c and CCZ4 run with κ₁/α (`divide_by_lapse = true`). With the default κ₁ α the lapse of 10⁴ takes the damping to 23 times the limit of the integrator, which `roemer check` says.

## Results of the floor (23 December)

| | result | |
|---|---|---|
| F1 | largest error at any output to a = 10⁴: BSSN 2.84·10⁻⁴, Z4c 5.6·10⁻⁵, CCZ4 3.6·10⁻⁵ (the last two with κ₁/α); the floor never acts | pass |
| F2 | −3.52·10⁻⁴ at 1008, −1.385·10⁻³ at 2000: the ratio is a² to 0.05 % | pass |
| F3 | −1.95 % at a = 2000 | **missed**; the coarse grid, not the floor (above) |
| F4 | the golden cosmology run as recorded; the perturbed universe to a = 900 the same in every bit with the old floor and the new | pass |
| F5 | all 22 golden runs and the identities as recorded | pass |
| F6 | 0 values differ between the processor, one emulated card and blocks of 8 points on one and two, at a = 1500 with 43 of 4096 points below the floor (BSSN, Z4c, CCZ4). With the floor taken out of the fluid's kernel 4194 values differ, and the test fails | pass |
| F7 | stopped at step 721 (a > 1300) and resumed: 0 of 168 output values differ, the same attributes | pass |
| F8 | the count and its text name the floor in use (4.444·10⁻¹³ at a = 1500); a universe past a = 1000 is not reported; `roemer check` warns only of the time step | pass |

*Not tested:* a real card, NVIDIA or AMD (the emulator only; the kernels for both compile); two computers; a whole run in which χ falls below the new floor, as in a collapse in an expanding universe: the points below it are tested in single steps and in the count.
