# Side by side: the scalar field of a hole, grown and settled

30 December 2026, before any run of the other code. The form is that of [the folder](../README.md).

## 1. Question
The Verification page has a failed row "The scalar field of a hole, grown and settled": a scalar field coupled to the Gauss–Bonnet curvature grows around a black hole, and its average over the horizon should settle at a known value. Criterion 9a of `verification/new-checks-0.16/PLAN.md` (commit ac928132) asks for 0.3 % at 100M. Roemer misses by 1.58 % for spin 0.5 and by 0.35 % without spin, at spacing 0.1M.
**Does another public code settle at the exact value?** No cause is named here.

## 2. The other code
**GRFolres** 5700231 (9 January 2025, BSD 3), its example `KerrBH4dST`, on GRChombo 37e6595 (16 April 2026, BSD 3) and Chombo 8684f2e (17 January 2023, its own BSD-like licence). Run as it is, with settings only. `build.sh` builds it with gcc, OpenMPI, HDF5 and PETSc. It worked at the first try on 30 December with gcc 11.4 and the GRChombo named above. It has not been tried with gcc 13, which Ubuntu 24.04 brings; the authors test with gcc 9 to 12, and `GCC=12` is provided for. If the newest GRChombo does not fit, the script takes the one of 9 January 2025 and records it.

**The three questions asked beforehand:**
- **Spin:** a setting, 0 and 0.5.
- **Boundary:** radiative (Sommerfeld), with the value far away as a setting.
- **Coupling:** ours is linear in the field; this example's is not, but a setting makes it so (section 3). Its examples with a linear coupling have no single spinning hole.

A second witness exists if one is wanted: Canuda's `canuda_edgb_dec` for the Einstein Toolkit. It has not been studied further.

## 3. The common problem
A hole of mass 1 with spin 0 or 0.5; a scalar field that is zero at the start and obeys □φ = −λ𝒢, with 𝒢 the Gauss–Bonnet curvature. The horizon average of φ/λ settles at 1.83333333/M² without spin and 1.76653519/M² with spin 0.5.

**The coupling by settings.** With both exponents at zero, the example's coupling is f′(Φ) = λ_GB Φ. We start Φ at 1 everywhere (`scalar_amplitude` 1, `scalar_width` 10⁸), hold it at 1 far away, and take λ_GB = 10⁻⁴. Then φ = Φ − 1 obeys □φ = −λ_GB (1 + φ)𝒢 and φ stays below 2·10⁻⁴. The departure from the linear coupling is therefore about 2 parts in 10⁴, a fifteenth of the 0.3 % asked for, and the effect on the hole is of order 10⁻⁸ in the metric.

**Grid:** outer faces at 102.4M as in Roemer, seven levels, finest spacing 0.05M and 0.0333M, mirror plane z = 0, step a quarter of the spacing, 4th order in space (matched).

## 4. Every difference that remains

| | GRFolres | Roemer | What it can do |
|---|---|---|---|
| start slice | Kerr in quasi-isotropic coordinates, a puncture | Kerr–Schild | **the way to the final value differs, the final value does not** |
| gauge | 1+log and Gamma driver; the slice moves for about 20M | that of the failed check | as above |
| inside of the hole | kept on the grid; the coupling is switched off where χ < 0.03 | cut out at 1.05M; coupling switched off between 1.3M and 1.7M | must not reach the horizon: checked by the least χ there (section 8) |
| horizon radius on the grid | about 0.5M at the start, 0.8M to 1M later | 1.87M (spin 0.5) | the horizon is smaller on the grid, so 0.05M there resembles 0.1M in Roemer |
| equations | modified CCZ4; the scalar acts back on the metric | that of the failed check | 10⁻⁸ |
| dissipation, damping | the example's: σ 2, κ₂ −0.1, η 0.5; κ₁ 0.625 where the example has 2 (section 11) | Roemer's | falls with the spacing |
| reading of the average | its horizon finder, our average (`tools/read_run.py`) | Roemer's finder | below 0.1 % of the area on a made-up exact horizon |

## 5. What has been seen already
The gate has run (section 10), and the first judged run broke down at 36M (section 11). Roemer's numbers at 100M: spin 0.5 −1.58 % at 0.1M and +0.21 % at 0.067M; spin 0 −0.35 % at 0.1M.

## 6. The gate
`run.sh … gate`, spin 0.5, spacing 0.05M, to t = 1.6M. At the start the field on the horizon differs from its value far away by at most 10⁻⁴ in φ/λ and the area is within 0.2 % of the exact 46.90 M²; at the end the field is positive and below 2. This tells a wrong sign, factor or unit from a difference between the codes. The gate also gives the speed.

## 7. The runs

| Run | Spin | Finest spacing | Cell-steps to 160M | Core-hours | Memory, a guess |
|---|---|---|---|---|---|
| gate | 0.5 | 0.05M | 3·10⁷ | 0.6, measured | 2.3 GB |
| `a05_coarse`, `a00_coarse` | 0.5, 0 | 0.05M | 3.4·10⁹ each | 65 each | 2.3 GB |
| `a05_fine`, `a00_fine` | 0.5, 0 | 0.0333M | 1.7·10¹⁰ each | 330 each | 8 GB |
| `a05_coarse_6th` | 0.5 | 0.05M, 6th order, the example's own | 3.4·10⁹ | 65, if the 6th order costs no more | 2.3 GB |

**The hours rest on the gate:** 173 s on 12 processes, so about 1.4·10⁴ cell-steps a second on each core. In all about 850 core-hours. On 12 cores a coarse run takes about 5.5 hours and a fine one 28, if the fine grid runs at the same speed. The memory has not been measured.
**Order:** gate, `a05_coarse`, `a00_coarse`, then the two fine ones, then the own setting.

## 8. What is compared, and what decides
`tools/judge.py runs FOLDER`, tested on made-up data. **The failed row's criterion 9a, unchanged:** the horizon average at 100M is within 0.3 % of the exact value.
**9b is not applied.** It compares the way to the final value (at 40, 60 and 80M) with a curve that belongs to Kerr–Schild time; this code's time is another one. The differences are printed, not judged.

Three conditions for a run to count, fixed here:
- **Settled:** the average changes by at most 0.15 % of the exact value from 100M to 160M.
- **Horizon kept:** from 20M on its area stays within 1 % of the exact one.
- **Switch-off away from the horizon:** from 20M on the least χ on the horizon is at least 0.099, where the coupling is within 0.1 % of its full value.

| Word | Rule |
|---|---|
| **ours** | all four runs meet 9a |
| **alike** | both spins miss at the coarse spacing with Roemer's sign and between half and twice its error at 0.1M |
| **not decided** | anything else, or a run does not count |

**Prediction:** none; no cause is named before the other code has run.
**Not concluded:** anything about the approach to the final value, or about strong coupling.

## 9. Stopping rules
Watchdog: `HOURS`, set to three times what the gate's speed gives (on 12 cores 17 for a coarse run and 84 for a fine one). If the gate gives more than 100 core-hours for one coarse run, the fine runs wait for the Author. The finder stops the run at its first failure, and the run then does not count. No setting is changed after `a05_coarse` has started. A stopped run goes on from its saved state, written every 20M.

## 10. The first gate, 30 December, and a mistake of ours in reading it
**The gate failed at first, because our reader took the wrong columns.** It gave an area of 0.176 M² where 46.90 is exact, and a field of −17/M² at the start where it should be zero. `read_run.py` expected the fields in the order of the setting `AH_extra_vars`, with φ second. GRFolres writes them in its own order, with φ last, so the reader took a component of the metric for φ. The settings, the other code and its horizon finder were not at fault: the finder's own area was 46.888 at the start, and its spin 0.500.

**Corrected before any judged run had begun;** no criterion and no setting was changed. The reader now finds the columns by the names in the file's first line. It also stops if its area differs from the finder's own by more than 1 %, which is a guard and not a criterion. The made-up files of the tests had the same wrong order as the reader; they now have the order of the real ones, and four tests cover the order, the area, unknown columns and outputs without a horizon.

**The same output, read again, passes the gate:**

| Time | Average of φ/λ on the horizon, 1/M² | Area, M² |
|---|---|---|
| 0 | 0 | 46.8882 |
| 0.8M | 0.0153 | 46.8896 |
| 1.6M | 0.0741 | 46.8898 |

The exact area is 46.8983.

## 11. The first judged run broke down; one setting is changed, 31 December, 00:55

**This departs from section 9,** which says that no setting is changed after `a05_coarse` has started. The change is written here before any new run, with its reason. No criterion changes.

### What was seen
`a05_coarse` (spin 0.5, 22 processes, 30 December, 22:49 to 23:34 UTC) stopped at t = 36M of 160M, because values had passed the program's limit. Its record is in `results/first/` and its settings are in `runs/a05_coarse_first.txt`.

- **Where it ended:** four processes report a cell, all four with level indices that exist only on the coarsest level (spacing 3.2M). They lie in the outermost or sixth cell from two side faces and 81.6M above the mirror plane: (−100.8, 84.8), (−84.8, −100.8), (84.8, −100.8) and (100.8, 84.8), in M from the hole. That is the outer region, about 155M from the hole. It is not inside the horizon, not at the edge of a refined box and not at the mirror plane. These are the first cells found above the limit; they do not show where the growth began.
- **When it began:** the norm of the Hamiltonian constraint over the whole grid lies at 4·10⁻⁵ and rises from 20M on. From 23M to 29M it grows by a steady factor of 1.90 to 1.94 in every step of the coarsest level (0.8M). The momentum constraint follows from 24M, the scalar's energy density from 28M.
- **The hole was not touched:** the horizon's area stays within 0.03 % of the exact value to the last output. The average of φ/λ there rises to 1.9125 at 21.6M and has fallen to 1.7995 at 36M. This is no result: the run does not reach 100M.

The saved state `chk_000025` is from t = 20M (25 steps of 0.8M), when the growth had just become visible. `tools/where.py` prints where Θ, K, Π and φ are largest in it on each level.

### What the plan says about it
By section 8 the word is **not decided**, since a run broke down. The plan has no word "the other code cannot run it at this spacing", and this run does not show that: it ended on the coarsest level, where our settings are far from the authors' example, and not at the hole.

### Our settings beside the authors' example
From `Examples/KerrBH4dST/params.txt` at 5700231. Settings not listed are the same, apart from file names and output.

| Setting | Example | Ours, first run | Why ours differs |
|---|---|---|---|
| `L_full`, `N_full`: coarsest spacing | 128M, 128: 1M | 204.8M, 64: **3.2M** | Roemer's outer faces; cost |
| time step on the coarsest level (`dt_multiplier` 0.25 in both) | 0.25M | **0.8M** | follows |
| finest spacing (`max_level` 6 in both) | 0.0156M | 0.05M | the plan's coarse spacing |
| `kappa1`, damping of the constraints, per M | 2 | 2 | taken over as it was |
| **`kappa1` times the coarsest time step** | **0.5** | **1.6** | **not noticed when the plan was written** |
| `max_spatial_derivative_order` | 6 | 4 | matched to Roemer |
| `kerr_spin` | 0.8 | 0.5 | the problem |
| `lambda_GB`, `quadratic_factor`, `G_Newton` | −10, 200, 1/(16π) | 10⁻⁴, 0, 1 | the problem (section 3) |
| scalar at the start | pulse of 10⁻⁵ at 20M | 1 everywhere | the problem (section 3) |
| value of φ far away | 0 | 1 | the same |
| `cutoff_GB` | 0.05 | 0.03 | keeps the switch-off from the horizon |
| `AH_num_points_u`, `AH_num_ranks` | 65, 65 | 64, 4 | processes |

The other examples of GRFolres (`BinaryBH4dST` and two more) have κ₁ = 1 and σ = 1 on a coarsest spacing of 4M: a product of 1.0. GRChombo's two-hole examples and its code paper (arXiv:2112.10567, eq. 27) have κ₁ = 0.1.

### The change, and its reason
**κ₁ = 0.625 instead of 2, in all runs of the plan.** Then κ₁ times the coarsest time step is 0.5 at the coarse spacing, as in the authors' example, and 0.33 at the fine one. Both spacings and both spins get the same value. κ₁ is a rate per time, so the example's number belongs to the example's time step; we had taken over the number without the step.

**Why this product matters:** Runge–Kutta 4 is stable only while a decay rate times the time step stays below 2.79. A rough estimate from the published equations adds the damping, κ₁(2 + κ₂)/(1 + b₀), to the dissipation of the shortest waves, σ/Δx for each direction. It gives 2.2 for the example, 3.7 for our first run, 2.9 for our fine run as planned, and 2.2 and 2.0 with the new value. This is arithmetic and has not been shown to be what happened. The new run tests it.

**What it can do to the result:** κ₁ acts only on violations of the constraints and vanishes from the exact equations. It was chosen from the products above, not from the values of φ, although φ to 36M was known.
**Not chosen:** the example's own coarsest step with κ₁ = 2, which costs about three times as much (`dt_multiplier` 0.078).

### The runs now
- The gate again (3 minutes), since a setting changed. Then `a05_coarse`, `a00_coarse`, the fine ones and `a05_coarse_6th`, from the start, in a new folder. The saved states of the first run are not continued.
- **New stopping rule:** `run.sh` stops a run as broken down once the norm of the Hamiltonian constraint exceeds 0.01. It never passed 2·10⁻⁴ in the first run before the growth began.
- **If `a05_coarse` breaks down again,** the word is *not decided*, no further setting is tried under this plan, and the Author decides.
- `a00_coarse` is not run with the old settings: its grid, time step and damping are the same, and the growth was seen on the coarsest level, far from the hole.

**Cost, from the first run's speed** (48.3M an hour on 22 processes): a coarse run 3.3 hours or 73 core-hours. A fine run about 12.5 hours or 270 core-hours, reckoned from its 108 blocks a level against 32. A coarse level has 32 blocks, so 16 processes are as fast as 22, and 32 would be about twice as fast.

## 12. Results with κ₁ = 0.625
**`a05_coarse`, 31 December 2026, 04:16:** the run reached 160M in 3.3 hours on 16 processes, with the norm of the constraint flat at 2.5·10⁻⁴. All three conditions for it to count are met: the average changes by 0.12 % from 100M to 160M (0.15 allowed), the area stays within 0.16 % (1 allowed), and the least χ on the horizon is 0.188 (0.099 asked for).
**At 100M the average is 1.7692, +0.15 % from the exact 1.7665: criterion 9a is met** (0.3 % allowed). Roemer misses it by −1.58 % at 0.1M. The word waits for the three other runs.
The fine run of this spin began on a second rented computer at 04:36, with 27 processes; its time limit is 17 hours.

**`a00_coarse`, 31 December 2026, 07:27: the run does not count.** The hole without spin reached 160M, and its average at 100M is +0.11 % from the exact value, inside the 0.3 % of criterion 9a. But the average falls by 0.24 % of the exact value from 100M to 160M, where section 8 allows 0.15 % for a run that has settled. The other two conditions are met: the area stays within 0.13 %, and the least χ on the horizon is 0.227.
**So the word of this comparison can only be *not decided*,** whatever the fine runs give (section 8: "or a run does not count"). The limit is not changed now that the result is known, and no cause is named.
The two fine runs go on: they show whether the late change shrinks with the spacing, and what the error at spin 0.5 is on a finer grid. A new judgement needs a new plan with criteria set before its runs.

**`a05_fine`, 31 December 2026, 15:41: the run counts.** It reached 160M in 11.1 hours. At 100M the average is +0.10 % from the exact value (coarse +0.15 %), so criterion 9a is met here too. From 100M to 160M it falls by 0.072 % (coarse 0.121 %; 0.15 allowed), the area stays within 0.08 %, and the least χ on the horizon is 0.188. Both the error and the late change are smaller on the finer grid. The word stays *not decided*. ([a05_fine.csv](results/a05_fine.csv))

**`a00_fine`, 31 December 2026, 19:18: the run counts, and the four runs are complete.** It reached 160M in 11.9 hours. At 100M the average is +0.08 % from the exact value (coarse +0.11 %), so criterion 9a is met. From 100M to 160M it falls by 0.125 % (coarse 0.238 %; 0.15 allowed), the area stays within 0.06 %, and the least χ on the horizon is 0.227. ([a00_fine.csv](results/a00_fine.csv))
**The judge's word over all four runs: *not decided*, because `a00_coarse` has not settled at 100M.** For information, beside that word: the other code is within 0.15 % of the exact value at 100M in all four runs, where Roemer at 0.1M is off by −0.35 % without spin and −1.58 % at spin 0.5; and for both spins the late change is smaller on the finer grid. No cause is named. The next step is a new plan with criteria set before its runs. That plan is [PLAN_SPIN06.md](PLAN_SPIN06.md), of 1 January 2027.
