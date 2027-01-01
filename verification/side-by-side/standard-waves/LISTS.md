# Test waves and noise: what the two programs carry out, and where they differ

1 January 2027. Steps 1 and 2 of decision D177, for the two open points of [PLAN.md](PLAN.md): (a) the strong gauge wave along the diagonal (section 11), (b) the noise on flat space (section 13). No run of either program was made for this page. A difference in a list is a hint, not a proven cause.

## 0. Two findings that come before the lists

**The Toolkit's noise runs had noise in the lapse only.** PLAN.md, section 4, says that the noise lies in the metric, the extrinsic curvature and the lapse. The logs of all four runs (`noise_1`, `noise_2`, `noise_short_1`, `noise_short_2`, lines 916–919) say otherwise. The names `ADMBase::g..` and `ADMBase::k..` in the input file are refused as invalid, noise is added "to alp", and the module then reports that it could not read its list of fields. The run goes on with that warning. So sections 11 and 13 compare two different starts. Roemer's "common start" (`NOISE_ADM`) puts noise into all three and is not the start that the Toolkit had.

**The diagonal wave was run in two formulations.** The Toolkit ran CCZ4 (`diagonal_*.par`), Roemer ran Z4c (`new-checks-0.16b/run.sh`, check 3). PLAN.md, section 4, says so. Roemer's own runs along the axis show that this choice alone changes the error at T = 100 by a factor of 8 to 9 (section 4 below). Roemer has never run the diagonal wave in CCZ4.

## What was read

- *Toolkit, ET_2026_05:* the input files and logs in `side-by-side-in/diag/out` (they print the schedule and the warnings); McLachlan (5750c75, 4 June 2026); `MoL/src/RK4.c`. The source of `Noise` is not on this computer: what is said of it comes from the logs. `Exact` was read in a copy that lay here for another purpose; whether it is the release's version has not been checked.
- *Roemer:* this branch. The programs are `solver/examples/new_checks_b.rs` (a) and `solver/examples/ten_checks_testbeds.rs` (b).

| Short name | File |
|---|---|
| `BSSN.m` | `mclachlan/m/McLachlan_BSSN.m`, the source of `ML_CCZ4` too |
| `rates`, `grid`, `algebraic` | `solver/src/spacetime/z4c_rates.rs`, `z4c_grid.rs`, `algebraic.rs` |
| `step` | `solver/src/mesh/step.rs` |
| `wave`, `noise` | `solver/examples/new_checks_b.rs`, `ten_checks_testbeds.rs` |

[FORMULAS.md](../fuka-hole/FORMULAS.md) (branch of the spinning hole) compares the BSSN runs. It applies here for the differences, the dissipation and Runge–Kutta. It does not apply for: the conformal factor (there φ, here W, since `ML_CCZ4` has no other choice), the slicing (there 1+log, here harmonic), the shift (there driven, here zero), the least lapse (there 10⁻⁴, here 0, the default), and everything about boxes (here one grid).

## 1. What the Toolkit carries out, in order

From the schedule printed in `noise_1.log` and `diagonal_2.log`. The two schedules differ only in the line that adds noise.

**At the start**

| # | Toolkit | Roemer | Can it change a number? | Tested by a run? |
|---|---|---|---|---|
| S1 | `Exact__initialize`, `Exact__gauge`: metric, curvature and lapse of the exact solution; the curvature by differences of the metric with a step of 10⁻⁶ | the formula itself, `wave` 26–56 | only at about 10⁻¹⁰ | metric only: 4.9·10⁻¹⁵ (`results/judged.txt`) |
| S2 | shift and the rates of lapse and shift set to zero | shift zero; the rates are not stored | no | – |
| S3 | `id_noise`: **noise in the lapse only** | noise in metric, curvature and lapse, `noise` 148–158 | **yes, (b)** | **no** |
| S4 | `InitialADMBase1Everywhere`: W, γ̃, K, Ã, Θ = 0, lapse, shift | the same with χ, `grid` 672–688 | rounding | – |
| S5 | `InitialADMBase2Interior`: Γ̂ from differences of γ̃ | the same quantity from differences of the inverse of γ̃, `grid` 689–722 | truncation error, once | no |
| S6 | `ExtrapolateGammas`, then the periodic edge | not needed: a periodic index | no, the edge is overwritten | – |
| S7 | `EnforceEverywhere`: trace of Ã removed | not done unless the option is on | rounding | (b): yes, PLAN.md section 13 |

**In each of the four stages**

| # | Toolkit | Roemer | Can it change a number? | Tested by a run? |
|---|---|---|---|---|
| T1 | `MoL_InitialCopy` (first stage), `MoL_InitRHS` | `Begin`, `step` 172 | no | – |
| T2 | `EvolutionBoundaryScalar`: rates zero on the edge points | no edge points | no: those points are images | – |
| T3 | `EvolutionInteriorSplitBy1`, `2`, `3`: the rates of CCZ4 | `Rates`: (a) Z4c, `rates` 293–419; (b) CCZ4, `rates` 423–600 | **yes, (a)** | along the axis, not along the diagonal |
| T4 | dissipation, inside T3 | inside the rates, `rates` 760–769 | the same formula | – |
| T5 | `MoL_Add`: Runge–Kutta of order 4 | `Combine`, `step` 22–24 | only together with T6 | – |
| T6 | `EnforceEverywhere`: **trace of Ã removed after every stage**; the line for det γ̃ divides by 1 and changes nothing; lapse at least 0 | nothing; with the option both conditions after every whole step, `algebraic` 97–101 | yes | (b): yes, no effect. (a): **no** |
| T7 | `PeriodicCarpet_ApplyBC`: three points at each face copied | index modulo the number of points, `grid` 752–756 | no | – |
| T8 | `ADMBaseInterior`, `ADMBaseBoundaryScalar`, `ADMBaseEverywhere`: metric, curvature, lapse for output | computed at output | no: not read back into the evolution | – |

**After the step:** `ML_ADMConstraints_evaluate`, `ConstraintsEverywhere`, `ConstraintsInterior` (output only), the masks and spherical surfaces (unused), the saved states (written, never read: each run went through in one go according to its log). None can change a number of the evolution. The groups after restriction and regridding have nothing to do with one level.

## 2. The reverse list: what Roemer does and the Toolkit does not

| # | Roemer | Toolkit | Can it change a number? | Tested? |
|---|---|---|---|---|
| R1 | (a) Z4c | CCZ4 | **yes** | not along the diagonal |
| R2 | divides the inverse of γ̃ by det γ̃, `z4c.rs` 78–89 | leaves det γ̃ out, `BSSN.m` 910 | yes, by as much as det γ̃ has left 1 | no |
| R3 | least χ of 10⁻⁶ in the rates, `z4c.rs` 176 | none | no: χ is near 1 | – |
| R4 | (b) one point across the line; derivatives across left out, `noise` 42 | five points, all derivatives | **yes, (b)** | no |
| R5 | (b) noise in the metric and the curvature | none there | **yes, (b)** | no |
| R6 | (b) a Runge–Kutta loop of its own, `noise` 92–113 | – | no: compared with the solver's rates at each output | yes |
| R7 | no advection terms when the shift is zero, `rates` 737 | advection multiplied by a zero shift | no | – |
| R8 | (a) one point across z | five points | no: nothing depends on z | – |

## 3. The formulas

| Part | Toolkit | Roemer | Verdict |
|---|---|---|---|
| Start, the wave | H = 1 + 0.1 sin 2π(x − y − √2 t); the input's amplitude −0.1 makes the sign | H = 1 + 0.1 sin 2π(x + y − √2 t), `wave` 26–33 | same, mirrored in y; every stencil has that symmetry |
| Start, the curvature | second-order difference in time, step 10⁻⁶ | exact | different, about 10⁻¹⁰ |
| Start, size of the noise | amplitude 10⁻¹⁰/ρ² in the input; how the module uses it is **not known**. The short runs fit ± half of it (section 4) | ± 10⁻¹⁰/ρ², `noise` 149 | **not known** |
| Box and spacing | period 1 along x and y, 50ρ points each, so 1/(50ρ) along the axes and √2 times that between points along the diagonal | the same, `wave` 66–68 | same |
| Points across | (a) 5 along z. (b) 5 along y and z: 25 times as many random numbers | 1 | (a) no effect. (b) **different** |
| Time step | 0.25 h (a), 0.5 h and 0.1 h (b) | the same | same |
| Conformal factor | W = (det γ)^(−1/6). `BSSN.m` 835, 991 | χ = W². `rates` 523 | **different** truncation error |
| Lapse | ∂ₜα = −α²(K − 2Θ). `BSSN.m` 1085; `harmonicN` 2, `harmonicF` 1 | −α²K̂, where K̂ = K − 2Θ. `rates` 256 | same |
| Shift | zero, its rate multiplied by 0. `BSSN.m` 1113 | zero, not evolved. `rates` 279 | same |
| Equations, (b) | CCZ4 with κ₃ = 1 (`GammaShift`). `BSSN.m` 931–1081 | CCZ4 with κ₃ = 1. `rates` 423–600. Compared term by term: Ricci tensor with Z, Θ, K, Ã, Γ̂ | same equations, but for W, det γ̃ and the next line |
| Trace of Ã in the equation of γ̃ | subtracted. `BSSN.m` 999 | not subtracted. `rates` 566 | different, zero while the trace is zero |
| Equations, (a) | CCZ4 | **Z4c**. `rates` 293–419 | **different** |
| – to first order in a small wave | | | the same, but for the next line |
| – damping of Z in the equation of Γ̂ | −κ₁α(Γ̂ − Γ̃(γ̃)). `BSSN.m` 1026 | −2κ₁α(Γ̃ − Γ̃(γ̃)). `rates` 408 | **different by 2**; each as its formulation is published |
| – beyond first order | keeps the products of Θ and Z with K, ∂α, ∂W | keeps fewer of them | **different** |
| Damping of Θ | −2κ₁αΘ, and +κ₁αΘ in the equation of K̂. `BSSN.m` 1036, 1058 | the same. `rates` 387, 390, 527, 531 | same |
| κ₁ | 1 (a), 0 (b) | the same, `wave` 70 | same |
| First and second differences | order 4, five points. `BSSN.m` 772–773 | the same. `rates` 112–122 | same |
| Mixed differences | product of two first ones. `BSSN.m` 774 | the same. `rates` 126–135 | same |
| Dissipation | ε/(64h) times the sixth difference along each axis, every field, every stage. `BSSN.m` 784 | the same. `rates` 760–769 | same; ε = 1 (a), 0 (b) |
| Runge–Kutta | the classical one; the last stage combines the stages **after** their trace was removed. `RK4.c` 86–165 | the classical one, from the rates | same, but for the trace |
| Error, (a) | root mean square of g_xx against the exact wave over the line y = z = 0. `tools/judge.py` | over the whole plane. `wave` 76–93 | same for a wave that depends on x − y or x + y only |
| Error, (b) | largest deviation of the six g_ij, over all points | the same over the line, `noise` 261 | same norm, 25 times as many points |
| Times | T = 100; T = 1, 10, 500, 1000 | the same | same |

## 4. Which untested differences can act, and how much

The programs for these numbers are short numpy scripts and one small C program, kept outside the repository. They were written by this reader and solve the equations to first order around flat space with the differences, the time step and the Runge–Kutta method of both programs.

### (a) The diagonal wave

| At T = 100, error of g_xx (root mean square) | ρ = 1 | ρ = 2 |
|---|---|---|
| Diagonal, Roemer, Z4c | 7.03·10⁻² | 7.03·10⁻³ |
| Diagonal, Toolkit, CCZ4 | 3.94·10⁻² | 2.12·10⁻³ |
| Along x, Roemer, Z4c | 8.39·10⁻³ | 6.23·10⁻⁴ |
| Along x, Roemer, CCZ4 (`benchmarks/results/ccz4/sigma1`) | 7.86·10⁻² | 5.16·10⁻³ |
| Along x, Toolkit, CCZ4, largest error divided by √2 | 8.65·10⁻² | 5.69·10⁻³ |
| Truncation error of a small wave, diagonal, Z4c and CCZ4 alike | 1.04·10⁻⁴ | 6.4·10⁻⁶ |
| The same along x, CCZ4 / Z4c | 6.0 / 6.3·10⁻⁵ | 3.6 / 3.8·10⁻⁶ |

1. **The formulation (R1, T3).** Along x, where both programs have run CCZ4, they agree within about 10 % at both spacings, if the error has the shape of a sine (the Toolkit's figure is a largest value). At T = 10, with the same norm in both, they agree within 5 % (PLAN.md, section 10). Within Roemer, Z4c and CCZ4 differ there by 9.4 and 8.3 times. This is the only difference on the lists with a measured effect of the size that is asked about. **Its sign does not carry over:** along x CCZ4 has the *larger* error, and on the diagonal the Toolkit's CCZ4 has the *smaller* one. So the run is needed.
2. **The truncation error cannot be it.** It is 700 to 1100 times smaller than Roemer's error on the diagonal. To first order the two formulations give the same error there (the different damping of Z changes it by less than 0.1 %). At A = 0.01 Roemer's error is only 4 times the first-order value. The large errors at A = 0.1 are therefore growth that depends on the amplitude, and its size cannot be had from a linear calculation.
3. **W against χ, det γ̃ in the inverse, the trace of Ã at each stage** (T6, R2). Together with everything else that differs between the two CCZ4 programs, they make at most about 10 % along x. Whether they do more on the diagonal, where γ̃_xy is not zero, has not been tested.
4. **The curvature at the start:** an error near 10⁻¹⁰ could grow to some 10⁻⁸ by T = 100 if it grew in step with time. Too small by five orders.

### (b) The noise

Largest error of the metric, median of 20 samples, by the first-order calculation with noise of ± 10⁻¹⁰/ρ²:

| | E(10), short, ρ = 1 | ρ = 2 | E(1000), long, ρ = 1 | ρ = 2 |
|---|---|---|---|---|
| One point across, noise in metric, curvature, lapse | 7.4·10⁻¹⁰ | 2.5·10⁻¹⁰ | 2.5·10⁻⁸ | 4.3·10⁻⁹ |
| *Roemer, measured, same start* | 7.5–8.6·10⁻¹⁰ | 2.0–2.4·10⁻¹⁰ | 2.1–3.6·10⁻⁸ | 4.3–5.9·10⁻⁹ |
| Five points across, the same noise | 6.5·10⁻¹⁰ | 1.8·10⁻¹⁰ | 5.6·10⁻⁹ | 9.8·10⁻¹⁰ |
| Five points across, noise in the lapse only | 5.7·10⁻¹⁰ | 1.6·10⁻¹⁰ | 8.0·10⁻¹¹ | 2.6·10⁻¹¹ |
| – with half the amplitude | 2.9·10⁻¹⁰ | 8.2·10⁻¹¹ | 4.0·10⁻¹¹ | 1.3·10⁻¹¹ |
| *Toolkit, measured* | 3.3·10⁻¹⁰ | 8.4·10⁻¹¹ | 1.8·10⁻¹⁰ | 3.2·10⁻¹⁰ |

1. **Noise in the extrinsic curvature (S3, R5): the largest effect, about 70 times at ρ = 1 and 40 at ρ = 2.** The mean of the random K_ij over the box is not zero and nothing brings it back. The metric then grows in step with time, g_ij ≈ −2 K̄_ij t. That gives Roemer's size and its ratio of 1.99. Without noise in K_ij there is no such growth: the calculation stays near its first size up to T = 1000.
2. **The number of random values (R4): about 4.5 times.** The mean of 25 times as many values is 5 times smaller. This difference was named in PLAN.md, section 13. Alone it leaves a factor of 30 at ρ = 1 unexplained.
3. **The amplitude: about 2,** if the Toolkit's module spreads the noise over ± half the number in the input. That is read off from the short runs, which fit a half and not a whole; it is not known from its source.
4. **Rounding.** With noise in the lapse only, what is left at T = 1000 is so small that rounding shows. The same calculation with the numbers 1 carried in the fields, half the amplitude and one sample gives 7.1·10⁻¹¹ at T = 500 and 1.16·10⁻¹⁰ at T = 1000 for ρ = 1, where the Toolkit has 9.2·10⁻¹¹ and 1.77·10⁻¹⁰; without rounding it is 4·10⁻¹¹. A second difference divides the rounding by h², so more of it is expected at ρ = 2. That fits the Toolkit's error being larger there (3.2·10⁻¹⁰), and its growth of 3.68, but ρ = 2 was not computed to the end. If it is so, the "outside the limit" of section 11 says nothing about the equations.
5. **The norm** is the same. Looking at 25 times as many points raises the largest value of random numbers a little, by far less than a factor of 2.
6. **The trace of Ã** has been tested in Roemer: no effect (PLAN.md, section 13).

**What this does to PLAN.md.** Roemer's own result of section 13 stands: with noise in metric, curvature and lapse its growth is within the limits at both spacings, without the option. What does not stand is every sentence that sets a noise number of the Toolkit beside it: the description in section 4, the words "mixed" and "only Roemer" of section 11, "placed as the Toolkit places it" in sections 12 and 13, and the "Not explained" of section 13. The Toolkit has not yet been run on this problem. This page did not change PLAN.md; the corrections were entered there on the same day, and section 14 there has the rules for the runs below.

## 5. What to do next, cheapest first

Criteria have to be written before each run. None has been made.

| | What | Question | Cost |
|---|---|---|---|
| 1 | Correct PLAN.md, and every public text that uses the Toolkit's noise numbers. In `tools/inputs.py` name the groups `ADMBase::metric`, `ADMBase::curv` and `ADMBase::lapse`, and let `run.sh` stop at a warning of the noise module | (b) | no run |
| 2 | Roemer, `new_checks_b diagonal ccz4 0.1 RHO 100 1`, ρ = 1 and 2. The program takes this today; nothing has to be written. Possible criterion: **the formulation** explains it if both errors lie within 25 % of 3.94·10⁻² and 2.12·10⁻³ (along x the two CCZ4 programs are within about 10 %); if they stay near Roemer's Z4c values, the difference lies between the programs | (a) | about 0.5 and 4 core hours, estimated from the runs of check 3: some minutes for ρ = 1, a quarter of an hour for ρ = 2 on 32 threads. **Done the same day:** the formulation, PLAN.md, section 14.1 |
| 3 | Toolkit, `noise_short` with the corrected names, ρ = 1 and 2. First look: at T = 0 all six g_ij must differ from flat space, and their largest value gives the amplitude | (b) | 4 and 13 minutes on two threads (from `run.sh`'s file times) |
| 4 | Toolkit, `noise` with the corrected names. The calculation above expects E(1000) = 5.6·10⁻⁹ (2.8 to 8.5) and 9.8·10⁻¹⁰ (4.4 to 16), or half of that for half the amplitude, with a ratio near 2 | (b) | 1.7 hours at ρ = 1, 7 hours at ρ = 2 on two threads |
| 5 | Roemer with 5 × 5 points across the line and the same noise (`NOISE_ADM`): the same problem as in 4. A few lines in the example program, not in the solver | (b) | minutes at ρ = 1, under two core hours at ρ = 2, estimated. **Corrected the same day, from timings:** about 1.1 and 4 core hours for each long sample |
| 6 | Only if 2 leaves a difference: Roemer's CCZ4 on the diagonal with `impose_algebraic_constraints` (a switch in the example program), then one step from the same state (D177, step 3) | (a) | as 2 |

A trap for 3 and 4: the noise is added point by point, and the schedule shows no exchange of the periodic edge before Γ̂ is computed from it. If the module does not fill the edge itself, Γ̂ next to the faces starts from other random numbers than γ̃ has there. With five points across, that is most of the points. It is a violation of the constraint for Γ̂ that Roemer's start does not have. **Added the same day:** settings alone should avoid it: the noise is written to files after the edge is filled, and the run starts from the files. PLAN.md, section 14, has the three inputs and the test of the start.

**A second run in the generalized harmonic formulation?** No: both open points are questions about the start and about two forms of Z4, and the Toolkit has no such code to set beside it.
