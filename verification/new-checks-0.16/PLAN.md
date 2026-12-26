# New checks for 0.16: plan and criteria, written before the runs

Written 24 December 2026 (decision D97). The first ten checks of part B of `plan_verification_coverage.md`. Criteria are committed before a run is made or a record is opened, and are not moved afterwards; a missed one is reported as missed.

This is the first group: checks 1, 2, 8 and 9. Checks 3, 4, 7 and 10, then 5 and 6, follow in later commits. The numbers are those of part B.

## In short, for the Author

| | Question | Compared with | Our number seen before? | Expected | Time |
|---|---|---|---|---|---|
| 1 | Does the hole ring at the right frequency after a head-on collision? | Published result | No. The record exists; nobody has read its ringing | Pass | 5 min |
| 2 | Are neutron stars of four more matter laws right? | Published result | No | Pass | 5 min |
| 8 | Does the full harmonic system carry a wave for 1000 crossings better than a published code? | Published result | No. Only 2 crossings are known | Uncertain, slightly more likely to pass | 2 h, processor |
| 9 | Does the scalar field around a spinning hole settle to the exact value? | Exact solution | Not at these spins. At spin 0.7 we know that we are 0.8 to 0.9 % low | **Probably a failure** | 1.6 h, graphics card |

1. All four are kept. In check 9 the spin was changed from 0.7 to 0.5 and 0, because our value at 0.7 is known.
2. Check 9 has a tolerance of 0.3 %, although we know of a deficit of 0.9 % in a sister run. That is what the exact answer asks for.
3. No question to answer.

## How it is run

`run.sh CHECK FOLDER` makes the runs of one check and calls `judge.py`. It refuses if the plan, the judge, the run files or the solver differ from the last commit. `solver/examples/new_checks.rs` prints the numbers and judges nothing.
`test_judge.py` tests the judge on invented data. A run that cannot be judged (too short, a file missing) gives no verdict, neither passed nor failed.

What was run while this was written: the program of check 2 for the two laws whose values are known (SLy, AP4); the program of check 8 for two crossing times at A = 0.1, ρ = 1, to see that it works (largest error 2.2·10⁻⁶ and 7.2·10⁻⁶ after 1 and 2 crossings); `roemer check` on the run files of check 9. The four laws of check 2, the record of check 1 and any run of check 9 were not touched.

---

## 1. The ringing after a head-on collision

**Question.** Is the wave itself right: its frequency and its damping, once the two holes have become one?

**Source.** Berti, Cardoso & Starinets 2009, [arXiv:0905.2975](https://arxiv.org/abs/0905.2975), the text just before the equation for frequency and damping time in solar masses (label `QNMscale`): "the fundamental gravitational mode with l = 2, with Mω = 0.3737 − 0.0890i", for a hole without spin. Without spin it does not depend on m.
Checked by a second hand: Leaver's continued fraction (`reference/ringing.py`) gives 0.373672 − 0.088962i, and 0.346711 − 0.273915i for the first overtone.

**Run.** None. The record is `benchmarks/results/black_holes/head_on_waves_far.h5` of 13 December 2026 (run file `benchmarks/runs/black_holes/head_on_waves_far.toml`): two holes of puncture mass 0.5 at rest, 2M apart, waves on spheres at r = 10, 15, 20, 25 and 30M every 0.25M, to t = 100M.
The outer boundary at 72M cannot disturb r = 30M before t = 114M.

**Seen before?** Searched: all branches, the notes, the website. The notes on this run (`benchmarks/results/black_holes/head_on_waves.md`) give radiated energies only. No frequency or damping of it was found. The verified ringing of an orbiting binary is of another hole (spinning) and another mode, (2,2).
The run itself is eleven days old, so the check says something about the code of that day; the wave extraction has to be named with it.

**Method.** The real part of the (2,0) wave at each radius. Its peak is looked for at t ≥ r. One damped wave (frequency, damping and two amplitudes free) is fitted by least squares from 20M to 50M after the peak. The search covers Mω = 0.2 to 0.6 and does not start from the expected value.

**Criteria**, at each of r = 20, 25 and 30M:

| | Tolerance | Reason |
|---|---|---|
| frequency 0.3737/M | 2 % | the overtone, see below |
| damping 0.0890/M | 7 % | the overtone and the noise |

The fit has one wave, the hole has more. On invented data (the fundamental, the first overtone up to five times as strong at the peak, any phase, noise up to 0.3 % of the fundamental at the peak; `reference/ringing_fit_errors.py`) the same fit errs by at most 2.1 % in frequency and 6.4 % in damping. A window from 10M would err by up to 12 % and 41 %; hence 20M.
The mass of the final hole is taken as 1; the energy radiated is below 0.1 %. r = 10 and 15M are reported and not judged: they are close to the hole.

**Prediction.** Pass; frequency within 1 %, damping within 4 %.

**A miss would mean** an error in the wave extraction or in the evolution of the last phase, or a noise floor above that. Frequency right and damping wrong points at noise or reflections; both wrong at the same factor points at the mass or the time.

**Files.** Judge: `judge.py 1`. Time: 5 minutes, processor.

## 2. Four more matter laws

**Question.** Does the solver find the right greatest mass and the right radius for soft and stiff matter?

**Source.** Read, Lackey, Owen & Friedman 2009, [arXiv:0812.2163](https://arxiv.org/abs/0812.2163), Table III (label `tab:constraints`). The table gives each quantity for the original law and the difference of the fit in per cent, (O_fit/O_tab − 1)·100. We use the fit, so the value to meet is O_tab (1 + %/100):

| Law | Greatest mass (M☉) | Radius at 1.4 M☉ (km) |
|---|---|---|
| MPA1 | 2.461, −0.16 % → 2.4571 | 12.473, −0.26 % → 12.4406 |
| H4 | 2.032, −0.85 % → 2.0147 | 13.774, +1.34 % → 13.9586 |
| ENG | 2.240, −0.05 % → 2.2389 | 12.059, −0.69 % → 11.9758 |
| MS1 | 2.767, −0.54 % → 2.7521 | 14.918, +0.06 % → 14.9270 |

**Seen before?** No. The four laws are built in, and their parameters agree with the table. No mass or radius of a star made of them was found in the repository. The test `sly_mass_and_radius_match_read_et_al` covers SLy and AP4 only. Different from that row: H4 and MS1 are stiff, with a radius 2 to 3 km larger, and use other parts of the law.

**Method.** `new_checks laws`: the sequence of stars from low central density upwards, golden sections for the greatest mass, bisection for 1.4 M☉.

**Criterion.** Each of the eight numbers within **0.2 %**. Reason: the paper prints its parameters and results rounded. Half a unit in the last digit of the four parameters moves the greatest mass by up to 0.05 % and the radius by up to 0.03 % (worked out on SLy with a separate small program, `reference/rounding_sly.py`, not on the four laws); the rounding of the printed results adds up to 0.03 %.
That is 0.08 % for SLy. Laws with a softer core, such as MS1 above its last dividing density, may be more sensitive, so 0.2 % is allowed. It is also the limit of the existing test. For the known laws the program gives −0.05 % on both numbers of SLy.

**Prediction.** Pass, all eight within 0.1 %.

**A miss would mean**, for one law only, a wrong parameter or an unusual sensitivity to rounding; for the radii only, the crust; for all, the star solver at other stiffness.

**Files.** Judge: `judge.py 2`. Time: 5 minutes on one core.

## 8. A gauge wave over 1000 crossing times, generalized harmonic system

**Question.** The full equations carry a wave in flat space, written in moving coordinates, a thousand times round a periodic box. Does the wave stay in step, and does nothing grow?

**Source.** Babiuc et al. 2008, [arXiv:0709.3559](https://arxiv.org/abs/0709.3559), Fig. 7 (label `fig:Abigel.gw1D.gxx_e`): the largest error of g_xx of a harmonic code (Abigel_harm, second order in space, flux-conservative) at A = 0.01 and 0.1, ρ = 1, 2 and 4 (spacing 1/(50ρ)), to T = 1000. The figure shows the error times ρ².
The curves were read from the vector files of the paper's source (`reference/babiuc_fig7.py`, `.csv`), one point every 10 crossings. At T = 1000:

| | ρ = 1 | ρ = 2 | ρ = 4 |
|---|---|---|---|
| A = 0.01 | 0.0144 | 0.0110 | 0.00293 |
| A = 0.1 | 0.143 | 0.112 | 0.0325 |

A check on the reading: a wave completely out of step errs by 2A. The paper's curves at ρ = 1 reach 1.98 A and 2.00 A.

**Seen before?** No. The solver's own test runs 2 crossing times. Different from that row ("converges"): the paper says that harmonic codes that are not written in conservative form excite a mode that grows as e^{λt}. Ours is not in conservative form. Two crossings cannot show that.

**Run.** `new_checks gauge A ρ 1000 10`: fourth order, time step a quarter of the spacing as in the paper, dissipation 0.1 and constraint damping γ₀ = 1, which are the values our guide recommends. Same six cases as the paper.

**Criteria.**

| | Criterion | Reason |
|---|---|---|
| 8a | all six runs reach T = 1000 with finite values | the paper's do |
| 8b | the largest error is at most the paper's, for every case and every output from T = 100 on | higher order must pay off at the same spacing |
| 8c | order between two spacings at T = 1000: 3.5 to 4.5 | a scheme of fourth order, half an order for the beginning of convergence |

8c is judged for ρ = 2 to 4 always, and for ρ = 1 to 2 unless the wave at ρ = 1 is out of step (error above 0.3 A), when no order can be read from it. Out of step at ρ = 2 is a miss.

**Prediction.** From the scheme alone, the wave falls behind by about ωT(kh)⁴/180 = 0.009 radians at ρ = 1 after 1000 crossings, an error of about 0.01 A; the second-order code is about 4 radians behind. That would pass easily. The growing mode is the unknown: if it is there, A = 0.1 at ρ = 1 is the first to fail. Slightly more likely to pass than not.

**A miss would mean**: 8a or 8b with a smooth, growing offset: the mode of the paper, and with it a known limit of our form of the equations, to be described in the guide. 8c alone: the dissipation or the time step dominates.

**Files.** Judge: `judge.py 8`. Time: about 2 h on six cores at once (ρ = 1 about 7 minutes, ρ = 4 about 1.7 h), without the graphics card.

## 9. The scalar field of a hole at weak coupling, scalar–Gauss–Bonnet gravity

**Question.** A hole starts without a scalar field. The field grows and settles. Does its average over the horizon reach the exact value?

**Source.** An exact solution. At weak coupling □φ = −λ𝒢 on the fixed geometry of the hole, with 𝒢 the Gauss–Bonnet scalar of Kerr. The static field that is regular on the horizon has the average

⟨φ⟩ = ∫ dr/Δ ∫ dr′ ½∫ Σ𝒢 d cos θ, in units of λ/M².

It is in our guide (`docs/guide/src/scalar-gauss-bonnet.md`). Worked out again by a separate program (`reference/horizon_average.py`), which agrees with the guide: 1.833333 = 11/6 without spin, **1.766535 at spin 0.5**, 1.626931 at spin 0.7. The set-up of the run is that of East & Ripley 2021, [arXiv:2011.03547](https://arxiv.org/abs/2011.03547), Fig. 2, with a smaller coupling.

**Seen before?** At spin 0.7, yes: 0.0016132 and 0.0016134 at 60M (spacings 0.1M and 0.067M) against 0.0016270, that is −0.9 and −0.8 %, cause unknown. So spin 0.7 is not used, which changes part B. **Spin 0.5 and spin 0 at weak coupling were not found anywhere.** This is still not a blank page: the same deficit may well be there.
Different from the existing "exact" row: that one tests the source term and the equations at one instant, this one a whole run.

**Runs**, λ = 0.001M², to 100M, in `runs/`:

| Run file | Spin | Finest spacing |
|---|---|---|
| `sgb_weak_a05_h010.toml` | 0.5M | 0.1M |
| `sgb_weak_a05_h0067.toml` | 0.5M | 0.067M |
| `sgb_weak_a00_h010.toml` | 0 | 0.1M |

They are the run file of Fig. 2 (`benchmarks/runs/sgb/er2021_fig2_a0_h010.toml`) with another coupling, spin and spacing. At spin 0.5 the horizon lies at 1.866M; the excised sphere has radius 1.05M and the coupling is switched off between 1.3 and 1.7M, both inside.

**How far has the field settled?** Worked out in one dimension without spin (`reference/settling_1d.py`, two spacings that agree to 0.001 %), as deviation from the final value: +1.37 % at 40M, −0.02 % at 60M, +0.10 % at 80M, +0.05 % at 100M. So slow settling does not explain the deficit at 60M. Nothing from the outer boundary at 102M reaches the horizon before 100M.

**Criteria.**

| | Criterion | Reason |
|---|---|---|
| 9a | all three runs: average at 100M within **0.3 %** of the exact value | 0.05 % still to settle (with spin somewhat more is possible), corrections of order λ² about 10⁻⁶; the rest is for the scheme, whose two spacings differed by 0.01 % at spin 0.7 |
| 9b | spin 0: at 40, 60 and 80M within 0.3 % (of the final value) of the one-dimensional curve | the same; tests the growth, not only the end |

**Prediction.** A miss of 0.5 to 1 % at all three is more likely than a pass. If only the spinning hole misses, spin is involved; if the hole without spin misses as well, something simpler is wrong.

**A miss would mean** an error that does not shrink with the spacing: the source near the switch-off zone, the average over the horizon, or a boundary between boxes. The curve of 9b tells whether the deficit is there from the beginning (a factor in the source or the average) or grows.

**Files.** Judge: `judge.py 9`. Time: about 13 minutes for each run at 0.1M and 70 minutes at 0.067M on the RTX 4090, 1.6 h together (measured on the runs of Fig. 2).
