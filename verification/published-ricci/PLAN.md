# The published Ricci term of Z4c as an option (decision D80): design, marks and tests

Written on 23 December 2026 and committed before the code and before any run named here. A missed mark is reported as missed and stays here; no mark is
moved. Known beforehand, so not blind: the numbers G10 to G12 of `../paper_numbers.md`, and every result quoted below.

## 1. What is chosen

The conformal Ricci tensor has the terms

    R̃_ij = −½ γ̃^lm ∂_l∂_m γ̃_ij + γ̃_k(i ∂_j) Γ̃^k + Γ^k Γ̃_(ij)k + …

Γ̃^k with a derivative is the evolved variable in every scheme. In the third term, which has no derivative of Γ, there is a choice of Γ^k:

| | Γ^k in the third term | source |
|---|---|---|
| this solver's Z4c today | the evolved Γ̃^k | – |
| Z4c as published | γ̃^jk Γ̃^i_jk, computed from the metric | Bernuzzi & Hilditch 2010 (arXiv:0912.2920), Cao & Hilditch 2012 (1111.2177), Hilditch et al. 2013 (1212.2901); also the c = 0 schemes of Daverio et al. 2018 (1810.12346), whose Γ̂_c is the metric's for c = 0 |
| BSSN here | from the metric | Brügmann et al. 2008, Eq. 19 |
| CCZ4 and Z4cc here | the evolved Γ̃^k | Daverio et al. 2018, c = 1 |

For CCZ4 the evolved Γ̃^k is the published one. Alic et al. 2012 (1106.2254) print Γ̃^k from the metric in R̃_ij, and beside it stands ∇_iZ_j + ∇_jZ_i. Put together,
the terms Z^k Γ̃_(ij)k change Γ̃^k into Γ̂^k = Γ̃^k + 2γ̃^kl Z_l in the third term too; that is what "covariant" means there, and what Daverio et al. write out as Γ̂_c with
c = 1. So the option has no meaning for CCZ4 and Z4cc: with the metric's Γ^k they would be other schemes, without a name or a paper.

Both forms agree when the constraint Γ̃^k = γ̃^jk Γ̃^i_jk holds. The difference has no derivative of an evolved variable of the highest order, so it is not in the
principal part: well-posedness is the same.

## 2. The option

- Run file: `[evolution] ricci_gamma = "evolved"` (default) or `"from-metric"`. Library: `RicciGamma::{Evolved, FromMetric}`, `Z4cParams::with_ricci_gamma`.
  `roemer testbed --ricci-gamma`.
- Refused with a reason that names the key: with `formulation = "bssn"`, `"ccz4"` or `"z4cc"` (either value), and wherever `formulation` itself is refused
  (`cowling = true`, `gauge.kind = "gh"`, scalar Gauss–Bonnet).
- In the checkpoint's identity only when it is `"from-metric"`.
- Paths: processor; one card; blocks on several cards; two computers; vacuum, Maxwell and scalar fields, stars, boson stars, cosmology; RAM expansion. In the kernels it
  travels in the flag word they already receive (value 32: 8 is the damping, 16 is taken by the dissipation's weight on its branch).
- Not changed: the monitors (constraints, Ψ₄). They use the evolved Γ̃^k as today, in both forms, so that two runs are measured with the same ruler.
- Written from the equations above.

## 3. Marks for the code

| | what | mark |
|---|---|---|
| P1 | off: records | every golden digest and every identity record as recorded, and their tests pass; none is edited |
| P2 | on: one point | the right-hand side equals today's with the third term exchanged by hand, to 1e-13 of its largest value; with the metric's Γ stored as the evolved one, on and off give the same to the last bit |
| P3 | on: which fields | only ∂ₜÃ_ij and ∂ₜΘ change (*added with the code:* Θ only where det γ̃ = 1 is violated, since the exchanged term has the trace ΔΓ^k ½∂_k ln det γ̃) |
| P4 | on: processor and one emulated card | 0 values differ: vacuum (RK4 and low-storage, both outer boundaries), refined tree, Maxwell, star, cosmology |
| P5 | on: blocks on several emulated cards, and two processes over the network | 0 values differ: refined vacuum, refined star, periodic box; one run on two computers |
| P6 | on: gauge wave, A = 0.1, κ₁ = 1, dissipation 1 (G12) | errors of g_xx at T = 50 of 1.7606413e-2 (ρ = 1) and 1.1006097e-3 (ρ = 2), at T = 100 of 1.2350e-1 and 8.0894e-3: to 1e-4 of the value, or to the digits printed |
| P7 | the same with Γ̃^k not damped (G10) | at T = 50 1.0396688e-2 and 5.6000789e-4: to 1e-4 of the value |
| P8 | on: order | the tests of `solver/tests/convergence_formulations.rs` (gauge wave, shifted wave, Gowdy, single grid in three dimensions where they have it) with the option: the same marks as without it |
| P9 | on: stop and resume | a run stopped and resumed, and one resumed on the other device, ends in the same state and output to the last bit; a resume with the other form is refused and the reason names `ricci_gamma` |
| P10 | refusals | each combination of section 2 is refused, and the message names the key |

*P6 and P7:* the testbeds have no run file, and the error that `roemer testbed` writes for the gauge wave is a root mean square, not the largest error that G10 and G12 give. Both therefore use
`solver/examples/ten_checks_diagnosis.rs` with the solver's own option; P7 with `kgam=0`, since the solver has no switch that leaves Γ̃^k undamped while Θ is damped, and none is added for this.
*P6b:* `roemer testbed --ricci-gamma from-metric` on the same wave: its root mean square at T = 50 grows against the default's by a factor of 5 to 9 (the largest error: 7.4 at ρ = 1, 6.8 at ρ = 2).

## 4. The three tests

Each with the option off and on, by the same build, nothing else changed. *Off* is run again even where the number is known.

**When a number speaks for a form.** For a quantity with a reference (a paper, a catalogue, an exact solution) let e be the distance from it. The form with the smaller e is favoured by that quantity if the two e differ by a factor of 1.5 or more **and** the two values differ by more than the scatter given
below. For a constraint, e is its size and only the factor counts. Otherwise the quantity does not separate the forms. A mark of an existing check that is met by one form and missed by the other always
counts, and is reported with its margin. All quantities are reported, also those that favour neither. No total score decides: the choice of the default is the Author's.

### (a) A black-hole binary

*Trial on a processor* (`runs/pair_evolved.toml`, `runs/pair_from_metric.toml`): two punctures of mass parameter 0.483 at x = ±1.53125 with momentum ±0.2 along y. These data are chosen here, not taken from a paper: they merge soon. Finest spacing 1/16, to t = 60. Marks:

| | what | mark |
|---|---|---|
| A1 | both runs | reach t = 60, finite, and find the common horizon |
| A2 | H_rms outside, from the common horizon's first appearance to the end | reported as the ratio on/off; above 1.5 speaks against the published term, below 1/1.5 for it |
| A3 | horizon mass and spin at the end, first time of the common horizon | the differences are reported; no reference exists, so they favour neither form |

The trial decides only whether R1 is worth its hours: if the run with the option does not reach t = 60 where the other does, R1 is not run and that is the result.

*R1* (Brügmann et al. 2008; `runs/r1_evolved.toml`, `runs/r1_from_metric.toml`: `../orbiting-binary/runs/binary_r1.toml`, finest spacing 1/32, on the card). The marks are those of checks 2, 3 and 8 in
`../soft-checks/plan_marks.md`, unchanged, though they were made for the run at 1/48:

| | quantity | mark | known today at 1/32 | scatter (1/32 against 1/48 today) |
|---|---|---|---|---|
| R1 | M_H/M, mean over 220 ≤ t ≤ 250 | 0.95161 ± 0.0007 | 0.95058, outside | 0.0007 |
| R2 | spin | 0.68643 ± 1 % | 0.68744, inside | 0.00007 |
| R3 | mismatch of the (2,2) mode of Ψ₄ with the catalogue | ≤ 1e-3 | not recorded there | 1e-4 |
| R4 | time of the maximum of \|rΨ₄\| (2,2) at r = 30 | 201.06 ± 0.42 M | 200.7, inside | 0.4 M |
| R5 | J of the final hole | 0.634 ± 1 % | 0.63366, inside | 0.001 |
| R6 | radiated energy, extrapolated at orders 1 and 2 | 0.03506 ± 2 % | failed at 1/48 through the analysis | reported only |
| R7 | H_rms in the shell of the run file, mean over t ≥ 220, and at the end | none | 2.0e-4 at the end | factor 1.5 |
| R8 | common horizon from | none | 162.0 | 2 (the output's interval) |

What passes or fails at 1/32 does not change the verdict of the checks, which was given at 1/48.

*Added after the code, before any run of test (a) had ended:* the rule of this section is applied by `judge.py`. Tried on the recorded runs of 13 December, it gives the number missing in the table: the mismatch R3 at 1/32 is 3.5e-3, outside (at 1/48 8.5e-4, inside).

*Prediction.* The damping (κ₁ = 0.02) keeps Γ̃^k close to the metric's outside the holes, and the term is of lower order, so the physical quantities move by less than their scatter; H_rms changes by less than a factor of 1.5.
*It would speak against the published term* if the run ends early or H_rms grows by more than 1.5; *for it* if M_H comes inside its mark.

### (b) A star at rest

The failed check of 0.14 that is meant is check 5 of `../soft-checks` (Font et al. 2002, Fig. 3: a star in equilibrium coupled to the spacetime), which D77 puts first; not the magnetised star, which is another check. Same grids and marks as its second judgement
(`runs/star_h025_*.toml`, `runs/star_h0375_*.toml`: the files of `../soft-checks/runs` with the key; judged by `../soft-checks/tools/judge_second.py`, unchanged):

| | quantity | mark | today |
|---|---|---|---|
| 5a | largest \|ρ_c/ρ_c(0) − 1\| to t = 20, spacing 0.25 | ≤ 0.41 % | 0.13 %, inside |
| 5b | the same to 4.9 ms, spacing 0.375 | ≤ 3.0 % | 4.3 %, outside |
| 5c | \|mean deviation\| over 3.5 to 4.9 ms, spacing 0.375 | ≤ 0.77 % | 3.1 %, outside |

*Trial on a processor* (`runs/star_trial_*.toml`): half-width 12, spacing 0.5, to t = 1000; the same quantities, without a mark, because the grid is coarser.

*Prediction.* The drift comes from the outer boundary's lapse and the fluid scheme's entropy error (0.14's changelog), neither of which this term touches: 5b and 5c stay outside, and the numbers change by less than a fifth.
*For the published term*: 5b or 5c inside, or the drift smaller by 1.5. *Against it*: 5a outside, or the drift larger by 1.5.

### (c) Noise on flat space

The runs and marks of check 1 of `../ten-checks/plan_marks.md` (rows 1a to 1d) for Z4c at ρ = 1, 2, 4, by `solver/examples/ten_checks_testbeds.rs` and `../ten-checks/scripts/judge.py`, unchanged; with and without the algebraic constraints imposed (`IMPOSE=1`):
four sets of twelve runs (`noise_jobs.txt`). The deciding mark is 1d, harmonic slicing without damping: E(1000)/E(500) ≤ 3. Today 10.7, 11.5 and 10.6; with the constraints imposed about 2 or less.

*Prediction.* The noise is 1e-10, so everything is linear. The third term is a product of Γ^k with ∂γ̃: both vanish on flat space, so the term is of second order in the noise, about 1e-20. The two forms then agree to about 1e-9 of the error
(1e-6 where the error itself has grown to 1e-6), the marks fall the same way, and **this test cannot separate the forms**. If they differ by more than 1 %, the argument or the code is wrong and that is looked into before anything else.

## 5. Stopping rules

Each run once. A run that stops being finite ends there and is judged so. A run stopped from outside is repeated unchanged, and that is said. No setting is tried to make a mark pass. Diagnosis afterwards is allowed and is called that.
On the processor: the trials and the noise. On the card: R1 (two runs, about an hour each) and the star (two at 0.25, about ten minutes each; two at 0.375, about 1.3 hours each).

**Amendment, 24 December 2026, before any of the six runs:** the star and R1 runs are made on an RX 9070 XT instead of the RTX 4090, both forms of a pair on the same card, with the release candidate of 0.15 (a94cb007). Run files and marks are unchanged. A run that is interrupted is made again from its start.
