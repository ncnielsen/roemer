# The eight soft checks: marks fixed before a new judgement (D53, D55)

Written 23 December 2026, before any of the judgements below was computed. "Soft" checks count as passed on the website
although no pass mark was fixed before they were judged. This file fixes, for each: the published number and where it
stands, the mark, what is measured and how, and what counts as failure. It is committed before the judging scripts are run.

**These marks are not blind.** Every result of ours that existed on 22 December 2026 is published in this repository and
was known when the marks were written; each check says which value was known. What protects the marks is that each follows
from the papers by a rule stated here, not from our number. Where a mark is new and nobody has computed our
value yet, the check says so. Several of the marks are expected to fail; that is said too.

## Which checks

The website (read 23 December 2026, 0.13.0) gives the verdict "Tested, no mark" or "Plausibility check" to seven rows:

| | Row | Page | Verdict there |
|---|---|---|---|
| 1 | Head-on collision | Black holes | plausibility |
| 2, 3 | An orbiting binary (R1): against the catalogue SXS:BBH:1132, and against Brügmann et al. 2008 | Black holes | tested, no mark |
| 4 | Shock tube | Neutron stars | tested, no mark |
| 5 | A star in equilibrium | Neutron stars | tested, no mark |
| 6 | An unstable star: collapse or migration | Neutron stars | plausibility |
| 7 | A binary neutron-star merger | Neutron stars | tested, no mark |
| 8 | Waveforms at infinity | Waves | plausibility |

Eight is reached by counting the R1 binary twice, as `plan_verification_100.md` names it ("against SXS and Brügmann et al.
2008"); the plan does not list the eight, so this reading is ours. Not in the list, but not judged by a committed mark
either: the eight gauge-wave and Gowdy rows ("not committed before the runs"), the constraint-damping rates and
the boson and Proca stars ("no tolerance written down"). The website calls those passed and says so in the row.

## Rules used for the marks

- **Rule A (a run at finite spacing).** Where a paper shows its result at several spacings, our run is asked to be as
  close to the paper's converged value as the paper's own run would be at our spacing: the paper's error is
  interpolated between its two neighbouring runs as a power law. The paper's final error bar (of an
  extrapolation) is smaller; whether we are inside it is reported beside the verdict.
- **Rule B (two published runs).** Where two papers show the same quantity without an error, the value is their mean and the
  tolerance twice their largest difference (one difference is one sample of the scatter).
- **Rule C.** Otherwise the uncertainty that the paper states.
- The finest resolution we have decides; coarser ones are reported. A check with several marks passes only if all of
  them do. Figures are read from the vector files of the papers' arXiv sources with `tools/read_paper_figures.py`
  (output: `paper_numbers.json`); the reading error
  is below 0.02 M in 3a, 0.005 ms and 0.002 (of the initial density) in 5 and 6, and 0.02 ms in 7a (a rendered figure). 1 M☉ = 4.92549·10⁻³ ms.

## 1. Head-on collision of two black holes

*The published number.* The value on the website, 5.56·10⁻⁴ M, is **not from Anninos et al. 1995**, to which the website
attributes it: it is Sperhake, Cardoso, Ott, Schnetter & Witek 2011 (arXiv:1105.5391), Table I, q = 1, d/M = 17.51 (our
`benchmarks/results/black_holes/head_on_waves.md` cites it correctly). Anninos et al. (arXiv:gr-qc/9408041), Table II, give
ranges for Misner data (1.0·10⁻⁵ to 1.4·10⁻³ of the ADM mass for μ = 1.2 to 3.25), not this number.

*Replacement.* Our run starts at a separation of 2 M, the published ones at 10–17 M: no mark can be put on that
comparison. It is replaced by the published configuration itself: Brill–Lindquist data at rest, bare masses 0.5 and 0.5 (M = 1),
d = 12.74 M: **E_rad = 5.39·10⁻⁴ M** (Table I, second row). (The first row, d/M = 10.24 with L/M = 12.48, is not consistent with
itself: Brill–Lindquist data at d = 10.24 M have L = 14.0 M, while the rows 12.74 and 17.51 give the table's 16.76 and 21.8;
so it is not used. The same check shows that M is the sum of the bare masses.)

*The paper's uncertainty* (Sec. III): the extrapolation in radius 1–4 % for the energy, growing as q decreases, so 1 % at q = 1;
the discretisation "in the range of 2 %" (measured at q = 1/4, the same spacing around the smaller hole).

*Mark:* |E_rad / 5.39·10⁻⁴ − 1| **≤ 3 %**. *Measured:* Ψ₄ modes l = 2 and 4, m = 0 (odd l vanish), from
`runs/head_on_d1274_n97.toml`, times the areal radius R = r(1 + M/2r)², against u = t − r*(R) with the tortoise radius for M; at every u the
straight line in 1/R through the five radii gives the value at infinity (the paper's fit); the record from u = 20 M to its end, both ends tapered over 10 M (the paper
discards the spurious start too), one time integral by fixed-frequency integration with ω₀ = 0.1/M, E = Σ_l ∫|∫ψ_l0 dt|² dt /16π.
*Failure:* the energy outside the mark; no common horizon. *Undecided:* the finer run not finished, or its energy differing from the coarser run's
(`head_on_d1274_n77.toml`) by more than 3 %.

*Known when written:* 5.6–5.9·10⁻⁴ from a separation of 2 M. The value at 12.74 M has not been computed by anyone here: **this mark is blind**.

## 2. The R1 binary against the catalogue (SXS:BBH:1132 v3.0)

The catalogue's own error is far below ours, and the two binaries are not the same (Bowen–York data with 1.8 orbits against 53 quasi-circular
orbits), so the marks come from what published codes achieve on the same binary.

| | Reference | Mark | From |
|---|---|---|---|
| 2a mass of the final hole M_H/M | 0.95161 (catalogue metadata) | ± 0.0007 | Brügmann et al. 2008, Sec. VI.B: the radiated energy 3.52 % carries an error of "about 2 %", i.e. 0.0007 M |
| 2b spin χ | 0.68643 (catalogue metadata) | ± 1 % | the same section: the final angular momentum "estimated by several methods with an error of roughly 1 %" |
| 2c mismatch of the (2,2) mode | the catalogue's Ψ₄ | ≤ 10⁻³ | Hannam et al. 2009 (arXiv:0901.2437), abstract and Sec. IV: five codes on this binary, "below 10⁻³ in all cases" |

*Measured:* 2a, 2b: means of `M_H` and `chi` of the common horizon over 220 ≤ t ≤ 250 in `binary_r1f.h5`, M = 1.010; 2c: `benchmarks/tools/compare_catalogue.py` on
`binary_r1f_waves.csv`, Ψ₄, [−150, +30] M about the peak, against Lev4, extrapolated N = 2. *Caveat of 2c:* the paper weights the strain
with detectors' noise curves, we compare Ψ₄ with flat noise.
*Known when written:* 0.95128, 0.6875, 8.5·10⁻⁴: all three inside. The mark 10⁻³ is close to our value; it is the paper's round number, not chosen.

## 3. The R1 binary against Brügmann et al. 2008 (arXiv:gr-qc/0610128)

| | Published | Mark | Rule |
|---|---|---|---|
| 3a time of the maximum of \|rΨ₄\| (2,2) at r = 30 | 201.06 M, fourth-order limit, Fig. 7 bottom (the text's 203.9 ± 0.2 M is the same number in units of the ADM mass, see `orbiting-binary/results/README.md`) | ± 0.42 M | A: the paper's runs at M/44.8 and M/57.6 miss their limit by 0.53 and 0.19 M; at our 1/48: 0.40, plus 0.02 for reading |
| 3b angular momentum of the final hole J | 0.634 (Sec. VI.B) | ± 1 % | C: "an error of roughly 1 %" |

*Measured:* 3a: the parabola through the largest sample and two on either side, `binary_r1f.h5`, in units of M = 1.010; 3b: mean of `J_akv` over 220 ≤ t ≤ 250.
The radiated energy and angular momentum, which the same paper gives, are check 8. *Known when written:* 200.7 M and 0.63466: inside, 3a **narrowly**. By the paper's
error bar for its extrapolated value (± 0.2 M) 3a would fail; the report must say this.

## 4. The shock tube (Martí & Müller, Problem 1)

Martí & Müller, "Numerical hydrodynamics in special relativity" (arXiv:astro-ph/9906333), Table 1 (exact p\* = 1.445, v\* = 0.7137, ρ_R\* = 5.062), Sec. 6.2.1 and Table 7
(what methods give at 400 zones). Their rounded right-hand pressure is "0.00"; for the usual p_R = 10⁻⁶ our exact solver gives 1.447686, 0.7139903, 5.0706.
What the website quotes (0.719) is the *peak* of the velocity, an overshoot, and no shell velocity.

| | Mark at 400 zones, t = 0.4 | From |
|---|---|---|
| 4a velocity and pressure of the constant state between rarefaction and shock | within 0.1 % of the exact solution | Sec. 6.2.1: with 400 zones a modern scheme computes the shell's state with "errors less than 0.1 %" |
| 4b largest density of the shell | within 5 % of 5.0706 | Table 7: linear-reconstruction schemes "correct ρ_shell with 400 zones"; the smallest error it lists as one is 5 % |
| 4c width of the contact discontinuity | ≤ 14 zones | Table 7: 12–14 zones for the linear reconstructions (MFF-l, Roe type-l) |

*Measured:* the repository's test set-up (`hydro::fluid::Fluid1d`: 400 zones, MC limiter, HLLE, Δt = 0.25 Δx): 4a: medians over the middle half of the exact constant state (from the
rarefaction's tail to the shock); 4c: zones whose density lies between 10 % and 90 % of the exact jump at the contact. The peak velocity is reported.
*Known when written:* only the peak velocity. **4a, 4b and 4c are blind.**

## 5. The star in equilibrium (K = 100, Γ = 2, ρ_c = 1.28·10⁻³)

Font et al. 2002 (arXiv:gr-qc/0110047), Fig. 3: the same star, coupled to the spacetime, on 32³, 64³, 96³ octant points to 1.7 stellar radii, i.e. spacings 0.432, 0.216, 0.144
(isotropic radius 8.13); no error bar, so rule A with the exact solution (a star at rest) as limit.

| | Published error at the spacings 0.432 / 0.216 | Mark at our spacing |
|---|---|---|
| 5a largest \|ρ_c/ρ_c(0) − 1\| to 0.0985 ms (t = 20), spacing 0.25 | 1.17 % / 0.31 % | ≤ 0.41 % |
| 5b the same to 4.9 ms, spacing 0.375 | 3.79 % / 1.19 % | ≤ 3.0 % |
| 5c \|mean of ρ_c/ρ_c(0) − 1\| over 3.5–4.9 ms (the secular drift), spacing 0.375 | 1.13 % / 0.02 % | ≤ 0.77 % (linear in h²) |

*Measured:* 5a on the test `tov_star_stays_in_equilibrium_with_z4c` at spacing 0.25 (`benchmarks/results/fluid/tov_z4c_h0.25.log`); 5b, 5c on `tov-osc-z4c-h0.375.txt`.
*Differences:* our boundary lies at 1.48 stellar radii, theirs at 1.7; their finite-volume scheme (Roe, MC) and gauge differ in detail. *Known when written:* 5a: 1.8 %, so
**5a is expected to fail**; the end value of the series of 5b/5c is 1.029; the largest deviation and the mean have not been computed.
With the spacetime fixed Font et al. (Fig. 6) have oscillations below 1 part in 200 at spacing 0.144; we have 0.22 % at 0.5 but only to t = 20: reported, not judged.

## 6. The unstable star (ρ_c = 7.993·10⁻³)

Font et al. 2002, Figs. 9 and 12, and Thierfelder, Bernuzzi & Brügmann 2011 (arXiv:1104.4751), Sec. V.B, Figs. 5, 7, 8: the same star with an ideal gas. Baiotti et al. 2005 collapse *other* stars (their Table I: the D
sequence, rotating), so they cannot be used for a number.

*Migration* (rule B; the start depends on the truncation error, so times are measured from the first maximum):

| | Font | Thierfelder | Mark |
|---|---|---|---|
| 6a intervals between the first four maxima of ρ_c (ms) | 0.841, 0.765, 0.757 | 0.838, 0.757, 0.739 | mean of the two ± 0.035 |
| 6b height of the first four maxima, ρ_c/ρ_c(0) | 0.417, 0.309, 0.250, 0.225 | 0.425, 0.316, 0.262, 0.240 | mean of the two ± 0.030 |

*Collapse* (after an inward push; the time of collapse depends on the push, which differs between the papers, so it is not judged):

| | Published | Mark |
|---|---|---|
| 6c irreducible mass of the horizon once less than 1 % of the rest mass is outside it, over the star's 1.4476 | Thierfelder 1.000–1.001 (Fig. 8, spacing 0.025); Font 1.012–1.017 where the curve levels off (0.235–0.25 ms, Fig. 12) | within ± 1.7 % (the error of the coarser published run) at every output |
| 6d rest mass until the horizon appears | Thierfelder: conserved "up to 0.05 %" | change ≤ 0.05 % |

*Measured:* 6a, 6b: `migration_h025_box24.h5` (spacing 0.25; theirs 0.20 and 0.15); 6c, 6d: `collapse_tests/collapse_vm001_h025_box12.h5`. *Known when written:* maxima at t = 233, 400, 534, 668 with
2.60, 1.57, 1.35, 1.25·10⁻³, i.e. intervals 0.82, 0.66, 0.66 ms and heights 0.33, 0.20, 0.17, 0.16: **6a and 6b are expected to fail**. 6c: 0.6 % at t = 61–62. 6d has not been computed.

## 7. The binary neutron-star merger (G2_I14vs14_D4R33_45km)

Cook et al. 2023 (arXiv:2311.04989), Sec. 6.1 and Fig. 19, at the same finest spacings as ours (554, 369, 277 m). Existing data only; no rerun.

| | Published | Mark |
|---|---|---|
| 7a merger time (peak of \|h₂₂\|) at N = 128 | 7.73 ms; limit 7.80 ms (its three runs 7.28, 7.64, 7.73 give order 3.0) | A: \|t − 7.80\| ≤ 0.07 + 0.02 (reading) = 0.09 ms |
| 7b frequency at the merger at N = 64 | "ω₂₂ ≃ 1340 Hz" for GR-Athena++ (N = 64) and BAM WENOZ, 1360 Hz for BAM EFL | ± 20 Hz (the published spread between schemes) |
| 7c peak amplitude R\|h₂₂\|/M | 0.221–0.236 (Fig. 19, three codes) | inside the range |
| 7d resolution | the merger time converges | the merger time changes monotonically with resolution and less from N = 96 to 128 than from 64 to 96 |

*Measured:* `neutron-star-merger/results/results.json`, extraction at r = 400. Bernuzzi et al. 2014 (arXiv:1311.4443) evolve other binaries of the same family (their irrotational one is Γ₀₀₀) and give no number for this data set; the BAM number used is in Cook et al.
*Known when written:* 7.92 ms (0.12 from 7.80), 1309 Hz at N = 64 (1338 at N = 128), 0.230–0.233, not monotonic: **7a, 7b and 7d are expected to fail**.

## 8. Waveforms extrapolated to infinity

The present row compares the head-on energy from a separation of 2 M with one from 17.5 M: no mark possible. Replaced by quantities that Brügmann et al. 2008 give at infinity for a run we have, the R1 binary:

| | Published (Sec. VI.B) | Mark |
|---|---|---|
| 8a radiated energy, extrapolated to infinity | 3.52 % (of the ADM mass 0.996, i.e. 0.03506) | ± 2 % (the paper's largest stated error, that of the finite radius) |
| 8b radiated angular momentum, extrapolated | J₀ − J_final = 0.866 − 0.634 = 0.232 | ± 0.0063 (1 % of J_final, the stated error) |

(The unit of 8a is not stated; Fig. 11's values at r = 25–40, extrapolated in 1/r², give 0.0346 in its units of M = 1.010, i.e. 0.0350, which agrees with 3.52 % of the ADM mass.)
*Measured:* `roemer waves binary_r1f.h5 --mass 1.01` at its default order 2 **and** at order 1 (the table in the results uses order 1): both must lie inside, else the extrapolation decides the
answer. *Known when written:* order 1: 3.59 % of M = 0.0363 and 0.2554: **both are expected to fail**.

# Amendment, 23 December 2026: a second judgement of checks 5 and 6 on larger grids

Written and committed before the four runs below were started. **The marks are the same**, to the digit. The first judgement of both checks
(failed, commit a372e68f) stays on record beside the second, whatever the second says.

## What changes, and why

Only the grids. The physics, gauge, damping, dissipation, atmosphere and the fluid's scheme are those of the first runs' defaults, except as said for the migration.

| Run | Check | First judgement | Now | Why |
|---|---|---|---|---|
| `star_box24_h025.toml` | 5a | spacing 0.25, half-width 12 | spacing 0.25, half-width 24 | at spacing 0.5 the box of 24 lowered the largest change to t = 20 from 3.2 % to 0.28 % (`results/star_box/`), found after the first judgement |
| `star_box24_h0375.toml` | 5b, 5c | spacing 0.375, half-width 12 | spacing 0.375, half-width 24 | the same, over 4.9 ms |
| `migration_refined_h020.toml` | 6a, 6b | one level, spacing 0.25, half-width 24 | four levels, spacing 0.2 to radius 12, half-width 96 | 11 % of the rest mass left through the boundary (Thierfelder et al. 1–2 %, boundary at 100); Font et al. use spacing 0.20 |
| `migration_refined_h025.toml` | tells resolution from boundary | – | the same boxes at 0.25 | see below |

The migration on several levels uses the cell-centred fluid (the only one with refinement), the first run used the point-centred one: a second difference
besides the grid, so an improvement cannot be put down to the boundary alone. The published grids have their boundary at 1.7 (check 5, Font et al.) and 4.5 stellar radii (migration, Font et al.); ours
at 24 lies farther out than Font et al.'s for check 5: the second judgement tests the solver, not whether our star does as well as theirs in an equally small box. In the small box it does worse, and that stays said.

## What decides

- **5a:** `rho_c` of the `fluid` series of `star_box24_h025`, the largest |ρ_c/ρ_c(0) − 1| over all outputs with t ≤ 20 (every 0.5, as in the first judgement).
- **5b, 5c:** the same series of `star_box24_h0375` (every 0.75): 5b the largest |ρ_c/ρ_c(0) − 1| to 4.9 ms, 5c |the mean of ρ_c/ρ_c(0) − 1| over the outputs from 3.5 to 4.9 ms.
  Whether the oscillation grows or decays is reported (half the range of ρ_c/ρ_c(0) over 0.5–1.9 ms and over 3.5–4.9 ms), not judged.
- **6a, 6b:** the spacing **0.2** is judged, by the code of the first judgement (maxima later than 0.6 ms, largest within ± 0.3 ms, parabola through three outputs). The spacing 0.25 is
  not judged. If the two spacings differ by more than a mark's tolerance (0.035 ms or 0.030) in any judged quantity, the result is not resolved: the check then does
  **not** pass even if the run at 0.2 lies inside every mark, and is reported as "not resolved". If only the run at 0.25 completes there is no second judgement of the migration.
- **6c, 6d** (the collapse) are not repeated; their first judgement stands. Check 5 passes the second judgement only with 5a, 5b and 5c inside, check 6 only with 6a to 6d.

## Predictions

- 5a: about 0.1 %, inside (fairly sure: 0.28 % at spacing 0.5 is inside already; **not blind**).
- 5b: 1–2 %, inside (unsure: signals from the boundary still return many times in 4.9 ms). 5c: 0.5–1 %, about at the mark: open.
- 6a, 6b: closer than the first run, the first maximum near 0.37–0.40; the later maxima probably still too low and too early. **Outside expected** (unsure).

## Stopping rules

- One run after the other on the RTX 4090, each started only on an empty card, in the order 5a, 5b/5c, 6 at 0.25, 6 at 0.2; time limits 1, 3, 2.5 and 4 hours, all off the card by 12:45.
- A run that stops with an error or a non-finite value is a failure of its check in the second judgement, and is not repeated with other settings. Only a failure of the machine
  (card, power, time limit) allows one resumption from the checkpoint with the same file.
- The run files are used as committed. No third judgement follows from these runs: another change of the set-up needs another amendment first.
- Every result is reported, also if only some of the runs finish.

## Note on the runs, 23 December 2026, 05:00

The three star and migration runs up to `migration_refined_h025` ran in the order above. `migration_refined_h020` was taken out of the queue for other work on the card and is run later with the same
program and file; the time limits of the day (12:45) no longer apply, to it and to the head-on runs of check 1. No mark and nothing that decides a verdict changes. Until it has run, check 6 has no second judgement.

## Note on check 1, 23 December 2026, 11:40, before either of its runs has ended or been judged

The Ψ₄ this program records on a sphere is too large by about (1 + M/2r)⁴, because its angular vectors have unit length in the flat metric (shown with an exact wave on Schwarzschild, branch diag/waves-to-infinity-0.15).
**Method, radii and mark of check 1 stay as they are.** The straight line in 1/R takes most of the factor: for a constant signal at r = 25 to 45 the value at infinity comes out 0.34 % too small,
so the energy about 0.7 to 1 % too small. This shift is stated beside the verdict, and if the result lies within 1 % of an edge of the mark, that is said. The energy from the recorded modes divided by the factor is reported, not judged.

## Amendment to check 1, 23 December 2026, 17:25, before either run has ended and before any of their waves was read

**The sphere at r = 45 is left out, in both runs.** Ψ₄ is computed only up to 5 points from a box's face, and the program (up to 0.14) takes a sphere on the finest box with 3 cells to spare; the interpolation then mixes in zeros
(found on feat/stable-interface-0.15, f9685449: on an exact wave the (2,0) mode is up to 27 % too small at 3 cells, 3 to 9 % at 4, within 0.3 % from 6 on). In `head_on_d1274_n97` r = 45 lies 3.0 cells from the face of the box of half-width 48; its other spheres have 8 or more. In `head_on_d1274_n77`
all five have 6 or more, but both runs must be judged alike. So the straight line in 1/R goes through r = 25, 30, 35, 40. Mark, tolerance, tapers and cut-off stay. The value with all five spheres is reported, not judged.
The shorter line leaves more of the extrapolation's error: this is said beside the verdict. The factor of the note above changes little (constant signal: 0.4 % too small instead of 0.34 %).
**Also said beside the verdict:** the resolution of the holes, 8 cells (n97) and 6.4 cells (n77) per mass; holes of that resolution drifted in another test (diag/runaway-hole-0.15). Their centre and the merger times of the two runs are looked at first.

## The amendment of 17:25 is withdrawn, 17:35, still before any wave of the two runs was read

**Its reason was wrong.** The program takes a box only if the radius is *smaller* than half-width − 3 cells (`waves_row` in `solver/src/run/runner.rs`, read at 802b67907833, the commit of the run). For n97 that is 45 < 45, which is false: r = 45 is taken
on the coarsest level (spacing 2), 25 cells inside its face, and does not have the fault. The laptop session saw this; my list had counted "3 or more". In n77 r = 45 is on the coarsest level too (spacing 2.5, 20 cells inside).
**So the plan as first written holds: all five spheres, r = 25 to 45, in both runs**, and `tools/headon_energy.py` is again the file from before. Said beside the verdict: r = 45 lies on twice the spacing of the other four (in both runs alike), and the energy
from r = 25 to 40 alone, reported, not judged. What the amendment says about the holes' resolution, their centre and the merger times stays.

# Amendment, 24 December 2026, 12:06: a third spacing for the migration (check 6), for 0.16

Written after the second judgement (0.25 and 0.2: not resolved) and before anything at 0.15 has run. **Not started, not queued:** it waits until the options of 0.16 and the repair of the lost rest mass are decided, since both can change this star. **The marks 6a and 6b are the same, to the digit.**

**Run.** `runs/migration_refined_h015.toml`: `migration_refined_h020.toml` with every level refined by 4/3: 161³, spacing 1.2 to 0.15 (Thierfelder et al.: 0.15), the same boxes (96 to 12), written every 1.2.
- **Memory** (`roemer check`): **44.4 GB** at the start; a card of 48 GB, not one of 24. **Time:** 11 142 s for 0.2 on the RTX 4090, times (4/3)⁴ = 3.16: **about 10 hours** at that card's speed (an estimate).
- The code that is judged must be the same at all spacings. If it is not the program of the runs at 0.25 and 0.2 any more (0ed17a64), those two are run again with it: 1.6 h and 3.1 h more, both on 24 GB.

**What decides.**
- *Check 6:* the run at **0.15** is judged by 6a and 6b, and by the rule of the first amendment with 0.2 as its partner: a difference between 0.15 and 0.2 above a mark's tolerance in any judged quantity is "not resolved", and not passed.
- *The order of the heights* (reported beside it, for each of the four maxima): q = (H(0.2) − H(0.25)) / (H(0.15) − H(0.2)). Order 1 gives 1.00, 1.5: 1.13, 2: 1.29, 3: 1.65. **Shown to converge** if all four q are at least 1.13; the order and the limit are then given, and whether the limits lie inside the marks.
  A q below 1, or a change of sign, in any of them: not in the range where the error falls regularly. Between: open.
- Convergence is no pass: the check passes only by the run at 0.15 itself.

**Prediction: check 6 will most likely not pass at 0.15 either.** From the two spacings known, for any order from 1 to 3:

| Height | at 0.15, order 1 | order 2 | order 3 | mark begins at |
|---|---|---|---|---|
| 1 | 0.408 | 0.397 | 0.388 | 0.391 |
| 2 | 0.274 | **0.264** | 0.257 | **0.282** |
| 3 | 0.241 | 0.232 | 0.226 | 0.226 |
| 4 | 0.214 | 0.207 | 0.202 | 0.203 |

The second height stays outside in every case; at order 2 it would need a spacing of about 0.11 (about 3.3 times the work of 0.15). The run is worth its price for the **order**, which says whether our star goes to the published one, and not for a pass. Expected: order about 2, q between 1.1 and 1.5.

**Stopping rules** as in the first amendment: one run; an error or a value that is not finite is a failure; no fourth spacing follows without another amendment.
