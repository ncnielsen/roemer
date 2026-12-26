# The eight soft checks, judged by marks fixed beforehand

Eight checks counted as passed on the website without a pass mark fixed before they were judged. Here each has a mark taken from the
papers ([plan_marks.md](plan_marks.md), committed 23 December 2026 before the judgement) and a verdict. The old results were published
and known when the marks were written; only the marks of the shock tube (4a–4c), of the head-on collision (1), and 5b, 5c, 6d were set for values that
nobody had computed. The numbers: `results/judgement.json`, made by `tools/judge.py`.

**Result: two passed (3, 4), five failed (1, 5, 6, 7, 8), one in progress (2).** Check 1 was judged on 24 December 2026. Check 2 was called passed on 23 December 2026; since 24 December it is in progress (D89, below).

| # | Check | Source, place in the paper | Mark | Our number | Verdict | Caveat |
|---|---|---|---|---|---|---|
| 1 | Head-on collision, from the published separation 12.74 M (replaces the run from 2 M) | Sperhake et al. 2011, arXiv:1105.5391, Table I (q = 1, d/M = 12.74), Sec. III | E_rad = 5.39·10⁻⁴ M ± 3 % | 5.83·10⁻⁴ M, 1.082 of the published (coarser run 1.078); common horizon from t = 80 | **failed**, by a blind mark | Run with 0.13.0. Cause not known, see below. The old comparison (start at 2 M) is a plausibility check and does not count as passed |
| 2 | R1 binary against the catalogue | SXS:BBH:1132 v3.0 (metadata, Ψ₄ from the strain); tolerances from Brügmann et al. 2008, Sec. VI.B, and Hannam et al. 2009, Sec. IV | mass 0.95161 ± 0.0007; spin 0.68643 ± 1 %; mismatch ≤ 10⁻³ | 0.95128; 0.68751; 8.5·10⁻⁴ at order 1, 9.5·10⁻³ at order 2 | **in progress** (D89, 24 December); first verdict, 23 December: passed. Mass and spin are inside | The mismatch mark was made for strains weighted by detector noise; ours is Ψ₄ with flat noise. It is close to our value. The verdict hangs on the order of the extrapolation, see below |
| 3 | R1 binary against the paper | Brügmann et al. 2008, Fig. 7 (bottom), Sec. VI.B | peak of Ψ₄ at r = 30: 201.06 ± 0.42 M (the paper's own error at our spacing); J = 0.634 ± 1 % | 200.71 M (−0.35); 0.6347 | **passed**, the time narrowly | Outside the paper's error bar for its extrapolated time (± 0.2 M). Our three resolutions (200.72, 200.33, 200.71) show no trend |
| 4 | Shock tube, 400 zones | Martí & Müller, arXiv:astro-ph/9906333, Sec. 6.2.1, Table 7 | velocity and pressure of the constant state within 0.1 %; shell density within 5 %; contact ≤ 14 zones | −0.007 % and +0.05 %; +0.7 %; 7 zones | **passed** | The 0.719 quoted before is an overshoot at the front (+0.7 %), not the shell's velocity (0.71394) |
| 5 | Star in equilibrium, coupled | Font et al. 2002, Fig. 3 | largest change of ρ_c: ≤ 0.41 % to t = 20 (h = 0.25); ≤ 3.0 % to 4.9 ms and drift ≤ 0.77 % (h = 0.375) | 1.82 %; 9.5 %; 2.1 % | **failed**, all three; second judgement in a larger box: **failed** (0.13 % inside; 4.3 % and 3.1 % outside) | See below |
| 6 | Unstable star | migration: Font et al. 2002, Fig. 9, and Thierfelder et al. 2011, Fig. 5; collapse: Thierfelder et al., Fig. 8 and Sec. V.B, Font et al., Fig. 12 | intervals of the first four maxima 0.84, 0.76, 0.75 ± 0.035 ms; heights 0.42, 0.31, 0.26, 0.23 ± 0.03; horizon mass within 1.7 % of the star's; rest mass kept to 0.05 % | 0.82, 0.66, 0.66 ms; 0.32, 0.20, 0.17, 0.16; +0.6 %; 0.001 % | **failed**: the migration misses 6 of 7 marks; the collapse meets both; second judgement of the migration: **not resolved** (3 intervals inside, 4 heights outside) | The collapse mark is loose (the coarser published run). One resolution |
| 7 | Neutron-star merger | Cook et al. 2023, Sec. 6.1, Fig. 19 | merger time 7.80 ± 0.09 ms (N = 128); frequency 1340 ± 20 Hz (N = 64); amplitude 0.221–0.236; the time converges | 7.92 ms; 1309 Hz; 0.230–0.233; 8.01, 8.08, 7.92 ms | **failed**: time, frequency and convergence; the amplitude is inside; it was recorded at r = 400 with angular vectors that made Ψ₄ about 1.5 % too large (mended since 0.15): corrected it falls to 0.227–0.230, still inside | At N = 128 the frequency is 1338 Hz. Not rerun |
| 8 | Waveforms extrapolated to infinity (R1; replaces the head-on energy) | Brügmann et al. 2008, Sec. VI.B | radiated energy 0.03506 ± 2 %; radiated angular momentum 0.232 ± 0.0063; at orders 1 and 2 | 0.0362 and 0.0371; 0.2554 and 0.2367 | **failed**: only the angular momentum at order 2 is inside. Second judgement, by the published formula from one sphere: **passed at r = 50, not blind** (0.0349 and 0.0345; 0.2366 and 0.2318; read from a file of an older version, corrected by formula) | The final hole's mass and spin (check 2) give the right balance, so the extrapolated waves are too strong, not the hole; the cause is in the analysis, see below |

## What the failures say

**The star in equilibrium (5): the box is too small, at least for the early part.** The same code at spacing 0.5 in the same box (half-width 12, 1.48 stellar radii) and in one twice as
large, run after the judgement (23 December 2026, `results/star_box/`): the largest change of ρ_c to t = 20 is 3.2 % and **0.28 %**. Up to
t = 15 the two agree to 0.015 % of ρ_c; the small box's star is then disturbed, when a signal from the boundary can have reached the centre. So 5a's failure comes from the outer boundary. Whether 5b and 5c have the same cause is not known:
in the small box the oscillation grows (from about 4 % in the first half millisecond to 9.5 % at 4.5 ms at spacing 0.375, where Font et al.'s decays), and the larger box was run only to t = 25.
The first judgement stays: failed.

**Second judgement of check 5** (23 December 2026, the same marks, half-width 24, on the RTX 4090; what decides and the predictions were committed before the runs, 0ed17a64; `tools/judge_second.py`, `results/second_judgement/`): **failed again, 5a now inside.**

| | Mark | First (half-width 12) | Second (half-width 24) | Predicted |
|---|---|---|---|---|
| 5a largest change of ρ_c to t = 20, spacing 0.25 | ≤ 0.41 % | 1.82 %, outside | **0.13 %, inside** | about 0.1 %, inside |
| 5b the same to 4.9 ms, spacing 0.375 | ≤ 3.0 % | 9.5 %, outside | **4.3 %, outside** | 1–2 %, inside: wrong |
| 5c mean change over 3.5–4.9 ms, spacing 0.375 | ≤ 0.77 % | 2.1 %, outside | **3.1 %, outside** | 0.5–1 %: wrong |

The boundary caused the early disturbance and most of the growing oscillation: in the larger box its half range stays at about 1.0–1.3 %. What remains is a steady drift: from 2 ms on ρ_c sinks faster and faster (mean −0.6 % at 2 ms, −1.6 % at 3 ms,
−3.5 % at 4.5 ms) while the central lapse rises (+3 %, +6 %, +9 %); the rest mass changes by 0.04 % only. Font et al.'s star at spacing 0.43 drifts by 1.1 %, upwards. **Two causes are shown** by
runs made afterwards ([star_drift](https://github.com/ncnielsen/roemer/blob/c0782fd4/verification/soft-checks/star_drift/README.md), at c0782fd4). (a) The outer boundary condition does not hold the lapse's value at infinity; the lapse rises, mostly a change of
the unit of time, not of the star. (b) The default reconstruction (MC) makes an entropy error inside the star: it swells and ρ_c falls. At spacing 0.375, t = 900: ρ_c −3.28 % as the software is, −2.53 % with another boundary condition, −0.49 % with both corrected
(15 % left, at most 20 % allowed). At t = 400 the same rule was missed for ρ_c (34 % of its fall removed). No repair is in the software.
Open: the atmosphere, and the order in the spacing. The verdict stays failed.

**The binary against the catalogue (2): in progress** (the Author, 24 December 2026, D89), because the criterion for the waveform was set with the result known and the pass depends on the order of the extrapolation. A run of another binary decides, its method and criteria fixed before anyone knows the answer; no date is set. The mismatch of 8.5·10⁻⁴ belongs to a waveform extrapolated to infinity at order 1, although the binary's notes said order 2. With the program of 0.15 it is 7.8·10⁻⁴ at order 1.
**At order 2, the default of `roemer waves`, the same run gives 9.5·10⁻³ and misses the mark** (10⁻³); the published formula from one sphere gives 4.7·10⁻⁴ (the numbers of 0.15 are read from the same old file, corrected by formula). The program notes that this record (13 samples per period) is too sparse for order 2.
The stored waveform is older than the first mismatch of Ψ₄ (13 and 14 December), and order 1 was already in use; why it was chosen, and whether order 2 had been tried, cannot be told. The marks name the stored file, not its order. Check 8 asks that both orders lie inside, "else the extrapolation decides the answer"; check 2 has no such rule.
Mass and spin (2a, 2b) and check 3 do not depend on it. Numbers and history: `../orbiting-binary/results/README.md`, "The order of the extrapolation".

**The migration (6).** Our star left alone expands to the published minimum (0.039 of the initial density; Font 0.038, Thierfelder 0.041) but bounces too weakly, and from
the second maximum on its intervals between maxima are about 12 % too short. It loses 11 % of its rest mass (Thierfelder et al.: 1–2 %; Cordero-Carrión et al., arXiv:0809.2325: about 10 %).
That this went "through the boundary", as was written here before, is an inference: a run on one level writes no rest-mass budget. The refined runs below do, and lose nothing there.

**Second judgement of the migration** (24 December 2026, the same marks, several levels, boundary at 96, spacing 0.2 on the RTX 4090 with the program of the other second judgements; `tools/judge_second.py --migration`, `results/second_judgement/`): **not resolved, so not passed.
Check 6 stays failed.** The three intervals are now inside, the four heights are too low, and the heights differ between the two spacings by more than their tolerance of 0.030.

| | Mark | First (one level, 0.25) | Second: 0.25 (not judged) | Second: **0.2** | |
|---|---|---|---|---|---|
| intervals (ms) | 0.839, 0.761, 0.748 ± 0.035 | 0.82, 0.66, 0.66 | 0.822, 0.733, 0.737 | **0.828, 0.746, 0.732** | inside |
| heights, ρ_c/ρ_c(0) | 0.421, 0.312, 0.256, 0.233 ± 0.030 | 0.32, 0.20, 0.17, 0.16 | 0.309, 0.189, 0.164, 0.153 | **0.358, 0.232, 0.202, 0.184** | outside, 0.02 to 0.05 below the marks' lower edges |

- **What it says:** the short intervals came from the first run's set-up (box, levels or the point-centred fluid; not told apart). The heights rise with the resolution, at every maximum.
- *An observation, not a judgement, made with the numbers known:* **if** the error fell at second order, the heights at zero spacing would be 0.45, 0.31, 0.27, 0.24, all inside. Two spacings cannot show the order; a third (0.15, as in Thierfelder et al.) could, under a new amendment.
- **The star loses rest mass at the floor:** 7.7 % by t = 900 at 0.2 and 7.9 % at 0.25, nothing through the boundary (5·10⁻⁸). The budget puts all of it under *floor*. Only 0.3 % is gone at the first maximum, so this does not explain the first height; it may matter for the later ones.
  Followed up in `lost_mass/README.md` on the branch diag/lost-mass-0.15 (d053c2da): for a star at rest the cause is shown, the reset to the atmosphere of cells with D at or below `threshold` × `rho_atm`.
  That the same cut-off explains the size of the loss here, by a wind too thin to stay above it, is an estimate there, not shown.
- The predictions: outside expected, right; first height 0.37 to 0.40, wrong (0.358); later maxima too low, right, and too early, wrong.

**The waves at infinity (8): the analysis of the waves, not the evolution.** Looked into after the judgement, on existing data (`tools/waves_diagnosis/`, `results/waves_diagnosis/`); the verdict is unchanged.

*The evolution's waves are right, at M/32.* The characteristic evolution (CCE) carries the same run's metric to null infinity without extrapolating in radius. Energy of the (2,±2) modes from 135 before to 30 after the peak
(code units): CCE 0.0331 and 0.0327 (worldtubes at 30 and 50), the catalogue 0.0331; Ψ₄ at r = 30, 40, 50: 0.0415, 0.0388, 0.0373. There is no CCE record at M/48.

*What goes wrong in the extrapolation* (M/48; the mass balance E_ADM − M_H is 0.0352, the angular-momentum balance 0.231):

| | E, order 1 | E, order 2 | J, order 1 | J, order 2 |
|---|---|---|---|---|
| `roemer waves`, as judged | 0.0363 | 0.0371 | 0.255 | 0.237 |
| the shift to equal retarded time by Fourier instead of 4-point interpolation | 0.0363 | 0.0361 | 0.256 | 0.232 |
| and the integral from u = 20, after the initial burst | 0.0356 | 0.0354 | 0.252 | 0.232 |

1. **The spheres are close** (r = 30–50 M): Ψ₄ there is 13–25 % too strong in energy. Part of it is the known factor 1 − 2M/R between our tetrad and Kinnersley's and near-zone terms (Nakano et al. 2015, arXiv:1503.00718, eq.
   for ψ₄ at infinity); with that formula the r = 50 sphere gives 0.0349 instead of 0.0373. Order 1 leaves the 1/R² terms: its (2,2) energy is 15 % too large between 100 and 20 before the peak, right where the waves are long, and 2 % too large at the merger.
2. **Order 2 amplifies the error of the time interpolation**: the waves are recorded once per M, about 11 samples per period at the ringdown, and the shift between the radii uses 4 points. That is 0.0010 of 0.0371.
3. **The initial burst is counted**: 0.0006–0.0007, about 2 %.
4. ω₀ matters less: from 0.066 to 0.1 the energy falls by 1–2 %.

With 2 and 3 removed both orders would lie inside 8a, and order 1 still outside 8b. This is **not** a second judgement: the changes were found with the answer known, and at M/32 the same steps leave the two orders 0.0335 and 0.0400, so the
extrapolation from these radii is not reliable whatever M/48 gives. A judgement needs a method fixed first, for example CCE, or waves recorded four times as often on spheres beyond r = 100. Until then an energy from `roemer waves` at r ≤ 50 carries an error of about 5 %, an angular momentum 10 %.

**Second judgement of the waves (8), 23 December 2026: passed at r = 50, not blind.** Method and marks were committed before the code (`plan_waves_formula.md`), but with the numbers of a Python version known. The marks
are the old ones. The method is the published correction for finite radius (Nakano et al. 2015, arXiv:1503.00718) from one sphere, which `roemer waves` now prints. `roemer waves binary_r1f.h5 --mass 1.01` (M/48, whole record):

| Sphere | E, order 1 | E, order 2 | J, order 1 | J, order 2 | Inside the marks (E 0.03436–0.03576, J 0.2257–0.2383) |
|---|---|---|---|---|---|
| **r = 50 (judged)** | 0.03490 | 0.03447 | 0.2366 | 0.2318 | **all four** |
| r = 40 | 0.03486 | 0.03424 | 0.2360 | 0.2293 | not E at order 2 |
| r = 30 | 0.03520 | 0.03419 | 0.2390 | 0.2281 | not E at order 2, nor J at order 1 |

- At M/32 the energy at r = 50 is 0.0339 and 0.0335: outside. The waves at r = 40 and 50 cross the coarsest grid (spacing 4/3 at M/48), and there the resolution still matters: from M/32 to M/48 the energy at r = 50 grows by 2.9 %, at r = 30 by 0.5 %.
- **These numbers were read from a file of an older version**, whose Ψ₄ `roemer waves` divides by (1 + M/2r)⁴ (M/2r = 0.0101: 1.041 at r = 50). In the binary of the release integration test the angular metric there was 1.038, so the corrected wave is about 0.3 % too small.
  With that value the four numbers would be 0.0350, 0.0346, 0.2373 and 0.2325, or, if only the areal radius stays the formula's, 0.0351, 0.0347, 0.2380 and 0.2332: all four stay inside, the angular momentum at order 1 only just (at most 0.2383). It would leave its range if the metric at r = 50 were below 1.034 (1.037 with the formula's radius). It has not been measured in this run.
- Counting only from u = 45, after the burst, would lower the energy by about 2.5 %, below the mark at order 2 (0.0336). The burst is counted here, as before and as `plan_waves_formula.md` says.
- The recorded Ψ₄ had a further error, now mended: angular vectors of unit length in the flat metric made it too large by (1 + M/2r)⁴. It did **not** cause the failure: the polynomial with it removed gives 0.0364 and 0.0370. That is by the formula, on the file of the older version. Measured on the binary of the release integration test (order 1), taking the vectors from the grid's metric lowers
  the energy by 1.7 % and the angular momentum by 1.8 %. By as much the energy at order 1 here (0.0362) would come to about 0.0356, inside its range; the angular momentum at order 1 (0.2554) to about 0.251, still outside. The first judgement stays failed.
- The blind test is the next binary run at M/48 with spheres at 30, 35, 40, 50, 60 and 70 and a sample at every coarse step.

**The head-on collision (1): failed, 24 December 2026; the cause is not known.** Numbers and run outputs: `results/head_on/README.md` ([commit 2d7150d4](https://github.com/ncnielsen/roemer/blob/2d7150d4/verification/soft-checks/results/head_on/README.md)). The two spacings differ by 0.3 %; more than 3 % would have left the check undecided.
- The extrapolation in radius is not stable: five spheres (r = 25 to 45) give 1.082 of the published energy, the outer three 1.160, the inner three 1.150, a fit of second order 1.83. The coarser run behaves alike, so the agreement of the spacings says nothing about this error.
- The final hole is not accurate: the finer run's horizon mass falls from 0.992 to 0.981 and rises to 0.986, where the energy radiated leaves 0.999. The coarser run finds the horizon at one output only. The holes have 8 and 6.4 cells per mass.
- The fault of Ψ₄'s vectors explains about 3 of the 8 points. [Corrected on 25 December 2026: this line said that it does not explain it, because divided by (1 + M/2r)⁴ the waves give 1.082 again. The same run repeated with 0.15 gives 1.052, still a miss.]

## Solver, set-up or not known

| Failure | Cause |
|---|---|
| 1 head-on collision | **not known.** Neither the analysis of the waves (unstable extrapolation) nor the evolution (the final hole's mass) is cleared. [Corrected on 25 December 2026: the mass was read from a horizon with only 2.7 grid cells to its radius, where a hole of known mass is found wrongly or not at all; it says nothing about the evolution] |
| 5 star in equilibrium | **the set-up** for 5a (box too small: inside the mark in the second judgement); for 5b and 5c, which fail in the larger box too, **the solver**: the boundary condition of the lapse and the entropy error of MC, both shown, not repaired |
| 6 migration | intervals: **the set-up** (inside in the second judgement); heights: **the resolution is not enough** (they rise by 0.03 to 0.05 from 0.25 to 0.2); whether that is all is not known |
| 7 neutron-star merger | **not known.** The set-up is suspect: the three run files differ in more than the spacing (levels, coarsest spacing, boundary) and were made by different builds; nothing has been tested here |
| 8 waves at infinity | **the analysis** (part of the software, `roemer waves`, and of the set-up: spheres too close, records too sparse), **not the evolution**, which CCE clears at M/32 |

## The list of eight

Seven rows of the website carry the verdict "Tested, no mark" or "Plausibility check"; eight is reached by counting the R1 binary twice, as the plan does. See `plan_marks.md`.

## What would have to change elsewhere (not done here)

- **Verification overview and the area pages:** the verdicts and counts of the eight; "Perfect fluid and neutron stars" and "Black holes" lose their "every check passed"; the Ψ₄ row of the waves area.
- **Head-on collision, Black holes and Waves pages:** the value 5.56·10⁻⁴ M is Sperhake et al. 2011 (arXiv:1105.5391), Table I, not Anninos et al. 1995.
- **Unstable star:** Baiotti et al. 2005 collapse rotating stars of another sequence; the comparison for this star is Font et al. 2002 and Thierfelder et al. 2011. "Both outcomes, as published" holds for the outcome only.
- **Star in equilibrium:** "its drift falls as the grid is refined" leaves out that over 5 ms the star changes several times as much as the published one (4–10 % against 3–4 %, drift 2–3 % against about 1 %).
- **Shock tube:** quote the shell velocity 0.71394, not the peak.
- `docs/guide/src/validation.md`, `verification/README.md` and the reproductions' READMEs where they repeat these; `plan_verification_100.md` (the soft checks' section); the release integration test's comments.
- The eight gauge-wave and Gowdy rows, the constraint-damping rates and the boson and Proca stars were called passed without a mark committed beforehand, too. They
  have been judged again since, with marks committed first: three pass, seven fail ([Spacetime benchmarks](https://numericalsolution.com/verification/spacetime-benchmarks.html)).

## Reproduce

```
python3 tools/read_paper_figures.py PAPERS TMP paper_numbers.json   # arXiv sources unpacked in PAPERS/src_<id>
cargo run --release -p numerical-relativity --example shock_tube_shell > results/shock_tube_400.csv
roemer run runs/head_on_d1274_n77.toml runs/head_on_d1274_n97.toml
python3 tools/judge.py --roemer roemer --sxs sxs1132_lev4_n2_h22.txt --headon FINE.h5 COARSE.h5 --out results/judgement.json
```

The shock tube's marks are asserted by `solver/tests/shock_tube_marks.rs`.
