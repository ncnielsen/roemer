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
