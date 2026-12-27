# Side by side: the neutrino light of a hot star

27 December 2026, 17:02, before any run. The form is that of [the folder](../README.md).

## 1. Question
A cold neutron star, heated to 10 MeV wherever it is denser than 10¹⁰ g/cm³, shines by neutrino leakage. In Roemer its luminosity hangs on the grid: with spacing 0.3 it is about twice that with 0.6 (electron neutrinos 2.10, antineutrinos 1.84, the four heavy species together 1.66, inside the finer box; branch `verify/leakage-versions-0.17`, `verification/neutrino-leakage-versions/RESULTS.md`). **Is that the star, whose glowing layer is thinner than a cell, or our program? And what is the luminosity when the grid no longer matters?**

## 2. The star
LS220 of stellarcollapse.org (234 × 136 × 50 points, `LS220_234r_136t_50y_analmu_20091212_SVNr26.h5`, sha256 d8c4d4f1…). A static star of the table's slice at 0.01 MeV in β-equilibrium, central density 8·10¹⁴ g/cm³; T = 10 MeV above 10¹⁰ g/cm³; Yₑ of the cold slice. `tools/star.py` integrates it from the table by itself; no other program makes it.
**Left out in both codes:** matter below 10¹⁰ g/cm³. It is cold, and GR1D's formulas for positrons give 0/0 there. Measured in ours: once with it.

## 3. The codes
- **GR1D 20837489** (28 January 2024, the latest commit of its official repository; O'Connor & Ott 2010, Class. Quantum Grav. 27, 114103), its leakage and its reader of the table, unchanged. GR1D itself calls the leakage only after a core has bounced, so a small driver sets the star's cells and calls it once. **Its licence forbids commercial use and passes to any program that uses its routines: the driver stays outside this repository** and is described here in words. No heating; bremsstrahlung on, as in ours.
- **Roemer,** `cell_rates` of `verify/leakage-versions-0.17`, default settings, along the radius of the same cells: optical depth to the next cell outwards with the mean opacity of the two, as in its cubic grid, repeated until it stands still (`tools/ours_radial.rs`). So both codes get the same numbers cell by cell, and the cubic grid is taken out.
- Its three-dimensional values are known (section 1) and stand beside.

## 4. What differs by definition
| | Roemer | GR1D |
|---|---|---|
| luminosity | α√γ Q: energy per time of the distant observer, measured on the spot | α² √γ Q: red-shifted to infinity as well. **Both sums are given for both codes; the comparison is made with α²** |
| optical depth in the diffusion | own integral of the mean opacity, for number and for energy; t = 6 τ²/(c κ) | integral of the opacity without its energy (over r, not proper length), 6 too, the spectrum integrated: F₀, F₁ |
| F₀ (enters the number only) | not used | written with the logarithm to base 10; the integral is the natural one. Its number of diffusing neutrinos is then too small by 2.30 and its mean energy too high. Given as it is and with F₀ corrected |
| path | shortest over the neighbours of a cubic grid | outwards |
| opacity of the outermost cell | half of it counts | all of it |
| nucleons | completely dissociated for scattering; one final state blocked | free ones of the table for diffusion; both final states blocked, none below 10¹¹ g/cm³ |
| nuclei scatter | no | yes, in the diffusion |
| axial coupling α | 1.25 | 1.23 |
| β-processes slowed by neutrinos in the final state | yes | no |

## 5. Runs
Equal cells in the areal radius r, h = 0.6, 0.3, 0.15 … 0.0047 (G = c = M☉ = 1; halved seven times). At each h eight spacings close by, such that the edge at 10¹⁰ g/cm³ falls at eight places evenly through a cell; mean, least and largest are given. A cubic grid has its surface at every place in a cell at once, so its value compares with the mean. (0.6 on Roemer's grid is about 0.7 in r.)

## 6. Rules
| | Question | Rule |
|---|---|---|
| 1 | Has it converged? | the means of the two finest h differ by at most 2 % and the spread at the finest is at most 2 %, for each code and species. Else two more halvings, once |
| 2 | Is it the star? | R = mean L(0.3)/L(0.6) for νₑ. **The star's** if in both codes the mean at 0.6 or at 0.3 misses the code's own limit by more than 25 %. **Ours** if ours does and GR1D's does not. Else **neither** |
| 3 | Do the two agree at the limit? | the ratio of the luminosities, each species: **agree** within a factor 1.25; **differ** beyond 1.5; else **unclear**. *Differ* is broken down by free emission and by diffusion and by the rows of section 4, and reported; no change to our program follows from it alone |
| 4 | Which spacing is enough? | the largest h from which on every mean lies within 10 % of the limit |

Beside it: mean energies, optical depth at the centre, luminosity by radius (figure).

## 7. Predictions
1 yes. 2 the star's (85 %). 3 νₑ and ν̄ₑ agree or unclear, ν_x unclear. 4 about 0.05. *Known when this is written:* our three-dimensional values; the density falls from 10¹² to 10¹⁰ g/cm³ within about 0.2; nothing of GR1D.

## 8. What follows
If the star's: the test `leakage_with_a_real_table` asks the grid for something it cannot give at 0.6 and 0.3. Which spacing or which other star it should use is for the coordination to decide; no limit is loosened here.
Clean room: this session has read GR1D's `leak_rosswog.F90` and does not write Roemer's neutrinos.

## 9. The answer, 27 December, 17:24
`results/numbers.txt` (`tools/judge.py`, `tools/parts.py`). The two extra halvings of rule 1 were used, down to 0.0012. The cells outside the star hold 5000 g/cm³ and not nothing, because GR1D looks one cell beyond the edge into the table; they emit nothing.

![Luminosity against the spacing, and where the light comes from](results/hot_star.png)

Luminosity with α², 10⁵² erg/s, mean over the place of the edge:

| h | νₑ: Roemer | GR1D | ν̄ₑ: Roemer | GR1D | ν_x (four): Roemer | GR1D |
|---|---|---|---|---|---|---|
| 0.6 | 1.41 | 1.60 | 1.95 | 2.34 | 0.37 | 0.44 |
| 0.3 | 3.00 | 3.43 | 3.39 | 3.92 | 0.67 | 1.02 |
| 0.15 | 6.09 | 7.22 | 5.23 | 6.12 | 1.19 | 2.09 |
| 0.075 | 8.64 | 11.6 | 6.71 | 8.51 | 1.85 | 3.62 |
| 0.019 | 11.2 | 20.1 | 8.58 | 12.4 | 2.18 | 5.56 |
| 0.0012 | **11.64** | **26.3** | **8.88** | **13.9** | **2.20** | **6.37** |

| | Question | Answer |
|---|---|---|
| 1 | Converged? | **Roemer yes** (0.1 % at most). **GR1D: no by the rule,** by a hair: νₑ moves by 2.04 % in the last halving, 2 % allowed; the others by 0.7 and 0.9 %. Its steps halve, so its limit for νₑ lies some 2 % higher |
| 2 | Is it the star? | **The star's.** At the test's grids νₑ misses the limit by up to 88 % in Roemer and 94 % in GR1D |
| 3 | Do they agree at the limit? | **They differ:** Roemer / GR1D 0.44, 0.64, 0.35 |
| 4 | Which spacing is enough? | Roemer 0.019 for νₑ and ν̄ₑ (28 m), 0.037 for ν_x; GR1D finer still (no answer by the rule, since its limit is not reached) |

**Why the grid matters so much:** the light comes from 10¹¹ to 10¹³ g/cm³ (ν_x from 10¹³ to 10¹⁴·⁵), which this star crosses within 0.15. At one spacing of 0.3 the place of the edge in the cell alone moves νₑ from 0.10 to 6.5. The star is cold matter painted hot: a real hot star is held up by its heat and has a thicker rim, so this says nothing directly about mergers.

**Why the two differ: the diffusion alone.** With Roemer's diffusion and GR1D's free emission the luminosities are Roemer's within 1.5 %, and the other way round GR1D's within 2.5 %. The free emission agrees within 6 % up to 10¹² g/cm³, the energy optical depths within 3 % up to 10¹³. The rate of diffusion is 0.15 to 0.21 of GR1D's. Two reasons give that number by hand, both in the plan's table:
- **The spectrum.** We take the mean opacity and the whole energy density of the neutrinos; GR1D integrates the diffusion over the spectrum, where the slow neutrinos leave first. For a thermal spectrum the ratio is F₃²/(F₅ F₁) = 0.33.
- **The length.** GR1D's integral in the diffusion runs over the coordinate r, its own optical depth over the proper length. The square of that is 1.57 here. Together 0.21, measured 0.19 to 0.20 for νₑ. For ν_x the scattering's constants differ as well.

Neither choice is shown to be right by this: a leakage is an estimate, and only transport can say. Ours follows Ruffert et al. 1996 with the factor 6.
**Beside it:** mean energies at the limit 31, 38, 22 MeV in Roemer, 39, 43, 25 in GR1D as it is and 26, 36, 16 with the natural logarithm in F₀. Along the radius Roemer's 0.6 and 0.3 give 1.8 and 3.7·10⁵² with the program's own α; the cubic grid had 1.6 at 0.6 and about twice that at 0.3. The cubic grid therefore adds no trouble of its own that shows here.
**Predictions:** 1 wrong for GR1D, 2 right, 3 wrong (I expected agreement or *unclear*), 4 too optimistic (0.05).

**What follows by section 8:** the test `leakage_with_a_real_table` compares two grids that both miss the limit many times over; that they once agreed within 25 % was chance. No spacing that a cubic grid can afford resolves this star. A proposal, not a decision: compare the program with this table along the radius at one cell size, or give the test a star with a thick rim.
