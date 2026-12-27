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
