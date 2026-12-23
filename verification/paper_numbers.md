# Numbers that differ from a paper's: errata and other papers

Decision D72: where our number differs from a published one and the paper's number may be the cause, look first for an erratum by the authors, then for other papers that
give or dispute the number. This file is that search (23 December 2026, literature only, no runs). Rerunning and writing to authors come later.

**Rules of reading.** "The numbers differ" is all a row says by itself. Most differences are our own. Classes, always for the *cause named in the row*:
**shown** (follows from published text or algebra that anybody can repeat), **likely** (several independent signs, no proof), **open**.
Every number below was read in the paper's own source (arXiv TeX) unless marked otherwise.

## Result

1. **No erratum was found for any of the papers.** One correction by *others* exists: Atteneder et al. (arXiv:2311.16251, appendix "Construction of isolated boson stars in 1D")
   print the factor r/(r − 2m) that is missing in eq. 25 of Helfer et al. 2021. It is the same factor we had found.
2. No paper was found that disputes the value of any number in the list. For three numbers other published values, or the paper's own other numbers, are nearer to ours (rows 1, 2, 5).
3. Rows 7 to 16 are read as **our own** differences, or as undecided between us and the paper with no sign against the paper.

### What this says about our own statements

- **The lapse wave in the puncture gauge** (website, "Gauge wave, A = 0.01": "in linear theory a lapse wave cannot die out in this slicing, but the paper shows that it does").
  **Not supported by the paper.** Cao & Hilditch's Fig. 8 and its caption show γ_yy − 1, and the text speaks of the coordinates and "the amplitude of the gauge wave"; the lapse is not shown. Only the conclusions, under "Gauge waves", speak of it: the puncture gauge "rapidly pushes the lapse to a constant, and the shift to zero", without a number or a curve (corrected: a first version of this file said that the lapse is never mentioned). Marks 3d, 4c, 5c and 6c, set on max α − min α, therefore
  have no published counterpart. The verdicts stay on record; the sentence should be corrected. The metric differs too: our γ̃_yy is still 0.056 at T = 14 at A = 0.1 (ten-checks README).
- **"The papers' digits are at fault as far as a second solution can tell"** (ten-checks README, row 10) is worded too strongly, and is wrong for one of the papers:
  H21's own table prints 0.713 for S-170, which **agrees** with our 0.713056. Only the fourth digit, in E23, differs. The website cites both papers for "0.7134".
- **"D18 prints κ", our Θ is damped at 2κ** (ten-checks README): no difference of schemes. The paper's own covariant equation and its own K equation require 2κ (row 6).
- **The 11 % of rest mass lost in the migration** is set against Thierfelder et al.'s 1–2 % on our pages. Another published code loses about 10 % (row 9), so the loss alone is not a sign of a fault.
- **The magnetised merger's cut-off 0.04**: it reproduces the paper's stated peak field, but it is not the only reading; see row 5. The website's sentence is correct as it stands.

## Table

| | Quantity | Ours | Theirs, with source | Erratum | Other papers | Reading |
|---|---|---|---|---|---|---|
| 1 | Solitonic boson star S-170 (σ₀ = 0.2, A = 0.17): μM | 0.713056 | **0.7134**, E23 Table 1 (v1, v2, v3 the same); 0.713, H21 Table 1 (v1, the only version) | none found | 0.713 in four more papers; 0.7134 in one, whose own compactness and radius give 0.7130 | 0.7134 is high in its last digits: **likely**. H21 agrees with us |
| 2 | Proca star PS1 (ω = 0.95): μ²Q | 0.862250 | **0.864**, S17 Table I (v1, the only version) | none found | 0.864 again in one paper of the same group; no independent value found | 0.864 is high by about 0.002: **likely** (trend of the table's own numbers) |
| 3 | PS2 (ω = 0.90): μM, μ²Q | 1.035375, 1.062473 | 1.036, 1.063, S17 Table I | none found | the same in papers sharing authors | **open**; 0.63 and 0.53 units of the last digit, no more than a table rounded up |
| 4 | H21 eq. 25 (Φ′), pressure term | with 1/(1 − 2m/r) | without it | none by the authors | corrected in arXiv:2311.16251; right form also in arXiv:2510.13988 eq. for α′/α | missing factor in print: **shown**. Its Table 1 was not computed with it |
| 5 | Magnetised merger: peak field for E_mag = 2.5·10⁴⁹ erg | 5.2·10¹⁶ G with P_cut = 0.4 max P; 3.6·10¹⁶ G with 0.04 | text: 0.4 max P **and** 3.6·10¹⁶ G, W26 Sec. II (v1 and v2 the same) | none found | 0.04 max P in two earlier papers with a common author; their E/B² favours 0.04 | text and numbers do not fit together in our set-up; cut-off 0.04 meant: **likely**; a factor 2 in the energy is not excluded |
| 6 | D18: damping of Θ | 2κ | evolution equation prints κ | none found | 2κ (κ₂ = 0) in arXiv:1307.7391 and CH12 | misses a factor 2 against the paper's own K equation: **shown** for the print, **open** for the code they ran |
| 7 | Gauge wave in the puncture gauge | lapse wave stays (A = 0.01), lapse → 0 (A = 0.1) | CH12 Fig. 8, Sec. IV D: γ_yy − 1 dies out | none found | arXiv:2101.08289: runs to 1000 with this gauge at A = 0.01; no clean convergence at A = 0.1 (two-dimensional) | **open**; what is published is about the metric, not the lapse |
| 8 | Expanding Gowdy: end | t = 14, 16, 17 | "around T ≈ 30", D18 Sec. 7 (curves end at 20 to 28 and later) | none found | GRChombo (arXiv:1503.03436): about 30, BSSN and CCZ4. One code in B08: t = 13, second order | **our own: likely** |
| 9 | Unstable star, migration: maxima of ρ_c | 0.32, 0.20, 0.17, 0.16; 0.82, 0.66, 0.66 ms | 0.42, 0.31, 0.26, 0.23; 0.84, 0.76, 0.75 ms (read from Font et al. Fig. 9, Thierfelder et al. Fig. 5) | none found | three more codes state agreement with these | **our own: likely** |
| 10 | Z4c gauge wave, A = 0.1, harmonic slicing | runs on; error 90 times smaller | D18: crashes; CH12: no crash | none found | the two papers differ from each other | **open**; formulations and orders differ |
| 11 | Collapsing Gowdy, robust stability | Z4c error 2.2–2.6 times theirs; growth ×11 | D18 Figs. 22, 1, 2 | none found | none with a number for the same set-up | **our own: likely** (growth: shown, algebraic constraints not enforced) |
| 12 | Binary neutron-star merger | 7.92 ms, 1309 Hz | 7.80 ± 0.09 ms, ω₂₂ ≃ 1340 Hz, C23 Sec. 6.1 | none found | BAM in the same paper: 1340 and 1360 Hz | **our own: likely** |
| 13 | Star in equilibrium: drift of ρ_c | 4.3 %, 3.1 % | 3.0 %, 0.77 % (marks from Font et al. Fig. 3) | none found | not searched further | **our own: likely** |
| 14 | R1 binary: time of the peak of Ψ₄ | 200.7 M at r = 30 | text: 203.9 ± 0.2 M "extracted at 40M"; figure files say r = 30, 201.05 | none found | no paper found that repeats or disputes 203.9 | text and figure do not agree: **shown**; r = 30 meant: **likely** |
| 15 | R1 binary: energy and angular momentum at infinity | 0.0362, 0.0371; 0.2554, 0.2367 | 3.52 %, Brügmann et al. Sec. VI.B | none found | no contradiction: the mass balance of our own run gives 0.0352 | **our own: shown** (the analysis; the length of our Ψ₄ tetrad) |
| 16 | Superradiance: growth rate Mω_I (passed, 4.7 % low) | 2.257·10⁻⁴, 2.259·10⁻⁴ | 2.36943·10⁻⁴, Dolan 2018 Table I (v1 and v2 the same) | none found | East 2017 Table I: 2.36·10⁻⁴, extrapolated 2.31·10⁻⁴ | Dolan's value confirmed; the difference is **ours: likely** |

Papers: **H21** Helfer et al., arXiv:2108.11995, CQG 39, 074001. **E23** Evstafyeva et al., arXiv:2212.08023, CQG 40, 085009. **S17** Sanchis-Gual et al., arXiv:1702.04532, PRD 95, 104028. **W26** Wen et al., arXiv:2605.30548, PRD 114, 083023.
**D18** Daverio, Dirian & Mitsou, arXiv:1810.12346 (no journal version found). **CH12** Cao & Hilditch, arXiv:1111.2177, PRD 85, 124032. **B08** Babiuc et al., arXiv:0709.3559. **C23** Cook et al., arXiv:2311.04989, ApJS 277, 3.

Not in the list, because no published number is in doubt: the magnetised star at rest, moving excision, the first criterion at null infinity, the two merger failures of W26 (G2 passes in time on the finer grid; G4 depends on row 5).
Not judged yet: the head-on collisions of black holes (Sperhake et al. 2011) and boson stars (H21 Fig. 6). Superseded: the scalar-induced waves (Ning et al., arXiv:2612.13329, only v1; the difference was an error of ours and the later comparison at N = 1024 passed).

## Where errata were searched, and what that is worth

- **INSPIRE** (`publication_info`, material "erratum"): the fifteen source papers; none has one. Control: the query does find errata for other papers.
- **APS abstract pages:** S17, W26, CH12, Font et al. 2002, Thierfelder et al. 2011, Brügmann et al. 2008, Dolan 2018, Bernuzzi et al. 2014: the word erratum does not occur. Control: a paper that has an erratum (PRD 84, 124001) names it on this page.
- **arXiv:** comments fields and all versions. H21, S17, D18, CH12, C23, Font et al. and Brügmann et al. have one version only.
- **Crossref:** no `updated-by`, `update-to` or relation for any DOI, and no title "Erratum: …". **Weak evidence:** a control paper that has an erratum shows no such entry either.
- **IOP and AAS pages** (H21, E23, C23): the page returned was not the article. **Not read**; for these three, INSPIRE and arXiv are the only evidence.
- Journal texts were not compared with the arXiv texts: they were not accessible.
- **Citing papers:** full-text search in INSPIRE among papers that cite each source for the printed numbers and for "typo" and "misprint". It covers papers on arXiv; theses are mostly missing.

## Details

### 1. S-170, the solitonic boson star

*Conventions.* H21, E23 and ours have the same action (φ complex, kinetic term ½|∇φ|²), V = μ²|φ|²(1 − 2|φ|²/σ₀²)² with √G σ₀ = 0.2, A = √G|φ| at the centre, M in units 1/(Gμ). Nothing to convert.

| Paper | S-170 M, ω | S-160 | S-147 | S-100 |
|---|---|---|---|---|
| ours (two independent solutions) | 0.713056, 0.439161 | 0.536569, 0.537495 | 0.360833, 0.678010 | 0.269924, 0.850586 |
| H21 Table 1 | 0.713, 0.439 | – | – | – |
| E23 Table 1 | 0.7134, 0.4392 | 0.5368, 0.5375 | 0.3606, 0.6784 | 0.2701, 0.8506 |
| Ning et al. 2026, arXiv:2604.15240, table of models | 0.7134, 0.4392 | – | 0.3609, 0.6780 | 0.2700, 0.8506 |
| Evstafyeva et al. 2026, arXiv:2604.25582, table of models | 0.713, 0.439 | 0.537, 0.537 | 0.361, 0.678 | – |
| Marks et al., arXiv:2508.11757 and 2609.30021 | 0.713 | – | – | – |
| Damour et al., arXiv:2512.00945 | 0.713, 0.439 | – | – | – |

- Ning et al.'s values for S-147 differ from E23's in the last digits and are nearer to ours (ω = 0.6780 is ours to the digit).
- Ning et al. define 𝒞 = M/r₉₉ and print r₉₉ = 3.3224, 𝒞 = 0.2146 for S-170. The product is **0.7130** (0.7128 to 0.7132 with rounding), not their printed 0.7134; 0.7134/3.3224 would print as 0.2147.
  For their other two stars the three numbers fit together. So 0.7134 may have been taken over from E23 (a guess).
- Marks et al.'s binding energy M − μQ = −0.334 agrees with ours: 0.713056 − 1.046978 = −0.3339.
- E23's four masses differ from ours by +0.0003, +0.0002, −0.0002, +0.0002: 0.04–0.07 %, far below the error of any evolution in that paper.

### 2, 3. The Proca stars PS1 and PS2

*Conventions.* S17 defines Q = (i/2)∫√−g(F̄^{tβ}A_β − c.c.) and tabulates μ²Q; PS3 agrees in M and Q (1.039, 1.065; ours 1.038579, 1.065213), so the normalisation is the same.

*Other papers.* Sanchis-Gual et al., arXiv:1806.07779, repeats M and Q of PS1–PS3 (same group). Shen et al., arXiv:1701.00192, Table I, prints 0.849, 1.036, 1.039 for the masses and no Q (two common authors).
In Herdeiro et al., arXiv:2605.13965, the pairs (0.95, 0.849), (0.90, 1.072) belong to *magnetic* ℓ = 1 stars, not to these. Santos et al. 2404.07257, Lopes 2609.12773, Mio & Alcubierre 2508.09081 (charged stars) and
Diez-Tejedor et al. 2606.13785 print no Q at ω = 0.95. **No independent published value of the charge was found.**

*The table's own trend* (our arithmetic; can be repeated with a pocket calculator). Equilibrium stars obey dM = ω dQ, so the binding energy is Q − M = ∫(1 − ω)dQ. In the Newtonian limit 1 − ω ∝ Q² (scaling symmetry
of the Schrödinger–Poisson system), so f = (Q − M)/(Q(1 − ω)) starts at 1/3 for ω → 1 and falls as the maximum mass is approached.

| | f from S17's digits (range by rounding) | f from ours |
|---|---|---|
| ω → 1 | 0.333 (theory) | 0.333 |
| PS1 | **0.347** (0.324–0.370) | 0.302 |
| PS2 | 0.254 (0.245–0.263) | 0.255 |
| PS3 | 0.163 (0.157–0.169) | 0.167 |

S17's PS1 lies above the limit it should fall from; PS2 and PS3 agree with ours. This speaks for a smaller charge of PS1. It is not a proof: the lowest value that rounding allows is just below 1/3, and that f falls monotonically is expected, not derived here.

### 4. H21's eq. 25

Einstein's equations in polar–areal gauge give Φ′ = (m + 4πr³p)/(r(r − 2m)); H21 prints the pressure term as 2πr(η² + ω²e^{−2Φ}A² − V), without 1/(1 − 2m/r). Atteneder et al. 2023, whose appendix opens "we fix a typo from" H21, state that "a factor
r/(r − 2m) was missing in the second term". Solved as printed the equation gives M = 1.05 for S-170, with the factor H21's Table 1 comes out. The guide (`boson-stars.md`) may now cite Atteneder et al. for this.

### 5. The magnetised merger

W26, Sec. II, v1 and v2: A_φ = A_b R² max(P − P_cut, 0)², "P_cut is a parameter set to 0.4 max(P)", E_mag = ½∫u^t b²√−g d³x = 2.5·10⁴⁹ erg "and" B_max = 3.6·10¹⁶ G. v2 adds definitions of symbols and changes no number.

*Reading A: 0.04 was meant.* Ciolfi is an author of W26 and of the papers this field prescription is taken from here: Ciolfi et al. 2017 (arXiv:1701.08738) print P_cut = 0.04 max(p) with n_s = 2, and Ciolfi et al. 2019 (arXiv:1904.10222) use the same set-up.
E_mag at fixed geometry goes as B²; scaled to 3.6·10¹⁶ G, for the two stars together:

| Source | Cut-off | E_mag at 3.6·10¹⁶ G (10⁴⁹ erg) |
|---|---|---|
| W26 as printed | "0.4" | 2.5 |
| ours | 0.4 | 1.19 |
| ours | 0.04 | 2.5 |
| Ciolfi et al. 2017: 2 × 1.21·10⁴⁷ erg at ≈ 3·10¹⁵ G, APR4 | 0.04 | 3.5 |
| Ciolfi et al. 2019: 1.6·10⁴⁸ erg at ≈ 10¹⁶ G, APR4 | 0.04 | 2.1 |

The two older values rest on fields printed with one digit and on another table, hence their scatter; both are well above 1.19.
*Reading B: the cut-off is 0.4 and the energies differ by a factor 2* (for example a missing ½, or one star instead of two): our peak would be 5.21/√2 = 3.68·10¹⁶ G, printed 3.7 and not 3.6. Not excluded.
W26 uses 10⁻⁸ max(P) for its anti-aligned case. None of the six papers that cite W26 comments on the cut-off (full-text search). Only the authors can settle this.
Whatever the reading, our rerun with 0.04 still misses G2 and G4.

### 6, 8, 10, 11. Daverio, Dirian & Mitsou (D18)

*Θ.* D18's covariant equation is Gundlach et al.'s with the second parameter zero; its K equation has −(3 − 4s)κΘ, and s = 1 is "the redefinition K → K + 2Θ". If ∂_tΘ contains −xκΘ, the redefinition turns −3κΘ into (2x − 3)κΘ; the printed +κΘ at s = 1 requires **x = 2**.
The Θ equation prints −κΘ. CH12 has ½·2κ₁(2 + κ₂)Θ, Alic et al. (arXiv:1307.7391) κ₁(2 + κ₂)Θ: both 2κ₁ at κ₂ = 0. What their code used cannot be known from the paper.

*Expanding Gowdy.* D18: "the usual result that the run crashes at around T ≈ 30 crossing times". GRChombo (arXiv:1503.03436, Sec. on the Gowdy test, analytic gauge, σ = 0.05): "stable for approximately the first 30 crossing times" for BSSN and CCZ4.
B08 shows one second-order BSSN code that crashes at t = 13 for lack of dissipation, cured by dissipation and fourth order. CH12 avoid the crash with the puncture gauge. So two independent codes with a comparable set-up live about twice as long as ours.

*Gauge wave.* D18's text says that at "the highest resolution ρ = 1" the phase "reaches almost a full 2π at T = 1000"; its highest resolution is ρ = 4, and the curve for g_xx read from its figure gives 4.54 rad (ours 4.59). We compare with the figure.
CH12 find no crash for Z4c with harmonic lapse and κ₁ = 1, D18 a crash; CH12 use second-order stencils. Our survival is on CH12's side. No third paper with this scheme, amplitude and gauge was found.

*Collapsing Gowdy and robust stability.* GRChombo and CH12 also reach 1000 crossing times in the collapsing direction; neither prints the error of the metric in a form that decides between D18 and us.

### 7. The puncture gauge

CH12, Fig. 8 (caption): "γ_yy − 1 is plotted at times 0, 2, 6 and 14 … With puncture gauge and η = 2 the gauge wave is rapidly suppressed … With η = 0 the code crashes soon after t = 7.2." The gauge is ∂_tα = −2αK̂ + β·∂α, ∂_tβ = Γ̃ − ηβ + β·∂β: as in our plan.
For their wave along x the initial data have γ_yy = 1, so the axis or the label of the figure cannot be meant literally.
Daszuta et al. 2021 (arXiv:2101.08289, GR-Athena++, Z4c, same gauge, "crucial" η = 2) run to 1000 at A = 0.01 with second-order convergence, call the shifted case identical, and report no clean convergence at A = 0.1 in two dimensions. They show no lapse.
A comparison that can be judged: γ_xx of ours against CH12's Fig. 8, with a mark set on the metric.

### 9. The migration

Same star in all papers (K = 100, Γ = 2, ρ_c ≈ 8·10⁻³). Agreement with Font et al. or with each other is stated by Cordero-Carrión et al. 2009 (arXiv:0809.2325, spherical symmetry), Cheong et al. 2020 (arXiv:2001.05723) and Doulis et al. 2024 (arXiv:2401.04770), in words and curves, no table.
*Mass.* Thierfelder et al. (v3): 1–2 % lost through a boundary at 100 M☉. Cordero-Carrión et al.: "about 10 %" of the baryon mass, leaving faster than the escape speed, the same with the boundary twice as far out. Lam et al. 2025 (arXiv:2502.03223): "a small amount", up to 0.98c.
The published codes therefore differ from each other in the mass lost, but not, as far as they say, in the density's maxima. Our maxima are a quarter to a third lower.

### 12. The neutron-star merger

C23, Sec. 6.1: "ω₂₂ ≃ 1340 Hz for GR-Athena++ and BAM WENOZ and ω₂₂ ≃ 1360 Hz for BAM EFL"; the merger time is our reading of Fig. 19. No other paper that prints numbers for this data set (G2_I14vs14_D4R33_45km) was found by full-text search; Bernuzzi et al. 2014 evolve
other binaries. Nothing speaks against the published numbers.

### 14, 15. The R1 binary

Brügmann et al. 2008, Sec. VI.B: t_max "(extracted at 40M)" = 203.9 ± 0.2 M; the figure cited for it is made of the files `chi2-r30_4thorder` and `tMaxRad_BAMchi2_r30_mainPsi4`. See `orbiting-binary/results/README.md` for the four numbers. The text repeats 40M once more, in the estimate of when errors from the boundary arrive.
Energy: "in the r → ∞ limit the extracted energy is 3.52 %", with no unit; our mark 0.03506 is 3.52 % of the ADM mass 0.996, a conversion of ours that the paper does not print.

### 16. Superradiance

Dolan's Table I is a separated, mode-by-mode calculation. East 2017 (arXiv:1705.01544, Table I, time evolution, the same M μ = 0.4, m = 1, a = 0.99): 2.36·10⁻⁴ at low resolution, 2.31·10⁻⁴ extrapolated, stated truncation error ≲ 5 %. The two agree within that error; ours is 2.3 % below East's extrapolated value.

## Left for the next steps of D72

- Correct the statements listed under "What this says about our own statements" (not done here).
- Rerun when the code is solid: rows 7 (mark on the metric), 8, 9, 12.
- Candidates for a letter, in this order: W26 (row 5: which cut-off, which energy); S17 (row 2); E23 (row 1). H21's eq. 25 has been corrected in print by others.
