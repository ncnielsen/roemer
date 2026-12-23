# Numbers that differ from a paper's: errata and other papers

Decision D72: where our number differs from a published one and the paper's number may be the cause, look first for an erratum by the authors, then for other papers that
give or dispute the number. This file is that search (23 December 2026), followed by a survey of the tools the authors used, with the first cheap runs of them. Letters to authors come later.

**Rules of reading.** "The numbers differ" is all a row says by itself. Most differences are our own. Classes, always for the *cause named in the row*:
**shown** (follows from published text or algebra that anybody can repeat), **likely** (several independent signs, no proof), **open**.
Every number below was read in the paper's own source (arXiv TeX) unless marked otherwise.

## Result

1. **No erratum was found for any of the papers.** One correction by *others* exists: Atteneder et al. (arXiv:2311.16251, appendix "Construction of isolated boson stars in 1D")
   print the factor r/(r − 2m) that is missing in eq. 25 of Helfer et al. 2021. It is the same factor we had found.
2. No paper was found that disputes the value of any number in the list. For three numbers other published values, or the paper's own other numbers, are nearer to ours (rows 1, 2, 5).
3. Rows 7 to 16 are read as **our own** differences, or as undecided between us and the paper with no sign against the paper.

4. **GR-Athena++, run by us** (steps 1 and 2 below), behaves as our program in the puncture gauge, in both Gowdy waves and, once the algebraic constraints are imposed, in the noise test.
   In the Z4c gauge wave it does not, and the cause was found in ours: our Ricci tensor takes the evolved Γ̂^k in a term where the published Z4c takes the one computed from the metric.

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
| 1 | Solitonic boson star S-170 (σ₀ = 0.2, A = 0.17): μM | 0.713056 | **0.7134**, E23 Table 1 (v1, v2, v3 the same); 0.713, H21 Table 1 (v1, the only version) | none found | 0.713 in four more papers; 0.7134 in one, whose own compactness and radius give 0.7130 | 0.7134 is high in its last digits: **shown** as far as public programs can: two by E23's first author give 0.71305. H21 agrees with us |
| 2 | Proca star PS1 (ω = 0.95): μ²Q | 0.862250 | **0.864**, S17 Table I (v1, the only version) | none found | 0.864 again in one paper of the same group; no independent published value found | 0.864 is high by about 0.002: **likely** (trend of the table's own numbers; a public program by another group gives 0.86225) |
| 3 | PS2 (ω = 0.90): μM, μ²Q | 1.035375, 1.062473 | 1.036, 1.063, S17 Table I | none found | the same in papers sharing authors | **open**; 0.63 and 0.53 units of the last digit, no more than a table rounded up |
| 4 | H21 eq. 25 (Φ′), pressure term | with 1/(1 − 2m/r) | without it | none by the authors | corrected in arXiv:2311.16251; right form also in arXiv:2510.13988 eq. for α′/α | missing factor in print: **shown**. Its Table 1 was not computed with it |
| 5 | Magnetised merger: peak field for E_mag = 2.5·10⁴⁹ erg | 5.2·10¹⁶ G with P_cut = 0.4 max P; 3.6·10¹⁶ G with 0.04 | text: 0.4 max P **and** 3.6·10¹⁶ G, W26 Sec. II (v1 and v2 the same) | none found | 0.04 max P in two earlier papers with a common author; their E/B² favours 0.04 | text and numbers do not fit together in our set-up; cut-off 0.04 meant: **likely**; a factor 2 in the energy is not excluded |
| 6 | D18: damping of Θ | 2κ | evolution equation prints κ | none found | 2κ (κ₂ = 0) in arXiv:1307.7391 and CH12 | misses a factor 2 against the paper's own K equation: **shown** for the print, **open** for the code they ran |
| 7 | Gauge wave in the puncture gauge | lapse wave stays (A = 0.01), lapse → 0 (A = 0.1) | CH12 Fig. 8, Sec. IV D: γ_yy − 1 dies out | none found | arXiv:2101.08289: runs to 1000 with this gauge at A = 0.01; no clean convergence at A = 0.1 (two-dimensional). GR-Athena++, run by us: as ours | **open**; the published curve is of the metric; the lapse is mentioned only in words, in the conclusions |
| 8 | Expanding Gowdy: end | t = 14, 16, 17 | "around T ≈ 30", D18 Sec. 7 (curves end at 20 to 28 and later) | none found | GRChombo (arXiv:1503.03436): about 30, BSSN and CCZ4. One code in B08: t = 13, second order. GR-Athena++ with switches of ours: ends where ours ends | shared by a second program; follows from κα and the time step |
| 9 | Unstable star, migration: maxima of ρ_c | 0.32, 0.20, 0.17, 0.16; 0.82, 0.66, 0.66 ms | 0.42, 0.31, 0.26, 0.23; 0.84, 0.76, 0.75 ms (read from Font et al. Fig. 9, Thierfelder et al. Fig. 5) | none found | three more codes state agreement with these | **our own: likely** |
| 10 | Z4c gauge wave, A = 0.1, harmonic slicing | runs on; error 90 times smaller | D18: crashes; CH12: no crash | none found | the two papers differ from each other. GR-Athena++, run by us: no crash, error 16 times below D18, 6 times above ours | D18 has another system; **ours differs from the published Z4c in one term of the Ricci tensor: shown** (step 2) |
| 11 | Collapsing Gowdy, robust stability | Z4c error 2.2–2.6 times theirs; growth ×11 | D18 Figs. 22, 1, 2 | none found | none with a number for the same set-up. GR-Athena++ with switches of ours: 1.9–2.1 times theirs at ρ = 1 (ours 2.0–2.2) | Gowdy: another system than D18, shared by a second program. Growth: **our own, shown**, algebraic constraints not enforced; GR-Athena++ enforces them and grows ×2 |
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
Diez-Tejedor et al. 2606.13785 print no Q at ω = 0.95. **No independent published value of the charge was found**; a public program by another group gives ours (see "The authors' own tools").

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
CH12's conclusions say that the puncture gauge "rapidly pushes the lapse to a constant, and the shift to zero", but give no number or curve of it.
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

## The authors' own tools

D72, second step: before anybody writes to authors, the paper's case is run with the tool the authors used, in its latest version. This is the survey (23 December 2026), with the runs that take minutes already done.
Programs were read and run outside this repository; nothing of them is in it. "Not found" means: not named in the paper, and not found by searching GitHub, Bitbucket and Zenodo. Efforts are estimates, not measurements.

### Done: the boson stars (row 1)

E23 says that its single stars come from "a shooting algorithm" described in H21 and names no repository. Its first author has two public programs that solve these stars, and has published waveform files of the same stars in binaries. Which version made the table is not known.
Set-up: σ₀ = 0.2, μ = 1, amplitude A at the centre. Mass and frequency:

| Program | S-170 | S-160 | S-147 | S-100 |
|---|---|---|---|---|
| E23 Table 1 | **0.7134**, 0.4392 | **0.5368**, 0.5375 | **0.3606, 0.6784** | **0.2701**, 0.8506 |
| ours | 0.7130555, 0.4391611 | 0.5365687, 0.5374946 | 0.3608332, 0.6780100 | 0.2699238, 0.8505863 |
| (a) first author's 1D solver, gravity set to general relativity | 0.7130555, 0.4391611 | 0.5365687, 0.5374946 | 0.3608332, 0.6780100 | 0.2699238, 0.8505863 |
| (b) star solver in the first author's branch of GRChombo, 300 000 points, radius 1024 | 0.7130536, 0.4391612 | 0.5365670, 0.5374947 | 0.3608321, 0.6780101 | 0.2699231, 0.8505863 |
| (c) Marks' solver, 10 001 and 40 001 points to R = 100 | 0.7130555, 0.4391611 | 0.5365687, 0.5374946 | 0.3608332, 0.6780100 | 0.2699238, 0.8505863 |
| (d) mass in the authors' waveform files | 0.7134 | – | 0.3608331612 (GRChombo file) | – |

(c) also gives our charge 1.0469783, r₉₉ = 3.9723 and largest m/r = 0.22167 for S-170.

- **The authors' tools do not give the printed masses; they give ours.** For S-147 the authors' own later data file has our value to all seven digits, not the 0.3606 of the table.
- *Trace.* Solver (b) on coarse grids is off by amounts of the printed size and, except for S-160's mass, in the printed direction. Domain 512, spacing 0.063: 0.7134, 0.5364, 0.3607, 0.2700, frequencies 0.4391, 0.5379, 0.6783, 0.8506.
  None of the pairs of point number (5000 to 300 000) and radius (512 to 4096) that were tried gives all eight printed numbers. A coarse radial grid is therefore **possible, not shown**. The branch's example files use 300 000 points and four times the box length, which gives 0.71305 for S-170.
- Reading of row 1: a last-digit matter in E23's table, **shown** as far as the authors' public programs can show it. No statement of E23 depends on it.
- H21's own solver for these stars is not public as far as found; the first author's repository has the mini boson star and the Proca star only. H21's 0.713 agrees with ours anyway.

*Versions.* (a) `tamaraevst/boson_star_st_solver`, commit bf910a5e, 3 October 2023, MIT, C; `src/single_massless.c`, α₀ = β₀ = φ₀ = 0, 128 001 points to 300, threshold 10⁻¹⁴.
(b) `tamaraevst/GRChombo`, branch `boson_star`, commit 28ba6155, 14 May 2025, BSD-3, C++; class in `BosonStars_R/SingleStar`, called unchanged from a short driver of ours.
(c) `GarethAMarks/Spherical_BS_Evolver`, commit 9a755946, 4 December 2026, C++, no licence stated. (d) `tamaraevst/Boson-star-waveforms`, commit 0e1b0604, 19 May 2025, MIT. All built with g++/gcc -O2, no system packages.

### Done: the Proca stars (rows 2 and 3)

S17 solves the static stars "numerically" and names no program; none was found. The nearest public one is by the first author of H21, another group: `ThomasHelfer/BosonStar`, commit 43861826, 16 August 2022, MIT, Python.
This is an independent check, **weaker evidence** than the authors' own tool. The program prints no charge: Q was integrated from its profiles by us (the normalisation reproduces PS2's charge to all digits below).

| | S17 | this program, tolerance 10⁻¹¹ | ours |
|---|---|---|---|
| PS1, ω = 0.95: μM, μ²Q | 0.849, **0.864** | 0.8492253, **0.8622498** (outer radius 64) | 0.8492253, 0.8622498 |
| PS2, ω = 0.90: μM, μ²Q | 1.036, 1.063 | 1.0353745, 1.0624734 (outer radius 40) | 1.0353745, 1.0624734 |

- **0.864 is not reproduced.** A small outer radius raises Q, but M with it: radius 50 gives 0.84923, 0.86225; 40 gives 0.84936, 0.86238; 30 gives 0.858, 0.870. So a short grid does not give 0.849 together with 0.864.
- PS2 stays what it was: 1.035 and 1.062 against 1.036 and 1.063, as a table rounded up would have it.
- Only the authors can say more; their solver would be the first thing to ask for.

### Survey of the rest

"32 threads" is the Linux machine with 122 GB and one RTX 4090; "laptop" has 4 cores and 31 GB.

| Case | Authors' program | Public? Latest version, licence, language | Paper's own set-up public? | Can it run here? | What would be run, and what decides |
|---|---|---|---|---|---|
| Magnetised merger (row 5, W26) | IllinoisGRMHD with tabulated matter, in the Einstein Toolkit; FUKA initial data; THC_M1 neutrinos | Toolkit: yes, latest tag ET_2026_05. The version with tables: a public development repository (`leowerneck/Tabulated_EOS_IllinoisGRMHD`); not checked whether it is W26's. The program that integrates E_mag: not found | not found | the merger: no (finest spacing 177 m, M1). Field on the initial stars only: yes, 32 threads; 1–2 days of work, hours of computing | The toolkit's seeding on the FUKA stars with cut-off 0.4 and 0.04, peak field and energy at once. Ours confirmed → the paper's text and numbers do not fit; theirs → our integral is at fault. It **cannot** tell which cut-off was used: that is one line in their parameter file |
| D18: Gowdy, Z4c gauge wave, noise, Θ (rows 6, 8, 10, 11) | own code; the paper's source names the lattice library LATfield2 only in a macro | library: yes (`daverio/LATfield2`, July 2023, C++); the Einstein code: not found | no | the authors' code: no. Instead GR-Athena++: yes, laptop | see below; weaker evidence |
| CH12: gauge wave in the puncture gauge (row 7) | AMSS-NCKU | yes: `xiaoqu0000/NR-amssncku`, October 2026, LGPL-2.1, C++/Fortran/CUDA, needs MPI; Z4c included | no; no gauge-wave set-up found by file name, the documented use is black holes | builds on 32 threads, probably; the periodic test would have to be written into it: 2–4 days | γ_yy − 1 and **the lapse** at T = 0, 2, 6, 14, A = 0.1 and 0.01, η = 2. First do it with GR-Athena++ |
| Migration, star at rest (rows 9, 13) | Font et al.: early Cactus code; Thierfelder et al.: BAM | the Cactus code lives on as GRHydro in the Einstein Toolkit (public); BAM: no public source found | Font: no. The star is defined by four numbers | GRHydro: yes, 32 threads; 1–2 days for the toolkit, then hours to a day | maxima of ρ_c. Toolkit gives 0.42, 0.31 → ours is wrong, compare atmosphere and reconstruction; it gives ours → very unexpected |
| Neutron-star merger (row 12) | GR-Athena++ | **yes**: `computationalrelativity/gr-athena`, commit f534ca0f, 18 September 2026, BSD-3, C++ | initial data: yes (LORENE, public); parameter file: not found, a generator for LORENE binaries is included | coarse only, 32 threads; days of computing | merger time and frequency at our spacing. Same as ours at the same spacing → resolution, nothing to dispute |

**Found in the toolkit itself, for row 5.** The parameter file of the toolkit's thorn `Seed_Magnetic_Fields` (WVUThorns, commit 0f418f18) describes `P_cut` as "Typically set to 4% of the maximum initial pressure", and the thorn has the exponent n_s and the factor for the distance from the axis that W26's formula has (the plain radius squared, once A_x and A_y are turned into A_φ).
This is the seeding that belongs to the evolution code W26 names. W26 does not name the thorn. It is a further sign for 0.04; the reading stays **likely**.

**One tool for four rows: GR-Athena++.** It is public, and its generator `z4c_awa_tests.cpp` has robust stability, linear waves, gauge waves (plain, shifted, two-dimensional) and the polarised Gowdy wave, for Z4c, with the lapse and shift coefficients as parameters. It is also the code of row 12, and by the group of arXiv:2101.08289 (row 7).
For rows 7, 8, 10 and 11 it is an independent code and not the authors': if it agrees with the papers, we trace our difference; if it agrees with us, the authors of D18 and CH12 can be asked with two codes in hand.
Not checked yet: which packages it needs here, and whether the expanding Gowdy direction is ready to use (the default start time is that of the collapsing one). GRChombo's public version has no Gowdy or gauge-wave example.

### Order recommended

1. Boson stars, Proca stars: done.
2. GR-Athena++, gauge wave in the puncture gauge, A = 0.01 and 0.1 (row 7). About half a day of work including the build, minutes of computing. It also settles our own sentence about the lapse.
3. The same build: Z4c gauge wave at A = 0.1 with harmonic slicing, expanding and collapsing Gowdy, noise (rows 8, 10, 11). Half a day to a day.
4. Einstein Toolkit: migration and star at rest (rows 9, 13); then, with the same build, the field on the merger's initial stars (row 5).
5. The coarse neutron-star merger with GR-Athena++ (row 12), only if our own resolution study leaves the question open.
6. AMSS-NCKU itself (row 7) only if step 2 disagrees with the paper.

### Plan for GR-Athena++, step 1: the gauge wave in the puncture gauge (written before any run)

Program: `computationalrelativity/gr-athena`, commit f534ca0f, 18 September 2026 (newer than its last tag, 2602.18290). An independent program, not CH12's.

*Read in its source, before running.* Z4c with ∂_tα = β∂α − 2αK̂, ∂_tβ = Γ̂ − ηβ + β∂β: the same gauge as ours and CH12's. Θ is damped at 2κα and Γ̂ at 2κα (as CH12 and ours). det γ̃ = 1 and tr Ã = 0 are imposed. The initial data are γ_xx = 1 − A sin 2πx and α = √γ_xx, as ours.
Set-up: domain of length 1, 50ρ points, fourth order (three ghost points), RK4, Courant factor 0.25, its dissipation parameter 0.02, κ = 0, η = 2.

*Reason for the predictions.* `ten-checks/DIAGNOSIS.md` (branch `diag/puncture-gauge-gowdy-0.15`): in these equations the lapse is a wave of speed √2 without damping; a spectral solution made without the solver gives the reference numbers.

| | Prediction | It fails if |
|---|---|---|
| G1. A = 0.01, ρ = 1, 2 to T = 1000, ρ = 4 as far as time allows | the lapse wave stays: (max α − min α)/2 between 0.005 and 0.010 at every T from 10 on, at ρ = 2 and 4 (diagnosis: ±0.0070) | the range falls below half of the first range at ρ = 2 or 4 |
| G2. A = 0.01, metric | the largest abs(γ̃_yy − 1) between 0.004 and 0.009 from T = 10 on (linear theory 0.0060) | it falls below 0.003 |
| G3. A = 0.1, ρ = 2, 4 | the wave stays, about ±0.055 in the lapse, to T = 60, then steepens; the lapse collapses (minimum below 0.5) or the run ends between T = 100 and 200 | the lapse goes to a constant, or the run goes on to T = 300 with a lapse between 0.9 and 1.1 |
| G4. A = 0.1, one change at a time: η = 0 and no shift at all | the same smallest and largest lapse to truncation error up to T = 40 | they differ by more than 0.005 at ρ = 4 |

If G1 to G4 hold, two programs and a spectral solution agree, and CH12's figure stays unexplained. If the lapse goes to a constant, one setting after another is switched in *its* run until the one that does it is found.

**Changes of the set-up, made after the first timing and before any result at A = 0.1 or beyond T = 2:** cell-centred points (a sixth to a third cheaper than the vertex-centred default; points shifted by half a cell), Courant factor 0.5, with one run at 0.25 to T = 40 as a check.
At A = 0.01 ρ = 2 goes to T = 300 only, ρ = 1 to 1000; ρ = 4 is not run. The program does 40 to 80 microseconds of work per point and step on this busy laptop.

### Results of step 1: GR-Athena++ behaves as our program

The lapse wave **does not die out**, at either amplitude, so there was no term or setting to trace. Smallest and largest lapse on the slice minus the spectral solution (taken at the same points and times):

| A = 0.1 | GR-Athena++, ρ = 2 | ours, ρ = 2 | GR-Athena++, ρ = 4 | ours, ρ = 4 |
|---|---|---|---|---|
| T = 20 | +4.2·10⁻⁵, +4.8·10⁻⁶ | −1.4·10⁻⁵, −1.1·10⁻⁵ | +8.1·10⁻⁶, +6.1·10⁻⁶ | −2.1·10⁻⁶, −4.7·10⁻⁶ |
| T = 40 | +3.8·10⁻⁴, −2.9·10⁻⁴ | +4.6·10⁻⁴, −4.7·10⁻⁴ | −1.8·10⁻⁵, +3.2·10⁻⁵ | +2.4·10⁻⁵, −3.4·10⁻⁵ |
| T = 60 | −2.5·10⁻³, +3.8·10⁻³ | −2.6·10⁻³, +3.8·10⁻³ | −3.5·10⁻⁵, +9.0·10⁻⁵ | −2.1·10⁻⁴, +2.5·10⁻⁴ |
| T = 80 | +1.3·10⁻², −1.5·10⁻² | +1.3·10⁻², −1.4·10⁻² | +1.7·10⁻³, −1.7·10⁻³ | +1.9·10⁻³, −1.9·10⁻³ |
| T = 100 | −6.0·10⁻³, −2.7·10⁻³ | −1.2·10⁻², +1.2·10⁻³ | −1.5·10⁻², +1.7·10⁻² | −1.5·10⁻², +1.6·10⁻² |

(In each cell: minimum, maximum. The numbers of ours are those of `ten-checks/DIAGNOSIS.md`, Courant factor 0.25. Output times of GR-Athena++ differ from the round ones by up to 0.005.)

| A = 0.01 | GR-Athena++ | ours |
|---|---|---|
| ρ = 2, T = 300: lapse; γ̃_yy − 1 | 0.99290 to 1.00703; −0.0057 to 0.0057 | 0.99290 to 1.00703; −0.0057 to 0.0057 |
| ρ = 1, T = 1000: lapse; γ̃_yy − 1 | 0.98792 to 1.00167; −0.0122 to −0.0013 | 0.98780 to 1.00117; −0.0107 to 0.0012 |

| | Result | Prediction |
|---|---|---|
| G1 | ρ = 2, T = 10 to 300: half range of the lapse 0.0050 to 0.0071 | **held** as far as run; ρ = 2 beyond T = 300 and ρ = 4 not run |
| G2 | ρ = 2: largest abs(γ̃_yy − 1) 0.0043 to 0.0060. ρ = 1: up to 0.0122, above the predicted 0.009, because the mean drifts, as in ours | **held** at ρ = 2; the upper limit was **missed** at ρ = 1. It never falls below 0.0042 |
| G3 | ρ = 2: the wave stays to T = 60; lapse below 0.5 from T = 138 (ρ = 1: 133), 10⁻⁷ at T = 200. ρ = 4 follows the spectral solution to 10⁻⁴ until T = 70 | **held** at ρ = 2; ρ = 4 was run to T = 100 only, before any collapse |
| G4, no shift | same lapse to 4·10⁻⁴ up to T = 40, at ρ = 2 | **held** at ρ = 2; ρ = 4 not run |
| G4, η = 0 | the run ends (not a number) between T = 12 and 13; ours ended by T = 16 | **missed**: I had predicted that it lives to T = 40 |

Courant factor 0.25 instead of 0.5 changes the lapse by at most 2·10⁻⁴ up to T = 40.

*What this says.* Two finite-difference programs written apart from each other, and a spectral solution without constraints or shift, agree: with these gauge equations the lapse wave stays; at A = 0.1 it steepens, and the collapse near T = 130 to 140 comes in both programs at these grids.
The collapse is not in the spectral solution (lapse 0.93 to 1.07 up to T = 120): it comes after the grids can no longer hold the steepened wave, in both programs, and is not a property of the exact solution.
This is strong support for our program, and for the diagnosis that our check was wrong. It does not explain CH12's Fig. 8: their curves and ours differ, and what damps the wave in their runs is **open**.
Both programs were run at fourth order with our settings; CH12's second-order set-up was copied in our program only. The tool left is AMSS-NCKU itself (step 6 of the order above), and its case has now come: GR-Athena++ differs from the paper.

*Build.* GSL 2.8 built beside it; HDF5 left out through an empty stand-in header, since the program includes `hdf5.h` even when HDF5 is off; no line of its source changed. Compiler g++ 16.2, options `-z -z_cc --nghost=3`.

### Plan for GR-Athena++, step 2 (written before any of its runs)

*Read in its source.* Its Z4c is CH12's: Θ damped at 2κα, **Γ̂ damped at 2κα**, both with the lapse; tr Ã and det γ̃ imposed after every substep. It is therefore not D18's "Z4c" (Θ only).
Its Gowdy data are written for the expanding direction with α = √γ/t; the lapse then has to follow √γ/t, which its gauge options do not contain, and the collapsing direction needs the other sign of K and the lapse constant of the standard test.
Both are switches we have to add to our copy of the program, from the formulas.

| | Prediction | It fails if |
|---|---|---|
| G5. Gauge wave, A = 0.1, harmonic slicing, no shift, κ = 1, ρ = 1, 2 | goes on past the times at which D18's Z4c-d ends (161, 211), as ours does; at ρ = 2 the error at T = 50 is nearer to ours (1.8·10⁻⁴) than to D18's (1.5·10⁻²) | it ends before, or its error is nearer to D18's |
| G6. The same without the damping of Γ̂ | ends early (ours: T = 43 at ρ = 1, 54 at ρ = 2) | it lives past T = 100 |
| G7. Expanding Gowdy, κ = 1 | ends when 2κα Δt passes 2.785: t of about 14 (ρ = 1), 15 (ρ = 2) at Courant factor 0.25; with κ/α it goes past t = 28 | the end does not follow the time step, or κ/α does not move it |
| G8. Collapsing Gowdy, κ = 1, ρ = 1 | largest error 1.5 to 3 times D18's Z4c-d, and 1.0 to 1.6 times without the damping of Γ̂ | outside these ranges |
| G9. Noise, harmonic slicing, no shift, no damping | because the algebraic constraints are imposed, the error grows less than ×3 from T = 500 to 1000 (ours, without that: ×11) | it grows more than ×3 |

**Set-up of step 2, fixed before its runs** (seen so far: only the first two crossing times of the gauge wave, a test of the script).
Cell-centred points, fourth order, RK4, Courant factor 0.25 (noise: 0.5, as ours); dissipation as D18: σ = 1 (gauge wave), 0.05 (Gowdy), 0 (noise). Errors: largest over the line, against the exact solution at the true output time; g_xx is along the wave.

- *G5 and G9 are run with the published program.* G5 to T = 300 (ρ = 1) and 250 (ρ = 2).
- *G9:* the program puts noise into the shift too, and a shift that is kept fixed stretches the metric at a constant rate. So two runs at ρ = 1: (a) with the damping of the shift at η = 100 and no other shift term, which removes that noise within T = 0.1 (**this run decides**); (b) with the shift kept as it is, reported only: I expect growth in proportion to T (×2). Its noise also varies across the line; ours does not.
- *G6, G7, G8 are run with a switched copy, which is no longer the published program.* It is the same source with four switches of ours, all off by default: κ/α instead of κ; no damping of Γ̂; α = √g_xx after every substep (expanding Gowdy, as D18); other sign of K and α = c√γ at the start (collapsing Gowdy).
  Check of the copy: with all switches off it must repeat the published program digit for digit. "Γ̂ damping" and "κ" in the tables are the program's: Θ at 2κα, Γ̂ at 2κα, K̂ gains +καΘ.
- *G7* also at Courant factor 0.125. If the end of G7 follows the limit, halving the step moves it by about +1.4 (ours: +1.35 at ρ = 1).
- *Changed after the first try of G7* (all four expanding runs stopped at t = 1.8 to 3, earlier with a smaller step or more points; at ρ = 2 the error was 2·10⁻⁶ until just before): the lapse √g_xx answers only to waves along x, but this program has four points in y and z too, where rounding can grow. I suspect the set-up, not the scheme.
  A fifth switch, in a second copy, repeats one line of points across y and z after every substep, so that the run is one-dimensional as ours. The predictions stay as they are. If the runs still stop before t = 4, the suspicion is wrong.

### Results of step 2

**These Gowdy runs are of the switched copy, not of the published GR-Athena++.** With all switches off the copy repeats the published program digit for digit (gauge wave, two crossing times).

**G7, expanding Gowdy, held.** Θ and Γ̂ damped at 2κα, K̂ gains +καΘ, κ = 1; output every 0.05. The first runs, with points in y and z free, stopped at t = 1.8 to 3; with one line copied across they do not, so the suspicion about the set-up was right.

| | 2κα Δt = 2.785 passed at t | last finite output: GR-Athena++, switched | ours |
|---|---|---|---|
| ρ = 1, Courant factor 0.25 | 13.5 | 13.8 | 13.8 |
| ρ = 1, 0.125 | 14.95 | 15.15 | 15.15 |
| ρ = 2, 0.25 | 14.95 | 15.15 | 15.15 |
| ρ = 1, κ/α | never | runs to the planned end, t = 40 | 37 |
| ρ = 2, κ/α | never | runs to the planned end, t = 40 | 37 |

| error of g_xx | t = 5 | t = 10 | t = 12 |
|---|---|---|---|
| ρ = 1: GR-Athena++, switched; ours | 0.0321; 0.0311 | 5.19; 4.78 | 35; 30 |
| ρ = 2: GR-Athena++, switched; ours | 0.00188; 0.00216 | 0.230; 0.331 | 1.07; 2.08 |

With κ/α the relative error of g_xx passes a half at t = 27 (ρ = 1) and 32 (ρ = 2), so the last part of those runs is wrong, though finite.

**G5, Z4c gauge wave, A = 0.1, harmonic slicing, κ = 1 (the published program): held.** It does not end by T = 300 (ρ = 1) or 250 (ρ = 2), the ends planned; D18's Z4c-d ends at 161 and 211. Θ and Γ̂ damped at 2κα.

| error of g_tt at T = 50 | ρ = 1 | ρ = 2 |
|---|---|---|
| D18, Z4c-d | 0.241 | 0.0154 |
| GR-Athena++ | 0.0150 | 9.5·10⁻⁴ |
| ours (error of g_xx = g_tt in the exact solution) | 0.0024 | 1.6·10⁻⁴ |

It is 16 times below D18's and 6 times above ours. The factor 6 is explained below.

**G6, the same without the damping of Γ̂ (switched copy): missed.** I had predicted an end near T = 43 and 54, as ours. It is finite at T = 100 at both ρ, and at ρ = 1 at T = 200, though wrong by then (lapse 0.10 to 0.13). The cause was found: G10 to G12 below.

**G8, collapsing Gowdy, κ = 1, ρ = 1 (switched copy): held.** Largest error of g_xx divided by D18's Z4c-d, whole run and after T = 900:

| | GR-Athena++, switched | ours |
|---|---|---|
| Γ̂ damped at 2κα | 1.94; 2.10 | 1.98; 2.21 |
| Γ̂ not damped | 1.25; 1.17 | 1.23; 1.34 |

So the factor 2 against D18's curves belongs to this form of Z4c, which damps Γ̂, and not to our program.

**G9, noise, harmonic slicing, no damping, ρ = 1 (the published program): held.** The algebraic constraints are imposed after every substep.

| largest error of g_xx | T = 500 | T = 1000 | ratio |
|---|---|---|---|
| GR-Athena++, noise of the shift damped away (decides) | 1.56·10⁻⁸ | 3.10·10⁻⁸ | 1.99 |
| ours, the constraints imposed | 1.36·10⁻⁸ | 2.70·10⁻⁸ | 1.99 |
| ours, as it is | 1.52·10⁻⁷ | 1.62·10⁻⁶ | 10.7 |

The second run, with the noise in the shift kept fixed, grows ×16 (to 0.044): I had expected ×2 and was wrong. It was reported only, and we have no run of ours like it.

**A cause to test, written before its runs.** Seen: without the damping of Γ̂ the switched copy still lives at T = 100, where ours ends at T = 43 and 54, and with that damping its error at T = 50 is 5 to 8 times ours. So G6 is missed.
Reading both right-hand sides, term by term, for the undifferentiated Γ^k in the conformal Ricci tensor (Γ^k Γ̃_(ij)k): ours takes the **evolved** Γ̂^k, GR-Athena++ takes the one **computed from the metric**. The two are equal only while the constraint holds.
One change in each program, A = 0.1, harmonic slicing, κ = 1, ρ = 1:

| | Prediction | It fails if |
|---|---|---|
| G10. Ours with Γ^k from the metric there, no damping of Γ̂ | lives past T = 100; error of g_xx at T = 50 within 30 % of 0.0109 | it ends before T = 100 |
| G11. The switched copy with the evolved Γ̂^k there, no damping of Γ̂ | ends at T = 41 to 45, as ours | it lives past T = 60 |
| G12. The same two changes with the damping on | the errors at T = 50 change places: ours becomes about 0.0178, theirs about 0.0021 (each within 30 %) | either stays within 30 % of its old value |

**G10 to G12: all three held. The cause is shown in both programs.** A = 0.1, κ = 1; error of g_xx:

| | Γ^k in the Ricci tensor | ρ = 1: T = 50 | end | ρ = 2: T = 50 |
|---|---|---|---|---|
| *Γ̂ not damped* | | | | |
| ours, as it is | evolved | – | T = 43 | – (T = 54) |
| GR-Athena++, switched (G11) | evolved | – | T = 43 | not run |
| ours, changed (G10) | from the metric | 0.0104 | past 200 | 5.6·10⁻⁴ |
| GR-Athena++, switched | from the metric | 0.0109 | past 200 | 6.1·10⁻⁴ |
| *Γ̂ damped at 2κα* | | | | |
| ours, as it is | evolved | 0.00236 | past 300 | 1.6·10⁻⁴ |
| GR-Athena++, switched (G12) | evolved | 0.00257 | not run past 50 | not run |
| ours, changed (G12) | from the metric | 0.0176 | past 300 | 1.10·10⁻³ |
| GR-Athena++, published | from the metric | 0.0178 | past 300 | 1.13·10⁻³ |

Two other suspects were run first, on GR-Athena++ at ρ = 1, and do not matter: one line of points only (0.0178), slicing by K instead of K̂ (0.0172).

*What the papers print.* Bernuzzi & Hilditch 2010 (arXiv:0912.2920), Cao & Hilditch 2012 (arXiv:1111.2177) and Hilditch et al. 2013 (arXiv:1212.2901) all have Γ̃_d^k, **from the metric**, in this term (read in the arXiv sources). Our solver has Γ̂^k there for Z4c, and says so in its comment; for BSSN it already takes Γ̃_d^k.
So **our Z4c is not exactly the published one**. The two differ only by a constraint term without derivatives of Γ. It is not a matter of "right" against "wrong" in the limit: both converge to the same solution.

*What it does to our own numbers* (our program, one change, in a diagnosis copy outside the repository; the solver is not touched):

| | as it is | Γ from the metric |
|---|---|---|
| Z4c gauge wave, κ = 1, T = 50, ρ = 1 / 2 | 0.0024 / 1.6·10⁻⁴ | 0.0176 / 1.1·10⁻³ |
| the same, Γ̂ not damped | ends at 43 / 54 | past 200 / past 100 (the ends planned) |
| collapsing Gowdy against D18, ρ = 1 / 2, whole run | 1.98 / 2.36 | 1.98 / 2.37 |
| expanding Gowdy, end, ρ = 1 | 13.8 | 13.8 |
| expanding Gowdy, error at t = 12, ρ = 1 / 2 | 30 / 2.08 | 42 / 2.91 |

Not run: black holes, stars, the puncture gauge with this change.
**For the Author to decide:** take the published term, or keep ours and say in the guide that it differs. Taking it makes these errors larger, but the scheme then no longer depends on the damping of Γ̂ to survive the gauge wave, and it is the one the papers analysed. It would change the numbers of every Z4c run.

*Left open.* GR-Athena++ (switched) has a smaller error in the expanding Gowdy wave at ρ = 2 than ours (1.07 against 2.08 at t = 12); the Ricci term does not explain it. D18's larger error in the gauge wave belongs to another system (`ten-checks/DIAGNOSIS.md`).

## Left for the next steps of D72

- Correct the statements listed under "What this says about our own statements" (not done here).
- Rerun when the code is solid: rows 7 (mark on the metric), 8, 9, 12.
- Run the authors' tools, or the nearest public ones, in the order given above.
- Only then letters. Candidates, in this order: W26 (row 5: which cut-off, which energy; no run can settle it); S17 (row 2); E23 (row 1: their public programs give our masses). H21's eq. 25 has been corrected in print by others.
