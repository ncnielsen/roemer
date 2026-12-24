# Why the merger misses its mark: what the existing runs and the papers show

23 December 2026. Plan, predictions and amendments: `PLAN.md` (committed before each step). **Soft check 7 stays failed; no mark moves.** Everything here is diagnosis.
Tools: `tools/orbits.py` (the tables), `tools/cook_curves.py` (the published curves), `tools/judge_low.py` (the runs of part D). Published curves: `cook_curves.json`, from the vector drawings in the source of
Cook et al. 2023 (arXiv:2311.04989), Figs. 18 and 19.

## In short
- **Shown.** The merger time does not depend on how it is measured (0.03 ms at most). The three old runs follow the same orbit until t = 200, then part steadily because they lose orbital angular momentum at different rates; it is not the wave emission, which differs about ten times less. Dissipation, the
  stars' boxes merging, and the lost rest mass are not the cause.
- **Likely, not shown.** The error comes mostly from the *outer* levels' spacing, which the old N = 96 had coarsest. Then the old times are in no order because the grids were not, and the clean series should converge to 7.80 to 7.86 ms at N = 128. The test runs are under way (part D).
- **The frequency mark is weaker than it looks.** The frequency at the peak of |h| depends on the extraction radius by 13 to 28 Hz between r = 200 and 400 and by 44 to 59 Hz between 100 and 400; the paper does not say which radius it used for this binary.
- **The next N = 64 run will most likely fail 7b again** (1297 Hz, mark 1340 ± 20), and with it the check, whatever N = 96 and 128 give.

## A. Do both sides measure the same thing?
**The time: yes.** From the drawing: GR-Athena++ 7.285, 7.643, 7.732 ms at N = 64, 96, 128, BAM (WENO-Z) 7.827, BAM (entropy-limited) 8.479; the pixel reading used for the marks is right to 0.004 ms. Same definition (peak of |h₂₂|), same r* (areal radius from the isotropic one).

| Our merger time, ms (frequency, Hz) | N = 64 (0.9.3) | N = 96 | N = 128 |
|---|---|---|---|
| fixed method (r = 400) | 7.984 (1297) | 8.065 (1301) | 7.918 (1336) |
| r = 300 | 7.986 (1305) | 8.069 (1311) | 7.913 (1335) |
| r = 200 | 7.987 (1313) | 8.082 (1329) | 7.919 (1349) |
| r = 100 | 7.999 (1347) | 8.090 (1360) | 7.926 (1380) |
| cut-off 0.5 / 1.0 instead of 0.75 | 8.010 (1325) / 7.990 (1304) | 8.078 (1319) / 8.066 (1303) | 7.909 (1332) / 7.910 (1328) |
| mass 3.030 in r* / coordinate radius in r* | −0.001 / +0.015 | −0.001 / +0.015 | −0.001 / +0.015 |

**The frequency: not certain.** The drawing gives M ω₂₂ = 0.1254 (GR-Athena++, N = 64), 0.1255 (BAM), 0.1281 (entropy-limited) where the merger line crosses the curve: 1337, 1339, 1366 Hz with M = 3.0297, which confirms the text's 1340 and 1360 and the mass we use. But |h| stays within 0.2 % of its peak for ± 0.047 ms, in which
the frequency rises by 75 Hz, so a small tilt of the amplitude moves the number. *My prediction in the plan (no definition moves it by more than 15 Hz) was wrong.* Half a millisecond before the merger, where nothing depends on the peak, ours are 1029 to 1051 Hz and theirs 1044 to 1063.

**An offset between the codes.** At equal retarded time the published waves lag ours by 0.14 to 0.16 rad already at 1.5 ms, all three alike: about 0.04 ms, half the mark's width. Not explained (extraction radius, first relaxation of the gauge).

**How firm is 7.80?** It is GR-Athena++'s limit at third order; at second order, which the paper finds for the phase, the same three times give 7.85. Codes at a spacing near ours scatter from 7.28 to 8.48 ms. BAM's older series of the same data (Thierfelder et al. 2011, arXiv:1104.4751,
sec. VI) gives 7.12, 7.32, 7.47, 7.59 ms at 460 to 230 m, still rising: 7.78 (second order) to 8.03 (first order). So the mark is in the right place, and knows its own centre to about 0.05 ms.

## B. When and how do the runs part?
Against N = 128 (tracked centres; 0.9.3's N = 64):

| t | 96 | 192 | 288 | 384 | 480 | 576 | 768 | 960 | 1152 |
|---|---|---|---|---|---|---|---|---|---|
| separation, N = 64, 10⁻³ | −2.4 | −2.2 | 22 | 68 | 127 | 163 | 191 | 210 | 304 |
| separation, N = 96, 10⁻³ | 1.3 | 2.3 | 27 | 78 | 147 | 220 | 313 | 304 | 294 |
| r²ω, N = 64, 10⁻⁴ | 3.0 | −0.2 | 9.7 | 13 | 22 | 30 | 43 | 55 | 77 |
| r²ω, N = 96, 10⁻⁴ | 0.2 | 0.1 | 12 | 17 | 31 | 41 | 62 | 70 | 77 |

- The phases agree to 0.0007 rad until t = 200. A small steady torque shows in the separation only after a good part of a radial period, so it may be there from the start. **No kink** where the stars' boxes merge (t = 96, 426, 432).
- N = 64 and 96 keep 0.4 and 0.6 % more r²ω than N = 128 by t = 900, about 0.03 to 0.05 of the angular momentum of 8.8. The waves carry away 0.330 to 0.340 by u = 1000 in all three, a difference of 0.005 to 0.010. (r²ω is a coordinate quantity; the gauge is the same in all three.) So most of it is numerical.
- Binding energy against angular momentum: our curves lie between GR-Athena++'s and the entropy-limited BAM's to 1 % up to j = 3.55. The dynamics is the same, the *rate* along it is not.
- **Against the published runs**, GW phase in rad relative to our N = 128, all aligned at 1.5 ms:

| u, ms | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| ours, N = 64 / 96 | −0.04 / −0.06 | −0.08 / −0.12 | −0.13 / −0.19 | −0.21 / −0.27 | −0.31 / −0.40 |
| BAM WENO-Z | 0.02 | 0.04 | 0.08 | 0.11 | 0.20 |
| GR-Athena++ N = 64 / 128 | 0.09 / 0.04 | 0.22 / 0.11 | 0.40 / 0.18 | 0.69 / 0.28 | 1.48 / 0.54 |
| GR-Athena++, limit at order 2 / 3 | 0.03 / 0.04 | 0.07 / 0.09 | 0.10 / 0.14 | 0.14 / 0.22 | 0.22 / 0.40 |
| ours, limit by hypothesis E at order 3 / 4 | 0.04 / 0.03 | 0.09 / 0.06 | 0.14 / 0.09 | 0.20 / 0.13 | 0.29 / 0.19 |

Our errors make the binary merge late, theirs early; the two limits agree through the whole inspiral.

## C. What is excluded, and what is left

| Candidate | Finding | Verdict |
|---|---|---|
| Extraction, definitions, record end | 0.03 ms at most | excluded for the time, open for the frequency |
| Dissipation 0.1 against 0.5 | +0.03 ms at r = 400, 0.00 at 200 to 300; same orbit to 0.001 rad at t = 1000 | excluded (tested at N = 64) |
| Lost rest mass (failed recoveries) | with it 8.008, without 7.984 ms: a loss *delays*. N = 128 lost most and merged first | excluded as the cause of the disorder; N = 128 without it would come about 0.02 to 0.04 ms earlier |
| Rest mass of the data on the grid | too small by 6.1, 2.7, 1.5 × 10⁻⁴: h² (centre values taken as cell means) | converges; too small at N = 128 |
| Stars expanding | the mean ρ_max settles 2.2, 0.9, 0.4 % below the data's 9.569 × 10⁻⁴ within the first oscillations (h²), then falls by 0.5 to 0.9 % per 1000, most at N = 128, which is ahead in its orbit. Larger stars merge *earlier* | wrong sign for a late merger |
| Boxes merging at t = 96 / 432 / 426 | no kink | excluded |
| Time step (`bns_expB_cfl0125`) | the run starts at t = 1722, after the merger | says nothing |
| Shift damping η (0.25; GR-Athena++ 0.67) | in BAM larger η merges earlier: 0.43, 0.90, 2.25, 3.20 rad at the merger for η = 0.1, 0.3, 0.6, 0.9 against 0, at 370 m (Thierfelder et al. 2011) | may explain part of the *difference to* GR-Athena++ at finite spacing; being gauge it must vanish with the spacing. E3, E4 test it |
| **Spacing of the outer levels** | hypothesis E below | **likely** |

**Hypothesis E.** The old grids are ordered in *two* spacings: N = 96 to 128 refines every level by 4/3, while N = 64 has N = 128's outer levels (24 … 0.75) and only lacks its finest. With T = T₀ + a h_outerᵖ + b h_finestᵖ the outer levels carry 84 to 91 % of N = 128's error, and

| order | T₀ | clean N = 96 | clean N = 128 |
|---|---|---|---|
| 2 / 3 / 4 | 7.73 / 7.81 / 7.85 ms | 7.85 / 7.87 / 7.88 | 7.80 / 7.84 / 7.86 |

Three times and three unknowns: the fit cannot fail, so it is no evidence by itself. Independent support: the phase of its limit follows GR-Athena++'s limit (table above), which was not fitted.

## D. The test on the processor: under way
E1 to E5 (`runs/`, `PLAN.md` amendments 1 to 3) vary the outer spacing alone and η alone at a finest spacing of 0.75, to t = 648. **No result yet**; the running table is `~/runs/mergermiss/low/table.txt`, written every ten minutes, and the verdict line appears once E1 and E2 pass t = 600.

## The series: as planned, with three changes to its cost sheet
- **The grids are right**: they refine all levels together, which is what E asks for. Nothing in the files needs changing.
- **The memory in the plan is too small.** `roemer check` counted the merged box as 2n − 1 points a side; the tree makes up to (1 + √2) n (fault found here, test first, repaired in its own commit; no run changes). The boxes merge at about t = 96, not at the merger, so nearly the whole run needs it:

| | merged box | memory, pooled (plan) | consequence |
|---|---|---|---|
| N = 64 | 137³, not 113³ | 13.7 GB (11) | fits the RTX 4090 |
| N = 96 | up to 205³, not 169³ | 45.9 GB (37) | **does not fit the 4090 even with every box in host memory** (25.8 GB of 24.4); a 48 GB card just holds it |
| N = 128 | up to 273³, not 225³ | 108.4 GB (87) | 141 GB card, or 96 GB with levels 1 to 4 in host memory (380 GB copied per coarse step) |

  The plan's times are scaled from old runs that were counted the same way, so they hold roughly.
- **A cheaper step first (proposal):** the same grid at N = 48 (spacing 32 to 0.5, about 1.3 h on the 4090, estimated from N = 64's 4.0 h). E predicts 8.2 to 8.35 ms; N = 48 against 64 then tells whether a clean pair moves the right way before N = 96 is paid for. It decides no mark.

**What the N = 64 run can decide:** 7b, 7c for itself, and whether today's program still gives 7.98 ms on this grid. **What it cannot:** the cause, the convergence, 7a. N = 96 decides between E (7.85 to 7.88) and its failure (7.94 or later: the plan's stop).

## The initial data
LORENE from the public snapshot (`ExternalLibraries-LORENE` at f8d165ff, `Lorene.tar.gz` sha256 53e966ff…), built with the guide's recipe without root; nothing was missing. **The N = 64 values are identical to the last bit** to those all earlier runs used, all 7 766 425 points and 24 fields (`tools/compare_values.py`).
N = 96 and 128 agree with N = 64 at every common point of the coarsest box (91 125 and 704 969 points, difference 0; `tools/common_points.py`). `roemer check` accepts both.

| File (`~/runs/mergermiss/data`) | points | size | sha256 |
|---|---|---|---|
| `bns_g2_45km_n64.values` | 7 766 425 | 1.5 GB | 93506f9e8f32c44eb93133721b0a2f11a189422df41bbfc5fac019da95733161 |
| `bns_g2_45km_n96s.values` | 26 073 037 | 5.0 GB | c630e961a4059b14033a290ee9e7348907aeeb1bfece262c3caeb4e99dbf44d1 |
| `bns_g2_45km_n128s.values` | 61 639 153 | 11.8 GB | 9ba7b430fb14f03be0c4a3af9be9226c6f3e3e474d08bbcb0e9b30b2f698dc89 |

(The N = 64 file differs from the old one only in the path of `resu.d` in its header.)

## Not done
The size of single second-order couplings (metric at the cells, stress-energy at the points, linear prolongation) was not measured (C6 of the plan). The drift was not compared with the separate study of one star, which had no results yet. Which step of the outer levels makes the torque (spatial stencil, third-order step,
interpolation in time at the box edges) is unknown.

## Part D, the judged pair: the outer spacing is not the cause (23 December 2026, 21:40)

E1 and E2 differ in the spacing of the outer levels only (24 against 48; finest 0.75 in both). Judged by amendments 1, 4 and 5 of `PLAN.md`, tool `tools/judge_time.py`:

| merger time, ms | r = 200 (judged) | r = 100 (beside) |
|---|---|---|
| E1 | 7.502 | 7.525 |
| E2 | 7.452 | 7.522 |
| **E2 − E1** | **−0.050** | −0.003 |

- Hypothesis E asked for +0.48 ms or more and is **refuted** below +0.15 ms. The rule on r²ω at t = 600 says the same: −0.30 %, where E demands more than +0.35 %. The two rules and the two radii agree. Record ends 100 and 200 earlier: −0.048 and −0.049 at r = 200.
- So doubling the outer spacing moves the merger by at most 0.05 ms at this resolution, and **the scatter of the old series (8.01, 8.08, 7.92 ms) is not explained by its outer grids**. The table of amendment 1 (clean N = 96 and N = 128 at 7.85 and 7.80 ms for p = 2) rested on E and falls with it:
  nothing says any more that the planned series would meet marks 7a and 7d.
- Limits: one pair, at a finest spacing of 0.75, twice N = 64's; a dependence that appears only on finer grids is not excluded. The waves are sampled every 12 in E2 and 6 in E1, and at r = 200 on spacings of 24 and 12.
- Beside it, not judged: E1 merges 0.48 ms *earlier* than N = 64 (7.98 to 8.01), with η = 0.15 instead of 0.25 and half its finest resolution. E3 (E1 with η = 0.25) separates the two; E4 gives η alone.

## Part D, the other runs: E3, E4, E5 (24 December 2026, 06:15)

All five runs completed to t = 2496. Same tool, same rules.

| merger time, ms | outer spacing | η | r = 200 | r = 100 |
|---|---|---|---|---|
| E4 | 24 | 0.05 | 7.362 | 7.372 |
| E1 | 24 | 0.15 | 7.502 | 7.525 |
| E3 | 24 | 0.25 | 7.619 | 7.637 |
| E2 | 48 | 0.15 | 7.452 | 7.522 |
| E5 | 48 | 0.05 | 7.373 | 7.436 |

- **Outer spacing, second pair:** E5 − E4 = +0.011 ms (r = 100: +0.064). It is not the judged pair, but it says the same as E2 − E1, with η Δt small on the coarsest level: neither the outer spacing nor the damping's step there moves the merger by 0.1 ms.
- **Shift damping: the prediction of amendment 2 is wrong.** It said later with *smaller* η, by 0.05 to 0.2 ms. The merger comes later with *larger* η: E3 − E4 = +0.257 ms (r = 100: +0.265), in two similar steps (+0.140, +0.117). The published trend (larger η merges earlier) is not seen here.
  r²ω at t = 600 has the same order: E4 1.7 % above E1, E3 1.6 % below.
- η is a choice of coordinates, so at infinite resolution the merger time cannot depend on it. The 0.26 ms are therefore an error of the grid at a finest spacing of 0.75, unless the reading of the time at finite radius depends on η; whether they shrink with the spacing was not measured.
- **Finest level alone:** E3 (0.75) merges 0.36 to 0.39 ms *earlier* than N = 64 (7.98 to 8.01 ms, the same η). E predicted *later* by 0.36 ms or more: this prediction is wrong in sign too. (E3's boxes are a little smaller than those of N = 64, so the pair is not perfectly clean.)
- The scatter of the old series stays unexplained: its runs share one η, so η alone does not explain it. Nothing here supports a prediction of what N = 96 and N = 128 would give. Check 7 stays failed; no mark moves.
