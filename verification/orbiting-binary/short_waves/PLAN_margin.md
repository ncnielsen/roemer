# The injection margin: how far a refined box is copied back to its parent. Plan for 0.15 or 0.16 (23 December 2026)

Written before any change of the program and before the runs it asks for. Why: [PLAN.md](PLAN.md), set 3. On flat space, with small amplitudes and no source, the short waves trapped in a small
refined box grow at +0.005 per M with today's margin 6 and fall at −0.014 with margin 2 (γ̃_xy, β, Γ̃, Θ; t = 200 to 400). One box size, one run each; nothing with a black hole yet.

## 1. What the margin is, and why it is 6
`RESTRICT_MARGIN` (`solver/src/mesh/refinement.rs`): after the child's two steps the parent takes the child's value at every coincident point whose index from the child's edge is at least this
(even indices only). It came with the first refinement commit (fed50aca, 11 December 2026) and has never changed. Neither the commit message nor the comment ("points … not restricted to the
parent") gives a reason: **not found**. The GPU stepper (475480d8) and the generalized harmonic tree (2d5aee86) took the constant over. Users of it: `Refined::restrict` (also the tree and the metric under stars),
`gh/tree.rs`, `gpu/src/{refine,refine_tree,gh}.rs`; on `feat/multi-gpu` also `gpu/src/multi/{layout,memory}.rs`.

**What 6 does** (derived from the source). Points 0, 1, 2 are the band, interpolated from the parent. The four-point interpolation reads the parent's points at child indices −2, 0, 2, 4. With margin 6
none of them is ever injected: the band is fed by the parent's own evolution, and the parent's point at index 4 is evolved twice, by the parent for the band and by the child. With 4 the band's innermost source is the child's own value.

**2 and 4 are the same scheme.** Index 2 lies in the band; at the end of the step it holds the parent's own value there (interpolation at a node, time weight 1), so copying it back changes nothing beyond rounding. The run with "2" therefore
tested 4, and **4 is the value to propose**. The only choices are 4, 6, 8, …

**Other codes.** None of the papers read gives a margin of this kind.

| Source | What it says |
|---|---|
| Schnetter, Hawley, Hawke, gr-qc/0310042, Sec. II.C, Fig. 3 | the coarse points at every other fine point are copied from the fine grid "whenever possible"; no margin given |
| the same, Sec. II.C, Fig. 4, and Sec. IV.A, Fig. 7 | buffer zones instead of boundary values at the substeps; without them a second-order-in-space wave equation (ICN) converges at first order only |
| Brügmann et al., gr-qc/0610128, Sec. IV | RK4 with lop-sided stencils: 12 buffer points for one step, 24 for two; they use 6, "smaller buffer zones lead to noticeable differences"; a five-level time interpolation gave oscillations at the boundaries, "likely instabilities" |
| Etienne et al., arXiv:1404.6523, Sec. III and I | 16 buffer points; ties waveform noise to the first lapse wave crossing refinement boundaries |
| Radia et al., arXiv:2112.10567, Sec. 3.1 | noise at nearby refinement boundaries can be "repeatedly reflected and even amplified before it has time to dissipate"; their remedy is more cells between the boundaries |
| East, Pretorius, Stephens, arXiv:1112.3094, Sec. II.D | the fluid's fine cells are injected "where the levels overlap" |

## 2. The danger: which points of the child are polluted
- **By reach, all of them near the edge.** The band is refilled at each of the four stages; advection and dissipation reach three points. The band's error therefore travels 12 points per child step and 24 per parent
  step: it touches indices 3 to 26. So 6 does not separate clean from polluted either; only a margin above 26 would. What counts is the size of the error.
- **By size.** The band's quadratic time interpolation errs by at most 0.064 Δt₀³ |∂ₜ³u| (Δt₀ the parent's step), at coincident points by nothing else; halfway points add the cubic interpolation's (3/128) h₀⁴ |∂⁴u| per axis. At index 4 the child also has centred stencils of half the spacing,
  against the parent's own: its value should be the better one. **To be shown by test 2**, not assumed.
- **The new risk of 4:** a direct loop child → parent → band → child, and a small jump of the band's source at each parent step, when the injected value replaces the parent's own. This can cost convergence order or excite waves; tests 1 and 2 look for it.
- **Fluid.** Its restriction does not use this number: the parent's cells take the mean of all active child cells, from child point 2 (two ghost layers, `mc`) or 4 (four layers). Today the metric between 4 and 6 is the parent's while the fluid there is the child's; margin 4 removes that
  mismatch. `COVERED_MARGIN` (4 parent cells, failed recoveries) and refluxing are separate and stay. The band now reads an injected point, so the test that a reset covered cell leaves the child unchanged must be run again.
- **Vector potential and Φ̃.** Restricted over the whole active region, edge included, by their own rule; not touched. The evolved E and B, scalar and Proca fields that sit on the metric's points follow the margin.
- **Generalized harmonic, scalar–Gauss–Bonnet:** same band and same constant, other equations, and an excised region; judged by their own test, not by Z4c's.
- **Judgement before the tests:** 4 looks safe for the metric and better matched to the fluid; no value between 4 and 6 exists.

## 3. Candidates

| Change | What it changes | Known so far | Cost |
|---|---|---|---|
| **margin 4** | one row of parent points per face | −0.014 (small flat box, run as "2") | none in time; a new scheme, all refined records change |
| margin 10 | wider strip evolved twice | not run (g4) | none; expected worse |
| linear time interpolation of the band | band error second order instead of third | +0.003: still grows | none in time; lower order |
| ε = 0.2, 0.3 | damping of short waves | noise not run (g7, g8); (2,2) at r = 50 lowered by about 1.2 %, 2.3 % (estimate from the dispersion relation) | a run-file key today |
| ε = 0.5 | the same | −0.016 to −0.018; band 15 to 20 times lower on flat space. **On a coarse resting hole (finest h = 1/8) the hole drifted 14 M in 150 M, cause unknown.** (2,2) at r = 50 about 4.5 % (estimate), more than the truncation error of 3.0 % | a run-file key today |
| ε = 0.5 on level 1 only | the same, one level | band 2 to 2.5 times lower: too little | needs code |
| ε raised over the last 8 points of a box | damps at each reflection | not run. Estimate: at ω = 1.1, ε = 1, h = 1, 16 M through the layer and back take only about 30 % | needs code, on both devices |

κ₁ = 0 makes it worse (+0.014 to +0.018 against +0.005): keep the constraint damping. η = 0 (g6) says nothing: its amplitude rose to 10⁻², out of the linear range.

## 4. Tests, pass marks, cost
"Now" is margin 6. Times come from: `flat3` 25³ + 25³ to t = 400, 11 min on 2 threads under load; resting hole to t = 150, 40 min on 4 threads; `binary_r1_cce_long`, 5277 s on our RTX 4090; M/48 to t = 250, 4.1 h there (`binary_r1f_bssn`). A star's time is an estimate.

| # | Test | Pass mark | Where, how long |
|---|---|---|---|
| 0 | margins 2 and 4, small flat box, t = 20 | equal to 10⁻¹² of the largest value | processor, 2 min |
| 1 | growth on flat space, as set 3: margin 4, margin 10 (g4), ε = 0.2 and 0.3 at margin 6 (g7, g8); margin 4 also in ±40/±20 to t = 600 | margin 4: rate below −0.003 in all four fields over t = 200 to 400, in both boxes. Prediction: margin 10 grows at least as fast as 6 | processor, 4 × 11 min on 2 threads, 17 min on 4 |
| 2 | order across an edge: `convergence_refinement` (regular and three grids), the pulse and moving-box tests, the Teukolsky wave of `gpu/src/convergence_tests.rs` | the tests' own asserts (> 2.5; > 3.0 on three grids), and no error more than 10 % above margin 6 on the finest grid | processor, about 1 h on 4 threads for both margins; Teukolsky with the emulator or the card |
| 3 | one black hole: PLAN.md's run A with margin 4; horizon mass at t = 15 (`convergence_puncture`, two coarser grids) | band (l = 6 to 12, r = 18, t = 120 to 150) at least 5 times lower than A in γ_xx and α; horizon mass no further from 1 than now, plus 10 % | processor, 40 min and 2 to 4 h (estimate) on 4 threads |
| 4 | a star at rest on three levels (TOV, ρ_c = 1.28 × 10⁻³, h = 2, 1, 0.5, 49 points), t = 500, both margins and the covered-cell test | rest-mass change and drift of the central density over the last half each at most 1.1 times that of margin 6, or below 10⁻⁶; covered-cell test passes | processor, about 3 h each on 4 threads, or some minutes on the card (both estimates) |
| **5** | **the binary R1**, `binary_r1_cce_long` with margin 4 to t = 320 | (a) and (b) below | card, 1.5 h |
| 6 | R1 at M/48 with margin 4, only if 5 passes and it is to become the default | the difference M/32 − M/48 of (2,2) no larger than now, at each radius | card, 3 to 4 h |
| 7 | generalized harmonic: its tree tests and a boosted hole, before that tree changes | its own asserts; error at most 1.1 times today's | processor, not measured |

**Test 5 decides.**
(a) *The noise.* In both worldtube records, l = 6 to 12, 0.8 < ω < 2.5, t = 260 to 320, γ_xx and α: at least 5 times lower than now; and α (6,0), (6,6) and (10,0) at ω = 1.07 do not grow from t = 180 to 320 (fitted rate below 0; now +0.0074, +0.0084, +0.0026).
(b) *The wave.* Ψ₄ (2,2) against now, cut at ω = 0.9 and shifted as in `wave_cost.py`: largest relative difference below the difference of M/32 and M/48, which is **0.34 % at r = 30, 1.95 % at 40, 3.0 % at 50**; without the shift, the phase at the peak
within **0.038, 0.029, 0.049** rad (the same two runs). Below a third of these the change is called harmless, between a third and one it is called within the truncation error.
Also reported, without a mark: the energy in l = 5 to 8 of `roemer cce` (now 0.0097 at r = 30, 0.0080 at r = 50), final mass and spin, the constraints.

**Stopping rules.** In order 0 to 7, each once; no mark is moved. Test 0 fails: correct section 1 and treat 2 and 4 as two candidates. Test 1 or 2 fails: stop, margin 4 is dropped. Test 3 or 4 fails: no card time; report. 5(a) fails and 5(b) passes: the margin is not the binary's cure, no new default; next candidate is ε = 0.3
on the same run (1.5 h) with the same marks. 5(b) fails: dropped, whatever (a) says. A run that crashes is repeated once.

## 5. What a change would touch
- **Golden digests:** the 12 cases on two or three levels (`bl_single`, `chains_common`, `adaptive`, `bssn`, `spectral`, `xcts_bh`, `fx_vacuum`, `refined_tov`, `refined_stars`, `refined_collapse`, `branch_courant`, `failure_snapshot`) and their fixtures are recorded anew if the default changes; one-level cases stay. The release references on refined grids (the R1 binary and the head-on collision; the scalar–Gauss–Bonnet case only with the generalized harmonic tree) are recorded anew on the card (the comparisons with papers keep their marks).
- **Identity records and old checkpoints:** the margin is not part of a checkpoint's identity today. With a silent new default an old checkpoint would resume and change scheme in the middle of the run. So it has to become a key, written into the numerics part only when it differs from 6, as `dissipation_shift_weight` is:
  old identities and checkpoints then stay valid, and a branch may change it. If the default becomes 4, a file without the key must still mean 6 for checkpoints written before (as was done for `prolongation`).
- **Code:** the constant becomes a number passed to the three restrictions on the processor and the card and to the block lists of `feat/multi-gpu`; tests that both devices agree at 4 and 6. Best after `feat/multi-gpu` is merged.

## 6. Recommendation
**0.15: a run-file key, `[grid] injection_margin` = 6 (default) or 4, unchanged results without it**, and tests 0 to 5. **0.16: 4 as the default for Z4c**, only if 5(a), 5(b) and 6 pass; the generalized harmonic tree follows its own test 7. Dissipation 0.5 is not recommended as a way round: a coarse resting hole drifted with it, and by estimate it costs the (2,2) wave at r = 50 more than the truncation error. Whether 0.2 or 0.3 helps enough, test 1 will tell.

## 7. Results of tests 0 to 2 (23 December 2026, 14:30)
Built from this branch with the margin read from the environment (a local change, not committed). Processor; the Teukolsky wave on the emulator.

**Test 0.** Margins 2 and 4 agree in every digit written. The output has seven digits, so the mark of 10⁻¹² was not reached by the measurement: equal as far as written.

**Test 1, small box** (rates per M, t = 200 to 400, over the four fields):

| margin 4 | margin 6 | margin 10 | margin 6, ε = 0.2 | margin 6, ε = 0.3 |
|---|---|---|---|---|
| −0.0134 to −0.0143 | +0.0050 to +0.0053 | +0.0145 to +0.0149 | −0.0016 to −0.0040 | −0.0072 to −0.0094 |

Margin 4 meets the mark (below −0.003), and margin 10 grows faster than 6, as predicted. The box of ±40/±20 meets it too: −0.0099 to −0.0123 over t = 200 to 600, against +0.0003 to +0.0006 with margin 6. **Test 1: passed.**

**Test 2: NOT PASSED.** Every order is above its assert, but the second mark (no error more than 10 % above margin 6 on the finest grid) is missed twice:

| error on the finest grid | margin 6 | margin 4 | change |
|---|---|---|---|
| feature crossing, three grids, inside: coarse | 5.347e-5 | 4.622e-5 | −14 % |
| the same: fine | 6.196e-4 | 7.166e-4 | **+16 %** |
| the same, after leaving: coarse | 5.513e-4 | 5.012e-4 | −9 % |
| the same: fine | 9.206e-4 | 8.465e-4 | −8 % |
| moving box against a uniform grid | 1.13e-5 | 1.30e-5 | **+15 %** |
| lapse pulse against a uniform grid | 6.52e-6 | 5.97e-6 | −8 % |
| moving feature, fixed boxes | 2.424e-4 | 2.466e-4 | +2 % |
| moving feature, adaptive boxes | 2.550e-4 | 2.548e-4 | 0 % |
| two boxes against a uniform grid | 9.77e-6 | 6.32e-6 | −35 % |
| Teukolsky wave through the edge | 1.393e-3 | 1.334e-3 | −4 % |

Lowest order on the finest pair of the three-grid test: 3.38 with margin 6, 3.30 with 4.

**By the stopping rule margin 4 is dropped**: no key, no tests 3 to 7. The mark is not moved.
