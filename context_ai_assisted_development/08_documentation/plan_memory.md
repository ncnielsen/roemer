# Plan: gravitational-wave memory for 0.12 (D33)

Written 2026-12-21 05:40 CET, before any memory code or run. The Author pre-accepted the main session's recommendations for 0.12.

## Paper
Mitman et al. 2021, "Adding gravitational memory to waveform catalogs using BMS balance laws", arXiv:2011.01309
(Phys. Rev. D 103, 024031): the energy-flux term J_E (eqs. 15a/17b) of the balance law (eqs. 13-14). Its system q1_nospin
(worldtube R0292) is SXS:BBH_ExtCCE:0001, our CCE reference. Expected agreement from Mitman et al. 2020, arXiv:2007.11562,
Table II (0.9 % between h20 and the balance-law prediction for a q = 1 system).

## Claim (if the marks pass)
Roemer's CCE gives the displacement-memory growth in h20 across merger and ringdown, [-50, +80] M about the (2,2) news peak;
it satisfies the energy-flux balance law and matches the energy-flux memory of SXS:BBH_ExtCCE:0001. Not claimed: the BMS
frame (not fixed), the absolute memory (the run starts late, Favata arXiv:0812.0069 eq. 5.18), ordinary memory, spin memory.

## Pass marks (both worldtubes, r = 30 and 50; window [-50, +80] M about the (2,2) NEWS peak; modes l <= 8, l <= 4 reported)
- M0 own strain against own news: |Delta h20 - Delta of the integral of N20 du| / Delta h20 <= 1 %.
- M1 energy-flux balance law: |Delta h20 - Delta J_E,20| / Delta J_E,20 <= 5 % (the reference's own residual 1.1 %).
- M2 against the paper's data: Delta J_E,20 (ours) / Delta J_E,20 (SXS:BBH_ExtCCE:0001, Lev5 R0292) in [0.95, 1.05].
- G4 of the CCE gate unchanged.
Reported, not judged: convergence of J_E with l; the (2,0) news ringdown frequency against Pollney & Reisswig 2011
(arXiv:1004.4209) 0.3940; the absolute h20.

## Blindness, stated openly
The marks were chosen after a read-only look at the stage A outputs (r = 50 meets them; r = 30 fails M0 by 10 % and M1).
So stage A is NOT the test. The test is a new extraction from the stage A record with the code as it will ship (after the
r = 30 cause is found and fixed, or after it is shown that no fix is needed), judged by these marks unchanged. If r = 30
still fails then, 0.12 claims memory from r = 50 only and says why.

## Steps
1. Find why the slow l = 2, m = 0 part at r = 30 is inconsistent between h and the news (on the processor, $0).
2. Memory output: J_E(u) for every (l, m) from the news (Gauss-Legendre |N|^2, spin-0 projection, cumulative u integral,
   factor 1/sqrt((l-1)l(l+1)(l+2))), plus a balance-law report (Delta h, Delta of the integral of N, Delta J_E) over a window
   about the news peak. Tests: the reference's numbers reproduced (Delta J_E,20 = 0.06234, residual -1.1 %).
3. The judging run (new extraction, both worldtubes), the marks above, a film if it makes sense (D40), a website note.

## Step 1: the r = 30 inconsistency (working log; predictions are written and committed before each run)

Times: the commits are the authority (clock times first written into this log were estimates, removed).

### What the stage A outputs show (read-only)
Per mode, h − ∫N du over the whole record: at r = 30 it drifts in the m = 0 modes only, nearly linearly from u ≈ 60:
(2,0) +0.0098, (4,0) −0.053 by u = 300; (2,2), (2,1), (3,0) stay below 0.003. At r = 50: (2,0) +0.0006, (4,0) −0.0028.
Behind it, both h and N carry a large slow drift in the even-l, m = 0 modes at r = 30: h40 grows to +0.12 and h60 to
−0.27 by u = 320 (N40 ≈ +1e-3 and N60 ≈ −1.7e-3 long after the ringdown), against a total change of 0.0015 in the
reference's h40. N falls 20–30 % short of dh/du in those modes. r = 50 has the same kind of drift, smaller (h40 −0.078,
h60 −0.016), with N and dh/du agreeing within 2 %. So the M0 failure at r = 30 is one face of a spurious axisymmetric
drift, not a defect of the (2,0) mode alone.

### Candidate A: a spinning (Kerr) worldtube. Prediction before the run
The binary's spacetime carries angular momentum about z (orbital, then the remnant's spin a ≈ 0.69); no known-answer
test so far has any (Schwarzschild, off-centre, bouncing, Teukolsky, linearised Bondi–Sachs). SpECTRE's analytic
`KerrSchild` worldtube (Kerr in Kerr–Schild coordinates) must give zero news and a constant h. New diagnostic: Kerr,
M = 1, a = 0.7 along z, R = 20, l_max 12, 12 radial points, du 0.2, u = 0 … 100. **Prediction:** max |N| over u ≥ 20
is above 1e-5 and h40 (or h20) changes linearly over [40, 100] by more than 1e-3, while a = 0 stays below both; if
Kerr is clean (news < 1e-5, h constant within 1e-4) the spin is not the cause and the next candidates are the record at
r = 30 (refinement level, Cauchy gauge) and the per-point time interpolation.

### Candidate A result: Kerr is NOT clean
a = 0: max |N| 2.5e-11, h constant to 4e-10. **a = 0.7: max |N| (u ≥ 20) 7.7e-4, Δh20 over [40, 100] −1.02e-2**
(Δh40 1.2e-6). As predicted in kind (a spinning worldtube radiates spurious m = 0 news), but in (2,0), not (4,0). Here
N and dh/du agree (∫N = Δh to 4 digits), so the Kerr defect is the spurious drift, not the h/N inconsistency.

**Prediction for the variants (before the runs):** the spurious N20 is constant in time (a linear h20 drift, not a
decaying transient: the same over [40, 100] and [100, 200]); it scales as a² (Kerr's quadrupole, the shape of the
Kerr–Schild sphere) and falls with the worldtube radius at least as 1/R.

### Variants result: a decaying first-hypersurface transient, plus h drifting without news in l = 6
N20 decays exponentially (e-folding ≈ 23 M at R = 20, ≈ 50 M at R = 40): a transient of the first hypersurface, not a
steady drift; my prediction of a constant N20 was wrong. Its size scales as a² (a = 0.35: max |N| 1.9e-4, Δh20 −2.8e-3;
a = 0.7: 7.7e-4, −1.1e-2 over [40, 200]); the total h20 change −0.049 at a = 0.7, R = 20. **But h60 changes without
news:** Δh60 −3.3e-3 (a = 0.7, R = 20), −6.2e-4 (a = 0.35), −6.1e-4 (a = 0.7, R = 40), with ∫N60 below 1e-6; Δh40
−2.5e-5 against ∫N40 +1.7e-6. The same h/N inconsistency as the binary's m = 0 modes, now on a known answer.

### A sign error found in reading, and its known-answer test
Reading SpECTRE's `ApplySwshJacobianInplace` against the derivation: its second-derivative formula subtracts
(1 − y)² (ðR/R)² ∂²_y F but takes ð∂_y F at constant r (the box's derivatives are already converted; its
`Dy<JbarQMinus2EthBeta>` uses exactly that commutation). Roemer took ð′∂_y F at constant y, so its (1 − y)² term must
be +, and was −. Known-answer test `angular_derivatives_at_constant_bondi_radius` (F = r⁻ⁿ g(x̂) with an
angle-dependent R: at constant r every ð acts on g alone), written with this prediction while its first build ran:
**fails before the fix** with a relative error about 4 (ðR/R)² ≈ 1e-2 in the second derivatives, passes after
(< 1e-9). **Prediction for Kerr after the fix:** the transient and the h60 drift change by less than 1 % (ðR̂/R̂ is
about a²/R² there, so (ðR̂/R̂)² is about 1e-6): the sign error is real but not the cause.

**Result of the known-answer test:** with the old sign it fails, relative errors 5e-3 … 1.4e-2 in every second
derivative (spin 0 and 2), as predicted; with the fix all derivatives agree to 1e-12 relative.

**Prediction for the h/N variants on Kerr (a = 0.7, R = 20, Δh − ∫N over [40, 120]; written before they run):**
the per-step filter of the angular coordinates x^A removes their l > l_filter content, which changes ω̂ (from ð̂x^i)
outside the formula for ∂_û ω̂ that the news uses through ∂_u R̂/R̂; the news then misses a term ≈ δ J⁽¹⁾. So:
`nofilter` (whole-state filter off) and `lfilter_max` (no filter) remove most (> 80 %) of the (6,0) mismatch; `dt01`
(du 0.1) leaves it within 20 %; `nphi_odd` changes it by less than 20 %. Also run after the Jacobian fix: the Kerr
transient and the h60 drift within 1 % of before (the earlier prediction).

### Results after the Jacobian fix, and of the h/N variants on Kerr
Kerr a = 0.7, R = 20 to u = 200 after the fix: max |N| 7.691e-4 and the (2,0) transient unchanged to 4 digits (Δh20
−1.106e-2 against −1.108e-2), as predicted (the sign error is real but not the cause). The h/N variants to u = 120:
**in the base run h and N agree** in (2,0), (4,0), (6,0) to 1e-9 … 1e-6 (Δh60 −1.5e-9, ∫N60 −1.3e-9), and so in every
variant; my x-filter prediction had nothing to act on. The h40/h60 changes without news seen in the runs to u = 200
(Δh60 −1.5e-3 after the fix, −3.3e-3 before) come from the output's last time only (the run to 120 has none); an end
effect of the output, noted, not the binary's drift (which grows steadily over the whole record). So Kerr shows a
first-hypersurface transient ∝ a², and no h/N inconsistency.

### Candidate B: the binary's own samples at null infinity. Prediction before the run
The stage 0 record (binary_r1_cce.h5, here) at r = 30 shows the same h − ∫N drift (2,0): +0.021 by u = 250. New
diagnostic `binary_scri_consistency`: at each point of I⁺ the news against ∂_ů h from the raw samples (no output
interpolation), and with the news' angular term taken as e^{−2β} ð̄ð̄ e^{2β} (what ů integrates) instead of
2 ð̄ð̄β + 4 (ð̄β)² (equal in the continuum, not under truncation of a β with high-l content). **Prediction:** the
mismatch is in the raw samples, (2,0) ≈ −3e-5 and (4,0) ≈ +1e-4 averaged over û in [80, 150]; the alternative angular
term removes more than half of it (the product rule broken by aliasing, the binary's β at I⁺ being noisy in l ≥ 5).

### Candidate B result: the mismatch is in the raw samples; aliasing of e^{2β} explains about 60 %
Averaged over û in [80, 150] at r = 30 (stage 0 record, current code): N − ∂_ů h = −2.8e-5 (2,0), +8.3e-5 (4,0),
−1.3e-4 (6,0); (2,2) below 1e-6. As predicted (−3e-5, +1e-4). With the news' angular term as e^{−2β} ð̄ð̄ e^{2β}:
−1.3e-5, +2.8e-5, −5.8e-5: 54 %, 67 %, 57 % removed, so "more than half" as predicted, but a remainder of 40 % is
something else.

**Next, prediction before the runs:** split the mismatch at the samples into the part of J⁽¹⁾ = conj(h) − ð̂ð̂ů
(N − conj(2ððβ + 4(ðβ)²) − e^{−2β} ∂_û conj(J⁽¹⁾)) and the part of ů. Prediction: the J⁽¹⁾ part equals the remainder
(−1.3e-5, +2.8e-5, −5.8e-5 within 20 %), and it comes from the per-step filter of the angular coordinates x^A, which
changes ω̂ = ½√(|d̂|² − |ĉ|²) outside the formula for ∂_û ω̂ in ∂_û R̂/R̂: a run with that filter off (J and ů still
filtered; a temporary patch, not committed) removes more than 80 % of the J⁽¹⁾ part.

### The split and the x^A filter: cause found
Averages over û in [80, 150], r = 30, stage 0 record:

| run | N − ∂_ů h (2,0) / (4,0) / (6,0) | J⁽¹⁾ part | with e^{−2β} ð̄ð̄ e^{2β} |
|---|---|---|---|
| current code | −2.8e-5 / +8.3e-5 / −1.3e-4 | −9.6e-6 / +3.9e-5 / −5.8e-5 | −1.3e-5 / +2.8e-5 / −5.8e-5 |
| x^A not filtered (temporary patch) | −3.9e-5 / +6.4e-5 / −7.3e-5 | +0.9e-6 / −1.9e-6 / −3.7e-6 | −2.0e-5 / +0.4e-5 / −2.1e-5 |

The J⁽¹⁾ part equals the remainder within 40 % and the x^A filter is its cause: without it 90–95 % of the J⁽¹⁾ part
is gone (predicted > 80 %). What is left with the alternative angular term is the part of ů: the inertial time is
filtered every step too, so ∂_û ů is the filtered e^{2β}, while the news differentiates the unfiltered one (and with
2ð̄ð̄β + 4(ð̄β)² also the aliasing of the product rule).

**The cause of the M0 failure:** the whole-state filter (21 Dec, plan_cce_gate.md section 9) filters J, the angular
coordinates x^A and the inertial time ů after every step, but the news formula assumes the unfiltered evolution of x^A
(through ∂_û ω̂ in ∂_û R̂/R̂) and of ů (through ð̄ð̄ e^{2β}); with the binary's high-l content at r = 30 the filtered parts
are not small, so h (which follows the filtered state) and N drift apart, in the m = 0 modes, where nothing
oscillates to average it out. r = 50 has less high-l content (the M0 failure is 0.4 % there).

**The fix (prediction before the runs):** filter only J, as the stability of section 9 needs (the frozen modes were
J's); leave x^A and ů unfiltered (ů does not act back on the evolution at all; x^A's high modes follow U⁽⁰⁾, nothing
freezes them); and take the news' angular term as e^{−2β} ð̄ð̄ e^{2β}, the exact ∂_ů of the strain's ð̄ð̄ů term on the
grid (equal to 2ð̄ð̄β + 4(ð̄β)² in the continuum). Predictions: the per-point mismatch at r = 30 falls below 3e-6 in
(2,0), (4,0), (6,0) (from −2.8e-5, +8.3e-5, −1.3e-4); a new known-answer test of the per-point consistency fails
before and passes after; all CCE tests stay green (the stability test of section 9 included). Whether the binary's
slow m = 0 drift in h and N itself goes away is not predicted: the judging extraction shows it.

### First form of the fix: consistent, but unstable
x^A and ů unfiltered, news' angular term e^{−2β} ð̄ð̄ e^{2β}: at r = 30 the per-point mismatch over [80, 150] falls to
+0.9e-6 (2,0), −1.9e-6 (4,0), −3.8e-6 (6,0) (97–98 % removed; the prediction "below 3e-6" holds for (2,0) and (4,0),
not quite for (6,0)). **But `off_centre_schwarzschild_in_a_rotating_frame_stays_bounded` fails: not finite at u = 65.**
The filter of x^A is needed for stability (my statement above that nothing freezes x^A's high modes was wrong), and
the new consistency test still fails (2.2e-5 against 4.6e-5 before).

### Second form (prediction before the runs)
Keep x^A filtered, by filtering its velocity dx inside the right-hand side (so the state's actual velocity is the
filtered one), and compute ∂_û R̂/R̂ along that actual motion: ∂_û ω̂ as the derivative of ω̂(x) along dx (central
differences of the same Jacobian formula), and the change of R(n) as ∇R · ṅ with ∇R the gradient of R's spectral
interpolant at n. ů stays unfiltered (it does not act back) and the news keeps e^{−2β} ð̄ð̄ e^{2β}. The formulas of
the boundary values in U⁽⁰⁾ (W, H at the worldtube) are left as they are. **Prediction:** all CCE tests pass
(the rotating off-centre case bounded again), `strain_and_news_are_consistent` passes (< 1e-6 of |N|), and the binary's
per-point mismatch at r = 30 over [80, 150] is below 3e-6 in (2,0), (4,0), (6,0).

**Result of the second form:** all 25 CCE tests pass in release (the rotating off-centre case bounded, |h| 4.1–4.3 as
before; bouncing black hole news 2.7e-6, mark 1e-5); `strain_and_news_are_consistent` 1.7e-8 of |N| = 0.12 (4.6e-5
before the fix); the binary's per-point mismatch at r = 30 over [80, 150]: −4.4e-9 (2,0), +1.1e-8 (4,0), −1.8e-9 (6,0),
from −2.8e-5, +8.3e-5, −1.3e-4: four orders of magnitude, below the predicted 3e-6. With the old angular term
(2ð̄ð̄β + 4(ð̄β)²) in the same run the mismatch would be −1.5e-5, +5.6e-5, −7.7e-5: the aliasing part alone.

### Check on the stage 0 record with the fixed code (prediction before the runs)
`roemer cce binary_r1_cce.h5 --series cce_worldtube_6` (and `_7`), defaults, from t = 0 to 250 (the stage 0 record;
it ends before +80 M after the news peak, so no balance-law report and no marks; the marks need the stage A record).
Compared with the stage 0 outputs of the old code (check_default_r30.h5): **prediction:** h20 − ∫N20 du by u = 250 falls
from +0.021 to below 5e-4 at r = 30; the slow growth of h40 and h60 (and the constant N40, N60 after the merger) is
reduced by at least half (part of it came from ∂_û R̂/R̂ in H's evolution, not only in the news), but not removed.

### Stage 0 re-extraction with the fixed code: results
h20 − ∫N20 du stays below 5e-5 to u = 250 at both radii (was +0.021 at r = 30 with the stage 0 output; +0.0098 by
u = 300 in stage A): **the M0 inconsistency is fixed** (prediction: below 5e-4). Averaged over 30 M windows, N and dh/du
now agree to 1e-6 … 4e-6 in (2,0), (4,0), (6,0), against differences of 3e-5 … 3e-4 in stage A.

**The slow m = 0 drift itself remains, and my prediction (reduced by at least half) was wrong.** Compared with stage A
(the code before the fix, the longer record of the same set-up) at r = 30, u in [230, 260]: h40 0.076 (stage A 0.072),
h60 −0.185 (−0.182), N60 −1.1e-3 (−1.5e-3), N40 +5e-4 (+1.1e-3); h20 −0.032 (−0.030). Against the older stage 0
output (check_default_r30.h5, an earlier code) the drift was larger (h40 0.44), which misled the first comparison.
r = 50: h40 −0.045, h60 −0.012 (stage A −0.048, −0.012).

### Conclusion of step 1 (for the Author)
1. **Cause of the M0 failure found and fixed** (a defect of the characteristic code, not of the record): the filter of
   the angular coordinates and of the inertial time against a news formula that assumed them unfiltered, and the
   aliasing of the product rule in the news' angular term. Known-answer test `strain_and_news_are_consistent` fails
   before (4.6e-5 of |N| = 0.12) and passes after (1.7e-8); on the binary the per-point mismatch fell by four orders.
   On the stage A outputs (old code) M0 was 9.9 % (r = 30) and 0.39 % (r = 50); the new extraction should give M0
   well below 1 % at both radii.
2. **Not fixed: a slow, worldtube-dependent drift in the even-l, m = 0 modes** (h and N alike; at r = 30 about ten
   times r = 50 in h60), absent from every known-answer test (Kerr with a = 0.7 included: there h and N settle after
   a first-hypersurface transient). Its dependence on the worldtube radius points at the Cauchy data on the r = 30
   sphere rather than at the characteristic evolution, but that is not shown. It is the likely reason that at r = 30
   the balance law fails (M1: stage A −12.3 %; h20 changes little with the fix, so M1 at r = 30 will probably still
   fail) while r = 50 passes (−4.3 %). By the plan, 0.12 would then claim memory from r = 50 only and say why.
3. Also found and fixed on the way: the sign of the (1 − y)² term of the second angular derivatives at constant Bondi
   radius (test `angular_derivatives_at_constant_bondi_radius`, fails before at 5e-3 … 1.4e-2), and the last step's
   rounding sliver (test `the_last_step_ends_at_t_end`; before, du 0.1 to 93 took 931 steps, the last of 1e-12).

### Observations for the judging run (not marks)
- J_E,20 at r = 50 (stage A) changes from 0.0615 (l ≤ 6) to 0.0589 (l ≤ 8): our l = 7, 8 news is noisy at r = 50
  (as noted before), and M2 at r = 50 sits at the edge (0.950 on stage A). The plan judges with l ≤ 8 and reports l ≤ 4.
- The (2,0) news ringdown fit (reported only) gives 0.404 for the reference (Pollney & Reisswig 0.3940, +2.5 %); on our
  stage A outputs the fit does not converge to the QNM (the drift and noise dominate N20 after +10 M).

## 0.13: memory again (D44). The marks M0, M1, M2, G4 above stay as fixed in 827f291

Goal (the Author's D44): make memory pass honestly, or show why it cannot on this record. Stopping rule (D42): if after
the hypothesis tests of step 1 the cause is not in sight, stop and report. Predictions are committed before each run.

### Step 1: the slow drift of the even-l, m = 0 modes. What the first judgement's outputs already show (read-only)
In `memory_judge_r30.h5` the late drift (u in [240, 300], after the ringdown) is not in m = 0 alone: the slopes of h are
(4,0) +9.6e-4, (4,±4) +5.9e-4 per M, a ratio 0.61; at r = 50 (4,0) −3.7e-4 … −5.8e-4, (4,±4) −2.5e-4 … −4.2e-4, ratios
0.66 and 0.73. The l = 4 cubic harmonic (x⁴ + y⁴ + z⁴, the symmetry of the Cartesian boxes) has exactly (4,±4)/(4,0) =
√(5/14) = 0.598. After the ringdown the spacetime is axisymmetric about z (a Kerr remnant): any steady m = ±4 content is
not physical, and the characteristic evolution, whose grid is axisymmetric, cannot make m = 4 from m = 0. So at least the
l = 4 part of the drift has the symmetry of the Cauchy grid. The l = 6 ratio is −0.34 (cubic: −1.87), so l = 6 has a
further, axisymmetric part. The grid: level 0 spacing 2 to 80 (the outer boundary), level 1 spacing 1 to 40; the
r = 30 sphere lies 10 from the level-1 faces along the axes, the r = 50 sphere crosses the level-1 box.

**Test G (known answer, the characteristic side). Prediction before the run.** Schwarzschild and Kerr (a = 0.7),
M = 1, R = 20, l_max 12, 12 radial points, du 0.2, to u = 160, seen from coordinates deformed radially,
X = x (1 + ε(t) F), F = K₄ + (z²/r² − 1/3) (the cubic l = 4 harmonic and an l = 2, m = 0 part), with ε rising slowly
from 0 to 0.05 over the whole run (ε₀ (1 − cos(πt/160))/2): pure gauge, so no news and a constant h. Prediction: the
characteristic evolution passes: max |N| (u ≥ 20) below 1e-5 for Schwarzschild, and for Kerr within 1e-5 of the
undeformed Kerr run; h's change over [40, 160] in (2,0), (4,0), (4,4), (6,0) within 1e-4 of the undeformed run. If it
fails at the scale of the binary's drift (1e-3 per M in h40), the cause is in the characteristic code.

**Test R (the record's own content). Prediction before the run.** The stage 0 record (t = 0 … 250, the same set-up as
stage A), Bondi-like boundary values of the worldtube averaged over 20 M windows: R/R₀₀ − 1, rJ, r∂_uJ, β in (2,0),
(4,0), (4,4), (6,0), (6,4). Prediction: at r = 30 the (4,0) and (4,4) parts of rJ (or R) carry a steady, slowly changing
non-orbital part in the cubic ratio ≈ 0.6, and r∂_uJ in (4,0), (6,0) a steady non-zero mean after the merger, larger in
r ∂_u J at r = 30 than at r = 50 (by more than 3); at r = 50 the same signs as h's drift there.

### Step 2 (read-only first look): the high-l news is not noise at the 1e-4 level, it is 1e-2
Over the whole first-judgement record, at both radii, the news in the modes the reference has near zero is large:
rms of N over [−150, −60] M before the peak (r = 30 / r = 50 / reference): (8,0) 2.0e-2 / 1.5e-2 / 3e-9, (6,0) 1.0e-2 /
7.1e-3 / 6e-9, (8,6) 1.0e-2 / 1.1e-2 / 4e-7, (6,6) 5.3e-3 / 2.8e-3 / 1.2e-4, (7,2) 8e-4 / 1e-3 / 3e-9; (4,4) 2.3e-3 / 2.2e-3
/ 1.7e-3 (right within 30 %). It starts when the junk reaches the worldtube (u ≈ 10) and lasts to the end, mostly at
frequencies below 1.5/M. So "l = 7, 8 noisy at r = 50" understated it: every mode with l ≥ 6 carries spurious news of
order 1e-2 at both radii, and through |N|² it enters J_E (the 4 % change from l ≤ 6 to l ≤ 8 at r = 50).

**Test N (where it comes from). Prediction before the runs.** `roemer cce` on the stage 0 record (same set-up as
stage A), u = 0 … 120 (the inspiral), at r = 30 and r = 50; measured: rms of N in (4,4), (6,0), (6,6), (8,0), (8,8) over
[40, 120]. Variants: base (l_max 16, 12 radial points, du 0.2, l_filter 14, record l ≤ 14); 16 radial points; du 0.1;
record l ≤ 6 (`--l-record 6`). Prediction: the spurious news comes from the record: radial points and du change the rms
of (6,0), (8,0), (8,8) by less than 20 %; with the record cut to l ≤ 6 the (8,0) and (8,8) news fall by more than ten
times (the l = 8 news is the record's l = 8 content carried to null infinity, not made by the evolution), while (6,0)
stays within 30 %. If instead the l = 8 news stays with the record cut to l ≤ 6, it is made inside the characteristic
evolution (an instability or a coupling of the lower modes), and the evolution is the suspect.

### Results of tests R and G: the characteristic code is the suspect, not the record
**Test R** (record diagnostic `record_content_diagnostic`, stage 0 record): the worldtube's rJ (4,0) grows steadily at
both radii (r = 30: 1e-4 → 4.7e-3 by t = 240; r = 50: −1e-4 → 9.0e-3), but that is in the Cauchy gauge and larger at
r = 50, the opposite of the drift at null infinity; after the merger the mean of r∂_uJ is not larger at r = 30
((4,0) −9e-5 against +1.7e-4; (6,0) −1.7e-5 against −2.0e-5), and the cubic ratio cannot be seen under the orbiting
(4,4) mode. **The prediction failed**: nothing in the record's own content marks r = 30 out. (The rms of r∂_uJ in
(6,0), (8,0) is 4e-4 … 1e-3 at both radii, while the news at null infinity in those modes is 1e-2: ten to twenty times
more, where a consistent outgoing field of l = 8 at ωr ≈ 4 would arrive about thirty times weaker.)

**Test G** (`deformed_gauge_diagnostic`, Schwarzschild M = 1, R = 20, l_max 12, ε₀ = 0.05): **fails, far outside the
prediction.** Undeformed: |N| 4e-11. Cubic deformation alone: |N| grows exponentially from 2.5e-6 at u = 10 (ε only
5e-4 then) through 8e-3 at u = 40 to O(1) at u = 100, h60 −1e-3 at u = 50, −1 at u = 100; with the l = 2 part as well
the evolution is not finite at u = 143. The axisymmetric l = 2, m = 0 deformation alone grows too, more slowly:
|N| 6e-7 at u = 40, 7e-3 at u = 150, with h60 and h40 growing while h20 hardly moves (h60 +9e-4 by u = 150, h20 1e-6):
the same pattern as the binary's drift (largest in h60, an even-l, m = 0 growth). So the characteristic evolution has
an instability that a worldtube with an angle-dependent Bondi radius that changes in time sets off, in the high-l
modes; Kerr (a static R(θ) ∝ a²/R²) and the bouncing black hole (mostly l = 1) were too mild to show it.

**Predictions before the next runs (cubic deformation alone, ε₀ = 0.05 unless stated):** (i) it is a linear instability:
ε₀ = 0.005 gives |N| ten times smaller at each time up to u = 60, with the same e-folding time (about 5 M over
[20, 40]); (ii) it lives at the top of the spectrum: the largest |N| is in l ≥ 8 at u = 40, and with the volume's
constant-Bondi-radius conversion (`BondiEths`, the 0.12 fix of plan_cce_gate.md section 12) switched off for the
diagnostic the growth is gone (|N| stays below 1e-3 to u = 160, an O(ε) error instead of a growth), so the conversion
terms, as evaluated on the grid, drive it.

**Results.** (i) Wrong: not a linear instability. With ε₀ = 0.005 the news is 1000 times smaller at u = 10 … 40
(2.4e-9 against 2.4e-6 at u = 10), so |N| ∝ ε³ early, and in time it follows ε(t)³ ∝ t⁶ (×62 from u = 10 to 20,
t⁶ gives 64); h60 falls faster still (×4e4). The largest news is in (12, 0), the top mode of l_max 12, above
l_filter = 10: the error sits where the deformation's ε³ content (F³ of an l = 4 pattern reaches l = 12) meets the
grid's top. (ii) Wrong: without the volume Jacobian the growth is the same (|N| 8.6e-3 at u = 40, not finite at
u = 145). **Test N** (record, r = 30, u ≤ 120): radial points 16 and du 0.1 leave the rms of the high-l news unchanged
(as predicted), but with the record cut to l ≤ 6 the (8,0) news only halves (1.9e-2 → 9.7e-3) and (6,6) rises: the
l = 8 news is made inside the characteristic evolution, not carried from the record (prediction wrong). Together with G:
**the evolution makes spurious news at the top of its angular spectrum from content that lies above l_filter, and
on strong enough data it runs away**; the binary's even-l drift and its high-l news are the suspects of the same
defect.

**Predictions before the next runs (cubic deformation, ε₀ = 0.05):** (iii) a truncation effect at the top: with
l_max 16 (l_filter 14) the news falls by more than ten times at u = 40 (the ε⁴ content at l = 16 instead of ε³ at
l = 12); (iv) the per-l spectra show which field carries it: J at null infinity in l ≤ l_filter stays small (J is
filtered), while e^{2β} at null infinity and ů − û (not filtered: the inertial time was left unfiltered in 0.12,
plan step 1) carry the growing content at l = 11–12, and the news' term e^{−2β} ð̄ð̄ e^{2β} brings it into N.

**Results (iii), (iv).** (iii) l_max 16: the news at u = 40 falls 14 times (6.0e-4 against 8.3e-3), h40 and h60 at
u = 60 by 140 and 130 times; the largest news stays in the top mode (16, 0); but it still grows and the evolution is not
finite at u = 150. Prediction held in number, but the growth is only delayed. (iv) Spectra (l_max 12): the content
above l_filter that grows is in e^{2β} at null infinity (l = 12: 1e-8 at u = 10 → 4e-3 at u = 90; l = 10: 1e-9 →
9e-4) and so in ů − û (l = 12: 2e-8 → 6e-2); the news' ð̄ð̄ multiplies it by about l². Partly as predicted. The
evolved J (filtered) carries none of it; e^{2β} is a pointwise nonlinear function (β integrated from β̂ = β − ½ ln ω̂,
ω̂ a square root of Jacobian products) and is never filtered.

On the scale: the binary's worldtube is far rounder than this test (R/R₀₀ in l = 4: 1e-6 … 8e-6, against about 1e-2
here), so the test's runaway is a fragility of the evolution, not yet shown to be the binary's drift.

**Prediction before the runs (binary, stage 0 record, r = 30, u ≤ 120): convergence with the characteristic grid.**
l_max 20 (l_filter 18) and l_max 24 (l_filter 22), the record whole (l ≤ 16, `--l-record 16`), against the 0.12
setting (l_max 16, record ≤ 14): if the binary's high-l news and even-l drift are this top-of-spectrum error, they
fall with l_max: the rms of N(8,0) over [40, 120] from 1.9e-2 to below 5e-3 at l_max 24, and the change of h60 over
[40, 120] (−3.5e-2) by more than five times, while (2,2) stays within 1e-3 relative.

**Result: the drift is a resolution effect of the characteristic grid; the high-l news is not.** Stage 0 record,
r = 30, u ≤ 120, means of h over 20 M windows ending at u = 120 (l_max 16 record ≤ 14 / l_max 20 record ≤ 16 /
l_max 24 record ≤ 16): h40 +0.0162 / +0.0022 / +0.0013; h60 −0.0331 / −0.0015 / +0.0007; h20 −0.0878 / −0.0845 /
−0.0844; (2,2) unchanged. So the slow growth of h40 and h60 at l_max 16 is gone at l_max 20 and 24, which agree with
each other within 1e-3: the drift was the characteristic evolution under-resolving the binary's angular content at
l_max 16 (it changes h20 by 3e-3 by u = 120 too). As predicted for the drift (more than five times). **The rms of the
high-l news does not change at all** (N(8,0) 1.90e-2, (6,0) 1.09e-2, (8,8) 7.2e-3 at l_max 16, 20 and 24; also with 16
radial points, du 0.1): that part of the prediction failed, and it is a separate question (step 2).

Prediction before the run: l_max 20 with the record cut to l ≤ 14 gives the same h40, h60 as with the record ≤ 16
within 2e-3 (the record's l = 15, 16 no longer matter once they lie below the filter, l_filter 18).

### Step 2 result: the high-l news is in the record (Cauchy noise at ω ≈ 1.1), and no characteristic setting removes it
The spurious news (l_max 20 output, u in [30, 118], r = 30) has no power below ω = 0.6: (8,0) peaks at ω = ±1.14, 100 %
of its power in 0.6 < |ω| < 3; (6,0), (4,0), (6,6), (8,8) the same (ω 0.9 … 1.7), while (2,2) sits at 0.07 and 0.14.
Nothing in a q = 1 inspiral oscillates at ω ≈ 1.1 (a period of 5.5 M) in l = 8, m = 0. The record has it: in the
recorded modes (stage 0 record, both radii, detrended over [30, 118]) the part in 0.8 < ω < 1.8 is nearly all of the
variation for every l ≥ 4: lapse (8,0) 4.3e-5 of 4.5e-5, (12,0) 8.2e-5 of 8.2e-5; γ_zz (8,0) 7.7e-5 of 8.0e-5; and the
same at r = 50. Carried to null infinity this is about ωR δg ≈ 2e-3, and the news' ð̄ð̄ on the spin-0 β (√((l−1)l(l+1)
(l+2)) = 71 at l = 8) brings it to 1e-2, as seen. It does not change with l_max (16, 20, 24), radial points (16) or du
(0.1), as test N showed, and halves when the record is cut to l ≤ 6 (the lower modes' own noise remains). So the
answer to step 2 is the record, not the filter, the radial points or the time step; no setting of the characteristic
evolution removes it, and a low-pass in time would also cut the physical ringdown of the high modes (ω of l = 8 near
2), so it would not be principled. It has to be removed at its source (the Cauchy evolution: likely a gauge or
refinement-boundary oscillation; not studied here). Its effect on the memory is through |N|² in J_E (the l ≤ 6 → l ≤ 8
change at r = 50).

**Result:** l_max 20 with the record ≤ 14 against ≤ 16: h40, h60 within 1.8e-3 by u = 120 (h40 +0.0012 / +0.0022, h60
+0.0003 / −0.0015), closer still to l_max 24. As predicted.

**Predictions before the runs.** (a) Stage 0 record, l_max 20 (defaults otherwise), whole record to u = 250, both
radii: the means of h40 and h60 stay within ±5e-3 through the merger at both radii (at l_max 16, stage 0: h40 0.076,
h60 −0.185 at r = 30 by u ≈ 245), and over [−50, +40] M about the news peak Δh20 and Δ∫N20 du agree within 1e-3
relative. (b) Known answer for the choice of l_max: the deformed Schwarzschild of test G with ε₀ = 0.02 (K₄ and the
l = 2 part), T = 120, judged in l ≤ 8 (the output's modes): max |N| over u ≥ 20 and the change of h in (2,0), (4,0),
(6,0) over [40, 120] are more than ten times smaller at l_max 20 than at l_max 16.

**Results.** (b) held: deformed Schwarzschild, ε₀ = 0.02, at u = 110 the news in l ≤ 8 is 2.6e-4 at l_max 16 and 4.5e-6
at l_max 20 (58 times), h60 −3.2e-3 against −4.3e-5 (74 times); the largest news sits in (l_filter, 0) in both, and it
still grows at l_max 20, only later and smaller: the evolution remains fragile at the filter's edge on strongly
non-round worldtubes, and a larger l_max delays it rather than removing it. (a) failed in part: with l_max 20 on the
stage 0 record at r = 30, h40 stays within 0.006 to u = 250 (l_max 16: 0.068), but h60 still drifts after u ≈ 120,
to −0.029 by u ≈ 245 (l_max 16: −0.167): six times less, not gone.

**Prediction before the run:** l_max 24 on the stage 0 record at r = 30 to u = 250: h60 within ±0.01 at u ≈ 245
(converging: the drift at l_max 24 is less than half of that at l_max 20).

**r = 50 at l_max 20 (stage 0 record to u = 250):** h60 and h80 no longer drift (h60 within 0.002, h80 0.0035; at
l_max 16 −0.010 and +0.032), but h40 still does (−0.050 by u ≈ 245; l_max 16 −0.039), with h44 −0.029: h44/h40 = 0.58,
the l = 4 cubic harmonic's ratio (0.598). After the ringdown nothing physical has m = ±4 that does not rotate, and the
characteristic grid cannot make it from m = 0: this part is in the record, the Cartesian boxes' symmetry, and the
r = 50 sphere crosses the level-1 box (faces at 40). r = 30, inside level 1, has h44 within 0.005.

### Fix and test
`roemer cce` defaults to l_max 20 (`cce::cli::DEFAULT_L_MAX`; l_filter 18, so the whole record l ≤ 16 is used). Test
`deformed_worldtube_radiates_no_news` (the deformed Schwarzschild, ε to 0.02 over 120 M, to u = 70, at the default):
fails at l_max 16 (news in l ≤ 8 8.3e-6, h60 2.8e-5; marks 1e-6), passes at l_max 20 (3.9e-8, 1.3e-7).

**l_max 24 result (stage 0, r = 30, to u = 250):** h60 +0.003 at u ≈ 245 (l_max 20 −0.029, 16 −0.167), h40 +0.005,
h80 −0.001: the drift is gone, as predicted. But the memory itself moves with l_max: over [−50, +35] M about the news
peak, Δh20 = 0.05745 / 0.05853 / 0.06038 at l_max 16 / 20 / 24 with ΔJ_E,20 0.0624 throughout, so the balance-law
residual on this shortened window goes −7.9 % / −6.2 % / −3.3 %; h and ∫N agree to 5e-6 in all. The post-merger N60
falls −2.0e-3 / −7.3e-4 / −3.3e-4. Not yet converged in Δh20 between 20 and 24 (3 %).

**Prediction before the run:** l_max 28 at r = 30 to u = 250: Δh20 over [−50, +35] within 1 % of l_max 24's (0.0604),
the residual on that window within ±3 %.

**l_max 28 result:** Δh20 over [−50, +35] M 0.06028 against 0.06038 at l_max 24 (0.17 %), residual −3.4 % against
−3.3 %; h40, h60, h80 within 5e-4 of l_max 24 to u = 250. As predicted: converged at 24. **The default becomes
l_max 24** (l_filter 22, the whole record l ≤ 16 used).

**r = 50 at l_max 24 (stage 0, to u = 250):** h60 within 0.0034, h80 −0.006; h40 −0.050 and h44 −0.029 by u ≈ 245,
the same as at l_max 20 (−0.050, −0.029): the cubic drift at r = 50 does not depend on the characteristic grid; it is
the record's.

## The second judgement (written before it is run; the marks M0, M1, M2, G4 of 827f291 unchanged)

**This is the second judgement of the memory claim.** The first (21 Dec 2026, feat/memory 41529e5, l_max 16) failed:
M1 17.3 % at r = 30, M2 0.9498 at r = 50 (verification/orbiting-binary/results/memory/README.md). What changed since:
1. `roemer cce` evolves at l_max 24 by default (was 16; l_filter 22, so the whole record l ≤ 16 is used). Reason:
   steps 1 above. The even-l, m = 0 drift at r = 30 was the characteristic grid under-resolving the record (known
   answer: `deformed_worldtube_radiates_no_news`, fails at 16); the strain converges at 24 (0.2 % from 28).
2. Nothing else in the code that makes h, N or J_E. The record is the same (stage A, `binary_r1_cce_long.h5`), the
   tool the same (`benchmarks/tools/memory_gate.py`), the window and the modes (l ≤ 8) the same.

What did not change, and why: the high-l news (order 1e-2 in l ≥ 6, at ω ≈ 1.1) is in the record (step 2) and no
characteristic setting removes it; the r = 50 h40 drift with the cubic symmetry is in the record too. Both stay.

**Predictions** (from the stage 0 runs; stage A reaches +80 M, stage 0 only +35 M at r = 30): M0 below 1e-4 at both
radii. r = 30: the balance-law residual on [−50, +35] went from −7.9 % (l_max 16) to −3.3 % (24); on the full window
the first judgement had −17.3 %, with the post-merger fall of h20 at l_max 16 (N20 after the merger) as the main
part; I expect M1 at r = 30 between −3 % and −8 %, so passing is likely but not sure; M2 at r = 30 near 0.99 (J_E
hardly moves with l_max: 0.0624 at 16, 20, 24). r = 50: the change of l_max hardly moves h20 there (the 20 M window
means of h20 at l_max 16 and 24 differ by a nearly constant 2e-3 from u = 160 to 250, so their changes agree within 5e-4), and J_E's l = 7, 8 noise is the record's: M1 near 4 %
(pass) and M2 near 0.95, at the edge as before; I expect M2 at r = 50 to fail narrowly again (0.94–0.955). G4 passes
at both. So the most likely outcome: r = 30 passes all marks, r = 50 fails M2 by the record's noise; as the first
judgement read the plan (a claim needs one worldtube that passes every mark; "claims memory from r = 50 only and says
why" above), 0.13 would then claim memory from r = 30 only, saying why r = 50 misses. Whether that reading stands is
the Author's call.
