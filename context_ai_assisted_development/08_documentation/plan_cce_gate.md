# 0.12 gate: Cauchy-characteristic extraction against SXS:BBH_ExtCCE:0001 (D33, D42)

Written 20 Dec 2026, 22:32–22:50 CET, **before any comparison of our CCE output with the reference was computed**.
The Author has pre-accepted the main session's recommendation for this criterion (log, 20 Dec 22:16); what follows
is that recommendation with its reasons. The pass marks below are not to be changed after the comparison; anything
learned from the comparison goes into a later section headed as such.

## 1. The reference: what SXS:BBH_ExtCCE:0001 is (read from the sources, 20 Dec 2026)

- Catalogue page (data.black-holes.org/waveforms/extcce_catalog.html, marked there as an older catalogue page): the
  ExtCCE catalogue exists "to allow for rigorous testing between Cauchy characteristic extraction (CCE) code in
  SpECTRE and the extrapolation code in scri". Row: SXS:BBH_ExtCCE:0001, alternative name `q1_nospin`, mass ratio
  1.0, spins (0, 0, 0) and (0, 0, 0), 20.78 orbits, data at doi:10.5281/zenodo.4734835. Strain and all five Weyl
  scalars; worldtube data at four radii, "the waveforms from the second smallest worldtube radius are recommended".
  Methods to cite: Moxon et al. 2020 (arXiv:2007.01339, the CCE scheme), Mitman et al. 2021 (arXiv:2011.01309,
  memory), Woodford et al. 2019 (arXiv:1904.04842, centre of mass), Iozzo et al. 2021 (arXiv:2010.15200,
  extrapolation).
- Zenodo record (resolves to record 10783245, published 2024-03-05, licence CC0): "Simulation of a black-hole
  binary system evolved by the SpEC code, with CCE extraction by the SpECTRE code, and additional post-processing by
  the scri module". Three resolutions Lev3–Lev5; CCE strain files `LevN:rhOverM_BondiCce_R{0070,0292,0513,0735}.h5`
  (worldtube radii 70, 292, 513, 735 M); extrapolated strain `LevN/rhOverM_Extrapolated_N{3,4,5}_CoM_Mem.h5`.
- `Lev5/metadata.json`: SpEC, initial data `BBH_SHK` (superposed harmonic Kerr, conformal thin sandwich),
  initial separation 16.022, initial orbital frequency 0.014383, ADM energy 0.99304, J_ADM 1.13269, masses 0.5 +
  0.5, spins < 1e-8, reference time 132.5 M, reference eccentricity < 2.4e-3, common horizon at t = 5973.4,
  20.78 orbits, **remnant mass 0.951619, remnant spin χ = 0.686442**.
- Files downloaded (only these, from the Zenodo record, to the scratch area, not into the repository):
  `Lev5:rhOverM_BondiCce_R0292.h5` (the reference), `Lev5:rhOverM_BondiCce_R0513.h5`,
  `Lev4:rhOverM_BondiCce_R0292.h5`, `Lev5/rhOverM_Extrapolated_N3_CoM_Mem.h5`, their JSON sidecars, `Lev4/5
  metadata.json`, `common-metadata.txt`. Read with the `sxs` Python package (2026.0.8). The BondiCce files carry no
  BMS frame fixing beyond what the record states; they are in the frame of their worldtube data.

**The reference's own spread, measured from the reference alone (20 Dec, 22:30; no Roemer data involved)**, (2,2)
strain mismatch over [−50, +80] M about the |h₂₂| peak, aligned as in section 4:

| Lev5 R0292 against | mismatch | peak \|h₂₂\| |
|---|---|---|
| (itself) | | 0.40395 |
| Lev4 R0292 (resolution) | 1.2e-6 | 0.40382 |
| Lev5 R0513 (worldtube radius) | 1.8e-3 | 0.39304 |
| Lev5 extrapolated N = 3, CoM, memory-corrected | 8.1e-3 (shift at +4.7 M, near the ±5 M edge) | 0.39416 |

Re h₂₀ of the reference changes by 0.0626 over the window (0.0252 at −50 M, 0.0878 at +80 M; final 0.0878); the
other three files give 0.0626–0.0635. So the reference's resolution error is negligible here, but its own
worldtube-radius dependence is 1.8e-3 in mismatch and 2.7 % in peak amplitude; that is the floor of any
agreement we can claim.

Literature on CCE against extrapolation (Mitman et al. 2021, Phys. Rev. D 103, 024031, for this very system,
q1_nospin): the difference between the two methods is mostly in the m = 0 modes (the memory); their Fig. 7/8
mismatches are dominated by h₂₀, and the (2,2) mode is the same in both to well below our resolution error. Hence
**CCE does not make our (2,2) strain more accurate than the Cauchy run allows; what it must do is not make it worse,
give h without double time integration, and give the memory.** The SpECTRE CCE paper (Moxon et al. 2023,
arXiv:2110.08635) shows its BBH test (SXS:BBH:2096) at worldtubes 239–830 M; no CCE-vs-extrapolation (2,2)
mismatch number is given there.

## 2. Our run against it

Our gate run `binary_r1_cce` (4090, 19 Dec, 3901 s) is `verification/orbiting-binary/runs/binary_r1.toml` with two
`cce_worldtube` observers (r = 30 and 50, every 0.5, l_max 16), t_end = 250: Brügmann et al. 2008's R1 Bowen–York
binary (punctures m = 0.483 at ±3.257, momenta ±0.133; M₁ = M₂ = 0.505, E_ADM = 0.996), finest spacing M/32,
outer boundary 80. CCE outputs: `cce_r30.h5`, `cce_r50.h5` (l_max 16, 12 radial points, du = 0.2; modes l = 2…8;
u = 0…250).

| | SXS:BBH_ExtCCE:0001 | R1 (ours) |
|---|---|---|
| initial data | SHK conformal thin sandwich, eccentricity-reduced | Bowen–York punctures (junk radiation, eccentricity ~1e-2 class) |
| initial separation | 16.0 M | 6.5 coordinate units |
| orbits before merger | 20.8 | about 1.8 |
| worldtube radii | 70, 292, 513, 735 M | 30, 50 (outer boundary 80) |
| resolution | spectral, Lev3–5 | M/32 finite differences (M/38, M/48 exist without CCE) |
| remnant | 0.95162, χ 0.68644 | horizon: 0.9506, χ 0.6874 (M/32) |

Different separation, initial-data method and eccentricity mean **the inspirals cannot be compared**: the phase
evolution before the last ~2 orbits is not the same physical system. What can be compared fairly, because for an
equal-mass non-spinning binary the late inspiral, merger and ringdown are fixed by the masses alone (the residual
eccentricity of both is radiated away by then; Study 3's bump of ~0.05 rad 60 M before the peak shows the scale of
the difference that remains): the (2,2) merger–ringdown after time and phase alignment, the remnant through its
ringdown, and the memory's growth across merger in h₂₀ (our code produces h₂₀ directly).

Units: ours in M = M₁ + M₂ = 1.010 (u/M, r h/M), the reference in its own M (masses 0.5 + 0.5). The strain
conventions are the same by construction (spin weight −2, h = h₊ − i h×, the SXS/SpECTRE convention: guide page
"Conventions"), so **no conjugation is allowed** in the alignment: a wrong convention must show as a failure.

## 3. Numbers the marks are based on

- Study 3 (`verification/orbiting-binary/results/README.md`): our finite-radius-extrapolated (2,2) strain of the same
  binary at M/32, M/38, M/48 against SXS:BBH:1132 had mismatch 2.3e-2, 2.4e-2, 2.5e-2 over [−150, 80] M (first
  table; later replaced in that README by 1.7e-2 over [−150, +30] M with a better peak estimate). That strain comes
  from double time integration of Ψ₄ and does not converge; it is the number CCE must not be worse than.
- Study 3's Ψ₄ (2,2) mismatch, which converges: 3.5e-3 (M/32), 1.7e-3, 8.5e-4 over [−150, +30] M; ringdown
  frequency within 0.1–0.6 % and damping rate within 1.5–5 % of SXS (16 M fit window). This is what the Cauchy run
  supports at M/32; a clean strain (CCE needs no integration) should land near it, a few 1e-3.
- The reference's own worldtube spread: 1.8e-3 (section 1).
- Mitman et al. 2021: the (2,2) mode does not distinguish CCE from extrapolation at our level; m = 0 does.

## 4. The criterion (the recommendation, pre-accepted)

**Waveforms.** Ours: `strain` l2m2 (and l2m0) of `roemer cce` on each worldtube, divided by M = 1.010, u / 1.010.
Reference: Lev5 R0292 (the catalogue's recommended radius). Both interpolated (linear, on real and imaginary parts)
to a 0.1 M grid.

**Peak and window.** t = 0 at the maximum of |h₂₂| (parabola fitted to |h₂₂| over ±4 M about the largest sample,
as `benchmarks/tools/compare_catalogue.py`), separately for each waveform. **Window W = [−50, +80] M.**

**Alignment and mismatch.** M(a, b) = 1 − max over shift s ∈ [−5, +5] M (step 0.025 M) and constant phase φ of
|Σ a(t) b*(t + s) e^{iφ}| / (‖a‖ ‖b(·+s)‖), sums over the window's grid points of a (flat noise). No conjugation.

**Data sufficiency.** The full window needs both records to reach the peak + 80 M + a 5 M margin (the end of the
time interpolation). If they do not, the same marks are evaluated on the common window [−50, T], T = min over the
two radii of (end of record − 5 M), rounded down to a whole M, and the result is **provisional: it is reported but it
does not decide the gate**; stage A below provides the full window. (Expected from Study 3's peak times, not from the
CCE output: the |h₂₂| peak at u ≈ 191 (r = 30) and ≈ 212 (r = 50) in code units, so the existing records end about
58 M and 37 M after it, T ≈ 32 M.)

**G1: the (2,2) strain against the reference** (judged), for each radius separately:
- pass: M ≤ 1.0e-2 at both radii;
- fail: M > 2.3e-2 at either radius (worse than Study 3's finite-radius extrapolation);
- in between: undecided; stage B decides (section 5).

**G2: worldtube independence** (judged): pass if M(r = 30, r = 50) < min(M(r = 30, ref), M(r = 50, ref)), or if
M(r = 30, r = 50) ≤ 1.8e-3 (the reference's own R0292–R0513 spread over the same window); fail otherwise.

**G3: the remnant through its ringdown** (judged when the record reaches +45 M after the peak at both radii, else
reported only): straight-line fits of the unwrapped phase and of log |h₂₂| over [+10, +40] M after the peak give ω
and γ, the same fit on the reference. Pass: |ω/ω_ref − 1| ≤ 2 % and |γ/γ_ref − 1| ≤ 10 % at both radii. (Reported,
not judged: M_f and χ_f from ω and γ by inverting Berti, Cardoso & Will 2006 (gr-qc/0512160) Table II, l = m = 2,
n = 0, cubic interpolation in j; against the reference's metadata remnant 0.95162, 0.68644 and our horizon
values.)

**G4: the memory** (judged): Δh₂₀ = mean Re h₂₀ over [+70, +80] M − mean Re h₂₀ over [−50, −40] M (in the
provisional case [T − 10, T] for the first); pass if Δh₂₀(ours) / Δh₂₀(ref) ∈ [0.8, 1.2] at both radii. The memory
accumulated before the window differs (20.8 orbits against 1.8) and is not compared; the growth across merger is
the same physics. A supertranslation between the frames shifts h₂₀ by a constant and does not change Δh₂₀.

**The gate passes** when G1–G4 all pass on the full window. Any fail → the gate fails and goes to the Author (no
rented run). G1 undecided with G2 passed → stage B.

**Reported, not judged:** the whole records and their plot; the peak |h₂₂| ratio and the frequency at the peak;
the shift and phase found; the news and Ψ₄ (2,2) mismatches over the same window; the (3,3), (4,4) and (2,1)
strain mismatches (same alignment, shift and phase taken from (2,2), phase scaled by m/2); the comparison with Lev5
R0513, Lev4 R0292 and the extrapolated N3 reference; our CCE against our own extrapolated `waves` strain of the
coarse R1 run where they overlap; G1 for r = 30 on its own longer window in the provisional case; the early
transient of the first hypersurface; the BMS frame (not fixed on either side).

## 5. Runs, stages and stopping rule (D42)

The first gate run ends at t = 250, which (section 4) does not reach 80 M after the peak. The Author pre-approved a
run for this comparison with a total limit of $70 (20 Dec). Run files (all `roemer check`ed 20 Dec, 22:45, memory
from the check; times scaled from the measured runs by points × steps):

| Stage | Run file | Spacing | Memory (check) | Where | Time | Cost |
|---|---|---|---|---|---|---|
| A | `verification/orbiting-binary/runs/binary_r1_cce_long.toml` | M/32 | 4.2 GB, 2.67 M points | our RTX 4090 | about 1.4 h (3901 s for t = 250 → ×1.28) | $0 |
| B1 | `verification/orbiting-binary/runs/binary_r1m_cce.toml` | M/38 | 7.5 GB, 4.76 M points | our 4090 (about 3 h) or a rented H100 | H100: about 1.9 h (Study 3: 5313 s for t = 250) | ≈ $5–6 (H100 SXM community $2.69/h, read 20 Dec) |
| B2 | `verification/orbiting-binary/runs/binary_r1f_cce.toml` | M/48 | 14.4 GB, 9.06 M points | our 4090 (about 7 h) or a rented H100 | H100: about 3.6 h (10124 s → ×1.28) | ≈ $10–11 |

All three fit the 24 GB card, so D42's "own card first" applies to stage B too; renting B1 and B2 in parallel (D28)
only saves the 10 h of card time, for about $16 plus setup, well inside the $70.

Each run is the Study 3 run file with t_end 320 (instead of 250) and the two worldtubes. After each: `roemer cce
RUN.h5` for each worldtube (l_max 16, radial 12, dt 0.2: the settings of the first gate run), then the criterion.

**Stopping rule, fixed now:**
- After stage A: all of G1–G4 pass → gate passed, stop. G2 fails, or G1 fails (> 2.3e-2), or G4 fails → stop,
  gate failed, to the Author with the numbers; no stage B (resolution does not cure a worldtube or extraction
  fault). G1 undecided (1.0e-2 < M ≤ 2.3e-2) with G2 passed → stage B. G3 failing alone → to the Author before
  stage B.
- After stage B: pass if G1 at M/48 is ≤ 1.0e-2 at both radii **and** the r = 30 mismatch falls monotonically
  M/32 → M/38 → M/48; otherwise the gate fails and goes to the Author. Stage B is not extended beyond these two runs
  without asking.

## 6. After the first comparison (written 20 Dec 2026, 22:41 CET, after it; sections 1–5 unchanged)

A correction of times only: the clock times written into sections 1 and 5 ("22:32–22:50", "22:45", "22:30") were
estimates written ahead; the file was committed at 22:34:00 CET (431dca5), the `roemer check`s ran just before that,
the reference-only numbers of section 1 at about 22:26. The commit time is the authority.

The comparison (`verification/orbiting-binary/results/cce/README.md`, computed 22:37 with the criterion as committed in
431dca5 at 22:34) was **provisional** (records end 62 M and 41 M after the peak; window [−50, +36] M) and **failed as
written**: G1 0.30 / 0.25, G4 0.11 at r = 30. Diagnosis (reported, not judged): both strains carry a slow,
non-oscillating part in h₂₂: the reference a constant of about 0.03 (its BMS frame), ours 0.1–0.2 with a drift
(largest at r = 30, also in h₂₀); the peak alignment breaks on it. The news agrees to 1.1e-4 / 1.4e-4, and strains
rebuilt from the news on both sides the same way agree to 6e-4 – 3e-3. The criterion did not foresee the frame
offset in the reference itself; that is the main session's mistake in this plan, named here.

Nothing above is changed. **Proposed for the Author (not decided; it applies only to data that do not yet exist):**

- **Stage 0 (new, before stage A; CPU, minutes, $0):** `roemer cce` again on the existing worldtube record
  (`binary_r1_cce.h5`, 32-thread machine) with `--t-start` 40, 60, 80, the rest as before. Stopping rule: if some
  start time gives at both radii a G4 ratio in [0.8, 1.2] and a mean |h₂₂| over the last 10 M of the record at most
  twice the reference's level over the same times after its peak, stage A uses that start time; otherwise stop and
  look for the drift in the code (the strain's slow part), with no run.
- **The criterion for stage A, options:**
  (A) keep section 4 as written: G1 then fails on the reference's own frame offset even for a perfect waveform;
  (B, recommended) G1 judged on the strains rebuilt from each side's news by fixed-frequency integration with the
  same cut-off ω₀ = 0.067 (Study 3's), with the same marks (≤ 1.0e-2 pass, > 2.3e-2 fail), plus the news (2,2)
  mismatch aligned at its own peak with the same marks; G2, G3 (ω and γ fitted on the rebuilt strain) and G4 (on
  the raw h₂₀, which keeps the drift honest) as written. Caveat for the Author: the present data already give
  6e-4 – 3e-3 on that measure, so (B)'s G1 is not a blind test on these data; G4 and the full window of stage A are;
  (C, after 0.12) fix the BMS frame on both sides (superrest frame, Mitman et al.); it needs Ψ₀–Ψ₃ from our CCE,
  which writes only h, N and Ψ₄ today.
- Stages A and B, their files, costs and stopping rule: as section 5, with stage 0's start time.

## 7. Decision (2026-12-20 22:56 CET; the Author had pre-accepted the main session's recommendations for 0.12)

Option **(B)** for every comparison from now on, as written in section 6, with its caveat stated wherever the result
is reported: on the present data (B)'s G1 is not blind; G4 on the raw h20 and stage A's full window are. Stage 0
first, then stage A on our own RTX 4090 when the card is free, stage B only if section 5's rule sends us there
(rentals within the Author's limit of $70).

## 8. Stage 0 result and proposal (20 Dec 2026, 23:11 CET)

Stage 0 ran on the 32-thread machine (560d662; T = 40, 60, 80 at r = 30 and 50; T = 60 at r = 30 stopped at u =
243.2, not finite). **By section 6's rule no start time passes** (table and numbers:
`verification/orbiting-binary/results/cce/README.md`, "Stage 0"): **stop, look for the drift in the code, no run.**

Finding: on the binary's worldtube data the characteristic evolution has an error that grows with u for every start
time, much faster for later starts (all-mode norm of h up to 10–58 by u = 245, against 0.3–0.7), witnessed by the
odd-m modes that the binary's symmetry forbids (8e-10 relative in the Cauchy run's Ψ₄; in our strain 1e-4 at the
start, 0.29 at u = 240 from t = 0 at r = 30, 9–20 for the later starts). The T = 60 blow-up is the end of the same
growth. It bears on the rule only in that T = 60 had one radius; T = 40 and 80 fail at both radii anyway.

**Proposed (not decided):**
- No stage A until the growth is understood: a longer Cauchy run would only give the error more time.
- Diagnosis on the processor, $0, no card: (1) on the existing record, `roemer cce` from t = 0 with du 0.1, l_max
  12 and 24, radial 8 and 16, watching the odd-m norm: growth that changes with du or l_max is numerical, growth that
  does not points at the data or the equations; (2) a long test on known data: the rotating Schwarzschild worldtube
  (Barkett et al. VI C, now to u = 10) and the Teukolsky wave to u = 300, with the odd-m norm and the all-mode norm
  as the monitored quantities; (3) the aliasing hypothesis (33 φ points, m → m ± 33 flips parity): an even number
  of φ points, or dealiased products, must keep the odd-m modes at round-off for π-symmetric data. Fixes go in with
  a test that fails today (the odd-m norm of a π-symmetric long evolution).
- Then stage 0 again (t = 0 and the later starts), then stage A on our own card with the start time the rule picks.

## 9. Diagnosis (decided 20 Dec 2026: section 8 as proposed). Predictions written before each step is run

Record: `binary_r1_cce.h5` (copied to the laptop). Monitors for every extraction: the odd-m norm of h (all l ≤ 8,
m odd; it must vanish by the binary's symmetry under a rotation by π about z) and the all-mode norm of h, at
u = 50, 100, 150, 200, 240.

Seen before the predictions (23:20, read from the record, no extraction): the record's own symmetry-violating
content. Each function's spherical-harmonic modes of the wrong m-parity (odd m for γ_xx, γ_yy, γ_zz, γ_xy, α, β^z;
even m for γ_xz, γ_yz, β^x, β^y) are 1e-8 at t = 5 and about 1e-4 absolute at t = 125 and 250 at r = 30 (γ_xx: 1.4e-4
against 3.2e-2 of right parity; α: 1.1e-4 against 9.5e-4). That level fits the observer's 4×4×4 Lagrange
interpolation of the waves at spacing 1 (kh ≈ 0.55 for the ringdown; the sphere's points are not π-symmetric with
33 points in φ), so the data carry errors of order 1e-3 relative in their non-spherical part, of which the wrong
parity is the visible share.

**Step 1 (du, l_max, radial; from t = 0 and from t = 80, r = 30).** Runs: the default (du 0.2, l_max 16, radial 12)
against du 0.1; l_max 12 and 20 (the record holds l ≤ 16, so 20 only refines the evolution); radial 8 and 16.
Prediction: from t = 0 the odd-m and all-mode norms change by less than 30 % between these settings (the error comes
with the data and is converged in the evolution); from t = 80 the growth is a property of the evolution and its rate
changes with l_max (faster with more modes if it is driven by the angular nonlinear terms) and hardly with du or
radial points. If instead from t = 0 the norms also change strongly with l_max, the drift of the first comparison is
the evolution's, not the data's.

**Step 2 (long known-data tests to u = 300).** The rotating Schwarzschild worldtube (Barkett et al. VI C,
Kerr–Schild, r = 3M, ω = 0.1) and the Teukolsky wave (α = 1e-4) to u = 300 at du 0.2, l_max 16. Prediction: both stay
bounded (h of rotating Schwarzschild below 1e-6, the Teukolsky wave's odd-m modes at round-off and its error not
growing after the pulse has left): the evolution is not unstable on smooth data; the growth needs dynamic,
non-band-limited worldtube data.

**Step 3 (aliasing).** (a) An even number of φ points (2 l_max + 2) in the evolution grid; (b) the record
symmetrised (wrong-parity modes removed). Prediction: with the record symmetrised and an even φ grid the output's
odd-m norm stays at round-off (≤ 1e-12) at all u; with the record symmetrised and the odd grid it grows from round-off
(aliasing seeds it); the all-mode growth of the later starts is not cured by either (it is not a parity effect).

### Step 1 result (23:28)

Odd-m norm / all-mode norm of h at u = 50, 100, 150, 200, 240, r = 30:

| run | 50 | 100 | 150 | 200 | 240 |
|---|---|---|---|---|---|
| t0 default (l16, N 12, du 0.2) | 1.1e-2/0.31 | 3.8e-2/0.30 | 6.0e-2/0.47 | 0.15/0.67 | 0.28/0.67 |
| t0 du 0.1 | same to the digits shown | | | | |
| t0 radial 8 / 16 | 1.1e-2/0.31 | 3.5e-2 / 4.3e-2 | 5.6e-2 / 6.6e-2 | 0.14 / 0.17 | 0.27/0.67 / 0.31/0.70 |
| t0 l_max 12 | 1.2e-2/0.31 | 3.7e-2/0.30 | 7.1e-2/0.46 | 9.2e-2/0.56 | 0.12/0.28 |
| t0 l_max 20 | 1.2e-2/0.31 | 1.6e-2/0.29 | 1.7e-2/0.44 | 4.9e-2/0.55 | 0.14/0.29 |
| t80 default | | 0.12/0.44 | 2.6/5.4 | 9.1/24 | 17/53 |
| t80 du 0.1 | same | | | | |
| t80 radial 8 / 16 | | 0.10 / 0.14 | 2.0 / 3.1 | 8.2 / 10 | 17/50 / 19/60 |
| t80 l_max 12 | | 6.5e-2/0.41 | 0.78/1.5 | 4.0/6.7 | 9.8/16 |
| t80 l_max 20 | | 5.8e-2/0.40 | 5.8e-2/0.74 | 6.2e-2/0.87 | 0.12/0.62 |

Against the prediction: du and the radial points indeed hardly matter (the time integration and the radial
collocation are not the cause), but l_max matters at both start times, and not monotonically: the growth is worst at
l_max 16, slower at 12, and nearly gone at 20. The early odd-m level (1.1e-2 at u = 50 from t = 0) is the same at all
settings: that part comes with the data. What distinguishes l_max 20 from 16 for this record (l ≤ 16): at 16 the
filter (l ≤ l_max − 2 = 14) removes from H the modes 15–16 that the boundary data still carry, at 20 the filter
(l ≤ 18) is above every recorded mode.

**Step 1b predictions (written before the runs):** t80 at l_max 16 with (a) the record truncated to l ≤ 14
(`--l-record 14`): the growth disappears as at l_max 20, if the cause is boundary data above the filter;
(b) the gauge (x^A, inertial time) filtered every step (`--gauge-filter`): no change, if (a) is the cause;
(c) an even φ grid (`--n-phi 34`): the odd-m norm drops in the first 20 M (no aliasing seed from the grid) but the
growth stays.

### Step 1b result (23:43) and what the instrumentation shows

t80, r = 30, at u = 100/150/200/240 (odd-m / all-mode): `--l-record 14` 8.4e-2/0.41, 1.8/2.0, 8.0/8.6, 17/19;
`--gauge-filter` 6.9e-2/0.41, 0.72/1.1, 3.1/3.8, 7.3/8.7; `--n-phi 34` 6.7e-2/0.43, 1.4/4.9, 6.3/23, 15/52; t0 with
`--l-record 14`: 0.18/0.43 at 240 (default 0.28/0.67). None cures the growth; (a) and (b) slow it, (c) hardly. All
three predictions of step 1b are wrong in the part that mattered: neither the data above the filter nor the
gauge's unfiltered modes nor the odd φ grid is the cause on its own.

Instrumented (a temporary `ROEMER_CCE_DEBUG` line every 10 M): at l_max 16 from t = 80 the inertial time's spread
over the sphere grows steadily (u_in − u from −0.04 … 0.05 at 90 to −1.7 … 1.3 at 190) and J at null infinity grows
from 5e-6 to 4e-3; the strain's term ð²u_in (a factor √24 ≈ 4.9 on l = 2) then dominates h (h₂₀ reaches −14). At
l_max 20 from t = 80 the spread stays within −0.03 … 0.15 and J at null infinity at 1e-5. From t = 0 at l_max 16 the
spread stays within 0.06 … 0.19 to u = 120. So the growth sits in the outermost radial point's angular dynamics, and
it depends on the angular grid's size relative to the content of the fields.

**Step 1c predictions (written before the runs):** the angular aliasing of nonlinear products is the mechanism.
Then at fixed filter l_filter = 14 the growth from t = 80 falls as the grid grows: l_max 16 (default) grows,
l_max 20 and 24 stay bounded; and at l_max 16 a lower filter (12) slows it while no filter (16) makes it worse.

### Step 1c result (23:50): the angular filter is the cause

From t = 80 at r = 30, to u = 200 (u_in spread and J at null infinity from the instrumentation):

| l_max / l_filter | result |
|---|---|
| 16 / 16 (no filter) | **bounded**: u_in − u within −0.01 … 0.18, J at scri 2e-5; odd-m 6e-2, all-mode 0.88 at u = 200 |
| 16 / 14 (default) | grows (24 at u = 200) |
| 16 / 12 | grows faster, not finite at u = 189.8 |
| 20 / 18 (default at 20) | bounded (step 1) |
| 20 / 14 | not finite at u = 156.7 |
| 24 / 14 | not finite at u = 129.9 |

The prediction (aliasing) was wrong: a larger grid at the same filter makes it worse, no filter cures it. What
matters is the gap l_max − l_filter: the evolved J keeps modes above l_filter (from its first hypersurface, which is
not filtered) that never change again, because only H = ∂_u J is filtered, while β, Q, U, W and the gauge computed
from J and the boundary data do have content there. The frozen top modes of J fall out of step with everything
else, and the error grows secularly; the larger the gap and the more the worldtube data carry at high l (from t = 80
rather than from the nearly spherical t = 0), the faster. Step 1's non-monotonic l_max dependence fits: at l_max 20
with this record (l ≤ 16) the default filter (18) is above every recorded mode.

**Step 1d predictions (written before the runs):** filtering J itself to l ≤ l_filter (its first hypersurface and
after every step, `--filter-j`) removes the growth at the default l_max 16 / l_filter 14 and also at 24 / 14 (u_in
spread below 0.3, J at scri below 1e-4 to u = 200), with or without the gauge filter.

### Step 1d result and the fix (00:22, 21 Dec)

From t = 80 at r = 30 to u = 200 with J filtered too (`--filter-j`, a temporary option): l_max 16 / l_filter 14:
u_in − u within −0.09 … 0.27, J at scri 5e-5 (odd-m 0.11, all-mode 0.76 at u = 150); with the gauge filtered as well:
0.04 … 0.18, 3e-5, as with no filter at all; l_max 20 / 14 and 24 / 14 with J filtered: bounded (−0.35 … 0.36,
J at scri ≤ 1.2e-4). The prediction holds.

**Cause found: the angular filter was applied to H = ∂_u J only.** J's first hypersurface (from the worldtube data,
unfiltered) keeps modes above l_filter that H, filtered, never changes again, while β, Q, U, W and the angular gauge,
computed from J and the boundary data, have content there; the frozen top modes fall out of step and the inertial
time and J at null infinity run away. **Fix** (solver/src/cce/evolve.rs, `CceParams::filter_state`, default on):
the whole evolved state, J (also on the first hypersurface), the angular coordinates x^A and the inertial time, is
filtered to l ≤ l_filter after every step. CCE is post-processing on the processor only: no GPU path. Test
`off_centre_schwarzschild_in_a_rotating_frame_stays_bounded` (Schwarzschild 2M off the worldtube's centre, R = 10M,
coordinates rotating at 0.05 about the centre): the first version is not finite at u = 60.5, the fixed one is finite to
u = 120 and its J has no modes above l_filter (< 1e-14). All 16 CCE tests pass in release (Barkett et al. VI A–C,
Teukolsky through Z4c, the observer, the command).

**A second defect, found by that test and not fixed:** for a static Schwarzschild off the worldtube's centre by d
(no rotation) the spread of ů − û grows linearly in time, at a rate ∝ M d/R² (d = 0.5: 0.05 per M at R = 10, 0.011 at
20, 0.0026 at 40; d = 1 at R = 20: 0.022), the same at l_max 10 and 16 and at 8 and 12 radial points; through the
strain's ð²ů it makes |h| of 0.1 at d = 0.5, R = 10 and 2–7 at d = 2. In a stationary spacetime the inertial time's
rate must be the same in every direction, so this is an error of the formulation's boundary terms or of the
conformal factor's treatment (candidates: β on the worldtube, and the −½ ln ω̂ of β̂ against the conformal factor of
the asymptotic angular metric), not of resolution. For the binary at r = 30 the masses sit about 3.3 from the
centre; the effect there is not yet measured on its own. Diagnostic: the ignored test `off_centre_inertial_time_rate`.

**Stage 0 again, predictions (written before the runs):** with the fix the later starts no longer run away (all-mode
norm of h below 1.5 to the end of the record at both radii, odd-m below 0.2); whether the rule passes depends on the
second defect: I expect r = 50 to pass for some start and r = 30 to stay marginal on G4 (the r = 30 drift of the first
comparison was mostly the filter defect, but not all of it).

### Steps 2 and 3, and stage 0 again (00:50, 21 Dec)

**Step 2 (long runs on smooth data, to u = 300, l_max 16, 12 radial points, du 0.2; ignored test
`long_evolutions_on_smooth_data`):** the Teukolsky wave (α = 1e-4) stays at |h| 1.5e-8 after the pulse, no growth;
rotating Schwarzschild's |h| grows linearly, about 1.4e-7 per M at r = 3M and 4.7e-8 per M at r = 30M (4.2e-5 and
1.4e-5 at u = 300), odd m below 1e-9. The prediction (below 1e-6) was wrong for rotating Schwarzschild; the growth is
slow and linear, not an instability, and may be the time step's truncation error accumulating (not yet checked).

**Step 3 (aliasing), from t = 0 at r = 30, with the fix:** the record symmetrised (wrong-parity modes removed): with
33 points in φ the odd-m norm grows from 1.6e-3 (u = 50) to 4.6e-2 (u = 240); with 34 points it stays at 5e-10 …
1.2e-8. The all-mode norm is the same in both (0.52 at u = 240; 0.54 with the unsymmetrised record). The prediction
holds: the odd φ grid seeds the symmetry-forbidden modes by aliasing (m → m ± 33), but they are a witness of the
error and not the strain's slow part. An even φ grid (`--n-phi 34`) is a cheap improvement; not made the default yet.

**Stage 0 again (results README, "Stage 0 again, after the fix"):** no runaway any more at any start or radius, but
**the rule still fails at every start time** (late |h22| 2–15× the reference's level, G4 at r = 30 between 0.01 and
0.61). As predicted for r = 30; wrong for r = 50 (it fails too, on the late level: 2.1–7.0).

**Proposal (not decided):** still no stage A. Next on the processor, $0: (1) find the second defect: the off-centre
Schwarzschild test (`off_centre_inertial_time_rate`) has a known answer (the spread of ů − û constant in time) and
isolates it from resolution; check β on the worldtube and the conformal factor in β̂ and in the inertial time's rate
against Moxon et al. 2020 Sec. III and SpECTRE's boundary-value code; a fix comes with that test turned into a pass
mark; (2) then stage 0 again; (3) make the even φ grid the default if (1) leaves the parity witness useful.

## 10. The second defect (decided 21 Dec 2026: section 9's proposal). Checks and predictions before the test

**Formulas checked against the sources (01:00–01:15, 21 Dec).** Moxon et al. 2020 (arXiv:2007.01339): β̂ = β − ½ log ω̂
(eq. 33a); ∂_u x̂ = −∂_A x̂ U⁽⁰⁾ᴬ (eq. 28); ů⁽⁰⁾ = ∫ e^{2β̂} dû (eq. 35), i.e. the inertial time's rate is e^{2β̂} at
I⁺. SpECTRE (sxs-collaboration/spectre, develop, read only): `src/Evolution/Systems/Cce/BoundaryData.cpp` line 904,
β = −½ log ∂_λ r on the worldtube; `GaugeTransformBoundaryData.cpp` lines 105–114 (β̂ = β(x̂) − ½ log ω),
lines 428–540 (∂_u x from Re(Ū⁽⁰⁾ ð x^i), ∂_u ω = ¼(ð̄U⁽⁰⁾ + c.c.)ω + ½(U⁽⁰⁾ ð̄ω + c.c.)); `ScriPlusValues.cpp` lines
328–346 (h = conj(−2R ∂_y J + ð²ů) at I⁺) and 357–365 (∂_u ů = e^{2β} at I⁺). Roemer's `boundary.rs` and
`evolve.rs` do the same in each of these.

**What the instrumentation shows** (off-centre static Schwarzschild, d = 0.5M, R = 10M, l_max 10): β on the worldtube
has a dipole (l = 1 coefficient norm 2.6e-2) and a smaller l = 2 part (2.3e-3). Through e^{2β̂} the dipole gives ů a
direction-dependent rate; the l = 2 part of β̂ falls (2.3e-3 → 1.2e-4 by u = 30) while ω picks up a dipole
(4.4e-3 by u = 30) and U⁽⁰⁾ decays (2e-4 → 4e-5). The linear growth of the "spread" measured in section 9 is mostly
this dipole: an l = 1 rate is a boost of the frame (the first hypersurface's cut at I⁺ is aberrated by the mass seen
off-centre, by ∝ M d/R²), and ð² removes l = 1 exactly, so it does not enter h directly. The l ≥ 2 part, which does
enter h through ð²ů, is the part the partially flat gauge drives out.

**Revised reading (before the test):** this is probably not a coding error but the CCE's BMS frame: the frame of the
first hypersurface, boosted and supertranslated relative to the black hole's rest frame by amounts ∝ M d/R², the
same in the paper's construction and in SpECTRE's code. The known answer for a stationary spacetime is then: the
l ≥ 2 part of ů − û (and so ð²ů and h) settles to a constant as the gauge transient dies; the l = 1 part may grow
linearly (a constant boost of the frame).

**Test and pass mark, fixed before it runs** (`off_centre_inertial_time_rate` becomes a regular test): d = 0.5M,
R = 10M, l_max 10, 8 radial points, du 0.5, to u = 100. Pass: the l ≥ 2 part of ů − û changes over [80, 100] by less
than 2 % of its change over [0, 20], and max |h| changes over [80, 100] by less than 2 % of max |h| at u = 100. Not
round-off and not the scheme's order: the settling is set by the decay of the first hypersurface's gauge transient
(an e-fold in about 10–12 M from the instrumentation), so by u = 80–100 its rate should be below 1 % of the initial
one. Prediction: pass. If it fails, the off-centre case is a real defect and the search goes on in the boundary terms.

### Test result (01:05) and the next candidate

`off_centre_schwarzschild_settles` **fails** its mark: the l ≥ 2 part of ů − û changes by 5.75e-2 over [0, 20] and
2.82e-3 over [80, 100] (4.9 %, mark 2 %); the |h| part of the check measured nothing at u = 99 (the output's
inertial-time grid ends before 99: a slip in the test, not a result). A longer diagnostic run (300 M) shows why: the
l ≥ 2 change per 20 M falls to 2.4e-3 at u ≈ 70 and then **grows again**, steadily (6.4e-3 per 20 M at u = 290), and
|h| grows from 0.27 (u = 80) to 0.63 (u = 280); the l = 1 part grows linearly throughout (1.0 per 20 M: a frame boost
∝ M d/R²). At R = 20 the same falls to a floor of 6e-5 per 20 M that creeps up slowly, |h| 0.054 → 0.055. So the
frame's l = 1 boost is real and constant, but its second-order consequences grow, which for a boosted Schwarzschild
(zero shear) must not happen: a real defect after all, strongest when the boost is large (small R, large d).

Candidate found in SpECTRE's source, which differs from ours: `GaugeTransformBoundaryData.hpp` lines 688–697
(`GaugeUpdateAngularFromCartesian`) renormalise the evolved Cartesian coordinates x^i to the unit sphere every time
the angles are computed; Roemer evolves x^i without renormalising (it normalises only a copy for the Jacobian) and
takes ð x^i of the unnormalised vectors for ∂_u x^i, so |x| drifts and the flow speed with it.
**Prediction:** renormalising x^i after every step makes the late l ≥ 2 change per 20 M fall monotonically (no
regrowth) at R = 10 and |h| stop growing (change below 2 % over [80, 100] and over [260, 280]).

### Renormalisation result, even φ grid, stage 0 predictions (01:20)

Renormalising x^i after every step changed nothing to the digits printed (|x| does not drift in our scheme); the
prediction was wrong and the change was not kept. The second defect stays open: the frame's l = 1 boost (∝ M d/R²,
constant) is consistent with the paper and SpECTRE, but its second-order consequences grow (l ≥ 2 part of ů and h
at R = 10; a slow creep at R = 20) where a boosted Schwarzschild must keep h constant. Ranked candidates, none tested
yet: (1) the cancellation between −2R ∂_y J and ð²ů at I⁺ fails once ů has a large l = 1 part: the strain is
sampled per point at its own inertial time, and errors of the time interpolation grow with the spread (scri_modes'
8-point interpolation in u per point); (2) the conformal factor's l = 1 part (ω from the Jacobian alone, never
corrected by the asymptotic J) accumulates error; (3) the first hypersurface's J (inverse-cubic ansatz, J = 0 at I⁺)
is inconsistent with an off-centre mass at O(M d/R²) and seeds a persistent mode. The test
`off_centre_schwarzschild_settles` is kept with its mark and ignored while the defect is open;
`off_centre_schwarzschild_long` prints the long-run numbers.

**Even φ grid made the default** (2 l_max + 2 points per ring; step 3: with symmetric data it keeps odd m at 1e-9
instead of letting aliasing seed it to 5e-2; the strain's norm is unchanged). What changes: every `roemer cce` output
changes slightly (the odd-m modes of symmetric configurations drop to round-off; the even ones move at the level
of the aliasing error); `--n-phi 33` (for l_max 16) reproduces the previous grid. All 16 CCE tests pass.

**Stage 0 predictions:** no change to the verdict: all eight extractions finish, the odd-m norm at u = 240 falls below
1e-2 at both radii (from 0.17–0.24, the record's own wrong-parity content remains), and the rule still fails at every
start (late level and G4 within 10 % of the previous stage 0's values).

### Stage 0 with the even φ grid (01:20)

Rule: **fails at every start** (results README, "Stage 0 with the even φ grid"), as predicted; late level and G4
within 10 % of the previous stage 0 except G4 at T = 60, r = 30 (0.61 → 0.76). The odd-m prediction was wrong: at
u = 240 it is 0.10–0.13 at r = 30 and 0.02–0.11 at r = 50, not below 1e-2: the record's own wrong-parity content
(observer interpolation, about 1e-4 absolute in γ_ij and α) carries through.

Time correction for this section: the clock times written in its headings ("01:00–01:15", "01:05", "01:20") were
estimates written ahead; the commits e082864 (00:56), the next one (about 01:02) and dba4da0 (01:11) are the
authority.

**Proposal (not decided):** no stage A yet. The next step, on the processor at $0, is candidate (1) of the list above,
the cheapest to test: evaluate h at a common inertial time without per-point interpolation errors (compare
scri_modes' 8-point interpolation with a 4- and 12-point one, and with du 0.25) on `off_centre_schwarzschild_long`;
then (2) and (3). If none of them is it, compare with SpECTRE's standalone CCE on the same analytic worldtube (its
`AnalyticTestCharacteristicExtract` executable has a boosted and an off-centre-capable Schwarzschild, read only, to
be run by the main session if the Author agrees). The gate verdict stands as failed until then; option (B)'s
news-based measures are unaffected by this defect (the news agreed to 1e-4 in the first comparison).

## 11. Candidates 1–3 for the second defect (decided 21 Dec 2026). Predictions before the runs

Test bed: `off_centre_schwarzschild_long` (d = 0.5M, R = 10M, l_max 10, 8 radial points, du 0.5), to u = 200; the
monitored quantity is the l ≥ 2 change of ů − û per 20 M, which falls to 2.4e-3 at u ≈ 70 and then grows again
(4.6e-3 at u = 190), and |h|.

1. **Time discretisation and the per-point time interpolation of the output.** The l ≥ 2 part of ů is read from the
   evolved state, not through `scri_modes`, so the output's interpolation cannot cause its regrowth; it can only
   change |h|. Prediction: 4-, 8- and 12-point interpolation give |h| within 1 % of each other, and du 0.25 changes the
   late l ≥ 2 rate by less than 10 %: not the cause.
2. **The conformal factor ω.** SpECTRE computes ω from the Jacobian alone too (`GaugeTransformBoundaryData.cpp` line
   767, ω = ½ √(|d|² − |c|²)), so this is not a difference from the reference implementation. What can still be
   wrong is that the angular flow does not stop: prediction, from the 30 M instrumentation: U⁽⁰⁾'s l = 1 part does not
   decay to zero but settles at a small constant, and ω's l = 1 part grows linearly with it; then the frame's boost
   keeps increasing and the l ≥ 2 rate (∝ boost²) grows, which is the regrowth.
3. **The first hypersurface.** Prediction: a different ansatz (J linear in 1 − y, matching J but not ∂_r J at the
   worldtube) changes the early transient but not the late regrowth rate by more than 20 %, if candidate 2's residual
   flow is driven by the worldtube data rather than by the initial J.

### Results of candidates 1–3 (01:29): none is the cause

Off-centre static Schwarzschild, d = 0.5M, R = 10M, to u = 200. Columns: the l ≥ 2 change of ů − û per 20 M at
u = 80 and at u = 200, and |h| at u = 150:

| run | 80 | 200 | \|h\|(150) |
|---|---|---|---|
| base (l_max 10, 8 radial, du 0.5) | 2.39e-3 | 4.62e-3 | 0.3363 |
| du 0.25 | 2.39e-3 | 4.62e-3 | 0.3363 |
| output interpolation 4 / 8 / 12 points | | | 0.3363 / 0.3363 / 0.3363 |
| first hypersurface linear in 1 − y | 2.42e-3 | 4.64e-3 | 0.3150 |
| 12 radial points | 2.12e-3 | 3.53e-3 | 0.3308 |
| l_max 6 | 2.45e-3 | 4.68e-3 | 0.3422 |

1. Time step and output interpolation: no effect. As predicted; not the cause.
2. The conformal factor: the prediction was wrong. U⁽⁰⁾'s l = 1 part decays to 6e-9 by u = 200 and ω's l = 1 part
   settles at 4.967e-3, with no growth after u ≈ 100. The angular flow stops, so the frame's boost is constant. Not
   the cause.
3. The first hypersurface: the late regrowth is unchanged within 1 %. As predicted; not the cause.

What the instrumentation shows instead: after u ≈ 100, β̂ at I⁺ keeps a constant l = 2 part (1.7e-4), while its
l ≥ 3 part and J at I⁺ (l ≥ 3) grow linearly (1.2e-4 and 1.4e-4 by u = 200).

A constant l = 2 part is what a boosted frame should have: e^{2β̂} ∝ 1/(γ(1 − v·n)) has an l = 2 part ∝ v², with
v ≈ 0.025 here. **So in a boosted frame the l ≥ 2 part of ů must grow linearly, and the first half of
`off_centre_schwarzschild_settles`' mark (written in section 10) was wrong physics.** Only h has to settle, because
there ð²ů and −2R ∂_y J must cancel.

That half fails too: |h| goes from 0.279 at u = 80 to 0.289 at u = 100, a change of 3.5 % per 20 M against the 2 %
mark, and reaches 0.63 by u = 280. The growth depends somewhat on the radial resolution (12 radial points: −25 % in
the late rate) and hardly on l_max or du.

**Proposal (not decided):**

(a) Correct the test's mark to h alone, and keep the test ignored until it passes. The ů part was a mistake in
section 10, named here.

(b) The remaining candidate is the linear growth in l ≥ 3 of J and β̂ at I⁺, which is partly resolved radially. Next
step: a radial convergence series (8, 12, 16, 20 points) of the late h growth.
- If the growth converges to zero, the defect is a resolution effect and the gate runs need more radial points.
- If it does not, compare with SpECTRE.

**Estimate for the SpECTRE comparison**, if the Author wants it:
- Setup: SpECTRE's published Docker development image, then build the `CharacteristicExtract` and
  `AnalyticTestCharacteristicExtract` targets with 4 threads. About 3–5 h of agent time and 15–20 GB of disk, no
  cost.
- Comparison: about 1 h more to configure its `BouncingBlackHole` analytic worldtube (an off-centre, moving black
  hole: the closest published case) and compare.

**A cheaper first step:** implement that analytic worldtube in Roemer (about 1–2 h) and check its pass condition (no
radiation) without running SpECTRE.

## 12. Proposals 1–3 of section 11 (decided 21 Dec 2026)

**(1) The settling test's mark, changed before it is run again.** `off_centre_schwarzschild_settles` now judges h
alone: max |h| over the modes changes over [80, 100] by less than 2 % of its value at the end of the output (the last
output time ≤ 100). The l ≥ 2 part of ů − û is no longer judged, because in the boosted frame that the off-centre mass
gives the CCE (section 11) it must grow linearly (e^{2β̂} has an l = 2 part ∝ v²); only h, where ð²ů and −2R ∂_y J
cancel, has to settle. It stays ignored until it passes. On the present code it fails (3.5 % per 20 M, section 11).

**(2) Prediction for the radial series** (8, 12, 16, 20 radial points; l_max 10, du 0.5; d = 0.5M, R = 10M; the
late h growth measured as the change of max |h| over [160, 200]): the growth falls with the radial points, but
algebraically, not to zero: 12 points gave −25 % in the late ů rate, which is slower than the spectral convergence
the radial collocation has on smooth data, so I expect a floor (a defect of the equations at I⁺ or of the boundary
terms) at about half of the 8-point growth.

**(2) Radial series result (01:38):** the output's common inertial-time range ends before u = 200 (the frame's
dipole spreads the per-point inertial times), so the growth is read over [100, 160] instead: max |h| grows by
0.0611 (8 radial points), 0.0512 (12), 0.0529 (16), 0.0568 (20). It does not converge with the radial points: a
floor at about 0.05 per 60 M, as predicted in kind (a floor at ~85 % of the 8-point growth, not the predicted half).
Not a resolution effect: more radial points would not help the gate. The settling test (judged on h) fails:
|h| 0.2787 → 0.2874 over [80, 99] (3.1 %, mark 2 %).

**(3) The bouncing black hole, pass mark fixed before the first run.** SpECTRE's analytic worldtube
`BouncingBlackHole` (sxs-collaboration/spectre, develop, `src/Evolution/Systems/Cce/AnalyticSolutions/
BouncingBlackHole.hpp` lines 27–35 and `.cpp` lines 42–47, read only): Schwarzschild in Kerr–Schild form in
coordinates oscillating along x, x_KS = x + A sin⁴(2πt/P), defaults A = 2, R = 20, M = 1, P = 40; "the system evolved
using this worldtube data should produce zero news". Roemer test `bouncing_black_hole_radiates_no_news`: A = 2,
R = 20, M = 1, P = 40, l_max 12, 12 radial points, du 0.2, u = 0 … 120 (three periods). Pass: max |N| over all modes
(2 ≤ l ≤ 4) and times below 1e-5, and max |h| at u = 120 within 1e-4 of max |h| at u = 0 + P·k for the period ends
k = 1, 2 (the frame at each period's end, where the coordinates are back at rest, must be the same). The scale: the
off-centre case's h is ~0.3 at d/R = 0.05, so a defect of that kind would show at the 1e-2 level here (d/R = 0.1 at
the bounce's maximum). Prediction: the news passes (the news of the binary agreed to 1e-4), the h part fails.

**(3) Result (01:42) and the cause found (02:00).** `bouncing_black_hole_radiates_no_news` **fails**: max |N| =
4.5e-2 (mark 1e-5); |h| at the period ends 6.4e-3, 1.4e-2, 2.4e-2 (mark: equal within 1e-4). The news part of my
prediction was wrong. Variants: flat space in the same oscillating coordinates gives |N| 3e-8 (passes); with mass the
error scales as M (M = 0.5: 2.0e-2) and as A² (A = 0.5: 3.0e-3) and falls with R (R = 40: 9.6e-3), largest in
(2, ±2): an error that needs both the mass and an angle-dependent Bondi radius of the worldtube.

That pointed at the one place where Roemer differs from SpECTRE's code: **the angular derivatives in the volume.**
The hypersurface integrands (Moxon et al., SpECTRE `Equations.cpp`) take ð at constant Bondi radius r; on the
numerical grid ð is taken at constant y, and SpECTRE converts with `ApplySwshJacobianInplace`
(`src/Evolution/Systems/Cce/SwshDerivatives.hpp` lines 248–600: ðF = ð′F − (1 − y)(ðR/R) ∂_y F for first
derivatives, and for ðð, ðð̄, ð̄ð̄ the terms in (1 − y)² (ðR)²/R² ∂²_y F and (1 − y)(2 (ðR/R) ð′∂_y F + (ððR/R) ∂_y F)).
Roemer applies this only in H's boundary value and never in the volume. Whenever R̂ depends on the angles (an
off-centre mass, a moving worldtube, any binary) the integrands are evaluated with wrong derivatives; when R̂ is
uniform (every test that passed: centred Schwarzschild, Teukolsky wave, linearised Bondi–Sachs, the observer) the
corrections vanish. **Prediction:** with the corrections the bouncing black hole's news falls below 1e-5 and its h is
equal at the period ends within 1e-4; `off_centre_schwarzschild_settles` passes; the Barkett et al. tests are
unchanged.

**The fix and its tests (02:00).** `evolve.rs`: every volume angular derivative of the hypersurface integrands is
converted from constant y to constant Bondi radius with SpECTRE's formulas (first derivatives, ðð, ð̄ð̄, ðð̄; the
boundary-shell and I⁺ derivatives are unaffected, (1 − y) = 0 at I⁺). Results against the marks fixed before:
`bouncing_black_hole_radiates_no_news` passes: max |N| 2.0e-6 (was 4.5e-2), |h| at the period ends 1.5e-8, 6.0e-8,
1.8e-7 (were 6.4e-3 … 2.4e-2). `off_centre_schwarzschild_settles` passes and is no longer ignored: |h| 0.2685 → 0.2687
over [80, 99] (0.09 %, was 3.5 %); the l ≥ 2 part of ů − û now settles too (5.4e-5 over [80, 100], was 2.8e-3), so my
section 11 statement that it must grow in the boosted frame was also wrong: the growth came from the same defect.
All 18 CCE tests pass in release. CPU only (CCE has no GPU path). (The clock times "01:42" and "02:00" above were
written ahead; the commits 753a947 (01:49) and the next one are the authority.)

**Stage 0 predictions (written before the runs):** the late |h22| level falls towards the reference's and G4 at
r = 30 rises: at least one start time passes the rule at both radii (most likely t = 0 or 40).

**Stage 0 after the fix (02:12): fails at every start, against the prediction.** Late levels within 1 % of before,
G4 at r = 30 lower (0.35, 0.23, 0.16, −0.22), r = 50 unchanged (results README). The second fix was real (the
known-answer tests) but it is not what limits the binary.

**Proposal (not decided):** the characteristic evolution now passes every known-answer test we have, including
moving and off-centre worldtubes, so the next suspect is the worldtube record of the binary itself, not CCE. Cheapest
checks, $0, laptop: (1) the gate's comparison under option (B) (decided 20 Dec; news and strains rebuilt from the
news) on the stage 0 outputs, to see where we stand on the measures that count; (2) the record's quality: r = 30
against r = 50 news over the merger (worldtube independence of the news), and the record at a lower l_max (12) and
with the wrong-parity modes removed, to bound the data's share; (3) only then stage A on our card (t_end 320, a
longer record with the outer boundary's influence visible in r = 30 against 50). The raw-strain parts of the stage 0
rule (late level, G4) may need the Author's decision on whether they can be met without a BMS frame fixing.

## 13. Option (B) on the new stage 0 outputs, and the record's share (decided 21 Dec 2026). Predictions first

Data: stage 0 after 80bbaba, start t = 0 (the gate's extraction), r = 30 and 50. Option (B) as section 6 states it:
G1 on strains rebuilt from each side's (2,2) news by fixed-frequency integration (ω₀ = 0.067), aligned at their
peaks, and the (2,2) news aligned at its own peak, both with G1's marks (≤ 1.0e-2 pass, > 2.3e-2 fail); G2 on the
rebuilt strains; G3 on the rebuilt strain's ringdown (judged only if both records reach +45 M); G4 on the raw h₂₀;
window [−50, T], provisional as before. Tool: `benchmarks/tools/cce_gate_b.py`.

**Predictions (02:13, before the runs):** G1 passes at both radii (rebuilt strain about 1e-3, news about 1e-4, as
before the fixes); G2 passes; G3 is not judged (r = 50 ends 41 M after the peak); G4 fails at r = 30 (0.35) and passes at
r = 50 (0.92). So on (B) the provisional verdict is a fail on G4 at r = 30 only.

The record's share: (i) the (2,2) news at r = 30 against r = 50, aligned at the peaks, window [−50, T]: about 1e-4
(the evolution is not the limit); (ii) the record truncated to l ≤ 12 (`--l-record 12`) and (iii) the copy without
wrong-parity modes, both from t = 0 at r = 30: the late |h22| level and G4 change by less than 10 %, so neither the
record's high-l content nor its symmetry-violating content explains the r = 30 strain; the remaining suspects are
the record's low-l content at r = 30 (junk, gauge, outer boundary) and the frame.

### Results (02:20)

**Option (B) on stage 0 (80bbaba, t = 0), window [−50, 23] M (provisional):** G1 **pass**: rebuilt strain 8.6e-4
(r = 30) and 5.4e-4 (r = 50), news 7.0e-5 and 1.3e-4; G2 **pass**: rebuilt strains r = 30 against 50 5.8e-4, news
8.4e-5; G3 reported only (r = 50's record too short): ω +1.1 % / −2.8 %, γ −9.3 % / −2.7 % (r = 30 / 50; r = 50's fit
ends at +33 M), would fail on ω at r = 50; G4 **fail**: 0.35 (r = 30), 0.92 (r = 50). As predicted, except that G3 would
fail narrowly on a shortened fit.

**The record's share:** (i) news r = 30 against r = 50: 8.4e-5, as predicted. (ii) The record truncated to l ≤ 12:
**G4 becomes 0.99 (r = 30) and 0.98 (r = 50)**; the late |h22| level hardly changes (4.4 and 2.1 times the
reference's). The prediction (less than 10 % change) was wrong: the recorded modes l = 13–16 spoil the memory at
r = 30. With l_max 16 and l_filter 14 the record's l = 15–16 lie above the filter, the same kind of inconsistency as
the first defect (boundary data the filtered volume cannot follow); with the record cut to 12 every recorded mode is
below the filter. (iii) The copy without wrong-parity modes: no change (G4 0.34 / 0.93, late level the same; odd m
at 1e-8), as predicted.

**The late |h22| level is a frame quantity:** the raw strains of r = 30 and r = 50, aligned as G1 aligns them, differ by
a nearly constant 0.065–0.09 over [−50, +30] M while their news agree to 8.4e-5; the reference carries its own 0.03.
A constant difference in h22 with equal news is what a supertranslation between the two first hypersurfaces' frames
does.

**Next check, prediction first:** the record cut at the filter (`--l-record 14`, the natural default) gives G4 within
[0.8, 1.2] at both radii as the cut at 12 does.

**Record cut at the filter (02:27):** `--l-record 14`, t = 0: G4 **0.95 (r = 30) and 0.97 (r = 50)**, as predicted;
the late level unchanged (4.4 and 2.1 times the reference's). Under option (B): G1 pass (rebuilt strain 7.1e-4 /
5.4e-4, news 6.5e-5 / 1.3e-4), G2 pass, G4 pass; G3 reported only (r = 50's record ends 41 M after the peak). Made the
default of `roemer cce` (the recorded modes up to l_filter; `--l-record` overrides), with the test
`roemer_cce_uses_the_record_up_to_the_filter`; 19 CCE tests pass. Not re-run: stage 0's later start times with this
default (the gate uses t = 0).

### For the Author's point 4 (written 02:30)

(a) **On option (B)'s measures** (provisional window [−50, +23] M): **G1, G2 and G4 pass** at both worldtubes
(rebuilt strain ≤ 7.1e-4, news ≤ 1.3e-4 against the 1.0e-2 mark; worldtube independence 5.8e-4 / 8.4e-5; memory growth
0.95 and 0.97 of the reference's). **G3 cannot be judged** on this record (r = 50 ends 41 M after the peak; on the
shortened fit ω is +1.1 % / −2.8 %, γ −9.3 % / −2.7 %, so it would fail narrowly on ω at r = 50, on a 23 M fit).
The window is provisional, so the gate is not decided.

(b) **The raw-strain criteria: G4 yes, the late level no.** G4 compares the growth of h₂₀ across the merger; a fixed
BMS transformation shifts h₂₀ by a constant, which cancels in the difference, and with the record cut at the filter
G4 passes at both radii without any frame fixing. The late |h22| level does not: it is the size of a constant offset
in h22 after the ringdown, and a supertranslation sets that offset freely (h → h + ð²α). The evidence that this is
what we see: our two worldtubes differ by a nearly constant 0.065–0.09 in h22 over the whole window while their news
agree to 8.4e-5, and the reference carries its own offset of 0.03 (its BMS frame, section 1). No change of the
evolution can make two frames agree that are set by different first hypersurfaces; only frame fixing (option C:
Ψ₀–Ψ₃ and a superrest-frame map) or comparing frame-independent quantities can. My recommendation: drop the late
level from the rule as a pass mark, report it.

(c) **The cheapest step that would settle CCE for 0.12:** stage A on our own RTX 4090,
`verification/orbiting-binary/runs/binary_r1_cce_long.toml` (t_end 320, worldtubes 30 and 50, 4.2 GB, about 1.4 h, $0),
then `roemer cce` from t = 0 with the new defaults (whole-state filter, volume Jacobian, even φ grid, record up to
the filter) and the criterion under option (B) with G4 on the full window [−50, +80] M, G3 judged on [+10, +40], the
late level reported. Prediction from the present data: G1, G2, G4 pass; G3 is the open question (the r = 30 fit
already passes; r = 50 was −2.8 % in ω on a 23 M fit). If G3 fails at r = 50 only, the reduced claim would be: CCE
verified for the news, the strain up to its BMS frame, and the memory, with r = 30 as the recommended worldtube for
this grid (level 1, spacing 1; r = 50 sits on level 0 at spacing 2, which under-resolves the ringdown, as the stage 0
news at r = 50 was already worse at the late times).

## 14. Decision for stage A (2026-12-21 02:33 CET, before stage A runs; the Author pre-accepted the main session's recommendations)

Stage A: `verification/orbiting-binary/runs/binary_r1_cce_long.toml` on our RTX 4090, then `roemer cce` from t = 0 with the
defaults of 45ce498 (record up to the filter's l, even phi grid), at both worldtubes. Judged by option (B) as in section 7,
on the full window [-50, +80] M, G3 on [+10, +40] M. The late |h22| level is REPORTED ONLY, no longer a pass mark: it is a
constant set by the BMS frame (a supertranslation), which our CCE does not fix (section 13 (b)). G4 stays a pass mark (a
fixed frame cancels in its growth). If G3 fails at r = 50 only, 0.12 makes the reduced claim of section 13 (c): CCE
verified for the news, for the strain up to its BMS frame, and for the memory, with r = 30 the recommended worldtube on
this grid; if anything else fails, it comes to the Author.
