# CCE gate (roadmap 2m, 0.12): the R1 binary's waveform at null infinity against SXS:BBH_ExtCCE:0001

Computed 20 Dec 2026, 22:37 CET, with the criterion of
`context_ai_assisted_development/08_documentation/plan_cce_gate.md` as committed in 431dca5 (22:34:00 CET, before
the comparison). Tools: `benchmarks/tools/cce_gate.py` (the criterion, as written), `cce_gate_diagnostics.py`
(reported only), `sxs_to_npz.py` (reads the reference). Numbers: `cce_gate_result.json`. Plot:
`cce_vs_extcce0001.png`.

Data: the CCE outputs of the first gate run `binary_r1_cce` (R1 at M/32 with worldtubes r = 30 and 50, t_end
250; `roemer cce`: l_max 16, 12 radial points, du = 0.2), files `cce_r30.h5`, `cce_r50.h5` (not stored here). The
reference: SXS:BBH_ExtCCE:0001, Lev5, worldtube R = 292 (`Lev5:rhOverM_BondiCce_R0292.h5`), from
doi:10.5281/zenodo.4734835 (record 10783245, CC0), read with the `sxs` package 2026.0.8. Units: ours in M = M₁ + M₂
= 1.010.

## Result against the criterion: provisional, and failing as written

The records end 62 M (r = 30) and 41 M (r = 50) after the |h₂₂| peak, short of the 80 M + 5 M the window needs,
so the criterion was evaluated on the common window **[−50, +36] M, and the result is provisional: it does not
decide the gate** (plan, section 4).

| Test | Mark | r = 30 | r = 50 | Verdict |
|---|---|---|---|---|
| G1: (2,2) strain mismatch | pass ≤ 1.0e-2, fail > 2.3e-2 | 0.302 (shift at the −5 M edge) | 0.245 (shift at the −5 M edge) | **fail** |
| G2: r = 30 against r = 50 | < min of the two G1, or ≤ 1.8e-3 | 0.033 | | pass (only because G1 is so poor) |
| G3: ringdown ω, γ over [+10, +40] M | ±2 %, ±10 % | ω −40 %, γ −43 % | ω −4.2 %, γ −8.4 % | not judged (r = 50 record too short); would fail |
| G4: Δh₂₀ over the window, ratio to the reference | 0.8–1.2 | 0.11 | 0.92 | **fail** (r = 30) |

Reported with the criterion's alignment (at the strain peak): peak |h₂₂| 1.31 (r = 30) and 1.09 (r = 50) times the
reference's; news (2,2) mismatch 1.1e-4 and 6.8e-3, Ψ₄ (2,2) 6.4e-4 and 1.5e-2; (4,4) strain 0.65 and 0.87; (3,3) and
(2,1) near 1 (they vanish by symmetry for equal masses, so these are noise against noise). G1 for r = 30 on its own
window [−50, +56]: 0.33. Against the reference's R = 513 worldtube, Lev4, and its extrapolated N = 3 strain:
0.23/0.17, 0.30/0.25, 0.097/0.027 (r = 30/50). Our own extrapolated `waves` strain of the coarse R1 run against the
reference over [−50, +36]: 0.038; against our CCE: 0.084 (r = 30), 0.017 (r = 50).

## What the failure is (diagnosis after the comparison; reported, not judged)

The plot shows it. **Both strains carry a slowly varying, non-oscillating part in h₂₂ that the alignment at the
|h₂₂| peak cannot handle**:

- the reference's own |h₂₂| does not decay to zero after the merger but levels at about 0.03, and beats against
  the ringdown before that: the CCE strain of the ExtCCE catalogue is in the BMS frame of its worldtube data, and
  a constant (supertranslation-like) offset in h₂₂ is part of that frame;
- ours has a much larger offset, about 0.15–0.23 after the merger at r = 30 and about 0.1 at r = 50, and it drifts
  in time (h₂₀ at r = 30 drifts too, which is why G4 fails there). The strain and the news are consistent with each
  other (h − ∫N du reaches only about 0.004 in (2,2) by the end of the record), so the drift is in the news too, at frequencies far below the wave's.

The oscillating part agrees with the reference closely once those offsets are taken out symmetrically:

| Diagnostic (window start −50 M, the criterion's mismatch and ±5 M shift) | r = 30 | r = 50 |
|---|---|---|
| news (2,2), aligned at the news peak | 1.1e-4 (peak 1.004×) | 1.4e-4 (peak 0.989×) |
| both strains rebuilt from their news, fixed-frequency integration ω₀ = 0.05 / 0.067 / 0.1 | 3.0e-3 / 1.4e-3 / 6.1e-4 | 1.4e-3 / 7.9e-4 / 5.8e-4 |

For comparison, the orbiting-binary reproduction's Ψ₄ (2,2) mismatch against SXS:BBH:1132 at M/32 was 3.5e-3 over [−150, +30] M. So the
characteristic evolution reproduces the reference's news to about 1e-4 over merger and ringdown at both worldtubes;
what fails is the strain's slow part: a frame difference on both sides that the criterion did not foresee, and,
on our side, a drift that is largest at r = 30 and spoils the memory there (at r = 50 the memory's growth is 0.92 of
the reference's).

Likely cause of our drift, not yet tested: the first-hypersurface transient. Our CCE starts at t = 0, when the
Bowen–York junk and the moving-puncture gauge's initial adjustment pass the worldtube, and the merger is only
~190 M later; the reference's CCE starts ~6000 M before its merger, where such transients have long died out
(Mitman et al. 2021 show one in this very system's h₂₀ around −6000 M). The guide already warns that the first
hypersurface leaves a transient over the first light-crossing times.

## What is missing, and the cheapest way to get it

1. **A strain free of the slow drift**, or a criterion that is insensitive to the frame and the drift. Cheapest
   test (CPU, minutes, $0, no new Cauchy run): run `roemer cce` again on the existing worldtube record
   (`binary_r1_cce.h5` on the 32-thread machine) with `--t-start` 40, 60 and 80, after the junk has passed the
   worldtubes, and apply the same criterion and diagnostics.
2. **The full window** (record to +85 M after the peak at both radii): stage A of the plan,
   `verification/orbiting-binary/runs/binary_r1_cce_long.toml` (t_end 320) on our own RTX 4090, about 1.4 h, 4.2 GB,
   $0.
3. **A decision by the Author** on how the next comparison treats the BMS frame (plan, section 6): as written,
   G1 can fail on frame offsets even for a perfect waveform, since the reference itself carries one.

## Stage 0: re-extraction with a later start (20 Dec 2026, 23:01–23:09 run, 23:11 evaluated)

`roemer cce --t-start T` (560d662) on the same worldtube record, T = 40, 60, 80, r = 30 (`cce_worldtube_6`) and
r = 50 (`_7`), otherwise as before (l_max 16, 12 radial points, du 0.2). Check: the run without `--t-start`
reproduces `cce_r30.h5` exactly (465 datasets, all equal value for value). T = 60 at r = 30 stopped with "the
characteristic evolution is not finite at u = 243.2". Tool: `benchmarks/tools/cce_stage0.py`.

**The stopping rule of plan section 6, as written: no start time passes; stage 0 says stop and look for the drift
in the code, with no run.**

| t_start | r | record after the \|h₂₂\| maximum | G4 ratio (0.8–1.2) | late \|h₂₂\| / reference's (≤ 2) | |
|---|---|---|---|---|---|
| 0 | 30 / 50 | +61.7 / +41.3 M | 0.11 / 0.92 | 5.2 / 2.1 | fail |
| 40 | 30 / 50 | +4.2 / +37.0 M | −125 / 0.26 | 3.2 / 3.4 | fail |
| 60 | 50 (30 stopped) | +33.5 M | 26.6 | 12.1 | fail |
| 80 | 30 / 50 | −4.2 / +4.4 M | −634 / −23 | 8.4 / 1.8 | fail |

(For the later starts the "peak" is not the merger: |h₂₂| grows to the end of the record, so the window falls
before the merger and these numbers only say that the waveforms are not usable.)

**Finding: the characteristic evolution has a growing error on binary data, and starting later makes it far
worse.** The norm over all modes of the strain grows steadily from the start, not only near the record's end:
for T = 40 at r = 30 from 0.26 (u = 41) to 1.1 (100), 6.1 (150), 15 (200) and 27 (245), against 0.3–0.7 from the
start at 0; for T = 80 at r = 30 to 58 by u = 245; at r = 50 to 10–14. The T = 60, r = 30 blow-up at u = 243 is the end
point of this growth, not something tied to the record's end. It is present at a smaller level in the original
extraction from t = 0 too. The clearest witness is the content that symmetry forbids: R1 is symmetric under a
rotation by π about z, so the odd-m modes vanish, and in the Cauchy run's own Ψ₄ (`binary_r1_waves.csv`) the
(3,3) and (2,1) peaks are 8e-10 against 0.068 for (2,2). In our CCE strain the norm of the odd-m modes grows:

| odd-m norm of h | u ≈ start + 20 | 100 | 150 | 200 | 240 |
|---|---|---|---|---|---|
| t_start 0, r = 30 | 1.2e-4 | 3.8e-2 | 6.0e-2 | 0.16 | 0.29 |
| t_start 0, r = 50 | 4.3e-4 | 4.8e-2 | 2.3e-2 | 2.6e-2 | 3.2e-2 |
| t_start 40, r = 30 | 7.1e-2 | 1.1 | 5.6 | 13 | 20 |
| t_start 80, r = 30 | 0.13 | | 2.6 | 9.1 | 17 |
| t_start 80, r = 50 | 8.3e-2 | | 0.85 | 4.0 | 9.2 |

By u = 240 the forbidden content at r = 30 (0.29) exceeds the physical h₂₂ of the late ringdown, and the l = 4
content (0.45) exceeds l = 2 (0.27). So the slow drift of the first comparison is very likely this error and not
only the first hypersurface's transient. The published tests (Barkett et al. Sec. VI) passed because they run
to u = 10 M on smooth data; nothing tested a long evolution on dynamic data. One possible seed, a hypothesis only:
the angular grid has 2 l_max + 1 = 33 points in φ, an odd number, so aliasing in the nonlinear products maps m to
m ± 33 and turns even m into odd m; that would explain where odd m comes from, not why it grows.

## Stage 0 again, after the fix (21 Dec 2026, 00:23–00:40, on the laptop)

The cause of the growth was found (plan section 9): the angular filter acted on H = ∂_u J only, so J kept its first
hypersurface's modes above l_filter, frozen, while everything else moved. Fixed in 7956a0d (the whole evolved state
is filtered). The same eight extractions (T = 0, 40, 60, 80; r = 30, 50; l_max 16, 12 radial points, du 0.2) on the
same record:

| t_start | r = 30: G4 / late level ÷ ref | r = 50: G4 / late level ÷ ref | rule |
|---|---|---|---|
| 0 | 0.53 / 4.7 | 0.92 / 2.1 | fail |
| 40 | 0.43 / 15 | 0.75 / 4.2 | fail |
| 60 | 0.61 / 5.3 | 0.86 / 7.0 | fail |
| 80 | 0.01 / 13 | 0.82 / 2.9 | fail |

**No runaway any more** (all eight finish, T = 60 at r = 30 included; the all-mode norm of h stays below 0.91 and
the odd-m norm below 0.24 to the end, against 10–58 and 9–20 before), **but the rule still fails at every start**:
the strain's slow part is still several times the reference's level after the merger, and the memory's growth at
r = 30 is half the reference's or less. A later start makes it worse, not better. The remaining candidate is the
second defect found while testing the fix (plan section 9): a mass off the worldtube's centre gives the inertial
time a direction-dependent rate ∝ M d/R², independent of resolution, which enters h through ð²ů; the binary's black
holes sit about 3.3 from the centre, more so relative to r = 30 than to r = 50, which fits r = 30 being worse.

## Stage 0 with the even φ grid (21 Dec 2026, 01:12–01:20, on the laptop; dba4da0)

| t_start | r = 30: G4 / late level ÷ ref | r = 50: G4 / late level ÷ ref | rule |
|---|---|---|---|
| 0 | 0.50 / 4.6 | 0.92 / 2.1 | fail |
| 40 | 0.39 / 15 | 0.75 / 4.2 | fail |
| 60 | 0.76 / 5.5 | 0.85 / 7.0 | fail |
| 80 | 0.003 / 13 | 0.81 / 2.9 | fail |

Verdict unchanged: **every start fails the rule**; all eight finish. The odd-m norm at u = 240 roughly halves at
r = 30 (0.10–0.13, from 0.17–0.24) and is unchanged at r = 50 (0.02–0.11): what remains comes with the record (its
wrong-parity content), not from the grid. The open defect (plan section 10: an off-centre mass gives the CCE frame a
boost ∝ M d/R² whose second-order effects grow) remains the leading candidate for the strain's slow part.

## Stage 0 after the second fix (21 Dec 2026, 01:59–02:12, on the laptop; 80bbaba)

The volume's angular derivatives now carry the Jacobian to constant Bondi radius (plan section 12; the bouncing
black hole's news fell from 4.5e-2 to 2.0e-6 and the off-centre black hole's h settles). On the binary's record:

| t_start | r = 30: G4 / late level ÷ ref | r = 50: G4 / late level ÷ ref | rule |
|---|---|---|---|
| 0 | 0.35 / 4.6 | 0.92 / 2.1 | fail |
| 40 | 0.23 / 15 | 0.76 / 4.2 | fail |
| 60 | 0.16 / 5.4 | 0.85 / 7.0 | fail |
| 80 | −0.22 / 13 | 0.81 / 2.9 | fail |

**Every start still fails, and the binary's numbers hardly move** (late levels within 1 %, G4 at r = 30 lower). The
fix mattered for the known-answer tests, not for this record: the strain's slow part on the binary does not come
from the characteristic evolution any more. What is left are the record (the Cauchy run's data on the worldtube:
its symmetry-violating content of about 1e-4 absolute, the junk and the gauge's early adjustment at r = 30, and the
outer boundary at 80 in causal contact with both worldtubes) and the BMS frame, which the raw strain measures of the
rule do not separate. Option (B)'s measures (the news, and strains rebuilt from it) are not affected by either.

## Option (B) and the record's share (21 Dec 2026, 02:12–02:30)

On stage 0's t = 0 outputs after 80bbaba (window [−50, +23] M, provisional): G1 passes (strain rebuilt from the news
8.6e-4 / 5.4e-4, news 7.0e-5 / 1.3e-4 at r = 30 / 50), G2 passes (5.8e-4 / 8.4e-5), G3 is not judged (r = 50's record
too short), G4 fails at r = 30 (0.35; 0.92 at r = 50). The cause of the G4 failure is the record's modes above the
evolution's filter: with the record cut at l ≤ 12, G4 is 0.99 / 0.98; cut at the filter (14), 0.95 / 0.97, now the
default of `roemer cce`. Removing the record's symmetry-violating modes changes nothing. With that default, G1, G2
and G4 pass under option (B). The late |h22| level still fails (4.4 and 2.1 times the reference's): it is a frame
offset (r = 30 and r = 50 differ by a nearly constant 0.065–0.09 in h22 while their news agree to 8.4e-5).

## Beside SpECTRE

SpECTRE (release v2026.11.17) and `roemer cce` read the same recorded spheres of this binary; the criterion was agreement within 10⁻³ in news and strain, from both spheres. **Failed, because both were asked for.** From r = 50 the two agree in the default
settings (news 1.3 × 10⁻⁴, strain 5.4 × 10⁻⁴); from r = 30 they do not, and there SpECTRE's own two resolutions
[differ by as much as the wave is high](https://github.com/ncnielsen/roemer/blob/1ab53372/verification/side-by-side/waves-at-infinity/README.md).
Both programs use the same method, so this says nothing about the method.
