# CCE gate (roadmap 2m, 0.12): the R1 binary's waveform at null infinity against SXS:BBH_ExtCCE:0001

Computed 20 Dec 2026, 22:37 CET, with the criterion of
`context_ai_assisted_development/08_documentation/plan_cce_gate.md` as committed in f9f1deb (22:34:00 CET, before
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

For comparison, Study 3's Ψ₄ (2,2) mismatch against SXS:BBH:1132 at M/32 was 3.5e-3 over [−150, +30] M. So the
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
   `studies/orbiting-binary/runs/binary_r1_cce_long.toml` (t_end 320) on our own RTX 4090, about 1.4 h, 4.2 GB,
   $0.
3. **A decision by the Author** on how the next comparison treats the BMS frame (plan, section 6): as written,
   G1 can fail on frame offsets even for a perfect waveform, since the reference itself carries one.
