# The short unresolved waves on the binary grids: where they come from (23 December 2026)

[results/cce/high_modes.md](../results/cce/high_modes.md) found waves at ω h ≈ 1.1 in the recorded metric of the R1 binary at r = 30 and 50: about equally strong in every l, not decaying, the noise in the high modes of `roemer cce`.
The plan with its amendments and withdrawals is [PLAN.md](PLAN.md), the plan and results for the injection margin [PLAN_margin.md](PLAN_margin.md). No default and no code of the program was changed.

**In short.** Every refined box traps the waves its coarser parent cannot carry. On flat space the trap does not only hold them: with today's scheme it makes them grow slowly, with no source. On the binary the same growth is likely, not shown.
No remedy is recommended yet: a smaller injection margin stops the growth on flat space but failed an accuracy mark, and more dissipation is not safe to recommend for black holes.

## Shown
**1. A trap.** On a grid of spacing h a wave along an axis cannot exceed ωh = 4/√3 = 2.309 times the speed of light (second derivatives of fourth order). A wave in a box above the limit of its parent, whose spacing is twice as large, cannot leave along an axis.
- The record's late lines (l = 6 to 12, t = 220 to 320) lie at ω = 1.08 to 1.11 and, at r = 30, 2.11. The limits of level 0 (h = 2) and level 1 (h = 1), with the coordinate speed of light there, are 1.10 and 2.15.
- In the z = 0 plane of `binary_r1_movie` (lapse, t = 200 to 250) the 1.1 line stands inside level 1 (net flux within 0.11 of a travelling wave's) and runs outwards in level 0 (0.85 to 0.9 beyond r = 45); the 2.1 line does the same one level further in.
- The lapse and γ_ij hold the same line, so it is not the 1+log wave, whose limit would be √2 higher.

**2. Without the coarser level the waves go** (band 0.8 < ω < 1.6):

| | with the h = 2 level | h = 1 to the outer boundary | ratio |
|---|---|---|---|
| flat space, t = 120 to 200, γ̃_xx | 2.8·10⁻⁷ | 2.3·10⁻⁹ | 120 |
| hole at rest, r = 18, t = 120 to 150, γ_xx | 6.8·10⁻³ | 4.5·10⁻⁴ | 15 |
| the same, lapse | 8.8·10⁻³ | 1.4·10⁻⁵ | 600 |

The mark was 5. The holes moved 0.31 and 0.04 M in these two runs. On flat space the lines scale as 1/h (h₀ = 2 and 1.5).

**3. The trap grows on flat space without a source** (amplitude 10⁻⁷, margin 6, ε = 0.1): in a box of ±12 at +0.005 per M (t = 200 to 400); in a box of ±20 the band falls until t ≈ 250 and then rises at about +0.0005 to +0.0009 (t = 300 to 600).
The prediction that it only decays was wrong. A model of the linear system between two faces, without edges and corners, has no growing mode at the wavenumbers tried.

**4. What moves the growth rate** (box ±12, t = 200 to 400, range over γ̃_xy, β, Γ̃, Θ):

| change | rate per M |
|---|---|
| none (margin 6, ε = 0.1, κ₁ = 0.02) | +0.0050 to +0.0053 |
| injection margin 4 | −0.0134 to −0.0143 |
| injection margin 10 | +0.0145 to +0.0149 |
| band linear in time | +0.0028 to +0.0034 |
| κ₁ = 0 | +0.0139 to +0.0179 |
| ε = 0.2 | −0.0016 to −0.0040 |
| ε = 0.3 | −0.0072 to −0.0094 |
| ε = 0.5 | −0.0164 to −0.0179 |

Dissipation 0.2 and 0.3 were tried in this flat box only and are **not recommended for black holes**.

**5. Not the outer boundary, on flat space:** ±60 instead of ±40 changes the band by at most 12 %.

## The injection margin: dropped
Margin 4 instead of 6 (how near its edge a box is copied back to its parent) stops the growth, but **failed test 2** of its plan: no error on the finest grid may be more than 10 % above margin 6.
Two of ten are: **+16 %** (6.196·10⁻⁴ to 7.166·10⁻⁴, a feature crossing the edge, fine level) and **+15 %** (1.13·10⁻⁵ to 1.30·10⁻⁵, a moving box).
Six fall, by 4 to 35 %, and two stay within 2 %; all orders of convergence pass (lowest 3.30, against 3.38). By the rule fixed beforehand margin 4 is dropped; the mark was not moved.
The larger flat box with margin 4 (±20): −0.0099 to −0.0123 per M over t = 200 to 600, where margin 6 gives +0.0003 to +0.0006 over the same time. It agrees with the small box.

## Likely
- **The same growth on the binary.** In the long record single lapse modes keep their phase from t = 160 to 320 while they grow: (6,0), (6,6), (10,0) at ω = 1.07 with +0.0074, +0.0084, +0.0026 per M (t = 180 to 320). BSSN runs show the band too, and it is as strong in `binary_r1_wide` (boundary ±96, larger boxes).
- **The junk burst and the first gauge pulse fill the trap:** the band is there from the burst on. Not tested by taking them away.

## Withdrawn
Reported on 23 December at 09:30 and withdrawn at 11:30, because **the hole drifted in every run with ε = 0.5** (one spinning hole without momentum, finest h = 1/8): 1.78 M by t = 40, 3.75 by t = 60, 14.15 by t = 150, against 0.31 by t = 150 at ε = 0.1.
1. "ε = 0.5 lowers the band 16 times (γ_xx) and 28 times (lapse) on a hole." The hole was 10 to 14 M off the sphere's centre. On flat space the factor is 15 to 20.
2. "A steady source is excluded on a hole." The test started from the drifted state.
3. "Nothing moves in the runs with a hole." The boxes followed it.

**One finer run on the drift** (all spacings × 0.75): 0.195 M at t = 40 against 1.775. The prediction, 0.6 to 1.0, **missed** on the low side, and the finer hole went the opposite way, so two spacings give no order. The cause is being looked for in `diag/runaway-hole-0.15`.

## Open
- Whether the binary's growth is the flat box's, and what in the scheme makes the box grow: margin, damping and dissipation all move the rate, and the slab model shows no growth, which points to edges and corners. That is a hypothesis.
- A steady source on a hole; whether moving boxes add to the waves (planned run H not made).
- A remedy that keeps the accuracy. ε = 0.5 on level 1 only lowers the band on flat space just 2 to 2.5 times. By an estimate from the dispersion relation (`wave_cost.py`, beyond r = 10 only) ε = 0.3 would lower the R1 binary's (2,2) at r = 50 by 1.4 % at the peak (largest difference 2.3 %) and ε = 0.5 by 2.8 % (4.5 %), against 3.0 % between M/32 and M/48.
- Nothing here was tried on the binary itself; that needs the card.

**Planned and not done:** runs H, D and F of set 2, run I (stopped after a third), tests 3 to 7 of the margin plan. pGL stopped at t = 166.5 when a box would have left its parent.

## What it means for a user
As in `high_modes.md`: sum over l = 2 to 4. A sphere at r = 30 lies on level 1 and one at r = 50 on level 0 of these grids, so the two hold different parts of the noise.

## Files
`lines.py`, `band.py`, `modes.py`, `symmetry.py` (worldtube records), `plane.py` (plane data), `psi4_lines.py`, `track.py` (look at it first), `flat.py`, `history.py`, `growth.py` (flat runs), `model1d.py`, `model3d.py`, `symbol.py` (linear models), `wave_cost.py`, `harm.py`.
Programs: `solver/examples/short_waves_flat.rs`, `solver/examples/z4c_grid_symbol.rs`. The margin, the time interpolation of the band and the dissipation of single levels were changed by local patches that are not in the repository, and so are the records of the runs (`~/runs/shortwaves`).
