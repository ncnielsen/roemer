# Head-on collision: Ψ₄ modes, extrapolation, strain (roadmap 2j, 13 Dec 2026)

Two equal Brill–Lindquist black holes (total mass 1, separation 2) from rest, on the GPU, with the `waves`
observer (every mode l ≤ 4 at three radii, each sphere on the finest level that holds it) and
`nr-run waves` for the analysis.

## Small box (`runs/black_holes/head_on_waves.toml`: 4 levels of 65³, outer boundary at 16, to t = 40)

The signal at r = 10 is still ringing at t = 40 with nearly undiminished amplitude: the box is too small (the
boundary is close), and the series does not end near zero, which fixed-frequency integration needs. Not usable
for energies; kept as a warning.

## Larger box (`runs/black_holes/head_on_waves_big.toml`: 5 levels of 81³, outer boundary at 40, to t = 80, 18 min on the RTX 4090)

- **Symmetry:** ψ₂₀ is real to round-off (Im ~ 10⁻¹⁶), every m ≠ 0 mode stays below ~10⁻⁵, J_z,rad ~ 10⁻⁹:
  as an axisymmetric collision along z requires.
- **Energy per radius** (R ψ with the areal radius, ω₀ = 0.1):

  | r | E_rad |
  |---|---|
  | 10 | 1.068·10⁻³ |
  | 14 | 0.898·10⁻³ |
  | 18 | 0.743·10⁻³ |
  | flux observer at r = 18 (coordinate radius, time domain) | 0.728·10⁻³ |
  | extrapolated, order 1 / order 2 | 5.13·10⁻⁴ / 6.04·10⁻⁴ |

- **The energy falls with the radius**, and the amplitude R ψ₂₀ with it (peak 0.026 at r = 10, 0.022 at
  r = 18). First suspected numerical loss; the two runs below show it is the finite-radius effect instead.

- **The values at r = 18 are too small** (found on 23 December 2026). That sphere lay 4 points inside level 2's box, and Ψ₄ is zero nearer than 5 points to a box's face, so zeros entered
  the interpolation. The run with radii 10 to 30 below does not have the fault: at r = 18 its values, a line in 1/R between 15 and 20, give 0.81·10⁻³, 10 % more (8.14 against 7.43·10⁻⁴). The two extrapolated
  values, which use r = 18, are touched as well; the comparison below, with the other run, is not.

Outputs: `head_on_waves.h5`, `head_on_waves_big.h5`; `head_on_waves_big_o1.csv` / `_o2.csv` (u, R ψ_lm and
R h_lm at infinity, every mode).

## Dissipation and far radii (13 Dec)

- **Kreiss–Oliger 0.02 instead of 0.1** (`head_on_waves_big_ko002.toml`): E_rad at r = 10, 14, 18 = 1.069, 0.899,
  0.744 ·10⁻³, the same to 0.1%. Dissipation is not the cause.
- **Radii 10 to 30** (`head_on_waves_far.toml`: 6 levels of 73³, outer boundary at 72, to t = 100, 15 min):

  | r | 10 | 15 | 20 | 25 | 30 | extrapolated, order 1 | order 2 | order 3 |
  |---|---|---|---|---|---|---|---|---|
  | E_rad (10⁻⁴) | 10.67 | 8.72 | 7.85 | 7.35 | 7.02 | 5.86 | 5.58 | 9.52 |

  The energy falls smoothly as 1/R (a straight line in 1/R between r = 10 and 30 through about 5.0–5.3·10⁻⁴):
  the finite-radius effect that extrapolation removes. Orders 1 and 2 agree to 5%; order 3 fits the noise of
  five close radii. J_z,rad stays at 10⁻⁹–10⁻⁷ (zero by symmetry).
- **Literature:** Sperhake, Cardoso, Ott, Schnetter, Witek 2011 (arXiv:1105.5391, Table I) report
  E_rad = 5.56·10⁻⁴ M for the equal-mass head-on collision from rest, from a coordinate separation of 17.5 M.
  Ours, 5.6–5.9·10⁻⁴ from a separation of 2, is close, but the starts differ (a close start includes spurious
  initial radiation and less infall), so this is a plausibility check, not a validation. A run from a large
  separation (needs the chains of boxes of 2i on a larger grid) would make it one.

## The example `head_on`

`cargo run --release -p roemer-core --example head_on -- 65 0.5 4 2.0 60 1 10`: separation 2, n = 65, 4 levels, to t = 60, 8 cells per mass of each hole. The pair's centre stays within 3 × 10⁻⁵ to t = 20. The common horizon appears at
t ≈ 6 and settles to an irreducible mass of 0.9987 by t ≈ 15. Ψ₄₂₀ peaks about 10M after the start at the
extraction radius 10, and the radiated energy is 9.1 × 10⁻⁴ M at that radius in the stored output, whose Ψ₄ has flat angular vectors (about 6.2 × 10⁻⁴ M
[with that taken off](../../../docs/guide/src/validation.md#psi4-finite-radius)); but R = 10 is too close to the holes. Extrapolated to infinity from several radii the energy is 5.6–5.9 × 10⁻⁴ M
(above), so 1 − E_rad = 0.9994 against the horizon's 0.9987. The
published 5.56 × 10⁻⁴ M (Sperhake et al. 2011) is close, but the runs start differently (a close start carries
spurious initial radiation and less infall), so that comparison is a plausibility check, not a validation. The run from the published separation of 12.74M gives 1.009 of the published energy, with [spheres far from the hole](../../../docs/guide/src/validation.md#known-limitations). One thing to be aware of: after
t ≈ 20 the horizon mass drifts down slowly (0.5% by t = 60), as for a single black hole on this grid; the
outer boundary is the suspected cause.
