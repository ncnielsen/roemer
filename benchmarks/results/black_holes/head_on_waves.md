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
  r = 18): not physics, but numerical loss of the wave on the coarse outer levels (spacing 0.5 at r = 10–18,
  about 34 points per wavelength of the ringdown, Kreiss–Oliger dissipation 0.1). The extrapolations inherit
  this trend, so their values, although they bracket the energy reported in the literature for this case
  (about 5.5·10⁻⁴, to be checked against the source), are not yet a result.
- **Next:** a resolution study of the extraction (finer outer levels or the spheres on finer levels, less
  dissipation), then the comparison with the literature and with a catalogue waveform for the binary (2g).

Outputs: `head_on_waves.h5`, `head_on_waves_big.h5`; `head_on_waves_big_o1.csv` / `_o2.csv` (u, R ψ_lm and
R h_lm at infinity, every mode).
