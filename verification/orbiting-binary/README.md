# Reproduction: an orbiting black-hole binary

**Question.** Two black holes of equal mass, without spin, orbit each other, lose energy and angular momentum to
gravitational waves, merge and leave one spinning black hole that rings down. Does the software reproduce the
established results: the final black hole, the radiated energy and angular momentum, the waveform and the merger
time? Purpose: a **benchmark** (it validates the software against published work).

**The configuration.** The R1 binary of Brügmann et al. 2008 (Phys. Rev. D 77, 024027, Sec. VI.A): Bowen–York
punctures with mass parameters m = 0.483 at ±3.257, momenta ∓0.133, M₁ = M₂ = 0.505, E_ADM = 0.996; about 1.8
orbits. The catalogue reference for the final black hole and the waveform is SXS:BBH:1132.

**Status.** The final black hole agrees with the catalogue (mass 0.9515 against 0.9516, spin 0.6875 against
0.6864); the Ψ₄ (2,2) waveform converges to the catalogue's (mismatch 8.5·10⁻⁴ at the finest resolution, extrapolated to infinity at order 1).
**The comparison with the catalogue is not judged yet** (D89, 24 Dec 2026): the criterion for the waveform (10⁻³) was set with the result known, and at order 2 the mismatch is 9.5·10⁻³ (`results/README.md`, "The order of the extrapolation"). The
merger time agrees with the paper to 0.4 M when both are measured at the same radius (r = 30): the paper's text gives
the radius as 40, but its figures show 30 (roadmap 2g-b, closed 17 Dec 2026 by a review by the author with the
assistance of an AI; `results/README.md`, "The merger time against the paper"). The orbits agree with the paper's to
0.5–0.7 M without any waves. The runs and their analysis are completed (17 Dec 2026). Known limitations of the analysis: the angular-momentum balance is 2.8% over, and the strain from double
integration does not converge.

## Layout

| Folder | What |
|---|---|
| `runs/` | `binary_r1.toml` (coarse), `binary_r1m.toml` (1.2×), `binary_r1f.toml` (1.5×); variants: `binary_r1_wide.toml` (wider boxes), `binary_r1_kappa0.toml` (no constraint damping), `binary_r1_spectral.toml` (spectral initial data), `binary_r1_movie.toml` (orbital-plane output for the visualisations); `binary_p13808.toml` (an early run with wrong parameters, kept with a note) |
| `results/` | the runs' HDF5 files and waveform CSVs; `README.md` with every table and finding; the comparison with SXS:BBH:1132 (`r1_vs_sxs1132*.png`, `.csv`) |

Run one with `roemer run verification/orbiting-binary/runs/binary_r1.toml` (an RTX 4090 takes about an hour for the coarse
run). The comparison with the catalogue: `benchmarks/tools/compare_catalogue.py` and `plot_r1_vs_catalogue.py`; the
visualisations: `benchmarks/tools/render_fields.py` and `render_surface.py`. The reproduction's pages are at
https://numericalsolution.com/verification/orbiting-binary/index.html.
