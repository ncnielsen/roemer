# Results

## Migration, spacing 0.25, box half-width 12 (`runs/migration_h025.toml`, RTX 4090, 3177 s)

Output: `migration_h025.h5` (series `fluid` every 1, `constraints` every 10), the fluid series also as
`migration_h025_fluid.csv` (t, ρ_c, ρ_max, rest mass, central lapse).

| t | ρ_c | rest mass on the grid | central lapse |
|---|---|---|---|
| 0 | 7.993·10⁻³ | 1.5354 | 0.273 |
| 50 | 4.256·10⁻³ | 1.5346 | 0.417 |
| 100 | 3.99·10⁻⁴ | 1.5013 | 0.757 |
| 500 | 9.92·10⁻⁴ | 1.1641 | 0.677 |
| 1000 | 7.66·10⁻⁴ | 1.1162 | 0.756 |

- **The star migrates.** Disturbed only by truncation error, it leaves the unstable branch at t ≈ 30, expands
  far beyond the stable radius (ρ_c falls to 2.3·10⁻⁴ at t = 166), then oscillates with a period of about
  180–200 and decreasing amplitude: maxima 1.85·10⁻³ (t = 285), 1.04·10⁻³ (488), 8.5·10⁻⁴ (664), 8.0·10⁻⁴ (837).
  It does not collapse. This is the behaviour reported for this test in the literature.
- **But the box is too small.** 27% of the rest mass left through the outer boundary (half-width 12) while
  the star overshot. The star settles about the stable star of the rest mass that stayed: 1.116 corresponds to
  ρ_c ≈ 7.0·10⁻⁴ on the sequence, and the mean of ρ_c after t = 800 is 6.86·10⁻⁴. The oscillation about the
  stable partner of the *full* mass (1.347·10⁻³) is therefore not tested by this run.
- **Next:** the same run in a box of half-width 24 (`runs/migration_h025_box24.toml`, 193³ points, started
  12 Dec 22:59), then the resolution study.
