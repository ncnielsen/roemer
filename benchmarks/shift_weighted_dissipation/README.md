# Shift-weighted dissipation on a single puncture

A single black hole without spin (mass 1), evolved with the plain Kreiss–Oliger dissipation σ₀ = 0.1 (`puncture_ko_plain.toml`) and with the dissipation weighted by the shift,
σᵢ = σ₀ + (8/3) |βⁱ| (`puncture_ko_shift.toml`; [Numerical options](../../docs/guide/src/numerical-options.md#shift-weighted-dissipation) in the guide). The constraints are measured
in the shell 1 ≤ r ≤ 1.8, near the horizon.

**Result (17 December 2026, processor): the weight did not lower the constraints near the horizon.** H_rms stayed within 4 % of the plain run's up to t = 5
and was 2 to 18 % higher at t = 6 to 8. The horizon's irreducible mass agrees to 2 × 10⁻⁵ at every time. The likely reason: the advection terms are upwinded, which
already carries the same amount of dissipation in proportion to the shift, so the weight doubles it. The comments of the run files hold the values at each time.
