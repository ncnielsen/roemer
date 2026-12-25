# Magnetised star at rest with p_cut = 0.04

Run on 20 December 2026 on a rented RTX 4090 (program 0cb64f7), run files `runs/emag_star_{coarse,medium}_pcut004.toml`:
the star of `emag_star_*.toml` with the field's cut-off at 0.04 of the central pressure instead of 0.4. Stopped by us
once they had covered what the condition below needs (coarse at t = 624, medium at t = 509).

| | Coarse (369 m) | Medium (221 m) | Condition, fixed before the data were read |
|---|---|---|---|
| Peak field at t = 0 | 3.6 × 10¹⁶ G | 3.6 × 10¹⁶ G | 3.6 × 10¹⁶ G within 5 %: met |
| Loss of E_mag at t = 507 (2.5 ms) | 6.48 % | 7.10 % | at most 12 % and 11 %: met |
| The same with p_cut = 0.4 | 24.2 % | 21.5 % | |

Loss of E_mag on the way, coarse and medium: t = 96: 1.27 %, 0.71 %; t = 192: 2.46 %, 2.06 %; t = 300: 4.16 %, 4.07 %;
t = 400: 5.34 %, 5.70 %; t = 450: 5.98 %, 6.45 %.

What it shows: with this cut-off the star keeps far more of its field. What it does not show: the loss does not
converge away (from t ≈ 400 the finer grid loses slightly more, as a loss by work on the fluid would), and the binary's
G4 has not been tried with this field.
