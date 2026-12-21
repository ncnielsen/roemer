# Boson-star head-on for 0.12: run file, memory and a pass mark proposed before any run

Written 21 December 2026, before any run at this resolution. Source: Helfer, Sperhake, Croft, Radia, Ge and Lim,
"Malaise and remedy of binary boson-star initial data", arXiv:2108.11995 (v1 read).

## What the paper gives

- Configuration "+soli": solitonic stars, σ₀ = 0.2, A_ctr = 0.17 (Table 1: μM_BS = 0.713, ω/μ = 0.439, μr₉₉ = 3.98),
  v = 0.1 each (Sec. 4), adjusted superposition, separations d/M = 16.7 to 39.1 (Table 2).
- Resolutions (Sec. 4.2, Fig. 5, +soli at d = 22.3 M): h1 = M/22.9, h2 = M/45.9, h3 = M/68.8; h2 is their production
  resolution. Error (Fig. 5 caption): 0.03 %, 0.07 %, 0.6 % for high, medium, coarse. Second-order convergence in
  merger and ringdown.
- E_rad (Sec. 4.3): extracted at R_ex = 84 M, integrated from t = R_ex + 40 M. **No number is given in the text or a
  table: E_rad appears only in Fig. 6 (lower panel).** The 6.3·10⁻⁴ M in head_on_soli_adjusted.toml's header is a
  reading of that figure, not a quoted value.
- Error budget (Sec. 4.2): extraction 0.5 % to 3 %; "a conservative total error budget for discretisation and
  extraction of about 4 %".
- Horizon (Sec. 4.4): for +soli, "just as the maximum amplitude is reached, the horizon finder first computes an
  apparent horizon, now with m_irr = 0.99M" (no time given).
- Not in the paper: domain size, number of levels, coarsest spacing, the binary's ADM mass in code units.

## Run file and memory

`head_on_soli_adjusted_m23.toml`: finest spacing 0.0625 = M/22.9 (M = 2γM_BS ≈ 1.434). Boxes can only be laid out
as chains with one size for every chain level, so the finest boxes (half-width 4.5, the star's r₉₉) force large
boxes on the levels above them. roemer check (processor estimate):

| layout | finest spacing | points | memory |
|---|---|---|---|
| chains of 161 from level 4 (finest half-width 5) | M/22.9 | 35.1 M | 80.8 GB |
| chains of 145 (half-width 4.5), the run file | M/22.9 | 27.8 M | 64.0 GB |
| chains of 129 (half-width 4.0, the star's edge) | M/22.9 | 21.9 M | 50.4 GB |
| chains of 81, 6 levels | M/11.5 | 10.0 M | 23.1 GB |

**M/22.9 does not fit the 24 GB card.** The two finest boxes alone (2 × 145³) hold 6.1 M points, about 14 GB. Boxes
of their own size per level would bring the 145 layout to roughly 15 M points (about 35 GB, estimated, not
checked): still too large.

## Pass mark (proposed; holds for a run at M/22.9 wherever it runs)

1. **Horizon.** The finder finds an apparent horizon at the merger, with m_irr within 3 % of 0.99 M (the paper's
   two digits, ±0.5 %, plus the coarse resolution).
2. **E_rad.** Within 4 % + 0.6 % + u_fig of the value read from Fig. 6 (lower panel, adjusted, d = 22.3 M), where
   4 % is the paper's total budget, 0.6 % its coarse-resolution error, and u_fig the reading uncertainty of the
   figure, fixed when the figure is digitised (half the smallest distance that can be told apart on the axis),
   before the run. Extraction as theirs: 84 M, from t = R_ex + 40 M.
3. Boson number conserved to 1 % until the merger (our own check: the coarse files failed by losing it).

If the figure's reading uncertainty makes the mark wider than 10 %, the E_rad item is reported but not used to pass.
