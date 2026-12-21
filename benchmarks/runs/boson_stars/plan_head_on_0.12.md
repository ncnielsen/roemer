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
  table: E_rad appears only in Fig. 6 (lower panel).** Digitised (21 Dec, before any run) from the figure's own SVG in
  the paper's HTML version (`reference/helfer2021_fig6_erad.svg`, script `reference/digitise_fig6.py`, result
  `reference/helfer2021_fig6_soli.csv`): the points' coordinates themselves, not a picture. +soli at d = 22.3 M:
  **E_rad = 6.280·10⁻⁴ M**, error bar ±4.00 % (their budget, drawn), reading uncertainty 0.01 % (the ticks' departure
  from even spacing). Plain soli at 22.3 M: 7.210·10⁻⁴ M (14.8 % more, the paper's "∼10 %").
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
2. **E_rad.** Within 4 % + 0.6 % + 0.01 % = 4.61 % of 6.280·10⁻⁴ M, that is 5.990 to 6.569·10⁻⁴ M: 4 % the paper's
   total budget, 0.6 % its coarse-resolution error (Fig. 5), 0.01 % the reading of Fig. 6. Extraction as theirs:
   f0 + f1/r over the radii, from t = R_ex + 40 M. (Accepted as written by the laptop session, 21 Dec 06:01.)
3. Boson number conserved to 1 % until the merger (our own check: the coarse files failed by losing it).


## The step at M/11.5 on the 4090 (decided 21 Dec 06:01; marks fixed here before it runs)

`head_on_soli_adjusted_m11.toml`: finest spacing 0.125 = M/11.5, 10.0 M points, about 23.1 GB (processor estimate;
the GPU's own budget is reported at the start, with out-of-core as the fallback). Not the paper's test: its result
is reported, and decides whether an 80 GB card is worth renting for M/22.9.

1. **Horizon:** found at the merger; m_irr reported against 0.99 M (no pass mark at this resolution).
2. **Boson number:** within 1 % of its start until the merger (the coarse files lost it).
3. **E_rad:** reported against 6.280·10⁻⁴ M (no pass mark at this resolution).
4. **Film** (D40): lapse and conformal factor in the orbital plane every 1.0 (401 frames, 0.29 GB). The fields
   observer cannot write the scalar field yet.
5. Reported with it: time per unit on the RTX 4090, and the cost of M/22.9 on an 80 GB card from it.
