# Where the magnetised star's E_mag goes (0.10 gate, G4) — 20 December 2026

**Answer.** Two things take the energy, and neither is an error found in the solver:

1. numerical diffusion at the start, which converges away fast (order 3–3.6);
2. from t ≈ 100, work done by the field on the star. The initial field is laid on a star that is in equilibrium
   without it, so its Lorentz force is unbalanced and sets the fluid in motion. This is in the equations, does not
   shrink with the spacing, and grows as (B t)².

**A probable cause of G4's failure, found on the way:** the paper's initial field is very probably **not** the one in our run
files. With `p_cut = 0.4` (the paper's text) the stated energy gives B_max = 5.2 × 10¹⁶ G; the paper states 3.6 × 10¹⁶ G.
With `p_cut = 0.04` it gives 3.6 × 10¹⁶ G. That field loses 7 times less to diffusion and 3 times less to work.

The fixed rule (`../../README.md`) will almost certainly say **CODE** at t ≈ 507 and 1015. It assumed that the star with
its field is in equilibrium and that the continuum loss is zero; the second is measured here to be false. The rule is
not changed; what follows from this is the Author's decision.

![the losses](emag_diagnosis.png)

## Measured

**The two GPU runs** (`emag_star_coarse.h5` to t = 1080, `emag_star_medium.h5` to t = 211), loss of E_mag:

| t | coarse (0.25) | medium (0.15) | pairwise order | extrapolated to h = 0, order 3 |
|---|---|---|---|---|
| 9.6 | 0.0110 | 0.0019 | 3.5 | −0.0006 |
| 48 | 0.0378 | 0.0099 | 2.6 | 0.0023 |
| 96 | 0.0668 | 0.0256 | 1.9 | 0.0143 |
| 144 | 0.0918 | 0.0457 | 1.4 | 0.0331 |
| 192 | 0.1168 | 0.0704 | 1.0 | 0.0576 |
| 211 | 0.1260 | 0.0804 | 0.9 | 0.0678 |

(The medium file is sampled every 9.6, the coarse every 8: interpolate, do not pair the rows.)

- Rates −d ln E_mag/dt in 10⁻⁴, over five intervals of 38.4 from t = 0: coarse 8.6, 6.0, 6.3, 5.8, 5.6; medium
  2.1, 2.7, 4.1, 4.8, 5.4. The medium rate *rises* to the coarse one; diffusion of a smoothing field does not do that.
- The extrapolated loss goes as t^2.0 from t = 96 on (t^2.4 and t^1.8 if order 2.5 or 3.4 is assumed): (t/796)².
- The coarse rate falls later, to about 1.5 × 10⁻⁴ at t ≈ 1000. Loss 24.2 % at t = 507, 32.1 % at 1015.
- Superposed on the rate is an oscillation at 2.99 kHz, the frequency of the central density's (amplitude about 0.4 %),
  in antiphase with dρ_c/dt (correlation −0.82): compression work, which averages out.
- Nothing else follows the decline: rest mass constant to 1.3 × 10⁻⁴, ∇·B̃ ≤ 3 × 10⁻¹⁸, H_rms flat, every counter of
  `fluid_interventions` (floors, resets, cold recoveries, caps, zeroed fluxes) zero throughout.

**Alfvén time.** v_A² = ∫α√γ b² / ∫α√γ (ρh + b²) over P > P_cut: mean v_A = 0.0048; at the largest field
B_max/√(ρ_c h_c) = 0.0165. The field region has isotropic radius R_f = 3.63. Coordinate time to cross it
t_A = R_f ψ²/(α v_A), with α = 0.671 and ψ² = 1.42 at the centre: **1600 (7.9 ms)** with the mean field, 465 (2.3 ms) with the largest.

**One-level runs on the processor** (`emag_diagnosis` in `solver/src/run/runner/refined_fluid/emag_diagnosis.rs`, an ignored
test; series in `series/`). Same star, table, scheme and field; simplified: one box of half-width 8.4–8.5, spacetime fixed
(Cowling). They therefore do not contain Z4c or level boundaries. The energy the field gives the fluid is integrated in
the run from an independent J × B (centred differences of the cells' field), for E_α = ½∫α√γB², which on a static
metric without shift obeys dE_α/dt = −∫α v·(J × B). Fractions of the initial E_α:

| P_cut / P_c | h | field | t | loss | work on the fluid | loss − work (numerical) |
|---|---|---|---|---|---|---|
| 0.4 | 0.35 | 4 B | 46.2 | 0.1537 | 0.0536 | 0.1001 |
| 0.4 | 0.35 | B/10 | 46.2 | 0.1018 | 0.0001 | 0.1017 |
| 0.4 | 0.25 | 4 B | 30.0 | 0.0544 | 0.0298 | 0.0246 |
| 0.4 | 0.35 | 4 B | 29.8 | 0.1054 | 0.0266 | 0.0788 |
| **0.04** | 0.35 | 4 B | 46.2 | 0.0315 | 0.0174 | 0.0141 |
| **0.04** | 0.35 | B/10 | 46.2 | 0.0144 | 0.0000 | 0.0143 |

(The h = 0.25 run was stopped there, its question answered.)

- *Field strength:* the numerical part is the same for fields 40 times apart (linear, kinematic); the rest depends on B and equals the
  work on the fluid to within 3 % of the loss. About two thirds of that work is found as extra kinetic energy at t = 46.
- *Spacing:* the work is the same at h = 0.25 and 0.35 (3 % apart at t = 5, 10 % at t = 29, the finer one larger); the numerical part falls 3.2–3.3 times, order 3.5.
- *Scaling:* work depending on B t only, 4 B at t = 48 stands for B at t = 192: 0.057 there, against 0.058 from the
  extrapolation of the two GPU runs, which have refinement and a live spacetime.

**Initial field** (E_mag = 6.995 × 10⁻⁶, 1.25 × 10⁴⁹ erg per star, at t = 0):

| P_cut / P_c | n_s | B_max (10¹⁶ G), h = 0.25 | h = 0.175 |
|---|---|---|---|
| 0.4 | 2 | 5.21 | 5.25 |
| **0.04** | **2** | **3.59** | **3.61** |
| 0.01 | 2 | 3.51 | — |
| 0.4 | 1 | 3.01 | — |
| 0.04 | 1 | 2.05 | — |

The paper (arXiv:2605.30548, sec. II B, eqs. 2–3) states 2.5 × 10⁴⁹ erg for the binary, B_max = 3.6 × 10¹⁶ G, n_s = 2, "0.4 max(P)".
The README's prediction that our 5.2 falls to 3.6 with resolution is refuted: it rises (5.27 at h = 0.15).

## Code review

Read on the processor side: `mhd/block.rs` (curl, edge electric fields, gauge), `mhd.rs` (fluxes, recovery),
`fluid_tree.rs` (prolongation, restriction, the diagnostic), `fluid_cells.rs`. In `gpu/src/mhd.cu` only the edge electric field's
formula was compared. No error found that would give a loss independent of h.

- E_mag = ½∫W b²√γ d³x with b² = B²/W² + (B·v)²: the paper's eq. 3. Active cells not covered by a finer box, each
  counted once; no density cut-off.
- Edge electric field: the HLL formula with the right sign of the diffusive terms. Those scale with the jump of the
  reconstructed B̃ times the fast speed: large at clipped extrema and the kink at P_cut, hence the early loss.
- The gauge terms are a discrete gradient, whose discrete curl vanishes. No Kreiss–Oliger dissipation is applied to A.
- Restriction keeps the line integral of A; the field (radius 3.6) lies well inside the finest box (8.5).
- The star's atmosphere is outside the field; no recovery failed.

## Published expectation

- Sur et al. 2022 (arXiv:2108.11858; isolated star, Cowling, A_φ ∝ ϖ² max(p − 0.04 p_max, 0), purely poloidal): "the magnetic energy
  decreases and this loss is independent of the resolution of our simulations. More than 90% of the initial magnetic energy is
  lost", over several Alfvén times, mostly as heat. Spacings 115–923 m. They date the instability at about half an Alfvén crossing time.
- Cook et al. (GR-Athena++, arXiv:2311.04989, sec. 4; P_cut = 0.04 p_max, live spacetime): kinetic energy rises as the field rearranges, "corresponding also to a loss in
  overall magnetic energy".
- Ciolfi & Rezzolla 2012 (arXiv:1206.6604): "∼ 90% of magnetic energy is lost in few Alfvén timescales", there mainly
  as electromagnetic emission.
- No published decay *rate* for P_cut = 0.4, n_s = 2 in an isolated star was found.
- **Against this:** Wen et al. say the field "remains relatively constant during the inspiral"; read off their Figs. 6 and
  23, E_mag just before the merger is about 2.3 × 10⁴⁹ erg of 2.5 (standard) and 4 × 10⁴⁹ of 5 (low resolution).

## Inferred

- The loss after t ≈ 100 is the Lorentz force's work, not diffusion and not a coding error in the induction equation. The t² law is that of a
  constant force acting on matter at rest.
- It is not yet the poloidal field's instability: that grows exponentially from a small seed, and the azimuthal kinetic energy shows
  no sign of it up to 4 B at t = 48. It may come later.
- The paper's runs used P_cut ≈ 0.04 max P or smaller. One number carries this (B_max, matched to two digits); a different normalisation of E_mag by a
  factor 2 would give 3.7 and is not excluded. The authors can settle it.

## Guessed

- **The rule at t ≈ 507:** medium loss 0.22–0.32 against the coarse 0.242, order between −0.5 and 0.2. For order 1.5 the medium loss would
  have to stay below 0.112; it is 0.080 at t = 211 and grows by 0.005 per 10. **At t ≈ 1015:** it would have to stay below 0.149; order about 0
  or negative (the medium run may lose *more*, having kept a stronger field to drive the motion). Verdict CODE at both.
- The t² law must saturate: the field can only give up its free energy. Where is not known, and not whether the stable stratification (Y_e) limits it first at 1 B.
- With P_cut = 0.04 the coarse binary would keep much more of its field to the merger. Whether it reaches the paper's ≈ 90 % is open: the work, if its t² law
  ran on (time scale about 1400 in t at 1 B, 800 for P_cut = 0.4), would not allow that, so it would have to saturate early.

## What would settle the rest

1. The medium run to t ≈ 507 (under way) tests the prediction above.
2. `emag_star_coarse.toml` and `_medium.toml` with `p_cut = 0.04`: 0.3 h and 2.0 h to t = 1015 on an H100 (the README's
   estimates). It tells whether the corrected field lasts as the paper's does.
3. Then the coarse binary with `p_cut = 0.04` to 4 ms after the merger, for G4 itself.
4. A question to the paper's authors: P_cut = 0.4 or 0.04?

Reproduce: the command in the test's header with EMD_B, EMD_H, EMD_HW (8.4 at h = 0.35), EMD_PCUT; plots with `plot.py`.
