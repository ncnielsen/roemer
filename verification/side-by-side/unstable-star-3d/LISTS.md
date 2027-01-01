# The unstable star that expands: what each program ran, the formulas, and their sizes
Steps 1 and 2 of D177, and a proposal for step 3. Written 2 January 2027 by one reader of both programs. **No cause is named here:** only differences and their sizes. Nothing of section 5 or 6 has been run.

- *Other:* GR-Athena++ f534ca0f, runs `o020`, `o025` (section 16 of [PLAN.md](PLAN.md)). Files below are under its `src/`.
- *Ours:* Roemer 0.18.0, `roemer/h020.toml`, `h025.toml`, every key that they leave out at its default. Files below are under `solver/src/`.
- **Not seen:** the log of `o025` and Roemer's four outputs are not on the laptop. For these the heights of PLAN.md and the coordinator's two counts are used.

## 1. In short
| | Size of the difference | Goes as |
|---|---|---|
| **The gas as the source of gravity:** mean of 8 cells (ours), in place (other) | source of K̂ too small by 1.5 % inside r = 1, 3.5 % at the centre, too large by 5 % at the surface; other ≤ 10⁻⁴ | h² |
| **The metric in the cell, with its derivatives:** mean of 8 points (ours), in place (other) | force left over at rest, outward: 0.84 % of gravity at 0.2, 1.3 % at 0.25; other 0.02 and 0.03 %. Rest mass at the start −0.26 and −0.41 %; other 2·10⁻⁶ | h² |
| **Low pressure in thin gas:** lowest pressure 10⁻¹⁶ (ours), ε ≥ 10⁻¹¹ (other) | 7.1·10⁹ cells counted in ours. The other program's gas has about 3.5·10⁹ cells and steps below that pressure | – |
| Metric at the faces: 2 cells (ours), 4 cells (other) | 6 to 7·10⁻⁴ of the gas's rates at t = 100; 0.02 % of the force at rest | h² |
| HLLE (ours), LLF (other) | the same formula at rest; outside r = 5: 8·10⁻⁴ at t = 100, 1.3·10⁻² at 400; inside ≤ 2·10⁻⁵ | – |
| The rest of sections 2 and 3 | smaller where estimated; six are not estimated | |

(PLAN.md gives 0.21 and 0.36 % for the rest mass: those runs had a floor of 10⁻¹⁰, whose thin gas weighs 0.05 %.)

The first two are one part of our program, and `[fluid] coupling = "fourth_order"`, which 0.18.0 has, changes both.

**Against reading too much into it:** the other program has neither mean, and with Roemer's usual settings (`m020`) its heights are low too (0.388). And from 0.25 to 0.2 the gap in the first height falls from 0.093 to 0.043, by 2.2, where h² gives 1.6.

## 2. List A: what the other program ran, and ours beside it
**F** = a formula in section 4. *Size*: on the first rates or a stored state, not on the height, unless it says so.

| | Other: `o020` (`o025`) | Ours: `h020` (`h025`) | Can change a number | Size |
|---|---|---|---|---|
| **Grid** | | | | |
| boxes | half-widths 12, 24, 48; 120 (96) cells each; spacings 0.2 to 1.6 | the same: 121 (97) points, 120 (96) cells | no | **the gas's cells lie at the same places on every level** |
| symmetry | z ≥ 0, mirrored | whole cube | round-off only | – |
| spacetime lives | at the cells' centres, with the gas | at the cells' corners | yes, F1 to F3 | see F1, F2 |
| finest cells | 8 about the centre | the same 8; a point of the spacetime at the centre | reading | none |
| **Start** | | | | |
| star | RK4 in areal radius, step 10⁻³, density as variable; 4-point interpolation in isotropic radius | RK4, step 10⁻⁴, pressure as variable; linear interpolation | yes | < 10⁻⁷ |
| M, R, lapse at the centre | 1.447594, 5.83811, 0.273221 | the same star | no | – |
| perturbation | none; velocity, pressure and metric switches at 0. Only the grid's error | none; only the grid's error | yes, F1 to F3 | the first two rows of section 1 |
| conserved values | metric at the centre | metric as the mean of 8 points | yes | rest mass: −2·10⁻⁶ of the exact 1.535408 (other); −2.6·10⁻³ at 0.2, −4.1·10⁻³ at 0.25 (ours) |
| lapse, shift | the star's, 0 | the star's, 0 | no | – |
| **Gas** | | | | |
| reconstructed | ρ, W vⁱ, p | ρ, vⁱ, p | yes, F4 | 10⁻⁵ at t = 100 |
| method | WENO-Z, ε = 10⁻⁴⁰, power 1, weights 1, 6, 3 over 10 | the same | no | – |
| its smoothness measure | factor 3/2 on the second difference | 13/12 | yes, F4 | 3·10⁻⁷ inside, 2·10⁻⁴ outside r = 5, t = 100 |
| bad face value | floors of the primitives | the cell's value, first order | at the surface | not estimated |
| Riemann solver | LLF | HLLE (no LLF to choose) | yes, F5 | section 1 |
| metric at the faces | 4 cells along the normal; √γ from χ | mean of 2 cells; √γ from the mean's determinant | yes, F3 | section 1 |
| derivatives in the source | 6th order, at the cell | 4th order at the points, then the mean of 8 | yes, F1 | in the first rows |
| energy source | from primitives | from primitives and conserved values | no: the same in exact arithmetic | – |
| fallback to first order, limiter of fluxes | off | off | no | – |
| **Recovery and floor** | | | | |
| method | bracketed, one unknown (Kastaun and others), 10⁻¹⁵ | Newton on p, lowest p = 10⁻¹⁶ | yes, F6 | thin gas only |
| atmosphere | ρ = 10⁻¹³, p/ρ = 10⁻¹¹ | ρ = 10⁻¹³, p/ρ = 10⁻⁶ | thin gas | < 10⁻⁶ of the mass |
| who is reset whole | D below the floor; any failure of the recovery | D ≤ floor; τ ≤ 0 | yes | other: no failure at any of 955 outputs |
| energy too small | τ raised, D and S kept; T raised, velocity kept | recovery fails, then: D < 10⁻⁶ keeps D, p = 10⁻⁶ρ; D < 10⁻⁴ keeps D and S, p = 10⁻⁶D, W ≤ 10 | yes, F6 | gas with ρ < 10⁻⁶: 1.2·10⁻⁴ of the mass at t = 100, 0.34 % at 200, 1.1 % at 300, 5 % at 400 (`o020`) |
| hydro-excision | none | lapse < 0.2 inside a horizon; none forms | no | – |
| ρ < floor after recovery | atmosphere | atmosphere | no | – |
| **Spacetime** | | | | |
| system | Z4c, κ₁ = 0.02, κ₂ = 0 | the same | no | – |
| derivatives | 6th order, 3 points each side | 4th, 2 points | yes, F7 | rate of K̂ at rest inside r = 1: 5·10⁻⁵ of its source against 2·10⁻⁶; the mean of 8 gives 1.5·10⁻² |
| advection | 6th order, upwind | 4th, upwind | yes, F7 | not estimated; no shift at the start |
| dissipation | 8th difference, 0.5 | 6th difference, 0.5 | yes, F7 | a wave as long as the star: ~10⁻⁴ in all by the first maximum, other ~10⁻⁶. At the surface more |
| det γ̃ = 1, tr Ã = 0 | every stage, every point | not imposed | yes | not estimated |
| smallest χ | 10⁻⁵ | 10⁻⁶ | no: χ ≥ 0.17 | none |
| slicing, shift | 1+log; ¾ Γ̃ − 2β, both advected | the same | no | – |
| Γ in the Ricci tensor, undifferentiated | as evolved | as evolved | no | – |
| **Edge** (at 48) | | | | |
| spacetime | Sommerfeld on K̂ (√2), Θ, Γ̃, Ã (1), outermost layer, 2nd order; χ, γ̃, α, β by their own equations | Sommerfeld on all 22, α (√2), 3 layers, 4th order, α and χ towards 1 | yes, F8 | α is pushed by 1.3·10⁻⁵ per unit of time: ≤ 0.3 % by the first maximum. It reaches the centre after t ≈ 48 |
| gas | copy of the last cell | atmosphere, fixed | yes | not before matter arrives, after the first maximum |
| **Time** | | | | |
| scheme | RK3, Shu and Osher | the same | no | – |
| step | 0.05 on **all** levels (18 005 steps) | 0.05 on the finest, twice as long on each coarser level | yes | not estimated; nothing crosses r = 12 before t = 100 |
| order in a stage | fluxes and sources from the last stage's primitives and metric; spacetime; recovery with the **new** metric | the same | no | – |
| **Joins** | | | | |
| fluxes | the coarse flux is replaced by the fine ones at each stage | corrected after the step by the fluxes summed over time | small | conserving in both |
| gas: ghosts | parent and minmod slopes, at the same time | MC slopes, linear in time, fallback to minmod, then to the parent's value | yes, F9 | 5.0·10⁹ cells with fallback: about 14 % of all fills |
| gas: coarse under fine | mean of 8 | mean of 8 | no | – |
| spacetime: ghosts | 5 points each way | 4 points, 3 times in time | yes | not estimated |
| spacetime: coarse under fine | rational interpolation (no common points) | copy of the common point | yes | not estimated |
| **Reading** | | | | |
| centre | mean of the 4 finest cells next to z = 0 | the cell above the centre on each axis | no: equal by symmetry | – |
| times | every 1 | every 1.6 | yes | < 10⁻⁴: `o020`'s curve read every 1.6 gives the same heights to four digits |
| heights | over the run's first value | the same | no | – |
| **Build** | g++, double precision, 4 ghost cells, no MPI | graphics card, double precision | round-off | – |

## 3. List B: what ours ran and the other program has no such thing
| Ours | In force | The other program |
|---|---|---|
| `[fluid] coupling` | not given: means of nearest neighbours | nothing to couple, all at one place |
| `pressure_floor` | 10⁻¹⁶, not in the file | no floor on p itself; p/ρ ≥ 10⁻¹¹ |
| `reset_below`, `cold_below` | 10⁻⁶, 10⁻⁴, given in the file | none: one rule at every density |
| `failed_recovery` | `"keep_density"` | the cell becomes atmosphere (never counted) |
| `prolongation` | `"mc"` with fallback | minmod |
| `riemann`, `positivity` | `"hlle"`, off | LLF, off |
| `impose_algebraic_constraints` | false | always |
| `courant` | 0.25 on the coarsest level, so 0.25 on each | 0.25 on the finest, for all |
| `join_order` | 4 | 5 points |
| `ricci_gamma`, `dissipation_weight`, `dissipation_shift_weight`, `divide_by_lapse` | as evolved, one, 0, false | the same |
| `[boundary]` | `"sommerfeld"`, given in the file | section 2 |
| `excision_lapse` | 0.2, never acts | none |
| cells whose momentum is at or above τ + D capped; flux that is not finite set to 0 | on | τ raised; the recovery resets |
| counts of what the recovery did | every step, per path | only recoveries that failed, at output times: 0 in `o020` and `m020` |

**The counts side by side.** Ours took 5.5·10¹⁰ steps of cells in 900 units of time, so 7.1·10⁹ is 13 % of them. The other program writes no count of floors. From its stored states (every 100): cells above the floor with p < 10⁻¹⁶ are 58 % of all at t = 100, 35 % at 200, 23 % at 300, 1 % at 400 and none after. Counted with our steps that is about **3.5·10⁹**, half of ours ([results/lists/gas.txt](results/lists/gas.txt)).

## 4. The formulas
Cell centres *c*, points *p*, faces *f*; h the spacing; ⟨ ⟩₈ the mean of the eight nearest, ⟨ ⟩₂ of the two nearest; μ₄ = (−1, 9, 9, −1)/16.

**F1. The metric in a cell.**
Ours: γ_c = ⟨γ_p⟩₈, the same for α, β, K and for ∂γ, ∂α, ∂β, which are 4th-order differences at the points; √γ = √det γ_c. `hydro/fluid_cells.rs` 709–768.
Other: γ_c is the evolved value; ∂ are 6th-order differences at *c*. `coordinates/gr_dynamical.cpp` 297–326, `utils/finite_differencing.hpp` 200–320.
The mean is q + (h²/8)∇²q + O(h⁴). The source of S_i is the same in both: √γ[−(τ+D)∂_iα + S_k∂_iβᵏ + ½αS^{jk}∂_iγ_jk]. `hydro/fluid3d.rs` 822; `coordinates/gr_dynamical.cpp`.

**F2. The gas as the source of gravity.**
Ours: (E, S_i, S_ij)_p = ⟨(E, S_i, S_ij)_c⟩₈. `hydro/fluid_cells.rs` 1194.
Other: E = ρhW² − p and the rest at the same *c*. `z4c/matter_sources.cpp` 20–354.

**F3. The metric at a face.**
Ours: γ_f = ⟨γ_c⟩₂, √γ = √det γ_f: in all a mean of 12 points. `hydro/fluid_cells.rs` 924, `hydro/fluid3d.rs` 784.
Other: γ_f = Σ μ₄ γ_c along the normal, the same for α, β, χ; √γ = χ_f^(−3/2). `hydro/calculate_fluxes.cpp` 37–110.

**F4. Reconstruction.** Both: q = Σ ω_k q_k, ω_k ∝ d_k(1 + |β₀ − β₂|/(β_k + 10⁻⁴⁰)), β_k = a(second difference)² + ¼(first difference)².
Ours: a = 13/12, for (ρ, vⁱ, p). `hydro/fluid_scheme.rs` 182. Other: a = 3/2, for (ρ, W vⁱ, p). `reconstruct/recon_weno5.cpp`, `hydro/calculate_fluxes.cpp` 113–350.

**F5. Flux at a face.** λ± the speeds of sound and gas with lapse and shift.
Ours: F = [λ⁺F_L − λ⁻F_R + λ⁺λ⁻(U_R − U_L)]/(λ⁺ − λ⁻), λ⁺ = max(0, λ⁺_L, λ⁺_R), λ⁻ = min(0, …). `hydro/fluid_scheme.rs` 309.
Other: F = ½[F_L + F_R − λ(U_R − U_L)], λ the largest |λ±|. `hydro/rsolvers/hd_llf.cpp` 45–560.
For gas at rest and β = 0 these are one formula.

**F6. Too little energy.**
Ours: p ← max(p + δp, 10⁻¹⁶), converged when |δp| ≤ tolerance·p. `hydro/eos.rs` 779–814. So where the true p is below 10⁻¹⁶ the iteration cannot end, and a cell with D < 10⁻⁶ is counted under `reset_below`. It then gets p = 10⁻⁶ρ with D kept, S and τ computed anew (`hydro/fluid3d.rs` 700–708, 763–790). On the star's own law p = 100ρ² the limit lies at ρ = 10⁻⁹. Where ρ < 10⁻¹⁰ the new p is again below 10⁻¹⁶, and the cell is counted again at the next step.
Other: τ < D·10⁻¹¹ → τ = D·10⁻¹¹ with D, S kept; T < 10⁻¹¹ → T = 10⁻¹¹ with ρ and velocity kept. `z4c/primitive/reset_floor.cpp`, `eos.hpp` 594–606.

**F7. Differences of the spacetime.**
Ours: 4th order; upwind (−3, −10, 18, −6, 1)/12h; dissipation +(0.5/64h)·δ⁶u per axis. `spacetime/z4c_rates.rs` 112–155, 755–768.
Other: 6th order; upwind with 4 points ahead and 2 behind; dissipation −(0.5/256h)·δ⁸u per axis. `utils/finite_differencing.hpp` 200–320, `.tpp` 24, 365.

**F8. The edge.** Both: ∂_t u = −v[∂_r u + (u − u₀)/r], on the fields and layers of section 2. `spacetime/boundary.rs` 110–200, `spacetime/z4c_grid.rs` 880–901; `z4c/boundary_conditions.cpp`. For the star's lapse, −M/r + M²/2r², what is left over is √2·M²/2r³ = 1.3·10⁻⁵ at r = 48.

**F9. Ghosts of the gas.** Both: parent ± ¼ of a limited slope on each axis.
Ours: MC slope, kept in the range of the neighbours; minmod or the parent's value where a child has no primitives. `hydro/fluid_cells.rs` 315–372, `hydro/prolong_fallback.rs`. Other: minmod. `mesh/mesh_refinement_cc.cpp`.

### How the sizes were found
Short programs of the reader in [tools/lists](tools/lists), not either program: they write F1 to F5 for the exact star and for the stored states. They are estimates by somebody who has read both, **not the third calculation**.

*The gas at rest* (`gas_at_rest.py`): Σ x_i ∂_tS_i over Σ |x_i · gravity|; positive is outward.

| | 0.25 | 0.20 | 0.16 |
|---|---|---|---|
| other | +3.3·10⁻⁴ | +2.2·10⁻⁴ | +1.4·10⁻⁴ |
| ours | **+1.31·10⁻²** | **+8.4·10⁻³** | **+5.3·10⁻³** |
| ours, inside r = 1 | +3.3·10⁻² | +2.1·10⁻² | +1.3·10⁻² |
| ours, only F3 by four cells | +1.35·10⁻² | +8.6·10⁻³ | +5.5·10⁻³ |
| ours, F1 and F3 to 4th order | +8.2·10⁻⁴ | +4.2·10⁻⁴ | +2.3·10⁻⁴ |

The faces alone do not help. Inside r = 1 the other program's push is inward (−1.2·10⁻³ at 0.2), and its central density does rise first, by 0.4 % to t = 20, before the star expands.

*Gravity at rest* (`gravity_at_rest.py`, h = 0.2): rate of K̂ over its source, which is 0 for the exact star.

| | r < 1 | 1–2 | 2–3 | 3–3.8 | 3.8–4.8 |
|---|---|---|---|---|---|
| other | −2·10⁻⁶ | −3·10⁻⁸ | +4·10⁻⁷ | −6·10⁻⁷ | −1·10⁻⁴ |
| ours | **−1.5·10⁻²** | −6·10⁻⁴ | +2.6·10⁻³ | +3.7·10⁻³ | **+5.0·10⁻²** |
| ours with the source in place | +5·10⁻⁵ | −6·10⁻⁵ | −5·10⁻⁶ | +4·10⁻⁶ | −2·10⁻⁴ |

*Moving gas* (`fluxes.py`): `o020`'s stored states, one part exchanged at a time; change of the rate of D by the fluxes along x, in sums of amounts.

| t = 100 | r < 2.5 | 2.5–5 | 5–11 |
|---|---|---|---|
| v for W v | 6·10⁻⁶ | 5·10⁻⁶ | 8·10⁻⁶ |
| 13/12 for 3/2 | 3·10⁻⁷ | 2·10⁻⁷ | 2·10⁻⁴ |
| HLLE for LLF | 4·10⁻⁶ | 2·10⁻⁵ | 8·10⁻⁴ |
| faces from 2 cells | 7·10⁻⁴ | 6·10⁻⁴ | 1·10⁻⁴ |
| metric of the cell, mean of 8 | 5·10⁻⁴ | 4·10⁻⁴ | 1·10⁻⁴ |
| all five | 2.1·10⁻³ | 1.6·10⁻³ | 9·10⁻⁴ |

At t = 200 all are about ten times smaller, at 300 about three times. At 400, after the first maximum, they are as at 300 inside r = 5, but outside it HLLE for LLF is **1.3·10⁻²** and 13/12 for 3/2 2·10⁻³, the largest of all ([results/lists/fluxes.txt](results/lists/fluxes.txt)). In this table corners are found from cells by four points, so the last two rows are approximate.

**Seen on the way, in the other program.** Its core keeps p/ρ² = 100 to 0.4 % to t = 800 with its own settings and to 0.8 % with Roemer's usual ones, so heating of the core does not separate those two runs. Their rest mass does: at t = 300 −10⁻⁷ against −1.7 %, at 800 −1.3 % against −8.6 %. Roemer's own mass and its time of leaving are in its outputs and should be read beside these; that costs nothing.

## 5. Proposal: one step from the same state (not run)
**States.** S0, the exact star at t = 0, which each program sets up itself. S1, `o020/star.00002.rst`, t = 100: moving, before anything has reached r = 12. S2, `star.00005.rst`, t = 250, next to the first maximum: thin gas and joins. The gas's cells lie at the same places in both programs, so the gas goes over unchanged, mirrored in z. The spacetime goes from cells to points by 8 points each way.
**Who.** Four persons, as D177 asks. The third calculation is written from section 4 by somebody who has read neither program. Roemer is given the state and read by its output only.

**Terms, in this order:** (1) metric of the cells, √γ; (2) metric of the faces; (3) the two states at each face; (4) fluxes of D, S, τ; (5) sources; (6) rates of D, S, τ; (7) E, S_i, S_ij as gravity takes them; (8) rates of χ, γ̃, K̂, Ã, Θ, Γ̃, α, β, each with the matter's part, the dissipation and the rest apart; (9) everything after one stage; (10) after one full step, with the recovery's path in each cell. Rates of the spacetime are compared at their own places with the third calculation, and not with each other. In S0 they should be 0.

**Regions:** r < 1; 1 to 2.5; 2.5 to the surface (ρ = 10⁻⁶); gas with 10⁻¹³ < ρ < 10⁻⁶; three cells on each side of the joins at 12, 24, 48; the outer six layers.

**Criteria, fixed now.** Size: Σ|difference| over Σ|term| in the region.
1. *Floor N* of each term and region: the spacetime taken to the points and back, and both programs against the third calculation with their own formulas. If N > 10⁻⁴ in r < 2.5, the state is not used.
2. *A term differs* if its size is above 10 N and above 10⁻⁶.
3. *A formula accounts for a term* if exchanging it in the third calculation leaves at most a tenth of the difference.
4. *The lists are complete* for a region if the formulas F1 to F9 together leave at most a tenth of the difference in (6) and (8). If not, a difference is missing from the lists, and it is looked for before any long run.
5. No result of one step names the cause of the heights. It orders the runs.

**Blind control, first.** Somebody else prepares four copies of the third calculation: one unchanged, three with one change each that only they know (for instance 13/12 to 3/2, a face weight, a sign in the dissipation, a source moved by one cell). The judge names term and region for each in writing before the envelope is opened. Passed: all three found and nothing found in the unchanged one. Otherwise the comparison does not begin.

**Prediction:** (7), then (1) and (5), are largest in r < 1, by more than ten times the next. In the thin gas (10) differs in most cells.

## 6. At most three short runs, in the order of what they decide
All at 0.25, to t = 300, past the first maximum (`o025` 0.439, `h025` 0.346). *Gap closed* = (new − 0.346)/0.093. **Carries it:** ≥ 0.8. **Does not:** ≤ 0.2. Between: in part. Reported, not a verdict of the check: that needs 0.25 and 0.2 to t = 900.

| | Run | Decides | Time |
|---|---|---|---|
| 1 | `h025` with `[fluid] coupling = "fourth_order"` | whether the largest difference in the first rates (F1, F2, F3) is also that in the height | about 0.6 h on the card of `h016` |
| 2 | `h025` with `pressure_floor = 1e-24` | whether the 7.1·10⁹ cells matter (F6). Its count is read too: it should fall by at least half | about 0.4 h |
| 3 | `o025` with HLLE in the place of LLF | F5, from the other side, as Roemer has no LLF | a third of `o025` |

- Times of 1 and 2 are scaled from about 7 h for `h016` (as h⁻⁴), with the guide's factor 1.4 for run 1.
- Run 1 is not F1 to F3 of the other program: its faces take 16 points in the face's plane, and where a cell of atmosphere is near, as at the surface, the mean stays. So the 5 % at the surface stay in part. If it closes the gap only in part, that is the first thing to look at.
- If run 1 carries it, `h020` with the same key follows at once, both to t = 900, and the check is judged as before. Runs 2 and 3 then wait.
- If neither 1 nor 2 does, step 3 of D177 (section 5) comes before any further long run.
- **Not estimated here, so not excluded:** det γ̃ = 1 and tr Ã = 0 at every stage (our key exists), the joins after t ≈ 150, the longer steps of the coarse levels, first-order values at the surface.

## 7. What was read
**GR-Athena++ f534ca0f.** In full or large part: `configure.py` (options), `src/defs.hpp.in`, `task_list/gr/task_list_grmhd_z4c_monolithic.cpp`, `task_list_integrators_low_storage.cpp` (weights); `hydro/`: `hydro.cpp`, `calculate_fluxes.cpp`, `add_flux_divergence.cpp`, `new_blockdt.cpp`, `rsolvers/hd_llf.cpp`, `eigenvalues.hpp`; `reconstruct/reconstruction.cpp`, `recon_weno5.cpp`; `coordinates/gr_dynamical.cpp`; `eos/eostaudyn_ps_gr.cpp`; `z4c/primitive/` (solver, floors, ideal gas); `z4c/`: `z4c.cpp`, `calculate_z4c_rhs.cpp`, `matter_sources.cpp`, `adm_z4c.cpp`, `boundary_conditions.cpp`, `new_blockdt_z4c.cpp`; `utils/finite_differencing.hpp`, `.tpp`; `comm/refinement_ops.cpp`, `physical_bcs.cpp`; `mesh/mesh_refinement_cc.cpp`, `mesh_refinement_cx.cpp`, `mesh_standard_enroll.cpp`; `pgen/gr_tov.cpp` to line 1480.
**Roemer 0.18.0.** `hydro/`: `fluid_scheme.rs`, `fluid_cells.rs`, `fluid3d.rs`, `fluid_tree.rs`, `fluid_tree/step.rs`, `points_to_cells.rs`, `fluid_budget.rs`, parts of `eos.rs`; `mesh/`: `refinement.rs`, `join.rs`, `step/matter.rs`; `spacetime/`: `z4c.rs`, `z4c_grid.rs`, `boundary.rs`, parts of `z4c_rates.rs`, `algebraic.rs`; `run/registry/table.rs`, parts of `runfile.rs`, `observers/rows.rs`. Of the card's kernels only the list of steps and the edge's speeds: that they do what the processor does is taken from the release's tests.
**Not read:** in either program the exchange between blocks or cards; in the other one magnetic fields, tables, neutrinos and the other Riemann solvers.

## 8. Before the short runs, 2 January 2027
- The run files are `roemer/h025_fourth.toml` and `roemer/h025_pfloor.toml`; `pressure_floor` belongs under `[fluid.atmosphere]`. The pair that follows a "carries it" is `roemer/h020_fourth.toml` and `roemer/h025_fourth900.toml`. Each saves a film. The queue and its reader are `runs/short_runs.sh`; the reader gives 0.3460 for `h025` and 0.3863 for `h020`, as the judge does. Program: 0.18.0, one RTX 4090.
- **Read from the stored outputs, at no cost:** Roemer's `h025` and `h020` have lost less than 10⁻³ % of their rest mass at t = 300. So a loss of mass does not explain their low first height, as it may in the other program with Roemer's usual settings (−1.7 %).
