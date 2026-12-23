# A resting black hole that runs away

A single spinning puncture without momentum left its place and ran 14 M in 150 M with `[evolution] dissipation = 0.5`, with no warning. This study asks why. Plan, predictions and marks were committed before the runs: [PLAN.md](PLAN.md).
All runs: Z4c, moving-puncture gauge (η = 2), RK4, courant 0.25, five levels, finest spacing h = 1/8 unless said, processor. **Cells per mass** means the puncture's mass parameter over the finest spacing; the fault has 6.4.

## Shown
**1. The dissipation of the metric fields does it, inside the horizon.** 6.4 cells per mass; distance from the start at t = 20, and the growth rate of the speed over t = 12 to 24:

| run | dissipation 0.5 acts on | distance at 20 | rate per M |
|---|---|---|---|
| R0 | everything (repeats the fault to the last bit) | 0.328 | 0.105 |
| X | metric and curvature (χ, γ̃, K̂, Ã, Θ) | 0.274 | 0.109 |
| XM | χ, γ̃ only | 0.266 | 0.117 |
| Rin | everything, only within r = 0.5 of the puncture (horizon at 0.85) | 0.239 | 0.116 |
| G | Γ̃, α, β only | 0.003 | rests (0.045 at t = 40) |
| XA | K̂, Ã, Θ only | 0.005 | rests to t = 25 |
| Rout | everything, only outside r = 0.5 | 0.003 | rests to t = 24 |

(Elsewhere 0.1.) Imposing det γ̃ = 1 and tr Ã = 0 after every step changes nothing (0.320).

**2. It is a growing mode, not a push.** Without spin and with the hole at a cell centre (S1) everything is symmetric but for the boxes' places; the start is then 10⁻⁶, and the speed still grows, by 0.090 per M over t = 30 to 40. The spin is not needed (S2: 0.41 at t = 20, along the diagonal).

**3. The motion is real.** (1/8π)∮√γ(K_i^k − Kδ_i^k)dS_k grows next to the hole first and passes 0.02 at r = 1.4, 6, 12, 18 at t = 9, 14.5, 22, 28; nothing is outside before that front, so the momentum constraint is violated in it. After it the hole is a boosted hole and coasts, also when the dissipation is set back.
The horizon's mass stays within about 1 % (6.4 cells), so nothing warns.

**4. What counts is the dissipation as a term on the resolved field, not on grid noise.** The term is ε h⁵/64 ∂⁶. Predicted before the run (amendment 1): the finer grid h = 3/32, on which 0.5 moves the hole only 0.05 by t = 20 and 0.19 by t = 40, runs away like R0 if ε is raised by (4/3)⁵ to 2.1. **It does**: 0.29 by the
mark's count (0.19 from the true start) at t = 20, rate 0.130 over t = 12 to 24 against R0's 0.105. By the rate rule first written it failed (0.019), because the gauge's first swing fell into the rule's window.

**5. With 6.4 cells the size of the dissipation decides**: 0 → 0.002 M at t = 60 (Z64), 0.1 → 0.030 (D64), 0.5 → 3.75 (the fault).

**6. The time step is not the cause as far as the model goes** (`tools/symbol.py`): every level has courant 0.25; the largest rate of the dissipation is 0.375 of RK4's 2.785, and no wave of the scalar model with advection is amplified up to ε = 1. The run with half the courant factor: see the table of the later runs.

## The default, 0.1, on coarser holes
Distance from the start / mean speed over the last 5, in the code's units, h = 1/8, the hole scaled:

| cells per mass | t = 20 | 40 | 60 | 100 | |
|---|---|---|---|---|---|
| 4 | 0.111 / 0.011 | 0.393 / 0.016 | 0.866 / 0.031 | 3.965 / 0.099 | runs away; horizon mass 8 % low, spin wrong |
| 4.5 | 0.786 / 0.078 | | | | runs away (stopped at 22) |
| 5 | 0.211 / 0.023 | 0.936 / 0.039 | 1.751 / 0.041 | 3.423 / 0.042 | runs away, then coasts |
@D57@
| 6.4 | 0.013 / 0.0013 | 0.028 / 0.0004 | 0.030 / 0.0002 | 0.030 / 0.0003 | stops; from finite-difference data (pA) 0.17 at 100, 0.31 at 150 |
| 8 | 0.005 / 0.0003 | 0.031 / 0.0018 | 0.077 / 0.0025 | 0.182 / 0.0026 | drifts at a constant speed |
| 10 | 0.0004 / 0.0004 | 0.0016 / 0.0001 | 0.004 / 0.0001 | 0.009 / 0.0001 | rests |
@TEN@

## Open
- **Why** the metric's dissipation at an unresolved puncture turns a velocity into more velocity. Two proposed causes were tested and are refuted: the dissipation inside the lopsided advection stencil as the driver when ε = 0 (doubled for χ and γ̃, U40: 0.061 at t = 40 against 0.111; halved, H40: it starts earlier, not later);
  and the floor of χ (no point is at or below 10⁻⁴ in K0; at most 2 below 10⁻³). A budget of the net force by term inside the horizon (B0) failed its prediction: the terms nearly cancel and change sign.
- **At 4 cells the hole starts by itself without any dissipation** (Z40: 0.008, 0.111, 0.334 at t = 20, 40, 60). There the coarse grid is a cause of its own; 0.1 starts it earlier. With centred advection for χ and γ̃ the run broke up at t = 6.
- ε (h/M)⁵ does not order the slow cases (8 cells drifts, 6.4 stops): they depend on the start.
- A puncture 10⁻⁵ from a grid point ends at t = 5.5 to 6 with "the shift has blown up", at 0.1 and at 0.5, with the pre-collapsed lapse as well (S0, S0b); the comment at `NEAR_POINT_CELLS` in `runner.rs` says that lapse has no such limit.
- Not run: h = 1/16; 0.5 on single levels (Rin and Rout answer it: the region lies on the finest box); χ and γ̃ apart.
@LATER@

## Files
`tools/gen.py` writes the run files, `tools/switches.patch` holds the switches and measurements (never in the solver's code; it also carries a faster band fill and derivatives, checked to give the same bits), `tools/diag.py` and `tools/table.py` read them, `tools/one_by_one.sh` runs them.
D and D0 (finite-difference initial data for m = 0.5) did not start: "Bowen–York solve: no convergence in 200 iterations". T10a etc.: amendment 7.
