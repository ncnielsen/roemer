# Gauge wave with every field at every step: data for the tracer

24 December 2026, for [the plan of tracing](https://github.com/ncnielsen/roemer/blob/plan/trace-other-codes-0.16/context_ai_assisted_development/08_documentation/plan_trace_other_codes.md), part 4, no. 1. No criterion is attached to these runs.

Einstein Toolkit ET_2026_05, `ML_BSSN` (McLachlan 5750c75c), as released. Wave A = 0.1, 100 points along x, 5 across, Δx = 0.01, Δt = 0.0025, Runge–Kutta of order 4, 20 steps to t = 0.05; the settings of [PLAN.md](PLAN.md). Input: `tools/every_step.py DISSIPATION`.
On iconia, not in the repository: `~/runs/side_by_side/trace_gauge/known/out` (dissipation 0.02) and `planted/out`. **In the second one setting has another value**; it is hidden from whoever writes the tracer. The two input files differ in that line only, and the start is equal to the last bit.

**Form.** One file per field, `FIELD.x.asc`, rows `step, ix iy iz, t, x y z, value` with 17 digits. The line iy = iz = 3; nothing depends on y or z. ix = 0…105: three copies at each end, the 100 points are ix = 3…102, x = −0.49…0.50.

| Files | Meaning |
|---|---|
| `phi` | φ = ln(det γ)/12, so our χ = e^(−4φ) |
| `gt11`…`gt33`, `At11`…`At33` | conformal metric (determinant 1) and trace-free curvature |
| `trK`, `Xt1`…`Xt3` | K and Γ̃ⁱ, evolved |
| `alpha`, `beta1`…`beta3` | lapse and shift; ∂ₜα = −2αK, ∂ₜβⁱ = Γ̃ⁱ − 2βⁱ, both with advection |
| `A`, `B1`…`B3` | not used with these settings |
| `H`, `M1`…`M3` | the constraints as that code computes them |

This is BSSN: there is no Θ. A rate of ours for K̂ and Γ̃ⁱ is comparable where Θ = 0 and without damping (κ₁ = 0). The rates themselves are not written, only the states one step apart: the fair comparison is one whole step of the same Runge–Kutta method from the same state.
