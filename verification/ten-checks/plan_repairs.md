# Plan of the repairs after the diagnosis (decision D73), with marks

The marks are written before the code and the runs. A missed mark is reported as missed and stays here. The marks of
parts 2 and 3 are added, and committed, before their own runs.

## Part 1. Constraint damping κ₁/α, and a warning

Source: Alic, Kastaun and Rezzolla 2013 (arXiv:1307.7391), section "Improved damping". They replace the constant κ₁ in
the equations of K, Θ and Γ̂ (every place where it stands) by κ₁/α, so that the product ακ₁ does not go to zero near a
singularity; the terms are then covariant in space only. They use κ₁ = 0.02 and 0.1 for one black hole.

**Design.** Run-file key `[evolution.damping] divide_by_lapse = true`, off by default. In every damping term the
product ακ₁ becomes κ₁: the code never divides by α, so α = 0 gives a finite number. The option travels in the flag
word that the kernels already receive, so no kernel gets a new argument.

**Hypothesis about α → 0.** With the option on, the damping terms have the rate 2κ₁ at every point, whatever α is. The
limit of the time step is 2κ₁Δt below the integrator's limit on the real axis: the same as for α = 1 without the option.
So nothing new is stiff inside a hole; what is new there is only that constraints are damped.

**Marks.**

| | what | mark |
|---|---|---|
| 1a | off: records | no golden or identity record is changed, and their tests pass |
| 1b | on: one point | the right-hand side equals the one without the option and with κ₁/α put in for κ₁, to 1e-13 of its largest value, for Z4c, CCZ4 and Z4cc |
| 1c | on: α = 0 | the right-hand side is finite, and ∂ₜΘ changes with Θ at the rate −κ₁(2+κ₂) |
| 1d | on: processor and emulated card | 0 values differ: vacuum (RK4 and low-storage), refined tree, star, cosmology |
| 1e | on: one card and many blocks | 0 values differ: refined vacuum, refined star, periodic box |
| 1f | on: order | the gauge wave with damping keeps the order asked of the solver without the option (the mark of `convergence_formulations`) |
| 1g | on: one black hole (puncture, κ₁ = 0.02 and 0.1, to t = 20 M) | finite; the Hamiltonian constraint outside the horizon at most 1.5 times that of the same run without the option |
| 1h | on: one star (TOV, one level, to t = 200) | finite; the change of the central density at most 1.5 times that of the run without the option |
| 1i | on: identity | a checkpoint of a run without the option is refused by the same run with it, and the reason names the key |
| 1j | warning | no run file of the repository triggers it in `roemer check` |
| 1k | warning | a run whose lapse grows logs it once, and before its values stop being finite |

**The warning.** The fastest damping rate is κ₁ max(2, 2+κ₂) times the largest α (times 1 with the option). The limits
on the negative real axis are those of the stability polynomials: 2.785 (RK4), 2.512 (RK3), 4.656 (low-storage RK4). The
warning is given above 0.8 of the limit: the dissipation takes a part of the same limit, and in the runs of the
diagnosis α grew exponentially, so 0.8 comes before the end. `roemer check` uses α = 1 for isolated bodies and the
lapse of the homogeneous universe for cosmological runs; the run uses the largest α it finds where it has the values on
the processor (every step there; on a card, at the steps with observers or checkpoints).
