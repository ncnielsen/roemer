# Scalar–Gauss–Bonnet gravity

*Since release 0.11 (see the [known limitations](validation.md#known-limitations-of-release-011)).* Roemer evolves a theory beyond general relativity: a scalar field φ
coupled to the Gauss–Bonnet curvature 𝒢 = R_abcd R^abcd − 4 R_ab R^ab + R², in which black holes grow scalar hair. The full,
non-linear equations are solved, not an expansion in the coupling.

## The theory and the formulation

The shift-symmetric theory, β(φ) = λφ, in the normalization of East & Ripley 2021 (PRD 103, 044040, arXiv:2011.03547; their
V = α = 0). The coupling λ has the dimension of length². The scalar obeys □φ + λ𝒢 = 0; the metric equation contains
second derivatives of φ multiplied by the curvature.

The equations are evolved in the **modified harmonic gauge** of Kovács & Reall 2020 (arXiv:2003.08398), in which they are
well-posed at weak coupling: the gauge condition uses g̃^ab = g^ab − Ã n^a n^b and the constraint terms ĝ^ab = g^ab − Â n^a n^b,
with (Ã, Â) = (0.2, 0.4) by default as in East & Ripley. The fields are g_ab, ∂_t g_ab, φ, ∂_t φ and the gauge source H_a. The second
time derivatives enter the equations linearly but not diagonally, so an 11 × 11 linear system is solved at every point;
where it has no solution (too strong a coupling) the run stops. Grids, refinement, dissipation and excision are those of
[the generalized harmonic formulation](generalized-harmonic.md).

## Excision in this theory

Three things differ from the generalized harmonic runs:

- **The coupling is switched off inside the horizon.** It falls smoothly to zero between two radii (`switch_off`), both
  inside the horizon, so that the excised surface lies in general relativity with a free scalar. For a spinning hole
  the radii are Kerr–Schild radii, constant on the horizon. East & Ripley (Sec. III C) name this as an alternative to
  excising close to the horizon.
- **A term against the shortest waves** (`shift_term`). Inside the horizon the shift exceeds the speed of light, and the centred
  second difference then lets waves of a few grid points grow. The term (β^i)² δ_i⁶u/(12h²), which vanishes like h⁴, removes
  that growth from the shifted wave equation.
- **More dissipation**: 0.5 by default. The modified gauge keeps mixed second derivatives that cancel in harmonic gauge, and the centred
  differences treat ∂_x² and ∂_x∂_y differently at wavelengths of a few grid points. In flat space without any coupling these
  waves then grow at a rate of up to 0.25/h for (Ã, Â) = (0.2, 0.4), and of 0.018/h with dissipation 0.1; from 0.15 on none
  grows. The coupling raises the need: in flat space with a constant ∂_i∂_jφ, dissipation 0.5 keeps all waves from growing up to
  λ |∂_i∂_jφ| ≈ 0.01 and 1.0 up to 0.02, while with exact derivatives nothing grows there (`solver/examples/mgh_symbol.rs`). For
  λ = 0.07M² without spin, λ ∂_r²φ is about 0.011 on the horizon (decoupling limit), so such runs are close to that limit: if
  one fails at a strong coupling, try `dissipation = 1.0`. At λ = 0.07M² without spin and h = 0.1M that changed the scalar on the horizon by at most 0.33 % between 10M and 60M. Around a hole, runs with 0.1 fail within a few M at h = 0.1M.

The zone between `outer` and the horizon must be resolved. At spin 0.7 and h = 0.1M, a zone that ended 0.06M inside
the horizon at the poles changed the scalar on the horizon by 5 %. Repeat a run with other radii to see their effect.

## Run files

```toml
format = 3
[grid]
spacing = 3.2            # level 0; the finest of 6 levels has 0.1
points = 65
levels = 6
[initial_data]
kind = "kerr_schild"     # a hole at rest at the origin, the scalar zero
mass = 1.0
spin = 0.0
[evolution]
formulation = "sgb"
t_end = 100.0
dissipation = 0.5
[evolution.sgb]
lambda = 0.07
a_tilde = 0.2
a_hat = 0.4
kappa = -1.0             # constraint damping; default −1/mass
shift_term = true
[excision]
radius = 1.1
switch_off = [1.5, 1.9]
[device]
kind = "gpu"             # or "cpu"
[[observe]]
kind = "horizon"
every = 1.6
[[observe]]
kind = "constraint"
every = 1.6
```

The scalar starts at zero, which solves the constraints of this theory for Kerr data (East & Ripley, Sec. III D), and grows
to its static profile in about 25M to 50M. The observer `horizon` writes the scalar averaged over the area of the apparent
horizon, the area, the irreducible mass, the angular momentum and the mass (the area may shrink in this theory);
`constraint` writes the RMS of the gauge constraint. The run above takes about 12 minutes on an RTX 4090.

## A check without another code

At weak coupling the average of the static scalar over the horizon of a Kerr hole of mass M and spin parameter a is an integral. The horizon's
area element is uniform in cos θ, so only the l = 0 part of the source contributes:

```text
⟨φ⟩ = λ ∫_{r₊}^∞ dr/Δ(r) ∫_{r₊}^r dr′ ½ ∫ (r′² + a² cos²θ) 𝒢(r′, θ) d cos θ,   Δ = r² − 2Mr + a²
```

For a = 0 it is (11/6) λ/M²; for a = 0.7M it is 1.627 λ/M². A run with λ = 0.001M², a = 0.7M and h = 0.1M gives 1.613 λ/M² at 60M (−0.9 %), and one with h = 0.067M the same (−0.8 %).

## Comparison with a published result

East & Ripley 2021, Fig. 2: the scalar averaged over the horizon against time, λ = 0.07M², from φ = 0 on a Kerr hole. They give
no error bar; a tolerance of 2 % on the value at 100M was agreed before the runs. Their values were read off the figure's vector
graphics.

| Spin | h | ⟨φ⟩ at 100M | paper | difference | peak | paper | change of M | paper |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.1M | 0.1299 | 0.1308 | −0.7 % | 0.1373 | 0.1381 | −0.0073 | −0.0066 |
| 0 | 0.067M | 0.1304 | 0.1308 | −0.3 % | 0.1381 | 0.1381 | −0.0069 | −0.0066 |
| 0.7M | 0.05M | 0.1162 | 0.1166 | −0.4 % | 0.1244 | 0.1244 | −0.0080 | −0.0088 |

Without spin, at h = 0.1M, moving the zone and the excised sphere inwards (`[1.4, 1.8]`, radius 1.0) changed the scalar by 0.4 % at 24M.
The result must not depend on where inside the horizon the coupling is switched off. At spin 0.7 that needs h = 0.05M
(`switch_off` in Kerr–Schild radii; the horizon is at 1.714M):

| h | ⟨φ⟩ at 60M, `[1.15, 1.5]` | `[1.2, 1.6]` | difference |
|---|---|---|---|
| 0.067M | 0.1173 | 0.1142 | −2.7 % |
| 0.05M | 0.1160 | 0.1160 | +0.06 % |

At h = 0.1M, 0.067M and 0.05M the first zone gives 0.1151, 0.1173 and 0.1160 at 60M: not a monotonic sequence, so no
order of convergence and no error bar can be taken from it.

## Growth of the shortest waves

East & Ripley's Fig. 1 asks whether noise on flat space with a scalar wave (λ = 0.025 L²) grows faster on finer grids. The table gives the difference of
∂_t g_ab between the grids L/256 and L/512 over its value at t = 0 (`gpu/examples/sgb_hyperbolicity.rs`); the paper does not state its dissipation.

| Dissipation | harmonic gauge, t = L | t = 3L | modified gauge (0.2, 0.4), t = L | t = 3L |
|---|---|---|---|---|
| 0.1 | 0.880 | 1.764 | 7.45 | 2710 |
| 0.2 | 0.607 | 0.961 | 0.817 | 1.020 |
| 0.5 | 0.392 | 0.503 | 0.667 | 0.714 |
| 1.0 | 0.291 | 0.330 | 0.569 | 0.570 |

At 1.0 the paper's finding is reproduced: growth in harmonic gauge, practically none in the modified gauge. The paper's curves (read off its plot)
lie lower, about 0.35 in the modified gauge at t = 3L, and fall slowly where ours stay level. At the default 0.5 a slow growth remains in the
modified gauge. It comes from the differences at the shortest waves (see "More dissipation" above), not from the equations.

## What the tests show

Tests in `solver/src/spacetime/sgb/` (run with `cargo test --release -p numerical-relativity sgb::`):

| Test | Result |
|---|---|
| The linear system against the metric and scalar equations written with generalized Kronecker deltas | equal to 2·10⁻¹⁰ |
| The Bianchi identity of the Gauss–Bonnet terms | order 3.99 |
| 𝒢 on Schwarzschild and Kerr | order 3.99, 4.00 |
| λ = 0 and Ã = Â = 0: the generalized harmonic right-hand side | equal to 2·10⁻¹⁵ |
| The gauge wave in the modified gauge | order 3.96, 3.99 |
| The static scalar at weak coupling on an excised Schwarzschild hole, r > 2.5M | order 4.5 |
| **The coupling on** (`coupled_system_self_converges_at_fourth_order`): self-convergence of the full system at λ = 0.002 L², a smooth horizonless lumpy metric (ε = 0.01 in every component, depending on x, y and t) with a scalar of amplitude 0.1 on the periodic unit square, to t = 0.5 L, n = 16, 32, 64; max \|𝒢\| ≈ 9 L⁻⁴ at t = 0 | solution: Q = 13.7, **order 3.78**; the coupling's part u(λ) − u(0) (size 1.0·10⁻³): Q = 13.3, **order 3.73** |
| A run file end to end, and the files that are refused | passes |
| A run stopped half-way and resumed | bit for bit the uninterrupted run |
| GPU (SG1, SG2): an excised spinning hole, and a tree of three levels | bit for bit the processor's |

## Not yet

Couplings other than β = λφ, a potential, moving and binary black holes, scalar and gravitational radiation at large radii.
