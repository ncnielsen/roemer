# Scalar–Gauss–Bonnet gravity

Roemer evolves a theory beyond general relativity: a scalar field φ
coupled to the Gauss–Bonnet curvature 𝒢 = R_abcd R^abcd − 4 R_ab R^ab + R², in which black holes grow scalar hair. The full,
non-linear equations are solved, not an expansion in the coupling.

*See also the [known limitations](known-limitations.md#excised-spin).*

## Run files

```toml
format = 4
defaults = "0.18"
system = "scalar_gauss_bonnet"
[grid]
spacing = 3.2            # level 1; the finest of 6 levels has 0.1
points = 65
levels = 6
[scalar_gauss_bonnet]
lambda = 0.07
switch_off = [1.5, 1.9]
[initial_data]
kind = "kerr_schild"     # a hole at rest at the origin, the scalar zero
mass = 1.0
kerr_a = 0.0
[gauge]
a_tilde = 0.2
a_hat = 0.4
[evolution]
t_end = 100.0
dissipation = 0.5
shift_term = true
[evolution.damping]
kappa = 1.0              # constraint damping; default 1/mass
[[excision]]
body = 1
radius = 1.1
[device]
kind = "gpu"             # or "cpu"
[[observe]]
kind = "horizon"
every = 1.6
[[observe]]
kind = "constraints"
name = "constraint"
every = 1.6
```

Values that make no sense are refused when the file is read; `courant` and `dissipation` have the limits of the
[generalized harmonic](generalized-harmonic.md) files.

The scalar starts at zero, which solves the constraints of this theory for Kerr data (East & Ripley, Sec. III D), and grows
to its static profile in about 25M to 50M. The observer `horizon` writes the scalar averaged over the area of the apparent
horizon, the area, the irreducible mass, the angular momentum and the mass (the area may shrink in this theory);
`constraint` writes the RMS of the gauge constraint. The run above takes about 12 minutes on an RTX 4090.

## Two schemes for the scalar

`scalar_scheme` chooses how the scalar is evolved. The metric is evolved in the same way with both.

| | `"centred"` (the default) | `"upwind"` |
|---|---|---|
| evolved beside φ | ∂_t φ | q = ∂_t φ − β^i ∂_i φ, the derivative along the normal of the slice times the lapse |
| differences along the shift | centred | leaning to the side the shift points to, of fourth order |
| coupling inside the horizon | falls to zero between the two radii `switch_off` | complete down to the excised sphere |
| term against the shortest waves (`shift_term`) | acts on the metric and the scalar | acts on the metric only |

**Why there is a second scheme.** Inside the horizon every signal travels inwards, but the errors of centred differences do not have to: some waves of a few grid
points travel outwards on the grid. They carry the error of the switch-off zone and of the excised surface to the horizon, where it changes the average of the
scalar. With q the second differences of φ carry γ^ij, which is positive inside the horizon too, and differences that lean along the shift damp these short waves.

To use it, give the key in the place of `switch_off`:

```toml
[scalar_gauss_bonnet]
lambda = 0.001
scalar_scheme = "upwind"
```

What to know:

- **It has been tested at weak coupling only.** The curvature is largest inside the horizon, and without a switch-off zone the coupling acts there too. At a strong coupling the equations can therefore
  lose their solution earlier, which stops the run.
- **A file with `"upwind"` and `switch_off` is refused.** So is a file with `"centred"` and no `switch_off`.
- Leave several points between the excised sphere and the horizon: seven or more along every axis.
- It runs on the processor and on a card, with the same results to the last bit.
- A checkpoint of one scheme does not go on with the other, because the field saved beside φ is another one.

## What to check in your own run

- **The switch-off zone** (with `scalar_scheme = "centred"`)**.** The result must not depend on where inside the horizon the coupling is switched off
  (`switch_off`, in Kerr–Schild radii) or on the excision radius. Run twice with the zone moved inwards; at a = 0.7M
  this needs h = 0.05M or finer.
- **Convergence.** Compare at least two spacings. At a = 0.7M the values at three spacings need not approach a limit in
  order, so an error bar cannot always be read off them.
- **Dissipation.** On finer grids the shortest waves can grow (East & Ripley's Fig. 1; `gpu/examples/sgb_hyperbolicity.rs`
  measures it). With dissipation 1.0 the modified gauge shows practically no growth; at the default 0.5 a slow growth
  remains, from the differences at the shortest waves, not from the equations (see "More dissipation" under [Excision in this theory](#excision-in-this-theory)).

## A check without another code

At weak coupling the average of the static scalar over the horizon of a Kerr hole of mass M and spin parameter a is an integral. The horizon's
area element is uniform in cos θ, so only the l = 0 part of the source contributes:

```text
⟨φ⟩ = λ ∫_{r₊}^∞ dr/Δ(r) ∫_{r₊}^r dr′ ½ ∫ (r′² + a² cos²θ) 𝒢(r′, θ) d cos θ,   Δ = r² − 2Mr + a²
```

For a = 0 it is (11/6) λ/M²; for a = 0.7M it is 1.627 λ/M². A run at weak coupling (say λ = 0.001M²) should approach
these values once the scalar has settled.

## Not yet

Couplings other than β = λφ, a potential, moving and binary black holes, scalar and gravitational radiation at large radii.

## The theory and the formulation

The shift-symmetric theory, β(φ) = λφ, in the normalization of East & Ripley 2021 (PRD 103, 044040, arXiv:2011.03547; their
V = α = 0). The coupling λ has the dimension of length². The scalar obeys □φ + λ𝒢 = 0; the metric equation contains
second derivatives of φ multiplied by the curvature.

The equations are evolved in the **modified harmonic gauge** of Kovács & Reall 2020 (arXiv:2003.08398), in which they are
well-posed at weak coupling: the gauge condition uses g̃^ab = g^ab − Ã n^a n^b and the constraint terms ĝ^ab = g^ab − Â n^a n^b,
with (Ã, Â) = (0.2, 0.4) by default as in East & Ripley. The fields are g_ab, ∂_t g_ab, φ, ∂_t φ (or q, see [Two schemes for the scalar](#two-schemes-for-the-scalar)) and the gauge source H_a. The second
time derivatives enter the equations linearly but not diagonally, so an 11 × 11 linear system is solved at every point;
where it has no solution (too strong a coupling) the run stops. Grids, refinement, dissipation and excision are those of
[the generalized harmonic formulation](generalized-harmonic.md).

## Excision in this theory

Three things differ from the generalized harmonic runs:

- **The coupling is switched off inside the horizon** with the centred scheme of the scalar. It falls smoothly to zero between two radii (`switch_off`), both
  inside the horizon, so that the excised surface lies in general relativity with a free scalar. For a spinning hole
  the radii are Kerr–Schild radii, constant on the horizon. East & Ripley (Sec. III C) name this as an alternative to
  excising close to the horizon.
- **A term against the shortest waves** (`shift_term`; with `scalar_scheme = "upwind"` for the metric only). Inside the horizon the shift exceeds the speed of light, and the centred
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

### The equations of the upwind scheme

With p = ∂_t φ, the equations at a point are solved for ∂_t² g_ab and ∂_t² φ as in the centred scheme. Before that p and its gradient are formed from q, and after it the rate of q:

```text
p      = q + β^j ∂_j φ
∂_i p  = ∂_i q + (∂_i β^j) ∂_j φ + β^j ∂_i ∂_j φ
∂_t q  = ∂_t²φ − (∂_t β^j) ∂_j φ − β^j ∂_j p
```

The derivatives of the shift follow from those of the metric, ∂β^j = γ^jk (∂g_0k − ∂γ_kl β^l). In β^j ∂_j φ of the first line and in β^j ∂_j q of the last one the difference along each axis has the weights
(−3, −10, 18, −6, 1)/12h at the points −1 to 3 where the shift is positive, and the mirror image where it is negative. All others are centred. A point without three evolved points on
every side copies its rates. The derivation and the tests: [the plan](https://github.com/ncnielsen/roemer/blob/main/verification/scalar-quiet-inside-0.20/PLAN.md).

## Verification

Compared with East & Ripley 2021 (Fig. 2: the scalar averaged over the horizon, λ = 0.07M², spins 0 and 0.7M): passed,
by criteria set before the runs but without an error bar, with the centred scheme. Results:
[Beyond general relativity](https://numericalsolution.com/verification/beyond-gr.html). The tests are in
`solver/src/spacetime/sgb/` (`cargo test --release -p roemer-core sgb::`).
