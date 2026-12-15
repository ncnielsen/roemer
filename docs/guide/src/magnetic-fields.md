# Magnetic fields: ideal GRMHD

Since 0.10 the cell-centred fluid of [refined runs](fluids.md#stars-on-refined-grids) can carry a magnetic field:
ideal general-relativistic magnetohydrodynamics (GRMHD), with the field kept divergence-free to round-off on every
box of the refinement tree. It is turned on in the run file with `[fluid] mhd = true`.

## Why these methods

The frontier study of 0.10 reproduces the magnetised binary neutron star of Wen, Kalinani, Chabanov, Campanelli,
Ciolfi & Zlochower 2026 ([arXiv:2605.30548](https://arxiv.org/abs/2605.30548), model 0000). They evolve the matter
with IllinoisGRMHD (Etienne, Paschalidis, Haas, Mösta & Shapiro 2015, Class. Quantum Grav. 32, 175009,
[arXiv:1501.07276](https://arxiv.org/abs/1501.07276)), and their section II names its methods: PPM reconstruction,
the HLL(E) Riemann solver, "the conservative-to-primitive inversion algorithms of" Palenzuela et al. 2015 and Newman
& Hamlin 2014, and "IGM evolves the vector potential using the generalized Lorenz gauge [Etienne, Paschalidis, Liu
& Shapiro 2012, Phys. Rev. D 85, 024013, [arXiv:1110.4633](https://arxiv.org/abs/1110.4633)] and computes the
magnetic field from its curl". The same choices are made here, each from its source:

| What | Here | Source |
|------|------|--------|
| Divergence control | vector potential A_i on the cell edges, B̃ = curl A on the faces | Etienne et al. 2015, eqs. 14–16, 27–30, Table 1 |
| Gauge | generalized Lorenz gauge, Φ̃ = √γ Φ on the vertices, damping ξ | Etienne et al. 2012; 2015, eqs. 17, 34–38 |
| Induction fluxes | two-dimensional HLL electric field at the edges | Etienne et al. 2015, eq. 33 (Del Zanna et al. 2003) |
| Fluxes of D, S_i, τ | Valencia GRMHD, HLLE | Antón et al. 2006; Giacomazzo & Rezzolla 2007; Etienne et al. 2015, eq. 25 |
| Wave speeds | v₀² = v_A² + c_s²(1 − v_A²) in the hydrodynamic speeds | Etienne et al. 2015, eqs. 22–24 |
| Primitive recovery | one-dimensional root in x = hW, Brent's method | Palenzuela et al. 2015, appendix A |
| Initial field | A_φ = A_b ϖ² max(P − P_cut, 0)^n_s about each star | Wen et al. 2026, eq. 2; Etienne et al. 2015, eqs. B.1–B.2 |
| Field on refined boxes | A and Φ̃ prolonged by third-order, line-averaged Lagrange interpolation, restricted as line averages | Etienne et al. 2015, secs. 2 (step iii) and 3.2 |
| Outer boundary of A, Φ̃ | linear extrapolation on level 0 | Etienne et al. 2015, sec. 3.5, eqs. 39–40 |
| Limits after the recovery | W ≤ 10; 0.9 P_cold ≤ p, p ≤ 100 P_cold at low density | Etienne et al. 2015, sec. 3.4 |
| Tabulated EOS | P(ρ, ε, Y_e) in the recovery, T from ε; D Y_e advected with the upwind Y_e | Palenzuela et al. 2015; Werneck et al. 2023 |

The reconstruction is the fluid's own (`[evolution] fluid_reconstruction`; PPM as in the paper, MC by default),
the time integration the fluid's TVD Runge–Kutta scheme of third order (the paper uses RK4 with Carpet's vertex
grids; the cell-centred refined fluid here takes RK3 with Berger–Colella refluxing).

## Variables and equations

The field the Eulerian observer measures is B^i; the code evolves the covariant vector potential A_i and the
densitized scalar potential Φ̃ = √γ Φ, with

- B̃^i = √γ B^i = ε̃^{ijk} ∂_j A_k,
- ∂_t A_i = ε̃_{ijk} v^j B̃^k − ∂_i(αΦ − β^j A_j), v^i = α v^i_(n) − β^i (the coordinate velocity),
- ∂_t Φ̃ + ∂_j(α√γ A^j − β^j Φ̃) = −ξ α Φ̃.

The hydrodynamic variables (D, S_i, τ) carry the field's momentum and energy (Antón et al. 2006, in the notation of
Giacomazzo & Rezzolla 2007, with b² the comoving field's square and p* = p + b²/2):

- S_j = √γ [(ρhW² + B²) v_j − (B·v) B_j],
- τ = √γ [ρhW² − p + B²/2 + (B²v² − (B·v)²)/2] − D,
- F^a(S_j) = S_j(αv^a − β^a) − √γ α (B_j/W² + (B·v) v_j) B^a + √γ α p* δ^a_j,
- F^a(τ) = τ(αv^a − β^a) + √γ α p* v^a − √γ α (B·v) B^a,

and the stress the sources and the spacetime see is S^{jk} = (ρh + b²)W² v^j v^k + p* γ^{jk} − b_⊥^j b_⊥^k. The
field is in Heaviside–Lorentz form (magnetic pressure b²/2, as IllinoisGRMHD's b^μ = B^μ/√(4π)); one code unit of
field is `mhd::B_UNIT_GAUSS` = 8.35 × 10¹⁹ G (G = c = M☉ = 1).

## The staggered grid

On a box of n points per side (the spacetime's points) and n − 1 cells per side:

| Quantity | Where |
|----------|-------|
| ρ, v^i, p, D, S_i, τ, B^i (primitive) | cell centres |
| B̃^x, B̃^y, B̃^z | x-, y-, z-faces |
| A_x, A_y, A_z | x-, y-, z-edges (centre along their own axis, vertices along the others) |
| Φ̃ | vertices (the points of the box) |

The discrete curl differences neighbouring edges, so the divergence of every cell, the sum of its six faces'
differences, vanishes to round-off whatever A is. The field at a cell centre (for the primitive recovery and the
reconstruction) is the mean of its two faces' B̃ over √γ. At a face the normal field is the face's own, the two
transverse components are reconstructed from the cells. The electric field at an edge along c (with a, b the next
two axes) is IllinoisGRMHD's eq. 33: the velocities reconstructed across the a-faces and then along them to the
edge (four states), B̃^b from the b-faces reconstructed along a, B̃^a from the a-faces along b, and the speeds of the
two neighbouring faces on each side.

## Primitive recovery

Palenzuela et al. 2015 (appendix A) reduce the inversion to one unknown, x = hW, with the order-unity variables
q = τ/D, r = S²/D², s = B²/D, t = B·S/D^{3/2}: for each x the Lorentz factor, density and specific energy follow in
closed form, and f(x) = x − (1 + ε + P(ρ, ε)/ρ) W is bracketed by 1 + q − s and 2 + 2q − s (their eq. A8) and solved
by Brent's method. The equation of state enters only through P(ρ, ε) (`Eos::pressure_y`). With a tabulated
equation of state ([Neutron stars](fluids.md#tabulated-nuclear-equations-of-state)) it is P(ρ, ε, Y_e): Y_e = DY_e/D
is read before the solve and held fixed, as Palenzuela et al. do, and for each trial x the table's temperature is
found from ε̂ by its exact inversion, then p(ρ̂, T, Y_e), the same step as the hydrodynamic table recovery; the
cell's temperature is then T(ρ, ε, Y_e) from the root's ε (from ε, not p: p need not rise with T in a table). The
cold fallback takes the atmosphere's temperature at the cell's Y_e. The magnetised states carry their Y_e and T
through the fluxes, speeds and sources as the hydrodynamic ones do, and D Y_e is advected with the flux of D times
the upwind face value of Y_e, refluxed on refined grids like D. A cell
without field takes the hydrodynamic recovery, so a run with B = 0 is the hydrodynamic run bit for bit. The
atmosphere, its threshold, the cap of |S| below τ + D and the fallbacks of the hydrodynamic recovery
([Atmosphere](fluids.md#atmosphere)) are kept; a cell reset to the atmosphere keeps its field. The cold fallback is
IllinoisGRMHD's (Etienne et al. 2015, sec. 3.4: "we set the pressure to P_cold, which guarantees a successful
inversion"): the energy equation is dropped and x = h_cold(ρ̂)Ŵ is solved from D, S and B alone.

After a magnetised cell's recovery IllinoisGRMHD's limits apply (Etienne et al. 2015, sec. 3.4), each an option of
`[fluid]` that is on by default: a Lorentz factor above `w_max` = 10 is brought down to it with the direction of v
kept ("the speed is reduced to IllinoisGRMHD's default Lorentz factor limit, which is set to W = 10"), and the
pressure is held at or above 0.9 P_cold(ρ), and at or below 100 P_cold(ρ) where ρ < 100 ρ_atm or the lapse is below
the collapse threshold ("a pressure floor of 0.9 P_cold is imposed … at densities ρ0 < 100 ρatm or deep inside black
hole horizons, a ceiling on P of 100 P_cold is enforced"; `p_limits`). P_cold is the cold curve: the piecewise
polytrope's, for the Γ-law the initial data's polytrope K ρ^Γ (`tov`, `stars`; LORENE's data carry no K, so there
the pressure limits are off); a tabulated EOS has none here. A cell whose primitives the limits changed gets its
conserved variables recomputed from them at the end of the step (IllinoisGRMHD does so after every substep). Cells
with B = 0 take the hydrodynamic recovery and its own floors, so a run with B = 0 stays the hydrodynamic one bit for
bit.

## Refined boxes

A child box evolves the edges and vertices of its active region, its boundary included, with its own electric
fields. Its ghost edges and vertices take the parent's values (interpolated in time as the ghost cells) by
IllinoisGRMHD's "third-order, line-averaged Lagrange prolongation" of A_i and √γΦ (Etienne et al. 2015, sec. 2,
step iii), one axis at a time: along a vertex direction the parent's value where a child vertex is a parent vertex,
and halfway between two the cubic Lagrange polynomial through the four nearest parent vertices, (−1, 9, 9, −1)/16;
along an edge's own direction the edge values are line averages, and the two child edges take A(pc) ∓ ⅛(A(pc + 1) −
A(pc − 1)), the averages over the two halves of the parabola through the three parent averages (exact for
quadratics). The two child edges along a parent edge average to it, so the flux through every parent face is the sum
over the child faces tiling it. Before 0.10.x the vertex directions were linear (the mean of two); where the four
parent vertices would leave the parent box the linear weights are kept. ∇·B̃ = 0 on the child to round-off does not
depend on these weights (B̃ is the curl of A), and the interface flux is set by the restriction. After the child's two steps the
parent's edges and vertices under its active region take the child's: A_k the mean of the two child edges along the
parent edge, Φ̃ by injection. Because the child's boundary edges were moved by the fine electric fields, this
restriction is the refluxing of the induction equation (the parent's boundary edges get the time integral of the
fine electric fields, as the corrected EMFs of constrained-transport refinement do), and B̃ on both sides of the
interface agrees to round-off (test below). D, S_i and τ are refluxed with Berger & Colella's registers as before,
now with the magnetised fluxes. Boxes that move (`follow`, `chains_from`) keep the magnetic state of the cells they
held and prolong the rest from the new parent.

On level 0 the ghost layers of A_i and Φ̃ are extrapolated linearly from the active region after every stage, as
IllinoisGRMHD does (Etienne et al. 2015, sec. 3.5, eqs. 39–40: E_{i+1} = 2E_i − E_{i−1}, the innermost ghost layer
first, in +x, +y, +z, then −x, −y, −z, then the next layer outward). `a_outer = "fixed"` holds them at their initial
values instead (the behaviour before 0.10.x; the fluid's ghost cells on level 0 are held at the atmosphere either
way).

## In a run file

```toml
[fluid]
mhd = true
b_max = 1e-4        # the largest |B| = √(B_i B^i) on the grid (code units; 8.35e15 G here); or a_b = ... directly
n_s = 2             # A_phi = A_b varpi^2 max(P - P_cut, 0)^n_s (Wen et al. 2026: 2; IllinoisGRMHD's TOV test: 1)
p_cut = 0.4         # P_cut as a fraction of each star's central pressure (Wen et al. 2026: 0.4; IGM's test 0.04)
# xi = 6.0          # the gauge damping (1/length); default 1.5/Δt of the coarsest level (Etienne et al. 2015)
# e_mag = 1.399e-5  # instead of b_max: the initial magnetic energy, code units of M_sun c² = 1.787e54 erg
# w_max = 10.0      # IllinoisGRMHD's limits (the defaults): Lorentz factor cap (0: none), pressure limits,
# p_limits = true   #   and the level-0 ghosts of A, Φ̃ extrapolated linearly ("fixed": held)
# a_outer = "extrapolate"

[[observe]]
kind = "magnetic"   # t, E_mag, divB_max, divB_L2, B_max
every = 1.0
```

The field is laid out about each star's centre (TOV stars: their positions; LORENE data: the
`[[initial_data.star_centre]]` entries, which are then required), the potential of the nearest star, P the pressure
at the edge (the mean of its four cells) and P_cut a fraction of the pressure at the star's centre. Without `a_b`,
`b_max` or `e_mag` the field is zero.

`e_mag` sets the amplitude from the initial magnetic energy E_mag = ½∫ W b² √γ d³x over the composite grid (the
`magnetic` observer's): B is linear in A_b, so E_mag ∝ A_b², and one build with A_b = 1 fixes it. The energy is in
code units, M☉c² = 1.787 × 10⁵⁴ erg (`mhd::ENERGY_UNIT_ERG`); Wen et al. 2026's 2.5 × 10⁴⁹ erg is
`e_mag = 1.399e-5`. On a coarse grid the energy is that of the grid's field, which converges to the continuum one
as the star is resolved.

The `fields` observer writes the field as `B` (B^i), `b2` (b², twice the magnetic pressure) and `divB` (the cells'
∇·B̃), averaged to the points as the fluid's fields ([Output reference](outputs.md#3d-output-and-films-the-fields-observer));
asking for them without `mhd = true` is refused. `mhd = true` needs stars (`tov`, `stars`, `lorene`) and the HLLE Riemann solver (HLLC
remains for hydrodynamics); it runs on the processor and, with `device = "gpu"`, on the card. A one-level `tov` run with `mhd = true` runs on
the cell-centred fluid (one box) instead of the vertex-centred one, so its hydrodynamics differs from the one-level
run without the field at truncation level.

The `magnetic` observer writes the magnetic energy E_mag = ½∫ W b² √γ d³x (Wen et al. 2026, eq. 3: ½∫ u^t b² √−g
d³x), the largest and the L2 norm of the discrete ∇·B̃ and the largest |B|, over the composite grid (every box's
active cells not covered by a finer box).

## On the GPU

With `device = "gpu"` the field runs on the card (`gpu/src/mhd.cu`, compiled after the fluid's kernels), every
operation as on the processor (no fused multiply-add), so the output equals a processor run's bit for bit: the
curl and the cell fields, the recovery with Brent's method, the faces with the field, the electric fields at the
edges, the gauge, the prolongation and restriction of A and Φ̃ between levels. Boxes that move are rebuilt on the
processor between a download and an upload, as for the hydrodynamics. The card holds per point of the boxes about
31 more doubles (the magnetic state, its Runge–Kutta states, the states before and after a step, the points'
metric) and 35 shared by all boxes; `nr-run check` adds them to its estimate.

| Test | What it covers |
|---|---|
| GF18 | a twisted field on a blob crossing a refinement boundary (flat space, MC): every value after each of six coarse steps |
| GF19 | a magnetised TOV star on two levels coupled to Z4c with PPM (the paper's reconstruction) |
| GF20 | a SLy star with magnetic pressure up to the gas pressure, WENO-Z with the positivity limiter on two levels, MP5 on one |
| GR24 | a magnetised run file on two levels, its box following the star, the `magnetic` observer: GPU and GPU stopped and resumed equal the processor |
| GF21 | the field with a tabulated EOS: a magnetised star of a synthetic table on two levels coupled to Z4c with PPM, and a magnetised blob with its own Y_e crossing a refinement boundary (WENO-Z, positivity, refluxing): every value, D Y_e, Y_e, T, A_i and Φ̃ included |

Without a card: `cargo test --release -p numerical-relativity-gpu --features emulate -- magnetised strongly`.
The GF18–GF21 and GR24 runs use IllinoisGRMHD's limits and outer boundary (the defaults), so the GPU's versions of
those are checked as well.

## Checks

| Test | What it shows |
|------|---------------|
| `mhd::tests::zero_field_is_the_hydrodynamics_bit_for_bit` | conserved variables, fluxes, speeds, HLLE, sources, recovery with B = 0 equal the hydrodynamic ones bit for bit (curved metric, Γ-law and SLy) |
| `mhd::tests::the_magnetised_recovery_inverts_the_conserved_variables` | 4000 random states (b²/ρ 10⁻⁶ … 10, v up to 0.82): ρ and v recovered to 1.4 × 10⁻¹⁴ |
| `mhd::tests::the_cold_recovery_keeps_d_and_s` | a magnetised surface cell with too little τ: the cold fallback recovers D and S to 10⁻¹⁰ with the cold pressure |
| `mhd::tests::alfven_wave_converges_at_second_order` | Del Zanna et al. 2007's large-amplitude Alfvén wave: L1(v^z) 3.51e-2, 6.77e-3, 1.44e-3, 3.38e-4 at N = 16 … 128 against their MC2 3.63e-2, 7.14e-3, 1.55e-3, 3.69e-4; order 2.2, 2.1 |
| `mhd::tests::brio_wu_shock_tube_against_the_exact_solution` | Balsara's test 1 against Giacomazzo & Rezzolla 2006 (Table 7): at the contact p_tot 0.7060 (0.7062), v^x 0.2554 (0.2555), B^y −0.4279 (−0.4285), ρ 0.7078 (0.7092) and 0.2691 (0.2695); L1 falls at first order |
| `mhd::tests::field_loop_keeps_div_b_at_round_off` | the field loop of Gardiner & Stone 2005 in Beckwith & Stone 2011's relativistic setting: ∇·B̃ 10⁻¹⁸ against B̃ 5 × 10⁻⁴, B^z exactly 0 |
| `fluid_tree::mhd_tests::a_magnetised_blob_crosses_a_refined_box` | a twisted field crossing a refinement boundary: ∇·B̃ ≤ 2.4 × 10⁻¹⁶ |B̃|/h in every cell of both boxes, the interface flux equal on both levels to 1.1 × 10⁻¹⁶, D, S_i, τ conserved to 10⁻¹³ |
| `fluid_tree::mhd_tests::a_zero_field_is_the_hydrodynamics_bit_for_bit` | a TOV star on two levels coupled to Z4c with the field on and A = 0: every value equal to the hydrodynamic tree |
| `fluid_tree::mhd_tests::a_magnetised_tov_star_stays_in_equilibrium` | IllinoisGRMHD's magnetised TOV star (b²/2p ≤ 10⁻³) on two levels to t = 5: ρ_c within 1.2 × 10⁻³, E_mag within 2%, ∇·B̃ ≤ 3 × 10⁻¹⁶ |B̃|/h |
| `runner::…::a_zero_magnetic_field_reproduces_the_refined_run_bit_for_bit` | a refined run file with `mhd = true`, B = 0: its output equals the hydrodynamic run's bit for bit |
| `runner::…::a_magnetised_star_from_a_run_file` | `b_max`, the `magnetic` observer, a checkpoint and resume equal to the run straight through bit for bit |

The field loop loses more magnetic energy than Beckwith & Stone's (they report 6% over two crossings on 256 × 128
cells with HLLD): HLLE does not resolve the Alfvén waves and diffuses with the fast speed, here about nine times the
advection speed.

## Not yet

- Newman & Hamlin 2014's recovery, the paper's second inversion (used where Palenzuela et al.'s fails); here the cold
  fallback takes that place.
- IllinoisGRMHD's time interpolation at refinement boundaries is Carpet's (second order in time); the ghost entries
  here are linear in time between the parent's states, as the fluid's ghost cells.
