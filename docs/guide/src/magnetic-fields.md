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
| Field on refined boxes | A prolonged by any interpolation, restricted as line averages | Etienne et al. 2015, sec. 3.2 |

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
by Brent's method. The equation of state enters only through P(ρ, ε) (`Eos::pressure`): a three-parameter equation
of state P(ρ, ε, Y_e) is added there, with Y_e = DY_e/D read before the solve, as Palenzuela et al. do. A cell
without field takes the hydrodynamic recovery, so a run with B = 0 is the hydrodynamic run bit for bit. The
atmosphere, its threshold, the cap of |S| below τ + D and the fallbacks of the hydrodynamic recovery
([Atmosphere](fluids.md#atmosphere)) are kept; a cell reset to the atmosphere keeps its field. The cold fallback is
IllinoisGRMHD's (Etienne et al. 2015, sec. 3.4: "we set the pressure to P_cold, which guarantees a successful
inversion"): the energy equation is dropped and x = h_cold(ρ̂)Ŵ is solved from D, S and B alone.

## Refined boxes

A child box evolves the edges and vertices of its active region, its boundary included, with its own electric
fields. Its ghost edges and vertices take the parent's values (interpolated in time as the ghost cells) by
prolongation: along a vertex direction the parent's value or the mean of two, along an edge's own direction linear
with the central slope, A(pc) ± ⅛(A(pc + 1) − A(pc − 1)). The two child edges along a parent edge average to it, so
the flux through every parent face is the sum over the child faces tiling it. After the child's two steps the
parent's edges and vertices under its active region take the child's: A_k the mean of the two child edges along the
parent edge, Φ̃ by injection. Because the child's boundary edges were moved by the fine electric fields, this
restriction is the refluxing of the induction equation (the parent's boundary edges get the time integral of the
fine electric fields, as the corrected EMFs of constrained-transport refinement do), and B̃ on both sides of the
interface agrees to round-off (test below). D, S_i and τ are refluxed with Berger & Colella's registers as before,
now with the magnetised fluxes. Boxes that move (`follow`, `chains_from`) keep the magnetic state of the cells they
held and prolong the rest from the new parent.

On level 0 the ghost layers of A and Φ̃ are held at their initial values, as the fluid's are: the field should vanish
there (it does for fields inside stars). IllinoisGRMHD instead extrapolates A linearly at the outer boundary.

## In a run file

```toml
[fluid]
mhd = true
b_max = 1e-4        # the largest |B| = √(B_i B^i) on the grid (code units; 8.35e15 G here); or a_b = ... directly
n_s = 2             # A_phi = A_b varpi^2 max(P - P_cut, 0)^n_s (Wen et al. 2026: 2; IllinoisGRMHD's TOV test: 1)
p_cut = 0.4         # P_cut as a fraction of each star's central pressure (Wen et al. 2026: 0.4; IGM's test 0.04)
# xi = 6.0          # the gauge damping (1/length); default 1.5/Δt of the coarsest level (Etienne et al. 2015)

[[observe]]
kind = "magnetic"   # t, E_mag, divB_max, divB_L2, B_max
every = 1.0
```

The field is laid out about each star's centre (TOV stars: their positions; LORENE data: the
`[[initial_data.star_centre]]` entries, which are then required), the potential of the nearest star, P the pressure
at the edge (the mean of its four cells) and P_cut a fraction of the pressure at the star's centre. Without `a_b` or
`b_max` the field is zero. `mhd = true` needs stars (`tov`, `stars`, `lorene`) and the HLLE Riemann solver (HLLC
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

Without a card: `cargo test --release -p numerical-relativity-gpu --features emulate -- magnetised strongly`.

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

- A tabulated equation of state (being added separately; the recovery takes it through `Eos::pressure`).
- The field in the 3D output (`fields` observer).
