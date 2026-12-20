# Magnetic fields: ideal GRMHD

Since 0.10 the cell-centred fluid of [refined runs](fluids.md#stars-on-refined-grids) can carry a magnetic field:
ideal general-relativistic magnetohydrodynamics (GRMHD), with the field kept divergence-free to round-off on every
box of the refinement tree. It is turned on in the run file with `[fluid] mhd = true`.

**Read this first:** in the one full comparison with a published magnetised merger, the growth and the size of the
magnetic energy did **not** agree with the paper. See [Known limitations of release
0.10](validation.md#known-limitations-of-release-010).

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

The reconstruction is the fluid's own (`[fluid] reconstruction`; PPM as in the paper, MC by default),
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
over the child faces tiling it. Where the four
parent vertices would leave the parent box the linear weights are kept. ∇·B̃ = 0 on the child to round-off does not
depend on these weights (B̃ is the curl of A), and the interface flux is set by the restriction. After the child's two steps the
parent's edges and vertices under its active region take the child's: A_k the mean of the two child edges along the
parent edge, Φ̃ by injection. Because the child's boundary edges were moved by the fine electric fields, this
restriction is the refluxing of the induction equation (the parent's boundary edges get the time integral of the
fine electric fields, as the corrected EMFs of constrained-transport refinement do), and B̃ on both sides of the
interface agrees to round-off (test below). D, S_i and τ are refluxed with Berger & Colella's registers as before,
now with the magnetised fluxes. Boxes that move (`follow`, `[grid.chains]`) keep the magnetic state of the cells they
held and prolong the rest from the new parent.

On level 0 the ghost layers of A_i and Φ̃ are extrapolated linearly from the active region after every stage, as
IllinoisGRMHD does (Etienne et al. 2015, sec. 3.5, eqs. 39–40: E_{i+1} = 2E_i − E_{i−1}, the innermost ghost layer
first, in +x, +y, +z, then −x, −y, −z, then the next layer outward). `a_outer = "fixed"` holds them at their initial
values instead (the fluid's ghost cells on level 0 are held at the atmosphere either way).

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
remains for hydrodynamics); it runs on the processor and, with `[device] kind = "gpu"`, on the card. A one-level `tov` run with `mhd = true` runs on
the cell-centred fluid (one box) instead of the vertex-centred one, so its hydrodynamics differs from the one-level
run without the field at truncation level.

The `magnetic` observer writes the magnetic energy E_mag = ½∫ W b² √γ d³x (Wen et al. 2026, eq. 3: ½∫ u^t b² √−g
d³x), the largest and the L2 norm of the discrete ∇·B̃ and the largest |B|, over the composite grid (every box's
active cells not covered by a finer box).

## On the GPU

With `[device] kind = "gpu"` the field runs on the card (`gpu/src/mhd.cu`, compiled after the fluid's kernels), every
operation as on the processor (no fused multiply-add), so the output equals a processor run's bit for bit: the
curl and the cell fields, the recovery with Brent's method, the faces with the field, the electric fields at the
edges, the gauge, the prolongation and restriction of A and Φ̃ between levels. Boxes that move are rebuilt on the
processor between a download and an upload, as for the hydrodynamics. The card holds per point of the boxes about
31 more doubles (the magnetic state, its Runge–Kutta states, the states before and after a step, the points'
metric) and 35 shared by all boxes; `roemer check` adds them to its estimate.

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
| `mhd::tests::field_loop_keeps_div_b_at_round_off` | the field loop of Gardiner & Stone 2005 in Beckwith & Stone 2011's relativistic setting: ∇·B̃ 10⁻¹⁸ against B̃ 5 × 10⁻⁴, B^z exactly 0 (the energy against resolution: below) |
| `fluid_tree::mhd_tests::a_magnetised_blob_crosses_a_refined_box` | a twisted field crossing a refinement boundary: ∇·B̃ ≤ 2.4 × 10⁻¹⁶ |B̃|/h in every cell of both boxes, the interface flux equal on both levels to 1.1 × 10⁻¹⁶, D, S_i, τ conserved to 10⁻¹³ |
| `fluid_tree::mhd_tests::a_zero_field_is_the_hydrodynamics_bit_for_bit` | a TOV star on two levels coupled to Z4c with the field on and A = 0: every value equal to the hydrodynamic tree |
| `fluid_tree::mhd_tests::a_magnetised_tov_star_stays_in_equilibrium` | IllinoisGRMHD's magnetised TOV star (b²/2p ≤ 10⁻³) on two levels to t = 5: ρ_c within 1.2 × 10⁻³, E_mag within 2%, ∇·B̃ ≤ 3 × 10⁻¹⁶ |B̃|/h |
| `runner::…::a_zero_magnetic_field_reproduces_the_refined_run_bit_for_bit` | a refined run file with `mhd = true`, B = 0: its output equals the hydrodynamic run's bit for bit |
| `runner::…::a_magnetised_star_from_a_run_file` | `b_max`, the `magnetic` observer, a checkpoint and resume equal to the run straight through bit for bit |
| `mhd::tests::the_magnetised_physics_with_an_ideal_gas_table_is_the_gamma_laws` | 3000 magnetised states with the ideal gas as a table against the Γ-law: conserved variables 3 × 10⁻¹⁵, fluxes 2 × 10⁻¹⁵, sources 2 × 10⁻¹⁵, recovered primitives 1.0 × 10⁻¹⁴, T 3 × 10⁻¹³; the speeds 7 × 10⁻³ (the table's χ, κ interpolation) |
| `fluid_tree::mhd_tests::a_magnetised_star_from_an_ideal_gas_table_is_the_gamma_law_star` | a magnetised star evolved with the table and with the Γ-law: equal to 4 × 10⁻¹⁵ at the start; after t = 2 in the bulk ρ 2.2 × 10⁻⁴ → 9.6 × 10⁻⁵, p 1.6 × 10⁻³ → 2.6 × 10⁻⁴, E_mag 1.8 × 10⁻⁴ → 3.0 × 10⁻⁵ apart for h halved (truncation error, see below), Y_e 0.1 to 5 × 10⁻¹⁶ |
| `fluid_tree::mhd_tests::d_ye_with_the_field_is_conserved_on_refined_levels` | a magnetised blob with its own Y_e across a refinement boundary (MC; WENO-Z with positivity): ∫ D Y_e kept to 3 × 10⁻¹⁴, a uniform Y_e uniform to 5 × 10⁻¹⁶, ∇·B̃ ≤ 3 × 10⁻¹⁶ |B̃|/h |
| `mhd::tests::igm_limits_cap_w_and_bound_the_pressure` | W = 20 brought to 10 (to 10⁻¹³) with the direction kept, 0.9 P_cold floor, 100 P_cold ceiling only at low density |
| `fluid_tree::mhd_tests::the_magnetic_prolongation_is_third_order_and_the_extrapolation_linear` | the prolongation exact (10⁻¹⁶) for A cubic along vertex directions and quadratic along its own axis; the level-0 extrapolation exact for a linear A |
| `runner::…::a_magnetic_energy_from_a_run_file_and_the_field_in_3d_output` | `e_mag` = 2.5 × 10⁴⁹ erg: E_mag at t = 0 equal to it to 10⁻¹²; `B`, `b2`, `divB` written by the `fields` observer, ∇·B̃ at round-off; refused without the field |

**Why the table star is not the Γ-law star to round-off.** Pointwise the magnetised physics of the ideal-gas table
equals the Γ-law's to round-off (above), except the characteristic speeds, whose c_s² the table takes from χ and κ
interpolated on its own grid (a few 10⁻³ here). The evolution differs more, at the level of the truncation error: a
table's face states carry their own temperature, reconstructed as the density is (as the hydrodynamic table runs
do since the tabulated EOS was added), so ε at a face is ε(ρ_f, T_f, Y_e,f), while the Γ-law's is
p_f/((Γ − 1)ρ_f) from the reconstructed pressure; and the speeds change the HLLE dissipation. The density, pressure
and E_mag differences fall with the grid spacing; the velocity difference (2 × 10⁻⁴) stays, set by the table's
resolution.

**The field loop against resolution** (`mhd::tests::field_loop_energy_study`, ignored, run by hand with
`NR_FIELD_LOOP="nx reconstruction crossings"`): Beckwith & Stone 2011's setting (sec. 4.2: ρ = 1, p = 3, Γ = 5/3,
v = (0.2, 0.1, 0)/√6, A₀ = 10⁻³, R = 0.3, the periodic [−1, 1] × [−0.5, 0.5]; Courant number 0.4 here), the
magnetic energy E = ½∫B² d²x after one crossing (t = 2/v^x = 24.5) relative to the initial one, and √(E/E₀), the rms
field relative to the initial:

| Grid | MC | PPM | WENO-Z |
|------|----|-----|--------|
| 64 × 32 | 0.291 (√: 0.540) | 0.800 (0.895) | 0.825 (0.908) |
| 128 × 64 | 0.699 (0.836) | 0.916 (0.957) | 0.885 (0.941) |
| 256 × 128 | 0.857 (0.926) | — | — |

∇·B̃ stays below 1.1 × 10⁻¹⁶ |B̃|/h in all of them. Beckwith & Stone report, on 256 × 128 with their second-order
(piecewise linear) CT scheme and the Gardiner & Stone upwind electric fields, that "|b| decreases from 7.45 × 10⁻³
to 7.01 × 10⁻³" (6%) after two crossings with HLLD, and 15% with HLLC (their sec. 4.2, text; no HLLE number). The
loss here converges: with MC it falls from 71% to 30% to 14% as h halves (a factor 2.4, then 2.1: first order, as
expected for a field that jumps at the loop's edge r = R), with PPM from 20% to 8.4% (a factor 2.4). At 256 × 128
MC keeps 86% of the energy (rms field −7.4%) after one crossing, PPM keeps 92% already at 128 × 64 (rms −4.3%), so
the published level (6% in |b| over two crossings with HLLD) is approached at those resolutions; the remaining
difference is the solver's: HLLE (IllinoisGRMHD's, Etienne et al. 2015, eq. 25) diffuses the field with the fast
speed (here c_f ≈ 0.77, nine times the advection speed 0.09), HLLD and HLLC with the Alfvén and contact speeds.
The electric field at the edges is IllinoisGRMHD's eq. 33 (the HLL formula of Del Zanna et al. 2003), which for HLLE
fluxes carries the same diffusion as the Gardiner & Stone upwinding; no defect was found in it (the 29% of the
coarse MC run is MC at 64 × 32: a quarter crossing already loses 41% there, 17% at 128 × 64, 9% at 256 × 128). The
paper's reconstruction, PPM, is the one to use.

## Not yet

- Newman & Hamlin 2014's recovery, the paper's second inversion (used where Palenzuela et al.'s fails); here the cold
  fallback takes that place.
- IllinoisGRMHD's time interpolation at refinement boundaries is Carpet's (second order in time); the ghost entries
  here are linear in time between the parent's states, as the fluid's ghost cells.
