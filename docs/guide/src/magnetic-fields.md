# Magnetic fields: ideal GRMHD

The cell-centred fluid of [refined runs](fluids.md#stars-on-refined-grids) can carry a magnetic field:
ideal general-relativistic magnetohydrodynamics (GRMHD), with the field kept divergence-free to round-off on every
box of the refinement tree. It is turned on in the run file with the table `[fluid.magnetic]`.

**Read this first:** in the one full comparison with a published magnetised merger (Wen et al. 2026), the growth and
the size of the magnetic energy did **not** agree with the paper. Do not rely on the magnetic energy of a merger (see the
[known limitations](validation.md#known-limitations-of-release-010)). And keep the matter and its field [far from the outer boundary](#keep-the-outer-boundary-far-away), which
makes a spurious magnetic field.

## Why these methods

The frontier reproduction repeats the magnetised binary neutron star of Wen, Kalinani, Chabanov, Campanelli,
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
| Outer boundary of A, Φ̃ | linear extrapolation on level 1 | Etienne et al. 2015, sec. 3.5, eqs. 39–40 |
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
two neighbouring faces on each side. The metric at an edge is the mean of its two points, also with `[fluid] coupling = "fourth_order"`,
which changes the metric of the cells and the faces ([Neutron stars and matter](fluids.md)).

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
without field takes the hydrodynamic recovery, so a run with B = 0 is computationally equivalent (identical to the last bit) to the hydrodynamic run. The
atmosphere, its threshold, the cap of |S| below τ + D and the fallbacks of the hydrodynamic recovery
([Atmosphere](fluids.md#atmosphere)) are kept; a cell reset to the atmosphere keeps its field. The cold fallback is
IllinoisGRMHD's (Etienne et al. 2015, sec. 3.4: "we set the pressure to P_cold, which guarantees a successful
inversion"): the energy equation is dropped and x = h_cold(ρ̂)Ŵ is solved from D, S and B alone.

After a magnetised cell's recovery IllinoisGRMHD's limits apply (Etienne et al. 2015, sec. 3.4), each a key of
`[fluid.magnetic]` that is on by default: a Lorentz factor above `w_max` = 10 is brought down to it with the direction of v
kept ("the speed is reduced to IllinoisGRMHD's default Lorentz factor limit, which is set to W = 10"), and the
pressure is held at or above 0.9 P_cold(ρ), and at or below 100 P_cold(ρ) where ρ < 100 ρ_atm or the lapse is below
the collapse threshold ("a pressure floor of 0.9 P_cold is imposed … at densities ρ0 < 100 ρatm or deep inside black
hole horizons, a ceiling on P of 100 P_cold is enforced"; `p_limits`). P_cold is the cold curve: the piecewise
polytrope's, for the Γ-law the initial data's polytrope K ρ^Γ (`tov`, `stars`; LORENE's data carry no K, so there
the pressure limits are off); a tabulated EOS has none here. A cell whose primitives the limits changed gets its
conserved variables recomputed from them at the end of the step (IllinoisGRMHD does so after every substep). Cells
with B = 0 take the hydrodynamic recovery and its own floors, so a run with B = 0 stays computationally equivalent
to the hydrodynamic one.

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
interface agrees to round-off (a test checks it). D, S_i and τ are refluxed with Berger & Colella's registers as without the field,
with the magnetised fluxes. Boxes that move (`[grid.follow]`, `[grid.chains]`) keep the magnetic state of the cells they
held and prolong the rest from the new parent.

On level 1 the ghost layers of A_i and Φ̃ are extrapolated linearly from the active region after every stage, as
IllinoisGRMHD does (Etienne et al. 2015, sec. 3.5, eqs. 39–40: E_{i+1} = 2E_i − E_{i−1}, the innermost ghost layer
first, in +x, +y, +z, then −x, −y, −z, then the next layer outward). `outer_boundary = "gradient"` does the same, but keeps
the component of A along the normal constant. `outer_boundary = "fixed"` holds them at their initial
values instead. The fluid's ghost cells on level 1 are held at the atmosphere with all three. The default and `"fixed"` have [a fault](#keep-the-outer-boundary-far-away), which `"gradient"` does not have.

## In a run file

```toml
[fluid.magnetic]
b_max = 1e-4        # the largest |B| = √(B_i B^i) on the grid (code units; 8.35e15 G here); or a_b = ... directly
n_s = 2             # A_phi = A_b varpi^2 max(P - P_cut, 0)^n_s (Wen et al. 2026: 2; IllinoisGRMHD's TOV test: 1)
p_cut = 0.4         # P_cut as a fraction of each star's central pressure (Wen et al. 2026: 0.4; IGM's test 0.04)
# xi = 6.0          # the gauge damping (1/length); default 1.5/Δt of the coarsest level (Etienne et al. 2015)
# e_mag = 1.399e-5  # instead of b_max: the initial magnetic energy, code units of M_sun c² = 1.787e54 erg
# w_max = 10.0      # IllinoisGRMHD's limits (the defaults): Lorentz factor cap (0: none), pressure limits,
# p_limits = true   #   and the ghosts of level 1 of A, Φ̃ extrapolated linearly ("fixed": held)
# outer_boundary = "extrapolate"  # or "gradient", when the gauge's waves reach the outer boundary (below)

[[observe]]
kind = "magnetic"   # t, E_mag, divB_max, divB_L2, B_max
every = 1.0
```

The field is laid out about each star's centre (TOV stars: their positions; LORENE and FUKA data: the
`[[initial_data.star_centre]]` entries, which are then required), the potential of the nearest star, P the pressure
at the edge (the mean of its four cells) and P_cut a fraction of the pressure at the star's centre. Without `a_b`,
`b_max` or `e_mag` the field is zero.

`e_mag` sets the amplitude from the initial magnetic energy E_mag = ½∫ W b² √γ d³x over the composite grid (the
`magnetic` observer's): B is linear in A_b, so E_mag ∝ A_b², and one build with A_b = 1 fixes it. The energy is in
code units, M☉c² = 1.787 × 10⁵⁴ erg (`mhd::ENERGY_UNIT_ERG`); Wen et al. 2026's 2.5 × 10⁴⁹ erg is
`e_mag = 1.399e-5`. On a coarse grid the energy is that of the grid's field, which converges to the continuum one
as the star is resolved.

The `fields` observer writes the field as `B` (B^i), `b2` (b², twice the magnetic pressure) and `divB` (the cells'
∇·B̃), averaged to the points as the fluid's fields ([Output reference](outputs.md#3d-output-and-visualisations-the-fields-observer));
asking for them without `[fluid.magnetic]` is refused. `[fluid.magnetic]` needs stars (`tov`, `stars`, `lorene`, `fuka`) and the HLLE Riemann solver (HLLC
remains for hydrodynamics); it runs on the processor and, with `[device] kind = "gpu"`, on the card. A one-level `tov` run with `[fluid.magnetic]` runs on
the cell-centred fluid (one box) instead of the vertex-centred one, so its hydrodynamics differs from the one-level
run without the field at truncation level.

The `magnetic` observer writes the magnetic energy E_mag = ½∫ W b² √γ d³x (Wen et al. 2026, eq. 3: ½∫ u^t b² √−g
d³x), the largest and the L2 norm of the discrete ∇·B̃ and the largest |B|, over the composite grid (every box's
active cells not covered by a finer box).

## Keep the outer boundary far away

**The outer boundary makes a magnetic field that should not exist.** Waves of the vector potential's gauge travel outward at the speed of light and carry no magnetic field. When they reach the boundary of level 1, they
leave a spurious field there, with `outer_boundary = "extrapolate"`, the default, and with `"fixed"`. This is a fault of the boundary conditions, not physics: the waves are a gradient, A_i = ∂_i φ, and both continue a gradient as something else.
**`outer_boundary = "gradient"` continues it as a gradient, so no field is made.**

- **Who is affected:** every magnetised run that goes on long enough for light to travel from the star to the outer boundary, above all with matter near it.
- **What happens (shown):** in runs of a star on one level, with the boundary 1.06 to 1.09 stellar radii from the centre, the spurious field with `"extrapolate"`, the default, grew until the run stopped (t = 306). With `"fixed"` it reached
  4 × 10⁻³ of the magnetic energy and did not keep growing. With `"gradient"` the same run went on to its end (t = 560) without growth, with 5 × 10⁻⁸ of the magnetic energy outside the star
  (finest spacing 0.5; `verification/frontier-bns/results/magnetised_star`). In a small test, a gas at rest without a field, `"gradient"` leaves only rounding errors.
- **Without a message:** a star of 1.755 solar masses on one level, with the default and the boundary 1.17 stellar radii from the centre (spacing 0.25), ran to t = 560 as if all were well. The field outside the star, nearly all of it in the outermost three cells of the grid, then held
  1.5 % of the magnetic energy; it passed 10⁻⁶ at t = 444 and 10⁻⁴ at t = 528. This boundary is the cause: the same star, on one level at the same spacing on an RTX 4090, had at most 1.4 × 10⁻¹⁶ of its magnetic energy outside with `"gradient"`, and 0.59 at t = 560 with the default.
- **What to look for:** a field in the outermost cells of level 1, where there should be none, that grows from one output to the next. `kind = "fields"` with `fields = ["b2", "rho"]`, `levels = [1]` (the coarsest) and a `plane` through the star shows it.
  Compare the largest `b2` within three cells of the edge with that inside the star. The series `magnetic` gives only the total energy and the largest field, which hide it while it is small.
- **What to do:** keep the matter and its field well inside the box. A boundary farther from the star than light travels during the run is safe. If the boundary must be near, use `outer_boundary = "gradient"`.
- **Why `"gradient"` is not the default:** for one star near the edge it is the right choice, but it failed its test in a neutron-star binary with the edge at 128 solar masses, to t = 1600. Four criteria, set before the runs, asked that the two edges give the same values inside,
  and all four were missed: the magnetic energy differs by 2.2 × 10⁻³ (10⁻⁴ allowed), the largest field by 4.6 × 10⁻³ (10⁻³), the rest mass by 9.3 × 10⁻⁶ (10⁻⁶) and the largest density by 1.8 × 10⁻⁴ (10⁻⁴).
  A tiny change of the start also grows in this binary, but the largest field differs by 5.5 times what that makes. Which of the two edges is right is not known ([the results](https://github.com/ncnielsen/roemer/tree/verify/gradient-edge-0.16/verification/frontier-bns/results/magnetised_star/gradient)).
- **With a distant boundary:** in the magnetised neutron-star binary of this repository (boundary at 1024 solar masses, to t = 9800) the field near the outer boundary held at most about 10⁻⁷ of the magnetic energy, estimated from two planes.
- **Open:** a longer run, or one with more matter at the boundary, has not been examined.

## Does a star at rest keep its field?

Only if the field is in balance with the star. The field of `b_max` or `e_mag` is laid on a star computed without it, so its force moves the matter, and the field loses energy in the equations themselves, not only
through the scheme. For the star of 5 × 10¹⁶ G, by 2.5 ms:

| loss of magnetic energy | at 369 m | at 221 m |
|---|---|---|
| whole | 24.2 % | 21.5 % |
| the scheme's own, measured with a field 100 times weaker | 11.3 % | 1.7 % |
| the rest, which grows with the field's strength | 12.9 % | 19.8 % |

- **Shown:** the scheme's own loss shrinks on a finer grid, at order 3.7. The rest does not. Up to 1 ms, at 369 m, it was measured directly as work of the field on the matter.
- **Likely:** all of the rest at 2.5 ms is such work.
- **Open:** that measurement at 2.5 ms. And this clears the scheme for a star at rest, not for moving stars or a merger.

To measure the scheme's loss in your own set-up, repeat the run with `e_mag` 10⁴ times smaller (a field 100 times weaker).

## On the GPU

With `[device] kind = "gpu"` the field runs on the card (`gpu/src/mhd.cu`, compiled after the fluid's kernels), every
operation as on the processor (no fused multiply-add), so the output is computationally equivalent to a processor run's: the
curl and the cell fields, the recovery with Brent's method, the faces with the field, the electric fields at the
edges, the gauge, the prolongation and restriction of A and Φ̃ between levels. Boxes that move are rebuilt on the
processor between a download and an upload, as for the hydrodynamics. The card also holds the magnetic
state, its values at the start of a step, what a box keeps of its parent's and the points' metric; `roemer check` counts them
([examples](gpu.md#how-much-memory-a-run-needs)).

| Test | What it covers |
|---|---|
| GF18 | a twisted field on a blob crossing a refinement boundary (flat space, MC): every value after each of six coarse steps |
| GF19 | a magnetised TOV star on two levels coupled to Z4c with PPM (the paper's reconstruction) |
| GF20 | a SLy star with magnetic pressure up to the gas pressure, WENO-Z with the positivity limiter on two levels, MP5 on one |
| GR24 | a magnetised run file on two levels, its box following the star, the `magnetic` observer: GPU and GPU stopped and resumed equal the processor |
| GF21 | the field with a tabulated EOS: a magnetised star of a synthetic table on two levels coupled to Z4c with PPM, and a magnetised blob with its own Y_e crossing a refinement boundary (WENO-Z, positivity, refluxing): every value, D Y_e, Y_e, T, A_i and Φ̃ included |

Without a card: `cargo test --release -p roemer-gpu --features emulate -- magnetised strongly`.
The GF18–GF21 and GR24 runs use IllinoisGRMHD's limits and outer boundary (the defaults), so the GPU's versions of
those are checked as well.

Several cards share a magnetised star as they share any other (`[device] gpus`; see [Fluids](fluids.md#refined-stars-on-the-gpu), "Several cards"), also on
one level. The cards exchange A and Φ̃ in every stage; each computes B from them, so ∇·B stays zero to round-off across the cuts.

## Checks

The module passes its tests against exact solutions and published tests (Del Zanna et al. 2007's Alfvén wave, the
Brio–Wu shock tube against Giacomazzo & Rezzolla 2006, the field loop, a magnetised TOV star; `mhd::tests` and
`fluid_tree::mhd_tests`), but fails its comparison with the magnetised merger of Wen et al. 2026. Results:
[Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html).

What to know for your own run:

- **With B = 0** a run with `[fluid.magnetic]` is computationally equivalent to the hydrodynamic run.
- **The reconstruction matters for the field's energy.** HLLE diffuses the field with the fast speed, so a field
  that is advected loses energy at a rate set by the reconstruction and the resolution: with MC several times more
  than with PPM on the same grid. PPM, the reconstruction of IllinoisGRMHD, is the one to use. The ignored test
  `mhd::tests::field_loop_energy_study` (`NR_FIELD_LOOP="nx reconstruction crossings"`) measures the loss for a grid
  and reconstruction of your choice.
- **A table star is not the Γ-law star to round-off.** With the ideal gas as a table, a table's face states carry
  their own temperature and the table's c_s² comes from its own grid, so the evolution differs from the Γ-law's at the
  level of the truncation error; the velocity difference is set by the table's resolution.

## Not yet

- Newman & Hamlin 2014's recovery, the paper's second inversion (used where Palenzuela et al.'s fails); here the cold
  fallback takes that place.
- IllinoisGRMHD's time interpolation at refinement boundaries is Carpet's (second order in time); the ghost entries
  here are linear in time between the parent's states, as the fluid's ghost cells.
