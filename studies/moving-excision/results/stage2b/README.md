# Stage 2b: finer grids for the normal fill, and a fill along the true normal (before the fallback)

20 Dec 2026. Gate 2a gave the fallback by the rule, with E1c (the cubic normal-direction ghost fill of Szilágyi et al.)
narrowly short of order 3 on M/6–M/12. The Author chose stage 2b before the fallback (decision of 20 Dec 2026, 00:24,
roadmap log): (a) E1c on finer grids, M/12, M/16 and M/24, at rest and moving at up to 0.3: does its order reach 3
asymptotically?; (b) a fill along the true surface normal with interpolation, as E4, on the same grids and speeds.
Marks as in the plan: **[checked]** computed or run here, **[read]** from a paper's text (arXiv TeX source), **[guess]**
an expectation. The predictions below were written and committed before the runs they judge.

## The decision rule (fixed by the Author; unchanged)

A closure that is stable on all three grids with order ≥ 3 → the Cartesian route goes on. None → the fallback (comoving
shells).

## What is kept from stage 2a

The crate, the model problem (massless scalar on Kerr–Schild a = 0.7, M = 1; at rest, and oscillating along x with
x_c = sin(0.3t), peak speed 0.3), the exact stationary field ψ_s = 1 + 0.3κ²P₂(X)P₂(cos θ), the excised sphere R_ex =
1.3M, ghost depth 3.5h, set 2's boundary layout (evolved box |x|, |y| ≤ 5M, 0 ≤ z ≤ 5M on every grid, boundary layers
outside it, sponge in the outer 1.5M at rate 20 Σ s_a⁶), the shell 0.5 exp(−(R − 3)²)(1 + 0.3(x + y)/R), RK4 at
Courant 0.25, Kreiss–Oliger σ = 0.1, and the measures (below). Runner: `examples/stage2b.rs` (stage 2a's runner with
the grids of stage 2b and closure E4); analysis `tools/stage2b_orders.py`.

Changed: the grids are h = M/12, M/16, M/24, which share the points at multiples of M/4 (the self-convergence uses
those; stage 2a used multiples of M/3). The binaries are built with `RUSTFLAGS="-C target-cpu=native"` for speed; the
arithmetic is unchanged (E1c at M/12, moving, to 1M: the diagnostics identical to every printed digit with and without
the flag **[checked]**).

## (b) What "along the true normal" means in print

The gate-1 review and the plan attribute a fill "along the surface normal" to East & Ripley 2021 (arXiv:2011.03547,
Sec. III C). Their text says otherwise **[read]**: "As the apparent horizon evolves, points that were previously excised
may become unexcised and need to be 'repopulated' by extrapolating their values from neighboring points. When evolving
with unmodified GR equations, this is often done with simple first-order extrapolation, i.e. by taking the average value
of the neighboring unexcised points … However, we find that when evolving with ESGB we must use second-order or higher
extrapolation". No direction is given, and the passage is about uncovered points, not ghost points (their excision
follows Pretorius, gr-qc/0407110: one-sided differences at the excision surface, uncovered points by "fourth order
extrapolation from adjacent exterior points" **[read]**). The same group's later papers give no more detail: East,
Pretorius & Stephens 2012 (arXiv:1112.3094: "we avoid the BH singularity by searching for an apparent horizon and
excising a region within"), East & Ripley 2021 (arXiv:2105.08571: no excision text), Corman, Ripley & East 2022
(arXiv:2210.09235: "we only excise an ellipsoidal region") **[read]**. The plan's line "East & Ripley extrapolate along the
surface normal" (Sec. 1) is therefore not supported by their text.

Public descriptions of a fill along the normal with interpolation exist elsewhere **[read]**:

- Yo, Baumgarte & Shapiro (gr-qc/0209066, Sec. on excision, after their PRD 64, 124011, 2001): for a boundary point of an
  excised sphere, "we take its nearest neighbors along the coordinate axes away from the center of the BH … These three
  points define a plane, and we interpolate to the intersection of this plane with the normal on the surface of the
  excised region" (a copy of the time derivative, first order);
- Shoemaker et al. 2003 (gr-qc/0301111): "one-dimensional extrapolations along normal directions to the excision
  boundary … We select the direction of extrapolation to be as close as possible to the direction of the normal for which
  all data involved on the extrapolation lie on grid-points" (no interpolation; second- and third-order extrapolation);
- Szilágyi et al. 2007 (gr-qc/0612150): the axis-weighted form used as E1 (stage 2a).

**E4** is therefore built as the higher-order form of Yo, Baumgarte & Shapiro's interpolated normal fill
(`Closure::E4 { k: 4, planes: true, cubic: true }` in `src/sim.rs`): for a ghost g with unit normal n = ξ_g/|ξ_g| and
a the axis of the largest |n_a|, the normal line is cut by the grid planes x_a = x_{g,a} + jh sgn(n_a), j = 1..4 (at
distances s_j = jh/|n_a| from g); on each plane ψ and P are interpolated by bicubic Lagrange interpolation on 4 × 4
nodes biased outwards by the signs of the other two components of n; the four values are extrapolated back to g by the
cubic through them (weights 4, −6, 4, −1, as E1c along an axis). Every node lies farther from the centre than g (by at
least h(1/|n_a| − |n_b| − |n_c|) > 0), so the ghosts are filled from the outermost inwards from evolved points and
ghosts already filled. Uncovered points keep their ghost values, as in E1. Checks **[checked]**: the fill reproduces the
exact field at the ghost points at order 3.5–4 (test `ghost_fill_order`, n = 8, 16, 32: E1c 3.69, 3.20; E4 3.99, 3.45);
with E1c's weights fed through E4's stencil machinery the run reproduces E1c's diagnostics digit for digit (M/12, 3M).

### Design trials of E4 (before these predictions)

The first design sampled the normal at equal steps s₀ + jh (s₀ the smallest multiple of h/4 from h/2 for which all
nodes are available, up to 1.75h) with tricubic interpolation (`planes: false`). In short trials (stationary field,
M/12, at rest, to ≤ 10M, `run_trials.sh`, `trials/`) every normal-line fill above first order blew up, while the
axis-weighted E1 fills at the same orders are stable (stage 2a):

| variant (along the normal / interpolation) | energy-like norm at 2M, 4M | outcome to 10M |
|---|---|---|
| E4: planes, cubic / bicubic | 8.6×10¹, 2.2×10¹⁵ | blew up at 4M |
| planes, quadratic / bicubic | 2.3×10⁻¹, 9.5×10⁷ | blew up at 5M |
| planes, linear / bicubic | 5.2×10⁻², 8.3×10¹ | blew up at 8M |
| planes, cubic / bilinear | 1.0×10⁻³, 2.6 | blew up at 9M |
| planes, quadratic / bilinear | 2.5×10⁻⁶, 3.0×10⁻⁶ | to 10M (5.7×10⁻⁶ at 10M, still rising) |
| planes, linear / bilinear | 4.6×10⁻⁴, 7.2×10⁻⁴ | to 10M (9.6×10⁻⁴) |
| equal steps, cubic / tricubic | 8.6×10⁵ at 2M | blew up at 3M |
| equal steps, quadratic / tricubic | 1.7×10² at 2M | blew up at 3M |
| equal steps, linear / tricubic | 0.76, 9.4×10⁵ | blew up at 5M |
| equal steps, constant (copy of the interpolated value) / tricubic | 1.4×10⁻², 1.9×10⁻² | to 10M (1.4×10⁻², first order) |
| for comparison, E1c (stage 2a, M/12, steady to 200M) | 1.4×10⁻⁸, 3.0×10⁻⁸ | 5.5×10⁻⁸ at 200M |

The only variants that survive 10M interpolate bilinearly, whose O(h²) interpolation error caps the order below 3 and
whose error is 10⁴–10⁵ times E1c's at M/12. E4 as judged below is the variant of the order needed for 3 (cubic both
ways), fixed before the runs; it is run on all three grids at both speeds as asked.

## Runs (`run_all.sh`)

Stationary field (shell amplitude 0; exact reference at every time) in `runs_stationary/`, the shell in `runs/`. Three
single-threaded runs at a time, CPU only. Single-thread cost on a quiet machine **[checked]**: M/12 8 s per M at rest, 14 s
per M moving; M/16 and M/24 scale as h⁻⁴ (×3.2 and ×16), so one M/24 moving run to 200M is ~60 h of one thread, and the
laptop is shared (other sessions' jobs slowed the trials 3×). Hence, as allowed by the brief:

- **200M only for the pair M/12–M/16** (stationary): E1c's M/12 runs are stage 2a's (`../stage2a/runs_stationary/`, the
  same set-up; the stationary measures do not use the snapshot points); E1c M/16 and E4 on M/12 and M/16 run to 200M.
- **M/24 to 50M** (stationary), the three-grid orders taken at **t = 25M** (the errors are steady from about 20M in stage
  2a) and at 50M where reached.
- **Shell runs to 50M** on M/12, M/16 (E1c and E4); the M/24 shell runs (the most expensive) only if E1c passes the
  stationary measures — if it fails them the rule already fails and the shell cannot change the outcome. Self-convergence
  at 25M (shell still on the grid) and 50M where reached.

**Changed after the predictions were committed, before any judged run had produced a number** (20 Dec, 01:10): the
first minutes of the runs ran 2.5–3 times slower than on a quiet machine (another session's 4-thread job shares the
laptop): M/16 moving 131 s per M, M/24 above 300 s per M. To finish within the night: **M/24 to 30M** (three-grid orders
at 25M and 30M; stability on M/24 is then shown only to 30M), and E1c M/16 **at rest to 100M** (stage 2a's runs at rest
had E(200)/E(100) = 1.00 on every grid); E1c M/16 moving and E4 on M/12 and M/16 stay at 200M.

## Measures and their reading (as stage 2a)

- **Stable:** finite to the end time with the energy-like error norm and max |e_ψ| outside the horizon at the end no
  larger than twice their values at half the end time.
- **Orders:** the L2 error against ψ_s outside 2.5M (outside the sponge) and √E of the energy-like norm outside the
  horizon, per pair (12–16, 16–24) and the least-squares slope over the three grids; the three-grid self-convergence order
  of the shell runs on the shared points.
- **Order ≥ 3** reads, as in stage 2a: both stationary orders (L2 and energy, LSQ over the three grids and the finest pair)
  ≥ 3 at the three-grid time(s), the M/12–M/16 pair ≥ 3 at 100M (and 200M where run), and (if run) the shell
  self-convergence ≥ 3.

## Predictions [guess], written before the runs

1. **E1c is stable on M/16 and M/24 at both speeds** (to 200M and 50M): stage 2a found it stable on three coarser grids,
   and nothing in it depends on h.
2. **E1c's order does not reach 3 asymptotically on the energy norm.** The dominant error is the static "monopole" offset
   that the closure sustains, whose sign and size depend on how the grid points sit against the sphere; on finer grids its
   grid-to-grid scatter does not average out. Expected: energy-norm orders 2.4–3.0 per pair, LSQ 2.6–2.9 at both speeds;
   the L2 error outside 2.5M scattering between 1.5 and 4 per pair. Chance that E1c meets the rule on all measures: about
   one in four.
3. **E4 is unstable on all three grids at both speeds** (as in the M/12 trial at rest), within 10M, growing faster on
   finer grids (a boundary instability, rate ∝ 1/h).
4. **Gate 2b outcome: the fallback (comoving shells)**, unless prediction 2 is wrong.
5. If E1c does reach 3 at M/16–M/24, the moving runs reach it later than those at rest (stage 2a: moving orders 2.8–2.9
   on the energy norm against 2.3–2.9 at rest, so perhaps the reverse); low confidence.
