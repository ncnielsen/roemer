# Stage 2c: copies along the ingoing null direction, and a better fill of uncovered points (the last round)

20 Dec 2026. Gate 2b gave the fallback by the rule, with E1c (the cubic normal-direction ghost fill) stable everywhere and
order 3.3–3.4 at rest but 2.5–2.9 moving (the error added at peak speed, where points are uncovered fastest). The Author
chose stage 2c as the **last round**: after it the rule is binding and there are no further rounds. Two ideas are tested:
(E5) the solver's simple excision with time derivatives copied along Kerr's ingoing null direction, which removed the
fast growth at the cut-out at spin 0.99M in the solver (`feat/superradiance`, ff510b2, `Excision::upstream`;
coordination, 20 Dec 01:29 and 04:48), adapted to the scalar testbed; (F3') a better fill for freshly uncovered points
than keeping the ghost value. Marks as in the plan: **[checked]** computed or run here, **[read]** from a paper's text or
the software, **[guess]** an expectation. The predictions below were written and committed before the judged runs.

## The decision rule (fixed by the Author; binding after this stage)

A closure that is stable on all three grids at both speeds with order ≥ 3 → the Cartesian route. None → the fallback
(comoving shells). No further rounds.

## What is kept from stage 2b

The crate, the model problem (massless scalar on Kerr–Schild a = 0.7, M = 1; at rest, and oscillating along x with
x_c = sin(0.3t), peak speed 0.3), the exact stationary field, the excised sphere R_ex = 1.3M, set 2's boundary layout,
sponge and shell, RK4 at Courant 0.25, Kreiss–Oliger σ = 0.1, the grids M/12, M/16, M/24, and the measures. Runner:
`examples/stage2c.rs` (stage 2b's runner with the new closures and three extra CSV columns); analysis
`tools/stage2c_orders.py`. The runner reproduces stage 2a's E1c (M/12, moving) digit for digit over the first 4M
**[checked]** (`trials/e1c_v0.3_n12.csv`).

## The closures

### E5: copies of the time derivatives along the ingoing null direction

What the solver does **[read]** (`solver/src/spacetime/gh/grid.rs`, `excision.rs` at ff510b2): an evolved point without
two evolved points on both sides along some axis computes no right-hand side; its time derivatives are copied from the
first point with two evolved points on both sides along every axis on the line q + k s, k = 1..12, where s is the grid
direction (one of the 26 neighbours) nearest to l = ((rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r), minus the spatial
part of Kerr's ingoing principal null vector in Kerr–Schild coordinates ("where what reaches x comes from"); signals
travel one way along s where 2H (l·ŝ)² > 1. Every other evolved point uses centred stencils, dissipation only along axes
with three evolved points on both sides, and the excised shell 4√3 h deep is refilled after every step by cubic
extrapolation along the grid axis most nearly away from the centre from the first four evolved points (`refills`), which
nothing evolved reads and from which an uncovered point starts.

**E5** (`Closure::E5` in `src/sim.rs`) is that, for ψ and P, with no change except the motion: in the grid's coordinates
x = ξ + c(t) an ingoing ray has dx/dt = −l + ċ, so the copy direction is the grid direction nearest to **l − ċ** (ċ at the
mask update; the mask and the copies are frozen during a step). The test `e5_copies` checks that every evolved point
lacking two neighbours on a side has a source with two on both sides along every axis, and counts the copies along which
signals do not travel one way (both speeds of the line, −(β − ċ)·ŝ ± α√γ^ss, pointing from the source to the point)
**[checked]**:

| grid | copies | largest k | not one way, at rest | not one way, ċ = 0.3 x̂ |
|---|---|---|---|---|
| M/12 | 2822 | 2 (4 moving) | 40 (1.4 %) | 561 (20 %) |
| M/16 | 4934 | 3 (4) | 40 (0.8 %) | 889 (18 %) |
| M/24 | 10754 | 3 (5) | 36 (0.3 %) | 1790 (17 %) |

At rest the null direction is one way at almost every copy point (on this sphere, R = 1.3M, 2H is large); with the
hole moving at 0.3 a fifth of the copies are not, on the leading side, where the motion tilts the light cones against s.

**E5h** (`Closure::E5h`, a design variant added after the trials below, judged as well): the copy made in the hole's frame,
where the field is stationary. The time derivative along the hole's worldline, ∂_t|_ξ = ∂_t|_x + ċ·∇, is copied along the
rest-frame direction l: ∂_tu(q) = ∂_tu(src) + ċ·(∇u(src) − ∇u(q)), u = ψ, P, gradients by each point's own stencils. At
rest it is E5. Reason: copying ∂_t at fixed grid points is exact for a stationary field only at rest; moving, ∂_tψ =
−ċ·∇ψ_s varies along the copy line, so E5 makes an O(v h) error at every copy point every step, which E5h does not.

### F3': quartic extrapolation of uncovered points along the null direction (axis-weighted)

The plan offered two forms: the characteristic step (advance the uncovered point one step from its past domain of
dependence) or high-order extrapolation from the evolved side along the null direction. **Chosen: the extrapolation**,
because:

1. Stage 1 showed that one step back the foot of the fastest characteristic lies within Ch = 0.25h of the uncovered
   point, between it and the first evolved point, so a one-step characteristic fill puts weight ≥ 0.75 on the refilled
   (extrapolated) value and behaves like cubic extrapolation (stage 1, finding 4); it is distinct only with ≥ 4 stored
   time levels, and for the 3D wave equation there is no single characteristic to trace (the past domain of dependence
   is a cone, most of which lies in the ghost or refilled region at 0.075 cells of surface motion per step).
2. The order: the energy norm sees a fill error ε as ε/h. Keeping the cubic ghost value (ε = O(h⁴)) puts the moving
   contribution at order 3 in the energy norm, exactly at the limit, which is where E1c fell short (2.5–2.9). A quartic
   fill (ε = O(h⁵)) puts it at 4.

`Uncover::Null5` fills each uncovered point, from the farthest from the centre inwards, by quartic extrapolation (nodes
1..5 along an axis, weights 5, −10, 10, −5, 1) along the upstream null direction v = l − ċ in Szilágyi's axis-weighted
form (as E1 approximates the normal): the average of the extrapolations along each axis in the direction sgn v_a,
weighted by |v_a|³, over the axes whose five nodes are evolved, from values at the same time. The axis-weighted form was
chosen over extrapolation along the rounded grid direction (`Null5Grid`) after the test `null_fill_order` (smooth field,
sphere moved by 0.3h, n = 12, 24, 48, max error at the uncovered points) **[checked]**:

| fill of the uncovered points | n = 12 | n = 24 | n = 48 | orders |
|---|---|---|---|---|
| kept value (E1c's ghost value; E5's refilled value is within 6 %) | 8.1×10⁻⁴ | 9.4×10⁻⁵ | 7.4×10⁻⁶ | 3.1, 3.7 |
| quartic along the rounded grid direction (nodes up to √3 h apart) | 1.3×10⁻³ | 1.3×10⁻⁴ | 7.6×10⁻⁶ | 3.2, 4.2 |
| **F3'**: quartic, axis-weighted along l − ċ | 4.1×10⁻⁴ | 3.0×10⁻⁵ | 1.4×10⁻⁶ | 3.8, 4.4 |

### Judged combinations

E1c + F3' (`e1c-f3`), E5 alone (`e5`), E5 + F3' (`e5-f3`), as asked; and E5h (`e5h`), E5h + F3' (`e5h-f3`). At rest no
point is uncovered (F3' never acts) and E5h is E5, so the at-rest runs are `e1c-f3` (= stage 2b's E1c) and `e5`.
E1c moving (`e1c`) is run again to the longer end times as a reference, not judged.

## Design trials (M/12, stationary field, before these predictions; `trials/`, not judged)

| run | energy-like norm E at 1, 2, 3M | outcome |
|---|---|---|
| E1c, v = 0.3 (reference; stage 2a's numbers to every digit) | 1.5, 2.0, 3.0 ×10⁻⁸ | steady (stage 2a: stable to 200M) |
| E5, v = 0 | 6.9, 7.6, 5.5 ×10⁻¹⁰ | steady, 20–50 times below E1c (the copy is exact for a stationary field at rest) |
| E5, v = 0.03 | 3.3×10⁻⁶, 3.1×10⁻⁵, 1.5×10⁻⁴ | growing |
| E5, v = 0.1 | 5.0×10⁻⁵, 8.5×10⁻⁴, 1.6×10⁻² | growing |
| E5, v = 0.2 | 4.6×10⁻⁴, 0.27, 1.1×10² | blowing up |
| E5, v = 0.3 | 3.6×10⁻³, 44, 1.1×10⁵ | blew up by 4M |
| E5 + F3', v = 0.3 | 1.4×10⁻², 3.3×10², 2.7×10⁶ | blew up by 4M |
| E1c + F3', v = 0.3 | 1.2×10⁻⁶, 15, 1.5×10⁷ | blew up by 3M |
| E1c + quartic along the grid direction, v = 0.3 | 2.2×10⁻⁷, 5.2×10⁻³, 25 | blew up by 3M |
| E5h, v = 0.1 | 1.1, 2.8, 4.8 ×10⁻⁹ | to 3M |
| E5h, v = 0.3 | 3.0, 7.7, 19 ×10⁻⁹ | grows in steps at the times of peak speed (2.9×10⁻⁸ at 4M, 2.5×10⁻⁷ at 5M, 5.6×10⁻⁷ at 10M, 2.0×10⁻⁶ at 11M), blew up at 13–15M |
| E5h + F3', v = 0.3 | 0.9, 2.3, 7.3 ×10⁻⁹ | follows E5h (steps at peak speed: 2.4×10⁻⁷ at 5M), blew up at 14–15M (E = 1.8 at 14M, 6×10³ from 16M) |
| E5, v = 0, to 30M | 6.9, 7.6, 5.5 ×10⁻¹⁰ | steady: 8.0×10⁻¹⁰ at 10M, 8.6×10⁻¹⁰ at 30M |

Readings: E5 as asked is unstable at every speed tried, down to 0.03 (as the solver's own copy excision is for a moving
hole in GH: not finite at 15–49M for v = 0.02–0.1, coordination 20 Dec 01:29); the rate grows with v, and the copies that
are not one way (17–20 % at v = 0.3) are not the whole cause, since at v = 0.03 their number is as at rest. Quartic
fills destabilise E1c, which is stable with its cubic ghost value (stage 1's warning that high-order fills are less safe,
finding 3). The hole-frame copy E5h removes the fast growth but grows in steps at peak speed.

## Runs (`run_all.sh`, on the 32-thread machine)

Every judged case on M/12, M/16, M/24, at rest and moving, the stationary field (`runs_stationary/`, exact reference at
every time) and the shell (`runs/`), **to 200M on every grid** (the run lengths are fixed here, before any judged run);
runs that blow up stop at max |e_ψ| > 10³ or an energy-like norm E > max(1, 1000 E(0)) (E(0) is the shell's own norm in the shell runs; the second added because the trial of E5h + F3'
saturated at E ≈ 10⁵ with max |e_ψ| ≈ 40 and would have held a thread to 200M). Default 24 threads, one per run, longest first, `nice -n 19`, CPU only; binaries
built with `RUSTFLAGS="-C target-cpu=native"`. Per run a CSV of the diagnostics every 1M (stage 2b's columns, then the
copies, the copies not one way at the last mask update, the F3' fills so far) and snapshots at 50, 100, 200M.

## Measures (as stage 2b) and "order ≥ 3"

- **Stable:** finite to the end time with the energy-like error norm and max |e_ψ| outside the horizon at the end no
  larger than twice their values at half the end time.
- **Orders:** the L2 error against ψ_s outside 2.5M (outside the sponge) and √E of the energy-like norm outside the
  horizon, per pair (12–16, 16–24) and the least-squares slope over the three grids; the three-grid self-convergence of
  the shell runs on the shared points at 50, 100, 200M.
- **Order ≥ 3** reads: at every three-grid time from 30M to the end (every 10M, and 200M), the energy-norm order ≥ 3 on the
  finest pair and the LSQ slope, pointwise and as the RMS over [t − 10M, t]; the L2 error outside 2.5M ≥ 3 on the finest
  pair and the LSQ slope as that RMS (it is small and noisy, and M/24 was still settling at 25M in stage 2b); and the
  shell's self-convergence ≥ 3 at 50, 100, 200M. The RMS window is new in 2c: stage 2b's moving finest-pair order swung
  with the motion between 1.8 and 3.4 within 5–30M, and stage 2b quoted its time RMS as well. `tools/stage2c_orders.py`
  applies this and prints the outcome.

## Predictions [guess], written before the judged runs

1. **E1c + F3' blows up on all three grids moving** (as in the trial, within 3M at M/12), faster on finer grids; at rest it
   is E1c (stable, order 3.3–3.4).
2. **E5 and E5 + F3' blow up on all three grids moving**, within 5M, faster on finer grids. At rest E5 is stable on all
   three grids with errors far below E1c's (the copy is exact for the stationary field; what remains is the interior
   truncation error and the one-sided stencils of the mixed derivatives next to the copies); its at-rest order ≥ 3.
3. **E5h and E5h + F3' blow up moving** on all three grids before 50M (on M/12 at 13–15M in the trials; finer grids
   earlier).
4. **E1c moving (reference)** stays stable to 200M on all three grids, with the finest-pair energy order below 3 (as
   in stage 2b).
5. **Gate 2c outcome: the fallback (comoving shells)**, now binding. Chance that any judged closure passes: under one in
   twenty (every judged combination blew up moving in an M/12 trial).

## Results

(The runs are made on the 32-thread machine; results, plots and the gate follow here.)
