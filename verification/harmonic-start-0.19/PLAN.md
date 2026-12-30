# A start that satisfies the gauge constraint: plan

Written 30 December 2026, 23:31, before any code of it. Sources: the equations of `docs/guide/src/generalized-harmonic.md` and Roemer's own source; no other code was read.

## 1. Why

The generalized harmonic system evolves g_ab and Q_ab = ∂_t g_ab with a gauge source H_a. Its constraint is C_a = H_a + Γ_a, Γ_a = g^bc Γ_abc. The initial data bring the Q_ab of their own coordinates, for which H_a = −Γ_a.
With `[gauge] source = "harmonic"` H_a is set to zero and Q_ab stays, so C_a = Γ_a ≠ 0 at the start; with the damped-wave gauge (`mu_l`, `mu_s`) H_a gets a part F_a and C_a = F_a. H_a may be chosen freely, but then ∂_t of the lapse
and shift, that is Q_ta, are no longer free: C_a = 0 fixes them.

## 2. The formula

With Γ_abc = ½(∂_b g_ac + ∂_c g_ab − ∂_a g_bc):

    Γ_a = g^bc ∂_b g_ac − ½ g^bc ∂_a g_bc.

Split the sums into time and space (∂_t g_ab = Q_ab, N the lapse, g^tt = −1/N²).

**a = i.** The second sum has only ∂_i, no Q. The first has b = t: g^tt Q_ti + g^tj Q_ij. So

    C_i = g^tt Q_ti + [ H_i + g^tj Q_ij + g^jc ∂_j g_ic − ½ g^bc ∂_i g_bc ].

**a = t.** First sum, b = t: g^tt Q_tt + g^tj Q_tj. Second sum: −½(g^tt Q_tt + 2 g^tj Q_tj + g^ij Q_ij). The Q_tj cancel:

    C_t = ½ g^tt Q_tt + [ H_t + g^jc ∂_j g_tc − ½ g^ij Q_ij ].

The brackets hold only g_ab, its spatial derivatives, Q_ij and H_a. H_a = stored H_a + F_a(g) has no derivative in it. So the four equations are linear, each in one unknown, and C_a = 0 gives

    Q_ti = N² [ … ]_i,     Q_tt = 2 N² [ … ]_t,

or, from the C_a of any Q_ta one starts from: Q_ti → Q_ti + N² C_i and Q_tt → Q_tt + 2 N² C_t. There is a solution wherever the lapse is not 0.

**What stays.** g_ab and Q_ij are not touched. K_ij = −(Q_ij − D_i β_j − D_j β_i)/(2N) has no Q_ta, so K_ij and the Hamiltonian and momentum constraints stay. ∂_t C_a = 0 at the start then follows from those two (Lindblom et al. 2006, Sec. 2) as
far as they hold. Only the coordinates of later times change: the spacetime is the same.

## 3. The derivatives

∂_i g_ab is taken as the data take it: sixth-order differences of the metric's formula (`data::metric_derivatives`, step 10⁻²), not the grid's differences. The other choice, the grid's own differences, would make the grid's C_a zero to rounding, but
the Q_ta would then have errors of order h⁴ that jump where the stencil changes (the edge, the excised sphere, two levels at one place). With the formula's derivatives Q_ta is smooth, every level has the same value at the same place, and the points of the
edge and of refined boxes' bands need nothing of their own. So C_a is zero to rounding with the formula's derivatives, and falls at fourth order with the grid's.

This error is known beforehand. Let ∂ʰ be the grid's differences. C_a is linear in the derivatives, so Cʰ_a = C_a + (terms of g^bc times (∂ʰ − ∂) g_bc). The second part has no Q and no H: it is, point by point, the same as that of the same hole
with `source = "initial"`.

## 4. The key

`[gauge] fit_start = true`; off by default. It works with every source. Where it would change nothing (`source = "initial"` without `mu_l` and `mu_s`) it is refused by name. The start is made on the processor and handed to the card, so no kernel changes.
It is part of the start: a branch from a checkpoint must keep it, and a checkpoint of an older version that does not name it counts as false.

## 5. Criteria

Set before the code; none is loosened after a miss. Holes of mass 1, excised inside r = 1.5M, at rest and at speed 0.1; "fitted" is `source = "harmonic"`, `fit_start = true`.

| # | What | Criterion |
|---|---|---|
| 1 | C_a at t = 0 with the formula's derivatives, at every point with r ≥ 1.5M of a grid of 25³ points (h = 0.4M); spins 0 and 0.5M; harmonic source, and harmonic source with μ_L = μ_S = 0.3 | every component ≤ 10⁻¹² |
| 2 | C_a at t = 0 with the grid's differences, RMS over r > 2M, at least 1.2M from the faces of a cube of half width 4.8M, h = 0.4M, 0.2M, 0.1M | order ≥ 3.5 between 0.2M and 0.1M |
| 3 | The same C_a, point by point, against that of `source = "initial"` (section 3), all evolved points | every difference ≤ 10⁻¹¹ |
| 4 | g_ab, Q_ij, H_a and K_ij with and without the option, every point and level | the same bits |
| 5 | Hamiltonian and momentum constraints at t = 0 with and without | the same bits |
| 6 | A start whose source already fits (`"initial"`, through the library): Q_ta | changes by ≤ 10⁻¹¹ |
| 7 | A run with the option on two levels, hole at rest and at speed 0.1: processor against emulated card, straight and changing the device half-way | the same bits |
| 8 | Runs without the option (at rest; moving; harmonic source; damped wave; gauge wave), the program before this change against the one after | output series and checkpoint states the same bits |
| 9 | A checkpoint of the program before, resumed by the one after | goes on, and ends with the bits of the uninterrupted run |

A short run of the moving hole (a few M, coarse) only shows that it starts. It has no criterion: simple excision of moving holes has known faults, and nothing is tuned here.
