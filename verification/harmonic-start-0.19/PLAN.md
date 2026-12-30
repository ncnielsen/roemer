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

---

# Part two: a black hole in harmonic coordinates

Written 31 December 2026, 00:18, before any code of it. The formulas are derived below; the published form they were checked against is Cook, Living Rev. Relativ. 3, 5 (2000), gr-qc/0007085, Sec. 3.3.2, Eqs. (95)–(103), which gives those of Cook & Scheel 1997
(PRD 56, 4775). The review was read; of the 1997 paper only the abstract.

## 6. Why

A Kerr–Schild hole does not stay as it is in the harmonic gauge: its horizon changes its coordinate size, at rest too. In harmonic coordinates a hole at rest is static, a moving one is its Lorentz boost, and the exact solution is known at all times.

## 7. The solution

Schwarzschild with the areal radius R and the static time T: ds² = −f dT² + dR²/f + R² dΩ², f = 1 − 2M/R. Harmonic means □x^a = g^bc ∇_b ∇_c x^a = 0 for the four coordinates as functions, which is the same as Γ^a = g^bc Γ^a_bc = 0.

**Space.** x^i = ρ(R) n^i is harmonic if (R² f ρ′)′ = 2ρ. Solved by ρ = R − M. So **r = R − M**, x^i = r n^i.

**Time.** t = T + F(R) is harmonic if (R² f F′)′ = 0, F′ = c/(R² f). The ingoing null coordinate T + R + 2M ln|R/2M − 1| is regular at the future horizon; F has the same logarithm there for c = 4M² and no other c:
**t = T + 2M ln|1 − 2M/R|**. This is Eq. (95) of the review for spin and charge 0.

**The metric.** With s = 2M/R, R = r + M, n^i = x^i/r:

    g_tt = −(1 − s)
    g_ti = s² n_i
    g_ij = (R/r)² (δ_ij − n_i n_j) + (1 + s)(1 + s²) n_i n_j

The lapse is N = [(1 + s)(1 + s²)]^(−½), the shift β^i = s² N² n^i. These are Eqs. (96), (97), (99), (101) of the review with a = Q = 0. The horizon R = 2M lies at **r = M** with the area 4πR² = 16πM². Everything is smooth for r > 0; at r = 0
(R = M) the coordinates end. So the excised sphere has 0 < r_ex < M.

**The densitised inverse metric** 𝔤^ab = √−g g^ab is short, and shows that the coordinates are harmonic (∂_a 𝔤^ab = 0):

    𝔤^tt = −(R/r)² (1 + s)(1 + s²),   𝔤^ti = 4M² n^i/r²,   𝔤^ij = δ^ij − M² n^i n^j/r²

**Moving.** x′ = Λ(x − x₀) with a constant velocity v (γ = 1/√(1 − v²)): t′ = γ(t − v·y), y′ = y + [(γ − 1)(v·y)/v² − γt] v, y = x − x₀, and g_ab(t, x) = Λ^c_a Λ^d_b g′_cd(y′). A linear map of harmonic coordinates is harmonic. The horizon is an ellipsoid
flattened by γ along v, its area still 16πM².

## 8. In the program

`[initial_data] kind = "harmonic_schwarzschild"` with `mass`, `position`, `velocity`. H_a is 0 exactly, with `source = "initial"` as with `"harmonic"`. Q_ab = ∂_t g_ab, lapse and shift included, comes from the formula as for the other data. Boxes, excision, observers and
the edge treat it as they treat the Kerr–Schild hole, with the horizon at M and not 2M. An excised radius that reaches the horizon, M/γ, is refused.

## 9. Criteria

Set before the code. M = 1; excised inside r = 0.75M; "moving" is speed 0.1.

| # | What | Criterion |
|---|---|---|
| 10 | By computer algebra, from the metric above: □x^a at rest and for a boost along x with any v; the Ricci tensor at rest | exactly 0 |
| 11 | In the program: C_a = Γ_a with the formula's derivatives (differences of step 0.01), at rest, moving, and at velocity (0.3, 0.1, −0.2) | ≤ 10⁻¹⁰ where the hole's own radius is ≥ 1.5M; ≤ 10⁻⁷ where it is ≥ 0.75M |
| 12 | In the program: ∂_t Q_ab of the evolution equations against ∂_t² g_ab of the solution | ≤ 10⁻⁷ outside the horizon, ≤ 10⁻⁶ at a point inside |
| 13 | On the grid at t = 0: RMS of C_a, Hamiltonian and momentum constraint, 1.5M < r ≤ 2M, h = 0.1M and 0.05M, at rest and moving | order ≥ 3.5 each |
| 14 | The horizon: from the formula g_tt = 0 and the area at r = M; by the horizon finder at h = 0.05M | formula: to 10⁻¹²; finder: area within 10⁻³ of 16πM² at rest and moving, mean radius within 10⁻³ of M at rest |
| 15 | Runs to t = 2M on a cube of half width 3.2M whose edge has the exact solution, h = 0.2M and 0.1M, dissipation 0.1, shift term: RMS of g_ab − exact outside the horizon | order ≥ 3 at rest (as for the Kerr–Schild hole in the tests); ≥ 1 moving (simple excision is of first to second order there) |
| 16 | A run file at rest and one moving, three levels, h = 0.1M at the hole, to t = 4M | end; a horizon at every search; its mean radius within 2 % of the first |
| 17 | Run files at rest and moving: processor against emulated card, as criterion 7 | the same bits |
| 18 | Criteria 8 and 9 again with the final code | as there |

## 10. The error against the exact solution, as an observer

Added 31 December 2026, 00:21, before any code of it. `[[observe]] kind = "metric_error"` with `r_min` and `r_max`, for black holes in the coordinates of their data. At each time t it writes

    √⟨ Σ_(a ≤ b) (g_ab − exact g_ab)² ⟩   (ten components),

⟨…⟩ the mean over the volume r_min ≤ |x − x₀ − vt| ≤ r_max in the grid's coordinates, the exact solution taken at the same t and x; and the same of Q_ab = ∂_t g_ab, whose exact values come with it. Every evolved point counts with h³ of the finest box that evolves
its place. A run whose gauge source leaves the data's coordinates (a Kerr–Schild hole with `"harmonic"`; `mu_l` or `mu_s` other than 0) has no exact solution here: refused by name. So is a shell that leaves the grid.

| # | What | Criterion |
|---|---|---|
| 19 | The observer at t = 0, for the holes in both coordinates, at rest and moving | ≤ 10⁻¹³ |
| 20 | It gives a known value: a tree whose g_xx is changed by 10⁻³ everywhere | 10⁻³ to 10⁻¹² |
| 21 | Run files of the hole in harmonic coordinates to t = 2M, h = 0.2M and 0.1M at the hole, the shell from 1.5M to 2.4M: the last value | order ≥ 3 at rest, ≥ 1 moving |
