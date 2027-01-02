# A constraint-preserving outer edge for generalized harmonic runs: specification

1 January 2027, written before any code or run. Criteria and runs: [the plan](../../verification/harmonic-edge/PLAN.md). Off unless a run file asks for it: `[boundary] kind = "constraint_preserving"`.

## 1. Sources, all looked up

- **L06**: Lindblom et al. 2006, gr-qc/0512093, Sec. 5: the method (Eq. `e:BCMethod`), the constraint part (`e:U1mBC`), the physical part (`e:PhysicalBC`).
- **R07**: Rinne, Lindblom & Scheel 2007, arXiv:0704.0782, Secs. 2.2, 2.3, 3: a better gauge part; comparison of six kinds of edge.
- **R06**: Rinne 2006, gr-qc/0606053: these conditions are boundary-stable, with a shift too; noise tests.
- **KW06**: Kreiss & Winicour 2006, gr-qc/0602051, and **B07**: Babiuc, Kreiss & Winicour, gr-qc/0612051: C_a = 0 at the edge in second-order form, solved as a hierarchy of wave equations.
- **S08**: Seiler et al. 2008, arXiv:0802.3341: the same on a cube, second-order form, summation by parts.
- **BS06**: Buchman & Sarbach 2006, gr-qc/0608051: absorbing conditions of higher order. The hierarchy of Bayliss & Turkel 1980 is known to us only as BS06 and R07 quote it.

No other program was read. The formulas of sections 3 to 5 are our translation; `verification/harmonic-edge/algebra.py` confirms them on 200 random metrics to 4·10⁻¹⁵.

## 2. What the papers say, and what we take

| Part of the metric's incoming wave | Papers | Taken, and why |
|---|---|---|
| Constraints (4) | L06, R07: no constraint violation comes in. KW06, B07, S08: C_a = 0 at the edge | **L06.** C_a = 0 reflects violations, as R07 remark; and only L06's form was found stable in our radial model |
| Gravitational wave (2) | L06, R07: Ψ₀ keeps its value. KW06, S08: a Sommerfeld condition on the metric | **Open: decided by a test** (plan, W). Ψ₀ first: R07 find it crucial for the error of the waves |
| Coordinates (4) | L06: held. R07: ∂_t of (∂_t + ∂_r + 1/r)ψ = 0, which reflects about a thousand times less | **The next member of the same hierarchy,** (∂_t + ∂_r + 3/r)(∂_t + ∂_r + 1/r) δψ = 0. R07's form fixes only a rate of change; this one also pulls δψ itself back. **It does not remove every offset:** one mode of a hole at rest stays as it is in the radial model. It needs the second derivatives that we have anyway |

**The direction.** All papers treat a smooth surface or a flat face. S08 say that they treat the edges and corners of a cube but do not say how the condition looks there. **Our choice: the radial direction x^i/r everywhere,** not the normal of the face. Then there is one formula for faces, edges and corners, and a wave from the centre meets the edge head-on.
Is it allowed on a face? For one wave in frozen coefficients, e^{st + iωy + λx} with λ² = s² + ω², the condition gives s + n_x λ + i n_y ω = 0. For Re s ≥ 0 this has no solution other than s = ω = 0 as long as n_x > 0; on a cube n_x ≥ 1/√3. The ten equations follow one after the other, as in KW06. This is an argument for the continuum and for each wave by itself, not a proof for the grid.

## 3. Quantities at a point of the edge

ψ_ab and Q_ab = ∂_t ψ_ab as in Roemer; α, β^i, γ^ij from ψ. r is the distance from the grid's centre.

```text
n_i = x_i / √(γ^kl x_k x_l),   n^a = (0, γ^ij n_j)       t^a = (1, −β^i)/α
d^a = t^a + n^a  (outwards)      m^a = t^a − n^a  (inwards)     d·d = m·m = 0,  d·m = −2
P_ab = ψ_ab + t_a t_b − n_a n_b
D = d^a ∂_a = (1/α) ∂_t + (n^i − β^i/α) ∂_i
TT(S)_ab = P_a^c P_b^d S_cd − ½ P_ab P^cd S_cd
```

## 4. The formula

**Step 1.** The right-hand side X_ab = ∂_t Q_ab of Roemer's equations at the point, with one-sided differences where points are missing. All second derivatives ∂_c∂_e ψ_ab are then known: ∂_t∂_t from X, ∂_t∂_i from Q.

**Step 2.** What the incoming part does wrong:

```text
K_a  = D C_a + C_a / r + ½ γ₀ (C_a − t_a d^b C_b)            (constraints; C_a = H_a + Γ_a, differentiated exactly; section 10)
G_ab = −[ d^c d^e ∂_c∂_e ψ_ab + (4/r) D ψ_ab + (2/r²) ψ_ab ]     (coordinates)
U_ab = TT( R_acbe d^c d^e )                                   (Ψ₀; or ½ TT(G), the other choice of the test)
```

**Step 3.** The change Δ_ab of d^c d^e ∂_c∂_e ψ_ab that puts it right. G and U are taken less their values for the given solution (section 5):

```text
g_a  = d^b (G − G_given)_ab
Δ_ab = ¼ [ (g·d) m_a m_b + (g·m)(m_a d_b + d_a m_b) + 2 (K·m) d_a d_b ]
       − ½ [ m_a P_b^c g_c + m_b P_a^c g_c ] − [ d_a P_b^c K_c + d_b P_a^c K_c ]
       + P_ab (K·d) + 2 TT(U − U_given)_ab
```

**Step 4.** ∂_t Q_ab = X_ab + ½ α (α + β^i n_i) Δ_ab, and ∂_t ψ_ab = Q_ab as everywhere.

**Why step 4 has this factor.** Nobody knows the second derivative along n at the edge; that is where the condition belongs. If it changes by y_ab, the evolution equation changes ∂_t Q by α²(1 − b²) y, b = β^i n_i/α, and d^c d^e ∂_c∂_e ψ by Δ = 2(1 − b) y, so ∂_t Q changes by ½α²(1 + b)Δ. The evolution equation stays true, all derivatives along d m and along the surface stay as they were, and the one-sided second derivative along n drops out. It is L06's method, with their factor N + n_j N^j, for a system that has no Φ of its own.
For one wave in one dimension this gives ∂_t Q = −∂_x Q.

**The check.** With Δ inserted, K_a = 0, the Weyl part is zero and the wanted gauge part comes out, to rounding.

**Absorption.** An outgoing wave of l = 0 or 1 in flat space satisfies G = 0 exactly: (D + 1/r) removes F/r, (D + 3/r) what it leaves of F/r². For l = 2 about 1.5/(kr)⁴ comes back, k being the wave number; BS06 give the same power for Ψ₀ held fixed. Static remains that fall as 1/r or 1/r² are allowed, so a hole's mass may change a little without a struggle at the edge.

**(Until 1 January 2027, 14:35; replaced by section 10.) One number is open:** whether the 1/r in K_a should be 1/r + γ₀/2, as damped constraint waves die out in time too. The radial test of the plan decides; 1/r if it makes no difference.

## 5. The given solution

A hole's field is not flat at the edge, and a flat rule moves it there; that is why `"sommerfeld"` must not be used for a hole at rest. So the exact solution says what comes in: G_given and U_given are G and U of the exact solution.
- **Hole at rest:** computed once from the start data, by the same function on the same grid. Then G − G_given and U − U_given are zero to the last bit at the start. Ten numbers per point of the edge, as one tensor W = G − TT(G) + 2 TT(U): d^b W_ab = d^b G_ab and TT(W) = 2 TT(U), so it holds all that step 3 needs of both (for the other choice W = G).
- **Flat space and waves:** zero in place of G_given and U_given, with ψ less the flat metric in G.
- **A moving hole:** the same formula with the exact solution at the time of each stage, its ∂_t included. Not in the first version, as excision of moving holes is not solved either: **refused**.
- K_a gets nothing subtracted: it is zero for every exact solution.
- **Refused also** where the exact solution leaves its coordinates: a Kerr–Schild hole with `source = "harmonic"`, and any hole with the damped-wave gauge.

## 6. The grid

- **Only the outermost layer of points** gets the formula. The next two layers are evolved by the ordinary equations with the one-sided and biased fourth-order differences that `stencils.rs` has for an excision surface. Today these three layers are held. On edges and corners differences are one-sided along two or three axes; the formula is the same.
- **Dissipation** in the three layers: −σ/(64h) ΔᵀΔ per axis, Δ the third differences that fit on the grid. Inside it is the present one, and it can only take energy away at the edge.
- **If noise grows** (plan, N), in this order, each tried only after the one before has failed: (1) the formula in all three layers, as `"sommerfeld"` does it; (2) differences by summation by parts with a penalty, S08. Nothing else without a new specification.
- Boxes inside, excision, restriction and the time step are untouched. Only level 1 has an outer edge.
- **Cost:** 41³ instead of 35³ points evolved on level 1 for a cube of 41, which is 4 % of the work of a run with four levels, and more work per point in the outermost layer (14 % of level 1).

## 7. Does the damping have to fall outwards too?

**No.** In the radial model the error is stable with this kind of edge for constant γ₀ from 0.5/M to 4/M, at 32M and at 48M. The damping that falls outwards did worse there: a slow growth of the coordinates (time 1152M) at 32M and a drift at 48M. So γ₀ stays as it is. γ₀ = 0.1/M and 0.3/M grow with every edge; the guide should say so once our own runs show it.

## 8. A second run in Z4c (D166)

**No,** for the edge: Z4c has other variables, gauge and edge, so its run would say nothing about these formulas. For the failed check of the spinning hole: **not yet.** It becomes useful only if the growth stays with this edge.

## 9. Not covered

Proof of stability on the grid; backscatter off the curvature (BS06: smaller by M/R); matter at the edge; scalar–Gauss–Bonnet runs (other principal part: refused); moving holes.

## 10. Amendment, 1 January 2027, after the radial check had missed with 1/r

**What failed.** With K_a = D C_a + C_a/r the error of a hole at rest grows (`verification/harmonic-edge/RESULTS.md`). The term with γ₀ in section 4 is new. It comes from the following derivation, not from a fit.

**The published equation.** L06 (after `e:CDamping`): ∇^b∇_b C_a = 2γ₀ ∇^b t_(b C_a), to first order in C. In flat space this is, as in Gundlach et al. 2005 (gr-qc/0504114, their equations for □Z₀ and □Z_i with ρ = 0),

```text
□C_a = γ₀ (∂_t C_a + t_a ∂^b C_b)          □C_i = γ₀ ∂_t C_i          □C_t = γ₀ (2 ∂_t C_t − ∂_i C_i)
```

**An outgoing wave** whose wavelength is short against 1/γ₀ changes fastest across the outgoing rays: ∂_b = −½ d_b (m·∂) to leading order, and □ = −(m·∂) D. With t·d = −1 one factor m·∂ drops out of the equation:

```text
D C_a = −C_a/r − ½ γ₀ (C_a − t_a d^b C_b)
```

The 1/r is the spreading of the wave. Part by part: along the surface, and for the spatial parts as a whole, the decay along the ray is **γ₀/2**. The part d^a C_a decays at **γ₀**. These are the two rates, γ₀/2 and γ₀, that Gundlach et al. find in time. `ray.py` confirms both, and the coupling of C_t to C_n, with the exact solution of the flat equations: the remainder falls like 1/frequency.
**So the number is not γ₀/2 for all four parts. The condition is the line above, set to zero.**

**Where it does not hold.** A violation that changes slowly, at a rate below γ₀, spreads like heat, and its decay along the ray is smaller (0.07 in place of 0.5 at frequency 0.01 γ₀). For it the condition is stricter than necessary and reflects part of the violation, with the opposite sign from that of 1/r. The remark in RESULTS.md that slow violations die out on the scale 1/γ₀ is wrong. Why 1/r lets the slow mode of the hole grow is therefore not derived here; only that this condition is the right one for the short waves. Whether it is good for the slow ones the radial model must show.

**Why weak damping still grows, as far as we can say.** On the horizon an outgoing short wave stays where it is. By the equation above, the part of C_a along the horizon's rays then grows at the surface gravity, 1/(4M), and is damped at γ₀ α, α = 1/√2 on the horizon of Kerr–Schild coordinates. So γ₀ has to exceed √2/(4M) = **0.354/M**. No edge can help there. This is an argument for short waves, while the modes that grow are slow; the plan tests the number.
**The test missed** (S4): growth begins at 0.407/M (edge at 32M) and 0.411/M (48M), not within 0.32 to 0.39. That the limit hardly depends on the edge's distance fits a cause at the hole, but **we cannot explain the number.**

**Consequence for a run file:** with a black hole, this edge is refused for γ₀ below 0.5/M, the weakest damping that the radial check covers, and the message says why.

## 11. Fallback 2: summation by parts with a penalty (1 January 2027; a specification, no code in Rust)

**When.** N has missed with the formula of section 4, and so have the three conditions for edges and corners of check E in the plan. This section is written before any eigenvalue of it.

**Source.** S08 (arXiv:0802.3341, Secs. 3.1, 3.2 and appendix), whose cube has faces, edges and corners and who test it with noise. Their conditions are those of KW06.

**Difference operators.** Along each axis the first derivative D₁ = H⁻¹(G), G + Gᵀ = diag(−1, 0 … 0, 1), and the second D₂ = H⁻¹(−M + E_N S_N − E_0 S_0), M symmetric and not negative, H = h diag(17/48, 59/48, 43/48, 49/48, 1 …): fourth order inside, second order at the four points next to the edge. Weights: Strand 1994, Mattsson & Nordström 2004. We could not open these two; the weights are confirmed by testing exactly these properties and the orders, in `penalty.py`. Mixed derivatives are D₁ along both axes. Dissipation: −σ H⁻¹ΔᵀΔ h/(64h), which takes energy away in the same norm.

**The equation at every point** is Roemer's, with these operators. Each face adds to ∂_t Q_ab of its points, n the face's normal and b = β·n:

```text
+ H⁻¹ (γ^nn − b²/α²) α² (s_ab − S ψ_ab)
```

s_ab is the normal derivative that the conditions ask for, S ψ_ab the one that the grid has. On an edge or corner the terms of the faces that meet are simply **added**: the energy estimate is a sum over faces, so edges and corners need no condition of their own. This is what section 4 lacks.

**The conditions** for s_ab on a face, ten equations for ten numbers (D = d^a ∂_a, d^a = t^a + n^a, h_ab = ψ_ab less the given solution):

```text
C_a = 0                                     (4)
(D + 1/r) of d^b h_ab                       (4)      with d^a d^b h_ab, h_dm and h_dA: S08, Eqs. 27 to 29
(D + 1/r) of the part of h_AB without trace (2)
```

First derivatives only, and no point gets a formula for the second derivative. For one scalar field the energy falls at the rate −∮ Q² without the term 1/r; with it, the energy contains ∮ ψ²/(2r) besides.

**Two forms, in this order.** S-1: with 1/r, as S08. S-0: without it (constants may then stay, as modes of rate zero).

**What it costs.** Second order at the edge instead of fourth: about third order for the whole, which is the least that W1 allows. C_a = 0 reflects violations of the constraints, where section 4 lets them out: V1 may fail.

**Criterion:** that of check E. Order S-1, S-0.

## 12. S-1 in curved space, as the limited option uses it (1 January 2027)

Section 11 is written for flat space. For a metric g_ab with lapse α, shift βⁱ and spatial metric γ_ij, and the face x^a = constant (a fixed here, side = +1 for the upper face, −1 for the lower):

```text
κ = √γ^aa,   nⁱ = side γ^ai/κ,   x = side β^a/(κ α),   d = t + n,   m = t − n
∂_c ψ changes by  δ_c^a Δ = κ (n_c + x t_c) δ      if the derivative along x^a changes by Δ = side δ
D changes by κ(1 − x) δ
```

With L_ab = (D + 1/r)(ψ − η)_ab less its value for the given solution, and δ_dm = d^a m^b δ_ab and so on, A along the face, the ten conditions give δ in turn:

```text
δ_ab d^b          = −L_ab d^b / (κ(1 − x))                                  δ_dd, δ_dm, δ_dA
δ_AB, no trace    = −L_AB, no trace / (κ(1 − x))
C_a d^a = 0:   τ    = [2 C_d/κ + (1 + x) δ_dd] / (1 − x)                     the trace along the face
C_a m^a = 0:   δ_mm = [2 C_m/κ + (1 + x) τ] / (1 − x)
C_A     = 0:   δ_mA = [2 C_A/κ + (1 + x) δ_dA] / (1 − x)
```

They follow from C_a changing by ½κ[(1 + x) d^cδ_ca − (1 − x) m^cδ_ca − (n_a + x t_a)(τ − δ_dm)]. C_a is the full constraint H_a + Γ_a. Everything is linear in δ, so one step is exact. In flat space these are the equations that `penalty.py` solves as ten by ten numbers.

The face adds to ∂_t Q_ab, with the weight H₀ = (17/48) h of the last point,

```text
side (α² γ^aa − β^a β^a) Δ_ab / H₀ = (α² γ^aa − β^a β^a) δ_ab / H₀
```

the coefficient being that of ∂_a∂_a ψ in the equation. The derivative of ψ through the face that enters the conditions is S ψ; those along the face are D₁.

**The term of `shift_term`** (the sixth difference times β²) is left out at the four points next to the edge: there β² is small, and the term would be of first order.

**Limits.** The matrix is the source of all three: the shift at the edge, γ₀h ≤ 3.2, and the Courant factor. They are in `solver/src/spacetime/gh/edge.rs`.
