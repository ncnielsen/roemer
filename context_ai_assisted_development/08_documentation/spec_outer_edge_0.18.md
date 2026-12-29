# The outer edge near a star: specification for a third condition (0.18, row B5)

29 December 2026, branch `research/outer-edge-spec-0.18`. For a writer who has seen no other code. Nothing was run for this text. The criteria of section 8 are set before any code. **Outcome: step L was missed by both placements, so nothing was written in the solver (section 10).**

**How to read the sources.** [H] Hilditch et al. 2013, arXiv:1212.2901. [R] Ruiz, Hilditch, Bernuzzi 2011, arXiv:1010.0523. [A] Alcubierre et al. 2003, arXiv:gr-qc/0206072. [T] Hannam et al. 2008, arXiv:0804.0628. Equation numbers are those of the arXiv versions and were read there.
*Derived* means: worked out here from Roemer's own equations (`solver/src/spacetime/z4c.rs`, head of `z4c_rhs`). *Ours* means: a recorded run or test of Roemer, with its place.

## 1. The problem

A star at rest (K = 100, Γ = 2, ρ_c = 1.28·10⁻³, M = 1.40), two levels, WENO-Z, the fluid's metric taken from the grid points. Mean change of the central density over t = 25 to 50, in per cent:

| Condition, edge | finest spacing 0.75 | 0.5 |
|---|---|---|
| `"interior_rate"` (default), edge at 21 and 22 | −1.95 | −0.85 |
| `"sommerfeld"`, 21 and 22 | +0.41 | +0.63 |
| `"sommerfeld"`, 44 or just beyond | −0.91 | −0.30 |

*Ours:* branch `plan/metric-fourth-order-0.16`, `verification/star-balance/fourth-order-metric/PLAN.md`, last three sections. With the edge at 44 its signal has not reached the star before t = 48, so that row is the star without an edge. Neither condition holds it at 21 to 22.

### Why (derived)
Both conditions act on all 22 variables, in a band of three points, with S[u] = −v(∂ᵣu + (u − u₀)/r). For a part c/rⁿ of a field at rest, S = +v(n − 1)c/rⁿ⁺¹. Only n = 1 gives zero.
Outside the star, in isotropic coordinates with x = M/2r, χ = (1 + x)⁻⁴ and α = (1 − x)/(1 + x). So

- S[χ] = (5/2) M²/r³ − 5 M³/r⁴ + …, S[α] = √2 (M²/2r³ − M³/2r⁴ + …), while the true rate is zero.
- `"interior_rate"` adds (true rate − S) at the nearest inner point r_i, times r_i/r. For the part c/r² this leaves (v c/r³)·[1 − (r/r_i)²]: **the opposite sign**, and it shrinks only with the width of the band, that is with the first power of the spacing.

| Rate that the exact star gets at the middle of a face, χ (α) | edge 21, r_i = 16.5 | edge 22, r_i = 19 |
|---|---|---|
| `"sommerfeld"` | +4.6·10⁻⁴ (+1.4·10⁻⁴) | +4.1·10⁻⁴ (+1.2·10⁻⁴) |
| `"interior_rate"` | −2.6·10⁻⁴ (−0.8·10⁻⁴) | −1.3·10⁻⁴ (−0.4·10⁻⁴) |

This agrees with the signs of the runs, with a factor of about 2 between the two spacings for the default (recorded: 1.7 to 2.3 near the edge), and in size with χ's recorded change at the edge under `"sommerfeld"` (16.4 and 8.7·10⁻⁴ at t = 3, where three times the table's rate is 13.9 and 12.2).
A second fault of the default was shown before: it leaves the value far away free, and the star pushes it (*ours*: `verification/soft-checks/star_drift/README.md` at commit c0782fd4).

## 2. The proposal in short

1. **Only K̂, Θ, Γ̃ⁱ and Ãᵢⱼ get an outgoing-wave condition.** α, βⁱ, χ and γ̃ᵢⱼ obey their ordinary evolution equations up to the last point. ([H], Sec. III, *Boundary conditions*)
2. That is ten conditions (1 + 1 + 3 + 5, as Ã has no trace) for the ten waves that can enter ([H], text after Eq. 30; [R], Sec. II F). Today there are 22.
3. It is **not** constraint-preserving. The conditions that are ([H], Eqs. 17–25; [R], Eq. 60) failed on a cube, for their authors ([H], Appendix A) and for us (`plan_outer_boundaries.md`, section 10). They are not proposed.

This is condition B of `plan_outer_boundaries.md`. It was set aside there on 23 December, on a linear model without a star. Two of those findings still count and are built into sections 5 and 8: with one-sided differences of 4th order its noise grew slowly, and it made three times more constraint violation from a pulse of the lapse.

## 3. The conditions

Notation: xⁱ from the centre of the coarsest grid, r = |x|, nⁱ = xⁱ/r, ∂ₙ = nⁱ∂ᵢ, W_v[u] = −v(∂ₙu + u/r) + βᵏ∂ₖu. All four kinds of variable vanish far away, so there is no u₀. α, χ, βⁱ are the values at the point itself.

| Variable | Condition | Speed v | Source |
|---|---|---|---|
| K̂ | ∂ₜK̂ = W_v[K̂] | √(2α) √χ with 1+log slicing; α√χ with harmonic slicing | [H] Eq. 26 with μ_L = 2/α or 1; derived |
| Θ | ∂ₜΘ = W_v[Θ] | α√χ | [H] Eq. 29; speed: [R] Eq. 50. (The constraint-preserving forms, [H] Eq. 21 and [R] Eq. 60 with L = 1, have no term u/r) |
| Ãᵢⱼ, each component | ∂ₜÃᵢⱼ = W_v[Ãᵢⱼ] | α√χ | [H] Eq. 30 |
| Γ̃ along n: Γ̃ₙ = nᵢΓ̃ⁱ | nᵢ∂ₜΓ̃ⁱ = nᵢW_v[Γ̃ⁱ] | v_L = √(4c/3) = 1 for c = ¾ | [H] Eq. 27; [R] Eq. 46; derived |
| Γ̃ across n | (δⁱⱼ − nⁱnⱼ)∂ₜΓ̃ʲ = (δⁱⱼ − nⁱnⱼ)W_v[Γ̃ʲ] | v_T = √c = √3/2 for c = ¾ | [H] Eq. 28; [R] Eq. 47; derived |

c is the coefficient in Roemer's shift condition ∂ₜβⁱ = cΓ̃ⁱ − ηβⁱ + βᵏ∂ₖβⁱ. The two rows for Γ̃ together:

∂ₜΓ̃ⁱ = −v_T(∂ₙΓ̃ⁱ + Γ̃ⁱ/r) − (v_L − v_T) nⁱ nⱼ(∂ₙΓ̃ʲ + Γ̃ʲ/r) + βᵏ∂ₖΓ̃ⁱ.

n is not differentiated: it stands outside every derivative, as in [H] (text after Eq. 17).

**The speeds, derived.** Keep only the highest derivatives, and let the wave run along a unit direction n.
- *Lapse:* ∂ₜα = −2αK̂ and ∂ₜK̂ = −DⁱDᵢα = −χγ̃ⁱʲ∂ᵢ∂ⱼα, so ∂ₜ²K̂ = 2αχ ∂ₙ²K̂.
- *Metric:* ∂ₜγ̃ᵢⱼ = −2αÃᵢⱼ and ∂ₜÃᵢⱼ = −½αχ ∂ₙ²γ̃ᵢⱼ, so v² = α²χ. Θ obeys a wave equation with the speed of light ([R], Eqs. 33 and 50).
- *Shift:* ∂ₜβⁱ = cΓ̃ⁱ and ∂ₜΓ̃ⁱ = γ̃ʲᵏ∂ⱼ∂ₖβⁱ + ⅓γ̃ⁱʲ∂ⱼ∂ₖβᵏ, so v² = (4/3)c along n and c across. **Neither α nor χ enters:** it is the conformal metric that stands there.

γ̃ⁱʲnᵢnⱼ is set to 1 in all speeds. The error is of the size of γ̃ᵢⱼ − δᵢⱼ at the edge.
**One difference from the printed paper.** [H], Eqs. 27 and 28 have the normal of unit length in the physical metric; read literally, that puts a factor √χ into Γ̃'s speeds. [R], Eqs. 46 and 47, which carry the factor γ^{1/3} = 1/χ, agree with the derivation here. It matters at order M/r only. The specification follows the derivation.

**The other variables** use exactly the right-hand sides of the interior, with the gauge of the run:
∂ₜα, ∂ₜβⁱ, ∂ₜχ, ∂ₜγ̃ᵢⱼ. With 1+log slicing and the Gamma driver, these contain **no second derivatives**. So the outermost layer needs first derivatives only.

**No damping term** κ₁, κ₂ stands in a replaced equation. In our linear model, damping on edge points that follow such equations made them unstable (`plan_outer_boundaries.md`, section 10, point 5).
**The algebraic conditions** det γ̃ = 1 and tr Ã = 0 are imposed at the edge points as at all others. [H] counts on it for the number five.
**Matter fields** on the same points keep their own condition, as today. The fluid's edge is not touched.

**Scope of the first version:** Z4c with 1+log or harmonic slicing and the Gamma driver, and the frozen gauge for the wave tests. With a frozen lapse K̂ has no wave of its own, and with a frozen shift Γ̃ⁱ has none; there both take the speed α√χ, which is more than is needed. BSSN (the same without Θ, [H] Sec. III), CCZ4, Z4cc and the harmonic shift are refused with a message until each has been tested.

## 4. What each is expected to do

**A star at rest (derived).** In isotropic coordinates K̂ = Θ = Ãᵢⱼ = βⁱ = 0, and Γ̃ⁱ = 0 since γ̃ᵢⱼ = δᵢⱼ. Then every condition of section 3 gives exactly zero, and so do ∂ₜα, ∂ₜβⁱ, ∂ₜχ and ∂ₜγ̃ᵢⱼ, whatever χ and α are. The exact star satisfies this edge **at any distance and any spacing**. What remains is the truncation error of the interior equations and of the dissipation, which falls with the spacing.
- This holds for a star without rotation in these coordinates. With rotation Ã falls off as 1/r³ and βⁱ as 1/r²; a remainder stays, as in the next paragraph.
- It says nothing of later times. [H], Sec. IV B: with this kind of condition (Eqs. 26–30) and the edge on a sphere a star was still "slightly perturbed" when the edge came into contact, and the size was "not converging away with resolution" (Fig. 3). **Expect a smaller disturbance, not none.**
- *The lapse far away* is neither held nor pushed: ∂ₜα = −2αK̂ adds up whatever K̂ the edge has seen. An offset, once made, stays.

**A black hole at rest in the puncture gauge (derived).** None of the four vanishes. From ∂ₜβⁱ = 0: Γ̃ⁱ ≈ (4/3)ηβⁱ, and from [T], Eq. 39 with n = 2, βʳ → B/r² with B = √(1.554 e) M² ≈ 2.06 M². So the condition for Γ̃ₙ leaves a false rate of (4/3)ηB/r³, of the same power of r as the fault for the star. Ã goes as 1/r³ and leaves a rate of order M²/r⁴; K̂ falls faster.
**So for a hole no improvement over `"sommerfeld"` is expected in the shift; it is expected in χ, α and γ̃ᵢⱼ only.** Which wins is for the runs.

**Outgoing waves (derived).**
- A spherical pulse of the lapse on flat space, α − 1 = f(r − √2t)/r: then K̂ = −½∂ₜα is of the same form, the condition is exact, and α follows by its own equation. Exact.
- A quadrupole wave, each component of which has the form g″/r + 3g′/r² + 3g/r³ with g(t − r): W leaves −3g′/r³ − 6g/r⁴. Relative to the wave this is 3/(kr)² for wave number k. Today's conditions have the same remainder, so **the waves that come back should be about as large as today**.
- The longitudinal part of Γ̃ⁱ is driven by the lapse, whose speed is √2, not 1. One condition cannot let both leave. This part comes back as a wave of the gauge.

**Constraints.** Γ̃ⁱ follows a wave condition and γ̃ᵢⱼ the evolution equation; their difference Zᵢ = ½γ̃ᵢⱼ(Γ̃ʲ − Γ̃ʲ_d) is therefore not kept at zero. Such conditions make violations that do not converge away ([H], Fig. 1 and Sec. IV A). In our linear model, for a pulse of the lapse on a sphere: 0.216 against 0.068 with today's; for a clean quadrupole wave on the cube: 0.00207 and 0.00088 against 0.00216 and 0.00124 (24 and 36 points per half side).

## 5. Differences and dissipation near the edge

i counts the layers from the edge, i = 0 being the last points of the grid.

**Placement E1, tried first: the conditions on the layer i = 0 alone,** all ordinary equations from i = 1 inwards. This is the published placement ([H], Sec. III). It needs one-sided operators in the layers 0 to 3. Take the pair with summation by parts, 4th order inside, 2nd at the edge, that `research/outer-boundaries/tools/ops.py` already has. Derivative along the inward direction, in units of h:

| i | weight w | first derivative, points 0, 1, 2, … | second derivative |
|---|---|---|---|
| 0 | 17/48 | −24/17, 59/34, −4/17, −3/34 | not needed |
| 1 | 59/48 | −1/2, 0, 1/2 | 1, −2, 1 |
| 2 | 43/48 | 4/43, −59/86, 0, 59/86, −4/43 | −4/43, 59/43, −110/43, 59/43, −4/43 |
| 3 | 49/48 | 3/98, 0, −59/98, 0, 32/49, −4/49 | −1/49, 0, 59/49, −118/49, 64/49, −4/49 |

At the opposite face the first derivative changes its sign. Checked for this text in exact fractions: the first derivative is exact to degree 2 in these rows, the second to degree 3, and W D₁ + (W D₁)ᵀ is zero but for the two end points. Mixed derivatives are products of the one-dimensional operators, as inside.

*Why not one-sided formulas of 4th order, which Roemer has:* in the linear model this very set of conditions had noise that kept growing with them (largest value at 10 and at 100 crossing times: 33 and 222 with 12 points per half side, 31 and 608 with 16) and did not with the pair above (8.4 and 13.9, 7.6 and 8.6, at 10 and 40 crossing times). *Ours:* `research/outer-boundaries/results/`, `sphere_scan_log.txt` and `stability_scans.txt`.

**The shift terms** βᵏ∂ₖu: in the layers 0 to 2 the first derivative above, from layer 3 inwards the upwind formula as today.

**Dissipation.** Today the three outer layers have none. Continuing the fields beyond the edge by a polynomial and using the ordinary sixth difference does **not** give any at the last point (derived): with a polynomial of degree 3, 4 or 5 through the last points, the seven values used at i = 0 all lie on that polynomial, so their sixth difference is zero. With degree 5 it is zero in all three layers.
Use instead, in each direction, −(σ/64h) W⁻¹D₃ᵀD₃, where D₃ is the plain third difference (−1, 3, −3, 1) wherever its four points exist and W holds the weights above. Inside it is today's term. It can only take away from Σ w u², for every u. In the layers 0 to 2 its error is of 2nd order or better. It acts on all 22 variables, on i = 0 too.

**Placement E2, only if E1 is refused by criterion L1:** the conditions of section 3 in today's band of three layers, the other twelve variables by their own equations there, first derivatives as in the band today, no dissipation in the band. All points further in stay as they are. It is the smaller change; it is not a published placement, and nothing is known of its stability. The exact star satisfies it equally.

Nothing else is tried without a new plan.

**The start data.** Γ̃ⁱ at the edge must come from the metric with one-sided differences, never from zero (repaired in 617e4018). For the star it is zero anyway.

## 6. Faces, edges and corners of the cube

- **One formula for all.** The conditions contain only the radial direction n = x/r and no normal of a face. So edges and corners are no special cases, and no rule for joining faces is needed. A corner has no unique normal; that is where the constraint-preserving conditions failed.
- **Every one-sided difference looks inwards along its own axis.** At a face x = ±L the coefficient −v nˣ carries information outwards through that face, at an edge or a corner through each of the two or three. So the one-sided derivative is always the upwind one, as long as |β| < v.
- **At a corner n stands at 55° to each face.** Nothing in section 4 changes, since the remainders depend on r only, and r is √3 times larger there.
- [H], Appendix A: a sphere sends reflections back focused, a cube scatters them; for a star the cube's effect was the smaller one.
- **Refinement:** the condition acts on the coarsest grid only. A finer box must not take values from, or lie over, the layers 0 to 3. If the present check allows that, it must refuse.

## 7. Order of accuracy

- Interior: 4 in space and time, unchanged. Operators in the layers 0 to 3: 2 for first derivatives, 2 for second. For waves that leave, an order of about 3 is the usual result of such a pair (general theory, not looked up here); the linear model showed 2.1 for this set of conditions with the one-sided formulas.
- **The condition itself does not become exact on a finer grid.** Its remainders of section 4 depend on r and not on h. Only for the star at rest, where they are zero, may the edge's effect be expected to fall with the spacing at early times.

## 8. Criteria, set before any code

"Today's two" are `"interior_rate"` and `"sommerfeld"`. **Every comparison runs all conditions with one and the same version;** the numbers quoted are what is on record, and tell the size to expect. A tie is a difference of 5 % or less (`rule_choosing_methods.md`). Each run once; a miss is written down.

### L. The linear model, before the solver is touched
`research/outer-boundaries/tools`, condition B with the speeds of section 3 and, in a second run, with the damping κ₁ of the star's run files.

| | Criterion | Source |
|---|---|---|
| L1 | Noise in every field, 12 and 16 points per half side, to 100 crossing times: the largest value at the end at most 10 times that at 10 crossing times, and the last quarter at most 1.2 times the third | criterion K1 of `plan_outer_boundaries.md`, section 8 |
| L2 | Reported: violation from a pulse of the lapse, and from a clean quadrupole wave, beside today's | section 4 |

E1 fails L1: E2 is tried. E2 fails too: **stop**, no code, back to the lead. The choice is committed before anything of S is run.

### S. The star at rest
The star, grids and way of section 1; finest spacing 0.75 and 0.5; three conditions.

| | Criterion | Source of the number |
|---|---|---|
| S1 | One evaluation on the exact star, edge at 21 and 22, dissipation off: all rates at the points under a condition, and those of α, βⁱ, χ, γ̃ᵢⱼ at every edge point, are zero to rounding. With dissipation: they fall at order 2 or better | section 4 (derived). Today χ gets 1 to 5·10⁻⁴ (section 1) |
| S2 | Edge at 21 and 22, to t = 50. The mean change of the central density over t = 25 to 48 differs from that of the same star with `"sommerfeld"` and the edge at 44 by at most **one third** of what the default's differs, at both spacings | one third: the rule of the recorded test. From section 1: about 0.35 and 0.18 percentage points |
| S3 | The same runs, t = 24 to 36: neither a rise nor a fall at the centre of more than one third of the rise with `"sommerfeld"` | recorded rise 1.800 and 1.404 %, so 0.60 and 0.47 % |
| S4 | Edge at 44, to t = 70: between t = 48 and 66 neither a rise nor a fall of more than one third of the rise with `"sommerfeld"` | recorded 1.511 and 1.327 %, so 0.50 and 0.44 % |
| S5 | Reported: χ and α along the axis, at x = 18 above all; rest mass; constraints; whether the difference in S2 falls with the spacing | recorded at x = 18: −160 and −92·10⁻⁴ by t = 50 (default) |

**Beside it, as a control and not as a proposal:** today's band with the interior's rate scaled by (r_i/r)³ instead of (r_i/r)¹. For a part c/r² this is exact (derived: S falls as 1/r³). It leaves 1.6·10⁻⁵ and 0.8·10⁻⁵ for χ in the table of section 1, 17 times less than the default. It comes from our own analysis of 24 December, before the edge of any other code had been read; it held the lapse at the edge of a star on one level to −0.003 % where the default drifted by +7.9 % (`star_drift/README.md`, as above). It is one number in existing code. If it does as well as the new condition in S, H and P, the smaller change is the better one, and the Author should see both.

### W. Exact waves, not worse

| | Criterion | Source |
|---|---|---|
| W1 | All existing tests pass unchanged with the new kind absent, and the stored reference values do not move by a bit | off unless asked for |
| W2 | The Teukolsky tests (`teukolsky_wave_converges`, n = 30 and 60) with the new kind: order above 3.5, error below 10⁻² | the tests' own limits. They look at r ≤ 1.5 at t = 0.5, out of the edge's reach: they show only that the interior is unharmed |
| W3 | A Teukolsky wave that **leaves** the box [−4, 4]³, 32 and 48 points, amplitude 10⁻⁶: the Hamiltonian constraint in r ≤ 2.5 over the amplitude, largest value for 5 ≤ t ≤ 9, not above the default's by more than a tie | recorded for the default at t ≈ 6: 0.28 and 0.17 (`plan_outer_boundaries.md`, section 1) |
| W4 | The same runs: error of Ψ₄ at most 1.2 times the default's | criterion V5 there |

### H. A black hole at rest
`verification/stationary-trumpet`, its program, run files and judge.

| | Criterion | Source |
|---|---|---|
| H1 | Edge at 48M, to 400M, mean over 300 to 400M of its five quantities: **none** more than twice that of `"sommerfeld"`, where the larger one is above 10⁻⁵ | the plan's own rule for a difference that counts |
| H2 | Edge at 192M, runs low, medium and high: largest error of γ̃_xx at 50M at most 0.12 %, order at least 3 | the plan's criteria a and b ([T], Sec. V.A). Recorded with 0.16.1: 0.00244 %, order 4.13 |

On record for H1 (before the repair of the start data, so both are to be run again), default and `"sommerfeld"`: lapse at 40M 1.6·10⁻² and 9.6·10⁻⁵; lapse where R = 2M 7.4·10⁻³ and 3.8·10⁻⁴; K there 5.4 and 1.4·10⁻⁴; radius of R = 2M 1.9·10⁻² and 7.2·10⁻³; γ̃_xx 5.1 and 4.6·10⁻³.

### P. An orbiting pair
The known binary, `verification/orbiting-binary/far-spheres` (commit fdc6f49e), `coarse.toml`, edge at 165, to t = 300.

| | Criterion | Source |
|---|---|---|
| P1 | Runs to the end | |
| P2 | (2,2) wave against the default's, no shift, at r = 50, 60, 70: mismatch at most 10⁻⁴; energy within 1 % | rule 5 of that plan, section 10. Recorded between today's two: about 10⁻⁸ and 0.03 % |
| P3 | If P2 is missed: the mismatch with the catalogue at r = 70 decides, by rule 6 of that plan (nearer by a factor 1.25) | recorded 6.82 and 6.84·10⁻⁴ |

An edge at 165 may be too far to tell conditions apart. A pair with a near edge would tell more; there is no recorded number to set a criterion by, so it is reported only.

### B. The same bits
Processor and card, one card, blocks on several cards, out of core, two computers: **0 values differ**, for vacuum, a star, and matter fields on the points; the pattern is `gpu/src/multi/tests/outer_edge.rs`. The order of every sum is written once, for both. A checkpoint does not resume with another kind, but may branch, as today.

### Off unless asked for
A new word for `[boundary] kind`; its name is the Author's (working name `"free_metric"`). The default stays `"interior_rate"`. Without the word: the same bits, the same memory, the same speed.
**Whether a default changes is the Author's decision,** after S, W, H and P are all there.

## 9. What is open

1. **Stability.** There is no proof for Z4c with the puncture gauge ([H], Sec. III), and on a cube nothing but tests. L1 comes first for this reason.
2. **How much disturbance is left for a star** when its waves reach the edge ([H], Fig. 3).
3. **The stationary field of a hole** (section 4): Γ̃ⁱ keeps a false rate as 1/r³. The form f₀ + u(r − vt)/r + h(t)/rⁿ ([A], Eqs. 111–113) for Γ̃ⁱ alone, with n = 2, would remove it. Not proposed now: one change at a time.
4. **The lapse far away** is not held. Whether it wanders in long runs is seen in H1, and for a star only in runs longer than S.
5. **A moving source** is not at the centre of the grid, and its fields are no function of r alone. Only P touches this.
6. **Constraint violations** made at the edge do not converge away. How they compare with today's near a star is reported in S5, without a criterion.
7. **The second derivatives** in the layers 1 to 3 change K̂, Θ, Γ̃ and Ã there at 2nd order. Their effect on ADM integrals near the edge is not known.

## 10. Outcome of step L, 29 December 2026: both placements miss L1, so it stops here

`research/outer-boundaries`, noise in every field to 100 crossing times. L1 allows 10 for the end over the value at 10 crossing times, and 1.2 for the last quarter over the third.

| | κ₁ | N | at 10, 50, 75, 100 crossings | end / at 10 | last quarter / third | |
|---|---|---|---|---|---|---|
| E1 | 0 | 12 | 8.4, 15.6, 18.9, 22.3 | 2.66 | 1.179 | met |
| E1 | 0 | 16 | 7.6, 9.2, 10.3, 14.9 | 1.95 | **1.444** | missed |
| E1 | 0.02 | 12 | 9.4, 18.9, 21.5, 24.7 | 2.63 | 1.150 | met |
| E1 | 0.02 | 16 | 7.7, 10.0, 14.0, 19.9 | 2.61 | **1.425** | missed |
| E2 | 0 | 12 | 21, 194, 600, 1530 | **72.8** | **2.56** | missed |
| E2 | 0 | 16 | 28, 1110, 7800, 44100 | **1573** | **5.65** | missed |
| E2 | 0.02 | 12 | 18, 75, 124, 290 | **16.0** | **2.34** | missed |
| E2 | 0.02 | 16 | 26, 270, 952, 4190 | **162** | **4.40** | missed |

For comparison, today's default on record: 39 → 55 (N = 12) and 47 → 70 (N = 16), level from 50 crossings on.

- **E2 is unstable,** and more so on the finer grid.
- **E1 stays small,** below today's default to the end, **but has not come to rest,** and at N = 16 it grows faster after 70 crossings than before. Whether that levels off or goes on is not known from these runs.
- The scan of 23 December that section 5 leans on ended at 40 crossing times, too early to see this: at N = 16 without damping the value has risen by 12 % there, and by 95 % at 100.
- **Where** (looked at afterwards, no criterion; `tools/trace.py`): in both the largest values are those of γ̃ᵢⱼ, which has no condition of its own. E1, N = 16, κ₁ = 0: at the corner and the edges of the cube; root mean square at 100 crossings 0.7 inside, 1.1 on faces, 2.6 on edges, 5.0 at the corner. With κ₁ = 0.02 it is another picture: 3.4, 3.8, 4.2 and 5.4, with the mean of γ̃ₓₓ over the grid at −11, so there most of it fills the whole box. E2, N = 12: next to and inside the inner layer of the band, over the faces. The traces of γ̃ and Ã stay below 10⁻⁸, so imposing the algebraic conditions would not have changed the outcome.

**L2, reported** (no criterion). Largest violation inside, in 10⁻³, at 24 and 36 points per half side; for the lapse's pulse on a sphere the violation at the finest spacing:

| | pulse of the lapse, sphere | clean quadrupole wave: violation | the same wave: error of curl Ã after it has left | pulse that violates the constraints |
|---|---|---|---|---|
| today's default | 0.068 | 2.16, 1.24 | 2.62, 1.05 | 4.22, 3.43 |
| B of 23 December | 0.218 | 2.07, 0.88 | 3.24, 0.98 | 4.33, 3.45 |
| E1 | 0.218 | 3.93, 1.61 | 6.89, 2.88 | 13.64, 7.54 |
| E2 | 0.228 | 1.35, 1.00 | 1.32, 0.68 | 2.04, 2.02 |

E1 makes more violation than today's default in every column, E2 less in the last three; but E2 is the unstable one.

**Nothing in the solver is changed.** S, W, H, P and B were not run, nor was the control of section 8. Another placement, or another reading of L1, needs a new plan.

## 11. The control becomes the candidate: criteria, 29 December 2026, before any run or code of it

Decided by the lead (D157): the free metric ends here, and nothing more is tried with it in 0.18. **The only candidate now is the control of section 8:** today's band of three layers with the interior's rate scaled by (r_i/r)³ instead of (r_i/r)¹, off unless a run file asks for it. Nothing else in the band changes: the same points, speeds, differences, and no dissipation there.

**Known when this is written.** E1 and E2 missed L1 (section 10). In the linear model the control has not been run. In the solver it held the lapse at the edge of a star on one level (section 8). On paper it leaves 1.6 and 0.8·10⁻⁵ of χ's false rate, 17 times less than the default.

**Order.** L1 first. A miss of any of its cases: stop, no code. All limits are those of section 8, unchanged; where it says "the new kind", the control is meant.

| | For the control |
|---|---|
| L1 | Linear model, power 3 in the place of 1: noise in every field, 12 and 16 points per half side, κ₁ = 0 and 0.02, to 100 crossing times. End at most 10 times the value at 10 crossing times; last quarter at most 1.2 times the third. With damping, κ₁ stands only where an equation of the interior stands, as for E1 and E2 |
| L2 | Reported: the pulse of the lapse on the sphere, and the clean quadrupole wave at 24 and 36 points, beside today's |
| S1 | It is not zero for the exact star, so in the form that is true for it: one evaluation, dissipation off, edge at 21 (spacing 1.5) and 22 (spacing 1.0): \|∂ₜχ\| at the outermost point in the middle of a face at least **10 times smaller** than the default's at the same point. Reported: the largest over the whole outermost layer, and α |
| S2, S3, S4 | as in section 8 |
| S5 | reported, as in section 8 |
| W1 | as in section 8: without the new setting no stored value moves by a bit |
| W2 | not asked: it does not reach the edge; the existing test covers the interior, which is the same |
| W3, W4 | as in section 8 |
| H1, H2 | as in section 8 |
| P1, P2, P3 | as in section 8 |
| B | as in section 8: 0 values differ |

**The far edge at spacing 1.5 is 45, not 44:** a grid has 4k + 1 points per side, and 61 points give 45. At spacing 1.0, 89 points give 44. "44" in S2 and S4 means the far edge as it can be built.
**The fluid's metric** in the star runs is this version's usual one. Section 1's numbers were made with the metric from the grid points, so they only tell the size to expect; every comparison is between runs of one version. If that feature is merged later, the star runs are repeated with it and reported.

**How the words are read, fixed now.** Central density over its value at t = 0.
- S2: the mean over the outputs with 25 ≤ t ≤ 48, less 1.
- S3, S4, *rise*: the largest value in the window less the first one there; *fall*: the first one less the smallest. Both of the control are held against a third of the rise with `"sommerfeld"` on the same grid.
- W3: root mean square of the Hamiltonian constraint in r ≤ 2.5. W4: root mean square over the sphere r = 2.5 of the error of Ψ₄, against the same reading of the exact wave on points twice as dense; the largest over the whole run and the largest for 5 ≤ t ≤ 9 must both be within the limit.
- P3, if it is needed: met if the control is nearer by the factor 1.25, missed if the default is, else "not decided", which is reported as such and not as met.

## 12. Outcome of L for the control, 29 December 2026: met in all four cases

| κ₁ | N | at 10, 50, 75, 100 crossings | end / at 10 | last quarter / third |
|---|---|---|---|---|
| 0 | 12 | 0.34, 4.9·10⁻⁶, 4.7·10⁻⁹, 9.6·10⁻¹² | 0.000 | 0.001 |
| 0 | 16 | 0.50, 3.8·10⁻⁵, 1.0·10⁻⁷, 2.7·10⁻¹⁰ | 0.000 | 0.003 |
| 0.02 | 12 | 0.17, 1.3·10⁻⁷, 2.1·10⁻¹¹, 4.6·10⁻¹² | 0.000 | 0.000 |
| 0.02 | 16 | 0.26, 1.1·10⁻⁶, 4.8·10⁻¹⁰, 1.1·10⁻¹¹ | 0.000 | 0.000 |

**The noise dies out,** by a factor of 11 to 34 every 10 crossing times, down to rounding. With the default it stays: 55 and 70 at the end on record. (Expected from section 1: with power 1 a constant offset, S = −vu/r, is left alone in the band, with power 3 it is pulled back.)

**L2, reported,** in 10⁻³ at 24 and 36 points per half side: clean quadrupole wave, violation 2.02 and 1.15 (default 2.16 and 1.24), error of curl Ã after it has left 2.48 and 0.99 (2.62 and 1.05); pulse that violates the constraints 3.03 and 2.19 (4.22 and 3.43). Pulse of the lapse on the sphere: 0.069 (0.068).


**S1, W3 and W4 are met too** (numbers in `verification/outer-edge/README.md`), and in emulation cards give the processor's bits (B). S2 to S5, H1, H2 and P wait for their runs. The key is `[boundary] fall_off`, a number from 0 to 10, 1 by default.
