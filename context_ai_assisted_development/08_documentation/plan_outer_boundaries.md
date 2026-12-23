# Outer boundaries that absorb and preserve the constraints (roadmap 7c)

Plan of 23 December 2026, branch `plan/outer-boundaries`. Nothing in the solver has been changed.
**Outcome: the recommended condition C failed its model, twice (section 10). Decided (D66): today's boundary stays, moved further out by coarse levels; steps 1–7 are not carried out.** Promised for 1.0: "absorbing
constraint-preserving outer boundaries" for the Z4c/CCZ4 trees, on the processor and the GPU with identical results.
The model problem that decides whether the recommendation stands is in [`research/outer-boundaries/`](../../research/outer-boundaries/);
its marks are section 8 here, committed before its code.

Equation numbers are those of the arXiv version named. "Sommerfeld" is the radiative condition
∂ₜu = −v[(xⁱ/r)∂ᵢu + (u − u₀)/r]; "CP" means constraint-preserving.

## 1. What the code does today

| Formulation | Condition | Where |
|---|---|---|
| Z4c, CCZ4, Z4cc, BSSN | Sommerfeld on **every** field (22 and any matter), in a band of three cells, with the NewRad correction of power 1 in run files; biased 4th-order derivatives in the two outer layers; no dissipation in the band | `solver/src/spacetime/z4c_grid.rs:831-848`; `boundary.rs:99` (plain), `:160` (NewRad); power set in `run/runner.rs:253` |
| the same on the GPU | the same operations in the same order | `gpu/src/z4c.cu:770-850` (`z4c_rhs_band`), `:1040-1190` for grids held in parts |
| Generalized harmonic, scalar–Gauss–Bonnet | Sommerfeld with speed 1 on every field, band of three cells, no NewRad; or a fixed band | `solver/src/spacetime/gh/grid.rs:531`; `gpu/src/gh.cu:326` |
| Linear code | Sommerfeld or NewRad, speed 1 | `solver/src/spacetime/linear.rs:350` |
| Refinement | only level 0 has the condition; the bands of finer boxes come from their parent | `mesh/refinement.rs:5`, `z4c_grid.rs:487` |

Three things in it are wrong in principle, by the literature of section 2:

1. **Too many conditions.** Z4c with the puncture gauge has ten incoming modes at the boundary (Hilditch et al. 2013, arXiv:1212.2901, end of
   Sec. II). We set 22 fields. γ̃ᵢⱼ and χ obey a Sommerfeld condition while Γ̃ⁱ and Ãᵢⱼ obey others: Zᵢ and the momentum constraint
   are then produced in the band.
2. **No condition preserves the constraints** (the same place, after Eq. 30).
3. **The speed of K̂ is 1.** α and K̂ form one wave of speed √2; `z4c_grid.rs:839` gives √2 to α only. Hilditch et al. use √μ_L for K̂ (Eq. 26).

### What it costs, from our own results

| Result | Number | Where |
|---|---|---|
| Star in equilibrium, spacing 0.25: largest change of ρ_c to t = 20 | half-width 12: **1.82 %** (mark 0.41 %); half-width 24: 0.13 % | `verification/soft-checks/README.md`, branch `verify/soft-checks-0.14` |
| The same, 3.5–4.9 ms, spacing 0.375 | half-width 24 still fails 5b and 5c: the drift of 3 % **is not shown to be the boundary's** | the same |
| Unstable star | half-width 6: the violation starts next to the boundary (H_rms 2.5·10⁻³ at t = 1) and turns a collapse into an expansion | `verification/unstable-star-collapse/results/README.md`, "Resolved" |
| Teukolsky wave leaving [−4, 4]³, H_rms(r ≤ 2.5)/A at t ≈ 6 | 0.28 at n = 32, 0.17 at n = 48: order 1.2 | roadmap 7c on branch `exp/cpbc-7c` |
| Head-on collision | horizon mass falls 0.5 % by t = 60, boundary suspected, not shown | guide, chapter on black holes |

### The first attempt (13 December, `exp/cpbc-7c`, not merged)

The conditions of Hilditch et al. on the cube two cells inside the edge, with the **radial** normal and extrapolated ghosts. They
hold for an outgoing wave (1.7 %, 0.76 %, 0.29 % at n = 32, 48, 64), but left 2–4 times **more** violation than today's condition, and
noise grew at the corners. Section 2.4 shows that others met the same.

## 2. Literature, read at the source

### 2.1 Conditions for Z4c

- **Ruiz, Hilditch, Bernuzzi 2011, arXiv:1010.0523.** Θ, Zᵢ, H and Mᵢ obey wave equations (Eqs. 33, 34). Conditions: (r² lᵃ∂ₐ)ᴸ Θ = 0 and the
  same for Zᵢ (Eq. 60), and four gauge and two radiative conditions (Eqs. 61–64). *Proved*: the constraint subsystem is boundary-stable, on a smooth boundary, with frozen
  coefficients (Sec. IV A). *Not proved*: the whole system with the puncture gauge (Sec. VI). L = 0 is a Dirichlet
  condition: it preserves but reflects everything, the runs crash (Sec. V B). L = 1 absorbs like Sommerfeld (Fig. 4, R of Eq. 103).
  Tests in spherical symmetry only, r_out = 20: the reflections converge at 4th order against 1st for Sommerfeld (Sec. V B); for a star the distance to the
  reference falls by 2 to 4 orders of magnitude (Sec. V C), and with Sommerfeld ρ_c takes a kick when the signal arrives, which does not converge away (Fig. 1):
  **our failed check, published in 2010**. The spherical equations: C3–C6. They tried larger constraint damping as a cure: ineffective (Sec. V C).
- **Hilditch et al. 2013, arXiv:1212.2901.** The three-dimensional form: Eqs. 17, 20–25 (Ψ₀ = 0 in Eq. 25). α, βⁱ, χ, γ̃ᵢⱼ follow the bulk equations at the
  boundary; only K̂, Γ̃ⁱ, Θ, Ãᵢⱼ get conditions (Sec. III). Boundary on **spherical patches**. Puncture, r_out = 58.5 M, t = 75 M: the
  incoming violation is "roughly three times smaller" than with Sommerfeld and converges, Sommerfeld's does not (Fig. 1). Star: Fig. 3. The authors
  say of the cube: "our early (and incomplete) experiments with the new Z4c boundary conditions failed for a cubical outer
  boundary" (Appendix on shells); a cube scatters what it reflects, a sphere focuses it.

### 2.2 Conditions for the generalized harmonic form

- **Lindblom et al. 2006, gr-qc/0512093, Sec. 4** ("Boundary Conditions"): the incoming modes of the constraints fix part of the incoming main fields;
  imposed by replacing the normal derivative of the incoming fields (their method after Bjørhus). Spherical boundary, spectral.
- **Rinne, Lindblom, Scheel 2007, arXiv:0704.0782**: eight treatments, one test. Sommerfeld (Eq. 29) and frozen fields leave violations
  that do not converge (Sec. 6). A sponge does not converge either (Sec. 4.2). Error in Ψ₄: only about 10⁻⁵ with Sommerfeld in their test
  (λ/R ≈ 0.1; binaries have ≳ 0.5): **the waves suffer least, the constraints and slow drifts most**.
- **Buchman, Sarbach 2006, gr-qc/0608051**: ∂ₜΨ₀ = 0 on a sphere reflects a quadrupole wave by (3/2)(kR)⁻⁴ (their Eq. 89, quoted in arXiv:0704.0782, Sec. 5.2).
- **Kreiss, Winicour 2006, gr-qc/0602051; Kreiss et al. 2009, arXiv:0807.3207**: Sommerfeld-type conditions that preserve the harmonic
  constraints, strongly well-posed, for a smooth boundary.
- **Seiler, Szilágyi, Pollney, Rezzolla 2008, arXiv:0802.3341**: these conditions **on a cube**, 4th-order differences with summation by parts (SBP) and penalties
  (Eqs. 24, 26–29), Brill wave and noise tests. With Sommerfeld C⁰ stays at its initial size and the noise test is unstable; with the penalties
  it falls exponentially, most with the CP version (Sec. 5.3). Order 2 at the boundary. This is the published path for our GH code.

### 2.3 Sommerfeld

Alcubierre et al. 2003, gr-qc/0206072, Sec. on the outer boundary: f = f₀ + u(r − vt)/r + h(t)/rⁿ, the source of NewRad. Exact for a
monopole wave with the origin in the centre. Its reflection of low multipoles is small when kR ≫ 1; its real fault for Einstein's equations is point 2 of section 1.

### 2.4 Edges and corners

- **Bona et al. 2005, gr-qc/0411110** (Z4): CP conditions on one face are stable; "instabilities appear" when all faces have them; maximally dissipative conditions are stable
  with corners. They call CP conditions at corners "still a unsolved issue": a corner has no unique normal.
- **Bona, Bona-Casas 2010, arXiv:1003.3328, Sec. IV** (Z4): two findings that we use. (i) A strength parameter a: a = 1 stops the incoming
  constraint mode, a = 2 turns it around. **a = 2 is unstable once edges are present** (Figs. 1, 3, 5), a = 1 stable. (ii) With tangential
  derivatives taken one layer inside, no corner point is needed and noise decays without dissipation (Figs. 4, 5). First order at the boundary.
- For linear waves with maximally dissipative conditions, SBP operators with a diagonal norm and penalties summed over the faces give an
  energy estimate with edges and corners: Sarbach, Tiglio 2012, arXiv:1203.6443, section on penalties. **Not available for Z4c with the puncture gauge**, which is not symmetric hyperbolic (arXiv:1212.2901, Sec. III).

**Proved**: smooth boundary, constraint subsystem (Z4c); smooth boundary, whole system (GH). **Only tested**: Z4c with the puncture gauge; the GH cube; Z4 on the cube.
**Reported to fail**: Hilditch et al.'s conditions for Z4c on a cube, by them and by us. We found no paper with CP conditions for Z4c or CCZ4 on a cube.

### 2.5 What others run on Cartesian boxes and GPUs

- GR-Athena++, arXiv:2101.08289: Sommerfeld on K̂, Γ̃, Θ, Ã only, the rest from the bulk, "not optimal, as it is not constraint-preserving".
- GRACE (GPU, 2026), arXiv:2607.09854, Sec. on outer boundaries: Sommerfeld, speed √2 for α **and K̂**, second order.
- AthenaK (GPU), arXiv:2409.10383: the paper does not describe its outer condition.
- Everyone moves the boundary far out by cheap coarse levels. We found no GPU code with CP conditions on a Cartesian box.

## 3. Options

| | Option | For | Against |
|---|---|---|---|
| A | Keep Sommerfeld, add coarse levels | No code. A level of n³ points at half the time steps doubles the distance; a level-0 step costs 1/2ˡ of a level-l step | Delays the signal, does not remove it; the ADM mass and long runs still see it. Not what we promise |
| B | GR-Athena++'s subset: Sommerfeld only on K̂, Γ̃, Θ, Ã; speed √2 for K̂ | Few lines, ten conditions for ten modes | Not CP |
| **C** | **B, with the conditions on Ã's three normal components replaced by absorbing conditions for Zᵢ, strength a = 1, summed over the faces at edges (section 4)** | CP; only one term is new; one formula for faces, edges and corners; also for CCZ4 | No proof for the whole system; new on a cube |
| D | Hilditch et al. with ghosts, on the cube | Published equations | Failed twice (2.4) |
| E | Hilditch et al. on a sphere: patches, or a stair-stepped sphere in the cube | The published case | Patches are a new grid type with interpolation, on the GPU and across cards; a stair-stepped boundary has edges everywhere |
| F | Sponge, hyperboloidal layer | Smooth, no conditions at the edge | A sponge does not converge (2.2); a layer changes the slicing of all measurements |

**Recommendation: C, if it passes the model of section 8; A is the practice for production runs meanwhile, and the bar that C has to beat in cost.** B is a by-product.

Why C may work where D failed. With s the face's normal, let Q = Ã_ss − ⅔K̂ − ⅓Θ. In the linear system, normal derivatives only:
∂ₜQ = ∂_sZ_s and ∂ₜZ_s = ∂_sQ; likewise ∂ₜÃ_sA = ∂_sZ_A, ∂ₜZ_A = ∂_sÃ_sA. So the incoming constraint modes are Q + Z_s and Ã_sA + Z_A. Stopping them (a = 1) needs the coefficient 1
in front of the condition for **both**. Eq. 22 of Hilditch et al. has "2D̃ⁱÃ_is": strength 2 for the ss part, which is a = 2, the
choice that Bona and Bona-Casas saw go unstable with edges. And our first attempt took the radial normal, which on a face is not the direction in which the modes enter.
This is a derivation of ours, not a published result: the model must show it.

## 4. The equations to discretise

Boundary: the outermost layer of points of level 0 (not a band). Bulk equations at every point, the boundary included, with one-sided
differences near it. Then, on the boundary layer, with n = x/r (radial), s the face's outward normal, v = α√χ:

1. α, βⁱ, χ, γ̃ᵢⱼ: bulk.
2. K̂: ∂ₜK̂ = −√(2/α) · v (∂_nK̂ + K̂/r) + βⁱ∂ᵢK̂ (1+log; harmonic slicing: speed v).
3. Γ̃ⁱ: ∂ₜΓ̃ⁱ = −(∂_nΓ̃ⁱ + Γ̃ⁱ/r), as today. A gauge condition: the constraints do not depend on it.
4. Θ: ∂ₜΘ = −v(∂_nΘ + Θ/r) + βⁱ∂ᵢΘ. This is Eq. 60 of Ruiz et al. with L = 1, and stops the mode (Θ, ½Γ̃_s + ∂_sχ).
5. Ã. With Z_i = ½γ̃ᵢⱼ(Γ̃ʲ − Γ̃_dʲ), the residual of "Zᵢ leaves along the radius" is

   Cᵢ = (∂ₜZᵢ)_bulk/α − βᵏ∂ₖZᵢ/α + √χ(∂_nZᵢ + Zᵢ/r), where (∂ₜZᵢ)_bulk/α = M̃ᵢ + ∂ᵢΘ − κ₁Zᵢ + (shift terms; zero when Z = 0).

   - the three normal components: ∂ₜÃᵢⱼ = bulk − α√χ/n_s · [sᵢCⱼ + sⱼCᵢ − ½(γ̃ᵢⱼ + sᵢsⱼ)C_s];
   - the two transverse trace-free components: Sommerfeld (C1, as today) or Ψ₀ = 0, Eq. 25 of Hilditch et al. (C2).

   The bracket has zero trace, gives −C_s in ss and −C_A in sA. The factor 1/n_s makes the condition along the radius stop the mode that enters
   along s. For a solution of Einstein's equations C = 0, so the term is only of the size of the truncation error.
6. Matter fields: as today.

**Edges and corners.** The bracket summed over the 2 or 3 faces. Contracted with C and S = Σs, the sum is
½(C·S)² + m|C|² − ½ΣC_f² ≥ (m − ½)|C|² > 0 on m faces (weights 1/n_s aside): on every kind of boundary point the correction lowers C. For the transverse
components an edge has two overlapping sets; three rules are open, and the model's stability scan, not its accuracy, picks one:
(e1) the sum of both faces' replacements; (e2) their mean; (e3) Sommerfeld for the whole of Ã plus the constraint correction.

**Order.** 4th-order inside; SBP operators of order 4 inside and 2 in four boundary layers (diagonal norm), narrow second derivative. Expected
global order 3 or more. Alternative if the scan refuses them: biased 4th-order stencils.

**Dissipation.** Kreiss–Oliger with the SBP form near the boundary (−σ/64h · H⁻¹D₃ᵀD₃), so that the boundary points are damped too; today the band has none.

**CCZ4, Z4cc.** Same principal part: 1–5 hold with each scheme's own bulk terms. **BSSN** has no Θ and a mode of speed zero; it keeps
today's condition (its CP conditions: Núñez, Sarbach 2010, arXiv:0910.5763).

**Refinement.** The condition acts on level 0 only and reads at most 6 points inwards. A finer box must stay that far from the edge; the tree's check
must refuse otherwise. Restriction and prolongation are unchanged.

**Generalized harmonic**: a separate later step, with the conditions and penalties of Seiler et al., published for the cube.

## 5. Processor and GPU equal; many cards

One function for a boundary point (22 fields, the point's derivatives, the set of faces in the order −x, +x, −y, +y, −z, +z), written
with the same operations in the same order in Rust and in device code, as the bulk. No sums over the grid, so no order of summation to fix. The boundary points are a list, a kernel
of its own after the bulk one. NewRad's reach for "the nearest interior point" goes, which simplifies grids held in parts and cut across cards: the condition reads
the 4–6 points inwards and the usual halo sideways. Test: 0 values differ, one grid, out of core, two and four cards.

**Cost.** For n = 129 the band is 13.3 % of the points today, the new layer 4.6 %, at about the bulk's price per point plus the condition. Estimate: no change
of a run's time beyond 1 % of level 0's, and level 0 is a small part of a tree. To be measured.

## 6. Validation in the solver, marks fixed now

| | Test | Mark | Source of the mark |
|---|---|---|---|
| V1 | Teukolsky wave, A = 10⁻⁶, box [−4, 4]³, n = 32, 48, 64, H_rms(r ≤ 2.5)/A, largest value for 5 ≤ t ≤ 9 | ≤ 0.06 at n = 48 (today 0.17); order ≥ 2 between 48 and 64 | our numbers of 13 December, and the claim of convergence |
| V2 | Noise 10⁻¹⁰ on flat space, 33³, to t = 1000 | maximum of every field at the end ≤ its value at t = 20 | the first attempt failed here |
| V3 | **Published**: puncture, boundary at 58.5 M, H on the axis outside 30 M at t = 75 M | at least 3 times smaller than today's condition at the same spacing; order ≥ 2 | Hilditch et al. 2013, Fig. 1 and text of Sec. IV A |
| V4 | **Published**: star in equilibrium, **half-width 12**, spacing 0.25, change of ρ_c to t = 20 | ≤ 0.41 % (today 1.82 %; half-width 24: 0.13 %) | mark 5a of the soft checks; Ruiz et al. 2011, Fig. 1 |
| V5 | Ψ₄ of V1's wave | error ≤ 1.2 times today's | the condition must not cost waves |
| V6 | Processor against GPU, all schemes, out of core, cuts | 0 values differ | our rule |

V3's published boundary is a sphere, ours a cube; only the ratio is compared. Checks 5b and 5c are run but have no mark here: their drift is not known to be the boundary's.

## 7. Steps, time, stopping rules, risks

Working hours of a coding helper, without the computing time. Basis: the first attempt (990 lines, conditions, tests, five variants) took about 3 hours
on 13 December by the roadmap's log; the other rows are scaled from it by eye.

| Step | Content | Hours |
|---|---|---|
| 0 | The model of section 8 | 3 |
| 1 | K̂'s speed √2 in today's band (B's cheap part): own commit, goldens change, "Breaking" | 1 |
| 2 | One-sided operators and dissipation on level 0's faces, processor; tests of order | 2 |
| 3 | The condition, processor; key `[grid] boundary = "constraint-preserving"`; V1, V2, V5 | 3 |
| 4 | GPU, out of core, V6 | 3 |
| 5 | V3 and V4 (4090: V4 about 10 minutes, by the soft checks' run in the larger box; V3 not estimated) | 1 |
| 6 | Cuts across cards | 2 |
| 7 | Guide, changelog, verification page, the decision on the default | 1 |
| later | Generalized harmonic, after Seiler et al. | 6 |

**Stopping rules.** The model fails its mark on stability or on constraints: step 3 is not started; one further round of the model with other edge treatments, at most
3 hours; then option A is what 1.0 documents, and the promise is brought back to the Author. V1 or V2 fail after 3 hours of work on step 3: the same.
The new boundary becomes the default only if V1–V6 all pass.

**Risks.** (1) No proof for Z4c with the puncture gauge: long nonlinear runs may show slow growth that the model does not. (2) Static fields that
fall off as 1/r²: at half-width 12 the terms (M/r)² are not small and only NewRad treats them today; the metric now follows the bulk equations, which helps, but K̂ and Γ̃ keep a plain
Sommerfeld condition. (3) The corner of a cube sees waves at 55° to its faces: condition C2 then reflects more than on a sphere. (4) The star's kick may
come partly from the gauge, which C changes little: V4 decides.

## 8. The model problem: predictions and marks, committed before the code

Z4c linearised about flat space (1+log lapse, Γ-driver ¾ with η = 2, no constraint damping), the solver's 4th-order differences and RK4 with Δt = h/4, dissipation 0.1.
Processor, at most two threads. Two parts:

- **Sphere**: the radial reduction, r_out = 20, the case of Ruiz et al. A known answer: it checks the model itself.
- **Cube**: three dimensions, one octant by symmetry, half-width L = 6. Edges and corners included. This decides.

Conditions compared: *today* (section 1, NewRad 1), *B*, *C1* (the recommendation), *C2*, and *D* (Hilditch et al., radial normal, a = 2) as a control that should fail.
Reference: the same spacing with the boundary too far away to matter.

**Order of work.** First a stability scan with noise only; it may choose among e1, e2, e3 and the two stencil families for C1. Then the choice is frozen by a
commit, and only then are the runs below made, once.

| | Question | Measure | Mark for C1 | Predicted |
|---|---|---|---|---|
| S1 | Sphere, violating pulse in χ (Gaussian, σ = 1): is it absorbed? | largest ‖C‖ of Eqs. 100, 101 inside r ≤ 16 for 26 ≤ t ≤ 40, h ≈ 0.1 | smaller than today's | 3 times smaller |
| S2 | Do its reflections converge? | self-convergence of the same norm's field, h ≈ 0.2, 0.1, 0.05 | order ≥ 3 | 3.5; today's 1–2 |
| K1 | Cube, noise in every field, N = 12, 16, 24 points per half side, to t = 100 L | largest value of any field | at the end ≤ 10 times the value at t = 10 L, and last quarter ≤ 1.2 times the third | stable; D grows |
| K2 | Cube, quadrupole wave that satisfies the constraints (TT data in Ã, σ = 1) | largest rms of (H, M, Θ, Z) in r ≤ 4 for t ≤ 20 | ≤ 1/5 of today's at N = 48, **and** order ≥ 2 between N = 36 and 48 | 1/20; today's order below 1 |
| K3 | The same wave: does more radiation come back? | rms of curl Ã minus the reference's, r ≤ 4, largest for 8 ≤ t ≤ 20 | ≤ 1.2 times today's | equal within 20 % |
| K4 | Cube, violating pulse in χ | largest rms of (H, M, Θ, Z) in r ≤ 4 for 12 ≤ t ≤ 20 | ≤ today's | half |

**Verdict.** K1 and K2 decide. Either fails: C is not recommended as it stands. K3 or K4 fails: C needs C2 or a change, said plainly. S1 and S2 fail: the model or the condition is wrong
before edges enter. No mark is moved afterwards; variants tried after a failure are reported as such.

The model does not test: curved backgrounds, the shift's advection, refinement, long runs with a mass, the GPU. V1–V6 do.

## 9. The second round, committed before its accuracy runs (23 December 2026)

**The first round failed.** The stability scan refused C1 with all three edge rules and both stencil families: noise grows by eight or more orders of magnitude within ten
crossings (`research/outer-boundaries/README.md`). So K1 is failed, and by section 8 C is not recommended as it stands. The control D fails too, as predicted; B and today's
condition do not blow up. Eigenvalues of one flat face (`tools/face.py`) show that C1 grows **on a face already**, for waves along the face of about 3 to 6 cells.

What the one further round (allowed by section 7) found by noise and eigenvalues alone, no accuracy looked at:

- **C3** (Z leaves along the face's own normal, a = 1, the bulk's narrow second derivatives in C, and Ψ₀ = 0 along the same normal) is stable on a face at every wave number tried.
- C3 is unstable as soon as edges are included, for five edge rules: the growing mode sits on the edges. The mildest is **e5**: CP conditions on the faces, the radiative B on edges and
  corners. Its noise still grows slowly. Stronger dissipation near the edges does not cure it.

Two things are judged now, with the marks K1–K4 of section 8 **unchanged**:

- **C3e5**, SBP operators: the best CP condition of the round. K1 is expected to fail; K2 tells what CP conditions would be worth on a cube if they were stable.
- **BL**, a new and simpler proposal: condition **B**, and in the outer third of level 0's half-width the constraint damping κ₁ rises smoothly (3ξ² − 2ξ³ of the distance, by max|xᵢ|) from its normal value to κ_b. Damping
  terms are proportional to Θ and Zᵢ: a solution of Einstein's equations does not feel them, unlike a sponge, so waves are not reflected, while a violation made at the boundary
  has to cross the layer. No new stencils, no edges, terms that processor and GPU already have. Not constraint-**preserving** in the strict sense: the boundary still makes violations.
  In the model κ_b = 3, width 2, and κ₁ = 0 inside r ≤ 4: chosen now, not to be tuned. Caveat from the literature: Ruiz et al. found that damping hardly acts on long waves, and
  Hilditch et al. that κ₁ > 0.1/M everywhere disturbs the late dynamics; here it is confined to the vacuum near the edge.

| | C3e5 predicted | BL predicted |
|---|---|---|
| K1 | fails | passes |
| K2, ratio to today at N = 48 | 1/20 | 1/8 |
| K2, order | 2 or more | **fails**: the violation made at the boundary does not go to zero with the spacing, its order stays below 1 |
| K3 | equal within 20 % | equal within 20 % |
| K4 | half of today's | a tenth |

If BL passes everything but K2's order, it is an improvement to offer as "absorbing, constraint-damping", not the promised "constraint-preserving".

**Correction before the cube's accuracy runs, after a first look at the sphere.** The model's "today" had by mistake the SBP operators in its band; the solver has
biased 4th-order ones (section 1). With them today's condition reflects a hundred times less of the violating pulse on the sphere (0.0027 instead of 0.31 at h = 0.1), and less than every other condition tried.
The judged baseline is the correct one. BL is run with the solver's own stencils ("no new stencils") and, for information, with SBP. No mark changes. The predictions above were made before this was known.

## 10. Outcome (23 December 2026)

**C is not recommended: it is unstable on a cube, in every form tried.** By the stopping rule of section 7, option A (more coarse levels) is the practice, and the promise for 1.0
went back to the Author, who chose it (below). No solver step has been started. Data: [`research/outer-boundaries/`](../../research/outer-boundaries/).

### The marks

| | C1 (first round) | C3e5 (second) | BL (second) | Today's, for comparison |
|---|---|---|---|---|
| S1, violating pulse on the sphere, h ≈ 0.1 | **missed**: 0.103 with SBP, 0.0062 with biased stencils | not judged | not judged | 0.0027 |
| S2, order ≥ 3 | **missed** with SBP (1.3); met with biased stencils (3.1) | not judged | not judged | 3.1 |
| K1, noise to 100 L | **missed**: blows up within 11 L | **missed**: stopped at 32 L (N = 12), 18 L (N = 16) | **missed**: 2 L, 1 L | passes: 39 → 55 (N = 12), 47 → 70 (N = 16) |
| K2, constraints of a clean wave | not run | at N = 24, 36: 0.00425, 0.00180, that is 2.0 and 1.4 times **worse** than today's, order 2.1 | 0.0225 at N = 24, stopped at t = 13; N = 36 stopped at t = 10.4 | 0.00216, 0.00124 (N = 24, 36) |
| K3, radiation coming back | not run | 0.00719, 0.00319: **missed**, 2.7 and 3.1 times today's | **missed**: 0.108 at N = 24, blowing up | 0.00262, 0.00105 |
| K4, violating pulse | not run | 0.00712, 0.00386: **missed**, 1.7 and 1.1 times today's | **missed**: 0.064 at N = 24; N = 36 stopped before t = 12 | 0.00422, 0.00343 |

**Left out, since K1 had already decided**: every run at N = 48 (so K2's mark, set at N = 48 and between 36 and 48, is not measured for anything, today's condition included)
and K1 at N = 24. C1 never reached a frozen choice.

### The predictions that were wrong

- C1 stable: wrong. Its own argument (section 3) covers normal incidence only. **It grows on a single flat face already**, for waves along the face of about 3 to 6 cells. Edges are not the only cause.
- C1 three times better than today's on the sphere's violating pulse: wrong, two times worse at best at h ≈ 0.1. The first comparison said "three times better" only because the
  model's "today" had the wrong stencils (section 9).
- BL stable: wrong. Uniform damping is neutral in empty space (`plane_wave.py`), so the growth needs the boundary. Leaving the damping out **on the boundary points** removes the fast
  blow-up (`stability_scans.txt`), but the violating pulse then leaves a remainder: today's condition with such a layer has K4 = 0.054, 13 times worse than without, for K2 = 0.00161, a quarter better (N = 24). Not a way out.
- Today's order below 1 on the clean wave: 1.3 between N = 24 and 36; between 36 and 48 not measured.

### What the model shows besides (no marks)

1. **In one dimension a constraint-preserving condition does what it promises.** A pulse in the lapse, which has no violation, hits the sphere's boundary; the largest violation
   it makes is 0.069, 0.068, 0.068 with today's condition (h ≈ 0.2, 0.1, 0.05: it does not converge away) and 0.047, 0.0068, 0.00067 with C1 (biased stencils in both): a hundred times less at the finest spacing. The
   obstacle is the cube, not the idea. The lapse that comes back is larger with C1 (5·10⁻⁴ against 9·10⁻⁵).
2. **C3 is stable on one flat face** at every wave number tried (`face_scan.txt`), with Ψ₀ = 0 for the transverse parts; its growing mode sits on the edges (`where.py`). Five edge
   rules, a chamfer normal (C4) and up to 20 times the dissipation did not cure that.
3. **Today's condition is better than its reputation, in this model.** B, the choice of GR-Athena++, is mixed: on the clean wave its violation is
   0.00207, 0.00088 at N = 24, 36 (today 0.00216, 0.00124), but on the lapse pulse it is three times larger (0.216 against 0.068), and with the solver's biased stencils its noise keeps growing
   over 100 L (33 → 222 at N = 12, 31 → 608 at N = 16), which misses K1. Not worth taking as it is.
4. K̂'s speed √2 in today's band changes little: violation 0.069 instead of 0.068, returned lapse 5.1·10⁻⁵ instead of 8.9·10⁻⁵ at the finest spacing. No case for a breaking change by itself.
5. **Constraint damping must not act on boundary points that follow the bulk equations.** Today's band does not use it there, so the solver is safe.

### The decision (D66, the Author, 23 December 2026): choice 1

Today's boundary (Sommerfeld) stays for 1.0, moved further out by coarse levels, with a measured rule in the guide for how far (section 11). "Constraint-preserving" leaves the promises for 1.0. A spherical boundary (choice 2)
may be looked at after 1.0 if somebody needs it. Still open for the rule: the four runs of section 11 and, from their marks, the guide's paragraph.

### The choices as they were put to the Author

| | Choice | Consequence |
|---|---|---|
| **1 (recommended)** | 1.0 documents option A: Sommerfeld with the boundary moved out by coarse levels, and a measured rule for how far. "Constraint-preserving" is taken out of the 1.0 promise | No solver change. The rule is not there yet: section 11 says what the data carry and which runs would give it. (A star at half-width 24 meets mark 5a, but only because its boundary's signal has not arrived by t = 20) |
| 2 | Option E: a spherical boundary, where the conditions are published and tested | A new grid type on both processors and across cards; not estimated, much larger than section 7 |
| 3 | The generalized harmonic form first, after Seiler et al., published for the cube | 6 hours by section 7, unverified; does nothing for the Z4c trees or stars |
| 4 | More research on edges for C3: energy estimates or penalty terms instead of replaced equations | Open-ended; nothing here says that it will succeed |

The model says nothing of curved backgrounds, matter, refinement, long runs with a mass, or the GPU; nothing was run on a card.

## 11. How far away should the boundary be? (option A, from existing data)

23 December 2026. Nothing new was computed for this section; four small run files are prepared, not run. L is the half-width of the coarsest level.

### What the data show

| Data | Boundaries compared | What changed |
|---|---|---|
| **Star in equilibrium**, spacing 0.375 (check 5 and its second judgement) | L = 12, 24 | the disturbance ("kick") of ρ_c when the boundary's signal reaches the centre: **6.3 %, 0.61 %**; it arrives at t = 16.5 (1.4 L), 34.5 (1.4 L) |
| The same, largest change of ρ_c to 4.9 ms | L = 12, 24 | 9.5 %, 4.3 %: the second includes a drift of unknown cause |
| The same star, spacing 0.5 | L = 12, 24, to t = 21.5, 25 | equal to 0.013 % of ρ_c until t = 16, then 5.2 % apart by 21.5; the larger box ends before its own signal arrives |
| Unstable star, spacing 0.25 | L = 6, 12 | the same inward push expands at 6 and collapses at 12; at 12 and 24 the migration has the same course, but 27 % and 11 % of the rest mass leave |
| Light pattern, mass on a sphere of radius 9.5 | L = 11, 15 | with L = 15 constant to 0.04 % until t = 5.5 = 15 − 9.5, then off by 1.5 % at t = 6 |
| Head-on collision, energy at r = 10 | L = 40, 72 | 1.068, 1.067·10⁻³: no difference that matters. At L = 16 the wave could not be used at all |
| Binary R1, peak of Ψ₄ at r = 30 | L = 80, 96 | 200.7, 200.6 M: nothing seen, but the finest boxes changed too |
| The linear model (section 8) | one distance only: sphere 20, cube 6 | nothing on distance |

**Mark 5a says less than it seems.** It ends at t = 20, and with L = 24 the boundary's signal arrives at t = 34.5. So 0.13 % is the star without a boundary, not the boundary's remaining error at L = 24.

### What they carry, and what not

1. **Time, well enough to use: the region within r of the centre is free of the boundary until about t = L − r.** That is the speed of light; the light pattern fits it, and the star's centre was reached later (1.4 L). The lapse moves
   at √2 times that speed, so a gauge effect can in principle come earlier, at 0.7 (L − r); none was seen. This holds because the signal starts at the boundary **at t = 0**: fields that do not match the condition exactly make it at once, without waiting for a wave to come out.
2. **Size, not a rule yet: one doubling lowered the star's first kick tenfold** (6.3 → 0.61 %, as if ∝ L⁻³·⁴). Two distances give an exponent but cannot test it, for one star at one spacing.
   Nor is the first kick everything: with L = 24 a larger change of 1.5 % follows at t = 71, whose cause is not known.
3. **Nothing on whether an added coarse level is as good as true distance.** Every comparison above of stars used one grid. A level boundary could disturb the star itself.
4. **For binaries: no dependence seen, and no test that would have found a small one.**

### What one more coarse level costs

`roemer check` (a build of 0.14's branch, 23 December, 05:16) on the real run files and on the same with one coarser level outside. The work is the number of point updates per unit of time, counted by hand from the levels: **not** a measured time.

| Run file | L | Memory | Work |
|---|---|---|---|
| Binary `binary_r1.toml`, 7 levels | 80 → 160 | 4.23 → 5.08 GB (+20 %) | +0.9 % |
| Merger `bns_g2_45km_n64.toml`, 7 levels | 1056 → 2112 | on the card 12.65 → 14.58 GB at the start (+15 %) | +0.6 % |
| Star `star_box24_h0375.toml`, one grid of 129³ | 24 → 48, a level of 129³ around it | spacetime 3.40 → 6.80 GB, and 4.60 GB for the fluid on levels; 11.2 GB on the card | +50 % |
| | 24 → 96, two levels | 17.1 GB on the card | +75 % |
| | 24 → 48, as one grid of 257³ | 26.9 GB: more than a card of 24 GB | 8 times |

- **For a binary or a merger distance is nearly free in time; it costs a sixth to a fifth more memory per doubling.** For a star on one grid the first level costs half the run's time again.
- **The shift's damping sets the limit**: η times the coarsest time step must be at most 2. R1 with one more level is exactly at the limit with the default η = 2; the merger is **refused** with its η = 0.25 and needs η ≤ 0.167.
  A smaller η changes the coordinates everywhere, so two runs with different η do not compare boundaries only.

### Draft for the guide (not in the guide yet; the bracket waits for the runs)

> **How far away the outer boundary should be.** The radiative boundary is not exact: it lets most of a wave out, but it also makes a small disturbance of its own, from the first step on. That disturbance runs
> inwards at about the speed of light. So anything within a radius r of the centre is free of it until about t = L − r, where L is the half-width of the coarsest level. (Changes of the lapse can travel √2 times faster.)
>
> If you can, choose L larger than the end time plus the radius you measure at. Every coarser level outside doubles L. For a binary with seven levels it costs about 1 % more work and a fifth more memory; for a single star on one
> grid, about half as much work again. `roemer check` prints the memory. It refuses the file if η times the coarsest time step exceeds 2: then lower `[gauge] eta`, and use the same value in every run you compare.
>
> If the run must last longer than that, test the distance: repeat it with one more coarse level and compare. As an example, the star of the check "star in equilibrium" was disturbed by 6 % of its central density with the boundary
> at 12 (1.5 stellar radii) and by 0.6 % at 24. [How this goes on at larger distances, and whether an added coarse level does as well as a larger grid: to be filled in from `research/outer-boundaries/results/distance.json`.]

### The runs that would carry a rule: prepared, not run

One question, two decisive runs: does the kick keep falling when L doubles again, and is a coarse level as good as true distance? Spacing 0.5, because L = 48 then fits on one card as one grid (193³, 11.4 GB). The two
short ones only complete the old series at 12 and 24, which ended too early. In `research/outer-boundaries/runs/`:

| File | L | To t | Points |
|---|---|---|---|
| **`star_box48.toml`** | 48, one grid | 120 | 193³ |
| **`star_box48_level.toml`** | 48, the grid of 24 with a coarse level around it | 120 | 2 × 97³ |
| `star_box24.toml` | 24 | 60 | 97³ |
| `star_box12.toml` | 12 | 30 | 49³ |

Time on the RTX 4090: about 23 minutes for `star_box48` (960 steps; the migration run of 13 December took 1.46 s per step with the same 193³ points), about 3 for `star_box24`, seconds for `star_box12`; `star_box48_level` has no measured basis.

**Kick**: largest |ρ_c − level|/ρ_c(0) for 1.3 L < t ≤ 2.2 L; level: the mean over 1.15 L ≤ t ≤ 1.3 L. Judge: `tools/judge_distance.py --judge`, tried on the two runs at spacing 0.375 (6.26 %, 0.61 %).

| | Mark, fixed now | Predicted |
|---|---|---|
| D1 | kick(12)/kick(24) ≥ 4: the finding does not depend on the spacing | about 10 |
| D2 | **kick(24)/kick(48) ≥ 4** | about 10, that is 0.06 % |
| D3 | the disturbance at L = 48 does not arrive before 1.3 L | 1.4–1.5 L |
| D4 | **with the coarse level: kick ≤ the larger of 1.5 × kick(48) and 0.05 %**, and the two runs at 48 within 0.05 % of each other to t = 55 | met; the level's boundary is the risk |

If D1 and D2 are met, the guide may say "at least four times less per doubling, for a star"; the exponent itself is not to be quoted from three points. If D4 is met, it may say "and a coarse level does it". If D2 fails, only the time rule (point 1) goes into the guide.
**Stop**: none needed, the runs are short; `star_box48_level` first, since it is the cheaper one and its fluid must stay finite. A rule for binaries needs R1 at L = 80 and 160 with everything else equal: the same η fits both, but it is not cheap and not prepared.
