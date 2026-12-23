# Outer boundaries that absorb and preserve the constraints (roadmap 7c)

Plan of 23 December 2026, branch `plan/outer-boundaries`. Nothing in the solver has been changed. Promised for 1.0: "absorbing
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
