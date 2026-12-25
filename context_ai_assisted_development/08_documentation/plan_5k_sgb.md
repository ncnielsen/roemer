# Plan for 5k: scalar–Gauss–Bonnet gravity in modified harmonic gauge (0.11, branch feat/sgb)

19 Dec 2026, iconia session. Sources read: East & Ripley 2021 (arXiv:2011.03547, "ER"), and feat/gh-excision at 4bf8f10
(intermediate). Code starts when the coordination file says that branch is done; feat/gh-excision is then merged in here.
Still to read: Kovács & Reall 2020 (arXiv:2003.08398), for the conditions on the auxiliary metrics.

## Theory and equations

Shift-symmetric theory first: V = α = 0, β(φ) = λφ (ER Eq. 5; λ has dimension length²). General β(φ) costs only β′ and β″
at a point, so the kernel takes them as inputs. In ER's normalization (no factor 8π in front of the scalar):

- □φ + β′𝒢 = 0 (ER Eq. 7); the trace-reversed tensor equation with the constraint terms (ER Eqs. 9–10).
- C^c = H^c + g̃^ab Γ^c_ab (Eq. 1); g̃^ab = g^ab − Ã n^a n^b, ĝ^ab = g^ab − Â n^a n^b (Eq. 12), default (Ã, Â) = (0.2, 0.4),
  κ = −1/M, ρ = 0 (the GH branch's γ₀ = −κ).
- Evolved: the GH branch's 24 fields plus φ and ∂_tφ = 26. ER evolve the same variables (Sec. III A).

## The kernel

The equations are linear in the 11 unknowns (∂_t²g_ab, ∂_t²φ): no products of them occur (ER App. A c, App. B). Each point
solves the 11 × 11 system of ER Eq. 11 by Gaussian elimination with partial pivoting.

- The matrix and the source are assembled from Riemann split as R = R₀ + R₁[∂_t²g] and the analytic blocks
  ER A9, A23–A25, A28–A29, with the double dual of Riemann in place of the generalized Kronecker deltas.
- Independent check: the residual itself, evaluated with the unknowns zero and with each unit vector, gives the same matrix by
  differences. It shares no algebra with the analytic blocks, so a wrong sign or factor shows.
- λ = 0 with Ã = Â = 0 must reproduce `gh::equations::rhs_point` to round-off.

New code in new files (D29): `solver/src/sgb/{equations,linear,grid,data,tests}.rs`, `gpu/src/sgb.{cu,rs}`. Needed from the
GH branch: its stencils, excision and refill, refinement tree and Kerr–Schild data, with the field count as a parameter (`NF`
is a constant of 24 there). **Question for the laptop helper: can grid and tree take the point kernel and the field count
generically?** Otherwise both are copied.

## Risks

- Excision: the theory can turn elliptic just inside the horizon. ER shrink the excision ellipsoid by 15–25 % and need smaller
  buffers as λ grows (Sec. III C). Refilled points need second-order extrapolation or better; the GH branch uses cubic.
- The scalar overshoots its final value while it grows, so λ near the static limit fails although the end state exists
  (ER Sec. IV B). λ/M² = 0.07 works at a₀ ≤ 0.9 in the paper.
- The GH branch's radiative outer boundary replaces ER's compactified domain. The scalar falls off as 1/r, so the boundary
  radius needs its own check.

## Tests with known answers (D30)

| test | answer |
|---|---|
| S1 matrix | analytic blocks = differences of the residual, random smooth data |
| S2 general relativity | λ = 0, Ã = Â = 0: the GH right-hand side to round-off |
| S3 Gauss–Bonnet scalar | 48M²/r⁶ on Schwarzschild, the Kerr expression with spin; 4th order |
| S4 gauge wave with (Ã, Â) = (0.2, 0.4), λ = 0 | the exact wave, H_a = −g̃^bc Γ_abc from it; 4th order |
| S5 decoupling limit on Schwarzschild | φ = (2λ/Mr)(1 + M/r + 4M²/3r²), charge 2λ/M, 11λ/6M² at the horizon; λ → 0 |
| S6 hyperbolicity | ER Fig. 1: growth with resolution for (0, 0), none for (0.2, 0.4) |

S5 follows from r²(1 − 2M/r)φ′ = 16λM²/r³ − 2λ/M, the constant fixed by regularity at r = 2M.

## Reproduction (D33): ER Fig. 2, λ/M² = 0.07

Kerr initial data with φ = ∂_tφ = 0 solve the constraints exactly (ER Sec. III D), so no new initial-data solver is needed.
Read from the PDF's vector curves; Δm/M at t = 100M:

| a₀ | peak of ⟨φ⟩_AH | ⟨φ⟩_AH at 100M | Δm/M |
|---|---|---|---|
| 0 | 0.1381 | 0.1308 | −0.0066 |
| 0.3 | 0.1369 | 0.1295 | −0.0068 |
| 0.5 | 0.1337 | 0.1262 | −0.0073 |
| 0.7 | 0.1244 | 0.1166 | −0.0088 |
| 0.9 | 0.0858 | 0.0756 | −0.0203 |

The decoupling limit gives 0.1283 at a₀ = 0; the full theory's value is 2 % above it. Runs: a₀ = 0 and a₀ = 0.7, coarse.
ER give no error bar for Fig. 2, so the tolerance was agreed before the runs: **2 % on ⟨φ⟩_AH at 100M for both spins**
(approved by the Author, 19 Dec 2026). That is as large as the non-linear part at a₀ = 0, so the a₀ = 0 value must also lie above 0.1283.
A head-on collision (ER Figs. 5–8) waits for merging boxes in the GH branch and for binary initial data.

## State

19 Dec 2026: step 1 is done (`solver/src/sgb/{equations,linear,tests}.rs`), without any code from the GH branch.

- The matrix needs no differences: with τ_a = ∂_a t the dependence of Riemann on X_ab = ∂_t²g_ab is
  δR_abcd = −½(τ_aτ_c X_bd − τ_bτ_c X_ad − τ_aτ_d X_bc + τ_bτ_d X_ac), contracted by hand.
- S1 passes (matrix, source and linearity to 2·10⁻¹⁰), S3 at order 3.99 (a = 0) and 4.00 (a = 0.7).
- S5 at a point, ahead of the grid: the decoupled scalar is static at order 3.99, the metric's response scales as λ^2.00.
- Added: the Bianchi identity ∇^a E_ab + E_φ∇_bφ = 0 for arbitrary fields (order 4), which checks the factors and signs
  of the Gauss–Bonnet terms independently of the paper.
- S2 was run once against a copy of `gh::equations::rhs_point` at 4bf8f10: equal to 2.4·10⁻¹⁵ on 50 random states. The
  test is committed after the GH branch is merged in.

Step 2 is done too, on feat/gh-excision (4c3f73d, merged in): `sgb/grid.rs` implements the GH branch's `PointKernel`.

- S2 (now a committed test): 2.4·10⁻¹⁵. S4: order 3.96, 3.99. S5 on an excised hole: order 4.46 for r > 2.5M.
- **Finding: simple excision as the GH code has it is unstable in the modified gauge.** With (Ã, Â) = (0.2, 0.4), λ = 0,
  h = 0.2M the hole blows up by t = 10M; Â alone is enough, Ã alone is stable, κ and more dissipation don't help, and at
  h = 0.4M nothing shows. The growth starts at the points next to the copied ones, which have two neighbours on one side,
  so the dissipation (three) is missing along that axis. Copying them too (`GhGrid::set_copy_reach(3)`; the GH default
  stays 2) is stable to 20M, with a 4× smaller error. Cost: the copied zone reaches 3h beyond the surface, so h ≤ 0.2M
  for an excision radius of 1.5M. One-sided stencils: unstable at 1.5M, stable to 16M at 1.2M.

**First try of ER Fig. 2 (a₀ = 0, h = 0.2M, excision 1.5M): invalid, stopped at t = 27M.** ⟨φ⟩_AH was 12 % below the paper at
1.6M and 30 % at 27M (peak 0.098 against 0.138). The copied time derivatives reached r = 2.1M, outside the horizon, so φ grew at
the same rate at all copied points. A static field (S5) does not show this. The driver now prints how far the copies
reach. A smaller radius is no way out: at λ = 0.07M² radii of 1.0 and 1.2M blow up within 2.4M of time (h = 0.2 and 0.13M), and
so do one-sided stencils at 1.2M; ER excise 15–25 % inside the horizon. So the spacing must be 0.1M or finer.

**Excision at finer spacing (19 Dec, 10:30–10:55).** With dissipation 0.1 the runs at h = 0.1, 0.067 and 0.05M blew up after 11, 2
and 1.6M, with a sawtooth from point to point at the surface. Controls at h = 0.1M, excision 1.2M, copy reach 3, **no coupling**: the
modified gauge fails at 7.6M, Ã = Â = 0 (the GH system) at 15.6M; so it is the excision scheme, not Gauss–Bonnet. Likely cause (not
proved): where the shift exceeds the light speed, the centred second derivative lets the shortest waves grow, and only the
dissipation stops them. Dissipation 0.3 fails at 18.4M; 0.5 is stable to 20M (the end of the test), |M_irr − 1| = 7e-5. The coupling is
also switched off smoothly inside the horizon (field w, between 1.5 and 1.9M), an alternative ER name in Sec. III C. With both,
⟨φ⟩ follows ER within about 1 % to 20M.

**The shift term (19 Dec, 11:10).** Dissipation 0.5 alone was marginal: a₀ = 0 at h = 0.1M, excision 1.2M, ran to 100M (⟨φ⟩ 0.1314, ER
0.1308, +0.5 %; peak 0.1394, ER 0.1381; Δm/M −0.0078, ER −0.0066), but excision at 1.1M failed at 3.2M, a₀ = 0.7 (1.0M) at 1.6M and a₀ = 0
at h = 0.067M at 2.1M. `GhGrid::set_shift_term` adds (β^i)² δ_i⁶u/(12h²), which vanishes like h⁴ and keeps the frequencies of the shifted
wave equation real at every wavelength (derivation at the function; exact for Ã = Â = 0, λ = 0). With it and dissipation 0.5: a₀ = 0.7
stable to 12M (0.3 fails at 5.2M), a₀ = 0 at h = 0.067M to 6M, the ends of those tests. It does not replace the dissipation: a₀ = 0 with
0.1 fails at 5.6M. Off by default; on the GPU only for the sGB kernel.

**First results with the shift term (19 Dec, 12:00; h = 0.1M, λ = 0.07M²).** a₀ = 0 at 100M: 0.1299, ER 0.1308 (−0.7 %); Δm/M −0.0073, ER −0.0066.
a₀ = 0.7, coupling switched off between the coordinate radii 1.25 and 1.65M (a sphere, 0.06M inside the horizon at the poles): 0.1209 at
100M, ER 0.1166, **+3.7 %, outside the tolerance**. With the zone in the Kerr–Schild radius, 1.15 to 1.5M (horizon 1.714M): 0.1151 at 60M.
The zone moves the result by 5 %, so h = 0.1M does not decide this case; h = 0.067M with two zones does (running). Zone 1.1 to 1.5M (sphere)
with excision at 0.9M blew up at 1.6M, at λ = 0.001M² it was stable to 6.4M (stopped).

**An exact check.** At weak coupling the horizon average on Kerr is the l = 0 mode alone (the horizon's area element is uniform in cos θ):
⟨φ⟩ = λ ∫_{r₊}^∞ dr/Δ ∫_{r₊}^r S₀ dr′, S₀ = ½ ∫ Σ 𝒢 d cos θ. For λ = 0.07M²: 0.1283, 0.1270, 0.1237, 0.1139 at a = 0, 0.3, 0.5, 0.7; ER's
values at 100M are 1.9 to 2.4 % higher, smoothly. Our run with λ = 0.001M², a₀ = 0.7, at 60M: 0.0016132 against 0.0016270 (−0.9 %).

**Fig. 2 result (19 Dec, 16:23).** Both spins are within the agreed 2 % at 100M: a₀ = 0 (h = 0.1M, zone 1.5–1.9) 0.12985 against 0.1308
(−0.7 %, above the decoupling limit 0.1283); a₀ = 0.7 (h = 0.05M, zone r_KS 1.15–1.5) 0.11616 against 0.1166 (−0.4 %), peak 0.1244
against 0.1244. At h = 0.067M the value was 0.1175 (+0.8 %), but moving the zone to 1.2–1.6 lowered it by 2.7 %, so that
agreement was partly luck; at h = 0.05M the two zones differ by 0.06 % at 60M. The sequence in h (0.1151, 0.1173, 0.1160 at
60M) is not monotonic: no error bar from it. a₀ = 0 at h = 0.067M (17:21): 0.13044 against 0.1308 (−0.3 %). The zone moved inwards at a₀ = 0, h = 0.1M: 0.4 % at 24M.

**Run files on the GPU (17:31).** The guide's example gives the validated driver's numbers. The first try of a resume was refused (the checkpoint's
identity lacked the common tables; the GH run files had the same fault); corrected in both, with tests. A run killed after a
checkpoint and started again gives the uninterrupted run's output. Weak coupling at h = 0.067M (18:05): 0.0016134 at 60M,
−0.8 % from the exact value (h = 0.1M: −0.9 %), so the difference is not from the spacing; its cause is not known.

**S6, first try (19:04): against the paper, cause found.** With KO 0.1 (the paper does not give its value) the shortest waves grew in
the modified gauge, faster on the finer grid, to NaN at t = 3.4 (N = 256 against 512), and only mildly in harmonic gauge. The linear symbol of our
differences in flat space with λ = 0 (`solver/examples/mgh_symbol.rs`) has growing modes: rate × h = 0.25 (KO 0), 0.018 (KO 0.1), none
from KO 0.15; none at any KO if ∂_a² is also taken as the first difference twice, nor in harmonic gauge. At h = 1/512, 0.018/h = 9 per unit of time. So it is the
differences, not the equations. All runs round holes used KO 0.5, the run files' default. S6 is repeated with KO 0.2 in both gauges.

**S6, outcome (21:00).** With KO 0.2 no blow-up, but the modified gauge still grew with resolution (256 against 512: 0.82 to 1.02 from t = 1 to 3); with
λ = 0 neither gauge does. The symbol with a constant ∂_i∂_jφ = 0.395 and λ = 0.025: exact derivatives, no growth; our differences, growth at KO 0.2, 0.25
and 0.3, none at 0.4 and 0.5; at KO 0.5 growth starts at λ|∂∂φ| between 0.010 and 0.0125, at KO 1.0 between 0.02 and 0.03. Runs, 256 against 512, t = 1 and 3: KO 0.5 harmonic
0.392, 0.503, modified 0.667, 0.714; KO 1.0 harmonic 0.291, 0.330, modified 0.5691, 0.5697. The criterion set before the KO 1.0 run (modified: no
rise from t = 1 to 3) is **missed by 0.1 %**, within the curve's own fluctuations (0.560 to 0.574); the Author accepted the test as passed at KO 1.0 on 19 December 2026. Not
tried: finer grids (the paper goes to 1/2048 against 1/4096), ∂_a² as the first difference twice, which has no growing modes in the symbol at any KO.
The hole a₀ = 0, h = 0.1M at KO 1.0 against 0.5: ⟨φ⟩ differs by at most 0.33 % from 10M to 60M, the mass by 2e-5.

## Order of work

1. S1–S3 (pointwise, no grid). 2. Grid, S4, S5. 3. S6. 4. Excised black hole on refined boxes, a₀ = 0 and then 0.7.
5. GPU kernel, bit for bit. 6. Run file, guide chapter, CHANGELOG.
