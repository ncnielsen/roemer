# Generalized harmonic, scalar Gauss–Bonnet, cosmology (GSC)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Commit `343083a0`. RUN = reproduced by running, MEASURED = timed, READ = from reading only. `W` = `solver/src/spacetime`, `P` =
`evidence/gh-sgb-cosmo` (probes, logs). GH and sGB are "experimental at 1.0"; the severities below are
for somebody who runs them.

## Read

In full: `W/gh.rs`, `W/gh/*`, `W/sgb.rs`, `W/sgb/*`, `W/cosmology.rs`, `W/cosmology/*`, `research/moving-excision/src/*.rs`, `gpu/src/{gh,sgb,cosmology}.cu`,
`solver/src/run/{resume,observer,system,controller,mod}.rs`, guide chapters generalized-harmonic, scalar-gauss-bonnet.
In part: `solver/src/run/drive.rs` (1-330), guide chapter cosmology, `verification/scalar-induced-gw/README.md`.
Not read: `gpu/src/{gh,sgb,cosmology,superradiance}.rs` (only searched), `run/runfile/checks.rs` (only what my files call).

Which formulations these are: GH is the second-order system of Lindblom et al. 2006 (Eq. 18) / Pretorius 2005 with fields g_ab, ∂_t g_ab and a **stored** gauge
source H_a (frozen, or advected with the hole), plus an optional damped-wave gauge. sGB is the **full, non-perturbative** theory in the modified harmonic gauge
(Kovács & Reall 2020; East & Ripley 2021), an exact 11 × 11 solve per point: neither the decoupling limit nor an expansion order by order.

## Findings

### GSC-1. The default outer boundary spoils a black hole at rest: the outgoing-wave rule is applied to fields that are not waves (the stored gauge source H_a always, the metric too when the hole spins)
- Severity: **high** (it would be critical if GH were not experimental: `boundary = "radiative"` is the default and the guide's own example uses it).
- Evidence: RUN. `P/p4_band` (`src/main.rs`, `src/bin/p4sgb.rs`; logs `b2_*`, `g_*`, `r_*`, `z_*`, `s_*`, `m_*`, `h_*`). One box, a Kerr–Schild hole at rest (M = 1),
  excised at 1.5, γ₀ = 1, dissipation 0.1, shift term on, copy reach 3 (what a run file sets). The stepper is a rearranged copy of the crate's that gives the same bits (GSC-6); the sGB rows use the crate's own.
  Through `gh::run::run` itself I ran only 2M (29³: |C| 1.7e-4 → 8.5e-4, M_irr 0.9994, "completed"); the lead has since repeated it with real run files (33 points, h = 0.4M, one level): M_irr 0.9994 → 0.9775 at 15M with the default,
  0.9993 with `boundary = "fixed"`.
- Where: `W/gh/grid.rs:531-557` (`radiative_rhs`: one rule for all `nf` fields, line 544), `gpu/src/gh.cu:326-348` (the same rule, same loop over all fields), default at
  `W/gh/runfile.rs:238`, always on in sGB (`W/sgb/run.rs:45`). Also on `main`: yes (`radiative_rhs` and the kernel are the same text).
- What happens. Input: the exact static solution. Expected: it stays, to truncation error. Actual (RMS of |C_a| outside r = 2.5M / largest error of any g_ab there):

| run | t | as shipped | H_a held in the band | band held (`boundary = "fixed"`) | repair 2 below |
|---|---|---|---|---|---|
| a = 0, h = 0.4, faces at 6.4M | 15 | 2.3e-3 / 3.7e-2 | 3.6e-4 / 5.1e-4 | 3.6e-4 / 4.9e-4 | 3.6e-4 / 5.7e-4 |
| same | 100 | **4.4e-2 / 0.70** | 3.9e-4 / 4.5e-3 | 3.6e-4 / 4.9e-4 | 4.4e-4 / 7.2e-3 |
| a = 0.7, same box | 15 | 6.3e-3 / 7.3e-2 | 5.6e-3 / 6.4e-2 | 4.1e-4 / 7.3e-4 | 4.1e-4 / 7.6e-4 |
| same | 100 | **5.9e-2 / 0.85** | 4.6e-2 / 0.70 | 4.1e-4 / 7.2e-4 | 4.9e-4 / 8.0e-3 |
| a = 0, h = 0.3, faces at 6.3M | 15 | 1.4e-3 / 2.9e-2 | 9.9e-5 / 2.8e-4 | | |
| a = 0, h = 0.4, faces at 8M (level 0 of the guide's example, its t_end) | 50 | **3.3e-3 / 0.15** | 2.2e-4 / 9.1e-4 | | 2.2e-4 / 1.1e-3 |
| a = 0, γ₀ = 0 (the parser's default), faces at 6.4M | 15 | 6.3e-3 / 1.2e-2 | 4.2e-4 / 6.0e-4 | | |
| same | 60 | 3.9e-3 / 7.7e-3 | 3.8e-4 / 3.5e-4 | | |
| sGB (λ = 0, κ = −1, dissipation 0.5), h = 0.4, faces at 5.6M | 20 | 5.0e-3 / 8.0e-2 | 6.0e-4 / 6.8e-4 | | |

- What a user sees, in the geometry of the guide's example (41 points, 0.4M; one level): the irreducible mass of the horizon, exactly 1, reads 0.9995 at the start, 0.983 at 20M, 0.931 at 40M and **0.896 at 50M**, a hole that shrinks,
  which general relativity forbids; the RMS of |C_a| grows 15 times. Nothing warns: the run layer looks for non-finite values only. With the repair below: 0.9990 at 50M (`h_as_is.log`, `h_minus.log`).
- Cause. The rule ∂_t u = −∂_r u − (u − u_flat)/r leaves only u − u_flat ∝ 1/r at rest. The metric of a Schwarzschild hole in Kerr–Schild form is exactly of that form, but its
  H_a = −Γ_a falls like 1/r²: in the band H_a moves (by up to 1.0e-2 here) while one point further in it is frozen by its own equation. The kink sits in ∂_(a H_b) of the evolution
  equation, a permanent source of C_a. With spin the metric has parts ∝ aM/r² too, so it moves as well: holding H_a alone then does not help (column 4, a = 0.7).
- Does it converge away? **Not in a useful way.** With the faces in the same place, h = 0.4 → 0.3M lowers the metric's error at t = 15M by 1.28 (order 0.9) and |C| by 1.6 (order 1.6);
  with H_a held |C| falls by 3.6 (order 4.5). The band is three points wide, so the kink shrinks like h: about first order. And it grows with time without a sign of stopping
  (|C| × 19 from 15M to 100M). Moving the faces from 6.4M to 8M lowers it by 2.2 at t = 15M. Constraint damping makes it worse: with γ₀ = 1 the metric's error at 60M is 0.37, with γ₀ = 0 it is 0.008.
- Why it matters: every GH run file without `boundary = "fixed"`; every sGB run file, where the guide's example is hardly touched (its faces are at 102M and it ends at 100M), but a user's smaller box is. It is a candidate for the open question in `docs/guide/src/generalized-harmonic.md:146-147` (the constraint of the a = 0.7M runs drifts upwards, "the cause has not
  been found (the outer boundary is one candidate)"); I did not repeat those runs. No test uses this boundary except to compare the two writings (GSC-3).
- Proposed change.
  1. At once, effort S, no change of any kernel: `"fixed"` is exact for a hole at rest (its column: constant to 100M at both spins). Make it the default for `kerr_schild` at rest, use it in the guide's example,
     warn when a black hole is combined with `"radiative"`.
  2. The proper repair, effort S–M: apply the rule to the **departure from the initial data**. The rule is affine, so this is ∂_t u = R(u) − R(u₀) with R(u₀) computed once for the band's points: one stored
     array (24 or 27 numbers per band point) and one subtraction per value (I estimate 1 % of the band's own work; not timed); H_a then stays exactly, a Kerr hole at rest to truncation error, and waves leave as before, since the rule on the departure is the same.
     Both writings, `grid.rs:552` and `gh.cu:326-348`; R(u₀) is computed on the processor from the run file's data, also on resuming, so both devices keep the same bits and the checkpoint does not change. u₀ is the hole alone, not a wave that the data contain;
     a moving hole needs ∂_t u₀ added. **Tried** (last column; `fast.rs`, `step_minus`): it cures both spins. A slow growth is left (metric 7e-3 to 8e-3 at 100M, |C| up by a fifth), which `"fixed"` does not have: so do step 1 as well.
  3. Later, effort L: constraint-preserving conditions (Lindblom et al. 2006, Sec. 4).
  Changes results of GH and sGB runs with this boundary; no golden digest covers them. Speed: see 2 (the whole band is 13 % of a right-hand side at 33³, GSC-6). Earlier ID: none.

### GSC-2. A GH run file may put the excised sphere outside the horizon, or leave the ring singularity on the grid; the first runs to the end and writes wrong numbers without a word
- Severity: **medium** (a user's mistake, but the output looks like a result; the sGB reader refuses both).
- Evidence: RUN, `P/p6_parse` (`src/main.rs` parser, `src/bin/p6run.rs` runs, `out/`).
- Where: `W/gh/runfile.rs:311` checks only radius > 0 and 0 < buffer < 1 (it does refuse a buffer without `from_horizon`); compare `W/sgb/runfile.rs:120-129`. Also on `main`: yes.
- What happens. mass 1, spin 0, `radius = 3.0` → expected: refused (the horizon is at 2) → actual: "completed to t = 2", no warning, the horizon observer reports "found" with M_irr = 0.962 → 0.953 instead of 1, and the
  Hamiltonian and momentum columns are NaN. spin 0.9, `radius = 0.5` (the ring lies at 0.9) → expected: refused → actual: stops at t = 0 with "non-finite state", which does not name the cause. Also accepted:
  radius 1.7 at spin 0.9 (r₊ = 1.436), radius 0.1 below one spacing, buffer 0.99. The lead has repeated the first case with a real run file: `roemer check` accepts it, the run completes, mass 0.962.
- Why it matters: any GH run; for a spinning hole the sphere must fit between |a| and r₊, which a user does not know by heart.
- Proposed change: the three lines of the sGB reader in one shared function `excision_of(hole, table)`; for a sphere, |spin| < radius < r₊. Changes no result. Effort S. Related: C-9 (repeated helpers).

### GSC-3. No test uses the run file's default settings for a black hole, which is why GSC-1 stayed unseen
- Severity: **medium**. Evidence: READ; that the default fails such a test is RUN (GSC-1).
- Where: `W/gh/tests.rs:284` (every evolution of a hole uses `GhBoundary::Fixed` with the exact solution), `:457` (100M stability: no shift term, copy reach 2, where a run file sets the term and reach 3, `runfile.rs:320`);
  sGB the same: `Fixed` in the tests (`W/sgb/grid_tests.rs:85`), always `Radiative` in runs (`W/sgb/run.rs:45`). The radiative band appears only in tests that the card and the processor agree (`gpu/src/gh.rs:590,618,655`,
  `gpu/src/sgb.rs:84,114`). Also on `main`: yes.
- Proposed change: build the long-time test from a run file's text through `gh::run::build`, with every key at its default but gamma0 = 1 (the guide's example), at spin 0 and 0.7; pass mark as in `:460`: the constraint at 100M at most 1.2 times
  that at 5M. As shipped it is 51 times (spin 0, 33 points). Effort S. No result changes.

### GSC-4. The two tests of the damped-wave gauge pass with its sign reversed
- Severity: **medium** (the gauge is right today; nothing would notice if it broke). Evidence: RUN, `P/p1b_gauge` (`out.txt`).
- Where: `W/gh/tests.rs:88` and `:67`; the first computes its reference with the code's own `gauge_source_at` (`:98`, `:114`) and subtracts it. Also on `main`: yes.
- What happens: with F_a → −F_a everywhere, a homogeneous slice runs away (N not finite at t = 2.755), and both tests still pass (bodies copied verbatim). With the code as it is, the same slice follows the
  gauge's own ordinary equations dN/dt = μ_L N² ln(1/N), dβ/dt = −μ_S N β to 2.2e-12 over t = 20.
- Proposed change: add that slice as a test (30 lines, milliseconds). Effort S. No result changes.

### GSC-5. The published "22 % above second order" of the scalar-induced waves is older than the fix of the fluid's face values; the ignored test of it fails now
- Severity: **medium** (the guide tells users about an error that the code no longer has, in the direction of the main result). Evidence: RUN at 16³, `P/p3_cosmo` (`sigw16.txt`).
- Where: `docs/guide/src/cosmology.md:166-169`, `W/cosmology/tests.rs:264-270, 425-430`, `:433` (`sigw_excess_is_truncation`, ignored: asserts that the excess at 16³ lies between 0.10 and 0.35, `:445`). Also on `main`: yes.
- What happens: 16³, k⋆τ = 10π, A = 1e-4 → expected by the test: +0.10 to +0.35 → actual: **−0.044** (from the metric; +0.009 from Ã_ij). The numbers were written on 16 and 17 December (commits 801fe017, 9b22b505); the face values were corrected on the 20th
  (`midpoint4`, `W/cosmology/fluid.rs:153`, commit 7a261c0b).
  That is very probably the answer to the note in `release_gate_0.11.md` ("may be the same error; not checked"). The 22 % itself belongs to 32³, which I have **not** repeated: my run there was stopped unfinished after 12 minutes of processor time.
- Proposed change: repeat 16³, 32³ (and 64³ on a card), correct guide and comments, give the test new marks before running it. Effort S. No code result changes. Related: VER-4 (comparison with the paper).

### GSC-6. A GH step takes 5.6 times as long as the same operations need, with the same bits (C-4, C-23, C-25 measured)
- Severity: **medium** (speed on the processor only). Evidence: MEASURED, `P/p9_perf` (`probe9`, `p9sgb.txt`): thread CPU time, 9 interleaved repeats, median (smallest–largest); numbers in "Performance".
- Where: `W/gh/grid.rs:387-435` (`apply`, `point_derivs`: a full index computation, with a branch for periodic grids, per point of every stencil and field; `:426` divides to find the neighbour's place), `:462` (a new array per
  evaluation), `:531-557` (serial, visits all n³ points), `W/gh/tree.rs:181-210` (serial, weights computed again for every field). Also on `main`: yes.
- What it is not: the dynamic call. `rhs_point` including the call through `&dyn PointKernel` and the copy into `GhDerivs` is 0.8 of 9.2 µs; the derivatives are 5.9 µs and need 0.27.
- Proposed change: "Rewrite notes". Moves code only: 0 of 862,488 values differ in any bit, also after three steps. Effort M. sGB gains about 1.8 times from the same change, the rest is its own algebra.

### GSC-7. In a small box the random initial field has not the amplitude asked for, and nothing says so
- Severity: **low**. Evidence: RUN, `P/p3_cosmo` (`spectrum`). Where: `W/cosmology/random_field.rs`. Also on `main`: yes (same text).
- What happens: the lognormal spectrum of width σ = 0.05 is sampled on the box's few modes: ⟨ζ²⟩/A_ζ expected 1, actual 3.81 for k⋆L/2π = 1, 0.61 for 2, 1.21 for 3, 0.91 for 4 (0.993–1.001 when the peak is well sampled).
  The two tests of induced waves use 2 and 1. Comparisons with second order on the same modes are not touched (both use the same field).
- Proposed change: compute the sum over the lattice at the start (one line), print it and write it as an attribute. Changes no result. Effort S.

### GSC-8. An sGB run file may switch the coupling off entirely inside the excised sphere, where it has no effect
- Severity: **low**. Evidence: RUN (accepted: radius 1.9, switch_off [0.1, 0.2]; `P/p6_parse`), effect READ. Where: `W/sgb/runfile.rs:124-129` checks each against the horizon, not one against the other.
  Also on `main`: yes. The guide's reason for the zone ("so that the excised surface lies in general relativity") then does not hold. Proposed change: require radius ≤ inner, or warn. Effort S; no result changes.

### GSC-9. Cosmology tests C4, C5 and C6 cannot see a wrong normalisation
- Severity: **low** (the code is right: I checked all three independently, see below). Evidence: READ. Where: `W/cosmology/tests.rs:191` (C4 computes its expected Ω_GW with the code's own prefactor), `:230` (C5 accepts 0.3 to 3 times the
  variance), `:238` (C6: the constraints hold by construction of the data). No test compares `long_wavelength` with the growing mode. Also on `main`: yes. Proposed change: the independent values of "Checked and found right" as tests. Effort S.

### GSC-10. The last bin of the Ω_GW spectrum at even N holds Nyquist modes whose lattice momentum is rounding error
- Severity: **low**. Evidence: RUN (`P/gw_check.py`): the bin m = N/2 differs by +6.6e-3 from an independent sum, all others agree to 9e-16. Where: `W/cosmology/gw.rs:102` (`k2 == 0.0` is an exact comparison; 60 of 387 modes of that bin have one index at N/2,
  where the lattice momentum is sin π ≈ 1e-16 instead of 0). Also on `main`: yes. Proposed change: leave the Nyquist planes out (set their momentum to exactly 0). Changes the last bin only. Effort S.

### GSC-11. A moving hole: the excised sphere follows the initial data's straight line and not the hole, runs ahead of it and reaches the horizon's front
- Severity: **low** (the reader warns that moving holes are not supported). Evidence: RUN, `P/p6_parse/guide_moves.txt`: v = 0.3, h = 0.4M, 29 points, `follow = false`, `from_horizon = false`. It adds to BUG-3 (23 December: "only warns").
- Where: `W/gh/run.rs:292-342` (`Follow`), warning `W/gh/runfile.rs:125-135`. Also on `main`: yes.
- What happens: after 3M the horizon's centre has moved from 0.80 to 1.24 where the hole should be at 1.70, and the sphere (radius 1.5 about 1.70) touches the horizon's front at 3.2; the constraint has grown 55 times. The run goes on and stops at t = 3.1 with
  "no full point inward of [3.6, −0.4, 0.0]", which does not say that the sphere has reached the edge of the box. Expected: a stop as soon as the sphere is not inside the horizon found last. I did not separate the share of the outer boundary (GSC-1) from that of the copied rates.
- Proposed change: refuse `velocity ≠ 0` with an excision until there is a treatment, or at least stop on that condition. Effort S. No other run changes.

### GSC-12. Periodic test waves are accepted with non-periodic boundaries
- Severity: **low**. Evidence: RUN (parser), READ (effect). Where: `W/gh/runfile.rs:238-265`: `gauge_wave` and `linear_wave` with `"radiative"` (the default) or `"fixed"`; there is no periodic choice in a GH run file, so every such run measures the
  boundary. Also on `main`: yes. Proposed change: offer `"periodic"` and make it the default for these two. Effort S.

### GSC-13. Two sentences of the guide on these systems are out of date
- Severity: **low**. Evidence: READ. `docs/guide/src/generalized-harmonic.md:153` ("Scalar–Gauss–Bonnet keeps the 24 GH fields first": its order is g, φ, ∂_t g, ∂_t φ, H, w, `W/sgb/grid.rs:12-20`; so `constraint_field` on such a grid reads wrong fields without an error,
  `W/gh/grid.rs:589-591`; nor does its kernel use `GhKernel::derivs`, it has its own `jet`), `:155` ("The GPU kernels are the GH system's": sGB has its own). Also on `main`: yes. Effort S.

No open branch touches `gh/`, `sgb/`, `cosmology/` or their kernels (every remote branch compared with its merge base), so none of these is being treated.

## Checked and found right
(a rewrite must keep these; every reference is my own, not the code's)

**Right-hand sides**
- **GH, one point** (`P/p1_gh`, `P/p1_check.py`; RUN): own Python geometry (Christoffel symbols, Ricci tensor from second derivatives of random metrics, no code of the crate), 400 random jets with g_ab, all first and second derivatives, H_a, γ₀,
  μ_L, μ_S, velocity: the Rust result satisfies R_ab − ∇_(a C_b) + γ₀[t_(a C_b) − ½ g_ab t^c C_c] = 0 with C_a = H_a + Γ_a to 1.4e-15 (relative, worst case); C_a to 9.9e-16; the damped-wave source to 1.6e-15; ∂_t g = Q exactly;
  ∂_t H = −v·∂H to 2e-16. Control: with the sign of the damping reversed the residual is 0.92. So the equations are Einstein's plus terms proportional to the constraint.
- **sGB, one point** (`P/p2_sgb`, `P/p2_check.py`; RUN): own field equations from the action's variation, their factor 8 and its sign fixed by the Bianchi identity (∇^a(P_acbd ∇^c∇^d β) = −𝒢 ∂_b β/8 at 60 digits, so the divergence of the tensor equation is the
  scalar one); the module's expanded terms equal them to 1.5e-62 (with −8, 4 or −4 the difference is 0.02 to 0.08). 400 random jets: tensor equation 3.6e-15, scalar equation □φ + λ𝒢 = 0 2.5e-15 (sign and factor right for the action the guide names), constraint 8.5e-15. Control, coupling reversed: 2.0.
- **𝒢 on Kerr** in Kerr–Schild coordinates against 48M²(r² − a²c²)((r² + a²c²)² − 16r²a²c²)/(r² + a²c²)⁶: a = 0: 1.1e-15, 0.3: 2.7e-15, 0.9: 3.4e-15, 0.99: 8.0e-15; R ≤ 1.8e-15. The static scalar of the decoupling limit
  (`decoupled_scalar`) leaves |∂_t²φ|/(λ𝒢) = 8.7e-6 at λ = 1e-3 and 5.3e-8 at 1e-4: a solution up to terms of order λ², as it must be.
- **Characteristic speeds of the modified harmonic gauge**: 3 + 4 + 4 on the cones of g, g̃, ĝ to 3.3e-15, eigenvectors complete (condition 29).
- **Damped-wave gauge**: see GSC-4 (2.2e-12 against its own ordinary equations).

**Boundary, excision, resume**
- Simple excision needs no boundary data inside the horizon, and gets none: the points next to the sphere copy the rates of the first full point outward. With the exact outer band the hole at rest is steady to 100M at a = 0 and 0.7, h = 0.4M, with the run files' settings
  (constraint 3.57e-4 and 4.14e-4 at 100M, 3.56e-4 and 4.14e-4 at 15M; RUN). Keep.
- Resume with a **changing** excision mask (hole with v = 0.3, moving sphere), stopped before steps 1 and 3 of 6: every row of the output has the same bits as the uninterrupted run (RUN, `P/p6_parse/p7.txt`). The crate's own test resumes only a hole at rest.
- The card's kernels `gh.cu`, `sgb.cu`, `cosmology.cu` perform the processor's operations in the same order, line by line (READ); they share GSC-1 and no other error that I found.

**Cosmology** (`P/p3_cosmo`; RUN)
- Primitive from conserved variables of the radiation fluid against own T_ab: 1.1e-14 for v < 0.9 and 3e-15/(1 − v) up to 1 − v = 1e-6; trace of T_ab 6.5e-16.
- Random field: mean, variance and χ² of the mode amplitudes for 4 seeds × 262,440 modes and 20,000 seeds within 3 standard errors; ζ is real (1e-15); its derivatives equal a direct sum over the modes. A mode's amplitude depends on the seed and its wave numbers only
  (`W/cosmology/random_field.rs:51`, READ), so a finer grid of the same box keeps the same large-scale field.
- Long-wavelength data follow the growing mode −(2/3)ζ · 3(sin x − x cos x)/x³, x = kτ/√3: the difference on the first slice is 5.3e-3 at H₀/k = 5 and 3.3e-4 at 20, i.e. second order in k/H₀, as it must be.
- Ω_GW against an own calculation (polarisation tensors, ρ_GW = ⟨ḣ²⟩/32π): 9e-16 per bin except GSC-10. The second-order reference against an own solution for two crossed waves: fourth order (3.77–3.93), 7e-4 to 5e-3 at N = 24.

## Tests: what they would not catch
- Any error of the outer boundary (GSC-3), and any drift that only the run file's defaults show: the long-time test sets its own boundary, copy reach and no shift term.
- A wrong sign or factor in the damped-wave gauge (GSC-4); the only evolutions with it compare the card with the processor (`gpu/src/gh.rs:588, 653`).
- An excised sphere in the wrong place: the reader's tests try 0, −1, nan and inf (`W/gh/tests.rs:572, 661`), never a radius beyond the horizon.
- Moving holes: the only convergence test of one uses the one-sided scheme (`W/gh/tests.rs:379`), which is not the default; the default is known to be of first to second order there and is only printed by an ignored test (`:468`). No test moves a refined box with a hole in it.
- sGB: the point tests are strong and independent (identities such as the divergence of the tensor equation, `W/sgb/tests.rs:323`; the static scalar stays, `W/sgb/grid_tests.rs:124`): keep them. But they hold the band at the exact values
  (`W/sgb/grid_tests.rs:85`), which an sGB run file cannot even ask for: every run has the radiative rule.
- Cosmology: normalisations of the spectrum and of Ω_GW (GSC-9); the ignored tests are not run by anybody: one of them fails (GSC-5). Good and worth keeping as they are: K1, K2, K4 (`W/cosmology/convergence.rs:30, 111, 307`).

## Rewrite notes
**What the present shape costs, in three examples.** The grid does not know what a field is, so one boundary rule served all 24 (GSC-1). GH and sGB each read their own `[excision]` table, so only one of them refuses a sphere outside the horizon (GSC-2, GSC-8). Every
stencil goes through a general index function, so a step takes 5.6 times too long (GSC-6).

**1. One system type for GH and sGB (and the Proca field, the third user of `GhGrid`): a table of fields plus point functions.** C-3 is right that they are one system twice: grid, tree, excision, stepper, tree checkpoint and device
stepper are already shared; `W/sgb/run.rs` repeats `W/gh/run.rs` around a different point function, 3 more fields and 5 more keys.

```rust
pub struct Field { name: &'static str, flat: f64, second: bool, dissipated: bool, edge: Edge }
pub enum Edge { Wave, Held, Advected }          // Wave: outgoing rule on the departure from the background
pub trait PointSystem<const NF: usize, const S: usize>: Sync {   // const generics on the trait: stable Rust
    const FIELDS: [Field; NF];                   // the first S have second derivatives
    fn rhs(&self, u: &[f64; NF], d1: &[[f64; NF]; 3], d2: &[[f64; S]; 6], out: &mut [f64; NF]);
    fn constraint(&self, u: &[f64; NF], d1: &[[f64; NF]; 3]) -> [f64; 4];
    fn adm(&self, u: &[f64; NF], d1: &[[f64; NF]; 3]) -> Adm;          // for horizon finder and ADM observers; replaces `gh_view`
    fn background(&self, t: f64, x: [f64; 3]) -> [f64; NF];            // stationary part of the data: fixed band, reference of Wave
}
```
A field without an edge rule does not compile; the constraint of one system cannot be taken on another's grid (GSC-13); `velocity ≠ 0` selects `Advected` for H_a on both sides of the band's edge.

**2. The grid owns a `Layout`, built once per mask**: strides, runs of points whose stencils are all centred (`Vec<(start, len)>` per line), the few other points with their codes, copy and refill lists, band points with weights and R(background). At 33³ with a hole 18,518
of 19,432 evolved points lie in runs. Data stays point-major (24 or 27 numbers side by side): that is what makes the inlined version fast, and it is the order of the checkpoints.

**3. How the bit-equal, 5 times faster right-hand side was obtained** (`P/p9_perf/src/fast.rs`, about 200 lines; it can be lifted). Only addresses change, no sum is reordered:
- neighbour = p + k·stride in place of (ix, iy, iz) → index with a branch for periodic grids and a division for the mixed derivatives;
- the loop over the fields goes *inside* the loop over the stencil, so the compiler works on 24 neighbouring numbers at once; every field still adds the same terms in the same order from 0.0;
- a mixed derivative is still the outer stencil over inner first differences, each multiplied by 1/12h before its outer weight;
- arrays of fixed size, field numbers as constants: no `PointDerivs` of 32 fields that is filled and copied into `GhDerivs`; the generic call is resolved when compiling;
- the right-hand side writes into an array that is kept; RK4 needs three (start, rate, running sum k₁ + 2k₂ + 2k₃ in that order), not five new ones per step;
- points beside the sphere and in the band keep the general functions (5 % of the points), the band in parallel and without visiting the interior.
  Checked with 0 of 862,488 values different, for the right-hand side and after three steps, on a grid with a hole, dissipation, shift term and band. It covers the frozen gauge source without the damped-wave gauge on non-periodic grids; the other cases need the same treatment.

**4. One run function.** parse → build → observers → resume → launch, with the system as a parameter (C-2); the two device traits become one. `Excision::inside(hole, radius) -> Result` is the only constructor, so GSC-2 cannot come back.

**5. Cosmology is not a system of this kind.** It is Z4c or BSSN in a periodic box with a fluid p = ρ/3 and one more lapse term. Its own RK4, right-hand side and start/resume (`W/cosmology.rs:184-231`, `W/cosmology/run.rs:640-714`) should go: a matter model, a gauge option and
a periodic boundary of the common mesh. What is truly its own is initial data and measurements (random field, long-wavelength data, second-order reference, Ω_GW, background check: 831 lines today), and the fluid as a matter model (369).

**Keep exactly**: `W/gh/equations.rs` and `W/sgb/equations.rs` (point functions, verified above), simple excision with reach 3 and the null direction for spheroids, the shift term, `linear::solve`, the fluid's face values (`midpoint4`), the storage order.

**Delete or move out of the core crate**: the scheme `one_sided` (its own test says it grows after ~10M) with the convergence test that needs it; several boxes per level in `W/gh/tree.rs` (no run file reaches it); `gh_view`; the second copy of the spectrum's loop
(`W/cosmology/gw.rs:187-226`); `research/moving-excision/src/stencils.rs` (a verbatim copy of `W/gh/stencils.rs`). GH, sGB and cosmology as crates on the public interface of mesh, stepper and run layer: they are experimental, and they would prove that the interface is complete.
Today: GH 3,861 lines with tests, sGB about 2,330, cosmology 3,471. My estimate for the shape above, tests included: GH and sGB together about 3,500, cosmology about 2,200.

## Performance
Thread CPU time in nanoseconds per evolved point, one 33³ box with a hole (19,432 evolved points), 9 interleaved repeats, median (smallest–largest), shared machine. MEASURED, `P/p9_perf`.

| part (GH) | as shipped | same bits, rearranged | ratio |
|---|---|---|---|
| right-hand side | 9236 (7207–12171) | 1779 (1071–1986) | 5.2 |
| — first and second derivatives | 5935 (4746–7630) | 270 (158–301) | 22 |
| — copy into `GhDerivs` | 253 (135–323) | none | |
| — `rhs_point` with dynamic call and copy | 824 (617–964) | | |
| radiative band (shared out over the evolved points) | 1227 (1052–1501) | 151 (94–193) | 8 |
| RK4 step | 38468 (30145–47212) | 6874 (5093–8388) | 5.6 |

sGB, 25³, 7 repeats: right-hand side 11089 (10391–11792); derivatives 5189 → 305; its algebra 3806, of which the 11 × 11 solve 448; so 1.8 times faster by the same change.
Filling a refined 33³ box's band from its parent (`W/gh/tree.rs:181-210`): 58 ms (57–60) in one thread, about a third of the box's right-hand side; with the weights computed once per point 14.2 ms (13.7–14.6), same values. It and the radiative band are serial, so they
limit the use of many threads (C-23).

## Not checked, open questions
- Whether GSC-1 is the cause of the slow drift of the constraint in the published a = 0.7M runs (h = 0.1M to 300M); their boundary setting is not written down.
- Fine grids: all my hole evolutions have h = 0.3 or 0.4M on one box (the guide's example has three; the band acts on level 0 only); the refinement of `W/gh/tree.rs` was read, and run only in the resume probe and the timing.
- The device files `gpu/src/{gh,sgb,cosmology,superradiance}.rs` (scheduling, copies) were not read; no card was available.
- The comparison with East & Ripley's Fig. 2 was not repeated.
- sGB with the coupling on near a radiative boundary (my run has λ = 0).
- The scalar-induced waves at 32³ with today's code (GSC-5): stopped unfinished to free the machine.
- The repair of GSC-1 with refined levels, on the card, and with a wave passing through the band.
