# Study proposals after Study 1: confining curvature

18 Dec 2026. Written by an AI assistant at the Author's request, after a literature survey of how waves are
confined (or confine something) in gravity, optics, plasma and fluids. **Proposals only: none is started.**
The Author decides whether and when each starts. Since 18 Dec, 08:25 the general product comes first, up to and
including 1.0 (roadmap log), so these wait in the queue like the rotating-light study.

Marks as in the rotating-light plans: **[checked]** computed or run, **[read]** taken from a paper's text or from the
software, **[guess]** an expectation to be tested.

**The rotating-light plan is not changed by this file.** The rotating-light study (`studies/rotating-light-collapse/docs/plan.md`,
16–18 Dec) stays exactly as written. Studies P1 and P2 below build on its software and results; where they
touch its runs, they add to them and never alter its questions, rules, grids or gates.

## 0. For the AI that executes a study

1. Start a study only when the Author says so. Then create `studies/<name>/` with the layout of
   `studies/README.md`, copy the study's section from this file into `studies/<name>/docs/plan.md` as draft 1,
   and log the start in `roadmap_progress.md`.
2. Software first, as the rotating-light plan does: each requirement **R…** below has an acceptance test. Build it as a
   registry extension or a core piece (guide chapter "Extensions"); **no fifth run loop** (review of 16 Dec,
   finding 5.6). Processor and GPU equal bit for bit; the golden set and `run_loop` tests unchanged unless the
   Author accepts a change.
3. **Write the predictions down before the runs**, in the plan, with the date. Study 1 had to declare an
   exception to this (its finding 2.1); don't repeat that.
4. A number is quoted only from three grids that differ in points only, the two finer ones differing by less
   than a third of the effect claimed (the rotating-light plan's rule, plan section 3).
5. Gates go to an independent review (a fresh session that hasn't seen the work), numbers first, readings last.
6. Commit and push after each step, with a log line. Never touch production or another session's processes.
7. Before Stage 1 of every study: repeat the literature check (inspirehep citations of the key papers named
   in the study), and record it in `docs/literature_check_<date>.md`.

## 1. Background: what the literature says about confining waves

Study 1's answer: empty spacetime stores no rotation; a gyroscope keeps an angle; strong enough light becomes a
spinning hole. The survey (this session, 18 Dec) sorted every known confinement mechanism by what it needs:

| Mechanism | Examples outside gravity | In gravity | Status for us |
|---|---|---|---|
| Reflecting wall | laser cavity; black-hole bomb with a mirror (Press & Teukolsky; Cardoso et al., hep-th/0404096) | AdS boundary: weak turbulence, collapse (Bizoń & Rostworowski, arXiv:1104.3702); AdS geons survive as "islands" (Dias, Horowitz & Santos, arXiv:1109.1825; Horowitz & Santos, arXiv:1408.5906) **[read]** | no wall in our universe; matter is transparent to GWs (Garg & Dodin, arXiv:2204.09095) **[read]** |
| Mass / cutoff | plasma below the plasma frequency; post-solitons (Esirkepov et al., PRL 87, 185004) **[read]** | massive bosons bound to a hole ("gravitational atoms") | GWs are massless |
| Refraction / potential well | edge waves on beaches (Stokes 1846, Ursell 1952); equatorial Kelvin waves (Coriolis) **[read]** | stable light rings of ultracompact objects: slow (log) decay (Keir), light-ring instability debated (Cunha et al. 2023; Marks et al., arXiv:2504.17775; arXiv:2508.11527) **[read]** | **the one place GR confines waves without a wall** (P4) |
| Self-trapping (nonlinearity) | optical spatial solitons, stable only in 2D; collapse in 3D **[read]** | geons evolve on their wave period (Perry & Cooperstock, gr-qc/9810045); parallel light beams don't attract, antiparallel do (Faraoni & Dumse, gr-qc/9811052); critical collapse (Abrahams & Evans; Baumgarte et al., PRL 131, 181401) **[read]** | disperse or collapse: P1, P2, the rotating-light study |
| Interference | bound states in the continuum; anapoles | non-radiating configurations exist only while the source is on | not a storage route |
| Disorder | Anderson localisation | no scattering medium | none |
| Time modulation | photonic time crystals: momentum gaps, exponential gain **[read]** | parametric gain, no confinement | none |
| Waves confining matter | Paul traps (Kapitza), walking droplets | Gertsenshtein conversion GW ↔ light in a magnetic field (arXiv:2301.02072) **[read]** | P8, academic |

Order of magnitude, for every practical idea: the strength is ε ≈ G·E/(c⁴·R), and c⁴/G ≈ 1.2·10⁴⁴ J per metre.
Splitting a circular path into many weak gravitational deflections doesn't help: the total mass needed for a
closed loop is about πc²b/(2G) whatever the number of deflectors (this session's estimate, weak-field
formula pushed to its edge; order of magnitude only) **[checked]**.

## 2. The studies, in priority order

| # | Study (folder) | Question | Builds on | New software | Size |
|---|---|---|---|---|---|
| — | Rotating-light collapse (`rotating-light-collapse`, **the rotating-light plan**) | does rotation hold up collapse; what hole is left | S1–S6 (merged) | per its plan | per its plan |
| P1 | Pumping a black hole (`horizon-pumping`) | does a second burst spin the hole up; can it be overspun | the rotating-light study, stage 1 | R1.1, R1.2 | medium |
| P2 | How long light holds itself (`near-critical-light`) | lifetime of the concentrated state below threshold | the rotating-light study's stage 5 runs | R2.1 | small |
| P3 | Gyroscope memory (`spacetime-pumping`, addendum) | the angle of Study 1, measured in full GR | Study 1 runs | R3.1, R3.2 | medium |
| P4 | Waves at a light ring (`light-ring-trapping`) | does a stable light ring store pumped energy or break | boson stars (0.10) | R4.1–R4.5 | large |
| P5 | Light in a cavity, frame dragging (`cavity-dragging`) | how dragging and the gyroscope angle grow with stored light | pump crate's linear runner, R3.1 | R5.1–R5.3 | large |
| P6 | Where the recoil goes (`emitter-recoil`) | angular momentum of the machine itself | pump crate | R6.1, R6.2 | medium |
| P7 | Radiation in a perfect cavity (`cavity-collapse`) | how long a mirror can store gravitating radiation before it collapses | new 1D code in the study | R7.1 | small |
| P8 | Gravitational waves to light (`gw-photon-conversion`) | does the code reproduce Gertsenshtein conversion | Maxwell | R8.1–R8.3 | medium |
| P9 | Gravitational-wave turbulence in full GR (`gw-turbulence`) | does the dual cascade survive in full GR; does the box's expansion preempt it; coherent structures | periodic boxes (testbeds, 7g) | R9.1–R9.5 | medium |
| P10 | The memory a light pump leaves far away (`light-memory`) | displacement, spin and gyroscopic memory of light bursts, against flux balance | Ψ₄ waves, R3.1; 0.12 (2m) | R10.1–R10.4 | medium |

Suggested order: the rotating-light study (with P2 riding on its stage 5), then P1. P3 whenever a machine is free. Then P4
for original science, or P7 → P5 towards a device. P6 and P8 last. P9 (added later) is independent of the others and
novel; it can go whenever the Author wants a study outside confinement. P10 is the first case of version 0.12's
memory study.

---

## P1. Pumping a black hole with a second burst (`horizon-pumping`)

### Question
The review of 16 Dec ("The next step" 2) suggested it: once rotating light has collapsed to a spinning hole,
a second burst should raise its spin; the horizon then plays the part of the laser's mirrors. Questions:

| | Question | Measure | Rule |
|---|---|---|---|
| Q1 | Does a co-rotating second burst spin the hole up? | ΔJ_hole, Δχ between the settled hole before and after | yes if ΔJ_hole > 3 × combined error |
| Q2 | What fraction of the burst is captured? | f_E = ΔM/U₂, f_J = ΔJ_hole/J₂; the rest in the outflow through r = 12 | quoted only if the budget closes to 1% |
| Q3 | Does a counter-rotating burst spin it down? | the same with κ₂ = −1 | as Q1, sign reversed |
| Q4 | Can the hole be overspun? | bursts with naive χ_naive = (J₁ + J₂)/(M₁ + U₂)² = 1.05, 1.2, 1.5 | censorship holds if χ_final < 1 and the budget closes; record where the excess goes |
| Q5 (optional) | Superradiance: does a slow burst (ω₂ < Ω_H) take rotation out? | ΔJ_hole < 0 for κ₂ = +1 | only if the budget's error is below 0.1% of U₂ (see Stage 3) |

### Why it is worth doing
Wald's gedanken experiment (1974) and its field versions say a hole can't be overspun; tests with
electromagnetic wave packets in full 3D GR are rare **[guess: check in Stage 0]**. Q1–Q3 give the "lasting
tornado" Study 1 could not: rotation held by a horizon, raised by pumping.

### Set-up
Two of the rotating-light plan's pulses (plan section 2), superposed in the initial data. Pulse 1 at r₀ = 8 makes the hole; pulse 2
starts as an ingoing shell at r₀₂ and focuses at t ≈ r₀₂ **[read: G(u) centred at u = r₀, ingoing part
q(t + r)]**. From the rotating-light plan's scouting (plan section 9): A = 0.8, κ = 1 gives a horizon from t ≈ 20 with M ≈ 1.18
and spin 0.73 (one coarse grid) **[read]**. Pulse 2 must arrive after the hole has settled: r₀₂ ≥ t_H + 10·M_hole,
so r₀₂ = 34 for A₁ = 0.8. Recompute it from the rotating-light study's stage 3 results (the settled hole at U/U* = 1.5) and use those.

Baseline: pulse 1 A₁ = 0.8, κ₁ = 1, σ = 2, ω = 1; pulse 2 σ₂ = 2, ω₂ = 1, r₀₂ = 34.

### Software

| | What | Accepted when |
|---|---|---|
| R1.1 | `light_pulse` takes a list: `[[initial_data.pulse]]` with amplitude, kappa, sigma, r0, omega each; the flat fields superposed; one constraint solve for the sum; the output attribute records U and J of each pulse and of the sum | one entry gives the current output bit for bit; two weak pulses (A = 10⁻³) follow the exact superposition to 1% (V2's measure) to t = 45; constraints of the two-pulse data no more than twice those of one pulse |
| R1.2 | Resolution along pulse 2's path: spacing ≤ 0.5 (coarse grid; 0.4 and 0.33 on the finer ones, as the plan's) out to r₀₂ + 4σ₂ = 42, and the fine constraint solve out to at least 42. `[grid]` gives every level the same points; if a level of half-width ≥ 42 at that spacing doesn't fit (coarse: 169³ points; estimate the memory with 30 fields first), add per-level `points` to `[grid]`, or put pulse 2 on the coarse solve and show its constraints are within twice the fine solve's | V2-like weak run with pulse 2 alone: U and J kept to 2% at the centre on the coarse grid, falling at about fourth order |

Everything else exists: horizon with spin (`horizon`, `horizon_spin`), `light_budget`, `trapped`,
`negative_lapse`, `em_constraints`.

### Stages and runs

| Stage | Runs | Grid |
|---|---|---|
| 0 | Literature check (Wald 1974; Sorce & Wald 2017; numerical overspinning attempts with fields; cite search on the rotating-light plan's four papers) | — |
| 1 | Validation: R1.1/R1.2 tests; pulse 1 alone, the hole's M, J, χ settle (the rotating-light plan's V6/V7 criteria) | coarse, medium |
| 2 | Q1–Q3: A₂ = 0.2, 0.4, 0.6 with κ₂ = +1 and −1 | coarse scouting; the A₂ = 0.4 pair on three grids |
| 3 | Q4: A₂ chosen for χ_naive = 1.05, 1.2, 1.5 (compute from the constraint-solved M and J of R1.1's attribute) | medium; the 1.2 case on three grids |
| 4 (optional) | Q5: ω₂ = 0.15, σ₂ = 12, r₀₂ = 60, κ₂ = +1 (Ω_H ≈ 0.18 for χ = 0.73, M = 1.18) | only if Stage 2's budget error < 0.1% of U₂ |

### Predictions, to confirm or replace before Stage 2
**[guess]** At ω₂ = 1 ≫ Ω_H most of a focused l = 1 burst is captured: f_E between 0.5 and 0.9, f_J similar.
Co-rotating bursts raise χ, counter-rotating ones lower it. In Q4 the hole stays below χ = 1; the excess J leaves
with the outgoing part of the burst. The superradiant gain at Mω ≈ 0.2, χ ≈ 0.7 is at most about 1% of U₂,
probably below the budget's error, hence Stage 4 is optional.

### Measures
Hole: M_irr, J, χ from the horizon every 0.5 once found; M² = M_irr² + J²/4M_irr². Light: `light_budget` with
spheres 6, 10, 12, 40 (40 sees pulse 2 come in). Budget: J_hole + J_light_inside + J_out(12) = J₁ + J₂ to 1%.
Gravitational waves as the remainder, as in the rotating-light plan section 7.

### Gates
Gate 1 after Stage 1; Gate 2 after Stage 3 with every run in one table (grid, A₁, A₂, κ₂, ω₂, outcome, budgets, M, J, χ
before and after).

---

## P2. How long light holds itself together (`near-critical-light`)

### Question
Below the collapse threshold, how long does focused light stay concentrated, as a function of
δ = (A* − A)/A*? Critical phenomena predict that tuning closer buys time only logarithmically. That is the
quantitative form of "geons live for a while, not for ever" (the review of 16 Dec, item 1, point 2).

This is the subcritical side of the rotating-light study's optional stage 5 and uses its runs. **It changes nothing in the rotating-light plan's
plan**: its Q5 (χ and ρ_max against |U − U*|) stays its own; P2 adds two measures and an analysis.

| | Question | Measure | Rule |
|---|---|---|---|
| Q1 | How does the hold time grow with δ? | τ½: time during which ρ_max(t) ≥ ½ of its peak; τ_α: time with α_centre < 0.5 | fit τ = a − b·ln δ over ≥ 2 decades of δ; a power law is the alternative; report both fits' residuals |
| Q2 | How strong does the curvature get? | peak of the Weyl invariant I_W = E_ijE^ij − B_ijB^ij at the centre | power law in δ over ≥ 2 decades; exponent against 2γ, γ from the rotating-light plan's Q5 |
| Q3 | Does rotation lengthen the hold? | τ½ at equal δ for κ = 1 and 0 | yes if the difference exceeds 3 × error |
| Q4 | Echoes? | oscillations of ln I_W against ln(T* − t) | count them; report the period if ≥ 2 are seen |

### Software

| | What | Accepted when |
|---|---|---|
| R2.1 | Observer `weyl_centre`: E_ij and B_ij of the Weyl tensor at the centre and their largest values over the finest box, **with the matter terms** (the vacuum form `psi4::weyl_eb` lacks them; add the electromagnetic stress), columns t, I_W, J_W, max I_W | Schwarzschild in isotropic coordinates: E_ijE^ij = 6M²/R⁶ (R areal) to 10⁻⁴ at R = 5M, fourth order; flat space with a weak light pulse: I_W equals the linearised value from the pulse's T_μν to 2% |

τ½, τ_α and the fits are a script in `tools/` that reads `light_centre` and `weyl_centre`.

### Runs
Every subcritical run of the rotating-light study's stage 5 (bisection to 10⁻⁶, κ = 1 and 0, medium grid), each continued until
the rotating-light plan's dispersal rule holds (largest density below 1% of its peak, α > 0.9 everywhere). Add `weyl_centre` to
those run files before they start; if they have already run, resume them from their checkpoints with the observer
added (an observer added on resume must not change the evolution: check bit for bit on one run).

### Predictions
**[guess]** τ grows like −ln δ with a slope of order 1/γ in units of the pulse's crossing time; at δ = 10⁻⁶ the
hold is a few times longer than at δ = 10⁻², not orders of magnitude. Rotation lengthens it by less than 50%.

---

## P3. The gyroscope's angle in full GR (addendum to Study 1, `spacetime-pumping`)

### Question
Study 1's result 2 ("what lasts is an angle") rests on the linear-gravity program of the 16 Dec review (review 16 Dec, item 2.2:
about 5–6·ε per turn on two grids) and, in the study's own runs, only on an estimate from the light's momentum
(`omega_qs`, about 2.9·ε) **[read]**. Finding 2.1 also notes that the direction of dragging was never measured in
the evolved field. P3 measures both in the nonlinear code. Study 1 is completed (16 Dec): reopening its item 2 is
the Author's decision.

| | Question | Rule |
|---|---|---|
| Q1 | Net angle per turn after the light has left | quote with error from three grids; compare with 5–6·ε |
| Q2 | Linear in ε? Equal for each turn? Stays after the light left? | slope from the ε ladder; turn-to-turn change below 3 × error counts as equal; late drift below 1% of the angle |
| Q3 | Sign of the dragging rate while the light passes | sign of dφ/dt during each turn, at every resolution |
| Q4 | First nonlinear correction | angle/ε − slope against ε up to ε = 0.27 |

### Software

| | What | Accepted when |
|---|---|---|
| R3.1 | Observer `gyroscope` (core, usable by every run): a test gyroscope released at rest at a point; integrates its geodesic and parallel-transports its spin S^μ with the 4D Christoffels built from α, β, γ_ij, K_ij and ∂_tγ_ij = −2αK_ij + L_βγ_ij (fourth-order interpolation to the point, RK4 in step with the evolution); keys `position`, `spin` (initial direction); columns t, x^i, S^i in an orthonormal triad aligned with the coordinate axes by Gram–Schmidt, the angle φ about z from the initial direction | (a) flat space with a gauge pulse: φ stays 0 to 10⁻¹⁰; (b) a spinning Bowen–York puncture (M = 1, J = 0.1), gyroscope released at rest on the spin axis at z = 30, falling: φ(t) equals ∫2J/z(t)³dt along the computed path to 5% while z > 10 (weak-field Lense–Thirring on the axis, no geodetic part there); (c) S·S and S·u conserved to 10⁻⁸; CPU = GPU bit for bit |
| R3.2 | Study 1's pump trains on the registry: the pump crate's packets and trains as an `InitialDataEntry` (and its linear runner reachable from the one loop if Q1 needs the linear partner), so the runs go through the one loop with `gyroscope` | initial data equal bit for bit to `numerical-relativity-pump`'s; one Phase D run file evolved through the registry equals the legacy runner bit for bit, or the difference is explained and below 10⁻¹² relative |

The gyroscope at the centre of the ring is in free fall by symmetry only on average; R3.1 follows its actual
path, so the small kicks of single pulses are included. The angle is read where the field at the gyroscope has
returned to flat (the 16 Dec review: before and after, the field is zero, so the angle is coordinate-free) **[read]**.

### Runs
Phase D's baseline protocol (K = 1, linear polarisation) and the equal-turn runs K = 3: ε ≈ 10⁻³, 10⁻², 3·10⁻²,
0.095 (and 0.27 for K = 3), on the three grids of Phase D's confirmation (h = 0.2, 0.149, 0.12, half-width 15),
plus the box test X2 (half-width 22.5) at one ε. Each with its linear partner, as the study did. The 16 Dec review's
linear program is not in the repository: ask the Author whether it can be added
(`~/runs/review_gyro_collapse/` on iconia), as a check of R3.1 in the linear code.

### Predictions (write these into the plan with the date before running)
From the 16 Dec review's linear runs **[read]**: positive (the sense of the light's rotation), about 5–6·ε per turn, equal per
turn when turns are equally focused, stays after the light left. **[guess]** nonlinear correction negative and of
order ε² with a coefficient of order 1.

---

## P4. Waves at a light ring (`light-ring-trapping`)

### Question
Horizonless ultracompact objects have a pair of light rings; the inner one is stable and traps waves, which then
decay no faster than logarithmically (Keir) **[read]**. Whether this leads to a nonlinear instability is disputed:
Cunha et al. (2023) found one in ultracompact boson and Proca stars; Marks, Staelens, Evstafyeva & Sperhake
(arXiv:2504.17775) found thin-shell solitonic stars with light rings on the stable branch stable over long times;
arXiv:2508.11527 reports slow decay of perturbations in spinning stars **[read]**. This is the only mechanism in GR
that confines waves without a wall. Questions:

| | Question | Rule |
|---|---|---|
| Q1 | Does roemer reproduce the published stable and unstable cases? | same verdict as the paper, on three grids |
| Q2 | How fast does a non-spherical perturbation placed at the stable light ring decay? | energy in a shell about r_LR against time; fit log, power law, exponential; report the best by residuals over ≥ 1 decade of time |
| Q3 | Pumping: does energy fed in at the light ring's orbital frequency accumulate, saturate, or trigger collapse? | stored energy against number of kicks; collapse by the rotating-light plan's collapse rule (plan section 3) |
| Q4 | Control: the same with a mini boson star (no light ring) | the decay must be clearly faster than in Q2 |

### Software

| | What | Accepted when |
|---|---|---|
| R4.1 | Light rings of a `BosonStar`: extrema of α(r)/r in polar-areal coordinates (the minimum is the stable ring, the maximum the unstable one), reported with M, ω, r₉₉ | Schwarzschild exterior gives r = 3M; for the stars of R4.2 the radii of the paper to 1% |
| R4.2 | Thin-shell solitonic stars: the shooting solves σ₀ = 0.06 and 0.08 (Marks et al.'s two models, their Table I), which have steep shells | M and ω to 0.1% of the paper; radial step converged to 10⁻¹⁰ |
| R4.3 | A perturbed star: δΠ = ε_p f(r) Y_ℓm added to the star's momentum (f a Gaussian at r_LR, width w), then the constraints re-solved (conformal thin sandwich or CTT with the complex scalar as source) | the unperturbed case returns the equilibrium data to 10⁻⁸; constraints after the solve at the level of the equilibrium data |
| R4.4 | Observer `shell_energy`: energy (√γ(αρ − β^jS_j)) and Noether number of the field in spherical shells [r₁, r₂] about the star's centre; columns per shell | a static star: constant to the evolution's error; sums over shells equal the totals of `noether` |
| R4.5 | Pump: a driving term in ∂_tΠ, ε_d g(r) Y₂₂ cos(Ω_LR t) for t in [t₁, t₂] (Ω_LR the ring's orbital frequency); run-file keys for amplitude, profile, window; recorded in the output (it injects energy and isn't covariant: name it a model) | with ε_d = 0 bit for bit the unpumped run; energy injected (∫ of the work) equals the change of `shell_energy` + outflow to 2% on a weak case |

Combined matter (light pulses on a boson-star background) would be a cleaner pump but needs two matters on one
grid, which the software doesn't have; R4.5 avoids it.

### Stages and runs

| Stage | Runs | About |
|---|---|---|
| 0 | Literature check: Cunha et al. 2023, Marks et al. 2025, arXiv:2508.11527, Keir, Cardoso et al. 2014 (long-lived modes and nonlinear instabilities); has anyone driven a light ring? | — |
| 1 | Q1: the two models of Marks et al. and Cunha et al.'s unstable model, unperturbed and with their perturbation, to the paper's end time (tμ ~ 10⁴) | estimate GPU time from one short run first; three grids for the verdict |
| 2 | Q2 and Q4: ℓ = m = 2 perturbation at r_LR, ε_p = 10⁻⁴, 10⁻³, 10⁻²; mini star control | medium grid; one ε_p on three |
| 3 | Q3: pump at Ω_LR with ε_d in three steps, windows of 10, 30, 100 orbital periods | medium |

### Predictions
**[guess]** Q1 follows Marks et al. for their models. Q2: slower than exponential, close to logarithmic at small
ε_p; faster at larger ε_p. Q3: energy accumulates at first, then either saturates by leaking through the
unstable ring or the star migrates/collapses; which one is the result.

### Gates
Gate 1 after Stage 1 (if roemer disagrees with the published verdicts, stop and review before anything else).

---

## P5. Light in a cavity and the frame dragging it makes (`cavity-dragging`)

### Question
The review of 16 Dec (item 1, point 3): light can be stored between mirrors, and the dragging then grows with the light
stored; that is the laser's route, at order ε. This is the only route that could ever be practical, so P5 puts
numbers on it in linear gravity.

| | Question | Rule |
|---|---|---|
| Q1 | Dragging rate at the centre against stored angular momentum J_EM | slope against the prediction below, to 5% |
| Q2 | Build-up: pumped K times into a leaky cavity, does J_EM and the dragging rate grow and saturate as a driven oscillator with the cavity's Q? | fit of J_EM(t) to the driven-damped form; Q from the decay after pumping stops |
| Q3 | After the cavity is emptied, does the gyroscope angle stay at ∫Ω dt? | late drift below 1% |
| Q4 | Engineering: the angle per joule stored per second for R = 1 m | in SI units, with the formula behind it |

### Prediction (to be refined before the runs)
For a slowly rotating thin shell the interior dragging is ω = 2GJ/(c²R³) in the weak field (Brill–Cohen,
J = (2/3)MR²Ω_s) **[checked: algebra]**. Light in the cavity isn't a shell: compute ω(0) from the stored field's
angular-momentum density with the linear Green's function, before the run.

### Software

| | What | Accepted when |
|---|---|---|
| R5.1 | A perfectly conducting wall for Maxwell on an embedded sphere (or cylinder) of radius R_c in the pump crate's flat-space Maxwell solver (E tangential = 0, B normal = 0; staircase or immersed boundary), with optional circular apertures (polar caps) for injection and leakage | cavity modes TE/TM of a sphere: frequencies to 0.1% at the finest grid, converging; energy kept to 10⁻⁶ per period without apertures |
| R5.2 | The wall's stress as a source of linear gravity: a membrane stress T_wall^ij on the shell with ∂_j(T_EM + T_wall)^ij = 0, so linearised Einstein stays consistent | without R5.2 the momentum constraint of the linear runner grows at the wall (show it); with it, it stays at the level of a run without walls |
| R5.3 | `gyroscope` (R3.1) in the linear runner | as R3.1 (a)–(c) in the linear code |

### Runs
Linear gravity, so ε scales out: a rotating TE₁₁ mode (m = 1) stored without apertures (Q1); the pump of
Study 1 fired into a cavity with apertures at K = 1, 3, 10 turns (Q2); apertures opened after pumping (Q3). Three
grids for each quoted number.

---

## P6. Where the recoil goes (`emitter-recoil`)

### Question
The review of 16 Dec (item 1, point 4) **[read]**: angular momentum is conserved, so when light carries +J away, −J
stays in the emitters; in a real machine the lasting rotation is the ring's own recoil. Study 1's data contain no
emitters. P6 shows the balance in a model with sources.

### Software

| | What | Accepted when |
|---|---|---|
| R6.1 | Prescribed, conserved currents J^μ as a source of Maxwell in the pump crate (emitters as antennas: an oscillating current loop per emitter, phases as Study 1's pump), with their supports' stress (as R5.2) so the source of linear gravity is conserved | a single oscillating dipole: radiated power equals Larmor's to 1%, converging |
| R6.2 | Observer `source_torque`: torque and force on the currents from the Lorentz force density, integrated in time | for one emitter, ∫torque dt = −(J radiated) to 1% |

### Runs and rule
Study 1's baseline protocol emitted by R6.1's currents, linear gravity, three grids. Rule: J_emitters + J_light
+ J_out = 0 to 1% at all times; the gyroscope (R3.1) at the centre and at the emitters' radius reported as well.
**[guess]** The angle at the centre equals P3's to the error; the emitters' counter-rotation is the lasting part.

---

## P7. Radiation in a perfect cavity (`cavity-collapse`)

### Question
With a perfect mirror, gravitating radiation is confined, but in AdS a generic perturbation of size ε collapses
after a time of order ε⁻² (Bizoń & Rostworowski, arXiv:1104.3702; the same instability was reported for flat space
in a cavity by Maliborski, PRL 109, 221101, 2012) **[read the first; recall the second: check]**. So even an ideal
mirror stores gravitating radiation only for a limited time. P7 measures that storage time in the units that
matter for P5, and gives roemer a benchmark of mirrors and weak turbulence.

| | Question | Rule |
|---|---|---|
| Q1 | Reproduce Bizoń & Rostworowski's horizon-formation times against ε (AdS₄, Gaussian data as theirs) | their numbers to 5%, converging |
| Q2 | Flat space in a cavity with a Dirichlet mirror at r = R: collapse time t_H(ε) | t_H ∝ ε^p; p from ≥ 1.5 decades of ε, against p = −2 |
| Q3 | Storage time in crossing times for ε = 10⁻³⁸…10⁻¹⁰ by extrapolation, i.e. for any laboratory cavity | stated with the fit's range of validity |

### Software

| | What | Accepted when |
|---|---|---|
| R7.1 | A 1D spherically symmetric Einstein–massless-scalar code in the study's own crate (polar-areal slicing, fourth order in space, RK4), with two boundary options: AdS (Λ < 0, compactified radius, reflecting boundary) and flat with a mirror at r = R (φ = 0) | the constraints converge at fourth order; mass conserved to 10⁻⁸ over 100 crossings at ε = 10⁻²; the linear spectrum of the cavity (ω_n) to 10⁻⁶ |

No change to the core: spherically symmetric scalar collapse is outside the 3D solver's purpose, and the study
code depends on nothing but the standard library (or the tensor crate).

### Runs
CPU only. Q1: ε ladder of the paper; Q2: ε = 0.01…0.3 in steps of √2, three resolutions each.

---

## P8. Gravitational waves to light (`gw-photon-conversion`)

### Question
A static magnetic field converts gravitational waves into light (Gertsenshtein 1962; Palessandro & Rothman,
arXiv:2301.02072) **[read]**. The conversion is far too weak for storage; P8 is a check that roemer's
Einstein–Maxwell coupling gets a known cross-coupling right, and it brings a standard initial-data kind.

### Software

| | What | Accepted when |
|---|---|---|
| R8.1 | Initial data `teukolsky_wave` in run files: Teukolsky's linearised quadrupole wave (1982), amplitude and width as keys. **The wave already exists** as test Z4 in `solver/src/z4c_grid.rs` (`teukolsky_h`, `teukolsky_wave_converges`) and in the Ψ₄ checks (`psi4.rs`); only the run-file kind is missing (correction of 18 Dec, 14:40) | the run-file kind gives the test's data bit for bit; at amplitude 10⁻⁶ the evolved wave equals the analytic one to fourth order |
| R8.2 | Maxwell as a test field (no back-reaction): `[light] backreaction = false` | with back-reaction off, the metric evolution is bit for bit the vacuum run's |
| R8.3 | A prescribed static current (a long solenoid or a set of loops) as Maxwell's source, so a region of uniform B exists in vacuum | the static B inside to 0.1% of μ₀nI's analogue in Gaussian units; div B at the level of R5.1's tests |

### Rule
The converted electromagnetic energy against the analytic formula, derived in the study's plan from
Palessandro & Rothman before the runs: agreement to 5% on three grids; linear in the wave's amplitude and
quadratic in B·L.

---

## P9. Gravitational-wave turbulence in full GR (`gw-turbulence`)

Added 18 Dec 2026, 15:30, at the Author's request. Not a confinement mechanism (see below), but an open question
roemer is well placed to answer.

### Question
Weak gravitational waves interact by four-wave resonances (three-wave resonances are absent); the theory predicts a
direct cascade of energy to small scales and an inverse cascade of wave action to large scales (Galtier &
Nazarenko, PRL 119, 221101, 2017, arXiv:1703.09069) **[read]**. Every simulation so far uses a reduced metric: a
diagonal g_ij(x, y, t) in a periodic box with a dissipative term (Galtier & Nazarenko, PRL 127, 131101, 2021,
arXiv:2108.09158), and the Hadad–Zakharov diagonal metric with one Killing vector (Gay, Babichev, Galtier & Noui,
arXiv:2603.29699, 2026), whose authors call their system an approximation to Einstein's equations and report
intermittent, long-lived coherent structures **[read]**. Nobody seems to have done it with the full equations, both
polarisations, in three dimensions **[guess: Stage 0 checks]**.

**Why it is not confinement:** "inverse" means towards the largest scales the box allows, which spreads action out
in space; and the cascade needs a box (periodic) to keep the waves interacting. Turbulence presupposes confinement.

### A problem to settle first (Q0) **[checked: estimate]**
A periodic box with gravitational waves is a closed universe (a 3-torus). On it the Lichnerowicz equation with a
flat conformal metric, 8Δψ = (2/3)K²ψ⁵ − ĀᵢⱼĀⁱʲψ⁻⁷, integrated over the box gives 0 = (2/3)K²∫ψ⁵ − ∫ĀᵢⱼĀⁱʲψ⁻⁷:
**with waves present, K cannot vanish**. The box must expand or contract. With the waves' energy density
ρ ≈ ω²h²/32π, Friedmann gives H ≈ ωh/√12 ≈ 0.29·ωh, an e-folding in about 5 wave periods at h = 0.1, while
four-wave transfer takes of order h⁻⁴ periods (10⁴ at h = 0.1). So in full GR the expansion (or contraction) may
preempt the weak cascade entirely; the reduced models may hide this in the mean of their diagonal metric or in the
dissipation. That is the first question, and possibly the main result.

| | Question | Measure | Rule |
|---|---|---|---|
| Q0 | Does the mean expansion or contraction preempt the cascade? | H(t) = −K/3 against the spectral transfer rate (flux through k₀) | preempted if the energy at k ≠ k₀ stays below 1% of the total by the time the comoving amplitude has halved |
| Q1 | Dual cascade in full GR? | shell-averaged spectra E(k), N(k) = E/ω in comoving wavenumbers; frequency–wavenumber spectrum | slopes with errors against the Kolmogorov–Zakharov predictions (inverse: wave action ∝ k^(−2/3), as confirmed in the reduced model; direct: the reduced model's k^(−3/2) against the predicted k⁰) |
| Q2 | Long-lived coherent structures? | box maxima, positions and PDF of the Weyl invariant I_W; structures tracked in time | a structure counts if it keeps ≥ 5 × the box's RMS of I_W for ≥ 10 linear periods, on three grids |
| Q3 | Strong amplitude, contracting box: condensate, black holes, or crunch? | horizons searched at the maxima of Q2; α_min; spectra | collapse by the rotating-light study's rule (its plan, section 3) |
| Q4 | Does the second polarisation matter? | Q1–Q2 with "+" only, against both | difference beyond 3 × error |

### Software

| | What | Accepted when |
|---|---|---|
| R9.1 | Initial data `gw_random`: a random transverse-traceless field in a periodic box (spectrum: a band about k₀ with width and amplitude; polarisation content "both" or "plus"; seed; "expanding" or "contracting"); conformal metric δ + h^TT, Ā from ∂ₜh^TT made transverse-traceless with respect to the conformal metric (periodic vector solve), constant K from the averaged Hamiltonian constraint, ψ from the periodic Lichnerowicz equation. Reuse the cosmology item's Gaussian random field (7g, rustfft) | constraints converge at fourth order; at h = 10⁻⁶ the data equal the sum of plane waves to 10⁻¹⁰; the same seed gives the same data bit for bit, CPU and GPU |
| R9.2 | Observer `spectra`: 3D FFT of the conformal metric's TT part and its time derivative, shell-averaged E(k) and N(k) in comoving k (with the scale factor from the mean of det γ), every `every`; time windows kept for a frequency–wavenumber spectrum; HDF5 output | one plane wave: a single spike at its k with its energy to 1%; Parseval to 10⁻¹²; CPU = GPU |
| R9.3 | Observer `extremes`: over the whole box the largest I_W (R2.1 extended to the box), its position, a histogram of I_W, α_min and its position | as R2.1's tests; positions exact on a planted Gaussian bump |
| R9.4 | Horizon search in a periodic box at given candidate centres (from R9.3, once α_min < 0.3), interpolating across the faces | a Brill–Lindquist hole far from the faces found as without periodicity; the same hole shifted across a face found with the same mass to 10⁻⁶ |
| R9.5 | The small-scale sink documented: Kreiss–Oliger dissipation as the "dissipative term" of the reduced models, optionally a stronger high-k filter (`[evolution] filter`) | the decay of a single linear wave equals the dissipation's analytic damping to 1% |

Periodic boxes exist (one level only, CPU and GPU: the standard testbeds and the cosmology item 7g) **[read]**.

### Stages and runs

| Stage | Runs | Grid |
|---|---|---|
| 0 | Literature check: citations of the three papers above; how the reduced models treat the mean expansion; any full-GR attempt | — |
| 1 | Validation: R9.1–R9.5 tests; one plane wave for 100 periods (dispersion, damping); the Q0 estimate checked at h = 10⁻³ | 128³ |
| 2 | Q0: band at k₀ = 16 (box units), h = 0.03, 0.1, 0.3, expanding and contracting | 128³, 192³, 256³ (points only) |
| 3 | Q1, Q2, Q4: where Stage 2 shows transfer; "+" only against both | as stage 2 |
| 4 | Q3: contracting, h = 0.3 and above, to collapse or crunch | 256³ |

Cost: 256³ ≈ 1.7·10⁷ points at about 13 ns per point and right-hand side (the 4090's figure in the rotating-light
plan, section 6), four evaluations per step and 64 steps per period at k₀ = 16: about one minute per period. Fits
the RTX 4090 (about 15 GB at 256³ with 22 fields); measure before Stage 2.

### Predictions
**[guess]** Q0: at h ≤ 0.1 the expansion wins and the spectrum only redshifts; in a contracting box the waves
blueshift, the amplitude grows, and transfer appears before the crunch. Q2: structures appear only in the
contracting runs. Q3: black holes form at the strongest maxima before the crunch for h ≳ 0.3.

---

## P10. The memory a light pump leaves far away (`light-memory`)

Added 18 Dec 2026, 15:35, at the Author's request. Planned as the first case of the gravitational-wave memory study
of version 0.12 (Studies: "Gravitational-wave memory"), so it waits for that version's extraction at null infinity
(2m), or runs earlier at finite radii with extrapolation and a stated error.

### Question
After a burst has passed, spacetime is flat again; what remains is a permanent offset, the memory: displacement
memory for initially comoving observers, spin memory from the radiated angular momentum (Pasterski, Strominger &
Zhiboedov, arXiv:1502.06120), and the orientation memory of a gyroscope far away, whose linear part is the spin
memory and whose quadratic part measures the burst's net helicity (Seraj & Oblak, arXiv:2112.04535, JHEP 11 (2023)
057) **[read]**. Electromagnetic radiation that reaches null infinity makes nonlinear (null) memory as gravitational
waves do (Bieri & Garfinkle); the linear and null memories are distinct effects **[read]**. Study 1's pump sends
light to infinity, so it must leave all three memories there, adding up with every burst: the far-field relative of
Study 1's gyroscope angle at the centre. Memory has not been observed (no evidence in the third LVK catalogue,
arXiv:2404.11919; population evidence expected after about 2000 events, Mitman, Isi & Farr, PRD 114, 064016, 2026)
**[read]**. Numerical memory has been computed for binary black holes (Mitman et al., arXiv:2007.11562); for light
sources it seems to have been treated only analytically **[guess: Stage 0 checks]**.

| | Question | Measure | Rule |
|---|---|---|---|
| Q1 | Displacement memory of the pump and of a rotating-light burst | ΔC_AB on the sphere at infinity (from h = ∫∫Ψ₄), its l = 2…6 modes | equal to the flux-balance prediction from the energy flux of light plus gravitational waves to 5%, on three grids |
| Q2 | Spin memory | the curl part, from the angular-momentum flux | as Q1 |
| Q3 | Gyroscopic memory | far gyroscopes (R3.1) at r = 60, 90, 120 on several directions, angle × r extrapolated | equal to Seraj & Oblak's formula (linear + helicity term) to 5% |
| Q4 | Does it add up per burst? | Q1–Q3 after K = 1, 2, 3 turns | linear in K within 3 × error |
| Q5 | Light against gravity | the share of the memory from the light's flux against the gravitational waves' | reported with errors; the light dominates at weak ε **[guess]** |

### Software

| | What | Accepted when |
|---|---|---|
| R10.1 | Memory from Ψ₄: strain by double time integration with drift control (fixed-frequency integration, or matching to the flux-balance value at late times as in the binary-black-hole literature), modes l ≤ 6, at each extraction radius and extrapolated in 1/r | a Teukolsky wave (R8.1) gives zero memory to its error; a binary-black-hole run of Study 3 gives the published memory to 10% (finite radii) |
| R10.2 | Flux-balance prediction: the memory from the energy and angular-momentum flux through the extraction spheres, light included (the light's stress tensor from the light extension) | on a weak light pulse, the prediction from the light alone equals the linear-theory memory of the pulse to 1% |
| R10.3 | `gyroscope` (R3.1) at large radius, many at once, with the triad tied to the distant stars | as R3.1; for a weak pulse, the angle × r equals Seraj & Oblak's linear term to 5% |
| R10.4 | (0.12) Cauchy-characteristic extraction (2m), for the final numbers | per 2m |

### Runs
Study 1's baseline pump (K = 1, 2, 3) and two rotating-light bursts below threshold (the rotating-light study's
data, κ = 1 and 0), with extraction spheres out to r = 120 (box and refinement extended accordingly), three grids.
Weak ε first (ε ≈ 10⁻³, linear regime), then the strongest below collapse.

### Predictions
**[guess]** Memories linear in the radiated fluxes, adding per turn without gain; the gyroscopic memory's helicity
term follows the light's circular polarisation (zero for linear polarisation, opposite for κ → −κ); everything of
order ε, tiny in SI units (as Study 1's angle).

---

## 3. Requirements in one table

| R | Piece | Studies | Core or extension | Size |
|---|---|---|---|---|
| R1.1 | `light_pulse` with several pulses | P1 | light extension | S |
| R1.2 | Resolution out to r ≈ 42 (per-level points, if needed) | P1 | core `[grid]` | M |
| R2.1 | `weyl_centre` with matter terms | P2 (and any collapse study) | core observer | S |
| R3.1 | `gyroscope` (geodesic + parallel transport) | P3, P5, P6 | core observer | M |
| R3.2 | Pump trains on the registry | P3, P6 | pump extension | M |
| R4.1 | Light-ring finder for boson stars | P4 | core (boson stars) | S |
| R4.2 | Thin-shell solitonic stars solve | P4 | core (boson stars) | M |
| R4.3 | Perturbed star with constraints re-solved | P4 | core (initial data) | L |
| R4.4 | `shell_energy` observer | P4 | core observer | S |
| R4.5 | Driving term for the complex scalar | P4 | extension | M |
| R5.1 | Conducting walls for Maxwell | P5 | pump extension (flat-space Maxwell) | L |
| R5.2 | Wall stress in linear gravity | P5, P6 | pump extension | M |
| R5.3 | `gyroscope` in the linear runner | P5 | pump extension | S |
| R6.1 | Prescribed conserved currents | P6, P8 (R8.3) | Maxwell, core | M |
| R6.2 | `source_torque` observer | P6 | pump extension | S |
| R7.1 | 1D Einstein–scalar code | P7 | the study's own crate | M |
| R8.1 | `teukolsky_wave` as a run-file kind (the wave exists as test Z4) | P8 (and validation) | core initial data | S |
| R8.2 | Maxwell without back-reaction | P8 | core option | S |
| R8.3 | Static current source | P8 | core, shares R6.1 | S |
| R9.1 | `gw_random` initial data in a periodic box (CMC, Lichnerowicz) | P9 | core initial data | M |
| R9.2 | `spectra` observer (FFT, shell averages, k–ω) | P9 | core observer | M |
| R9.3 | `extremes` observer (box maxima, PDF of I_W) | P9 | core observer, shares R2.1 | S |
| R9.4 | Horizon search in a periodic box | P9 | core (horizons) | S |
| R9.5 | Small-scale sink documented, optional filter | P9 | core option | S |
| R10.1 | Memory from Ψ₄ (double integral, drift control) | P10 | core (waves) | M |
| R10.2 | Flux-balance memory prediction, light included | P10 | light extension + core | M |
| R10.3 | Many far gyroscopes, triad tied to distant stars | P10 | core, shares R3.1 | S |
| R10.4 | Cauchy-characteristic extraction | P10 | roadmap 2m (0.12) | L |

Does **not** exist today **[read, 18 Dec, main 488eaa6]**: reflecting boundaries (`Z4cBoundary` has `Periodic` and
`Sommerfeld` only), a cosmological constant, a gyroscope, gravitational-wave initial data in run files (a Teukolsky wave exists only inside test Z4),
two matters on one grid, vacuum Maxwell with a background field or sources. Exists: Z4c with Maxwell and
divergence cleaning, the light extension (S1–S5), horizons with spin, Ψ₄ waves, boson and Proca stars (mini,
self-interacting, solitonic), XCTS, the pump crate's nonlinear and linear runners with Komar and S_V.

## 4. Not proposed, and why
- **Superconducting mirrors for gravitational waves** (Chiao et al., arXiv:0903.0661): unconfirmed and disputed;
  dropped at the Author's request (18 Dec).
- **AdS in 3D**: P7 does the physics in 1D at a fraction of the cost; a 3D cosmological constant would be a large core
  change for a benchmark.
- **Vacuum geons in flat space**: excluded as lasting objects by the theorems the 16 Dec review cites (review item 1, point 2);
  P2 measures how long the nearest thing lasts.

## 5. On the roadmap
The requirements are open items 8a–8aa of `roadmap_progress.md` (section 8, after 1.0; added 18 Dec 2026 at the Author's request).
