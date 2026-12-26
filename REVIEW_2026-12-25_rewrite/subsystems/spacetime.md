# Spacetime

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.
>
> **Later note of the lead reviewer:** Below, "NewRad with power 1" stands among the things to keep, because it leaves a constant metric alone. The same property is its weak point: nothing pulls a
> constant offset back, so fields drift in long runs. The project found that on 25 December with a star at rest, this report did not (`../09_state_25_december.md`).

All paths are relative to the source folder at commit `343083a0`; "main" is `origin/main` at `517c66a6`. Probes and logs are in
the review's scratch folder under `evidence/spacetime/` (written `A/` below).

| No. | Severity | Claim | Evidence | On main |
|---|---|---|---|---|
| SPT-3 | medium | χ ≤ 0 at one point gives NaN as soon as a Maxwell, scalar or Proca field is there | RUN | yes |
| SPT-4 | medium | harmonic slicing: the outer boundary returns 17 % of a lapse wave | RUN | yes |
| SPT-5 | medium | no unit test checks the constraint terms; 15 of 15 wrong versions pass | RUN | yes |
| SPT-7 | medium (speed) | nine tenths of the processor's time per point is differencing; the same bits are possible in less than half the time | MEASURED | yes |
| SPT-1 | low | CCZ4 and Z4cc are the same system | RUN | yes |
| SPT-2 | low | a "frozen" lapse or shift is changed by the dissipation and the outer boundary | RUN | yes |
| SPT-6 | low | Γ̃ = 0 on the two outer layers | RUN | yes |
| SPT-8 | low | a step makes five copies of the state and updates them on one thread | READ, MEASURED | yes |
| SPT-9 | low | `kappa1` means two different damping rates; κ₃ = 1 is not said anywhere | RUN | yes |
| SPT-10 | low | small errors in the texts | READ | yes |

The equations themselves are right in all four formulations (see "Checked and found right"). The numbers of the findings are those of the
first version; the table gives the order of severity.

## Read

In full, under `solver/src/spacetime/`: z4c.rs, z4c_grid.rs, boundary.rs, algebraic.rs, algebraic_tests.rs, damping.rs, dissipation_weight.rs, dissipation_weight_tests.rs, chi_floor.rs, adm_far.rs, adm_far_tests.rs, linear.rs, testbeds.rs, matter.rs, hyperboloidal.rs, mod.rs; `docs/guide/src/conventions.md`; `context_ai_assisted_development/02_design/ccz4_option.md`.
In part: `docs/guide/src/benchmarks.md` (formulations), `verification/published-ricci/PLAN.md`, `solver/examples/ten_checks_diagnosis.rs`, `context_ai_assisted_development/08_documentation/plan_outer_boundaries.md`, `gpu/src/z4c.cu` (searched, not read), the three earlier reviews.
Not read: `cosmology/`, `gh/`, `sgb/`.

## Findings

### SPT-1. CCZ4 and Z4cc are one and the same system in this code
- Severity: low (no wrong physics; a duplicated option that looks like an independent check)
- Evidence: RUN `A/check/identity.py` with `A/probe1`: 4000 random points (det γ̃ ≠ 1, tr Ã ≠ 0, Θ ≠ 0, Γ̂ unrelated to the metric, matter, four damping settings, two gauges). Largest difference `ccz4` − `z4cc` relative to the size of the rates: 8.7e-15 (K̂), ≤ 1.2e-15 in all other fields; at 718 points all 22 numbers are equal to the last bit. The same measure gives 1.6 to 5.5 for `ccz4` − `z4c`.
- Repeat: `python3 -I A/check/identity.py`.
- Where: solver/src/spacetime/z4c.rs:848-1043 (`z4_sc_rhs_with`), dispatch :670-673. On main: yes (z4c.rs:741).
- What happens: with K = K̂ + 2Θ every term of (s, c) = (0, 1) equals that of (1, 1). Both store K̂, advection and dissipation are linear, so the two options differ by rounding only.
- Why it matters: the guide (benchmarks.md, "CCZ4 and Z4cc") says that the formulations differ in "the constraint terms they keep". A result obtained with both is one result, not two. The design note (`ccz4_option.md:3-6`) quotes a paper in which damped CCZ4 survives the gauge wave and Z4cc does not; here the two cannot differ, so the paper's damped Z4cc may be another system. The paper could not be opened from this machine.
- Proposed change: say it in the guide now; with run-file format 4 drop `z4cc` or keep it as another name of `ccz4`. Code only; CCZ4 results unchanged. Effort S.

### SPT-2. A "frozen" lapse or shift is changed by the dissipation and by the outer boundary
- Severity: low (confirmed by running; small for resolved fields)
- Evidence: RUN `A/probe2`, sub-commands `frozen 8` and `frozen-ks`, logs `A/frozen.log`, `A/frozen_ks.log`, with `Gauge::frozen()`. Both numbers should be 0 everywhere.
  - Flat space, a smooth dip of 0.2 in the lapse and 0.05 in the shift, 33³, h = 0.5, 8 steps (t = 1). Largest change of the lapse / shift: periodic box without dissipation 0 / 0, with dissipation 0.1 4.4e-5 / 1.1e-5; radiative box (NewRad, power 1, as runs use) without dissipation 1.9e-5 / 3.5e-6.
  - A hole in Kerr–Schild coordinates, h = 0.5 M. Largest rate per M of the lapse / shift: from the dissipation (0.1) 4.7e-3 / 7.5e-3 inside the horizon and 1.7e-4 / 9.1e-4 outside; in the outer band 5.0e-4 / 8.5e-4 with NewRad, 2.1e-3 / 3.7e-3 with the plain condition.
  - The first version of this file gave 6.0e-2 for the periodic box. That test had its dip cut by the edge of the box; the numbers above replace it.
- Where: solver/src/spacetime/z4c_grid.rs:876-902 (dissipation on the whole row) and :906-923 (outgoing condition on all fields). The pointwise functions do honour "frozen" (z4c.rs:816-821, :1036-1041). gpu/src/z4c.cu has the same shape (:360, :548 pointwise; :755-774 dissipation; :829 boundary; READ). On main: yes (z4c_grid.rs:807-819, :837).
- What happens: expected, z4c.rs:350 and :430: "The lapse is not evolved", "The shift is not evolved"; actual: both change. By the form of the terms, the part from the dissipation shrinks with the spacing like the other errors and the part from the boundary does not (not measured).
- Why it matters: `lapse = "frozen"` and `shift = "frozen"` are run-file keys, and the reason to use them is a prescribed gauge. A shift that is zero everywhere stays zero, so the test problems do not show it.
- Proposed change: set the rates of frozen fields to zero after all terms, in both writings. Changes results only of runs with a frozen, non-constant lapse or shift. Speed: none. Effort S.

### SPT-3. With a Maxwell, scalar or Proca field the χ floor protects the geometry but not the matter: one point with χ ≤ 0 gives NaN
- Severity: medium
- Evidence: RUN `A/probe2`, sub-command `matter-floor`: flat 13³ box with a Maxwell field, χ of one point set by hand. χ = 1e-3 and 1e-7: finite. χ = 0: ∂_t K̂, ∂_t Θ and all of ∂_t E, ∂_t B are NaN. χ = −1e-7: ∂_t E and ∂_t B NaN. Without a matter field the same χ is replaced by 1e-6 (READ, z4c.rs:679) and the run goes on. The same with the complex scalar field of the boson stars (sub-command `small`, log `A/small.log`): χ = 0 gives 10 rates that are not finite, χ = −1e-7 gives 2, which reach all fields at the next stage. Proca and the other `Matter` types take the same metric from the same line (READ).
- Where: solver/src/spacetime/z4c_grid.rs:834 (`chi_floor.map_or(u[Z_CHI], …)`: without a cosmological floor the raw value); the kernel does the same, gpu/src/z4c.cu:728. On main: yes (z4c_grid.rs:765, z4c.cu:695).
- What happens: chi_floor.rs:3-4 says "the metric of a star's fluid and of the Maxwell field use 10⁻⁶ where χ is smaller". True for the fluid, false for the Maxwell field and every other `Matter`.
- Why it matters: `floored_chi` (z4c_grid.rs:1392-1401) was added because χ does fall below zero next to the puncture of a collapsing star. Two boson stars that merge form such a puncture too, with no guard for their field. Not shown here: a real run that reaches χ ≤ 0. The recorded head-on run that stopped "not finite, beginning at the centre of the black hole" (`plan_head_on_m11_0.14.md:8`) was put down to a grid-scale mode of φ; its plan does not say whether χ was looked at.
- Proposed change: `at_least(u[Z_CHI], chi_floor.unwrap_or(CHI_FLOOR))` in both writings. Changes results only at points with χ < 1e-6. Speed: none. Effort S.

### SPT-4. With harmonic slicing the outer boundary sends back 17 % of an outgoing lapse wave
- Severity: medium (an option; the default 1+log slicing is right)
- Evidence, two runs:
  - RUN `A/check/lapse1d.py`, one-dimensional model of the band as written (three cells, the same stencils, RK4, dissipation 0.1, normal incidence): reflected amplitude 0.170 (plain) and 0.168 (NewRad) with the code's speed √2; 0.0017 with speed 1. For 1+log the code's √2 gives 0.0017.
  - RUN `A/probe2`, sub-command `harmonic-echo`, log `A/harmonic_echo.log`: the code's own grid, 25³, h = 0.8, a spherical lapse pulse of 1e-3 in flat space. Largest lapse perturbation that returns to the centre, in units of the pulse: 0.037 (plain) and 0.038 (NewRad, power 1) with the code; 0.004 and 0.007 with speed 1 for the lapse.
- Where: solver/src/spacetime/z4c_grid.rs:913 (`if f == Z_ALPHA { SQRT_2 }` for every slicing); gpu/src/z4c.cu:829 the same. On main: yes (z4c_grid.rs:838).
- What happens: with ∂_t α = −α²K̂ the lapse moves at speed 1; a condition for speed √2 reflects (√2−1)/(√2+1) = 17 %. The correction of NewRad does not repair it.
- Related: `plan_outer_boundaries.md`, section 1 point 3, has the speed of K̂ under 1+log; harmonic slicing appears only in its proposal for a new condition on K̂ (line 127), not as a fault of today's lapse condition.
- Proposed change: take the speed from the slicing (√2 for 1+log, 1 for harmonic, none for frozen, see SPT-2), in both writings. Changes results only of runs with harmonic slicing and a radiative boundary. Effort S.

### SPT-5. No unit test checks the constraint terms of the right-hand sides off the constraint surface; 15 of 15 wrong versions pass
- Severity: medium (the terms are right today, see "Checked and found right"; a rewrite would have no net)
- Evidence (the first version of this file miscounted 14 of 15): RUN `python3 A/mut/mutate.py`, log `A/mut/mutations.log`: z4c.rs copied into a small crate with its own 11 unit tests, one term changed at a time.
  - Ten wrong versions of `z4_sc_rhs_with` pass all tests: sign of Z^i(α∂_iχ − χ∂_iα) in Θ; KΘ dropped in Θ; wrong coefficient of KΘ in K; Z·∂χ dropped in K; sign of Z_(i∂_j)χ in Ã; K for K − 2Θ in Ã; the metric's Γ in the Ricci tensor; sign of Θ∂α in Γ̂; ⅓ for ⅔ of KZ in Γ̂; the metric's Γ in the shift terms (κ₃ = 0).
  - Five of the default Z4c function pass as well: sign of ∂_iΘ in Γ̃; K̂ for K in Θ; K̂ for K in χ; sign of κ₂ in K̂; half the damping of Γ̃.
  - Two controls are caught (damping halved in CCZ4, sign of ÃÃ).
- Not run on the wrong versions: the grid tests of z4c_grid.rs and testbeds.rs and the convergence tests. `solver/tests/convergence_formulations.rs:11-13` says itself that the extra terms vanish on its solutions; a wrong coefficient of a term that is itself O(h⁴) leaves the order at 4. The golden runs have Z4c and BSSN cases, so there a changed bit is noticed, though not whether the old one was right; none has CCZ4. Comparisons of kernel and processor catch a slip in one of the two only.
- Where: solver/src/spacetime/z4c.rs:1045-1860. On main: yes.
- Proposed change: one table test for all formulations: about 20 random points with the rates computed by an independent program from the physical equations (`A/check/phys.py`, about 200 lines, can write the table). Milliseconds of test time; the same table goes through the kernel. No results change. Effort S.

### SPT-6. `fill_from_adm` leaves Γ̃^i = 0 on the two outer layers of a radiative box; the effect is small
- Severity: low
- Evidence: RUN `A/probe2`, sub-command `gamma-layers` (and `gamma-layers newrad`), logs `A/gamma_layers.log`, `A/gamma_layers_newrad.log`: a hole in Kerr–Schild coordinates, 41³, h = 0.6 M, half-width 12 M, against the same data with the layers filled by the one-sided differences of boundary.rs.
  - At t = 0: Γ̃^x on the axis is 0, 0, −0.0220 instead of −0.0179, −0.0198, −0.0220; at the first interior point ∂_t Ã_xx = 1.8e-3 instead of 2e-6 and ∂_t Θ = 1.2e-3 instead of < 1e-6.
  - Later: with the plain condition the largest |H| and |M| of the two runs agree to 8 % in every shell from t = 0.6 M on, because the condition itself makes more violation. With NewRad (power 1, as runs use) the outermost shell has |M| = 7.6e-4 against 3.9e-4 at t = 0.6 M, but from t = 1.2 M on the filled run is mostly worse (up to 3 times). So the repair does not pay.
  - Size for the data the code has (`A/check/size_layers.py`): a boosted mass has |Γ̃| ≤ 2.6e-6/M at 100 M for v = 0.1 and 2.4e-5/M for v = 0.3. Punctures, XCTS and LORENE data are conformally flat: Γ̃ = 0 exactly.
- Where: solver/src/spacetime/z4c_grid.rs:614-656; said in the comment :611-613, not in the guide. On main: yes (:552).
- Proposed change: say it in the guide (library users can fill any metric); filling the layers is not worth new digests by itself. Effort S.

### SPT-7. Nine tenths of the processor's time per point is differencing; the same bits are possible in less than half the time
- Severity: medium (speed only)
- Evidence: MEASURED `A/probe3 25 5`, log `A/cost_per_point.log` (25³, one thread, processor time, variants interleaved in one process, median of 5). The machine was loaded and single repetitions differ by up to 2.4 times, so only the large ratios mean something: 4 points at a time was 3.0 times faster here and 2.3 times in an earlier run under heavier load.

| what | µs per interior point |
|---|---|
| `Z4cGrid::rhs`, Z4c / CCZ4 | 5.2 / 5.3 |
| … without dissipation / without dissipation and shift | 4.6 / 3.0 |
| the pointwise function alone, derivatives given | 0.53 |
| same operations, field-major data, 1 / 2 / 4 / 8 points at a time | 4.8 / 2.9 / 1.7 / 1.6 |
| … each stencil value read once, 1 / 4 points at a time | 4.5 / 1.7 |
| … and mixed derivatives as a difference of a difference, 4 points | 1.6 |

- **0 of 150,898 values differ from `Z4cGrid::rhs` in any bit** for every variant but the last (that one: 1.9e-15). The pointwise function was generated from the text of z4c.rs with the number type exchanged (`A/probe3/gen.py`); the 4-point version uses AVX2 instructions without fused operations.
- Where: solver/src/spacetime/z4c_grid.rs:787-902. On main: yes (same loops).
- What it says: the gain comes from working on several points at once with field-major data (2.3 to 3 times at 4 points). Reading less does not pay by itself, and reordering the mixed derivatives is not worth new digests.
- Proposed change: see "Rewrite notes". No results change. Effort M.

### SPT-8. A Runge–Kutta step allocates five copies of the state and updates them on one thread
- Severity: low (adds numbers to C-23 and C-25)
- Evidence: READ solver/src/spacetime/z4c_grid.rs:1375-1390 with :780: four right-hand sides (`vec![0.0; …]`, one per stage) and one clone; all seven update loops are serial. MEASURED in the same run as SPT-7: one copy and four such loops cost 0.11 µs per grid point, a whole step about 21 µs per interior point. For a box of 129³ that is 0.6 % on one thread; calculated from this, not measured: 9 % of the step on 16 threads and a quarter on 64.
- On main: yes. Proposed change: two buffers kept by the stepper, updates in the same parallel loop as the right-hand side. No results change (each value is updated on its own). Effort S.

### SPT-9. The same `kappa1` damps Z twice as fast in Z4c as in CCZ4, and CCZ4's κ₃ is not mentioned
- Severity: low (texts)
- Evidence: RUN (`A/check/compare2.py`, all fields to round-off only with these values): Z4c has −2ακ₁(Γ̃ − Γ̃_d), that is Z^i decays at 2ακ₁ (z4c.rs:789); CCZ4 has −2ακ₁Z̃^i, that is ακ₁ (z4c.rs:1005). Θ decays at ακ₁(2 + κ₂) in both. The factor 2 is, as far as I remember, how the conformal Z4c equation is printed; the papers could not be opened from this machine. CCZ4 here is the fully covariant system, κ₃ = 1 in the notation of Alic et al. 2012.
- The guide (run-files.md:554) gives one rate, 2κ₁α, for all. On main: yes (code).
- Proposed change: two sentences there; if κ₃ < 1 is ever wanted for holes, it is one constant (see "Rewrite notes"). No results change. Effort S.

### SPT-10. Small errors in the texts
- Severity: low. READ.
- `docs/guide/src/conventions.md:53` calls the grid cell-centred with n odd; the points are vertices, x_i = (i − (n−1)/2)·h, and nothing requires n odd.
- z4c.rs:272 (main: :260): the comment of `CHI_FLOOR` begins with the line that belongs to `Z4C_FIELDS`.
- chi_floor.rs:3-4: see SPT-3.

## Checked and found right

- **All four right-hand sides, off the constraint surface.** An independent Python program (`A/check/phys.py`, run by `A/check/compare2.py 4 2.0`) takes random polynomial γ_ij, K_ij, Θ, Z_i, α, β^i, ρ, S_i, S_ij, forms the *physical* equations with exact derivatives (the Z4 system for CCZ4; Z4c with partial derivatives of Z; ADM plus multiples of the constraints for BSSN) and changes variables by the chain rule. No line of it comes from the conformal equations. 8064 cases: 21 sets of switched-on fields (each alone, each with the metric, all but one, all), 4 seeds, 4 gauges (1+log with both driver coefficients, harmonic slicing and shift, frozen), 4 dampings (κ₁ = 0; κ₂ = 0 and −0.6; κ₁/α with κ₂ = 0.45). Largest difference relative to the rates: 4e-13 in K̂, ≤ 1e-13 in all other fields, for `z4c` with both `ricci_gamma`, `ccz4`, `z4cc` and `bssn`.
- The matter terms, the harmonic lapse and shift, both Gamma drivers and κ₁/α are part of that check.
- Kreiss–Oliger dissipation: sign, order and normalisation (READ); the damping and the dissipation at a point depend only on that point, its stencil and the parameters, so not on the thread count, a restart, or the box layout other than through h.
- A Gamma driver too stiff for the coarsest step is refused when the run file is read (test at solver/src/run/runfile.rs:2508).
- The NewRad correction with power 1, which runs use (solver/src/run/runner.rs:262), keeps a constant metric that is not the unit metric static to 7e-16 (RUN `A/probe2 small`); the plain condition does not (8e-3). So data with another far metric, such as the adjusted superposition of boson stars, are no problem at the boundary.
- `killing_defect_storage` now adds per plane in a fixed order (was C-12).

**What must be kept.** The pointwise function apart from the grid loop; K̂ as the stored variable of all formulations; the 22 fields and their order; bits equal on processor and card; the refusals of senseless settings with the key's name; NewRad with power 1; the counted χ floor with its warning.

## Tests: what they would not catch

- A wrong constraint term in any formulation (SPT-5), in particular one that is wrong in both writings.
- A frozen lapse or shift that moves (SPT-2), a wrong speed at the boundary for harmonic slicing (SPT-4), χ ≤ 0 with a matter field (SPT-3): no test has such a set-up, as far as a search shows.
- Two options that are the same system (SPT-1): the convergence tests run both and pass both.

Four cheap tests would close this: the table of independent rates; "rates of frozen fields are exactly 0 after a whole right-hand side"; one lapse pulse per slicing through the boundary; one point with χ ≤ 0 for every `Matter`.

## Rewrite notes

**1. The family is one text with constants.** RUN `A/check/family.py`: with K = K̂ + 2Θ, Z̃^i = ½(Γ̃^i − Γ̃_d^i), Z̃_i = γ̃_ij Z̃^j, CCZ4 (and Z4cc) is today's Z4c function plus these terms, to 9e-15 at 4000 generic points with four damping settings and two gauges:

```
∂t K̂    += 2χ Z̃^k ∂kα
∂t Θ    += −αKΘ − ½α Z̃^k ∂kχ − χ Z̃^k ∂kα
∂t Ã_ij += α [Z̃_i ∂jχ + Z̃_j ∂iχ]^TF − 2αΘ Ã_ij
∂t Γ̃^i  += −2Θ γ̃^ij ∂jα − (4/3) αK Z̃^i + 2κ₃ (⅔ Z̃^i ∂kβ^k − Z̃^k ∂kβ^i)
damping of Γ̃^i: −2ακ₁ Z̃^i instead of −4ακ₁ Z̃^i
```

| constant | Z4c | CCZ4 = Z4cc | BSSN |
|---|---|---|---|
| Θ evolved | yes | yes | no |
| the four covariant lines | no | yes (κ₃ = 1) | no |
| damping of Γ̃^i, times ακ₁Z̃^i | 4 | 2 | 0 |
| Γ^k in the undifferentiated Ricci term | evolved or metric | evolved | metric |

This removes `z4_sc_rhs_with` (195 lines, z4c.rs:848-1043) and its copy in the kernel (z4c.cu:160-370). Today a new term has to be written in four places. If the constants are known when compiling, Z4c and BSSN keep every bit; CCZ4 changes in the last digits. No golden run holds CCZ4, so no recorded digest changes, but the Author should agree.

**2. One pointwise function over a number type.** `T = f64` or W numbers side by side; SPT-7 shows that the bits are the same.

```rust
pub trait Family { const THETA: bool; const COVARIANT: bool; const GAMMA_DAMPING: f64; /* 4, 2, 0 */ }
pub fn einstein_rates<F: Family, T: Real>(u: &Fields<T>, d: &Derivs<T>, m: &Matter<T>, p: &Constants) -> Fields<T>;
/// the outer boundary of one field; None: the field is not evolved
pub struct Outgoing { far: f64, speed: f64, power: f64 }
pub trait System { fn rates(&self, …); fn outer(&self, field: usize) -> Option<Outgoing>; fn end_step(&self, …); }
```

**3. One order of work per stage, the same for every system:** floor χ once and give the same value to geometry and matter (SPT-3); rates; dissipation; zero for frozen fields (SPT-2); boundary from the table `outer` (SPT-4: the slicing fills in the speed); update in the same parallel loop (SPT-8). The kernel reads the same table instead of constants in its text.

**4. What of `z4c_grid.rs` belongs elsewhere.** Of 1411 lines before the tests about 550 are the grid: storage, stencils, rates, step.

| lines | about | belongs to |
|---|---|---|
| 189-517 | constraints and their norms | analysis |
| 545-656 | filling from ADM data and from E, B | initial data |
| 926-1026 | Weyl parts | analysis (Ψ₄) |
| 1034-1118, 1215-1330 | masses, angular momentum, Komar, Killing defect | analysis |
| 1120-1213 | ADM values at a point for the fluid | a small read-only view, with one χ floor |
| 1344-1374 | divergence of a matter field | the field |

The step (:1375-1390) and the loops of testbeds.rs and linear.rs:363 are the same Runge–Kutta table written several times (gh/grid.rs:561-585 has one more by its name, not read); one stepper with two kept buffers replaces them. The one-sided stencils (boundary.rs:74) and the centred ones (z4c_grid.rs:717-766) belong in one stencil file.

**5. Size.** An estimate: pointwise family 350 lines, storage and stencils 250, rate loop 150, boundary 150, stepper 100, against about 2700 today without tests (z4c.rs 1043, z4c_grid.rs 1411, boundary.rs about 250) plus 1321 in the kernel; some 700 of them move to the analysis unchanged.

**6. Order of work.** First the table of independent rates (it protects everything after it), then the family as one text, then the order per stage, then lanes.

## Performance

See SPT-7 and SPT-8. No measurement on several threads was made; absolute times were taken on a loaded machine.

## Not checked, open questions

- `linear.rs` and `hyperboloidal.rs` were read, nothing was run; whether a user can reach them was not followed up (dropped for lack of budget).
- The published papers could not be opened from this machine. The reference is derived from the physical equations as remembered; a common misreading of a definition (such as the factor of the Z4c damping, SPT-9) would not show.
- Does a real run reach χ ≤ 0 with a scalar or Maxwell field (SPT-3)? Counting χ < 1e-6 in the finest box of one boson-star merger would settle it.
- CCZ4 with κ₃ = 1 and undivided κ₁ next to a hole over long times.
- The drift of det γ̃ and tr Ã with the option off; the right-hand side where χ is floored but its derivatives are not; the edges and corners of the NewRad band (read only).
- No kernel was run; statements about z4c.cu come from reading single places.

