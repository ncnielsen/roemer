# Imposing det γ̃ = 1 and tr Ã = 0: design, tests, predictions

Written 23 December 2026, before any code of it. An option, off by default (decision D67). Why: the robust-stability test of the ten checks
(branch `verify/ten-more-checks-0.15`, `verification/ten-checks/README.md`, row 1) failed because nothing removes the noise's violation of these two
constraints: E(1000)/E(500) = 10.7 at ρ = 1; with both imposed after every step (a trial, `PROJECT=1`) 1.99.

## 1. The key

`[evolution] impose_algebraic_constraints = true` (default `false`), in Rust `Z4cParams::impose_algebraic_constraints: bool` with
`with_impose_algebraic_constraints(on)`. The parameters reach every stepper already, so no stepper needs a new argument. It follows
`dissipation_shift_weight`, the last key of this kind:

- numerics part of a checkpoint's identity, written only when on, so identities of runs without it are unchanged; a branch may switch it, a resume may not;
- `Debug` of `Z4cParams` prints it only when on (run-file records hold that text);
- refused by name with `cowling = true` (`run/runfile/no_effect.rs`), and, as an unknown key of their own `[evolution]` tables, with
  `formulation = "gh"` and `"sgb"`, whose variables have neither constraint.

A new public field of `Z4cParams` breaks code that builds it with every field written out: changelog, "Breaking", as for `ko_shift_weight`.

## 2. What is done to a point

With d = det γ̃:

    γ̃_ij ← d^(−1/3) γ̃_ij                     (now det γ̃ = 1, so γ̃^ij is the matrix of cofactors)
    Ã_ij ← Ã_ij − ⅓ γ̃_ij γ̃^kl Ã_kl

χ, K̂, Θ, Γ̃^i, lapse, shift and matter are left as they are.

**χ is left unchanged, not γ_ij = γ̃_ij/χ.** The other choice multiplies χ by the same d^(−1/3) and gives tr Ã to K̂, so that the physical metric and K_ij do
not change. Reasons for the first:
- In the equations χ and K̂ have evolution equations of their own, which contain neither d nor tr Ã: √γ = χ^(−3/2) and K = K̂ + 2Θ are already carried, and d and tr Ã are
  two extra numbers that ought to be 1 and 0. The error sits in them (∂_t ln d = −2α tr Ã), not in χ. The second choice would move the accumulated drift into the physical
  volume and K, where nothing removes it: the very error the option is for.
- Code that needs √γ takes it from χ in some places and from det(γ̃/χ) in others; after the first choice both agree and are χ's.
- It is what the papers with a formula do for tr Ã (below); Alic et al. 2012 say "rescaling γ̃_ij" for the determinant.
- The price: γ_ij changes by the factor d^(−1/3), a change of the size of the truncation error. Matter keeps its densitised variables, so rest mass is unchanged.

**d^(−1/3) without a library function.** The card and the processor must agree to the last bit, and `cbrt`/`pow` differ between CUDA, HIP and the C library. Newton's iteration
y ← y (4 − d y³)/3 uses + − × ÷ only; d is first brought into [¼, 2) by factors of 8 (exact), then a fixed number of iterations from y = 1.

**A point whose d is not a positive finite number** is left as it is: such a state is broken, and the checks for it (non-finite values, failed recoveries) must meet it as they do now.

## 3. When: after each step of each box, not after each Runge–Kutta substep

What others do:
- Alcubierre et al. 2000 (gr-qc/0003071, Sec. on the Brill waves): Ã_ij ← Ã_ij − ⅓ γ̃_ij tr Ã "after each time step".
- Alic et al. 2012 (arXiv:1106.2254, "Constrained approach"): both, "at every integration step", trace removed and γ̃ rescaled.
- Hilditch et al. 2013 (arXiv:1212.2901, "Numerical treatment of the field equations"): "after every time step in BAM and after every Runge-Kutta substep in AMSS-NCKU": the
  same equations, both ways, compared in one paper.
- Daverio, Dirian & Mitsou 2018 (arXiv:1810.12346, Sec. on the numerical method): the trace, by the formula above, "after every Runge-Kutta sub-step". **About the determinant they say nothing**: it is listed as
  the constraint D of their system, and only the trace is said to be imposed "by hand".
- Daszuta et al. 2021 (arXiv:2101.08289): both, "at each time-integrator substep". Cao & Hilditch 2012 (arXiv:1111.2177, Sec. III and App. A): "the constraint projection step is essential"; not
  said when.

After each step, because:
1. **Order.** The state after a step is right to O(Δt⁵) locally, so is its violation; removing it changes the state by O(Δt⁵): RK4 keeps order 4, and the stars' RK3 order 3, whatever form the
   integrator has. After a substep the violation is O(Δt²). In RK4, whose stages are y₀ + c·k, that is harmless (it is RK4 of the equations with projected arguments). The stars' TVD RK3 and
   the low-storage RK4 build later stages from the *stages themselves*: a projected stage enters the sums, and the order drops to 2 unless the unprojected stage is kept too (22 more fields on the card).
2. **One rule for all integrators** (RK4, TVD RK3, low-storage RK4), all boxes, all devices.
3. **Cost.** One pointwise pass per step instead of three to five.
4. **It is enough:** in the linear equations the violation cannot arise again within a step from data without one (Cao & Hilditch 2012, Sec. III); the trial above removed the growth.

The other answer that can be defended is after every substep: every right-hand side then sees data on which Z4c is strongly hyperbolic. Within one step the violation is that of one step.

### Order of operations in a refined run

Box by box (Berger–Oliger): last Runge–Kutta sum → outer band (level 1) or band filled from the parent (finer) → **both constraints imposed at every point of the box, bands included** → (with matter: ghost cells,
cells' metric, primitives) → the state is the parent state "new" of its children.

- **Time interpolation:** children interpolate between their parent's states before the last step, before and after this one; all three have been imposed.
- **Prolongation:** interpolated values violate det = 1 by O(h⁴) in space and O(Δt³) in time (the constraints are not linear). In the band during the stages that is not removed (as before, and of the size of the
  interpolation's own error); after the last filling it is.
- **Restriction** is by injection: parent points take values that satisfy both constraints. Nothing to do.
- **Boxes that move, merge or are regridded** get new points from the parent by interpolation: these violate the constraints by O(h⁴) until the end of that box's next step. Not imposed at once: it would put the
  operation into four more places (processor, card, blocks, regrid) for one step's worth of truncation error.
- **Initial data** are not touched: the conversion from ADM variables satisfies both to round-off. Data that violate them (the noise of the robust-stability test) are imposed after the first step.
- **Matter:** the metric that the fluid sees at the end of the step (ghost cells' fall-back, recovery of the primitives, sources of the next step) is the imposed one, so the operation comes before `refresh_metric`.
- **Checkpoints** hold states after whole steps. Nothing else is kept, so a resumed run equals a straight one bit for bit.

### Many blocks

The operation reads and writes one point. A block does it on its own points when its box's step has ended (after the band), before anything of that state is sent. Halos: every stage refills them before it reads
them, from the owners, whose values have been imposed. The parents' "new" patches and the restriction are sent after it, "old" patches come from states that ended their own step. So **no new exchange**. For stars the exchange
of the points that follows the last stage must come after the operation (the cells' metric is computed from halo points too). To be shown by tests with the emulator's NaN in unfilled halos.

## 4. Paths

Processor (`solver/src`): new file `spacetime/algebraic.rs` (point function, `Z4cGrid::impose_algebraic_constraints`, a monitor of the largest violations for tests).

| path | file, function |
|---|---|
| uniform grid RK4 | `spacetime/z4c_grid.rs` `step_rk4` |
| low-storage RK4 | `run/simulation.rs` `CpuZ4c::step` |
| fixed refinement | `mesh/refinement.rs` `rk4_level` |
| tree (moving, merging, adaptive) | `mesh/refinement_tree.rs` `rk4_box` |
| star on one grid | `hydro/fluid3d.rs` `FluidZ4c::step` |
| star on a tree (also magnetised, neutrinos) | `hydro/fluid_tree.rs` `rk3_box` |
| cosmology | `spacetime/cosmology.rs` `CosmoEvolver::step` |
| testbeds | `spacetime/testbeds.rs` `step_prescribed_lapse`, `run` |

Cards (`gpu/src`, one source for CUDA, HIP and the emulator): new file `algebraic.cu`, one kernel on a brick of a field-major array, compiled with `z4c.cu`; `GpuZ4c::impose_algebraic`.

| path | file, function |
|---|---|
| uniform grid RK4, low storage | `lib.rs` `GpuZ4c::step_rk4`, `step_lsrk` |
| RAM expansion, uniform | `lib.rs` `RamExpansionZ4c::step_lsrk` (each slab after its last update, before it goes back) |
| fixed refinement, tree | `refine.rs` `rk4_level`, `refine_tree.rs` `rk4_box` (and the timed copy in `refine_tree/parts.rs`) |
| stars | `fluid.rs` `GpuFluidZ4c::step`, `fluid_tree.rs` `rk3_box`/`fill` (also with RAM expansion) |
| periodic, cosmology | `cosmology.rs` `GpuPeriodic::step` |
| many blocks | `multi/tree.rs` `advance` (timed copy in `multi/parts.rs`; the order to a second computer, `multi/pair.rs`), `multi/star.rs` `advance`/`fill`, `multi/periodic.rs` `step` |

Every one of these serves the key. Generalized harmonic, scalar–Gauss–Bonnet and the linear code do not take `Z4cParams`; their run files refuse it.

## 5. Tests

With the option off: all golden and identity records unchanged (`golden_runs`, `identity_v1_golden`, `identity_v2_golden`, `fluid_options_golden`, `golden_cards`); identity records gain lines for the new key only.

With it on:
1. The point function: det − 1 and tr Ã at round-off for random metrics with d from 10⁻³ to 10³, χ unchanged, a point with d ≤ 0 or NaN untouched; d^(−1/3) against `powf` to 4 units of the last place.
2. Convergence (D30), `tests/convergence_algebraic.rs`: gauge wave A = 0.1 (undamped, κ₁ = 0.1), shifted gauge wave, linear wave, both Gowdy, for all four formulations, order > 3.5 (linear wave > 2.8 as in the existing file); the Teukolsky
   wave; the same with refinement against the test of `convergence_refinement.rs` (its own mark). The same thresholds as the tests without the option; **no threshold is new**.
3. Both constraints below 10⁻¹³ after a step at every point: uniform, fixed refinement, moving tree, star on one grid, star on a tree; robust stability with noise.
4. A black hole and a star as short run files; a resumed run equals a straight one; a checkpoint of a run without the key refuses to resume with it.
5. Emulator: card = processor bit for bit on every path of the table, by the comparisons that the existing tests of that path use; one card = many blocks; two computers' order carries the flag.
6. Refusals by name: `cowling`, `gh`, `sgb`.

Cost: time per step with and without, processor, uniform grid and tree. The card's cost is measured by others.

Stopping rules: a test that fails is reported, no threshold is moved. If the order with the option drops below that without it by more than 0.3 on any known solution, the design (section 3) is reconsidered here, in writing, before anything else is run.

## 6. Second judgement of rows 1, 3, 4, 6, 7, 8: predictions

The marks are those of `plan_marks.md` (commit 7683d41a), unchanged; the first verdicts stay on record. An amendment with the runs and commands is committed before any is judged. Known already, so **not blind**: the trials at ρ = 1 named in the
README of the ten checks (row 1: ratio 1.99, E(10)/E(1) = 1.29; row 4 puncture gauge: collapse only delayed; row 8: late maximum 6.8·10⁻³ against the limit 6.3·10⁻³).

| row | prediction with the option on |
|---|---|
| 1 | passes at ρ = 1, 2, 4: 1c ≤ 1.35; 1d E(1000)/E(500) between 1.8 and 2.2 for both formulations; 1a, 1b as before |
| 3 | 3a–3c pass, phases within 10 % of the first ones; **3d fails** as before: the wave in the lapse is one of the gauge equations, not of these constraints. Row fails |
| 4 | 4a passes. 4b: open. The published Z4c removes tr Ã and dies at T = 161 to 333, ours without it lives; if that is the difference between the two, our errors move towards the paper's and the lives shorten. Marks pass all the same (factor 2). **4c fails in substance** (collapse of the lapse) |
| 6 | 6a passes, 6b order passes, **6c fails in substance** as 4c |
| 7 | 7a, 7b pass; **7c fails**: the ends at t = 14 to 17 come (hypothesis) from the stiff damping term, which the option does not touch |
| 8 | CCZ4 passes. **Z4c fails 8b**: known at ρ = 1 from the trial; expected at ρ = 2, 4 with ratios 2.0 to 2.5 |

So the option is expected to repair row 1 only.

Stopping rules: each run once; a run that is not finite ends there and is judged so; no run is repeated with other settings to pass; if a run is killed from outside, it is continued or repeated unchanged, and that is said.

## Notes after the code was written (nothing above was changed)

- **Section 3, reason 1, checked** (`tests/convergence_algebraic.rs`, a homogeneous slice, where only the error in time is left): after every substep the TVD RK3 falls to second order,
  after every step it keeps third; RK4 keeps fourth either way. A first version of that test, on a 25³ grid with h = 0.5, did not show it: both choices gave 3.1, and they differed by a
  term that falls as Δt, not Δt². That term is the spatial error's: the discretised equations violate the constraints by O(h⁴) per unit of time, so *how often* they are imposed changes the result by
  O(Δt h⁴). It is below the scheme's fourth order for either choice.
- The program for the second judgement and its start: `SECOND_JUDGEMENT.md`.
- **Many blocks, a control:** in a copy of the code the operation was put *after* the exchange that follows the last stage of level 1 of a star. The comparison of two cards with the processor
  (`algebraic_on_the_card`, `star_minmod`) then fails, so the test sees a halo that was filled too early.
- `d^(−1/3)` agrees with `powf` to 1.3·10⁻¹⁴ over 600 decades, not to 4 units of the last place as section 5 asked: `powf` takes the rounded exponent −1/3. Checked against d y³ = 1 instead, to 9·10⁻¹⁶.
- AMD's compiler was not at hand (`libhiprtc` missing on the machine), so the kernel is not compiled for AMD yet; `nvcc` compiles it, without a fused multiply-add or a call.
