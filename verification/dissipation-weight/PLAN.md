# The dissipation times √χ as an option: plan

Written 23 December 2026, before any code of it. Why: `verification/runaway-hole/` on branch `diag/runaway-hole-0.15`: a hole of fewer than about 10 cells per mass runs away because the
Kreiss–Oliger dissipation of χ and γ̃ acts on its unresolved inside; the strength times √χ (√χ = W; arXiv:2404.01137, Eq. 20) met all three marks of `PLAN_chi_weight.md` as an experiment. Off by default.

## 1. The key

`[evolution] dissipation_weight = "sqrt-chi"`; absent or `"one"` as today. In code `Z4cParams::dissipation_weight: DissipationWeight { One, SqrtChi }`: the parameters reach every stepper already.

- At a point, with χ of the Runge–Kutta stage whose right-hand side is computed: weight = √χ if χ > 0, else 0. A NaN compares false and gives 0. Weight 0 adds nothing at all.
- The term is (σ/(64 h) · weight) · stencil sum, in the order of operations of the experiment, on processor and kernels. `sqrt` is correctly rounded everywhere; no `pow`. Without the key the weight is exactly 1.
- Numerics part of a checkpoint's identity, written only when on; a branch may switch it, a resume may not. `Debug` prints it only when on.
- Refused by name: `cowling = true` (no spacetime evolution); `formulation = "gh"`, `"sgb"` (no χ; an unknown key of their own tables); `"sqrt-chi"` where there is nothing to weight (`dissipation = 0`, no shift weight).

## 2. Choices with another defensible answer

1. **With `dissipation_shift_weight`: the weight multiplies the whole σ_a = σ₀ + c_p|β^a|.** What drives the hole is dissipation of an unresolved inside, whatever its strength came from, and at the puncture |β| is not zero.
   The other answer, σ₀√χ + c_p|β^a|, would bring the drive back inside the hole. No reason to refuse the pair.
2. **Matter fields on the metric's points (Maxwell, complex scalar, Proca, a user's model) take the weight too.** They stand in the same loop with the same σ, are as unresolved at a puncture as the metric, and feed back
   through the stress-energy. The other answer, the metric's 22 fields only, would keep more damping of the field's own noise inside; the experiment was in vacuum and decides nothing here. The fluid's own scheme
   (stars, radiation) has no such dissipation and is not touched.
3. **No upper bound.** √χ > 1 where χ > 1 (gauge waves by a little, a contracting universe). The limit on σ·courant is 0.93, the largest allowed σ is 1 and courant is 0.25 by default, so χ would have to pass 13. A cap at 1 would be
   an additional rule that nobody has tested. Said in the guide.
4. **Cosmology takes the key.** There χ = 1/a² in the background, so the dissipation falls as 1/a everywhere: meaningful for a collapsing region, but not the "1 far away" of a black-hole run. Said in the guide. The other
   answer, √χ·a, would be a second formula.
5. **Stage value, not the value at the step's start:** the right-hand side stays a function of the state, so the Runge–Kutta order holds.

**Order of accuracy.** The term is σ√χ h⁵∂⁶u/64: still O(h⁵), below the fourth-order differences.

**The outer band** (3 points, one grid or level 1) has no dissipation: its right-hand side is the radiative condition. That stays. With the NewRad condition the band takes the rate at the nearest interior point, which contains the
dissipation there, weighted now, on processor and card alike. Bands of finer levels are filled from the parent. No exchange between blocks changes: χ of the point itself is all that is new.

## 3. Paths

Processor: every path calls `Z4cGrid::rhs` (`spacetime/z4c_grid.rs`), the only place with this dissipation. List from `verification/algebraic-constraints/PLAN.md`, section 4: uniform RK4 and low-storage RK4, fixed refinement, tree (moving, merging, adaptive),
star on one grid and on a tree, cosmology, testbeds (prescribed lapse too). `cosmology/run.rs` builds its own parameters: the key must be handed over there.

Cards: every kernel of the Z4c right-hand side calls `z4c_rhs_point` (`z4c.cu`): interior and band (NewRad) launches, fused RK4 stage, low storage, slabs (RAM expansion), blocks (`multi/block.cu`, `multi/star.cu`, `multi/periodic.cu`). The
weight travels as one more bit of the flag word that carries formulation and κ₁/α; the order to a second computer sends that word already. The decoding of κ₁/α (`harmonic >> 3`) must mask its bit.

Not Z4c and without the key: generalized harmonic, scalar–Gauss–Bonnet, the linearised code, test fields on a fixed background (superradiance).

## 4. Tests

Existing golden and identity records unchanged; identity records gain lines for the new key only. New files; marks from the existing tests, none new:

1. **Order** (`tests/convergence_dissipation_weight.rs`), dissipation 0.1 and 0.5, the key on: gauge wave, damped gauge wave, shifted gauge wave, both Gowdy, all formulations, order ≥ 3.5; Teukolsky wave > 3.5 and error < 10⁻²; a moving feature through a
   refined box > 2.5 (`convergence_refinement.rs`). The orders of the plain dissipation are printed beside them. (The Teukolsky wave has χ = 1 to 10⁻⁸ and tests the path, not the weight.)
2. **Point test:** rhs(on) − rhs(σ = 0) equals √χ times (rhs(plain) − rhs(σ = 0)) for every field, matter included, and with the shift weight; the outer band unchanged; χ ≤ 0, −0 and NaN: no value that is not finite where the plain dissipation has none.
3. **Run files** on every path (`tests/common/weighted.rs`): a resumed run equals a straight one, the key changes the run, a checkpoint without it is branched and not resumed; refusals.
4. **Cards, emulated:** the same files on one card, one device after the other, two cards in blocks, RAM expansion; right-hand sides with NewRad, matter, shift weight; low storage and slabs; two computers' order.
5. **W64, W80** (`runs/`): the experiment's runs with the key instead of the switch.

## 5. Predictions, committed before the runs

- **W64, W80:** the option does the experiment's operations in the experiment's order; its base differs (the experiment stood on 0.14). Expected: equal in every bit of the track, unless the base changed the vacuum evolution; then equal within 10⁻³
  in the position. The marks of the study (≤ 0.05 at t = 40 and at t = 100) must hold.
- **Convergence:** all orders within 0.3 of the plain dissipation's.
- **A check that could speak against the option:** `runs/C16.toml` (16 cells per mass, dissipation 0.1, spin and set-up of W80, one level more and larger boxes) and `C16w.toml`, the same with the key. Between t = 20 and 40:
  - irreducible mass: the two differ by less than 0.2 %, and the drift from t = 20 to 40 is no more than 1.5 times that without the key (or below 0.1 %);
  - H_rms and M_rms in the shells 1.3 ≤ r ≤ 1.9 (level 6) and 1.3 ≤ r ≤ 3.5 (level 5), each averaged over t = 20 to 40: with the key 0.7 to 1.3 times those without.
  - **It speaks against the option** if a constraint average is more than 1.5 times as large, or the drift of the mass more than 1.5 times as large and above 0.1 %. My guess: the constraints are 5 to 15 % larger, for √χ is 0.5 to 0.8 there and
    there is less to damp what the boxes' edges send in; the mass does not notice.

Stopping rules: each run once; a miss is reported, no mark is moved, no other weight is tried.
