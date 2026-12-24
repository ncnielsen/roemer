# Where does a one-level star's rest mass go? The plan

24 December 2026, written and committed before any run of it. A diagnosis: no repair, no mark of another check moves.

## Base and what was read

Branch from `origin/integration/interface-0.15` (25378b9a), not from `origin/main`: the sentence for the known limitations is about 0.15, and the fluid's numerics (`hydro/fluid3d.rs`: fluxes, recovery, floor) are the same in both; the differences there are
documentation marks, error types and a check of ρ_c. (`FluidZ4c::step` has gained `grid.end_step`, which concerns the spacetime.)

- **One-level runs write no rest-mass budget.** `run/systems/point_star.rs` has no `fluid_interventions`, no line in the log and no warning; `Fluid3d::update_primitives` learns the path of every reset and drops it. Refined runs write it.
- In `Fluid3d` the rest mass can change in **two** ways only. Every face's flux is taken from one cell and given to the next, so the sum over cells telescopes. What is left: (1) the end-of-step reset
  (`update_primitives`): D ≤ `threshold` ρ_atm, or a recovered ρ < ρ_atm (*floor*); τ ≤ 0 at any density (*tau*); a failed recovery below `reset_below` when it is not kept (*reset_below*); (2) the flux through the edge of the evolved region (*outflow*).
  `failed_recovery = "keep_density"` protects against the last reset only, not against *floor* and *tau*.

## What is known

From the diagnostic tool (branch diag/star-drift-0.14, `verification/soft-checks/star_drift/`), spacing 0.5, half-width 24, change of the rest mass by t = 100: MC, floor 10⁻¹⁰: −0.013 to −0.015 %; WENO-Z, floor 10⁻¹⁰: −0.111 %; MC, floor 10⁻⁸: −2.93 %.
That the *program* does it has not been seen. Nor has the path.

## Hypotheses, and what refutes each

- **H1, skimming by the floor.** Diffusion of the scheme carries a little rest mass each step from the star's edge into the first cells outside. If it does not lift them above `threshold` ρ_atm, the end of the step deletes it, and the next step starts again: a pump. *Refuted if* the path *floor* has less than half of the loss, or
  if the cut-off D_c = `threshold` ρ_atm can be lowered 100 times without the loss falling at least 5 times.
- **H2, τ ≤ 0.** A cold surface cell gets τ ≤ 0 from truncation error and is deleted whatever its density. WENO-Z, which diffuses less, would do it oftener. *Refuted if* the path *tau* has less than half.
- **H3, the atmosphere itself**: a dense (10⁻⁸) atmosphere is heated by the surface or falls in, and pushes or strips the star. This moves rest mass; alone it cannot remove it. *Refuted if* a floor of 10⁻⁸ with threshold 1 (same atmosphere, D_c = 10⁻⁸) loses no more than 3 times the control.
- **H4, outflow**: a wind reaches the edge of the box. *Refuted if* the outflow has less than a tenth of the loss.
- **H5, the tool**, not the program. *Refuted if* the program's runs lose the same.

My expectation: H1 for the floor 10⁻⁸; for WENO-Z I do not know whether H1 or H2 (H2 somewhat more likely).

## Runs

Processor, nice 19, at most 4 threads in all, not before 13:00 unless no release suite is running. TOV star K = 100, Γ = 2, ρ_c = 1.28·10⁻³, coupled to Z4c.

**The program** (`roemer run`, files in `runs/`): one level, spacing 0.5, half-width 16 (65³), to t = 100, `fluid` every 1.

| Run | Set-up | Prediction, change of the rest mass at t = 100 |
|---|---|---|
| p-mc | MC, HLLE, floor 10⁻¹⁰: the control | −0.012 % ± 0.005 |
| p-wenoz | WENO-Z, HLLC | −0.11 % ± 0.03 |
| p-floor8 | MC, floor 10⁻⁸ | −2.9 % ± 0.6 |

**The tool** (`solver/examples/lost_mass.rs`, the star-drift tool in one octant, with the rest mass counted in two parts per step: during the fluxes, and at the reset by path; and a map of both in shells of radius), same grid and time, for all three (t-mc, t-wenoz, t-floor8), then the variations:

| Run | Set-up | D_c | Prediction |
|---|---|---|---|
| t-floor8-thr1 | MC, floor 10⁻⁸, threshold 1 | 10⁻⁸ | H1: within 3 times the control |
| t-thr1e4 | MC, floor 10⁻¹⁰, threshold 10⁴ | 10⁻⁶ | H1: as t-floor8 within a factor of 2, though the atmosphere is thin |
| t-wenoz-thr1 | WENO-Z, HLLC, floor 10⁻¹⁰, threshold 1 | 10⁻¹⁰ | H1: a fifth or less of t-wenoz. H2: unchanged within 30 % |
| t-wenoz-h0375, t-mc-h0375 | spacing 0.375 | 10⁻⁸ | the loss falls with the spacing |
| t-floor8-half24 | half-width 24 | 10⁻⁶ | as t-floor8 within 10 %: the edge of the box is not needed |

**A refined star** (`roemer run`, `levels = 2`: spacing 1 to half-width 24, and 0.5 to half-width 12, the cell-centred fluid, with the program's own budget): r-mc, r-wenoz, r-floor8, to t = 100. No prediction from data; if H1 or H2 is right the cause is in the shared code (`Valencia::to_prim_path`), so
the losses should be within a factor of 3 of the one-level ones, on the same path. Its budget closes independently, which the tool's cannot (below).

Further variations only by an amendment, committed before they run.

## Marks

1. **The program loses the mass** in a case if |ΔM/M| at t = 100 is at least 0.05 % **and** at least 5 times that of p-mc.
2. **The tool is the program** if the rest masses agree to 10⁻⁶ of M at every output to t = 100. If not, the tool's paths are not used until the difference is explained.
3. **The budget closes** if the remainder is below 10⁻¹⁰ M. For the tool the flux part is measured as the change of M during the fluxes and called outflow; that it *is* outflow follows from the telescoping sum and is checked against the map (the change must lie in the outermost shell).
4. **The cause is shown** for a case if one path has at least 80 % of the loss **and** changing what it depends on changes the loss as predicted above (H1: threshold; H2: the threshold does not matter, and a run in which τ ≤ 0 cells are kept, to be written as an amendment). One of the two: *likely*. Else *not shown*.
5. **Refined runs are affected** if mark 1 holds for them against r-mc.

## Stopping rules

A run stops at t = 100, on an error, or when half of the rest mass is gone. At most 20 runs and one round of amendments beyond them. A run that cannot decide anything any more is stopped by its PID and listed.
If mark 1 fails for all three, the tool is at fault: then find out why, and no sentence for the known limitations.

## After the cause

One sentence for the known limitations if mark 1 holds. A warning for one-level star runs, failing test first, on a branch of its own (`warn/one-level-rest-mass`), which changes no existing number. The scheme is not repaired here; a repair is proposed.

## Amendment (24 December 2026, about 11:35, after 15 of the runs, before the run it names)

Seen: the refined star with the floor 10⁻⁸ loses 6.4 % by t = 100, 4.4 times as much as the one-level star; the prediction (within a factor of 3) is wrong. Its budget puts all of it on the path *floor*, but mark 4 also asks that a change of what the path depends on
changes the loss, and that was only tried on one level. One run more, by the program: **r-floor8-thr1**, as r-floor8 with `threshold = 1` (D_c = 10⁻⁸), to t = 100. Prediction by H1: |ΔM/M| within 3 times r-mc (0.0125 %), so below 0.04 %. If it is above 1 % the
cause is not shown for the refined star; between, *likely*. No mark moves, and this is the only round.
