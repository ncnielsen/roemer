# The repair of the lost rest mass: its first card run, and what a smaller default needs

24 December 2026, before any run of it. Results it starts from: [README.md](README.md). No default is changed here; that is the Author's decision, with the results below beside each other.

## 1. The migrating star with `threshold = 1`

**Question.** Check 6's star at spacing 0.25 (four levels, boundary at 96, MC, floor 10⁻¹⁰, `threshold` 100) loses 7.918 % of its rest mass by t = 900, all of it on the path *floor*. Is the cut-off D_c = `threshold` × `rho_atm` the cause, as an estimate in the README says and as is shown for a star at rest?

**Runs**, on the graphics card, program: 0.15's release candidate a94cb007.
- `runs/m-h025-thr1.toml`: `migration_refined_h025.toml` with the one key `threshold = 1.0`, so D_c = 10⁻¹⁰ instead of 10⁻⁸. 10 GB, about 1.6 h.
- `runs/m-h025-default50.toml`: the first 50 of the old run with this program, a few minutes. The default run is of 23 December and an older program (0ed17a64): **only if the digits of the `fluid` series are the same is it the partner.** Otherwise nothing is judged, and the default is run again (1.6 h).

**Marks**, by `tools/judge_threshold.py`, committed with this:

| | mark | meaning |
|---|---|---|
| 1 | loss on the path *floor* to t = 900, with 1 over with 100: **≤ 0.2** | the cut-off is the cause here too |
| | **≥ 0.5** | it is not; the estimate was wrong |
| | between | in part |
| 2 | *clearly worse*, any of: does not reach t = 900 with finite values; another path (τ ≤ 0, resets, cold recovery, momentum cap) takes more than 0.05 % and 1.25 times what it took; mean H or M over 1.25 times the default's | said beside 1; speaks against threshold 1 as a default |

The rest mass itself is not the mark: matter that is no longer deleted may leave through the boundary, and that is no fault.

**Predictions.** Floor loss 0.5 to 1.5 %, so a ratio of 0.06 to 0.19: mark 1 met, not by much. Outflow 2 to 6 % instead of nothing. Heights of the maxima: the first within 0.002 (only 0.4 % of the mass is gone by then), the later ones within 0.02, too little to pass check 6. Nothing clearly worse, but more failed recoveries in the thin matter.

**Stopping rules.** Each run once. An error is a result. Check 6 is not judged from this (spacing 0.25), whatever the heights are.

## 2. What a smaller default threshold needs before it can be decided

Today 100 (BAM's); the candidate is 1 (GR-Athena++'s). Every row is a pair with only this key changed. "Clearly worse" as in the plan of the options for 0.16, for stars from a factor of 1.25. Hours on the RTX 4090, for the run with threshold 1.

| | Run | What it could show | Hours | Default's run |
|---|---|---|---|---|
| 1 | migration, 0.25 (section 1) | the largest known loss; thin matter far out | 1.6 | exists, if the digits agree |
| 2 | collapse, `collapse_vm001_h025_box12.toml` | recoveries at the horizon; check 6c, 6d | 0.1 | release tests of 0.15 |
| 3 | star at rest, 0.25 (to t = 20) and 0.375 (to 4.9 ms) | that nothing grows at a quiet surface; check 5 | 0.2 + 1.3 | the published-Ricci runs of this evening |
| 4 | star at rest with WENO-Z on two levels | the case that is only *likely* so far | processor, about an hour | exists (r-wenoz) |
| 5 | coarse merger, 0.75, `miss/runs/e3.toml` | WENO-Z and HLLC, moving stars, thin tails; its D_c is already 10⁻¹⁴, so this tests **safety**, not a gain | 0.75 | 0.75 more, unless the options' plan has made it with the same code |
| 6 | magnetised star, 0.15, field 100 times weaker | a table and a magnetic field, where the reset also touches the field's cells | 1.9 | queued for 0.15 |
| 7 | magnetised binary to t = 500 | the same, moving | 1.6 | exists |
| 8 | migration, 0.2 | that row 1 holds at the finer spacing | 3.1 | exists, if the digits agree |

**Together 10.6 h of the card** (11.3 with the default merger), none above 24 GB. Row 1 first; if it is clearly worse, or mark 1 says "it is not", stop and think before the rest. Rows 2 to 5 next (2.4 h): any of them clearly worse decides against 1, and then 10 is tried instead, or a threshold in absolute density. Rows 6 to 8 last.

**What it would change.** Every star's numbers at round-off or above, so the recorded regression runs with a fluid, and by D81 the paper checks with stars, which are then run again. It belongs in one step with the other repairs of the star at rest.
**What it would not repair.** The drift (outer boundary, entropy error of MC); matter that thins below D_c = 10⁻¹⁰ is still deleted. A second way, for the same 10.6 h, is `rho_atm` 10⁻¹² with threshold 100: the same cut-off, a thinner atmosphere. Threshold 1 leaves the atmosphere as it is, so it is tried first.
