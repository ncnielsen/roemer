# The metric to the fluid and the stress-energy back, to fourth order: plan for 0.18

Written 29 December 2026, 01:27, before the code. Decisions D125 and D140. A *candidate improvement*: **off** unless a run file asks for it. Whether it ever becomes the
usual way is the Author's decision, and not prepared here as one. The plan of 0.18 puts a comparison with another code first and the code after it; the code is written now so
that the comparison can be made on cards too. That changes nothing in what has to be shown.

The first test was made with 0.16. Its plan, results and output lie unchanged in [`0.16/`](0.16/) (from commit `9615cecc`; the option was called `face_metric` there). Its outcome was **mixed**.

## 1. What stays on record from 0.16
Six of twelve criteria were missed. They count as cons here too, whatever the new runs show:

| Missed in 0.16 | Number |
|---|---|
| 3: drift, two levels, fixed spacetime, MC at 0.5 | 9.99 times today's |
| 6: cells on points (the one-level star), WENO-Z | 3.06, 3.53, 2.25 times today's drift |
| 7: rest mass, MC, fixed spacetime | to 1.38 times today's change |
| 8: momentum constraint; oscillation with a fixed spacetime | to 1.43; to 1.31 times today's |
| 9: the drift of the evolving star with WENO-Z does not fall | +4.0, +6.3, +8.3 · 10⁻³ at 0.75, 0.5, 0.375 |
| 10: resets | more in 6 of 31 runs |
| near a puncture (no criterion): √γ inside r = 0.25 M | 30 to 57 % worse |

## 2. What the option does
`[fluid] coupling = "fourth_order"`. The name says what is changed: how the fluid in the cells and the spacetime on the points are coupled. (`face_metric`, the name in 0.16, left out the cells and
the way back.) The key has **no written default**: without it the coupling is by means of the nearest neighbours, and the key does not appear in the run's settings. So a checkpoint of a run without it resumes as before.

| | without the key | `"fourth_order"` |
|---|---|---|
| metric of a cell: γ, K, α, β and the derivatives | mean of its 8 corners | cubic through 4 × 4 × 4 points; γ^ij and √γ from the interpolated γ |
| metric of a face | mean of the two cells | cubic through the 4 × 4 points of the face's plane |
| stress-energy at a point | mean of its 8 cells | cubic through 4 × 4 × 4 cells |

Weights (Lagrange): (−1, 9, 9, −1)/16 midway; (5, 15, −5, 1)/16 beside the edge of a box. Products over the axes; sums from +0.0, first x and y, then z.
Derivatives exist at points two or more inside the edge, so their stencil stays there; the outermost two layers of cells have those of today, and take no force.

**Where the mean stays:** a cell or a face where the cubic's lapse is not positive or its γ not positive definite or not finite; a point whose 64 cells leave the box, hold atmosphere, or give an energy density that is not positive or not finite.
*One change against 0.16:* there a K or β that was not finite also brought back the mean. Such a spacetime stops the run anyway; without this rule the metric of a cell in a block's halo does not need K there.

## 3. Where it applies
| | |
|---|---|
| a star on refined boxes, or one box with cells between the points | yes |
| boxes that follow stars and merge | yes; new boxes take the metric in the same way |
| a star on one level about the origin (cells **on** the points) | **refused** by name: the metric needs no carrying to the cells there, only the face would change, and that was 2 to 3.5 times worse in 0.16 |
| fixed spacetime (`cowling`) | yes, the metric taken once |
| magnetic field | yes: the fluxes with a field take the same face metric. The electric fields at the edges and the gauge keep the mean of the edge's two points, which is of second order |
| leakage, M1 | they read the cells' metric and so get the new one. The fluxes of M1 are formed with the metric of each side's cell and the leakage's path lengths with the mean of two cells: unchanged, second order. The neutrinos' stress-energy goes back to the points with the fluid's |
| tabulated equations of state | yes |
| `ram_expansion`, one card, several cards | yes, all with the processor's bits |
| what observers write at points | unchanged (means) |
| resume | nothing new is stored: the metric follows from the spacetime. A run cannot *resume* with the key added or taken away; it can *branch* so, as with any numerics |
| other systems | the table `[fluid]` is not theirs |

## 4. The code
- **Processor.** `hydro/points_to_cells.rs` has the weights, the cell, the face, the way back. `FluidOptions::coupling`; `CellFluid` keeps the points' γ, √γ, α, β (`VMetric`, which the magnetic field has already) for the faces. The face fluxes take a finished face metric, so there is one place that decides it.
- **One card.** Kernels in `fluid_cells.cu` behind `FOURTH_ORDER`, which only the program of such a run defines: every other run compiles the text it has now. The weights are printed from the constants in Rust. The sums themselves are written beside the kernels and not printed
  from Rust: the printed equations are functions of one point's values, these are loops over 64 places in an array. After the mean's kernel a second one replaces the cells that have a cubic; the same for the way back. They sum one quantity after the other, so no large array is held in a kernel.
  The points' metric for the faces is the array the magnetic field has: **11 numbers (88 bytes) a point** for each box; computing it again at every face would need the spacetime's state, which a fixed spacetime does not have on the card.
- **Several cards.** Today a block stores 3 points below its own and 3 above, or 4 with the higher-order reconstructions, and the cells between. What the option reads, with own points [lo, hi):

  | | needs points |
  |---|---|
  | derivatives of the own cells | lo − 3 to hi + 3 |
  | γ, α of the halo cells whose primitives a face reads (lo − 3 to hi + 1, or hi + 2) | lo − 4 to hi + 3, or hi + 4 |
  | faces with a magnetic field, up to 3 cells to the side | lo − 4 to hi + 3, with β |
  | stress-energy at the own points | cells lo − 2 to hi: stored already |

  So one layer more on each side, **only with the option**: the layers are numbers of the plan and not constants. In the added layers only χ, the conformal metric, α and β travel. The outermost stored cells have no cubic; nothing reads them, and their fluid does not travel. M1's χ is computed one layer farther out. Without the option the plans, the bytes and the messages are what they are now, which a test compares.

## 5. Criteria
Set now. None is changed after its run; a miss is written as a miss.

**The code**

| | Criterion | Where |
|---|---|---|
| C1 | Without the key nothing changes: every stored regression value and every test of processor against card passes as before, none recorded anew; plans, bytes and messages of blocks as before | laptop in parts, the whole on the larger computer |
| C2 | Smooth metric: cells, derivatives and faces converge with order 4 ± 0.45, also beside the edge of a box; stress-energy at least 3.5 inside a star; flat space to the last bit | laptop |
| C3 | One card gives the processor's values, **0 differ**: 4 reconstructions, two levels, spacetime evolving and fixed, magnetic field, table, leakage, M1, `ram_expansion`, boxes that move | emulated; real cards later |
| C4 | Blocks on 1 to 3 cards give one card's values, **0 differ**, in the same cases; each of these planted mistakes is noticed: added layer below left out, above left out, β left out with a field, M1's χ one layer short | emulated; real cards later |
| C5 | The memory foreseen is the memory allocated, to the byte, on one card and in blocks | emulated |
| C6 | A run stopped and resumed has the bits of one that was not; a resume with the key changed is refused by name | laptop |
| C7 | The one-level star and a wrong word are refused by name | laptop |
| C8 | Time per step on the processor, spacetime evolving, at most **1.25** times today's (the criterion of 0.16) | laptop |
| C9 | Card memory of a star on two levels at most **1.08** times today's on one card | computed |
| C10 | Time per step on a real card, spacetime evolving, at most **1.25** times today's | **real card** |

**The physics.** Ratios are to today; within 5 % is a tie.

| | Criterion | Where |
|---|---|---|
| P1 | The numbers of 0.16 come back. One evaluation (force, rates, stress-energy, hole): every printed digit. Two evolved runs with WENO-Z at 1.0, two levels (fixed to t = 100, evolving to t = 50): drift, rest mass within 2 % | laptop |
| P2 | Gas falling into a hole, exact solution (Michel, Kerr–Schild, fixed; t = 1 M; h = M/2, M/4, M/8), MC and WENO-Z: error of ρ at most 1.05 times today's at each spacing; order of the finer pair at least 1.8 with MC; no reset | laptop |
| P3 | Gas around a puncture, spacetime evolving (section 6): it does not stop; resets at most today's; the rest mass outside r = 0.5 M and the density at r = 1 M at most 1.05 times as far from their values at half the spacing as today's | laptop, coarse; finer on a card |
| P4 | Magnetised star at rest, two levels, spacetime evolving, h = 1.0 and 0.75, t = 25, WENO-Z with HLLE: drift of ρ_c at most 1.05 times today's, and below 0.95; change of the magnetic energy at most 1.05 times today's; ∇·B at round-off; resets at most today's | laptop; h = 0.5, t = 100 on a card |

**A con** is each missed criterion, each row of section 1, and any place where the option is worse than today by more than 5 %.

## 6. The gas around a puncture
A hole of mass 1 without spin, χ → 0 at the puncture, lapse 1/ψ² at the start; moving-puncture gauge. Around it gas at rest with ρ = 10⁻⁶ (Γ = 4/3, p = 10⁻² ρ), too light to matter to the spacetime. Boxes about the hole, the finest with spacing h = M/8 and M/16 (today's and the option's at both; M/32 on a card), the outer edge at 16 M or beyond; to t = 10 M. MC with HLLE.
The gas is held at the atmosphere where α < 0.2 within r = 0.4 M, inside the horizon at all times, as a run does once it has found one. The hole's own numbers of 0.16 (√γ and α of the cells by distance) are measured again (P1).

## 7. Predictions
C1 to C7 met. C8: 1.1 to 1.2. C9: about 1.04. C10: unsure, 1.1 to 1.3: 64 reads in place of 8 in two kernels. P1 met. P2: met, better by a factor below 2 with MC. P3: unsure; inside r = 0.25 M the volume element is worse, but there the gas is held. P4: the drift better by a factor of 5 or more; the magnetic energy a tie, for the edges stay of second order.

## 8. Results (29 December 2026)
A laptop with 4 cores, other work beside it; the cards emulated. Numbers: `results_0.18/`, read by `judge_0.18.py`, which was written before the runs were looked at. No criterion was changed.

**The code**

| | Result | |
|---|---|---|
| C1 | Tests of the processor against stored values and of the card and the blocks against the processor pass, none recorded anew: 119 tests of the fluid, the run files and the memory; 32 of the regression runs, the interface, the layers and the flow into a hole; 35 on the emulated card and in blocks. A test compares the blocks' layers and copies with those of before, place by place. The evolved star without the key gives the digits of 0.16 | met for these; **the whole suites have not run** |
| C2 | Orders of cells, derivatives, faces and stress-energy; flat space to the last bit | met |
| C3 | 0 values differ in every case of the list | met (emulated) |
| C4 | 0 values differ in every case of the list, budgets and counts the same; the four planted mistakes are noticed | met (emulated) |
| C5 | The bytes that the option adds are foreseen exactly. The whole is not: the estimate is 1.8 kB below 53 MB on one card, with the option and without it (arrays of one value, left out of it since before); in blocks within 0.001 % | **missed as written**; after the join with the smaller card memory of 0.18 the whole is exact on one card, with the option and without it, when the small buffers are counted one by one (`the_added_memory_is_foreseen`, `fluid_memory_to_fourth_order_is_the_allocations`) |
| C6 | Resumed with the same bits, processor and card, with a magnetic field and a box that follows; refused by name with the key taken away | met |
| C7 | Refused by name | met |
| C8 | 1.11 times with MC, 1.07 with WENO-Z (fixed spacetime 1.12, 1.05) | met |
| C9 | 1.052 times with the spacetime evolving; **1.094 with a fixed one**; 1.000 with a magnetic field | met evolving, **missed fixed** |
| C10 | RTX 4090: **1.38 times** (62 s against 45 s; after the first steps 1.39) | **missed** |

In blocks the layer more costs more memory, the more the smaller the blocks: with pieces of about 8 points per side 1.32 times evolving, 1.38 fixed, 1.2 with a field and M1. No criterion was set for that.

**The physics**

| | Result | |
|---|---|---|
| P1 | Every printed digit of force, rates, stress-energy and hole; the evolved runs' drift and rest mass too | met |
| P2 | Error of ρ, MC: 0.49, 0.33, 0.33 times today's, order of the finer pair 2.05; WENO-Z: 0.63, 0.43, 0.37; no reset | met |
| P3 | Does not stop. **Resets: 852 and 877 cells at M/8 and M/16; today 0 and 0** | **missed** |
| | Density at r = 1 M: 1.015 times as far from half the spacing as today's | met |
| | **Rest mass outside 0.5 M: 1.084 times as far** (3.62 against 3.34 · 10⁻⁴) | **missed** |
| P4 | Drift 0.068 times today's at 1.0, 0.070 at 0.75; change of the magnetic energy 0.79, 0.75; ∇·B 4 · 10⁻¹⁹; no resets | met |

**On the RTX 4090, 29 December.** The values are the processor's to the last bit (13 tests of the coupling). P4 at 0.5 to t = 100: the central density falls by 0.62 % in place of 5.4 %, 0.12 times today's; the change of the magnetic energy is 0.74 times today's; ∇·B 7 · 10⁻²⁰; no resets: **met**. The Hamiltonian constraint at the end is again larger, 1.67 against 0.96 · 10⁻⁴.

**P3 at M/32, 31 December, 07:39, after 13.9 hours on the processor: missed again, as at the coarser spacings.** The run does not stop. Resets: 199 cells, today 0. It also gives the finer step for M/16: the density at r = 1 M is 1.73 times as far from its value at half the spacing as today's (1.37 against 0.79 · 10⁻⁴ of the density; 1.05 allowed), **missed**; the rest mass outside 0.5 M is 1.016 times as far (3.86 against 3.80 · 10⁻⁴), met. The option stays off by default.

**What a poor volume element near the puncture does to the gas.** The earlier measurement comes back: the largest error of √γ in the cells inside 0.25 M but two cells off the puncture is 0.98 in place of 0.75 at M/16 and 1.51 in place of 0.98 at M/32, and better by 1.3 to 60 times farther out. Of the 852 resets at M/8, 630 are failed recoveries at low density, 180 are counted as cells under a finer box, 42 have no positive energy. The resets change the rest mass by
2.3 · 10⁻⁵, an 1800th of the gas there is. Where they lie was not recorded.
At t = 10 M the gas is held within 0.4 M with both ways, no cell farther out is at the atmosphere, and the density varies less over a shell: between 0.5 and 0.75 M from 1.69 to 1.86 · 10⁻⁶, against 1.61 to 1.93. The largest density "outside 0.5 M" of the output, 4 · 10⁻⁵ at M/8, is in no cell within 2 M that counts (cells under a finer box do not).

**A star that falls into the hole it forms** (`runs_0.18/collapse_*.toml`, coarse; planned after the criteria, so it is told and not judged). Both runs go to the end, t = 45. The horizon is found at 24.25 with the option and at 25.25 without; its mass at the end is 1.4880 and 1.4839; resets 144 and 168; faces zeroed 360 and 6744.
At half the spacing (`collapse_fine_*.toml`, on the card) both ways find the horizon at 22.75, and its mass at the end is 1.4795 with the option and 1.4782 without. The option's time was 1.5 away from that at the coarse spacing and today's 2.5: the option is the nearer. Resets 96192 with it and 88936 without; where they lie was not looked at.

**Other observations**
- The Hamiltonian constraint of the magnetised star is *larger* with the option: 3.55 against 2.49 · 10⁻⁴ at 1.0, 3.87 against 2.24 at 0.75, and it does not fall with the spacing. The momentum constraint is the same to 2 %.
- With the option 1600 ghost cells of the magnetised star at 0.75 fell back to a lower order; without it none.

**Predictions.** Right: C1 to C4, C6 to C8, P1, P4. Wrong: C5 and C9 (0.05, not 0.04, and 0.09 with a fixed spacetime); P2 is better by a factor of 3 and not below 2.

**The cons for the decision:** the six misses of section 1; C5 as written; C9 with a fixed spacetime; C10, the time on a card; resets and rest mass around a puncture; the Hamiltonian constraint of the magnetised star, 1.4 and 1.7 times today's; memory in small blocks.

## 9. What still has to run
```sh
# on the larger computer: the finer runs of P3 and P4 on the processor
THREADS=32 verification/star-balance/fourth-order-metric/run_0.18.sh fine
# on a real card, from the repository's folder: speed (C10), the magnetised star at 0.5 to t = 100, the star falling into its hole
for f in speed magnetised collapse_fine; do for w in mean fourth_order; do
    cargo run --release -p roemer -- run --out results_card verification/star-balance/fourth-order-metric/runs_0.18/${f}_$w.toml
done; done
# on a real card: the values
NR_REQUIRE_GPU=1 cargo test --release -p roemer-gpu --lib -- --test-threads 1 coupling_tests coupled_to_fourth the_coupling_to_fourth
```
C10 is the ratio of the two `completed in … s` of `speed_*`, less the time to t = 0.
