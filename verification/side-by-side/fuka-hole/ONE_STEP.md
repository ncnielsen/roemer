# One step of both programs from the same state: a plan

Written 1 January 2027, before any run of it. It adds a direct comparison to [PLAN.md](PLAN.md): both programs get the same numbers at the same points, and their rates and their next states are subtracted. It names no cause.

**Sources.** Roemer's line numbers are those of the tag `v0.18.0`, the program of R4. Of the Toolkit (ET_2026_05), McLachlan and Carpet are on this laptop. MoL, IOUtil, NewRad, CoordBase, Boundary, Dissipation, the symmetry module and the horizon finder are not, nor are B2's files, saved states and log. B2's input file was made again with `tools/make_runs.py`. What needs the missing ones is said in section 9. Short names are those of [FORMULAS.md](FORMULAS.md), part 5 for the joins; i counts a box's own points from its middle.

## 1. The points
**They coincide, so nothing is interpolated.** Both have nine levels, spacings 6.144/2ⁿ, the origin on a point, no staggering and a step of 0.25 h (`runs/late/R4.toml`; `make_runs.py` 23–26). `tools/fill.py` 11 already refuses points that differ by 10⁻⁶ of a spacing, and H at t = 0 agreed to 4·10⁻⁶ % in the fine pair. B2 has no symmetry and is used as it is.

| | Roemer | Toolkit |
|---|---|---|
| finer boxes: evolved / stored | i ≤ 29 / 32 (`mesh/refinement.rs` 137–147) | i ≤ 29 / 41 (FORMULAS.md, part 5) |
| coarsest box: evolved / stored | i ≤ 29 / 32: the last 3 points carry the outer condition **inside** 196.6 (`z4c_grid.rs` 736–741, 885–901) | i ≤ 32 / 35: they lie **outside** 196.6 (three boundary points shifted out by one; `Carpet/src/SetupGH.cc` 1732–1735) |

So the outer edges are three coarse points apart. FORMULAS.md does not have this. Least change: none; those points are judged apart.

## 2. The states
| | State | Made by |
|---|---|---|
| **S0** | the start data | the Toolkit's start from `given_24` |
| **S1** | t = 138.24, ours (90 coarse steps) | R4 again, with a saved state |
| S2 | t = 138.24, the Toolkit's; only if section 6 asks for it | B2 again, 4 to 9 hours |

The equations do not contain the time, so S1 may be loaded into a saved state labelled t = 0.

**Conversion.** Only φ = −¼ ln χ. γ̃, Ã, K, Γ̃, α and β are the same quantities (Θ = 0 with BSSN). There is no driver field B and no field A in either (`evolveA`, `evolveB` = 0). H is never converted: each program computes it, and one reader computes it again from the fields of both.

**Earlier times.** Each box needs its parent one parent step earlier, and no more. Roemer saves just that (`tree.older`, `run/systems/tree.rs` 45–79). In the Toolkit it is time level 1; level 2 is dropped when the next step begins (`Carpet/src/Evolve.cc` 436; `Cycle.cc` 21). For S0 both get copies of the start, as the Toolkit does by itself. Left alone, Roemer would interpolate linearly there, which differs by up to ⅛ of the parent's change in one step.

**Points that Roemer has not.** i = 33 to 41 of each finer box are filled from its parent with the Toolkit's own rule (6 points). i = 33 to 35 of the coarsest box are extrapolated; for S0 the Toolkit has them.

**Reading it in.**
- *Toolkit:* a saved state holds all evolved fields at all three time levels (`CarpetIOHDF5/src/CarpetIOHDF5.cc` 1085–1231, `Input.cc` 1347). One is written at t = 0 (`IO::checkpoint_ID = yes`), its numbers are replaced as `fill.py` does for start data, and the run recovers from it. The physical metric and curvature in it are replaced too. The usual file reader is not enough: it reads time level 0 only, and through the physical metric Γ̃ would be computed anew.
- *Roemer:* saved states are documented (`run/checkpoint/mod.rs` 1–28; checksums are the usual CRC-32), but none is written at step 0 (`run/drive.rs` 169). So a small program sets the boxes directly with functions that exist: `raw_mut`, `set_older`, `RefinedTree::step`, `Z4cGrid::rhs`.
- The Toolkit may change a state while recovering (section 9). Therefore it loads first and writes what it then holds, and **that output is the common state**.

## 3. Writing rates and states, in double precision
- **Toolkit, by settings alone.** Naming `ML_BSSN::ML_…rhs` in `IOHDF5::out_vars` makes it compute the rates of the finished state (`ML_BSSN_Helper/schedule.ccl` 50–65), with `cctk_itlast = 0`. Fields: the `ML_BSSN` groups, `out_every = 1`; a level is then written after each of its own steps. Terms: again with `epsDiss = 0`, `advectLapse = 0`, `advectShift = 0`, `betaDriver = 0`.
- **Roemer's state, by settings.** The observer `fields` writes every field on all points, `precision = "double"`, `every = 1.536` (`registry/table.rs` 406–413), after whole coarse steps only.
- **Roemer's rates, not by settings.** `Z4cGrid::rhs` (`z4c_grid.rs` 813) gives them; one own step of one box is `step_rk4` (1356).

| To be written | Lines, about |
|---|---|
| A. loader and converter for both programs (Python) | 200 |
| B. small Rust program: read a state, write rates, one own step per box, two within the parent's step, n coarse steps. An example beside the solver, no change in it | 200 |
| C. **a third calculation**, from the equations: every term by itself, once with φ and once with χ; the classical Runge–Kutta step; the joins in both ways (FORMULAS.md, part 5) | 450 |
| D. comparison by region, field and term | 200 |

C is what separates a known difference from a new one: it computes the known ones on the same state. It is written by somebody who has read neither program's equations, and it must not enter Roemer.

**Regions** of a finer box, in the coarse grid's points, after its first own step:

| Region | Points | What has acted there |
|---|---|---|
| overwritten | i ≤ 14 | values copied from the finer box |
| **inside** | 15–20 | the box's own equations only, in both programs |
| near the join | 21–29 | in Roemer the filled points, 3 farther in with each stage; in the Toolkit still only the common state |
| filled | 30–32 | the joins |
| outer edge | coarsest box, i ≥ 21 | the outer condition |

- *Inside* is judged after one own step, `step_rk4` against the Toolkit's output of that level. There the joins and the copying can play no part.
- *The other regions* cannot be had from Roemer after one own step without a change of its source. They are judged after **two** own steps: program B steps the boxes from the parent downwards as a tree of their own, with `RefinedTree::step`. The parent's missing edge does not reach the finer box in that time. By then the regions have mixed, so only C can tell known from new there.
- After a whole coarse step, where the finest box has made 256 steps, the same holds for every box.

## 4. The size of the known differences
Computed for a hole at rest (ψ = 1 + 1/2r) with the formulas of FORMULAS.md. Waves and noise of the real state are not in it, so these are orders of magnitude; C gives the real ones. χ is about 1.

| Difference | r = 11, h = 0.384 | r = 22, h = 0.768 |
|---|---|---|
| φ or χ, rate of Ã (the rate itself) | 2·10⁻⁹ (1·10⁻³) | 1·10⁻¹⁰ (2·10⁻⁴) |
| φ or χ, advection with a shift of 0.3/r² | 7·10⁻¹¹ | 3·10⁻¹² |
| φ or χ, dissipation | 8·10⁻⁸ | 2·10⁻¹⁰ |
| join, error of χ with 4 points (with 6) | 1·10⁻⁶ (3·10⁻⁸) | 9·10⁻⁷ (2·10⁻⁸) |
| rounding of a rate, allowed here: 2·10⁻¹³/h² | 1·10⁻¹² | 4·10⁻¹³ |

An error δ of a single point enters H as about 5δ/h². **Not known beforehand:** the trace of Ã and det γ̃ − 1 in S1 (both zero to rounding in S0), and the difference between filling at each stage and not at all. Both come from C.

## 5. Criteria, fixed now
Only r > 1 is judged: nearer in, the least lapse and the least χ act.

**(a) Rates.** Each program against C in that program's own variable, i ≤ 29.

| Result | Word |
|---|---|
| at most 2·10⁻¹³/h² times the field's largest value, at 99.9 % of a region's points, for every field | **the same** |
| more, in any field and region | **a difference found**: the term is the one whose change in C removes at least 90 % of it; if none does, "found, term not known" |

**(b) One own step, two own steps, and one coarse step.** D is Roemer minus Toolkit, K the same difference in C. The measure is q = rms(D − K)/rms(D), for each region and field.

| q | Word |
|---|---|
| at most 0.1, or D at most ten times the rounding above × step | **the same**: the known differences explain it |
| at least 0.3 | **a difference found**, at that place |
| between | **not decided**: repeated at 0.016 |

**(c) A few steps.** 1, 2, 4, 8 and 32 coarse steps (t = 49) from S0 and S1. H of both is read on the same points, as in PLAN.md, section 21. The ratio starts at 1, since the state is common. They part where it first exceeds 1.5, or falls below 1/1.5, in a shell of section 21 at three outputs running.

## 6. What follows
| Outcome | Next |
|---|---|
| (a) found | the term is read in both programs and checked against the published equation. If ours is wrong, it is repaired by a writer who has not read the Toolkit, and R4 and R7 are run again |
| (a) the same, (b) found | the same for that region: C is changed one operation at a time until K matches |
| (a) and (b) the same, (c) parts | only known differences are left. C's recipes are changed one at a time, over the same steps, and **the share of each in H is reported** |
| nothing parts within t = 49 | S2 is made and loaded into both. It tells whether the excess needs a long time or comes from the state |
| the control below fails | nothing is judged |

## 7. Control
Before the real comparison, three changes are put in by one helper, and the one who reads the results is told neither what nor where: `epsDiss` 0.101 for 0.1 in the Toolkit; `prolongation_order_space` 3 for 5; 10⁻⁸ added to K at one point of the state. Each has to be found with its right term and region. A fourth pair is left unchanged and must be "the same". Each program is also run twice against itself, and program B must repeat the normal `roemer run` to the last bit on the processor.

## 8. Cost
| | Computer time |
|---|---|
| S0, rates and one coarse step in the Toolkit | about 6 minutes of evolution (14 to 18 units of t an hour, 16 threads) and the writing, about 0.8 GB per state |
| S1: R4 to t = 138.24 | 15 minutes on the card |
| 32 coarse steps from both states, Toolkit / Roemer | about 6 hours / 11 minutes |
| C, one coarse step | estimated 1 to 3 hours, not measured |
| S2, if needed | 4 to 9 hours |
| control | about 30 minutes |

(a) and (b) can be decided within half a day once the processor is free; the 6 hours are needed only for (c). The work of the AI assistant is about 1000 lines with tests: some ten minutes of writing, and one to two hours with builds and short trial runs.

## 9. What could not be found out
| Question | Needs |
|---|---|
| Does recovery run MoL_PostStep, and so fill the joins and remove the trace again? If so the common state is the one written after it | MoL's schedule, or B2's log |
| Is the interior's own rate part of the Toolkit's outer condition? `Boundary::radpower` is handed to it (`ML_BSSN_Helper/src/NewRad.c` 146) and the input file does not set it | NewRad, Boundary |
| Do the boundary groups do anything beyond filling when their type is "none"? | Boundary |
| Which of B2's saved states still exist, and is its input file the one made here? | the other computer |
| Roemer's speed on a processor for this grid | a short run |

**A second run in the generalized harmonic formulation?** Not yet: this compares two programs of the same equations, and that system has other variables and needs the inside of the hole cut out.

## 10. Everything the Toolkit runs in one step
The order is that of the schedule B2 prints, as the coordinating session reported it, checked against McLachlan's schedules and `Evolve.cc`. "FORMULAS" gives the part that covers the line; **none** means no part does. R12 and T4 were running when this was written.

| | The Toolkit | Roemer at that point | FORMULAS | Tested |
|---|---|---|---|---|
| 1 | time levels move back by one (`Evolve.cc` 436) | `Begin`, `Hand`: values kept (`mesh/step.rs` 172, 186) | 5 | no |
| | **At each of the four stages** | | | |
| 2 | ML_BSSN_EvolutionInterior, in three parts | `Rates`: `z4c_grid.rs` 813, `z4c_rates.rs` 293–415, 691–767 | 1, 3, 4, 6, 7 | R4 itself; φ or χ: no |
| 3 | the matter terms in it, zero here | zero sources (`z4c_rates.rs` 42) | **none** | no need |
| 4 | ML_BSSN_NewRad: φ, K and α leave with speed √2, the rest with 1 (`NewRad.c` 20–74) | `z4c_grid.rs` 885–901: only α with √2, χ and K with 1; three points further in | **none** | R8 changed the kind of condition: no effect. Speeds and place: no |
| 5 | Dissipation::dissipation_add, empty list | nothing | 2 | no need |
| 6 | MoL_Add | `Combine` (`step.rs` 384–411) | 5 | R12 running (time step) |
| 7 | ML_BSSN_EnforceEverywhere: trace of Ã, least lapse | nothing | 4, 1 | R11: no effect (after whole steps, and with det γ̃ = 1). Least lapse: no |
| 8 | boundary groups: filling from the parent, only after the last stage | `Band` after every stage (`step.rs` 176; `refinement.rs` 135–165) | 5 | R9, R10 (6 points): 13 % of Q; T4 running |
| 9 | symmetry | nothing | **none** | no need: B2 has none. E2 mirrors z |
| 10 | conversion to the physical metric and curvature | nothing; made only when H is read | 8 | no need: not read by the equations |
| 11 | rates of lapse and shift for the physical fields (ML_BSSN_ADMBaseInterior) | nothing | **none** | no need, as 10 |
| | **After the stages** | | | |
| 12 | the constraints, filled like a field | `constraint_fields` (`z4c_grid.rs` 287), at outputs only | 8 | section 21: the reading does not matter |
| 13 | the finer levels, two steps each | the same order (`step.rs` 181–187) | 5 | no need: same |
| 14 | copying to the parent | `Inject` (`refinement.rs` 168–184), one layer fewer | 5 | no |
| 15 | MoL_PostStep again on **every** level: joins filled again | nothing | 5 | no |
| 16 | in it EnforceEverywhere again, so also on the **copied** points | nothing | **none** (part 4 names only the stages) | R11 in part |
| 17 | horizon finder, its surfaces | the horizon observer, at outputs | **none** | no need: they only read |
| 18 | Dissipation::setup_epsdis | nothing | **none** | no need: it serves line 5 |
| 19 | moving of boxes: never after the start (`regrid_every` 0) | none asked for in R4 | **none** | no need |

**Roemer does, and the Toolkit's list has not:**

| | Where | FORMULAS | Acts at r = 6–24 |
|---|---|---|---|
| χ at least 10⁻⁶ inside the rates | `z4c_rates.rs` 298 | 3 | no |
| three filled points between the stages | `step.rs` 176 | 5 | yes |
| `Finish`: the algebraic constraints, off in R4 | `spacetime/algebraic.rs` 97–101 | 4 | no; R11 had it on |
| `Edge`: does nothing for this system, the outer condition is in the rates | `step.rs` 176, 334 | **none** | no |
| check that all values are finite; the limit on damping | `run/drive.rs` 294 | **none** | no: they only read |

**Not covered by FORMULAS.md and able to change a number:** line 4 (speeds and place of the outer condition) and line 16 (the trace removed on copied points). Neither has been tested by itself. Lines 3, 5, 9, 10, 11, 17, 18 and 19 change no evolved number in B2, as far as the sources here show; for 5, 17 and 18 this rests on the input file and the modules' purpose, since their sources are not here.

## 11. First control, 1 January 2027, 15:45: failed. What is changed before the second one
The key was drawn at random by a program and read by nobody before the verdicts. **Three of four cases were right:** nothing put in, 10⁻⁸ at one point of K (box 5, the exact point), and `epsDiss` (the dissipation). **The fourth was wrong:** with `prolongation_order_space = 3` the judge said "a term, not known" in place of "the join". So nothing was judged.

- **Why:** the Toolkit fills a finer box's outer points again when it loads the state. The case therefore began with other values at those points, in every box and nowhere else. The judge had printed exactly this, but its rule for the word looked at the rates first, and they differ at the points beside. *Changed:* if the start differs only at filled points, and not at a single point, the word is "the join".
- **The limit for a rate** was 2·10⁻¹³/h² times the largest value of the same field. K, Γ̃ⁱ and the metric's mixed components are zero in S0, so their limit was zero, and differences of 10⁻¹⁷ counted as found. Section 4 had meant quantities of order one. *Changed:* the largest value counts as at least 1, for rates and steps. At h = 0.384 the limit is then 1.4·10⁻¹² for every field, where the known differences are 10⁻⁹ and more.
- Nothing else moves: q of 0.1 and 0.3, the regions, the 99.9 % and the 90 %.

**Second control:** four new cases with a new key, drawn and kept in the same way. It has to be right in all four.

**How the third calculation was run:** way a (Roemer's) with `--own 29 --variable chi --edge stages --points 4 --leave-out 1`; way b (the Toolkit's) with `--own 29 --variable phi --edge shrink --points 6 --trace stage --edges-too --inverse undivided --fill-again`. The choices follow the tables of FORMULAS.md, parts 3 to 5; the writer of the calculation does not know them.

## 12. Second control: passed. S0 judged, 1 January 2027, 15:58
**The control was right in all four cases** (`results/one_step/second_control.txt`): a point in box 6, the join, the dissipation, nothing.

**S0,** the start data (`results/one_step/S0.txt`):

| | Word |
|---|---|
| (a) rates, each program against the third calculation in its own variable | **the same** in both, in every box, field and region |
| (b) one own step, *inside* | **the same**, 168 of 168 |
| (b) two own steps | inside, near the join and overwritten: **the same**. *Filled* points (30 to 32): **a difference found** in 114 of 630, in boxes 1 to 8 |
| (b) one whole coarse step, where the finest box has made 256 steps | **the same**, 693 of 693, the filled points too |

**Whose is the difference at the filled points?** Roemer agrees with the third calculation there to 10⁻¹⁶. The Toolkit does not, by 10⁻⁸ to 10⁻⁶. It is gone after the coarse step, and no other point shows it. It therefore looks like the moment of writing: the Toolkit writes a level before its outer points have been filled for the last time. That is a reading, not tested. It can carry nothing, since whatever those points did is contained in the coarse step.

**So from the start data there is no unknown difference.** What the two programs do differently in one coarse step is what FORMULAS.md lists, and the third calculation reproduces it. S1, t = 138.24, is next: there the trace of Ã and the determinant are no longer zero.

## 13. S1, t = 138.24, first reading, 1 January 2027, 17:00
**Word of the judge: a difference found** (`results/one_step/S1_first.txt`), and all of it is between the third calculation and the Toolkit. **Roemer agrees with the third calculation to rounding,** in the rates and in its own step.

In S1 det γ̃ − 1 is no longer zero: typically 3.6·10⁻⁶ in box 4 and 2.6·10⁻⁵ in boxes 6 and 7. Two forms of a formula that agree when the determinant is 1 then part. Two causes, both in how the third calculation was run or written:

1. **The rates in φ were computed with the inverse metric divided by the determinant.** The Toolkit does not divide (FORMULAS.md, part 4), and the steps had been run so, but not the rates. In S0 this could not be seen. Run again with `--inverse undivided`, the rates of Γ̃ⁱ, the metric, φ, the lapse and the shift agree to rounding. K and Ã are left.
2. **The second derivative of the lapse is written in another form.** The third calculation contracts a part 2γ̃ᵢⱼ ∂ᵏφ ∂ₖα as it stands, so its trace contains γ̃ⁱʲγ̃ᵢⱼ = 3 det γ̃. The Toolkit puts in 3 by hand, and leaves the part out of Ã. The two then differ by 6 e⁻⁴ᵠ (det γ̃ − 1) ∂ᵏφ ∂ₖα in K, and by −2 e⁻⁴ᵠ (det γ̃ − 1) γ̃ᵢⱼ ∂ᵏφ ∂ₖα in Ã. This was derived from the two formulas and then measured (`one-step/explain_k.py`): in box 6 the difference in K falls from 1.2·10⁻⁶ to 1.3·10⁻¹⁴, where 2.2·10⁻¹¹ is allowed, and in every other box and component tried it falls below the limit too. With the axes turned round, as a control, most of it stays.

**So the rates of both programs are known at S1 too.** Both forms are published; neither is an error. The steps of way b still have the other form, so their verdict (own1, own2, coarse1) is not read. The third calculation gets the second form as an option from its own writer, and S1 is judged again by the same rules.

**Seen by the way:** FORMULAS.md, part 4, lists the determinant, but not that the two programs then solve slightly different equations for K. Roemer divides by it, the Toolkit does not. How much that carries, only longer runs can say.

## 14. S1 judged, 1 January 2027, 17:43: no unknown difference
Way b and the rates in φ were calculated again with `--inverse undivided --lapse-trace reduced`, the form the Toolkit has (`results/one_step/S1.txt`):

| | Word |
|---|---|
| (a) rates, each program against the third calculation in its own variable | **the same** in both |
| (b) one own step, *inside* | **the same**, 168 of 168 |
| (b) two own steps | the same everywhere but at the *filled* points (30 to 32), as in S0 |
| (b) one whole coarse step | **the same**, 693 of 693, the filled points too |

**Neither program has a term, a join or a step that is not on the list.** From the start and from t = 138 the third calculation, written from published equations by somebody who knows neither program, gives one coarse step of each of them, if it is told their choices. So the fast hole's larger constraint error in Roemer comes from the known choices, or from how they add up over many steps. By section 6 they are now changed one at a time. PLAN.md, section 23, does it in the two programs themselves, where a run to t = 150 or more is possible. The steps of part (c) from S0 are B2 and R4 over again and are not made; those from S1 wait for section 23.
