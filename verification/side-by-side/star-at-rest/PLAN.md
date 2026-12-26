# Side by side: the star at rest

24 December 2026, before any judged run. The form is that of [the folder](../README.md). Known of our own star: [star_drift](https://github.com/ncnielsen/roemer/tree/diag/star-drift-0.14/verification/soft-checks/star_drift) on `diag/star-drift-0.14`.

## 1. Question
Check 5 of the soft checks fails: the star's central density sinks and the lapse rises. We found two causes in our code. **Does an established code show them with the same settings?**
- *Cause A*, the outer boundary: the lapse at the grid's edge rises by 8.3 % by t = 900 (spacing 0.5). *Cause B*, the reconstruction (MC): entropy moves out of the centre, the star swells.
- Not in the other code: ours to repair, and its way can be described in words. In both: a property of the method; the repair is another method.

## 2. The other code
GR-Athena++, github.com/computationalrelativity/gr-athena, **f534ca0f** (18 September 2026, its newest on 24 December; looked up again on the day of the runs). BSD 3-clause; asks for a citation of its two method papers (arXiv:2101.08289, 2311.04989). Built on iconia, g++ 15.2, without MPI:
`configure.py --prob=gr_tov --coord=gr_dynamical --eospolicy=idealgas --errorpolicy=reset_floor -f -g -z -z_cx -omp -hdf5 -h5double -gsl`, with `--nghost=3` for the matched runs (derivatives of 4th order, dissipation of 6th, as ours) and `--nghost=4` for its own settings (6th and 8th).

## 3. The common problem
TOV star, K = 100, Γ = 2, ρ_c = 1.28·10⁻³ (M = 1.400, rest mass 1.506, isotropic radius 8.125), energy evolved. Cube of half-width 24, one level, no symmetry. Spacings **0.5** (96³) and **0.375** (128³). Even numbers of points: the star's centre lies between eight points, and *both codes hold
fluid and spacetime at exactly the same places*. Time step a quarter of the spacing, Runge–Kutta of order 3. Z4c, κ₁ = 0.02, κ₂ = 0, dissipation 0.1; 1+log lapse and Gamma driver (¾, η = 2), both with advection; the star's own lapse at the start, no shift.
Fluid: MC, HLLE; atmosphere 10⁻¹⁰, reset below 100 times that, pressure of the thin gas K ρ² (*ours had 100 times more; corrected in section 4*).

## 4. Differences that remain

| | GR-Athena++ | Roemer | Can change |
|---|---|---|---|
| outer boundary | Sommerfeld for K̂, Θ, Γ̃, Ã only; lapse, χ, γ̃, shift from the equations | Sommerfeld for all, with the interior's own rate added (power 1) | **cause A** |
| reset | when ρ falls below the threshold | when D, taken without √γ, does: ρW | next to nothing for slow gas (*corrected on 25 December: it said that D is up to twice ρ here*) |
| pressure of the thin gas | K ρ² = 10⁻¹⁸ | 10⁻⁶ ρ = 10⁻¹⁶ (*found on 25 December*) | the surface: 3.4 % of the change of D there in the first step. To be matched before the gate |
| Γ | 2 − 2·10⁻¹⁶ | 2 | none, once set so: see section 5 |
| metric at the cells' faces | from four cells (*read off its numbers, not its source*) | mean of two; four as an option | the force inside: about 1 % in the first step. **The reason why the gate was not passed** |
| after a failed recovery | atmosphere | density kept | the surface; none has occurred |
| det γ̃ = 1, tr Ã = 0 | imposed at every stage | drift freely (our option `impose_algebraic_constraints` is off) | constraints |
| one term of the Ricci tensor | the published form (found before, 66f54820) | the evolved Γ̃ | constraints |
| reconstructed | ρ, pressure, W v | ρ, pressure, v | next to nothing at v ≪ 1; **both take the pressure**, so MC's entropy error should be the same |
| dissipation | 0.1 | 0.1 | none: the same number means the same strength (both: 1/64 of it, for the 6th-order term) |
| initial data | its own TOV solver and table | ours | the first digits |

**Fixed fluid, evolving spacetime:** the code has no setting for it, and it is not changed. That part is left out. Cause A shows by itself at the grid's edge, outside the star.

## 5. Seen already (trials, half-width 12, to t = 4 at most; the other code with dissipation 0.5)

| spacing 0.5 | ρ at the centre, t = 0 | 0.5 | 4 | rest mass, change to 4 |
|---|---|---|---|---|
| GR-Athena++, matched | 1.270346·10⁻³ | 1.268541 | 1.265998 | −1.6·10⁻⁶ |
| Roemer a94cb007 (development build of 0.15) | 1.27035·10⁻³ | 1.26854 | 1.26611 | −3.1·10⁻⁶ |
| GR-Athena++, its own settings | 1.270346·10⁻³ | 1.270346 | 1.270468 | < 10⁻⁸ |

So for four time units the codes agree to 10⁻⁴, and **the other code's own settings keep the star far better than MC does in either**. This makes the predictions for B less blind; for A nothing was seen.
Two traps: (a) with the spacetime on *vertices* (`-z_vc`) and more than one block the star loses 5 % of its rest mass by t = 2 and gains momentum, in every scheme, also with `-Og`; with cell centres (`-z_cx`) it does not. We do not know why, and use cell centres. *Our settings are not the reason:* with those of its method paper (arXiv:2311.04989: WENO-Z, threshold 1, floor 10⁻¹³ of the maximum, dissipation 0.5, blocks of 16 cells; the Riemann solver LLF is our choice) 27 blocks lose 3.6 % by t = 2, one block 4·10⁻¹³ (relative). The paper, on vertices, reports 10⁻¹¹. Still different from the paper: its refined grid, the version of the code, the compiler. The public repository has no example of a star, and the folder of set-ups it points to could not be opened. (b) A grid point exactly at the star's centre gives wrong data
there (lapse 0): hence even grids.

**The whole state, for tracing (25 December 2026, not judged).** Both codes can now write all 22 fields of the spacetime and the fluid's 10 numbers: ours with `all=1`, the other by its settings (`hydro.prim`, `geom.z4c`, `hydro.cons`; `tools/state.py` brings it into our form). Tried at half-width 12, dissipation 0.1, four steps to t = 0.5. The start: the fluid within 2·10⁻⁷, lapse and χ within 2·10⁻⁵, all else to rounding. The other code's eight octants are equal to the last bit.
*Seen, and it concerns A:* the spacetimes part at the grid's edge from the first step on (r = 10 to 12; lapse 10⁻⁴, χ 3·10⁻⁴ by t = 0.5). Criterion and prediction for A were committed before and stay.

**Γ was 2.00001 in the other code (found on 25 December).** The laptop session's tracer read it off the saved numbers (`trace/RESULTS.md` on `verify/trace-tools-0.16`). The reason: its set-up of the ideal gas turns every `gamma` of 2 or more into 2.00001, without a message (`src/z4c/primitive/idealgas.hpp`, line 149). Input 1.9999999999999998, the last number below 2, is kept as it is.
The same trial again with it, at t = 0: χ and lapse within 1.0·10⁻⁹ (before: 2·10⁻⁵), ρ within 4.2·10⁻⁹ of ρ_c (1.24·10⁻⁵). The momentum's difference inside, 1 %, stays. All trials of 24 December, in the table above too, ran with 2.00001.

**Which criteria these trials can have influenced** (they were seen before the criteria were written):
"B is the method's" (the matched codes were seen to agree), "WENO-Z cures B in both" and "its own settings pass check 5" (it was seen to hold the star, for four time units of 1000), and the gate's 0.05 % for ρ (they agreed to 0.01 %). *Not influenced:* A, as no edge value was looked at, and the mass loss of WENO-Z over long times. Each result is published with this remark.

**Two questions, answered apart.** *Is our code right?* The matched runs (gate, F1, F2, C1, C2) answer it. *Is our method good enough?* O1 and O2 against check 5's marks answer it, and say nothing about the first. If O2 holds the star to t = 1000 where our default does not, the method is what to improve: then a plan for a reconstruction of higher order and a lower floor, written from the papers.

## 6. The gate
Both codes, matched, half-width 24, spacing 0.5, to t = 20. Passed if ρ at the centre agrees within 0.05 % and its *change* within 20 %, the lapse at the centre within 0.01 %, and the initial density at every point with ρ > 10⁻⁶ within **10⁻⁵ of its value**. Not passed: nothing further is run until the reason is known.
*The criterion for the density is the first one again (25 December, still before the gate): within **10⁻⁵ of its value** where ρ > 10⁻⁶.* It had been loosened to 2·10⁻⁵ of ρ_c because the other star was 1.24·10⁻⁵ of ρ_c off and no setting of its solver changed that. The reason is found: it ran with Γ = 2.00001 (section 5). With Γ = 2 the two stars agree to 9.9·10⁻⁷ of the value.
**Fixed on 25 December, before the gate.** (1) Ours is built from `feat/star-balance-0.16`, cfe6f7eb, and runs in the matched runs with `coldk=100`: its thin gas then has the other code's pressure, K ρ². (2) The metric at the cells' faces stays our default, the mean of two cells (`face=mean`). The laptop session's tracing points to four cells in the other code. So this difference remains, about 1 % of the force inside; the question is about Roemer as it is used.
(3) The gate is run twice, with the spacetime evolved and fixed (`gate`, `gate-fixed`), and **both must pass**. Every number is taken at t = 20, its change from t = 0. In the fixed run the lapse says nothing. (4) GR-Athena++'s newest version today is still f534ca0f.

Our tool, the example `star_side_by_side`, was tried on 48 points to t = 4: one octant equals the library's full grid to 3·10⁻¹⁵ in every field, and the program's own central density and lapse to 4·10⁻¹⁴ and 5·10⁻¹² for the same run file.
`tools/compare.py` was tried on the old trials (half-width 12, dissipation 0.5 in both, t = 4); it showed the edge lapse (r = 10) moving by −2.0·10⁻⁴ in ours and −2·10⁻⁶ in the other: seen after the criterion and prediction for A were committed.

### Result of the gate with the spacetime evolved (25 December): NOT PASSED
Judged once; [results/gate.txt](results/gate.txt), [gate.csv](results/gate.csv).

| at t = 20 | ours | theirs | difference | allowed | |
|---|---|---|---|---|---|
| density at the start, ρ > 10⁻⁶ | | | 9.9·10⁻⁷ | 10⁻⁵ | met |
| ρ at the centre | 1.265081·10⁻³ | 1.263643·10⁻³ | 0.114 % | 0.05 % | **not met** |
| its change | −0.415 % | −0.528 % | 21 % | 20 % | **not met** |
| lapse at the centre | 0.671493 | 0.671591 | 0.0147 % | 0.01 % | **not met** |

No criterion is moved. **None of the long runs starts until the reason is known** (this section's rule). The fixed run was still going when this was written, and nothing of it had been looked at.

**The search for the reason, fixed before it is begun.** Only ours is run again, as in the gate, with one part exchanged at a time; the other code's run stays the same.
*G1* `face=four_point`. *G2* `bc=none` (plain Sommerfeld, no interior rate added). *G3* `half=48`: the edge is too far to reach the centre by t = 20. *G4* G1 and G3 together. G1 also with the fixed spacetime, beside `gate-fixed`.
**A part is named the reason** only if exchanging it alone brings all three failed numbers inside the gate's criteria. If only G4 does, the reason is both parts together; if none does, the reason is not found and the long runs stay closed. A smaller difference is reported as such, no more.
**Prediction:** G1 is the reason. The densities part near the centre from t = 1.5 to 3.5 on, before anything from the edge can arrive there. The edge is seen in the lapse only, and G3 alone changes ρ at the centre by less than a tenth of the difference.
A gate passed by an exchanged part does not turn this result into a pass: it stays "not passed, reason found".

### Result with the spacetime fixed, and the reason (25 December, 09:05)
**Fixed spacetime: not passed** either: ρ at the centre 0.076 % apart (0.05 allowed), its change 30 % (20 allowed). [results/gate-fixed.txt](results/gate-fixed.txt)

**The reason is the metric at the cells' faces.** With `face=four_point` alone in ours, every criterion is met, in both spacetimes:

| ours against theirs at t = 20 | ρ at the centre | its change | lapse at the centre |
|---|---|---|---|
| allowed | 5·10⁻⁴ | 0.2 | 10⁻⁴ |
| evolved, as the gate was run (mean of two) | 1.1·10⁻³ | 0.21 | 1.5·10⁻⁴ |
| evolved, *G1* four cells | **4.4·10⁻⁷** | **8·10⁻⁵** | **4.6·10⁻⁸** |
| evolved, *G2* plain Sommerfeld | 1.1·10⁻³ | 0.21 | 1.4·10⁻⁴ |
| fixed, mean of two | 7.6·10⁻⁴ | 0.30 | – |
| fixed, *G1* four cells | **3·10⁻⁸** | **1.2·10⁻⁵** | – |

So the prediction holds. The four-cell formula was derived from Taylor's series, and that the other code uses four was read off its numbers, not its source. *G4* (the far edge and four cells) was not finished, as it is no longer needed.
*G3*, the far edge alone (half-width 48), ended at 12:37: it changes ρ at the centre by 2.8·10⁻⁷ of its value and the lapse there by 5.7·10⁻⁸, four thousand times less than the difference between the codes. So the edge is not the reason, as predicted. **But the drift of our lapse near the edge is the edge's own:**
at r = 23.75 it falls by 4.1·10⁻⁴ by t = 20 with the edge at 24, and by 5·10⁻⁶ with the edge at 48. The other code's edge does not do this.
**The gate stays "not passed, reason found".** What still differs with G1: the surface (ρ by 4.8·10⁻⁴ of ρ_c at r = 7.7 to 8.2, from t = 2.5 on; rest mass −2.2·10⁻⁵ in ours, −2.8·10⁻⁵ in theirs) and the lapse at the edge (−3.2·10⁻⁴ and −8·10⁻⁶).
**It does not say that four cells are better.** Here the star's centre sinks *more* with them: −0.53 % by t = 20 against −0.41 % with the mean of two, and −0.25 % against −0.18 % with the spacetime fixed.

**The long runs, amended before any of them has started.** Each of ours, F1 to C3, is made twice, with the mean of two (Roemer as it is used) and with four cells (`four`: the closest match). The criteria of section 8 are applied to each of the two. A row counts only if both give the same answer; otherwise it says "hangs on the faces".

**The same runs also answer another question** (D104, `rule_choosing_methods.md` on main, where its criteria stand): does the star keep better with WENO-Z and four cells than with MC and two? *Today* is ours of C1 and C2, *new* is `four` of C3 and, added for this, `new` of C2 (WENO-Z, four cells, spacing 0.375, t = 500).
All of ours run with 38b020a7, which is cfe6f7eb with two more outputs: the root mean square speed inside r = 6.5, and in C1 to C3 every 5 the plane next to z = 0, for pictures. The other code saves the same plane. Tried on short runs of both: everything else they write is the same, byte for byte in ours, number for number in the fields of the other. Order: C1, F1, C3, F3, C2, then the rest.

## 7. The runs

| | Scheme | Spacetime | Spacing | To t | GR-Athena++, core hours |
|---|---|---|---|---|---|
| F1 | matched | fixed | 0.5 | 1000 | 18 |
| F2 | matched | fixed | 0.375 | 500 | 28 |
| F3 | WENO-Z, HLLE | fixed | 0.5 | 1000 | 18 |
| C1 | matched | evolved | 0.5 | 1000 | 31 |
| C2 | matched | evolved | 0.375 | 500 | 49 |
| C3 | WENO-Z, HLLE | evolved | 0.5 | 1000 | 31 |
| O1 | its own: WENO-Z, LLF, floor 10⁻¹³, threshold 1, nghost 4, dissipation 0.5 | evolved | 0.5 | 1000 | 38 |
| O2 | the same | evolved | 0.375 | 1000 | 119 |

**332 core hours** by the trials' speed on the full machine (63 000 cells per second and core matched, 52 000 with its own): about **21 h on 16 threads**, perhaps half when nothing else runs. Ours, F1 to C3 in one octant: about 40 core hours, **3 h beside it**. No card. Work before it: about 2 h (the tool, its test, the reader of both outputs).
Order: gate, C1, F1, C3, F3, C2, F2, O1, O2. A first answer after C1 (about 2 h).

**The paper's own problem** (D96; Font et al. 2002, gr-qc/0110047, Fig. 3, the source of marks 5a–5c). Same star; boundary at 1.7 stellar radii (half-width 13.8), spacings 0.432, 0.216, 0.144, one octant. Two runs are added in GR-Athena++, full cube of 64³ at 0.432, to t = 995 (4.9 ms): **P1** matched, **P2** its own settings; about 11 and 13 core hours, 2 h on 16 threads. The curve at 0.216 would cost some 170 core hours more and is not planned.
Reported, not judged: largest and mean change of ρ_c beside the paper's 3.79 % and 1.13 %.
**A difference missing from the marks' plan of check 5:** for stable stars its authors prefer the *adiabatic* law, pressure from density alone ("in all of the evolutions of stable configurations which remain close to equilibrium … the adiabatic EOS is preferred"), and find the drift about twice as large with the ideal gas (Sec. IV A, Fig. 1, another star). The caption of Fig. 3 does not name the law; by that sentence it is the adiabatic one. Our check 5 evolves the energy.
With the adiabatic law cause B cannot occur at all. The verdict of check 5 does not change, nor its marks: twice 0.77 % is still below our 3.1 %. Our tool can put the pressure back on p = K ρ² after every step (`entropy=1`), the other code has no setting for it that we know. (This law was noted before, on 23 December, in the plan of `star_drift`; it is new only in this list of differences.)

## 8. What is compared, predictions, criteria
Means over t = 900 ± 100 at 0.5, 400 ± 100 at 0.375, from both outputs by one tool: relative change of ρ and lapse at the centre, of the **lapse at the edge** (mean over the outermost sphere inside the cube, r = 22), of **p/(Kρ²) at the centre**, of the areal radius where ρ = 0.1 ρ_c(0), of the rest mass.
Every 0.5 to t = 20 and every 25 after: the difference of ρ, momentum and lapse point by point; the **first time and place** where it passes 10⁻⁵, 10⁻⁴ and 10⁻³ of the central value, and the momentum in the cells with 10⁻⁸ < ρ < 10⁻⁵. These are reported, not judged.

| | Criterion (C1; the same must hold in C2) | Prediction |
|---|---|---|
| **A is ours** | its edge lapse moves by at most a fifth of ours. **Shared**: at least half. Between: in part | ours. Its lapse is not held at the edge either, but no constant is fed in. Moderately sure |
| **B is the method's** | its entropy at the centre changes by 0.8 to 1.25 times ours (F1 and C1). **Ours**: at most a fifth. Between: in part | the method's |
| **WENO-Z cures B in both** | in C3 both change it by at most a fifth of their own C1 | yes, as in ours before |
| **the mass loss of WENO-Z is shared** | in C3 its loss at the reset is 0.5 to 2 times ours. **Ours**: at most a fifth | shared, for the same threshold |
| **its own settings pass check 5** | O2: largest change of ρ_c to t = 995 ≤ 3.0 %, mean over 3.5 to 4.9 ms ≤ 0.77 % (marks 5b, 5c). Its verdict, not ours | both met |

If C1 and C2 disagree on a row, the row is *not decided*. **Not concluded from this:** which code is right where both drift; anything about refined grids, moving stars or neutron-star mergers; which part of its own settings helps, as O1 changes five things at once.

### Result of C1 (25 December 2026, 16:40): the drift of the lapse is ours, most of the density's is not
Judged once, each of ours; [results/C1.txt](results/C1.txt), [C1-four.txt](results/C1-four.txt). Changes from t = 0 to the mean over t = 800 to 1000:

| | ours, two cells | ours, four | GR-Athena++ |
|---|---|---|---|
| **lapse near the edge** (r = 22) | **+8.5 %** | **+8.5 %** | −0.009 % |
| lapse at the centre | +12.4 % | +12.4 % | +3.6 % |
| ρ at the centre | −15.5 % | −15.6 % | −12.0 % |
| p/(Kρ²) at the centre | −4.13 % | −4.11 % | −4.97 % |
| rest mass | −3.8·10⁻⁴ | −3.9·10⁻⁴ | −1.4·10⁻³ |

![C1](results/C1.png)

- **A is ours,** in C1: the other's edge lapse moves by a thousandth of ours (a fifth allowed). From t = 200 on ours grows evenly, by 1.1 to 1.2·10⁻⁴ per unit of time, with no sign of an end, and no message tells of it. The lapse at the centre follows it.
- **B is the method's,** in C1: the other's entropy at the centre changes by 1.20 times ours (1.21 with four cells; 0.8 to 1.25 allowed), near the upper limit. F1 has to say the same.
- Both rows count only when C2 agrees (section 8).
- **Most of the fall of the density is shared:** −12 % in the other code, whose edge holds. So a better edge would not cure it. This scheme at about 16 points across the star's radius (h = 0.5) is not good enough for this length of time, in either code.
- The two versions of ours hardly differ here: over a long time the faces matter little beside the edge.
- The other code loses 3.7 times more rest mass.

### Result of F1 (25 December 2026, 20:40): with the spacetime fixed the two codes agree
Judged once, each of ours; [results/F1.txt](results/F1.txt), [F1-four.txt](results/F1-four.txt). Changes from t = 0 to the mean over t = 800 to 1000:

| | ours, two cells | ours, four | GR-Athena++ |
|---|---|---|---|
| **p/(Kρ²) at the centre** | **−4.464 %** | **−4.478 %** | **−4.468 %** |
| ρ at the centre | +0.35 % | +0.30 % | +0.29 % |
| radius where ρ is a tenth of its first central value | +2.76 % | +2.75 % | +2.74 % |
| rest mass | −7.4·10⁻⁴ | −7.4·10⁻⁴ | −1.02·10⁻³ |

![F1](results/F1.png)

- **B is the method's,** in F1 as in C1: the other's entropy changes by 1.001 times ours (0.998 with four cells; 0.8 to 1.25 allowed). It counts when C2 agrees.
- **At t = 1000 the density differs by at most 7·10⁻⁴ of the central value** (6·10⁻⁴ with four cells), at any point of the grid. So where the metric stands still our treatment of the fluid does what the other code's does.
- **What this says about C1:** with the spacetime fixed the central density stays within 1.9 % at all times in both; with it evolved it falls by 15.5 % in ours and by 12.0 % in the other. The fall needs the evolved spacetime in both codes, and the part that is only ours goes with our lapse, whose drift comes from the edge. That the edge causes that part is likely, not shown.
- The other code loses 1.4 times more rest mass here, 3.7 times more in C1.
- The other code's run was ended by its own watch for hanging after a pause of ours, and went on from its checkpoint; an output written twice was the same to the last bit.

**The search for what in our edge does it, fixed before its runs** (reported, not judged; ours alone, two cells, otherwise as C1):
*E1* `bc=none`, plain Sommerfeld without the interior's rate, to t = 1000. *E2* `half=36`, the edge half as far again, to t = 400.
Prediction: E1 drifts as well, by more than 1 % at r = 22, since plain Sommerfeld holds the lapse to a wrong constant (in G2 it moved by +5·10⁻⁴ by t = 20, ours by −3·10⁻⁴). E2: the lapse at its own edge (r = 34) moves by less than half of C1's 2.6 % at t = 400.
If E1 stays below a fifth of C1's drift, the interior's rate is the cause. The repair is not written by the author of these comparisons (CLEAN_ROOM.md).

### Result of E1 (25 December 2026, 20:55): the interior's rate is the cause
[results/E1.txt](results/E1.txt), compared with GR-Athena++'s C1. Changes from t = 0 to the mean over t = 800 to 1000:

| | ours, C1 | ours, **E1** (plain Sommerfeld) | GR-Athena++ |
|---|---|---|---|
| lapse near the edge (r = 22) | +8.5 % | **+0.097 %** | −0.009 % |
| lapse at the centre | +12.4 % | **+3.69 %** | +3.60 % |
| ρ at the centre | −15.5 % | **−11.8 %** | −12.0 % |
| p/(Kρ²) at the centre | −4.13 % | −5.06 % | −4.97 % |
| rest mass | −3.8·10⁻⁴ | −8.6·10⁻⁴ | −1.4·10⁻³ |

![E1](results/E1.png)

- **The cause is found, by the rule above:** without the interior's rate the lapse near the edge moves by an 88th of C1's drift (a fifth asked for). The lapse there jumps by 0.1 % in the first 100 units of time and then stays.
- **My prediction was wrong:** I expected more than 1 % with plain Sommerfeld as well.
- The star swings a little more in E1 than in either other run (the density at the centre, up to t = 500).
- **It also shows what F1 left open:** our extra fall of the density came from the edge. With this one part exchanged both codes lose about 12 %, and that remainder is the method's or the spacing's in both.
- **The interior's rate ("NewRad", power 1) is on in every run file with an open boundary,** and no key turns it off. So the drift can be in every long run whose edge is near, without a message. How large it is in a run with black holes has not been measured.
- **This does not yet make plain Sommerfeld the better choice.** It is one star, one spacing, one distance of the edge. The correction was added for fields that fall off as a power of r and do not radiate, as those of a black hole do; what is lost without it there is not known.


**The four-cell half is dropped** (decision D126, 26 December 2026): of C3, F3 and C2 only ours with two cells and the other code's run, by `tools/run_long3.sh`; C2's extra run for D104 falls away with it. C3's four-cell run was ended at t = 299 of 1000 and is not judged. Ours of C3 goes on from its checkpoint and the other from its restart file at t = 500.

## 9. Stopping rules
Each run once; a crash is reported, and repeated only if it came from outside. A change of > 30 % in ρ_c ends a run. No setting is tuned after the gate. If the other code gets a new version before the runs, that one is built and the gate is run with it; after the gate the version stays. 16 threads at most, nice 19, checkpoints every hour;
not before 0.15 is out.
