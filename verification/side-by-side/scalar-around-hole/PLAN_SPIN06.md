# Side by side: the scalar field of a hole of spin 0.6

1 January 2027, before any run of this plan. It follows [PLAN.md](PLAN.md), whose word stays *not decided*. The other code, its build, the common problem and the reading of the average are described there (sections 2, 3 and 4) and do not change.

## 1. Question
Check 9 of `verification/new-checks-0.16/PLAN.md` (on main) failed: the average of the scalar field on the horizon should settle at an exact value, and Roemer misses it by more than the 0.3 % allowed. GRFolres came within 0.15 % of the exact value in all four runs of PLAN.md, but one of them had not settled by the condition fixed beforehand.
**At spin 0.6, where the exact average is 1.716240 λ/M², does the other code settle at the exact value, and does Roemer?**

| Word | What it leads to |
|---|---|
| **only Roemer differs** | The fault is looked for in Roemer, from the facts of section 3. The first runs after the word change one thing each: the switch-off zone and the cut-out radius at 0.1M, and then the spacing (0.05M). Whoever repairs Roemer has not read the other code and works from equations and papers. |
| **both differ alike** | The reason is in what the two share: the exact value, the outer edge at 102.4M, or the time of 100M. The exact value is derived once more by another hand, and the outer edge is moved, before anyone changes either code. |
| **neither differs** | The failure of check 9 does not show at this spin. Roemer passes here, check 9 stays failed at spin 0.5 and without spin, and the next step is a third spacing there. |
| **not decided** | No third attempt with other settings under this plan. The exact value keeps the last word: a miss of Roemer against it stays a miss. The Author decides whether the search in Roemer begins without the other code's word. If only the other code misses, this is said, and nothing is concluded about Roemer. |

## 2. A blind case, and its exact value
**No number for spin 0.6 was found in either code:** not in our notes, results and run files, nor in the history of the repository. Spin 0.7 was planned first and dropped, because Roemer's values there had been seen on 19 December.

**The exact average is 1.71623975 λ/M².** `reference/horizon_average.py` of check 9 gives it from the equation □φ = −λ𝒢 on the hole's fixed geometry. It was checked by a second program, `tools/exact_spin06.py`. That one writes the curvature in another form, exchanges the two integrals over the radius so that one of them is done by hand, and integrates adaptively with 30 digits. Both give 1.71623975. They also agree at spin 0.5 (1.76653519) and without spin (11/6). What they share is the equation itself.

## 3. What is known
- **Roemer at 100M:** spin 0.5: −1.58 % at 0.1M and +0.21 % at 0.067M. Without spin: −0.35 % at 0.1M, and −0.42 to −0.44 % against the exact curve already from 40M on.
- **GRFolres at 100M:** spin 0.5: +0.15 % at 0.05M and +0.10 % at 0.0333M. Without spin: +0.11 and +0.08 %.
- **Roemer at spin 0.7, at 60M:** −0.9 % at 0.1M and −0.8 % at 0.067M.
- **Roemer's switch-off zone at stronger coupling** (λ = 0.07M², spin 0.7): moving it changed the average by 5 % at 0.1M, 2.7 % at 0.067M and 0.06 % at 0.05M.
- **Distance from the end of that zone to the horizon in check 9:** 0.166M at spin 0.5, 0.1M without spin.

These are facts for the search after the word. None of them is named as the cause.

## 4. Settings, and what spin 0.6 changes

| | At spin 0.5 | At spin 0.6 | Changed? |
|---|---|---|---|
| horizon, Kerr–Schild radius | 1.866M | 1.8M | by the problem |
| horizon's area | 46.898M² | 45.239M² | by the problem |
| horizon on the other code's grid at the start | 0.467M | 0.45M | by the problem |

### The other code
**Only the spin changes the problem.** Box, levels, damping (κ₁ = 0.625), dissipation, gauge, coupling and order are those of the four runs. The authors' example itself has spin 0.8, and its horizon search starts at 0.5M as ours does.

- **Switch-off (`cutoff_GB` 0.03): kept.** The coupling is within 0.1 % of its full value where χ is at least 0.099. The least χ on the horizon was 0.227 without spin and 0.188 at spin 0.5. GRChombo's paper (arXiv:2112.10567, appendix C) finds that the mean χ on the horizon goes as 0.2666 √(1 − j²) after 40M: 0.267, 0.231 and 0.213 for spins 0, 0.5 and 0.6. Its gauge damps the shift differently, and our least values lie 15 to 19 % below its mean. For spin 0.6 this gives about **0.17**, well above 0.099. The gate measures it.
- **Resolution.** The horizon at the start is 4 % smaller than at spin 0.5: 9.0 cells of 0.05M in radius instead of 9.3. The spacing for the same number of cells would be 0.048M. The boxes of 16³ cells do not allow it: with the mirror plane the grid must have a multiple of 32 cells along an edge. The finest run of section 5 covers this.
- **Saved states** every 6.9M at 0.0333M and every 5.2M at 0.025M instead of every 20M, so that each is about half an hour of work. The results do not depend on it.

### Roemer
**Check 9's set-up is valid at spin 0.6 and is kept.** Only the spin and the end time change.

- **Switch-off zone, 1.3M to 1.7M: kept.** It ends 0.1M inside the horizon at 1.8M. That is the distance check 9 itself had without spin (1.9M and 2M), and less than at spin 0.5 (0.166M). It is one cell at 0.1M and one and a half at 0.067M. Moving the zone inwards would give more room, but it would be a choice of ours, and the test is of check 9's set-up as it stands. If Roemer misses, this zone is the first thing that is varied.
- **Cut-out sphere, radius 1.05M: kept.** It lies between the inner horizon (0.2M) and the outer one everywhere: its Kerr–Schild radius goes from 0.86M at the equator to 1.05M at the poles, inside the zone's beginning. The points filled by copying reach three cells farther, at 0.1M to 1.35M, which is 0.45M inside the horizon at the poles.
- **End: 160M instead of 100M.** This shows the late change beside the other code's. The value at 100M is not affected.
- **Kept too:** λ = 0.001M², the grids (65 points from 3.2M, 97 points from 2.133M, six levels), gauge, dissipation 0.5, damping.
- `roemer check` of 0.18.0 accepts the three files. It computes nothing.

## 5. The runs, and the spacings
**Why the late change was missed.** From 100M to 160M the average changed by −0.121 and −0.072 % at spin 0.5 (0.05M and 0.0333M), and by −0.238 and −0.125 % without spin. The exact curve without spin itself falls by 0.034 % in that time (`reference/settling_1d.txt` of check 9). What is left is 0.087 and 0.038 %, and 0.204 and 0.091 %: for both spins it falls by a factor of 2.2 to 2.3, where the square of the spacing gives 2.25. So the late change is mostly an error of the grid, and **a finer grid is the remedy, not a wider limit.** This rests on two spacings each, and the exact curve is that of the hole without spin.

Expected late change, in per cent, for the two behaviours seen:

| Spacing | as at spin 0.5 | as without spin | as without spin, with the smaller horizon |
|---|---|---|---|
| 0.05M | 0.12 | 0.24 | 0.29 |
| 0.0333M | 0.07 | 0.13 | 0.15 |
| 0.025M | 0.06 | 0.09 | 0.10 |

The limit is 0.15. At 0.05M it is a matter of chance, at 0.0333M it is likely to be met, at 0.025M very likely. **Therefore the pair of spacings follows a rule that is fixed here:**

1. `a06_coarse` (0.05M) and `a06_fine` (0.0333M) are run.
2. If the coarse one has settled, these two are the pair.
3. If it has not, `a06_finest` (0.025M) is run, and 0.0333M and 0.025M are the pair. The coarse run is reported and does not count.
4. If the run at 0.0333M does not count, the word is *not decided*, and `a06_finest` is not run.

The rule looks at the three conditions of section 6 and never at the distance from the exact value. `judge_spin06.py next` applies it and does not print that distance; a test checks that the order of the runs does not depend on it. There is one replacement and no more.

| Run | Code | Finest spacing | To | Processes | Time |
|---|---|---|---|---|---|
| `a06_gate` | GRFolres | 0.05M | 24M | 16 | 0.5 h |
| `a06_coarse` | GRFolres | 0.05M | 160M | 16 | 3.3 h, as measured |
| `a06_fine` | GRFolres | 0.0333M | 160M | 27 | 11.1 to 11.9 h, as measured |
| `a06_finest`, only by rule 3 | GRFolres | 0.025M | 160M | 64 | about 15.5 h |
| `roemer_a05_h010` | Roemer | 0.1M | 100M | one RTX 4090 | 13 min |
| `roemer_a06_h010` | Roemer | 0.1M | 160M | one RTX 4090 | 21 min |
| `roemer_a06_h0067` | Roemer | 0.067M | 160M | one RTX 4090 | 1.9 h |

**Cost:** the other code takes 15 to 16 hours on one computer with 27 cores, or about 370 core-hours. Rule 3 adds about 15.5 hours on 64 cores, or 990 core-hours. That number is reckoned, not measured: four blocks of 16³ for each process as in `a06_fine`, and a third more steps. On 32 processes it takes about 31 hours. Its memory has not been measured; 2.4 times that of `a06_fine` is expected. Roemer takes 2.4 hours on one card, reckoned from check 9.

## 6. Criteria
`tools/judge_spin06.py word FOLDER`, tested on made-up data (`tools/test_judge_spin06.py`).

**The criterion is that of check 9, unchanged:** the average at 100M lies within **0.3 %** of the exact value, in both runs of a code.

**Three conditions for a run of the other code to count, unchanged from PLAN.md:**
- **Settled:** the average changes by at most 0.15 % of the exact value from 100M to 160M.
- **Horizon kept:** from 20M on its area stays within 1 % of the exact one.
- **Switch-off away from the horizon:** from 20M on the least χ on the horizon is at least 0.099.

**For Roemer to count:** from 20M on a horizon is found at every output and its area stays within 1 %. Check 9 did not ask whether its runs had settled. This is not added for Roemer, since it could only excuse a miss; the late change is printed.

| Word | Rule, when all four runs count |
|---|---|
| **neither differs** | both codes meet the criterion |
| **only Roemer differs** | the other code meets it at both spacings, Roemer misses it at one or both |
| **both differ alike** | on the finer grids both miss, with the same sign, and the ratio of the errors lies between one half and two |
| **not decided** | anything else, or a run does not count |

"Alike" is judged on the finer grids, because a reason in the problem itself must not go away with the spacing.

**Not concluded:** anything about the way to the final value, whose time is another one in each code; the cause of a difference; anything about strong coupling.

## 7. Gates
- **The other code, `a06_gate`, half an hour.** At the start the field on the horizon is at most 10⁻⁴ from its value far away, and the area is within 0.2 % of 45.239M². At 1.6M the field is positive and below 2. From 20M to 24M the area is within 1 % and the least χ at least 0.099. In the three runs whose tables are stored here, the least χ after 20M came at 21.3M to 21.6M, so the gate should see the worst moment. If it is missed, nothing long is started, and another switch-off needs a dated change of this plan before any new run.
- **Roemer, `roemer_a05_h010`, 13 minutes.** Check 9 ran on version 0.14.0. Today's version repeats its run at spin 0.5 and 0.1M, and its average at 99.2M must be within 0.02 % of the old 0.00173857. If it is not, something in Roemer has changed, this is looked into first, and the runs at spin 0.6 wait.

## 8. Stopping rules
- A run of the other code stops when the norm of its Hamiltonian constraint exceeds 0.01, when its horizon is lost, or at a value that is not a number. It then does not count and is not repeated with other settings.
- If `a06_coarse` loses its horizon's area or the distance from the switch-off, nothing finer is run.
- **Time limits:** 2 hours for the gate, 10, 36 and 46 hours for the three spacings, 6 hours for each run of Roemer. If the gate takes more than an hour, the computer is too slow, and the long runs wait for a new word.
- **Saved states** about every half hour in both codes; the other code keeps the newest two. The same command goes on from the newest.
- A breakdown of Roemer makes the word *not decided*, and is reported as a failure of its own.
- No setting and no criterion changes after the gate. The start script refuses a folder that belongs to another state of this plan, the judge or the settings.

## 9. Another formulation?
**Not yet.** The two codes already differ in this: GRFolres evolves the modified CCZ4 equations from a puncture, Roemer the modified harmonic ones from Kerr–Schild data with the inside cut out. In neither code is another formulation of this theory a setting. A third witness would be worth its work if the word is *both differ alike* or *not decided*. It should then be a harmonic code on Kerr–Schild slices, where the way to the final value can be compared too. Whether a public one can do this by settings has not been looked up.

## 10. Predictions
- **The other code meets the criterion** at both spacings, with +0.05 to +0.25 %: nine in ten. It did so at both other spins.
- **Its coarse run has settled:** about even. Rule 3 is then needed in every second case.
- **Roemer misses at 0.1M:** four in five, by 0.3 to 1.6 % low, as at the spins on either side. At 0.067M: about even.
- **The word:** *only Roemer differs*, seven in ten.
- **A risk we cannot price:** the other code runs with κ₃ = 1. In Roemer's own CCZ4, a hole of spin 0.84 shrinks with that value. At spin 0.5 the other code's area stayed within 0.16 %. The condition on the area would show it; an area 1 % too small would by itself raise the average by about 1 %, so the judge prints both.

## 11. How to start
**The other code on a fresh rented computer** with Ubuntu 22.04 and at least 27 real cores (64 for `a06_finest`), as root, with this folder copied to it:

    build_grfolres.sh ~/scalar/code
    run_spin06.sh other ~/scalar/code/GRFolres/Examples/KerrBH4dST/Main_KerrBH4dST...ex FOLDER

`build_grfolres.sh` installs the packages, fetches the sources at fixed commits, builds the program with 12 processes and prints the second command with the full name of the program. Our records of the computers of the four runs:

| | |
|---|---|
| system | Ubuntu 22.04: gcc 11.4.0, Open MPI 4.1.2, HDF5 1.10.7, PETSc 3.15.5 |
| sources | GRFolres 5700231, GRChombo 37e6595, Chombo 8684f2e |
| packages | about a minute, estimated; only their end is recorded |
| program | 67 s on the first computer, 43 s on the second |

The script says so if a version is another one. Ubuntu 24.04 has not been tried. The program is made for the processor it is built on, so each computer builds its own.
`run_spin06.sh` runs the gate, the coarse and the fine run, asks the judge, and runs `a06_finest` only if rule 3 asks for it. If the computer has fewer than 64 hardware threads, it stops there and says so; the folder with its tables goes to a larger one, and the same command goes on.

On the computer with the card, independently and at the same time:

    SOURCE=/path/to/main run_spin06.sh roemer /path/to/roemer FOLDER

With all tables in one folder: `python3 tools/judge_spin06.py word FOLDER`.

## 12. Judged, 1 January 2027, 23:01
**The word is: only Roemer differs.** All four runs count, and the coarse run of the other code had settled, so its pair is 0.05M and 0.0333M and no finer run was needed. Nobody had looked at Roemer's tables (from 14:37) before the other code ended.

| Run | At 100M, from the exact average | Allowed | Change to 160M | Area within |
|---|---|---|---|---|
| GRFolres, 0.05M | **+0.15 %** | 0.3 % | −0.072 % | 0.19 % |
| GRFolres, 0.0333M | **+0.10 %** | 0.3 % | −0.050 % | 0.09 % |
| Roemer, 0.1M | **+0.58 %, missed** | 0.3 % | 0.000 % | 0.11 % |
| Roemer, 0.067M | **−0.76 %, missed** | 0.3 % | −0.025 % | 0.02 % |

- The gate of the other code passed (least χ on the horizon 0.170, as reckoned). Today's Roemer repeats check 9's run at spin 0.5 to 0.0000 %.
- **Roemer has settled in both runs, at two values 1.3 % apart, one above and one below the exact one.** At spin 0.5 it was −1.58 % at 0.1M and +0.21 % at 0.067M: also on both sides, the other way round. So two spacings say nothing of an order here, and one that is met can be met by chance.
- **Predictions:** the other code as predicted (nine in ten), its coarse run settled (even), Roemer missed at both (four in five; even), but at 0.1M above and not below. The word as predicted (seven in ten).

**What comes next.** Section 1 named the first runs after this word: one setting at a time. Since then it is a rule (D177) that the lists and formulas of both programs come before such runs. So: first the two lists and the formulas of all that acts on the average, the reading of the average included; then one step or one reading from the same state, if the two programs allow it; and only then the runs of section 1, each with its own question.
The tables are in `results/spin06`.
