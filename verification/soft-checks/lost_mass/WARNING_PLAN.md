# The rest-mass warning on refined grids: when it speaks and when it is silent

24 December 2026, written and committed before the code for refined grids exists or was tried. One level: already on this branch (b69eff77).

**The mark**, the same on both: 0.05 % (5·10⁻⁴) of the first row's rest mass, looked at when a row of the first `fluid` observer is written; one line in the log, once, also through a resume.

**What is compared with the mark.** One level: the change of the rest mass, all that is known there. Refined: the part of the change that is not physical,

N = change + outflow − `excised` = Σ (paths other than `excised`) + regrid + remainder, summed over the rows of `fluid_interventions`.

| Case | Warn? | Why |
|---|---|---|
| Matter leaves through the outer boundary (`outflow`) | silent, refined; one level cannot tell | It moves out of the grid by the equations; the budget has measured it. The boundary may be too near, but that is another matter |
| Matter deleted by the excision inside a horizon (`excised`) | silent | It has fallen into the hole; nothing outside can feel it |
| `strong_field` and `covered` | silent in the rows from the first with an `excised` cell on; before that, counted | Near a hole (within 1.2 horizon radii) these resets belong to the excision's surroundings. Without a hole a star that is reset there is a fault |
| `floor`, `tau_nonpositive`, `reset_below` | counted, also after a horizon is found | Matter outside the hole that is deleted is the fault this is about; a disc or ejecta lose it too |
| `regrid`, remainder | counted | Neither is physical. With a magnetic field the paths are not counted yet, so all of the loss is in the remainder: the line then says that no path is known |
| A gain | as a loss, by its size | A floor that adds mass is as wrong |
| One level after an excision | silent from then on | Without a budget the hole's share cannot be told from the floor's |
| One level, matter leaving through the edge | **speaks** | It cannot be told apart, and the line names both. To be silent there would hide the floor in every small box |
| Resumed | not said again | The earlier rows come back with the output |
| No `fluid` observer | silent | Nothing is looked at; the guide says so |

**The wording**: as on one level, then the paths with at least a tenth of the largest part, largest first, with their share in %; and what left through the boundary if that is above the mark, so that the reader does not take the two together.

**Expected**, from finished runs' files, where the rule can be tried without a new run: r-mc (0.0125 %) silent; r-wenoz at about t = 45; r-floor8 at t = 20; r-floor8-thr1 silent; the two migrations between t = 100 and 150, naming `floor`. Not known: the runs of the golden records.

**Nothing else changes**: no output, series, attribute, checkpoint section or number. Marks for that: `golden_runs`, `run_loop`, `fluid_options_golden`, `identity_v2_golden` and `stable_interface` pass unchanged.

## Outcome (the same day)

The rule replayed on the finished files: r-mc and r-floor8-thr1 silent; r-wenoz at t = 46, r-floor8 at t = 20, the migrations at t = 121.6 (spacing 0.2) and 120 (0.25), each naming `floor` with 100 %. All as expected. The rows for the outer boundary, the excision, the strong field and the other paths are
tested on made-up budgets only (`rest_mass_watch.rs`); no run with a black hole or a magnetic field was tried.
