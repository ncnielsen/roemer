# Several real cards in one computer: the first rental (D87)

Written on 24 December 2026, before the code of the runs and before any run. A missed mark is reported as missed and stays here; none is moved.

## The question

Blocks on several cards of one computer have only run in emulation so far. **Do they give the same values on real cards, to the last bit, and how much
quicker are they?** The rest follows from the answer: without equal values no time is worth anything.

**The computer:** RunPod community, 4 × A100 SXM 80 GB, 128 processor threads, about 1 TB of memory, 5.56 dollars an hour on 24 December (read again before the start).
**The limit:** 30 dollars = 5.4 hours. Planned: 4 hours for the script, 1 hour in reserve (27.80 dollars in all).
**The code:** `integration/0.15-b` at 71238d3d; this branch adds tests and measuring programs only, no change to a kernel or to how a run is planned.

## Marks

"One card" is one of the same four. "Differ" means: any bit of any value of the state, of the fluid's budget or of an output file.

### Values

| Mark | What runs, on 1, 2, 3 and 4 cards against one card (and the processor) | Pass |
|---|---|---|
| W0 | the kernels' own test on each of the four cards by itself | 0 values differ from the processor |
| W1 | black-hole boxes that move and merge; an adaptive tree | 0 differ |
| W2 | a star on a tree; two stars whose boxes merge | 0 differ |
| W3 | a magnetised star; two whose boxes merge | 0 differ |
| W4 | a star with neutrinos (leakage; M1); two with M1 whose boxes merge; M1 with a magnetic field | 0 differ |
| W5 | a periodic universe | 0 differ |
| W6 | a boson star, whose boxes move and merge | 0 differ |
| W7 | whole runs from run files on two cards, stopped and continued on three, one and the processor | the recorded digests |
| W8 | the large layouts of the times below, after their last step | 0 differ from one card (512³, which no single card holds: four cards from two) |

A test that is skipped (too few cards) counts as not run, never as passed.

### Times

The speed-up is that of the counted steps (the first is not counted), against the **faster** of the two ways to run on one card (the ordinary one, and blocks).

| Mark | Layout | Pass |
|---|---|---|
| T1 | the binary B of `plan_multi_gpu.md` (finest spacing 0.0039 M), all levels merged | **at least 2.8** on four cards (S9's mark), at least 1.6 on two (S8b's) |
| T2 | two neutron stars, the boxes of `bns_g2_45km_n96s` with the finest ones merged | **at least 2.6** on four cards (F6's mark) |
| T3 | cosmology, 384³ | at least 3.0 on four cards (a new mark; one box, nothing between levels) |
| T4 | cosmology, 512³, 20 steps on four cards | finite; each card holds at most 2 % more than `roemer check` says |
| T5 | the program's own prediction, from the numbers it measures at the start: B and cosmology | within 15 % on one card (P-a), 25 % on several (the mark P-b has for two computers) |

F6 did not say which resolution. It is fixed here: N = 96, the middle one of the series, whose merged boxes also fit one card. N = 64 and N = 128 are reported beside it, without a mark.
The planner has no prediction for stars (it knows the cost of vacuum); the one below is worked out by hand. The predictions below are made without the
cards, from assumed numbers: they are reported beside the measured times and have no mark.

### Cost of matter, and the planner on this card

| Mark | What | Pass |
|---|---|---|
| F7-b to F7-e | `cost_of_matter`, card 0 (`plan_stars_many_gpus.md`, section 17) | as fixed there; a set that misses one keeps r = 0 |
| P-a, P-c, P-d, P-h, O-d, O-e | `the_planners_marks_on_real_cards`, card 1 (`plan_multi_gpu.md`, 4o) | as fixed there |
| R-e, C-d | the cuts are chosen in 50 ms, on the idle processor | as fixed there |

## Stopping rules

1. **No card can be opened, fewer than four, or one is in use:** the script ends in the first minute and the computer is given back.
2. **The build takes more than 25 minutes:** end.
3. **A value differs in W0 to W8:** nothing is timed any more. All outputs are kept, and at most an hour goes into finding where: the failed test again (does it differ every time?), with every kernel launch waited for
   (`CUDA_LAUNCH_BLOCKING=1`: if it passes then, the order of the cards' streams is wrong, not the arithmetic), and on each pair of cards.
4. **T1 below 1.4 on two cards** (S8b): the parts of a step are timed one by one instead of the remaining layouts.
5. **A step that takes twice its estimate** is stopped; what it has written stays and the next step begins.
6. **A step that no longer fits into the 4 hours** is not begun. The computer has a stop time of its own, 5 hours after its start, set when it is rented.
7. Everything done, or everything left stopped: the computer is given back at once, whatever time is left.
