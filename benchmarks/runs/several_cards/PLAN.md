# Several real cards in one computer: the first rental (D87)

Written on 24 December 2026, before the code of the runs and before any run. A missed mark is reported as missed and stays here; none is moved.

## The question

Blocks on several cards of one computer have only run in emulation so far. **Do they give the same values on real cards, to the last bit, and how much
quicker are they?** The rest follows from the answer: without equal values no time is worth anything.

**The computer:** RunPod community, 4 × A100 SXM 80 GB, 128 processor threads, about 1 TB of memory, 5.56 dollars an hour on 24 December (read again before the start).
**The limit:** 30 dollars = 5.4 hours. Planned: 4 hours for the script, 1 hour in reserve (27.80 dollars in all).
**The code:** `integration/0.15-b` at a94cb007; this branch adds tests and measuring programs only, no change to a kernel or to how a run is planned.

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

A test that is skipped (too few cards) counts as not run, never as passed. One that fails for another reason than a value that differs is run once more by
itself, since sixteen run at a time; if it fails again, rule 3 holds.

### Times

The speed-up is that of the counted steps (the first is not counted), against the **faster** of the two ways to run on one card (the ordinary one, and blocks).

| Mark | Layout | Pass |
|---|---|---|
| T1 | the binary B of `plan_multi_gpu.md` (finest spacing 0.0039 M), all levels merged | **at least 2.8** on four cards (S9's mark), at least 1.6 on two (S8b's) |
| T2 | two neutron stars, the boxes of `bns_g2_45km_n96s` with the finest ones merged (193 points per side, as in that run) | **at least 2.6** on four cards (F6's mark) |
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
| R-e, C-g | the cuts are chosen in 50 ms, on the idle processor | as fixed there |

### Black holes at 0.0039 M

Added on 25 December, before any run on a card: a single hole whose whole horizon lies in the finest box, the missing phases of B on one and two cards, and what the horizon finder and
the spin cost. Criteria K1 to K3, with the layouts and the times calculated beforehand, are in `../black_holes_0004/PLAN.md`. The marks above are as they were. T1 and T5 look at B and cosmology
only; W8 and rule 3 hold for the new layouts too.

## Stopping rules

1. **No card can be opened, fewer than four, or one is in use:** the script ends in the first minute and the computer is given back.
2. **The build takes more than 25 minutes:** end.
3. **A value differs in W0 to W8:** nothing is timed any more. All outputs are kept, and at most an hour goes into finding where: the failed test again (does it differ every time?), with every kernel launch waited for
   (`CUDA_LAUNCH_BLOCKING=1`: if it passes then, the order of the cards' streams is wrong, not the arithmetic), and on each pair of cards.
4. **T1 below 1.4 on two cards** (S8b): the parts of a step are timed one by one instead of the remaining layouts.
5. **A step that takes twice its estimate** is stopped; what it has written stays and the next step begins.
6. **A step that no longer fits into the 4 hours** is not begun. The computer has a stop time of its own, 5 hours after its start, set when it is rented.
7. Everything done, or everything left stopped: the computer is given back at once, whatever time is left.

## Predictions, made on 24 December before any run

From `a100-assumed.toml` (an RTX 4090's saved numbers, scaled by the two cards' measured times per point; the links assumed), with
`--estimate`. Links five times slower (`a100-assumed-slow-links.toml`) change none of these times by more than 1.4 %, by the model: the copies run while the
inner points are worked on. If the measured gain falls short, the links are therefore not what to look at first.

| Layout | 1 card | 2 | 3 | 4 cards | Gain on 4 |
|---|---|---|---|---|---|
| B, all 5 levels merged (T1), s per coarse step | 138.2 | 70.0 | 47.7 | 35.7 | 3.87 |
| B, 4 merged | 82.7 | 41.8 | 28.8 | 21.5 | 3.85 |
| B, 3 merged | 54.9 | 27.7 | 19.4 | 14.3 | 3.84 |
| B, 2 merged | 41.1 | 20.6 | 14.7 | 10.8 | 3.82 |
| B, 1 merged | 34.1 | 17.1 | 12.3 | 9.0 | 3.80 |
| B, none merged | 30.7 | 15.4 | 11.1 | 8.1 | 3.79 |
| Cosmology 384³ (T3), s per step | 2.35 | 1.18 | 0.79 | 0.59 | 3.97 |
| Cosmology 512³ (T4), s per step | does not fit (112.7 GB) | 2.81 | 1.89 | 1.41 | |

Memory on each of four cards: B with all levels merged at most 6.7 GB (one card's tree 64.0), 384³ 12.4 GB, 512³ 29.0 GB.

The stars by hand: 73 ns per point and step were measured on an H100 (`plan_series.md`); times 8.8 / 4.6, the two cards' measured times of the vacuum
right-hand side, gives 140 ns. For the merged boxes that is 28 s per coarse step on one card at N = 64 (203 million points times steps), 83 s at N = 96 (590 million), 195 s
at N = 128 (1392 million). For four cards there is no prediction, only the mark.

## Order, time and cost

At 5.56 dollars an hour (0.093 a minute). The times follow from the predictions above, the tests' from their size; both are estimates.

| Step | What | Minutes | Dollars | Ends after | Sum |
|---|---|---|---|---|---|
| look | four idle cards, their links, memory, disk | 1 | 0.09 | 1 | 0.09 |
| build | the compiler, NVIDIA's run-time compiler 12.4, one build of everything | 12 | 1.11 | 13 | 1.20 |
| idle | R-e, C-g on the idle processor | 1 | 0.09 | 14 | 1.30 |
| alone | W0 | 4 | 0.37 | 18 | 1.67 |
| values | W1 to W7, sixteen processes at a time | 25 | 2.32 | 43 | 3.98 |
| numbers | the cards' own numbers, `check` of 512³ | 1 | 0.09 | 44 | 4.08 |
| universe | T3, on 4, 1, 2, 1 (ordinary) and 3 cards | 5 | 0.46 | 49 | 4.54 |
| large | T4, on 4 and on 2 cards | 8 | 0.74 | 57 | 5.28 |
| stars | T2, on 4, 1, 2, 1 (ordinary) and 3 cards | 21 | 1.95 | 78 | 7.23 |
| merged | T1, likewise | 22 | 2.04 | 100 | 9.27 |
| covered | **new:** the single hole C2 on 4 and on 2 cards, with the cost of its horizon and spin | 16 | 1.48 | 116 | 10.75 |
| known | **new:** K1, a run of known time and its single steps, on 1, 2 and 4 cards | 11 | 1.02 | 127 | 11.77 |
| matter | F7 on card 0, the planner's marks on card 1 | 15 | 1.39 | 142 | 13.16 |
| apart | B with one level merged, on 4, 1 and 2 cards, with the parts of a step | 8 | 0.74 | 150 | 13.90 |
| covered1 | **new:** C2 on one card (K3); only if everything below it but `more` still fits, otherwise after `stars128` | 19 | 1.76 | 169 | 15.66 |
| stars64 | N = 64 | 8 | 0.74 | 177 | 16.40 |
| phases | B with 0, 2, 3 and 4 levels merged on four cards: with this a whole run can be worked out (`decomposition_time.py`) | 10 | 0.93 | 187 | 17.33 |
| pairs | **new:** B with 0, 2 and 3 levels merged on two cards and on one: the same for them | 12 | 1.11 | 199 | 18.44 |
| horizons | **new:** the horizon and its spin beside a step of A (none and all levels merged, on 4 cards and on 1), and in a run of C2 on 4 cards | 11 | 1.02 | 210 | 19.46 |
| stars128 | N = 128, on 4 cards and on 1 | 17 | 1.58 | 227 | 21.04 |
| more | the long comparisons, for what the marks do not need: dropped first | 25 | 2.32 | 252 | 23.35 |

Without `more` 227 minutes, 21.04 dollars. `more` does not fit any longer unless the others are at least 12 minutes quicker than estimated; at most 4 hours (22.24 dollars) by the script, and 5 hours (27.80 dollars) by the computer's own stop time. The marks W, T, F, P and K1
are done after 142 minutes (13.16 dollars), K3 on one card after 169. The storage of the computer and what it costs to start are not in this.

The least certain estimate is `values`: every process compiles its kernels anew for each card and case, which was never timed by itself (the whole set-up of a
binary on one RTX 4090, compiling included, took 11 to 17 s in `results_night1`). So the
work is spread over sixteen processes, and the step may take up to 50 minutes. If it is stopped there, what passed counts and the times are measured all the same.

## How to run it

`run.sh` says how the code gets there and what it writes; `fetch.sh` fetches the small results every five minutes. No table of an equation of state and no initial data are
taken along: the tests make their own table (a formula, `eos::tests`), and the stars and the universe are worked out on the computer.

**What the computer needs:** four idle NVIDIA cards of 80 GB in one computer, a driver for CUDA 12.4 or newer, Linux x86-64 with `apt` and root (or a compiler, `curl`, `python3` and
Rust already there), at least 200 GB of free memory, 40 GB of disk, SSH, and the network for the build (crates, PyPI, rustup). Set `COPY_TO` to a folder on storage that outlives a stop.

**What stops it at 30 dollars,** the innermost first: no step begins that would end after 4 hours (22.24 dollars), and one that takes twice its estimate is stopped; the
rental's own stop time (`stopAt` when it is ordered), 5 hours after the start (27.80 dollars), which holds even if the script or the connection hangs. The script does not give the
computer back: whoever rented it does that when `fetch.sh` says it has ended, and also after a stop, since storage still costs. At another price: `stopAt` = 28 dollars / price.

## Tried, and not tried

In emulation on a laptop, 24 December: W1 to W4 and W6 on one to four cards (0 values differ; 65 minutes); the script from the start to the end with small cases (`TRIAL=1`), stopped from
outside and started again, and rule 3 with a difference put in by hand. The first trials found four faults of the package, now mended: a stop left a test running; the diagnosis of rule 3 did
nothing; the cosmological steps in blocks were timed before the cards had finished; and the comparison of stars counted the ghost cells that fell back in the prolongation, which several cards do not count by design.

On 25 December the same with the steps for black holes at 0.0039 M (31 minutes, small boxes on one to four emulated cards): 25 runs compared, 0 values differ. The times of a trial mean nothing: the
laptop had other work, and most of them were rightly found not valid (K2).

Not tried: anything on a real card, so also the steps that a trial leaves out (`numbers`, `matter`, `large`, C2 itself, K1 with R1, `stars64`, `phases`, `more`, `stars128`), most of W7, the installing on a bare computer, NVIDIA's
compiler with this driver, `fetch.sh` over SSH (it was tried on one computer), and copies between cards over NVLink.

The first rented computer, 25 December 08:51 to 08:59: its four cards were listed, but no program could use them (the driver answered 802, "system not yet initialized", to this
code and to another library alike; the direct links between the cards were switched off too). Nothing was computed there, so nothing was learned about the code; the computer was given back after
about 0.8 dollars. `run.sh` now asks the driver before it builds anything.
