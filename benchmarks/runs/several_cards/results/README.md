# The first runs on several real cards: results

25 December 2026, version 0.15.0, commit a6137c5b1948. One rented computer: four NVIDIA A100 SXM of 80 GB, each joined to the others by NVLink; two
AMD EPYC 7742 processors. The criteria were fixed in [`../PLAN.md`](../PLAN.md) and [`../../black_holes_0004/PLAN.md`](../../black_holes_0004/PLAN.md) before
any run. [`marks.md`](marks.md) is the output of `judge.py`; [`times.jsonl`](times.jsonl) holds every measured run, [`values.tsv`](values.tsv) every test,
[`status`](status) the course of the day.

## In short

- **The values are the same.** 43 timed runs compared by their digests: none differs, on one, two, three and four cards. All tests that ran to their end passed.
- **Four cards run the large grids nearly four times as fast:** a pair of black holes 3.99 times, one black hole of 109 million points 3.95 times.
- **Neutron stars gain less:** 3.10 times at 96 points, 2.59 times at 64.
- **The predictions are the weak part.** The program's estimates miss their criteria for cosmology, for single boxes, and for memory.

## Seconds per step of the coarsest level

| Grid | 1 card | 2 | 3 | 4 | Four against one |
|---|---|---|---|---|---|
| Pair B, all levels merged (53 million points) | 115.6 | 58.9 | 39.8 | 29.0 | 3.99 |
| Pair B, no level merged (24 million) | 21.9 | 11.0 | – | 6.1 | 3.60 |
| Pair A, all levels merged (7.6 million) | 26.6 | – | – | 7.7 | 3.44 |
| Pair A, no level merged (3.2 million) | 5.5 | – | – | 2.5 | 2.20 |
| One hole, C2 (109 million) | 432.8 | 219.6 | – | 109.6 | 3.95 |
| Two neutron stars, 96 points | 38.9 | 21.4 | 16.5 | 12.6 | 3.10 |
| Two neutron stars, 64 points | 12.8 | 7.4 | – | 4.9 | 2.59 |
| Two neutron stars, 128 points | does not fit | – | – | 28.0 | |
| Cosmology, 384³ | 3.14 | 1.91 | – | 0.95 | 3.30 |
| Cosmology, 512³ | does not fit | – | – | 2.13 | |

One card is the faster of its two ways. That is blocks everywhere but in cosmology.

## Criteria

| | Asked | Found | |
|---|---|---|---|
| W0–W3, W5–W8 | no value differs | none differs | met |
| W4, neutrinos | no value differs on 1, 2, 3, 4 cards | none on 1, 2 and 3; on 4 seven of eight comparisons done, none differs, then the time ran out | not finished on 4 |
| T1 | B: 2.8 times on four, 1.6 on two | 3.99, 1.96 | met |
| T2 | stars: 2.6 on four | 3.10 | met |
| T3 | cosmology: 3.0 on four | 3.30 | met |
| T4 | 512³: at most 2 % more memory than said | 7.2 % more | **missed** |
| T5 | time within 15 % on one card, 25 % on several | black holes within 10 %; cosmology 45 to 49 % too short | **missed** |
| K1 | a run's time from single steps, within 10 % | −5.5 % on one card, −1.1 % on two, **−23.6 % on four** | met, met, **missed** |
| K2, K3 | valid times; equal digests | all 30 valid; C2 equal on 1, 2 and 4 | met |
| F7 | cost of matter | four parts met, neutrinos (M1) not | **missed** in one part |
| P-a | one box within 15 % | 23 % and 30 % too short | **missed** |
| P-h | the cuts chosen are the best | at 193³ quarters by hand are 6 % faster | **missed** |

## What stopped early

- `cosmology 384³` was stopped at twice its estimated time; the runs on one, two and four cards were done, three cards not.
- `cosmology 512³` on two cards was refused. The measuring program still held memory of the run before it. That is a fault of the program, not a limit of the cards.
- `128 points` on one card was refused: 91.2 GB needed.

## To follow up

1. Copies between two cards were measured at 7 to 11 GB/s. The cards are joined by NVLink, which is much faster. Find out which way the copies take.
2. The planner's times on an A100 for single boxes and for cosmology, and its memory for a periodic box.
3. K1 on four cards: which part of a run the single steps leave out there.
4. Neutrinos with a magnetic field on four cards: the one comparison that was cut off.
5. The measuring program must free a run's memory before the next.

## The horizon at 0.0039 M

C2 for 0.5 M on four cards, a search at every coarse step: 261 s in all, of these 219.2 s evolution, 30.2 s fetching the state, 1.1 s for horizon and spin
([`c2_run_4.log`](c2_run_4.log)). Irreducible mass 1.0000000050, at a spacing of 1/256.
