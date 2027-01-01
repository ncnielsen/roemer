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

## What has run on several cards and on two computers

No value differs from one card's in any of these runs.

- **In one computer, version 0.15.0:** up to four NVIDIA A100 cards, with black holes, stars of fluid, boson stars, Proca stars (two cards) and cosmological runs.
- **In one computer, a development version of 0.17:** a binary's boxes, one large grid and a universe with radiation, four steps each on two and on four RTX 4090 cards.
- **In two computers:** an RTX 4090 in one and an RX 9070 XT in the other, with black holes, also where boxes moved and merged, with versions up to 0.17.0. When the cable was pulled out by hand, both ended after 10 seconds, and the run
  went on from its checkpoint on the RTX 4090 alone, to the same values as without the interruption.
- **In two computers, version 0.18.0:** five short runs on the same two cards: a universe with 192³ points, two neutron stars with the metric to fourth order in their cells, a spinning hole with CCZ4 and `kappa3 = 0.5`, and a magnetised star with a table and
  each of the two neutrino schemes. Every field was the RTX 4090's to the last bit.
- **In emulation only:** light on several cards or two computers, and boxes of stars that move and merge on two computers. That `roemer assist --again` listens again after the cable was out is tested with a stand-in for the cable.

## The predicted time against the measured one

Without matter, December 2026. "Longer" means that the step took longer than predicted.

| Version | Cards | Run | Difference |
|---|---|---|---|
| 0.17 | one RTX 4090 | boxes of a black-hole binary, apart and merged; single boxes with 97 and 193 points per side | within 2 % in all four cases, with the numbers timed at the start and with the saved ones |
| 0.17 | one RX 9070 XT | the same | within 5 % |
| 0.15 or 0.16 | both together, in two computers | a binary's boxes with 62 million points | 4 % longer |
| 0.15 or 0.16 | the same | single boxes with 193 and 289 points per side | 4 % and 3 % longer |
| 0.15 or 0.16 | the same | a single box with 97 points per side | 35 % longer (0.088 s a step instead of 0.065) |
| 0.15 or 0.16 | up to four A100 | boxes of black holes | within 10 % |
| 0.15 or 0.16 | up to four A100 | a single large box | predicted 23 and 30 % too short |
| 0.15 or 0.16 | one RTX 4090 | a universe of 192³ and of 256³ points | predicted 5 % too long |

The times on two computers are rough: the first computer's processor was busy with other work. The kernels of 0.15 and 0.16 took longer than those of 0.17.

**What the second card brought** (23 and 24 December 2026, before version 0.16; each card computes faster now and the cable does not, so expect less): with the RX 9070 XT beside it, the RTX 4090 was about 1.5 times as fast as alone for a box with 193 points per side (0.38 s a step instead of 0.56), and about 1.6 times for one with 289 points and
for the boxes of a small binary. The two together also ran the 62 million points, which neither card holds alone. A box with 97 points was slower on both than on one.

**The edges of refined boxes** (version 0.14): for a binary black hole on seven boxes, four of 81³ and three of 97³ points, an RTX 4090 needed 6.4 s for a coarse step, 1.4 s of it for the points near the boxes' faces.
