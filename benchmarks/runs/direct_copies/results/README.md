# Direct copies between two cards: results

26 December 2026, two A100 SXM cards of 80 GB with NVLink (12 links), driver 595.112.13. The criteria are those of [`../PLAN.md`](../PLAN.md).

**Direct copies work: 261 to 267 GB/s each way instead of 9 to 14, with the same values to the last bit.** The copies of a step take 5 to 26 times less time. A step of two neutron stars is 5.4 % shorter; the steps of the other three grids stay the same within 1 %.
All criteria are met but two, D1 and D2: for the universe the planner says 49 % too short a time and up to 3.7 GB too little memory, as the plan expected.

## How the runs were made

- **First run, commit 5e97339c: failed.** The program said that the cards copied directly, but at 13 GB/s and with nothing counted on the links. The driver's permission does not cover memory from its own pool, which the program uses; the pool has to be opened to the other card by itself. With that the speed was 263 GB/s in a trial of a few lines.
- **Second run, commit 7f009306, repaired:** everything but the universe with direct copies and the stars. Preparing the universe's grid took longer than the 10 minutes allowed for the step, as in the first run.
- **Third run, same commit and computer:** those that were missing, once each: stars direct and host, universe direct.
- The rows on one card are from the first run; the repair does not touch them.

**Departures from the plan:** the stars' gain rests on one run each way, not on several. The plan says for A1 that the program's own words count; the first run showed that they can be wrong, so A2, the measured speed, is the one to trust.

## Judged by `judge.py`

| Criterion | Found | |
|---|---|---|
| A1 | 6 of 6 runs say that the cards copy directly; roemer: cards 0 and 1 copy directly to each other | met |
| A2 | direct: 261.0 to 267.0 GB/s each way | met |
| B1 | small pair: 7 runs, the same; large pair: 5 runs, the same; universe 384: 3 runs, the same; stars 64: 3 runs, the same | met |
| B2 | copies: passed, moving_boxes: passed, boson_star: passed | met |
| C1 | copies shorter by a factor of: small pair 8.5 (at least 2), large pair 11.3 (at least 4), universe 384 25.8 (at least 4), stars 64 5.2 (no criterion) | met |
| C2 | time saved per step: small pair +0.70 %, large pair -0.00 %, universe 384 +0.20 %, stars 64 +5.39 %; an improvement for: stars 64 | met |
| C3 | slower by more than 1 %, or missing: none | met |
| D1 | time said against measured: small pair, 1 card: -3 %; small pair, 2 cards, host: -3 %; small pair, 2 cards, direct: -3 %; large pair, 1 card: -3 %; large pair, 2 cards, host: -3 %; large pair, 2 cards, direct: -3 %; universe 384, 1 card: -49 %; universe 384, 2 cards, host: -49 %; universe 384, 2 cards, direct: -49 % | **missed** |
| D2 | memory beyond what was said, the fullest card: small pair, 1 card: missing GB; small pair, 2 cards, host: +0.60 GB; small pair, 2 cards, direct: +0.60 GB; large pair, 1 card: +0.60 GB; large pair, 2 cards, host: +0.59 GB; large pair, 2 cards, direct: +0.59 GB; universe 384, 1 card: +3.74 GB; universe 384, 2 cards, host: +1.96 GB; universe 384, 2 cards, direct: +1.96 GB | **missed** |
| D3 | time saved by direct copies: small pair: +0.41 % said, +0.70 % measured; large pair: -0.01 % said, -0.00 % measured; universe 384: +0.01 % said, +0.20 % measured | met |
| E1 | 1 run(s) after a refusal; roemer: copies between cards 0 and 1 go through the processor's memory: the driver refused direct copies (DriverError(CUDA_ERROR_PEER_ACCESS_UNSUPPORTED, peer access is not supported between these two devices)); 13.0 GB/s | met |

| Grid | Copies | Runs | Seconds per step | Copies, each waited for | Share of a step | GB copied per step | Messages | GB/s said |
|---|---|---|---|---|---|---|---|---|
| small pair | one card, its own way | 1 | 0.8232 |  |  |  |  |  |
| small pair | one card, blocks | 1 | 0.8284 |  |  |  |  |  |
| small pair | host | 2 | 0.4281 (0.4264 to 0.4299) | 0.0386 | 9.0 % | 0.420 | 142 | 9.1 |
| small pair | direct | 2 | 0.4251 (0.4244 to 0.4258) | 0.0045 | 1.1 % | 0.420 | 142 | 267.0 |
| small pair | refused | 1 | 0.4333 | 0.0283 | 6.5 % | 0.420 | 142 | 13.0 |
| large pair | one card, blocks | 1 | 21.8152 |  |  |  |  |  |
| large pair | host | 2 | 10.9453 (10.9439 to 10.9467) | 0.0982 | 0.9 % | 1.648 | 134 | 13.5 |
| large pair | direct | 2 | 10.9454 (10.9434 to 10.9474) | 0.0087 | 0.1 % | 1.648 | 134 | 261.0 |
| universe 384 | one card, blocks | 1 | 3.8209 |  |  |  |  |  |
| universe 384 | host | 1 | 1.9021 | 0.0876 | 4.6 % | 1.519 | 8 | 9.9 |
| universe 384 | direct | 1 | 1.8982 | 0.0034 | 0.2 % | 1.519 | 8 | 265.0 |
| stars 64 | one card, blocks | 1 | 12.7865 |  |  |  |  |  |
| stars 64 | host | 1 | 7.3195 | 0.5041 | 6.9 % | 7.826 | 3420 | 13.8 |
| stars 64 | direct | 1 | 6.9252 | 0.0970 | 1.4 % | 7.826 | 3420 | 263.0 |

The links between the cards counted 0.00 GB, both ways and all links, in a run of the large pair with copies: host.

The links between the cards counted 16.72 GB, both ways and all links, in a run of the large pair with copies: direct.

The links between the cards counted 16.72 GB, both ways and all links, in a run of the large pair with copies: direct.

The links between the cards counted 0.00 GB, both ways and all links, in a run of the large pair with copies: host.

The second run ended at the universe step, which took more than 600 s; the third run made the rest.
