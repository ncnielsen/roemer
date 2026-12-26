# Direct copies between two cards: plan

Written on 26 December 2026, before any run. A missed criterion is reported as missed and stays here; none is moved. The results: [`results/README.md`](results/README.md).

## The question

On 25 December the copies between A100 cards joined by NVLink ran at 5 to 14 GB/s ([results](../several_cards/results/README.md)): the program never asked the driver for direct copies, so they
went through the processor's memory. Now it asks. **Are the copies direct, are the values the same, and is a run any faster?**

**What to expect.** The planner, given the cards' measured numbers and 200 instead of 14.5 GB/s, calculates at most 0.3 % less time per step on two cards, for small and large black-hole grids alike,
and none for cosmology: a card computes its inner points while the borders travel. On four cards it calculates 7 to 8 % for small grids, 0.2 to 0.6 % for large ones. It knows no time for stars, which
lost 14 % on two cards for reasons not yet separated. So the likely result is: much faster copies, hardly faster runs.

**The computer:** two A100 SXM cards of 80 GB joined by NVLink, Ubuntu 24.04, 64 GB of memory for the programs. **The limit:** 40 minutes; planned: 33.

## Runs

`run.sh`, from the tar file of `pack.sh`. Copies are made in three ways, chosen by `ROEMER_CARD_COPIES`: `direct`; `host`, through the processor's memory; `refused`, where the driver is asked for something it must
refuse, so that the program falls back. Every run is a program of its own, since cards that once copied directly go on doing so until the program ends.

| Step | What | About |
|---|---|---|
| look, program | the computer; what `roemer run` and `roemer check` say of the cards, for each way | 3 min |
| tests | three tests of the library on two cards with direct copies: one counts the copies; boxes that move and merge; a boson star | 4 min |
| small1, small2 | pair R1 (1.5 million points), 20 steps counted: one card in both its ways; two cards: host, direct, refused, direct, host | 5 min |
| large | pair B (24 million points), 3 steps counted: host, direct, direct, host | 6 min |
| alone | the large pair on one card; on the other, at the same time, the universe and the stars | 6 min |
| universe | 384³ points, 5 steps counted: host, direct | 4 min |
| stars | two neutron stars, 64 points, 2 steps counted: host, direct | 6 min |

After its steps every run on two cards makes one more in which each copy is waited for by itself: that is the time of the copies. In an ordinary step they run beside the computing, so their share is the most they can cost.

## Criteria

`judge.py` applies them. What is missing counts as missed.

| | Asked | Why this number |
|---|---|---|
| A1 | every direct run, and `roemer`, say "cards 0 and 1 copy directly to each other" | the program must say what it does |
| A2 | at least 50 GB/s each way in every direct run | more than PCIe 4.0 can do (32), so it can only be NVLink, which has 300 |
| B1 | one digest per grid over one card, host, direct (and refused for the small pair); all finite | a run's values must not depend on the cards |
| B2 | the three tests pass | boxes that move use other copies than a step |
| C1 | the copies of a step take at most ¼ of the time for the large pair and the universe, ½ for the small pair | calculated: 1/8 and 1/4; small messages are ruled by the delay of 40 µs, which direct copies may not shorten |
| C2 | **an improvement:** at least 2 % less time per step for at least one grid, every direct run faster than every host run | steps repeat within 0.1 to 0.5 %; less than 2 % nobody notices |
| C3 | no grid more than 1 % slower | |
| D1 | time per step said within 15 % on one card, 25 % on two, for both ways (no stars) | as criterion T5 of 25 December |
| D2 | memory on each card at most 2 % + 0.7 GB more than said (no stars) | 2 % as T4; the driver's own 0.6 GB per card was seen on 25 December |
| D3 | the time saved by direct copies said within 2 % of a step (no stars) | the planner chooses the cuts by it |
| E1 | after a refusal: the program says so and why, copies at no more than 32 GB/s, same digest | the way out must work without anybody noticing a fault |

**D1 and D2 will probably be missed for the universe:** on 25 December its time was said 49 % too short and its memory 8 % too low, and the planner has not been changed since. They are asked again to see whether direct copies change it.

## What a result means

- **A1 or A2 missed:** the fix does not work on this computer. `logs/computer.txt` says what the driver knows of the links. If host copies are as fast as direct ones, the driver found the direct way by itself and the fix is not needed.
- **B1 or B2 missed:** a fault. Direct copies are switched off by default until it is found; no time counts.
- **C1 met, C2 missed (expected):** direct copies stay, as they cost nothing. The changelog says that copies are faster and that steps on two cards are not. Whether four cards gain is a question of its own, for small grids and stars.
- **C2 met:** the grid and its gain are published, for two cards only.
- **C3 missed:** find out why before the release; until then direct copies are off for that kind of run.
- **D1, D2, D3 missed:** the planner needs new numbers; no result of a run is affected.
- **E1 missed:** the fall-back is repaired before the release.
