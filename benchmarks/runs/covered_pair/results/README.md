# Two equal black holes, both horizons at 0.0039 M: the measured times

25 December 2026, on a rented computer with four A100 SXM (80 GB), 15:14 to 16:00. Version 0.15.0, commit d5c39714a768. Plan and criteria: [`../PLAN.md`](../PLAN.md), committed before.
All numbers: [`times.jsonl`](times.jsonl); the computer: [`computer.txt`](computer.txt).

| Phase | Points | Cards | First step | Counted step | Per M | Calculated before |
|---|---|---|---|---|---|---|
| 0: all boxes apart | 126.9 million | 4 | 205.4 s | **206.3 s** | 825 s | 234.6 s |
| 1: one level merged | 132.7 million | 4 | 205.4 s | **205.4 s** | 822 s | 235.5 s |
| 2: two levels merged | 138.5 million | 4 | 207.6 s | **208.0 s** | 832 s | 237.2 s |
| 0: all boxes apart | 126.9 million | 2 | 404.0 s | **405.1 s** | 1620 s | 465.8 s |

A coarse step is 0.25 M. Each counted time is that of a single step.

**All criteria are met.** The counted step and the first agree within 0.5 % (3 % allowed). Every value is finite. The state of phase 0 after two steps is the same in every bit on two and on four
cards (digest b88273402bc70171). The horizon of one hole was found in the finest level, irreducible mass 0.5193 M (0.519 expected, 1 % allowed).

- Four cards are 1.96 times as fast as two.
- The calculation was 13 to 15 % too long, as for the single hole (127 s calculated, 110 s measured).
- Memory in phase 0: 43.6 GB on each of two cards, 22.5 to 22.6 GB on each of four. (For phases 1 and 2 the driver's count is of no use: the program kept the memory of the phase before.)
- An output with the horizon: 19 to 20 s to read the whole state from the cards, 0.2 s to find one horizon, 0.03 s for its spin both ways.

**What this is not:** a run. The holes are at rest, two steps were taken, and nothing is said of accuracy. The last phase (one box round both, 585 million points) was not measured: four such cards do not hold it.
