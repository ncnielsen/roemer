# Less memory on the card for stars, the first two steps (RW-14)

Branch `rebuild/card-memory-0.17`, begun on 28 December 2026 on top of the joined steps of 0.17. Written before any program of this step.
The review of 25 December names six steps that save memory on the card, each useful alone. This plan is for the first two; the other four are not begun.

## 1. How it is today

On one card each box of a star keeps its spacetime as 33 fields per point: the 22 that evolve and behind them the 11 of the stress-energy. The kernels of the spacetime read these 11 where the right-hand side is calculated, and nowhere else;
they are written anew at every point before every stage. But every copy holds them too: the state before and after the step, the parent's earlier state, the rates and both arrays of the Runge–Kutta scheme.
Each box also has work arrays of its own that mean something only during its own step: the rates, and the two Runge–Kutta states of spacetime, fluid, electron fraction and vector potential. Boxes step one after the other.

In a star in blocks on several cards each block holds its spacetime three times, with 33 fields as well.

## 2. What changes

**Step 1, the stress-energy once per card.** The spacetime of a star has 22 fields everywhere. The stress-energy is an array of its own, 11 values per point, one per card, as large as the largest box (for blocks: the largest block). The kernels with the rates get it as an argument of its own.
This holds for a star on one grid, on a tree of boxes with and without RAM expansion, and in blocks on several cards.

**Step 2, one set of work arrays.** One set per card, as large as the largest box needs, lent to a box when its step begins (`Enter`) and given back when it ends (`Leave`). Lending is an exchange of handles on the processor: nothing is copied and nothing allocated during a step.
With RAM expansion the pool does this already and stays as it is.
The leakage's second array of optical depths stays with each box: it changes places with the first after every sweep, so it is not the same array for every box.
Blocks on several cards are not part of step 2: all blocks of a level step together, and the arrays change places with the state after a step, so none of them is free for another block.

The memory formula (`run/residency.rs`), from which `roemer check` tells the need, and that of the blocks follow in the same commits.

## 3. The calculated amounts

$P = n^3$ points and $C = (n-1)^3$ cells of a box, $P_p$ the points of its parent, $N$ the points of the largest box, 8 bytes per number.

| | Falls by, numbers |
|---|---|
| step 1, each box that evolves its spacetime | $11 \cdot (P + 3P + P_p$ if it has a parent $+\,2P$ if it has children$)$, less $11 N$ once |
| step 1, a star on one grid | $44 P - 11 P$ |
| step 1, each block | $33$ times its points, less $11$ times those of the largest block once per card |
| step 2, all boxes together | the sum over the boxes of $S(n) = 66P + 10C$ (with a table $+\,2C$, with a magnetic field $+\,8P$; on a fixed spacetime without $66P$), less $S$ of the largest box once |

For the merger of two stars on a grid of 45 km (`bns_g2_45km_n96s.toml`), without RAM expansion, in GB:

| | start | after the merger |
|---|---|---|
| today | 41.03 | 57.64 |
| after step 1 | 32.31 | 47.03 |
| after step 2 | 24.79 | 38.82 |

(The review's 24.5 GB at the start also counts the windows of two boxes of one level once; that is not part of this step.)

## 4. Criteria, set before the program

| | Criterion |
|---|---|
| M1 | 0 bits differ, in every value that a run keeps or writes, on the emulated card and on both real cards: against the commit before this step, for a star with and without magnetic field, with leakage, with transported neutrinos, on one grid, with RAM expansion, and in blocks on several cards. The golden runs are not recorded anew |
| M2 | The bytes that an emulated card gives out per case fall by exactly the amounts of section 3 |
| M3 | A step takes at most 1/0.98 of the time before, on the RTX 4090 and the RX 9070 XT, in each of the cases star, magnetic field, transported neutrinos and one grid |
| M4 | `roemer check` tells the new need, and the tests compare it with what an emulated card gives out, to the byte as today |
| M5 | RAM expansion gives the same bits as without, stays within its limit, and copies fewer bytes than before |
| M6 | No array is allocated and none copied for the lending during a step: the count of allocations of an emulated card stays the same over a coarse step |
| M7 | The kernels' texts of vacuum, the other kinds of matter, and universes stay as they are |

If M1, M2, M4, M5 or M6 fails, the step is not ready. If M3 fails for step 1 or step 2, that step is not merged before its reason is known.

## 5. What is not begun

What the review's other four steps would bring after these two, by the same formula, comes into the report.
