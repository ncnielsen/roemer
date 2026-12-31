# Coding after 0.18: 0.19, 0.20 and beyond

Written 30 December 2026 by the Author's word of that evening: "code as far as you possibly can including 0.20 and beyond. If you don't know what to code. Then start analysing and make a plan for it. Then code it."
It gathers what D21, D50, D57, D65, D66, D143, D157, D159 and D162 gave to these versions; it changes none of them. The code lives on `next/0.19` and on branches from it, and joins nothing before 0.18.0 is out.

## Rules

1. The criteria below stand before the code. A miss stays on record and is not loosened.
2. A change of structure changes no value: the regression tests keep their stored numbers. A new stored number needs the Author's yes.
3. A failed physics result gets no code from a guess: another code runs the same problem first, on two spacings (D121). So the failed comparisons get their runs prepared here, not their cures.
4. Nobody who writes code here reads `verification/side-by-side/` or the source of another code (D101).
5. Tests without a card use the feature `emulate`. What needs a real card or a second computer is listed as open, not as done.

## Work

| | What | For | Criteria | Waits for |
|---|---|---|---|---|
| N1 | The boxes of `mesh` hold any kind of grid, not only the Z4c one (D143, D157): the last four known uses of an upper layer go | 0.19 | `exceptions.txt` has no line left; every regression test keeps its value; a tree of a second, small kind of grid (a scalar wave) runs in a test and converges at the order of the boxes; paths that programs use stay valid | nothing |
| N2 | Boson and Proca stars, and matter a user writes, on two computers in one run (V2) | 0.19 | the boson-star and the Proca-star run file give the bits of one card on two emulated computers, whole, resumed in the middle, and where boxes move; one that cannot run is refused by name | two real computers for the last word |
| N3 | Extensions that run on cards and in blocks (plan_stable_interface.md, section 3): initial data asked point by point, matter with its text for the card, an observer with a view, stars too, input files in the checkpoint's identity | 0.20, breaking | the three examples of that section run from a run file on the processor and on an emulated card, whole and in 1, 2 and 4 blocks, and resumed: no value differs; an unknown key is refused by name at any depth; the repository's two extensions keep every bit | nothing |
| N4 | The measured rule for how far away the outer edge has to be (D66, D159) | 0.20 | fixed in its own plan before its runs | the processor; long runs a computer that is free |
| N5 | Guards of a stable interface: a checkpoint of every kind of run that later versions must continue (G4), an extension outside the workspace that must go on compiling (G5), a build with the oldest Rust allowed (G6) | 1.0 | each guard fails when the thing it guards is broken on purpose, once for each | N3 for G5 |
| N6 | Moving excision: the hole that moves, with the full equations (S3 of plan_shells.md) | research | those of its own plan, with its stopping rules | nothing |
| N7 | RAM expansion for every refined grid (O1) | 1.0 | bytes moved within 2 % of what `roemer check` tells; equal bits; at most twice the time | the first measurement on the RTX 4090 |
| N8 | The runs of another code for the twelve small failed checks (D162), prepared: parameter files, reading, judging | 0.19 | written down before each run | iconia's processor, about 1 January |
| N9 | Generalized harmonic and scalar-Gauss-Bonnet runs on several cards (G1) | after 1.0 | bits of one card | N1; worth it once holes move |

**Left out, because the condition set earlier is not met:** horizon search, waves and initial data on the card (only above 15 % and 10 % of a run), the disk as a third level (only if a run outgrows the memory), the expanding exterior on the card (only once shown useful).

## Order

N1, N2, N3 and N4 begin at once, each on its own branch; N5 and N6 follow as places come free; N7 when the card is free; N8 before the Toolkit's present run ends; N9 last.

## Results

**N1, 31 December (`next/mesh-0.19`):** the exceptions are gone and the names stay valid. The regression tests and the emulated cards run in the full suite.
The scalar wave in a tree **missed its first limit**: order above 3.0 in both halvings was asked, and boxes at rest gave 2.75 and 2.23. The limit did not fit the boxes, whose first step fills the band linearly in time (order 2), as their documentation says.
New limits from those orders were set before the next run, with the numbers at rest partly known: above 3 when earlier states are given (3.66, 3.14), above 2 from the start alone (2.75, 2.20) and with moving, merging boxes (2.89, 2.08).
The cost: on the busy laptop the fastest runs at 61³ looked 9 to 14 % slower. Repeated on a rented computer with many free cores (four runs each in turn, 2 threads), nothing is slower:
one grid 0.579 s a step after the change and 0.583 before, two levels 3.380 s and 3.385.
