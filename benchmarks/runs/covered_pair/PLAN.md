# Two equal black holes, both horizons at 0.0039 M: how long a step takes

Written on 25 December 2026, before the grid was run on any card. A missed criterion is reported as missed; none is moved.

## The question

`../black_holes_0004` measured pairs whose finest boxes hold only the holes' centres, and a single hole whose finest box holds its horizon. For a pair with **both**
horizons at 1/256 M there is only a calculated time so far. How long does a step take, on four cards and on two?

**Layout D:** two holes of mass M/2; four levels of 161 points per side round both, then per hole 89, 89, 117, 201 and 353 points per side. Nine levels, the coarsest spacing 1 M, the
finest 1/256 M. Each finest box is 1.375 M wide; a hole's horizon has a radius of about 0.25 M in it at t = 0. A coarse step is 0.25 M.

| Phase | Points | Memory on four cards | Calculated: s per coarse step on 4 / 2 cards |
|---|---|---|---|
| 0: all boxes apart | 126.9 million | 22 GB each | 234.6 / 465.8 |
| 1: one level merged | 132.7 million | 23 GB each | 235.5 / 467.6 |
| 2: two levels merged | 138.5 million | 23 GB each | 237.2 / 471.1 |

(Calculated with `decomposition_speed --estimate --machine ../several_cards/a100-assumed.toml`.) The last phase, one box round both holes, has 585 million points and needs more memory than
four such cards have. **It is not measured; its time stays a calculated one and is shown as such.** These are measurements of speed: holes at rest, two steps, no statement about accuracy.

## What is run

1. Phases 0, 1 and 2 on four cards, two coarse steps each, the first not counted; then the state is read, the horizon of one hole found and its spin measured.
2. Phase 0 on two cards, the same.

## Criteria

They are K2 and K3 of `../black_holes_0004/PLAN.md`:

- **A valid time:** nothing else on the cards; the counted step and the first agree within 3 %; every value finite; commit, cards and steps recorded.
- **Equal values:** the state of phase 0 after two steps has the same digest on two and on four cards. If not, no time of this layout is given.
- **The horizon:** found in the finest level, irreducible mass within 1 % of 0.519 M (for these data M/2 · (1 + M/4d), d = 6.49 M).

A time for a whole part of a run is worked out from these steps and said to be.

## The computer, the order, the limit

One computer with four A100 SXM (80 GB), 8.76 dollars an hour, **45 dollars at most in all** (approved by the Author). `run.sh` does everything in order; the cosmology runs of
`verification/cosmology-fine-grid` come after the pair.

| Step | Minutes | Dollars, sum |
|---|---|---|
| look, build | 8 | 1 |
| the pair on four cards | 28 | 5 |
| the pair on two | 18 | 8 |
| cosmology, 512³ | 100 | 23 |
| cosmology, 384³ | 40 | 29 |

Nothing goes on after 4.9 hours (43 dollars). The computer is given back when the last step ends, or at once if its cards cannot be used.
