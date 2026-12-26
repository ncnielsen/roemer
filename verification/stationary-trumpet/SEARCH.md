# Where does the slow error come from? Three short runs

Written after the verdict of `PLAN.md` (order 1.2 instead of 3) and before these runs. A search for the cause: nothing here is judged as a check, and the verdict stays.

**Suspect:** the joins between boxes, which are second order in time, or what they send back into a box.

| run (`search/`) | difference from `runs/low.toml` | if the joins in time are the cause | if the places of the joins matter |
|---|---|---|---|
| repeat | none, another make of card | the same numbers as before | |
| half-step | half the time step | the error at 51M from 2M to 24M falls to about a quarter | |
| larger-boxes | boxes end at 2.25M, 4.5M, 9M, 18M, ... instead of 1.5M, 3M, 6M, 12M, ...; same spacings | | the places of the largest error move outwards with them |

Read as before: γ̃_xx against the exact slice on the axis, box by box, at 10.5M and at 51M; the smooth part and the short waves apart.
If half the step leaves the error as it is, the joins in time are ruled out, and what is left is the interpolation in space at the joins or the inside of the hole.
