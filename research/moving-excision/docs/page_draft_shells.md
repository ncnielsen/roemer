# Draft for the website's page "Cutting moving black holes out of the grid" (not published; for the Author)

**To replace in the introduction:** "By the rule fixed beforehand, the project now turns to spherical shells that move with each hole."
→ "The project now tests spherical shells that move with each hole. On a model problem they are stable and accurate while the hole moves, with one pass mark missed at rest."

**New section, after "What was tried":**

## Spherical shells that move with the hole

Each hole gets its own spherical grid, a shell from inside the horizon to a little outside it, that moves with the hole. Its inner edge is a smooth
sphere on which every signal runs inwards. The shell overlaps the Cartesian grid, and the two pass values to each other. A point the hole uncovers already has a value from the shell.

**Animation here** (`tools/render_shell_drawing.py`; moving_shell.mp4, .webm, _poster.webp). Caption: **Why a shell that moves along** (a drawing of the principle, not a simulation). *Top:* a hole moves across a fixed grid. Behind it, points come free that have no values yet (red). *Bottom:* the hole carries its own round grid (blue). The points of the fixed grid near the hole get their values from it (orange), so a point that comes free is never empty.

We tested this on the same model problem: a wave field around a hole with spin 0.7, on four grids, with the marks fixed before the code.

- **As first planned it failed.** The error grew slowly, even with the hole at rest. The shell alone looked steady to 200 M, and failed only
  in a longer run, near 460 M.
- **With three times the numerical damping it is stable**, a variant named beforehand. With the hole moving at up to 0.3 of the speed of light, the error falls at order 3.5 on the three finest grids,
  and on the coarsest it stays level to 1000 M.
- **One mark was missed.** For the shell alone, at rest, one of the pairs of grids gave order 2.6 where 3 was asked. A further run shows that one grid, the third coarsest, is out of line. We do not know why.
- **The controls failed, as they should.** With the inner edge where signals can enter the grid, the error grew, blew up, or hardly fell.

- **With Einstein's equations, one hole at rest, the shell alone:** stable on four grids for 100 M. Without spin the error falls at order 4.6. With spin 0.7 it falls unevenly, at order 2.7 from the coarsest to the finest grid where 3 was asked: a miss. On two finer grids, added afterwards, it goes on falling, and over all six grids the order is 3.3. The unevenness is still unexplained.

**To add to "What this does not show":** With Einstein's equations the shells have been tested only alone and at rest: not together with the Cartesian grid, nor moving. Not tested at all: a hole contracted by its speed, other spins, higher speeds, waves far
away, two holes, or on a graphics card.

**To replace in "What comes next" (if the Author agrees):** The next test is the shell together with the Cartesian grid, for one hole at rest with the full equations. No release has excision for moving holes yet.
