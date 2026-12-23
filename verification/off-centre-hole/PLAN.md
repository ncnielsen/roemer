# Plan: why does a hole off the grid's centre move towards it?

Written 23 December 2026, before the run it judges. Program: release/0.14 at 882b7e78, processor.

**Seen** (so not predicted). A hole at rest at (1/16, 1/16, 1) on three nested levels with the outer boundary at 12 (the example of the guide's run-file chapter, with a longer run) stays within 10⁻⁵ to t = 10 and then moves towards the
grid's centre: along z by −0.003 at t = 20 and −0.016 to −0.021 at t = 30, alike for mass 0.5, 1.0 and 1.25 (4, 8, 10 cells of the finest spacing per mass), with and without spin; mass 1.0 with spin: 0.065 at 40, 0.135 at 48.

**Hypothesis.** The outer boundary. The hole is 1 unit nearer to one face than to the other, so what the radiative condition sends back does not cancel. It cannot reach the hole before t of about 11 to 12.

**Run.** `runs/box24.toml`: `box12.toml` (mass 1.25, no spin) with one coarser level outside and nothing else changed: boundary at 24. To t = 60 at least.

**Prediction and rule.** Distance from the start:
- at t = 20: below 0.0005 (box 12: 0.0028), because light needs until about 23;
- at t = 30: below 0.004 (box 12: 0.0187).
Both met: the boundary is the cause. Distance at t = 30 above 0.014: it is not. Between: not decided.
Whether the motion is real (momentum at large radius) or of the coordinates is another question, not answered by this run.

**Stopping rule.** One run; no mark is moved.
