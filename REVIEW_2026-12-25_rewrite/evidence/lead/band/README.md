# The edge of a refined box, interpolated once per step of its parent (RW-15)

**A trial for a scratch copy. Not approved, not meant to be merged.** The patch changes the vacuum trees on one card; the processor's text stays as it is and serves as the reference.

Today a child's edge (the three outermost layers of points) is filled 8 times per step of its parent: two half steps with four stages each. Every filling interpolates the same two or three states of the parent (before the step, after it, and the
step before) with 64 products each, and only the weights in time differ. In the trial two kernels take the place of `rf_fill_band`:

- `rf_edge` interpolates one state of the parent to the points of the edge. It runs twice per step of the parent; the older state is still there from the step before.
- `rf_edge_combine` forms `w_old * E_old + w_new * E_new`, then adds `w_older * E_older`: the same operations in the same order as before, so the same bits.

`band_once_per_step.patch`: 89 new lines, 7 taken out, the star tests included (`refine.cu`, `refine_tree.rs`, `refine_tree/parts.rs`).

## Results

- `counts.txt` (`count.py`): both ways on one box with the kernels as NVIDIA's compiler makes them: 0 of 1,430,352 values differ; per value and step of the parent 4,072 double-precision instructions become 376, and 1,720 loads become 182.
- `result.txt` (`tests.sh`): the project's own tests of the emulated card, trees that follow, merge and regrid, compared with the processor in every bit.
- For the RTX 4090, from the project's own measurement (`plan_band_kernel.md`, R1 merged: 504 fillings 1,445 ms of a coarse step of 6,419 ms): 126 interpolations of about 0.97 ms and 504 combinations of about 0.15 ms (limited by memory, 112 MB each)
  are about 200 ms, so a coarse step of about 5.2 s, 1.24 times faster. **Calculated, not measured.**

## Memory

The trial keeps three edges per box (84 MB for 97 points a side) beside what is there. They leave two whole states without a reader (161 MB each): the copy after the step, because the interpolation can read the state itself before the children write into it, and the
child's copy of the older state. The second one stands in the checkpoint, so it can go only together with the file format (RW-8).

## What a real change would need besides

- The same for a star's tree (`fluid_tree.rs`), the generalized harmonic tree (`gh.rs`) and the several-card tree, which have fillings of their own.
- The processor: weights once per axis, all fields together, parallel over the edge (the mesh reviewer's prototype, `evidence/mesh/`), then the same once per step of the parent.
- A timing on a real card.
