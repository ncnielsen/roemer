# What the software provides for this study

The items of the plan's section 4 as they are done. Each names the library pieces and the test that accepts it.

## S1. Light on the refinement tree (17 Dec 2026)

The boxes of `RefinedTree` now carry electromagnetic fields (the built-in `Maxwell` matter) through everything a run
does to them, on the processor and on the GPU:

- **Layouts with light.** `RefinedTree::puncture_layout_with(.., Some(Arc::new(Maxwell)))` and
  `RefinedTree::layout_with_matter(layout, Arc::new(Maxwell))` (for example on `refinement::nested_cubes`) make
  boxes with E and B; `RefinedTree::fill_em` sets the field in every box in global coordinates.
- **Boxes created during a run keep it.** Moved boxes keep their own grids; merged boxes, boxes made by a regrid
  and boxes restored from a checkpoint's layout are made with the run's matter (`Z4cGrid::empty_box`). The six
  field components are prolonged into the boundary bands and new layers and restricted into the parents exactly
  as the metric fields are: a tree with one box per level steps to the same bits as the `Refined` chain.
- **GPU.** `GpuZ4c::for_grid` builds each box with its grid's matter; `GpuRefinedTree` follows on the device,
  merges and regrids through the processor, and equals the processor tree bit for bit (test GR11, emulated:
  10 follows on the device, 2 merges, 7 regrids, 0 values differ over 60 steps). The same holds for `MaxwellCleaning` (S4, eight
  fields): the field count is taken from the matter, never assumed.
- **Not yet:** run files (S2, after the extension registry of 0.10), observers of the light's energy and angular
  momentum (S3). (Divergence cleaning, S4, is a separate item.)

**V2** (`solver/tests/tree_light.rs`): the weak pulse (A = 10⁻³, σ = 2, r0 = 8, κ = 1) through three nested boxes
(half-widths 16, 8, 4), flat space, against the exact solution. U and J_z are measured on the coarsest box, which
holds the finer boxes' values by restriction.

Coarse grid (65 points, spacing 0.5 → 0.125), relative field error per box and U, J_z over their exact values:

| t | box 0 | box 1 | box 2 | U | J_z |
|---|---|---|---|---|---|
| 2 | 1.3 % | 0.44 % | 0.07 % | 1.0081 | 1.0079 |
| 4 | 1.9 % | 1.5 % | 0.19 % | 1.0120 | 1.0115 |
| 8 | 2.1 % | 2.1 % | 1.7 % | 1.0129 | 1.0122 |
| 14 | 2.4 % | 2.3 % | 4.7 % | 1.0090 | 1.0091 |

U and J are kept to 1.3 % throughout (the plan asks 2 %; the 1.2 % at t = 4 is the plan's checked value for the
chain of boxes, reproduced). At t = 14 the pulse has left the innermost box, whose remaining field is small, hence
its larger relative error.

Convergence (`light_on_the_tree_converges`): the narrower pulse of the quick test (σ = 1.5, r0 = 6) to t = 4, when
it lies across all three boxes (half-widths 12, 6, 3), on spacings 0.5 and 0.4; fourth order predicts a factor
(5/4)⁴ = 2.44:

| t | U − 1 | J − 1 | field error ratio, boxes 0, 1, 2 |
|---|---|---|---|
| 2 | 1.90 % → 0.79 % (2.40) | 1.88 % → 0.74 % (2.55) | 2.54, 1.89, 2.34 |
| 4 | 2.65 % → 1.00 % (2.64) | 2.53 % → 0.91 % (2.76) | 2.66, 2.43, 2.25 |

The plan's medium grid for the plan's pulse (81 points, spacing 0.4, to t = 14) was not run to the end on the
shared laptop (it needs about four hours of four threads); it is the next check when a machine is free.

The quick test (a narrower pulse in a smaller tree to t = 2, two minutes) runs with the suite; the long one is
`cargo test --release -p numerical-relativity --test tree_light -- --ignored --nocapture`.
