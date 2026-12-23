# Plan: the quick band kernel for the trees on one card

Branch `perf/band-kernel` from `integration/0.14-a`, 23 December 2026. Written before the code; the marks are fixed here.

## Why the block kernel is quicker

Both kernels do the same arithmetic on the same values of the parent. They differ in how they are launched:

- `rf_fill_band` (one-card trees) starts one thread for **every** value of the box. A thread outside the band (3 points from a face) returns at once.
- `block_fill_band` (domain decomposition) starts one thread per value **of the band**.

A graphics card runs threads in groups of 32, and a group takes as long as its busiest thread. In a row along z that crosses the box only 6 points are in
the band, so most of the 32 threads wait. Counting the groups with at least one point of the band (22 fields):

| box | values in the band | groups at work, every point | groups at work, band only | ratio |
|---|---|---|---|---|
| 45³ | 699,732 | 54,284 | 21,867 | 2.48 |
| 81³ | 2,410,452 | 195,216 | 75,327 | 2.59 |
| 97³ | 3,500,244 | 285,853 | 109,383 | 2.61 |

Summed over the fills of a coarse step of R1 (`plan_multi_gpu.md` of the branch for several cards) and set against the times measured there on the RTX 4090:

| R1 | ratio of groups | ratio of times | ns per group, every point | ns per group, band only |
|---|---|---|---|---|
| boxes apart | 2.50 | 1629 / 660 = 2.47 | 27.3 | 27.7 |
| boxes merged | 2.61 | 3748 / 1436 = 2.61 | 27.0 | 27.0 |

The time per group at work is the same in all four, so the number of groups explains the whole difference. Memory access and repeated reading of the
parent are not needed to explain it: both kernels read the same values.

## Who has the slow launch

| kernel | used by | launch | here |
|---|---|---|---|
| `rf_fill_band` | vacuum on `GpuRefinedTree` and `GpuRefined`; boson and Proca stars and users' matter (same trees, more fields); the spacetime of stars | every value | changed, step 1 |
| `fc_ghosts` | stars on refined levels: fluid, D Y_e, the leakage's optical depths, the M1 radiation | every cell | changed, step 2 |
| `fc_ghost_check`, `mh_ghost_check` | stars with the MC prolongation (the default) | every cell | changed, step 2 |
| `mh_ghosts` | magnetised stars | every entry | changed, step 2 |
| `m1_limit_ghosts` | M1 | every cell | changed, step 2 |
| `gh_band` | generalized harmonic, sGB, superradiance | band only (a list) | nothing to do |
| `rf_shift` | a box that moves | every value, most of them copied | left: a move is rare |
| `z4c_rk4_band`, `z4c_rhs_band`, `m1_outflow` | the outer boundary of level 0 | every value | left: not a fill from a parent, and once per stage of the coarsest level only |

## The change

The block kernel reads the band's points from a list on the card (4 bytes per point). Here no list is needed: the k-th point of the band, in the order of
memory, follows from k by a few integer divisions (first slab in x; per plane the first rows, two ends of each row, the last rows; last slab). One device
function `band_point` in a file of its own (`band.cu`) does this for a box of nx·ny·nz points and width w, and a function on the processor gives the count.
The groups are then the same as with the list. Each kernel takes its point from `band_point` instead of from the thread's number; the lines that
compute a value stay as they are. The checks' code word is cleared by a fill of zeros before the first check, because the check no longer visits the cells inside.

The change is small (one function, six kernels' first lines, their launches), touches no numbers and no file format: suitable for 0.14.

Order: 1. vacuum (with it boson, Proca, users' matter and the stars' spacetime); 2. fluid, magnetic field, radiation.

## Marks

| | mark | how |
|---|---|---|
| B1 | `band_point` gives exactly the band's points, each once, in the order of memory, also for boxes thinner than two widths and with unequal sides | a test kernel against a scan |
| B2 | 0 values differ from the processor | the existing tests of the trees on both devices |
| B3 | golden digests and fixture checkpoints unchanged | `golden_gpu`, no recorded file touched |
| B4 | no line that computes a value changed, no other kernel changed | the diff of the `.cu` files |
| B5 | no more memory on the card | no new allocation in the diff |
| B6 | RTX 4090, R1 merged at M/32: the fills take at most 0.45 of the time before (0.38 expected) | below |
| B7 | the same: a coarse step at least 1.25 times quicker (1.37 expected) | below |
| B8 | RTX 4090, stars on 65³ and 97³ points, one magnetised, one hot with M1: a fill of the fluid (with the field) by the minmod slopes and a fill of the radiation take at most 0.6 of the time before; a fill by the MC slopes with its fall-back (which also takes the metric and the field of every cell, unchanged here) and a coarse step take no longer than before | below |
| B9 | the digests printed by the speed tests are the same before and after | below |

If B1–B5 fail the change is not merged. If B6 or B7 is missed, the cause given above is wrong or incomplete, and the work stops there. If B8 is missed, step 2
is taken out again and step 1 stays.

The speed tests are committed **before** the change to the kernels, so the same command measures both. On an idle RTX 4090, at the commit "speed tests" and
at the branch's head:

    cargo test --release -p numerical-relativity-gpu --lib -- --ignored --nocapture --test-threads=1 band_speed

## Results

On the emulated card (kernels run on the processor), 23 December 2026:

| | result |
|---|---|
| B1 | passed: 12 boxes (cubes, unequal sides, boxes no wider than two bands) |
| B2 | 0 values differ in the tests run: GR1, GR2, GR3, GR7, GR8 (with step 1); GR1, GR26, GR27, GF6, GF17, GF19, GF21 and the magnetised blob, and four of GF34's seven cases (with step 2). Stopped unfinished to save time: GR4, GR5, the rest of GF34. The whole suite is still to run |
| B3 | passed: `golden_gpu` 22 of 22, no recorded file touched |
| B4 | passed: the diff changes how a thread finds its point, and takes out `mh_entry` and the clearing of `code` in the check, both no longer needed |
| B5 | passed: no allocation in the diff |
| B6–B8 | open: need the RTX 4090 |
| B9 | the digests are the same on small boxes: stars before and after step 2, vacuum before and after step 1; on the RTX 4090 open |

The code compiles for CUDA and HIP on the Rust side (`cargo check`); the kernels have not yet been compiled by either vendor's compiler.
