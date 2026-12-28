# Observers written once (RW-9)

Step 6 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/observers-once-0.17`, begun on 27 December 2026 from 34a7e936.
Sections 1 to 5 were written before any program and any measurement. Section 6 holds what came out.

## 1. How it is today

Every system has observers of its own: black holes on a tree, a star on one grid, a fluid on a tree, the generalized harmonic system, scalar Gauss-Bonnet gravity, cosmology, and the library's single grid. The same quantity
(constraints, mass, horizon, waves, 3D output) is asked for in up to six places, each with its own list of columns and its own `match` over the kind; about 15 files look into `SystemView` for a concrete system. Quantities on a sphere
are computed in the whole box first: 2.1 million points for the 17,000 that the default sphere needs on a box of 129 points a side.

## 2. What is built

1. **One sampler.** A system says which boxes it has (level, place, grid, the matter's source), which objects (place, mass) and a few facts (centre, periodic or not). From this one piece of code answers: values on a sphere, on a plane or a
   thinned grid, in a box or a whole level. It knows which grid points a place needs and computes only those. A place without a box around it is an error with its reason, never a number.
2. **One list of kinds.** For each kind: its columns, what it needs from the system, its state in the checkpoint, and the function that makes a row from the sampler. The systems hand over their boxes and hold no observers.
3. **The same for all hardware.** Observers read the host's copy, which `System::sync` brings up to date from the card, the blocks or several cards. The sampler works on that copy, so nothing of it is written a second time for a card.

**Added on 28 December, after decision D144 on extensions** (`rebuild_extensions.md`, branch `rebuild/extensions-0.17`, section 7). Nothing is built for extensions in this step, but three things are kept possible: the matter's source is asked for
through one function of the sampler, so that a function of the fields and their derivatives at a point can take the place of today's `MatterPoint`; the sampler always knows the box and the grid points around a place, so that it can supply first and second
derivatives of the fields there; quantities have names and are given in the run's coordinates, so that no observer of ours needs a box's own coordinates or an offset into its memory. The struct of part A that was called `Near` is `StencilPoints` from part B on, because the
extensions' argument has that name.

## 3. The parts, each to be merged alone, the smallest risk first

| | Part | Touches |
|---|---|---|
| A | Quantities on spheres (Ψ₄, ADM mass and angular momentum) computed only at the grid points that the sphere needs | the functions below the observers; no observer changes |
| B | The sampler's boxes, places and planes; first users: `cce_worldtube`, `track`, `noether`, and the choice of points of the 3D output, which exists three times | one new module, the small observers |
| C | One observer each for `constraints`, `adm`, `waves`, `horizon`, `fields` of the Z4c family: black holes, one star, fluid on a tree | three systems |
| D | The generalized harmonic system, scalar Gauss-Bonnet, cosmology and the library's single grid through the same list | four systems |
| E | One place that makes the observers of a run; no `match` over `SystemView` left inside the program | registry, start of runs |

## 4. Not part of this step

- Whatever changes a number: the horizon's spin about the surface's centre (ANA-9), leaving out the observer `psi4` (ANA-12), the sign of the strain and the outermost surface (ANA-1, ANA-2), centred stencils (ANA-4).
- The step for matter and what matter gives to the equations (other branches).
- **Left for RW-12:** extensions keep `Observer`, `ObserveCx`, `SystemView` and `ObserverEntry::build` as they are. RW-12 may give them the sampler and named functions of a point instead of a concrete tree; then `SystemView` can go.
  RUNL-16 (the last horizon handed to an extension's observer is not in the checkpoint) needs another entry in the checkpoint and is decided there.
- Asking a card for only the points of a sphere instead of a level: the sampler will know these points; the transfer is a matter of the card's step.

## 5. Criteria, fixed on 27 December before any program ran

| | Question | Criterion |
|---|---|---|
| O1 | Same results? | run files that together use every built-in kind of observer on every system that allows it, run by the program before (34a7e936) and after: 0 values differ in any bit in any series, attribute, 3D output file, or checkpoint; names, order and columns of the series are the same; a run stopped by the old program and continued by the new one ends in the same values |
| O2 | The recorded results | golden runs, identities, checkpoints of old versions and the emulated card pass; nothing recorded anew |
| O3 | Points on spheres | for at least 100 spheres drawn at random (radius, rings, size of the box, periodic or not) the values are those from the whole box, bit for bit; the largest sphere that fits is among them, and one that does not fit is refused as today |
| O4 | Speed | processor time of one observation, old and new in turns, 2 threads, at least 15 pairs: the median of the ratios new/old is at most 1.02 for every kind changed in the part, on a small box (33 points a side) and a larger one (97 or more). If the 95 % interval of the median contains 1.02, pairs are added up to 45; then the median decides |
| O5 | Time to compile | full release build of `roemer`, old and new in turns, 3 pairs: median ratio at most 1.05 after part E |
| O6 | Size | after part E fewer lines than before, tests apart; every part says its own count, also when it adds lines |
| O7 | Extensions | `roemer/tests/registry_extension.rs` and the guide's example compile and pass unchanged; the list of the stable interface is unchanged or only grows |
| O8 | One definition | after part E no `match` over `SystemView` outside the place that hands over the boxes, the extensions' interface and tests; every kind's columns stand in one place |
| O9 | Memory | the largest memory of a run with `waves` does not grow |

## 6. What came out

### Part A, quantities on spheres (28 December)

`solver/src/analysis/stencil_points.rs` finds the grid points that the interpolation to some places reads. Ψ₄, the ADM mass (also for a metric with another constant far away) and the angular momenta are computed at these points only; the observers `waves`, `psi4` and `adm`
use it for all systems that have them. Three functions of a point moved from `analysis/psi4` below the grid, where the layers want them; two known exceptions of the layers are gone (39 to 37).

| | Result | |
|---|---|---|
| O1 | 11 runs of all systems with up to 15 observers each, the program of 34a7e936 against this one, run without a stop: 0 of 50,878,251 values of series and checkpoints differ, 57 files of the 3D output are the same byte for byte; the only attribute that differs is the commit. A run stopped by the old program and continued by the new one is not made yet: part A changes nothing in a checkpoint, part C will | **passed**, but for the continued run |
| O2 | processor: 18 golden runs, the runs of all systems, resumed and branched runs, thread counts, tracking, extensions, wave spheres and the release regression, 25 test programs; not run again: the convergence tests and the options of the step (join order, dissipation weight, outer edge). Emulated card: all 23 golden runs, Weyl tensor, Ψ₄, worldtube, horizon search. 0 failed, no digest recorded anew | **passed** |
| O3 | 120 random spheres on five boxes: 0 of 165,752 values differ from the whole box; one that does not fit is refused | **passed** |
| O4 | see below | **passed**, at the third version |
| O6 | 77 lines more without tests (353 new, 276 gone), 281 lines of tests | told |
| O7 | the extension test passes unchanged. The list of the Rust interface has three lines more and none less: `weyl_eb`, `physical_metric` and `MetricFields` keep their names in `analysis::psi4` as re-exports | **passed** |
| O9 | one box of 129 points a side, 5 pairs: median 1577 MB before and 1578 MB now, single runs 1552 to 1579 MB. Three levels of 97, 4 pairs: medians 1763 and 1769 MB, single runs 1758 to 1771 MB | 0.1 and 0.4 % more, less than runs of one program differ among themselves; **as written, not met** |

**Speed.** Laptop, 2 threads, not quiet (load 6 to 11 from other work); milliseconds of processor time, medians of 15 pairs in turns, each 4 observations; the ratio is the median of the ratios. "Whole box" is what the library's own `Simulation` still uses, measured with a program
of each version, 45 pairs.

| Points a side | One sphere, 12 / 24 / 48 rings | Five spheres, 12 / 24 / 48 rings | Mass and J, 12 / 24 / 48 rings | Whole box |
|---|---|---|---|---|
| 33 | 0.61 / 0.67 / 0.81 | 0.68 / 0.80 / 0.93 | 0.21 / 0.32 / 0.56 | 0.996 (95 %: 0.971 to 1.043) |
| 65 | 0.42 / 0.53 / 0.58 | 0.51 / 0.59 / 0.70 | 0.09 / 0.18 / 0.24 | 1.007 (0.948 to 1.085) |
| 97 | 0.16 / 0.34 / 0.38 | 0.33 / 0.47 / 0.59 | 0.03 / 0.09 / 0.14 | 0.990 (0.947 to 1.032) |

The first version failed on the small box: 1.56 for five spheres of 48 rings and 2.6 for the mass, because the points were found by sorting and short runs along z cost as much as long ones. The second gave 1.03 to 1.04 for the whole box after 21 pairs; instead of adding pairs, K_ij is now computed for 8 neighbours at a time.
Both were measured again from the start; the table shows only the last measurement.

**Found on the way, not changed.** `komar_angular_momentum_z` (library only, no run uses it) gives a meaningless number on a periodic grid whose coordinates begin at a corner, because the sphere is taken about the middle. It gives the same number as before.

### Part B, the sampler's boxes, places and planes (28 December)

`solver/src/analysis/sampler.rs`, in the layer `measure`: a box with its level and its place (`Place`), the boxes of a run (`Sampler`), the finest box in which derivatives can be interpolated to given points, and the points that a plane or a thinned box keeps
(`Cut`). `SystemView::sampler` hands over the boxes, the only `match` for it. Users: `cce_worldtube` and `noether` for their boxes, the search for a horizon for its places, and the 3D output of all systems for its points, which three files chose before.
`track` reads no box, so that nothing of it changes before part C.

| | Result | |
|---|---|---|
| O1 | the 11 runs of part A, the program of 34a7e936 against this one: 0 of 50,878,251 values differ, 57 files of the 3D output are the same byte for byte; the only attribute that differs is the commit | **passed**, but for the continued run (part C) |
| O2 | processor: 100 tests of the library (3D output, worldtube, horizon, Ψ₄, scalar Gauss-Bonnet, cosmology), wave spheres, extensions. Another 15 of the same filter (four long worldtube evolutions, scalar Gauss-Bonnet) had not ended after 50 minutes and were stopped. Not run for this part alone, but with part C on top: these 15, golden runs, resumed runs, emulated card | **passed** so far |
| O4 | `cce_worldtube` and the 3D output are measured with part C. `noether` is not measured: it asks another function for the same boxes | see there |
| O6 | 49 lines more, 20 of them a test | told |
| O7 | the extension test passes unchanged | **passed** |

### Part C, one observer of each kind for the Z4c family (28 December)

`solver/src/run/observers/` holds one table of kinds with their columns and one observer for each: `constraints`, `adm`, `waves`, `horizon`, `track`, `psi4`, `fluid`, `magnetic` and the 3D output, for black holes on a tree, a star on one grid and a fluid on a tree. They ask the sampler for boxes, the fluid's values
and the matter's source (`Place::source`, the one place for it). The three systems hold no observers any more.

| | Result | |
|---|---|---|
| O1 | the 11 runs of part A, the program of 34a7e936 against this one: 0 of 50,878,251 values differ, 57 files of the 3D output are the same byte for byte. Eight runs (holes, boxes that adapt, boson star, vector field, three of stars, cosmology) stopped half-way by the old program and continued by the new one, against the old program's runs without a stop: 0 of 44,527,590 values differ, 42 files the same; the attributes and the checkpoint's header differ only in what names the program and the stop. Generalized harmonic, scalar Gauss-Bonnet and the wave spectrum are not among the continued runs: their observers change in part D | **passed** |
| O2 | processor: 268 of 270 tests of the library's runs, observers and data; the other two compared the bits of Ψ₄ where it is 0/0 and the compiler had chosen another sign of "not a number" in the test's own copy. They now accept either sign, and pass; the files that the two programs write for the same run file are the same byte for byte. 19 other test programs, among them the golden runs, resumed runs, thread counts, extensions and the release regression. No digest recorded anew | **passed**; emulated card: with the merge below |
| O6 | 152 lines more, tests included: 279 and 766 new, 893 gone | told |
| O7 | the extension test passes unchanged; the list of the Rust interface is unchanged. In the list of the formats the attribute `horizon_centres` stands under another source file, no name changes | **passed** |
| O4 | see below: of 40 medians (20 series, two sizes; `track` apart) 38 are at most 1.02 at the first measurement, one more when repeated (`cce_worldtube`), and one is not: the plane of a star's density and velocity, 1.037. `track` is slower by about 0.02 µs | **not met** for the plane and `track`, met for the rest |
| O9 | three levels of 97 points, part B against part C in turns, 3 pairs: medians 1770.0 and 1770.9 MB, single runs 1769 to 1776 MB | 0.05 % more, less than runs of one program differ among themselves; **as written, not met** |

**Speed.** Laptop, 2 threads, load 5 to 9 from other work, builds without link-time optimization. A first measurement, whole programs in turns, scattered by up to a factor of 2 and was given up after 9 pairs; its values are not used. In the second both programs stay in memory and are asked for one observation of one kind in turns, old
and new alternately first, so that the two values of a pair lie at most seconds apart; processor time, 15 pairs, up to 45 while the 95 % interval of the median contains 1.02. At 97 points the 3D output was asked without the norm of the constraints, which `constraints` measures. Ratios new/old, for an output of every kind of `constraints`, `adm`, `waves`, `psi4`, `horizon`, `fluid`,
`cce_worldtube` and the 3D output:

| Kind | Holes, three levels, 33 / 97 | One star, 33 / 97 | Star on two levels, 33 / 97 |
|---|---|---|---|
| `constraints` | 0.998 / 1.003 | 0.989 / 0.990 | 1.000 / 1.000 |
| `adm` | 0.38 / 0.06 | 0.40 / 0.06 | 0.40 / 0.06 |
| `waves` | 0.94 / 0.36 | | 0.94 / 0.36 |
| `psi4` | 0.91 / 0.38 | | |
| `horizon` | 1.003 / 0.997 | 0.999 / 1.012 | 1.001 / 1.018 |
| `cce_worldtube` | 0.981 / 1.058, see below | | |
| `fluid` | | 1.006 / 0.994 | 0.90 / 0.93 |
| 3D output, a plane: lapse, χ, H, Ψ₄ | 1.002 / 0.990 | 1.001 / 0.986 | 0.988 / 0.43 |
| 3D output, a plane: ρ, velocity, H | | 0.991 / **1.037** | 0.994 / 0.495 |

`cce_worldtube` at 97 points gave 1.058 [1.040, 1.069] in one pair of processes. The function that takes this time is the same text in both programs, so it was repeated with new processes, eight pairs of old and new and eight of a program against itself: old against new 0.994 to 1.004 and, with the roles exchanged, 0.981 to 1.005; a program against itself 0.973 to 1.008. Where a process's memory
lies changes the time by some per cent.

The plane of a star's density and velocity was repeated in new processes: 1.06, 1.05 and 0.71, and with the fluid's values read without asking each time whether they are borrowed 1.01, 1.03, 1.07 and 1.06. That change made no difference (0.988 [0.974, 1.014] against the program without it) and was taken back. So it is slower by about 0.1 to 0.4 ms of 3 to 8 ms for each file. The cause is not found.

`track` copies the positions twice, 0.05 µs before and about 0.07 µs now, below what the clock resolves well.

**Joined with the rest of 0.17** (d620d0db, 28 December: the matter equations, extensions' matter, the harmonic equations): the same 11 runs against the program of 34a7e936: 0 of 50,878,251 values differ, 57 files of the 3D output are the same byte for byte; the Rust interface is as recorded. Parts D and E, and with them O5 and O8, are left for 0.18.
