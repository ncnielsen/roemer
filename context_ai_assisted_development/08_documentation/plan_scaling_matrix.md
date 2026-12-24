# Plan: every evolver at every level of scaling (D57)

Written 22 December 2026 on `docs/scaling-matrix`, from `release/0.13` (4cb666d) read as code, not from memory. The several-GPU work is read on
`feat/multi-gpu` (feefc5c); its plan is `plan_multi_gpu.md` there. The short table for the website and the guide is
[scaling_matrix.json](scaling_matrix.json), the one source of the Scalability page.

Numbers are marked **[measured]** (the repository's records), **[model]** (computed here from measured numbers) or **[assumed]**.
"Identical" means computational equivalence: 0 values differ in every bit.

## In short

- On one processor and one NVIDIA card nearly everything already works and is tested for equality.
- **AMD is the largest gap between what is said and what is shown.** The last run on an AMD card was on 13 December 2026. Refined stars, magnetic fields, neutrinos,
  tables, boson and Proca stars, BSSN, the present Runge–Kutta kernels, generalized harmonic, sGB and cosmology have never run on one.
- Out-of-core works for stars on trees and for one uniform grid (research run files and the library). Black-hole and boson-star trees do not have it.
- One run on several cards: one uniform vacuum grid, emulated, on a branch. No run file reaches it.
- After vacuum on several cards the order of need is **neutron stars, then magnetic fields and neutrinos, then cosmology**. None needs new numerics: a step holds no global sum.
- Three things are uncertain: whether streaming *blocks* pays (section 4, R1), how uneven the work of stars is (R2), and whether several machines pay (R3).
- Not worth doing: a GPU for CCE, for hyperboloidal slices and for spectral puncture data; a disk tier now.

## 1. The matrix, from the code

**yes** = a test shows it. **code** = implemented, untested there. **part** = see the note. **no** = not implemented. RF = a run file reaches it; lib = only library code (or an example).
"13 Dec" = passed on an AMD card on that day; the kernel has changed since.

| Evolver | Threads | NVIDIA | AMD | Out-of-core | Many runs | Several GPUs |
|---|---|---|---|---|---|---|
| Z4c, CCZ4, Z4cc, BSSN on trees | yes RF | yes RF | 13 Dec; BSSN code | no | yes RF | no |
| The same on one grid | yes RF | yes RF | 13 Dec; BSSN code | yes: format 1 and lib; refused in format 3 | yes RF | branch, lib, emulated: yes |
| Linear code | yes RF (format 1) | yes RF (format 1) | yes (kernels unchanged since) | yes RF (format 1) | yes | no |
| Maxwell | yes RF (`light`), lib | yes RF (`light`) | one grid 13 Dec; tree code | one grid yes; tree no | yes | branch, as vacuum |
| Real scalar, user matter | yes lib | yes, one grid, lib; tree no (not a known model) | 13 Dec | yes, one grid, lib | with the user's program | no |
| Complex scalar, Proca | yes RF | yes RF | code | tree no; one grid lib: code | yes RF | no |
| Generalized harmonic + excision | yes RF | yes (steppers); run-file layer: code | code | no | yes RF | no |
| Scalar–Gauss–Bonnet | yes RF | yes (steppers); run file against the paper's value on the card | code | no | yes RF | no |
| Superradiance's field | yes (example) | yes (example) | code | no | as a command; its checkpoint is untested | no |
| Cosmology, periodic | yes RF | yes RF | code | no | yes RF | no |
| Cosmology, FLRW exterior | yes RF | no, refused | no | no | yes RF | no |
| Fluid on one grid (points) | yes RF | yes RF | 12–13 Dec | no, refused | yes RF | no |
| Fluid on trees (cells) | yes RF | yes RF | code | yes RF | yes RF | no |
| Piecewise and tabulated EOS | yes RF | yes RF | code | yes RF | yes RF | no |
| Magnetic fields | yes RF | yes RF | code | yes RF | yes RF | no |
| Leakage | yes RF | yes RF | code | code (same path; the tests use M1) | yes RF | no |
| M1 | yes RF | yes RF | code | yes RF | yes RF | no |
| Tracers | serial, by design | on the processor from a copied state: yes RF | code | code | yes RF | no |
| CCE | yes (`roemer cce`) | no | no | – | as a command | no |
| Hyperboloidal | serial, lib | no | no | – | – | no |
| *Beside the evolution* | | | | | | |
| Bowen–York (multigrid) | yes RF | processor | processor | – | with the run | – |
| Spectral punctures | yes RF | processor | processor | – | with the run | – |
| XCTS | yes RF (since A2) | processor | processor | – | with the run | – |
| CTT | yes RF | yes RF, plain conjugate gradients | code | no | with the run | no |
| Horizon finder | yes RF | processor, from a copied state: yes | code | as the run | – | no |
| Ψ₄, waves | yes RF | on the card for one grid (lib, format 1); processor for trees | one grid 13 Dec | as the run | – | no |
| 3D output, checkpoints | yes RF | from a copied state: yes RF | code | yes RF | moves runs | no |

### Evidence

Threads: shared-memory loops; the golden runs (`solver/tests/golden_runs.rs`, 14 cases) compare digests recorded once with runs at any thread count, for vacuum and stars.
Magnetic fields, M1, leakage, GH (both ways of excision), sGB and cosmology: `solver/tests/thread_counts.rs` compares 1 and 7 threads (A3, 23 Dec). Without such a test: the FLRW exterior, boson and Proca stars, a magnetised star with a table, M1 with a magnetic field.

| Part | Implementation | Test |
|---|---|---|
| Z4c family, one grid | `solver/src/spacetime/z4c_grid.rs:701`; GPU `gpu/src/lib.rs:733` | `gpu_z4c_rhs_matches_cpu`, `gpu_rk4_matches_cpu`, `gpu_bssn_matches_cpu` (`lib.rs:2156, 2246, 2743`) |
| trees | `mesh/refinement_tree.rs:298`; `gpu/src/refine_tree.rs:50`; run files `gpu/src/lib.rs:76` | `gpu_tree_matches_cpu`, `gpu_follow_with_merges_matches_cpu`, `gpu_adaptive_regrid_matches_cpu`, `gpu_tree_bssn_matches_cpu` (`refine_tree.rs:452, 639, 586, 767`); `gpu_puncture_run_file_matches_cpu` (`refine.rs:367`); golden runs on the card (`gpu/tests/golden_gpu.rs`) |
| Out-of-core, one grid | `gpu/src/lib.rs:1268`; linear `:1593`; evolvers `:1921, :2044` | `gpu_out_of_core_equals_in_core` (`:2433`), `gpu_linear_out_of_core_equals_in_core` (`:3273`), `out_of_core_matches_in_core_and_resumes` |
| Out-of-core refused in format 3 | `solver/src/run/runner.rs:486` | `out_of_core_keys` |
| Out-of-core, star trees | `gpu/src/tiers.rs`, plan `solver/src/run/residency.rs:275` | `gpu_out_of_core_run_file_matches_cpu`, `gpu_out_of_core_frontier_physics_matches_cpu`, `fluid_memory_is_the_allocations` (`fluid_tree/tests.rs:846, 2253, 2310`), `planner_keeps_the_finest_boxes` |
| **No disk tier** | `gpu/src/tiers.rs:64`: `Home` has one variant, `Ram` | – |
| Maxwell on trees | `lib.rs:694`, `:683` | `gpu_tree_maxwell_matches_cpu`, `gpu_tree_maxwell_cleaning_matches_cpu` (`refine_tree.rs:686, 697`), `gpu_equals_processor` |
| User matter | `trait GpuMatter` `lib.rs:661` | `gpu_user_matter_scalar_field` (`:2530`; in-core and out-of-core) |
| Boson, Proca stars | `gpu/src/complex_scalar.rs`, `proca.rs` | `gpu_boson_star_run_file_matches_cpu`, `gpu_proca_star_run_file_matches_cpu` |
| GH | `gpu/src/gh.rs:249, 313`; run files `:535` | `gh1`–`gh4_…_bit_for_bit` (`:559–647`): steppers; run files with following boxes and both ways of excision, also resumed on the other device: `gh_run_file_with_following_boxes_…` (`gpu/tests/run_files_on_both_devices.rs`, emulated; A3) |
| sGB | `gpu/src/sgb.rs` | `sg1_excised_hole_bit_for_bit`, `sg2_tree_bit_for_bit`; case `sgb` of the release integration test |
| Superradiance | `gpu/src/superradiance.rs`; `gpu/examples/superradiance.rs` | `sr1_tree_bit_for_bit` |
| Cosmology | `gpu/src/cosmology.rs:137`; exterior refused `:298` and `cosmology/run.rs:237` | `gf31`–`gf33`, `gf36`; case of the release integration test |
| Fluid, one grid | `gpu/src/fluid.rs:237, 275` | `gpu_star_run_file_matches_cpu` (`:646`) |
| Fluid, trees | `gpu/src/fluid_tree.rs:429` | `gpu_refined_star_run_file_matches_cpu`, `gpu_refluxing_matches_cpu`, `gpu_rest_mass_budget_matches_cpu` (`fluid_tree/tests.rs:404, 258, 1320`) |
| EOS | `gpu/src/eos.cu` | `gpu_refined_sly_star_matches_cpu`, `gpu_refined_table_star_matches_cpu` (`:115, 1471`) |
| Magnetic fields | `gpu/src/mhd.cu` | `gpu_magnetised_run_file_matches_cpu`, `gpu_magnetised_table_matches_cpu` (`:1969, 2019`) |
| Leakage, M1 | `gpu/src/leakage.cu`, `m1.cu` | `gpu_leakage_refined_matches_cpu`, `gpu_m1_refined_matches_cpu`, `gpu_magnetised_m1_star_matches_cpu`, `gpu_frontier_combination_matches_cpu` (`:1617, 1736, 2085, 819`) |
| Tracers | `solver/src/hydro/tracers.rs` (no parallel loop) | golden case `tov_tracers_fields`, on both |
| CCE | `solver/src/cce/evolve.rs:114, 262, 696` | `roemer_cce_command_end_to_end` (`cce/tests.rs:322`) |
| Hyperboloidal | `solver/src/spacetime/hyperboloidal.rs` | `the_wave_at_scri_converges_at_fourth_order` |
| XCTS | `initial_data/xcts.rs`, its sums in `poisson::dot`'s fixed order (A2, 23 Dec) | `the_solution_is_the_same_on_any_number_of_threads` (1, 2, 7), `xcts_black_holes_on_every_level`; an XCTS star on both devices: `xcts_star_run_file` |
| Other solvers | fixed-order `dot`, `initial_data/poisson.rs:100` | `dot_has_the_documented_order`, `multigrid_matches_cg_on_gaussian`; `gpu_ctt_matches_cpu` (`gpu/src/poisson.rs:254`) |
| Cluster | `cluster/src/lib.rs`, `migrate` `:772` | `duplicates_are_identical_…`, `a_duplicate_from_the_checkpoint_checks_the_rest` (a black-hole run file); `a_job_migrates_and_resumes` (a counting script), `a_real_run_migrates_and_equals_the_straight_one` (A3) |
| Moving by checkpoint | `run/checkpoint/`, device outside the identity | `stop_and_resume_equals_a_straight_run`, `a_refined_star_stops_…`, `m1_from_a_run_file_stops_…`, `a_stopped_run_resumes_bit_for_bit` (GH and sGB), `cosmology_run_file_and_resume`; between devices: the golden fixtures |
| Several GPUs | `feat/multi-gpu`: `gpu/src/multi/` | GM1, GM2 (emulated) |

**AMD.** Logs: `benchmarks/results/gpu_devices/rx9070xt_20261212.txt` (13 tests), `mi300x_20261212.txt` (15, and GF3), `mi350x_20261213.txt` (20: one grid, linear, the one-level fluid, first trees).
Added later: `eos.cu`, `fluid_cells.cu` (14 Dec), `mhd.cu`, `leakage.cu`, `m1.cu` (15 Dec), `complex_scalar` (16), `proca` (17), `cosmology.cu` (16), `gh.cu`, `sgb.cu`, `superradiance.cu` (19).
Changed later: `z4c.cu` (fused Runge–Kutta, BSSN 14 Dec; dissipation weight 17 Dec), `refine.cu` (boxes moved on the card), `fluid.cu`. Only `linear.cu` is the same.

### Claims in the guide that are wrong or too wide

1. `run-files.md:549`: "XCTS runs have not yet been tried on a GPU". The golden case `xcts_bh` runs on the card and passed on the RTX 4090 for 0.12.0 (19 of 19). An XCTS *star* passes with the emulator since A3 (`xcts_star_run_file`).
2. `fluids.md:3`: "On the processor and the GPU (NVIDIA and AMD) … on one level and on refined grids". Refined stars have no record on an AMD card, nor have piecewise and tabulated equations of state.
3. `validation.md:160`: the AMD limitation names four kernels and the fall-back's last step. Missing: everything in the list above.
4. `matter.md:115`: "A GPU evolver refuses it when the simulation is built". The check counts fields (`gpu/src/lib.rs:859`), so an unknown model with **six** fields is taken for Maxwell and gets Maxwell's physics, silently (`for_grid`, `:870`, too).
   Found by reading; no test covers it.
5. `null-infinity.md:62`: "a few hundred angular points". At the default l_max = 24 it is 25 × 50 = 1250.
6. `gpu.md`, "In-core" and "Out-of-core": they describe the library's one-grid evolvers and format 1. In format 3 `out_of_core` is refused for one vacuum grid, and Ψ₄ of a run file is computed on the processor from a copied box
   (`vacuum_tree.rs:368, 406`), not on the card every step. The page says neither.
7. `gpu.md`: "separate CUDA streams, so copies overlap": not on AMD, where all streams are one (`gpu/src/hip.rs:10`).
8. `library.md`: "On the GPU, Ψ₄ is sampled on the card": not out-of-core (`gpu/src/lib.rs:1963` samples on the processor).

Omissions: `library.md`'s table of evolvers has no trees, fluids, GH, sGB or cosmology.
Elsewhere: `gpu/src/hip.rs:15` still says "not tested on AMD hardware"; `gpu/devices.json`'s "tested" means the suite of 12–13 December, for every card but the RTX 4090.

## 2. What stands in the way

The blocks of `plan_multi_gpu.md` (every value has one owner; halos are copies; no operation sums over blocks) carry over wherever a step is local. Judgement: **S** straightforward, **D** needs design, **R** uncertain.

| Part | What it needs across blocks | Judgement | Use |
|---|---|---|---|
| Boson, Proca, Maxwell, user matter | the same 3-point halo with more fields | **S** | High for boson stars: the published head-on needs about 150 GB |
| Real scalar and user matter on trees, on the card | a way to hand a `GpuMatter` to the tree stepper | **S** | Real for users |
| Fluid, one level | cells beside points; halo of 2 cells (MC) or 4 (WENO-Z, MP5, PPM); the cells' metric out there needs a **4-point** spacetime halo; the stress-energy at a point averages 8 cells | **D**, small | High |
| Fluid, trees | cuts on even cells, so that a coarse face's four fine faces stay in one block; registers sent to the owner of the coarse cell | **D** | High: the merger's fine run needs 55 GB |
| Refluxing order | a coarse cell may be corrected by several children and along several axes: apply by (child, axis, side), as `fluid_tree.rs:935` does | **D**, small | – |
| Budget of the rest mass, centre of mass | sums in a fixed order (rows, planes, box: `fluid_cells.cu:274`). Blocks deliver rows; the processor adds them in the box's order | **D**, small | – |
| Recovery failures | the reported cell is the lowest index: a minimum over blocks | **S** | – |
| Magnetic field | A on edges, B on faces. A shared edge or face is computed by both neighbours **from the same inputs in the same order**, so both get the same bits: no exchange of fluxes and no drift of ∇·B. Halo 4 cells of A and Φ̃; the outer boundary's extrapolation stays with its owner | **D** | High: 72–158 GB after the merger |
| Tables, Y_e | one more advected value; the table (up to 1 GB) on every card | **S** | High |
| Leakage | point-local rates; the optical depth is swept a fixed number of times per step over the six neighbours: one 1-cell halo per sweep | **S** | Some; M1 is the better physics |
| M1 | the implicit solve is **local to a cell** (4 × 4 Newton per species), so no global solve; two substeps with a halo, 15 values; its own registers | **D**, small | High |
| Uneven work | Newton and Brent iterations differ between star and atmosphere: equal points are not equal time | **R** (R2) | Decides the speed-up |
| Cosmology | periodic: a halo from the opposite side. **The step has no global sum and no FFT**: its length and K_ref are functions of τ. The volume averages and the FFT are measurements, done serially on the processor | **S** | High: 512³ needs 121 GB |
| … its FFT | in the processor's memory. At 1024³ the state is 223 GB and one component of the transform 17 GB: one large machine still holds it | not needed | None now |
| FLRW exterior on the card | overwrite three layers at each stage | **S** | Low until the exterior is shown to isolate anything |
| GH, sGB, superradiance | point-major grids of their own; the same 3-point halo; excision copies right-hand sides and refills points along lines, whose sources may lie in another block: more point lists | **D** | Low: one hole at rest fits one card. High once moving excision works |
| sGB's linear solve | per point | **S** | – |
| Vacuum trees out-of-core | residency plan and pool exist for fluids; `GpuRefinedTree` has neither | **S** for whole boxes | Medium |
| A **box** larger than the card | streaming blocks, not boxes: unites out-of-core with blocks | **R** (R1) | High for one-card users |
| Several machines | a network copy behind "copy from card a to card b"; one process per machine; recursion in step | **R** (R3) | Only for grids beyond 8 cards |
| Horizon finder, waves on the card | sphere interpolation is easy; the finder's fits and flow are serial by design | **D** | Low once only the needed levels are copied (S6) |
| XCTS, multigrid on the card | red–black sweeps are deterministic in parallel; the sums need the fixed order | **D** | Low: once per run, minutes on the processor |

**Of little or no use**

- **CCE on a card.** At l_max 24 with 12 radial points a hypersurface has 15 000 points: too few to fill a card, and a run's data take minutes. The dearest part, spectral interpolation to the moving angles, costs (l_max + 1)² modes at every point,
  so work per step grows as l_max⁴ (and the points as l_max²). Memory is no limit. If l_max ≥ 64 is ever wanted, first parallelise that sum over the threads (`cce/swsh.rs:345` is serial). Look again only if one extraction takes a night after that.
- **Hyperboloidal on a card, out-of-core or on several cards.** One dimension, a few hundred points, seconds. A three-dimensional version would be a new evolver.
- **Spectral punctures on a card.** About 2 s on the processor.
- **Out-of-core for GH, sGB, superradiance now.** One hole at rest fits.
- **The point fluid of one level on several cards or out-of-core.** Tests and small studies; the cell fluid on a tree with one level covers large grids.
- **Tracers on the card.** 10⁴–10⁶ particles against 10⁷ points. Their cost is the copy of the state, which S6 reduces.

## 3. Work items

Times are the agent's own, mostly waiting for builds and tests; computing on cards is separate. Basis: S1 and S2 took under an hour by their commits (estimated 1.5–2.5 h); the emulated suite takes 12 minutes on 12 threads and the suite
on the RTX 4090 4.2 h [measured, record of 0.12.0]. The versions are proposals.

**Test for every block item**, as in S2: the blocked run against one card and the processor, 1, 2, 3 cards, two block sizes, shuffled assignment, halos filled with NaN before each exchange: **identical**, in every box and series; one message left out must fail.
Emulated first, then several contexts on our own card (free), then rented cards once.

### 0.14: what is claimed is shown

| Item | Work | Test, pass mark | Agent time | Needs |
|---|---|---|---|---|
| **A1** AMD again | the whole GPU suite and golden runs with HIP; fix what fails; device table and guide corrected, tests and date per card | all identical; else the part is listed as not working on AMD | 0.5–1 h + 5–8 h of the card [model: 4.2 h × 22.2/13.3] | our RX 9070 XT at the second site, $0; or a rented card, price asked first |
| **A2** XCTS in a fixed order — **done 23 Dec** (dcb3a5ea) | `poisson::dot` in `xcts.rs` | 1, 2 and 7 threads identical; the golden case recorded anew once (last bits change: changelog) | 0.5 h | – |
| **A3** missing tests — **done 23 Dec with the emulator** (81ada24b); found and fixed: GH and sGB runs refused on the other device, stars' centres in the GPU's checkpoints; passed on the RTX 4090 the same day (5 tests) | GH and sGB run files on the card against the processor, with a following box, stopped on one and resumed on the other; an XCTS star; two thread counts for magnetic fields, M1, GH, sGB, cosmology; a leakage run out-of-core; `migrate` with a real run | identical | 1–1.5 h | – |
| **A4** unknown matter refused by name (done, 3a) | the check asks the model, not the number of fields; a tree can take a user's `GpuMatter` | a six-field model is refused; the scalar field on a tree identical | 0.5–1 h | – |

### 3a. A4: what was already there, and the marks for the rest (fixed 23 December, before the code)

Most of A4 was merged into main on 22 December (6560f6f): the model is asked what it is, `GpuRefinedTree::with_matter` takes a user's `GpuMatter`, and the tests
`six_fields_are_not_taken_for_maxwell` and `a_users_matter_on_a_tree_equals_the_processors` exist. Two silent cases are left, found by reading `grid_source`:
a given `GpuMatter` is compared by name and field names only, so the same model with **other parameters** (another damping rate or potential) is evolved without a message; and only the **root box** of a tree is asked for its model.

| Mark | Test |
|---|---|
| A4-a | a six-field model that is not known is refused with its name by every type that takes a processor grid or tree: `GpuZ4c`, `GpuRefined`, `GpuRefinedTree`, `GpuPeriodic`, both evolvers |
| A4-b | the scalar field on a tree of one box gives the values of the one-grid path that existed before (`GpuZ4c::with_matter`), and on a tree of three levels whose boxes move and merge those of the processor: 0 values differ, after every step |
| A4-c | refused by name: a `GpuMatter` whose parameters differ from the grid's model; a tree in which one box has another model than the root |
| A4-d | the present tests of boson stars, Proca stars, Maxwell and cleaning on trees pass unchanged; the 22 golden runs on the emulated GPU give the recorded digests |

**Results (23 December, in emulation; no real card).** All four marks met: A4-a `six_fields_are_not_taken_for_maxwell`; A4-b `a_users_matter_on_boxes_that_merge_equals_the_processors` and `a_users_matter_on_a_tree_equals_the_processors`, 0 values differ;
A4-c `other_parameters_and_mixed_trees_are_refused`; A4-d 26 tests of matter and trees and the 22 golden runs pass, digests unchanged. The parameters of a model that is not built in cannot be compared, only its name and fields: the guide says so.

### 3b. A1, prepared without the card: marks (fixed 23 December, before the code)

The kernels are compiled for the RX 9070 XT (gfx1201) with AMD's run-time compiler on a computer without an AMD card.

| Mark | Test |
|---|---|
| A1-a | every kernel program the GPU crate builds, its tests' own included, compiles for gfx1201 with hipRTC and the options used on a card; every kernel named in a source is in the compiled code |
| A1-b | in the compiled code of every kernel: rounding to nearest, denormals of double precision kept, no stack of unknown size; no contraction of a·b + c (with a control that shows the check sees one) |
| A1-c | division and square root compile to the correctly rounded sequences; what is not correctly rounded by nature (exp, log, pow) is listed by kernel |
| A1-d | `cargo check` and `clippy` with `--features hip`, tests and examples included: no error, no warning |
| A1-e | kernels changed for AMD: the emulated equality tests that concern them pass, 0 values differ |
| A1-g | (added 23 December, before its code) no kernel calls a separate function: AMD's compiler left `z4c_rhs_point` one in the Proca star's kernels, the pattern that gave wrong values without a message on the card on 12 December (fd5a4067), although the compiled code states a stack of known size |
| A1-f | the test day's script, tried without a card: stopped in the middle and started again, it goes on where it stopped; a failed test is reported as failed |

**Results (23 December; no card was used).** Compilers: ROCm 10.2.0 and 7.2.4 from AMD, HIP 6.4.3 with comgr 7.0.2 from Debian.

- **A1-a met:** 24 programs compile with all three, every kernel is in the code. The test is `kernel_programs_compile_for_amd`.
- **A1-b met:** in every kernel rounding to nearest, denormals kept, a stack of known size (largest: 17.6 kB, `sgb_rhs`). Contraction: the test's control differs. In the
  machine code of ROCm 10.2 every fused operation of the spacetime kernels belongs to a division (5 each) or a square root (7 each); the fluid kernels have more, from the
  conversion of doubles to 64-bit integers: the magnetised star's program has no fused operation and no fast-arithmetic flag in the compiler's intermediate code (Debian's compiler).
- **A1-c met as read from the code:** division is the div_scale, div_fmas, div_fixup sequence, the square root a reciprocal root with fused corrections. Only `lin_to_z4c` and
  `lin_to_z4c_slab` call a library function (`pow`); their test allows round-off on every card. The values themselves are for the card to show.
- **A1-d missed as worded:** `cargo check` clean and `clippy` without an error, but with style warnings, the same as in the default build and none in the HIP code.
- **A1-e met:** no kernel text changed; 11 emulated tests of the programs whose assembly moved pass, 0 values differ.
- **A1-f met** with the emulator: stopped by a signal and by the clock, gone on, a second runner refused, a deliberately wrong test reported as failed and run again.
- **A1-g met after a change:** `z4c_rhs_point` (Proca stars) and `lin_to_z4c_point` (linear code) were separate functions; the option `-amdgpu-function-calls=false` inlines all.
- **The kernels for several cards** (feat/multi-gpu-all, 415250cb) compile too, the block kernels with six kinds of matter. That branch lacked the option: there
  `z4c_rhs_point` was separate in the Proca field's block kernels. Its HIP side opens one card only.
  Joined on 23 December: the block kernels with five kinds of matter and those of the periodic box are in the test's list, and no function is left separate
  (ROCm 10.2.0; largest stack 4544 bytes, Proca field). Still not run on a card.
- **Ubuntu 26.04's own packages** (`libamdhip64-7`, `libhiprtc7` 7.1.0, `libamd-comgr3` 7.1.1; the test machine's system, 16 GB of memory, 16 GB card): all 24 programs
  compile, no separate function, rounding and denormals as wanted, largest stack 17.1 kB, every fused operation of the spacetime kernels explained as above; no fused
  operation in the intermediate code of the magnetised star's, superradiance and sGB programs. Memory, by emulation and from the arrays: 16 GB should be enough for every test (90 of 153 were measured for 15 seconds only);
  the script skips or stops a test that lacks memory and says so. Tests built elsewhere are packed by `gpu/amd/pack_tests.sh`. No marks were fixed beforehand for this part.

### 0.15: vacuum on several cards

*State, 24 December 2026.* V1 and M1 are in 0.15: black holes on several cards, and on two computers. On real cards only in two computers (an RTX 4090 and an RX 9070 XT, `plan_multi_gpu.md` 4k and 4u): the values of the RTX 4090 alone, 1.5 to 1.6 times as
fast for large grids. Several cards in one computer have run in emulation only, so V1's marks for two and four cards (≥ 1.6×, ≥ 2.8×) are not judged. V2 is in 0.15 in emulation. What is left of both, runs on real cards, has no version yet (V3 and V2 in `scaling_matrix.json`).

| Item | Work | Test, pass mark | Agent time | Needs |
|---|---|---|---|---|
| **V1** | S0, S3–S10 of `plan_multi_gpu.md`, unchanged, with its marks (≥ 1.6× on two, ≥ 2.8× on four cards) | there | 9–13 h | two rentals, asked for one by one |
| **V2** (done in emulation, `plan_multi_gpu.md` 4q) | boson and Proca stars, Maxwell, user matter in blocks | GR28's boson-star and the Proca-star run file with 2 emulated cards: identical | 0.5 h | V1's S5, A4 |

If V1 is ready with 0.14, both move there.

### 0.16: neutron stars and cosmology (moved from 1.0, D63; O1 stays in 1.0)

*State, 24 December 2026.* The code of F1 to F6 and C1 is in 0.15, for several cards of one computer, and changes no value in emulation. Left for 0.16: runs on real cards with measured times (F6 waits for the cost of matter, `plan_stars_many_gpus.md`, section 17), and two computers,
which refuse stars and cosmology by name. Before that come the failed checks (D70, D77).

| Item | Work | Test, pass mark | Agent time | Needs |
|---|---|---|---|---|
| **F1** cells in blocks | one level: cells, metric, stress-energy, MC and WENO-Z | a TOV star coupled to Z4c, 20 steps: identical | 1–1.5 h | V1 |
| **F2** stars on trees | ghost cells, restriction, registers, refluxing; budget; failures | the cases of `gpu_refined_tov_…`, `gpu_refluxing_…` and `gpu_rest_mass_budget_matches_cpu`: identical, budget included | 1.5–2 h | F1 |
| **F3** moving stars, tables | merges, prolongation's fall-back, excision, failure ring, Y_e; run files | the golden star cases give the recorded digests; stop on 2 cards, resume on 3, 1 and the processor | 1–1.5 h | F2 |
| **F4** magnetic field | A, Φ̃, edges, gauge | GF18–GF21, GR24 cases: identical; ∇·B at round-off; both copies of a shared edge compared bit by bit | 1–1.5 h | F3 |
| **F5** neutrinos | leakage's sweeps, M1's substeps and registers | the cases of `gpu_leakage_refined_…`, `gpu_m1_refined_…` and the frontier combination: identical | 1–1.5 h | F3 (F4 for the combination) |
| **F6** speed | R2's weights; real cards | identical; **≥ 2.6× on four cards** for the merged stars' layout | 1 h + 3–4 h rental | F3 |
| **C1** cosmology | periodic halo; the state gathered for the spectrum | the `gf33` run file on 1–4 cards: identical; 512³ on several cards for 20 steps within `check`'s memory | 1–1.5 h | V1 |
| **O1** out-of-core by block | R1 first. Pays: blocks in `tiers.rs`, for vacuum, boson stars, stars, cosmology. Does not: whole boxes for vacuum trees only | GR34's three plans: identical; bytes within 2 % of `check` | 0.5 h, then 2–3 h | V1; F2 for stars |

C1 needs nothing of the F items; it may come first if a cosmology run is wanted.

### After 1.0

| Item | Work | Test, pass mark | Agent time | Needs |
|---|---|---|---|---|
| **G1** GH, sGB, superradiance in blocks | their grids on V1's lists; excision's sources as lists | GH1–GH4, SG1–SG2, SR1: identical, with a cut through the excised region | 1.5–2 h | V1; worth it after moving excision |
| **M1** several machines | R3 first; then a network copy, one process per machine, start by `roemer cluster` | 2 processes on one machine, then two machines: identical; ≥ 1.6× | 0.5–1 h, then 3–5 h | V1 |

### Open: no version until a number asks for it

| Item | Decided by | Agent time |
|---|---|---|
| **D1** disk tier | R4 | 1–2 h |
| **H1** horizon finder and waves on the card | after S6, their share of a run's time on four cards is above 15 % | 2–3 h |
| **I1** XCTS and multigrid on the card | an initial-data solve takes more than 10 % of its run | 2–3 h |
| **E1** FLRW exterior on the card | the exterior is shown to isolate a perturbation at a useful size | 0.5 h |

## 4. The uncertain items (D42)

**R1. Does streaming blocks of one large box pay?**
- *Model.* Exchanging at each stage moves the state and two work arrays: 528 bytes per point in, 352 out, four times per step. At 25 GB/s that is 84 ns per point and step for the larger direction, against 90 ns of computing on an RTX 4090 (22.5 ns × 4) and 21 ns on an H100.
  A 12-point halo and a whole step per visit moves 176 bytes each way (7 ns before the halo) but computes 1.5–1.7 times as much. So 1–2× the in-core time on a 4090 in either form, and more than 4× on an H100 stage by stage.
- *Cheapest experiment.* Our own card, 30 minutes: 27 blocks of 64³ from pinned memory in both forms, copies overlapped.
- *Number that decides.* At most **2.0×** the in-core time per point on the RTX 4090. The better form is built.
- *Stop.* After this one measurement. Above 2.0×: whole boxes only, and the guide recommends several cards for a box that does not fit.

**R2. How uneven is the work of stars?**
- *Question.* Do blocks with equal numbers of points take equal time, when recovery and M1 iterate more in the star?
- *Cheapest experiment.* After F1 (F5 for M1): one timed coarse step per block, from existing checkpoints of the benchmark merger, before and after the merger, on our own card.
- *Number that decides.* The slowest card's time over the mean, for four cards with equal points. Up to **1.10**: static assignment. Above: weights from the measured time of the last coarse step, re-cut at coarse steps. Results do not change, since they do not depend on the assignment.
- *Stop.* If measured weights still leave more than 1.25, halve the block size once (32); if that fails, publish the lower speed-up.

**R3. Do several machines pay?**
- *Changed by D60 (22 December 2026):* the network copy is built in 0.15 whatever this measurement says, for two computers with one card each. The numbers below still tell when it saves time; the 1.6× mark no longer decides whether it is built.
- *Model.* Two machines with four cards each, one merged box cut in the middle: 3 layers × n² × 22 fields each way at every stage. 22.5 and 5.2 ns per point; bandwidth only, latency extra.

| Box | Stage on 8 × RTX 4090 | on 8 × H100 | Halo each way | 1 Gb/s | 10 Gb/s | 25 Gb/s | 100 Gb/s |
|---|---|---|---|---|---|---|---|
| 97³ | 2.6 ms | 0.6 ms | 5.0 MB | 40 ms | 4.0 ms | 1.6 ms | 0.4 ms |
| 193³ | 20 ms | 4.7 ms | 20 MB | 157 ms | 16 ms | 6.3 ms | 1.6 ms |
| 289³ | 68 ms | 16 ms | 44 MB | 353 ms | 35 ms | 14 ms | 3.5 ms |
| 385³ | 160 ms | 37 ms | 78 MB | 626 ms | 63 ms | 25 ms | 6.3 ms |

- An ordinary home or office network (1 Gb/s) never pays. 10 Gb/s hides behind the computing from about 193³ on RTX 4090s, 25 Gb/s with a margin; H100s want 100 Gb/s. Eight cards in one machine cover 193³ and most of 289³, so the need starts beyond that.
- *Needed.* One process per machine; a copy through host memory over the network behind the same interface; the same recursion on each, kept in step by the messages; checkpoints written by one; every machine the same operating system and mathematics library
  (initial data solved once and sent; vacuum steps use only + − × ÷ and √).
- *Cheapest experiment.* Free: two processes on our own machine, the copy through a socket limited to 10, 25 and 100 Gb/s, V1's merged 193³ segment.
- *Numbers that decide.* Time per stage not hidden by computing: at most **20 %** at 193³ with 25 Gb/s. Then one rental of two machines, price asked first: **≥ 1.6×** one machine.
- *Stop.* If either mark is missed, or while no planned run needs more than eight cards. `roemer cluster` stays the answer for several machines.

**R4. Is a disk tier needed?**
- *Known.* `roemer check` estimates 9.0 GB written back per coarse step at a 20 GB budget and 1178 GB at 16 GB (guide, `gpu.md`). With about 1200 coarse steps [model: t = 9800, spacing 32, factor 0.25] that is 11 TB or 1.4 PB per run. The first is bearable for a disk; the second wears one out.
- *Cheapest experiment.* None on hardware: `roemer check` on the next run that exceeds the machine's memory.
- *Number that decides.* A planned run needs more than 128 GB of host memory **and** its plan writes less than 20 TB.
- *Stop.* Until such a run exists, nothing is built.

**Order of operations.** No global sum or FFT enters any step of any evolver, so no tolerance is needed for an evolution. For sums in measurements and solvers the rule is a **fixed order**: partial sums by index, added in one order on the processor (as `poisson::dot`).
A stated tolerance would be used only where a library (an FFT spread over cards) fixes its own order; then the mark is 10⁻¹² of the largest value, on the output only, never fed back into the state. Nothing here needs that.

## 5. Questions for the Author

1. **A1:** may the suite run on our RX 9070 XT at the second site (free, one night), rather than on a rented card? Until it has run, the table lists AMD as "planned" for nearly every row.
2. **Version of V1:** 0.14 or 0.15? Proposed: 0.15, so that 0.14 does not wait for rentals; it moves forward if ready.
3. **After neutron stars, cosmology or magnetic fields first?** Proposed: magnetic fields and neutrinos, as the failed merger comparison needs its finer runs (72–158 GB).
