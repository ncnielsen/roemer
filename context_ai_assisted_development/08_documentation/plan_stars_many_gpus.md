<!-- 23 December 2026. Written from reading the code; nothing built or run. -->
# Stars (F1-F6) and cosmology (C1) in blocks on several cards: design

State read: main tree at 3c4a095; worktree `multigpu` at 3c450bb plus the other helper's uncommitted work (`multi/link.rs`, `multi/here.rs`, `device.rs`, `emulate*`, `hip.rs`, `multi/mod.rs`). Nothing was built, run or changed. All fluid files are byte-identical in both trees; only `cosmology.rs` differs. Paths without a root are in the repository; `multi/…` means `gpu/src/multi/…`. **[NV]** = not verified.

## 0. The main points

1. A star step is **three stages** (TVD RK3, `gpu/src/fluid_tree.rs:1763-1880`), not four. Only the 22 Z4c fields travel. The 11 stress-energy fields are recomputed in every stage and used only at the point itself.
2. A plain star with MC sends **less** per box step than vacuum: 1824 B per point of a cut plane, against 2112 B.
3. The recovery is **repeated in the halo cells**, not sent. The old q is the pressure's first guess (`fluid_cells.cu:177-186`), so every recovery launch must also run on every halo cell, or the next one starts from another guess.
4. **Cuts must lie at even cell indices.** The eight children of a parent cell, the four fine faces of a coarse face, the fall-back groups and the two child edges of A then each lie in one block.
5. Sibling boxes are independent, leakage included (section 3). `BlockedTree`'s way of stepping all siblings at once can stay.
6. Three sums do not survive an arbitrary cut: the rest-mass budget, the outflow through level 0, and M1's boundary budget. Proposed: **stars are cut along x and y only**, and the outer faces are gathered.
7. The network code needs no change. Stars use `Mail::new(cards, 1)`, so that a "point" of a `Message` is one value.

**Corrections to `plan_scaling_matrix.md`:** "halo of 4 cells" and "4-point spacetime halo" are too wide. Ghost layers are 2 (MC) or 4, but a face reads only cells p-2..p+1 (MC) or p-3..p+2 (`fluid_cells.cu:324-367`).

## 1. What each block holds and exchanges

**Ownership.** A block owns points [lo, hi). It owns the cells with the same indices, clipped to nc = n-1 (cell p has point p as its low corner). A and Φ̃ sit on the point lattice (`mhd.cu:12-14`) and are owned by lattice index, so no edge has two owners. A face between two blocks is computed by both, from equal inputs in equal order, so fluxes are never sent.

**Halos per cut**

| Quantity | Values | MC, below/above | WENO-Z, MP5, PPM, below/above | When |
|---|---|---|---|---|
| Z4c at points | 22 | 3 / 3 | 3 / 4 (4th layer: χ, γ̃, α only, 8 values) | after every stage |
| u at cells | 5 | 2 / 2 | 3 / 3 | after every stage |
| D Y_e | 1 | 2 / 2 | 3 / 3 | with u |
| A, Φ̃ at the lattice | 4 | 3 / 3 | 3 / 4 | after every stage |
| M1 radiation | 15 | 2 / 2 | 2 / 2 | start, half step, end of `m1_box` |
| optical depths | 6 | 1 / 1 | 1 / 1 | before each sweep (default 1 per step) |
| q, Y_e, ln T | 5+2 | as u | as u | only after upload or a move |

All halos need the block's edges (two axes); vacuum's lists already contain edges and corners.

**Why these widths**
- `fc_vertex` takes fourth-order derivatives, reach 2 (`fluid_cells.cu:56-85`). `fc_metric` averages 8 corners (`:89-115`). Derivatives are used only in own cells, so own corners up to hi, plus 2, give 3 layers.
- The recovery in halo cells needs only γ, √γ and α at their corners. The highest halo cell is hi+1 (MC) or hi+2, so its corner is hi+2 or hi+3. That is the reason for the 4th layer.
- `mh_emf` reads face data at -3..+2 across (`mhd.cu:816-901`), and `mh_faces` covers ±w across (`:663-666`).
- `m1_faces` reads radiation at p-2..p+1 (`m1.cu:724-756`). Closures and coefficients are recomputed in one halo layer; χ is never sent.
- `lk_sweep` reads the neighbour's τ and κ (`leakage.cu:199-227`). κ is recomputed in one layer.
- `fc_stress_points` averages cells i-1 and i (`fluid_cells.cu:433-449`): one lower halo layer, computed locally.

**Order inside a stage (`rates`, `fluid_tree.rs:1567`)**
1. Metric at corners lo..hi and in the halo cells.
2. Recovery in own and halo cells.
3. Faces lo..hi on each axis, then rates in own cells.
4. Stress in own cells and one layer below, then at own points.
5. Z4c rates and the RK combination.
6. Exchange.

**Exchanges per box step:** 3 without children. The last one also serves the closing recovery and stage 0 of the next step. A box with children needs a 4th, after restriction and refluxing. `fc_update_prim` changes u in atmosphere cells (`fluid_cells.cu:217`) and must run in the halo too.

**Refined boxes**
- Ghost cells come from parent cells pc-1..pc+1, pc = off + c/2 (`fluid_cells.cu:494-560`), at the parent's old and new states. The patch goes from the parent's owners to the child's block, as `Interpolation` does for points.
- With MC prolongation, the fall-back (`fluid_tree.rs:1717-1757`) first needs the metric in the block's own ghost cells, and with a field also their B. So refined levels exchange **twice per stage**: points (22, and A, Φ̃) after the band is filled; then u and D Y_e after ghosts and fall-back.
- **Metric kept across the children.** The last `update_primitives` of a box with children (`:2320`) uses `met` from the end of its own step, before the restriction changed the spacetime. A block keeps `met` or recomputes it from the kept `new` state, never from the restricted one.
- **Ghost cells also need a fill at step start** (`rk3_box:1766`), without the band.

**F4.** `mh_extrapolate` (`mhd.cu:1079-1105`) works along one axis at fixed transverse index, so each block does its part in the same order (layer m, side, axis), if it is at least 8 thick.

**F5.** Leakage and M1 change u and D Y_e in own cells before stage 0, so each needs one more u, D Y_e exchange. `m1_outflow` reads and writes inside one block.

**C1.** `rad_face` reads primitives at p-3..p+3 (`cosmology.cu:103-127`): **26 values, 3 layers, four stages**.
- Primitives are recomputed in the halo.
- Keep the padded index range n+6. The interior [3, n+3) is owned and cut, and halo sources wrap modulo n, so a block may be its own neighbour. This replaces `cosmo_periodic_fill`.
- The lapse coefficients depend on τ only, so a step has no global sum.
- Spectrum and averages stay on the processor, from the gathered state.
- `exterior = "flrw"` stays refused, as on one card today (`cosmology/run.rs:237`).

## 2. Kernels

**Only the address changes:** all kernels of `fluid_cells.cu`, `mhd.cu`, `m1.cu` and `leakage.cu` that work on one box. Today p is both the storage place and the geometry: `fc_atm_rho`, excision radius, "within 2 points of the box's edge", ghost tests. They need the global index c and the box's nc for geometry, the brick for storage, and a launch over a brick. Use the device of `z4c.cu:641-654` (`Stored`, `STORED_*`, switched by `Z4C_BLOCKS`). The arithmetic text stays shared, and the one-card build must stay the same code.

**New:**
- a Z4c stage: rate, then `a*u0 + b*y + c*k` exactly as `fluid_lin` (`fluid.cu:875-880`); stage 0 keeps y = u0 with weight 0
- `fc_reflux` split into "sum of the four fine faces" (child) and "apply" (parent)
- `fc_restrict` split into "mean" (child) and "store" (parent)
- gathering of the level-0 outer-face fluxes
- for C1, the fused stage plus `rv[fluid] = src - div` and the lapse term added **after** the dissipation

**Counters.** Failures, resets (`err[1..5]`) and M1 fall-backs must count own cells only. Zeroed faces count only where cell p is owned.

## 3. Order of every sum

| Sum | Today | In blocks |
|---|---|---|
| Restriction | children d = 0..7 from +0.0, times 0.125 (`fluid_cells.cu:565-579`) | whole in one block (even cuts); send the mean |
| Refluxing | four fine faces (0,0),(0,1),(1,0),(1,1), then `u += sign*(coarse - 0.25*s)/H` (`:585-616`) | child's block sends s; the parent's block holds the coarse register at that face and applies |
| Registers | `fc_acc`, stage by stage | local, unchanged |
| Rest-mass budget | rows over k, planes over j, box over i (`:274-302`, `fluid_tree.rs:1908-1925`) | no cut along z: rows are whole. Collect rows (2 values x 9 paths) on one card, then today's `fc_budget_planes` and loop |
| Outflow through level 0 | rows along a different axis per face (`:306-322`) | gather D flux of the 6 m² faces, 3 stages, level 0 only; today's kernel on one card |
| `m1_left` | one thread: axis, cell, species (`m1.cu:855-878`) | gather 15 fluxes per outer face once per coarse step; same loop |
| First failure | lowest cell of the first launch that failed (`:206-210`) | smallest (launch number, global cell) over the blocks |
| First zeroed face | `max(3*ncells - t)` | same with global t, then maximum over the blocks |
| Budgets of boxes; centre of mass | (level, index) order; on the processor | unchanged, on gathered data |

**Siblings are independent.**
- Boxes whose closed cubes touch are merged (`refinement_tree.rs:112, 543`), and edges lie on parent points, so two siblings are at least one parent cell apart.
- Ghost layers lie inside the box, so active regions are at least 3 (MC) or 5 parent cells apart.
- Patches reach 2 or 3 parent cells outward, refluxing reaches 1.
- So neither the leakage's *live* parent τ (`leak_box`, `fluid_tree.rs:1931`) nor any correction meets a sibling's restriction.
- F2 should assert this distance when a tree is built. Within one child the order stays restriction, then refluxing.

**Cost of cutting only x and y.** 16 blocks are 4 x 4 columns, with more surface than cubes. If F6 shows this matters, z cuts are possible by passing partial row sums from block to block, or by sending only cells with a nonzero path code. A new definition of the sum would change recorded results and is a decision for the Author.

## 4. Reuse of `multi/`

**Unchanged:** `Brick`, `Cuts::{owner, blocks}`, `along_curve`, `LevelPlan::{place, copy}`, `Copy`, `Route`, `Interpolation` (points), `block_fill_band`, `block_new_layer`, `Bricks`, all of `Mail`, `LeftOut`, and the recursion of `BlockedTree` as a pattern.

**Generalise:**

| What | Smallest change |
|---|---|
| `HALO`, `Cuts::stored` (`cuts.rs:9,107`) | halo {below, above} as an argument; vacuum passes 3, 3 |
| `Cuts::in_pieces` (`cuts.rs:74`, `i*n/k`) | rule "even start"; limit of pieces per axis (z: 1 for stars) |
| `model::choose` | respects both rules; constants per physics (F6) |
| `LevelPlan::halos` | takes the halo, and cells clipped to nc; wrap modulo n for C1 |
| `LevelPlan::restriction` | stays for points; one new list for cells |
| `block_pack`, `block_unpack` (`block.cu:49-66`) | the fluid is **cell-major** (`u[p*5+k]`), these assume field-major: pass two strides |
| `Post::send` | split into "pack" and "send", so that several quantities share one opening of the mail |
| `memory::bytes`, `Card::new` | terms and kernel list per physics |

**Interface to the network copy.** Stars use only `Mail::{new, fit, open, send, arrive}` and `Message {from, to, from_slot, to_slot, points}`. With `Mail::new(cards, 1)`, slots and lengths count values. Each quantity gets its own contiguous range of the mail and its own messages in one `send`. No line of `Mail`, `link.rs` or `here.rs` changes. Two things to agree with the other helper: `block_pack`'s arguments, and that `Mail` keeps `nf` as a parameter. Their `Here<T>` may change `&[Card]` arguments; start F1 after that is committed.

## 5. Steps

Pass mark everywhere: **0 values differ**, against `GpuFluidTree` and the processor, by `differing`/`assert_equal` (`gpu/src/fluid_tree/tests.rs:22, 66`). Halos and unused derivatives are filled with NaN, emulated copies run as late as allowed, and GM1-GM9 stay identical. Hours are those of the scaling plan. They are not a new measurement; S1 and S2 took under one hour each.

**F1a, the smallest slice that can fail.** One level, one TOV star coupled to Z4c, MC, two emulated cards, two blocks cut along x; one step, then 20.
- First sub-step: strides in the pack kernels, "pack" separate from "send"; GM1-GM9 identical.
- Compare: u, q, 22 fields, flags.
- Controls that must change values: one u message left out; the 3rd point layer left out; recovery not repeated in the halo.
- 0.75 h of F1's 1-1.5 h.

**F1b.** WENO-Z/HLLC/positivity (3/4 layers); 1-3 cards, two block sizes, shuffled assignment; budget, outflow, failure cell, counters.
- Controls: 4th upper layer left out (NaN must appear); halo cells counted too (counters must differ); a z cut allowed (budget compared in bits; choose a case where it does differ, otherwise it is no control).
- 0.5-0.75 h.

**F2, trees.** Cases of `gpu_refined_tov_…` (:81), `gpu_refluxing_…` (:258), fall-back (:999), schemes (:1123), resets (:1180, :1220), `gpu_rest_mass_budget_…` (:1320).
- Controls: an odd cut (must be refused; forced, must differ); refluxing before restriction; the closing recovery with the restricted metric; fall-back without the point exchange.
- 1.5-2 h.

**F3, moving stars and run files.** Moves and merges as today through the processor (gather, `follow_to`, scatter; `runner.rs:1092`), excision, failure ring, tables, Y_e.
- `refined_tov`, `refined_stars`, `refined_collapse`, `branch_courant`, `failure_snapshot` give the recorded digests on 2 cards; stop on 2, resume on 3, 1 and the processor.
- Control: q not scattered after a move (the guess is wrong).
- `cards.rs:134` then admits refined stars. Still refused by name: `out_of_core` with several cards, and **one-level star runs**, which use the vertex-centred `GpuFluidZ4c`, another code path the scaling plan does not mention.
- 1-1.5 h.

**F4, magnetic field.** Cases :1855, :1888, :1920, :1969, :2019.
- ∇·B at round-off; halo copies of A compared bit by bit with their owners.
- Controls: 4th layer of A left out (higher order); the halo's edges left out.
- 1-1.5 h.

**F5, neutrinos.** Cases :1580, :1617, :1700, :1736, magnetised M1 :2085, frontier :819.
- Controls: half-step radiation not exchanged; u not exchanged after the leakage; `m1_left` summed per block.
- 1-1.5 h.

**F6, speed.** R2: time per block from the merger's checkpoints before and after merging; weights for `choose`; inner cells while borders travel.
- Marks: identical; unevenness per stage at most 1.10 after weighting, 1.25 at worst; **at least 2.6x on four cards**.
- 1 h, and 3-4 h rental.

**C1, cosmology.** `gf31`, `gf32`, then the `gf33` run file on 1-4 cards; stop and resume on another number. Then 512³ for 20 steps within `check`'s memory (real cards).
- Controls: wrap-around copies left out; lapse term added before the dissipation.
- 1-1.5 h. It needs only the vacuum part, and is the easiest to do beside F1.

Sum: 6.5-9.5 h plus rental. Order: F1a, F1b, F2, F3, then F4, F5 and F6; C1 at any time.

## 6. Bytes

**Sent per point of a cut plane, one way** (8 B per value, counted from section 1)

| Case | Per stage | Per box step |
|---|---|---|
| Vacuum, 22 x 3, four stages | 528 B | 2112 B |
| Star, MC | 66+10 values, 608 B | 1824 B |
| Star, higher order, to lower / upper block | 824 / 648 B | 2472 / 1944 B |
| Magnetised star, MC | 704 B | 2112 B |
| Magnetised, higher order, lower / upper | 952 / 744 B | 2856 / 2232 B |
| Star with table and leakage, MC | 624 B | 1872 + 144 = 2016 B |
| Star with table and M1, MC | 624 B | 1872 + 816 = 2688 B |
| Cosmology, 26 x 3, four stages | 624 B | 2496 B |

- The higher-order rows send the full 8-value 4th layer and nothing more of it.
- A box with children adds one exchange (one "per stage" entry).
- A periodic box cut in two has two interfaces.
- Not included: patches from the parent, restriction, refluxing.
- Example: a plane of 200² points, MC star: 73 MB per box step each way, against 84 MB for vacuum.

**Held per point on one card today** (from `residency.rs:98-140`)

| Case | With children | Without |
|---|---|---|
| Vacuum tree | 1240 B | [NV] |
| Star coupled to Z4c, refluxing | 2768 B | 2040 B |
| + table | +104 B | +64 B |
| + magnetic field | +248 B | +184 B |
| + M1 | +1104 B | +504 B |
| + leakage | +96 B | +96 B |
| Cosmology (per padded point) | 872 B | |

Shared work arrays per cell of the largest box: 644 B; table +32, field +280, M1 +1056, leakage +48. In blocks they are needed once per card, for its largest block. The 11 source fields can go from the kept states.

## 7. Risks and open questions

**Would break identity if overlooked**
1. Halo q not following every recovery (section 0, point 3).
2. The metric kept across the children (section 1).
3. Budget rows, outflow rows, `m1_left` (section 3).
4. Geometry computed from a block's own index instead of the box's.
5. **Failures.** One card stops at the first failing box in depth-first order. With siblings at once, report the depth-first first one. The state in the snapshot after a failed step can then differ, because other boxes have gone further.
6. Integer limits: `3*ncells` and p are 32-bit in the flags, so nc must stay below about 894 per **box**, not per block. Refuse larger boxes until widened.

**Open, for the Author**
- Are x and y cuts enough, or is a new definition of the budget's sum wanted?
- Must a failure snapshot on several cards equal the one-card snapshot, or is naming the same cell enough?
- Are one-level star runs wanted on several cards at all? A one-box `FluidTree` is a different discretisation.

**Other risks**
- `check_flag` reads the card after every box recovery (`fluid_tree.rs:1529`): one stall per block. Read once per level and stage.
- Mixed cards: transcendental functions are the code's own (`eos.cu:52-81`), but `sqrt`, `fmin/fmax` and rounding on AMD are unproved for tree kernels. Stars on trees have no AMD log in the plan's list.

**Not verified:** any speed; the contents of the golden star cases beyond their names; whether every magnetised or M1 test keeps its meaning at block sizes of 8; the bodies of `multi/tests.rs`; that `FluidTree` places every initial box on parent points (hence the assertion in F2).

## 8. Choices made for the start (23 December; the Author can change them)

- **Cuts along x and y only** for stars; the definition of the budget's sum stays, so recorded results stay.
- **A failure** on several cards names the same first cell as one card; the snapshot itself may differ, and the guide says so.
- **One-level star runs** are refused on several cards, with a message that names refined grids.
- **Order:** C1 first (it needs only the vacuum part), F1 when the network code's change of the card lists is committed.

## 9. C1: design followed and pass marks, fixed before the code (23 December)

**Scope.** A cosmological run (radiation fluid, cosmological lapse, one periodic box) on several cards of one computer; in emulation only. The periodic vacuum grid of GF31 comes along in the library, not in run files. Not here: the FLRW exterior (refused on the GPU as before), two computers, speed on a real card.

**Design.**
- `multi/periodic.rs`: `BlockedPeriodic`, beside `BlockedTree` and not inside it: one level, no children, no outer band. It uses `Brick`, `Post`, `Mail`, `Card` and the planner as they are. Indices are those of the padded box (n + 6 points per side), of which [3, n + 3) is cut and owned; every block stores 3 more points on all sides.
- **Halos wrap modulo n.** No block is thinner than 3 points, so in each of the 26 directions a block's halo lies in one block, which may be the block itself. Everything (halo lists, traffic, borders) follows from these 26 neighbours. The same block can be the neighbour on both sides.
- **A stage:** send the halos (26 values); unpack those from the same card; primitives at the own points and in the halo that is there; the inner piece; wait for the mail; primitives in the halo layers behind the borders; the border pieces. The pieces are S7's (slabs 3 thick on every side where another card lies, now also across the faces of the box).
- **One fused kernel per stage** (`multi/periodic.cu`): the Z4c rates with their dissipation, over them the fluid's flux form, then the lapse term, then the Runge-Kutta update. `cosmology.cu`'s arithmetic moves into functions that both paths call; the one-card kernels keep their text otherwise.
- **Memory per block:** three states (26 values each, with halo), the sum of the rates (26, own points only) and the primitives (4, with halo). The last stage ends in the third state, which changes places with the first instead of being copied back. A separate right-hand side is not kept.
- **Cuts and shares** come from the vacuum model for a box of n points. It does not count the copies across the box's faces, so it may cut a little too finely; this touches speed only, and there is no measurement yet to fit better numbers to.
- The averages and the spectrum stay on the processor, from the gathered state. Checkpoints are the processor's, so any number of cards can go on from them.
- `Backend::cosmology` gets the run file, as its other functions do (Breaking for programs with a GPU backend of their own).

**There is no golden cosmological run yet.** The corpus (`solver/tests/golden`) has vacuum runs and stars only. A case `cosmology` is recorded on the processor first, with the code as it is before this work, and committed on its own.

**Marks.** "Identical" = 0 values differ in any bit, from the processor and from `GpuPeriodic` on one card, after every step. The emulated cards run as late as their events allow unless a random order is named.

| Mark | Test |
|---|---|
| C1-a | GF32's two universes (BSSN without, Z4c with dissipation) and GF31's vacuum grid (three schemes, moving-puncture gauge), 4 steps: identical on 1, 2, 3 and 4 cards; blocks of about 8 and 12 points, whole, and as chosen; in order, reversed and scattered; in pieces and whole; also in 10 random orders. A part of it in the suite, the whole matrix as an ignored test, run once here |
| C1-b, must change values | each alone on 2 cards: (1) the copies across the box's faces left out; (2) the lapse term added before the dissipation; (3) the primitives behind a border not computed again; (4) a message left out; (5) a copy that does not wait for the packing; (6) the wait for the mail left out; (7) the border computed with the inner points; (8) the packing that does not wait for the last copy |
| C1-c | the golden case `cosmology` on 2 emulated cards, blocks of about 8 points: the digests recorded on the processor; both cards have blocks |
| C1-d | the same run stopped on 2 cards, resumed on 3, then 1, then the processor; and from the processor to 2 cards: the recorded digests |
| C1-e | the bytes the emulator counts on each card within **2 %** of what `roemer check --gpus` prints, 1 to 4 cards |
| C1-f | one card as before: GF31, GF32, GF33, GF36 pass; the short tests GM1 to GM9 of the vacuum blocks pass unchanged |
| C1-g | a cosmological run file with `gpus = 2`, `"all"` or `[1]` is accepted; more cards than there are: an error that says how many; the FLRW exterior and a periodic grid of another kind still refused by name; `roemer check --gpus 4` prints the blocks and the bytes per card |
| C1-h | halo lists and pieces checked point by point: every halo point has the periodic image's owner; pieces cover the own points once; no inner point reads a point, or a primitive, of another card |
| Time | the new tests in the suite under 3 minutes with 3 threads |

**Doubt about C1-b (2), written down before the code.** In a cosmological run the Z4c equations leave the lapse alone and the shift is zero, so the rate before the dissipation is exactly 0. Then (0 + dissipation) + lapse term and (0 + lapse term) + dissipation are the same sum, and this control cannot change a value. The mark stays as the design set it and is tested as it stands. In addition the same mistake is tested where the order can matter: the same universe with the 1+log lapse switched on underneath, which is no physical run.

**Left for real cards:** speed; 512³ for 20 steps within `check`'s memory; the events and copies between real streams; the fused kernel on an AMD card (its stack: a large kernel failed there once).

### C1: results (23 December, in emulation on a laptop; no real card)

One mark is missed as it was set: C1-b (2). The others are met.

| Mark | Found |
|---|---|
| C1-a | GM10, the whole matrix: 630 runs of 4 steps, 0 values differ in each (11 minutes, one processor thread) |
| C1-b (1), (3) to (8) | GM11, 2 cards, 2 steps, of 212 992 values: wrap-around copies left out 212 992 differ; primitives behind a border not computed again 188 416; a message left out 188 412; no wait for the packing 188 411; no wait for the mail 188 412; border with the inner points 212 992; no wait for the last copy 188 129 |
| **C1-b (2)** | **missed:** with the lapse term before the dissipation **0 values differ** in a cosmological run, for the reason written down before the code. With the 1+log lapse underneath (no physical run) the same mistake changes 8 421 values, and without the mistake 0 differ. So the order is right, but no cosmological run can show it |
| C1-c | the recorded digests on 2 cards |
| C1-d | 2 cards, 3, 1, processor, five steps each and then to the end; and processor, 2 cards: the recorded digests |
| C1-e | equal to the estimate (0.000 %) for 48³ on 1 to 4 cards, chosen cuts and blocks of about 16 |
| C1-f | GF31, GF32, GF33, GF36 pass, 0 values differ. GM1 to GM9's short tests: 0 values differ. One other test of the vacuum blocks failed in that run beside other programs: the processor's part of a move took 0.235 s (mark S6-a: 0.2 s). Alone, twice, it passes with at most 0.099 s; S7-e had met the same |
| C1-g | accepted and refused as set; `roemer check --gpus 4` prints blocks and memory |
| C1-h | every point as set, boxes of 12 to 97 points |
| Time | the new tests with GF31 to GF36: 33 s with 3 threads |

**The papers' 512³** by `check`'s estimate: 120.2 GB on one card, 31.1 GB per card on four, 21.3 on six, 15.8 on eight. The processor's memory is the next limit: `check` asks for 251 GB, since the whole state, its observers and the start lie there. Spreading the cards does not change that.

**Not tested:** everything under "Left for real cards"; cards of different speeds; the AMD build compiles in Rust, its kernels have not been compiled by hipRTC. The one-card kernel `cosmo_rhs` now calls shared functions: same values in emulation, its speed on a card not measured again.

**Joined with the measured planner (`plan_multi_gpu.md`, 4o; 23 December).** The cards of a cosmological run are measured at its start with its own kernels and 26 fields, `[device] machine` gives numbers instead, and the planner chooses the cuts (still without the copies across the box's faces). A plan whose bytes do not fit a card is refused before anything is allocated. A second computer is refused by name. The tests of values and bytes are given equal cards.
Its kernels in blocks now compile for gfx1201 with AMD's run-time compiler, no function left separate (`kernel_programs`, 19 kernels, largest stack 4096 bytes); they have not run on a card.

## 10. F1: design followed and pass marks, fixed before the code (23 December)

**Scope.** A star of the cell-centred fluid (`FluidTree`) with one level, one box, coupled to Z4c, in blocks on several cards of one computer; in emulation only. In the library, not in run files: a run file with a star on one level is evolved by another code (`GpuFluidZ4c`), and stars on refinement trees come with F2 and F3, so `gpus` stays refused for both, by name. Also refused by name in `BlockedFluidTree`: more than one level (F2), a fixed spacetime (F2), tables (F3), magnetic fields (F4), neutrinos (F5).

**Design.**
- **First sub-step:** `block_pack` and `block_unpack` take two strides, so the values of a point may lie one after another (the fluid) or one field after another (the spacetime); `Post::pack` apart from `Mail::send`; several quantities share one opening of the mail (`Parcel`: each has its own range of it). Vacuum and cosmology call the same functions with the strides they had.
- **Second:** `multi/star.rs`: `BlockedFluidTree`. Cuts along x and y at even indices; a block owns points [lo, hi) and the cells with the same indices. Halos: 3 points and 2 cells (MC), or 3 points below, 4 above, and 3 cells (WENO-Z, MP5, PPM); of the 4th layer of points only χ, γ̃ and α.
- **Kernels:** `fluid_cells.cu` stays one text. Where a kernel turns a cell's index into a place, macros do it, switched by `FLUID_BLOCKS`, as `Z4C_BLOCKS` does in `z4c.cu`; without the switch the preprocessed one-card kernels are what they were, but for the names of functions' arguments. The Z4c stage is new (`multi/star.cu`): the rates of `z4c.cu`, then `fluid_lin`'s sum.
- **A stage:** every block: metric, recovery (own cells and halo), faces, rates, stress-energy, Z4c stage, the fluid's sum; then one exchange of u and the spacetime. Nothing is computed while the borders travel (F6).
- **Memory per block:** three states of the spacetime and of the fluid, which change places instead of being copied; q; the cells' metric. Work arrays once per card, for its largest block.
- **Sums:** the budget's rows are whole in one block (no cut along z); planes and the box are summed on the processor, in the one-card order. The outflow's faces are gathered on the processor, which sums them with the processor's own functions.
- **A failure:** each recovery launch of a step has its own flags on every card; the lowest cell of the first launch that failed on any card is named, as on one card.

**Marks.** "Identical" = 0 values differ in any bit, from `GpuFluidTree` on one card and from the processor, after every step: the spacetime, u, q; and the budget with the outflow (as text of its bits), the counts of resets, the excision's flag. Halos and unused derivatives are NaN in emulation until they are filled; copies run as late as the events allow.

| Mark | Test |
|---|---|
| F1-0 | the strides alone: the short tests GM1 to GM9, GM10 and GM11 as before, 0 values differ |
| F1-a | a TOV star, MC, coupled to Z4c, 25 points: 2 cards, two blocks cut along x: identical after 1 step and after 20 |
| F1-b | the same with WENO-Z, HLLC, the positivity limiter and an atmosphere profile, a boosted star; NewRad and plain radiative outer boundary; 1, 2 and 3 cards; blocks of about 8 and 12 cells, whole, and as chosen; in order, reversed, scattered: identical. MP5 and PPM once each on 2 cards. 5 random orders of the emulated streams |
| F1-c, interventions | a star on one level with cells that make the paths act (τ < 0, failures below `reset_below` and `cold_below`, a capped momentum, excision, a strong-field reset, a zeroed face, inflow), several of them beside a cut: identical, each of these counts above 0 |
| F1-d, failure | cells that cannot be recovered in two blocks, and in different stages: the same error text as one card, whatever the assignment |
| F1-e, must change values | each alone on 2 cards: (1) a message of u left out; (2) the third layer of points left out; (3) the recovery not repeated in the halo; (4) the 4th upper layer left out with WENO-Z: NaN must appear; (5) halo cells counted too: the counters must differ; (6) a cut along z: the budget must differ in bits, in a case where the state does not; (7) no wait for the packing, (8) no wait for the mail, (9) no wait for the last copy |
| F1-f | one card as before: the tests of `gpu/src/fluid_tree/tests.rs` that run in the suite pass unchanged |
| F1-g | point by point: every halo cell and point has its owner's value, once; the starts are even, no block is thinner than 8 points; no cut along z |
| Time | the new tests in the suite under 3 minutes with 2 threads |

**Doubts written down before the code.** F1-e (3): the pressure's first guess and the final pressure of a converged recovery may agree to the last bit in many cells, but without it the halo keeps the q of the start of the step, so values must differ. F1-e (6) needs a row with several cells whose D the recovery changes on both sides of the cut; the case is chosen for that.

### F1: results (23 December, in emulation on a laptop; no real card)

One mark is missed: a part of F1-e (4).

| Mark | Found |
|---|---|
| F1-0 | 31 tests pass, 0 values differ. One wall-clock test failed on the busy laptop; it passes on a quiet machine |
| F1-a, F1-b | 0 values differ, the whole matrix too |
| F1-c | 0 values differ, budgets, counts and flag identical |
| F1-d | the same error text |
| F1-e (1) to (3), (5) to (9) | each is noticed: values, counts or budget differ, or the run stops. (6) changes the budget's bits and no value of the state, as wanted |
| **F1-e (4)** | **missed in one part:** without the 4th upper layer 167 278 values differ, but **no NaN appears**. A cell whose metric is NaN keeps its old primitives, so the NaN of the halo is not carried on |
| F1-f | see F2-0: run once, on the code of F3 |
| F1-g | as set |
| Time | not measured alone; see F2 |

## 11. F2: design followed and pass marks, fixed before the code (23 December)

**Scope.** `BlockedFluidTree` on any number of levels with any number of boxes, coupled to Z4c or on a fixed spacetime; in emulation, in the library. Boxes do not move while they are in blocks (F3). Refused by name as before: tables (F3), magnetic fields (F4), neutrinos (F5).

**Design.**
- All boxes of a level step together, as in `BlockedTree`; each level is spread over every card.
- **A level's step** (box (l, i) of `advance`): the parent's state before its step to the children's patches (22 fields at the points of the band's stencils, u at the cells pc-1 .. pc+1 of the ghost cells); on a refined level the ghost cells at the start of the step; three stages, each followed by the exchange of the spacetime, then ghost cells, then the exchange of u; the end-of-step recovery; the state after the step to the patches; the finer level's two steps; restriction and refluxing; one exchange; the closing recovery.
- **Order of the exchanges on a refined level:** the spacetime first, with the band filled, because the fall-back of the MC prolongation needs the metric in the block's own ghost cells; then u with its ghost cells. The fall-back's groups of eight children lie in one block (even cuts).
- **Restriction and refluxing:** the child's block forms the mean of the eight children and the sum of the four fine faces; the parent's block stores the one and applies the other with its own coarse register. When a run is built, all parent cells written by any child are listed and must be different ones: this is the check that siblings are independent (section 3).
- **The closing recovery** uses the cells' metric from the end of the box's own step.
- **A failure:** every box's recovery launches have their own flags. The coarse step is finished, then the failure that one card meets first is reported: boxes are compared in the order of its depth-first step. The state after a failure is not one card's (section 8).
- **Budget:** per box, added up in the order of its steps, then in (level, index) order.

**A control of section 5 that cannot work, seen before the code.** "Refluxing before restriction" changes nothing: restriction writes the parent cells under the child's active cells, refluxing those outside its faces, and neither reads what the other writes. It is replaced by two others, F2-e (3) and (4).

**Marks.** "Identical" as in section 10, now for every box, with the time histories.

| Mark | Test |
|---|---|
| F2-0 | F1's tests pass unchanged; the one-card tests of `fluid_tree` pass unchanged |
| F2-a | the TOV star of GF6 on three levels: coupled with minmod and with MC prolongation, and on its fixed spacetime; 3 steps; 2 cards, one cut per box: identical |
| F2-b | the boosted star, WENO-Z, HLLC, positivity, MC prolongation, two boxes on the finest level; 1, 2 and 3 cards; blocks of about 8 and 12, whole, as chosen; the three assignments; 5 random orders of the emulated streams: identical |
| F2-c | GF8's blob across a box edge, refluxing on and off: identical, and with refluxing the totals of D, S_x, S_y and τ drift as on one card |
| F2-d | GF16's covered cell, GF17's strong-field cells and GF22's budget scenario (all nine paths act, zeroed faces above 0): identical, counts and budget included |
| F2-e, must change values | on 2 cards, each alone: (1) the ghost cells of u not sent after they are filled; (2) the fall-back with the metric before the exchange of the points; (3) a message of the refluxing left out; (4) a message of the restricted fluid left out; (5) the closing recovery with the metric of the restricted spacetime; (6) the parent's states before and after its step taken for each other in the ghost cells; (7) an odd cut, forced: the fall-back or the refluxing must differ or stop |
| F2-f, failure | cells that cannot be recovered in two sibling boxes, the first box's in its second half step, the second's in its first: the same error text as one card, which names the first box |
| F2-g | an odd cut and overlapping corrections are refused when the run is built; every patch point and cell comes once, from its owner |
| Time | the new tests in the suite under 3 minutes with 2 threads |

**Doubts written down before the code.** F2-e (2) acts only where a ghost cell falls back, so the case must have such cells; its count is printed. F2-e (5) acts only where the closing recovery depends on the last digits of the metric; it should, since D/√γ enters every recovery. F2-e (7): a cut at an odd cell halves a group of eight children; the design has no code for that, so stopping is accepted.

### F2: results (23 December, in emulation on a laptop; no real card)

| Mark | Found |
|---|---|
| F2-0 | F1's tests pass, 0 values differ. The one-card tests of `fluid_tree`: 8 had passed and none failed when they were stopped, because F3 changed the same kernels; they run with the full suite |
| F2-a, F2-b, F2-d | 0 values differ, budgets and counts identical. GF16's and GF17's cells are on smaller boxes (25 and 33 points, 2 steps) than in those tests |
| F2-c | 0 values differ. The totals drift by at most 2.1e-14 with refluxing, by up to 1.8e-5 without |
| F2-e | each is noticed: ghost cells not sent 1 338 153 values; fall-back with the early metric 3 411 813; kept metric 207 084; the parent's states exchanged 3 377 738; the messages of the refluxing and of the restriction, no fall-back, and the odd cut stop the run |
| F2-f | the same error text, which names box (1, 0). Its failure in the second half step is made with one point of a wild extrinsic curvature: no star, jet or collision that was tried failed there by itself |
| F2-g | as set |
| Time | **missed as measured:** all short tests of F1 and F2 took 338 s with 2 threads, beside other programs (load 9 to 10 on 4 cores) |

**Different from the design.** With MC reconstruction the halo has 3 cells below. Boxes without children take part in the exchange after the finer level too. With MC the exchange of ghost cells changes no value that is used. The number of ghost cells that fall back is not printed, though section 11 says so; that some do is shown by F2-e (2).

## 12. F3: design followed and pass marks, fixed before the code (23 December)

**Scope.** Stars on refinement trees from run files on several cards of one computer, in emulation: moves and merges, excision, the failure ring, tabulated equations of state. Refused by name: `out_of_core` with several cards, one-level star runs, magnetic fields (F4), neutrinos (F5).

**Design.**
- `BlockedFluidTree` becomes a `RefinedFluidStepper`. **A move or merge** goes through the processor as on one card: gather, `follow_to`, then the blocks are planned and made again. The cards' measured speeds and compiled kernels stay. The primitives are uploaded with the state, halos included.
- **Tables:** D Y_e, Y_e and ln T per block. D Y_e travels wherever u does (halos, patches, means, sums of fine faces), as a route of its own. Y_e and ln T are computed in the halo, like q. The new kernels of F2 take the number of values per cell as an argument.
- **The failure ring:** each block's own copies stay on its card. They are put in the order of one card's steps when they are read, and those that one card would not have reached before the failure are left out.
- **A failure stops the step at once** if one card meets no other box between: no box of the failing path has a sibling that is stepped before it. Then the state is the one-card state, and so is the snapshot. Otherwise the step is finished as in F2, and the snapshot may differ (section 8).
- **`roemer check --gpus N`** prints blocks and memory of a star, from the same plans as the run.

**Marks.** "Identical" as in section 10.

| Mark | Test |
|---|---|
| F3-0 | F1's and F2's tests pass unchanged; `golden_gpu`'s star cases as before |
| F3-a | `refined_tov`, `refined_stars`, `refined_collapse`, `branch_courant`, `failure_snapshot` on 2 cards, blocks of about 8: the recorded digests, output and files |
| F3-b | `refined_collapse` in legs: 2 cards, 3, 1, the processor; and the processor, 2 cards: the recorded output digest |
| F3-c | two stars whose boxes move and merge, coupled to Z4c, on 1, 2 and 3 cards: identical after every step, also after the merge |
| F3-d | a hot star with a tabulated equation of state on two levels, minmod and MC prolongation, refluxing: identical, D Y_e, Y_e and ln T included |
| F3-e, must change values | on 2 cards, each alone: (1) the primitives not uploaded after a move (the atmosphere instead); (2) a message of D Y_e left out in the halo; (3) the same among the sums of fine faces |
| F3-f, ring | a run with the ring on that fails in the only box of its finest level: the ring's states and the failed state identical to one card's; with a failing second sibling the same error text |
| F3-g, memory | `check`'s estimate against the bytes the emulator counts, 1 to 3 cards: within 1 % |
| F3-h, refused | the four kinds under "Scope", each by its name, when the run file is read; a refined star is accepted |
| Time | the new library tests under 3 minutes, the golden cases under 10, with 2 threads |

**Doubts written down before the code.** F3-e (1): a converged recovery may forget its first guess; F1-e (3) did not, so values should differ, but only in last digits. F3-e (3) needs matter that crosses the fine box's faces with a Y_e of its own.

### F3: results (23 December, in emulation on a laptop; no real card)

| Mark | Found |
|---|---|
| F3-0 | the 17 short tests of F1 to F3 pass; `golden_gpu`'s star cases (7) pass. The one-card tests and the ignored matrix run with the full suite on another machine |
| F3-a | the recorded digests on 2 cards, for all five |
| F3-b | both: the recorded output digest. `refined_collapse` is stopped after 34, 68 and 102 steps, the last after its horizon has formed; the other way after 104 |
| F3-c | 0 values differ after each of 4 steps on 1, 2 and 3 cards; the boxes merge after the third |
| F3-d | 0 values differ with minmod and with MC, and for a blob with a Y_e of its own across a box's edge |
| F3-e | (1) 955 595 values differ, (2) 4 419 138, (3) 1 888 676 |
| F3-f | the ring's states and the failed state identical to one card's; with a failing second sibling the same error and the same ring |
| F3-g | equal to the estimate (0.000 %) on 1 to 3 cards, coupled, on a fixed spacetime, and with a table; the failure ring is not in the estimate, as on one card |
| F3-h | as set |
| Time | **missed as measured** for the library tests: more than 9 minutes with 2 threads beside other programs, before the table's cases were made shorter (2 and 8 steps instead of 3 and 12); after that 7.6 minutes, at a load of 3. The golden cases: 6.8 minutes, within the mark |

## 13. F4: design followed and pass marks, fixed before the code (23 December)

**Scope.** The magnetic field (`FluidTree::enable_mhd`) on refinement trees and on one level, on several cards of one computer, in emulation: in the library and from run files, with tables, excision, moves, the failure ring and MC prolongation. Refused by name: neutrinos (F5), also with a field.

**Design.**
- **State:** A_x, A_y, A_z and Φ̃ field-major on a block's stored points, three states that change places, as the spacetime. An entry belongs to the block that owns the point of the same index, so no edge has two owners.
- **Halos:** 3 points on all sides; the 4th layer above, of A only, with the higher-order reconstructions: the field of the outermost halo cell needs it. The face fields B̃, the cells' B and the metric at the points are computed in every block, also in the halo, and never sent.
- **Kernels:** `mhd.cu` stays one text. The macros of `fluid_cells.cu` turn an index into a place; the points of a block are one more per axis than its cells. An owned point is a point of an owned cell, or the box's last point beside one. `mh_faces` computes the faces that an owned rate or an owned edge reads. Without the switch the preprocessed one-card kernels stay what they were, but for the names of functions' arguments.
- **A stage:** as in F1, with the electric fields and the gauge after the fluid's rates; then, on level 0, the extrapolation of the outer layers in every block (layer by layer, + sides before − sides, as on one card), then the exchange.
- **Refined levels:** A and Φ̃ of the parent travel to patches before and after its step. The box's inactive entries are filled from them, the points are exchanged, and only then come the ghost cells of the fluid, because their fall-back reads the cells' field. At the start of a step too: also on a fixed spacetime the points are then exchanged. After the children's steps the child's blocks form the means of two edges and the parent's blocks store them. The field is not refluxed, as on one card.
- **Budget:** a magnetised recovery is not counted in the rest-mass budget, as on one card; the outflow is.
- The commit that stops a magnetised run at a metric that is not finite is taken in first.

**Marks.** "Identical" as in section 10, with every entry of A and Φ̃ of every box.

| Mark | Test |
|---|---|
| F4-0 | the short tests of F1 to F3 pass unchanged; the one-card tests of `fluid_tree` pass unchanged |
| F4-a | GF18's magnetised blob across a box's edge (fixed spacetime, MC, HLLE), limits and extrapolation on and off: 2 cards with one cut, 3 cards with blocks of about 8: identical; the largest div B is the one-card number, bit for bit, and at round-off |
| F4-b | GF19's magnetised star on two levels, coupled, PPM: 1, 2 and 3 cards, blocks of about 8 and 12, whole, as chosen, three assignments, 5 random orders of the emulated streams: identical. GF20's strongly magnetised star (WENO-Z with positivity on two levels, MP5 on one): identical |
| F4-c | a moving magnetised star with MC prolongation, so that ghost cells fall back; and two boxes that move and merge with a field: identical after every step |
| F4-d | GF21's star with a table and its blob with a Y_e of its own: identical |
| F4-e, must change values | on 2 cards, each alone: (1) a message of A and Φ̃ left out; (2) the 4th layer of A left out with PPM; (3) the halo's edges (outside the block along two axes) of A left out; (4) the parent's A before and after its step taken for each other; (5) a message of the restricted field left out; (6) on a fixed spacetime no exchange after the fill at the start of a step |
| F4-f, run file | GR24's run (magnetised, following, with its observer): straight on 2 cards, and stopped there and resumed on 3 and then on the processor: output equal to the processor's |
| F4-g, failure | a cell that cannot be recovered, and a metric that is not finite inside the excised sphere: the same error text as one card, whatever the assignment |
| F4-h, memory | `check`'s estimate against the bytes the emulator counts, 1 to 3 cards: within 1 % |
| F4-i, refused | a magnetised star is accepted, on trees and on one level; neutrinos are refused by name |
| Time | the new library tests under 3 minutes with 2 threads; the machine's load is recorded with the number |

**Doubts written down before the code.** F4-e (6): the ghost entries of A at the start of a step are filled from the same patches as at the end of the step before, unless the parent was corrected in between or its next step has begun. So the case must take more than one step. F4-e (4) needs a field that changes at the box's edge during a step: the blob, not the star at rest.

### F4: results (23 December, in emulation on a laptop; no real card)

| Mark | Found |
|---|---|
| F4-0 | the preprocessed one-card kernels differ only in terms that are always true, in brackets and in where a stride is computed. The one-card tests run with the full suite on another machine |
| F4-a | 0 values differ, with the limits and the extrapolation and without; the largest div B is 8.2e-16 beside a largest B of 0.25, the same bits as on one card |
| F4-b | 0 values differ on 1, 2 and 3 cards and in 5 random orders; the strong field: 0 values differ (WENO-Z with positivity on two levels, MP5 on one). The ignored matrix runs on another machine |
| F4-c | 0 values differ after every step, with MC prolongation and its fall-back, and for two boxes that merge |
| F4-d | 0 values differ for the star with a table and for the blob with a Y_e of its own |
| F4-e | all six are noticed. (1), (3) and (5) stop the run with a failed recovery; (2) changes 417 491 values, (4) 171 755, (6) 140 814; with the cells' field compared too (since F4-f): 468 272, 218 989 and 181 383 |
| F4-f | **found a fault first:** the state copied back had not the cells' field, which the `magnetic` observer reads; the comparisons of states did not look at it and now do. With that mended the output on 2 cards, and on 2, 3 and the processor in turn, is the processor's |
| F4-g | both texts are one card's, for three assignments |
| F4-h | equal to the estimate (0.000 %) on 1 to 3 cards |
| F4-i | as set |
| Time | **missed as measured**: 4.9 minutes for the six new and changed tests with 2 threads, at a load of about 4 (in two parts, 175 s and 122 s) |

## 14. F5: design and pass marks for neutrinos, fixed before the code (23 December)

**Scope.** The leakage (`FluidTree::enable_leakage`) and the M1 transport (`FluidTree::enable_m1`) on refinement trees and on one level, on several cards of one computer, in emulation: in the library and from run files, with and without a magnetic field, with moves, excision and the failure ring. After this no star on a refinement tree is refused but with `out_of_core`.

**Design.**
- **State:** per block the optical depths (6 values per cell, two buffers), the radiation (15 values: the state and that of the half step) and χ (3 values). The closures, the coefficients and the opacities are computed in the halo too and never sent.
- **Leakage, before a step's first stage:** the ghost cells' depths from a patch of the parent's, one layer of depths from the neighbours before each sweep, the opacities in the stored cells, the sweep and the sources in the block's own cells. One card reads the parent's depths while siblings may already have restricted theirs into them. Boxes of a level do not overlap (`mesh::refinement_tree`), so none of the cells a box reads can have been changed; the plan of the blocks checks this and refuses otherwise.
- **M1:** two layers of radiation at the start, at the half step and at the end. The outer boundary copies the nearest active cell, which must lie in the same block; the plan checks this too.
- **The fluid:** both sources change u and D Y_e in a block's own cells. On level 0 they are sent once more before the first stage; on refined levels the filling at the start of the step sends them already.
- **Between levels:** the parent's depths and its radiation before the step travel to the patches after the parent's leakage and before its M1 step, u and D Y_e after both, the radiation after the step with the rest. The means of the depths, the radiation and χ and the face sums of the radiation go back with the fluid's.
- **What is summed:** what leaves through the outer boundary (`m1_left`) comes from the blocks as the 15 fluxes of each outer face, once per coarse step, and is added on the processor in the one-card order. Fall-backs and failures are counted by a cell's owner.

**Marks.** "Identical" as in sections 10 and 13, with every depth, radiation value, χ, the boundary's budget and the counts of fall-backs.

| Mark | Test |
|---|---|
| F5-0 | the short tests of F1 to F4 pass unchanged; the one-card tests of `fluid_tree`, `leakage` and `m1` pass unchanged |
| F5-a, leakage | GF23's and GR26's hot star on one and on two levels, coupled and on a fixed spacetime (there with MC): 2 cards with the chosen cuts, 3 cards with blocks of about 8: identical after each step |
| F5-b, M1 | GF25's and GR27's hot star the same way, from no radiation and from equilibrium, both closures: identical |
| F5-c, together | the magnetised star with M1, and one with leakage, on two levels: identical, also in 3 random orders of the emulated streams |
| F5-d, moves | two hot stars with M1 whose boxes merge: identical after every step |
| F5-e, must change values | on 2 cards, each alone: (1) the depths not sent between sweeps; (2) the radiation of the half step not sent; (3) u and D Y_e not sent after the sources of level 0; (4) a message of the restricted radiation left out; (5) a message of the radiation's face sums left out; (6) the parent's radiation before and after its step taken for each other; (7) `m1_left` added per block instead of face by face |
| F5-f, run files | a run file with leakage and one with M1 and a field, both with a table: straight on 2 cards, and stopped there and resumed on 3 and then on the processor: output equal to the processor's |
| F5-g, memory | `check`'s estimate against the bytes the emulator counts, 1 to 3 cards: within 1 % |
| F5-h, refused | stars with neutrinos are accepted; `out_of_core` is refused by name; two boxes that read each other's restricted depths are refused |
| Time | the new library tests under 4 minutes with 2 threads; the machine's load is recorded with the number |

**Doubts written down before the code.** F5-e (7) changes only the order of a sum: it may give the same bits by chance on one case, so it is judged after several steps. F5-e (5) needs radiation that streams through the fine box's boundary within the steps taken. In F5-d the merging boxes may hold little radiation at the start; equilibrium at the start makes it large enough.

### F5: results (23 December, in emulation on a laptop; no real card)

| Mark | Found |
|---|---|
| F5-0 | the 25 short tests of F1 to F5 on this code pass (2427 s with 2 threads, at a load of 8 to 16); the preprocessed one-card kernels differ only in terms that are always true, in brackets and in where a cell's coordinates or place are computed. The one-card tests run with the full suite on another machine |
| F5-a | 0 values differ on 2 and 3 cards: one level coupled with 2 sweeps, two levels coupled with 1, two levels on a fixed spacetime with MC and 2 sweeps. The depths start from 30 sweeps, not converged, so that they go on changing |
| F5-b | 0 values differ on 2 and 3 cards: one level (Minerbo from equilibrium, coupled; Eddington from no radiation, fixed), two levels (Minerbo from no radiation, coupled; from equilibrium, fixed with MC) |
| F5-c | 0 values differ on 2 cards and in one random order on 3, for leakage and for M1; the other two orders belong to the ignored test |
| F5-d | 0 values differ after each of 4 steps, through the merge |
| F5-e | all seven are noticed: (1) 499 156 values, (2) 1 977 213, (3) 695 331, (4) 1 047 133, (5) 1 078 178, (6) 1 581 868, (7) 15 (the five sums after each of three steps) |
| F5-f | leakage, and M1 with a field: on 2 cards, and on 2, 3 and the processor in turn, the processor's output |
| F5-g | equal to the estimate (0.000 %) on 1 to 3 cards, for leakage and for M1 with a field |
| F5-h | as set; blocks have at least 8 points per side, so the check of the outer boundary fails only with more ghost layers than there are |
| Time | **missed as measured**: the whole set stopped after 23 minutes with 2 threads, at a load of 8 to 10, before its last case. Now one test holds the magnetised star with leakage and with M1, and the rest is the ignored `a_star_with_neutrinos_in_blocks_matches_one_card_every_case` |

### The short tests and the long ones (23 December)

The short tests of F1 to F5 took 2427 s with 2 threads at a load of 8 to 16. The long comparisons now lie in one module and are ignored by default. The short set keeps every one of the 33 deliberate mistakes, every refusal and every failure text; every kernel and message still has a short comparison.

**The long ones run before every merge that touches `gpu/src/multi` or a star's kernels (`fluid.cu`, `fluid_cells.cu`, `mhd.cu`, `leakage.cu`, `m1.cu`, `eos.cu`, `star.cu`, `star_fluid.cu`), and before every release:**

`cargo test --release -p numerical-relativity-gpu --features emulate --lib star::tests::before_a_merge -- --ignored`

Without them these mistakes would not show: one that needs M1 with a field from a run file; one in blocks on one card, or with the chosen cuts, of magnetised, table or neutrino stars; one in MP5 with a strong field, or in a merge with a magnetic field; a missing wait that shows only in another random order. M1 without a field from a run file keeps a short case of two steps.

The short set then took 1433 s with 2 threads at a load of 7 to 10, F6's tests included. The missed time marks of F2 to F5 stay as recorded.

## 15. F6: how uneven the work inside a star is, and shares that follow it: design and pass marks, fixed before the code (23 December)

**Question.** The cuts give every card the same number of points. Cells with matter cost more than the atmosphere: the recovery iterates there, and M1 solves its implicit part. How uneven do the cards become, and is it worth giving a card fewer points where it has more matter?

**Scope.** Counts in emulation, and shares that can follow them, on this branch's own planner; the joined branch's planner takes the shares over when the branches are joined. No speed: an emulated card's seconds say nothing about a real one.

**What is counted.** Per cell and launch: evaluations of the pressure function in the recovery with a field (`mh_pf`), of the enthalpy or pressure in the recovery without, of the closure (`m1_closure_at`), and steps of M1's Newton solve. The kernels name these places with a macro, `WORK(kind)`, which is empty for a real card; the emulator defines it where a test asks for counts. On a card 32 neighbouring threads wait for the slowest of them, so two numbers are kept: the sum over the cells, and the sum over groups of 32 of 32 times the largest. Leakage's sweeps cost the same in every cell; its sources count as cells with matter.

**Layouts.** The two hot stars in boxes that merge (section 14), before and after merging; the boosted star with two boxes on its finest level; the magnetised hot star with M1. Each on 2, 3 and 4 cards with the chosen cuts and with blocks of about 8. These boxes are small (17 to 33 points per side), so one layout has a larger box: the star without neutrinos on 65 points per side, one step.

**Shares.** A block's work is its points plus r times its cells with matter; r is one number per set of equations, set to 0 (today's shares) until a real card has given it. `along_curve` then shares the work instead of the points. The cells with matter are counted on the processor when the boxes are cut, which happens at the start and when boxes move; between those the shares stay, though the matter moves. Memory is checked as before: a card that would be too full gets less.

**Rule for going on, fixed now.** From the counts, for r = 0.5, 1, 2 and 4: the excess of the busiest card's work over the mean, with cuts by points and with cuts by work. If the excess with cuts by points is below 10 % for every layout at r = 1, the shares stay as they are and only the counts are kept. Else the shares are built.

| Mark | Pass |
|---|---|
| F6-0 | without counts the preprocessed text of every changed kernel is the same, token for token |
| F6-a | counting changes no value: 0 differ; the cells whose recovery is counted are the cells above the floor as the processor finds them |
| F6-b | the counts of every layout above, in a table; no limit, the rule above decides |
| F6-c, if built | with shares by work the busiest card's excess is at most half of that by points, or below 10 %, for r = 1 and 4 on 2, 3 and 4 cards, wherever blocks of about 8 allow it; the layouts where they do not are named |
| F6-d, if built | 0 values differ from one card for r = 0, 1 and 10, also when boxes move and merge |
| F6-e, if built | memory equals the estimate (0.000 %) with r = 1 |
| F6-f, if built | r = 0 gives today's cuts and cards, block for block |
| Time | the new short tests under 2 minutes with 2 threads; the machine's load is recorded with the number |
| **Waits for real cards** | r itself, for each set of equations; whether shares by work make a step quicker |

### F6: results (23 December, in emulation on a laptop; no real card)

**Different from the design:** the kernels do not name the places that are counted. The emulator puts the counters into the text where a test asks for them, so no kernel changed at all. Shares by work are kept only where they are better for the busiest card than the even ones.

**How uneven the cells are** (one step; rounds of each loop per point, and in brackets as a card meets them, with every group of 32 threads waiting for its slowest)

| Star | Box | Cells with matter | Recovery | Closure | M1's solve |
|---|---|---|---|---|---|
| no neutrinos | 65³ | 6.6 % | 0.52 (2.08) | | |
| boosted, WENO-Z, 3 levels | 25³, coarsest | 16.8 % | 2.40 (6.30) | | |
| | 33³ | 56.8 % | 28.2 (144) | | |
| | 17³, each of two | 83.4 % | 66.7 (72.9) | | |
| two hot stars, M1, apart | 41³ | 7.6 % | 1.88 (6.83) | 5.52 (19.2) | 0.40 (1.40) |
| | 21³, each of two | 86.4 % | 36.4 (38.8) | 146 (194) | 8.8 (13.4) |
| the same, merged | 41³ | 8.1 % | 1.91 (6.92) | 5.52 (19.2) | 0.40 (1.40) |
| | 37³ | 42.4 % | 16.9 (29.7) | 109 (207) | 7.4 (14.9) |
| hot star, M1 and a field | 25³, coarsest | 44.0 % | 9.2 (15.4) | 40 (61) | 4.6 (7.3) |
| | 25³ | 88.5 % | 30.7 (34.3) | 170 (210) | 13.6 (18.3) |

**How uneven the cards are:** excess of the busiest card's work over the mean, by points and by work, in per cent. On 2 and 4 cards the chosen cuts by points are within 6 % at r = 1 and 4: a cut through a star's middle halves it. The numbers were counted before the choice of the better shares was added, which can only lower them. On 3 cards:

| Star | Cuts | r = 1: by points, by work | r = 4: by points, by work |
|---|---|---|---|
| no neutrinos | chosen | 11, 2 | 34, 1 |
| no neutrinos | about 8 | 1, 1 | 9, 1 |
| boosted, WENO-Z | chosen | 33, 21 | 44, 29 |
| boosted, WENO-Z | about 8 | 6, 6 | 9, 9 |
| two hot stars, M1, apart | chosen | 29, 26 | 36, 34 |
| two hot stars, M1, apart | about 8 | 9, 9 | 12, 9 |
| the same, merged | chosen | 12, 6 | 18, 5 |
| the same, merged | about 8 | 8, 8 | 15, 3 |
| magnetised, M1 | chosen | 6, 6 | 8, 8 |
| magnetised, M1 | about 8 | 5, 5 | 4, 4 |

| Mark | Found |
|---|---|
| F6-0 | no kernel changed |
| F6-a | counting changes 0 values; the counted cells are those with matter |
| F6-b | above; the rule's 10 % is passed on 3 cards, so the shares are built |
| F6-c | met, but for the layouts with too few blocks, which are: the magnetised star on 4 cards with blocks of about 8 (9 blocks on a level; 27 % at r = 1 either way), and the chosen cuts on 3 cards for the boosted star and for the two stars apart (finest boxes of 17 and 21 points per side, at most two pieces per axis) |
| F6-d | 0 values differ for r = 1 and 10, also when the boxes move and merge; r = 0 is what every other test runs |
| F6-e | equal to the estimate (0.000 %) |
| F6-f | the same blocks on the same cards |
| Time | 105 s for the three short tests with 2 threads at a load of 8, after the counts with M1 went to the long tests; all three with them took 256 s at a load of 8 |

**Off until a real card has given r** (`MATTER` in `star.rs` is 0). With M1 a point of a star's box evaluates the closure more than a hundred times per step, so r may be far above 4 there; that is a guess until it is timed. To time: one block full of atmosphere and one full of matter, the same size, for each set of equations. `roemer check` works out the memory with even shares, so it has to know the matter before r may differ from 0. (Solved in section 17, F7-f.)

## 16. The stars joined with the measured planner, cosmology and the AMD preparation (23 December)

Branch `feat/multi-gpu-stars-joined`, from `feat/multi-gpu-all` at b8cca9d7.

- **Shares:** the cards of a star's run are measured at its start as every other run's (`measure.rs`, with the star's own spacetime kernels and 32 fields per point), or `[device] machine` gives the numbers; the log lists them. Only the shares come from them. The cuts of a star are still one block per card, along x and y; the planner's choice of cuts, whole levels on one card and shares by memory are not there for stars. With cards of very different speed a card can stay without a block of a level.
- **`roemer check`** plans stars with the same numbers, lists them, and warns if a card is too small.
- **The mail** has several rooms now. A star's exchanges use the first one, one after the other as before.
- **A second computer** is refused by name for stars. RAM expansion (`ram_expansion`, once `out_of_core`) on several cards too.
- **The tests of values and bytes** are given equal cards: cards that are timed beside other programs get uneven shares, and the first run of the short set showed it (the memory test compared measured shares with even ones and failed; no value differed).
- **The build for NVIDIA cards had never been checked, and failed:** five kernel launches in `star/launch.rs` and `star/stepper.rs` kept an argument borrowed too long or not long enough, which only CUDA's launch builder refused. They are mended, and the launch builders of the emulator and of HIP now keep their arguments borrowed as CUDA's does, so either check finds such a mistake. All three builds compile (`cargo check` without a feature, with `hip`, with `emulate`; none needs a card or a toolkit).

## 17. F7: the cost of matter on a card; design and pass marks, fixed before the measuring program (23 December)

**Question.** How much work is a cell with matter, in units of a point's work (r in section 15)? With r known, `MATTER` in `gpu/src/multi/star.rs` can differ from 0 and the shares follow the matter.

**How well r must be known** (worked out before the marks; test `a_wrong_cost_of_matter_costs_little`, no card needed). Stars of radius 9.6 in boxes of 97³ and 129³ (one star, one off centre, two stars), 2 to 4 cards, chosen cuts and blocks of 24. The shares are cut for a wrong r, the work is counted with the right one. Longer step of the busiest card than with the right r, worst of the 24 layouts:

| right r | shares follow nothing (as now) | r × 0.5 | r × 0.8 | r × 1.25 | r × 2 |
|---|---|---|---|---|---|
| 0.5 | 6.5 % | 2.9 % | 1.4 % | 0.6 % | 3.2 % |
| 1 | 13.8 % | 6.9 % | 3.4 % | 3.9 % | 7.7 % |
| 4 | 32.1 % | 10.3 % | 7.5 % | 9.9 % | 22.0 % |
| 16 | 74.4 % | 12.7 % | 8.9 % | 2.5 % | 11.0 % |
| 64 | 128.5 % | 7.9 % | 2.4 % | 3.7 % | 3.7 % |

So r to a fifth is enough: it costs at most 10 %. More accuracy gains little, since cuts lie at whole points and blocks are whole (r × 0.9 still costs 7.8 % at r = 4).

**Design.** One card, one box in one block, so nothing travels; 65³ and 97³ points. For each of (a) a Γ-law fluid, (b) a fluid with a table, (c) a magnetic field, (d) leakage, (e) M1, three boxes: far from the star (atmosphere only), inside the star (matter in every cell), round the whole star. Every pass uploads the same state, does one step that is not counted and five that are, with the time step of a real run, so all passes do the same work. Five passes, the three boxes in turn. As in `measure.rs`, the smallest time counts and the middle one over the smallest is the scatter. r = (time in the star / time in the atmosphere − 1) / share of cells with matter. The table is the synthetic one of the tests: a large real table may cost more, which this does not show.

**Marks**

| Mark | What must hold |
|---|---|
| F7-a | the program runs in emulation with small boxes (its times there mean nothing) |
| F7-b | on the card, for each set: scatter of every state at most 1.25, and r with the middle time in place of the smallest, on either side, within 20 % (of r, or of 0.25 if r is smaller) |
| F7-c | r at 65³ within 20 % of r at 97³: the card is the limit, not the launches |
| F7-d | r and the share of matter give the time of the box round the whole star within 15 % |
| F7-e | at most 15 minutes in all |

**Memory (F7-f).** `roemer check` goes on working out the bytes with even shares, and that stays right when r is no longer 0: a run takes shares that follow the matter only where their bytes (worked out exactly, as in F6-e) fit every card, at the start and after every move of the boxes, else the even ones. So neither the stars' positions nor an upper bound is needed. A star that does not fit with even shares either is refused before anything is allocated, as other runs are. Mark: with cards whose memory lies between the two, the even shares are taken; with less, the error names the card. (This mark was written together with its code, not before it.)

A set that misses F7-b, F7-c or F7-d keeps r = 0. So does one with r below 0.25, where following the matter saves less than about 6 %.

**Found so far (no real card)**

| Mark | Found |
|---|---|
| F7-a | runs in emulation: 13³ and 17³ in 4.7 minutes, 13³ and 41³ in 9.0 (one thread for the kernels, two tests' worth of load beside it). F7-b to F7-d are missed there for most sets, as expected of times on a busy processor |
| F7-b to F7-e | wait for the card. Making the states takes about 35 s for each set with a table and each size on that processor, for leakage somewhat more with the box (45 s at 41³) |
| F7-f | one star, 49³, 3 cards, r = 10: 110.75 MB on the fullest card with shares that follow the matter, 109.11 MB with even ones; with memory between the two the even ones are taken, with less than either needs the error names the card |

The program (one card, alone on it):

`cargo test --release -p numerical-relativity-gpu --lib star::tests::cost::cost_of_matter -- --ignored --nocapture --test-threads 1`

It prints every timing, a line `RESULT` with r for each set, and the marks missed; if one is missed it ends as failed, and the numbers stand.

**Since 0.18** the test and the shares count the cells of every group of 32 threads with matter, not the cells with matter alone, and each kind of star has its own r: [plan_uneven_work_0.18.md](plan_uneven_work_0.18.md).

## 18. A1 of 0.18: cosmology on two computers; design and criteria, fixed before the code (28 December)

**Scope.** A cosmological run (radiation fluid, cosmological lapse, one periodic box) whose blocks lie on the cards of two computers, as those of black holes can (`plan_multi_gpu.md`, 4k). The periodic vacuum grid comes along in the library, not in run files. Not here: stars (A2), the FLRW exterior (processor only, as before), speed on real cards.

**Design.**
- **One mechanism.** `BlockedPeriodic` takes the link that `BlockedTree` takes: the same greeting, invitation, measuring, orders, tags, slices and signs of life. `Mail` already sends over the cable what goes to a card that is not here, so halos need nothing new. What both kinds of blocks do with the other computer (give an order, say why it failed, end) becomes one trait, with one loop on the second computer that obeys; the functions that only trees had go out.
- **The invitation** names the kernels: those of trees, or those of a periodic box. For the latter it also says whether the cosmological lapse acts and whether the shift is 0, because the second computer times its cards with that. The greeting's hash covers the kernels of the periodic box too.
- **The plan** travels as that of a tree does (`Order::Build` with one level of one box, its cuts and cards); each computer derives the periodic halos and pieces from it. The initial state is cut by the first computer and sent block by block.
- **A step** is one new order: Δτ, the equations' numbers, and for each of the four stages the three coefficients of the lapse and the floor of χ. The first computer works these out and sends them as the kernels take them, so that two mathematics libraries cannot round them differently.
- **The state** comes back with the order that fetches a tree's box (`Order::Give`). Averages, spectrum, output and checkpoints stay on the first computer, so a checkpoint goes on anywhere.
- **The wire format becomes version 3** (invitation, new order), so an older build is refused by name.
- **Before the initial data** the other computer is called, as for black holes, and the memory of all cards and of both processors is compared with what is free. The second needs the cable's buffers only.
- **`roemer check`** plans the box for the cards of both and prints the memory of the cards and of the processors.
- **Bytes** [model]: a box of n points cut once has two interfaces, since it is periodic. Each side sends 2 × 3 × (n + 6)² points of 26 values at each of four stages: 512³ gives 334.9 MB each way and stage. Over a cable of 0.3 GB/s that is 1.1 s a stage.
- **Cuts** are still chosen by the model without the copies across the box's faces. It therefore takes the cable for half as dear as it is. This touches time, never a value.

**Criteria.** "Identical" = 0 values differ in any bit from one card, after every step. Two processes on 127.0.0.1, emulated cards that run as late as their events allow unless a random order is named.

| Criterion | Test |
|---|---|
| U2-a | universes (BSSN without, Z4c with dissipation) and a periodic vacuum grid (CCZ4): identical with 1 + 1, 2 + 1 and 1 + 2 cards, and both computers have blocks; a part in the suite, the whole matrix of C1-a (2 to 4 cards, one or two of them on the second computer) as an ignored test |
| U2-b, must fail | (1) one halo message of a universe's step left out, one sent twice, one bit flipped in its values and one in its header: an error, no result, and neither side is left waiting; (2) the wait for the upload left out, and the wait for the packing left out: values change |
| U2-c | the golden case `cosmology` on two processes: the digests recorded already; both have blocks; the second ends without an error |
| U2-d | the same run stopped and resumed on 1, 2, 1 computers, and on 2, the processor, 2: the recorded digests |
| U2-e | bytes on the wire in a step of a box cut once, each way, equal to the byte: 4 × (2 × 3 × (n + 6)² × 26 × 8 + 32 per slice), and one order from the first. At two sizes, one with more than one slice in a message |
| U2-f | bytes held on the card of each computer equal the estimate of `roemer check` exactly, as C1-e found for one computer |
| U2-g | the second's processor memory (peak resident size without its emulated card's share): under 0.5 GB, and at most 10 % more for 128³ points than for 96³ |
| U2-h | black holes on two computers as before: the short tests of `multi::pair` and `multi::link` and the golden cases of `golden_computers` pass; a vacuum step sends the bytes recorded in 4k (2 300 096 at 33³, 19 872 064 at 97³, an order of 112) |
| U2-i | refused by name, before anything is computed: stars of fluid and a periodic vacuum run file with `computers`; a build of another wire version; a build whose kernels of the periodic box alone differ |
| U2-j | too little memory on the cards of either computer, or for the second's processor, ends a cosmological run before its initial data, and both sides say why; `roemer check` accepts the file and prints blocks, memory of the cards and of the processors |
| U2-k | the second computer killed within a stage: the first ends with an error that names the other, and the last checkpoint goes on on one card to the recorded digest |
| Time | the new tests of the suite under 3 minutes with 2 test threads |

**Left for real computers:** an NVIDIA and an AMD card in one universe (rounding of the fluid's kernels on both), the speed of a step against the prediction, 512³ on two computers, the cable pulled out.

**As built.** `gpu/src/multi/pair.rs` has the trait `Shared` (`BlockedTree` and `BlockedPeriodic`), one invitation, one `join` and one loop `obey` for both; `periodic.rs` keeps only its own cards' blocks and works through the link of its `Mail`. The step of a universe is `Order::StepOfUniverse`. The wire format is version 3. `run_with` calls the other computer for every run that is not of stars.

**Results (28 and 29 December, a laptop, emulated cards only)**

| Criterion | Found |
|---|---|
| U2-a | the part in the suite: met, 0 values differ in eight comparisons with 1 + 1, 2 + 1 and 1 + 2 cards. **The whole matrix has not run** |
| U2-b | met. A message lost, sent twice, or with one bit flipped in its values or its header, in either direction: both sides end with an error after about 2 s. Without the wait for the upload 129 324 of 212 992 values differ, without that for the packing 188 412 |
| U2-c | met |
| U2-d | met |
| U2-e | met: 4 492 928 bytes each way in a step at 24³ and 24 461 056 at 64³ (two slices a message), and an order of 240 bytes and its header of 32 from the first |
| U2-f | missed at first by 24 bytes on each card: the estimate left out the three rooms of the mail that a periodic box does not use, on one computer too. The estimate now counts them; met: 137 339 544 and 128 034 840 bytes, estimated and held |
| U2-g | **missed.** Under 0.5 GB: met, 0.268 GB at 96³ and 0.302 GB at 128³. At most 10 % more: missed, 12.6 %. What grows is the pool of the cable's buffers, which is not yet full at 96³ (measured below). The test keeps the criterion and fails |
| U2-h | met: the short tests of `multi::pair` and `multi::link` and all cases of `golden_computers`; 2 300 096 and 19 872 064 bytes, an order of 112 |
| U2-i | met |
| U2-j | met; `roemer check` was tried by hand on 512³, not in a test |
| U2-k | met without a limit on the time. The three moments of a universe added to `whoever_is_left_ends_within_15_seconds` (each side killed, the cable stopped) have not run |
| Time | met: 77 s with 2 test threads |

A run on several cards of one computer now also ends before its initial data if the processor has too little free memory for the state.

**To run on the larger computer:** the matrix `a_universe_on_two_computers_matches_one_card_whole_matrix`, `whoever_is_left_ends_within_15_seconds` (idle machine), and the suites of all three crates. Of the emulated library suite only `multi::` and `cosmology::` were tried here, and were stopped before their end: most of `multi::star` and the last of `multi::tests` have not run; what ran passed.

**U2-g: what the second's memory consists of (29 December).** The second process reported, after each phase, its resident size, the bytes on its emulated card, and the number of page-locked buffers made (4.19 MB each; 64 at most before one that a card still reads is waited for). Eight blocks, one step and one download, in MB:

| Part | 96³ | 128³ |
|---|---|---|
| program, libraries, thread stacks, connection | 7.7 | 8.0 |
| compiled kernels | 12.6 | 12.6 |
| timing of the card | 1.4 | 1.5 |
| lists of the halo, what is left of them after the build (at their peak, before any buffer exists: 15 and 29) | 3.1 | 7.7 |
| **the cable's buffers** | **205.5** (49) | **268.4** (64) |
| the rest, by subtraction: queues, receipts, less what of the lists was given back since | −5.3 | 5.1 |
| all | 225 | 303 |

- **The cause is the pool**, not the state and not the plan: 63 of the 78 MB. At 96³ a step ends before all 64 buffers have been made; how many are made depends on the moment (0.224 GB here, 0.268 GB on 28 December). At 128³ the pool is full. Above that it is constant until a stage has more slices under way than it holds.
- **Smaller pools**, the same test: with 24 buffers 0.127 GB (96³; 0.128 after the download) and 0.134 GB (128³), 5.5 % more, which would meet the criterion; with 12 it is 0.077 and 0.098 GB, because then more are made than the limit: one is made whenever none is free.
- **Whether a smaller pool slows a step cannot be told here.** The pool is what lets the processor go on giving work to a card that has not yet taken what the cable brought. Emulated steps at 128³ took 17 to 32 s with 64 buffers and 18 to 29 s with 24, beside other work on the same processor: no difference to be seen, and none that would mean anything for a real card. So the 64 buffers stay and **the miss stays**. The test on two real computers can decide: one constant, `BUFFERS` in `gpu/src/multi/link.rs`, 64 against 24, seconds per step at 256³ and 512³.
- **From 256³ to 512³ [scaled from these parts].** A stage sends 85.7 MB each way at 256³ (21 slices) and 334.9 MB at 512³ (80 slices). At 256³ both ways together fit the pool: 22 + about 30 of lists + 268 = 0.32 GB. At 512³ the 80 slices that leave are all under way at once, and up to 80 more arrive: 336 to 671 MB of buffers, 22 MB, and about 115 MB left of the lists: 0.47 to 0.81 GB. The growth is therefore 1.5 to 2.5 times for eight times the points, with the faces of the box. `roemer check` says 0.94 GB at 512³, which covers it. The lists at their peak are about 0.45 GB at 512³, before the buffers exist, so they do not set the maximum.

## 19. A2 of 0.18: neutron stars on two computers; design and criteria, fixed before the code (29 December)

**Scope.** Every run that `BlockedFluidTree` takes on several cards of one computer, with its blocks on the cards of two: stars of fluid on refinement trees or one level of the cell-centred fluid, coupled or on a fixed spacetime, every reconstruction, Γ-law, piecewise polytrope or table, magnetic field, leakage, M1, boxes that move and merge, refluxing, excision, the failure ring, checkpoints. Not here: stars on one level with the vertex-centred fluid (`system = "fluid"`, one level, no table, no field), `ram_expansion`: both use the first card only and stay refused by name. Shares by the cost of matter wait for A3.

**Design.**
- **One mechanism.** `BlockedFluidTree` becomes the third implementation of `Shared`: the same greeting, invitation, timing, orders, loop, slices and signs of life. Its `Mail` gets the link; a `Parcel` already sends through `Mail::send`, so the halos, the patches from the parents, the restriction and the sums of the fluxes cross the cable without new code. Both computers have the whole plan and walk through the same levels, stages and exchanges, each with its own cards' blocks.
- **Refluxing** stays where it is: the sums of four fine faces are formed on the child's card, travel as they do between cards, and are applied by the parent's owner. No sum is formed from parts of two computers, so nothing can round differently.
- **What a step reports.** Three things are read back from the cards after each step of a level: the flags of the recoveries, the rows of the rest-mass budget, the fluxes through the outer boundary (with M1 the radiation's too). The sums must run in the one-card order, so the first computer does them all: the second sends its cards' values as they are. **The flags go both ways**, because a failed recovery ends the step early, and both must end it at the same place. Each computer then decides from the same integers by the same rule; nobody asks and waits for an answer. At the end of a step of level 0 the second also sends the fall-backs of the radiation and whether its card had no memory left for the failure ring.
- **A failed recovery is a result, not a breakdown.** After it the first computer still fetches the state and the ring for the snapshot, so the second is not told that the run failed; it knows of the failure from the flags. The message quotes the failed cell's values: their owner sends them.
- **The second reads no run file.** The invitation carries every number that the kernels take of the matter: ghost layers, Γ, the piecewise polytrope's coefficients, the scheme's codes, the atmosphere's nine numbers, the strong-field limit, the magnetic treatment (ξ, W_max, the limits on p, K, the outer boundary), the number of sweeps, the closure, the constants of the neutrino rates, refluxing, fixed or not, and the spacetime's equations. A tabulated equation of state follows as values, the numbers of the table as the first computer holds them, never a path. Nothing is worked out twice by two mathematics libraries: NewRad weights, atmosphere, rates and tables are the first computer's bits. Excision (lapse, radius, centre) and the strong-field limit change in a run and have an order of their own.
- **Both compile the same text.** The greeting's hash gets the star's programs (spacetime with a given stress-energy; fluid alone, with a field, with neutrinos, with both), so that another build is refused before the initial data. In addition **every invitation, of trees and universes too, carries a hash of the programs this run compiles**, with its own options printed into them (formulation, gauge, damping, dissipation, which physics); the second makes the same texts from the numbers it was told and refuses if the hash differs. The text is Roemer's; an NVIDIA and an AMD card get the same one for these runs and compile it each in its own way.
- **Boxes that move and merge** go through the first computer's processor, as on one computer: it fetches the state, moves the boxes, plans again and sends `Order::Build` with the new boxes, cuts and cards and then the state. The second frees its old blocks before it makes new ones. Dearer over a cable than between cards, and only when a box moves; blocks that move from card to card remain a later step for one computer too.
- **The state** comes back by one walk over the plan that both computers make: whole, or only density, or the failure ring. Observers, output and checkpoints stay on the first computer; a checkpoint goes on anywhere.
- **Wire format 4:** the invitation's hash, a third kind of run, four orders (a star's step, its excision, its ring, its state), and messages for reports and for the table.

**Does the planner need more for two unequal computers?** Yes, one thing. The usual plan cuts every box into one block per card, all of the same size (`StarPlan::new` without `block_points`), and gives each card one. With equal cards that is right. With unequal ones the speeds, though measured, change nothing: a card half as fast has as much to do, and the other one waits for half of the step (half of the work at half the speed takes 1.0, where shares of 2/3 and 1/3 take 0.67 on both). `block_points` with small blocks already shares by speed, but with more halo, and the user would have to know. So:
- Beside the even cut there is one candidate more: **slabs along x, one per card, as thick as the card is fast**, at even points, no thinner than a block may be. It is taken only if the busiest card then has at least 10 % less to do (points divided by speed). Equal cards, whose measured speeds scatter by a few per cent, keep today's cuts and today's bytes.
- Slabs in the order of the cards cross the cable once per box, whatever the number of cards on each side.
- If a plan by speed does not fit the cards' memory and the even one does, the even one is taken: a plan by speed never refuses a run that ran before. `roemer check`, the question before the initial data and the run itself use one function for this.
- Not needed now, and not written: a model of the step's time for stars (F7's cost of matter first), whole boxes given to one computer, leaving a slow computer out.

**Bytes [model].** A box of n points (nc = n − 1 cells) cut once along x, MC, each stage: 3 n² points of 22 values each way, and of 5 values 2 nc² cells to the lower block and 3 nc² to the upper one. At 193³ that is 24.1 MB, 22 % more than vacuum per stage, for three stages instead of four. A report has 224 bytes of flags per box, two values per column and path of the budget, and three per outer face. Over a cable of 0.3 GB/s: 0.08 s per stage and box.

**Criteria.** "Identical" = 0 values differ in any bit from one card after every step, budgets and counts included. Two processes on 127.0.0.1, emulated cards that run as late as their events allow unless a random order is named.

| Criterion | Test |
|---|---|
| T2-a | identical with 1 + 1, 2 + 1 and 1 + 2 cards, both computers with blocks: one level (WENO-Z, NewRad), refined with two boxes, refluxing with the sums crossing the cable, a table with its own Y_e, a magnetic field, leakage, M1, boxes that move and merge. A part in the suite; all cases of `before_a_merge` as ignored tests |
| T2-b, must fail | (1) lost, sent twice, one bit flipped in values and in a header, for a halo, for the restriction with the fluxes, for a report and for the table: an error on both sides, no result, nobody left waiting; (2) the wait for the upload and for the packing left out: values change; (3) the first message of the sums of the fine faces left out: values change |
| T2-c, must fail | the second is told one wrong number: Γ (or the table), ξ, a rate of the neutrinos, the excision's radius: each changes values. So each number arrives and acts |
| T2-d | the golden cases `refined_tov`, `refined_stars`, `refined_collapse`, `failure_snapshot` and `branch_courant` on two processes: the digests recorded already; both have blocks; the second ends without an error |
| T2-e | `refined_collapse` stopped and resumed on 1, 2, 1 computers and on 2, the processor, 2, before and after its horizon: the recorded digests |
| T2-f | bytes on the wire in a step, each way, equal to the byte: one level cut once at two sizes against the formula above; a refined magnetised star with M1 against the plan's lists |
| T2-g | bytes held on the card of each computer equal the estimate of `roemer check` to the byte, for each kind of physics |
| T2-h | the second's own memory (peak resident size less its emulated card's) is at most what `roemer check` says of it plus 50 MB for the program, at two sizes, and with a table |
| T2-i | a recovery that fails in a block of the second computer, and one of each: the message, the ring and the state are those of one card |
| T2-j | refused by name before anything is computed: stars on one level of the vertex-centred fluid and `ram_expansion` with `computers`; another wire version; a build whose star kernels alone differ; an invitation whose programs differ |
| T2-k | too little memory on the cards of either computer ends a star's run before its initial data, both say why; `roemer check` prints blocks, the memory of the cards and of the processors |
| T2-l | the planner: equal speeds, and speeds within 5 %: the cuts of today for 1 to 8 cards; 2 : 1 at 129 points: the busiest card within 5 % of the ideal; the even cut where the other does not fit; identical values with unequal shares |
| T2-m | what ran before runs as before: `multi::pair`, `multi::link`, `multi::periodic` and all of `golden_computers`; the short tests of `multi::star`; a vacuum step's bytes as in 4k |
| T2-n | the second killed within a star's step: the first ends with an error that names the other, the last checkpoint goes on on one card to the recorded digest |
| Time | the new tests of the suite under 6 minutes with 2 test threads |

**Risks.** The processor waits at each report for the other computer, so an uneven pair waits there too; the flags cost no turn more than the budget does already. The state of a star with a table and a field is 40 to 70 values a point: a move of a box costs seconds over the cable. A card's rounding on another maker's hardware is a question for the real computers, as for the universe.

**Results (29 December, a laptop, emulated cards only)**

| Criterion | Found |
|---|---|
| T2-a | the part in the suite: met, 0 values differ, budgets and counts identical, in twelve comparisons with 1 + 1, 1 + 2 and 2 + 1 cards (one level, refined, a blob with refluxing across the cable, table, field, leakage, M1, boxes that merge). Stars with M1 whose boxes merge on three cards, 1 + 2 and 2 + 1: met. **The whole matrix has not run** |
| T2-b (1) | met. Each of the four damages, to a halo, a report (both ways) and the restriction: both sides end with an error, at once. The restriction goes from the second to the first only in this case. For the table: met too, in a test of its own that is not in the suite (5 minutes); a table in one part that is lost is noticed only after the 120 s that a computer waits for one that is alive, because nothing comes after it |
| T2-b (2) | met. Without the wait for the upload 59 217 values differ and a recovery fails; without that for the packing a recovery fails in the first step |
| T2-b (3) | noticed, **but not as written**: the values do not change, the run stops. The next message comes where the missing one was due, and both sides end with an error |
| T2-c | met: Γ off by 10⁻⁹ changes 2 088 762 values, ξ by 1 % 792 667, the rates by 10⁻⁹ 726 671, the excision's radius times 1.5 33 052. The first case chosen for the radius changed nothing: its sphere is small and touches no matter that the larger one would add. It was replaced by a star with a sphere of radius 2 in its centre |
| T2-d | met: `refined_tov`, `refined_stars`, `refined_collapse`, `failure_snapshot`, `branch_courant` give the recorded digests |
| T2-e | met, with stops after steps 52 (before the horizon, t = 20) and 104 (after it): 1, 2, 1 computers; 2, the processor, 2 |
| T2-f | met to the byte: at 33³ 2 094 144 bytes to the second and 2 101 392 back, at 97³ 18 222 240 and 18 389 232; the refined magnetised star with M1 12 865 536 both ways, of which 175 040 are reports and the order |
| T2-g | missed at first by 24 bytes on each card, as U2-f: three rooms of the mail that stars do not use, on one computer too. The estimate now counts them; met for seven kinds of runs and for one level of 65³, 97³, 129³ and 145³. The second says its peak, which is 8 bytes more: one value of the mail while it grows, seen on the first card as well |
| T2-h | met: 74 MB at 65³ (283 estimated), 220 at 97³ (301), 308 at 129³ (326), 316 at 145³ (341); with a table 68 (286). Below 129³ the cable's buffers are not all in use. The lists take about 210 bytes per halo point of one level; the estimate has 400, because refined levels have lists between levels too |
| T2-i | met with 1 + 1 and 2 + 1 cards: message, ring and state |
| T2-j | met |
| T2-k | met; `roemer check` was tried by hand on a magnetised star of three levels, not in a test |
| T2-l | met: 86 and 43 points for speeds 2 : 1, the busiest card within 1.2 % of the ideal; equal speeds and speeds within 5 % keep the cuts. Where the larger share does not fit, equal blocks are tried, then the shares of equal cards |
| T2-m | met: `multi::pair`, `multi::link` and `multi::periodic` 27 passed; every case of `golden_computers` passed, those of vacuum and cosmology included. Of `multi::star` with `multi::link` and the first of the new tests 50 passed and 3 failed (T2-c, T2-g and the fault below); those three pass now, the whole short set was not run again after the last repair. Nine cases of `golden_cards` passed, stars among them |
| T2-n | met: the first ends within a second of the kill, and the checkpoint goes on to the recorded digest |
| Time | **missed as measured**: 6 minutes for the new cases of `golden_computers` and 18 for `multi::pair::tests::stars` with the tests of the shares, 2 test threads each, while other programs kept the laptop at three times its cores. To be measured on an idle computer. The two longest legs of the collapse and the merging stars with M1 are behind `#[ignore]` |

Found on the way: a card without a block on any level had room for the flags of one box only; a run whose shares follow the matter stopped there. It was in this step's code only, and is repaired. The programs that both makers' cards compile are the same text for all three kinds of runs, so the hash does not depend on the build.

**To run on the larger computer:** `stars_on_two_computers_match_one_card_whole_matrix`, `whoever_is_left_ends_within_15_seconds` (three moments of a star added; idle machine), the time of the new tests, and the suites of all three crates. **On real cards:** a star on two computers of different makers; how long the second compiles a star's kernels (the first waits for that as long as the second is alive); the step's time against the copies' 0.08 s per stage and box.
