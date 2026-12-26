# 3. Target architecture

**Nothing here is approved. Ask the Author before you implement any part of it (rule zero, `00_START_HERE.md`).**

This chapter answers the question "what would the code look like if it were written again from nothing, knowing what it
has to do today?". It describes the end state. How to get there in small steps, with the same results at every step, is in
`07_migration.md`.

## 3.1 The finding behind the design

Three things are independent of each other in this code:

- **what** is solved: Z4c, CCZ4, BSSN, generalized harmonic, scalar Gauss-Bonnet, fluid, magnetised fluid, neutrinos,
  Maxwell, Proca, scalar fields;
- **where** it is solved: one grid, a tree of boxes, on the processor, on one card (CUDA or HIP), on an emulated card, on
  several cards, on two computers;
- **when** each thing happens in a step: Runge-Kutta stages, substeps of finer levels, boundary bands, restriction, flux
  correction, halos.

Today most combinations are written out by hand. Evidence (counted at `343083a0`, lines without comments, blanks and tests):

| Evidence | Number |
|---|---|
| Recursions that advance the levels of a tree (`fn advance`) | 12: `mesh/refinement.rs`, `mesh/refinement_tree.rs`, `spacetime/gh/tree.rs`, `hydro/fluid_tree.rs`, and in `gpu/src`: `refine.rs`, `refine_tree.rs`, `refine_tree/parts.rs`, `gh.rs`, `fluid_tree.rs`, `multi/tree.rs`, `multi/parts.rs`, `multi/star.rs` |
| of these, copies that exist only to measure times | 2 (`refine_tree/parts.rs`, `multi/parts.rs`) |
| Steppers in `gpu/src` | 16 to 19, by how one counts |
| Kernel entry points | about 113 |
| Code for the card and several cards | 22,889 of 67,400 lines (34 %) |
| Lines in exact repeats of 50 tokens or more | 7,149 (10.6 %) |
| Lines in repeats of 60 tokens or more with names replaced | 12,204 (18.1 %), not counting physics written once in Rust and once in C |
| Commits that touch `gpu/src/lib.rs` and also `z4c.cu` | 88 % |
| Commits that touch `fluid_cells.cu` and also `gpu/src/fluid_tree.rs` | 83 % |

The consequence is measured by the project itself: one new option touches 9 to 13 files (C-8 of the 24 December code review),
generalized harmonic and scalar Gauss-Bonnet cannot merge boxes and do not run on several cards, and matter models of
extensions run on the processor only.

**The design in one sentence: write the physics once as functions of a point, write the step once as a list of operations,
and let a small number of executors run that list on any hardware.**

Both halves were tried on the real equations of this repository, see 3.3 and 3.4.

## 3.2 Layers

Each layer may use only the layers above it in this list. Today every physics module except `mesh` uses `run`, and `run` uses
all of them (`crate::` paths, without tests: `spacetime` to `run` 57, `hydro` to `run` 10, `initial_data` to `run` 18,
`analysis` to `run` 12, `run` to `hydro` 142).

| Layer | Holds | Does not know |
|---|---|---|
| 1. `math` | small tensors, difference and interpolation weights as tables, quadrature, spherical harmonics, root finding, sums that do not depend on the order of threads, the scalar types | physics |
| 2. `physics` | functions of a point: rates, fluxes, sources, recovery of the primitives, equations of state, Weyl scalars, constraints, charges; for each system the list of its fields | grids, threads, cards |
| 3. `mesh` | boxes and bricks in whole numbers, which box covers which, the transfer operators, **the plan of a step** | what the fields mean |
| 4. `exec` | executors of a plan: processor threads, CUDA, HIP, emulator, several cards; memory; measuring times | physics (it receives compiled point functions) |
| 5. `systems` | which field sets and point functions make up a run, how they are coupled, initial data | files, command line |
| 6. `measure` | observers, written against a sampler (3.7) | which system runs, where the fields are |
| 7. `run` | run file, output, checkpoints, start, resume and branch, controllers | details of a system |
| 8. front ends | program, Python package, cluster, extensions | everything below `run` |

Make them separate crates of one workspace. Then the compiler refuses a dependency in the wrong direction, a change in the
run layer no longer rebuilds the physics, and the tests of one layer build in seconds.

## 3.3 Physics once: point functions over a scalar type

```rust
/// What a value can be: f64, a processor vector of 2, 4 or 8 of them, or a recorder that writes down the operations.
pub trait Scalar: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> + Neg<Output = Self> {
    type Mask: Copy;
    fn from_f64(v: f64) -> Self;
    fn sqrt(self) -> Self;
    fn less(self, o: Self) -> Self::Mask;
    fn select(m: Self::Mask, yes: Self, no: Self) -> Self;   // instead of `if` on field values
}

/// One system of equations at a point.
pub trait PointRates {
    const READS: &'static [Access];      // which fields, with which derivatives: this fixes the ghost width
    const WRITES: &'static [FieldId];
    type Params: Copy;
    fn rates<S: Scalar>(p: &Self::Params, at: &Jet<S>, out: &mut [S]);
}
```

One source then gives four programs:

1. `f64`: the reference for the tests, the same bits as today;
2. the recorder run once: a list of operations, printed as Rust with vector instructions for the processor (4 or 8 points at once, chosen at
   run time by what the processor can do, with the plain text as a fall-back): the same operations, hence the same bits;
3. the same list printed as the C text of the kernel, compiled by NVRTC, hipRTC or the emulator's compiler, without fused multiply-add, hence the same bits;
4. automatic derivatives (a value with its derivatives), for Newton solvers and tests.

The recorder is not a luxury. The generic source compiled directly is 1.3 times *slower* than today's code, because no compiler finds the repeated
operations in a function of this size; the speed comes from the recorded text.

**This works for the real equations.** A script turned 479 lines of the present source (`z4c.rs`, `damping.rs`: the whole
right-hand side of Z4c, CCZ4 and BSSN with every gauge) into generic Rust with six text rules and seven edits by hand.

| Question | Measured answer |
|---|---|
| Are the results the same? | Yes. 1,114,366 values for each of five sets of options: number, 4 lanes, 8 lanes and the printed C text all equal the library bit for bit |
| Operations per grid point | 9,884 as written; 7,013 after the recorder does each equal operation on equal operands once (this keeps every bit) |
| Time per point on one core (median of 9, processor time) | today 2,591 ns; generic source compiled directly 3,340 ns; recorded text without vectors 959 ns; 4 lanes 579 ns in today's memory order, 450 ns with one array per field; 8 lanes 379 ns |
| Does a compiler switch alone do it? | No. The library compiled for the same processor with vector instructions: 2,555 ns |
| Size of the printed kernel | 7,045 statements, 257 kB, 2 to 19 s of compile time with `g++ -O2` |
| Does it hold for a second system? | Yes. Generalized harmonic, 248 lines, two edits by hand: 0 of 12,480 values differ. Time per point 906 ns today, 381 ns with 4 lanes, 273 ns with 8; **without lanes it is slower (1,116 ns)**, so the gain without vectors is not a rule |

So the processor code can be 4.5 to 6.8 times as fast per core with the same bits, from one source. The prototype and the
script are in `evidence/kernels/onesource/`. What is not known is the speed of the printed text on a real card.

**The four Z4 formulations are one function.** Checked at 4,000 random points with four settings of the damping and two gauges, to 9e-15 (`evidence/spacetime/check/family.py`; repeated by the lead):
CCZ4 (and Z4cc, which is the same system, SPT-1) is today's Z4c function plus five terms, with Z̃ⁱ = ½(Γ̃ⁱ − Γ̃ⁱ of the metric) and K = K̂ + 2Θ:

```
∂t K̂    += 2χ Z̃^k ∂k α
∂t Θ    += −αKΘ − ½α Z̃^k ∂k χ − χ Z̃^k ∂k α
∂t Ã_ij += α [Z̃_i ∂j χ + Z̃_j ∂i χ]^TF − 2αΘ Ã_ij
∂t Γ̃^i  += −2Θ γ̃^ij ∂j α − (4/3) αK Z̃^i + 2 (⅔ Z̃^i ∂k β^k − Z̃^k ∂k β^i)
damping of Γ̃^i: −2ακ₁ Z̃^i in the place of −4ακ₁ Z̃^i
```

BSSN is the same function without Θ, without damping, and with the metric's Γ in one term of the Ricci tensor. So a formulation is a set of constants, known when the program is compiled. This removes `z4_sc_rhs_with`
(195 lines) and its copy in the kernel; today a new term has to be written in four places. Z4c and BSSN keep every bit. CCZ4 changes in the last digits, and no golden run holds it; the Author should agree to that (RW-5a).

A first step that costs little and changes nothing for users: make the functions generic, and use the recorder only to *compare* the operations of the
hand-written kernels with those of the Rust text (5.4).

What it replaces: the 6,767 lines of kernels that repeat Rust physics by hand, the tests that compare the two writings, and
a whole class of defects (the two writings differ for some input; examples in `subsystems/kernels.md`).

This revises the advice of C-39 of the 24 December review, which preferred to keep two writings as a mutual check. Two
writings by the same hand, one translated from the other, check typing errors and not the physics. An independent check is
better placed in reference data: random points with the right answers computed by another program from the published
equations (see `05_verification.md`, which contains such programs for five systems).

Rules that keep it honest:

- no `f64` in a point function except through `from_f64`; no `if` on field values, only `select`;
- loops that end by the data (recovery of the primitives, the closure of the neutrino transport) and look-ups in tables need constructs of their own in the
  recorder, `iterate(largest number, state, step)` and `lookup(table, place)`, which it prints as a loop and an index. **The prototype does not have them.** Until they exist,
  these few functions stay written twice and their operations are compared along each path (5.4);
- the generated C text is stored in the repository and compared in the tests, so that a reader can see what runs, and a
  change of the generator shows in the difference;
- mathematical functions (`exp`, `ln`, `pow`) come from one implementation in `math`, not from the C library of the machine.

## 3.4 The step once: a plan of operations

```rust
pub enum Op {
    Begin   { b: Brick, set: Set },                        // the start state takes the state, by exchange of buffers
    Rates   { b: Brick, sys: SystemId, k: Stage },          // point functions over the brick
    Fluxes  { b: Brick, sys: SystemId, k: Stage },
    Update  { b: Brick, set: Set, k: Stage },               // Runge-Kutta combination
    Halo    { from: Brick, to: Brick, set: Set },           // bricks of one box
    Band    { b: Brick, set: Set, at: Fraction },           // from the parent, in space and time
    Average { b: Brick, set: Set },                         // child to parent: inject, mean, or edge mean, by the set
    Correct { b: Brick, set: Set },                         // flux correction
    Finish  { b: Brick, sys: SystemId },                    // algebraic constraints, floors, recovery
}
pub fn plan(layout: &Layout, systems: &[System], scheme: Scheme) -> Vec<Op>;
```

The plan is made once per layout. It is plain data, so everything that today needs its own copy of the recursion becomes a
function of the list:

| Need | Today | With a plan |
|---|---|---|
| Run it on the processor, one card, several cards, two computers | 10 recursions | one executor per kind of hardware, each a `match` over the operations |
| Measure the time of each part | 2 more recursions | a clock around each operation |
| Predict the time (`multi/model.rs`, `multi/planner.rs`) | a separate model of the step | the sum of a cost per operation |
| Know the memory (`check`, `memory.rs`, `residency.rs`) | separate formulas | the largest set of buffers alive at once |
| Overlap communication with computation | by hand (`send_halos`, `stage(.., false)`, `receive_halos`, `mend_halos`) | from the operations' declared reads and writes |
| Test for a missing or misplaced operation | planted faults inside the production stepper (`LeftOut`, 21 kinds, `gpu/src/multi/mod.rs`) | remove or exchange entries of a list |

**This works for the real trees.** The prototype in `evidence/stepper/` (155 lines for the plan, the trait and the executor; 83 for
the checker) steps the present physics of both trees:

| Comparison | Result |
|---|---|
| Z4c, 6 boxes on 4 levels, 2 coarse steps, against `RefinedTree` | 0 of 4,407,524 numbers differ in any bit |
| Generalized harmonic, 3 boxes with an excised hole, 2 coarse steps, against `GhTree` | 0 of 4,962,312 numbers differ |
| Time | 157 against 215 s, and 170 against 190 s, on a loaded machine: not slower; more must not be concluded |
| Faults planted in the list (one operation removed, doubled or moved; 483) | the checker finds 470; the other 13 were executed and give the same bits; none is missed. 37 ms per check |

The checker runs the list on markers in place of fields: every array carries the time and the kind of its stage, and an
operation that reads the wrong one is reported. It needs no physics, so it can test layouts and card distributions by the thousand.

Two things that the prototype showed on the way: today's trees keep a whole copy of the parent's older state **for every
child**, where one per parent is enough; and the band filling of the Z4c tree and of the generalized harmonic tree compute the
same weights with different arithmetic, so the two copies have already drifted apart.

**Several cards.** The review of `gpu/src/multi/` came to the same design from its own side, and it says where the gain is. The code for several cards shares only 1 to 8 % of its text with the code for one card or with that for
stars, 7 to 18 % if names are ignored, so common helper functions would save little. What exists three times is the *order* of a step: fill, exchange, compute, restrict, correct. As a list it exists once. Then:

- one card is a plan with one brick per box and no copies; two computers run the same list, each skips the bricks of the other, and the number of the operation is the tag of the message;
- a check of the list, for any layout and without a card, finds a value that is read before its latest copy has arrived. It replaces most of the 47 planted faults, which sit in the production code today;
- a copy that is under way is a guard that holds both buffers and waits when it is dropped (MUL-1 cannot be written then);
- cut planes per box stay, small blocks of a fixed size do not come: with a halo of 3 a block of 32³ points stores 1.67 times its points, a box of 97³ cut in two 1.06 times.

A first step that needs none of this: write the check for the exchanges as they are today (`Post`, `Exchange`), as a test. Details and sizes: `subsystems/multi.md`.

## 3.5 The mesh in whole numbers

```rust
pub struct BoxGeom { pub level: u8, pub lo: [i64; 3], pub n: [u32; 3], pub parent: Option<BoxId> }   // `lo` in units of this level's spacing
pub struct Layout  { origin: [f64; 3], h0: f64, boxes: Vec<BoxGeom>, bricks: Vec<BrickGeom>, generation: u64 }
```

Positions are whole numbers; metres and masses appear in one function, `position(level, i) = origin + h0 / 2^level * i`.
Comparisons are then exact. Today positions are floating-point numbers compared with an absolute tolerance of `1e-12`
(`fits`, `contains`, `cubes_overlap`) or with `==` (`set_layout`, `rebuild`). Measured with boxes placed exactly at the smallest allowed margin: none of 400 layouts is refused
up to a half-width of the parent of 10,000, 67 of 400 at 30,000 and 31 of 400 at 100,000, because the rounding of the
coordinates exceeds the fixed tolerance.

A *brick* is a part of a box that one card or one task holds. A box on one card is one brick; nothing else changes for
several cards. The existing `gpu/src/multi/` is close to this and is the best starting point in the repository: it plans per
level, cuts boxes into bricks, keeps only the part of the parent that a child's band reads, and exchanges buffers instead
of copying them. Generalise it downwards to one card and to the processor instead of extending the one-card code upwards.

Every field set declares how it is centred (point, cell, face, edge), how far its stencils reach, and which transfer
operators it uses. Halo widths, band widths, nesting margins and restriction margins are computed from the reach, not
written as `3`, `4` and `6` in several files.

## 3.6 State once: one visitor

Every system must be saved, restored, copied to a card and back, compared, checked for non-finite values, and counted in
bytes. Write one function per system that names its arrays and numbers:

```rust
pub trait State { fn visit(&mut self, v: &mut dyn Visitor) -> Result<()>; }
pub trait Visitor {
    fn array(&mut self, name: &str, unit: Unit, shape: &[usize], data: &mut Buffer) -> Result<()>;
    fn number(&mut self, name: &str, unit: Unit, value: &mut f64) -> Result<()>;
    fn text(&mut self, name: &str, value: &mut String) -> Result<()>;
}
```

Save, restore, upload, download, compare, digest, "is it finite" and "how large is it" are visitors. A field that is
forgotten in one of them today (for example in the restore path but not in the save path) can then not be forgotten.

## 3.7 Observers once: a sampler

```rust
pub trait Sampler {
    /// Values of a point function at given places, from the finest box that covers each.
    fn at<F: PointFunction>(&self, f: &F, places: &[[f64; 3]]) -> Result<Vec<F::Out>, NotCovered>;
    /// The integral of a point function over a region, each place counted once, the sum independent of threads and cards.
    fn integral<F: PointFunction>(&self, f: &F, region: &Region) -> Result<F::Out, NotCovered>;
    fn largest<F: PointFunction>(&self, f: &F, region: &Region) -> Result<(F::Out, [f64; 3]), NotCovered>;
}
```

An observer asks for physical quantities (metric, curvature, density) and never for a concrete tree. Today `SystemView` is an
enumeration of concrete systems and each observer has a `match` over them (C-6). The point function is generic over the
scalar type, so it also runs on the card and only where it is needed: the Weyl scalar at the stencil points of one sphere
instead of the whole box (C-37). A place outside the grid is an error that the caller must handle, never a silent value.

## 3.8 Run layer from one table

A key of the run file is declared once: name, type, unit, default, allowed range, which systems use it, which other keys it
needs, one sentence of documentation. From this table come the parser, the check for keys without effect, the reference in
the guide, the list `--set` accepts, the Python stubs and the upgrade from the previous format. Format 4 (decided for 0.16,
D65) is the moment to do it.

**This works for the real keys.** A prototype of 285 lines (`evidence/run/keytable/`) holds the keys for flat space, black holes and stars at rest, one row each: type with range, default, unit,
part of the run's identity, the condition under which the key counts, one sentence for the guide. No function in it names a key. Compared with today's reader:

| | today's reader | the table |
|---|---|---|
| 88 run files of the repository of these kinds | | the same verdict for 87; the last has a table whose rows were left out |
| 130 changed files, most of them wrong | refuses 59 before the run | refuses 94, among them every case of RUNL-7 |

It also shows what is safe today: 243 changes of one key each, all seen by the run's identity, so no changed file is resumed silently. Three things break if the table is made carelessly, and `subsystems/run.md` lists
them with the rule for each: a new key must not change the identity of a run that does not name it; computed defaults must be computed by the same expressions; a default written out is no change.

**Initial data (RW-13).** The kinds of data are told apart in at least five places today (layout, checks, spacetime, fluid, description), a star is solved again in ten and a values file read again in four. Instead the
run file is turned once into one object:

```rust
pub trait InitialData: Sync {
    fn adm(&self, x: [f64; 3]) -> Adm;               // metric, extrinsic curvature, lapse, shift
    fn fluid(&self, x: [f64; 3]) -> Option<Prim>;
    fn centres(&self) -> &[[f64; 3]];                // for the boxes that follow
    fn report(&self) -> DataReport;                  // masses asked for and obtained, solver, error estimate
}
```

Three rules, each with its guard: the data are those asked for (the report compares masses; more than 1 % off is an error unless the kind is declared approximate: it would have shown IDA-1, IDA-2 and IDA-5); the
data satisfy the constraints (both constraints per level at the start, **after one restriction**, so that the edges of the boxes count); the data do not depend on the boxes (two layouts give equal bits at shared points).

Start, resume and branch are one function: `begin(plan of the run, Option<state>) -> Run`. Today the sequence is written six
times (C-2; seven with the library's `Simulation`). `subsystems/run.md` names seven properties of today's sequence that must survive, for example: the run's own checkpoint wins over
`--from`, and the time is computed from the number of the step and never added up. Any state that one of the copies forgets shows up only in resumed runs; one example that is
documented in the code: the last horizon that an observer found is shared with other observers and is not in the checkpoint of a
vacuum run (`solver/src/run/systems/vacuum_tree.rs:717-719`).

## 3.9 What I would keep as it is

The full list with evidence is `08_keep.md`. In short: the equations at a point, which were checked against
independent programs and are right; results that do not depend on threads, cards or restarts; the run loop `drive()` with systems,
controllers and observers in a documented order; the checkpoint container with its checksums and identities; the checks of a run file
before the run starts; the spectral solver for punctures; the emulator; the level-by-level plan of `gpu/src/multi/`; and the habit of
fixing marks before a run.

## 3.10 Size

Estimates, not measurements; the reasons are in the last column.

| Theme | Lines today | From scratch | Reason |
|---|---|---|---|
| Physics at a point, Rust and kernels | 9,994 + 6,767 | about 10,500 | one writing; the kernels' text is generated |
| Grids, transfers, steppers, card host code, several cards | 7,822 + 6,486 + 1,471 + 8,165 | 9,000 to 11,000 | one layout, one plan, one executor per kind of hardware |
| Run layer | 12,984 | 7,000 to 8,000 | one key table, one start, observers without a `match` per system |
| Initial data | 4,538 | about 4,500 | little repetition |
| Analysis and extraction | 6,487 | about 5,500 | sampler instead of whole-box fields and per-system code |
| Programs, other | 2,670 | about 2,300 | |
| **Total** | **67,400** | **about 40,000** | |

The number that matters more than the total: **the cost of a new system**. Today a new system needs a tree, a stepper, a
checkpoint, observers' arms, a card stepper, kernels, and a multi-card stepper (generalized harmonic: 3,151 code lines, still
without merging boxes and without several cards). In the design it needs its field list, its point functions and its initial
data, and it runs everywhere at once.

## 3.11 Risks

| Risk | What limits it |
|---|---|
| The generated kernels are slower than the hand-written ones on a real card. No card was available for this review. In the best order found for Z4c, 364 values are alive at once, and a card's thread has room for about 127. | Measure one kernel first (Z4c stage). Keep the hand-written one until the generated one is at least as fast. |
| Generated code is hard to read. | The source is the Rust point function; the generated text is stored and has names and comments from the recorder. |
| A new stepper changes results in the last bit. | The prototype gives the same bits. The golden digests decide, system by system. |
| The work stops half way and leaves two designs. | Each step of `07_migration.md` removes what it replaces in the same change, and is useful alone. |
| Too general. | A trait or an option enters only when two existing systems need it. |

## 3.12 Files, if one started today

A concrete picture, so that each step of `07_migration.md` knows where its result belongs. Names are suggestions.

| Crate | Files |
|---|---|
| `math` | `tensor.rs`, `stencil.rs` (difference, dissipation and interpolation weights as tables with their order and reach), `scalar.rs` (the trait; number, lanes), `record.rs` and `print_c.rs` (the recorder and its C text), `functions.rs` (`exp`, `ln`, `pow` with fixed bits), `sum.rs` (sums that do not depend on threads), `sphere.rs`, `harmonics.rs`, `roots.rs` |
| `physics` | `z4.rs` (one family with a set of constants: Z4c, CCZ4, BSSN), `gauge.rs`, `harmonic.rs`, `gauss_bonnet.rs`, `fluid.rs`, `magnetic.rs`, `recovery.rs`, `eos/`, `neutrinos/`, `fields/`, `weyl.rs`, `constraints.rs`, `reference_points/` (the data files of RW-1 beside the code they check) |
| `mesh` | `layout.rs` (boxes and bricks in whole numbers), `transfer.rs`, `plan.rs`, `check.rs` (the plan's checker), `regrid.rs`, `share.rs` (bricks to cards), `cost.rs` |
| `exec` | `host.rs`, `cuda.rs`, `hip.rs`, `emulated.rs`, `cards.rs` (halo operations between cards), `link.rs` (between computers), `memory.rs`, `clock.rs` |
| `systems` | one file per system: field list, point functions, coupling; `initial_data/` |
| `measure` | `sampler.rs`, `horizon.rs`, `waves.rs`, `mass.rs`, `totals.rs`, `planes.rs`, `characteristic/` |
| `run` | `keys.rs` (the table), `begin.rs` (start, resume, branch), `drive.rs`, `checkpoint/`, `output.rs`, `controllers.rs`, `watch.rs` (stop conditions) |
| `roemer`, `python`, `cluster` | front ends |

## 3.13 One coarse step, written out

For two levels, one parent box P and one child C, four stages, the plan is this list (as the prototype makes it, names shortened, flux correction added):

| Operations | Meaning |
|---|---|
| Begin P; four times: Rates P, Update P (and Halo P if it is cut into bricks); Finish P | the parent goes first, to t + Δt; constraints and floors at the end |
| Begin C; four times: Rates C, Update C, **Band C** at 1/4, 1/4, 1/2, 1/2; Finish C | first half step; the band takes the parent at the times of the stages |
| the same with **Band C** at 3/4, 3/4, 1, 1 | second half step |
| Correct P by C, Average C into P | flux correction, restriction |

A change of the method is a change of this list or of one operation: RW-22 (time interpolation) changes only `Band`, buffer zones add an operation, an
implicit neutrino step adds `Solve`, and the order in which the fluid and the spacetime see each other's stages is the order of their entries.
Several cards change who runs an entry and add `Halo`. Nothing else in the program knows about it.

## 3.14 Alternatives that I considered and do not recommend

| Alternative | Why not |
|---|---|
| Keep two hand-written versions as a check of each other (C-39) | they check typing, not physics; reference points do it better and cost less |
| A separate language or a symbolic generator that writes the kernels | a second language to learn, and the processor's code would again be another program; the recorder needs no new language |
| Build on an existing framework for adaptive grids or portable kernels | the exact equality of processor and card, the single-file Rust build and the rule to write all code oneself would go |
| A general task scheduler that finds the order at run time | results must not depend on the order of execution; a fixed list is easier to check, and the overlap that matters (inner part during communication) is in it |
| Everything at cell centres | restriction becomes an interpolation, every vacuum result changes, and fourth-order interpolation between points and cells already removes the measured error (4.2) |
| High-order element methods (discontinuous Galerkin, spectral) | the right tool for smooth vacuum, a new program for everything else; not a rewrite but another project |
| Rewrite from an empty folder | see `07_migration.md` |
