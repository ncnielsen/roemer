# Several cards and two computers (`gpu/src/multi/`)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Paths are relative to the source folder, lines are those of commit `343083a0`. `evidence/multi/` is the folder of
that name beside the folder `reviews/` with this report; it holds all probes and logs. **`origin/main` (517c66a6) has no
`gpu/src/multi/`**: the folder is new in this release, so for every finding below the answer to "also on `main`?" is no.

**In short.** I found no layout that gives a wrong number and no way to hang the connection. 1,731 random refinement trees in blocks on
1 to 8 emulated cards equal the processor in every bit. 150 connections cut at a random byte all ended within seconds on both sides. The
seven findings are all of low severity. Six of them cannot touch a result. MUL-6 could, but only if two different builds with the same
version number are used together. Stars and the periodic box in blocks I have read, but not run with random layouts (see the end).

| | severity | evidence | in one line |
|---|---|---|---|
| MUL-1 | low | RUN | a connection that breaks while the cable is timed frees card memory under a running copy |
| MUL-2 | low | RUN | the first computer's run fails, the second reports success |
| MUL-3 | low | RUN | any connection from the right address uses up the waiting helper |
| MUL-4 | low | RUN | silent strangers are turned away one after another and can keep the right computer out |
| MUL-5 | low | RUN | orders that do not fit the plan end the helper with a panic, not with its error |
| MUL-6 | low | READ | the two programs compare version and kernels, not the commit that they know |
| MUL-7 | low | MEASURED | the memory estimate leaves out what a move of boxes needs; the margin just covers it |

## Read

In full: every file of `gpu/src/multi/` (Rust and `.cu`, tests included; of `star/tests/work.rs` the first 180 of 337 lines),
`gpu/src/emulate.rs`, `gpu/src/emulate/{queue,work}.rs`, `gpu/src/device.rs`, `gpu/tests/golden_cards.rs`,
`gpu/tests/golden_computers.rs`, `solver/src/run/{cards,machine,drive}.rs`.

In part: `gpu/src/lib.rs` 40–330, `solver/src/mesh/refinement_tree.rs` 1–760, `solver/src/mesh/refinement_tree/adaptive.rs` 1–625,
`solver/src/run/resume.rs` 1–300, `solver/src/run/residency.rs`, `solver/src/run/systems/vacuum_tree.rs` 40–330,
`solver/src/run/runner.rs` 1270–1310, `roemer/src/cli.rs` (the lines on cards and on `assist`), `docs/guide/src/gpu.md` 60–320 and the
lines on cards in the other pages of the guide.

Not read: `benchmarks/tools/{domain_decomposition_model,decomposition_time}.py`, `gpu/examples/`, `gpu/tests/*_on_the_card.rs`,
`gpu/tests/{run_files_on_both_devices,golden_gpu}.rs`.

## Findings

### MUL-1. A connection that breaks while the cable is being timed frees card memory under a running copy
- Severity: low
- Evidence: RUN. `evidence/multi/link_case.sh PORT 3 1 cut 1 3000` (2 of 3 tries). `evidence/multi/cut_fuzz.sh 150 42`, log
  `evidence/multi/cut_fuzz1.log`: 55 of 150 random cuts fell into the timing, and 24 of these ended in a panic. No other cut did.
- Where: `gpu/src/multi/measure.rs:222-240` (`cable`): the `?` on lines 231 and 232 return after a copy has been started and before the
  `synchronize` on line 233. The same pattern by READING only: `measure.rs:196-213` (`copies`, lines 206–207) and
  `gpu/src/multi/moves.rs:72-152` (`shift_boxes`: `layers` from line 99, `parents` from 104; every `?` after that skips the
  `synchronize` on line 151).
- What happens: input: two computers, not all numbers given in `[device] machine`, the connection breaks in the first seconds. Expected:
  both end with their error ("the connection broke"). Actual: one of them stops at `gpu/src/emulate.rs:476` with "card 0's memory freed
  while another card's operation on it is in flight (synchronize first)", exit code 101. `out` and `into` are dropped while a copy on the
  stream `copies` uses them.
- On a real card (READ, not run): `gpu/src/device.rs:61-65` switches the library's tracking off, because "`multi` waits for both streams
  before it frees … what a copy uses". Without tracking, dropping a buffer in `cudarc` 0.19.10 (`src/driver/safe/core.rs:855-875`) frees
  it in the order of the stream that made it, which is not `copies`. So nothing waits for the copy.
- Why it matters: the run ends anyway, so no result is touched. A helper started with `--again` goes on to its next run after such a
  free; in emulation the panic ends it.
- Proposed change: a guard made before the first copy whose `Drop` waits for the stream, so that every way out is safe. Use it in all
  three places. Code only, no digest changes, no cost in speed, effort S.

### MUL-2. When the first computer's run fails outside the stepper, the second reports success
- Severity: low
- Evidence: RUN once (`evidence/multi/probe2`, a move that the tree refuses): the first ended with "error: level 1: merged box … does not fit
  its parent", the second with `Ok(())`. To repeat it, let the first computer return any error between two steps; the path of the boxes in
  `probe2` has been changed since, so the program as it is now does not show it.
- Where: `gpu/src/multi/tree.rs:1003-1011` (`Drop` sends `Order::End` whatever the reason), `gpu/src/multi/pair.rs:432`
  (`Order::End => return Ok(())`), `roemer/src/cli.rs:282-324` (prints "the run is over", exit code 0).
- What happens: input: any error between two steps on the first computer (an observer, a full disk, a refused move). Expected: the
  helper says that the run was given up, and its exit code is not 0. Actual: "the run is over", exit code 0.
- Why it matters: a script that waits for the helper takes a failed run for a finished one. No result is touched.
- Proposed change: `End` says whether the run finished (set at the run's end) or was given up. The number of the wire format goes up by
  one. Results do not change, effort S.

### MUL-3. Any connection from the right address uses up the waiting helper
- Severity: low
- Evidence: RUN (`evidence/multi/knock.log`): one connection from the address of `--from`, closed at once. The helper ended after 1.9 s
  with "while waiting for its answer: the connection was closed".
- Where: `gpu/src/multi/pair.rs:353-366` (`one_run` drops the listener right after `accept`, before the greeting).
- What happens: a port check, or a first try that the user breaks off, ends the helper. The real run then finds nobody there. With
  `--again` the helper listens again after 0.2 s.
- Proposed change: drop the listener only after a greeting that is right, and go on listening until then. Code only, effort S.

### MUL-4. Strangers are turned away one after another; 40 silent ones keep the right computer out
- Severity: low
- Evidence: RUN (`evidence/multi/strangers.py N PORT`: N connections from 127.0.0.2 that say nothing, then the right call). N = 5: the run
  works. N = 40: the call ends after 10.3 s with "nothing came from it for 10 seconds"; 27 strangers had been turned away by then.
- Where: `gpu/src/multi/link.rs:395-404` (`turn_away` waits about half a second for a stranger who says nothing, up to 1.5 s for one
  who does), called in the accept loop `gpu/src/multi/pair.rs:355-363`.
- Why it matters: only somebody in the local network who wants to disturb does this, and only before a run starts.
- Proposed change: turn strangers away in a thread of their own, a few at a time, and close the others at once. Code only, effort S.

### MUL-5. Orders that do not fit the plan end the helper with a panic, not with its error
- Severity: low
- Evidence: RUN (`evidence/multi/link_case.sh PORT 2 1 order 3 SPEC`: the relay replaces the order to build by another one with a right
  checksum). Three of ten end in "index out of bounds": two `Give` (`tree.rs:888`) and one `Shift` (`tree.rs:980`), sent before any level
  exists. The other seven are refused in words ("an order that ends too early", "a plan whose blocks do not fit its boxes", "an order of
  the unknown kind 77", …).
- Where: `gpu/src/multi/tree.rs:887-893` (`give_box`: level, box and range of fields unchecked) and `tree.rs:976-983` (`pack_shift`),
  reached from `gpu/src/multi/pair.rs:423-434` (`obey`).
- Why it matters: only the computer named with `--from` can send an order, after a greeting with the same version. So only a fault in the
  first computer's program gets here, and there a message in words would help to find it.
- Proposed change: one function beside `Order::decode` that checks level, box and fields against the plan. Code only, effort S.

### MUL-6. The two programs compare version and kernels, not the commit that they know
- Severity: low
- Evidence: READ.
- Where: `gpu/src/multi/pair.rs:201` and `214-220`: the greeting holds the version number and a hash of three kernel texts
  (`pair.rs:179-191`). The program's commit is known (`roemer/src/cli.rs:89`) and is written into every output (`cli.rs:176`).
- What happens: input: two builds of 0.15.0 whose kernels are the same and whose Rust code differs. Expected: refused, or at least a
  warning. Actual: accepted. Both sides work out by themselves which values a message holds and in what order, and each computes the
  interpolation weights of its own blocks. If that code differs, values land in wrong places or differ in the last bits, and nothing says
  so. The output names only the first computer's commit.
- Why it matters: two installed releases cannot get here, because the version differs. A developer who rebuilt one computer only can.
- Proposed change: put the commit (and whether the tree was changed) into the greeting, refuse a difference, warn if it is unknown, and
  write the second computer's commit and cards into the output. Results do not change, effort S.

### MUL-7. The memory estimate leaves out what a move of boxes needs; the planner's margin just covers it
- Severity: low
- Evidence: MEASURED (`evidence/multi/probe6`, logs `probe6_memory.log` and `probe6_limited.log`; bytes are counted by the emulator, so
  they do not scatter).
- Where: `gpu/src/multi/memory.rs:1` and `89` ("every array `BlockedTree` allocates") has no term for `moves.rs:99` (the parents' values
  round every moving block) nor for the growth of the mail at `moves.rs:107-110`, which is kept afterwards (`route.rs:230-240` never
  shrinks it). The margin is `USABLE = 0.97` (`planner.rs:14`).
- What happens:

  | tree | cards | peak of a move over the estimate | held after it |
  |---|---|---|---|
  | 33 and 41 points | 1 / 2 / 3 | +3.9 % / +4.7 % / +7.3 % | 0 / +1.1 % / +3.5 % |
  | three levels of 65 points | 2 | +1.9 % | +0.8 % |

  On cards with just the memory at which the planner accepts a tree (97 % full after the start), nine cases on 1 to 4 cards all went well.
  At the peak the fullest card was 98.3 to 98.6 % full with one or two moving boxes per level, and 99.4 to 100.0 % with four boxes that
  move at once on the finest of two levels.
- Why it matters: nothing failed. But the margin is meant for what cannot be counted (the driver, rounding of allocations), and a move of
  many boxes uses all of it. A failure would come as an out-of-memory error at the first diagonal move, not as a wrong number.
- Proposed change: add the largest patch of a level's boxes and the mail of a move by one cell to `memory.rs`, and to `fit_mail` so that
  the mail is made once. Plans change only where a card is nearly full, results never. Effort S. It belongs to C-21 (seven memory
  models): an estimate that is summed from the same list as the allocations could not forget a part.

## Checked and found right

A rewrite must keep these.

**The blocks of a refinement tree (RUN).** After every coarse step every value of every box, the time histories, the places of the boxes
and their parents equal the processor's in every bit:
- cuts and cards chosen by the program (`evidence/multi/probe1`, `probe1_run2.log` and two short runs): 181 of 181 random trees;
- cuts at random places and any card for any block (`evidence/multi/probe4`, on a copy of the crate whose items are public and whose code is
  otherwise unchanged; `probe4_run1.log`, `probe4_run2.log`): 1,550 of 1,550. In 14 more cases the processor's own values were not finite
  (one box of 7 points with NewRad), so there was nothing to compare.

Random in these: 1 to 4 levels, 1 to 4 boxes per level off the centre, boxes of 7 to 41 points, blocks down to 8 points, 1 to 8 cards,
more cards than blocks, cards without a block, all blocks on one card, blocks scattered; its own noise in every value, so a halo point
that is not the latest one shows; vacuum and Maxwell fields; four formulations; NewRad or not; exchange in pieces or whole; after a step
a move, a merge, a regrid, or a rebuild from the downloaded state on another number of cards; the emulator's latest possible order (30 %)
or a random one (70 %) of what the cards do.

**The connection (RUN, two processes on this machine).**
- A plain relay with moving boxes, a cable of 3 MB/s, a stall of 8 s: 0 values differ.
- One program suspended for 5 s (the second) or 6 s (the first): 0 values differ. Suspended for 20 s, either one: the other ends after
  10.3 s and names it, and the suspended one ends within 0.3 s of waking (`evidence/multi/suspend_case.sh`).
- One flipped bit in either direction: "message 64 arrived damaged (its checksum)", both end.
- 150 cuts at a random byte: no hang and no wrong number. Apart from MUL-1 each ends with an error that says what was awaited.

**The planner (MEASURED, `probe6_plan.log`, `probe6_uneven.log`).** At the start the estimate equals the bytes held to 0.00 % on 1 to 3
cards. A plan for 7 levels with 10 boxes takes at most 0.05 s of processor time with enough memory, and at most 3 s (8 cards) before it
refuses. On two unequal cards I tried all 1,024 ways to share whole boxes: the planner refuses at most about 4 % of memory too early, and
in one of four cases it finds a plan where whole boxes have none.

**By reading.**
- Plans, timings and `[device]` are neither in a checkpoint nor in a run's identity. They decide who computes, not what.
- Both computers may send large messages at once, because each reads in a thread of its own. Every length from the wire is bounded before
  memory is taken for it (4 MB for values, 256 MB for orders). Numbers are little-endian. `0.0.0.0` is refused as an address. That the
  connection is neither encrypted nor signed is said in the guide and by the program.
- A regrid never leaves a level without boxes (`adaptive.rs:439`), so `expect("a box")` in `model.rs:177` cannot fail that way.
- `Exchange::send` (`star/parts.rs:143-148`) takes the wanted parts to lie side by side and does not check it. I went through all its
  callers (`star.rs:1038, 1054, 1070, 1081, 1142, 1144, 1159, 1179`, `star/neutrinos.rs:189-212`): it is so for every choice of physics.
  One `assert!` would keep it so.

## Tests: what they would not catch

The tests are strong: 47 deliberate mistakes (`LeftOut`) that each must be noticed, digests equal on two cards and on two processes, legs
that go from one device to another. In 14 test files of this area I count 158 tests, 31 of them `#[ignore]`d. The gaps:

1. **CI runs none of the comparisons.** `.github/workflows/ci.yml:52-86` tests without the feature `emulate`. Without a card the tests
   that need one print "skipped" and pass. Only index arithmetic, planner and wire format are tested there.
2. **No random layouts.** The short tests use a few fixed trees, at most 4 cards, and only cuts that the program itself would choose. My
   probe takes about 3 s per random case on one loaded core, so 20 seeds are a test of one minute. It would have to print its seed.
3. **Error paths.** MUL-1 lives in the code while every test is green, which proves the gap. `golden_computers.rs` gives all numbers of the
   machine, so its failure tests never time the cable. The long one (`whoever_is_left_ends_within_15_seconds`, ignored) stops a
   computer during seven kinds of message, but not during `timing`, `kept`, `weights` and `shift`.
4. `gpu/src/multi/periodic/tests.rs:91` and `179` compare with `!=`, so +0 against −0 passes, against the rule "bit for bit". `to_bits`
   costs nothing.

I did not run mutations of my own.

## Rewrite notes

### What today's shape costs (measured)

- `gpu/src/multi/` has 10,696 lines of Rust without tests and 5,333 lines of tests. Beside it stand the one-card drivers
  `refine_tree.rs`, `refine_tree/parts.rs`, `fluid_tree.rs` and `cosmology.rs` with 4,062 lines.
- **C-18 to C-22 are right about the structure, but there is little copied text.** I compared runs of 24 tokens (`evidence/multi/same.py`):

  | code | against | same text | same shape, other names |
  |---|---|---|---|
  | vacuum tree in blocks (1,374 lines with code) | one card | 3 % | 8 % |
  | star in blocks (2,560) | one card | 4 % | 18 % |
  | periodic box in blocks (324) | one card | 8 % | 13 % |
  | star in blocks | vacuum tree in blocks | 1 % | 7 % |

  So pulling out common helper functions will save little. What exists three times is the *order of a step* (fill, exchange, stage,
  restrict, correct), each time written with other types.
- An option of the vacuum equations costs nothing here: the dissipation's weight √χ (merge bfc7c694) touched 33 files, but in `multi`
  only tests. Keep that. A new quantity that travels in a star touches about nine places in five files (`Part` and its matches,
  `halos`, `join_parents`, `take_from_parents`, `give_to_parents`, `Block`, `Work`, `memory.rs`, `launch.rs`; by reading).
- `parts.rs:55-86`, the timed copy of the step in `tree.rs:590-636`, no longer has the path for missing halo points (READ, confirms C-18).

### Keep as it is

- One owner per value, everything else is a copy, halos cut off at the faces of the box. That is the whole proof of bit equality.
- Cut planes per box chosen by a planner, *not* small blocks of fixed size along a curve. With a halo of 3, a block of 32³ stores 1.67
  times its points and one of 64³ 1.31 times; a box of 97 cut in two stores 1.06 times. Card memory is what runs are short of.
- One process per computer, both with the same plan, the first cuts and shares and sends an order before each call. One process per card
  would add a second way to copy between cards and gain nothing for 2 to 8 of them.
- `link.rs` (617 lines): numbered messages, two checksums, bounded lengths, signs of life, errors that name what was awaited.
- `cuts.rs`, `bricks.rs`, `layout.rs`, `route.rs`: index arithmetic on bricks, free of physics. This is the core of a general design.
- The emulator: latest and random order, NaN in fresh memory, a panic when memory in use is freed. It found MUL-1.

### The design I would choose

**A step is a list of tasks, made once per layout. Everything else reads the list.**

```rust
/// A quantity on the blocks of one level. Every value has one owner; other copies carry the version they were taken at.
struct Field { level: u8, on: Centring /* Point | Cell */, comps: u16, slot: Slot }
struct Footprint { field: Field, part: Region /* Own | Interior | Band | Faces */, below: u8, above: u8 }

enum Task {
    Run { kernel: KernelId, block: BlockId, reads: Vec<Footprint>, writes: Vec<Footprint>, args: Args },
    Copy { route: RouteId, field: Field },   // owner to copies: halos, parents' values, restriction, moved boxes
    Sum { field: Field, into: SumId },       // rows along z, then the rows in the order of the whole box
}

fn step(physics: &Physics, plan: &Plan) -> Vec<Task>;             // the only place that knows the order
fn check(tasks: &[Task], plan: &Plan) -> Result<(), Fault>;        // needs no card
trait Executor { fn run(&mut self, tasks: &[Task]) -> Result<(), String>; }
```

One card is a plan with one block per box and an empty list of copies. Two computers run the same list; each skips the blocks of the
other, and the number of the task is the tag of the message. Predicted time and memory are sums over the list, so the seven memory models
(C-21), the timed copy of the step and MUL-7 have no place to exist.

| invariant | how it is held |
|---|---|
| every value has one owner | the only constructor of `Plan` checks that the own bricks fill each box once |
| no stale value is read | `check`: each footprint is covered by own values or by copies of the latest version; run after every layout change |
| a kernel reads only what it says | emulator: before a launch, all that is outside the footprint becomes NaN |
| no buffer is freed or refilled in flight | a started copy is a guard that borrows both buffers and waits when dropped (MUL-1) |
| sums do not depend on the cuts | `Sum` takes whole rows along z only; a type for rows, no free addition |
| both computers do the same | same list, and the commit in the greeting (MUL-6) |

`check` replaces most of the 47 deliberate mistakes, which today sit in the production code (156 lines outside the tests name `left_out`
or `LeftOut`, C-22): a forgotten exchange is then found from the list, for any layout, without running a kernel.

**Tests without cards:** (a) `check` on thousands of random layouts, index arithmetic only; (b) about 20 random layouts per physics in the
emulator against the processor, bit for bit; (c) the cut, stalled, suspended and damaged connection as in my scripts; (d) the golden runs.

**Size, my estimate:** plan and routes 1,000 lines, the three lists 1,000, executor 800, link and orders 1,050 (as today), planner,
model and measuring 1,500. That is about 5,500 lines against 10,696 + 4,062 today. Results and digests stay the same.

**Order of work:** (1) write `check` for today's `Post` and `Exchange` objects as a test; (2) the periodic box as a list, 427 lines, the
smallest; (3) the vacuum tree; (4) the star; (5) last the one-card drivers, and only after a measurement on a real card shows that one
block per box is not slower. At every step old and new run side by side on random layouts.

### What can go now

- Shares that follow a star's matter: `MATTER = 0.0` (`star.rs:443`) switches them off in every run. With them go `Matter`, `evenly` and
  `following` (`star/plan.rs:42-114`), `star/tests/{work,cost}.rs` (460 lines) and `emulate/work.rs` (92 lines). Or measure on a card
  and switch them on; as it stands the code only costs.
- `parts.rs` (225 lines), if the step's own events can be timed instead.

## Performance

No card here and a loaded machine, so I give no times of steps.
- Planner and estimate: see above; they cost nothing that matters, also at a merge or regrid.
- The start on two computers is serial (READ): `tree.rs:316-332` compiles the first computer's kernels and only then invites the second,
  which compiles the same ones (`pair.rs:238-250`). Inviting first saves one compilation per start. Code only, effort S.

## Not checked, open questions

1. **Stars and the periodic box with random layouts.** Read in full, not run by me; their tests use fixed layouts. This is the first thing
   to do next. `evidence/multi/copy/gpu` is a copy of the crate with public items and `evidence/multi/probe4/src/main.rs` a pattern. For
   stars, let `StarPlan::following` in the copy return random cuts at even points along x and y, at least 8 points apart.
2. Anything on a real card: the order of the streams, MUL-1, the driver's own memory (MUL-7), the HIP side.
3. The second computer has 120 s to compile its kernels (`Patience::default`, `link.rs:53-57`; `pair.rs:247`), and no key changes that.
   Whether a slow processor needs longer at its first start I do not know.
4. Writing to the socket has no time limit (`link.rs:304-308`), and `Link`'s `Drop` waits for the writer before it closes the socket
   (`link.rs:601-614`). A suspended partner was noticed after 10 s in my runs, whose messages are small. With a full socket buffer I did
   not try it.
5. A run file stopped and resumed on two computers: covered by `golden_computers.rs`, not repeated by me.
