# GPU and RAM expansion

A graphics card can run a simulation many times faster than the processor, with the same results to the
last bit. The question is mostly one of memory: does your grid fit on the card? This chapter explains the
two ways the software uses a GPU, the whole grid on the card when it fits and RAM expansion when it doesn't, and how to
choose between them.

## The whole grid on the card

This is the simple case: the whole state lives in GPU memory, and it is copied back only for the
measurements that need it. In runs from run files the measurements, Ψ₄ included, are made on the processor from that copy.
The library's evolvers of one uniform grid compute the Weyl fields and their values
on the extraction spheres on the card every step.

The figures below are for one uniform grid:

- **Classical RK4:** 0.7 to 0.85 kB per grid point in vacuum. A run from a run file with 289³ points takes 17.3 GB.
- **Low-storage RK** (LSRK): the 5-stage 4th-order scheme of Carpenter and
  Kennedy, using about half the memory.

Each RK stage computes the right-hand side at a point and updates that point's stage state at
once, in one pass through memory, with the same operations in the same order as the processor,
so the results stay computationally equivalent (identical to the last bit) to the processor's.

Run files use the classical scheme; the low-storage one is there in the library.

## How much memory a run needs

These are the numbers that `roemer check` of version 0.18.0 prints for a run on one card (its line "memory of the card"). For stars the driver takes about 0.4 GB more.
When the boxes around two bodies meet, they become one box that covers both, so a run can start on a card and not fit it later. **Where the last column has a number, choose the card by it.** It is an upper limit, for boxes that meet on a diagonal.

| Run | Points at the start | Memory at the start | Once the boxes have merged, at most |
|---|---|---|---|
| **Vacuum, one uniform grid** of 129³ points | 2.1 million | 1.54 GB | – |
| the same with 289³ | 24.1 million | 17.27 GB | – |
| the same with 321³ | 33.1 million | 23.66 GB | – |
| **Two black holes** on seven levels, boxes of 81³ and 45³ (`verification/orbiting-binary/runs/binary_r1.toml`) | 2.7 million | 2.44 GB | 5.12 GB |
| the same on a finer grid, 121³ and 69³ (`binary_r1f.toml`) | 9.1 million | 8.25 GB | 18.32 GB |
| **Two stars**: a grid of 129³ and, on three finer levels, a box of 57³ around each star | 3.3 million | 4.74 GB | 11.13 GB |
| the same with boxes of 121³ | 12.8 million | 12.14 GB | 88.90 GB |
| … with the spacetime fixed | 12.8 million | 7.98 GB | 58.10 GB |
| … with a magnetic field | 12.8 million | 14.43 GB | 106.64 GB |
| … with a table as equation of state | 12.8 million | 12.88 GB | 92.24 GB |
| … with a table and M1 neutrinos | 12.8 million | 17.31 GB | 132.15 GB |
| **Two magnetised neutron stars** with a table and M1 neutrinos (`verification/frontier-bns/runs/bns_apr_0000_coarse.toml`) | 3.5 million | 7.05 GB | 21.30 GB |
| the same without neutrinos | 3.5 million | 5.24 GB | 14.93 GB |
| **A universe** of 256³ points | 16.8 million | 15.68 GB | – |
| the same with 512³ | 134.2 million | 121.20 GB | – |

The table is the APR one of the frontier runs. A star's memory depends on the sizes of its boxes and not only on their points, because the boxes share their work arrays. So let `roemer check` read your own file:
it needs no card.

## Refined boxes on the card

A refined box takes the points near its faces, a band three points wide in vacuum, from the box around it. The card starts one
thread for each point of that band and none for the points inside. For a binary black hole on seven boxes (four of
81³ and three of 97³ points) an RTX 4090 needed 6.4 s for a coarse step, 1.4 s of it for these fills (measured with version 0.14, December 2026).

## RAM expansion

With RAM expansion, one run on one graphics card can have a grid larger than the card's own memory: the computer's main
memory (RAM) holds the whole grid, and parts of it move to the card in turn. The usual technical term is *out-of-core*.

In a run file one key asks for it:

```toml
[device]
kind = "gpu"
ram_expansion = true
```

These runs take the key, on one card:

| Run | What waits in main memory |
|---|---|
| black holes and other vacuum, boson stars, Proca stars and light, on one grid or refined boxes | [the coarse boxes](#black-holes-boson-stars-and-light), as many as do not fit the card |
| cosmology, and vacuum on a periodic grid | [the whole box](#cosmology-and-periodic-grids), if it does not fit the card |
| stars of fluid on refined boxes | [the coarse boxes](#stars-on-refined-boxes), as many as do not fit the card |

`roemer` refuses the key before the initial data for stars on one level, for a periodic grid with matter, for the generalized harmonic
formulation and scalar–Gauss–Bonnet gravity, and together with several cards or a second computer.

The results are computationally equivalent to those without it and to the processor's. The key is not part of a run's identity:
a checkpoint resumes with or without it, on the card or on the processor.

The card's budget is its free memory less 1 GB, or `memory_budget_gb`:

```toml
[device]
kind = "gpu"
ram_expansion = true
memory_budget_gb = 16
```

`roemer check` tells what the run will do: which boxes stay on the card, how much of the card and of the main memory it takes, and how many bytes move
in a step of the coarsest level. The run follows the same plan, writes it to its log at the start, and makes it again when boxes move or merge. For an adaptive grid
`roemer check` knows only the boxes that the file gives, so the log of the run is the better source there.

### Black holes, boson stars and light

A box that waits in main memory goes through the card once per time step, in windows of x-planes. The four stages of the
Runge–Kutta step follow each other through the box: when the planes up to number 40 have arrived, the first stage is computed up to plane 37,
the second up to 34, and so on, because each stage needs three planes more than it computes. So every plane arrives once and leaves once per step,
and no stage is computed twice. On NVIDIA cards three queues work at the
same time: one brings the next window, one computes, one takes the finished planes back. On AMD cards the copies and the computing take turns.

A finer level steps twice as often as the one above it. So the finest boxes stay on the card, then the next coarser ones, as long as
the budget allows; the others wait in main memory. All boxes share the arrays for the stages, so a tree can need less of the card with the key even when no box leaves it.

When boxes move, merge or are laid out anew, the state goes through the processor's copy of the tree. The main memory holds that copy, as in every run on a card, and
beside it the waiting boxes, each with its state before the step if it has finer boxes inside.

### Cosmology and periodic grids

If the box fits the budget, the run is the one without the key, and `roemer check` says so. If not, the whole box waits in main memory and goes through the card in the same kind of
windows. Its first 24 planes go twice, since the last planes need them as neighbours: at 512³ points 5 % more than the state itself.

### What it costs

The bus carries the state of each waiting box to the card and back once per step of that box: 176 bytes per point each way in vacuum, 208 for cosmology.
From the measured speeds of the cards and of the bus, runs without a fluid should take 1.1 to 1.6 times as long as with everything on the card. This is an estimate: the time
has not been measured on a card yet.

### One uniform grid in the library

`RamExpansionZ4cEvolver` evolves one grid with a low-storage integrator.
The state stays in pinned host memory and streams through the GPU in slabs of x-planes:
- each slab carries a halo of 3 planes for the stencils;
- a slab's new state goes back only after the next slab has read its halo;
- on NVIDIA cards uploads, kernels and downloads run on separate streams, so copies overlap with
  computation; on AMD cards they run one after another.

The results are computationally equivalent to those without it.

The limit is host memory, about 770 bytes per point: 128 GB of RAM allows roughly 150
million points. The price is speed, which is set by the PCIe link. On PCIe Gen 3 the transfers reach about
18.5 GB/s, and a step took about 2.7 times as long as without RAM expansion (n = 201, measured in December 2026 with version 0.1
and not since).

### Stars on refined boxes

For stars of fluid on refinement trees (two neutron stars with their chains of boxes, a star on refined grids) whole boxes move, not windows.
The key does two things. The first needs no host memory at all. The boxes of a tree step one after the other, so they share one
set of Runge–Kutta work arrays, with the key or without it. But without the key every box also keeps the part of its
parent's states before and after the parent's step that its ghost cells read, the sums of the fluxes at its faces and the cells' metric of its spacetime,
for the whole run, although it needs them only while it, its parent and its children step. With the key these come from one pool
shared by all boxes, so they exist once per level instead of once per box: that helps where a level has several boxes,
for example one around each star.

The second is for a tree that doesn't fit even then. Some boxes move to the host. Which ones is easy to guess once
you know that a finer level takes twice as many steps as the one above it. The finest level steps most often, so its
boxes stay on the card, then the next coarser, and so on while the estimate fits the budget; the coarse boxes, which step rarely, live in pinned host memory. Each time one of them is needed, it's
copied onto the card:

- for its own step, with what it keeps of its parent for its boundary points and ghost cells, and with what its children keep of it, which this step writes;
- for the restriction of each child into it, and the refluxing;
- for its primitives at the end of its step.

Afterwards only what changed is copied back. The kernels are
those used without it, in the same order; only where the values wait between uses has changed.

`roemer check` tells you what a run would do, at the start and after the chains' boxes merge (a cube with
room for both boxes at any orientation: at most 1 + √2 times a chain box's width, when they meet on a diagonal). For the frontier coarse file with the key:

```text
on the GPU about 7.45 GB of its memory at the start (6.72 GB of buffers, 0.33 GB the table, 0.40 GB the driver's
context), 21.27 GB after the stars' finest boxes merge into one of 169³ (about 21.70 GB at the merger itself, while
the old boxes still exist); 0.56 GB more with the failure ring kept once a horizon exists (...); at the start with
RAM expansion: every box on the card, the work arrays pooled: about 6.55 GB of a budget of 24.04 GB (without RAM
expansion 6.72 GB), nothing streamed (...); after the merger with RAM expansion: every box on the card, the work arrays pooled:
about 20.54 GB of a budget of 24.04 GB (without RAM expansion 20.54 GB), nothing streamed (...)
```

Without `memory_budget_gb` it plans for a 24 GiB card; at run time the card's own free memory decides. The log also tells at the end what was
streamed. Set the budget yourself to plan for a smaller card, to leave room for something else on it, or to test the streaming on a card that's big enough.

What does streaming cost? It depends on how many levels go to the host, because each level down steps twice as
often. `roemer check` counts the bytes per coarse step. For the frontier run with a merged box of 137³ (stars that meet on a
diagonal give up to 169³, and more is streamed):

| Budget for the tree | On the host | Streamed per coarse step (to the card, back) | Copy time per coarse step (PCIe 4, PCIe 3) |
|---|---|---|---|
| 24 GB (an RTX 4090 alone) down to 14 GB | nothing | 0 | 0 |
| 12 GB | levels 1–3 | 3.3 GB, 2.9 GB | 0.2 s, 0.5 s |
| 11 GB | levels 1–7 | 160 GB, 139 GB | 12 s, 25 s |
| 10 GB | levels 1–8 (every box) | 424 GB, 312 GB | 29 s, 61 s |

(Copies at 25 GB/s on PCIe 4 and 12 GB/s on PCIe 3, not yet overlapped with the kernels.) Compare the copy time with
the run's own seconds per coarse step: the second row costs a few per cent; streaming the finest level, which
steps 128 times per coarse step, costs as much as the computing. `roemer check` says so when a box of the finest level is not on the card: a step may then take more than
twice as long as with it there.

The bytes are counted; the times are estimates, not yet measured on a card.

If the budget is too small even for streaming every box (it needs room for the shared work arrays, the largest work
arrays of a step and two boxes at a time), the plan says so and every box streams; the run goes on.

## Several cards and two computers

A run with black holes, boson stars, Proca stars or light, with [stars of fluid on refined grids](fluids.md#refined-stars-on-the-gpu), or a [cosmological run](cosmology.md), can spread its boxes over several cards. The boxes are cut
into blocks, each card computes its own blocks, and at every stage of a step the cards exchange the three layers of
points along the cuts (stars of fluid also cells, and a fourth layer). The results are computationally equivalent (identical to the last bit) to one card's, whatever
the number of cards, so a checkpoint continues on any other number of them, or on the processor.

```toml
[device]
kind = "gpu"
gpus = 2                             # the first two cards; "all"; or a list of card numbers, [0, 1]
computers = ["192.168.1.2:4040"]     # and the cards of this other computer
```

`roemer run --gpus 2 --computers 192.168.1.2:4040 FILE` says the same on the command line. A second computer takes part in
runs with black holes, boson stars, Proca stars, light and [matter you write yourself](matter.md), with [stars of fluid on refined grids](fluids.md#refined-stars-on-the-gpu) (or on one level with a magnetic field or a table), and in [cosmological runs](cosmology.md). Every other kind of run (stars of fluid on one level, the generalized harmonic system) uses the
first card, and a file that asks for more is refused.

For two computers, start the helper on the second one first:

```text
roemer assist --listen 192.168.1.2:4040 --from 192.168.1.1
```

`--listen` is the second computer's own address on the cable between the two, `--from` the address of the one with the
run. The second needs the same version of Roemer, but no run file, no disk and no extension of yours: a model of matter travels as the list of its operations, with its parameters. It keeps only its blocks on its card, and
the first computer writes all output and checkpoints. The first computer calls before it computes the initial data, so
a wrong address or another version shows at once. `roemer assist` serves one run; with `--again` it then waits
for the next, also after the cable was out: if its address went away with the cable, it says so and listens again when the address is back. The two cards may differ, in speed and in memory: both are taken into account when the blocks are shared.

> **The connection is neither encrypted nor signed.** Use a direct cable or a network you trust. The helper listens
> on the one address you give, takes one connection, and only from the address given with `--from`.

If one computer stops, or the cable passes nothing for 10 seconds, the other ends its run with an error that says what it
was waiting for. The last checkpoint stays; start the run again, on one computer or on two, and it continues from there.
(While the first computes the initial data or searches for horizons it notices a lost partner only afterwards.)

Tested on real cards: a run with black holes on an RTX 4090 and, in a second computer, an RX 9070 XT gave the RTX 4090's results to the last bit, also where boxes moved and merged. When the cable was pulled out by hand, both ended after 10 seconds, and the run
went on from its checkpoint on the RTX 4090 alone, to the same values as without the interruption. Black holes, stars of fluid, boson and Proca stars and cosmological runs were also tested on several NVIDIA A100 cards in one computer (up to four; Proca stars on two): no value differs from one card's. Light on several cards is tested in emulation only, and so are boson stars, Proca stars, light and matter of your own on two computers. Version 0.18.0 made five short runs on the RTX 4090 and the RX 9070 XT in two computers: a universe with 192³ points, two neutron stars with the metric to fourth order in their cells, a spinning hole with CCZ4 and `kappa3 = 0.5`, and a magnetised star with a table and each of the two neutrino schemes. Every field was the RTX 4090's to the last bit. That `--again` listens again after the cable was out is tested with a stand-in for the cable only.

### What the program measures, and what limits a run

At the start of a run on several cards, and again when it resumes, every computer times its cards and the copies between them, and the two time their cable
(about 3 seconds, plus compiling):

| Number | Key in `machine` |
|---|---|
| Free memory of each card, as the driver reports it | `free_memory_gb` |
| Time a launch takes beyond that of its points | `launch_us` |
| Time per point and Runge–Kutta stage | `point_ns` |
| Time per border point, packed and unpacked | `halo_point_ns` |
| Time per point of a box's outer band, filled from the coarser level | `band_point_ns` |
| Time more per point where a group of 32 threads holds a point of the outer boundary | `outer_point_ns` |
| Delay and speed of the copies between two cards, in one computer or over the cable | `delay_us`, `gb_per_s` |
| Free processor memory, cores and threads | `free_memory_gb`, `cores`, `threads` |

Everything is timed several times, and the smallest time counts, because other programs can only slow a card down. If the middle one of the timings
takes more than 1.25 times the smallest, other work is probably using the card, and the log warns. For an RTX 4090 the program then uses its saved numbers
(for 22 fields per point, that is without matter); for any other card it goes on with the smallest times. A card that is slowed evenly all the while is not noticed.

Stars of fluid take only the cards' speeds and memory from these numbers: their boxes are cut into about as many blocks as there are cards, and every level is on every card. If the cards differ, a box is cut across x into one slab per card, thicker for a faster one,
where that leaves the busiest card at least 10 % less to do; if a faster card has too little memory for its larger share, it gets no more than the others.
For every other run the program chooses the cuts and each card's share from them. It leaves a level whole on one card where sending would cost more than sharing saves, and
gives a card less if its memory is too small. A card gets nothing at all only if every plan found with a part for it takes over 10 % longer; the log then says by how much. If nothing fits, the run stops with an error that says what is
needed and what is free ([when](#is-there-enough-memory)). The measurements change how long a run takes, never a value in it.

**What limits a run.** The log lists every number with its source, the predicted time of a coarse step, and one line such as
`limited by GPU speed`, `limited by GPU memory`, `limited by the copies between cards`, `limited by the network` or `limited by processor memory`.
`roemer check` prints the same without starting the run. It times the cards for this, so run it when they are idle.

**How good is the prediction?** It was compared with measured steps on one card at a time, without matter: the boxes of a black-hole binary, apart and merged, and single boxes with 97 and 193 points
per side. It was within 2 % in all four cases on an RTX 4090, with the numbers timed at the start and with the saved ones, and within 5 % on an RX 9070 XT.
The comparisons on several cards, on two computers and for a universe that follow were made with versions 0.15 and 0.16, whose kernels took longer.
On those two cards together, in two computers, a binary's boxes with 62 million points took 4 % longer than predicted, single boxes with 193 and 289 points per
side 4 % and 3 % longer, and one with 97 points 35 % longer (0.088 s a step instead of 0.065). These are rough times, taken while the first computer's processor was busy with other work.
On up to four NVIDIA A100 cards in one computer the prediction was within 10 % for the boxes of black holes. For a single large box it was 23 and 30 % too short.
For a universe on one RTX 4090 it was 5 % too long, with 192³ and with 256³ points. For stars there is no comparison to go by.

**What does a second card bring?** These times are of 23 and 24 December 2026, before version 0.16. Each card computes faster now and the cable does not, so expect less from the second card than they say.
With the RX 9070 XT beside it, the RTX 4090 was about 1.5 times as fast as alone for a box with 193 points per side (0.38 s a step
instead of 0.56), and about 1.6 times for one with 289 points and for the boxes of a small binary. The two together also ran the 62 million points, which neither card holds alone. A box with 97 points was slower on both than on one, because the cable costs more than the second card saves.

### Is there enough memory?

Initial data can take minutes or hours, so `roemer run` first works out from the run file what the run needs, on one card, on several or on two computers, and
compares it with what is free. If the run cannot fit, it stops there, and the error names the bytes needed and the bytes free:

```text
not enough GPU memory: the run needs 25.62 GB of the card at the start and 24.00 GB are free (measured); with [device] block_points = 181 it needs about 13.85 GB
```

As here (two holes on seven levels, 181 points per side in the common boxes and 109 around each hole), the error says when the same boxes would fit in blocks: a run in blocks shares its work arrays between the boxes, so it needs less memory, and its results
are the same to the last bit. The 13.85 GB are calculated and hold for the boxes at the start; once the holes' boxes merge, more is needed.

If the run may not fit, it logs a warning and goes on. This is so for the boxes of a binary once they have merged, which are taken as large as they can get, and
for adaptive boxes, which the file does not fix. `roemer check` prints the same without running anything. For two computers it also says what each processor needs: the first
holds the whole grid (in a cosmological run the spectra and averages take more on top), the second only the buffers of the cable (under 0.5 GB for black holes; for a cosmological run they grow with the box's faces, to about 1 GB at 512³ points; for stars the table of the equation of state is added). Since `roemer check` does not ask the other computer, only `roemer run` compares that with what
is free there.

The generalized harmonic system and scalar–Gauss–Bonnet runs are not checked this way.

**Setting numbers yourself.** Any number can be given in the run file; the rest is measured:

```toml
[device]
kind = "gpu"
gpus = 2
[[device.machine.card]]        # card 0: leave some memory to other programs
free_memory_gb = 16
[[device.machine.card]]        # card 1: as measured
[[device.machine.link]]
between = "cards"              # any two cards of one computer; "computers": over the cable; or [0, 1]
gb_per_s = 12
```

**Planning for cards you don't have.** `roemer check --measure ours.toml` writes the numbers of this computer's cards to a file, which
`machine_file = "ours.toml"` under `[device]` reads instead. Copy a `[[card]]` table to add a card, or change its numbers, and `roemer check` plans for that machine.
The file is measured with vacuum's 22 fields per point (`fields = 22`). For a run with matter the times per point are scaled by the number of fields, and the log says so;
this is a guess, because matter's own equations take time too.
Without such a file `roemer check` takes a card that is missing to be like the first one here, and assumes saved numbers for its
connections. With no card at all every number is a saved one, from an RTX 4090. The other computer of `computers` is not asked: its card is taken to be like the first
one here and the cable to be 2.5 Gb/s. Each line says where its numbers come from. `roemer run` stops if the computer has fewer cards than asked for.

## Choosing

In practice, choosing is a matter of a key or two. In run files the GPU is one key, `[device] kind = "gpu"` (see [Run files](run-files.md#a-run-file)).
For one uniform grid evolved through the library:

| Grid | Use |
|---|---|
| Fits the GPU with RK4 | the grid on the card, RK4 |
| Fits only with half the memory | the grid on the card, LSRK |
| Larger than the GPU | RAM expansion, LSRK |

With `[device] kind = "gpu"`, `roemer check` prints the card's memory that the run needs, for every kind of run but the generalized harmonic system
and scalar–Gauss–Bonnet gravity. Examples are in [How much memory a run needs](#how-much-memory-a-run-needs).

## Checking kernels without a card

The GPU crate has a feature for its developers, `emulate`, that runs the GPU code on the processor: the kernels are
compiled as C++ by the system's `g++`, with `-ffp-contract=off` so that no multiply and add are fused into one
rounding (what `fmad = false` does for NVRTC), and the rest of the crate is the code that runs on a card. The GPU
tests then run on any machine:

```sh
cargo test --release -p roemer-gpu --features emulate
```

That checks the kernels' arithmetic and the order of the host's launches against the processor's Rust, for computational equivalence.
It also behaves like a card where the host can get it wrong: copies to and from pinned host memory are
asynchronous (a download lands in host memory only when the stream is synchronized), and buffers handed out by the
pool of RAM expansion are filled with NaN rather than zeros. It doesn't check the device compilers themselves, or races
that only real parallel threads show, so the tests on a card still decide. As a control, `NR_EMULATE_FLAGS="-march=native -ffp-contract=fast"` lets the compiler fuse, and
the tests then fail at the first step.

## Initial data on the GPU

Initial data with electromagnetic fields need a constraint solve (CTT)
made of a dozen Poisson problems, each taking hundreds of conjugate-gradient iterations over the whole
grid. In the library, `roemer_gpu::poisson::solve_with_momentum` does it on the card.

It gives numbers computationally equivalent to the processor's. The card does the iterations with the same
operations in the same order, and the dot products are added up in one fixed order that both follow. The
setting up around the iterations (sources, boundary values, the extrinsic curvature) stays on the processor.

- It needs 32 bytes of the card's memory per grid point, about 1.3 GB for 339³.
- It uses plain conjugate gradients; the multigrid-preconditioned method of the solver library runs on the processor only.

## Several runs in a row: initial data prepared ahead

If you queue up several runs, there's a way to keep the graphics card from waiting for the initial data.
When `roemer run` is given several files, it solves the **next** file's initial data on the processor while
the GPU evolves the current one (the card is busy, so these stay on the processor):

```sh
roemer run --out results a.toml b.toml c.toml     # b's initial data are solved while a evolves, and so on
```

The details:

- One file ahead only: memory for one extra state (the next run's grid) on the host.
- The results are computationally equivalent to running the files one after another. The preparing thread uses as many
  threads as the run would.
- Only beside a run on the GPU; runs on the processor keep the plain order. `--prepare-ahead always` overlaps also
  beside processor runs (tests use it), `--prepare-ahead never` turns it off; the default is `auto`.
- A run that resumes from its checkpoint, or is already finished, needs no initial data and gets none prepared.
  An error while preparing a file is reported as that file's failure when its turn comes; the current run goes on.
- This applies to run files read by extensions; the software's own runs solve their (much cheaper) puncture
  data themselves. Extensions opt in through `prepare` and `run_prepared` ([Extensions](extensions.md)).
