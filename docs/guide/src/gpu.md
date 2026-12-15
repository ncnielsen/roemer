# GPU and out-of-core

A graphics card can run a simulation many times faster than the processor, with the same results to the
last bit. The question is mostly one of memory: does your grid fit on the card? This chapter explains the
two ways the software uses a GPU, in-core when the grid fits and out-of-core when it doesn't, and how to
choose between them.

## In-core

In-core is the simple case: the whole state lives in GPU memory. Only the sample steps copy it back, for the
measurements that need the full field. The Weyl fields and their values on the extraction
spheres are computed on the card every step.

- **Classical RK4:** about 1 kB per grid point.
- **Low-storage RK** (`integrator = "lsrk"`): the 5-stage 4th-order scheme of Carpenter and
  Kennedy, using half the memory.

Each RK stage computes the right-hand side at a point and updates that point's stage state at
once, in one pass through memory, with the same operations in the same order as the processor,
so the results stay equal to the processor's bit for bit.

To give you a sense of scale, on an RTX 4090 (24 GB) that is up to about 38 million points (a 335³ grid) with the
low-storage integrator.

## Out-of-core

When the grid is too large for the card, out-of-core takes over. `out_of_core = "auto"` keeps the state in pinned host memory and streams it through the GPU
in slabs of x-planes:
- each slab carries a halo of 3 planes for the stencils;
- a slab's new state goes back only after the next slab has read its halo;
- uploads, kernels and downloads run on separate CUDA streams, so copies overlap with
  computation.

The results equal the in-core results bit for bit.

Now the limit is host memory, about 770 bytes per point: 128 GB of RAM allows roughly 150
million points. The price is speed, which is set by the PCIe link. On PCIe Gen 3 the transfers reach about
18.5 GB/s, and a step takes about 2.7 times the in-core time (measured at n = 201).

### Refinement trees larger than the card

Runs with refined boxes (black holes with their chains of boxes, stars on refined grids, the binary-neutron-star
benchmark) can go out-of-core too, since 0.10. Add one key to `[evolution]`:

```toml
[evolution]
device = "gpu"
out_of_core = "auto"
```

With "auto" nothing changes while the tree fits the card: the run is in-core, as before. When the estimate is larger
than the card's free memory less a margin of 1 GB, some boxes move to the host. Which ones is easy to guess once you
know that a finer level takes twice as many steps as the one above it. The finest level steps most often, so its
boxes stay on the card, then the next coarser, and so on while the estimate fits; the coarse boxes, which step
rarely, live in pinned host memory. Each time one of them is needed, it's copied onto the card:

- for its own step, with its parent's states for its boundary points;
- for each step of its children, which read its states before and after its step to fill their boundaries;
- for the restriction of each child into it, and the refluxing.

Afterwards it goes back, and only what changed is copied back. The kernels are the in-core ones in the same order;
only where the values wait between uses has changed, so the results equal the in-core results, and the processor's,
bit for bit. Checkpoints are the same files too: you can resume a run with or without the key.

There's a second saving that needs no host memory at all. In-core, every box keeps its own Runge–Kutta work arrays
for the whole run, although a box uses them only during its own step. Out-of-core, they come from one pool shared by
all boxes, and so do the states a box keeps for its children while they step. For the binary-neutron-star benchmark
that alone is a lot: the fine layout (n = 128: six boxes of 89³, a common region of 145³, two chain boxes of 109³)
needs about 27 GB in-core but about 20.5 GB this way, so on a 24 GB card every box stays on it and nothing is
streamed at all. The medium and coarse layouts fit in-core.

`nr-run check` tells you what a run would do. For the fine layout with a 16 GB budget:

```text
out-of-core: levels 1–6 in host memory, levels 7–8 on the card; the card about 15.50 GB of a budget of 16.00 GB
(in-core it would need 27.07 GB), pinned host memory 7.57 GB (planned for the run file's budget)
```

Without a budget in the run file it plans for a card with 24 GB free; at run time the card's real free memory
decides, and the run's log repeats the plan with what was streamed at the end. To try a smaller card, or to test
the streaming on a card that's big enough, set the budget yourself:

```toml
out_of_core = "auto"
gpu_memory_budget_gb = 16
```

What does it cost? It depends on how many levels go to the host, because each level down steps twice as often.
We counted the bytes in emulation (test GR22, on reduced copies of the layouts with the same plan, scaled up) and
estimated the RTX 4090's time at 68 ns per point and step, with copies at 12 GB/s on PCIe 3 and 25 GB/s on PCIe 4,
not yet overlapped with the kernels:

| Layout, budget | On the host | Streamed per coarse step (to the card, back) | Slower by (PCIe 4, PCIe 3) | Written to host memory |
|---|---|---|---|---|
| medium, 8 GB | levels 1–4 | 13 GB, 9 GB | 5 %, 11 % | 1.1 GB per M |
| medium, 7 GB | levels 1–6 | 57 GB, 36 GB | 22 %, 46 % | 4.5 GB per M |
| fine, 18 GB | levels 1–5 | 71 GB, 46 GB | 12 %, 25 % | 7.6 GB per M |
| fine, 16 GB | levels 1–6 | 145 GB, 93 GB | 25 %, 51 % | 15.5 GB per M |

These are estimates, not yet measured on a card. On a 24 GB card neither layout streams at all.

The last column is there because a third tier is possible: files on an NVMe disk for the coarsest levels. At these
rates a disk would take several terabytes an hour, far beyond what consumer disks are rated for, so such a tier
would only suit the coarsest boxes, which change least often; we'll decide on it with these numbers in hand.

If the budget is too small even for streaming every box (it needs room for the shared work arrays, the finest work
arrays and two boxes at a time), the plan says so and every box streams. That also happens during a run when boxes
merge into a larger one; the run goes on.

## Choosing

In practice, choosing is a matter of a key or two. In format 2 run files the GPU is one key, `[evolution] device = "gpu"` (see [Run files](run-files.md#format-2)).
In the spacetime-pumping study's format 1, the `[run]` section chooses:

| Grid | Use |
|---|---|
| Fits the GPU with RK4 | `gpu = true` |
| Fits only with half the memory | `gpu = true`, `integrator = "lsrk"` |
| Larger than the GPU | `gpu = true`, `integrator = "lsrk"`, `out_of_core = "auto"` |

Format 2 run files with refined boxes take `out_of_core = "auto"` under `[evolution]` as above.

If you're not sure which row you're in, `nr-run check` prints the grid size, so you can estimate the memory
before running. For stars on refined grids with `device = "gpu"` it also prints the card's memory the run needs
(see [Refined stars on the GPU](fluids.md#refined-stars-on-the-gpu)).

## Checking kernels without a card

The GPU crate has a feature for its developers, `emulate`, that runs the GPU code on the processor: the kernels are
compiled as C++ by the system's `g++`, with `-ffp-contract=off` so that no multiply and add are fused into one
rounding (what `fmad = false` does for NVRTC), and the rest of the crate is the code that runs on a card. The GPU
tests then run on any machine:

```sh
cargo test --release -p numerical-relativity-gpu --features emulate
```

That checks the kernels' arithmetic and the order of the host's launches against the processor's Rust, bit for bit.
It also behaves like a card where the host can get it wrong: copies to and from pinned host memory are
asynchronous (a download lands in host memory only when the stream is synchronized), and buffers handed out by the
out-of-core pool are filled with NaN rather than left as zeros. It doesn't check the device compilers themselves, or
races that only real parallel threads show, so the tests on a card still decide. As a control, `NR_EMULATE_FLAGS="-march=native -ffp-contract=fast"` lets the compiler fuse, and
the tests then fail at the first step.

## Initial data on the GPU

Before a run of the spacetime-pumping study evolves, it solves its initial data: a constraint solve (CTT)
made of a dozen Poisson problems, each taking hundreds of conjugate-gradient iterations over the whole
grid. On the processor that takes 30–60 minutes on production grids. When the run evolves on the GPU
(`gpu = true`), it now solves its initial data there too, and that takes minutes instead.

You don't need to change anything in your run files, and the results don't change either: the GPU solve
gives the same numbers as the processor's, bit for bit. The card does the iterations with the same
operations in the same order, and the dot products are added up in one fixed order that both follow. The
setting up around the iterations (sources, boundary values, the extrinsic curvature) stays on the processor,
in the same code as before.

A few things worth knowing:

- The log says `initial data solved on the GPU` when it happened there.
- If you'd rather keep the GPU out of it, set the environment variable `NR_CTT_ON_CPU` (any value) and the
  run solves its initial data on the processor, as before:
  ```sh
  NR_CTT_ON_CPU=1 nr-run run --out results a.toml
  ```
- If the GPU solve fails, for example because the card is short of memory (it needs 32 bytes per grid point,
  about 1.3 GB for 339³), the run says so in its log and solves on the processor instead, with the same result.
- The solve uses plain conjugate gradients, the method the pumping study has always used; the
  multigrid-preconditioned method of the solver library runs on the processor only.

## Several runs in a row: initial data prepared ahead

If you queue up several runs, there's a way to keep the graphics card from waiting even for those minutes.
When `nr-run run` is given several files, it solves the **next** file's initial data on the processor while
the GPU evolves the current one (the card is busy, so these stay on the processor; the first file, with
nothing to overlap, solves its own on the GPU as above):

```sh
nr-run run --out results a.toml b.toml c.toml     # b's initial data are solved while a evolves, and so on
```

The details:

- One file ahead only: memory for one extra state (the next run's grid) on the host.
- The results are the same as running the files one after another, bit for bit with one processor thread (with
  several, parallel sums can differ in the last digit from run to run anyway). The preparing thread uses as many
  threads as the run would.
- Only beside a run on the GPU; runs on the processor keep the plain order. `--prepare-ahead always` overlaps also
  beside processor runs (tests use it), `--prepare-ahead never` turns it off; the default is `auto`.
- A run that resumes from its checkpoint, or is already finished, needs no initial data and gets none prepared.
  An error while preparing a file is reported as that file's failure when its turn comes; the current run goes on.
- Today this applies to plugin run files (the pumping study); format-2 runs solve their (much cheaper) puncture
  data themselves. Plugins opt in through `prepare` and `run_prepared` ([Study plugins](plugins.md)).
