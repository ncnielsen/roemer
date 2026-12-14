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

## Choosing

In practice, choosing is a matter of a key or two. In format 2 run files the GPU is one key, `[evolution] device = "gpu"` (see [Run files](run-files.md#format-2)).
In the spacetime-pumping study's format 1, the `[run]` section chooses:

| Grid | Use |
|---|---|
| Fits the GPU with RK4 | `gpu = true` |
| Fits only with half the memory | `gpu = true`, `integrator = "lsrk"` |
| Larger than the GPU | `gpu = true`, `integrator = "lsrk"`, `out_of_core = "auto"` |

If you're not sure which row you're in, `nr-run check` prints the grid size, so you can estimate the memory
before running.

## Several runs in a row: initial data prepared ahead

If you queue up several runs, there's a way to keep the graphics card from waiting. A run's initial data are
solved on the processor before it evolves. For the spacetime-pumping study that is a constraint solve (CTT)
that takes 30–60 minutes on large grids, during which the GPU would sit idle. When `nr-run run` is given
several files, it therefore solves the **next** file's initial data on the processor while
the GPU evolves the current one:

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
